// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.

// THE SINGLE-THROUGH-TUNNEL WITNESS AND ITS CONTROL.
//
// `tunnel.x.quarter` is `(C - T) union ((C - T) + (1/4,0,0))`, where C is a
// centred unit cube and T is the centred through-box of size `(1,1/3,1/3)`.
// It is a CLOSED two-manifold generator, not a damaged mesh made by deleting
// triangles. Its positive-area same-facing sheet exposes an edge walk whose
// one scalar label is a path representative rather than an exact cochain.
//
// `tunnel.none.quarter` removes T and keeps the shift. It has the same kind of
// positive-area same-facing in-plane coincidence, but correctly accounts for
// it: differing endpoint labels have exactly one signed step and zero-step
// covered edges have equal labels. It therefore passes by correct accounting,
// not by avoidance or cancellation. The named gate below runs this control.

#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "b3_pose_families.h"
#include "b3_sample_poses.h"
#include "gtest/gtest.h"

namespace {
using manifold::Manifold;
using manifold::vec3;
using Impl = Manifold::Impl;

const b3pose::Pose* FindTunnelPose(const char* name) {
  static const std::vector<b3pose::Pose> poses = b3pose::SamplePoses();
  for (const b3pose::Pose& pose : poses)
    if (pose.name == name) return &pose;
  return nullptr;
}

TEST(TunnelPose, ControlAccountsForTheSameFacingInPlaneCover) {
  const b3pose::Pose* pose = FindTunnelPose("tunnel.none.quarter");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 2u);

  const Impl in = b3pose::PoseInput(*pose);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  ASSERT_EQ(selfX.p1q2.size(), 40u);
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  const manifold::TwoSidedWinding sides =
      manifold::LabelSides(in, selfX, steps.net);
  ASSERT_EQ(steps.net.size(), selfX.p1q2.size());

  std::vector<int> net(in.halfedge_.size(), 0);
  std::vector<int> nonzero(in.halfedge_.size(), 0);
  std::vector<int> rows(in.halfedge_.size(), 0);
  int inPlane = 0;
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    const int face = selfX.p1q2[k][1];
    if (manifold::InPlaneMeet(in, edge, face).ok) ++inPlane;
    net[edge] += steps.net[k];
    nonzero[edge] += steps.net[k] != 0;
    ++rows[edge];
  }
  EXPECT_EQ(inPlane, 40) << "the control no longer reaches the in-plane class";

  int differing = 0;
  int zeroStep = 0;
  for (size_t edge = 0; edge < in.halfedge_.size(); ++edge) {
    if (rows[edge] == 0) continue;
    const int start = in.halfedge_.Start(edge);
    const int end = in.halfedge_.End(edge);
    const int required = sides.wMinus[start] - sides.wMinus[end];
    if (required != 0) {
      ++differing;
      EXPECT_EQ(nonzero[edge], 1) << "edge " << edge;
      EXPECT_EQ(net[edge], required) << "edge " << edge;
    }
    if (net[edge] == 0) {
      ++zeroStep;
      EXPECT_EQ(sides.wMinus[start], sides.wMinus[end]) << "edge " << edge;
    }
  }
  EXPECT_GT(differing, 0) << "the control no longer tests a label transition";
  EXPECT_GT(zeroStep, 0) << "the control no longer tests covered zero steps";

  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.volume, 1.25);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_EQ(rec.components, 1);
  EXPECT_EQ(rec.truthComponents, 1);
}

// THIS WAS A NEGATIVE PIN AND IT IS NOW THE WIN. Until 2026-09-03 the pose
// raised `kEdgeWalkArrives` and this test asserted that it did. The pin ledger
// row said to retire it "only when tunnel.x.quarter resolves at its exact
// truth: volume 10/9, symmetric difference 0, genus 1 and one component" - and
// all four fields are now met, so the assertions below are the old ones turned
// over rather than a new expectation invented to fit.
//
// WHAT REPAIRED IT, and it took two steps that are worth keeping together. The
// walked edges of this pose carry twelve interior material transitions whose
// coincident rim is REFLEX and sixteen whose rim is CONVEX; every convex one
// was charged and NOT ONE reflex one was (28 of 28 over this pose and its
// control). The reflex-rim narrowing takes the violations 16 to 8, and the
// eight survivors are each a tunnel WALL's single triangulation diagonal -
// `HalfedgeIsFlat` on all eight. Those are held by
// `CoplanarPartnerIsInsideTheSourceSurface`'s count-two arm, which RUNS AND
// DECLINES: `WindingStepAlongSourceEdge` computes the correct step first and
// the gate then zeroes it, because the star crease that fires is a DIFFERENT
// edge and `PartnerRimOnSourceEdgeLine` answers only about `face`. Asking the
// same question of the coplanar SHEET rather than the one face separates them
// 17 of 17.
//
// THE CONTROL IS WHY THE ABSENCE WAS JUDGED WRONG RATHER THAN RIGHT.
// `tunnel.none.quarter` has the same eight flat wall diagonals, they reach the
// same arm, and all eight charge - the two carriers agree on every quantity the
// arm's own argument names, and differ only in whether the endpoint star is a
// reflex tunnel corner or a convex box corner. Forcing the arm true breaks the
// control 0 to 10, so it passes BY this answer and not by avoidance.
TEST(TunnelPose, XThroughTunnelResolvesAtItsExactTruth) {
  const b3pose::Pose* pose = FindTunnelPose("tunnel.x.quarter");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  ASSERT_EQ(selfX.p1q2.size(), 88u);
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  const manifold::TwoSidedWinding sides =
      manifold::LabelSides(in, selfX, steps.net);

  const int edge = 24;
  ASSERT_EQ(in.halfedge_.Start(edge), 2);
  ASSERT_EQ(in.halfedge_.End(edge), 18);
  EXPECT_EQ(in.vertPos_[2], vec3(-0.5, -1.0 / 6.0, -1.0 / 6.0));
  EXPECT_EQ(in.vertPos_[18], vec3(0.5, -1.0 / 6.0, -1.0 / 6.0));
  EXPECT_EQ(sides.wMinus[2], 1);
  EXPECT_EQ(sides.wMinus[18], 2);

  // THE STEP THIS EDGE OWES, AND IT USED TO BE ZERO. The label difference below
  // says the walk requires -1 across this edge; the reflex-rim rows that carry
  // it were zeroed and the total came to 0, which is what raised the assertion.
  // Rows 9 and 33 are those rows, and the sum is now the -1 the labels demand.
  int net = 0;
  int namedRows = 0;
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    if (selfX.p1q2[k][0] != edge) continue;
    net += steps.net[k];
    if (selfX.p1q2[k][1] == 9 || selfX.p1q2[k][1] == 33) ++namedRows;
  }
  EXPECT_EQ(namedRows, 2);
  EXPECT_EQ(sides.wMinus[2] - sides.wMinus[18], -1);
  EXPECT_EQ(net, -1);

  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_FALSE(rec.wrong);
  // The pin ledger's four win fields, verbatim. 10/9 is not representable, so
  // this is the truth the harness computes rather than a literal: each part is
  // a unit cube minus a 1/3-side tunnel (8/9), the copy is shifted a quarter
  // ALONG the tunnel axis so the same column is missing from both, and the
  // union is 8/9 + 8/9 - 2/3.
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.volume, 10.0 / 9.0);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 1);
  EXPECT_EQ(rec.truthGenus, 1);
  EXPECT_EQ(rec.components, 1);
  EXPECT_EQ(rec.truthComponents, 1);
}

}  // namespace
