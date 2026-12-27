// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.

// SAME-FACING CONTROLS THAT PASS BY ACCOUNTING.
//
// These are deliberately not avoidance controls. Every input carries positive
// area same-facing coplanar contact, and all of its crossings are in-plane.
// The four shapes separate: a face-interior sheet, a rim whose boundary runs
// on a stored diagonal, a three-sheet fan, and a non-dyadic binary64 origin.
// A repair scoped only to the existing rectangular quarter-shifted cube can
// therefore break a distinct contact geometry here.

#include <array>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "b3_pose_families.h"
#include "b3_sample_poses.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;

struct Expected {
  const char* name;
  int faces;
  int crossings;
  int differing;
  int zeroStep;
  double volume;
};

struct Measurement {
  int faces = 0;
  int crossings = 0;
  int inPlane = 0;
  bool sameCover = false;
  int differing = 0;
  int zeroStep = 0;
  int badDiffering = 0;
  int badZero = 0;
  b3pose::PoseRecord record;
};

const b3pose::Pose* Find(const char* name) {
  static const std::vector<b3pose::Pose> controls =
      b3pose::SameFacingControlPoses();
  for (const b3pose::Pose& pose : controls)
    if (pose.name == name) return &pose;
  return nullptr;
}

Measurement Measure(const b3pose::Pose& pose) {
  const Impl in = b3pose::PoseInput(pose);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  const manifold::TwoSidedWinding sides =
      manifold::LabelSides(in, selfX, steps.net);

  Measurement m;
  m.faces = static_cast<int>(in.NumTri());
  m.crossings = static_cast<int>(selfX.p1q2.size());
  std::vector<int> net(in.halfedge_.size(), 0);
  std::vector<int> nonzero(in.halfedge_.size(), 0);
  std::vector<int> rows(in.halfedge_.size(), 0);
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const std::array<int, 2>& x = selfX.p1q2[k];
    if (manifold::InPlaneMeet(in, x[0], x[1]).ok) ++m.inPlane;
    net[x[0]] += steps.net[k];
    nonzero[x[0]] += steps.net[k] != 0;
    ++rows[x[0]];
  }
  for (size_t edge = 0; edge < in.halfedge_.size(); ++edge) {
    if (rows[edge] == 0) continue;
    const int start = in.halfedge_.Start(edge);
    const int end = in.halfedge_.End(edge);
    const int required = sides.wMinus[start] - sides.wMinus[end];
    if (required != 0) {
      ++m.differing;
      m.badDiffering += nonzero[edge] != 1 || net[edge] != required;
    }
    if (net[edge] == 0) {
      ++m.zeroStep;
      m.badZero += sides.wMinus[start] != sides.wMinus[end];
    }
  }
  m.sameCover = manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame);
  m.record = b3pose::RunPose(pose);
  return m;
}

void ExpectControl(const Expected& expected) {
  const b3pose::Pose* pose = Find(expected.name);
  ASSERT_NE(pose, nullptr) << expected.name;
  const Measurement m = Measure(*pose);

  EXPECT_EQ(m.faces, expected.faces);
  EXPECT_EQ(m.crossings, expected.crossings);
  EXPECT_EQ(m.inPlane, expected.crossings)
      << expected.name << " no longer reaches the in-plane class";
  EXPECT_TRUE(m.sameCover) << expected.name
                           << " no longer carries same-facing coverage";

  EXPECT_EQ(m.differing, expected.differing);
  EXPECT_EQ(m.zeroStep, expected.zeroStep);
  EXPECT_EQ(m.badDiffering, 0)
      << expected.name
      << " has a differing-label edge without one correct step";
  EXPECT_EQ(m.badZero, 0)
      << expected.name << " has a zero-step covered edge with unequal labels";
  EXPECT_GT(m.differing + m.zeroStep, 0)
      << expected.name << " no longer exercises edge accounting";

  EXPECT_FALSE(m.record.Raised()) << m.record.raisedAt;
  EXPECT_TRUE(m.record.resolved) << m.record.raisedAt;
  EXPECT_FALSE(m.record.wrong);
  EXPECT_EQ(m.record.volume, expected.volume);
  EXPECT_EQ(m.record.truthVolume, expected.volume);
  EXPECT_EQ(m.record.symmetricDifference, 0.0);
  EXPECT_EQ(m.record.genus, 0);
  EXPECT_EQ(m.record.truthGenus, 0);
  EXPECT_EQ(m.record.components, 1);
  EXPECT_EQ(m.record.truthComponents, 1);
}

// *** EVERY DETECTION CLAIM BELOW WAS SCORED BY `cru-sol-retrocheck` ON
// *** 2026-09-01 AGAINST TWO KNOWN-BAD PATCHES USED AS FAULT INJECTORS, AND
// *** NONE OF THE FOUR CAUGHT ANYTHING `tunnel.none.quarter` DID NOT. ***
//
// The injectors were the refuted inside/outside winding split (2182 ok of 2690
// against a 2272 baseline) and the refuted widened second-end transport. Each
// was applied separately with a rebuild between, because a combined run cannot
// attribute a failure. `tunnel.none.quarter` caught both.
//
// The claims are kept, corrected where measurement contradicted them, because
// two injectors is a small sample and not catching these two is not proof of
// catching nothing. But NONE of them is verified, and a claim nobody has seen
// fire is the same defect as a gate nobody has seen go red
// ([[only-a-non-avoidance-control-can-catch-an-over-broad-repair]]). Read each
// note before citing a control as evidence that a repair is safe.

// UNVERIFIED - caught NEITHER injector. The claim is that this detects a repair
// accepting only contacts whose boundary reaches a rim, since this sheet is
// strictly inside its partner face. Nothing has yet exercised that distinction.
TEST(MoreControls, InteriorSheetAccountsForItsSameFacingCover) {
  ExpectControl({"cover.interior.same", 24, 18, 8, 7, 40.0});
}

// PARTLY VERIFIED, AND NOT AS A DETECTOR. It caught the winding-split injector
// with `m.badDiffering == 0` failing at 2 WHILE THE SOLID REMAINED VALID, which
// is an earlier and clearer accounting diagnostic than a first-raise name - the
// one thing this row adds. It adds no detection power: `tunnel.none.quarter`
// caught that injector too. The specific in-face-only endpoint-loss mechanism
// the claim names - losing an endpoint on a collinear triangulation diagonal at
// the same-facing contact rim - remains unexercised.
TEST(MoreControls, CollinearRimAccountsForItsSameFacingCover) {
  ExpectControl({"cover.rim.collinear", 24, 20, 14, 0, 15.5});
}

// CLAIM CORRECTED - the original wording was too broad and measurement refuted
// half of it. It said this detects "a two-face-only or nonzero-step-only
// repair". The second injector DOES change the count-two path and this control
// did not notice, so the two-face-only half is false as written. What survives
// is the geometry, which is real: three nested rung tops are exactly coincident
// and covered by equal labels, so every accounting edge this control exercises
// is zero-step. That makes it a candidate detector for a nonzero-step-only
// repair, and that half is still UNVERIFIED - it caught neither injector.
TEST(MoreControls, MultiSheetFanAccountsForItsSameFacingCover) {
  ExpectControl({"cover.fan.cluster", 48, 84, 0, 22, 0.1468963623046875});
}

// UNVERIFIED AS A DYADIC CLAIM, though it caught both injectors - at the same
// first named assertion as `tunnel.none.quarter` each time, so it duplicated
// rather than added. Its value is the rounded-coordinate half of the corpus:
// the y translation's binary64 thirds are not exactly representable and the
// contact survives them, so a repair that is dyadic-by-accident would show up
// here. Nothing has tested that yet. NOTE that identical first assertions do
// NOT establish identical causes - an assert build reports only the first
// raise.
TEST(MoreControls, RoundedOriginAccountsForItsSameFacingCover) {
  ExpectControl({"cover.rounded.origin", 24, 40, 16, 8, 1.25});
}

}  // namespace
