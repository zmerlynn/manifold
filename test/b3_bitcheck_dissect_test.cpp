// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

// THE REMAINING PLACES THAT ASKED "IS THIS POINT THAT INPUT VERTEX?" BY BITS
// (`cru-claude-bitcheck`, 2026-10-14, after the owner ruled a third time that
// bit-equality between a COMPUTED point and a STORED vertex is a snap).
//
// Each fixture below puts a computed point on a stored vertex's bits where the
// INPUT says the point is somewhere else, and checks that the input's answer
// is the one the operator acts on. "The input says" is graded EXACTLY here,
// test-side, in integer arithmetic on the stored binary64 coordinates - never
// with a rounded predicate, so the grader cannot share the defect it grades.

#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "../src/shared.h"
#include "b3_pose_families.h"
#include "b3_sample_poses.h"
#include "gtest/gtest.h"
#include "samples.h"

namespace {

using manifold::Manifold;
using manifold::vec3;
using Impl = Manifold::Impl;

// AN IN-PLANE ROW IS ONE PIERCE OF THE MOVED FACE, AND THE ONE-POINT PASS MUST
// LEAVE IT ALONE (`cru-claude-bitclose`, restated by `cru-claude-landmove`
// 2026-10-24).
//
// WHY IT MATTERS. A row whose source edge lies in its face's plane in the INPUT
// has no one point of "this edge and that plane" to share. Under the one-mesh
// move the kernels decide it on the MOVED configuration, where the edge's ends
// lie strictly on opposite sides of the moved face, so the row is one
// transversal pierce: `|x12| == 1` and a finite `v12`. That is the statement
// the restated debug oracle in `RemoveOverlaps3D` checks on the producer's
// list. `OnePointPerEdgeAndPlane` then rewrites `v12` across a union of rows
// that share an edge and a plane. It used to join in-plane rows to transverse
// ones by the DIRECTION test alone, a different rounding chain from the
// endpoint heights that make a row in-plane, and on `frame.self` it overwrote
// four in-plane rows' points with another face's crossing. The scope
// `EdgeInFacePlane(in, edge, fp) || EdgeInFacePlane(in, edge, fq)` keeps every
// in-plane row out of every class.
//
// THE PROPERTY, checked AFTER the pass: every row whose edge lies in its face's
// plane (`SegmentInTrianglePlane` on the stored corners, the predicate the
// scope reads) carries the producer's point bit for bit, `|x12| == 1`, and a
// finite `v12`. The old statement, that the point is a copy of one of
// `InPlaneMeet`'s two clip ends, was a rule of the deleted in-plane block and
// no longer holds.
//
// THE POSE IS `gyroid.self`, where the restated oracle is known to see in-plane
// rows: MEASURED at this lane's tip, 5 of them, all one moved pierce, all left
// alone. `frame.self`, the pose where the union used to break in-plane rows,
// now produces NO in-plane row (the move turns none of its in-plane pairs into
// a pierce), so it can no longer witness anything here and was dropped.
//
// WHAT THIS TEST CANNOT SEE, said rather than hidden: on `gyroid.self` the
// one-point pass rewrites NO point at all (measured 0, printed below), so the
// scope that keeps in-plane rows out of the union is never asked to exclude
// anything. The scope is live code with no pose here that exercises it. The
// claim this test grades is the weaker one: after the pass, the in-plane rows
// are still the producer's moved pierces.
TEST(BitCheck, AnInPlaneRowIsOneMovedPierceAfterTheOnePointPass) {
  const Manifold gyroid = manifold::GyroidModule(20, 10);
  const std::vector<b3pose::Pose> poses = {
      b3pose::SelfPose("gyroid.self", gyroid, gyroid.Translate(vec3(5, 0, 0)))};
  int inPlaneTotal = 0, rewrittenTotal = 0;
  for (const b3pose::Pose& pose : poses) {
    const Impl in = b3pose::PoseInput(pose);
    const manifold::Intersections produced = manifold::SelfIntersect12(in);
    const manifold::Intersections selfX =
        manifold::OnePointPerEdgeAndPlane(in, produced);
    ASSERT_EQ(selfX.p1q2.size(), produced.p1q2.size()) << pose.name;

    int inPlane = 0, broken = 0, rewritten = 0;
    for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
      const int edge = selfX.p1q2[k][0];
      const int face = selfX.p1q2[k][1];
      if (selfX.v12[k] != produced.v12[k]) ++rewritten;
      if (!manifold::SegmentInTrianglePlane(
              in.vertPos_[in.halfedge_.Start(edge)],
              in.vertPos_[in.halfedge_.End(edge)],
              in.vertPos_[in.halfedge_.Start(3 * face)],
              in.vertPos_[in.halfedge_.Start(3 * face + 1)],
              in.vertPos_[in.halfedge_.Start(3 * face + 2)]))
        continue;
      ++inPlane;
      const vec3 v = selfX.v12[k];
      const bool pierce = std::abs(selfX.x12[k]) == 1 && std::isfinite(v.x) &&
                          std::isfinite(v.y) && std::isfinite(v.z);
      if (v != produced.v12[k] || !pierce) {
        ++broken;
        ADD_FAILURE() << pose.name << " row " << k << " (edge " << edge
                      << ", face " << face << ") lies in its face's plane and "
                      << (pierce ? "the one-point pass rewrote its point"
                                 : "is not one pierce of the moved face");
      }
    }
    EXPECT_EQ(broken, 0) << pose.name;
    inPlaneTotal += inPlane;
    rewrittenTotal += rewritten;
    printf(
        "BitCheck %s: %d in-plane rows, %d points rewritten by the one-point "
        "pass\n",
        pose.name.c_str(), inPlane, rewritten);
  }
  // Anti-vacuity on the rows this test grades. The rewrite count is printed
  // per pose and not bounded: it is 0 here, which is the gap named above.
  EXPECT_GT(inPlaneTotal, 0) << "vacuous: no in-plane row on the pose";
}

}  // namespace
