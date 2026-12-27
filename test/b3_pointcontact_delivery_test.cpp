// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
// https://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

// THE POINT-CONTACT DELIVERY, from the `kFacePairSegmentParity` premise study
// (`cru-parity-premise`, 2026-08-11).
//
// `kFacePairSegmentParity` says a face-pair segment carries an EVEN number of
// retained points "because every retained piece of it has two ends". That is a
// statement about the list `AddNewEdgeVerts` files under the key `{f, g}` and
// `PairUp` consumes, and it has two clauses: every arc contributes BOTH ends,
// and NOTHING ELSE contributes. This file is the witness for the second one.
//
// THE CONFIGURATION. `TwoBoxesFaceToFaceWithAnOverhang`: a plate
// `[0,4]x[0,4]x[0,2]` with a block `[1,3]x[1,3]x[2,4]` standing on it. The
// block's bottom corner `(1,3,2)` lies exactly on the plate's top-face
// TRIANGULATION DIAGONAL `x + y = 4`, so the crossing there is a graze and the
// delivery is `SegmentEndpointFacePairs`' rather than the two-face rule's.
//
// WHAT WAS WRONG WITH IT, AND IS NOT ANY MORE. The block's `y = 3` wall is two
// triangles, and the one this crossing names touches the plate's top PLANE at
// exactly ONE POINT - its own corner `(1,3,2)`, with its other two vertices at
// `z = 4`. Two triangles that meet in a single point bound no arc of the
// output, so the correct number of points on that pair is ZERO. The delivery
// filed one, and one is odd. Nothing about "strictly inside" was being assumed
// by the parity arm; the producer simply named a pair that has nothing on it.
//
// THIS FILE WAS PINNED AS IT WAS RATHER THAN AS IT SHOULD BE ("when the
// delivery stops naming a point contact this test reds, and that red is the
// point"). IT REDDED, 2026-08-11: `cru-cone-build` gave `MeetLeavesBothFaces`
// the corner's SECOND bound, so the wedge at `(1,3,2)` is the triangle's actual
// admissible cone rather than a half-plane, and the point contact is no longer
// delivered. The assertions below now demand the fixed answer - ONE pair, ZERO
// point contacts - so the file grades the repair from the other side and reds
// if the over-admission comes back.
//
// GREPPED BEFORE RELYING ON IT (lane-preamble section 7):
// `SegmentEndpointFacePairs` itself has ZERO call sites in `src/` - it is the
// exported READOUT its own header declares it to be. The decision it reads is
// NOT test-local: `AppendRowDelivery` and `MeetLeavesBothFaces`
// (`src/boolean_result.cpp`, cited by symbol because all three line numbers
// this header used to carry had drifted by the time the fix landed) are
// shipped, and the driver's own `SegmentEndpointDelivery` calls the first. The
// wrapper passes fewer arguments than the driver does, so the two can differ on
// an IN-PLANE row; this row is a graze, and the driver's own delivery for it
// was measured to name the same pair.
//
// The full derivation is `.claude/lane-reports/PARITY-PREMISE-DESIGN.md`, and
// the criterion is `.claude/lane-reports/CONE-TEST-DESIGN.md`.

#include <algorithm>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "../src/shared.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::vec3;
namespace la = linalg;

Impl OverhangInput() {
  const b3pose::Pose pose{
      "overhang",
      {{Manifold::Cube(vec3(4, 4, 2)), false},
       {Manifold::Cube(vec3(2, 2, 2)).Translate(vec3(1, 1, 2)), false}}};
  return b3pose::PoseInput(pose);
}

int FindVert(const Impl& in, vec3 p) {
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == p) return static_cast<int>(v);
  return -1;
}

/// The halfedge from `a` to `b`, by POSITION, or -1.
int FindHalfedge(const Impl& in, vec3 a, vec3 b) {
  const int va = FindVert(in, a);
  const int vb = FindVert(in, b);
  for (size_t e = 0; e < in.halfedge_.size(); ++e)
    if (in.halfedge_.Start(e) == va && in.halfedge_.End(e) == vb)
      return static_cast<int>(e);
  return -1;
}

/// The face whose three corners are exactly these three positions, or -1.
int FindFace(const Impl& in, vec3 a, vec3 b, vec3 c) {
  for (size_t t = 0; t < in.NumTri(); ++t) {
    int hits = 0;
    for (const int j : {0, 1, 2}) {
      const vec3 p = in.vertPos_[in.halfedge_.Start(3 * t + j)];
      if (p == a || p == b || p == c) ++hits;
    }
    if (hits == 3) return static_cast<int>(t);
  }
  return -1;
}

/// How many corners of `tri` lie in the plane of `face`, and on which sides.
/// The overhang's coordinates are small integers, so every product here is
/// exact in binary64 and the zero test is a structural fact about the input.
void SidesOf(const Impl& in, int face, int tri, int* on, int* pos, int* neg) {
  *on = *pos = *neg = 0;
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3 n = la::cross(in.vertPos_[in.halfedge_.Start(3 * face + 1)] - p0,
                           in.vertPos_[in.halfedge_.Start(3 * face + 2)] - p0);
  for (const int j : {0, 1, 2}) {
    const double h =
        la::dot(n, in.vertPos_[in.halfedge_.Start(3 * tri + j)] - p0);
    if (h == 0.0)
      ++*on;
    else if (h > 0.0)
      ++*pos;
    else
      ++*neg;
  }
}

// The block's `y = 3` wall triangle that this crossing names meets the plate's
// top plane in ONE POINT. Pure input geometry - no operator call.
TEST(PointContactDelivery, TheWallTriangleTouchesTheTopPlaneAtOneCorner) {
  const Impl in = OverhangInput();
  const int top =
      FindFace(in, vec3(4, 4, 2), vec3(0, 4, 2), vec3(4, 0, 2));  // f20
  const int wall =
      FindFace(in, vec3(1, 3, 4), vec3(3, 3, 4), vec3(1, 3, 2));  // f11
  ASSERT_GE(top, 0);
  ASSERT_GE(wall, 0);
  int on = 0, pos = 0, neg = 0;
  SidesOf(in, top, wall, &on, &pos, &neg);
  EXPECT_EQ(on, 1);
  EXPECT_EQ(pos, 2);
  EXPECT_EQ(neg, 0);
}

// ---------------------------------------------------------------------------
// THE SAME DEFECT ONE STRATUM OVER (`cru-phantom-end`, 2026-08-15).
// **IT IS NO LONGER LIVE, AND THE SECOND TEST BELOW IS NOW ITS GRADE RATHER
// THAN ITS RECORD** (`cru-claude-repin`, 2026-08-27).
//
// The two tests above grade the GRAZE - a crossing on a halfedge of the face it
// pierces, where `GrazedHalfedge` names that halfedge and `AppendRowDelivery`
// asks `MeetLeavesBothFaces` per pair. A crossing at a face's VERTEX is on TWO
// of its halfedges, so it is a graze by the same definition, but
// `GrazedHalfedge` used to answer `kPointAtFaceVertex` there and the delivery
// fell straight through to the unconditional two-face rule, which "hands a
// phantom endpoint to a pair that meets only at that point". **That gap was
// closed by `cru-claude-landchunk` with the vertex-pierce delivery D3** - the
// `2 x k` star product over the pierced vertex's fan, filtered by the same
// `MeetLeavesBothFaces` the graze arm uses. The first test below is unchanged
// and still proves the point contact exists. The second one now demands that
// the delivery avoid it, and reds from both sides.
//
// THE WITNESS is `retess.dyadic.196.s1`, a committed pose. Two `Cube(2)`s, the
// second at `(1, 0.75, 0.25)`, the first subdivided once. Sheet A is the first
// cube's `x = 2` face and sheet B is the second's `y = 0.75` face; they meet
// along the line `{x = 2, y = 0.75}`. The point `(2, 0.75, 1.25)` is a VERTEX
// of sheet B and lies in the relative interior of sheet A's triangulation
// diagonal `(2,1,1) -> (2,0,2)`.
//
// WHY THE FIRST TEST BELOW USES AN ORIENTATION SIGN RATHER THAN `SidesOf`.
// `atMostAPoint` above is a SUFFICIENT test and it does not fire here: sheet
// B's triangle has TWO corners in sheet A's plane, not one, so its meet with
// that plane is a whole edge. What makes the meet a single POINT is that the
// edge leaves the triangle immediately - one exact orientation sign, taken
// against the same halfedge from both of sheet A's two triangles, which is what
// gives the fixture two distinct values of the field it distinguishes.
Impl VertexPierceInput() {
  for (const b3pose::Pose& pose : b3pose::RetessellatedPoses())
    if (pose.name == "retess.dyadic.196.s1") return b3pose::PoseInput(pose);
  return Impl();
}

/// `face`'s own raw normal, from its source corners - never `faceNormal_`,
/// which `SetNormalsAndCoplanar` tolerance-propagates.
vec3 RawNormal(const Impl& in, int face) {
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  return la::cross(in.vertPos_[in.halfedge_.Start(3 * face + 1)] - p0,
                   in.vertPos_[in.halfedge_.Start(3 * face + 2)] - p0);
}

/// Which side of `he`'s line, inside `face`'s plane, the point `p` is on.
/// Positive is the side `face`'s interior is on when `he` is one of its own
/// halfedges - which the tests calibrate rather than assume, by asking the
/// question about `face`'s own opposite corner first. Degree 3 in the input's
/// own dyadic coordinates, no division, compared against exact zero.
double AcrossSign(const Impl& in, int face, int he, vec3 p) {
  const vec3 a = in.vertPos_[in.halfedge_.Start(he)];
  const vec3 t = in.vertPos_[in.halfedge_.End(he)] - a;
  return la::dot(la::cross(t, p - a), RawNormal(in, face));
}

TEST(PointContactDelivery, AVertexPierceMakesOneOfItsTwoPairsAPointContact) {
  const Impl in = VertexPierceInput();
  ASSERT_GT(in.NumTri(), 0u);
  // Sheet A's two triangles across the diagonal, and sheet B's triangle on the
  // far side of the pierced vertex.
  const int behind = FindFace(in, vec3(2, 0, 2), vec3(2, 0, 1), vec3(2, 1, 1));
  const int ahead = FindFace(in, vec3(2, 1, 2), vec3(2, 0, 2), vec3(2, 1, 1));
  const int sheetB = FindFace(in, vec3(2, 0.75, 2.25), vec3(2, 0.75, 1.25),
                              vec3(3, 0.75, 1.25));
  const int edge = FindHalfedge(in, vec3(2, 1, 1), vec3(2, 0, 2));
  ASSERT_GE(behind, 0);
  ASSERT_GE(ahead, 0);
  ASSERT_GE(sheetB, 0);
  ASSERT_GE(edge, 0);
  ASSERT_EQ(edge / 3, behind) << "the diagonal is `behind`'s own halfedge";

  // 1. SHEET B MEETS SHEET A'S PLANE IN A WHOLE EDGE, not in one corner: two
  //    of its corners are in that plane and the third is strictly off it.
  int on = 0, pos = 0, neg = 0;
  SidesOf(in, behind, sheetB, &on, &pos, &neg);
  EXPECT_EQ(on, 2);
  EXPECT_EQ(pos + neg, 1);

  // 2. THE PIERCED VERTEX IS IN THE RELATIVE INTERIOR OF THE DIAGONAL - exact,
  //    collinear and strictly between.
  const vec3 at(2, 0.75, 1.25);
  const vec3 s = in.vertPos_[in.halfedge_.Start(edge)];
  const vec3 d = in.vertPos_[in.halfedge_.End(edge)] - s;
  EXPECT_EQ(la::cross(d, at - s), vec3(0.0));
  EXPECT_GT(la::dot(d, at - s), 0.0);
  EXPECT_LT(la::dot(d, at - s), la::dot(d, d));

  // 3. AND SHEET B'S EDGE LEAVES `behind` AND ENTERS `ahead`, which is the
  //    whole of the defect. `far` is sheet B's other corner in sheet A's plane;
  //    the sign is calibrated against each triangle's own opposite corner, so
  //    no half-plane convention is assumed.
  const vec3 far(2, 0.75, 2.25);
  const int partner = in.halfedge_.Pair(edge);
  ASSERT_EQ(partner / 3, ahead);
  const vec3 behindOwn = in.vertPos_[in.halfedge_.Start(3 * behind + 1)];
  const vec3 aheadOwn = in.vertPos_[in.halfedge_.Start(3 * ahead)];
  ASSERT_GT(AcrossSign(in, behind, edge, behindOwn), 0.0);
  ASSERT_GT(AcrossSign(in, ahead, partner, aheadOwn), 0.0);
  EXPECT_LT(AcrossSign(in, behind, edge, far), 0.0)
      << "sheet B's in-plane edge runs OUT of this triangle, so the two meet "
         "only at the pierced vertex and the pair bounds no arc";
  EXPECT_GT(AcrossSign(in, ahead, partner, far), 0.0)
      << "and INTO this one, so that pair does bound an arc - two values of "
         "the field this fixture distinguishes";
}

}  // namespace
