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

// THE CLIP END ONE ULP FROM ITS SOURCE VERTEX - WHAT IT ACTUALLY IS, AND THE
// MEASUREMENT THAT SAYS IT IS NOT WORTH REPAIRING TODAY (`cru-clipend-ulp`,
// 2026-08-13). This file exists so the next lane does not re-find it.
//
// WHAT `cru-notch-fifth` FOUND, and it is right as far as it goes: on
// `reflex.ell.30` the in-plane clip of source edge `he13`
// `(0.5,0.5,0) -> (2.5,0.5,0)` against the L's bottom triangle `f3` starts at
// `x = 0.50000000000000011`, one ulp from the edge's OWN START VERTEX, so the
// end is filed as a halfedge CROSSING rather than as the edge's endpoint, the
// "the walk's own seed already carries this end" clause in
// `ClipEndLeavesTheSheet` never fires, and a spurious step is charged. Thirteen
// other clips of the same edge reach `(0.5,0.5,0)` EXACTLY and are filed as the
// endpoint (`b3_notch5_dissect_test`, `TheClipEndIsOneUlpFromTheSourceVertex`).
//
// *** IT IS NOT AN EXACT TEST ON A ROUNDED CONSTRUCTION, AND THAT MATTERS
// BECAUSE IT RULES OUT THE OBVIOUS REPAIR. *** The L is built by a boolean and
// its `4/3` corner comes out at `(1.3333333333333335, 1.3333333333333333, 0)`,
// x ONE ULP ABOVE y (`ThePartsConstructedCornerIsOneUlpOffTheDiagonal`). So the
// box corner `(0.5,0.5,0)` is EXACTLY NOT on the L's bottom triangulation seam:
// the orientation is `0.5 * (v2.x - v2.y) = 2^-53`, and an EXACT oracle agrees
// with the shipped code that the clip end is a crossing rather than the vertex.
// There is no structural fact about the input saying otherwise, so "decide the
// clip end against the source vertex structurally" has no exact answer to
// decide with, and a position-equality arm cannot fire (`cru-notch-fifth`
// measured that one too).
//
// *** WHAT IS EXACTLY WRONG IS ONE LEVEL UP: A SEAM HAS TWO SPELLINGS AND THEY
// DISAGREE. *** `InPlaneMeet` measures a point against a face halfedge's line
// from whichever endpoint that halfedge starts at. For the seam
// `v0(0,0,0) -> v2` the two spellings of ONE determinant give
// `2^-53` and EXACTLY `0` - the second cancels, two products of ~1.111 that
// differ in the last bit - so the same point reads STRICTLY OUTSIDE `f3` and ON
// THE SEAM for `f1`, two triangles of one flat sheet
// (`TheTwoSpellingsOfOneSeamDisagree`). That is the defect class this file has
// already repaired twice by choosing one spelling: `EdgeFaceInFacePlane`'s
// lower-indexed face owning the plane, and `InPlaneClipEnd` deciding by a
// comparison instead of an equality.
//
// *** AND THE REPAIR MOVES ZERO POSES, WHICH IS WHY NOTHING IN `src/` CHANGED.
// *** Behind a temporary env gate in the lane's own worktree:
//
//     ha = dot(cross(v - u, a - u), nf);
//     if (ha != 0.0 && dot(cross(u - v, a - v), nf) == 0.0) ha = 0.0;  // hb
//     too
//
// - no key, no index, no `Pair` lookup, no band, no tolerance, and it can only
// turn a nonzero into a zero. IT WORKS ON THE WITNESS: `f3`'s clip end becomes
// the edge's own vertex, exactly as the other thirteen are, and
// `reflex.ell.30`'s failure MOVES from `kEdgeWalkArrives` to
// `kFacePairSegmentParity` - so it is not a dead switch. **It moves 0 of the
// 1,657 committed poses in either direction, in RELEASE and in DEBUG+ASSERT
// both**, and the one test it does move is `DistinctPointsOneUlpApartKeep
// DistinctPositions`'s population pin (`nearPairs` 108 -> 103; `collapsed`
// stays 0, so the claim itself is untouched). One pose, two bugs, again.
//
// SO THE STANDING RECORD IS: cause six is REAL, EXACT, dissected to the
// determinant, and its repair is worth nothing on its own today. It belongs
// with whatever closes `kFacePairSegmentParity` on this pose.
//
// The whole measurement is in
// `.claude/lane-reports/cru-clipend-ulp-notebook.md`.

#include <cmath>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;
namespace la = linalg;

const b3pose::Pose* Find(const std::string& name) {
  static const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// The halfedge whose two source vertices are exactly `a` and `b`, or -1.
/// Exact binary64 - a position key, so it names the same halfedge whatever the
/// numbering is.
int FindHalfedge(const Impl& in, const vec3& a, const vec3& b) {
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    if (in.vertPos_[in.halfedge_.Start(h)] == a &&
        in.vertPos_[in.halfedge_.End(h)] == b)
      return static_cast<int>(h);
  return -1;
}

/// The face whose three corners are exactly these three, in any rotation, or
/// -1. Face indices move with any rebuild of the mesh, so the fixture names
/// faces by geometry ([[a `file:line` in a brief is stale until you grep it]],
/// the same hazard one level down).
int FindFace(const Impl& in, const vec3& p0, const vec3& p1, const vec3& p2) {
  for (size_t f = 0; f < in.NumTri(); ++f)
    for (const int r : {0, 1, 2})
      if (in.vertPos_[in.halfedge_.Start(3 * f + r)] == p0 &&
          in.vertPos_[in.halfedge_.Start(3 * f + (r + 1) % 3)] == p1 &&
          in.vertPos_[in.halfedge_.Start(3 * f + (r + 2) % 3)] == p2)
        return static_cast<int>(f);
  return -1;
}

/// `InPlaneMeet`'s own height of `p` over halfedge `g`'s line, in `face`'s
/// plane - THE SPELLING THE SHIPPED CLIP USES, restated here rather than
/// reached into, because the finding is that the expression is
/// direction-dependent and a test that could only ask it one way could not see
/// that.
double Height(const Impl& in, int g, const vec3& p, const vec3& nf) {
  const vec3& u = in.vertPos_[in.halfedge_.Start(g)];
  const vec3& v = in.vertPos_[in.halfedge_.End(g)];
  return la::dot(la::cross(v - u, p - u), nf);
}

/// The SAME determinant measured from the halfedge's other endpoint. In exact
/// arithmetic this is `-Height`; in binary64 it is a second evaluation graph.
double HeightReversed(const Impl& in, int g, const vec3& p, const vec3& nf) {
  const vec3& u = in.vertPos_[in.halfedge_.Start(g)];
  const vec3& v = in.vertPos_[in.halfedge_.End(g)];
  return la::dot(la::cross(u - v, p - v), nf);
}

vec3 SourceNormal(const Impl& in, int face) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
  return la::cross(p1 - p0, p2 - p0);
}

// THE FIXTURE'S OWN COORDINATES, named once. `reflex.ell.30`'s part is an L
// whose bottom face at `z = 0` is triangulated across the seam `kOrigin ->
// kCorner`; the box's bottom rim edge runs from `kBoxCorner` in `+x`.
const vec3 kOrigin(0.0, 0.0, 0.0);
const vec3 kCorner(1.3333333333333335, 1.3333333333333333, 0.0);
const vec3 kFar(2.0, 0.0, 0.0);
const vec3 kTall(0.0, 4.0, 0.0);
const vec3 kBoxCorner(0.5, 0.5, 0.0);
const vec3 kBoxFar(2.5, 0.5, 0.0);
}  // namespace

// THE INPUT FACT THE WHOLE THING RESTS ON. It is a property of the POSE, not of
// the operator, so it cannot rot with a change to `src/`.
//
// WHAT WOULD FAIL IT: a `reflex.ell` part whose `4/3` corner came out with x
// and y bit-equal - which is what a hand-written dyadic fixture would give, and
// exactly why this pose is worth keeping. Then the box corner WOULD be exactly
// on the seam, both spellings would read zero, and there would be no defect
// here at all.
TEST(ClipEndUlp, ThePartsConstructedCornerIsOneUlpOffTheDiagonal) {
  const Impl in = b3pose::PoseInput(*Find("reflex.ell.30"));
  ASSERT_NE(FindHalfedge(in, kOrigin, kCorner), -1)
      << "the L's bottom seam, named by position";
  EXPECT_NE(kCorner.x, kCorner.y);
  EXPECT_EQ(kCorner.x, std::nextafter(kCorner.y, 2.0)) << "exactly one ulp";
  // The exact orientation of the box corner against the seam through the
  // origin: `0.5 * (x - y)`, one operation on two exact halves, so this line is
  // the exact value and not a rounded one.
  EXPECT_EQ(0.5 * (kCorner.x - kCorner.y), std::ldexp(1.0, -53));
  // SO THE POINT IS EXACTLY NOT ON THE SEAM. An exact oracle files this clip
  // end as a crossing too; the repair cannot come from asking a sharper
  // question about the input.
  EXPECT_NE(0.5 * (kCorner.x - kCorner.y), 0.0);
}

// THE DEFECT ITSELF: ONE UNDIRECTED SEAM, TWO SPELLINGS, TWO ANSWERS.
//
// WHAT WOULD FAIL IT: an `InPlaneMeet` that measured a point against a
// halfedge's line from a canonical end of that line, or that combined both
// ends. Either makes the two readings agree and reds the `NE` below - which is
// the point of writing it as `NE` rather than pinning the two values.
TEST(ClipEndUlp, TheTwoSpellingsOfOneSeamDisagree) {
  const Impl in = b3pose::PoseInput(*Find("reflex.ell.30"));
  const int lower = FindFace(in, kOrigin, kCorner, kFar);
  const int upper = FindFace(in, kOrigin, kTall, kCorner);
  ASSERT_NE(lower, -1) << "the L's bottom triangle on the box's side";
  ASSERT_NE(upper, -1) << "the other half of the same flat sheet";
  const int seam = FindHalfedge(in, kOrigin, kCorner);
  const int back = FindHalfedge(in, kCorner, kOrigin);
  ASSERT_NE(seam, -1);
  ASSERT_NE(back, -1);
  EXPECT_EQ(in.halfedge_.Pair(seam), back) << "one undirected edge";

  const vec3 nf = SourceNormal(in, lower);
  const double fromOrigin = Height(in, seam, kBoxCorner, nf);
  const double fromCorner = Height(in, back, kBoxCorner, nf);
  // ONE DETERMINANT, TWO GRAPHS. Exactly these are negatives of each other.
  EXPECT_NE(fromOrigin, -fromCorner);
  EXPECT_NE(fromOrigin, 0.0) << "the spelling from the origin is the exact one";
  EXPECT_EQ(fromCorner, 0.0) << "the spelling from the far corner CANCELS";
  // The reversed reading of one halfedge is the forward reading of its pair,
  // which is why no `Pair` lookup is needed to ask both.
  EXPECT_EQ(HeightReversed(in, seam, kBoxCorner, nf), fromCorner);

  // AND THE CONTROL, so the fixture is not uniformly degenerate in the field it
  // distinguishes ([[a-degenerate-fixture-cannot-see-its-defect-class]]): the
  // same face's OTHER two halfedges are measured both ways and agree.
  for (const auto& ends :
       std::vector<std::pair<vec3, vec3>>{{kCorner, kFar}, {kFar, kOrigin}}) {
    const int g = FindHalfedge(in, ends.first, ends.second);
    ASSERT_NE(g, -1);
    const double one = Height(in, g, kBoxCorner, nf);
    const double two = HeightReversed(in, g, kBoxCorner, nf);
    EXPECT_NE(one, 0.0);
    EXPECT_NE(two, 0.0);
    EXPECT_LT(one * two, 0.0) << "opposite signs, as one determinant demands";
  }
}

// WHAT THE DISAGREEMENT COSTS THE ARRANGEMENT, ASKED THROUGH THE SHIPPED CLIP.
// The box's rim edge enters the L's bottom sheet at its own start vertex; the
// two triangles of that one flat sheet answer differently, and NEITHER of them
// says "the edge starts here".
//
// WHAT WOULD FAIL IT: the seam repair above (`f3`'s end becomes `vert >= 0`),
// or any change that gave `f1` a clip. A pose where the corner were exactly on
// the seam would fail it at the `ASSERT_NE` for `crossed`, not silently pass.
TEST(ClipEndUlp, OneFlatSheetGivesTheSameEndTwoAnswers) {
  const Impl in = b3pose::PoseInput(*Find("reflex.ell.30"));
  const int edge = FindHalfedge(in, kBoxCorner, kBoxFar);
  ASSERT_NE(edge, -1) << "the box's bottom rim edge at y = 0.5";
  const int lower = FindFace(in, kOrigin, kCorner, kFar);
  const int upper = FindFace(in, kOrigin, kTall, kCorner);
  ASSERT_NE(lower, -1);
  ASSERT_NE(upper, -1);

  const manifold::InPlaneSegment low = manifold::InPlaneMeet(in, edge, lower);
  const manifold::InPlaneSegment high = manifold::InPlaneMeet(in, edge, upper);

  // THE TRIANGLE THE EDGE RUNS INTO NAMES THE STORED VERTEX, AND UNTIL
  // 2026-09-03 IT DID NOT. This block asserted the defect - `vert[0] == -1`,
  // a `crossed[0]` halfedge, and a position one ulp along - under a comment
  // saying the start was "filed as a crossing, not as the edge's end". All
  // four statements turned over together when `cru-claude-clipcorner` used
  // `InPlaneClipEndIsSourceVertex` to name the corner rather than rebuild it,
  // so these are the old assertions inverted rather than new ones invented to
  // fit: `vert[0]` -1 -> a real index, `crossed[0]` a halfedge -> none, and
  // `pos[0]` `nextafter(0.5)` -> exactly `0.5`.
  //
  // ASSERTED STRUCTURALLY RATHER THAN BY INDEX. The vertex number is not the
  // claim; that the named vertex IS the box corner is.
  ASSERT_TRUE(low.ok);
  ASSERT_GE(low.vert[0], 0) << "the edge's end names a stored source vertex";
  EXPECT_EQ(in.vertPos_[low.vert[0]], kBoxCorner);
  EXPECT_EQ(low.crossed[0], -1) << "a named vertex crosses no halfedge";
  EXPECT_EQ(low.pos[0], kBoxCorner);

  // THE OTHER HALF OF THE SAME SHEET reads the start as ON the seam and the
  // edge as leaving across it, so its clip is EMPTY - the sliver of the edge
  // that exactly lies in this triangle (length ~8e-17) is below the arithmetic
  // and is lost. So no clip anywhere on this sheet begins at the vertex.
  EXPECT_FALSE(high.ok);
}
