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

// THE FIFTH REFLEX CAUSE, AND A SIXTH BESIDE IT (`cru-notch-fifth`,
// 2026-08-13). Both are in the IN-PLANE run-on step and neither is the
// two-sided winding, so neither is blocked behind it.
//
// WHAT THE IN-PLANE STEP RULE CLAIMS. Where a source edge lies IN a partner
// face's plane, `InPlaneMeet` clips the edge to that TRIANGLE and
// `ClipEndLeavesTheSheet` asks, at each clip end, whether the edge runs onto or
// off the coincident SHEET there. Only an end that leaves the sheet is a
// winding event. The sheet is a union of triangles and the clip is to one of
// them, which is the gap both causes live in.
//
// *** CAUSE FIVE - A CORNER EXIT IS READ AS LEAVING THE SHEET. *** Dissected on
// `reflex.notch.8` (resolves) against `reflex.notch.9` (fails), one step apart
// in `k`, same part, same truth volume 56. At `k = 4` the box's top face
// becomes FLUSH with the part's top face - coincident and SAME-FACING at
// `z = 4` - and that whole coincident sheet appears. Source edge `he32`
// `(2,0.5,4) -> (2,2.5,4)` is the box's top rim; its clip to the part's top
// triangle `(0,0,4)(4,0,4)(2,2,4)` runs from its own start vertex to that
// triangle's APEX `(2,2,4)`. At the apex the edge does not leave the sheet - it
// carries on along the rim of ANOTHER coplanar triangle of the same top face -
// but `ClipEndLeavesTheSheet` asks only the ONE neighbour across the halfedge
// the clip happened to name, whose own clip with this edge has zero length, and
// answers "leaves". The rim there is CONVEX, so `ClipEndLeavesAcrossAReflexRim`
// does not stand it down and a `+1` is charged. `LabelSides` carries it into
// `(2,0.5,4)` as `wMinus = 3` where every other box vertex reads 2, and the
// walk along `he22` - which correctly steps zero from `(0,0.5,4)` - arrives at
// 1 against a label of 2. `kEdgeWalkArrives`.
//
// MEASURED, with the arm behind a temporary env gate in the lane's own
// worktree and reverted before delivery: asking the whole coplanar FAN at that
// corner instead of the single named neighbour zeroes the step and takes
// `wMinus (2,0.5,4)` from 3 to 2. **It moves 0 of 1,657 committed poses and
// loses none**, because `reflex.notch.9` carries a SECOND defect underneath:
// with the step corrected the failure moves to `he36` `(0,0,4) -> (2,2,4)`, the
// part's own top diagonal, whose far end `(2,2,4)` is the notch corner where
// the winding just inside the sheet is 2 in one direction and 1 in another.
// That IS the two-sided winding. One pose, two bugs.
//
// *** CAUSE SIX - A CONSTRUCTED CLIP END ONE ULP FROM THE SOURCE VERTEX IT
// LANDS ON. *** Dissected on `reflex.ell.30`. Source edge `he13`
// `(0.5,0.5,0) -> (2.5,0.5,0)` lies in the coincident `z = 0` bottom plane; its
// clip to the L's bottom triangle `(0,0,0)(4/3,4/3,0)(2,0,0)` starts where the
// edge meets that triangle's `y = x` halfedge, which IS the edge's own start
// vertex `(0.5,0.5,0)`. `InPlaneMeet` CONSTRUCTS that end by interpolation
// along a line whose direction carries the union's `4/3` vertex, and it comes
// out at `x = 0.50000000000000011` - one ulp high. So the end is filed as a
// halfedge CROSSING (`vert = -1`) rather than as the edge's own endpoint, the
// "the walk's own seed already carries this end" clause never fires, and a
// spurious `-1` is charged. `TheClipEndIsOneUlpFromTheSourceVertex` below pins
// the ulp.
//
// AND IT REFUTES THE STANDING ATTRIBUTION FOR THIS POSE. `reflex.ell.30` has
// long been filed as a `Kernel11` z-mirror tie. The record that actually fails
// today is in the `z = 0` plane on an `x`-`y` line, and the quantity that
// decides it is a one-ulp construction error in a clip endpoint. No z tie
// appears in it. SAMPLE SIZE ONE - this refutes the attribution for this pose
// at this tip and says nothing about any other.
//
// A POSITION-EQUALITY ARM CANNOT FIX CAUSE SIX, AND THE LANE MEASURED THAT
// RATHER THAN ASSUMING IT: comparing the clip end against the source edge's two
// endpoint positions was built, gated and run, and it does not fire - the point
// is one ulp away, which is the whole defect.
//
// The full screening record, the traces and the whole-ledger numbers are in
// `.claude/lane-reports/cru-notch-fifth-notebook.md`. `cru-wplus-build.patch`
// was NOT used anywhere in this lane.

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;

const b3pose::Pose* Find(const std::string& name) {
  static const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// The halfedge whose two source vertices are exactly `a` and `b`, or -1.
/// Exact binary64 on dyadic source coordinates - the poses are on a 1/2 grid.
int FindHalfedge(const Impl& in, const vec3& a, const vec3& b) {
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    if (in.vertPos_[in.halfedge_.Start(h)] == a &&
        in.vertPos_[in.halfedge_.End(h)] == b)
      return static_cast<int>(h);
  return -1;
}
}  // namespace

// THE CANDIDATES, RE-DERIVED AT THIS BASE AND PRINTED rather than taken from a
// brief. `ReflexPoses()` names a pose by `at = 25i + 5j + k` with
// `d = 0.5 (i,j,k)`, and the box is `Cube(2)` translated by `d`, so the box's
// bounding box is `[d, d+2]`. The one-step pairs move only `k`, which is the
// `z` offset. Two decodings in earlier briefs were wrong; these are asserted.
TEST(NotchFifth, TheCandidateDecodingsArePrinted) {
  struct Want {
    const char* name;
    vec3 boxMin;
  };
  for (const Want& w : {
           Want{"reflex.notch.8", vec3(0.0, 0.5, 1.5)},
           Want{"reflex.notch.9", vec3(0.0, 0.5, 2.0)},
           Want{"reflex.notch.13", vec3(0.0, 1.0, 1.5)},
           Want{"reflex.notch.14", vec3(0.0, 1.0, 2.0)},
           Want{"reflex.notch.20", vec3(0.0, 2.0, 0.0)},
           Want{"reflex.notch.21", vec3(0.0, 2.0, 0.5)},
           Want{"reflex.ell.30", vec3(0.5, 0.5, 0.0)},
           Want{"reflex.ell.31", vec3(0.5, 0.5, 0.5)},
           Want{"reflex.mirror.9", vec3(0.0, 0.5, 2.0)},
           Want{"reflex.mirror.23", vec3(0.0, 2.0, 1.5)},
           Want{"reflex.mirror.24", vec3(0.0, 2.0, 2.0)},
       }) {
    const b3pose::Pose* pose = Find(w.name);
    ASSERT_NE(pose, nullptr) << w.name;
    ASSERT_EQ(pose->parts.size(), 2u) << w.name;
    const manifold::Box part = pose->parts[0].shape.BoundingBox();
    const manifold::Box box = pose->parts[1].shape.BoundingBox();
    printf(
        "%-18s part [%g %g %g]..[%g %g %g]  box [%g %g %g]..[%g %g %g]  "
        "truth %.17g\n",
        w.name, part.min.x, part.min.y, part.min.z, part.max.x, part.max.y,
        part.max.z, box.min.x, box.min.y, box.min.z, box.max.x, box.max.y,
        box.max.z, b3pose::TruthSolid(*pose).Volume());
    EXPECT_EQ(box.min, w.boxMin) << w.name;
    EXPECT_EQ(box.max, w.boxMin + vec3(2.0)) << w.name;
  }
  // THE DISSECTION PAIR IS A CLEAN ONE - the truth solid is the SAME volume on
  // both sides of the step, so nothing about the shape separates them. (The
  // `reflex.ell` pairs are NOT clean this way and this says so: `.30`'s truth
  // is 24.5 and `.31`'s is 26.375, because the L is 2 tall in `z` and the box
  // leaves the part across that step.)
  EXPECT_EQ(b3pose::TruthSolid(*Find("reflex.notch.8")).Volume(), 56.0);
  EXPECT_EQ(b3pose::TruthSolid(*Find("reflex.notch.9")).Volume(), 56.0);
  EXPECT_EQ(b3pose::TruthSolid(*Find("reflex.ell.30")).Volume(), 24.5);
  EXPECT_EQ(b3pose::TruthSolid(*Find("reflex.ell.31")).Volume(), 26.375);
}

// THE SCREEN, PINNED BY ASSERTION NAME, because a pass/fail bit cannot say that
// a pose moved from one cause to another. Only an assert build reads the name.
TEST(NotchFifth, TheScreenIsPinnedByAssertionName) {
  struct Want {
    const char* name;
    const char* assertion;  // nullptr means it must resolve
    double volume;
  };
  for (const Want& w : {
           Want{"reflex.notch.8", nullptr, 56.0},
           // CAUSE FIVE, dissected against `.8` above.
           Want{"reflex.notch.9", "kEdgeWalkArrives", 0.0},
           Want{"reflex.notch.13", nullptr, 56.0},
           Want{"reflex.notch.14", "kEdgeWalkArrives", 0.0},
           Want{"reflex.notch.20", nullptr, 56.0},
           Want{"reflex.notch.21", "kEdgeWalkArrives", 0.0},
           // CAUSE SIX, dissected below.
           Want{"reflex.ell.30", "kEdgeWalkArrives", 0.0},
           Want{"reflex.ell.31", nullptr, 26.375},
           // A DIFFERENT ASSERTION, in the list so this fixture is not
           // uniformly degenerate in the field it distinguishes.
           Want{"reflex.ell.35", "kFacePairSegmentParity", 0.0},
           Want{"reflex.mirror.9", "kEdgeWalkArrives", 0.0},
           Want{"reflex.mirror.23", "kEdgeWalkArrives", 0.0},
           Want{"reflex.mirror.24", nullptr, 56.0},
           // MOVED 2026-08-14 (`cru-overhang-tile`), then AGAIN the same day
           // (`52a9fe81`, both ends of an in-plane clip cut the source edge)
           // to `kFacePairSegmentParity`. THIS IS FORWARD, NOT SIDEWAYS.
           // Measured in RELEASE, where both parity loops complete rather than
           // throwing at the first raise, that change removes 42 odd source
           // edges across 21 poses and ADDS NOTHING - so the face-pair failure
           // here was live underneath the whole time; it did not appear, it
           // was UNCOVERED. `NotchThird`'s copy of this row carries the same
           // note, and `RemoveOverlaps3.BothEndsOfAnInPlaneClipCutTheSource
           // Edge` reads the odd lists directly off the `ParityTally`
           // out-parameter, which is what makes the distinction checkable
           // rather than merely argued.
           //
           // THIS ROW WAS RED IN A DEBUG+ASSERT BUILD FROM `52a9fe81` UNTIL
           // NOW, and `NotchThird`'s was too. Both were graded green by a full
           // RELEASE suite, where `raisedAt` is empty and every row of this
           // screen is vacuous. A screen pinned by assertion NAME cannot be
           // graded in the build that has no name.
           // RE-PINNED 2026-08-15 (`cru-bothends-land`): it RESOLVES, at
           // `60.499999999999993` against a truth of `60.499999999999993`,
           // symmetric difference 0, one component, genus 0. Its point-
           // reflection twin `reflex.notch.94` already resolved, so this is
           // the twin closing on the failing side rather than on the passing
           // one - which is the direction `ReflexStep` asks for by name.
           Want{"reflex.mirror.30", nullptr, 60.499999999999993},
       }) {
    const b3pose::Pose* pose = Find(w.name);
    ASSERT_NE(pose, nullptr) << w.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    printf("%-18s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", w.name,
           rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
           rec.raisedAt.c_str());
    if (w.assertion == nullptr) {
      EXPECT_TRUE(rec.resolved) << w.name;
      EXPECT_EQ(rec.volume, w.volume) << w.name;
      EXPECT_EQ(rec.raisedAt, "") << w.name;
    } else {
      EXPECT_FALSE(rec.resolved) << w.name;
      if (rec.Raised()) {
        EXPECT_NE(rec.raisedAt.find(w.assertion), std::string::npos)
            << w.name << " " << rec.raisedAt;
      }
    }
  }
}

// THE FIRST DIVERGENCE OF THE PAIR, CHECKED ON THE INPUT. The one step in `k`
// makes the box's TOP face flush with the part's top face at `z = 4`.
//
// AND THE DISCRIMINATOR IS THAT FLUSH TOP AND NOT COINCIDENCE AS SUCH, WHICH
// THE FIXTURE FOUND OUT THE HARD WAY. `reflex.notch.8` ALSO carries a
// coincident SAME-FACING sheet - the box's `x = 0` face is flush with the
// part's - and it resolves. So "has a same-facing coincident sheet" separates
// nothing here; what `.9` adds is a coincident sheet whose rim runs into the
// part's own REFLEX notch corner `(2,2,4)`, and that is where cause five bites.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if `.8`'s box top were also at
// `z = 4`, the step would not introduce the sheet and cause five would be
// somewhere else.
TEST(NotchFifth, OnlyTheFailingPoseCarriesAFlushTop) {
  const b3pose::Pose* g = Find("reflex.notch.8");
  const b3pose::Pose* b = Find("reflex.notch.9");
  ASSERT_NE(g, nullptr);
  ASSERT_NE(b, nullptr);
  EXPECT_EQ(g->parts[0].shape.BoundingBox().max.z, 4.0);
  EXPECT_EQ(g->parts[1].shape.BoundingBox().max.z, 3.5) << "no flush top";
  EXPECT_EQ(b->parts[0].shape.BoundingBox().max.z, 4.0);
  EXPECT_EQ(b->parts[1].shape.BoundingBox().max.z, 4.0) << "flush top";
  const Impl good = b3pose::PoseInput(*g);
  const Impl bad = b3pose::PoseInput(*b);
  // BOTH carry a same-facing coincident sheet, which is the point of this row.
  EXPECT_TRUE(manifold::HasCoplanarOverlap(good, manifold::SheetFacing::kSame));
  EXPECT_TRUE(manifold::HasCoplanarOverlap(bad, manifold::SheetFacing::kSame));
  // AND THE BOX'S TOP RIM VERTEX THE LABEL GOES WRONG AT IS A REAL VERTEX OF
  // THE INPUT, sitting in the strict interior of the part's top face.
  EXPECT_NE(FindHalfedge(bad, vec3(2.0, 0.5, 4.0), vec3(2.0, 2.5, 4.0)), -1)
      << "he32, the box's top rim edge at x = 2";
  EXPECT_NE(FindHalfedge(bad, vec3(0.0, 0.5, 4.0), vec3(2.0, 0.5, 4.0)), -1)
      << "he22, the box's top rim edge at y = 0.5 - the edge whose walk fails";
}

// THE LABEL THAT GOES WRONG IS WRONG AGAINST THE INPUT'S OWN WINDING, not
// against an opinion. `LabelSides` writes `wMinus = 3` at `(2,0.5,4)` while
// every other box top vertex reads 2; the material just inside the box there is
// covered by the box and the part and by nothing else.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if a third sheet really did
// cover that corner the query would read 3 and `wMinus = 3` would be right.
TEST(NotchFifth, TheWindingJustInsideTheBoxCornerIsTwo) {
  const Impl bad = b3pose::PoseInput(*Find("reflex.notch.9"));
  const double e = 0.0625;  // 2^-4, exact, far wider than any tolerance.
  // Just inside the box at each of the two top rim corners of the failing
  // edge: `x` and `y` inward, `z` below the flush top.
  const vec3 q[2] = {vec3(0.0 + e, 0.5 + e, 4.0 - e),
                     vec3(2.0 - e, 0.5 + e, 4.0 - e)};
  const manifold::Vec<int> w =
      bad.PointWinding(manifold::VecView<const vec3>(q, 2));
  printf("winding just inside (0,0.5,4)=%d  (2,0.5,4)=%d\n", w[0], w[1]);
  EXPECT_EQ(w[0], 2);
  EXPECT_EQ(w[1], 2) << "the operator labels this corner wMinus = 3";
}

// CAUSE SIX, PINNED AT THE ULP. `InPlaneMeet` is the shipped clip
// (`src/boolean3.h`), so this reads the operator's own answer and does not
// re-derive it. The source edge's start vertex is exactly `(0.5,0.5,0)`; the
// clip end that lands on it is `0.50000000000000011`.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the clip end were exact, the
// `EXPECT_NE` below would red and cause six would not exist - the "the edge
// ends here" clause would already have fired and no step would be charged.
//
// IT PINS TODAY'S FLOATING POINT ON PURPOSE. If the construction ever lands
// exactly on the vertex this row REDS, and the right response is to delete it,
// not to repair it.
TEST(NotchFifth, TheClipEndIsOneUlpFromTheSourceVertex) {
  const Impl in = b3pose::PoseInput(*Find("reflex.ell.30"));
  const vec3 start(0.5, 0.5, 0.0);
  const int he = FindHalfedge(in, start, vec3(2.5, 0.5, 0.0));
  ASSERT_NE(he, -1) << "he13, the box's bottom rim edge at y = 0.5";
  ASSERT_EQ(in.vertPos_[in.halfedge_.Start(he)], start);

  // EVERY CLIP OF THIS EDGE THAT REACHES ITS OWN START VERTEX, asked through
  // the shipped clip rather than at a hard-coded face index, which moves. The
  // finding is that the SAME geometric point is filed BOTH WAYS depending on
  // which partner triangle constructed it.
  int exact = 0;
  int offByAnUlp = 0;
  double worst = 0.0;
  for (size_t f = 0; f < in.NumTri(); ++f) {
    const manifold::InPlaneSegment s =
        manifold::InPlaneMeet(in, he, static_cast<int>(f));
    if (!s.ok) continue;
    for (const int end : {0, 1}) {
      if (s.pos[end].z != 0.0 || s.pos[end].y != 0.5) continue;
      const double d = std::abs(s.pos[end].x - 0.5);
      if (d > 1e-12) continue;
      printf("face %3zu clip end %d = (%.17g,%.17g,%.17g) vert=%d crossed=%d\n",
             f, end, s.pos[end].x, s.pos[end].y, s.pos[end].z, s.vert[end],
             s.crossed[end]);
      if (d == 0.0) {
        ++exact;
        EXPECT_GE(s.vert[end], 0) << "an exact hit is filed as the edge's end";
      } else {
        ++offByAnUlp;
        worst = std::max(worst, d);
        // THE DEFECT IN ONE LINE: the end coincides with the source edge's own
        // vertex geometrically, is one ulp away numerically, and is therefore
        // filed as a halfedge CROSSING rather than as the edge's own endpoint -
        // so the "the walk's own seed already carries this end" clause in
        // `ClipEndLeavesTheSheet` never fires and a step is charged.
        EXPECT_EQ(s.vert[end], -1);
        EXPECT_GE(s.crossed[end], 0);
      }
    }
  }
  printf("clip ends at (0.5,0.5,0): %d exact, %d off by up to %.17g\n", exact,
         offByAnUlp, worst);
  EXPECT_GT(exact, 0) << "some clip does reach the vertex exactly";
  EXPECT_GT(offByAnUlp, 0)
      << "no clip end misses (0.5,0.5,0) by an ulp any more - cause six is "
         "CLOSED and this row should be DELETED, not repaired";
  EXPECT_LT(worst, 1e-15) << "an ulp, not a real distance";
}

// LANE SCAFFOLDING - runs ONE pose named by `B3_POSE`, so a temporary trace in
// the operator prints one pose's list and not the whole arm's.
TEST(NotchFifth, OnePose) {
  const char* want = getenv("B3_POSE");
  if (want == nullptr) GTEST_SKIP();
  const b3pose::Pose* pose = Find(want);
  ASSERT_NE(pose, nullptr) << want;
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  printf("%-18s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", want,
         rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
         rec.raisedAt.c_str());
}
