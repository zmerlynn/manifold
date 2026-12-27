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

// THE THIRD REFLEX CAUSE, from the `reflex.notch.26` dissection
// (`cru-notch-third`, 2026-08-13). It is a SECOND INGREDIENT rather than a
// second class: the pose carries the reflex-crease cause `cru-notch-second`
// named AND one more thing, and a fix for the crease alone leaves it failing.
//
// THE PAIR. `reflex.notch.25` resolves at exactly the truth; `reflex.notch.26`
// fails `kSourceEdgeParity`. They differ by ONE STEP in `z`. Both are `Cube(4)`
// minus a `Cube(2)` at `(2,2,2)` - a 4-cube with its FAR corner bitten out,
// reflex corner at `(2,2,2)` - against a unit-2 cube BURIED in it. Truth volume
// is 56, the part's own, in both.
//
// WHAT FAILS. The box's `y = 2` face and the part's `y = 2` notch wall are
// coincident and SAME-FACING in both poses. In `.26` four part edges leaving
// the reflex corner `(2,2,2)` each charge a winding step of `+1`, `LabelSides`
// puts `wMinus = 2` there, the walk's seed derives `wMinus - 1 = 1` for
// an outside that is 0, and `Include` DROPS a corner of the truth solid. The
// receipt is one point left on the BOX's own edge `(2.5,2,0.5) -> (2.5,2,2.5)`,
// delivered by the graze split of the crossing at `(2.5,2,2)`.
//
// WHY IT IS NOT THE CREASE CLASS ON ITS OWN, and this is the whole content of
// the lane. TWO of those four rows are reflex creases - exactly one of the
// edge's own faces lies in the box face's plane, same-facing, `dot = +16`. The
// OTHER TWO are ORDINARY TRANSVERSE rows: `he96 (2,2,2) -> (2,4,4)` and
// `he99 (2,2,2) -> (2,4,2)` leave the corner INTO `y > 2`, both `SourceNormal`
// dots against the box's face are exactly ZERO, and no criterion keyed on the
// count of coplanar own faces can see them. `reflex.notch.11`, re-traced on the
// same build, has no such row - all three of its stepping rows carry a nonzero
// dot.
//
// WHAT KEEPS THOSE TWO STEPPING, dissected to one predicate arm.
// `EdgeEndAtFaceIsNoTransition` zeroes an ordinary row sitting at the source
// edge's own endpoint, and its last line is `return !HalfedgeIsFlat(grazed)`.
// So WHERE ON THE PARTNER FACE THE REFLEX CORNER LANDS decides it:
//
//   * `.25`'s box is `[0.5,2.5] x [0,2] x [0,2]`, its `y = 2` face spans
//     `(x,z)` in `[0.5,2.5] x [0,2]`, and `(2,2,2)` lands on that face's
//     `z = 2` boundary - the box's own `y=2 / z=2` CREASE halfedge. Not flat,
//     the step is zeroed, the pose resolves.
//   * `.26`'s box is `[0.5,2.5] x [0,2] x [0.5,2.5]`, its `y = 2` face spans
//     `[0.5,2.5] x [0.5,2.5]`, and `(2,2,2)` lands in its INTERIOR, on the
//     triangulation diagonal `(2.5,2,2.5) -> (0.5,2,0.5)`. FLAT, the step is
//     kept, the pose fails.
//
// THE FLAT-DIAGONAL ARM IS NOT WRONG - it is `cru-overhang-walk`'s, and
// suppressing it bluntly reds 8 of this operator's 155 tests including its own
// two witnesses. What is measured here is that it needs a SCOPE, and the scope
// is one exact binary64 sign already used all over that site: the endpoint's
// own star already carries a face COINCIDENT AND SAME-FACING with the pierced
// one, so the partner's material lies on this vertex's own material side and
// an edge rising out of the plane crosses nothing. Under that scope all 155
// operator tests stay green.
//
// The screening record, the experiments and the measured worth of each half
// are in `.claude/lane-reports/cru-notch-third-notebook.md`. Note in particular
// that `cru-wplus-build.patch` - the refuted two-sided implementation that
// `cru-notch-second` used to classify poses - MOVES ZERO of the 344 reflex
// poses at this tip, so that classification tool is dead and this lane's screen
// does not rest on it.

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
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

void PrintBox(const char* label, const manifold::Manifold& m) {
  const manifold::Box b = m.BoundingBox();
  printf("  %-6s bbox [%g %g %g] .. [%g %g %g]  vol=%.17g tri=%zu\n", label,
         b.min.x, b.min.y, b.min.z, b.max.x, b.max.y, b.max.z, m.Volume(),
         static_cast<size_t>(m.NumTri()));
}

/// The source vertex at `p`, or -1. The poses are dyadic, so this is an exact
/// comparison and not a tolerance.
int VertAt(const Impl& in, vec3 p) {
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == p) return static_cast<int>(v);
  return -1;
}

/// The un-normalized source normal of triangle `t`, the same cross product the
/// operator's own `SourceNormal` forms (that one is file-local to
/// `boolean_result.cpp`, so this is a test-local spelling of it and NOT a
/// second authority - nothing here feeds the operator).
vec3 TriNormal(const Impl& in, int t) {
  const vec3& a = in.vertPos_[in.halfedge_.Start(3 * t)];
  const vec3& b = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
  const vec3& c = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
  return la::cross(b - a, c - a);
}
}  // namespace

// THE CANDIDATES ARE WHAT THE INDEX SAYS THEY ARE. `ReflexPoses()` names a pose
// by its raw sweep index `at = 25i + 5j + k` with `d = 0.5 (i,j,k)`, and
// `index++` runs BEFORE the non-overlap drop, so the index counts all 125
// offsets. PRINTED here rather than re-derived by a reader, because every claim
// below rests on it.
TEST(NotchThird, TheCandidateDecodingsArePrinted) {
  for (const char* name :
       {"reflex.notch.25", "reflex.notch.26", "reflex.mirror.30",
        "reflex.mirror.31", "reflex.mirror.34", "reflex.mirror.35",
        "reflex.ell.30", "reflex.ell.31", "reflex.ell.35", "reflex.ell.36",
        "reflex.ell.40", "reflex.ell.41"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    printf("%s:\n", name);
    ASSERT_EQ(pose->parts.size(), 2u);
    PrintBox("part", pose->parts[0].shape);
    PrintBox("box", pose->parts[1].shape);
    PrintBox("truth", b3pose::TruthSolid(*pose));
  }
  // THE DISSECTION PAIR, and the one step between them is in `z`.
  const b3pose::Pose* a = Find("reflex.notch.25");
  const b3pose::Pose* b = Find("reflex.notch.26");
  ASSERT_NE(a, nullptr);
  ASSERT_NE(b, nullptr);
  const manifold::Box ab = a->parts[1].shape.BoundingBox();
  const manifold::Box bb = b->parts[1].shape.BoundingBox();
  EXPECT_EQ(ab.min, vec3(0.5, 0, 0));
  EXPECT_EQ(bb.min, vec3(0.5, 0, 0.5));
  EXPECT_EQ(bb.min - ab.min, vec3(0, 0, 0.5));
  // THE BOX IS BURIED IN BOTH, so the truth is the part's own solid either way
  // and neither is a different-shape comparison.
  EXPECT_EQ(a->parts[0].shape.BoundingBox().min, vec3(0, 0, 0));
  EXPECT_EQ(b3pose::TruthSolid(*a).Volume(), 56.0);
  EXPECT_EQ(b3pose::TruthSolid(*b).Volume(), 56.0);
  // THE `ell` ARM'S ONE-STEP PAIR IS A DIFFERENT VARIABLE and a reader must not
  // take it for the same experiment: the part is 2 tall in `z`, so at `k = 0`
  // the box's `z = 0` AND `z = 2` faces are both flush with the part's own, and
  // at `k = 1` the box pokes out of the top - the TRUTH VOLUME MOVES.
  const b3pose::Pose* e0 = Find("reflex.ell.30");
  const b3pose::Pose* e1 = Find("reflex.ell.31");
  ASSERT_NE(e0, nullptr);
  ASSERT_NE(e1, nullptr);
  EXPECT_EQ(b3pose::TruthSolid(*e0).Volume(), 24.5);
  EXPECT_EQ(b3pose::TruthSolid(*e1).Volume(), 26.375);
}

// THE SCREEN, PINNED BY ASSERTION NAME. Which of the brief's candidates stop
// where. The name is the information - the pass/fail bit alone cannot tell a
// fix that moved a pose from one cause to another, and `reflex.notch.26` is
// the ONLY candidate stopping at `kSourceEdgeParity`, which is what picked it.
//
// The volume is read only on the resolved side: an assert build has no emitted
// solid, so this does not pin a number it has not measured.
TEST(NotchThird, TheScreenIsPinnedByAssertionName) {
  struct Want {
    const char* name;
    const char* assertion;  // nullptr means it must resolve
    double volume;
  };
  for (const Want& w : {
           // `.25`, THE CONTROL, STOPPED RESOLVING 2026-08-18 (`998e9592`,
           // `overlap: qualify chart-zero rim delivery repair`) - one of the
           // 21 accepted losses in `.claude/lane-preamble.md` section 8.857.
           // Verified directly at the ledger (`git show
           // 17385243:test/b3_pose_ledger.txt` has `reflex.notch.25 ok`; the
           // regenerated ledger at `d267196e` has `reflex.notch.25 fail`).
           // Declines and republishes the input (Release volume 64) without
           // raising; under `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` it raises
           // `kFacePairSegmentParity` instead, measured directly rather than
           // assumed, `cru-claude-repin3` 2026-08-18.
           // RESOLVES AGAIN 2026-08-22 (`cru-claude-wedgeland`): the
           // same-wedge `atPoint` repair reverses the accepted regression
           // that made `.25` fail `kFacePairSegmentParity`. Exact truth 56,
           // genus 0, one component, symmetric difference 0 - so the pair
           // this file opens with (`.25` resolves, `.26` resolves) reads as
           // its own header paragraph already describes it.
           Want{"reflex.notch.25", nullptr, 56.0},
           // RESOLVES SINCE 2026-08-13 (`cru-crease-land`), at exactly the
           // truth. It was this lane's whole witness and it needed BOTH halves
           // - the star scope on the flat-diagonal arm and the crease arm in
           // the winding step.
           Want{"reflex.notch.26", nullptr, 56.0},
           // MOVED 2026-08-14 (`cru-overhang-tile`): the contact chords at
           // its mutual overhang are retained, so its face-pair lists are
           // even and the source-edge half is what is left.
           // MOVED AGAIN 2026-08-14 (`52a9fe81`, both ends of an in-plane
           // clip cut the source edge) to `kFacePairSegmentParity`. THIS IS
           // FORWARD, NOT SIDEWAYS, and the distinction is the whole reason
           // this file pins by assertion name. Measured in RELEASE, where
           // both parity loops complete rather than throwing at the first
           // raise: that change removes 42 odd source edges across 21 poses
           // and ADDS NOTHING - 0 odd edges added, 0 odd face pairs added or
           // removed. So the face-pair failure here was live underneath the
           // whole time; it did not appear, it was UNCOVERED. An ASSERT build
           // cannot tell those apart, because `DEBUG_ASSERT` throws and
           // `raisedAt` is only ever the FIRST raise.
           // RE-PINNED 2026-08-15 (`cru-bothends-land`): it RESOLVES, at
           // `60.499999999999993` against a truth of `60.499999999999993`,
           // symmetric difference 0, one component, genus 0. Its point-
           // reflection twin `reflex.notch.94` already resolved, so this is
           // the twin closing on the failing side rather than on the passing
           // one - which is the direction `ReflexStep` asks for by name.
           Want{"reflex.mirror.30", nullptr, 60.499999999999993},
           Want{"reflex.mirror.31", nullptr, 59.374999999999993},
           // MOVED 2026-08-13 (`cru-crease-land`) from
           // `kFacePairSegmentParity`. Still fails; the coplanar-partner arm
           // takes it past the parity claim to the walk, which is the pin
           // doing its job - a pass/fail bit could not have said this.
           // RESOLVED later the same day (`cru-interior-land`): its reflex
           // corner lands STRICTLY INSIDE a triangle of the coincident
           // same-facing partner face, the third stratum, and that arm now
           // asks the same star scope as the other two. It publishes the
           // part's own volume 56, which is the truth here because the box is
           // buried. The two moves together are the argument for pinning by
           // ASSERTION NAME rather than by a bit: this row recorded a cause
           // change and then a closure, and neither is visible to pass/fail.
           Want{"reflex.mirror.34", nullptr, 56.0},
           // MOVED 2026-08-14 (`cru-overhang-tile`), then AGAIN the same day
           // (`52a9fe81`) to `kFacePairSegmentParity`, for the reason spelled
           // out at `reflex.mirror.30` above: forward, not sideways.
           // RE-PINNED 2026-08-15 (`cru-bothends-land`): it RESOLVES at 59.
           // NOTE THE VOLUME IS NOT ITS TRUTH TO THE LAST BIT - the truth
           // oracle reads `58.999999999999993` and the operator publishes an
           // exact 59, a difference of about 7e-15 that is the oracle's own
           // rounding across two `Volume()` calls. The ledger grades it
           // `wrong=0` at a symmetric difference of 0, which is the check that
           // does not care; `ReflexStep`'s `truthsAgreeExactly` flag records
           // the same fact about this pair.
           Want{"reflex.mirror.35", nullptr, 59.0},
           Want{"reflex.ell.30", "kEdgeWalkArrives", 0.0},
           Want{"reflex.ell.31", nullptr, 26.375},
           Want{"reflex.ell.35", "kFacePairSegmentParity", 0.0},
           Want{"reflex.ell.36", nullptr, 26.75},
           Want{"reflex.ell.40", "kFacePairSegmentParity", 0.0},
           Want{"reflex.ell.41", nullptr, 27.125},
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

// THE REFLEX CORNER IS A CORNER OF THE TRUTH IN BOTH POSES, and this is the
// measurement the whole dissection rests on.
//
// `wMinus` is the winding just inside the sheet at a source vertex and `Plus()`
// DERIVES the other side as `wMinus - 1`; `Include` keeps the vertex when
// exactly one of the two is `>= 1`. The operator labels `(2,2,2)` with
// `wMinus = 1` in `.25` and `2` in `.26`, so it reads the outside as 0 and 1
// respectively and drops the corner in `.26` alone. Probe the shipped query at
// a dyadic step in all eight octants:
//
//   * the OUTSIDE of the part at that corner is the notch octant `(+,+,+)` and
//     it reads 0 in BOTH. So the true `Plus` is 0 and `Include` must keep the
//     vertex either way.
//   * the INSIDE is NOT one number - 2 where the box covers the corner's wedge
//     and 1 where it does not - and that is the point: the two poses store
//     different branches of it and `Include`'s answer is not invariant to
//     which, because `Plus` is derived rather than measured.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the notch octant read
// anything but 0, `Plus = 1` would be defensible and the drop would be right.
// It reads 0.
TEST(NotchThird, TheReflexCornerIsACornerOfTheTruthInBothPoses) {
  const double e = 0.0625;  // 2^-4, exact, and far wider than any tolerance.
  struct P {
    double dx, dy, dz;
  };
  for (const char* name : {"reflex.notch.25", "reflex.notch.26"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const Impl in = b3pose::PoseInput(*pose);
    printf("===== %s  winding at (2,2,2) +/- 2^-4\n", name);
    for (const P& p : {
             P{-e, -e, -e},
             P{-e, -e, +e},
             P{-e, +e, -e},
             P{-e, +e, +e},
             P{+e, -e, -e},
             P{+e, -e, +e},
             P{+e, +e, -e},
             P{+e, +e, +e},
         }) {
      const vec3 q(2 + p.dx, 2 + p.dy, 2 + p.dz);
      const manifold::Vec<int> w =
          in.PointWinding(manifold::VecView<const vec3>(&q, 1));
      printf("  (%+g,%+g,%+g) winding=%d\n", p.dx, p.dy, p.dz, w[0]);
      // THE OUTSIDE IS THE NOTCH OCTANT AND IT IS 0 IN BOTH POSES; every other
      // octant is inside the part and reads 1 or 2. So `Include` must KEEP the
      // corner in both, which `.26` does not.
      if (p.dx > 0 && p.dy > 0 && p.dz > 0) {
        EXPECT_EQ(w[0], 0) << name << " the notch octant is outside";
      } else {
        EXPECT_GE(w[0], 1) << name << " (" << p.dx << "," << p.dy << "," << p.dz
                           << ")";
        EXPECT_LE(w[0], 2) << name;
      }
    }
  }
}

// THE GEOMETRY THE CAUSE NAMES, CHECKED ON THE INPUT rather than asserted in
// prose. Four part edges leave the reflex corner `(2,2,2)`. Two of them lie IN
// the box's coincident `y = 2` plane - the reflex creases, exactly one own face
// coplanar and same-facing. Two RISE OUT of it and their own faces are
// PERPENDICULAR to it, so both `SourceNormal` dots are exactly zero and a
// criterion counting coplanar own faces is blind to them.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the two rising edges' own
// faces carried any nonzero dot against the box's face, they would be reachable
// by the crease criterion and there would be no second ingredient.
TEST(NotchThird, TwoOfTheFourStarEdgesAreBlindToACoplanarCountCriterion) {
  const b3pose::Pose* pose = Find("reflex.notch.26");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const int corner = VertAt(in, vec3(2, 2, 2));
  ASSERT_GE(corner, 0) << "the part's reflex corner is a source vertex";
  // The box's `y = 2` face, found by its own geometry rather than by an index:
  // normal `+y` and carrying the box corner `(2.5,2,2.5)`.
  int boxFace = -1;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const vec3 n = TriNormal(in, static_cast<int>(t));
    if (!(n.x == 0 && n.y > 0 && n.z == 0)) continue;
    for (const int c : {0, 1, 2})
      if (in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + c)] ==
          vec3(2.5, 2, 2.5))
        boxFace = static_cast<int>(t);
  }
  ASSERT_GE(boxFace, 0);
  const vec3 nBox = TriNormal(in, boxFace);
  int inPlane = 0;
  int rising = 0;
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const int he = static_cast<int>(h);
    if (in.halfedge_.Start(he) != corner) continue;
    const vec3 far = in.vertPos_[in.halfedge_.End(he)];
    const double dotA = la::dot(TriNormal(in, he / 3), nBox);
    const double dotB = la::dot(TriNormal(in, in.halfedge_.Pair(he) / 3), nBox);
    const bool flat = la::dot(far - in.vertPos_[corner], nBox) == 0.0;
    printf("he%d -> (%g,%g,%g)  dotA=%g dotB=%g inPlane=%d\n", he, far.x, far.y,
           far.z, dotA, dotB, flat ? 1 : 0);
    if (flat) {
      ++inPlane;
      // A REFLEX CREASE: exactly one own face in the box face's plane, and it
      // is SAME-FACING with it.
      EXPECT_NE(dotA > 0.0, dotB > 0.0) << "he" << he;
    } else {
      ++rising;
      // THE SECOND INGREDIENT. Both own faces are perpendicular to the box's
      // face, so a criterion counting coplanar own faces reads ZERO here.
      EXPECT_EQ(dotA, 0.0) << "he" << he;
      EXPECT_EQ(dotB, 0.0) << "he" << he;
    }
  }
  EXPECT_EQ(inPlane, 2);
  EXPECT_EQ(rising, 2);
}

// WHERE THE REFLEX CORNER LANDS ON THE BOX'S FACE IS THE PAIR'S ONE
// DIFFERENCE, and it is what `EdgeEndAtFaceIsNoTransition`'s last line reads.
// In `.25` the corner is on the boundary of the box's `y = 2` face - the box's
// own `y=2 / z=2` CREASE halfedge, which suppresses the step. In `.26` it is
// strictly inside that face, on its flat triangulation diagonal, which does
// not.
//
// Stated in coordinates so a reader can check it without the operator: the
// box's `y = 2` face is its `(x,z)` footprint, and `(2,2)` is on that
// footprint's `z` edge in `.25` and interior to it in `.26`.
TEST(NotchThird, TheCornerIsOnTheBoxRimInTheControlAndInsideItInTheWitness) {
  const b3pose::Pose* a = Find("reflex.notch.25");
  const b3pose::Pose* b = Find("reflex.notch.26");
  ASSERT_NE(a, nullptr);
  ASSERT_NE(b, nullptr);
  const manifold::Box ba = a->parts[1].shape.BoundingBox();
  const manifold::Box bb = b->parts[1].shape.BoundingBox();
  // The coincident plane is `y = 2` in both - the box's own top.
  EXPECT_EQ(ba.max.y, 2.0);
  EXPECT_EQ(bb.max.y, 2.0);
  // `.25`: the corner's `z` is exactly the footprint's edge.
  EXPECT_EQ(ba.max.z, 2.0);
  EXPECT_LT(ba.min.x, 2.0);
  EXPECT_GT(ba.max.x, 2.0);
  // `.26`: strictly inside in both footprint axes.
  EXPECT_LT(bb.min.x, 2.0);
  EXPECT_GT(bb.max.x, 2.0);
  EXPECT_LT(bb.min.z, 2.0);
  EXPECT_GT(bb.max.z, 2.0);
}

// LANE SCAFFOLDING - the whole reflex arm, pass/fail per shape. This is the
// "re-run the families after a fix and see what moved" the preamble allows, and
// it is the instrument the screen used: a claim that some build does not fix a
// pose is worth nothing unless the same build is seen fixing the poses it
// recorded. `cru-wplus-build.patch` moves ZERO of these at this tip.
TEST(NotchThird, TheReflexArmPassFail) {
  int ok = 0;
  int total = 0;
  for (const b3pose::Pose& pose : b3pose::ReflexPoses()) {
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf("PF %-18s %s\n", pose.name.c_str(), rec.resolved ? "ok" : "fail");
    ok += rec.resolved ? 1 : 0;
    ++total;
  }
  printf("PF TOTAL %d ok of %d\n", ok, total);
  // 344 -> 375 on 2026-08-13 (`cru-touch-corpus`): `ReflexPoses` stopped
  // dropping the 31 slots where the moving cube only TOUCHES the reflex part.
  EXPECT_EQ(total, 375);
  // 107 -> 137 on 2026-08-13 (`cru-crease-land`), +30 and none lost.
  // 137 -> 161 the same day (`cru-interior-land`), +24 and none lost, when the
  // INTERIOR stratum of `EdgeEndAtFaceIsNoTransition` started asking the same
  // star scope its rim and diagonal strata already ask. The committed per-pose
  // answer is `test/b3_pose_ledger.txt`, whose diff is 25 lines - this family
  // header plus 24 rows, every one `fail -> ok`, nothing outside `reflex`;
  // this is the arm's own count beside it.
  // 161 -> 165 the same day, and NOT because anything was repaired: the 31 new
  // touch slots brought 4 poses that already resolve (`reflex.ell.120`,
  // `reflex.ell.124`, `reflex.mirror.0`, `reflex.notch.124`) and 27 that fail.
  // No pose that was passing stopped.
  // 165 -> 169 on 2026-08-14 (`cru-vertex-in-face`), +4 and none lost:
  // `reflex.notch.69`, `.72`, `.89` and `.94`, each at its own truth with a
  // symmetric difference of 0. An in-plane chord stopped charging its source
  // edge a cut at a clip end the edge is BURIED just past
  // (`AppendRowDelivery`, `windingOutside >= 1`), which is a cut bounding a
  // piece that does not exist. The committed per-pose answer is
  // `test/b3_pose_ledger.txt`, whose diff is 5 lines - this family header plus
  // those four rows, every one `fail -> ok`, nothing outside `reflex`.
  // 169 -> 170 on 2026-08-14 (`cru-cut-term`), +1 and none lost:
  // `reflex.ell.97`, at its own truth of 31 where it published 32, symmetric
  // difference 0, one component, genus 0, `valid=1` on the RAW pre-cleanup
  // surface. The coincident-contact receipt's second term stopped asking
  // whether a contact face carries ANY cut edge and started asking whether a
  // crossing LANDS ON its boundary (`kCutAsGrazed`,
  // `FindCoplanarFusion`). The committed per-pose answer is
  // `test/b3_pose_ledger.txt`, whose diff is 2 lines - this family header plus
  // that one row, `fail -> ok`, nothing outside `reflex`.
  // 170 -> 175 on 2026-08-14 (`cru-step-authority`), +5 and none lost:
  // `reflex.notch.98` and `reflex.ell.47/.65/.85/.90`, each at its own truth
  // with symmetric difference 0, one component, genus 0 and `valid=1` on the
  // RAW pre-cleanup surface. The walk's own threshold decision is now recorded
  // and applied after the fuse instead of being spent on `-x12`, which is zero
  // on an in-plane row at a same-facing coincident contact, so the chord those
  // sheets share is retained. The committed per-pose answer is
  // `test/b3_pose_ledger.txt`, whose reflex diff is 6 lines - this family
  // header plus those five rows, every one `fail -> ok`.
  // 175 -> 182 on 2026-08-14 (`cru-chord-sense`), +7 and none lost:
  // `reflex.ell.107/.108/.111/.112/.113/.116/.117`, each at its own truth with
  // symmetric difference 0, one component, genus 0 and `valid=1` on the RAW
  // pre-cleanup surface. Two changes together, and neither is worth this
  // alone: the same-facing chord arm asks its facing dot about the face IN THE
  // PLANE (`EdgeFacesInFacePlane`) rather than the face that OWNS the halfedge,
  // which is the perpendicular wall on a rim edge and reads exactly zero; and
  // the walk gives a retained row its SENSE from `edgeStep.atPoint` rather than
  // from the `+z`-chart count, which is the OTHER end of the chord the first
  // change creates. Apart they are +10 (with 54 broken `PairUp` start/end
  // balances) and +0; together they are +27 over the whole ledger with the
  // balance broken on ZERO segments in all three builds. The committed
  // per-pose answer is `test/b3_pose_ledger.txt`, whose reflex diff is 8 lines
  // - this family header plus those seven rows, every one `fail -> ok`.
  // 182 -> 191 on 2026-08-15 (`cru-bothends-land`), +9 and none lost:
  // `reflex.mirror.26/.27/.30/.35/.51/.55` and `reflex.notch.113/.117/.118`,
  // each at its own truth with symmetric difference 0, one component and genus
  // 0. The delivery question is asked at BOTH ends of an in-plane clip instead
  // of at the one `Halfedges::IsForward` picked, through a SECOND
  // `AppendRowDelivery` call rather than a second spelling of it - which is
  // how `SegmentEndpointFacePairs` has always answered it. SIX OF THE NINE ARE
  // `mirror` POSES, which is the tell: the mirror arm is the notch arm point-
  // reflected, a reflection reorders vertex indices, and which end
  // `IsForward` picks is a comparison of two vertex indices. Three of the four
  // pairs in `ReflexStep`'s `kTwins` agree after it. The committed per-pose
  // answer is `test/b3_pose_ledger.txt`, whose reflex diff is 10 lines - this
  // family header plus those nine rows, every one `fail -> ok`.
  // 191 -> 177 on 2026-08-18 (`998e9592`, `overlap: qualify chart-zero rim
  // delivery repair`), 5 ENTERED and 19 LEFT, counted separately and never
  // netted: `reflex.ell.98`, `reflex.mirror.6/.18/.28` and `reflex.notch.46`
  // enter; `reflex.mirror.26/.49/.74/.99/.109/.114/.119/.121/.122/.123` and
  // `reflex.notch.1/.2/.3/.5/.10/.15/.25/.50/.75` leave. This is one of the
  // 21 accepted losses named in `.claude/lane-preamble.md` section 8.857
  // ("The owner exercised 8.855 for the first time... Take it now, live with
  // the red"), measured directly here rather than assumed: diffing
  // `test/b3_pose_ledger.txt` between `17385243` (immediately before the
  // repair) and `d267196e` (the regenerated post-repair ledger), filtered to
  // `reflex.*`, gives exactly this 5-gain/19-loss split - the SAME gains and
  // losses this arm's own sweep measures, not merely the same COUNT. Net
  // -14, but the net is not what is pinned: both directions are named so a
  // later movement of either cannot hide behind an unchanged total.
  //
  // UNDER `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` THE COUNT IS 175, NOT 177 -
  // the pre-existing, inherited Debug-assert ledger mismatch (repin2's own
  // notebook, `.claude/lane-reports/cru-codex-repin2-notebook.md`:
  // "`reflex.mirror.28` and `reflex.notch.46` failing while the committed
  // Release ledger has them passing") costs exactly 2 of this arm's 5 gains,
  // so only 3 of the 5 apply there: 191 - 19 + 3 = 175. Measured directly,
  // `cru-claude-repin3` 2026-08-18, not assumed from the Release count.
  //
  // 177 -> 178 on 2026-08-20 (`cru-claude-bagclose`), ONE gain and nothing
  // lost: `reflex.ell.46`, when an in-plane row entered the output-vertex
  // merge's scope at every coplanar count. THE ASSERT COUNT DID NOT MOVE and
  // that was the same inherited mismatch this comment already describes - the
  // assert build raised `Non-manifold edge!` on that pose before it published,
  // so it stayed at 175. Measured in both profiles, not derived from the
  // Release number.
  //
  // *** AND THE PROFILE SPLIT IS GONE, 2026-08-20 (`cru-claude-sensebits`).
  // THE ASSERT COUNT IS 178, THE SAME NUMBER, AND THE `#if` IS DELETED. The
  // mismatch the three paragraphs above describe was never a property of this
  // arm: it was ONE false value in `AppendRowDelivery`'s `coplanarCount == 2 &&
  // seg.AlongRim()` branch, which decided the sense of a row's own point from
  // `mine` alone and so named a side of the CLIP where a clip end that IS the
  // source edge's own endpoint has no such side of the EDGE. The three poses
  // this comment names - `reflex.mirror.28`, `reflex.notch.46`,
  // `reflex.ell.46` - were exactly three of the five that handed `PairUp` an
  // imbalanced start/end list, and all five now resolve in every build.
  //
  // SO THIS ARM GRADES THE SAME STATEMENT IN ALL THREE CONFIGURATIONS AGAIN,
  // which is worth more than the number: a `#if`-split pin grades a different
  // claim per build and cannot red on a profile that has been excused
  // (`.claude/lane-preamble.md` 8.817).
  // 178 -> 196, 2026-08-22 (`cru-claude-wedgeland`). DERIVED, NOT FITTED: the
  // same-wedge `atPoint` repair takes exactly EIGHTEEN reflex poses from fail
  // to ok - nine `reflex.mirror` (49, 74, 99, 109, 114, 119, 121, 122, 123)
  // and nine `reflex.notch` (1, 2, 3, 5, 10, 15, 25, 50, 75) - and this arm
  // grades the reflex family only, so 178 + 18 = 196. The nineteenth gain,
  // `tee.edge`, is a contact pose and is outside this arm. The same 18 move
  // the committed ledger's `# reflex` line from `ok=178` to `ok=196`.
  // 196 -> 198, 2026-08-23 (`cru-claude-chordsign`). DECODED, NOT NETTED: the
  // whole-ledger sweep moves TWO rows and no others, `reflex.ell.69` and
  // `reflex.ell.94`, both `fail` -> `ok` at their exact truth 32 with genus 0,
  // one component and symmetric difference 0. Both are in THIS family, so
  // 196 + 2 = 198, and the committed ledger's `# reflex` line moves from
  // `ok=196 fail=179` to `ok=198 fail=177` in the same commit. NOTHING LEFT:
  // no reflex pose went `ok` -> `fail`, no shape's `|sym|` got worse including
  // fail to fail, and none became newly resolved-and-wrong. The cause is the
  // in-plane retention guard reading `InPlaneChordBoundsTheOutput` instead of
  // the `+z`-chart tie sum `x12` - the rule that used to run as the same-facing
  // chord arm AFTER the walk, where it could not refuse a row the count had
  // already retained.
  //
  // *** 198 -> 200, RE-PINNED ON THE RED (`cru-claude-clipend`, 2026-08-24).
  // *** `reflex.mirror.40` and `reflex.mirror.80` now resolve at
  // `vol=57.499999999999993 truth=57.5 sym=0`, genus 0, one component, and the
  // committed ledger's `# reflex` line moves `ok=198 fail=177` to
  // `ok=200 fail=175` in the same commit. NOTHING LEFT: whole-ledger sweep
  // `+10 / -0` over 2,676 poses, no shape's `|sym|` worse including fail to
  // fail, none newly resolved-and-wrong. The cause is which end of its clip an
  // in-plane row carries - it now names the end that is not a source vertex of
  // the mesh, which is the end nothing else produces.
  //
  // *** 200 -> 201, RE-PINNED ON THE RED (`cru-claude-grazeface`, 2026-08-24).
  // *** `reflex.mirror.12` now resolves at `vol=58 truth=58 sym=0`, genus 0,
  // one component, and the committed ledger's `# reflex` line moves
  // `ok=200 fail=175` to `ok=201 fail=174` in the same commit. DECODED, NOT
  // NETTED: the whole-ledger sweep moves `+6 / -0` over 2,676 poses and
  // `reflex.mirror.12` is the ONLY one of the six in this family. NOTHING
  // LEFT: no shape's `|sym|` worse including fail to fail, none newly
  // resolved-and-wrong. The cause is which face of a grazed edge a row's split
  // is filed against - it now follows the row's own ARC rather than the face
  // the crossing list happened to record.
  //
  // *** 201 -> 208, RE-PINNED ON THE RED (`cru-claude-coincident`,
  // *** 2026-08-24). *** Seven poses of this family now resolve at their exact
  // truth - `reflex.ell.100` at `vol=24`, and `reflex.mirror.4`, `.20`, `.100`
  // and `reflex.notch.24`, `.104`, `.120` at `vol=56` - every one `sym=0`,
  // genus 0, one component, and the committed ledger's `# reflex` line moves
  // `ok=201 fail=174` to `ok=208 fail=167` in the same commit. DECODED, NOT
  // NETTED: the whole-ledger sweep moves `+21 / -0` over 2,676 poses and
  // EXACTLY 21 rows change in any field at all; seven of the 21 are in this
  // family and they are the seven above. NOTHING LEFT: no shape's `|sym|`
  // worse including fail to fail, none newly resolved-and-wrong.
  //
  // THE CAUSE IS THAT EACH OF THE SEVEN IS TWO EXACTLY COINCIDENT COPIES of
  // one reflex part - the family's offset-zero members - so every face has an
  // exact duplicate and the operator used to decline on the mere existence of
  // one. The retention `[w == 1]` is `Include(w - 1, w)`, whose `wPlus =
  // wMinus - 1` substitution assumes ONE sheet through the point; at a stack
  // of `m` the question is `Include(w - m, w)` and one member of the stack is
  // emitted. See `ProtoFaceBitRetention`'s coincident-stack arm.
  //
  // *** 208 -> 210, RE-PINNED ON THE RED (`cru-claude-armE`, 2026-08-25). ***
  // `reflex.ell.48` and `reflex.ell.96` now resolve at
  // `vol=30.5 truth=30.5 sym=0`, genus 0, one component, and the committed
  // ledger's `# reflex` line moves `ok=208 fail=167` to `ok=210 fail=165` in
  // the same commit. DECODED, NOT NETTED: the whole-ledger sweep moves
  // `+2 / -0` over 2,676 poses and EXACTLY those two rows change in any field
  // at all, so both moved rows are in this family and they are the two above.
  // NOTHING LEFT: no shape's `abs(sym)` worse including fail to fail, none
  // newly resolved-and-wrong, and `DyadicFirst.OddSets` is `+0 / -0` compared
  // as SETS over 2,676 poses.
  //
  // THE CAUSE IS THAT THE ARRIVAL LAW IS FALSE AT A COINCIDENT ANTI-FACING
  // CONTACT, and `RemoveOverlaps3D` now scopes it away from one. Both poses
  // have EXACTLY ONE non-arriving source edge, it lies in the contact plane
  // `y = 2`, and both of its rows carry `net == 0` while the two endpoint
  // labels differ by one - a step cochain identically zero on an edge whose
  // endpoint potentials disagree, which no vertex labelling repairs. See the
  // `onAntiFacingContact` mask and the paragraph at the `kEdgeWalkArrives`
  // assertion in `src/boolean_result.cpp`.
  // 210 -> 211 on 2026-08-30 (`cru-claude-halfslot`), +1 and none lost, and
  // the mover is NAMED rather than netted: `reflex.mirror.76`, at its truth of
  // 57.499999999999993 where it published 64, symmetric difference exactly 0,
  // genus -1 -> 0, components 2 -> 1, `valid=1` on the RAW pre-cleanup surface.
  // `AppendRowDelivery`'s collinear-diagonal election stopped letting BOTH
  // views of one stretch deliver - the two operands of `edge < partner` were a
  // physical edge on one side and whichever half the crossing list held on the
  // other. The committed per-pose answer is `test/b3_pose_ledger.txt`, whose
  // diff is 10 lines - this family header, the `adversary` header, and three
  // rows (`reflex.mirror.76`, `cop.hole.z`, `cop.hole.zm`), every one
  // `fail -> ok` and nothing outside those two families.
  EXPECT_EQ(ok, 211);
}

// LANE SCAFFOLDING - runs ONE pose named by `B3_POSE`, so a temporary trace in
// the operator prints one pose's list and not the whole arm's.
TEST(NotchThird, OnePose) {
  const char* want = getenv("B3_POSE");
  if (want == nullptr) GTEST_SKIP();
  const b3pose::Pose* pose = Find(want);
  ASSERT_NE(pose, nullptr) << want;
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  printf("%-18s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", want,
         rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
         rec.raisedAt.c_str());
}
