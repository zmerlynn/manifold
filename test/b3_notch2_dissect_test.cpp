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

// THE REFLEX-CREASE WITNESS, from the `reflex.notch.11` dissection
// (`cru-notch-second`, 2026-08-12). It is the SECOND reflex cause, and it is
// pinned here because the first thing a reader needs is the evidence that it
// is not the one we already have.
//
// `reflex.notch.10` resolves at exactly the truth; `reflex.notch.11` fails
// `kFacePairSegmentParity`. The two differ by ONE STEP in `z`. Both are
// `Cube(4)` minus a `Cube(2)` at `(2,2,2)` - a 4-cube with its FAR corner
// bitten out, reflex corner at `(2,2,2)` - against a unit-2 cube BURIED in it
// at `x <= 2`. Truth volume is 56, the part's own, in both.
//
// WHAT THE STEP CHANGES. The box's `x = 2` face and the part's notch `x = 2`
// wall are coincident and SAME-FACING in both poses. At `d = (0,1,0)` the box
// reaches only `z = 2`, so the coincident overlap is a zero-area SEGMENT along
// the part's reflex edge and every clip there runs ALONG the box's own rim,
// which `WindingStepAlongSourceEdge` already steps zero. At `d = (0,1,0.5)`
// the overlap is the rectangle `y in [2,3] x z in [2,2.5]`, whose corner IS
// the part's reflex corner, the clips run through the box face's INTERIOR, and
// the three part edges leaving that corner each charge `+/-1`.
//
// THE CAUSE, AND EVERY WORD OF IT IS MEASURED BELOW. Two of those three edges
// are REFLEX CREASES: exactly one of the edge's own faces lies in the box
// face's plane, the other rises away, and the part's material around the edge
// is a 270-degree wedge. The whole open half-space on the in-plane face's
// material side is therefore INSIDE that wedge, so the box's coincident
// material raises the winding just INSIDE the part's sheet and cannot move the
// winding OUTSIDE it. The operator charges the step to both. `wMinus` at the
// reflex corner comes out 2 instead of 1, the walk's seed derives
// `wMinus - 1 = 1` for an outside that is 0, `Include` DROPS a corner of the
// truth solid, and the two chords that end at that corner then deliver one
// endpoint each to their coplanar face pair - which is the parity raise.
//
// IT IS NOT THE TWO-SIDED WINDING CLASS, AND THAT IS SETTLED BY MEASUREMENT
// RATHER THAN BY RESEMBLANCE. `cru-wplus-build.patch` - the two-sided
// implementation that was built and refuted - applies clean at this tip, and
// with it `reflex.notch.21` RESOLVES at 56 while `.6`, `.11` and `.16` still
// fail. Its own `kMinusOnly` arm is scoped to `coplanarFaces == 2` and its
// comment says why: "At count one the edge is a CREASE with one face in the
// plane and one rising away from it". This pose is that excluded case.
//
// NOR IS IT the reflex-RIM run-on (`ClipEndLeavesAcrossAReflexRim` asks about
// the PIERCED face's rim, and the pierced face here belongs to a convex box,
// so it reads 0 at every end); nor the triangulation-diagonal crease
// (`EdgeEndAtFaceIsNoTransition` reads 0 on all three rows, and the one row
// that IS on a wall diagonal has the CORRECT step); nor a triple point
// (`triples.faces` is empty); nor a coincident stack (`planeClass` is -1 on
// all 23 rows); nor a tie.
//
// WHAT THE CONTROLS BUY, and it is the part a reader is most likely to get
// wrong: A PARTIAL SAME-FACING COINCIDENT OVERLAP IS NOT THE VARIABLE.
// `nested.in.wall` puts the box's coincident footprint strictly inside the
// notch wall - crossing the wall's interior and its own triangulation diagonal
// - and it resolves. What fails is an overlap whose corner is the part's
// REFLEX CORNER.
//
// The full dissection, with the operator's own numbers, the three experiments
// (two of them dead ends) and the measured worth of the missing scope, is
// `.claude/lane-reports/cru-notch-second-notebook.md`.

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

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

/// One box against the notched 4-cube, run through the operator. `lo`/`hi` are
/// the box's own corners, which is how the dissection names them.
b3pose::PoseRecord RunAgainstNotch(const char* name, vec3 lo, vec3 hi) {
  b3pose::Pose pose{name,
                    {{b3pose::ReflexNotchPart(), false},
                     {manifold::Manifold::Cube(hi - lo).Translate(lo), false}}};
  return b3pose::RunPose(pose);
}

void PrintBox(const char* label, const manifold::Manifold& m) {
  const manifold::Box b = m.BoundingBox();
  printf("  %-6s bbox [%g %g %g] .. [%g %g %g]  vol=%.17g tri=%zu\n", label,
         b.min.x, b.min.y, b.min.z, b.max.x, b.max.y, b.max.z, m.Volume(),
         static_cast<size_t>(m.NumTri()));
}
}  // namespace

// THE TWO POSES ARE WHAT THE INDEX SAYS THEY ARE. `ReflexPoses()` names a pose
// by its raw sweep index, `at = 25i + 5j + k` with `d = 0.5 (i,j,k)`, so `.10`
// is `d = (0, 1, 0)` and `.11` is `d = (0, 1, 0.5)` - PRINTED here rather than
// re-derived by a reader, because every claim below rests on it.
TEST(NotchSecond, TheTwoPosesDifferByOneStepInZ) {
  const b3pose::Pose* a = Find("reflex.notch.10");
  const b3pose::Pose* b = Find("reflex.notch.11");
  ASSERT_NE(a, nullptr);
  ASSERT_NE(b, nullptr);
  for (const b3pose::Pose* pose : {a, b}) {
    printf("%s:\n", pose->name.c_str());
    ASSERT_EQ(pose->parts.size(), 2u);
    PrintBox("part", pose->parts[0].shape);
    PrintBox("box", pose->parts[1].shape);
    PrintBox("truth", b3pose::TruthSolid(*pose));
  }
  const manifold::Box ab = a->parts[1].shape.BoundingBox();
  const manifold::Box bb = b->parts[1].shape.BoundingBox();
  EXPECT_EQ(ab.min, vec3(0, 1, 0));
  EXPECT_EQ(bb.min, vec3(0, 1, 0.5));
  EXPECT_EQ(bb.min - ab.min, vec3(0, 0, 0.5));
  // THE PART IS THE FAR-CORNER BITE and the box is BURIED in both - which is
  // what makes the two comparable: the truth is the part's own solid either
  // way, so neither is a different-shape comparison.
  EXPECT_EQ(a->parts[0].shape.BoundingBox().min, vec3(0, 0, 0));
  EXPECT_EQ(b3pose::TruthSolid(*a).Volume(), 56.0);
  EXPECT_EQ(b3pose::TruthSolid(*b).Volume(), 56.0);
}

// THE RAISE, NAMED. `.10` resolves at exactly the truth; `.11` fails
// `kFacePairSegmentParity`, which is NOT the assertion either earlier reflex
// dissection stopped at - when this was written `reflex.notch.6` and
// `reflex.mirror.23` both stopped at `kEdgeWalkArrives`, and `.11`'s walk
// ARRIVES on every one of its edges. **That contrast is now HISTORY on the
// naming and unchanged on the substance**: `cru-claude-narrowewa` narrowed
// `kEdgeWalkArrives` to endpoints `LabelSides` step 5 did not overwrite, so
// `reflex.mirror.23` reports `kSourceEdgeParity` today. `.11`'s walk still
// arrives on every edge, which is the fact this paragraph is about.
//
// PINNED BY THE ASSERTION NAME rather than by the bit, because the bit is
// `false` either side of a fix and it is WHICH claim this pose stops at that
// carries the information. The volume is read only where there is one: an
// assert build has no emitted solid, and this test does not pin a Release
// number it has not measured.
// CLOSED 2026-08-13 (`cru-crease-land`): `.11` NOW RESOLVES at exactly 56, and
// the fix is the one this dissection proposed - the reflex crease, with the
// wall's own triangulation diagonal carried along by the corner, which is
// Entry 7c's refutation answered rather than worked around.
// `.10`, THE CONTROL, STOPPED RESOLVING 2026-08-18 (`998e9592`, `overlap:
// qualify chart-zero rim delivery repair`) - one of the 21 accepted losses in
// `.claude/lane-preamble.md` section 8.857 ("The 21 losses are
// formerly-correct poses that now decline and republish the input. That is a
// real cost the owner accepted, not a repaired state."). Verified directly at
// the ledger (`git show 17385243:test/b3_pose_ledger.txt` has
// `reflex.notch.10 ok`; the regenerated ledger at `d267196e` has
// `reflex.notch.10 fail`), not inferred from this file's own prose. It
// declines and republishes the input (Release volume 64, 8 units over the
// truth) without raising in Release and in DEBUG/`MANIFOLD_ASSERT`-off; under
// `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` it RAISES `kFacePairSegmentParity`
// instead (no solid to measure), the same two-configuration split as
// `TheControlResolvesAndTheWitnessPublishesAWrongSolid` in
// `b3_mirror_dissect_test.cpp` and the profile-specific pins repin2 landed in
// `b3_remove_overlaps3_test.cpp` - measured directly here rather than
// assumed, `cru-claude-repin3` 2026-08-18.
TEST(NotchSecond, TheControlAndTheWitnessBothResolveAtTheTruth) {
  for (const char* name : {"reflex.notch.10", "reflex.notch.11"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    printf("%-18s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", name,
           rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
           rec.raisedAt.c_str());
    EXPECT_EQ(rec.truthVolume, 56.0) << name;
    // WAS `kFacePairSegmentParity` UNTIL 2026-08-13, with no solid to
    // measure. It publishes the truth now.
    //
    // *** THE `reflex.notch.10` CARVE-OUT IS GONE, 2026-08-22
    // (`cru-claude-wedgeland`), AND THIS ONE PINNED A WRONG SOLID. *** It read
    // "REGRESSION PIN, ACCEPTED COST (preamble 8.857)", and in Release it
    // asserted `rec.volume == 64.0` with the message "Release publishes a
    // wrong solid here, 8 units over the truth" - so the fixture itself
    // recorded that the pinned answer was WRONG. The same-wedge `atPoint`
    // repair in `WindingStepAlongSourceEdge` makes `.10` publish **56, the
    // truth**, genus 0, one component, symmetric difference 0, raising nothing
    // in any configuration. That is the strongest single confirmation of the
    // repair in the tree: an independent committed fixture that named the base
    // behaviour a wrong solid now gets the exact answer.
    EXPECT_TRUE(rec.resolved) << name;
    EXPECT_EQ(rec.volume, 56.0) << name;
    EXPECT_EQ(rec.raisedAt, "") << name;
  }
}

// THE VERTEX `.11` DROPS IS A CORNER OF THE TRUTH, and this is the measurement
// the whole dissection rests on.
//
// `wMinus` is the winding just inside the sheet at a source vertex and `Plus()`
// DERIVES the other side as `wMinus - 1`; `Include` keeps the vertex when
// exactly one of the two is `>= 1`. The operator labels the part's reflex
// corner `(2,2,2)` with `wMinus = 2` in `.11` and with `1` in `.10`, so it
// reads the outside as 1 and 0 respectively and drops the corner in `.11`
// alone. Probe the shipped query at a dyadic step in all eight octants:
//
//   * the OUTSIDE of the part at that corner is the notch octant `(+,+,+)` and
//     it reads 0 in BOTH poses. So the true `Plus` is 0 and `Include` must keep
//     the vertex either way.
//   * the INSIDE is NOT one number - 2 where the box's coincident face covers
//     the corner's wedge, 1 where it does not - and that is the point: `.10`
//     stores the smaller branch and `.11` the larger, and `Include`'s answer is
//     not invariant to which, because `Plus` is derived rather than measured.
TEST(NotchSecond, TheReflexCornerIsACornerOfTheTruthInBothPoses) {
  const double e = 0.0625;  // 2^-4, exact, and far wider than any tolerance.
  struct P {
    double dx, dy, dz;
    int want10;
    int want11;
  };
  for (const char* name : {"reflex.notch.10", "reflex.notch.11"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const Impl in = b3pose::PoseInput(*pose);
    const bool eleven = std::string(name) == "reflex.notch.11";
    printf("===== %s  winding at (2,2,2) +/- 2^-4\n", name);
    for (const P& p : {
             P{-e, -e, -e, 2, 2},
             P{-e, -e, +e, 1, 2},
             P{-e, +e, -e, 2, 2},
             P{-e, +e, +e, 1, 2},
             P{+e, -e, -e, 1, 1},
             P{+e, -e, +e, 1, 1},
             P{+e, +e, -e, 1, 1},
             // THE OUTSIDE. The notch octant, 0 in both - which is the reading
             // that makes the derived `Plus = 1` wrong in `.11`.
             P{+e, +e, +e, 0, 0},
         }) {
      const vec3 q(2 + p.dx, 2 + p.dy, 2 + p.dz);
      const manifold::Vec<int> w =
          in.PointWinding(manifold::VecView<const vec3>(&q, 1));
      printf("  (%+g,%+g,%+g) winding=%d\n", p.dx, p.dy, p.dz, w[0]);
      EXPECT_EQ(w[0], eleven ? p.want11 : p.want10)
          << name << " (" << p.dx << "," << p.dy << "," << p.dz << ")";
    }
  }
}

// THE GEOMETRY THE CAUSE NAMES, CHECKED ON THE INPUT ITSELF rather than
// asserted in prose: two of the three part edges leaving `(2,2,2)` inside the
// box face's plane are REFLEX CREASES, and the third is FLAT.
//
// Three things have to hold for a crease and each is one exact binary64 sign:
//
//   1. exactly ONE of the edge's two faces lies in the box face's plane - the
//      notch `x = 2` wall does, the notch `y = 2` or `z = 2` wall does not;
//   2. that face and the box's face are SAME-FACING (both normals `+x`);
//   3. the crease is REFLEX - the far corner of the OTHER face lies on the
//      OUTWARD side of the in-plane face's own plane, so the part's material
//      around the edge is a wedge WIDER than a half-space.
//
// (3) is the proposed criterion, and it is the same evidence class
// `ClipEndLeavesAcrossAReflexRim` already uses - one degree-3 sign on SOURCE
// coordinates - asked about the SOURCE EDGE's own dihedral instead of the
// pierced face's rim. The FLAT third edge is why no rule that zeroes only the
// creases can be consistent: its own step is correct, so a criterion that
// silences its two neighbours and not it leaves the three edges out of one
// vertex disagreeing, which is measured in the notebook as a refuted variant.
//
// This test exists so a later retessellation of the part cannot silently take
// the geometry away from under the claim.
TEST(NotchSecond, ThePartEdgesAtTheCornerAreTwoCreasesAndOneFlat) {
  const b3pose::Pose* pose = Find("reflex.notch.11");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const auto normal = [&](int tri) {
    const vec3& a = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3& b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
    const vec3& c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
    return linalg::cross(b - a, c - a);
  };
  int found = 0;
  int creases = 0;
  int flat = 0;
  for (size_t he = 0; he < in.halfedge_.size(); ++he) {
    const vec3& s = in.vertPos_[in.halfedge_.Start(he)];
    const vec3& t = in.vertPos_[in.halfedge_.End(he)];
    // A part edge leaving the reflex corner and staying in the plane `x = 2`.
    // Found by POSITION so the test pins no halfedge index.
    if (s != vec3(2, 2, 2) || t.x != 2.0) continue;
    ++found;
    const int mine = static_cast<int>(he) / 3;
    const int pair = in.halfedge_.Pair(he) / 3;
    const vec3 nMine = normal(mine);
    const vec3 nPair = normal(pair);
    const bool mineInPlane = nMine.y == 0.0 && nMine.z == 0.0;
    const bool pairInPlane = nPair.y == 0.0 && nPair.z == 0.0;
    printf(
        "  he%zu (2,2,2)->(%g,%g,%g) nMine=(%g,%g,%g) nPair=(%g,%g,%g) "
        "inPlane=%d,%d\n",
        he, t.x, t.y, t.z, nMine.x, nMine.y, nMine.z, nPair.x, nPair.y, nPair.z,
        mineInPlane ? 1 : 0, pairInPlane ? 1 : 0);
    EXPECT_TRUE(mineInPlane || pairInPlane) << he;
    if (mineInPlane && pairInPlane) {
      ++flat;  // the notch wall's own triangulation diagonal
      continue;
    }
    ++creases;
    const int inTri = mineInPlane ? mine : pair;
    const int outTri = mineInPlane ? pair : mine;
    const vec3 nIn = normal(inTri);
    // Same-facing with the box's `x = 2` face, whose outward normal is `+x`.
    EXPECT_GT(nIn.x, 0.0) << he;
    // REFLEX: the other face's far corner is strictly OUTSIDE the in-plane
    // face's own plane.
    const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * inTri)];
    double fold = 0.0;
    for (const int c : {0, 1, 2})
      fold = std::max(
          fold, linalg::dot(
                    nIn, in.vertPos_[in.halfedge_.Start(3 * outTri + c)] - p0));
    printf("    crease fold = %g (positive is REFLEX)\n", fold);
    EXPECT_GT(fold, 0.0) << he;
  }
  EXPECT_EQ(found, 3);
  EXPECT_EQ(creases, 2);
  EXPECT_EQ(flat, 1);
}

// WHAT THE VARIABLE IS, AND WHAT IT IS NOT. Seven boxes against the same
// notched 4-cube, each changing one thing. Every one has truth volume 56 - the
// box is buried in all seven - so none is a different-shape comparison.
//
// The headline is `nested.in.wall`: a PARTIAL same-facing coincident overlap
// that crosses the notch wall's interior and its own triangulation diagonal,
// with the part's reflex corner left alone, RESOLVES. So "a partial coincident
// overlap" and "a crossing on a triangulation diagonal" are both ruled out as
// the variable, and what is left is the reflex CORNER being covered.
//
// `rim.y2` is `reflex.notch.21` as a box and it is here as a NEGATIVE control:
// it also puts the corner on the box's surface, and it fails the OTHER
// assertion - it is the two-sided-winding pose, which the refuted `wPlus` build
// fixes and this dissection is not about.
//
// `rim.z2` (`reflex.notch.10`, the CONTROL) STOPPED RESOLVING 2026-08-18
// (`998e9592`) - one of the 21 accepted losses in preamble section 8.857, the
// same movement as `TheControlAndTheWitnessBothResolveAtTheTruth` above (same
// box, same underlying pose).
TEST(NotchSecond, TheVariableIsTheReflexCornerNotThePartialOverlap) {
  struct Probe {
    const char* name;
    vec3 lo;
    vec3 hi;
    bool resolves;
    /// What it stops at under an assert build, empty where it resolves. PINNED
    /// BY NAME, because a failing pose's whole value is WHICH claim it reaches.
    const char* raises;
  };
  for (const Probe& p : {
           // `.10` and `.11` themselves, as boxes. `rim.z2` RESOLVES AGAIN
           // since 2026-08-22 (`cru-claude-wedgeland`): the same-wedge
           // `atPoint` repair reverses the `998e9592` loss the class comment
           // above describes, at the exact truth 56.
           Probe{"rim.z2", vec3(0, 1, 0), vec3(2, 3, 2), true, ""},
           // RESOLVES SINCE 2026-08-13 (`cru-crease-land`) - this is `.11`, the
           // pose the whole dissection is about, and the arm it proposed
           // closed it.
           Probe{"face.interior", vec3(0, 1, 0.5), vec3(2, 3, 2.5), true, ""},
           // `.11` with the box lifted OFF the `x = 2` plane: the coincident
           // contact is the variable, and the `z` step is only how `.11`
           // acquires it.
           Probe{"no.x2.contact", vec3(0, 1, 0.5), vec3(1.75, 3, 2.5), true,
                 ""},
           // The box's face IN the plane but its footprint clear of the notch
           // wall, so there is no coincident overlap at all. A shared plane is
           // not enough.
           Probe{"plane.no.overlap", vec3(0, 0.5, 0.5), vec3(2, 1.75, 2.5),
                 true, ""},
           // The reflex corner is a CORNER of the box (`reflex.notch.20`, one
           // of the seven protected controls). Resolves.
           Probe{"corner.at.corner", vec3(0, 2, 0), vec3(2, 4, 2), true, ""},
           // THE ONE THAT RULES THE OTHER READINGS OUT: a partial same-facing
           // coincident overlap strictly inside the notch wall, crossing its
           // interior and its diagonal, with the reflex corner untouched.
           Probe{"nested.in.wall", vec3(0, 2.25, 2.25), vec3(2, 3.75, 3.75),
                 true, ""},
           // `reflex.notch.21` - the corner on the box's `x=2`/`y=2` EDGE.
           // Fails, and on a DIFFERENT assertion from the one this dissection
           // is about, which is the whole reason it is here as a negative
           // control. **RE-PINNED 2026-09-08 (`cru-claude-narrowewa`) FROM
           // `kEdgeWalkArrives`**: that assertion is now narrowed to endpoints
           // `LabelSides` step 5 did not overwrite, and this pose's walk
           // stopped on one it did, so it reaches `kFacePolygonSlots`
           // underneath. It still fails and it is still the only one of the
           // seven that does, which is what the probe grades.
           Probe{"rim.y2", vec3(0, 2, 0.5), vec3(2, 4, 2.5), false,
                 "kFacePolygonSlots"},
       }) {
    const b3pose::PoseRecord rec = RunAgainstNotch(p.name, p.lo, p.hi);
    printf("%-18s truth=%g out=%g resolved=%d raise=[%s]\n", p.name,
           rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
           rec.raisedAt.c_str());
    EXPECT_EQ(rec.truthVolume, 56.0) << p.name;
    EXPECT_EQ(rec.resolved, p.resolves) << p.name;
    if (p.resolves) {
      EXPECT_EQ(rec.volume, 56.0) << p.name;
    }
    if (!rec.raisedAt.empty()) {
      EXPECT_NE(rec.raisedAt.find(p.raises), std::string::npos)
          << p.name << " " << rec.raisedAt;
    }
  }
}
