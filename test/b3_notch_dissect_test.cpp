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

// THE ACROSS-A-REFLEX-EDGE WITNESS, from the `reflex.notch.6` dissection
// (`cru-notch-step`, 2026-08-11).
//
// `reflex.notch.6` fails `kEdgeWalkArrives` and `reflex.notch.5` passes, and
// the two differ by ONE STEP in `z`. Both are the notched block (`Cube(4)`
// minus `Cube(2)` at `(2,2,2)`) with a unit-2 cube BURIED inside it - truth
// volume 56, the block's own, in both.
//
// WHAT THE STEP CHANGES, AND IT IS NOT THE COPLANARITY. The cube's `x = 2` face
// lies in the plane of the block's notch wall in BOTH poses. At `d.z = 0` the
// cube's top edge `x = 2, z = 2` lies ALONG the block's reflex edge
// `x = 2, z = 2`; at `d.z = 0.5` the same edge CROSSES a reflex edge
// transversally, at `(2, 2, 2.5)`. A run along the rim is already stepped zero
// (`InPlaneSegment::AlongRim`, over the `alongHalfedge` field); a run across it
// is charged `+/-1` by the run-on rule in `WindingStepAlongSourceEdge`
// (`boolean_result.cpp`, `out.net[k] = (leaves[1] ? 1 : 0) - (leaves[0] ? 1 :
// 0)`).
//
// AND THAT CHARGE IS FALSE HERE, MEASURED RATHER THAN ARGUED.
// `BothEndsOfTheSteppedEdgeAreInsideTheBlock` asks the shipped winding query a
// dyadic step inside the cube at each end of the stepped edge and gets 2 at
// both, so the step along it is forced to ZERO. The `-1` the operator charges
// is the step of the winding on the OUTSIDE of that sheet (1 -> 0); the label
// carries the INSIDE. The source edge passes from the block's interior onto the
// block's own wall and never leaves the block.
//
// THE STEP IS FIXED AS OF 2026-08-11 (`cru-rim-step`), so the arms that were
// PINNED AS FAILING have moved and are re-pinned to what they measure.
// `ClipEndLeavesAcrossAReflexRim` in `boolean_result.cpp` is the arm and it is
// the sign this file's third test measures. `reflex.notch.6` no longer fails
// `kEdgeWalkArrives`; it fails `kFacePairSegmentParity`, which is the residue
// `PARITY-PREMISE-DESIGN.md` section 2.4 predicted and section 3 explains -
// nobody owns the STAR at the block's reflex corner `(2,2,2)`. That corner is
// still labelled buried and still dropped by `Include`, and the parity family
// is the only thing between the operator and a solid missing it, so the pose
// FAILING is the right outcome and not an unfinished one.
//
// The arms stay pinned BY THE ASSERTION NAME rather than by the bit, because
// the bit is `false` either side of a fix and it is WHICH claim these poses
// stop at that carries the information.
//
// The full dissection, with the operator's own numbers, is
// `.claude/lane-reports/cru-notch-step-notebook.md`.
//
// UPDATE 2026-08-18 - TWO MORE MOVES SINCE THE PARAGRAPH ABOVE, NEITHER
// TOUCHED BY THIS LANE'S OWN CHANGE. First, `cru-crease-land` (2026-08-13,
// see `TheControlAndTheWitnessBothResolveAtTheTruth` below) closed the
// `kFacePairSegmentParity` residue this header still describes as open -
// `.6` resolves cleanly now. Second, `998e9592` (`overlap: qualify
// chart-zero rim delivery repair`, landed 2026-08-18) is one of the 21
// accepted losses named in `.claude/lane-preamble.md` section 8.857: `.5`,
// the CONTROL, now declines and republishes the input. Verified directly by
// diffing `test/b3_pose_ledger.txt` across that commit
// (`git show 17385243:test/b3_pose_ledger.txt` has `reflex.notch.5 ok`;
// the regenerated ledger at `d267196e` has `reflex.notch.5 fail`) - not
// inferred from this file's own prose. Section 8.857: "The 21 losses are
// formerly-correct poses that now decline and republish the input. That is
// a real cost the owner accepted, not a repaired state." Re-pinned below to
// match rather than left asserting the old, now-false, control behaviour.
// `.5` declines silently in Release and in DEBUG/`MANIFOLD_ASSERT`-off; under
// `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` it RAISES `kFacePairSegmentParity`
// instead - the same two-configuration split as `reflex.notch.10`
// (`NotchSecond`, `b3_notch2_dissect_test.cpp`), `reflex.notch.25` and
// `reflex.notch.50` (`NotchThird`/`NotchFourth`). Caught by the whole-suite
// DEBUG+ASSERT gate rather than this file's own focused DEBUG+ASSERT run
// (`cru-claude-repin3`, 2026-08-18) - the focused run's own notebook entry
// did not separately record this file under DEBUG+ASSERT the way the other
// four repinned files did, and the whole-suite run is what found the gap.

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

std::string RaiseOf(const Impl& in, bool* resolved) {
  Impl out;
  return b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(in, nullptr, resolved); });
}

/// One box against the notched block, run through the operator. `lo`/`hi` are
/// the box's own corners, which is how the dissection names them.
b3pose::PoseRecord RunAgainstNotch(const char* name, vec3 lo, vec3 hi) {
  b3pose::Pose pose{name,
                    {{b3pose::ReflexNotchPart(), false},
                     {manifold::Manifold::Cube(hi - lo).Translate(lo), false}}};
  return b3pose::RunPose(pose);
}

void PrintBox(const char* label, const manifold::Manifold& m) {
  const manifold::Box b = m.BoundingBox();
  printf("  %-8s bbox [%g %g %g] .. [%g %g %g]  vol=%.17g tri=%zu\n", label,
         b.min.x, b.min.y, b.min.z, b.max.x, b.max.y, b.max.z, m.Volume(),
         static_cast<size_t>(m.NumTri()));
}
}  // namespace

// THE TWO POSES ARE WHAT THE INDEX SAYS THEY ARE. `ReflexPoses()` names a pose
// by its raw sweep index, `at = 25i + 5j + k` with `d = 0.5 (i,j,k)`, so `.5`
// is `d = (0, 0.5, 0)` and `.6` is `d = (0, 0.5, 0.5)` - PRINTED here rather
// than re-derived by a reader, because every claim below rests on it.
TEST(NotchStep, TheTwoPosesDifferByOneStepInZ) {
  const b3pose::Pose* five = Find("reflex.notch.5");
  const b3pose::Pose* six = Find("reflex.notch.6");
  ASSERT_NE(five, nullptr);
  ASSERT_NE(six, nullptr);
  for (const b3pose::Pose* pose : {five, six}) {
    printf("%s:\n", pose->name.c_str());
    ASSERT_EQ(pose->parts.size(), 2u);
    PrintBox("block", pose->parts[0].shape);
    PrintBox("box", pose->parts[1].shape);
    PrintBox("truth", b3pose::TruthSolid(*pose));
  }
  const manifold::Box a = five->parts[1].shape.BoundingBox();
  const manifold::Box b = six->parts[1].shape.BoundingBox();
  EXPECT_EQ(a.min, vec3(0, 0.5, 0));
  EXPECT_EQ(b.min, vec3(0, 0.5, 0.5));
  EXPECT_EQ(b.min - a.min, vec3(0, 0, 0.5));
  // THE CUBE IS BURIED IN BOTH, which is what makes the two comparable: the
  // truth is the block's own solid either way.
  EXPECT_EQ(b3pose::TruthSolid(*five).Volume(), 56.0);
  EXPECT_EQ(b3pose::TruthSolid(*six).Volume(), 56.0);
}

// THE RAISE, NAMED. `.6` resolves; the test is named for the RELATION rather
// than for either claim so the name does not go stale again when a claim is
// answered - which is exactly what happened to `.5`, so the name below is now
// misleading about the CONTROL rather than the witness, and is kept anyway
// (see `NotchThird.TheScreenIsPinnedByAssertionName` and
// `NotchFourth.TheScreenIsPinnedByAssertionName` in
// `b3_notch3_dissect_test.cpp` and `b3_notch4_dissect_test.cpp` for the same
// choice made explicitly: the ASSERTION NAME is the pin, not the gtest name).
// CLOSED 2026-08-13 (`cru-crease-land`): `.6` NOW RESOLVES at exactly 56. The
// coplanar-partner-inside-the-source-surface arm zeroes the step its reflex
// creases and its wall diagonal were all charging.
// `.5`, THE CONTROL, STOPPED RESOLVING 2026-08-18 (`998e9592`) - one of the
// 21 accepted losses in preamble section 8.857, verified at the ledger (see
// the file header). It now declines and republishes the input rather than
// raising, in every build profile without `MANIFOLD_ASSERT` on.
TEST(NotchStep, TheControlAndTheWitnessBothResolveAtTheTruth) {
  for (const char* name : {"reflex.notch.5", "reflex.notch.6"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const Impl in = b3pose::PoseInput(*pose);
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << name;
    bool resolved = false;
    const std::string raised = RaiseOf(in, &resolved);
    printf("%-16s resolved=%d raise=[%s]\n", name, resolved ? 1 : 0,
           raised.c_str());
    // WAS `kFacePairSegmentParity` UNTIL 2026-08-13. Nothing is raised now,
    // in any configuration, and that is the whole claim.
    //
    // *** THE `reflex.notch.5` CARVE-OUT IS GONE, 2026-08-22
    // (`cru-claude-wedgeland`). *** It read "REGRESSION PIN, ACCEPTED COST
    // (preamble 8.857) - `.5` no longer resolves", and the same-wedge
    // `atPoint` repair in `WindingStepAlongSourceEdge` REVERSES that
    // regression: `.5` resolves again at its exact truth 56, raising nothing
    // in any of the three build configurations, which is exactly what `.6`
    // does. The branch is deleted rather than re-pinned because there is no
    // longer a difference between the two poses for it to carry.
    EXPECT_TRUE(resolved) << name;
    EXPECT_EQ(raised, "") << name;
  }
}

// THE STEP THE OPERATOR CHARGES IS FORCED TO ZERO, and this is the measurement
// the whole dissection rests on.
//
// The source edge `(2, 0.5, 2.5) -> (2, 2.5, 2.5)` is given endpoint labels
// `wMinus` 1 and 2, a step of one. `wMinus` is the winding just INSIDE the
// cube's sheet, so ask the shipped query a dyadic step inside the cube at each
// end: both read 2 - the block plus the cube - so the step is zero and the
// operator's is wrong. The two OUTSIDE readings are checked beside them because
// they are the step it actually charged, taken on the wrong side of the sheet.
TEST(NotchStep, BothEndsOfTheSteppedEdgeAreInsideTheBlock) {
  const b3pose::Pose* pose = Find("reflex.notch.6");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const double e = 0.0625;  // 2^-4, exact, and far wider than any tolerance.
  const std::vector<vec3> probe = {
      vec3(2 - e, 0.5 + e, 2.5 - e),  // inside the cube at the low end
      vec3(2 - e, 2.5 - e, 2.5 - e),  // inside the cube at the high end
      vec3(2 + e, 0.5 + e, 2.5 - e),  // outside it at the low end
      vec3(2 + e, 2.5 - e, 2.5 - e),  // outside it at the high end
  };
  const manifold::Vec<int> w = in.PointWinding(manifold::VecView<const vec3>(
      probe.data(), static_cast<int>(probe.size())));
  for (size_t i = 0; i < probe.size(); ++i)
    printf("  (%g,%g,%g) winding=%d\n", probe[i].x, probe[i].y, probe[i].z,
           w[i]);
  EXPECT_EQ(w[0], 2);
  EXPECT_EQ(w[1], 2);
  EXPECT_EQ(w[2], 1);
  EXPECT_EQ(w[3], 0);
}

// WHAT THE VARIABLE IS. Five boxes against the same block, each changing
// exactly one thing about the `x = 2` contact. Every one of them has truth
// volume 56 - the box is buried in all five - so none of these is a
// different-shape comparison.
// FOUR OF FIVE RESOLVED SINCE 2026-08-13 (`cru-crease-land`). The two that
// used to fail - the box's top edge CROSSING the block's reflex edge, on the
// wall diagonal and off it - are exactly the class the coplanar-partner arm
// closed. The fixture stays because it is the only committed input that
// varies one thing about an `x = 2` contact five ways, and because a change
// that reopens any of the five reds here with the name.
// `rim.only` STOPPED RESOLVING 2026-08-18 (`998e9592`) - the same accepted
// loss as `reflex.notch.5` above (same box position: `[0,2]x[0.5,2.5]x[0,2]`
// against the notched block), one of the 21 in preamble section 8.857.
TEST(NotchStep, TheVariableIsCrossingAReflexEdgeNotSharingAPlane) {
  struct Probe {
    const char* name;
    vec3 lo;
    vec3 hi;
    bool resolves;
  };
  for (const Probe& p : {
           // `.5` - the box's top edge lies ALONG the block's reflex edge, so
           // every clip there is `alongRim` and steps zero. RESOLVES AGAIN
           // since 2026-08-22 (`cru-claude-wedgeland`): the same-wedge
           // `atPoint` repair reverses the `998e9592` loss the class comment
           // above describes, at the exact truth 56.
           Probe{"rim.only", vec3(0, 0.5, 0), vec3(2, 2.5, 2), true},
           // `.6` - the box's top edge CROSSES a reflex edge. Its corner also
           // lands on the block wall's own `y = z` triangulation diagonal,
           // which the next probe shows is not the variable.
           // BOTH RESOLVE SINCE 2026-08-13 (`cru-crease-land`) - see below.
           Probe{"square.ondiag", vec3(0, 0.5, 0.5), vec3(2, 2.5, 2.5), true},
           // The same crossing with the corner OFF that diagonal.
           Probe{"square.offdiag", vec3(0, 0.5, 1), vec3(2, 2.5, 3), true},
           // The box's wall face pulled back: no coplanar face at `x = 2`.
           Probe{"no.wall.face", vec3(0, 0.5, 0.5), vec3(1.75, 2.5, 2.5), true},
           // Coplanar at `x = 2`, but the two footprints do not meet, so no
           // source edge runs onto anything.
           Probe{"plane.no.overlap", vec3(0, 0.5, 0.5), vec3(2, 1.75, 2.5),
                 true},
       }) {
    const b3pose::PoseRecord rec = RunAgainstNotch(p.name, p.lo, p.hi);
    printf("%-18s truth=%g resolved=%d raise=[%s]\n", p.name, rec.truthVolume,
           rec.resolved ? 1 : 0, rec.raisedAt.c_str());
    EXPECT_EQ(rec.truthVolume, 56.0) << p.name;
    EXPECT_EQ(rec.resolved, p.resolves) << p.name;
    if (!p.resolves && !rec.raisedAt.empty()) {
      EXPECT_NE(rec.raisedAt.find("kFacePairSegmentParity"), std::string::npos)
          << p.name << " " << rec.raisedAt;
    }
  }
}

// TWO CONVEX BOXES DO NOT CARRY THE REFLEX CLASS. Historically two of the
// four probes here failed, each on something else - recorded so a later
// reader did not adopt them as smaller witnesses for the reflex class. As of
// `998e9592` (2026-08-18) all four resolve; the two per-probe defects are
// both closed and the fixture is kept as the REGRESSION PIN for both.
//
// `pair.samefacing` WAS THE OPPOSITE DEFECT AND IT IS FIXED (`cru-rim-step`,
// 2026-08-11). Its failing edge is box A's own `x = 0` face DIAGONAL
// `(0,0,0) -> (0,2,2)`, collinear with box B's `x = 0` diagonal, so
// `InPlaneSegment::AlongRim` fired and zeroed a step that is REAL - the edge
// enters B's footprint at `(0,1,1)` and `wPlus` goes 0 -> 1 along it. A
// halfedge whose two faces are COPLANAR AND SAME-FACING is an interior seam of
// one flat sheet, not the sheet's rim, and the winding step now says so.
//
// IT THEN FAILED AT A LATER ASSERTION, `kFacePairSegmentParity`, where
// `PARITY-PREMISE-DESIGN.md` establishes the remaining shared cause lived:
// nobody owned the STAR at a point where the arrangement is not locally two
// sheets crossing. `(0,1,1)` is exactly such a point - a corner of B's `x = 0`
// face lying in A's, with four source edges through it.
//
// AND NOW IT RESOLVES, SINCE 2026-08-18 (`998e9592`, `overlap: qualify
// chart-zero rim delivery repair`). This is exactly the same-facing coplanar
// rim class the repair targets - see `SameFacing.TheDiagonalsMustBeCollinear`
// in `b3_samefacing_dissect_test.cpp` for the same mechanism on a different
// witness. Measured 2026-08-18 by `cru-claude-repin3`: `resolved=1`,
// `vol == truth == 14`, `sym == 0`, genus and components matching truth. Not
// found in `test/b3_pose_ledger.txt` under this name (it is a file-local
// probe, not a corpus pose), so verified directly rather than by ledger diff.
//
// `pair.opposite` is an opposite-facing coincident TOUCH with no overlap to
// remove, and its failing edge carries one row that
// `EdgeEndAtFaceIsNoTransition` zeroed. It is unmoved by the seam arm - it
// carries no flat-seam run at all - and it is not dissected here.
TEST(NotchStep, TwoConvexBoxesFailForOtherReasons) {
  struct Probe {
    const char* name;
    vec3 lo;
    vec3 hi;
    bool resolves;
    /// What it raises under an assert build, empty where it resolves. PINNED
    /// BY NAME rather than by the bit, because these two poses' whole value is
    /// WHICH claim they stop at - the bit is `false` either side of a fix.
    const char* raises;
  };
  for (const Probe& p : {
           // Coplanar and same-facing at `x = 0` and `x = 2`, footprints
           // partially overlapping, solids genuinely overlapping. RESOLVES
           // since `998e9592` - see the comment above.
           Probe{"pair.samefacing", vec3(0, 1, 1), vec3(2, 3, 3), true, ""},
           // No coplanar face anywhere - the general-position control.
           Probe{"pair.general", vec3(1, 1, 1), vec3(3, 3, 3), true, ""},
           // Coplanar at `x = 2` and OPPOSITE-facing: a touch, not an overlap.
           // `pair.opposite` is the TANGENCY variant of the mutual overhang:
           // the contact rectangle's corner `(2,1,1)` lands exactly on cube
           // A's `x = 2` face DIAGONAL.
           //
           // *** IT RESOLVES AS OF 2026-08-14 (`cru-dyadic-sixth`) and this
           // *** row is re-pointed. It MOVED 2026-08-14 (`cru-overhang-tile`)
           // off `kFacePairSegmentParity` onto `kCoincidentContactRemoved`,
           // and the paragraph here said that raise was "a TRUE POSITIVE" and
           // "the only guard on this path", because scoping it away took the
           // pose to `Vec out of range` in `Face2Tri`. Both were true and both
           // were about the DEFECT BEHIND the guard: a retained piece of ZERO
           // LENGTH, from the `rowVert` output-slot redirect reading `vP2R` at
           // a BURIED source vertex. With that fixed the receipt's grazed
           // scope came out and this pose publishes its exact truth of 16.
           Probe{"pair.opposite", vec3(2, 1, 1), vec3(4, 3, 3), true, ""},
           // Same-facing and coincident, but the moving box's face is NESTED
           // strictly inside the fixed one's, so no source edge crosses the
           // coincident footprint's boundary and no run-on event exists.
           Probe{"pair.nested", vec3(0, 0.5, 0.5), vec3(2, 1.5, 1.5), true, ""},
       }) {
    b3pose::Pose pose{
        p.name,
        {{manifold::Manifold::Cube(vec3(2.0)), false},
         {manifold::Manifold::Cube(p.hi - p.lo).Translate(p.lo), false}}};
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf(
        "%-18s truth=%g resolved=%d vol=%.17g sym=%.17g genus=%d comp=%d"
        " raise=[%s]\n",
        p.name, rec.truthVolume, rec.resolved ? 1 : 0, rec.volume,
        rec.symmetricDifference, rec.genus, rec.components,
        rec.raisedAt.c_str());
    EXPECT_EQ(rec.resolved, p.resolves) << p.name;
    // A RESOLVED PROBE OWES ITS SOLID, not just its bit. `resolved` says every
    // assertion passed; it says nothing about WHICH solid was published, and
    // on a touch the wrong answer (both blocks emitted unchanged, two
    // components with the doubled sheet between them) has the right volume.
    if (p.resolves) {
      EXPECT_EQ(rec.volume, rec.truthVolume) << p.name;
      EXPECT_EQ(rec.symmetricDifference, 0.0) << p.name;
      EXPECT_EQ(rec.genus, rec.truthGenus) << p.name;
      EXPECT_EQ(rec.components, rec.truthComponents) << p.name;
    }
    // Only an assert build names the site; elsewhere the receipt is all there
    // is and the bit above is the whole pin.
    if (!rec.raisedAt.empty()) {
      EXPECT_NE(rec.raisedAt.find(p.raises), std::string::npos)
          << p.name << " " << rec.raisedAt;
    }
  }
}
