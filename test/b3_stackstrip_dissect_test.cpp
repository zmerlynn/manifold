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

// THE CAD STACKING POSES THAT WERE SILENT WRONG ANSWERS IN RELEASE, AND THE
// TWO CONTROLS THAT KEEP THEIR FIX HONEST. `cru-strip-disagree` found the
// first two, `cru-fuse-receipt` made the receipt see them, `cru-fuse-tile`
// fixed `strip`'s solid and `cru-fuse-blocked` fixed `stack.inside`'s - all
// 2026-08-13.
//
// *** BOTH WITNESSES NOW REACH THEIR TRUTH AND THIS FILE PINS THAT, in BOTH
// configurations, with no raise. *** `strip` publishes volume 48 and
// `stack.inside` volume 64, each with symmetric difference 0, genus 0, ONE
// component, `IsManifold`/`Is2Manifold` on the RAW output and no coplanar
// overlap of either facing.
//
// WHAT THEY USED TO DO, kept because the transition is the point of this file.
// Until `kCoincidentContactRemoved` landed, RELEASE returned `resolved == true`
// over a surface that still carried the anti-parallel pair - genus -1 and two
// components against a truth of 0 and one, with the volume and the symmetric
// difference exactly right - while a DEBUG+ASSERT build raised
// `kOutputDoubledSheet` at the publish point. THE TWO BUILDS DISAGREED ABOUT
// `resolved`. The receipt arm made them agree without fixing either solid: a
// failed assertion publishes the PASS-THROUGH, so `stack.inside` came back at
// volume 72 against a truth of 64 where the silent answer had 64 exactly. That
// was the honest trade, and it is now paid off.
//
// THE FOUR SHAPES, all on the `TwoBoxesFaceToFaceWithAnOverhang` plate
// `[0,4]^2 x [0,2]`:
//
//   * `strip` - a `2 x 4 x 2` bar across the plate, flush with the plate's
//     `y = 0` and `y = 4` rims, leaving a 1-wide remainder of the plate's top
//     face on each side. ONE anti-parallel contact, PARTIAL.
//   * `stack.inside` - the plate, a slab covering its top face EXACTLY, and a
//     `2 x 2 x 2` block sitting inside the slab. THREE coincident sheets in
//     the plane `z = 2`, and the block's bottom is an anti-parallel partner of
//     the plate's top that covers only part of it.
//   * `stack.pocket` - the NEGATIVE control: the same slab with the block
//     replaced by a shaft THROUGH it, so the region above part of the plate's
//     top is a real void. Its fuse must stand down, and today it fails an
//     earlier assertion, which is written up at its own test.
//   * `full` - the control for the CAUSE: the covering part widened until the
//     contact is full, which is `strip` with the bar widened and
//     `stack.inside` with the block deleted.
//
// WHAT THE TWO FIXES WERE. `strip` needed the covered TILE dropped where
// `SizeOutput` drops whole FACES, and that turned out to need no tile
// machinery: once the chord is delivered to the pair that really borders it,
// the cut-edge retention already there excised the tile (`FusedTileAtChord`,
// since deleted). `stack.inside` needed the `blocked` arm to become
// a decision instead of a default: a partner sheet's boundary stopping inside
// a covered face blocks it only where that stop is ON THE EMITTED SURFACE, and
// `stack.inside`'s four stops are buried strictly inside the solid while
// `stack.pocket`'s four are the shaft's own floor corners. The two poses take
// both values of the one field the rule reads.
//
// NONE OF THE NINE ASSERTIONS THAT WERE ON THE RECEIPT COULD SEE THIS, and
// that was structural rather than a bug in one of them: every one of the nine
// is a statement about the INPUT (`kCoincidentSheet`) or about the crossing
// bookkeeping (the walks, the parities, the slot counts). Not one asks a
// question of the emitted surface. `kOutputDoubledSheet` does, and it is
// deliberately NOT part of `resolved` for a stated performance reason - it is a
// whole face-face self traversal of the output.
//
// SO A TENTH ARM ASKED A DIFFERENT QUESTION: `kCoincidentContactRemoved` read
// what `FindCoplanarFusion` had decided. Both are since deleted
// (`cru-claude-landmove`).
//
// `kOutputDoubledSheet` LOST ITS TWO LIVE WITNESSES TO THAT ARM and the arm
// has now lost them too, which is worth saying plainly because it reads like a
// loss of coverage and is not: both poses RESOLVE, so neither assertion has
// anything to say about them. A pose that passes every assertion is the goal
// arriving, not coverage eroding ([[a-witness-is-a-failing-pose]]). What holds
// the names in place is `TheAssertionWorkListStillFailsOnANamedPoseEach`
// (`b3_remove_overlaps3_test.cpp`), which enumerates the list.
//
// SO THESE TESTS BRANCH ON THE RAISE, NOT ON A MACRO. `RunCatchingAssertion`
// returns the raise text in an assert build and an empty string everywhere
// else, so ONE source grades both configurations and each pin says which build
// it measured. A `#if` here would pin an assert-build value into a release run,
// which has gone red twice.
//
// THE ONE THING THAT SHAPE CANNOT SEE, said here rather than left for a reader
// to find: if the assertion were DELETED rather than satisfied, an assert build
// would stop raising and take the release arm. That no longer hides anything,
// because the RELEASE arm now carries the whole claim - `resolved == false` is
// a branch, not an assertion, so it reads the same in every configuration. The
// raise arm pins WHICH claim; the release arm pins THAT it failed. What guards
// the name itself is `TheAssertionWorkListStillFailsOnANamedPoseEach`
// (`b3_remove_overlaps3_test.cpp`), which enumerates the list.
//
// `strip` AND `stack.inside` ARE PINNED AT THEIR TRUTH; `stack.pocket` IS
// PINNED AS IT BEHAVES, with its targets written beside each wrong reading.
// When the shared-rim walk defect lands, `stack.pocket` should RESOLVE at
// volume 56, genus 0, ONE component with its shaft floor still there, and its
// test RED. That red is the announcement.

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "../src/disjoint_sets.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::vec3;

b3pose::Pose StripPose() {
  return b3pose::Pose{
      "strip",
      {{Manifold::Cube(vec3(4, 4, 2)), false},
       {Manifold::Cube(vec3(2, 4, 2)).Translate(vec3(1, 0, 2)), false}}};
}

b3pose::Pose StackInsidePose() {
  return b3pose::Pose{
      "stack.inside",
      {{Manifold::Cube(vec3(4, 4, 2)), false},
       {Manifold::Cube(vec3(4, 4, 2)).Translate(vec3(0, 0, 2)), false},
       {Manifold::Cube(vec3(2, 2, 2)).Translate(vec3(1, 1, 2)), false}}};
}

/// THE NEGATIVE CONTROL FOR THE BURIED-STOP RULE: `stack.inside` with the
/// block turned into a HOLE. The slab covers the plate exactly and carries a
/// `2 x 2 x 2` square shaft right through it, so the plate's top face is
/// covered on all three of its halfedges and the region under the shaft is
/// NOT covered - a real void, whose floor is the plate's top and must survive.
///
/// The stop is the same SHAPE as `stack.inside`'s and the opposite ANSWER: an
/// in-plane edge where a partner sheet ends, strictly inside the plate's top
/// triangle. What differs is the one thing the rule reads - the shaft's floor
/// corners are ON the emitted surface, so their `i03` is nonzero, and the stop
/// blocks. If the rule were "a covered-and-blocked face fuses", or "a stop
/// whose partner fused does not block", this pose would lose its shaft floor.
b3pose::Pose PocketPose() {
  return b3pose::Pose{
      "stack.pocket",
      {{Manifold::Cube(vec3(4, 4, 2)), false},
       {Manifold::Cube(vec3(4, 4, 2)).Translate(vec3(0, 0, 2)) -
            Manifold::Cube(vec3(2, 2, 2)).Translate(vec3(1, 1, 2)),
        false}}};
}

/// The control: the covering part widened to the WHOLE top face, so the
/// anti-parallel contact is FULL. `strip` with the bar widened, and
/// `stack.inside` with the block deleted.
b3pose::Pose FullContactPose() {
  return b3pose::Pose{
      "full",
      {{Manifold::Cube(vec3(4, 4, 2)), false},
       {Manifold::Cube(vec3(4, 4, 2)).Translate(vec3(0, 0, 2)), false}}};
}

/// One run of the operator, with the assert build's raise caught rather than
/// escaping. `raised` is empty in every configuration that does not compile
/// `DEBUG_ASSERT`, which is what the tests branch on.
struct OperatorRun {
  std::string raised;
  bool resolved = false;
  Impl out;
#ifdef MANIFOLD_DEBUG
  // THE ODD LISTS, BECAUSE AN ASSERTION NAME ALONE CANNOT SAY WHICH WAY A ROW
  // MOVED (preamble 8.815). `DEBUG_ASSERT` throws, so in an ASSERT build the
  // name is the FIRST failure and nothing after it - a change that closes one
  // half of a pose's accounting makes the other half's name appear, and that
  // is indistinguishable from a trade unless the underlying sets are read.
  // Populated whatever the build; only an ASSERT build fills `raised`.
  manifold::ParityTally tally;
#endif
};

OperatorRun Operate(const b3pose::Pose& pose) {
  const Impl in = b3pose::PoseInput(pose);
  OperatorRun run;
  run.raised = b3pose::RunCatchingAssertion([&] {
#ifdef MANIFOLD_DEBUG
    run.out =
        manifold::RemoveOverlaps3D(in, nullptr, &run.resolved, &run.tally);
#else
    run.out = manifold::RemoveOverlaps3D(in, nullptr, &run.resolved);
#endif
  });
  return run;
}

/// The odd lists as one line, for a fixture that pins an assertion NAME.
std::string OddLists(const OperatorRun& run) {
#ifdef MANIFOLD_DEBUG
  if (!run.tally.has_value()) return "odd=NOTCOMPUTED";
  std::string out = "oddEdges=[";
  for (const int e : run.tally->oddSourceEdges) out += std::to_string(e) + " ";
  out += "] oddPairs=[";
  for (const auto& p : run.tally->oddFacePairSegments)
    out += std::to_string(p.first) + "," + std::to_string(p.second) + " ";
  return out + "]";
#else
  (void)run;
  return "odd=NOTALLY";
#endif
}

/// THE INPUT IS THE SHAPE THIS FILE CLAIMS IT IS - checked, not asserted in
/// prose, because every reading below is about that configuration.
void CheckInput(const b3pose::Pose& pose, bool sameFacingToo, double volume) {
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_TRUE(in.IsManifold());
  ASSERT_TRUE(in.Is2Manifold());
  EXPECT_TRUE(
      manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite));
  EXPECT_EQ(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame),
            sameFacingToo);
  const Manifold truth = b3pose::TruthSolid(pose);
  EXPECT_EQ(truth.Volume(), volume);
  EXPECT_EQ(truth.Genus(), 0);
  EXPECT_EQ(truth.Decompose().size(), 1u);
}

// A `2 x 4 x 2` BAR ACROSS THE PLATE - ONE PARTIAL ANTI-PARALLEL CONTACT, AND
// IT NOW COMES OUT RIGHT.
//
// MEASURED 2026-08-13 by `cru-fuse-tile`, in ITS OWN worktree, BOTH
// configurations and identically, `MANIFOLD_PAR=OFF`: no raise, `resolved`,
// volume 48, symmetric difference 0, genus 0, ONE component, no coplanar
// overlap of either facing, `IsManifold` and `Is2Manifold` on the RAW output.
// Before this lane it was `resolved == false` with the pass-through - 24
// triangles, genus -1, two components, the anti-parallel coincidence still in
// the surface - and before `cru-fuse-receipt` it was that same surface with
// `resolved == true` on it.
//
// WHAT THE FIX WAS, so this pose is not read as a snapshot. The monotone
// unfuse loop in `FindCoplanarFusion` stood the whole fuse down whenever any
// anti-parallel partner of a fused face SURVIVED, which is every partial
// contact. It is gone; what replaces it is `FusedTileAtChord`, which asks
// whether the TILE that meets a chord is dead rather than whether the FACE is
// fused - the two agree at a full contact and disagree at a partial one. Three
// smaller things landed with it, each measured on this pose: a coplanar
// NEIGHBOUR is not a continuation of the sheet unless the source edge actually
// runs into it, a chord named by the pierced face itself ENDS at that face's
// own rim, and a source edge with a fused face is emitted by the chords rather
// than as pieces.
//
// WHAT WOULD HAVE DISAGREED: if any of that were reading "a coincident contact
// exists" rather than "this tile is dead",
// `TheFullContactTwinFusesAndIsTheControl` below - this pose with the bar
// widened until the contact is FULL - would move. It is byte-identical in
// verdict, volume, genus and component count through the whole change.
TEST(StackStrip, TheStripFusesItsPartialContactAndReachesTheUnion) {
  CheckInput(StripPose(), /*sameFacingToo=*/false, 48.0);
  const Manifold truth = b3pose::TruthSolid(StripPose());
  const OperatorRun run = Operate(StripPose());
  // NO RAISE IN AN ASSERT BUILD, which is the line that says the two
  // configurations agree on this input.
  EXPECT_TRUE(run.raised.empty()) << run.raised;
  if (!run.raised.empty()) return;
  EXPECT_TRUE(run.resolved);
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(run.out, manifold::SheetFacing::kEither));
  // The RAW output, before anything tidies it - the operator's own tail has
  // already run by here, and nothing else has.
  EXPECT_TRUE(run.out.IsManifold());
  EXPECT_TRUE(run.out.Is2Manifold());
  const Manifold emitted =
      Manifold::FromImpl(std::make_shared<Impl>(std::move(run.out)));
  EXPECT_EQ(emitted.Volume(), 48.0);
  EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, truth), 0.0);
  EXPECT_EQ(emitted.Genus(), 0);
  EXPECT_EQ(emitted.Decompose().size(), 1u);
}

// THREE COINCIDENT SHEETS IN ONE PLANE - plate, slab covering it exactly, and a
// block inside the slab whose bottom is the third sheet.
//
// *** IT NOW REACHES ITS TRUTH, AND THIS TEST PINS THAT
// (`cru-fuse-blocked`, 2026-08-13, my own worktree, `MANIFOLD_PAR=OFF`, BOTH
// configurations and identically): no raise, `resolved`, volume 64, symmetric
// difference 0, genus 0, ONE component, `IsManifold`/`Is2Manifold` on the RAW
// output, and no coplanar overlap of EITHER facing. *** All six faces in the
// plane `z = 2` go - the plate's two tops, the slab's two bottoms and the
// block's two bottoms - and what is left is the plate's sides and bottom plus
// the slab's sides and top: the truth box `[0,4]^2 x [0,4]`.
//
// WHAT IT USED TO DO, kept because the transition is the point of this file.
// The plate's top triangles are COVERED on all three halfedges (by the slab's
// bottom, which coincides with them exactly) and were also `blocked`, because
// the BLOCK's bottom rim is a partner sheet's own boundary stopping strictly
// inside them. A face that is covered-and-blocked is a keep taken without an
// answer, and fusing its partner while keeping it leaves a doubled sheet with
// one side removed - an open chain in the assert build, a HANG in Release - so
// `FindCoplanarFusion` stood the WHOLE fuse down and published the
// pass-through: volume 72 against a truth of 64, symmetric difference -8,
// genus -2, THREE components, with `kCoincidentContactRemoved` raised in an
// assert build and `resolved == false` in Release. Before THAT arm existed it
// was worse and quieter - `resolved == true` over volume 64 with the wall
// still in it.
//
// WHAT DECIDED THE KEEP: a stop STRICTLY INSIDE THE SOLID is not a stop of the
// coverage. The block's bottom rim bounds a region that is covered TWICE - by
// the slab from above and by the block - not a hole, and the operator can tell
// the difference without new geometry, because a hole in the coverage is a
// VOID whose wall meets this plane, so the stop's endpoints would be on the
// emitted surface. Here they are buried: `i03 == 0` at all four of
// `(1,1,2)`, `(3,1,2)`, `(1,3,2)`, `(3,3,2)`. `stack.pocket` below is the same
// shape of stop with the opposite reading.
//
// THE BLOCK IS WHAT USED TO STOP THE FUSE, through a contact it is not
// obviously part of: the plate's top face has TWO anti-parallel partners here,
// the slab's bottom (full) and the block's bottom (partial). The control below
// is this pose with the block deleted.
TEST(StackStrip, TheThreeSheetStackFusesAllThreeSheetsAndReachesTheUnion) {
  // `sameFacingToo` is TRUE here and false for the strip, so the two fixtures
  // take both values of that field rather than being uniform in it: the block's
  // bottom and the slab's bottom are coincident and BOTH face `-z`.
  CheckInput(StackInsidePose(), /*sameFacingToo=*/true, 64.0);
  const Manifold truth = b3pose::TruthSolid(StackInsidePose());
  const OperatorRun run = Operate(StackInsidePose());
  // NO RAISE IN AN ASSERT BUILD, which is the line that says the two
  // configurations agree on this input.
  EXPECT_TRUE(run.raised.empty()) << run.raised;
  if (!run.raised.empty()) return;
  EXPECT_TRUE(run.resolved);
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(run.out, manifold::SheetFacing::kEither));
  // The RAW output, before anything tidies it - the operator's own tail has
  // already run by here, and nothing else has.
  EXPECT_TRUE(run.out.IsManifold());
  EXPECT_TRUE(run.out.Is2Manifold());
  const Manifold emitted =
      Manifold::FromImpl(std::make_shared<Impl>(std::move(run.out)));
  EXPECT_EQ(emitted.Volume(), 64.0);
  EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, truth), 0.0);
  EXPECT_EQ(emitted.Genus(), 0);
  EXPECT_EQ(emitted.Decompose().size(), 1u);
}

// THE NEGATIVE CONTROL FOR THE BURIED-STOP RULE, AND IT PINS TODAY'S ANSWER
// RATHER THAN A TARGET.
//
// `stack.pocket` is `stack.inside` with the block turned into a HOLE: the slab
// still covers the plate exactly, and a `2 x 2 x 2` shaft goes right through
// it, so the plate's top face is covered on all three halfedges while the
// region under the shaft is a real VOID whose floor is that face. The plate's
// top must NOT fuse - dropping it would put a hole in the surface - and the
// stop that says so is the same SHAPE as `stack.inside`'s with the opposite
// reading of the one field the rule looks at: `i03 == 1` at the shaft's floor
// corners, because they are on the emitted surface.
//
// MEASURED 2026-08-13 (`cru-fuse-blocked`, my own worktree, both
// configurations): the four stops read `i03 = 1,1` and BLOCK, so the plate's
// top stays covered-and-blocked and the whole fuse stands down. DEBUG+ASSERT
// raises `kFacePairSegmentParity` (it raised `kEdgeWalkArrives` until
// `cru-claude-narrowewa` narrowed that assertion on 2026-09-08); RELEASE
// returns `resolved == false` and publishes
// the pass-through - volume 56, symmetric difference 0, genus 0, TWO
// components, with the interface emitted from both sides.
//
// *** SO THIS FIXTURE CANNOT YET GRADE THE THING IT EXISTS FOR, AND THAT IS
// THE FINDING. *** The pose fails an EARLIER assertion before the fuse's
// answer can reach the output, and `!consistent` then clears the fusion and
// publishes
// the input. Measured with the block arm DELIBERATELY DISABLED - every stop
// relaxed - this pose's output does not move, `b3_remove_overlaps3_test` is
// still 155/155 and the 1,657-pose ledger is still byte-unchanged. **Nothing
// in the tree can currently tell a correct block from a deleted one.** That is
// why the arm is kept rather than deleted on the evidence: it is the shape
// `cru-fuse-partial` named as the unreachable shared-rim class, and when that
// walk defect is fixed this test is what turns into a real grade - volume 56
// with ONE component and the shaft floor still there.
TEST(StackStrip, APocketAboveACoveredFaceStillBlocksTheFuse) {
  CheckInput(PocketPose(), /*sameFacingToo=*/false, 56.0);
  const Manifold truth = b3pose::TruthSolid(PocketPose());
  const OperatorRun run = Operate(PocketPose());
  // The early-return guard that stood here pinned the old raise
  // (`kFacePairSegmentParity`) as a green path. It is deleted
  // (`cru-claude-landmove`, 2026-10-24): the pose resolves now, so a raise is
  // a regression and must red.
  ASSERT_TRUE(run.raised.empty()) << run.raised;
  // *** RE-PINNED TO THE TARGETS by `cru-claude-landmove`, 2026-10-24
  // (owner-approved landing bookkeeping): under the per-part move the pose
  // resolves with the shaft floor kept and ONE component, which is the grade
  // the header says this fixture exists for. The "target" comments were the
  // re-pin instruction. ***
  EXPECT_TRUE(run.resolved);
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(run.out, manifold::SheetFacing::kEither));
  EXPECT_TRUE(run.out.IsManifold());
  EXPECT_TRUE(run.out.Is2Manifold());
  const Manifold emitted =
      Manifold::FromImpl(std::make_shared<Impl>(std::move(run.out)));
  // THE MATERIAL IS ALL THERE AND THE SURFACE IS DOUBLED - the pass-through's
  // own numbers. If the buried-stop rule ever widened to this pose, the shaft
  // floor would go and the FIRST of these would move.
  //
  // A BAND, NOT AN EQUALITY, AND THE FLOOR IS WHY. This is the only pose in
  // the file whose parts come out of a boolean SUBTRACT, so the shaft's own
  // triangulation is what the volume is summed over: RELEASE reads
  // 55.999999999999993, one ulp under, where every other pin here is exact.
  // The band is 1e-9 against an arithmetic floor near 1e-14 (about sixty
  // triangles of coordinates up to 4) and against a defect size of 8 - losing
  // the shaft floor would fill the shaft. The symmetric difference below is
  // the exact statement and it stays an equality.
  EXPECT_NEAR(emitted.Volume(), 56.0, 1e-9);
  EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, truth), 0.0);
  EXPECT_EQ(emitted.Genus(), 0);
  EXPECT_EQ(emitted.Decompose().size(), 1u);
}

// THE CONTROL, AND IT IS THE ONE THAT COULD HAVE DISAGREED. Widen the covering
// part until the anti-parallel contact is FULL and the fuse fires: no face is
// blocked, no partner keeps a remainder, the monotone loop unfuses nothing, and
// the wall leaves the surface.
//
// MEASURED 2026-08-13 by `cru-fuse-receipt`, BOTH configurations and
// identically, and UNCHANGED by the receipt arm: no raise, `resolved == true`,
// volume 64, symmetric difference 0, genus 0, ONE component, and NO coplanar
// overlap of either facing in the output. That is the answer the two tests
// above should give.
//
// AND IT IS THE CONTROL FOR THE RECEIPT ARM AS WELL AS FOR THE CAUSE. The arm
// fires on a contact the fuse STOOD DOWN on; here the fuse FIRES, so the
// contact is not on its list at all. If the arm were reading "a coincident
// contact exists" rather than "one survived", this test would red.
//
// WHAT WOULD MAKE THIS FAIL: a fuse that stands down for any reason other than
// the partial/blocked scope - then this full contact would keep its wall too,
// and the cause named in this file's header would be the wrong one.
TEST(StackStrip, TheFullContactTwinFusesAndIsTheControl) {
  CheckInput(FullContactPose(), /*sameFacingToo=*/false, 64.0);
  const Manifold truth = b3pose::TruthSolid(FullContactPose());
  const OperatorRun run = Operate(FullContactPose());
  // THE ASSERT BUILD MUST NOT RAISE HERE EITHER, and this line is what says the
  // two builds agree on this input while disagreeing on the two above.
  EXPECT_TRUE(run.raised.empty()) << run.raised;
  if (!run.raised.empty()) return;
  EXPECT_TRUE(run.resolved);
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(run.out, manifold::SheetFacing::kEither));
  EXPECT_TRUE(run.out.IsManifold());
  EXPECT_TRUE(run.out.Is2Manifold());
  const Manifold emitted =
      Manifold::FromImpl(std::make_shared<Impl>(std::move(run.out)));
  EXPECT_EQ(emitted.Volume(), 64.0);
  EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, truth), 0.0);
  EXPECT_EQ(emitted.Genus(), 0);
  EXPECT_EQ(emitted.Decompose().size(), 1u);
}

// ===========================================================================
// THE MUTUAL OVERHANG - THE CONFIGURATION THIS FILE'S FOUR SHAPES DO NOT HAVE,
// AND THE ONE THAT SEPARATES A CAPABILITY FROM A REMOVAL DEFECT
// (`cru-tile-granularity`, 2026-08-13).
//
// EVERY WORKING PARTIAL CONTACT ABOVE IS A CONTAINED ONE: the bar's footprint
// lies inside the plate's top (`strip`), the block's inside the slab's
// (`stack.inside`), the block's inside the plate's
// (`TwoBoxesFaceToFaceWithAnOverhang`). The case none of them expresses is a
// MUTUAL overhang - each sheet sticks out past the other, so the overlap is a
// proper subset of BOTH and NEITHER sheet is contained or buried.
//
// WHY IT IS HERE. `cru-fusion-rank-chunk` closed with the verdict that no
// mechanism can remove one of two coincident SAME-FACING sheets on a partial
// footprint where neither is buried, and named the anti-parallel branch as the
// place to measure next because `TwoBoxesFaceToFaceWithAnOverhang` was "still
// red". It is GREEN, and has been since 2026-08-11. These three tests are what
// replaces that verdict with measurements.
//
// TWO AXES, EACH TAKING BOTH VALUES, so the fixture can express the class it
// guards: FACING (same / anti-parallel) x how the two sheets' BOUNDARY RIMS
// meet (CROSSING, or a BAND whose rims are COLLINEAR with the partner's).

/// A MUTUAL OVERHANG POSE. `a` and `b` are two boxes; `bz` puts the second
/// beside the first (same-facing, both `z` ranges equal) or on top of it
/// (anti-parallel, the two facing sheets meeting at `z = 2`).
b3pose::Pose OverhangPose(const char* name, vec3 sizeB, vec3 posB) {
  return b3pose::Pose{name,
                      {{Manifold::Cube(vec3(4, 4, 2)), false},
                       {Manifold::Cube(sizeB).Translate(posB), false}}};
}

// THE REFUTATION, AND IT IS A PASSING WITNESS: A SAME-FACING COINCIDENT
// PARTIAL OVERLAP WHERE NEITHER SHEET IS BURIED COMES OUT EXACTLY RIGHT.
//
// Two slabs with the SAME `z` range and CROSSING footprints - `[0,4]x[0,4]` and
// `[2,6]x[2,6]`, both `z` in `[0,2]`. Their top faces are coincident and
// SAME-FACING and so are their bottoms; the overlap `[2,4]x[2,4]` is a proper
// subset of both sheets, and each sheet carries part of the union's boundary
// outside it. Exactly one of the two coincident tiles may be emitted over the
// overlap, and the operator emits exactly one.
//
// NOTHING NEW DECIDES IT. The fuse is idle here - it is scoped to the
// ANTI-PARALLEL contact, so `CoplanarContactFace` declines every record - and
// the removal is the ordinary per-crossing retention: the partner's walls
// pierce this face TRANSVERSALLY along the overlap's boundary, `i12` keeps the
// outermost of a tied stack in `CoincidentSheetOrder`'s order, and the face
// contributes only the piece its retained crossings and included corners
// bound. THAT IS TILE GRANULARITY, and it is what the operator has always had.
//
// WHAT THIS WOULD READ IF THE CAPABILITY WERE ABSENT: a doubled sheet over
// `[2,4]x[2,4]`, i.e. `HasCoplanarOverlap` on the output, or a volume of 56
// over a surface of genus -1 in two components - which is what the two poses
// below actually do.
//
// THIS GEOMETRY IS `cop.slab.cross` and the committed ledger already grades it
// `ok`. What the ledger cannot say is WHAT it proves; that is this test.
TEST(StackStrip, TheSameFacingMutualOverhangReachesItsTruth) {
  const b3pose::Pose pose =
      OverhangPose("same.cross", vec3(4, 4, 2), vec3(2, 2, 0));
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_TRUE(in.IsManifold());
  ASSERT_TRUE(in.Is2Manifold());
  // SAME-FACING and nothing else - the fuse's branch is not in this pose.
  EXPECT_TRUE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame));
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite));
  const Manifold truth = b3pose::TruthSolid(pose);
  ASSERT_EQ(truth.Volume(), 56.0);
  OperatorRun run = Operate(pose);
  EXPECT_TRUE(run.raised.empty()) << run.raised;
  if (!run.raised.empty()) return;
  EXPECT_TRUE(run.resolved);
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(run.out, manifold::SheetFacing::kEither));
  EXPECT_TRUE(run.out.IsManifold());
  EXPECT_TRUE(run.out.Is2Manifold());
  const Manifold emitted =
      Manifold::FromImpl(std::make_shared<Impl>(std::move(run.out)));
  EXPECT_EQ(emitted.Volume(), 56.0);
  EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, truth), 0.0);
  EXPECT_EQ(emitted.Genus(), 0);
  EXPECT_EQ(emitted.Decompose().size(), 1u);
}

// THE ANTI-PARALLEL MUTUAL OVERHANG NOW ANSWERS, AND THE TARGETS THIS PIN
// CARRIED ARE THE ASSERTIONS.
//
// The plate `[0,4]x[0,4]x[0,2]` with a box `[2,6]x[2,6]x[2,4]` on top: the same
// crossing footprints as the test above, with the second part lifted so the two
// coincident sheets FACE EACH OTHER. The fuse's own branch, its own facing, and
// the covering footprint is NOT contained. It used to FAIL while every
// CONTAINED anti-parallel contact in this file resolved.
//
// *** RE-POINTED 2026-08-24 (`cru-claude-grazeface`) ON ITS OWN INSTRUCTION -
// *** "when this goes green it should be `resolved` at volume 64, genus 0, ONE
// component, no coincidence in the output - and this test RED, which is the
// announcement." Every one of those targets is met and each is now the
// assertion rather than a comment beside its opposite. This pose is
// `cop.butt.diag.z` by another name; the cause is that a grazed-edge split now
// follows the row's own ARC into whichever face of the grazed edge it enters,
// instead of asking only the face the crossing list RECORDED.
//
// AND THE SYMMETRIC DIFFERENCE IS STILL BLIND HERE, WHICH IS WHY THE
// COINCIDENCE AND THE COMPONENT COUNT ARE ASSERTED SEPARATELY. The two parts
// only TOUCH, so the pass-through a failed run publishes has exactly the
// truth's MATERIAL - its symmetric difference is 0 - while its SURFACE carries
// the doubled anti-parallel sheet in two components. A regression graded by
// volume or by symmetric difference alone would score it perfect.
TEST(StackStrip, TheAntiParallelMutualOverhangResolvesWithNoDoubledSheet) {
  const b3pose::Pose pose =
      OverhangPose("anti.cross", vec3(4, 4, 2), vec3(2, 2, 2));
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_TRUE(in.IsManifold());
  ASSERT_TRUE(in.Is2Manifold());
  // The FUSE's own facing, and no same-facing pair at all.
  EXPECT_TRUE(
      manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite));
  EXPECT_FALSE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame));
  const Manifold truth = b3pose::TruthSolid(pose);
  ASSERT_EQ(truth.Volume(), 64.0);
  OperatorRun run = Operate(pose);
  // NOTHING RAISES NOW, in every build - the arm this used to allow was
  // `kSourceEdgeParity`, which is exactly the assertion the repair closes, so
  // permitting it would let an assert build skip the whole body silently.
  EXPECT_TRUE(run.raised.empty()) << run.raised;
  if (!run.raised.empty()) return;
  EXPECT_TRUE(run.resolved);
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(run.out, manifold::SheetFacing::kEither));
  EXPECT_TRUE(run.out.IsManifold());
  EXPECT_TRUE(run.out.Is2Manifold());
  const Manifold emitted =
      Manifold::FromImpl(std::make_shared<Impl>(std::move(run.out)));
  EXPECT_EQ(emitted.Volume(), 64.0);
  EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, truth), 0.0);
  EXPECT_EQ(emitted.Genus(), 0);
  EXPECT_EQ(emitted.Decompose().size(), 1u);
}

// A COINCIDENT RIM RUNNING ALONG THE PARTNER'S OWN RIM FAILS THE WALK IN BOTH
// FACINGS - SO THE BLOCKER AT THE DYADIC WITNESSES IS NOT A SAME-FACING RANK.
//
// The same two boxes as the two tests above with the second slid so its `y`
// range EQUALS the first's. The overlap becomes a BAND, and the two sheets'
// boundary rims at `y = 0` and `y = 4` are COLLINEAR and overlapping instead of
// crossing. `dyadic.1` and `dyadic.5` are this configuration at cube scale, and
// both fail the same assertion.
//
// THE LOAD-BEARING PAIR: the SAME-FACING band and the ANTI-PARALLEL band fail
// at `kEdgeWalkArrives` identically, and the anti-parallel one carries NO
// same-facing coincidence at all (checked below). A missing same-facing rank,
// or a missing same-facing tile removal, cannot explain a failure that occurs
// where no same-facing coincidence exists.
//
// AND THE CONTROL THAT COULD HAVE DISAGREED: move the rims off each other -
// the same band with the second part made WIDER in `y`, so its rims are free -
// and the failure stops being the walk in both facings. The rim configuration,
// not the facing and not the partiality, is what selects the walk failure.
// (BOTH free-rim rows now RESOLVE AT THEIR EXACT TRUTH - `same.band.free` since
// 2026-08-15 and `anti.band.free` since 2026-08-23; see the rows themselves.
// That strengthens the claim rather than touching it: the control is now graded
// on the SOLID, and what still fails the walk is exactly the collinear pair.)
//
// SAMPLE SIZE, said plainly: FOUR constructed collinear-rim poses (these two
// plus `dyadic.1` and `dyadic.5`, both committed) and TWO free-rim controls.
// That is a twin isolation, not a law about the ledger.
TEST(StackStrip, ACollinearCoincidentRimFailsTheWalkInBothFacings) {
  struct Case {
    const char* name;
    vec3 sizeB, posB;
    bool sameFacing;
    /// The assertion this pose raises, or `nullptr` where it RESOLVES. The
    /// field takes both kinds of value since 2026-08-15, which is what keeps
    /// this fixture able to express the class it guards.
    const char* expected;
  };
  const Case cases[] = {
      // COLLINEAR RIMS - the band's edges lie along the partner's own rims.
      // RE-PINNED 2026-08-17 through BOTH measured landings. At
      // `3d10bf74657169d6b39f93a42e1bd6faa99011c6`,
      // `RunAlongARimEntersThePartner` made this along-rim walk arrive and
      // moved the first raise from `kEdgeWalkArrives` to `kSourceEdgeParity`.
      // At `1f4eb3c270dda53edafa6901c3c1cece777e7e3f`,
      // `AppendRowDelivery` cleared all five odd source edges while leaving the
      // eleven odd face-pair segments unchanged, exposing
      // `kFacePairSegmentParity`. The assert build shows only the first raise,
      // so this pin records which symbol fires first rather than which states
      // exist. It does not prove the pose is repaired. The pose remains
      // unresolved with eleven odd face-pair segments.
      // **IT RESOLVES AS OF 2026-08-24** (`cru-claude-clipend`), and the pin
      // moved on the red this test printed. What closed is which end of its
      // clip an in-plane row carries: it now names the end that is not a
      // SOURCE VERTEX of the mesh - the end nothing else produces - instead of
      // the end `Intersect` happened to construct or the clip's low end in the
      // stored halfedge's direction. On a flat coincident wall that is the only
      // end of the clip that becomes an output vertex, so the eleven odd
      // face-pair segments this row used to carry had nowhere to cut. The row
      // is graded on the SOLID now rather than on an assertion name, which is
      // the stronger pin.
      {"same.band.collinear", vec3(4, 4, 2), vec3(2, 0, 0), true, nullptr},
      // *** RE-PINNED `kEdgeWalkArrives` -> `kSourceEdgeParity` 2026-08-25
      // (`cru-claude-armE`). *** `RemoveOverlaps3D` scopes the arrival law away
      // from a coincident anti-facing contact, which is exactly what this row
      // IS - the `anti` prefix is the pose's own name for it - so its first
      // raise moves on to the next claim. 8.815 relocation and NOT a loss: the
      // row still does not resolve, its published solid is unmoved, and the
      // `RIM` readout below still prints
      // `oddEdges=[13 21 34 40 42 62]` for it, character for character, under a
      // base-source library and under this one alike. What the walk was
      // reporting here is the case the scope names: `he34` lies in the contact
      // plane and its rows carry no step while the endpoint labels differ.
      // *** MOVED FROM `kSourceEdgeParity` TO THE RESOLVING ROW 2026-08-26
      // (`cru-claude-splitcount`), which is the direction the old row's own
      // trailing comment named as the target ("target true, at the truth").
      // *** `he34`'s two endpoint labels still differ and its rows still carry
      // no step - nothing about the walk moved. What moved is one level up:
      // step 6 charged `|i03|` at an endpoint the assembly's
      // `boundaryEndpointSuppressed` (since deleted) debited, so the pose
      // failed
      // before the walk's reading could be acted on. It is graded on the SOLID
      // here, not
      // on the receipt - symmetric difference exactly 0, one component, and
      // both odd lists empty - so this row cannot be satisfied by a
      // pass-through.
      {"anti.band.collinear", vec3(4, 4, 2), vec3(2, 0, 2), false, nullptr},
      // FREE RIMS - the same band, the partner wider in `y`, so no rim of one
      // sheet lies along a rim of the other.
      // `same.band.free` MOVED from `kSourceEdgeParity` to
      // `kFacePairSegmentParity` at some point BEFORE `fdd20577`, and nothing
      // caught it: this binary is green in RELEASE either way, because
      // `run.raised` is empty there and the fallback below only asks that the
      // pose still fails - which it does. So the stale name could only red in
      // DEBUG+ASSERT, and this binary had not been run in that build.
      // CORRECTED 2026-08-14 by `cru-chord-sense`, which is NOT the lane that
      // moved it: measured in `MANIFOLD_DEBUG=ON MANIFOLD_ASSERT=OFF` where
      // both parity loops complete, this pose's odd lists are CHARACTER-
      // IDENTICAL at `fdd20577` and at that lane's tip - `oddEdges=[]
      // oddPairs=[5,10]` both times - and the DEBUG+ASSERT message is
      // character-identical too. With no odd source edge there is nothing for
      // `kSourceEdgeParity` to fire on, so the surviving half of the
      // accounting is the face-pair one, exactly as for `anti.band.free`
      // below.
      // **IT RESOLVES AS OF 2026-08-15** (`cru-bothends-land`, the both-ends
      // delivery), with BOTH odd lists EMPTY - `oddEdges=[] oddPairs=[]` -
      // where it carried `oddPairs=[5,10]` for a week. The surviving
      // face-pair half was one in-plane clip whose far end nothing delivered,
      // which is exactly what the second `AppendRowDelivery` call supplies.
      // The row is now graded on the SOLID rather than on an assertion name,
      // which is a stronger pin than the one it replaces.
      {"same.band.free", vec3(4, 6, 2), vec3(2, -1, 0), true, nullptr},
      // `anti.band.free` MOVED 2026-08-14 (`cru-overhang-tile`), from
      // `kSourceEdgeParity` to `kFacePairSegmentParity`, and the move was
      // FORWARD rather than sideways: its odd lists went from ONE odd source
      // edge plus FIVE odd face-pair segments to NONE and TWO. The contact
      // chords bounding this band are exactly what the mutual-overhang
      // retention supplies, so the source-edge half of its accounting closed
      // and the face-pair half was what was left.
      // **IT RESOLVES AS OF 2026-08-23** (`cru-claude-chordsign`), and the
      // surviving face-pair half is what closed: the in-plane retention guard
      // stopped asking the `+z`-chart tie sum `x12` whether a chord exists and
      // started asking `InPlaneChordBoundsTheOutput`, so the rows this band's
      // anti-parallel contact puts on the walk are kept or dropped by the clip
      // and the two sheets. The row is graded on the SOLID now rather than on
      // an assertion name - `raised` empty, `resolved`, symmetric difference
      // against the truth exactly 0, ONE component, and both odd lists empty -
      // which is a stronger pin than the one it replaces.
      {"anti.band.free", vec3(4, 6, 2), vec3(2, -1, 2), false, nullptr},
  };
  for (const Case& c : cases) {
    const b3pose::Pose pose = OverhangPose(c.name, c.sizeB, c.posB);
    const Impl in = b3pose::PoseInput(pose);
    ASSERT_TRUE(in.IsManifold()) << c.name;
    ASSERT_TRUE(in.Is2Manifold()) << c.name;
    // The facing field takes BOTH values across the four, and the
    // anti-parallel members carry no same-facing coincidence - which is the
    // whole argument of this test.
    EXPECT_EQ(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame),
              c.sameFacing)
        << c.name;
    EXPECT_EQ(
        manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite),
        !c.sameFacing)
        << c.name;
    OperatorRun run = Operate(pose);
    printf("RIM %-22s %s\n", c.name, OddLists(run).c_str());
    if (c.expected == nullptr) {
      // THE RESOLVING ROW, GRADED ON THE SOLID. A pose that stops raising is
      // only a win if what it publishes is right - in Release a failing pose
      // republishes the input, so "resolved" on its own cannot tell a repair
      // from a pass-through (preamble 8.82).
      EXPECT_TRUE(run.raised.empty()) << c.name << ": " << run.raised;
      EXPECT_TRUE(run.resolved)
          << c.name
          << " stopped resolving. It resolved at its exact truth from"
             " 2026-08-15, so this is a LOSS, not a re-pin.";
      if (!run.resolved || !run.raised.empty()) continue;
#ifdef MANIFOLD_DEBUG
      if (run.tally.has_value()) {
        EXPECT_TRUE(run.tally->oddSourceEdges.empty()) << c.name;
        EXPECT_TRUE(run.tally->oddFacePairSegments.empty()) << c.name;
      }
#endif
      const Manifold truth = b3pose::TruthSolid(pose);
      const Manifold emitted =
          Manifold::FromImpl(std::make_shared<Impl>(std::move(run.out)));
      EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, truth), 0.0)
          << c.name;
      EXPECT_EQ(emitted.Decompose().size(), 1u) << c.name;
      continue;
    }
    if (!run.raised.empty()) {
      EXPECT_NE(run.raised.find(c.expected), std::string::npos)
          << c.name << ": " << run.raised;
      continue;
    }
    EXPECT_FALSE(run.resolved) << c.name;  // target true, at the truth
  }
}

// WHAT "COLLINEAR RIM" IS ON THE INPUT, AND IT IS THE FIELD THE FOUR POSES
// ABOVE DIFFER IN (`cru-collinear-rim`, 2026-08-13).
//
// The test above grades the four rim poses by the assertion they raise, and an
// assertion name says nothing about the geometry that selected it. If a later
// edit moves one of those boxes the raise names would still be pinned while the
// configuration they were chosen for had quietly gone - a fixture that can no
// longer express the class it guards. This states the configuration itself, on
// the source coordinates, with no operator in the loop.
//
// A COLLINEAR RIM IS A POSITIVE-LENGTH COLLINEAR OVERLAP BETWEEN A SOURCE EDGE
// OF ONE PART AND A SOURCE EDGE OF ANOTHER. That is what puts the covered
// region's boundary THROUGH source vertices instead of across a face's
// interior, and it is the thing the free-rim controls remove while keeping the
// contact, the facing, the partiality and every coordinate an integer.
//
// WHY IT IS THE FIELD THAT MATTERS, measured by this lane: at
// `anti.band.collinear` the failing walk is `he34`, the plate's own top-face
// diagonal `(0,4,2) -> (4,0,2)`, and it carries the SAME rows with the SAME
// steps as in `anti.band.free`, which arrives. The single number that differs
// is the endpoint label at `(4,0,2)` - 0 where the vertex sits on the partner
// sheet's rim, 1 where the free-rim control puts it strictly inside the
// partner's footprint.
//
// AND OF THE TWO ANSWERS THAT VERTEX IS ASKED FOR, ONE IS GEOMETRY AND THE
// OTHER IS A TIE - which is what makes this a tie-policy question rather than a
// demand for a per-vertex quantity nothing can carry. `(4,0,2)` sits on B's own
// convex corner line, where B's floor plane `z = 2` meets its wall plane
// `y = 0`, and at `x = 4` the only axis that can decide "inside B" nearby is
// `y`. The walk queries just off the plate's top sheet, displaced along the
// source edge: along the DIAGONAL that is `(4-e, +e, 2+d)`, strictly inside B,
// answered by geometry; along the RIM edge it is `(4-e, 0, 2+d)`, exactly ON
// B's `y = 0` plane, answered by a tie. The free-rim control is the twin that
// shows this rather than asserting it - it moves that plane to `y = -1`, the
// tie stops being a tie, and the label at the same vertex changes
// ([[the-winding-outside-a-vertex-is-not-one-number]]).
//
// EXACT, NOT TOLERANT. Every coordinate here is a small integer, so the cross
// product, the dot products and the comparisons below are exact in binary64.
// There is no band and no epsilon.
bool SegmentsOverlapAlongOneLine(const vec3& a0, const vec3& a1, const vec3& b0,
                                 const vec3& b1) {
  const vec3 da = a1 - a0;
  if (manifold::la::cross(da, b1 - b0) != vec3(0.0))
    return false;  // not parallel
  if (manifold::la::cross(da, b0 - a0) != vec3(0.0))
    return false;  // not the same line
  const double len = manifold::la::dot(da, da);
  double t0 = manifold::la::dot(b0 - a0, da);
  double t1 = manifold::la::dot(b1 - a0, da);
  if (t1 < t0) std::swap(t0, t1);
  return std::min(t1, len) - std::max(t0, 0.0) > 0.0;  // positive overlap
}

/// How many pairs of source edges from DIFFERENT parts share a line over a
/// positive length. Parts are the input's connected components.
int CollinearRimPairs(const Impl& in) {
  std::vector<int> comp;
  DisjointSets uf(in.NumVert());
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    if (in.halfedge_.IsForward(h))
      uf.unite(in.halfedge_.Start(h), in.halfedge_.End(h));
  uf.connectedComponents(comp);
  std::vector<size_t> fwd;
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    if (in.halfedge_.IsForward(h)) fwd.push_back(h);
  int pairs = 0;
  for (size_t i = 0; i < fwd.size(); ++i)
    for (size_t j = i + 1; j < fwd.size(); ++j) {
      const int ai = in.halfedge_.Start(fwd[i]),
                bi = in.halfedge_.Start(fwd[j]);
      if (comp[ai] == comp[bi]) continue;  // same part - not a rim pair
      if (SegmentsOverlapAlongOneLine(
              in.vertPos_[ai], in.vertPos_[in.halfedge_.End(fwd[i])],
              in.vertPos_[bi], in.vertPos_[in.halfedge_.End(fwd[j])]))
        ++pairs;
    }
  return pairs;
}

TEST(StackStrip, TheCollinearRimIsASourceEdgeOverlapAndTheControlsHaveNone) {
  struct Case {
    const char* name;
    vec3 sizeB, posB;
    bool collinearRim;
  };
  const Case cases[] = {
      // The two the walk fails on - each part's rim runs ALONG the other's.
      {"same.band.collinear", vec3(4, 4, 2), vec3(2, 0, 0), true},
      {"anti.band.collinear", vec3(4, 4, 2), vec3(2, 0, 2), true},
      // The free-rim controls: same contact, same facing, same partiality.
      {"same.band.free", vec3(4, 6, 2), vec3(2, -1, 0), false},
      {"anti.band.free", vec3(4, 6, 2), vec3(2, -1, 2), false},
      // AND THE CROSSING-RIM PAIR, which is the reading that could have gone
      // the other way: `same.cross` RESOLVES and `anti.cross` fails a
      // DIFFERENT assertion, so if either carried a collinear rim the field
      // would not be the discriminator the sentence above says it is.
      {"same.cross", vec3(4, 4, 2), vec3(2, 2, 0), false},
      {"anti.cross", vec3(4, 4, 2), vec3(2, 2, 2), false},
  };
  for (const Case& c : cases) {
    const Impl in = b3pose::PoseInput(OverhangPose(c.name, c.sizeB, c.posB));
    ASSERT_TRUE(in.IsManifold()) << c.name;
    const int pairs = CollinearRimPairs(in);
    EXPECT_EQ(pairs > 0, c.collinearRim) << c.name << ": " << pairs;
  }
}

}  // namespace
