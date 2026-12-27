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

// THE FLUSH-RING COUNTEREXAMPLE. Four exact axis-aligned bars meet face to
// face in a square ring. Their overlap volume is zero, and the truth is one
// genus-1 component of volume 64.
//
// CURRENT STATE. The operator resolves the ring exactly. The coplanar fuse
// returns the oriented source-rim occurrence each retained contact chord
// replaces, and the allocator, delivery, weld and writer consume that same
// answer. The producer dissection and the earlier open-bag state are in
// `.claude/lane-reports/cru-codex-flushjoint-notebook.md`.
//
// HISTORY, IN PAST TENSE. At the original `cru-ring-dissect` base the two side
// bars were labelled buried, all their faces were dropped, and the operator
// silently published two slabs of volume 48 as resolved. The anchor and
// material work on 2026-08-10 made that state visible, and later clip, walk,
// and fusion work moved the counterexample to its current open-bag decline.
// None of those declines is the target. The operator remains obliged to
// resolve this valid input to the exact ring.
//
// WHAT THE SIBLING ARMS SEPARATE. Two genus-1 handles with no shared face
// plane resolve exactly. A two-bar genus-0 flush joint and two other ring
// variants still decline. The handle is therefore not the discriminator.
//
// AND NEITHER IS THE FLUSH JOINT (`cru-claude-ringsplit`, 2026-08-21, measured
// off this file's own two generator parameters). `g == 0` IS the flush joint
// and it is the only CONTACTING value of `g` that resolves - every positive
// `g`, a joint carrying real overlap volume and no flush contact at all,
// declines at `kFacePairSegmentParity`. So `ring` carries four flush joints and
// resolves while `over` carries none and declines, and the claim is false in
// both directions. The two declining halves are two different assertions, so do
// not treat them as one defect.
//
// WHAT THE `h` HALF IS. Only `h == 2` resolves; 0.5, 1, 1.5, 2.5, 3 and 4 all
// decline at `kEdgeWalkArrives`. The walk's seed and target both subtract a
// constant `1` from `sides.wMinus`, and that `1` is the multiplicity
// `1 + same-facing - opposite-facing`, which is `0` at a vertex on an exactly
// coincident opposite-facing contact. See `TheVerdictMovesUnderAnIntegerSlide
// AlongTheJoint` below, which is the smallest witness and the reason the
// four-bar arm above must not be read as a repaired flush joint.

#include "b3_pose_families.h"
#include "gtest/gtest.h"
#include "test.h"

using namespace manifold;

namespace {

Manifold Blk(double x0, double y0, double z0, double x1, double y1, double z1) {
  return Manifold::Cube(vec3(x1 - x0, y1 - y0, z1 - z0))
      .Translate(vec3(x0, y0, z0));
}

// Four bars in a square ring. `g` is how far each side bar reaches INTO the
// bar it meets: `g == 0` is FLUSH (zero overlap volume), `g > 0` is a real
// overlap. `h` is the side bars' height; at `h == 2` they are exactly as tall
// as the other two and every one of their vertices lies on another bar.
b3pose::Pose RingPose(const char* name, double g, double h) {
  return b3pose::Pose{name,
                      {{Blk(0, 0, 0, 6, 2, 2), false},
                       {Blk(0, 4, 0, 6, 6, 2), false},
                       {Blk(0, 2 - g, 0, 2, 4 + g, h), false},
                       {Blk(4, 2 - g, 0, 6, 4 + g, h), false}}};
}

// THE FIXED WITNESS. The four-bar truth and output are the same genus-1,
// one-component solid of volume 64, with exactly zero symmetric difference.
TEST(RingWrongSolid, FourBarsMeetingFlushResolvesExactly) {
  const b3pose::Pose pose = RingPose("ring", 0.0, 2.0);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_EQ(rec.truthGenus, 1);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_DOUBLE_EQ(rec.truthVolume, 64.0);
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.genus, 1);
  EXPECT_EQ(rec.components, 1);
  EXPECT_DOUBLE_EQ(rec.volume, 64.0);
  EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0);
}

// THE HEIGHT VARIANT. One unit taller side bars preserve the four flush joints
// and the handle.
//
// *** RE-PINNED 2026-10-16 (`cru-claude-rimbit`): IT RESOLVES, AT ITS EXACT
// TRUTH. *** This arm read `EXPECT_FALSE(rec.resolved)` with the instruction
// "if that is a fix, flip this to EXPECT_TRUE and read the lane notebook". The
// change is `ProtoFaceBitRetention`'s per-corner vote: a face cut only at its
// rim votes like an uncut face, at a vertex no crossing record pierces inside
// a flat facet. The TEST name is now stale and is deliberately NOT renamed, so
// the pin ledger and the gate rows keep resolving.
TEST(RingWrongSolid, TallerSideBarsFailHonestly) {
  const b3pose::PoseRecord rec = b3pose::RunPose(RingPose("tall", 0.0, 3.0));
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_EQ(rec.truthGenus, 1);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_DOUBLE_EQ(rec.truthVolume, 72.0);
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong) << "and it must never become a WRONG SOLID";
  EXPECT_EQ(rec.genus, 1);
  EXPECT_EQ(rec.components, 1);
  EXPECT_DOUBLE_EQ(rec.volume, 72.0);
  EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0);
}

// THE OVERLAP VARIANT. The same ring with the bars pushed into each other, so
// the joints carry real volume.
//
// *** RE-PINNED TO THE RESOLVING STATE by `cru-claude-landmove`, 2026-10-24
// (owner-approved landing bookkeeping). *** This arm pinned
// `EXPECT_FALSE(rec.resolved)` and asked to be flipped when it resolved. Under
// the per-part move it resolves at its exact truth. The name is an address.
TEST(RingWrongSolid, OverlappingBarsFailHonestly) {
  const b3pose::PoseRecord rec = b3pose::RunPose(RingPose("over", 0.5, 2.0));
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_EQ(rec.truthGenus, 1);
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong) << "and it must never become a WRONG SOLID";
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
  EXPECT_DOUBLE_EQ(rec.volume, rec.truthVolume);
  EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0);
}

// THE HANDLE IS NOT THE VARIABLE, HALF ONE: a genus-1 ring whose bars overlap
// and share NO face plane resolves exactly.
TEST(RingWrongSolid, HandleWithNoSharedFacePlaneResolves) {
  const b3pose::PoseRecord rec = b3pose::RunPose(
      b3pose::Pose{"ringNoCop",
                   {{Blk(0, 0, 0, 6, 2, 2), false},
                    {Blk(0, 4, 0, 6, 6, 2), false},
                    {Blk(0.5, 1.5, 0.5, 2.5, 4.5, 1.5), false},
                    {Blk(3.5, 1.5, 0.5, 5.5, 4.5, 1.5), false}}});
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_EQ(rec.truthGenus, 1);
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.genus, 1);
  EXPECT_EQ(rec.components, 1);
  EXPECT_DOUBLE_EQ(rec.volume, rec.truthVolume);
  EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0);
}

// THE HANDLE IS NOT THE VARIABLE, HALF TWO: a genus-1 solid that a second part
// really does overlap resolves exactly. Without this arm every genus-1 pose in
// the file would either fail or carry no overlap at all.
TEST(RingWrongSolid, HandleWithARealSelfOverlapResolves) {
  const Manifold ring =
      Manifold::BatchBoolean({Blk(0, 0, 0, 6, 2, 2), Blk(0, 4, 0, 6, 6, 2),
                              Blk(0, 2, 0, 2, 4, 2), Blk(4, 2, 0, 6, 4, 2)},
                             OpType::Add);
  const b3pose::PoseRecord rec = b3pose::RunPose(b3pose::Pose{
      "ringPlusBlob", {{ring, false}, {Blk(1, 0.5, 1, 3, 1.5, 3), false}}});
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_EQ(rec.truthGenus, 1);
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.genus, 1);
  EXPECT_EQ(rec.components, 1);
  EXPECT_DOUBLE_EQ(rec.volume, rec.truthVolume);
  EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0);
}

// AND THE FLUSH JOINT ALONE IS ENOUGH, WITH NO HANDLE: two bars, one joint,
// genus 0.
//
// *** RE-PINNED TO THE RESOLVING STATE by `cru-claude-splitcount`, 2026-08-26,
// TAKING THE INSTRUCTION THE OLD ARM LEFT ("if that is a fix, flip this to
// EXPECT_TRUE and read the lane notebook"). *** The arm used to say this pose
// declines and that the flush joint alone is sufficient to make it decline.
// Step 6's parity and slot counters now apply the boundary-substitution
// projection that `AppendPartialEdges` and `SizeOutput` have always applied, so
// the endpoint a source edge's own retained set does not reach stops being
// charged, and this pose resolves AT ITS EXACT TRUTH.
//
// THE RE-PIN IS STRICTLY STRONGER THAN WHAT IT REPLACES, which is why it is a
// re-pin and not a weakening: the old arm asserted two bits (`!resolved`,
// `!wrong`), and this one asserts the whole answer - genus, components, volume
// against the pose's own truth, and symmetric difference exactly zero. If the
// class regresses, this reds on the same line.
//
// THE NAME IS DELIBERATELY UNCHANGED. Renaming a `TEST` shifts every later
// ctest index (lane-preamble, and 8.8595 is what that costs), so the name is an
// address and this comment is where the state is recorded.
TEST(RingWrongSolid, TwoBarsMeetingFlushFailHonestly) {
  const b3pose::PoseRecord rec = b3pose::RunPose(b3pose::Pose{
      "lFlush",
      {{Blk(0, 0, 0, 6, 2, 2), false}, {Blk(0, 2, 0, 2, 4, 2), false}}});
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_FALSE(rec.wrong) << "and it must never become a WRONG SOLID";
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.components, 1);
  EXPECT_DOUBLE_EQ(rec.volume, rec.truthVolume);
  EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0);
}

// THE SLIDE TWIN - `cru-claude-ringsplit`, 2026-08-21. THE SHARPEST CONTROL IN
// THIS FILE, and it exists because the flush joint turned out NOT to be what
// separates the arms above.
//
// One base bar, fixed. One 2x2x2 side bar meeting it flush at `y = 2`, slid
// along that joint by INTEGER steps. Nothing about the joint changes: the same
// two faces, the same exactly coincident planes, the same contact area, the
// same triangle counts, the same exact integer coordinates. Only where the
// contact rectangle sits on the base bar's face moves - and the verdict flips.
//
// WHAT IT MEASURES. The walk seeds at `sides.wMinus[startVert] - 1` and checks
// `winding == sides.wMinus[endVert] - 1`. That `1` is the multiplicity
// `1 + same-facing - opposite-facing`, and at a vertex lying on an exactly
// coincident OPPOSITE-facing contact it is `0`. The walk is a DIFFERENCE check,
// so it only fires when the two ends of one edge disagree - which is exactly
// when the contact footprint covers ONE end of the base face's diagonal and not
// the other. `x0 == 0` and `x0 == 4` put a footprint corner on one end of the
// diagonal `(0,2,0)->(6,2,2)`; `1`, `2` and `3` put both boundary lines through
// its interior, so the steps pair up and it arrives.
//
// AND `FourBarsMeetingFlushResolvesExactly` ABOVE PASSES BY CANCELLING TWO OF
// THESE. Its side bars sit at `x` in [0,2] AND [4,6], so BOTH ends of that
// diagonal are inside a footprint, both endpoint values are wrong by the same
// one, and the difference check is satisfied. Measured: that walk carries
// `0, -1, 0` where the truth is `1, 0, 1`. Do not read the four-bar arm as
// evidence that a flush joint is handled.
//
// IF A REPAIR LANDS, THIS TEST REDS AND THAT IS ITS JOB. Flip the expectations
// and say so; a repair that fixes only one of the two failing offsets is a
// refutation rather than progress, because they are one statement with the
// ends exchanged.
//
// *** THE REPAIR LANDED AND IT TOOK BOTH ENDS, so this is the progress case and
// not the refutation case - `cru-claude-splitcount`, 2026-08-26. *** BOTH `x0
// == 0` and `x0 == 4` now resolve, together with the three that already did, so
// the verdict NO LONGER MOVES under the slide and the frame dependence this
// test was built to pin is GONE. What closed it: step 6 charged `|i03|` at an
// endpoint the assembly's `boundaryEndpointSuppressed` (since deleted) debited,
// and the footprint corner landing on a diagonal end is exactly the
// configuration where the edge's own retained set stops short of that endpoint.
//
// THE ARM IS NOW `EXPECT_TRUE` FOR ALL FIVE and `footprintReachesADiagonalEnd`
// is kept as the SEPARATOR IT NAMES, asserted to no longer separate anything.
// The truth block below it was already there and already graded the resolving
// offsets at genus 0, one component and volume 32; it now grades all five.
TEST(RingWrongSolid, TheVerdictMovesUnderAnIntegerSlideAlongTheJoint) {
  const b3pose::PosePart base = {Blk(0, 0, 0, 6, 2, 2), false};
  for (int x0 = 0; x0 <= 4; ++x0) {
    const b3pose::PoseRecord rec = b3pose::RunPose(
        b3pose::Pose{"slide", {base, {Blk(x0, 2, 0, x0 + 2, 4, 2), false}}});
    const bool footprintReachesADiagonalEnd = x0 == 0 || x0 == 4;
    EXPECT_EQ(rec.truthGenus, 0) << "x0=" << x0;
    EXPECT_DOUBLE_EQ(rec.truthVolume, 32.0) << "x0=" << x0;
    EXPECT_TRUE(rec.resolved)
        << "x0=" << x0 << " (footprint reaches a diagonal end: "
        << footprintReachesADiagonalEnd
        << "): a one-unit integer slide of one part along a joint it is "
           "already "
           "flush against must not change this verdict - read the lane "
           "notebook "
           "before re-pinning";
    EXPECT_FALSE(rec.wrong) << "x0=" << x0 << ": and never a WRONG SOLID";
    if (rec.resolved) {
      EXPECT_EQ(rec.genus, 0) << "x0=" << x0;
      EXPECT_EQ(rec.components, 1) << "x0=" << x0;
      EXPECT_DOUBLE_EQ(rec.volume, 32.0) << "x0=" << x0;
      EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0) << "x0=" << x0;
    }
  }
}

// THE SAME STATEMENT ON A SECOND AXIS, so the rule is not about `x`. The side
// bar is one unit tall and slid along `z` inside the same joint. `z0 == 0` and
// `z0 == 1` put its own coincident face on the base bar's `z = 0` or `z = 2`
// face; `z0 == 0.5` puts the whole footprint strictly inside the base face.
//
// *** RE-PINNED by `cru-claude-landmove`, 2026-10-24 (owner-approved landing
// bookkeeping): ALL THREE SLIDES RESOLVE AT THEIR EXACT TRUTH. *** This used
// to pin `resolved == (z0 == 0.5)`. Under the per-part move the two
// coincident-face slides resolve too, so the verdict no longer moves with the
// slide - which is what the `x` test above already demands. The name is an
// address.
TEST(RingWrongSolid, TheSameSlideAlongZMovesTheVerdictToo) {
  const b3pose::PosePart base = {Blk(0, 0, 0, 6, 2, 2), false};
  for (double z0 : {0.0, 0.5, 1.0}) {
    const b3pose::PoseRecord rec = b3pose::RunPose(
        b3pose::Pose{"slidez", {base, {Blk(2, 2, z0, 4, 4, z0 + 1), false}}});
    EXPECT_DOUBLE_EQ(rec.truthVolume, 28.0) << "z0=" << z0;
    EXPECT_TRUE(rec.resolved) << "z0=" << z0 << ": " << rec.raisedAt;
    EXPECT_FALSE(rec.wrong) << "z0=" << z0;
    EXPECT_EQ(rec.genus, rec.truthGenus) << "z0=" << z0;
    EXPECT_EQ(rec.components, rec.truthComponents) << "z0=" << z0;
    EXPECT_DOUBLE_EQ(rec.volume, 28.0) << "z0=" << z0;
    EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0) << "z0=" << z0;
  }
}

}  // namespace
