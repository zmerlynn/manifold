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

// WHAT IS LEFT OF THE REFLEX TWIN AFTER THE SAME-FACING CHORD ARM
// (`cru-antifacing-overhang`, 2026-08-14). `cru-reflex-step` dissected
// `reflex.mirror.55` against `reflex.notch.69` - ONE SOLID under the point
// reflection `R(p) = (4,4,4) - p`, truths equal to the last bit - and split its
// FOUR odd face-pair segments two ways: two on the pose's SAME-FACING
// coincident contact at `z = 0`, two on its ANTI-FACING one at `z = 2`, which
// is a MUTUAL OVERHANG (A's bite floor `[0,2]^2` and B's top face
// `[1,3] x [0.5,2.5]` each reach past the other).
//
// `160ce70a` LANDED THE SAME-FACING ARM AND THE SPLIT WAS EXACTLY RIGHT: the
// two `z = 0` pairs went, the two `z = 2` pairs did not move. Measured in one
// binary with the arm switchable, so the before and the after are one build and
// one instrument. THIS ROW PINS WHAT IS LEFT.
//
// *** AND IT CORRECTS THE REASON, WHICH WAS WRONG IN THREE PLACES INCLUDING A
// COMMITTED COMMENT. *** `cru-reflex-step`, its brief, and the header of
// `b3_reflexstep_dissect_test.cpp` all said the fuse cannot take the
// anti-facing half "because `FusedChordRow` needs a whole face fused and a
// mutual overhang never fuses one". MEASURED FALSE at this witness:
// `FusedChordRow` RETAINS FOUR chords at this very contact with `fusion.Fused`
// FALSE on both faces of every one of them - `cru-overhang-tile`'s CONTACT arm
// exists for exactly the mutual overhang and says so at its own definition.
//
// WHAT ACTUALLY DECLINES THE TWO ROWS is that arm's REFLEX-RIM scope, and it is
// CORRECT: beyond A's bite-floor rims the plane `z = 2` is strictly interior to
// A, so the partner tile there is buried, both sides of the chord are dead, and
// the chord bounds nothing. Widening it is 1,375 -> 1,368 with 0 gained,
// losing all four RESOLVING twins of the four failing mirrors.
//
// SO THE MISSING THING IS A POINT, NOT A CHORD. `{3,12}`'s carrier line is
// `x = 1, y = 2` and its end `(1,2,2)`; `{21,23}`'s is `x = 2, y = 0.5` with
// end `(2,0.5,2)`. Both points ALREADY EXIST as ends of RETAINED in-plane
// chords, and both already cut B's own rim halfedge there - so a repair that
// delivers them by retaining a SECOND record at the same position puts that
// source edge odd, measured both ways. The nearest existing mechanism,
// `FindCoincidentCuts`, is scoped to an ORDINARY pierce STRICTLY INSIDE a
// coincident stretch and states in its own words that it "says nothing about" a
// graze; this crossing is a graze AT the end of the stretch, so it is outside
// both scopes by declaration rather than by oversight.
//
// Full measurements, including the three refuted levers and the probe counts
// over the reflex family:
// `.claude/lane-reports/cru-antifacing-overhang-notebook.md`.

#include <string>
#include <utility>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;

const b3pose::Pose* Find(const std::vector<b3pose::Pose>& poses,
                         const std::string& name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}
}  // namespace

// THE WITNESS AND ITS CONTROL, READ OFF THE OPERATOR'S OWN `ParityTally`.
//
// A FRESH tally per call - a reused one reports the union of two calls, which
// is pinned elsewhere and is not what this row is measuring.
//
// THE TWO POSES ARE THE SAME SOLID, so the two lists below are the whole
// finding: the good frame carries none of these and the bad frame carries
// exactly two, both on the anti-facing contact. THE FIXTURE IS NOT DEGENERATE
// IN THE FIELD IT DISTINGUISHES - the odd face-pair list takes two distinct
// values across the two poses.
//
// A LANE THAT CLOSES THIS CLASS REDS THIS ROW. That is the win: re-pin it to
// the empty list and re-pin `ReflexStep.TheOperatorAnswersTheTwinTwoWays` in
// the same commit.
TEST(AntiFacing, TheWitnessKeepsOnlyItsAntiFacingSegments) {
#if defined(MANIFOLD_DEBUG)
  // Held in a LOCAL: `Find` returns a pointer INTO this vector and binding a
  // reference into a temporary dangles at the end of the full expression -
  // `cru-reflex-screen2` crashed on exactly that.
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const b3pose::Pose* witness = Find(poses, "reflex.mirror.55");
  const b3pose::Pose* control = Find(poses, "reflex.notch.69");
  ASSERT_NE(witness, nullptr) << "reflex.mirror.55 left the family";
  ASSERT_NE(control, nullptr) << "reflex.notch.69 left the family";

  {
    const Impl in = b3pose::PoseInput(*witness);
    manifold::ParityTally tally;
    bool resolved = false;
    const std::string raised = b3pose::RunCatchingAssertion(
        [&] { manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally); });
    // A `nullopt` tally is NOT an empty one - it means the pose never reached
    // the parity count, which would make every assertion below vacuous.
    ASSERT_TRUE(tally.has_value())
        << "reflex.mirror.55 no longer reaches the parity count, so this row is"
           " grading a state it was not written for.";
    // RE-PINNED 2026-08-15 (`cru-bothends-land`), AND IT IS THE WIN THIS ROW
    // ASKED FOR IN SO MANY WORDS: "Two entries fewer is a WIN - re-pin it."
    // The both-ends delivery names the pairs at the in-plane clip's FAR end
    // too, so `{3,12}` and `{21,23}` carry an even number of points and the
    // list is EMPTY. The pose RESOLVES at `vol=59 truth=59 sym=0`, genus 0,
    // one component - its exact truth - so this is not a parity closed by
    // dropping the geometry.
    EXPECT_TRUE(resolved)
        << "reflex.mirror.55 stopped resolving. It resolved at its exact truth"
           " from 2026-08-15; this is a LOSS, not a re-pin.";

    EXPECT_EQ(tally->oddSourceEdges, std::vector<int>())
        << "reflex.mirror.55 grew an odd SOURCE EDGE. Every route to its two"
           " missing points that retains a second record at a position already"
           " carrying a cut does exactly this - see the notebook's force-retain"
           " measurement on he=9 and he=25.";

    // THE TWO ANTI-FACING PAIRS ARE GONE AND THE LIST IS EMPTY. `f3` was B's
    // `x = 1` wall against `f12`, A's `y = 2` bite wall (missing end
    // `(1,2,2)`); `f21` was B's `y = 0.5` wall against `f23`, A's `x = 2` bite
    // wall (missing end `(2,0.5,2)`). BOTH MISSING ENDS ARE THE FAR END OF AN
    // IN-PLANE CLIP, which is exactly what the second `AppendRowDelivery` call
    // now delivers. The two SAME-FACING pairs that used to sit beside them,
    // `{2,11}` and `{2,20}` at `z = 0`, were closed by `160ce70a`.
    //
    // A NON-EMPTY LIST HERE IS NOW A REGRESSION IN EITHER DIRECTION, which is
    // what makes this a stronger row than the two-entry pin it replaces.
    // The empty literal is bound to a local: a `std::vector<std::pair<int,
    // int>>()` written inline hands `EXPECT_EQ`'s macro three arguments.
    const std::vector<std::pair<int, int>> kNoOddPairs;
    EXPECT_EQ(tally->oddFacePairSegments, kNoOddPairs)
        << "reflex.mirror.55's odd face-pair list is no longer empty. It was"
           " emptied by the both-ends delivery on 2026-08-15 and any entry is a"
           " regression - `{3,12}` or `{21,23}` means the second-end fan "
           "stopped"
           " reaching the far end, anything else means the same-facing arm "
           "did.";
    if (!raised.empty())
      EXPECT_NE(raised.find("kFacePairSegmentParity"), std::string::npos)
          << "reflex.mirror.55 stops somewhere else now: " << raised;
  }

  {
    const Impl in = b3pose::PoseInput(*control);
    manifold::ParityTally tally;
    bool resolved = false;
    manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally);
    ASSERT_TRUE(tally.has_value());
    EXPECT_TRUE(resolved)
        << "reflex.notch.69 STOPPED resolving. It is the same solid reflected"
           " and it is the control the witness is graded against.";
    EXPECT_EQ(tally->oddSourceEdges, std::vector<int>());
    const std::vector<std::pair<int, int>> kNone;
    EXPECT_EQ(tally->oddFacePairSegments, kNone)
        << "the CONTROL grew an odd face-pair segment. It carries the SAME"
           " anti-facing mutual overhang as the witness and the same four"
           " reflex-declined in-plane rows, so a change that reds this while"
           " leaving the witness alone has broken the good frame.";
  }
#else
  GTEST_SKIP() << "ParityTally is a DEBUG-ONLY readout (release trusts between"
                  " layers). Build with -DMANIFOLD_DEBUG=ON.";
#endif
}
