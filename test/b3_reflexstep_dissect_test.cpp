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

// ONE SOLID, TWO ANSWERS, INSIDE THE COMMITTED CORPUS (`cru-reflex-step`,
// 2026-08-14). The `notch` and `mirror` arms of the reflex family are POINT-
// REFLECTION TWINS under `R(p) = (4,4,4) - p`: the arm `[0,4]^3 \ [0,2]^3` maps
// to `[0,4]^3 \ [2,4]^3`, and the moving box at `0.5 (i,j,k)` maps to the box
// at `0.5 (4-i, 4-j, 4-k)`, so `mirror.(124 - at)` and `notch.at` are THE SAME
// SOLID differently triangulated.
//
// FOUR OF THOSE PAIRS DISAGREE, and in every one it is the `mirror` that fails.
// Equivariance is a property of the SOLID and not of the mesh, so a reflection
// is allowed to change the tiling and the tie winner; it is NOT allowed to turn
// `resolved` from 1 into 0, which is a TOTALITY failure.
//
// WHY THIS FILE EXISTS RATHER THAN A NOTE IN A LANE REPORT. The corpus holds no
// rotated or reflected variants, and the twin relation is not written down
// anywhere the build can see - `cru-reflex-screen` recorded it in prose in
// August 2026 and nothing has graded it since. A pose-level frame disagreement
// is exactly the class `cru-reflex-screen2` said its own witness could NOT
// show ("the POSE-LEVEL bit is frame-invariant here"), so it needs its own pin.
//
// PINNED AS THE CURRENT WRONG STATE. `TheTwinPairsAreOneSolid` is the invariant
// and must stay green forever. `TheOperatorAnswersTheTwinTwoWays` records
// today's disagreement, so A LANE THAT FIXES THE `mirror` SIDE WILL RED IT -
// that is the win, and the row gets re-pinned to "both resolve".
//
// THE CAUSE, DISSECTED at `reflex.mirror.55` against `reflex.notch.69`. All
// four of the witness's odd face-pair segments are ONE defect: the walk's
// threshold test `(w >= 1) != (atPoint >= 1)` decides an in-plane row bounds
// the output and the line under it writes that decision as
// `i12[k] = -selfX.x12[k]`, a DIFFERENT quantity, which is zero on an in-plane
// row at an exactly coincident contact. Two of the four are on the pose's
// SAME-FACING contact (`z = 0`) and `cru-dyadic-seventh`'s held repair closes
// them; two are on its ANTI-FACING contact (`z = 2`), which that repair's
// facing scope excludes because the FUSE owns that side - and the fuse cannot,
// because `FusedChordRow` needs a whole face fused and this contact is a MUTUAL
// OVERHANG (A's floor `[0,2]^2` and B's face `[1,3] x [0.5,2.5]` each reach
// past the other). Removing the facing scope closes all four and is REFUTED at
// the ledger: 1,366 -> 1,320, and among its 56 losses are `reflex.notch.69`,
// `.72`, `.89` and `.94` - the four RESOLVING twins of the four failing
// mirrors, none of which it gains. Full measurements:
// `.claude/lane-reports/cru-reflex-step-notebook.md`.
//
// *** THE SAME-FACING HALF IS CLOSED AND THE REASON GIVEN ABOVE FOR THE
// ANTI-FACING HALF IS FALSE. Both corrected 2026-08-14 by
// `cru-antifacing-overhang`, which measured them. ***
//
// `160ce70a` landed the same-facing chord arm, and the split above was exactly
// right: `reflex.mirror.55` goes from four odd face-pair segments to TWO, the
// two that go are the `z = 0` same-facing pair `{2,11}` and `{2,20}`, and
// `.35` and `.30` do the same. (`.52` does not - it has six and none of them
// moves, so it is a different class.) Read in ONE binary with the arm
// switchable, not across two tips.
//
// "THE FUSE CANNOT, BECAUSE `FusedChordRow` NEEDS A WHOLE FACE FUSED" IS NOT
// TRUE, and was not true when this file was written. `FusedChordRow` reaches
// the fuse through `ChordHandsOverAcrossTheRim`, whose SECOND arm needs nothing
// fused - `cru-overhang-tile` added it for exactly the mutual overhang and says
// so at its own definition. Measured at this witness: FOUR chords at that
// contact are retained with `fusion.Fused` FALSE on both faces of every one.
// What declines the two rows that carry the missing ends is that arm's
// REFLEX-RIM scope, and the scope is CORRECT - beyond A's bite-floor rims the
// plane `z = 2` is strictly interior to A, so both sides of those chords are
// dead. So the missing thing is a POINT, not a chord.
// `AntiFacing.TheWitnessKeepsOnlyItsAntiFacingSegments`
// (`b3_antifacing_dissect_test.cpp`) pins what is left and carries the
// argument and the three refuted levers.

#include <algorithm>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::vec3;

/// The four twin pairs that disagree today. `mirror` fails, `notch` resolves.
/// Enumerated BY NAME rather than derived from `124 - at`, so a change to the
/// family's index arithmetic reds this row instead of silently re-selecting
/// four different poses.
struct Twin {
  const char* mirrorName;
  const char* notchName;
  /// True where the two truth volumes agree to the LAST BIT. On the other two
  /// they differ by about 7e-15, which is the truth oracle's own rounding in
  /// two `Volume()` calls and not a difference of solids - the symmetric
  /// difference below is the check that does not care.
  bool truthsAgreeExactly;
};
// *** THE `mirrorResolves` FLAG IS DELETED, 2026-09-06 (`cru-claude-midpoint`).
// *** `cru-claude-speaker` flipped its last `false` to `true` and said plainly
// that the field had gone uniformly `true` and its `else` arm unreachable. An
// arm nothing reaches is not a guard, so the flag and the arm are gone and the
// test now asserts UNCONDITIONALLY that both sides of every pair resolve, hit
// their own truth, and agree with each other.
//
// THAT IS STRICTLY STRONGER, NOT A TIDY-UP, and the reason the old arm existed
// is preserved rather than dropped: it was there to RED on the day a
// disagreeing pair started agreeing, so the win could be re-pinned. There is no
// disagreeing pair left for it to catch. The regression in the other direction
// - a pair that agrees today stopping - was ALREADY caught by the `if` branch
// and is now caught with no flag able to switch it off.
const std::vector<Twin> kTwins = {
    {"reflex.mirror.55", "reflex.notch.69", true},
    {"reflex.mirror.52", "reflex.notch.72", true},
    {"reflex.mirror.35", "reflex.notch.89", false},
    {"reflex.mirror.30", "reflex.notch.94", false},
};

const b3pose::Pose* Find(const std::vector<b3pose::Pose>& poses,
                         const std::string& name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// `R(p) = (4,4,4) - p`, the point reflection the two arms are related by.
/// Shipped calls only - a negative uniform scale followed by a translation.
Manifold Reflected(const Manifold& m) {
  return m.Scale(vec3(-1.0)).Translate(vec3(4.0));
}
}  // namespace

// THE INVARIANT. Each pair is ONE SOLID, checked as a symmetric difference of
// the reflected truth against the partner's truth rather than as a coincidence
// of two volumes - two different solids can share a volume, and this campaign
// has been caught by a weaker check before.
TEST(ReflexStep, TheTwinPairsAreOneSolid) {
  // Held in locals: `Find` returns a pointer INTO these vectors, and binding a
  // reference into a temporary dangles the moment the full expression ends -
  // `cru-reflex-screen2` crashed on exactly that.
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  for (const Twin& twin : kTwins) {
    const b3pose::Pose* m = Find(poses, twin.mirrorName);
    const b3pose::Pose* n = Find(poses, twin.notchName);
    ASSERT_NE(m, nullptr) << twin.mirrorName << " left the family";
    ASSERT_NE(n, nullptr) << twin.notchName << " left the family";

    const Manifold mirrorTruth = b3pose::TruthSolid(*m);
    const Manifold notchTruth = b3pose::TruthSolid(*n);
    const double band =
        b3pose::kSymDiffRelBand * std::max(notchTruth.Volume(), 1.0);
    EXPECT_NEAR(
        b3pose::SymmetricDifferenceVolume(Reflected(mirrorTruth), notchTruth),
        0.0, band)
        << twin.mirrorName << " reflected through (2,2,2) is no longer "
        << twin.notchName
        << ". The two arms are point-reflection twins by construction"
           " (`ReflexPoses`), so this is a change to the family, not to the"
           " operator.";
    if (twin.truthsAgreeExactly)
      EXPECT_EQ(mirrorTruth.Volume(), notchTruth.Volume())
          << twin.mirrorName << " and " << twin.notchName
          << " no longer share a truth volume to the last bit.";
  }
}

// THE STATE OF THE FOUR PAIRS. It used to be "the operator answers one solid
// two ways and the failing side is the `mirror` in all four"; as of 2026-08-15
// THREE OF THE FOUR AGREE and the mirror side publishes the same solid as the
// notch side. `reflex.mirror.52` / `reflex.notch.72` is the one that is left.
//
// WHAT CLOSED THE THREE: the both-ends delivery (`cru-bothends-land`). The
// mirror arm's missing points are the FAR ends of in-plane clips, so the arm
// that carried the answer on the notch side and not on the mirror side was
// `Halfedges::IsForward` picking one end of the clip - and a point reflection
// reorders exactly those vertex indices. That is why one solid got two answers
// and why asking at both ends gives it one.
//
// A FAILING POSE'S RECORD CARRIES NOTHING BUT ITS BIT - `volume`, `genus` and
// `sym` are at their defaults when an assertion failed - so this row reads the
// full triple only where `resolved` is true.
TEST(ReflexStep, TheOperatorAnswersTheTwinTwoWays) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  for (const Twin& twin : kTwins) {
    const b3pose::Pose* m = Find(poses, twin.mirrorName);
    const b3pose::Pose* n = Find(poses, twin.notchName);
    ASSERT_NE(m, nullptr) << twin.mirrorName;
    ASSERT_NE(n, nullptr) << twin.notchName;

    const b3pose::PoseRecord notchRec = b3pose::RunPose(*n);
    EXPECT_TRUE(notchRec.resolved)
        << twin.notchName << " STOPPED resolving. It is the good frame of this"
        << " solid and it is the control the mirror side is graded against.";
    EXPECT_FALSE(notchRec.wrong) << twin.notchName;
    EXPECT_NEAR(notchRec.volume, notchRec.truthVolume,
                b3pose::kSymDiffRelBand * std::max(notchRec.truthVolume, 1.0))
        << twin.notchName;

    const b3pose::PoseRecord mirrorRec = b3pose::RunPose(*m);
    EXPECT_TRUE(mirrorRec.resolved)
        << twin.mirrorName << " STOPPED resolving, and " << twin.notchName
        << " is the same solid reflected. It agreed with its twin from"
           " 2026-08-15, so this is a LOSS and the operator is answering one"
           " solid two ways again.";
    EXPECT_FALSE(mirrorRec.wrong) << twin.mirrorName;
    EXPECT_NEAR(mirrorRec.volume, mirrorRec.truthVolume,
                b3pose::kSymDiffRelBand * std::max(mirrorRec.truthVolume, 1.0))
        << twin.mirrorName;
    // AND THE TWO ARMS AGREE ON THE SOLID, not merely each on its own truth.
    // `TheTwinPairsAreOneSolid` establishes the two truths are one solid
    // reflected, so agreeing with the truth on both sides is agreeing with
    // each other - stated here because "both resolve" alone would not say it.
    EXPECT_NEAR(mirrorRec.volume, notchRec.volume,
                b3pose::kSymDiffRelBand * std::max(notchRec.truthVolume, 1.0))
        << twin.mirrorName << " and " << twin.notchName
        << " both resolve but to different volumes.";
  }
}
