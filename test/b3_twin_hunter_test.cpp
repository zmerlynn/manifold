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

// THE TWIN HUNTER'S OWN TESTS, and the manually-invoked sweep.
//
// WHAT RUNS ON EVERY GATE: twelve tests over a dozen named poses, 0.63 s for
// the whole binary. WHAT DOES NOT - three sweeps, each behind its own env
// switch, each with the switch named in its skip message, because a sweep that
// silently sampled would read as full coverage:
//
//   B3_TWIN_FULL_SWEEP=1   every REFUSING pose, 490 of them, 16.1 s / 24 MB.
//                          Verdict: does a transform make it RESOLVE.
//   B3_TWIN_TOTALITY=1     every RESOLVING pose, 1,167 of them, 22.7 s /
//                          23 MB. Verdict: does a transform make it REFUSE.
//   B3_TWIN_OCTAVES=1      the same 1,167 poses over 58 octaves of whole-pose
//                          translation out to the domain edge, 13.4 s / 23 MB.
//                          Verdict: the SHAPE - at which octave does behaviour
//                          change, and does it change by refusing or by the
//                          input ceasing to be valid.
//
// The committed answer all three produced is `test/b3_twin_table.md`. A
// dissection lane picks its target from there rather than building a twin by
// hand; that table, not this binary, is the deliverable.

#include "b3_twin_hunter.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {

using b3twin::TwinReport;
using b3twin::TwinTransform;
using b3twin::Verdict;

struct Family {
  const char* name;
  std::vector<b3pose::Pose> poses;
  /// The ulp ladder's truth is two boxes by construction, and running
  /// `TruthSolid` over its `k + 1` parts would ask a boolean to union sheets
  /// one ulp apart - the question that fixture exists to pose. So it is swept
  /// without a truth reading.
  bool gradeAgainstTruth = true;
};

std::vector<Family> AllFamilies() {
  std::vector<Family> out;
  out.push_back({"random", b3pose::RandomPoses(), true});
  out.push_back({"dyadic", b3pose::DyadicPoses(), true});
  out.push_back({"cavity", b3pose::CavityPoses(), true});
  out.push_back({"reflex", b3pose::ReflexPoses(), true});
  out.push_back({"contact", b3pose::CoplanarContactPoses(), true});
  out.push_back({"adversary", b3pose::CoplanarAdversaryPoses(), true});
  std::vector<b3pose::Pose> ladder;
  for (const b3pose::UlpLadderCase& c : b3pose::UlpLadderCases())
    ladder.push_back(b3pose::UlpLadderPose(c));
  out.push_back({"ulpladder", ladder, false});
  return out;
}

/// BY VALUE, deliberately. The generators return a vector by value, so a
/// reference into one binds to a temporary that dies at the end of the
/// statement - which is a segfault inside `GetMeshGL64`, measured here before
/// this comment existed. A `Pose` is a name and some shared pointers.
b3pose::Pose FindPose(const std::vector<b3pose::Pose>& poses,
                      const std::string& name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return p;
  ADD_FAILURE() << "no pose named " << name;
  return poses.front();
}

std::string JoinTransforms(const TwinReport& rep, Verdict want) {
  std::string out;
  for (const b3twin::TwinFinding& f : rep.findings) {
    if (f.verdict != want) continue;
    if (!out.empty()) out += ",";
    out += f.transform;
    if (!f.exactInput) out += "(rounds)";
  }
  return out.empty() ? std::string("-") : out;
}

void PrintReport(const char* family, const TwinReport& rep) {
  const b3twin::TwinFinding* first = rep.FirstTwin();
  std::cout << "TWIN " << family << " " << rep.pose
            << (rep.baseResolved ? " RESOLVES" : " refuses")
            << " tri=" << rep.baseNumTri << " vol=" << rep.baseVolume
            << " | twins=" << rep.twinMoves << " wrongTwins=" << rep.wrongTwins
            << " rounding=" << rep.roundingMoves << " nudge=" << rep.nudgeMoves
            << " solid=" << rep.solidMoves << " mesh=" << rep.meshMoves
            << " vacuous=" << rep.vacuous << " inexactT=" << rep.rounding
            << " | R:" << JoinTransforms(rep, Verdict::kResolvedMoved)
            << " | S:" << JoinTransforms(rep, Verdict::kSolidMoved)
            << " | M:" << JoinTransforms(rep, Verdict::kMeshOnly);
  if (first != nullptr)
    std::cout << " | first=" << first->transform
              << " res=" << (first->resolved ? 1 : 0)
              << " tri=" << first->numTri << " vol=" << first->volume
              << " wrong=" << (first->wrong ? 1 : 0);
  std::cout << std::endl;
}

}  // namespace

// ---------------------------------------------------------------------------
// THE TOOL'S OWN CONTRACT
// ---------------------------------------------------------------------------

// EVERY ISOMETRY IN THE SWEEP IS EXACT FOR EVERY INPUT, AND A TRANSLATION IS
// NOT. This is the distinction `cru-translation-flip` reported its first test
// missing: it compared a stored coordinate against `a + d`, which is the same
// rounding that produced it, so the check could only ever pass. Both values of
// `exactInput` appear here, on the same sweep, so the label is not uniformly
// degenerate.
TEST(TwinHunter, AnIsometryIsExactEverywhereAndALargeShiftIsNotAtScale) {
  const std::vector<TwinTransform> sweep = b3twin::DefaultSweep();
  int isometries = 0;
  for (const TwinTransform& t : sweep)
    if (t.kind == b3twin::TwinKind::kIsometry) ++isometries;
  EXPECT_EQ(isometries, 12);

  // A dyadic pose: every transform in the sweep is exact on it, because its
  // coordinates are small integers over 16 and every shift is an integer.
  const b3pose::Pose dyadic = FindPose(b3pose::DyadicPoses(), "dyadic.125");
  for (const TwinTransform& t : sweep) {
    const b3twin::InputCheck c = b3twin::CheckInput(dyadic, t);
    EXPECT_TRUE(c.exact) << "expected exact on dyadic.125: " << t.name;
  }

  // The domain-edge ladder: coordinates at `2^99`, where one ulp is about
  // `2^47`. The same sweep gets BOTH of the other labels there, which is what
  // makes this fixture able to see the distinction at all.
  //
  //   - the five integer shifts ROUND. Every shift is far below an ulp of the
  //     rung heights, so the sum is not the exact translation of the input.
  //     They still count as MOVED, because the post carries coordinates at 0
  //     and near 1 where an integer shift lands exactly.
  //   - the two nudges are VACUOUS. `2^-20` moves nothing on the rungs, whose
  //     smallest coordinate is at `2^93`, and the nudge is applied to every
  //     part BUT the first, so the post's zero is out of its reach.
  const b3pose::UlpLadderCase edge = b3pose::MakeUlpLadder(99, 3, 1);
  const b3pose::Pose ladder = b3pose::UlpLadderPose(edge);
  int vacuousNudges = 0, roundingShifts = 0, exactShifts = 0;
  for (const TwinTransform& t : sweep) {
    const b3twin::InputCheck c = b3twin::CheckInput(ladder, t);
    if (t.kind == b3twin::TwinKind::kIsometry) {
      EXPECT_TRUE(c.exact) << "an isometry is a signed permutation: " << t.name;
      EXPECT_TRUE(c.moved);
    }
    if (t.kind == b3twin::TwinKind::kNudge && !c.moved) ++vacuousNudges;
    if (t.kind == b3twin::TwinKind::kTranslation) {
      if (c.exact)
        ++exactShifts;
      else
        ++roundingShifts;
      EXPECT_TRUE(c.moved) << t.name;
    }
  }
  EXPECT_EQ(vacuousNudges, 2);
  EXPECT_EQ(roundingShifts, 5);
  EXPECT_EQ(exactShifts, 0);
}

// THE TWIN IS BUILT FROM THE POSE'S OWN PARTS. `cru-mirror-asymmetry` lost
// time to a family whose mirror arm is congruent as a SOLID and not as a MESH
// - 16 of 36 triangles differ. A transform of the pose's own parts cannot do
// that: `Manifold::Impl::Transform` keeps the vertex and halfedge order and
// only flips the winding when the determinant is negative. Measured here
// rather than asserted from the source.
//
// *** IT IS TRUE OF THE PARTS AND NOT OF THE INPUT THE OPERATOR IS HANDED, AND
// THE NAME USED TO SAY OTHERWISE. *** This test compares each PART's
// `MeshGL64`, which is upstream of the assembly. `b3pose::PoseInput`
// concatenates the parts and runs the result through `Impl(MeshGL64)`, whose
// `SortGeometry` Morton-sorts vertices AND faces BY POSITION - so a transformed
// pose reaches `RemoveOverlaps3D` RENUMBERED as well as moved, and every
// isometry sweep in this tree carries that second variable. The old name,
// `ATransformedPoseIsTheSameMeshWithMovedVertices`, was read as covering the
// assembly, and a reading of "11 of 12 isometries of `reflex.notch.69` fail"
// rested on it: four of those eleven RESOLVE when the isometry is applied to
// the assembled input instead (`cru-ring-orbit2`, pinned by
// `OrbitNumbering.ARenumberingAloneFlipsTheOperatorsReceipt` in
// `b3_side_winding_test.cpp`).
//
// So the second arm MEASURES the gap rather than leaving it in prose: the
// assembled input carries the same positions and the same triangles by
// position, and a DIFFERENT index-to-position map. A green second arm would
// mean the assembly had stopped renumbering, which would make the isometry
// sweeps one-variable and is a change worth noticing.
TEST(TwinHunter, ATransformedPosesPartsAreTheSameMeshesWithMovedVertices) {
  const b3pose::Pose pose = FindPose(b3pose::ReflexPoses(), "reflex.notch.69");
  const auto positionsInIndexOrder = [](const manifold::Manifold::Impl& in) {
    return std::vector<manifold::vec3>(in.vertPos_.begin(), in.vertPos_.end());
  };
  const auto sortedPositions = [](const manifold::Manifold::Impl& in) {
    std::vector<manifold::vec3> out(in.vertPos_.begin(), in.vertPos_.end());
    std::sort(out.begin(), out.end(),
              [](const manifold::vec3& a, const manifold::vec3& b) {
                return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
              });
    return out;
  };
  int renumbered = 0, isometries = 0;
  for (const TwinTransform& t : b3twin::DefaultSweep()) {
    if (t.kind != b3twin::TwinKind::kIsometry) continue;
    ++isometries;
    const b3pose::Pose twin = b3twin::Transformed(pose, t);
    ASSERT_EQ(twin.parts.size(), pose.parts.size());
    for (size_t i = 0; i < pose.parts.size(); ++i) {
      const manifold::MeshGL64 a = pose.parts[i].shape.GetMeshGL64();
      const manifold::MeshGL64 b = twin.parts[i].shape.GetMeshGL64();
      EXPECT_EQ(a.vertProperties.size(), b.vertProperties.size()) << t.name;
      ASSERT_EQ(a.triVerts.size(), b.triVerts.size()) << t.name;
      // Same triangles, up to the winding flip an odd isometry owes.
      const bool odd = b3twin::LinearDeterminant(t) < 0;
      for (size_t k = 0; k + 2 < a.triVerts.size(); k += 3) {
        EXPECT_EQ(a.triVerts[k], b.triVerts[k]) << t.name;
        EXPECT_EQ(a.triVerts[k + 1], b.triVerts[odd ? k + 2 : k + 1]) << t.name;
        EXPECT_EQ(a.triVerts[k + 2], b.triVerts[odd ? k + 1 : k + 2]) << t.name;
      }
    }
    // ...AND THE ASSEMBLY IS NOT. Same solid by construction, and the operator
    // is handed a different numbering of it.
    const manifold::Manifold::Impl assembled = b3pose::PoseInput(twin);
    const manifold::Manifold::Impl moved =
        b3pose::PoseInput(pose).Transform(b3twin::PartMatrix(t, true));
    ASSERT_EQ(assembled.NumVert(), moved.NumVert()) << t.name;
    ASSERT_EQ(sortedPositions(assembled), sortedPositions(moved)) << t.name;
    if (positionsInIndexOrder(assembled) != positionsInIndexOrder(moved))
      ++renumbered;
  }
  EXPECT_EQ(isometries, 12);
  EXPECT_GT(renumbered, 0)
      << "the assembly has stopped renumbering a transformed pose. If that is "
         "real, the isometry sweeps in this tree became one-variable - say so "
         "and re-pin, and `OrbitNumbering` in b3_side_winding_test.cpp is the "
         "test that measures what changed";
}

// ---------------------------------------------------------------------------
// THE PINNED SUBSET - small, cheap, and it is what stops the tool rotting
// ---------------------------------------------------------------------------

namespace {

/// The names a hunt reports for one verdict, sorted, so a pin reads as a LIST
/// and fails on an added, removed or renamed transform rather than on a count
/// that moves with the sweep.
std::vector<std::string> Names(const TwinReport& rep, Verdict want) {
  std::vector<std::string> out;
  for (const b3twin::TwinFinding& f : rep.findings)
    if (f.verdict == want) out.push_back(f.transform);
  std::sort(out.begin(), out.end());
  return out;
}

TwinReport HuntNamed(const std::vector<b3pose::Pose>& poses,
                     const std::string& name) {
  return b3twin::Hunt(FindPose(poses, name), b3twin::DefaultSweep());
}

}  // namespace

// THE MIRROR TWIN, BOTH WAYS ROUND. `cru-mirror-asymmetry` built this one by
// hand: `reflex.notch.69` resolves at volume 59 and its z-mirror refuses,
// publishing 64 - which is 56 + 8, the un-deduplicated sum of the part
// volumes. It measured six isometries by hand and found the variable is the Z
// AXIS and not handedness: `flipx`, `flipy` and a half turn about z change
// nothing, while `flipz` and the point reflection flip the answer.
//
// THE SWEEP REPRODUCES THAT AND EXTENDS IT. Twelve isometries instead of six,
// and the three that carry a z-negation but were not in that hand-built set -
// `half.x`, `half.y` and the two quarter turns off the z axis - flip it too.
// The three that do NOT negate z change only the TRIANGULATION, which is fine
// under the contract and is why the verdict is three-way rather than boolean.
//
// This is the pin that says the tool still finds a twin somebody already
// proved is there.
//
// **AND ON 2026-08-10 THERE IS NO LONGER A TWIN TO FIND, BECAUSE BOTH SIDES
// LEVELLED DOWN** (`cru-clip-and-walk`'s in-plane clip criterion, landed by
// `cru-clip-land`). `reflex.notch.69` is one of the six poses that trade cost,
// so it now fails an assertion at home; every one of the twelve exact
// isometries fails with it, and so does every isometry of the mirror arm
// `reflex.mirror.55`, which was already failing. `twinMoves` is 0 on both.
//
// THAT IS EQUIVARIANCE, AND IT IS THE WRONG KIND. The z-axis asymmetry
// `cru-mirror-asymmetry` dissected is genuinely gone - one solid, twelve
// frames, one answer - but the answer is "fails an assertion" rather than
// "volume 59 at symmetric difference 0". A twin closing by the resolving side
// breaking is not a repair, and this test now says so in the assertion
// messages rather than in a comment.
//
// **WHAT IS LEFT IS THE STRONGEST THING THIS FIXTURE STILL CARRIES: the NUDGE
// transforms resolve.** `nudge.z` and `nudge.xyz` move the pose off the exact
// lattice into general position and BOTH arms answer there, on both poses. So
// the shape is fine and what fails is the exact degeneracy - which is the same
// reading the campaign takes of the dyadic family as a whole, and it is why
// this is a defect of the operator rather than of the pose.
//
// THE NAME IS KEPT BECAUSE A NAME IS AN ADDRESS - the same convention
// `FourBarsMeetingFlushPublishAWrongSolid` is kept under.
//
// **THE HOME POSE ANSWERS AGAIN AS OF 2026-08-14 (`cru-vertex-in-face`), AND A
// TWIN IS BACK WITH IT - 11 OF THE 12 EXACT ISOMETRIES.** That is the "twin
// closing by the resolving side breaking" paragraph above running in reverse,
// and it is recorded as a HALF repair rather than as a win. `reflex.notch.69`
// reads `res=1 tri=32 vol=59` at home, at a symmetric difference of 0, and so
// does every SHIFT, every REORDER, both NUDGES and the `swap.xy` transposition
// - so translation, vertex order, general position and one exact isometry all
// agree. The other eleven exact isometries still fail an assertion.
//
// WHAT THE ELEVEN ARE NOT: an axis, and not handedness either. `mirror.x`,
// `mirror.y`, `mirror.z`, `point`, all three half turns, all three quarter
// turns and `cycle` all move, while `swap.xy` - orientation REVERSING - does
// not. HYPOTHESIS, LABELLED AS ONE: an exact isometry regenerates each part's
// tiling, so which STRATUM of the partner face a corner lands in moves with the
// frame, and the repair is scoped to the chord that reaches the corner. Dissect
// `reflex.notch.69` under `half.z` against home before editing this.
//
// SO THE RED DIRECTIONS ARE NOW: `notch.baseResolved` going FALSE is a loss;
// `twinMoves` going DOWN from 11 is the frame dependence closing and is the win
// to re-pin; `twinMoves` going UP, or `wrongTwins`/`solidMoves` moving off 0,
// is a new defect.
TEST(TwinHunter, TheReflexMirrorTwinIsFoundFromBothSides) {
  const TwinReport notch = HuntNamed(b3pose::ReflexPoses(), "reflex.notch.69");
  EXPECT_TRUE(notch.baseResolved)
      << "reflex.notch.69 stopped resolving at home - it was repaired on "
         "2026-08-14 and this is a LOSS, not a re-pin: find what took it back";
  // The home answer IS the truth, so the twin set below is comparing against a
  // right answer rather than against another wrong one.
  EXPECT_EQ(notch.baseNumTri, 32);
  EXPECT_NEAR(notch.baseVolume, 59.0, 1e-9);
  // RE-PINNED 2026-08-15 (`cru-bothends-land`): **THERE IS NO TWIN LEFT TO
  // FIND ON THIS ARM.** `twinMoves` goes 9 -> 0 and `HasTwin()` is FALSE, so
  // the pin inverts. That is the direction the message below has always asked
  // for, taken all the way: all twelve exact isometries now agree with home on
  // the SOLID.
  //
  // THE MECHANISM, not a coincidence: which END of an in-plane clip the
  // delivery was asked about was `Halfedges::IsForward`, a comparison of two
  // VERTEX INDICES, and an exact isometry regenerates each part's tiling and
  // reorders exactly those indices. Asking at BOTH ends removes the term the
  // frame was entering through. The hypothesis this header carried - "an exact
  // isometry regenerates each part's tiling, so which STRATUM of the partner
  // face a corner lands in moves with the frame" - was right about the
  // mechanism being a tiling-order effect and wrong about where it entered.
  EXPECT_FALSE(notch.HasTwin())
      << "an exact-isometry twin re-opened on reflex.notch.69 - all twelve"
         " agreed from 2026-08-15, so this is a LOSS";
  EXPECT_EQ(notch.twinMoves, 0)
      << "the exact-isometry twin set moved - DOWN is the frame dependence "
         "closing and is the win to re-pin, UP is a new defect";
  EXPECT_EQ(notch.wrongTwins, 0);
  EXPECT_EQ(notch.solidMoves, 0);
  // NOTHING DISAGREES WITH HOME ANY MORE. This list held nine isometries and
  // is empty; it is kept rather than deleted because a name appearing here is
  // the announcement that the frame dependence came back, and an empty
  // expectation says that more loudly than a missing assertion.
  EXPECT_EQ(Names(notch, Verdict::kResolvedMoved),
            (std::vector<std::string>{}));
  // AND ALL TWELVE AGREE ON THE SOLID, differing only in the tiling - "same
  // answer, same solid, a different triangulation, which the contract
  // allows". It was `swap.xy` alone, then `mirror.z` and `quarter.x` joined on
  // 2026-08-14, and the remaining nine joined on 2026-08-15. A DIFFERENT
  // TRIANGULATION IS NOT A DEFECT, which is why this is the bucket to want
  // everything in.
  EXPECT_EQ(Names(notch, Verdict::kMeshOnly),
            (std::vector<std::string>{"cycle", "half.x", "half.y", "half.z",
                                      "mirror.x", "mirror.y", "mirror.z",
                                      "point", "quarter.x", "quarter.y",
                                      "quarter.z", "swap.xy"}));

  // The other side of the same pair, and it is a DIFFERENT POSE rather than
  // the same one transformed - `reflex.mirror.55` is the family's own mirror
  // arm. It was already failing before the criterion, so its own receipt is
  // unmoved and what changed is that its twin set emptied out with the home
  // pose's.
  const TwinReport mirror =
      HuntNamed(b3pose::ReflexPoses(), "reflex.mirror.55");
  // RE-PINNED 2026-08-15 (`cru-bothends-land`): **THE MIRROR ARM ANSWERS TOO,
  // AND IT ANSWERS THE SAME SOLID AS THE NOTCH ARM.** 32 triangles, volume 59,
  // symmetric difference 0 - identical to the notch arm's home reading above,
  // which is what "one solid, two poses, one answer" means here.
  //
  // READ THE OLD NUMBERS FOR WHAT THEY WERE: `baseNumTri == 36` and
  // `baseVolume == 64.0` were the PASS-THROUGH - the input republished
  // unchanged because the operator had no answer - and not a truth the arm
  // used to reach. Replacing 64 with 59 is not loosening a pin, it is reading
  // a measurement where there used to be a placeholder (preamble 8.82).
  EXPECT_TRUE(mirror.baseResolved)
      << "reflex.mirror.55 stopped resolving at home; it resolved at its exact"
         " truth from 2026-08-15, so this is a LOSS";
  if (!mirror.BaseRaised()) {
    EXPECT_EQ(mirror.baseNumTri, 32);
    EXPECT_NEAR(mirror.baseVolume, 59.0, 1e-9);
    EXPECT_NEAR(mirror.baseVolume, notch.baseVolume, 1e-9)
        << "the two arms are one solid reflected and they no longer agree";
  }
  // **AND THIS ARM GREW A TWIN OF ITS OWN ON 2026-08-14** - one exact isometry,
  // the point reflection, now ANSWERS where the home pose does not. It is the
  // same half-repair the notch arm shows, seen from the other side: the chord-
  // cut condition reaches this pose in one frame and not at home. Recorded
  // rather than smoothed: an exact isometry moving the answer is a finding
  // whichever way it points, and 1 is the number to drive back to 0.
  // RE-PINNED 1 -> 2 on 2026-08-14 (`cru-step-authority`), and THIS ARM WENT
  // THE OTHER WAY: `half.z` joins `point`, so two exact isometries now answer
  // where the home pose does not. Neither answer is wrong (the `answered` loop
  // below grades every one), so it is the same half-repair widening rather
  // than a wrong solid appearing - but 0 is still the number to drive it to,
  // and the notch arm above closing while this one widens is the finding.
  //
  // RE-PINNED 2 -> 0 on 2026-08-15 (`cru-bothends-land`), AND IT IS THE 0 THAT
  // SENTENCE ASKED FOR. It closes from the other side than expected: the home
  // pose started answering, so `point` and `half.z` stopped being frames that
  // answer where home does not. Both arms of this pair are now clean, which is
  // why `ReflexStep.TheOperatorAnswersTheTwinTwoWays` re-pinned three of its
  // four twin pairs the same day.
  EXPECT_EQ(mirror.twinMoves, 0)
      << "a twin re-opened on reflex.mirror.55 - both arms of this pair were"
         " clean from 2026-08-15";
  // Empty for the same reason the notch arm's list is: nothing disagrees with
  // home. The two NUDGES sit in `kSame` now rather than here, because home has
  // an answer for them to agree with.
  EXPECT_EQ(Names(mirror, Verdict::kResolvedMoved),
            (std::vector<std::string>{}));
  // AND NO ANSWER ON EITHER ARM IS A WRONG SOLID, which is what says the
  // exact-lattice failure is not hiding a wrong shape underneath. It used to
  // be spelled over `kResolvedMoved` alone, when that bucket WAS the answering
  // side on both arms; the notch arm's home pose now answers, so that bucket is
  // its FAILING side and the claim is stated over whatever answered.
  int answered = 0;
  for (const TwinReport* rep : {&notch, &mirror})
    for (const b3twin::TwinFinding& f : rep->findings) {
      if (!f.resolved) continue;
      ++answered;
      EXPECT_FALSE(f.wrong) << f.transform;
    }
  // RE-PINNED 16 -> 42 on 2026-08-15 (`cru-bothends-land`): every transform of
  // both arms answers now - 21 each - and NONE of the forty-two is a wrong
  // solid, which is the claim this loop exists to make. It was 10 and 3 until
  // 2026-08-14 and 12 and 4 after it.
  //
  // THE ONE THING THIS COSTS, SAID RATHER THAN LEFT IMPLICIT: at 42 the
  // `EXPECT_FALSE(f.wrong)` inside the loop is no longer discriminating on
  // `resolved` - every finding reaches it. The check is still not vacuous (it
  // grades 42 emitted solids against their truths), but the FIXTURE's
  // resolved/unresolved field has gone constant on this pair, and the poses
  // that keep this file able to express a refusal are the other two rows in
  // it - `cop.diag.flush.z`, which refuses with no twin at all, and the sweep
  // below.
  EXPECT_EQ(answered, 42);
}

// THE TRANSLATION TWIN IS CLOSED, AND THIS IS WHAT SAYS SO. `cru-translation-
// flip` found `cop.tee.through.zm` resolving at home and REFUSING after a pure
// integer shift by `(-7, 3, 11)`, dissected it to `AppendRowDelivery`'s
// bit-equality against a clip end, and landed `InPlaneClipEnd`. All five
// shifts in the sweep - including that one - now change nothing here.
//
// AND THE PIN CANNOT PASS VACUOUSLY, which is the trap that lane reported
// against its own first attempt: every shift is asserted EXACT and MOVED on
// this pose before its agreement is read as evidence.
//
// IT WAS NOT A CLEAN POSE AND NOW IT IS. Six isometries still flipped it when
// this was written, so the shape had a live orientation twin beside its closed
// address twin; that count went 6 -> 2 on 2026-08-14 and 2 -> 0 on 2026-08-15
// (the both-ends delivery). Both twins are closed, and the pin below reds if
// either re-opens.
TEST(TwinHunter, NoExactTranslationMovesTheCoplanarTeeAnyMore) {
  const TwinReport rep =
      HuntNamed(b3pose::CoplanarAdversaryPoses(), "cop.tee.through.zm");
  EXPECT_TRUE(rep.baseResolved);
  int shifts = 0;
  for (const b3twin::TwinFinding& f : rep.findings) {
    if (f.kind != b3twin::TwinKind::kTranslation) continue;
    ++shifts;
    EXPECT_TRUE(f.exactInput) << f.transform << " must be an EXACT shift here";
    EXPECT_TRUE(f.movedInput) << f.transform << " must move the input";
    EXPECT_EQ(f.verdict, Verdict::kSame)
        << f.transform
        << " moved the answer: " << b3twin::VerdictName(f.verdict);
  }
  EXPECT_EQ(shifts, 5);
  EXPECT_EQ(rep.roundingMoves, 0);
  // The part order is not an input either, here or anywhere in the sweep.
  for (const b3twin::TwinFinding& f : rep.findings)
    if (f.kind == b3twin::TwinKind::kReorder) {
      EXPECT_TRUE(f.movedInput) << f.transform;
      EXPECT_EQ(f.verdict, Verdict::kSame) << f.transform;
    }
  // The orientation twin that is still open, pinned as it behaves.
  //
  // RE-PINNED 6 -> 7 on 2026-08-10 (`cru-clip-and-walk`'s in-plane clip
  // criterion, landed by `cru-clip-land`). One more isometry of this pose now
  // disagrees with its home answer. THE SUBJECT OF THIS TEST IS UNTOUCHED and
  // that is the load-bearing part: all five exact translations are still
  // `kSame`, still asserted EXACT and MOVED above, and `roundingMoves` is still
  // 0 - so the address twin this test exists for stays closed while the
  // orientation twin beside it widened by one.
  //
  // RE-PINNED 7 -> 6 on 2026-08-14 (`cru-step-authority`), giving that one
  // back: the same-facing coincidence's chord arm takes one isometry of this
  // pose back into agreement with home. THE SUBJECT OF THIS TEST IS AGAIN
  // UNTOUCHED - all five exact translations are still `kSame`, still asserted
  // EXACT and MOVED above, and `roundingMoves` is still 0.
  //
  // RE-PINNED 6 -> 2 on 2026-08-14 (`cru-chord-sense`), and this is the
  // largest move the row has had: FOUR more isometries of this pose come back
  // into agreement with home. The same-facing chord arm now asks its facing dot
  // about the face IN THE PLANE rather than the face that owns the halfedge -
  // which is exactly the term that was FRAME DEPENDENT, since which of an
  // edge's two faces owns it has nothing to do with the geometry - and the
  // walk gives a retained row its sense from the step rather than from the
  // `+z`-chart count, which is the frame-dependent quantity by construction.
  // An orientation twin closing four at once is what removing a frame
  // dependence looks like. THE SUBJECT OF THIS TEST IS AGAIN UNTOUCHED - all
  // five exact translations still `kSame`, still asserted EXACT and MOVED
  // above, `roundingMoves` still 0.
  //
  // RE-PINNED 2 -> 0 on 2026-08-15 (`cru-bothends-land`), AND THE ORIENTATION
  // TWIN IS NOW CLOSED TOO. The both-ends delivery removes the last frame-
  // dependent term in the in-plane clip's delivery: which END of the clip gets
  // delivered was `Halfedges::IsForward`, a comparison of two VERTEX INDICES,
  // and an isometry reorders those. Asking at both ends makes the question
  // independent of the answer. The same change takes the sibling pose
  // `cop.tee.through.z` from failing in two of four rotations to publishing its
  // exact truth in all four. THE SUBJECT OF THIS TEST IS AGAIN UNTOUCHED - all
  // five exact translations still `kSame`, still asserted EXACT and MOVED
  // above, `roundingMoves` still 0.
  //
  // SO THE HEADER'S "IT IS NOT A CLEAN POSE" NO LONGER HOLDS: at zero
  // `twinMoves` this pose has no live twin of either kind, which is why the
  // pin below is now an equality with 0 rather than with a residue. A nonzero
  // reading here is a frame dependence RE-OPENING.
  EXPECT_EQ(rep.twinMoves, 0)
      << "an orientation twin re-opened on cop.tee.through.zm - it closed on"
         " 2026-08-15 and this is a regression, not a re-pin";
}

// A REFUSAL WITH NO TWIN IS ALSO A RESULT. `cop.diag.flush.z` is a dihedral
// folded flat with the contact present - it refuses and publishes 136 as the
// un-deduplicated pass-through against a truth of 131 - and no transform that
// CANNOT MATTER moves it: not an isometry, not an exact shift, not a
// reordering. That rules out orientation and address as causes before a
// dissection lane starts.
//
// It is also the fixture's other value: without a pose in this bucket, every
// pin here would be about FINDING a twin and a hunter that reported one for
// everything would pass them all.
//
// RE-POINTED 2026-08-09 by `cru-b-partner`. It was `nest.plus.cross`, which
// RESOLVES now - that is a win, and it took this fixture's whole point with it,
// which is [[deleting-a-token-does-not-retire-its-obligation]] in the shape a
// FIXTURE takes. The bucket is still 94 poses deep, so the obligation is
// relocated rather than declared open. `cop.four.stack.z` was chosen from the
// full sweep by the same criterion the old pose met - every counter zero and
// every verdict `kSame` - and not by eye.
//
// RE-PINNED 2026-08-11 by `cru-cone-build`, AND THE POSE WAS NOT RE-POINTED
// THEN BECAUSE THE FIXTURE'S OWN CLAIM SURVIVED. `cop.four.stack.z` used to be
// inert under the WHOLE sweep, the nudge included. The two NUDGES that break
// the exact coincidence - `nudge.z` and `nudge.xyz` - then began to RESOLVE, so
// the pose moved from the sweep's `inert` bucket into its `nudgeOnly` one,
// which that sweep's own comment calls "the reading that matters most in the
// no-twin bucket": no transform that cannot matter moves the answer, and
// breaking the coincidence does, so the refusal is ABOUT the coincidence. The
// two counters were pinned SEPARATELY at that point so that a real twin
// appearing cannot hide inside the same total.
//
// RE-POINTED 2026-08-11 by `cru-survivor-build`, `cop.four.stack.z` ->
// `cop.diag.flush.z`, FOR THE SECOND TIME AND FOR THE SAME REASON AS THE FIRST:
// the pose RESOLVES now (`vol=200`, symmetric difference exactly 0, all four
// variants together), which is a win that takes the fixture's subject with it
// ([[deleting-a-token-does-not-retire-its-obligation]] in the shape a FIXTURE
// takes). The reading the fixture exists for was itself the clue - the refusal
// was ABOUT the coincidence, and the coincident survivor order is what answered
// it.
//
// THE REPLACEMENT MEETS EVERY ASSERTION BELOW UNCHANGED, which is why not one
// of them moved: `cop.diag.flush.z` refuses at home, has no twin of any kind,
// no rounding move, no solid or mesh move, and exactly the same two nudges
// (`nudge.z`, `nudge.xyz`) resolve. It was chosen by running the same
// `HuntNamed` over a handful of NAMED still-refusing adversary poses and taking
// the first that matched - a search for a witness, not a survey of the bucket -
// and the four counters below are what that search read, not what it hoped for.
//
// RE-POINTED 2026-09-04 by the orchestrator, `cop.diag.flush.z` ->
// `cop.three.cross.z`, FOR THE THIRD TIME AND FOR THE SAME REASON AS THE FIRST
// TWO: the pose RESOLVES now, and it also acquired a twin (`baseResolved` true,
// `twinMoves` 1), so it can no longer be a refusal with no twin at all. Every
// re-pointing of this fixture has been a win taking its subject with it
// ([[a-witness-is-a-failing-pose]]), which is what the rot in this comment
// block is recording.
//
// THE REPLACEMENT MEETS EVERY ASSERTION BELOW UNCHANGED, so again not one of
// them moved. Chosen by running `Hunt` over the adversary family and taking the
// FIRST pose that still refuses at home with no twin of any kind - a search for
// a witness, not a survey. Fourteen poses of that family currently qualify on
// the no-twin reading, and `cop.three.cross.z` is the first whose four counters
// also match this fixture's pins exactly (`nudge` 2, `resolved` 2, the rest 0).
//
// IT WAS ALSO A POSE OF `TheAssertionWorkListStillFailsOnANamedPoseEach` until
// `cru-claude-landmove` re-measured that table (2026-10-24). No row of it names
// this pose now.
TEST(TwinHunter, ARefusalWithNoTwinIsReportedAsOne) {
  const TwinReport rep =
      HuntNamed(b3pose::CoplanarAdversaryPoses(), "cop.three.cross.z");
  EXPECT_FALSE(rep.baseResolved);
  EXPECT_FALSE(rep.HasTwin());
  EXPECT_EQ(rep.twinMoves, 0);
  EXPECT_EQ(rep.roundingMoves, 0);
  EXPECT_EQ(rep.nudgeMoves, 2);
  EXPECT_EQ(rep.resolvedMoves, 2);
  EXPECT_EQ(rep.solidMoves, 0);
  EXPECT_EQ(rep.meshMoves, 0);
  EXPECT_EQ(rep.vacuous, 0);
  for (const b3twin::TwinFinding& f : rep.findings)
    EXPECT_EQ(f.verdict, f.kind == b3twin::TwinKind::kNudge
                             ? Verdict::kResolvedMoved
                             : Verdict::kSame)
        << f.transform;
}

// THE LOUD ARM IS NOT DEAD CODE. The sweep reports ZERO transforms that move
// the SOLID over all 490 refusing poses, and that number is worth nothing
// unless the arm can fire - a fixture uniformly degenerate in the field it
// distinguishes passes every test while its defect class is live
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]).
//
// So both routes into that verdict are fired here by a transform built for the
// purpose: one whose part move CHANGES THE UNION VOLUME (caught by the volume
// integral, no boolean needed) and one that PERMUTES the offset so the volume
// is identical to the last bit and the solid is different anyway (caught only
// by the symmetric difference). Neither transform is in `DefaultSweep` - they
// are not twins, they are the classifier's own falsifiers.
TEST(TwinHunter, TheSolidMovedVerdictFiresOnBothOfItsRoutes) {
  b3pose::Pose pose;
  pose.name = "probe.twocubes";
  const manifold::Manifold cube = manifold::Manifold::Cube(manifold::vec3(2.0));
  pose.parts = {{cube, false},
                {cube.Translate(manifold::vec3(0.5, 0.75, 1.0)), false}};

  // Overlap `1.5 * 1.25 * 1.0`; moving the second cube further out shrinks it,
  // so the union volume moves.
  b3twin::TwinTransform pull =
      b3twin::Translation("probe.pull", manifold::vec3(0.0));
  pull.partShift = manifold::vec3(0.5, 0.0, 0.0);
  // The offset `(0.5, 0.75, 1)` becomes `(0.75, 0.5, 1)`: the overlap box has
  // the same three side lengths in another order, so the union volume is
  // unchanged and the solid is not.
  b3twin::TwinTransform permute =
      b3twin::Translation("probe.permute", manifold::vec3(0.0));
  permute.partShift = manifold::vec3(0.25, -0.25, 0.0);

  const TwinReport rep = b3twin::Hunt(pose, {pull, permute});
  ASSERT_TRUE(rep.baseResolved) << "the probe pose must resolve at home";
  ASSERT_EQ(rep.findings.size(), 2u);
  EXPECT_EQ(rep.solidMoves, 2);
  EXPECT_EQ(rep.findings[0].verdict, Verdict::kSolidMoved);
  EXPECT_FALSE(rep.findings[0].solidCheckedByBoolean)
      << "a changed volume is a changed solid and needs no boolean";
  EXPECT_EQ(rep.findings[1].verdict, Verdict::kSolidMoved);
  EXPECT_TRUE(rep.findings[1].solidCheckedByBoolean)
      << "equal volume, different solid - only the symmetric difference sees "
         "this one";
  EXPECT_NEAR(rep.findings[1].volume, rep.baseVolume, 1e-9);
}

// ---------------------------------------------------------------------------
// THE FULL SWEEP - MANUALLY INVOKED, NEVER ON A GATE
// ---------------------------------------------------------------------------

// THREE WAYS TO RUN IT, and none of them is a gate:
//
//   B3_TWIN_FULL_SWEEP=1                every REFUSING pose in all seven
//                                       families - 16.5 s at `25e69563`
//   B3_TWIN_FULL_SWEEP=1 B3_TWIN_FAMILY=reflex     one family
//   B3_TWIN_POSE=<name>                 ONE pose by name, refusing or not.
//                                       This is the entry point for a
//                                       dissection lane: point it at the pose
//                                       you were handed and read off the twin.
//
// It prints one line per pose plus a per-family summary;
// `test/b3_twin_table.md` is that output at `25e69563`, committed.
TEST(TwinHunter, TheFullSweepOverEveryRefusingPose) {
  const char* one = std::getenv("B3_TWIN_POSE");
  if (one != nullptr) {
    for (const Family& fam : AllFamilies())
      for (const b3pose::Pose& pose : fam.poses)
        if (pose.name == std::string(one))
          PrintReport(fam.name, b3twin::Hunt(pose, b3twin::DefaultSweep(),
                                             fam.gradeAgainstTruth));
    return;
  }
  const char* gate = std::getenv("B3_TWIN_FULL_SWEEP");
  if (gate == nullptr || std::string(gate) != "1") {
    GTEST_SKIP() << "the full sweep is 16.5 s over 490 refusing poses, so it "
                    "is not on a gate: set B3_TWIN_FULL_SWEEP=1 (optionally "
                    "B3_TWIN_FAMILY=<name>), or B3_TWIN_POSE=<name> for one "
                    "pose. The pinned twins above run on every gate.";
  }
  const char* only = std::getenv("B3_TWIN_FAMILY");
  const std::vector<TwinTransform> sweep = b3twin::DefaultSweep();

  int refusing = 0, withTwin = 0, noTwin = 0, solidMovers = 0, nudgeOnly = 0,
      inert = 0;
  for (const Family& fam : AllFamilies()) {
    if (only != nullptr && std::string(only) != fam.name) continue;
    int famRefusing = 0, famTwin = 0, famSolid = 0;
    for (const b3pose::Pose& pose : fam.poses) {
      const b3twin::TwinRun probe = b3twin::RunTwin(pose, false);
      if (probe.resolved) continue;
      ++refusing;
      ++famRefusing;
      const TwinReport rep = b3twin::Hunt(pose, sweep, fam.gradeAgainstTruth);
      if (rep.HasTwin()) {
        ++withTwin;
        ++famTwin;
      } else {
        ++noTwin;
      }
      if (rep.solidMoves > 0) {
        ++solidMovers;
        ++famSolid;
      }
      if (!rep.HasTwin() && rep.nudgeMoves > 0) ++nudgeOnly;
      if (rep.resolvedMoves == 0 && rep.solidMoves == 0 && rep.meshMoves == 0)
        ++inert;
      PrintReport(fam.name, rep);
    }
    std::cout << "FAMILY " << fam.name << " refusing=" << famRefusing
              << " withTwin=" << famTwin << " solidMovers=" << famSolid
              << std::endl;
  }
  // `nudgeOnly` is the reading that matters most in the no-twin bucket: no
  // transform that cannot matter moves the answer, but breaking the exact
  // coincidence does, so the refusal is ABOUT the coincidence and not about
  // orientation or address. `inert` is the hard core - nothing in the sweep
  // moves anything at all.
  std::cout << "SWEEP refusing=" << refusing << " withTwin=" << withTwin
            << " noTwin=" << noTwin << " solidMovers=" << solidMovers
            << " nudgeOnly=" << nudgeOnly << " inert=" << inert << std::endl;
}

// ---------------------------------------------------------------------------
// THE OTHER DIRECTION - THE POSES THAT RESOLVE
// ---------------------------------------------------------------------------

namespace {

using b3twin::Totality;
using b3twin::TotalityReport;

/// THERE IS NO NON-TERMINATION REGISTRY HERE ANY MORE, AND THE CAPABILITY IT
/// EXISTED FOR IS NOT IN IT.
///
/// `cru-totality-sweep` added a `kNonTerminating` list of (pose, transform)
/// pairs, a skip branch in each sweep, and a `nonTerminating=` counter on every
/// summary line. Its one entry became five and then ZERO
/// (`TheFiveNonTerminatingTwinsAllAnswerNow` below), and an EMPTY registry is
/// not a smaller registry - it is a mechanism whose only possible answer is the
/// one it gives. `nonTerminating` counted entries in a hand-maintained list, so
/// with the list empty it read 0 by construction whatever the operator did.
/// A count that no input can move is not evidence, and printing it beside real
/// measurements made it look like one.
///
/// WHAT THE SWEEP ACTUALLY NEEDS - to be resumable past a pose that never
/// returns - never lived in the list. It lives in the flushed `PROGRESS` line
/// printed before each pose and in `B3_TWIN_START`, both still here. That pair
/// is how the original list was DISCOVERED, before any list existed: run under
/// a bounded timeout, read the last `PROGRESS` line, restart past it. The
/// registry only recorded the answer afterwards.
///
/// SO THE NEXT NON-TERMINATION IS FOUND THE SAME WAY THE LAST ONE WAS, and the
/// cheap route to its population is a DEBUG+ASSERT build, where a hang becomes
/// a `FaceBagsCloseIntoCycles` throw at `boolean_result.cpp` in 0.2 s and every
/// transform can be run in one pass. Pin THAT as a test, the way the five twins
/// below are pinned. Do not reintroduce the list.

/// The transforms of one outcome, named, so a pin reads as a LIST.
std::vector<std::string> StopNames(const TotalityReport& rep, Totality want) {
  std::vector<std::string> out;
  for (const b3twin::TotalityFinding& f : rep.findings)
    if (f.outcome == want) out.push_back(f.transform);
  std::sort(out.begin(), out.end());
  return out;
}

/// EVERY REFUSING TRANSFORM WITH ITS CAUSE, for a failure message. A stop that
/// carries a raise happened only because the assertions are live; a stop with
/// an empty cause is the RECEIPT saying so, which every build reports.
///
/// WHY (`cru-claude-repin16`, 2026-08-28): the stop lists below are pinned from
/// a build with `MANIFOLD_ASSERT` OFF, and `HuntTotality` classifies a refusal
/// straight off `run.resolved`, which a raise also sets false. So the pinned
/// list is configuration-dependent and a disagreement needs to say WHICH KIND
/// of stop arrived. Printing the transform alone cannot.
std::string StopCauses(const TotalityReport& rep) {
  std::string out;
  for (const b3twin::TotalityFinding& f : rep.findings) {
    if (f.outcome != Totality::kRefuses) continue;
    out += "\n    " + f.transform + " -> " +
           (f.raisedAt.empty() ? std::string("receipt only, no raise")
                               : f.raisedAt);
  }
  return out;
}

void PrintTotality(const char* family, const TotalityReport& rep) {
  std::cout << "TOTALITY " << family << " " << rep.pose
            << (rep.baseResolved ? " RESOLVES" : " refuses")
            << " tri=" << rep.baseNumTri << " vol=" << rep.baseVolume
            << " pts=" << rep.baseHealth.distinctPoints << "/"
            << rep.baseHealth.posePoints << " | exactStops=" << rep.exactStops
            << " roundingStops=" << rep.roundingStops
            << " nudgeStops=" << rep.nudgeStops
            << " neverReached=" << rep.neverReached
            << " solidMoves=" << rep.solidMoves << " vacuous=" << rep.vacuous
            << " | X:";
  for (const b3twin::TotalityFinding& f : rep.findings) {
    if (f.outcome != Totality::kRefuses) continue;
    std::cout << " " << f.transform << (f.exactInput ? "" : "(rounds)")
              << (f.sameComplexAsBase ? "" : "(decimated)");
  }
  std::cout << " | S:";
  for (const b3twin::TotalityFinding& f : rep.findings)
    if (f.solidMoved)
      std::cout << " " << f.transform << "(tri=" << f.numTri
                << " home=" << f.homeVolume << " raw=" << f.volume
                << " exactMap=" << (f.mappedHomeExactly ? 1 : 0)
                << " implTri=" << f.health.implTri << ")";
  std::cout << " | N:";
  for (const b3twin::TotalityFinding& f : rep.findings)
    if (f.outcome == Totality::kNeverReachedUs)
      std::cout << " " << f.transform << ":" << b3twin::WhyNotReached(f.health);
  std::cout << std::endl;
}

}  // namespace

// THE DOMAIN MIRROR IS NOT TRUSTED, IT IS CHECKED. `b3twin::
// kMaxInputCoordinate` is a second copy of a shipped constant
// (`InDeclaredInputDomain`, `src/boolean_result.cpp`), and a copy can drift
// silently in either direction: too small and the sweep files admitted inputs
// as never-reached-us, hiding refusals; too large and it files rejected ones as
// refusals, manufacturing them. So both sides of the bound are put to the
// OPERATOR and the mirror is graded against its answer.
TEST(TwinHunter, TheDomainMirrorAgreesWithTheShippedGate) {
  // A pose whose largest coordinate is EXACTLY 2^100 - the bound is inclusive
  // - and whose two parts genuinely overlap.
  const double edge = 0x1p100;
  b3pose::Pose at;
  at.name = "probe.domain.edge";
  at.parts = {{manifold::Manifold::Cube(manifold::vec3(edge)), false},
              {manifold::Manifold::Cube(manifold::vec3(edge / 2))
                   .Translate(manifold::vec3(0.0, 0.0, edge / 2)),
               false}};
  b3twin::Impl atInput;
  const b3twin::InputHealth atHealth = b3twin::MeasureInput(at, &atInput);
  EXPECT_TRUE(atHealth.inDomain) << "2^100 is inside an inclusive bound";
  bool atResolved = false;
  const b3twin::Impl atOut =
      manifold::RemoveOverlaps3D(atInput, nullptr, &atResolved);
  EXPECT_EQ(atOut.status_, manifold::Manifold::Error::NoError)
      << "the operator admits the domain edge, so the mirror must too";

  // And one coordinate past it, which the operator rejects at entry.
  b3pose::Pose past = at;
  past.name = "probe.domain.past";
  past.parts[1].shape = manifold::Manifold::Cube(manifold::vec3(edge / 2))
                            .Translate(manifold::vec3(0.0, 0.0, edge));
  b3twin::Impl pastInput;
  const b3twin::InputHealth pastHealth = b3twin::MeasureInput(past, &pastInput);
  EXPECT_FALSE(pastHealth.inDomain);
  EXPECT_FALSE(pastHealth.reached);
  bool pastResolved = false;
  const b3twin::Impl pastOut =
      manifold::RemoveOverlaps3D(pastInput, nullptr, &pastResolved);
  EXPECT_EQ(pastOut.status_, manifold::Manifold::Error::InvalidConstruction)
      << "the mirror says out of domain, so the operator must reject at entry";
  EXPECT_FALSE(pastResolved);
}

// THE THIRD OUTCOME FIRES, AND SO DOES THE SECOND. A sweep whose
// `kNeverReachedUs` arm could not fire would file every collapsed input as a
// REFUSAL and MANUFACTURE totality defects; one whose `kRefuses` arm could not
// fire would report a clean population that is not clean
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]). Both arms are fired
// here by construction, on ONE pose, so the field takes two distinct values in
// one report rather than two.
//
// THE COLLAPSE MEASURE IS THE THIRD READING and it is what makes the split
// defensible rather than asserted: at `2^0` the pose has all its points, at
// `2^99` one ulp is `2^47` and every point in a unit-scale pose rounds to the
// same coordinate. The numbers below are pinned BY VALUE.
TEST(TwinHunter, TheThreeOutcomesAreDistinguishedAndAllOfThemFire) {
  // Two unit-2 cubes offset by (1,1,1) - the standard graze witness, and it
  // RESOLVES at home.
  b3pose::Pose pose;
  pose.name = "probe.graze";
  const manifold::Manifold cube = manifold::Manifold::Cube(manifold::vec3(2.0));
  pose.parts = {{cube, false},
                {cube.Translate(manifold::vec3(1.0, 1.0, 1.0)), false}};

  const TotalityReport rep =
      b3twin::HuntTotality(pose, b3twin::OctaveShifts({0, 40, 52, 99}));
  ASSERT_TRUE(rep.baseResolved) << "the probe pose must resolve at home";
  // 16 vertices over two cubes and ALL SIXTEEN ARE DISTINCT: the graze this
  // pose is famous for is a vertical EDGE landing on a face DIAGONAL, not a
  // shared vertex, so no two source points coincide at home.
  EXPECT_EQ(rep.baseHealth.posePoints, 16);
  EXPECT_EQ(rep.baseHealth.distinctPoints, 16);
  EXPECT_TRUE(rep.baseHealth.reached);
  ASSERT_EQ(rep.findings.size(), 4u);

  // `2^0` is an EXACT shift of a pose on the integers - it is the control that
  // says the ladder's own machinery does not break a pose by itself.
  EXPECT_EQ(rep.findings[0].transform, "shift.e0");
  EXPECT_TRUE(rep.findings[0].exactInput);
  EXPECT_EQ(rep.findings[0].outcome, Totality::kResolves);
  EXPECT_EQ(rep.findings[0].health.distinctPoints, 16);
  EXPECT_TRUE(rep.findings[0].solidChecked);
  EXPECT_FALSE(rep.findings[0].solidMoved);

  // The far end: every point rounds to one, the mesh is erased at
  // construction, and THAT IS NOT A REFUSAL.
  EXPECT_EQ(rep.findings[3].transform, "shift.e99");
  EXPECT_FALSE(rep.findings[3].exactInput);
  EXPECT_EQ(rep.findings[3].outcome, Totality::kNeverReachedUs);
  EXPECT_EQ(rep.findings[3].health.distinctPoints, 1)
      << "at 2^99 one ulp is 2^47 and a unit-scale pose is one point";
  EXPECT_FALSE(rep.findings[3].solidChecked)
      << "a rounding shift is graded on the ANSWER alone";

  // Both of the other two arms exist somewhere in this report, so neither is
  // dead code. Which octave carries which is the measurement, not the claim.
  int resolves = 0, refuses = 0, never = 0;
  for (const b3twin::TotalityFinding& f : rep.findings) {
    if (f.outcome == Totality::kResolves) ++resolves;
    if (f.outcome == Totality::kRefuses) ++refuses;
    if (f.outcome == Totality::kNeverReachedUs) ++never;
  }
  EXPECT_GT(resolves, 0);
  EXPECT_GT(never, 0);
  // The `kRefuses` arm is fired on its own below, where a pose that really
  // does stop resolving is pinned by name.
  EXPECT_EQ(refuses + resolves + never, 4);
}

// ---------------------------------------------------------------------------
// WHAT THE TOTALITY SWEEP FOUND, PINNED AS FAILING AND BY NAME
// ---------------------------------------------------------------------------
//
// These are RULERS, NOT ENDORSEMENTS, in the style of `tee.corner` and
// `nest.plus.cross` in `b3_remove_overlaps3_test.cpp`. Every one of them is a
// pose that RESOLVES at base and stops - or never comes back - under a
// transform that cannot change the question. IF ONE OF THEM STARTS ANSWERING,
// THAT IS A WIN: re-pin it and say what it now emits.
//
// They are small on purpose. The population behind them is
// `B3_TWIN_TOTALITY=1` and `test/b3_twin_table.md`; what runs on every gate is
// a handful of named poses over the handful of transforms that matter to each.

namespace {

/// The named transforms out of `TotalitySweep`, so a pin that names one that
/// no longer exists REDS instead of silently testing nothing.
std::vector<TwinTransform> Named(const std::vector<std::string>& names) {
  const std::vector<TwinTransform> all = b3twin::TotalitySweep();
  std::vector<TwinTransform> out;
  for (const std::string& n : names) {
    size_t before = out.size();
    for (const TwinTransform& t : all)
      if (t.name == n) out.push_back(t);
    EXPECT_EQ(out.size(), before + 1) << "no transform named " << n;
  }
  return out;
}

}  // namespace

// THE WORST OUTCOME IN THE POPULATION AND THE ONLY ONE A TEST CANNOT ASSERT
// DIRECTLY: `random.tet.33` RESOLVES, and its `mirror.y` twin makes
// `RemoveOverlaps3D` NEVER RETURN. A test that hung would not be a test, so
// this pins the two halves that ARE observable and that together say the
// operator owes that input an answer:
//
//   - the pose resolves at base, so there is nothing wrong with the shape;
//   - the mirrored input is INSIDE the declared domain, is a valid closed
//     complex, and is the SAME SIZE COMPLEX as the base one - the mirror is a
//     signed permutation, so nothing rounded and nothing was decimated.
//
// It is worse than a refusal: a refusal at least publishes the input's own
// solid and says `resolved == false`. Measured 2026-08-09 at `7806b969`: no
// return in 240 s for an EIGHT-TRIANGLE input, and the UNMODIFIED tool hangs
// on it too (`B3_TWIN_POSE=random.tet.33` through `Hunt`), so it is not
// something this lane's code introduced. It was invisible because the refusing
// sweep opens with `if (probe.resolved) continue;`.
//
// `random.tet.33` is the pose `.claude/lane-preamble.md` cites as PASSING the
// valid-output-without-cleanup gate. It passes at base. Its y-mirror hangs.
TEST(TwinHunter, TheFiveNonTerminatingTwinsAllAnswerNow) {
  // THIS TEST IS THE WHOLE OF THE PIN NOW. It used to open by asserting that
  // `kNonTerminating` was empty, which asserted nothing - the list was a
  // constant. Calling the operator on all five is the assertion, and it FAILS
  // AS A HANG if the fix goes, which is why the pin it replaced asserted around
  // the call instead of making it.
  const b3pose::Pose pose = FindPose(b3pose::RandomPoses(), "random.tet.33");
  const b3twin::TwinRun base = b3twin::RunTwin(pose, true);
  ASSERT_TRUE(base.resolved);
  EXPECT_EQ(base.numTri, 16);

  // THE FIVE THAT DID NOT TERMINATE. Each is a signed permutation, so the twin
  // is the base's own solid moved and nothing is rounded - it owes the SAME
  // answer, not merely an answer. `numTri` is checked too: a twin that
  // "resolved" by emitting the pass-through would carry the input's 8.
  //
  // WITHOUT THE FIX THIS FAILS AS A HANG rather than as a red, which is why
  // the pin it replaces asserted AROUND the call instead of making it.
  // Bounded evidence at `5efaf291`, Release: killed at 90 s per transform,
  // against 0.2 s for all five here.
  for (const TwinTransform& t :
       Named({"cycle", "half.z", "mirror.y", "quarter.x", "swap.xy"})) {
    const b3twin::InputCheck check = b3twin::CheckInput(pose, t);
    EXPECT_TRUE(check.exact) << t.name << ": a signed permutation is exact";
    const b3twin::TwinRun twin =
        b3twin::RunTwin(b3twin::Transformed(pose, t), true);
    EXPECT_TRUE(twin.resolved) << t.name;
    EXPECT_EQ(twin.numTri, base.numTri) << t.name;
    EXPECT_NEAR(twin.volume, base.volume, 1e-9) << t.name;
    EXPECT_FALSE(twin.wrong) << t.name;
  }
}

// AN EXACT ISOMETRY STOPS THESE FROM RESOLVING. Same solid, two answers, and
// the transform is a signed permutation of the coordinates - exact for every
// input at every scale, so no property of the geometry can explain it.
//
// FOUR POSES, ONE FROM EACH FAMILY THAT CARRIES THE CLASS, and the lists are
// pinned as LISTS so an added, removed or renamed stopping transform reds
// rather than a count that moves with the sweep. `random.pile.28` is the one
// to look at first: it is in the family the owner treats as ORDINARY input,
// and SEVEN of the twelve isometries stop it.
//
// RE-PINNED TWICE ON 2026-08-10, AND THE SECOND TIME IS THE ONE TO READ. The
// segment index's rows started coming from `SegmentEndpointFacePairs`
// (`cru-facepair-source`) and FIVE stops went with it, across these two poses.
// Then that source was NARROWED (`cru-facepair-repair`) to the three strata
// that have a crossing point, because on `kEdgeInFacePlane` it answers about a
// SEGMENT and the index stores one POINT - and FOUR of the five came back.
//
//   * `dyadic.72`: ONE stop -> NONE, and it STAYS none. Under `quarter.y` it
//     emits tri=64 vol=18.7188, `solidMoved=0`, its own base answer. That win
//     is bought by the GRAZE half of the change and the narrowing does not
//     touch it. It joins the two empty-list poses below as a ratchet.
//   * `random.pile.28`: SEVEN stops -> THREE -> SEVEN AGAIN -> SIX. The keyed
//     edge-edge construction closes `half.x`: it emits tri=54 and mapped-home
//     volume 20.1144, the pose's own base answer, with `solidMoves == 0` and
//     the same input complex. The other six stops remain the list below.
//
// AND THAT IS A MEASUREMENT OF THE COPLANAR WORK'S PRIZE, NOT A REGRESSION.
// The four stops were being bought by an answer that attaches the FAR clip
// end's face pairs to the NEAR end's stored point - a false segment bound with
// nothing downstream to catch it - so the right answer for this pose was being
// reached through a wrong rule. What the arithmetic says is that a CORRECT
// point-valued answer for the in-plane stratum is worth these four stops, on a
// pose from the family the owner treats as ORDINARY input. The stratum is a
// different defect under separate design and its zero-measure contact question
// is open; this list is the ratchet that will show when it is closed.
//
// THREE OF THE FOUR LISTS ARE EMPTY NOW, AND AN EMPTY LIST IS THE STRONGER PIN.
// `nest.strict` stopped under `cycle` and `quarter.y` and `cop.three.up.z`
// under `quarter.y` when these were written at `7806b969`. All three stops are
// GONE at `350c909d` - `cru-b-partner` and `cru-b-partner-trim`, whose repair
// this sweep never re-measured because it lives on the branch that carries
// these tests. Re-measured here: `nest.strict` under either transform emits
// tri=28 vol=40 and `cop.three.up.z` under `quarter.y` emits tri=44 vol=92,
// which is each pose's OWN base answer with `solidMoved=0`, so the win is a
// win and not a second answer. The two poses stay in the fixture because the
// empty list is now the ratchet: any isometry that starts stopping them reds
// this test.
//
// Population behind these four, measured at `350c909d` over all 1,177
// RESOLVING poses (`B3_TWIN_TOTALITY=1`): 88 poses stop under an exact
// transform, 57 of them with the operator receiving a bit-identical complex.
// It was 90 and 63 over 1,167 poses at `7806b969`. NOT RE-MEASURED at either
// 2026-08-10 re-pin, and the direction is now UNKNOWN rather than "can only
// have fallen": the graze half removes stops and the narrowing puts in-plane
// stops back, so the two moves push opposite ways and only the sweep could
// say. Re-running it is a population measurement, which is ask-first.
//
// *** THIS ROW IS RED IN DEBUG+ASSERT AND IS DELIBERATELY LEFT RED
// (`cru-claude-repin16`, 2026-08-28). IT IS NOT A STALE PIN AND MUST NOT BE
// RE-PINNED UNTIL THE RAISE BELOW IS DIAGNOSED. ***
//
// WHAT IT READS: `random.pile.28` stops under SIX transforms in DEBUG+ASSERT,
// the pinned five plus `quarter.x`, and `rep.exactStops` reads 6 against 5.
//
// WHY THE PIN IS THE WRONG SHAPE. `HuntTotality` sets `kRefuses` straight off
// `run.resolved`, and in an assert build a raise sets that false, so this list
// is CONFIGURATION-DEPENDENT and the five were measured with `MANIFOLD_ASSERT`
// OFF. That much makes it a Release-shaped pin.
//
// WHY IT IS STILL NOT MINE TO RE-PIN, WHICH IS THE PART THAT MATTERS. The row
// is GREEN in DEBUG/no-assert and red only under `MANIFOLD_ASSERT`, so
// `quarter.x` is not a receipt-level refusal that the assert build merely
// spells differently - it is a `DEBUG_ASSERT` firing on a pose that, with the
// assertions inert, completes and publishes **its own base answer**: the
// paragraph above records tri=54 and volume 20.114386889967136 mapped home,
// character for character, with `solidMoved=0`. An assertion that fires on a
// run whose emitted solid is correct is either a live operator inconsistency or
// an over-strict assertion inherited from a contract that does not transfer.
// Adding `quarter.x` to the list would pin THAT, undiagnosed, as expected -
// which is how a wrong state becomes the specification
// ([[conservative-keep-is-not-automatically-safe]]).
//
// WHAT IS NEW HERE: the failure message now names the ASSERTION behind every
// stop (`StopCauses`), because a previous lane reached this exact red and had
// to record that it could not decode it - the report carried the transform's
// name and not the raise. Deciding it needs a `src/` question answered, which
// is a different lane.
//
// *** AND THE DECODE SEPARATES `quarter.x` FROM THE PINNED FIVE RATHER THAN
// JOINING THEM, WHICH IS WHY THE LIST MUST NOT SIMPLY GROW TO SIX. *** Measured
// 2026-08-28, DEBUG+ASSERT, this binary:
//
//   - ALL FIVE pinned stops raise `kSegmentWalkArrives` - a face-pair segment
//     walk not arriving. That is OUR assertion at OUR consistency site, so it
//     also sets the receipt and the same five stop in DEBUG/no-assert. They are
//     configuration-INDEPENDENT and the pin is right about them.
//   - `quarter.x` raises `'static_cast<size_t>(middle - edgePos.begin()) ==
//     nEdges' is false: Non-manifold edge!` in `PairUp` - UPSTREAM's own
//     assertion, in the assembly the shipped two-operand boolean shares, which
//     does NOT set our consistency flag. With assertions inert the run
//     completes and publishes the pose's own correct answer, which is exactly
//     why this row is green in DEBUG/no-assert and red here.
//
// SO THE SIXTH STOP IS NOT THE SAME KIND OF THING AS THE FIVE. It is the
// `PairUp` odd/short split-list class - the one that took five other tests red
// in this configuration and was repaired for the exact-grid poses on 2026-08-28
// - surviving here on a RANDOM-family pose, at the sibling arm of that function
// rather than the even-count arm. **That class is therefore not closed**, and
// this row is the thing that says so. Pinning `quarter.x` as an expected stop
// would delete that signal.
//
// WHAT MAKES THIS ROW GO GREEN: `quarter.x` ceasing to raise. Whoever gets
// there re-pins nothing - the list is already correct for that state.
TEST(TwinHunter, AnExactIsometryStopsTheseResolvingPosesFromResolving) {
  struct Witness {
    const char* pose;
    std::vector<b3pose::Pose> (*family)();
    int baseNumTri;
    double baseVolume;
    std::vector<std::string> stoppedBy;
  };
  const std::vector<Witness> witnesses = {
      // The RANDOM family - general position, no exact degeneracy placed on
      // purpose, and six isometries stop it.
      //
      // SIX -> FIVE, 2026-08-23 (`cru-claude-chordsign`), and `quarter.x` is
      // the one that came back. The in-plane retention guard stopped asking the
      // `+z`-chart tie sum `x12` whether a chord exists and started asking
      // `InPlaneChordBoundsTheOutput` - the clip and the two sheets. Under
      // `quarter.x` the pose now emits **tri=54, volume 20.114386889967136,
      // mapped home 20.114386889967136**, which is character for character its
      // own base answer, with `solidChecked=1` and `solidMoved=0` - so the win
      // is a win and not a second answer. The other five still stop it and all
      // five emit tri=36 volume 24, the un-deduplicated pass-through.
      {"random.pile.28",
       &b3pose::RandomPoses,
       54,
       20.1144,
       {"cycle", "half.y", "mirror.z", "point", "quarter.y"}},
      // The DYADIC sweep - the primary gate under the exact-coordinates
      // ruling. NOTHING STOPS IT ANY MORE - it stopped under `quarter.y`
      // until 2026-08-10.
      {"dyadic.72", &b3pose::DyadicPoses, 64, 18.7188, {}},
      // A coplanar contact that nests without crossing. NOTHING STOPS IT ANY
      // MORE - it stopped under `cycle` and `quarter.y` at `7806b969`.
      {"nest.strict", &b3pose::CoplanarContactPoses, 28, 40.0, {}},
      // Three coincident sheets in one plane, all facing the same way. NOTHING
      // STOPS IT ANY MORE - it stopped under `quarter.y` at `7806b969`.
      {"cop.three.up.z", &b3pose::CoplanarAdversaryPoses, 44, 92.0, {}},
  };
  for (const Witness& w : witnesses) {
    const b3pose::Pose pose = FindPose(w.family(), w.pose);
    const TotalityReport rep = b3twin::HuntTotality(
        pose, Named({"mirror.x", "mirror.y", "mirror.z", "point", "half.x",
                     "half.y", "half.z", "quarter.x", "quarter.y", "quarter.z",
                     "cycle", "swap.xy"}));
    EXPECT_TRUE(rep.baseResolved) << w.pose;
    EXPECT_EQ(rep.baseNumTri, w.baseNumTri) << w.pose;
    EXPECT_NEAR(rep.baseVolume, w.baseVolume, 1e-4) << w.pose;
    EXPECT_EQ(StopNames(rep, Totality::kRefuses), w.stoppedBy)
        << w.pose << " - if this list SHRANK that is a WIN: re-pin it and say"
        << " what the pose now emits under the transform that was stopping it."
        << " Every refusing transform with its cause:" << StopCauses(rep);
    // EVERY ONE OF THEM IS THE STRONGEST KIND OF WITNESS: the coordinates are
    // an exact transform AND the operator received the same complex it
    // received at base. Nothing rounded and nothing was decimated on the way
    // in, so the input is not an explanation.
    EXPECT_EQ(rep.exactStops, static_cast<int>(w.stoppedBy.size())) << w.pose;
    EXPECT_EQ(rep.exactStopsSameComplex, rep.exactStops) << w.pose;
    EXPECT_EQ(rep.roundingStops, 0) << w.pose;
    EXPECT_EQ(rep.neverReached, 0) << w.pose << ": an isometry cannot round";
    // AND NO ISOMETRY EVER MOVES THE SOLID. The three-way verdict earns its
    // third arm here: where these poses do answer, they answer with the same
    // solid, so the defect is TOTALITY and not a wrong answer.
    EXPECT_EQ(rep.solidMoves, 0) << w.pose;
  }
}

// THE MIRROR-ONLY WITNESS, SCOPED TO THE TRANSFORMS THAT KEEP EVERY AXIS IN
// ITS ROLE - and that scope is the point of the test rather than a detail.
//
// A quarter turn, the axis cycle and `swap.xy` all move a coordinate into
// another coordinate's slot, so a difference under one of them can always be
// explained by a comparison cascade asking a different axis first. Worse, the
// `Manifold::Impl` constructor RE-TRIANGULATES the rotated part - measured on
// this pose, `quarter.x` arrives with different face diagonals and a crossing
// point an ulp away - so the two runs are not handed the same complex and the
// twin is not a twin. The SEVEN transforms here (three mirrors, three half
// turns, the point reflection) all map each axis onto itself, so nothing about
// the frame can account for a difference and every divergence is a defect.
//
// `cop.tee.through.y` IS ORDINARY CAD: two axis-aligned blocks, every
// coordinate a small integer, whose `y = 0` faces are exactly coplanar with
// footprints that CROSS rather than nest. It resolves at 48, which is its
// exact volume, and four of the seven made it fail `kSourceEdgeParity`.
//
// DISSECTED (`cru-next-twin`, 2026-08-09) - the two runs agree on the crossing
// list, on every source-vertex label and on every winding step, and diverge on
// the RETENTION of ONE record: block A's `y = 0` triangulation DIAGONAL
// `(0,0,4)-(4,0,0)` against block B's coplanar `y = 0` triangle, clipped
// between `(1,0,3)` and `(2,0,2)`. Both clip ends are events, so the record's
// net winding step is 0 and the walk's running winding is the same on both
// sides; the step it TESTS was read off whichever clip end the crossing list
// named, which `InPlaneClipEnd` orders along the representative source
// halfedge - and the mirror reverses that halfedge, because `Manifold::Impl`
// re-sorts the vertices by Morton code. See `WindingStepAlongSourceEdge`.
TEST(TwinHunter, AnExactMirrorOfACoplanarTeeStopsItFromResolving) {
  const b3pose::Pose pose =
      FindPose(b3pose::CoplanarAdversaryPoses(), "cop.tee.through.y");
  const TotalityReport rep = b3twin::HuntTotality(
      pose, Named({"mirror.x", "mirror.y", "mirror.z", "point", "half.x",
                   "half.y", "half.z"}));
  ASSERT_EQ(rep.findings.size(), 7u);
  EXPECT_TRUE(rep.baseResolved);
  EXPECT_EQ(rep.baseNumTri, 36);
  EXPECT_NEAR(rep.baseVolume, 48.0, 1e-9);

  // THE FOUR THAT STOPPED IT WERE EXACTLY THE FOUR THAT NEGATE `x`, which is
  // what made this a MIRROR class and not the axis-role class the three
  // excluded transforms carry. NOTHING STOPS IT ANY MORE and the empty list
  // is the stronger pin: any isometry that starts stopping it reds this.
  // Re-measured when the list emptied - all seven emit tri=36 and, mapped
  // home, volume 48, which is the pose's own base answer and its exact union
  // volume, with `solidMoves == 0`.
  EXPECT_EQ(StopNames(rep, Totality::kRefuses), std::vector<std::string>({}))
      << "if this list GREW that is a REGRESSION: the four that used to be"
      << " here were half.y, half.z, mirror.x and point";

  // THE STRONGEST KIND OF WITNESS, and each clause removes one explanation
  // that is not a defect of ours: the coordinates are an EXACT transform of
  // the ones they came from, the operator received the SAME COMPLEX it
  // received at base, and no input was rounded or decimated on the way in.
  EXPECT_EQ(rep.exactStops, 0);
  EXPECT_EQ(rep.exactStopsSameComplex, rep.exactStops);
  EXPECT_EQ(rep.roundingStops, 0);
  EXPECT_EQ(rep.neverReached, 0) << "a signed permutation cannot round";

  // AND WHERE IT DOES ANSWER IT ANSWERS WITH THE SAME SOLID. This is the half
  // that must hold whatever the list above says, so it is the one to read if a
  // later change empties that list: the defect is TOTALITY, never a second
  // answer.
  EXPECT_EQ(rep.solidMoves, 0);
  for (const b3twin::TotalityFinding& f : rep.findings) {
    EXPECT_TRUE(f.exactInput) << f.transform;
    EXPECT_TRUE(f.sameComplexAsBase) << f.transform;
    if (f.outcome != Totality::kResolves) continue;
    EXPECT_TRUE(f.mappedHomeExactly) << f.transform;
    EXPECT_EQ(f.numTri, rep.baseNumTri) << f.transform;
    EXPECT_NEAR(f.homeVolume, rep.baseVolume, 1e-9) << f.transform;
  }
}

// THE PARTIAL-COLLAPSE BAND, AND IT IS NOT WHERE ANYONE WOULD LOOK FOR IT.
//
// `random.sphere.10` resolves at every octave up to `2^36`, REFUSES at `2^37`
// and `2^38`, and the operator is handed THE SAME SIZE COMPLEX at all of them
// - 144 triangles, 76 distinct source points, nothing merged and nothing
// decimated. So the only thing that changed is the ROUNDING of the
// coordinates, which is exactly the regime where rounding manufactures exact
// coincidences - two points an ulp apart landing on one value, an edge landing
// exactly on a face - out of a pose that had none.
//
// TWO THINGS THIS PINS THAT A COUNT WOULD NOT:
//   * `2^52`, where binary64 spacing passes 1 and a pose's fractional
//     coordinates cease to exist, IS NOT THE BOUNDARY. By `2^40` this input is
//     already being ERASED at construction, twelve octaves earlier, and the
//     first time two source points of this pose merge is `2^49`. The boundary
//     is set by `MaxEpsilon` (`src/shared.h`), which derives a cleanup
//     threshold from the ABSOLUTE largest coordinate - `1e-12 * 2^e` - not by
//     the binary64 spacing `2^(e-52)`. The two are twelve octaves apart and the
//     coarser one always arrives first.
//   * THE REFUSAL AND THE ERASURE ARE DIFFERENT BANDS. Refusing is OURS;
//     erasing is the input never reaching us. Filing either as the other would
//     manufacture or hide a defect, which is why they are separate outcomes.
TEST(TwinHunter, ThePartialCollapseBandRefusesOnAnIdenticalComplex) {
  const b3pose::Pose pose = FindPose(b3pose::RandomPoses(), "random.sphere.10");
  const TotalityReport rep = b3twin::HuntTotality(
      pose, b3twin::OctaveShifts({30, 37, 38, 39, 40, 49, 52}));
  ASSERT_TRUE(rep.baseResolved);
  ASSERT_EQ(rep.findings.size(), 7u);
  EXPECT_EQ(rep.baseHealth.implTri, 144);
  EXPECT_EQ(rep.baseHealth.distinctPoints, 76);

  // `2^30`: an ordinary answer, and the control that says the ladder itself
  // breaks nothing.
  EXPECT_EQ(rep.findings[0].outcome, Totality::kResolves);
  EXPECT_TRUE(rep.findings[0].sameComplexAsBase);

  // `2^37` and `2^38`: WE REFUSE, on the same complex.
  for (const int i : {1, 2}) {
    EXPECT_EQ(rep.findings[i].outcome, Totality::kRefuses)
        << rep.findings[i].transform
        << " ANSWERS NOW - that is a WIN, re-pin it";
    EXPECT_TRUE(rep.findings[i].sameComplexAsBase) << rep.findings[i].transform;
    EXPECT_EQ(rep.findings[i].health.implTri, 144);
    EXPECT_EQ(rep.findings[i].health.distinctPoints, 76)
        << "not one source point has merged yet";
    EXPECT_FALSE(rep.findings[i].exactInput);
  }

  // `2^39`: an answer again, but the input arrived DECIMATED - the cleanup
  // threshold has passed this mesh's feature size, so it is a different
  // question and a different answer is correct.
  EXPECT_EQ(rep.findings[3].outcome, Totality::kResolves);
  EXPECT_FALSE(rep.findings[3].sameComplexAsBase);
  EXPECT_EQ(rep.findings[3].health.implTri, 24);

  // `2^40`: the input is ERASED at construction and NEVER REACHES US. Not our
  // failure, and it is counted and named as such.
  EXPECT_EQ(rep.findings[4].outcome, Totality::kNeverReachedUs);
  EXPECT_EQ(rep.findings[4].health.implTri, 0);
  EXPECT_TRUE(rep.findings[4].health.inDomain);
  EXPECT_EQ(rep.findings[4].health.status, manifold::Manifold::Error::NoError)
      << "erased is not rejected - the constructor returns NoError and no "
         "triangles";
  EXPECT_STREQ(b3twin::WhyNotReached(rep.findings[4].health), "erased");

  // `2^49` is the FIRST octave at which any pose in the random family loses a
  // source point to rounding (4 of 749 there), and `2^52` is the octave
  // everyone expects to matter. THIS pose still has all 76 of its points at
  // `2^49` and is down to 40 at `2^52`. Both are long past `2^40`, where its
  // input stopped arriving, so neither is the boundary - which is the whole
  // reason the octaves were walked instead of jumped.
  EXPECT_EQ(rep.findings[5].health.distinctPoints, 76);
  EXPECT_EQ(rep.findings[6].health.distinctPoints, 40);
  EXPECT_EQ(rep.findings[5].outcome, Totality::kNeverReachedUs);
  EXPECT_EQ(rep.findings[6].outcome, Totality::kNeverReachedUs);
}

// AN EXACT TRANSLATION INTO THE SAME BAND MOVES THE SOLID - the worst verdict
// the three-way classifier has, and the population reading is that it is the
// ONLY transform kind that ever reaches it. Over all 1,167 resolving poses no
// isometry, no reordering and no translation up to `2^30` moved a solid; 690
// poses moved one at `2^37`..`2^41`.
//
// `dyadic.72` is the witness. Its coordinates are multiples of `1/4`, and at
// `2^38` the binary64 spacing is `2^-14`, so the shift is EXACT on every
// coordinate and the input arrives with its 36 triangles intact. The emitted
// solid still moves, from 18.7188 to 18.4714.
//
// THE CAUSE IS NAMED AND IT IS NOT A DECISION OF THIS OPERATOR: the emitted
// mesh's `epsilon_` comes from `MaxEpsilon(-1, bBox_)` = `1e-12 *
// bBox_.Scale()` (`src/shared.h`), and `Box::Scale()` is the ABSOLUTE largest
// coordinate rather than the extent. At `2^38` that is 0.27 model units
// against a pose whose own grid step is 0.25, so the tail's decimation removes
// real geometry. This is the sticky-tolerance behaviour the declared-domain
// ruling already records about the surrounding library. It is pinned here
// because under the stated contract an EXACT translation owes the same solid,
// and a measured violation with a named cause is worth more than an
// unmeasured expectation.
//
// A MISATTRIBUTION, CORRECTED 2026-08-10 (`cru-material-test-only`, and the
// owner caught it). For a few hours this comment said the material check had
// found "the SECOND wrong-solid class ... and the first one it found by
// itself", because `LosesInputMaterial` read 1 at `2^38` and `2^39` and the
// ledger turned that into a refusal. THAT READING WAS WRONG. What the check
// saw is the epsilon-band DECIMATION doing exactly what it does at that scale -
// the mechanism the paragraph above already named, and an accepted contract
// violation pinned in this file before that check existed. Calling it a wrong
// solid credited the check with a discovery and hid the real defect's owner.
//
// IT IS STILL A REAL DEFECT AND THE TWIN HUNTER OWNS IT. An exact translation
// owes the same solid, and this one does not deliver it: `solidMoves == 2`,
// which is the worst verdict this file has. That is the honest report. A
// refusal was not.
//
// THE TOLERANCE, AND WHERE IT COMES FROM - this is the first per-caller case
// the owner's ruling asked for ("a tolerance that may be per test"). The twin
// hunter grades `RemoveOverlaps3D`'s output, so it states
// `b3pose::MaterialBand(out)`: the emitted mesh's own `epsilon_`/`tolerance_`,
// which for THIS pose is 3.25e-12 at home, 0.00107 at `2^30`, 0.2749 at `2^38`
// and 0.5498 at `2^39`. Nobody picks those numbers - `Box::Scale()` is the
// absolute largest coordinate, so the band grows with the shift while the
// pose's own grid step stays 1/4, and that IS the defect this test pins.
//
// AND THE BAND COVERS THIS LOSS ON THIS POSE. THAT IS AN OBSERVATION AT TWO
// POINTS, NOT A LAW - stated that way after `cru-material-regate` graded the
// paragraph that used to stand here ([[one-instance-is-not-a-law]]; this
// project has promoted a correlate to a law three times).
//
// WHAT WAS MEASURED, by bisecting the tolerance on this one pose. The deepest
// lost sample sits at 0.125 of a model unit at `2^38` against a band of
// 0.27487790694725001, and at 0.25 against a band of 0.54975581389124994 at
// `2^39` - ratios 0.45474735088108742 and 0.45474735088377582. Both the band
// and the lost depth DOUBLE with the octave, so the loss scales with the
// decimation rather than sitting at a fixed geometric depth, which is what says
// the cause is the band and not the pose. SAMPLE SIZE: one pose, two octaves.
//
// WHAT WAS DROPPED WITH IT. The prose here used to explain that ratio as a
// general half-band relation - `CollapseShortEdges` erases a feature at most
// one band thick and `MaterialSamples` probes its midpoint, so an erasable
// feature's sample is at most half a band deep. That is a FIT to two points and
// it is not being kept as a hypothesis either: no sample here is traced to a
// particular collapsed edge, colinear collapse is not a short-edge thickness
// rule, and the stacking across repeated collapses is unbounded. The tolerance
// is the FULL band rather than half of it, and with no relation to lean on that
// is simply the conservative choice.
TEST(TwinHunter, AnExactTranslationIntoTheEpsilonBandMovesTheSolid) {
  const b3pose::Pose pose = FindPose(b3pose::DyadicPoses(), "dyadic.72");
  const TotalityReport rep =
      b3twin::HuntTotality(pose, b3twin::OctaveShifts({30, 38, 39}));
  ASSERT_TRUE(rep.baseResolved);
  ASSERT_EQ(rep.findings.size(), 3u);
  EXPECT_EQ(rep.baseHealth.implTri, 36);
  for (const b3twin::TotalityFinding& f : rep.findings) {
    EXPECT_TRUE(f.exactInput) << f.transform
                              << ": 1/4 is exact at every one "
                                 "of these octaves, so this is a twin";
    EXPECT_TRUE(f.sameComplexAsBase) << f.transform;
  }
  // `2^30`: epsilon is 1.1e-3 against a 0.25 grid, and the solid holds.
  EXPECT_EQ(rep.findings[0].outcome, Totality::kResolves);
  EXPECT_TRUE(rep.findings[0].solidChecked);
  EXPECT_TRUE(rep.findings[0].mappedHomeExactly);
  EXPECT_FALSE(rep.findings[0].solidMoved);
  EXPECT_NEAR(rep.findings[0].homeVolume, rep.baseVolume, 1e-9);
  // `2^38` and `2^39`: epsilon is 0.27 and 0.55 against a 0.25 grid, the
  // decimation eats real material, and the pose RESOLVES - the material check
  // forgives a loss inside the band its own tail applied, which is the
  // difference between grading the decimation and grading this operator.
  for (const int i : {1, 2}) {
    EXPECT_EQ(rep.findings[i].outcome, Totality::kResolves)
        << rep.findings[i].transform
        << ": the epsilon band now stops this pose - the tolerance is supposed "
           "to cover the decimation, so read the lane notebook before "
           "re-pinning";
    EXPECT_TRUE(rep.findings[i].solidChecked) << rep.findings[i].transform;
    EXPECT_TRUE(rep.findings[i].mappedHomeExactly) << rep.findings[i].transform;
    EXPECT_TRUE(rep.findings[i].solidMoved) << rep.findings[i].transform;
  }
  // THE DEFECT, IN NUMBERS, AND IT IS A MOVED SOLID RATHER THAN A REFUSAL. The
  // volumes are the ones the comment above quotes, mapped home by the exact
  // inverse shift, so they are comparable with the base.
  EXPECT_NEAR(rep.baseVolume, 18.71875, 1e-12);
  EXPECT_NEAR(rep.findings[1].homeVolume, 18.471354166666664, 1e-9);
  EXPECT_NEAR(rep.findings[2].homeVolume, 17.541666666666664, 1e-9);
  EXPECT_EQ(rep.findings[1].numTri, 52);
  EXPECT_EQ(rep.findings[2].numTri, 44);
  // NO `exactStop` HERE. An exact transform that STOPS a resolving pose is the
  // other defect kind entirely, and reporting this one as that was the
  // misattribution the header paragraph corrects.
  EXPECT_EQ(rep.exactStops, 0);
  EXPECT_EQ(rep.exactStopsSameComplex, 0);
  EXPECT_EQ(rep.solidMoves, 2);
}

// THE ELEVEN "OPERATOR-OWNED SOLID MOVERS" ARE THE INHERITED TOLERANCE, AND
// THE RESIDUAL THAT IS LEFT SITS BELOW THE SHIFTED FRAME'S GRID STEP.
//
// `cru-totality-gate` (2026-08-09) swept the resolving population under exact
// transforms and reported 690 moved solids. Two controls removed most of them:
// rebuilding the shifted input with home epsilon and tolerance restored
// removed 636, and exact-transforming the ALREADY BUILT `Impl` - complex
// preserved - and restoring home epsilon and tolerance removed 679. The report
// then called the remaining ELEVEN operator-owned, all of them exact
// `shift.e41` transforms of 8-triangle tetra inputs, and labelled the cause a
// hypothesis: "a coordinate-sensitive operator ordering or predicate path
// downstream of input construction". It did not dissect one.
//
// I RAN THAT CONTROL AT FIVE OCTAVES INSTEAD OF ONE, AND THE HYPOTHESIS IS
// WRONG. With the caller's epsilon and tolerance kept, all eleven return the
// HOME answer at `2^30`, `2^37`, `2^38` and `2^39` - identical triangle count,
// volume delta EXACTLY zero, and no output vertex further than one ulp from
// where the home run put it. There is no ordering to be sensitive to and no
// predicate path that turns over; the whole effect at those octaves is the
// tolerance a shifted `Impl` inherits from its own bounding box, which is
// `Box::Scale()` times a constant and reaches 2.2 at `2^41` - LARGER THAN THE
// POSE, whose extent is about 3. An operator handed a tolerance bigger than the
// shape and returning less of it is honouring what it was told.
//
// AT `2^41` A RESIDUAL SURVIVES THE CONTROL, AND IT IS AT THE FLOOR RATHER
// THAN ABOVE IT. Volume moves by 3.7e-5 to 6.1e-4 and the worst output vertex
// moves 1.7e-4 to 3.9e-4, against a frame grid step of `2^(41-52)` = 4.88e-4.
// Every one of those displacements is BELOW ONE STEP of the finest grid the
// shifted frame has. A constructed point cannot be placed more precisely than
// that in binary64, so this is not a defect to fix - it is the arithmetic
// floor, and it is what a translation-equivariance claim has to be stated
// against.
//
// SO THE GATE'S NUMBER IS RIGHT AND ITS BAND IS THE PROBLEM. For
// `random.tet.3` it reported 4.66976 against a home 4.66962, and this test
// reproduces that to the digit. But `kSymDiffRelBand` is 1e-9 RELATIVE, and
// the floor at `2^41` is 4.88e-4 absolute - 1e-4 relative on a pose this size.
// The band is five orders below the floor at that octave, so it reports the
// floor as a defect. The eleven come off the board as operator defects and go
// back on as the statement of what an exact translation can promise.
//
// THIS DOES NOT RETIRE THE WRONG-SOLID FAILURE MODE, AND SAYING SO MATTERS
// because these eleven were the evidence I gave the owner for it. That mode is
// real and is established elsewhere: the sign witness published TWO components
// against a truth of ONE with a symmetric difference of -500, found by
// `cru-signrobust` on 2026-08-10. The claim that stands is "the operator can
// publish a wrong solid", on that witness. The claim that does NOT stand is
// "eleven random tetrahedra move under an exact translation for a reason we
// have not found".
//
// THE REPAIR FOR THAT WITNESS DID NOT LAND. `cru-sign-gate` broke it on three
// surfaces on 2026-08-11 and it stays on `lane/cru-signrobust`. The
// MEASUREMENT above is untouched by that - what was refuted is the fix, whose
// replacement primitive returns the wrong sign one ulp from the plane inside
// the declared domain, and whose reconditioning of one `LexSign` term covers a
// quarter of a surface where any of four terms can decide alone. So the wrong
// solid is still reachable and this paragraph is still the reason the arm
// below reads magnitude rather than one side.
//
// THE FIELD THIS FIXTURE DISTINGUISHES TAKES TWO VALUES, so it cannot be blind
// to its own class ([[a-degenerate-fixture-cannot-see-its-defect-class]]): the
// SAME shifted complex is run twice per octave, once with the inherited
// tolerance and once with the caller's, and the test requires the inherited
// run to MOVE at `2^41` while the controlled run holds. A change that made
// every run identical would red the first half.
TEST(TwinHunter, AnExactOctaveShiftHoldsOnceTheCallersToleranceIsKept) {
  // The eleven `cru-totality-gate` named, in its order.
  const char* kMovers[] = {"random.tet.3",   "random.tet.10", "random.tet.12",
                           "random.tet.18",  "random.tet.34", "random.tet.47",
                           "random.tet.71",  "random.tet.74", "random.tet.82",
                           "random.tet.126", "random.tet.136"};
  const std::vector<b3pose::Pose> random = b3pose::RandomPoses();

  int inheritedMovedAt41 = 0;
  for (const char* name : kMovers) {
    const b3pose::Pose pose = FindPose(random, name);
    const manifold::Manifold::Impl home = b3pose::PoseInput(pose);
    bool homeOk = false;
    const manifold::Manifold homeOut =
        manifold::Manifold::FromImpl(std::make_shared<manifold::Manifold::Impl>(
            manifold::RemoveOverlaps3D(home, nullptr, &homeOk)));
    ASSERT_TRUE(homeOk) << name;
    const double homeVolume = homeOut.Volume();
    const size_t homeTri = homeOut.NumTri();
    const manifold::MeshGL64 homeMesh = homeOut.GetMeshGL64();

    for (const int e : {30, 37, 38, 39, 41}) {
      const TwinTransform t = b3twin::OctaveShift(e);
      const double step = std::ldexp(1.0, e - 52);
      // The complex is preserved: this transforms the BUILT `Impl` rather than
      // rebuilding the pose, so no coincidence is recomputed and no part is
      // re-fitted. `Transform` is const and returns a new `Impl` - a probe that
      // called it for its side effect measured nothing and still printed a
      // magnitude-scaled delta, because mapping an unshifted answer out to
      // `2^e` and back rounds it by about one step times a moment arm.
      const manifold::Manifold::Impl shifted =
          home.Transform(b3twin::PartMatrix(t, true));

      // Arm one: the tolerance the shifted `Impl` inherits.
      // CATCH INSIDE THE LOOP, which is the rule for a per-shape sweep, and it
      // is not defensive here - the inherited arm RAISES. Measured after
      // cru-fuse-represent flagged this test red in DEBUG+ASSERT while I had
      // only ever run it in Release: at the top octaves the operator publishes
      // a DOUBLED COPLANAR SHEET and `kOutputDoubledSheet` fires. In Release
      // that assertion is not compiled and the surface goes out silently, so
      // the two builds disagreed and only one of them was telling the truth.
      // A raise IS a failed shape, which is what `resolved == false` means, so
      // the inherited arm is allowed to fail - that is the whole point of it.
      bool inheritedOk = false;
      manifold::Manifold inherited;
      const std::string inheritedRaise = b3pose::RunCatchingAssertion([&]() {
        inherited = manifold::Manifold::FromImpl(
            std::make_shared<manifold::Manifold::Impl>(
                manifold::RemoveOverlaps3D(shifted, nullptr, &inheritedOk)));
      });
      if (!inheritedRaise.empty()) inheritedOk = false;
      const double inheritedHome =
          inherited.Transform(b3twin::InverseMatrix(t)).Volume();
      if (e == 41 && std::fabs(inheritedHome - homeVolume) >
                         b3pose::kSymDiffRelBand * homeVolume)
        ++inheritedMovedAt41;

      // Arm two: the caller's own epsilon and tolerance, same coordinates.
      manifold::Manifold::Impl restored = shifted;
      restored.epsilon_ = home.epsilon_;
      // THE CONTROLLED ARM IS HELD TO THE OPPOSITE STANDARD. The claim of this
      // test is that with the caller's own tolerance the answer IS the home
      // answer, so a raise here would refute it outright rather than being an
      // allowed outcome. It is caught only so the failure names the pose.
      bool restoredOk = false;
      manifold::Manifold controlled;
      const std::string restoredRaise = b3pose::RunCatchingAssertion([&]() {
        controlled = manifold::Manifold::FromImpl(
            std::make_shared<manifold::Manifold::Impl>(
                manifold::RemoveOverlaps3D(restored, nullptr, &restoredOk)));
      });
      EXPECT_TRUE(restoredRaise.empty())
          << name << " e" << e << ": the CONTROLLED arm raised - "
          << restoredRaise;
      EXPECT_TRUE(restoredOk) << name << " e" << e;
      if (!restoredRaise.empty()) continue;
      const manifold::Manifold mapped =
          controlled.Transform(b3twin::InverseMatrix(t));

      EXPECT_EQ(mapped.NumTri(), homeTri)
          << name << " e" << e
          << ": the controlled run must return the home COMPLEX, not just a "
             "solid of the same size";

      // Every output vertex, mapped home BY HAND from the raw shifted
      // coordinates. Doing it through `Manifold::Transform` and then reading
      // `GetMeshGL64` returns the SHIFTED coordinates - the transform is
      // pending until something forces it, and `Volume()` forces it while the
      // mesh read does not. That cost one wrong measurement of `sqrt(3) * 2^30`
      // before it was noticed.
      const manifold::MeshGL64 mesh = controlled.GetMeshGL64();
      double worst = 0.0;
      for (size_t i = 0; i < mesh.NumVert(); ++i) {
        const manifold::vec3 p(mesh.vertProperties[i * mesh.numProp + 0],
                               mesh.vertProperties[i * mesh.numProp + 1],
                               mesh.vertProperties[i * mesh.numProp + 2]);
        const manifold::vec3 q = p - t.shift;
        double best = std::numeric_limits<double>::infinity();
        for (size_t j = 0; j < homeMesh.NumVert(); ++j) {
          const manifold::vec3 h(
              homeMesh.vertProperties[j * homeMesh.numProp + 0],
              homeMesh.vertProperties[j * homeMesh.numProp + 1],
              homeMesh.vertProperties[j * homeMesh.numProp + 2]);
          best = std::min(best, manifold::la::length(q - h));
        }
        worst = std::max(worst, best);
      }

      if (e < 41) {
        // Below `2^41` the answer is not merely close, it is THE HOME ANSWER.
        EXPECT_EQ(mapped.Volume(), homeVolume)
            << name << " e" << e << ": exact equality, not a band";
        EXPECT_LE(worst, 1e-15) << name << " e" << e
                                << ": every output vertex is where home put it";
      } else {
        // At `2^41` the frame's own grid step is the bar, and the residual is
        // required to be UNDER it - a real bound, not a tolerance chosen to
        // pass. `worst` reads 1.7e-4 to 3.9e-4 against a step of 4.88e-4.
        EXPECT_LT(worst, step)
            << name << " e" << e << ": step " << step
            << " - a constructed point cannot be placed finer than this";
        // The bound comes from `FrameFloor`, not from a number written here,
        // so the guard the instrument now grades WITH is the guard this
        // measurement is graded AGAINST - one statement of the floor, with a
        // consumer ([[an-authority-with-no-consumer-cannot-be-real]]).
        EXPECT_LT(std::fabs(mapped.Volume() - homeVolume),
                  b3twin::FrameFloor(t, homeOut))
            << name << " e" << e;
      }
    }
  }
  // The gate's own headline number for the pose it quoted, reproduced. Home
  // 4.66962185, controlled `2^41` 4.66975..., which is the 4.66976 the gate
  // reported - so this test is grading the same measurement it corrects.
  const b3pose::Pose three = FindPose(random, "random.tet.3");
  const manifold::Manifold::Impl home = b3pose::PoseInput(three);
  bool ok = false;
  const manifold::Manifold homeOut =
      manifold::Manifold::FromImpl(std::make_shared<manifold::Manifold::Impl>(
          manifold::RemoveOverlaps3D(home, nullptr, &ok)));
  EXPECT_NEAR(homeOut.Volume(), 4.66962185, 1e-8);

  // AND THE DISTINGUISHING FIELD REALLY TAKES BOTH VALUES. With the inherited
  // tolerance, `2^41` moves the solid on every one of the eleven - which is
  // what makes the controlled half of this test a measurement rather than a
  // restatement.
  EXPECT_EQ(inheritedMovedAt41, 11)
      << "the inherited-tolerance arm stopped moving, so the controlled arm no "
         "longer distinguishes anything";
}

// ---------------------------------------------------------------------------
// THE POPULATION SWEEP AND THE OCTAVE LADDER - MANUALLY INVOKED
// ---------------------------------------------------------------------------

// B3_TWIN_TOTALITY=1 [B3_TWIN_FAMILY=<name>]  every RESOLVING pose in all
// seven families, against `TotalitySweep` (the 21 default transforms plus six
// octave shifts out to `2^99`). The verdict is "did any transform make it
// REFUSE", which is the direction `TheFullSweepOverEveryRefusingPose` cannot
// see.
TEST(TwinHunter, TheTotalitySweepOverEveryResolvingPose) {
  const char* gate = std::getenv("B3_TWIN_TOTALITY");
  if (gate == nullptr || std::string(gate) != "1") {
    GTEST_SKIP() << "the totality sweep is 22.7 s over all 1,167 RESOLVING "
                    "poses x 29 transforms, so it is not on a gate: set "
                    "B3_TWIN_TOTALITY=1 (optionally B3_TWIN_FAMILY=<name>, "
                    "B3_TWIN_POSE=<name> for one pose, or "
                    "B3_TWIN_STRIDE/B3_TWIN_OFFSET/B3_TWIN_START to shard - a "
                    "shard states itself on the summary line). The pinned "
                    "stops above run on every gate.";
  }
  // ONE POSE BY NAME, one transform at a time, with the outcome printed as
  // each finishes. This is the entry point for a dissection lane and it is
  // also how a HANG is localized: a whole-sweep call returns nothing until it
  // is done, so a pose that never comes back names no transform.
  const char* one = std::getenv("B3_TWIN_POSE");
  if (one != nullptr) {
    for (const Family& fam : AllFamilies())
      for (const b3pose::Pose& pose : fam.poses) {
        if (pose.name != std::string(one)) continue;
        for (const TwinTransform& t : b3twin::TotalitySweep()) {
          const TotalityReport rep =
              b3twin::HuntTotality(pose, std::vector<TwinTransform>{t});
          const b3twin::TotalityFinding& f = rep.findings.front();
          std::cout << "ONE " << fam.name << " " << pose.name << " "
                    << f.transform << " " << b3twin::TotalityName(f.outcome)
                    << (f.exactInput ? " exact" : " rounds")
                    << " tri=" << f.numTri << " home=" << f.homeVolume
                    << " solidMoved=" << (f.solidMoved ? 1 : 0)
                    << " pts=" << f.health.distinctPoints << "/"
                    << f.health.posePoints << " implTri=" << f.health.implTri
                    << " why=" << b3twin::WhyNotReached(f.health) << std::endl;
        }
      }
    return;
  }
  const char* only = std::getenv("B3_TWIN_FAMILY");
  // SHARDING, and the sweep says so in its own output. `random` alone is ~40
  // minutes because a rotation genuinely re-triangulates a general-position
  // pose, so nearly every exact isometry reaches the symmetric-difference
  // boolean. A shard is stated as `shard=<offset>/<stride>` on the summary
  // line - a sweep that silently sampled would read as full coverage.
  const char* strideEnv = std::getenv("B3_TWIN_STRIDE");
  const char* offsetEnv = std::getenv("B3_TWIN_OFFSET");
  const int stride = strideEnv == nullptr ? 1 : std::max(1, atoi(strideEnv));
  const int offset = offsetEnv == nullptr ? 0 : atoi(offsetEnv);
  // RESUMING PAST A POSE THAT NEVER RETURNS, AND THIS IS THE WHOLE MECHANISM
  // FOR IT. The sweep prints a FLUSHED PROGRESS line before each pose, so a run
  // killed by a bounded timeout names the pose that did not come back, and
  // `B3_TWIN_START=<n>` restarts past it. That is how the one non-termination
  // this sweep has ever seen was found. There is deliberately no registry of
  // known hangs to skip - see the note above `StopNames`.
  const char* startEnv = std::getenv("B3_TWIN_START");
  const int start = startEnv == nullptr ? 0 : atoi(startEnv);
  const std::vector<TwinTransform> sweep = b3twin::TotalitySweep();

  int resolving = 0, stopped = 0, exactStopped = 0, roundingStopped = 0,
      nudgeStopped = 0, solidMovers = 0, neverAny = 0, pureStopped = 0;
  for (const Family& fam : AllFamilies()) {
    if (only != nullptr && std::string(only) != fam.name) continue;
    int famResolving = 0, famStopped = 0, famExact = 0, famRounding = 0,
        famNudge = 0, famNever = 0, famPure = 0;
    for (const b3pose::Pose& pose : fam.poses) {
      const b3twin::TwinRun probe = b3twin::RunTwin(pose, false);
      if (!probe.resolved) continue;
      ++resolving;
      ++famResolving;
      if ((resolving - 1) % stride != offset % stride) continue;
      if (resolving - 1 < start) continue;
      std::cout << "PROGRESS " << (resolving - 1) << " " << fam.name << " "
                << pose.name << std::endl;
      const TotalityReport rep = b3twin::HuntTotality(pose, sweep);
      if (rep.StopsResolving() > 0) {
        ++stopped;
        ++famStopped;
      }
      if (rep.exactStops > 0) {
        ++exactStopped;
        ++famExact;
      }
      if (rep.exactStopsSameComplex > 0) {
        ++pureStopped;
        ++famPure;
      }
      if (rep.roundingStops > 0) {
        ++roundingStopped;
        ++famRounding;
      }
      if (rep.nudgeStops > 0) {
        ++nudgeStopped;
        ++famNudge;
      }
      if (rep.solidMoves > 0) ++solidMovers;
      if (rep.neverReached > 0) {
        ++neverAny;
        ++famNever;
      }
      PrintTotality(fam.name, rep);
    }
    std::cout << "FAMILY " << fam.name << " resolving=" << famResolving
              << " stopped=" << famStopped << " exactStops=" << famExact
              << " pure=" << famPure << " roundingStops=" << famRounding
              << " nudgeStops=" << famNudge << " neverReached=" << famNever
              << std::endl;
  }
  std::cout << "TOTALITY shard=" << offset << "/" << stride
            << " resolving=" << resolving << " stopped=" << stopped
            << " exactStopped=" << exactStopped << " pure=" << pureStopped
            << " roundingStopped=" << roundingStopped
            << " nudgeStopped=" << nudgeStopped
            << " solidMovers=" << solidMovers << " neverReachedAny=" << neverAny
            << std::endl;
}

// B3_TWIN_OCTAVES=1 [B3_TWIN_FAMILY=<name>]  the SHAPE rather than the count:
// every octave from `2^16` through `2^60`, then `2^64`, `2^70`, `2^80`,
// `2^90`, `2^99`, over every resolving pose of the family (or a stride-limited
// sample, `B3_TWIN_STRIDE=<n>`). It prints one record per (pose, octave) with
// the COLLAPSE MEASURE beside the outcome, so the boundary can be read off
// rather than derived: at which octave does behaviour change, and does it
// change by REFUSING or by the input ceasing to be valid?
TEST(TwinHunter, TheOctaveLadderToTheDomainEdge) {
  const char* gate = std::getenv("B3_TWIN_OCTAVES");
  if (gate == nullptr || std::string(gate) != "1") {
    GTEST_SKIP() << "the octave ladder is 58 shifts per pose and 13.4 s over "
                    "all 1,167 resolving poses, so it is not on a gate: set "
                    "B3_TWIN_OCTAVES=1 (optionally B3_TWIN_FAMILY=<name>, and "
                    "B3_TWIN_STRIDE=<n> to sample every nth resolving pose - "
                    "the stride is NOT stated in the per-octave output, so a "
                    "sampled run is only for exploring). The pinned octaves "
                    "above run on every gate.";
  }
  const char* only = std::getenv("B3_TWIN_FAMILY");
  const char* strideEnv = std::getenv("B3_TWIN_STRIDE");
  const char* startEnv = std::getenv("B3_TWIN_START");
  const int stride = strideEnv == nullptr ? 1 : std::max(1, atoi(strideEnv));
  const int start = startEnv == nullptr ? 0 : atoi(startEnv);
  const std::vector<int> octaves = b3twin::DenseOctaves();
  const std::vector<TwinTransform> sweep = b3twin::OctaveShifts(octaves);

  for (const Family& fam : AllFamilies()) {
    if (only != nullptr && std::string(only) != fam.name) continue;
    // Per-octave tallies over the family, which is the curve.
    std::vector<int> resolves(octaves.size(), 0), refuses(octaves.size(), 0),
        never(octaves.size(), 0), collapsed(octaves.size(), 0),
        erased(octaves.size(), 0), rejected(octaves.size(), 0),
        outOfDomain(octaves.size(), 0);
    int seen = 0, taken = 0;
    for (const b3pose::Pose& pose : fam.poses) {
      const b3twin::TwinRun probe = b3twin::RunTwin(pose, false);
      if (!probe.resolved) continue;
      if ((seen++ % stride) != 0) continue;
      ++taken;
      if (seen - 1 < start) continue;
      std::cout << "PROGRESS " << (seen - 1) << " " << fam.name << " "
                << pose.name << std::endl;
      const TotalityReport rep = b3twin::HuntTotality(pose, sweep);
      std::cout << "OCTAVES " << fam.name << " " << rep.pose
                << " base=" << rep.baseHealth.distinctPoints << "/"
                << rep.baseHealth.posePoints;
      for (size_t i = 0; i < rep.findings.size() && i < octaves.size(); ++i) {
        const b3twin::TotalityFinding& f = rep.findings[i];
        std::cout << " e" << octaves[i] << ":"
                  << (f.outcome == Totality::kResolves         ? "R"
                      : f.outcome == Totality::kRefuses        ? "X"
                      : f.outcome == Totality::kNeverReachedUs ? "-"
                                                               : "v")
                  << f.health.distinctPoints << "/" << f.health.implTri;
        if (f.outcome == Totality::kNeverReachedUs)
          std::cout << ":" << b3twin::WhyNotReached(f.health);
        if (f.outcome == Totality::kResolves) ++resolves[i];
        if (f.outcome == Totality::kRefuses) ++refuses[i];
        if (f.outcome == Totality::kNeverReachedUs) {
          ++never[i];
          const std::string why = b3twin::WhyNotReached(f.health);
          if (why == "erased") ++erased[i];
          if (why == "rejected") ++rejected[i];
          if (why == "out-of-domain") ++outOfDomain[i];
        }
        if (f.health.distinctPoints < rep.baseHealth.distinctPoints)
          ++collapsed[i];
      }
      std::cout << std::endl;
    }
    for (size_t i = 0; i < octaves.size(); ++i)
      std::cout << "CURVE " << fam.name << " e" << octaves[i]
                << " poses=" << taken << " resolves=" << resolves[i]
                << " refuses=" << refuses[i] << " neverReached=" << never[i]
                << " collapsedPoses=" << collapsed[i] << " erased=" << erased[i]
                << " rejected=" << rejected[i]
                << " outOfDomain=" << outOfDomain[i] << std::endl;
  }
}
