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

// THE SECOND LOCALITY WITNESS - cru-claude-midrun, 2026-09-05.
//
// `RemoveOverlaps3.ADisjointFarAwaySolidDoesNotChangeTheAnswer` already states
// this property and it is GREEN, because its witness `random.pile.28` carries
// no tied run with two STEPPING records - the class where the property still
// fails. These poses do, and each of them stops answering at some placement of
// a tetrahedron that touches nothing. The list was FOUR until 2026-09-06 and it
// is five - see `kWitness`.
//
// THE MECHANISM, and it is the one the walk's own comment names.
// `Manifold::Impl::SortFaces` orders every triangle by `MortonCode(centroid,
// bBox_)` and `Collider::MortonCode` normalises by THE WHOLE MESH'S bounding
// box, so a solid placed anywhere renumbers faces it does not touch. The
// per-source-edge walk in `RemoveOverlaps3D` orders the records at one point
// with a `std::stable_sort` on `EdgeWindingSteps::eventAlongEdge` alone, and
// its retention test - `Include(winding, winding + 1)` against
// `Include(atPoint, atPoint + 1)` - reads the running MID-RUN winding. Permute
// the stepping records of one tied run and the profile changes, so which of
// them bounds the output changes.
//
// MEASURED AT `reflex.mirror.28`: one tied run of three records at `along = 0`,
// entry winding 1 and exit winding 1 both ways, steps `{+1, -1, 0}`. Alone the
// two steppers arrive `+1, -1` and TWO rows are retained; with the tetrahedron
// at `x = 8` they arrive `-1, +1` and NONE is. The run's entry and exit
// windings are order-free; the mid-run value between them is not.
#include <set>
#include <string>
#include <vector>

#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {

b3pose::Pose FindReflexPose(const std::string& name) {
  for (const b3pose::Pose& p : b3pose::ReflexPoses())
    if (p.name == name) return p;
  throw std::logic_error("pose is gone: " + name);
}

// The pose plus one far-away tetrahedron, as a `Pose` so the shipped
// `b3pose::RunPose` grades it - no second harness and no second truth oracle.
b3pose::Pose WithFarSolid(const b3pose::Pose& base, int axis, double distance) {
  b3pose::Pose out;
  out.name = base.name + ".far";
  out.parts = base.parts;
  manifold::vec3 t(0.0);
  t[axis] = distance;
  out.parts.push_back({manifold::Manifold::Tetrahedron().Translate(t), false});
  return out;
}

// THE WITNESSES - poses that resolve alone at exact truth and stop answering
// at some placement of a tetrahedron that touches nothing. `reflex.mirror.12`
// was added 2026-09-06 by `cru-claude-i12split`, which found it while proving
// the controls' reach: it resolves at home and at all four `x` placements and
// raises `kFaceBagsCloseIntoCycles` at all four `y` and all four `z` ones, flat
// in distance exactly as the other four are. So the class is 32 of 36
// placements over FIVE poses, not 24 of 24 over four, and the number quoted in
// several lane reports is that older count. WHICH of the numbering channels
// `cru-claude-sheethandover` named `.12` belongs to is NOT measured.
// THE FAILING SET IS 30 CELLS AS OF 2026-09-06, NOT 32.
// `cru-claude-pairdeliver` landed the hand-over retention
// (`boolean_result.cpp` step (5.16)) and
// `reflex.mirror.28 x@8` and `reflex.mirror.40 x@8` now keep their answer. The
// remaining 30 are `.12` at all `y` and `z`, `.28` and `.40` at `x@16`, `x@64`
// and `x@1024`, and `.76` and `.80` at all `y` and `z`.
//
// *** 30 -> 8 LATER THE SAME DAY (`cru-claude-speaker`). FOUR OF THE FIVE
// *** WITNESSES ARE CLOSED AT EVERY PLACEMENT and the remaining 8 cells are
// *** `reflex.mirror.12` alone, at all four `y` and all four `z`.
// WHAT CLOSED THEM. The `.28`/`.40`/`.76`/`.80` class is ONE configuration in
// three axis pairs: the moving cube's own face diagonal is exactly collinear
// with the two halves of the L's diagonal, meeting at the L's reflex corner,
// and the collinear-overlap speaker election in `AppendRowDelivery` decided
// which of them bounds the output by comparing two HALFEDGE INDICES, which a
// far solid renumbers. It is not a tie: the winner charges its own source edge
// through `CutsItsEdge` while the loser can only be served by the winner's
// `split`, and that route is refused by the at-a-source-vertex rule at the end
// of `SegmentEndpointDelivery` when the point is the loser's own source vertex
// and neither of its endpoints owns an output slot. The election now asks that
// necessity first and the index rank only where neither edge is forced.
// **THE FOUR ARE KEPT IN `kWitness` DELIBERATELY** - they are what reds if the
// necessity conjunct is removed, and
// `TheSecondLocalityWitnessesResolveOnTheirOwn` grades their home answers
// either way.
//
// `reflex.mirror.12` IS THE SAME GEOMETRY AND A DIFFERENT SYMPTOM, which is
// why it did not move. It carries the identical collinear configuration on the
// `x = 0` plane, but its reflex corner is the EXACT MIDPOINT of the moving
// diagonal - the other four are off-centre - the election fires TWICE there
// rather than four times (ONE collinear partner, not two), both parity
// accounts are EMPTY at every failing placement, and it raises
// `kFaceBagsCloseIntoCycles`. It needs its own dissection.
const char* const kWitness[5] = {"reflex.mirror.12", "reflex.mirror.28",
                                 "reflex.mirror.40", "reflex.mirror.76",
                                 "reflex.mirror.80"};

// THE CONTROLS, AND THEY WERE REPLACED 2026-09-06 BECAUSE THE OLD PAIR PASSED
// BY AVOIDANCE. See the paragraph above
// `TheControlPosesKeepTheirAnswerAtEveryPlacement` for the measurement.
const char* const kControl[3] = {"reflex.mirror.6", "reflex.mirror.18",
                                 "reflex.mirror.30"};

std::set<std::string> PlacementsThatChangeTheAnswer(const std::string& name) {
  const b3pose::Pose base = FindReflexPose(name);
  const double baseTruth = b3pose::RunPose(base).truthVolume;
  const char* kAxisName[3] = {"x", "y", "z"};
  std::set<std::string> changed;
  for (int axis = 0; axis < 3; ++axis)
    for (const double distance : {8.0, 16.0, 64.0, 1024.0}) {
      const b3pose::PoseRecord rec =
          b3pose::RunPose(WithFarSolid(base, axis, distance));
      const std::string cell = name + " " + kAxisName[axis] + "@" +
                               std::to_string(static_cast<int>(distance));
      // THE TETRAHEDRON IS INERT BY CONSTRUCTION AND THAT IS CHECKED, not
      // assumed: it adds its own volume to the truth and nothing else.
      EXPECT_NEAR(rec.truthVolume, baseTruth + 8.0 / 3.0, 1e-10) << cell;
      if (!rec.resolved || rec.wrong) changed.insert(cell);
      // NOT MERELY "IT RESOLVES". The pose alone is exactly right, so the far
      // solid must leave it exactly right.
      if (rec.resolved) EXPECT_EQ(rec.symmetricDifference, 0.0) << cell;
    }
  return changed;
}

}  // namespace

// THE CONTROL, and it is the half that must never move: each witness alone is
// exactly right.
TEST(FarSolidLocality, TheSecondLocalityWitnessesResolveOnTheirOwn) {
  for (const char* name : kWitness) {
    const b3pose::PoseRecord rec = b3pose::RunPose(FindReflexPose(name));
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_FALSE(rec.wrong) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
  }
}

// THE ANTI-VACUITY CONTROL. Poses of the same generator, at the same twelve
// placements, that DO hold the property - so a far solid is not destructive in
// general and the failure below is about the witness shapes.
//
// *** THE OLD PAIR `reflex.mirror.24` / `.32` PASSED BY AVOIDANCE AND WAS
// REPLACED, 2026-09-06, `cru-claude-i12split`. *** `cru-claude-sheethandover`
// reported that the two carried zero runs of the class; measured directly AT
// THE DECIDING CONJUNCT it is worse than that. The conjunct is
// `!EdgeFaceInFacePlane(in, across, face)`, the FIRST arm of
// `ClipEndLeavesTheSheet` in `boolean_result.cpp`, and a counter beside that
// call - not at the enclosing function, which has five call sites - reads
// **ZERO EVALUATIONS** on `.24` and `.32` at every one of their thirteen runs.
// `ClipEndLeavesTheSheet` never gets past its own first guard on those poses,
// so there is nothing there for a repair to change.
//
// THE PROOF IS A BREAK ARM, NOT A COUNTER, because a visit that changes nothing
// is not a guard. Forcing that arm to answer "the sheet continues" wherever it
// answers "leaves" today - the widest over-broad repair of it - takes every
// witness from its current score to **0 of 13 runs** and leaves `.24` and `.32`
// at **13 of 13, unmoved**. Scoping the same forcing to clip ends that are a
// CORNER of `face`, which is the repair actually under discussion and the
// hazard this function's own comment names, gives the same two answers. **The
// detector read green while the repair it exists to catch walked through it.**
//
// THE REPLACEMENTS AND THEIR MEASURED REACH, per run and constant across all
// thirteen runs of each - `eval` is evaluations of the conjunct, `leaves` the
// answers a repair would move, `corner` those of them at a corner of `face`:
//
//     reflex.mirror.6   d = (0, 0.5, 0.5)   eval 48  leaves 27  corner 1
//     reflex.mirror.18  d = (0, 1.5, 1.5)   eval 32  leaves 23  corner 1
//     reflex.mirror.30  d = (0.5, 0.5, 0)   eval 55  leaves 29  corner 1
//
// All three are `res=1 wrong=0 sym=0` at home and at all twelve placements
// today, and all three go to **0 of 13** under BOTH break arms. One
// corner-scoped flip per run is enough to destroy every one of their answers,
// so they are sensitive at exactly the hazard.
//
// WHAT THEY STILL CANNOT SEE, and it is a bound on the claim rather than a
// defect. They are controls for the FIRST arm of `ClipEndLeavesTheSheet`. They
// say nothing about its third arm (`!InPlaneMeet(in, edge, across / 3).ok`),
// nothing about `WindingStepAlongSourceEdge`'s tie order, and nothing about the
// two other numbering channels `cru-claude-sheethandover` named. A repair
// confined to any of those can still pass this test.
//
// *** THE THREE CONTROLS ARE SILENT ON A REPAIR THAT IS NOT OVER-BROAD, AND
// THAT IS A BOUND ON THEM RATHER THAN A DEFECT (2026-09-06,
// `cru-claude-pairdeliver`). *** They were built against the CRUDE break arm,
// which forces "the sheet continues" at EVERY corner-ended clip end. The
// landed repair of that arm asks whether the sheet really does continue -
// `SheetCoversPastClipEnd`, from the corner's own star - and on `.6`, `.18`
// and `.30` the answer is NO at every corner-ended clip end they have (1 each,
// `covers = 0`), where `reflex.mirror.28` has six of them and four say YES.
// So the three stay 13 of 13 under it BY THE SEPARATING PROPERTY, not by
// avoidance, and they still red under both crude arms. What no control here
// catches is a repair over-reaching INSIDE the covered population; the arms
// that grade that are in `cru-claude-pairdeliver`'s notebook and they are
// break arms on the sense and on the retention, not fixtures.
//
// AND ONLY ONE OF THE THREE GUARDS THE PARITY ACCOUNTS, measured in a
// DEBUG/no-assert build where both `ParityTally` loops complete. Under the
// corner-scoped break, `reflex.mirror.30`'s odd face-pair segments go from none
// to `(5,31)` and `(5,33)`, while `.6` and `.18` stop resolving with BOTH odd
// sets still EMPTY - so their failure is later than parity, at slots or bags.
// All three catch the repair; only `.30` catches it at the account the
// witnesses fail on. (The witnesses' own signature is the same one: under that
// break their odd SOURCE-EDGE set stays empty and only the FACE-PAIR account
// goes odd - 4, 4, 2, 4 and 2 pairs on `.12`, `.28`, `.40`, `.76`, `.80`.)
// *** THAT PARENTHESIS IS ABOUT THE CRUDE ARM AND DOES NOT TRANSFER
// (2026-09-06). *** Under the DERIVED test, `reflex.mirror.28` at home reads
// BOTH odd sets EMPTY and fails four assertions later at `kFacePolygonSlots`,
// because the chord ends the un-retained rows drop are picked up by their
// RECIPROCAL rows - the delivery dedup is already their producer. What has no
// producer there is the SUBDIVISION of the source edge: two half-slots on each
// of the two faces of the moving cube's own bottom diagonal, taking one of
// them from 6 to 4. A number measured under an over-broad arm is a number
// about the over-broad arm.
TEST(FarSolidLocality, TheControlPosesKeepTheirAnswerAtEveryPlacement) {
  for (const char* name : kControl)
    EXPECT_EQ(PlacementsThatChangeTheAnswer(name), std::set<std::string>());
}

// THE PROPERTY, AND IT IS RED TODAY. Asserted EMPTY rather than counted, so a
// placement names itself in the failure message.
TEST(FarSolidLocality, ADisjointFarAwaySolidDoesNotChangeTheseAnswers) {
  std::set<std::string> changed;
  for (const char* name : kWitness)
    for (const std::string& cell : PlacementsThatChangeTheAnswer(name))
      changed.insert(cell);
  EXPECT_EQ(changed, std::set<std::string>())
      << "A solid that touches nothing changed these answers. The walk in "
         "`RemoveOverlaps3D` reads a MID-RUN winding, and the order of the "
         "records inside a tied run is `Manifold::Impl::SortFaces`' Morton "
         "order over the WHOLE MESH'S bounding box.";
}
