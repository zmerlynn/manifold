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

// THE POSES WHOSE VERDICT USED TO DEPEND ON WHETHER OUR OWN ASSERTIONS ARE
// COMPILED IN, AND THE TWO CONTROLS THAT REFUTED THE OBVIOUS REPAIR.
//
// WRITTEN by `cru-claude-assertsplit` (2026-08-20) as the committed form of its
// falsifier, with the first arm pinning the RAISE. REPAIRED and RE-PINNED by
// `cru-claude-sensebits` the same day: the raise arm is gone, because the poses
// no longer raise, and the class it grades is FIVE poses rather than two.
//
// MEASURED at `9e5e1f6d`, whole-ledger sweep, 2,676 rows, three builds:
//
//                          base           with the repair
//     Release / no assert  2137 AGREES    2137 AGREES, 0-line full-row diff
//     DEBUG + ASSERT       2132 DISAGREES 2137 AGREES, +5 / -0
//     DEBUG / no assert    2137 AGREES    2137 AGREES, 0-line full-row diff
//
// The five rows were the WHOLE of the Release-to-ASSERT gap and all five are
// gains. Each published a solid at EXACTLY the truth volume, genus 0, one
// component, symmetric difference 0, manifold and 2-manifold on the RAW
// pre-cleanup surface - and each raised `PairUp`'s start/end BALANCE assertion,
//
//     'static_cast<size_t>(middle - edgePos.begin()) == nEdges' is false:
//     Non-manifold edge!
//
// under `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT`. NOT the odd-COUNT assertion
// beside it, which `cru-claude-oddrim` closed over the whole ledger.
//
// THE SHAPE, off the parts' own box coordinates rather than off a predicate.
// Two of the poses are a 4-cube with a corner 2-cube removed plus a 2-cube
// placed so that one of its faces is EXACTLY COINCIDENT and SAME-FACING with a
// face of the big part. The two coincident squares are each split by a
// triangulation diagonal, and the two diagonals are EXACTLY COLLINEAR AND
// CO-DIRECTIONAL:
//
//     reflex.mirror.28   y = 0, the line x + z = 4
//       edge 84 (part 0)  (0,0,4)     -> (2,0,2)       edgeVec (2,0,-2)
//       edge 25 (part 1)  (0.5,0,3.5) -> (2.5,0,1.5)   edgeVec (2,0,-2)
//     reflex.notch.46    y = 4, the line z = x
//       edge 75 (part 0)  (0,4,0)     -> (2,4,2)       edgeVec (2,0,2)
//       edge 35 (part 1)  (0.5,4,0.5) -> (2.5,4,2.5)   edgeVec (2,0,2)
//
// ONE crossing lands on BOTH of them - part 1's diagonal's own START vertex,
// which is interior to part 0's diagonal - and `AddNewEdgeVerts` writes its
// sense onto the two source edges through TWO writers, the row's own
// `delivery.EdgeIsStart` and `delivery.Split(i).isStart`. Both come out of one
// branch of `AppendRowDelivery`, the `coplanarCount == 2 && seg.AlongRim()`
// arm, and both used to be the negation of the truth.
//
// THE FALSE VALUE AND THE REPAIR, at the symbol. That branch wrote
// `rowEdgeStart = (mine == 1)` and `split->isStart = (mine == 1) ^ opposite`,
// on the stated ground that the edge's retained piece lies OUTSIDE the
// coincident clip - `mine == 1` puts the point at the clip's high end and the
// piece above it. That names a side of the CLIP, which is a side of the EDGE
// only where the clip ends inside the edge. `InPlaneMeet` seeds `seg.vert` with
// the source edge's own two endpoints and overwrites an entry with `-1` only
// when a halfedge of the pierced triangle clips that end off, so
// `seg.vert[mine] >= 0` says exactly that this clip end IS an endpoint of the
// row's own source edge - and there the named side is off the end of the edge,
// with no material for a retained piece to be on. Both senses are then the
// negation, together, because they share that term:
//
//     ownIsStart      = (mine == 1) != (seg.vert[mine] >= 0)
//     split->isStart  = ownIsStart ^ opposite        // unchanged relationship
//
// WHY RELEASE WAS ALREADY RIGHT, and it is structural rather than lucky. Every
// one of the offending lists has `size == 2`, so `std::partition` leaves
// `middle` at one END of the range, the one live `std::stable_sort` sorts the
// WHOLE list by `edgePos`, and `PairUp` emits low-position -> high-position.
// `edgePos` is `dot(pos, edgeVec)` and INCREASES along the edge, so a correctly
// signed two-point list bounding one retained interval always has its start at
// the lower `edgePos` and emits the same halfedge. **At `size == 2` `PairUp`'s
// output does not depend on the senses at all**, which is why the operator
// published the correct solid and only the assertion noticed.
//
// SO THIS FILE GRADES IN ONE BUILD OF THREE, AND THAT IS A PROPERTY OF THE
// DEFECT RATHER THAN A WEAKNESS TO FIX (8.817's third corner, mirrored).
// `cru-claude-sensebits` measured it: forcing the repair's term to a constant -
// the unconditional inversion - costs **32 rows in DEBUG+ASSERT** and moves
// **0 of 2,676 rows in Release**. The list stays EVEN either way, so
// `kSourceEdgeParity` and the whole of `ParityTally` are blind by construction
// too. The unconditional arms below therefore pin that the repair does not move
// the published solid; the `Raised()` arm is what reds if it is reverted.
//
// THE CONTROLS ARE STILL THE POINT OF THIS FILE. `reflex.mirror.18` and
// `dyadic.46` reach the SAME branch with the same `mine = 0, opposite = 1` and
// the same two written bits as the five poses above, and both resolve at their
// exact truths. So the formula was never uniformly inverted and an
// unconditional flip is refuted. Re-measured over the whole ledger rather than
// under a debugger: with the term forced true both controls raise
// `Non-manifold edge!`.
//
// WHAT SEPARATES THEM, decidable on the input's own structure with no
// coordinate compared: on the five, the offending row's own clip end IS an
// endpoint of its own source edge (`seg.vert[mine] >= 0`, equal to
// `halfedge_.Start(edge)` in all five); on the two controls that end is
// strictly INTERIOR to the edge and the branch was right. Measured over
// thirteen hits of the branch across these seven poses: five true, eight false,
// and the five true are exactly the five that hand `PairUp` an imbalanced list.
// `opposite` takes both values on each side of that split, so it separates
// nothing. Full table in
// `.claude/lane-reports/cru-claude-sensebits-notebook.md`.
//
// TO REPRODUCE THE INTERNAL VALUES, since none of them is observable from test
// code: build `-DCMAKE_BUILD_TYPE=Debug -DMANIFOLD_DEBUG=ON
// -DMANIFOLD_ASSERT=OFF -DMANIFOLD_PAR=OFF` and print in that branch and in
// `AppendPartialEdges` before its `PairUp` call, or break there under gdb on a
// tree built without `MANIFOLD_OPTIMIZED`. Both recipes are in the two lane
// notebooks.

#include <string>
#include <vector>

#include "../src/impl.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using manifold::Manifold;
using Impl = Manifold::Impl;

/// The pose by name, out of the three families these seven live in. Searched by
/// NAME rather than decoded from the family's index arithmetic - three lanes
/// have now got that arithmetic wrong.
const b3pose::Pose* Find(const std::string& name) {
  static const std::vector<b3pose::Pose> reflex = b3pose::ReflexPoses();
  static const std::vector<b3pose::Pose> dyadic = b3pose::DyadicPoses();
  static const std::vector<b3pose::Pose> antidiag = b3pose::AntiDiagonalPoses();
  for (const std::vector<b3pose::Pose>* family : {&reflex, &dyadic, &antidiag})
    for (const b3pose::Pose& p : *family)
      if (p.name == name) return &p;
  return nullptr;
}

/// The name of the assertion a pose raised, or "" when it resolved. Same
/// extraction the other dissect fixtures use: the record carries the whole
/// `Error in file ... 'cond' is false: NAME` string and only the tail is
/// stable across an edit to the operator.
std::string RaisedAssertion(const b3pose::PoseRecord& rec) {
  static const std::string kMark = "is false: ";
  const size_t at = rec.raisedAt.find(kMark);
  if (at == std::string::npos) return rec.raisedAt;
  const size_t start = at + kMark.size();
  const size_t colon = rec.raisedAt.find(':', start);
  return rec.raisedAt.substr(
      start, colon == std::string::npos ? std::string::npos : colon - start);
}

struct Want {
  const char* name;
  double truth;
};

/// Every arm both tests want, so the class and its controls are graded by the
/// SAME statement and a repair cannot be scored by weakening one of them.
void ExpectResolvesAtItsExactTruth(const Want& want) {
  const b3pose::Pose* pose = Find(want.name);
  ASSERT_NE(pose, nullptr) << want.name;
  Impl published;
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose, nullptr, &published);
  // The truth is read from the pose's own parts and calls none of the operator,
  // so it is available in every build.
  EXPECT_EQ(rec.truthVolume, want.truth) << want.name;
  // THE ARM THAT REDS ON A REVERT, and it only carries anything in a build with
  // assertions compiled in - see the note above about why no other readout can.
  EXPECT_FALSE(rec.Raised()) << want.name << " raised [" << rec.raisedAt << "]";
  EXPECT_EQ(RaisedAssertion(rec), "") << want.name;
  EXPECT_TRUE(rec.resolved) << want.name;
  EXPECT_EQ(rec.volume, want.truth) << want.name;
  EXPECT_EQ(rec.symmetricDifference, 0.0) << want.name;
  EXPECT_EQ(rec.genus, rec.truthGenus) << want.name;
  EXPECT_EQ(rec.components, rec.truthComponents) << want.name;
  // ON THE RAW PRE-CLEANUP SURFACE. `published` is filled only where the
  // record's `resolved` survived every demotion, so this reads the answer the
  // operator actually emitted rather than a re-run of it.
  EXPECT_TRUE(published.IsManifold()) << want.name;
  EXPECT_TRUE(published.Is2Manifold()) << want.name;
}

}  // namespace

// THE FIVE SPLIT POSES. Every one of them used to publish a structurally valid
// solid at exactly the truth in a build without assertions and raise `PairUp`'s
// BALANCE assertion in a build with them. They now resolve in all three.
//
// WHAT WOULD MAKE THIS FAIL, stated because an assertion with no such input is
// decorative. Reverting the `seg.vert[mine]` term in `AppendRowDelivery`'s
// `coplanarCount == 2 && seg.AlongRim()` arm reds the `Raised()` arm on all
// five, in DEBUG+ASSERT - measured, that revert is the base this file was
// re-pinned from and it reads `2132 of 2676` there. Release publishing a
// different volume, a second component, a nonzero symmetric difference, or a
// raw surface that is not 2-manifold, reds the rest in every build.
//
// NO `#if` ANYWHERE, DELIBERATELY, and it is the same reason the control test
// has never had one: the claim is that these answer the SAME in all three
// configurations, which they did not before the repair, so a build-conditional
// arm would hide exactly the difference the fixture exists to deny.
TEST(AssertSplit, TheCollinearDiagonalPairPublishesItsExactTruth) {
  for (const Want& want :
       {Want{"reflex.mirror.28", 57.5}, Want{"reflex.notch.46", 56.5},
        // THE THREE THAT JOINED THE CLASS between the
        // dissection and the repair. `cru-claude-bagclose`
        // moved all three in RELEASE ONLY and filed them
        // under 8.8575's "ok overstates" without a cause;
        // the cause is that they land in this same
        // assert-only split, and the same repair closes all
        // three. They are two-cube poses rather than
        // reflex-part ones, so the class is not a property
        // of the reflex families.
        Want{"antidiag.5", 9.875}, Want{"antidiag.55", 11.5},
        Want{"reflex.ell.46", 27.5}}) {
    ExpectResolvesAtItsExactTruth(want);
  }
}

// THE CONTROLS, AND THIS IS THE ARM A REPAIR MUST NOT BREAK. Both reach the
// same `AppendRowDelivery` branch with the same `mine = 0, opposite = 1` and
// the same two written sense bits as the five poses above, and both were
// CORRECT there before the repair and are unmoved by it. So a repair that
// inverts those bits unconditionally is refuted.
//
// PROVED ABLE TO DISAGREE, which is the property that makes a control worth
// having, and re-measured over the whole ledger rather than under a debugger:
// forcing the repair's `seg.vert[mine] >= 0` term to `true` - which IS the
// unconditional inversion - makes both of these raise `Non-manifold edge!` and
// takes DEBUG+ASSERT from 2137 to 2105 of 2676.
TEST(AssertSplit, TheTwoControlsShareTheBranchAndResolveInEveryBuild) {
  for (const Want& want :
       {Want{"reflex.mirror.18", 56.5}, Want{"dyadic.46", 9.875}}) {
    ExpectResolvesAtItsExactTruth(want);
  }
}
