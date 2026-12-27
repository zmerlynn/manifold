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

// THE TANGENCY - A TRIANGULATION DIAGONAL THAT TOUCHES THE DEAD REGION AT ONE
// POINT INSTEAD OF CROSSING IT (`cru-butt-diag`, 2026-08-14).
//
// THE SHAPE, as an equation rather than a picture. `cop.butt.diag` is a plate
// `[0,4] x [0,4] x [0,2]` and a block `[2,6] x [2,6] x [2,4]`, butted
// anti-parallel on `z = 2`, truth 64. The two contact faces overlap in the
// square `[2,4]^2`, which is DEAD - material is continuous through it - and
// the plate's top face is split by the triangulation diagonal `x + y = 4`.
//
//     x + y == 4  AND  x >= 2  AND  y >= 2   =>   x == 2 AND y == 2
//
// So the diagonal meets the dead square at the SINGLE POINT `(2,2)` and is
// retained on both sides of it. The far triangle's retained region is then two
// triangles meeting at that one point - a PINCHED tile - and the diagonal is
// divided there into two pieces needing FOUR ends: its two source vertices and
// the point TWICE.
//
// THE RESOLVING CONTROL IS THE SAME DIAGONAL. `cop.butt.nest` is the same plate
// with the block `[1,3] x [1,3] x [2,4]`, so the dead square is `[1,3]^2` and
// `x + y = 4` CROSSES it, in at `(1,3)` and out at `(3,1)`. Two transitions,
// two ends, even. One edge, two poses, and the only variable is whether the
// contact rectangle's corner lies ON the diagonal.
//
// WHAT WAS WRONG. The graze-split dedup in `SegmentEndpointDelivery` grouped
// split candidates by (grazed halfedge, position) and kept the lowest row
// index, on the stated ground that "the point is one point". At the tangency
// two rows propose a split of the diagonal at `(2,2)` with OPPOSITE senses -
// one ends the arriving piece, one starts the leaving one - and the dedup
// deleted a real end. The sense is now part of the group key. It is a
// WIDENING of a key that already carried the sense, not a new mechanism.
//
// WHAT IS STILL OPEN, AND THIS FILE PINS IT AS FAILING SO THE NEXT LANE MUST
// UPDATE IT. `cop.butt.diag.z` does NOT resolve with that repair, because its
// OTHER diagonal - the block's `x + y = 8` through the plate's own corner
// `(4,4,2)` - is tangent in the same way and has only ONE split candidate at
// all: the row that would carry the second end pierces the face ACROSS the
// grazed edge, and the split gate reads a chord in the PIERCED face only.
// Full dissection, with the candidate dumps: `.claude/lane-reports/
// cru-butt-diag-notebook.md`.
//
// AND THE CRASH BEHIND THE RECEIPT, WHICH NOW HAS ITS OWN NAME
// (`cru-receipt-truth`, 2026-08-14). `cop.butt.diag.x` and `.y` pass both
// parity arms and used to stop at `kCoincidentContactRemoved`. With that
// receipt temporarily neutered, `cop.butt.diag.x` throws `Vec out of range`
// from `Face2Tri` (`src/face_op.cpp`) off `AssembleRetainedSurface` in an
// assert build, and in RELEASE `Face2Tri` COMPLETES and the tail spins - the
// same site `cru-overhang-tile` reached on `pair.opposite` and on `dyadic.86`.
//
// WHAT IS ACTUALLY IN THE BAG THERE, measured immediately before `Face2Tri`:
// the bag fills exactly, no vertex index is out of range, the degree balance
// `FaceBagsCloseIntoCycles` passes - and TWO of the twenty-four faces carry a
// halfedge from a vertex to ITSELF. On `cop.butt.diag.x` face 12's bag is
// `5 -> 5`, `7 -> 14`, `14 -> 5`, `5 -> 7`, and face 12 is exactly the face in
// `cru-butt-diag` Entry 7's backtrace. That is this file's tangency in its
// physical form: the diagonal touches the dead square at ONE point, so the
// "piece" between the two cuts there has NO LENGTH. `cop.butt.cross`, the same
// mutual overhang WITHOUT the tangency, reads zero of them.
//
// So the receipt is TWO guards on one defect wearing one name. It was standing
// in the way of the clean mutual overhang and reporting a doubled sheet that
// was not there - the four `cop.butt.cross` variants, which resolve at their
// exact truth of 48 since the scope landed - while ALSO being the only thing
// between the tangency and that assembly. The scope keeps the tangency half
// (the contact face's own edge is CUT there) and drops the false half.
//
// *** THE ZERO-LENGTH PIECE IS CLOSED AT ITS PRODUCER (2026-08-14,
// *** `cru-dyadic-sixth`), AND THE PARAGRAPH THAT STOOD HERE HAD TWO FALSE
// *** SENTENCES IN IT, both worth naming rather than quietly overwriting.
//
//   * "Nothing in the operator names it - `FaceBagsCloseIntoCycles` is
//     structurally unable to, since `v -> v` contributes `v` to both of its
//     multisets". That predicate grew an explicit `startVert == endVert`
//     return the same day this was written, so it names it exactly. Measured:
//     with the receipt's grazed term dropped and nothing else, `dyadic.86`
//     raises `a face's halfedge bag is an open chain` and falls back to the
//     pass-through.
//   * "the Release whole-ledger sweep SEGFAULTS at row 837". It does not any
//     more, for the same reason.
//
// WHAT THE PIECE ACTUALLY WAS: the `rowVert` redirect in
// `AssembleRetainedSurface` gives a fused chord's own end the SOURCE VERTEX'S
// output slot, `vP2R[rowVert]`. `vP2R` is an EXCLUSIVE SCAN of `|i03|`, so at
// a BURIED vertex it is not "no slot" - it is the NEXT INCLUDED VERTEX'S slot,
// a real index at a different position. On `dyadic.86` the upper cube's buried
// bottom corner `v3` redirected to `v4`'s slot two units above it, and the two
// wall triangles at that corner came out `3->6, 3->3, 6->3` and
// `3->3, 10->21, 21->3, 3->10`. One condition - the vertex must HAVE a slot -
// closes it, the receipt's grazed term came out with it, and the whole-ledger
// sweep gains NINE shapes and loses none.
//
// STILL OPEN: `cop.butt.diag.z` and `.zm`, on `kSourceEdgeParity`, for the
// single-split-candidate reason four paragraphs above.

#include <algorithm>
#include <array>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;

const b3pose::Pose* Find(const std::string& name) {
  static const std::vector<b3pose::Pose> poses =
      b3pose::CoplanarAdversaryPoses();
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// The halfedge whose two source vertices are exactly `a` and `b`, or -1.
/// Exact binary64 on integer source coordinates - a POSITION key, so it names
/// the same halfedge whatever the numbering is.
int FindHalfedge(const Impl& in, const vec3& a, const vec3& b) {
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    if (in.vertPos_[in.halfedge_.Start(h)] == a &&
        in.vertPos_[in.halfedge_.End(h)] == b)
      return static_cast<int>(h);
  return -1;
}

/// Does `in` have a source vertex exactly here?
bool HasVertex(const Impl& in, const vec3& p) {
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == p) return true;
  return false;
}

/// The name of the assertion a pose raised, or "" when it resolved. The record
/// carries the whole `Error in file ... 'cond' is false: NAME: prose` string
/// and only the NAME is stable across an edit to the operator.
std::string RaisedAssertion(const b3pose::PoseRecord& rec) {
  static const std::string kMark = "is false: ";
  const size_t at = rec.raisedAt.find(kMark);
  if (at == std::string::npos) return rec.raisedAt;
  const size_t start = at + kMark.size();
  const size_t colon = rec.raisedAt.find(':', start);
  return rec.raisedAt.substr(
      start, colon == std::string::npos ? std::string::npos : colon - start);
}

}  // namespace

// THE POSE IS WHAT THE FILE SAYS IT IS. Three lanes have now decoded a pose
// from the family's index arithmetic and got it wrong, so both boxes and the
// truth are read off the parts.
TEST(Tangency, TheButtDiagIsAPlateAndABlockOverlappingInAQuarterOfEachFace) {
  const b3pose::Pose* pose = Find("cop.butt.diag.z");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 2u);
  const manifold::Box plate = pose->parts[0].shape.BoundingBox();
  const manifold::Box block = pose->parts[1].shape.BoundingBox();
  EXPECT_EQ(plate.min, vec3(0, 0, 0));
  EXPECT_EQ(plate.max, vec3(4, 4, 2));
  EXPECT_EQ(block.min, vec3(2, 2, 2));
  EXPECT_EQ(block.max, vec3(6, 6, 4));
  // Disjoint interiors meeting on one plane, so the truth is the sum.
  EXPECT_EQ(b3pose::TruthSolid(*pose).Volume(), 64.0);

  const b3pose::Pose* nest = Find("cop.butt.nest.z");
  ASSERT_NE(nest, nullptr);
  ASSERT_EQ(nest->parts.size(), 2u);
  EXPECT_EQ(nest->parts[0].shape.BoundingBox().min, vec3(0, 0, 0));
  EXPECT_EQ(nest->parts[0].shape.BoundingBox().max, vec3(4, 4, 2));
  EXPECT_EQ(nest->parts[1].shape.BoundingBox().min, vec3(1, 1, 2));
  EXPECT_EQ(nest->parts[1].shape.BoundingBox().max, vec3(3, 3, 4));
  EXPECT_EQ(b3pose::TruthSolid(*nest).Volume(), 40.0);
}

// THE DIAGONAL IS THE ONE THE MESH ACTUALLY HAS, AND THE CORNER IS ON IT. The
// plate's top square could have been split either way and the finding depends
// on which, so this reads the halfedge out of the built mesh rather than
// assuming. `cop.butt.diag` and `cop.butt.nest` SHARE this edge - same plate,
// same triangulation - which is what makes them one controlled comparison.
TEST(Tangency, OneDiagonalTouchesTheDeadSquareAndTheControlCrossesIt) {
  const b3pose::Pose* diag = Find("cop.butt.diag.z");
  const b3pose::Pose* nest = Find("cop.butt.nest.z");
  ASSERT_NE(diag, nullptr);
  ASSERT_NE(nest, nullptr);
  const Impl diagIn = b3pose::PoseInput(*diag);
  const Impl nestIn = b3pose::PoseInput(*nest);

  // The plate's top-face diagonal, `x + y = 4` at `z = 2`, in BOTH meshes.
  const vec3 a(0, 4, 2);
  const vec3 b(4, 0, 2);
  EXPECT_GE(FindHalfedge(diagIn, a, b), 0);
  EXPECT_GE(FindHalfedge(nestIn, a, b), 0);

  // The dead region is the two footprints' overlap. Intersecting the square
  // `[lo,hi]^2` with the line `x + y == 4` gives `x` in
  // `[max(lo, 4-hi), min(hi, 4-lo)]`, and the DISCRIMINATOR IS THAT INTERVAL'S
  // LENGTH: zero is a tangency, positive is a crossing. Integers, so this is
  // exact and no tolerance appears anywhere in the file.
  const auto deadRunOnTheDiagonal = [](double lo, double hi) {
    return std::min(hi, 4.0 - lo) - std::max(lo, 4.0 - hi);
  };
  // `diag`: the overlap is `[2,4]^2`. The run is `[2,2]`, LENGTH ZERO - the
  // diagonal touches the dead square at the single corner `(2,2)`.
  EXPECT_EQ(deadRunOnTheDiagonal(2, 4), 0.0);
  // `nest`: the overlap is `[1,3]^2`. The run is `[1,3]`, POSITIVE length -
  // the diagonal goes in at `(1,3)` and out at `(3,1)`, two transitions.
  EXPECT_GT(deadRunOnTheDiagonal(1, 3), 0.0);

  // AND THE TANGENT POINT IS A SOURCE VERTEX OF THE PARTNER, which is what
  // makes it an output vertex the diagonal has to be divided at rather than a
  // place nothing happens.
  EXPECT_TRUE(HasVertex(diagIn, vec3(2, 2, 2)));
  // The mirror of the same configuration on the OTHER contact face: the
  // plate's own corner `(4,4,2)` lies on the block's bottom diagonal
  // `x + y = 8`, so this pose carries the tangency TWICE.
  EXPECT_GE(FindHalfedge(diagIn, vec3(2, 6, 2), vec3(6, 2, 2)), 0);
  EXPECT_TRUE(HasVertex(diagIn, vec3(4, 4, 2)));
  // The control's block corners `(1,3,2)` and `(3,1,2)` are on the plate's
  // diagonal too - so "a partner vertex on the diagonal" is NOT the
  // discriminator and I do not claim it is. What separates the two poses is the
  // interval above: at `nest` those two vertices are the ENDS of a positive-
  // length dead run, at `diag` the single vertex is the whole of it.
  EXPECT_TRUE(HasVertex(nestIn, vec3(1, 3, 2)));
  EXPECT_TRUE(HasVertex(nestIn, vec3(3, 1, 2)));
}

// THE CONTROL RESOLVES AT ITS EXACT TRUTH. If this ever reds, the comparison
// above is no longer controlled and every conclusion drawn from it is void.
TEST(Tangency, TheContainedButtJointResolvesOnEveryAxis) {
  for (const char* name : {"cop.butt.nest.z", "cop.butt.nest.x",
                           "cop.butt.nest.y", "cop.butt.nest.zm"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, 40.0) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
  }
}

// TWO OF THE FOUR ARE CLOSED AND TWO ARE NOT, AND THE POINT OF THE PIN IS
// STILL THAT THE FOUR DO NOT AGREE - one solid, four meshes.
//
// *** RE-POINTED 2026-08-14 (`cru-dyadic-sixth`), ON THE INSTRUCTION THE OLD
// *** TEXT LEFT: "a lane that closes this class updates this test". What
// closed: the `.x`/`.y` row used to stop at `kCoincidentContactRemoved`, and
// behind that arm was the ZERO-LENGTH RETAINED PIECE this file's header
// describes. That piece was the `rowVert` redirect in
// `AssembleRetainedSurface` reading `vP2R` at a BURIED source vertex, where an
// exclusive scan of `|i03|` hands back the NEXT INCLUDED VERTEX'S SLOT; with
// one condition on that redirect the bag closes, the receipt's grazed scope
// came out with it, and both variants publish `vol = 64 = truth`, genus 0, ONE
// component, symmetric difference 0.
//
// *** RE-POINTED AGAIN 2026-08-24 (`cru-claude-grazeface`), ON THE INSTRUCTION
// *** THE TEXT ABOVE LEFT: "a lane that closes THAT updates this test again."
// The other half is closed. `.z` and `.zm` stopped on `kSourceEdgeParity`
// because the grazed edge's pinched tile needs two split candidates and got
// one: at `(4,4,2)` the two rows that graze the upper block's bottom-face
// diagonal were recorded against its two DIFFERENT faces, and
// `AppendRowDelivery` files its split only from a pair built on the face the
// crossing list NAMED. Row `(edge 41, face 20)`'s single real arc is the pair
// `(13,16)`, on the OTHER face, so it filed nothing and the physical edge read
// `points = 1` where its two retained pieces need 2. The split now follows the
// ARC rather than the record.
//
// SO THE NAME IS NOW THE STATEMENT: the tangency is closed on ALL FOUR, at the
// same six values each, and this is a PROPERTY - one solid, four meshes, four
// exact answers - rather than a list of which axes happen to work. A lane that
// breaks any of them reds here.
TEST(Tangency, TheTangencyIsClosedOnEveryAxisAndUnderTheMirror) {
  for (const char* name : {"cop.butt.diag.x", "cop.butt.diag.y",
                           "cop.butt.diag.z", "cop.butt.diag.zm"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_TRUE(rec.raisedAt.empty()) << name << " " << rec.raisedAt;
    EXPECT_FALSE(rec.wrong) << name;
    EXPECT_EQ(rec.volume, 64.0) << name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
    EXPECT_EQ(rec.genus, 0) << name;
    EXPECT_EQ(rec.components, 1) << name;
  }
  // AND THE NUDGED CONTROL RESOLVES, so the four above are graded against a
  // member of their own family whose contact is not exact - which is what says
  // the four answers are about the exactness of the contact and not about the
  // arrangement of the two boxes.
  const b3pose::Pose* nudged = Find("cop.butt.diag.n");
  ASSERT_NE(nudged, nullptr);
  const b3pose::PoseRecord rec = b3pose::RunPose(*nudged);
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_EQ(rec.volume, 64.0);
}

// THE POSES THE REPAIR ACTUALLY MOVES. Each fails `kSourceEdgeParity` without
// the sense in the dedup's group key and a LATER assertion with it - MEASURED
// RED before the repair. They are pinned by the assertion NAME rather than by
// resolution because they still fail: this lane's ledger gain is ZERO and the
// test says so instead of implying otherwise. Note NONE of them is the pose
// this lane dissected; `cop.butt.diag` carries a second tangent diagonal the
// repair does not reach, pinned as failing above.
TEST(Tangency, TheSenseInTheSplitKeyMovesSixPosesPastTheEdgeCount) {
  static const std::vector<b3pose::Pose> reflex = b3pose::ReflexPoses();
  const struct {
    const char* name;
    const char* at;
  } kExpected[] = {
      // *** `reflex.ell.44` IS GONE FROM THIS LIST AND THE GATE MOVED ON A RED
      // (`cru-terra-withdrawcharge`, 2026-09-01). *** It RESOLVES now, at
      // `vol=32 truth=32 sym=0`, genus 0, one component, and raises nothing at
      // all. It had been re-pinned twice inside a single day - first
      // `kFacePolygonSlots` -> `kFaceBagFillsExactly` by
      // `cru-terra-coveredface`
      // when dropping the wholly contact-covered short face was found to be the
      // repair, and then past `kFaceBagFillsExactly` by the withdrawal below -
      // so both of those relocations were steps on one chain, not two defects.
      //
      // The repair is the second half of dropping that face. `cru-sol-concave`
      // had already measured that the short face's correct output is ZERO faces
      // under the settled anti-facing fusion rule: its three source corners
      // read
      // `i03 == 0` and its projected triangle satisfies `x >= 0.5`, `y >= 1.5`,
      // `x + y <= 4`, so leaving the contact footprint would need both `x > 2`
      // and `y > 2`. Dropping the face erased its split list but left the
      // list's source-edge half-slot charge standing, so a face that publishes
      // nothing still owed slots. `FusedFaceWithdrawsPartialEdge` now withdraws
      // that charge exactly where the list is erased, at the one predicate both
      // the `edgesP` writer and the split-list charge consult.
      //
      // A SECOND ROW MOVED WITH IT AND WAS NOT PREDICTED:
      // `retess.reflex.notch.42.s1` went `fail` -> `ok valid=1 genus=0 comp=1
      // vol=56.75 sym=0`. The pose ledger is the measurement - 2269 -> 2271 ok
      // of 2688 - and both gains publish their exact analytic truth.
      // *** `reflex.ell.64` IS GONE FROM THIS LIST AND THE GATE MOVED ON A
      // *** RED (`cru-claude-speaker`, 2026-09-06). *** It RESOLVES now, at
      // `vol = 32 = truth`, symmetric difference 0, genus 0, one component,
      // raising nothing at all. The repair is the collinear-overlap speaker
      // election's necessity conjunct: where the losing edge's own source
      // vertex is the shared point and neither of its endpoints owns an
      // output slot, the split route cannot deliver that point and the edge
      // must speak for itself. Three rows are left and each still reads its
      // own assertion, which is what keeps this list non-vacuous.
      // RE-PINNED 2026-08-15 (`cru-bothends-land`), `kFacePolygonSlots` ->
      // `kSourceEdgeParity`, AND THIS ONE IS NOT A WIN. It is the only row of
      // the twenty-seven that lane moved whose direction is backwards, and it
      // is the cost of the both-ends delivery stated where it happens rather
      // than only in a notebook: the pose GAINS ONE ODD SOURCE EDGE (`43`,
      // measured as SETS in a `MANIFOLD_DEBUG=ON MANIFOLD_ASSERT=OFF` build
      // where both parity loops complete), where before it had none and no odd
      // face pair either. Its published solid does not move - `vol=32
      // truth=32 sym=0`, genus -1, two components, before and after - so what
      // changed is which claim it trips, not the answer.
      //
      // IT IS ONE OF EIGHT SUCH RELOCATIONS (`dyadic.60 .75 .105 .183 .228
      // .273 .318` and this one), against +27 verdicts, 0 lost and a NET -88
      // odd face-pair segments over the 1,770-pose ledger. Three of the eight
      // trade an odd pair for an odd edge; the other five, this one included,
      // acquire bookkeeping they did not have. That is the trade, and it is
      // the next dissection - not a reason to hold the +27.
      {"reflex.ell.84", "kSourceEdgeParity"},
      // RE-PINNED 2026-08-21 after `cru-claude-sensebits`,
      // `kFacePairSegmentParity` -> `kFaceBagsCloseIntoCycles`. These three
      // rows were red before and after that repair. Its `AppendRowDelivery`
      // sense correction removed their `PairUp` imbalance and exposed the
      // next structural failure without moving their verdict or reported
      // result fields.
      //
      // THIS REMAINS THE SAME CONTROL. It asks whether `isStart` remains in
      // `SegmentEndpointDelivery`'s graze-split dedup key. That repair measured
      // all six rows moving forward from `kSourceEdgeParity`, and
      // `kFaceBagsCloseIntoCycles` is still later than both parity checks. The
      // pin records the first later assertion. It does not attribute the open
      // bag to the split-key repair.
      // *** `reflex.mirror.40` AND `reflex.mirror.80` ARE GONE FROM THIS LIST
      // AND THE GATE MOVED ON A RED (`cru-claude-clipend`, 2026-08-24). ***
      // Both RESOLVE now, at `vol=57.499999999999993 truth=57.5 sym=0`, genus
      // 0, one component. They were exactly the `kFaceBagsCloseIntoCycles`
      // rows this pin recorded, and the repair is the one an in-plane row's
      // carried end decides: it now names the end of its clip that is not a
      // source vertex of the mesh, so a flat coincident wall's diagonal cuts
      // where the arrangement has a point rather than where the source already
      // had one. `reflex.mirror.60` is unmoved and stays, which is what keeps
      // this list non-vacuous.
      // *** AND NOW `reflex.mirror.60` IS GONE TOO, TO THE NEXT DEGENERACY OF
      // *** THE SAME RULE (`cru-claude-midpoint`, 2026-09-06). *** It RESOLVES,
      // at `vol = 57.999999999999993 = truth`, symmetric difference 0, genus 0,
      // one component, raising nothing. `cru-claude-clipend` made an in-plane
      // row carry the end of its clip that is NOT a source vertex; where BOTH
      // ends are source vertices that arm abstains and the fall-through is
      // `seg.pos[0]`, the low end in the STORED halfedge's direction. Of two
      // source-vertex ends exactly one can be an endpoint of the row's own
      // source edge, and the row now carries the other - so both halfedges of
      // one physical edge carry the same point. Scoped to a clip that is not
      // along a rim, because there the collinear speaker election owns that
      // point.
      // **THE LIST IS DOWN TO ONE ROW AND THAT IS SAID RATHER THAN LEFT TO BE
      // NOTICED.** `reflex.ell.84` still reads `kSourceEdgeParity` and is what
      // keeps this non-vacuous; a second row leaving would make this test a
      // single pin and it should then be re-pointed rather than shrunk again.
      // `reflex.mirror.60`'s win is graded by `test/b3_pose_ledger.txt` (`fail`
      // -> `ok valid=1`) and by
      // `PreCleanupAudit.TheLedgerIsTheCommittedAnswer`,
      // both of which red without the change, so the coverage moved rather than
      // vanished.
  };
  for (const auto& want : kExpected) {
    const b3pose::Pose* pose = nullptr;
    for (const b3pose::Pose& p : reflex)
      if (p.name == want.name) pose = &p;
    ASSERT_NE(pose, nullptr) << want.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
    EXPECT_EQ(RaisedAssertion(rec), want.at)
        << want.name
        << " - was kSourceEdgeParity before the sense joined the "
           "graze-split dedup's group key, and reflex.ell.84 went back to it "
           "with the both-ends delivery on 2026-08-15";
#else
    EXPECT_FALSE(rec.resolved) << want.name;
#endif
  }
}

// ---------------------------------------------------------------------------
// THE RECEIPT WAS WRONG ABOUT THE CLEAN MUTUAL OVERHANG AND RIGHT ABOUT THE
// TANGENT ONE, AND THE SCOPE THAT SEPARATES THEM (`cru-receipt-truth2`,
// 2026-08-14).
//
// `cop.butt.cross` is `cop.butt.diag`'s twin with the tangency taken out: a
// plate `[0,6] x [2,4] x [0,2]` and a block `[2,4] x [0,6] x [2,4]`, butted
// anti-parallel on `z = 2`, contact square `[2,4]^2`, truth 48. Neither contact
// face is covered whole - each keeps a live remainder - so nothing fuses, both
// faces are still emitted, and `kCoincidentContactRemoved` read that as a
// doubled sheet. It is not one: the chord machinery excises the shared tile
// from both faces and the answer is exact.
//
// TWO EARLIER LANES RECORDED THE OPPOSITE and this test is the correction.
// `cru-butt-cross` Entry 9 measured "receipt neutered -> kOutputDoubledSheet"
// at base `ed6a064c`, BEFORE `ChordHandsOverAcrossTheRim` landed; that arm is
// what retains the chords bounding a mutual overhang, and without it neutering
// the receipt really did publish both walls. The measurement was true when
// taken and the mechanism that made it false landed afterwards.
// ---------------------------------------------------------------------------

// THE FOUR SOLIDS THE RECEIPT WAS WITHHOLDING. Measured RED against the library
// before the scope: all four read `resolved == false` at
// `kCoincidentContactRemoved` while the surface they were withholding is exact.
TEST(Tangency, TheCleanMutualOverhangResolvesOnEveryAxis) {
  for (const char* name : {"cop.butt.cross.z", "cop.butt.cross.x",
                           "cop.butt.cross.y", "cop.butt.cross.zm"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, 48.0) << name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
    EXPECT_EQ(rec.genus, 0) << name;
    EXPECT_EQ(rec.components, 1) << name;
  }
}

// THE SCOPE HAS ONE TERM NOW, AND THIS IS WHAT THE SECOND ONE COST.
//
// The scope keeps a contact the fuse could not CERTIFY removed: a face covered
// on all three halfedges, where the fuse owed a whole-face drop and did not
// make it. No contact pair of `cop.butt.cross` survives that with both faces
// emitted, so it resolves.
//
// *** THE SECOND TERM - one of the two faces carries a retained crossing ON
// *** ITS OWN EDGE - IS DELETED (2026-08-14, `cru-dyadic-sixth`). It was the
// only thing reporting the TANGENCY, `cop.butt.diag`, which is the same mutual
// overhang with the contact corner on a triangulation diagonal so that the
// diagonal is CUT. It was load bearing until the defect it was standing in
// front of was fixed, and the record of that is worth keeping:
//
//   * dropped ALONE, at `d19d9413`, it gained `dyadic.268`, `dyadic.356` and
//     `reflex.ell.97` and let `cop.butt.diag.y`'s quarter turn and `.zm`'s
//     120-degree turn publish `vol = 66.667` against a truth of 64, which no
//     ledger row can see and `ACoplanarAnswerIsNotInvariantUnderRotation` does;
//   * and the Release whole-ledger sweep died at row 837 (`dyadic.86`) on the
//     zero-length retained piece described in this file's header.
//
// BOTH ARE GONE BECAUSE THE PRODUCER IS FIXED, not because the bar moved: the
// zero-length piece was a buried source vertex's `vP2R` slot read as if it
// existed, and with that one condition the rotated poses publish their EXACT
// 64 (see `TheTangencyPublishesItsExactTruthUnderTheFrameAndTheNumbering`) and
// the sweep completes with NINE more shapes resolved and none lost.
TEST(Tangency, TheTangentOverhangAndTheCleanOneBothResolveOnTheRotatedAxes) {
  for (const char* name : {"cop.butt.diag.x", "cop.butt.diag.y"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
  }
  // The clean twin is in the same test on purpose: a reader must not be able to
  // take "a mutual overhang" for the thing that used to be reported, which was
  // the `z`/`zm` half of the tangency and NOT the overhang.
  const b3pose::Pose* clean = Find("cop.butt.cross.z");
  ASSERT_NE(clean, nullptr);
  EXPECT_TRUE(b3pose::RunPose(*clean).resolved);
  // *** RE-POINTED 2026-08-24 (`cru-claude-grazeface`), AND THIS IS THE WIN THE
  // *** PIN EXISTED TO ANNOUNCE. What `cop.butt.diag.z`'s solid became: volume
  // 64 = its truth, symmetric difference 0, genus 0, ONE component, no
  // assertion raised. The cause is in `AppendRowDelivery`'s split gate - a
  // graze split now follows the row's ARC into whichever face of the grazed
  // edge it enters, instead of asking only the face the crossing list recorded.
  const b3pose::Pose* open = Find("cop.butt.diag.z");
  ASSERT_NE(open, nullptr);
  const b3pose::PoseRecord openRec = b3pose::RunPose(*open);
  EXPECT_TRUE(openRec.resolved) << openRec.raisedAt;
  EXPECT_FALSE(openRec.wrong);
  EXPECT_EQ(openRec.volume, 64.0);
  EXPECT_EQ(openRec.volume, openRec.truthVolume);
  EXPECT_EQ(openRec.symmetricDifference, 0.0);
  EXPECT_EQ(openRec.genus, 0);
  EXPECT_EQ(openRec.components, 1);
}

// ---------------------------------------------------------------------------
// THE FRAME AND THE INPUT'S NUMBERING ARE TWO VARIABLES, AND THE ROTATION TEST
// MOVES BOTH AT ONCE (`cru-cut-term`, 2026-08-14).
//
// `RemoveOverlaps3.ACoplanarAnswerIsNotInvariantUnderRotation` rebuilds every
// part from its `MeshGL64` and `b3pose::PoseInput` then assembles them through
// `Impl(MeshGL64)`, whose `SortGeometry` Morton-sorts vertices and faces BY
// POSITION. So a rotated pose there differs from home by an isometry AND by a
// renumbering. `Manifold::Impl::Transform` keeps the vertex and halfedge order,
// so the same matrix on the ASSEMBLED input gives the frame with the home
// numbering carried along - one shipped call, and the same lever
// `SideWinding.TheRingsFailureSiteMovesUnderARenumberingAlone` uses.
//
// WHAT THIS PINS, and it is TWO things:
//
//   * the tangency's ANSWER does not depend on either variable. RE-POINTED
//     2026-08-14 (`cru-dyadic-sixth`): it used to pin "reported in ALL FOUR
//     cells", because the receipt's GRAZED scope reported it everywhere and
//     the alternative measured was a wrong solid. That scope is gone and the
//     cells that publish now publish `vol = 64` exactly - so the pin asks for
//     the truth or nothing, which is the property it always wanted and could
//     not yet ask for. `cop.butt.diag.zm` at HOME is the one cell that still
//     publishes nothing, on `kSourceEdgeParity`.
//   * and the four cells are not one variable. MEASURED with the grazed term
//     dropped - the configuration this pin exists to forbid - `cop.butt.diag.y`
//     answers the same as home under the FRAME ALONE and only moves once the
//     input is renumbered, while `cop.butt.diag.zm` moves under the frame
//     alone. Half of that apparent frame dependence is a numbering artefact and
//     half is real, and both publish `vol = 66.667` against a truth of 64.
//
// FALSIFIER, so this cannot be a test that agrees with itself: the two rotated
// inputs are asserted to carry the SAME positions and the SAME triangles by
// position, and to differ from home - so a rotation that silently did nothing
// reds rather than passing.
namespace {
using manifold::mat3x4;

/// The pose's own vertex positions, sorted, so two inputs can be compared
/// without going through either one's INDEXING.
std::vector<vec3> TangencySortedPositions(const Impl& in) {
  std::vector<vec3> out(in.vertPos_.begin(), in.vertPos_.end());
  std::sort(out.begin(), out.end(), [](const vec3& a, const vec3& b) {
    return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
  });
  return out;
}

/// Every triangle named by its three corner POSITIONS, sorted within the
/// triangle and then across the list - the "is it the same mesh" question asked
/// without reference to any numbering.
std::vector<std::array<vec3, 3>> TangencySortedTriangles(const Impl& in) {
  const auto lex = [](const vec3& a, const vec3& b) {
    return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
  };
  std::vector<std::array<vec3, 3>> out;
  for (size_t f = 0; f < in.NumTri(); ++f) {
    std::array<vec3, 3> c;
    for (int k = 0; k < 3; ++k)
      c[k] = in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(f) + k)];
    std::sort(c.begin(), c.end(), lex);
    out.push_back(c);
  }
  std::sort(out.begin(), out.end(), [&lex](const auto& u, const auto& w) {
    for (int k = 0; k < 3; ++k) {
      if (lex(u[k], w[k])) return true;
      if (lex(w[k], u[k])) return false;
    }
    return false;
  });
  return out;
}

/// WHAT THE OPERATOR PUBLISHED FOR ONE ALREADY-BUILT INPUT, or `-1` where it
/// did not publish at all. Deliberately NOT `b3pose::RunPose` - the point of
/// the test below is to hand the operator an `Impl` the pose machinery did not
/// build, so there is no `Pose` to take a truth from and the caller supplies
/// the number. `-1` is unambiguous here because every volume asked for is
/// positive.
///
/// It used to return a BOOL, "did the tangency reach the publish point", back
/// when reaching it at all was the defect. It reaches it now and publishes the
/// right solid, so the question the pin has to ask is WHICH SOLID
/// (`cru-dyadic-sixth`, 2026-08-14). The `kOutputDoubledSheet` arm is kept as
/// a failure: a raise there means the surface carries the doubled sheet, which
/// is exactly the wrong answer this test exists to forbid.
double TangencyPublishedVolume(const Impl& in) {
  bool resolved = false;
  Impl out;
  const std::string raisedAt = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });
  if (!raisedAt.empty() || !resolved) return -1.0;
  return manifold::Manifold::FromImpl(std::make_shared<Impl>(out)).Volume();
}

/// The SAME mesh with a different numbering. `Impl`'s `MeshGL` constructor ends
/// in `SortGeometry`, which Morton-sorts by POSITION, so a round trip
/// renumbers an input that has been moved and leaves an unmoved one alone.
Impl TangencyRenumbered(const Impl& in) {
  return Impl{
      manifold::Manifold::FromImpl(std::make_shared<Impl>(in)).GetMeshGL64()};
}
}  // namespace

TEST(Tangency, TheTangencyPublishesItsExactTruthUnderTheFrameAndTheNumbering) {
  mat3x4 quarterZ(0.0);  // (x,y,z) -> (-y,x,z), rotation 0 of the pinned set
  quarterZ[0] = vec3(0, 1, 0);
  quarterZ[1] = vec3(-1, 0, 0);
  quarterZ[2] = vec3(0, 0, 1);
  mat3x4 thirdDiag(0.0);  // (x,y,z) -> (z,x,y), rotation 2 of the pinned set
  thirdDiag[0] = vec3(0, 1, 0);
  thirdDiag[1] = vec3(0, 0, 1);
  thirdDiag[2] = vec3(1, 0, 0);
  const std::vector<std::pair<const char*, mat3x4>> cases = {
      {"cop.butt.diag.y", quarterZ}, {"cop.butt.diag.zm", thirdDiag}};
  for (const auto& k : cases) {
    const b3pose::Pose* pose = Find(k.first);
    ASSERT_NE(pose, nullptr) << k.first;
    const Impl home = b3pose::PoseInput(*pose);
    const Impl frameOnly = home.Transform(k.second);
    const Impl frameAndNumbering = TangencyRenumbered(frameOnly);
    // The falsifier: the two rotated inputs are the same mesh as each other and
    // a DIFFERENT one from home. Without this the test could pass on a rotation
    // that did nothing at all.
    ASSERT_EQ(TangencySortedPositions(frameOnly),
              TangencySortedPositions(frameAndNumbering))
        << k.first;
    ASSERT_EQ(TangencySortedTriangles(frameOnly),
              TangencySortedTriangles(frameAndNumbering))
        << k.first;
    ASSERT_NE(TangencySortedPositions(home), TangencySortedPositions(frameOnly))
        << k.first;
    for (const std::pair<const char*, const Impl*> cell :
         {std::make_pair("home", &home),
          std::make_pair("frame only", &frameOnly),
          std::make_pair("frame and numbering", &frameAndNumbering)}) {
      // EITHER the exact truth OR nothing published. What is forbidden is a
      // published solid that is not 64 - `66.666666666666657` and
      // `66.666666666666671` are the two readings this pin was built on.
      const double vol = TangencyPublishedVolume(*cell.second);
      EXPECT_TRUE(vol == 64.0 || vol == -1.0)
          << k.first << " " << cell.first << " published " << vol
          << " against a truth of 64";
    }
  }
}
