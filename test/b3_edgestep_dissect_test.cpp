// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// WHY A SOURCE VERTEX'S TWO SIDES CAN DIFFER BY TWO (`cru-edgestep-question`,
// 2026-08-13).
//
// THE OUTSIDE NUMBER IS `wMinus[v] - 1` - derived at the walk's seed, and
// until `cru-claude-dropplus` deleted the accessor it was spelled
// `TwoSidedWinding::Plus(v)` in `src/shared.h`. It is justified as
// "exactly one sheet passes through a source vertex of a valid halfedge
// complex, so crossing it drops the winding by one". THIS FILE IS THE
// COUNTEREXAMPLE, and it is a two-cube pose already in the committed dyadic
// family rather than a construction of its own.
//
// `dyadic.1` is `Cube(2)` at the origin and the same cube offset `+0.25` in
// `z`. Their four SIDE faces are exactly coincident and same-facing, and the
// first cube's top corner `(0,0,2)` lies in the RELATIVE INTERIOR of the
// second cube's own vertical rim. The union solid there is
// `[0,2]x[0,2]x[0,2.25]`, so just inside the surface at that corner the winding
// is 2 and just outside it is 0 - in EVERY exterior direction, which is why no
// directed query at that vertex can find the discrepancy either.
//
// WHAT IT COSTS. `edgeStep` (`WindingStepAlongSourceEdge`) is required to be
// the discrete differential of BOTH `wMinus` - the inside number, which
// `[wMinus[v] == 1]` reads for `i03` - and the OUTSIDE number the driver's edge
// walk carries, which it derives as `wMinus - 1` at its seed (there is no
// `TwoSidedWinding::Plus` accessor any more; the subtraction is written at the
// walk). Along this pose's `y = 0` face
// those two functions step in DIFFERENT PLACES: the inside winding steps where
// the face's own diagonal leaves the partner's footprint, and the outside
// winding steps nowhere at all, because the partner is entirely on the material
// side. The shipped cascade answers for the outside on one edge of a triangle
// (the run ALONG the rim) and for the inside on another (the two-ended in-plane
// clip), so the cochain does not close around that triangle and
// `kEdgeWalkArrives` reports it. Measured both ways in
// `.claude/lane-reports/cru-edgestep-question-notebook.md`: taking the outside
// answer on both closes the cochain, moves `wMinus` to the wrong vertices, and
// costs 20 poses of 1,657 while gaining none.
//
// THE FIELD THAT DISTINGUISHES THE CLASS TAKES TWO VALUES HERE, deliberately
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]): the corner at
// `(0,0,2)` has an inside-minus-outside difference of TWO and the corner at
// `(0,0,0)`, one quarter unit below the other cube's range, has ONE.

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;
namespace la = linalg;

const b3pose::Pose* Find(const std::string& name) {
  static const std::vector<b3pose::Pose> poses = b3pose::DyadicPoses();
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

// The winding of the WHOLE input mesh at one point, through the shipped query
// (`Impl::PointWinding`, the one `Manifold::WindingNumber` exposes). Every
// point this file asks about is off both surfaces by a dyadic amount, so the
// query is well posed and no tie decides it.
int WindingAt(const Impl& in, vec3 p) {
  const manifold::Vec<int> w =
      in.PointWinding(manifold::VecView<const vec3>(&p, 1));
  return w[0];
}

// A sixty-fourth of a unit. Exactly representable, far larger than any rounding
// in a pose whose every coordinate is a multiple of 0.25, and far smaller than
// the 0.25 offset it has to stay clear of.
constexpr double kOff = 1.0 / 64.0;

/// How many vertices lie off EVERY face plane of every OTHER component - that
/// is, how many well posed anchors `LabelSides`' rule has to choose from. The
/// component labels are `Decompose`'s own four lines and the test per pair is
/// one exact plane height on source coordinates. It calls nothing it is making
/// a statement about.
int VerticesOffEveryForeignFacePlane(const Impl& in, int* components) {
  std::vector<int> comp(in.NumVert());
  for (size_t v = 0; v < in.NumVert(); ++v) comp[v] = static_cast<int>(v);
  const std::function<int(int)> root = [&comp, &root](int v) {
    return comp[v] == v ? v : (comp[v] = root(comp[v]));
  };
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    comp[root(in.halfedge_.Start(h))] = root(in.halfedge_.End(h));
  *components = 0;
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (root(static_cast<int>(v)) == static_cast<int>(v)) ++*components;
  int off = 0;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    bool onSome = false;
    for (size_t t = 0; t < in.NumTri() && !onSome; ++t) {
      const int c0 = in.halfedge_.Start(3 * t);
      if (root(c0) == root(static_cast<int>(v))) continue;
      const vec3 p0 = in.vertPos_[c0];
      const vec3 n = la::cross(in.vertPos_[in.halfedge_.Start(3 * t + 1)] - p0,
                               in.vertPos_[in.halfedge_.Start(3 * t + 2)] - p0);
      if (la::dot(n, in.vertPos_[v] - p0) == 0.0) onSome = true;
    }
    if (!onSome) ++off;
  }
  return off;
}

}  // namespace

// THE POSE, READ OFF ITS OWN PARTS rather than decoded from the family's index
// arithmetic - three earlier lanes decoded a pose wrongly that way.
TEST(EdgeStep, ThePairIsTwoCubesOffsetAQuarterInZ) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 2u);
  const manifold::Box a = pose->parts[0].shape.BoundingBox();
  const manifold::Box b = pose->parts[1].shape.BoundingBox();
  EXPECT_EQ(a.min, vec3(0, 0, 0));
  EXPECT_EQ(a.max, vec3(2, 2, 2));
  EXPECT_EQ(b.min, vec3(0, 0, 0.25));
  EXPECT_EQ(b.max, vec3(2, 2, 2.25));
  EXPECT_FALSE(pose->parts[0].inward);
  EXPECT_FALSE(pose->parts[1].inward);
}

// THE TWO SIDES OF THE SHEET AT `(0,0,2)` DIFFER BY TWO. This is the whole
// file: `Plus = wMinus - 1` asserts the difference is one.
//
// WHAT IT WOULD READ IF THE CLAIM WERE FALSE: an inside reading of 1 would mean
// the second cube does not cover that corner and there is no coincidence to
// account for; an outside reading of 1 in any of the three exterior directions
// would mean the difference IS one there and the assertion holds in some
// direction. Both are measurable and neither happens.
TEST(EdgeStep, TheTwoSidesDifferByTwoAtTheSharedRimCorner) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);

  // Just INSIDE the surface at the first cube's top corner `(0,0,2)`: inside
  // the first cube (all three coordinates strictly interior) and inside the
  // second, whose `z` range is `[0.25, 2.25]`.
  EXPECT_EQ(WindingAt(in, vec3(kOff, kOff, 2.0 - kOff)), 2);

  // Just OUTSIDE it, in every exterior direction there is. The union solid is
  // `[0,2]x[0,2]x[0,2.25]` and this corner lies on its `x = 0, y = 0` edge, so
  // the exterior is `{x < 0} union {y < 0}` and nothing else.
  EXPECT_EQ(WindingAt(in, vec3(-kOff, -kOff, 2.0)), 0);
  EXPECT_EQ(WindingAt(in, vec3(-kOff, kOff, 2.0)), 0);
  EXPECT_EQ(WindingAt(in, vec3(kOff, -kOff, 2.0)), 0);
}

// THE CONTROL, AND IT IS THE SAME MESH AND THE SAME RIM one quarter unit down.
// `(0,0,0)` is below the second cube's `z` range, so exactly ONE sheet passes
// through it and the difference is one, which is what `Plus` asserts.
TEST(EdgeStep, TheCornerBelowTheOtherPartsRangeDiffersByOne) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  EXPECT_EQ(WindingAt(in, vec3(kOff, kOff, kOff)), 1);
  EXPECT_EQ(WindingAt(in, vec3(-kOff, -kOff, 0.0)), 0);
}

// THE COINCIDENCE IS EXACT, which is what makes the corner above a shared rim
// rather than a near miss: the two cubes have a `y = 0` face each, in the same
// plane, facing the same way.
TEST(EdgeStep, TheSideFacesAreExactlyCoincidentAndSameFacing) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  int found = 0;
  double sameFacing = 0.0;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * t)];
    const vec3 p1 = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
    const vec3 p2 = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
    if (p0.y != 0.0 || p1.y != 0.0 || p2.y != 0.0) continue;
    ++found;
    const vec3 n = la::cross(p1 - p0, p2 - p0);
    // Every `y = 0` triangle of either cube faces `-y`, and exactly.
    EXPECT_EQ(n.x, 0.0);
    EXPECT_EQ(n.z, 0.0);
    EXPECT_LT(n.y, 0.0);
    sameFacing += n.y;
  }
  // Two triangles per cube, both cubes.
  EXPECT_EQ(found, 4);
  EXPECT_LT(sameFacing, 0.0);
}

// *** DELETED 2026-08-29 (`cru-claude-sharedstretch`), ON THIS BLOCK'S OWN
// INSTRUCTION. `TEST(EdgeStep, DyadicOneStillFailsTheEdgeWalkReconciliation)`
// pinned `dyadic.1` as a live failure and said, in its own words: "IF THIS REDS
// BECAUSE THE POSE STARTED PASSING, DELETE IT - that is the fix arriving, not a
// regression", and again at the bottom, "If it moves because the pose started
// RESOLVING, `EXPECT_FALSE(rec.resolved)` reds first and the instruction at the
// top of this block applies".
//
// THAT IS WHAT HAPPENED, AND IT REDDED EXACTLY THERE. `dyadic.1` now resolves
// at volume 9 = its truth, symmetric difference 0, genus 0, one component. The
// cause was `CollinearOverlapStretchPieces` standing down at `noOutputVert`
// because its output-vertex lookup indexed only a crossing row's OWN carried
// point, while the stretch's far end is that row's IN-PLANE SECOND end.
//
// THE OBLIGATION IS NOT RETIRED WITH THE TOKEN - it moves to
// `test/b3_pose_ledger.txt`, which now carries `dyadic.1 ok valid=1 genus=0
// comp=1 vol=9 sym=0` by name, graded by
// `PreCleanupAudit.TheLedgerIsTheCommittedAnswer`. So a regression of this pose
// still reds, at the ledger rather than here.
//
// `TEST(EdgeStep, TheSideFacesAreExactlyCoincidentAndSameFacing)` above is a
// structural fact about the INPUT and is deliberately kept.

// ---------------------------------------------------------------------------
// WHERE THE LABEL HAS TO ASK ITS QUESTION FROM, AND WHY THAT PLACE IS NOT WELL
// POSED EITHER (`cru-step-sides`, 2026-08-13).
//
// The tests above are about the STEP - `edgeStep` is asked to be the
// differential of two functions at once and the cascade answers for the outside
// on one edge of a triangle and for the inside on another. This block is about
// the other end of the same integral, because moving the step to ONE side does
// not finish the job and the reason is measurable on this same pose.
//
// `LabelSides` (`src/boolean3.cpp`) fixes its potential by TWO numbers per
// component: the seed's own structural term at the component's lex-max vertex,
// and `other[K]`, a `+z` ray count of the OTHER components' faces taken at the
// ANCHOR - the lex-max vertex lying on no other component's surface. Everything
// else is the integral of `edgeStep` along a spanning tree.
//
// AT `dyadic.1` THERE IS NO SUCH ANCHOR. Every one of the first cube's eight
// corners has `x` in `{0, 2}` and `y` in `{0, 2}`, which are exactly the four
// planes of the second cube's side faces - so the rule falls back to the seed,
// `(2,2,2)`, which lies in the relative interior of the second cube's own
// vertical rim. Measured with the instrument in
// `.claude/lane-reports/cru-step-sides.patch`: `other[K]` reads 1 there, which
// is the value the INSIDE reading wants, while a step cochain moved to the
// OUTSIDE needs 0. Forcing that one integer to 0 with the outside step in place
// takes the pose from `kEdgeWalkArrives` to `kOutputDoubledSheet` - every
// source vertex kept, the walk arriving, and the two coincident walls both
// published, which is the coplanar adjudication `LabelSides`' own comment
// declares open.
//
// SO THE `-1` IN `Plus` IS NOT THE ONLY PLACE THE ONE-SHEET ASSUMPTION IS
// SPENT. The anchor's ray spends it too, and the two want opposite answers at
// the same coincidence.

// EVERY VERTEX OF EITHER PART LIES IN A FACE PLANE OF THE OTHER, so the anchor
// rule has no unshared vertex to choose in either component and both fall back
// to their seeds. This is a fact about the INPUT: it computes the component
// labels with the same four lines `Decompose` uses and then asks one exact
// plane height per (vertex, foreign triangle) pair. It calls nothing it is
// making a statement about.
//
// WHAT IT WOULD READ IF THE CLAIM WERE FALSE: any vertex with `offAll` true -
// one corner clear of all four of the other cube's side planes - would give the
// anchor rule somewhere well posed to ask from and this whole block would be
// about a different pose.

TEST(EdgeStep, NoVertexOfEitherPartIsOffTheOtherPartsFacePlanes) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  int components = 0;
  EXPECT_EQ(
      VerticesOffEveryForeignFacePlane(b3pose::PoseInput(*pose), &components),
      0)
      << "a vertex off every foreign face plane would be a well posed anchor, "
         "and this pose has none";
  EXPECT_EQ(components, 2);

  // THE SAME MEASUREMENT ON THE SAME TWO CUBES MOVED OFF EACH OTHER'S PLANES,
  // which is what makes the zero above a reading and not a tautology of the
  // helper. Every coordinate is still dyadic and the two parts still overlap.
  const b3pose::Pose apart{
      "two.cubes.offset.in.three.axes",
      {{manifold::Manifold::Cube({2, 2, 2}), false},
       {manifold::Manifold::Cube({2, 2, 2}).Translate({0.25, 0.5, 0.75}),
        false}}};
  int apartComponents = 0;
  EXPECT_EQ(VerticesOffEveryForeignFacePlane(b3pose::PoseInput(apart),
                                             &apartComponents),
            16);
  EXPECT_EQ(apartComponents, 2);
}

// AND THE VERTEX THE FALLBACK LANDS ON IS INSIDE THE OTHER PART'S RIM EDGE.
// `(2,2,2)` is the first cube's lex-max corner by (z, then y, then x), which is
// `SeedLess`' order, and the second cube's vertical rim at `x = 2, y = 2` runs
// from `(2,2,0.25)` to `(2,2,2.25)` straight through it.
TEST(EdgeStep, TheSeedOfTheFirstCubeSitsInsideTheSecondsRimEdge) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const vec3 lo(2, 2, 0.25);
  const vec3 hi(2, 2, 2.25);
  int found = -1;
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const vec3 a = in.vertPos_[in.halfedge_.Start(h)];
    const vec3 b = in.vertPos_[in.halfedge_.End(h)];
    if ((a == lo && b == hi) || (a == hi && b == lo))
      found = static_cast<int>(h);
  }
  ASSERT_NE(found, -1) << "the second cube's x=2, y=2 rim is one source edge";
  // Strictly between its two ends, and exactly on its line.
  EXPECT_LT(lo.z, 2.0);
  EXPECT_GT(hi.z, 2.0);
  EXPECT_EQ(lo.x, 2.0);
  EXPECT_EQ(lo.y, 2.0);
}

// THE WINDING JUST OUTSIDE THAT CORNER IS NOT ONE NUMBER - it is 0 leaving
// through the first cube's own side face and 1 leaving through its top face.
// This is the SAME shape `cru-wplus-build` refuted a stored `wPlus` on at
// `dyadic.91`, reached here at the vertex `LabelSides` is forced to ask its ray
// query FROM, which is why moving `edgeStep` to the outside cannot finish
// alone.
//
// WHAT IT WOULD READ IF THE CLAIM WERE FALSE: two equal readings. The two
// probe points are mirror images about the corner in the axes they differ in,
// so nothing but the second cube's own position can separate them.
TEST(EdgeStep, TheWindingOutsideTheSeedCornerIsNotOneNumber) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  // Just inside the first cube at its top corner: inside both cubes.
  EXPECT_EQ(WindingAt(in, vec3(2.0 - kOff, 2.0 - kOff, 2.0 - kOff)), 2);
  // Just outside its `x = 2` side face: outside both.
  EXPECT_EQ(WindingAt(in, vec3(2.0 + kOff, 2.0 - kOff, 2.0 - kOff)), 0);
  // Just outside its `y = 2` side face: outside both.
  EXPECT_EQ(WindingAt(in, vec3(2.0 - kOff, 2.0 + kOff, 2.0 - kOff)), 0);
  // Just outside its TOP face, which is INSIDE the second cube.
  EXPECT_EQ(WindingAt(in, vec3(2.0 - kOff, 2.0 - kOff, 2.0 + kOff)), 1);
}

// ---------------------------------------------------------------------------
// WHAT THE FUSE SEES AT THIS POSE, AND WHY ITS RANK HALF CANNOT BE BUILT IN ITS
// PRESENT SHAPE (`cru-fusion-rank-chunk`, 2026-08-13).
//
// `FindCoplanarFusion`'s header says the same-facing RANK half "is not
// reachable here and is not built: admission is scoped to the anti-parallel
// contact ... so a same-facing pair never reaches this file with a record".
// THE LAST CLAUSE IS FALSE AT THIS POSE and the two tests below pin why it
// matters. `CoplanarContactAdmission`'s facing scope is reached only from
// `DistinctSourcePairs::Admit`'s SHARED-ENDPOINT path, and two cubes offset a
// quarter share no vertex at all - so their coincident same-facing walls are
// admitted by the ordinary path and DO produce in-plane records. What declines
// them is `CoplanarContactFace`, inside the fuse's own coverage loop.
//
// WHY THAT CHANGES THE JOB. Reading the header, the rank half needs an
// ADMISSION change in `boolean3.cpp` first, whose cost is recorded at
// `ContactMask`'s facing scope (`reflex.notch.0/.4/.20/.100` and
// `reflex.mirror.24/.104/.120` stop resolving). Reading the code, the records
// are already here and the rank half is a COVERAGE question - which is the
// cheaper road and also the one that turns out to be blocked, for the reason
// the second test pins.
//
// MEASURED with a temporary probe in that loop (`cru-fusion-rank-chunk`
// notebook Entry 4): 48 in-plane records reach it, every one same-facing, and
// `CoplanarContactFace` answers false on every one. Of those, sixteen have a
// clip closed at both ends and they name EIGHT halfedges lying in EIGHT
// DIFFERENT faces - never two in one face, let alone three. A whole-face fuse
// needs all three halfedges of one face covered, so it fuses NOTHING here, and
// with the winding step moved to the outside the pose then publishes a DOUBLED
// SHEET instead.

// The unnormalized source normal, from the face's stored corners in its stored
// winding - the same vector `CoplanarContactAdmission::FaceCross` forms, and
// never `faceNormal_`, which is normalized and rounded.
namespace {
vec3 FaceCross(const Impl& in, int face) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
  return la::cross(p1 - p0, p2 - p0);
}

// Is this halfedge's own face in `face`'s plane? Exact heights of three
// corners against the face's own normal, which is what `EdgeFaceInFacePlane`
// asks; it is file-local to `boolean_result.cpp`, so this is the one thing
// here that is spelled twice, and it is three lines of exact zeros.
bool FaceIsInFacePlane(const Impl& in, int he, int face) {
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3 n = FaceCross(in, face);
  for (int c = 0; c < 3; ++c)
    if (la::dot(n, in.vertPos_[in.halfedge_.Start(3 * (he / 3) + c)] - p0) !=
        0.0)
      return false;
  return true;
}

// How many in-plane records of `in` carry a coplanar incident face whose
// facing matches `sameFacing`, and how many of THOSE `CoplanarContactFace`
// admits as a contact.
void CountCoincidentRecords(const Impl& in, bool sameFacing, int* seen,
                            int* admitted) {
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  *seen = 0;
  *admitted = 0;
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    const int face = selfX.p1q2[k][1];
    const manifold::InPlaneSegment seg = manifold::InPlaneMeet(in, edge, face);
    if (!seg.ok) continue;
    for (const int he : {edge, in.halfedge_.Pair(edge)}) {
      if (!FaceIsInFacePlane(in, he, face)) continue;
      const double dot = la::dot(FaceCross(in, he / 3), FaceCross(in, face));
      if ((dot > 0.0) != sameFacing) continue;
      ++*seen;
      if (manifold::CoplanarContactFace(in, he, face)) ++*admitted;
    }
  }
}
}  // namespace

// SAME-FACING COINCIDENT RECORDS DO REACH THE FUSE, and its coverage predicate
// is what declines them.
//
// THE ANTI-PARALLEL TWIN IS IN THE SAME TEST DELIBERATELY
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]): "admitted == 0" on a
// same-facing pose is worth nothing unless the same call answers nonzero
// somewhere, or a broken call reads as the finding. Two cubes stacked flush
// share a plane ANTI-parallel, and there the same three lines admit.
TEST(EdgeStep, SameFacingCoincidentRecordsReachTheFuseAndAreDeclinedOnFacing) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  int seen = 0, admitted = 0;
  CountCoincidentRecords(in, /*sameFacing=*/true, &seen, &admitted);
  EXPECT_GT(seen, 0);
  EXPECT_EQ(admitted, 0);
  // And no ANTI-parallel record exists here at all, which is why the fuse is
  // idle on this pose rather than merely undecided.
  int anti = 0, antiAdmitted = 0;
  CountCoincidentRecords(in, /*sameFacing=*/false, &anti, &antiAdmitted);
  EXPECT_EQ(anti, 0);

  // THE CONTROL: the same three lines on a flush ANTI-parallel pair.
  b3pose::Pose stacked;
  stacked.name = "stacked.flush";
  stacked.parts.push_back({manifold::Manifold::Cube(vec3(2, 2, 2)), false});
  stacked.parts.push_back(
      {manifold::Manifold::Cube(vec3(2, 2, 2)).Translate(vec3(0, 0, 2)),
       false});
  const Impl flush = b3pose::PoseInput(stacked);
  int fSeen = 0, fAdmitted = 0;
  CountCoincidentRecords(flush, /*sameFacing=*/false, &fSeen, &fAdmitted);
  EXPECT_GT(fSeen, 0);
  EXPECT_GT(fAdmitted, 0);
}

// THE TWO COINCIDENT WALLS OVERLAP IN A BAND, so neither contains the other and
// no whole FACE of either is covered by the other sheet. This is the fact that
// makes the rank half unbuildable in the fuse's present shape: `FindCoplanar
// Fusion` fuses a face only when all three of its halfedges are covered, and
// its own SCOPE stands the whole fuse down on a partially covered face ("AND IT
// IS WHOLE OR NOTHING", the same limit `TwoBoxesFaceToFaceWithAnOverhang` pins
// for the ANTI-PARALLEL branch that does exist).
//
// Read off the pose's own parts. The `y = 0` walls are the squares
// `[0,2] x {0} x [0,2]` and `[0,2] x {0} x [0.25,2.25]`: each carries a strip
// of height 0.25 that the other does not cover.
TEST(EdgeStep, TheCoincidentWallsOverlapInABandNotWholeFaces) {
  const b3pose::Pose* pose = Find("dyadic.1");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 2u);
  const manifold::Box a = pose->parts[0].shape.BoundingBox();
  const manifold::Box b = pose->parts[1].shape.BoundingBox();
  // Same footprint in the two axes of the shared wall planes...
  EXPECT_EQ(a.min.x, b.min.x);
  EXPECT_EQ(a.max.x, b.max.x);
  EXPECT_EQ(a.min.y, b.min.y);
  EXPECT_EQ(a.max.y, b.max.y);
  // ...and each sticks out of the other in the third, which is the band.
  EXPECT_LT(a.min.z, b.min.z);
  EXPECT_LT(a.max.z, b.max.z);
  EXPECT_LT(b.min.z, a.max.z);
}

// A LOUD FAILURE MUST NOT BECOME A SILENT WRONG SOLID, AND THESE TWO POSES ARE
// WHERE IT HAPPENS.
//
// This is a CONTRACT, not a pin of today's behaviour: it says nothing about
// whether these poses resolve. It says that IF the operator reports every
// assertion green here, the solid it published is the right one. It is green
// today because both poses fail loudly (`kEdgeWalkArrives`, no output).
//
// IT REDS UNDER THE OUTSIDE CONVENTION, MEASURED. With `edgeStep` moved to the
// outside - `CoplanarPartnerIsInsideTheSourceSurface`'s count/fold/corner scope
// deleted - `dyadic.5` publishes 8 against a truth of 9 and `dyadic.10`
// publishes 8 against 10, both with `resolved = 1` and NO raise: the operator
// emits one cube where the union is one cube plus a quarter-unit slab. Ten
// assertions and none of them sees it, because none of them is about the
// coincident SAME-FACING pair that is left unadjudicated.
//
// THE SAME TWO POSES CAME OUT OF A DIFFERENT LEVER. `cru-wplus-build`'s stored
// `wPlus` (a mechanism this one does not touch) produced wrong solids at
// exactly `dyadic.5` and `dyadic.10`. Two independent levers, one witness pair:
// the wrong solid belongs to what the outside convention EXPOSES, not to either
// lever.
//
// `dyadic.5` is two `Cube(2)`s offset a quarter in `y` alone, so four of their
// side planes are exactly coincident and SAME-FACING - and 8 is exactly one
// cube, which is what makes the wrong reading legible.
TEST(EdgeStep, NoSilentWrongSolidAtTheSameFacingWitnesses) {
  for (const char* name : {"dyadic.5", "dyadic.10"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_FALSE(rec.resolved && rec.wrong)
        << name << " published volume " << rec.volume << " against a truth of "
        << rec.truthVolume << " with every assertion green";
  }
  // The two cubes really are offset in ONE axis, which is what makes their
  // four side contacts same-facing rather than anti-parallel.
  const b3pose::Pose* five = Find("dyadic.5");
  ASSERT_NE(five, nullptr);
  ASSERT_EQ(five->parts.size(), 2u);
  const manifold::Box a = five->parts[0].shape.BoundingBox();
  const manifold::Box b = five->parts[1].shape.BoundingBox();
  EXPECT_EQ(a.min.x, b.min.x);
  EXPECT_EQ(a.min.z, b.min.z);
  EXPECT_NE(a.min.y, b.min.y);
}

// ---------------------------------------------------------------------------
// THE ONE-ULP MISS IN THE "ONE EVENT, ONE STEP" HAND-OFF (`cru-butt-cross`,
// 2026-08-14).
//
// `WindingStepAlongSourceEdge` gives every event on a source edge to ONE row.
// An in-plane row whose clip runs onto the coincident sheet CLAIMS its clip
// ends, and an ordinary row naming the same running-on then steps nothing
// rather than a second time. The claim used to be matched on POSITION as well
// as on the face the end runs into - and the two positions are two different
// renderings of one point, `InPlaneMeet`'s and `Kernel12`'s.
//
// THE FILE SAID SO AND SAID IT WAS NOT LIVE: "measured over all six committed
// families it fires 590 times and the near band is EMPTY ... so there is
// nothing to fix against today". The corpus widened on 2026-08-13 and
// `cop.butt.cross` falsified that immediately.
//
// THE POSE. Two bars butted face to face on `z = 2`: `[0,6]x[2,4]x[0,2]` and
// `[2,4]x[0,6]x[2,4]`, truth 48, intersection volume exactly zero. Every one of
// its sixteen vertices is strictly outside the OTHER bar - the first bar spans
// `y in [2,4]` and the second's corners are at `y = 0` and `y = 6`, and vice
// versa on `x` - so the outside winding is 0 at every vertex and THE WINDING
// STEPS ALONG EVERY SOURCE EDGE MUST SUM TO ZERO. That is what
// `TheStepsAlongEverySourceEdgeOfTheButtCrossSumToZero` reads, and it needs no
// label, no walk and no oracle.
//
// WHY THE THIRDS. Each bar's contact face is 6 by 2, so its triangulation
// diagonal meets the partner's rim at `x = 10/3` and `y = 8/3` - points no
// binary64 renders exactly. Both renderings round, they round differently, and
// the two that disagree do so by ONE ULP with `Kernel12`'s the correctly
// rounded one.
//
// WHAT IT COST. The ordinary row at the far wall stepped a second time, the
// label propagated along the diagonal arrived one low at `(4,0,2)` -
// `wMinus = 0`, `Plus = -1`, `i03 = 0` at a corner outside everything - and the
// two source edges seeded from it raised `kEdgeWalkArrives`.
//
// THE REPAIR IS A DELETED CONDITION: a claim that carries a face is matched on
// the FACE alone, which already determines the position (the argument is at the
// hand-off). The tangential-touch arm's claim carries `face < 0` and still
// matches on position, so this fixture pins the face-carrying half only.
namespace {
const b3pose::Pose* FindAdversary(const std::string& name) {
  static const std::vector<b3pose::Pose> poses =
      b3pose::CoplanarAdversaryPoses();
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// Are `a` and `b` the same point except for ONE component, and does that
/// component differ by exactly one representable step? Two renderings of one
/// constructed point, not a tolerance: `std::nextafter` is the successor in the
/// binary64 order and nothing here chooses a band.
bool OneUlpApart(vec3 a, vec3 b) {
  int differ = 0;
  for (const int c : {0, 1, 2}) {
    if (a[c] == b[c]) continue;
    ++differ;
    if (std::nextafter(a[c], b[c]) != b[c]) return false;
  }
  return differ == 1;
}
}  // namespace

// THE POSE, READ OFF ITS OWN PARTS rather than decoded from the family's text.
TEST(EdgeStep, TheButtCrossIsTwoBarsButtedFaceToFaceOnOnePlane) {
  const b3pose::Pose* pose = FindAdversary("cop.butt.cross.z");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 2u);
  const manifold::Box a = pose->parts[0].shape.BoundingBox();
  const manifold::Box b = pose->parts[1].shape.BoundingBox();
  EXPECT_EQ(a.min, vec3(0, 2, 0));
  EXPECT_EQ(a.max, vec3(6, 4, 2));
  EXPECT_EQ(b.min, vec3(2, 0, 2));
  EXPECT_EQ(b.max, vec3(4, 6, 4));
  // A BUTT JOINT: the two solids meet in the plane `z = 2` and share no volume,
  // so the truth is the sum of the parts and every vertex is outside the other
  // bar. The second half is what the step test below rests on.
  EXPECT_EQ(b3pose::TruthSolid(*pose).Volume(), 48.0);
  const Impl in = b3pose::PoseInput(*pose);
  for (size_t v = 0; v < in.NumVert(); ++v) {
    const vec3 p = in.vertPos_[v];
    for (const manifold::Box& box : {a, b})
      EXPECT_FALSE(p.x > box.min.x && p.x < box.max.x && p.y > box.min.y &&
                   p.y < box.max.y && p.z > box.min.z && p.z < box.max.z)
          << "vertex " << v
          << " is strictly inside a bar, so its outside "
             "winding is not 0 and the step test below is "
             "not entitled to expect a sum of zero";
  }
}

// THE DEFECT AT THE ULP, AND THE FIELD TAKES BOTH VALUES.
//
// For every in-plane clip end that LEAVES the sheet, the face it runs into is
// `Pair(crossed[end]) / 3`, and the crossing list's row for that same source
// edge against that same face is the SAME event - so its position and the
// clip's are two renderings of one point. This counts how many of those pairs
// are bit-equal and how many are not.
//
// IT IS NOT VACUOUS IN EITHER DIRECTION: a fixture that only saw the
// disagreeing pairs could not tell an ulp miss from a wrong face, and one that
// only saw the agreeing pairs is the reading that put "the near band is EMPTY"
// in the source. This pose carries BOTH, which is why it is the witness.
TEST(EdgeStep, TheClipEndAndTheCrossingRenderOnePointOneUlpApart) {
  const b3pose::Pose* pose = FindAdversary("cop.butt.cross.z");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  int same = 0;
  int oneUlp = 0;
  int worse = 0;
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    const int face = selfX.p1q2[k][1];
    const manifold::InPlaneSegment seg = manifold::InPlaneMeet(in, edge, face);
    if (!seg.ok) continue;
    for (const int e : {0, 1}) {
      if (seg.crossed[e] < 0 || seg.vert[e] >= 0) continue;
      // The claim exists only where the edge LEAVES the sheet, and a COPLANAR
      // neighbour is the sheet continuing - `ClipEndLeavesTheSheet`'s own first
      // clause, asked here with this file's plane helper because that predicate
      // is not exported. An end that stays on the sheet is claimed by nobody
      // and its neighbour's row is at a different point by construction.
      const int across = in.halfedge_.Pair(seg.crossed[e]);
      if (FaceIsInFacePlane(in, across, face)) continue;
      const int into = across / 3;
      for (size_t m = 0; m < selfX.p1q2.size(); ++m) {
        if (selfX.p1q2[m][0] != edge || selfX.p1q2[m][1] != into) continue;
        if (seg.pos[e] == selfX.v12[m])
          ++same;
        else if (OneUlpApart(seg.pos[e], selfX.v12[m]))
          ++oneUlp;
        else
          ++worse;
      }
    }
  }
  EXPECT_GT(oneUlp, 0) << "the pair the position comparison misses is gone - "
                          "if this pose stops rendering the point two ways, "
                          "the deleted condition is no longer under test";
  EXPECT_GT(same, 0) << "no pair agrees, so the count above says nothing about "
                        "a comparison that used to work";
  EXPECT_EQ(worse, 0) << "a pair further apart than one ulp is a different "
                         "defect and this fixture does not cover it";
}

// AND THE CONSEQUENCE, STATED WITHOUT ANY LABEL OR WALK. Every vertex of this
// pose is outside the other bar, so the winding along every source edge starts
// and ends at 0 and the steps on it must cancel. Before the repair two edges -
// each bar's contact-face DIAGONAL - summed to `+1`.
TEST(EdgeStep, TheStepsAlongEverySourceEdgeOfTheButtCrossSumToZero) {
  const b3pose::Pose* pose = FindAdversary("cop.butt.cross.z");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  const manifold::EdgeWindingSteps step =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  std::vector<int> sum(in.halfedge_.size(), 0);
  int rows = 0;
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    sum[selfX.p1q2[k][0]] += step.net[k];
    ++rows;
  }
  EXPECT_GT(rows, 0) << "no crossing rows at all - the pose stopped reaching "
                        "the machinery this test is about";
  for (size_t h = 0; h < sum.size(); ++h)
    EXPECT_EQ(sum[h], 0) << "source edge " << h << " (" << in.halfedge_.Start(h)
                         << " -> " << in.halfedge_.End(h) << ") steps to "
                         << sum[h]
                         << " between two vertices that are both outside "
                            "everything";
}

// THE POSE-LEVEL PIN, AND IT IS PINNED AS RESOLVING SINCE 2026-08-14. It used
// to say "stops at the coincident-contact receipt": the walk arrived, which is
// this repair, and the pose then failed `kCoincidentContactRemoved`. That
// receipt was a FALSE POSITIVE on the mutual overhang - both faces of the
// contact are still emitted there BECAUSE EACH KEEPS A LIVE REMAINDER, which is
// the correct answer and not a doubled sheet - and `cru-receipt-truth` scoped
// the fuse's stood-down list to a contact it could not certify removed. The
// pose now publishes its exact truth.
//
// THE CONTROL IS IN THE SAME TEST DELIBERATELY: `cop.butt.nest.z` is the same
// construction with the block's face CONTAINED in the plate's instead of
// crossing it, so the fuse has something to fuse. It resolves at its exact
// truth, and it did before either repair.
TEST(EdgeStep, TheButtCrossPassesTheEdgeWalkAndReachesItsTruth) {
  const b3pose::Pose* cross = FindAdversary("cop.butt.cross.z");
  ASSERT_NE(cross, nullptr);
  const b3pose::PoseRecord rec = b3pose::RunPose(*cross);
  EXPECT_EQ(rec.raisedAt.find("kEdgeWalkArrives"), std::string::npos)
      << "the edge walk is failing again: " << rec.raisedAt;
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_EQ(rec.volume, 48.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.components, 1);
  const b3pose::Pose* nest = FindAdversary("cop.butt.nest.z");
  ASSERT_NE(nest, nullptr);
  const b3pose::PoseRecord good = b3pose::RunPose(*nest);
  EXPECT_TRUE(good.resolved) << good.raisedAt;
  EXPECT_EQ(good.volume, good.truthVolume);
}
