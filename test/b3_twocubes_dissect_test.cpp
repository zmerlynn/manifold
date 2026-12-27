// THE SMALLEST WITNESS THIS PROJECT HAS, AND ITS CONTROL - committed by
// `cru-claude-twocubes` on the owner's explicit instruction.
//
// *** EVERY TEST IN THIS FILE IS GREEN AS OF `cru-claude-clipend`,
// 2026-08-24. *** It was committed RED on purpose - the branch baseline is
// deliberately not green (lane-preamble 8.857), and a fixture that proves a
// class must be committed rather than left in a worktree that dies with the
// lane. It cost Release its FOURTH failure for two days and now costs none;
// the expected Release set is back to the three inherited names. The paragraphs
// below are the record of what was wrong, in the order it was found.
//
// THE TWO ARMS DIFFER IN ONE THING: WHETHER THE OFFSET GOES ON ONE AXIS OR ON
// THREE. Both are the same two twelve-triangle cubes at the same offset
// magnitude `d = 1 + 2^-8`.
//
//   * ONE AXIS, offset `(d, 0, 0)`. 24 faces, 40 crossings. The move leaves
//     four of the moved cube's walls in EXACTLY the planes of the stationary
//     cube's - `y = 0`, `y = 2`, `z = 0`, `z = 2` - so every wall of one is
//     partially covered by a SAME-FACING coincident wall of the other. The
//     operator republishes its input at volume 16 against a truth of
//     769/64 = 12.015625. **NO ANSWER AT ALL**, which is a failure under the
//     bar.
//   * THREE AXES, offset `(d, d, d)`. Same 24 faces, 12 crossings, no plane
//     shared with anything. Resolves at symmetric difference exactly 0.
//
// `cru-claude-bigright` established that SCALE IS NOT THE AXIS - 1,572,864
// faces resolve correctly and these 24 do not - so this is the whole failing
// configuration, at its smallest.
//
// WHAT IS WRONG, dissected by `cru-claude-twocubes` and recorded in
// `.claude/lane-reports/cru-claude-twocubes-notebook.md`. All 40 crossings are
// `CrossingStratum::kEdgeInFacePlane` (the stratum is since deleted); there was
// not one transverse crossing in
// the pose. Twelve of the sixteen keys in the parity block's `pointsOnSegment`
// are pairs of COPLANAR faces, whose intersection is a two-dimensional polygon
// rather than a segment - four of them a TRIANGLE, so the count is 3 and no
// bookkeeping makes it even. `ChargeSharedVertexSegmentEnds`'s own comment
// already names "a degenerate/coplanar pair admitted to this map as though it
// did [denote a segment]" as a PRODUCER-CONTRACT VIOLATION. The producer that
// would have removed one of the two coincident sheets is `FindCoplanarFusion`,
// and it never fires: its admission is scoped to the ANTI-PARALLEL contact,
// because - in its own words - "the rank half of that convention, which of two
// SAME-FACING coincident sheets is outermost, is not built here".
//
// A SECOND ASSERTION IS LIVE IN THE SAME POSE AND AN ASSERT BUILD CANNOT SHOW
// IT (lane-preamble 8.815): with the parity count silenced the pose still does
// not resolve, because `kFacePolygonSlots` fires on fifteen of the 24 faces.
// Both are downstream reports of the one missing rank.
//
// *** BOTH OF THOSE ASSERTIONS ARE GREEN HERE NOW, AND THE POSE STILL FAILS.
// (`cru-claude-droppedpair`, 2026-08-24.) *** The fifteen became four
// (`cru-claude-buried`'s whole-face drop), then eight (`cru-claude-twoplanes`'
// second-plane delivery), and are now ZERO; the odd face-pair keys went twelve,
// eight, and are now ZERO. What fails today is `kFaceBagsCloseIntoCycles`.
//
// *** THAT WAS EIGHT OPEN FACES AND IS NOW TWO (`cru-claude-emit`,
// 2026-08-24). *** The eight were four pairs, each missing the two directions
// of one stretch of part A's own long rim edges with `x` in `[d, 2]` - exactly
// the four collinear overlapping crease pairs the last test in this file
// counts. `CollinearOverlapStretchPieces` (since deleted) made the OUTRANKING
// edge emit that
// stretch and three of the four rims close.
//
// *** AND THAT WAS TWO OPEN FACES AND IS NOW ZERO. THE FIRST TEST IN THIS FILE
// IS GREEN (`cru-claude-clipend`, 2026-08-24). *** The fourth rim was the
// TILING, and the tiling was decided by ONE VALUE: which end of its clip an
// in-plane row carries.
//
// WHAT THE TWO OPEN BAGS WERE, by value. They were part A's `y=0` tile and part
// A's `z=0` tile - the two faces of A's rim halfedge on the `y=0, z=0` line -
// each missing one direction of the stretch `(d,0,0)..(2,0,0)`. On that rim the
// two tiles bounding the stretch come from DIFFERENT PARTS - in the `y=0` plane
// part A's tile reaches `x=2`, and in the `z=0` plane part A's tile is clipped
// to `x <= d` while part B keeps its WHOLE triangle - so no piece of any single
// source edge can bound it, because `AppendPartialEdges` writes into the edge's
// own two faces.
//
// THE INPUT IS INVARIANT UNDER `z -> 2 - z`, TESSELLATION INCLUDED, and the two
// rims answered differently. Part B's `z=2` wall diagonal against part A's
// `z=2` tile carried the HIGH end of its clip, `(2,0.99609375,2)`, and part B's
// `z=0` diagonal against part A's `z=0` tile carried the LOW end, `(d,0,0)`.
// The high end at `z=0` is `(2,0.99609375,0)`, on part A's buried `x=2` edge
// whose rows read `i12 == 0` - so it had no output vertex, the coplanar pair's
// chord fell back onto part A's own rim, and `CollinearOverlapStretchPieces`
// (since deleted) then skipped the whole event because one of the winner's two
// faces already carried both stretch ends in a chord list. One solid, one
// configuration, two answers.
//
// WHAT DECIDES IT NOW: an in-plane row carries the end of its clip that NO
// OTHER PRODUCER NAMES - the CONSTRUCTED end, where the edge leaves the
// triangle across a named halfedge, rather than the end that is the row's own
// source vertex and already has an `i03` slot. `Kernel12`'s in-plane block in
// `src/boolean3.cpp` carries the argument. It matters because on a FLAT
// in-plane edge - a diagonal of one part's wall lying in another part's
// coplanar wall - `AppendRowDelivery` returns above the block that builds
// `InPlaneSecondEnd`, so the carried end is the only end of that clip that
// becomes an output vertex.
//
// RELATED, AND READ IT BEFORE TOUCHING THIS:
// `RemoveOverlaps3.DISABLED_AOneCoincidentGridAxisDoesNotLoseAnInPlaneSegment
// End` is the same class with ONE coincident grid axis instead of two, and
// `RemoveOverlaps3.AOneAxisOffsetOfTheExactGridPairIsACollinearCreasePair`
// walks the same one-axis offset over a ladder of `r`.
//
// WHAT IS DELIBERATELY NOT ASSERTED: any structural relationship BETWEEN the
// two arms. Under 8.858045 a different-but-valid solid within tolerance on
// volume is an acceptable output under rotation or renumbering, and structural
// properties need not match. The bar is: an answer exists, the volume is within
// tolerance of an independently computed truth, and the topology is valid.
//
// *** THE SAME-FACING COINCIDENT SHEET IS NOT THE FIELD THAT SEPARATES THESE
// *** TWO ARMS. `cru-claude-winding` measured that, 2026-08-23, and the two
// tests at the bottom of this file record it. Move the SAME two cubes by the
// SAME magnitude on TWO axes and the pose still carries a same-facing
// coincident sheet - `HasCoplanarOverlap(kSame)` is 1 - and it RESOLVES at
// symmetric difference exactly 0. So the paragraph above naming
// `FindCoplanarFusion`'s (since deleted) missing rank describes something real
// and NOT the cause: the assembly already handles two partially overlapping
// coincident same-facing sheets, by merging them into one coplanar polygon and
// retessellating, and it never has to answer which sheet survives.
//
// WHAT DOES SEPARATE THEM, measured over a fifteen-pose constructed ladder
// with a base-library control (`cru-claude-winding-notebook.md`): a pair of
// exactly COLLINEAR source edges from the two different parts, OVERLAPPING in
// positive length, where BOTH are a real CREASE - their own two faces are not
// coplanar. The one-axis arm carries FOUR such pairs and the two-axis and
// diagonal arms carry NONE, and across the ladder that count is 0 on every
// pose that resolves and positive on every pose that does not. The keyed
// edge-edge producer emits ZERO events on every failing arm, which is its
// contract rather than a defect: `EdgePairEvent` is "one POINT incidence
// between two physical source edges" and a collinear overlap is a SEGMENT.
#include <array>
#include <cstdint>
#include <memory>
#include <string>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::vec3;
namespace la = linalg;

/// `2 * scale` is the cube's edge, so every coordinate below is an integer
/// over `scale` and both truths are exact in binary64.
constexpr int64_t kScale = 256;
/// `d = 257/256 = 1 + 2^-8`, the offset both arms use.
constexpr int64_t kOffsetNumerator = 257;

double Offset() {
  return static_cast<double>(kOffsetNumerator) / static_cast<double>(kScale);
}

b3pose::Pose CubePairAt(vec3 offset) {
  const Manifold cube = b3pose::ExactGridCube(1);
  return b3pose::Pose{"twocubes",
                      {{cube, false}, {cube.Translate(offset), false}}};
}

Manifold Wrap(const Impl& in) {
  return Manifold::FromImpl(std::make_shared<Impl>(in));
}

/// THE WHOLE BAR IN ONE PLACE, so the two arms are graded by the same three
/// conjuncts and neither can be graded on something the other is not.
///
/// `truthVolume` is computed by the CALLER from integer numerators and is
/// cross-checked here against `b3pose::TruthSolid`, which is the shipped
/// library boolean over the same two parts. Two independent truths: if they
/// ever disagree, the arithmetic in this file is wrong and not the operator.
void ExpectMeetsTheBar(const b3pose::Pose& pose, double truthVolume) {
  const Impl in = b3pose::PoseInput(pose);
  const Manifold truth = b3pose::TruthSolid(pose);
  ASSERT_NEAR(truth.Volume(), truthVolume, 1e-9)
      << "the two independent truths disagree - fix this file, not the "
         "operator";

  bool resolved = false;
  Impl out = in;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });

  // (1) AN ANSWER EXISTS. Republishing the input IS "no answer at all".
  EXPECT_TRUE(resolved) << "no answer: " << raised;
  // (2) VALID TOPOLOGY, asked of the RAW output before anything tidies it -
  // the finish line is valid output WITHOUT a cleanup pass.
  EXPECT_TRUE(out.IsManifold());
  EXPECT_TRUE(out.Is2Manifold());
  // (3) THE VOLUME, against both truths. The symmetric difference is the
  // reading that matters (`b3pose::SymmetricDifferenceVolume`): a volume can
  // match to the last bit while the solid covers different points.
  const Manifold answer = Wrap(out);
  EXPECT_NEAR(answer.Volume(), truthVolume, 1e-9);
  EXPECT_NEAR(b3pose::SymmetricDifferenceVolume(answer, truth), 0.0, 1e-9);
}
}  // namespace

// THE WITNESS. Offset `(d, 0, 0)`: four walls of one cube land in exactly the
// planes of four walls of the other, same-facing, partially overlapping.
//
// TRUTH, from the boxes' own integers: two `[0, 2]^3` cubes, the second moved
// `257/256` along `x`, so they overlap in a slab of thickness `2 - 257/256 =
// 255/256` and full `2 x 2` cross-section. The union is
// `16 - 4 * 255/256 = 769/64 = 12.015625`, exactly representable.
//
// *** KNOWN RED. *** See the file header for what is wrong and what to do when
// it goes green.
TEST(TwoCubesOneAxis, TheOneAxisOffsetPairMeetsTheBar) {
  EXPECT_EQ(2 * kScale - kOffsetNumerator, 255);
  const double truthVolume =
      static_cast<double>(16 * kScale - 4 * (2 * kScale - kOffsetNumerator)) /
      static_cast<double>(kScale);
  EXPECT_EQ(truthVolume, 12.015625);
  ExpectMeetsTheBar(CubePairAt(vec3(Offset(), 0.0, 0.0)), truthVolume);
}

// THE CONTROL. The SAME two cubes at the SAME offset magnitude, moved
// DIAGONALLY instead. No plane of one cube lies in a plane of the other, the
// twelve crossings are all ordinary transversal ones, and it resolves.
//
// TRUTH: `16 - (255/256)^3 = 251854081/16777216`, exactly representable.
//
// IT IS NOT A DUPLICATE OF THE ARM ABOVE AND IT IS NOT DECORATION. It is the
// thing that makes the witness a witness: it holds the two cubes, the offset
// magnitude, the tessellation, the vertex count and the face count fixed, and
// varies ONLY the offset direction. If this ever goes red the pair has stopped
// separating one variable and the witness above proves nothing.
TEST(TwoCubesOneAxis, TheDiagonalOffsetOfTheSameTwoCubesMeetsTheBar) {
  const int64_t gap = 2 * kScale - kOffsetNumerator;
  const double truthVolume =
      static_cast<double>(16 * kScale * kScale * kScale - gap * gap * gap) /
      static_cast<double>(kScale * kScale * kScale);
  EXPECT_EQ(truthVolume, 15.011673033237457275390625);
  const double d = Offset();
  ExpectMeetsTheBar(CubePairAt(vec3(d, d, d)), truthVolume);
}

// THE DISTINGUISHING FIELD, TAKING TWO VALUES - a fact about the two INPUTS,
// not about either output, and not a structural comparison of the two answers.
//
// It exists because a fixture that is uniformly degenerate in the field that
// separates its arms passes every test while its defect class is live
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]). Here the field is
// whether the input carries a SAME-FACING coincident sheet at all, and it reads
// 1 on the witness and 0 on the control. `kOpposite` reads 0 on both: there is
// no anti-parallel contact anywhere in either arm, which is exactly why the
// existing fuse cannot reach the witness.
TEST(TwoCubesOneAxis, OnlyTheOneAxisArmCarriesASameFacingCoincidentSheet) {
  const double d = Offset();
  const Impl oneAxis = b3pose::PoseInput(CubePairAt(vec3(d, 0.0, 0.0)));
  const Impl diagonal = b3pose::PoseInput(CubePairAt(vec3(d, d, d)));

  // Same two cubes, same size, same tessellation - only the direction moved.
  EXPECT_EQ(oneAxis.NumTri(), 24u);
  EXPECT_EQ(diagonal.NumTri(), 24u);
  EXPECT_EQ(oneAxis.NumVert(), diagonal.NumVert());

  EXPECT_TRUE(
      manifold::HasCoplanarOverlap(oneAxis, manifold::SheetFacing::kSame));
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(diagonal, manifold::SheetFacing::kSame));
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(oneAxis, manifold::SheetFacing::kOpposite));
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(diagonal, manifold::SheetFacing::kOpposite));
}

namespace {
/// A face's own unnormalized normal from its SOURCE corners in stored winding -
/// never `faceNormal_`, which is rounded and can be overwritten by
/// `SetNormalsAndCoplanar`. Only the ZERO of a cross product of two of these is
/// read below, so no magnitude claim is made.
vec3 FaceCross(const Impl& in, size_t tri) {
  const vec3& a = in.vertPos_[in.halfedge_.Start(3 * tri)];
  return la::cross(in.vertPos_[in.halfedge_.Start(3 * tri + 1)] - a,
                   in.vertPos_[in.halfedge_.Start(3 * tri + 2)] - a);
}

/// Is `h` a FLAT edge - its two faces exactly coplanar - rather than a crease?
/// An internal tessellation edge of a flat wall is flat; an edge of the solid
/// where the surface bends is not.
bool FlatEdge(const Impl& in, size_t h) {
  return la::cross(FaceCross(in, h / 3),
                   FaceCross(in, in.halfedge_.Pair(h) / 3)) == vec3(0.0);
}

/// How many pairs of forward source halfedges are EXACTLY COLLINEAR and OVERLAP
/// in positive length, with BOTH of them a crease.
///
/// Exhaustive over the twenty-four faces of these inputs, which is why no
/// broadphase is involved and none is wanted - this is a fixture, not a
/// producer. Every comparison is an exact binary64 zero on a cross product of
/// source coordinates or an ordinary comparison of dot products along one
/// edge's own direction: no tolerance, no band, no chart.
int CollinearOverlappingCreasePairs(const Impl& in) {
  int count = 0;
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    if (!in.halfedge_.IsForward(h)) continue;
    for (size_t g = h + 1; g < in.halfedge_.size(); ++g) {
      if (!in.halfedge_.IsForward(g)) continue;
      const vec3& a0 = in.vertPos_[in.halfedge_.Start(h)];
      const vec3& a1 = in.vertPos_[in.halfedge_.End(h)];
      const vec3& b0 = in.vertPos_[in.halfedge_.Start(g)];
      const vec3& b1 = in.vertPos_[in.halfedge_.End(g)];
      const vec3 d = a1 - a0;
      // Parallel directions AND one shared point puts both segments on ONE
      // line. Two exact cross products, both against the zero vector.
      if (la::cross(d, b1 - b0) != vec3(0.0)) continue;
      if (la::cross(d, b0 - a0) != vec3(0.0)) continue;
      const double lb0 = la::dot(d, b0 - a0);
      const double lb1 = la::dot(d, b1 - a0);
      const double lo = std::max(0.0, std::min(lb0, lb1));
      const double hi = std::min(la::dot(d, d), std::max(lb0, lb1));
      if (!(hi > lo)) continue;  // a shared endpoint alone is not an overlap
      if (FlatEdge(in, h) || FlatEdge(in, g)) continue;
      ++count;
    }
  }
  return count;
}
}  // namespace

// THE FIELD THAT SEPARATES THE ARMS, TAKING TWO VALUES - and it is a fact about
// the INPUTS, like the coincident-sheet test above and unlike a comparison of
// the two outputs.
//
// Four collinear overlapping crease pairs on the one-axis arm, zero on the
// diagonal one. They are the four edges of the union box that each carry a rim
// edge from BOTH cubes: moving on ONE axis leaves the two cubes' extents equal
// on the other two, so each of the four `y, z` corner lines carries one edge
// from each part, overlapping over the shared slab.
//
// AND THE KEYED EDGE-EDGE PRODUCER SAYS NOTHING ABOUT THEM, WHICH IS ITS
// CONTRACT. `EdgePairEvent` (boolean3.h) is "one POINT incidence between two
// physical source edges"; a collinear overlap is a SEGMENT incidence and there
// is no producer for it, so nothing splits either edge at the other's endpoint
// and nothing decides which of the two owns the shared stretch.
TEST(TwoCubesOneAxis, TheOneAxisArmCarriesFourCollinearOverlappingCreasePairs) {
  const double d = Offset();
  const Impl oneAxis = b3pose::PoseInput(CubePairAt(vec3(d, 0.0, 0.0)));
  const Impl diagonal = b3pose::PoseInput(CubePairAt(vec3(d, d, d)));

  EXPECT_EQ(CollinearOverlappingCreasePairs(oneAxis), 4);
  EXPECT_EQ(CollinearOverlappingCreasePairs(diagonal), 0);

  EXPECT_TRUE(manifold::SelfIntersect12(oneAxis).edgePair.empty());
}

// THE CONTROL THAT TAKES THE COINCIDENT SHEET OUT OF THE EXPLANATION. The same
// two cubes at the same offset magnitude on TWO axes: still a same-facing
// coincident sheet, still a partial overlap of two coplanar walls, no collinear
// overlapping crease pair - and it MEETS THE BAR.
//
// TRUTH, from the boxes' own integers: the overlap is a square prism
// `(2 - 257/256)^2 * 2 = 2 * 255^2 / 256^2`, so the union is
// `(16 * 256^2 - 2 * 255^2) / 256^2 = 918526 / 65536`, exactly representable.
//
// IT IS THE ARM A REFUTED REPAIR BROKE. `cru-claude-winding` made the rank
// reach `LabelSides`' two-sided winding, which is right by the
// outward-displacement convention and cost 303 of 2,676 ledger poses with zero
// gains - and the class it broke is exactly this one, because supplying the
// outranking sheet's corner puts a vertex in the middle of a flat face that the
// coplanar merge does not cut there. Held at
// `.claude/lane-reports/cru-claude-winding-rank-into-the-two-sided-winding.patch`.
TEST(TwoCubesOneAxis, TheSameCubesOffsetOnTwoAxesStillCoincideAndMeetTheBar) {
  const double d = Offset();
  const b3pose::Pose pose = CubePairAt(vec3(d, d, 0.0));
  const Impl in = b3pose::PoseInput(pose);

  EXPECT_TRUE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame));
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite));
  EXPECT_EQ(CollinearOverlappingCreasePairs(in), 0);
  // THE SECOND VALUE OF THE EVENT FIELD, so the assertion in the test above is
  // not a degenerate one: here the two parts' rims meet at POINTS and the keyed
  // producer names them, which is exactly what it cannot do for a collinear
  // overlap ([[a-degenerate-fixture-cannot-see-its-defect-class]]).
  EXPECT_FALSE(manifold::SelfIntersect12(in).edgePair.empty());

  const double truthVolume =
      static_cast<double>(16 * kScale * kScale -
                          2 * (2 * kScale - kOffsetNumerator) *
                              (2 * kScale - kOffsetNumerator)) /
      static_cast<double>(kScale * kScale);
  EXPECT_EQ(truthVolume, 14.015594482421875);
  ExpectMeetsTheBar(pose, truthVolume);
}

// THE COUNT BEHIND THE ONE-BIT RECEIPT, AND THIS TEST IS DEBUG-ONLY (see
// lane-preamble 8.859). The WHOLE `TEST` macro is inside
// `#if defined(MANIFOLD_DEBUG)`, not just its body, so in Release the test does
// not exist: a filter naming it matches nothing and gtest prints
// `Running 0 tests` with a `did not match any test` WARNING - which is louder
// than the `PASSED 0 tests` plus `SKIPPED` line that a `GTEST_SKIP` body gives,
// and is why the macro is guarded rather than the body. **Grade it in a Debug
// build.** The readout it reads does not exist in Release either
// (`OpenFaceBagCount` and `RemoveOverlaps3D`'s `openBags` parameter are both
// inside `#ifdef MANIFOLD_DEBUG`), so a Release-only verification of this
// landing grades nothing about the bag count.
//
// WHY IT EXISTS. What the witness failed on last was
// `kFaceBagsCloseIntoCycles`, and that assertion is a BOOL: eleven open faces
// and one open face publish the identical receipt, the identical volume and
// the identical ledger row. Three lanes in a row moved that number - fifteen
// slot failures to four to zero, then eleven bags to eight to two - and every
// one of those moves was graded by a private probe that died with its
// worktree ([[a-fixture-that-proves-something-must-be-committed]]).
// `OpenFaceBagCount` (`remove_overlaps3.h`) is the same loop the assertion
// already runs, told not to stop at its first failure, and this is the thing
// that reads it.
//
// *** THE PIN WAS TWO AND IS NOW ZERO, MOVED DELIBERATELY ON THE RED. *** Two
// was where `cru-claude-emit` left the witness; `cru-claude-clipend` made an
// in-plane row carry the end of its clip that no other producer names and both
// bags closed. **Zero is now a real bar and not a snapshot** - a rise means an
// arm opened a bag that was closed. Move it again only with a red in hand and
// say which change did it; a pin whose repair is invisible is not a pin.
//
// WHAT THIS DOES NOT SAY. Not that the solid is right: a closed bag per face
// is the assembly's own well-formedness and says nothing about volume, genus
// or which faces were retained. `TheOneAxisOffsetPairMeetsTheBar` above is the
// grade; this is the instrument that could tell two lanes apart while that one
// was red either way, and it is what retires the obligation `cru-claude-emit`
// named when it said no committed readout exposes face bags.
#if defined(MANIFOLD_DEBUG)
TEST(TwoCubesOneAxis, TheOneAxisArmClosesEveryFaceBag) {
  const double d = Offset();

  manifold::OpenFaceBagCount bags;
  bool resolved = false;
  const Impl in = b3pose::PoseInput(CubePairAt(vec3(d, 0.0, 0.0)));
  const std::string raised = b3pose::RunCatchingAssertion([&] {
    manifold::RemoveOverlaps3D(in, nullptr, &resolved, nullptr, &bags);
  });

  // NOT COMPUTED IS A REACHABLE ANSWER and it is not this pose's, so it is
  // asserted rather than assumed: without this the `EXPECT_EQ` below would
  // read a `std::nullopt` as a dereference rather than as a failure.
  ASSERT_TRUE(bags.has_value())
      << "no assembly ran, so the count is NOT COMPUTED: " << raised;
  EXPECT_EQ(*bags, 0) << "the open-bag count moved - re-pin it here and say "
                         "which change did it";
  EXPECT_TRUE(resolved) << raised;

  // THE SECOND VALUE OF THE DISTINGUISHED FIELD, in the same test, because a
  // readout that reads the same on every input cannot report anything
  // ([[a-degenerate-fixture-cannot-see-its-defect-class]]). The diagonal arm
  // resolves, so its bags close, and the count is 0 rather than absent.
  manifold::OpenFaceBagCount diagonalBags;
  bool diagonalResolved = false;
  const Impl diagonal = b3pose::PoseInput(CubePairAt(vec3(d, d, d)));
  manifold::RemoveOverlaps3D(diagonal, nullptr, &diagonalResolved, nullptr,
                             &diagonalBags);
  ASSERT_TRUE(diagonalBags.has_value());
  EXPECT_EQ(*diagonalBags, 0);
  EXPECT_TRUE(diagonalResolved);
}
#endif
