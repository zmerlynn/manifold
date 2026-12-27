// Copyright 2020 The Manifold Authors.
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

#pragma once

#include <climits>
#include <memory>

#include "execution_impl.h"
#include "impl.h"

#ifdef MANIFOLD_DEBUG
#define PRINT(msg) \
  if (ManifoldParams().verbose >= 2) std::cout << msg << std::endl;
#else
#define PRINT(msg)
#endif

/**
 * The notation in these files is abbreviated due to the complexity of the
 * functions involved. The key is that the input manifolds are P and Q, while
 * the output is R, and these letters in both upper and lower case refer to
 * these objects. Operations are based on dimensionality: vert: 0, edge: 1,
 * face: 2, solid: 3. X denotes a winding-number type quantity from the source
 * paper of this algorithm, while S is closely related but includes only the
 * subset of X values which "shadow" (are on the correct side of).
 *
 * Nearly everything here are sparse arrays, where for instance each pair in
 * p2q1 refers to a face index of P interacting with a halfedge index of Q.
 * Adjacent arrays like x21 refer to the values of X corresponding to each
 * sparse index pair.
 *
 * Note many functions are designed to work symmetrically, for instance for both
 * p2q1 and p1q2. Inside of these functions P and Q are marked as though the
 * function is forwards, but it may include a Boolean "reverse" that indicates P
 * and Q have been swapped.
 */

namespace manifold {
/** @ingroup Private */

/// One point incidence between two physical source edges. `edges` is the
/// sorted pair of representative halfedges, where a physical edge is named by
/// `min(h, Pair(h))`. Unlike an ordinary edge-face row, this identity survives
/// when the surrounding projected crossing count is zero.
///
/// A POINT, AND ONLY A POINT. Two source edges can also meet in a SEGMENT, by
/// being exactly collinear and overlapping. That is a different question, not
/// a second position here. (Its record, `EdgeOverlapEvent`, is deleted with
/// its only consumers, the boundary substitution and the collinear-edge rank.)
///
/// NOTHING PRODUCES ONE ANY MORE (2026-10-21). The producer was a receipt block
/// inside the one-operand `Kernel12` that re-ran `Kernel11` in four spellings
/// and an axis-aligned chart under the retired exact tie policy
/// (`ConstructEdgeEdgePoint`, deleted with it). Owner ruling: upstream's tie
/// mechanism is the mechanism for every kernel, and that kernel is upstream's
/// again. So `Intersections::edgePair` and `ordinaryEdgePair` are always EMPTY,
/// and every reader of them is unreached until someone decides what replaces
/// them.
struct EdgePairEvent {
  std::array<int, 2> edges;
  vec3 pos;
  /// Bit 0 means `edges[0]` produced the meet through an incident face of
  /// `edges[1]`. Bit 1 means the reciprocal producer did the same.
  unsigned char producerMask = 0;
};

/// The endpoint-order-invariant coplanarity zero already used by the graze
/// theorem in boolean_result.cpp. Exposed so the one-operand producer can use
/// that same admission rule rather than introduce a second numeric authority.
double SourceLinesCoplanar(const vec3& a, const vec3& b, const vec3& c,
                           const vec3& d);

// In forward mode, stores the intersections of edges of P with faces of Q.
// In reverse mode, stores the intersections of faces of P with edges of Q.
// In reverse, p1q2 -> p2q1, x12 -> x21, v12 -> v21.
struct Intersections {
  Vec<std::array<int, 2>> p1q2;
  Vec<int> x12;
  Vec<vec3> v12;
  /// ONE-OPERAND ONLY, one entry per row and empty otherwise: 1 where a
  /// comparison deciding this row was a tie the move's vertex order left DEAD
  /// (two vertices at one position decide it, or a degeneracy it does not
  /// reach), so the kernel abstained there and a consumer may decide the row
  /// by its own rule. 0 where every tie in it was decided by the order.
  Vec<char> abstained;
  /// Producer-certified physical edge pairs whose reciprocal ordinary rows
  /// name one point. The downstream adapter consumes these keys only after
  /// ordinary edge-plane reconciliation has chosen its positions.
  Vec<std::array<int, 2>> ordinaryEdgePair;
  Vec<EdgePairEvent> edgePair;
};

/// The PARTS of one mesh as its one move takes them (`Moved::Self` in
/// boolean3.cpp): the connected components of the halfedge graph, each a
/// rank `0 .. count - 1`. A part's rank orders it by its smallest vertex
/// POSITION (x, then y, then z, then vertex index). A renumbering of the same
/// solid ranks the parts alike EXCEPT where two parts share their smallest
/// vertex position (two exactly coincident shells, say): there the vertex
/// INDEX breaks the tie, and a renumbering can swap their two ranks. Rank 0
/// moves as upstream's `Q`, rank `count - 1` as `P` expanding, so a higher rank
/// is the OUTER of two same-facing coincident sheets of two parts.
///
/// It also carries the move's VERTEX ORDER, `positionRank`: per vertex, the
/// dense rank of its POSITION in (x, y, z) order by value, vertices at one
/// position sharing one rank. No index reaches it, so a renumbering of the
/// same solid gives every vertex the same value. `Moved::Self` carries it, and
/// where the first move leaves an exact tie the lowest-ranked vertex that
/// enters the comparison decides it (see there).
struct SelfParts {
  /// Per vertex, the rank of its part.
  std::vector<int> rank;
  int count = 0;
  /// Per vertex, the dense rank of its position.
  std::vector<int> positionRank;
};
SelfParts SelfMoveParts(const Manifold::Impl& in);

/// UPSTREAM'S `Winding03_` COUNT, ASKED OF ONE PART. The winding number of
/// part `part`'s surface at vertex `vert`, under the one-mesh move
/// (`Moved::Self`): `Kernel02` with the same kernel, move and sign as
/// `LabelSides`' anchor query, summed over the faces of that part the
/// vertex's vertical query box meets. Each call is one collider query.
///
/// The walk in `RemoveOverlaps3D` asks it once per tied run whose records all
/// pierce one other part, so it holds the move rather than rebuilding it.
class SelfPartWinding {
 public:
  SelfPartWinding(const Manifold::Impl& in, const SelfParts& parts);
  ~SelfPartWinding();
  int operator()(int vert, int part) const;

 private:
  struct State;
  std::unique_ptr<State> state_;
};

// The one-operand crossing list: where one mesh's own edges cut its own faces,
// both indices in that mesh's single index space. Implemented in boolean3.cpp
// as `Intersect12_` under a self pair policy - see the definition.
Intersections SelfIntersect12(const Manifold::Impl& in,
                              ExecutionContext::Impl* ctx = nullptr);

/// The two ends of `edge ^ triangle(face)` when `edge` lies in `face`'s plane,
/// named STRUCTURALLY rather than by position.
///
/// An in-plane row's meet is a SEGMENT, not a point - `line(edge)`
/// lies in `plane(face)`, so the row's `{halfedge, face}` key names a
/// two-ended object and the crossing list can carry only one end of it.
///
/// End 0 is the low end along `edge`, end 1 the high one. Exactly one of
/// `vert` and `crossed` is set per end: `vert` when the end is an ENDPOINT of
/// `edge` lying inside the triangle (its position is COPIED from the source,
/// never constructed), `crossed` when `edge` leaves the triangle across that
/// halfedge of `face`.
///
/// `alongHalfedge` SEPARATES A RUN ALONG THE TRIANGLE'S OWN BOUNDARY FROM A
/// RUN THROUGH ITS INTERIOR, and `ok` alone cannot: a clip has positive length
/// either way. It is the halfedge of `face` that `edge` is COLLINEAR with, or
/// `-1`; collinearity is the same degree-4 orientation value the clip is
/// already computing, taken against exact zero at BOTH endpoints. The triangle
/// lies on one side of that line, so such a clip meets the OPEN triangle
/// nowhere - the edge slides along the rim and never runs onto the sheet.
///
/// IT NAMES THE HALFEDGE RATHER THAN ANSWERING YES OR NO because the FUSE
/// needs it: when a coincident partner dies, the surviving face on the
/// partner's side of the chord is the one across THAT halfedge, and no other
/// value in this struct says which it is. `AlongRim()` is the old boolean.
/// Its first consumers, the coplanar fuse and `WindingStepAlongSourceEdge`'s
/// in-plane arm, are deleted. `AlongRim()` is still read by the walk's in-plane
/// bound and by `InPlaneChordBoundsTheOutput` (`boolean_result.cpp`).
///
/// `corner[e]` IS THE CERTIFICATE `InPlaneMeet` ALREADY COMPUTES AT A CUT END,
/// KEPT RATHER THAN DISCARDED (`cru-claude-bitcheck`). Where the end was cut at
/// `crossed[e]` and one corner `C` of that halfedge reads the exact-zero
/// orientation `det(b - a, C - a, nf) == 0.0` - `C` on the edge's own line -
/// the end IS `C`, its `pos` is a COPY of `vertPos_[C]`, and `corner[e]` is
/// `C`; otherwise -1. It is the STRUCTURAL answer to "which stored vertex is
/// this cut end", the question every consumer used to answer by comparing
/// `pos[e]`'s bits with a stored vertex - which also says yes to an
/// UNCERTIFIED end `a + t * (b - a)` that merely ROUNDED onto a corner's bits.
/// `vert[e]` and `crossed[e]` keep their meanings unchanged; `SourceVertex(e)`
/// gives the one stored vertex an end is, of either kind, or -1.
struct InPlaneSegment {
  bool ok = false;
  int alongHalfedge = -1;
  int vert[2] = {-1, -1};
  int crossed[2] = {-1, -1};
  int corner[2] = {-1, -1};
  vec3 pos[2] = {};

  bool AlongRim() const { return alongHalfedge >= 0; }
  int SourceVertex(int e) const { return vert[e] >= 0 ? vert[e] : corner[e]; }
};

/// Clip `edge` to `triangle(face)` inside their shared plane. `ok` is true
/// exactly when the clip has POSITIVE LENGTH.
///
/// DEFINED in boolean_result.cpp, beside the rest of the in-plane machinery
/// that reads it, and DECLARED here because `SelfIntersect12`'s producer is the
/// other consumer: `ok` IS THE EXISTENCE CRITERION for an in-plane crossing
/// (`Kernel12`, boolean3.cpp). The crossing COUNT cannot be that criterion,
/// because it is computed entirely in the `+z`-ray chart and a face whose plane
/// contains the `z` direction casts no shadow there - so the count answers 0 at
/// a coincident contact in such a plane however the pair was admitted, and the
/// crossing list was FRAME DEPENDENT at exactly that configuration. The clip
/// reads no chart.
///
/// SOURCE COORDINATES ONLY, and a fixed number of binary64 operations. Its
/// limits, its corner-order dependence and the measurements behind both are at
/// the definition; read them before treating a clip verdict as exact.
InPlaneSegment InPlaneMeet(const Manifold::Impl& in, int edge, int face);

/// Are the two faces sharing halfedge `he` EXACTLY COPLANAR AND SAME-FACING -
/// one flat sheet - rather than a crease where the surface folds?
///
/// DEFINED in boolean_result.cpp beside the in-plane machinery that reads it,
/// and DECLARED here for `Kernel12` (boolean3.cpp), which needs it to scope the
/// end an in-plane row carries. That scope is not a preference: an in-plane
/// row's clip has two ends and the crossing list holds one point, and on a
/// CREASE edge `AppendRowDelivery` builds an `InPlaneSecondEnd` for the other
/// one, so neither end is lost whichever is carried. On a FLAT edge that
/// function returns above the block that builds it - a diagonal of one part's
/// wall lying in another part's coplanar wall is exactly that case - so the
/// carried end is the ONLY end of that clip that becomes an output vertex.
///
/// Two exact binary64 signs on source coordinates: the two faces' unnormalized
/// normals must point the same way (a fold is a zero-thickness fin whose shared
/// halfedge IS a crease), and the far face must lie in the near one's plane. A
/// degenerate face has no plane and answers FALSE, which leaves every caller on
/// its previous arm.
bool HalfedgeIsFlat(const Manifold::Impl& in, int he);

/// Is end `end` of `seg` a SOURCE VERTEX of the mesh, rather than a point the
/// crossing row on `edge` is the only producer of?
///
/// DEFINED in boolean_result.cpp beside `InPlaneMeet`, whose own determinant it
/// re-uses with the two segments exchanged. Its shipped reader is the
/// intermediate oracle in `RemoveOverlaps3D` (a flat in-plane clip with one
/// constructed end carries that end); tests read it too. A source vertex
/// already reaches the output through `i03` and `vP2R`; a constructed end does
/// not, and no other key in the crossing list names it. The rule and the
/// reason no constructed value is compared are at the definition.
bool InPlaneClipEndIsSourceVertex(const Manifold::Impl& in, int edge,
                                  const InPlaneSegment& seg, int end);

/// The facing branch of an exactly coincident, not-separated contact.
enum class CoplanarContactFacing { kAntiParallel, kSameFacing };

/// Is the face on `he`'s OWN side of its edge in an exactly coincident,
/// NOT-SEPARATED contact with `face` in the requested facing branch
/// (`COPLANAR-REPRESENT-DESIGN.md` 2.6 and 2.7)?
///
/// It is `CoplanarContactAdmission`'s own predicate - the one that decides
/// whether the candidate pair is admitted at all - asked about ONE of the
/// edge's two faces rather than about the pair. Defined in boolean3.cpp beside
/// that rule, and declared here for `RemoveOverlaps3D`'s anti-facing contact
/// mask (boolean_result.cpp), which needs the FACE: an edge can be shared by a
/// face that overlaps `face` and by one that merely abuts it along that edge,
/// and only the first is a contact.
bool CoplanarContactFace(
    const Manifold::Impl& in, int he, int face,
    CoplanarContactFacing facing = CoplanarContactFacing::kAntiParallel);

// The two-sided winding label for every source vertex of `in`: `wMinus[v]` is
// the winding of the whole mesh just inside the sheet `v` sits on.
//
// IT TAKES THE CROSSING LIST BECAUSE IT PROPAGATES ALONG IT. One structural
// label is computed per connected component and carried to that component's
// other vertices by the crossing signs in `edgeStep` - the same step the
// driver's edge walk already takes. `selfX` must be `SelfIntersect12(in)` for
// the SAME mesh; an empty list is not a shorthand for "no crossings unknown",
// it is the assertion that this mesh does not cross itself, and passing one
// for a mesh that does gives a constant label per component. That lives here
// rather than on `Manifold::Impl` because `Intersections` is this header's
// type and the label is one step of this file's cascade.
//
// `edgeStep` IS NOT `selfX.x12`, AND THE DIFFERENCE IS THE WHOLE POINT: it is
// the WINDING STEP each row contributes along its source edge, one entry per
// row, in `x12`'s own sign convention. They differ exactly on a row whose
// source edge lies IN the pierced face's plane, where `x12` is a chord
// orientation rather than a crossing count (`WindingStepAlongSourceEdge`,
// boolean_result.cpp). Passing it rather than reading `selfX.x12` here is what
// keeps ONE answer to "the winding steps here" for this function and for the
// driver's own walk.
// THE PER-FACE LABEL'S ABSTAIN VALUE, AND THERE ARE TWO CAUSES.
//  1. A face whose interior sample lies exactly in the plane of ANOTHER SHEET,
//     inside that sheet's shadow, has no well posed ray count - the sample is
//     on two sheets and its minus side is not one cell.
//  2. A face whose own cross product is EXACTLY the zero vector has no two
//     sides at all, so there is no `wMinus` for it to have. Without this arm
//     the chart factor is zero, the own-face term vanishes, and the label
//     silently reports the AMBIENT winding at the centroid instead.
// In both the producer says nothing and the consumer keeps today's per-vertex
// answer. It is not a decline; see the block comment above `LabelSides` in
// boolean3.cpp.
//
// *** CAUSE 1 SAYS ANOTHER SHEET, AND MY OWN EXACT DUPLICATE IS NOT ANOTHER
// SHEET. *** `m` faces on exactly the same three corners with the same facing
// are ONE sheet of multiplicity `m`, on one point set, with one inside and one
// outside - so the sample's minus side IS one cell and the count is well posed.
// The winding just inside such a shell is `m * w`, never 1 for `m == 2`. This
// used to be decided by a rounded dot compared exactly to zero, which fired on
// axis-aligned stacks (withholding a number that exists) and missed on tilted
// ones (publishing the same class's answer by a different mechanism). It is now
// decided by `coincidentRep` below, exactly, and cause 1 is scoped to a face
// the partition says is NOT my duplicate.
constexpr int kFaceLabelAbstain = INT_MIN;

// AND THE ABSENCE OF THIS VALUE IS NOT A CERTIFICATE, WHICH IS STILL TRUE FOR
// THE SHEETS THE PARTITION DOES NOT COVER. The first cause is DETECTED by a
// test narrower than the property it names: a face whose plane the sample's
// chart ray LIES IN never enters the line profile the detector walks, so a
// sample can lie exactly on another sheet and still get a number. Measured on
// `cop.tee.through.z` and on a plain transversal cross with no coplanar contact
// at all; see the block comment above `LabelSides` in boolean3.cpp and the
// `BothEnds` fixtures it names. Two cases ARE certified, because they are
// answered structurally rather than detected geometrically: my exact duplicate
// (never sets me aside) and a face on my three positions that is not my
// duplicate (always does, when `samePositionRep` below is passed).
//
// THE RANGE THAT IS SOUND IS THE UNCUT FACES. A face carrying the gap is one
// the arrangement cut, because the sample is interior to it and lies on another
// face. Read `faceWMinus` on an uncut face and it is a measurement; read it on
// a cut face and it may be a number where none exists. A held per-dart consumer
// did the latter and was refuted at 0 gains and 327 ledger rows.

// `faceWMinus`, when non-null, is filled with ONE LABEL PER SOURCE FACE - the
// same `wMinus` quantity, asked at a point in the face's relative interior
// instead of at a source vertex. See the block comment directly above
// `LabelSides`' definition in boolean3.cpp for the decomposition, the sample
// point and the tie convention. Left empty when the caller passes nullptr.
//
// THE SHIPPED TWO-OPERAND BOOLEAN NEVER ASKS FOR IT: `Boolean3::Result` does
// not call `LabelSides` at all, so the default argument keeps the whole pass
// out of that path.
// `coincidentRep`, when non-null, is the EXACT-COINCIDENCE PARTITION of the
// source faces - one representative index per face, equal for two faces exactly
// when they are in one part (`SelfMoveParts`) and carry the same three corner
// positions in the same cyclic order. `RemoveOverlaps3D` passes
// `CoincidentSheetGroups(in, parts).representative`, which it has already built
// once and hands to two other consumers. Nothing here sorts, and a caller with
// no partition to hand passes nothing.
//
// WHAT IT DECIDES, AND WHY IT IS AN AUTHORITY RATHER THAN A HINT. It answers
// "is that face my own duplicate" at the four sites inside this function that
// mark a face blind (three by a rounded dot, one by position equality through
// `samePositionRep`), and it REPLACES the rounded dot product there rather than
// filtering it: a member of my own group never blinds me whatever the dot says,
// and the dot still decides alone for every face that is not my duplicate. A
// duplicate cannot make my sample ill-posed, because it is not a second sheet -
// see `kFaceLabelAbstain` above. Integer equality on indices keyed by stored
// coordinates: no arithmetic, no epsilon, no band, no snapping, and no case on
// whether the coordinates are integer or dyadic.
//
// WHY THE PRODUCER AND NOT THE CONSUMER. The rounded dot is alignment-
// dependent, so a consumer-side narrowing ("if the label abstained and I am in
// a group, ignore the abstention") reaches only the half of the population that
// abstains at all - the axis-aligned half. The tilted half never abstains and
// would keep answering the same class by a different mechanism.
//
// NULL IS TODAY-MINUS-THE-REPAIR, EXACTLY. Every use is guarded on the pointer,
// so passing nothing reproduces the pre-repair behaviour on every input. That
// is a property of the code, not a measured claim.
// A SEVENTH PARAMETER, `sameFacingCover` (`cru-claude-stageorder`), carried
// a per-halfedge same-facing coverage built from in-plane rows. It is deleted:
// its only producer was the boundary substitution, which is deleted
// (`cru-claude-landmove`).
// `level` is the threshold the caller bounds, `{w >= level}`. It changes no
// measurement: the label is the winding number with 0 at infinity at every
// level. Its one reader is step 5's wedge projection, which prefers the wedge
// at exactly `level` because the consumers ask membership at that threshold
// (`Include`'s level, `shared.h`). The default is today's call.
//
// `startOffset` is the per-edge half of the label at a vertex where two of the
// mesh's own sheets cross, whose one label is not every edge's own
// (`CornerOffsets`, boolean_result.cpp). It is returned in the result, and the
// spanning tree and step 5 read it. Empty is today's call.
//
// `samePositionRep`, when non-null, is the same exact partition asked without
// its two conditions: one representative per face, equal for two faces exactly
// when they occupy the same three corner positions in ANY order and in ANY
// part (`CoincidentSheetGroups` with `FaceGrouping::kSamePositions`). A face
// sharing its three positions with a face that is not its own duplicate is SET
// ASIDE (`kFaceLabelAbstain`, cause 1): its sample lies on that face by
// construction. Owner ruling, 2026-11-08: this set-aside reaches across parts,
// and only this set-aside - the coincidence partition itself (`coincidentRep`)
// stays within one part. It needs `coincidentRep` to say which faces are my
// own duplicates; passing it without one is a `DEBUG_ASSERT`. Null is today's
// call. The rule is at its use in boolean3.cpp.
TwoSidedWinding LabelSides(
    const Manifold::Impl& in, const Intersections& selfX,
    VecView<const int> edgeStep, Vec<int>* faceWMinus = nullptr,
    const Vec<std::array<int, 2>>* edgePairStep = nullptr,
    const std::vector<int>* coincidentRep = nullptr, int level = 1,
    const std::vector<int>* samePositionRep = nullptr,
    Vec<int> startOffset = {});

// DOES `out` STILL ENCLOSE `in`'s OWN MATERIAL? The one question about this
// operator that is not about a DIFFERENCE - and IT HAS NO CALLER INSIDE THE
// OPERATOR. This is a predicate for TESTS to call.
//
// OWNER RULING, 2026-08-10, and it is the whole reason the signature looks like
// this: "`LosesInputMaterial` doesn't sound like a possible assertion to write.
// We jockey vertices too much for it to always hold true. I would consider just
// removing it from the operator but then adding it as a test we check, but with
// a tolerance that may be per test." It was a `DEBUG_ASSERT` at
// `RemoveOverlaps3D`'s publish point for one day and a `verbose >= 1`
// diagnostic for an hour; both are gone. `RemoveOverlaps3D`'s tail calls
// `RemoveDegenerates`, which collapses every edge shorter than the emitted
// mesh's own band, so containment was never an unconditional invariant of the
// operator and no narrowing rescues it as one.
//
// WHO CALLS IT NOW: `NoResolvedAnswerLosesTheInputsMaterial` over every
// resolved answer of the seven committed families, and
// `b3pose::OutputLosesInputMaterial` at both ledger writers plus the twin
// hunter. Each states its own tolerance.
//
// `tolerance` - HOW DEEP A LOST POINT HAS TO BE BEFORE THE CALLER WANTS TO
// HEAR ABOUT IT, in model units, and it is REQUIRED because there is no answer
// that is right for every caller. It states an INTENT - material within
// `tolerance` of the input's own boundary may legitimately vanish - and the
// paragraph after next says how far short of that intent the arithmetic falls.
// `0.0` means "this pair went through no decimation and I accept nothing",
// which is what a hand-built two-mesh unit test states. A caller grading the
// output of `RemoveOverlaps3D` states the band that operator's tail actually
// applied - `b3pose::MaterialBand`, below - and NOT a number of its own.
//
// IT IS A NUMBER READ OFF THE MESH, AND IT IS NOT A BOUND ON THE TAIL. The
// owner asked for "a tolerance that may be per test" and that is the whole of
// what this is. An earlier version of this paragraph called it a CERTIFIED
// OUTWARD BOUND in two halves; `cru-material-regate` graded that claim and
// broke both halves, and [[certified-bounds-not-exact-oracles]] is why the
// claim goes rather than gets restated more carefully. What is true, and what
// the claim was hiding:
//
//   * THE NUMBER IS THE MESH'S OWN, and that part survives.
//     `RemoveDegenerates` collapses an edge shorter than `epsilon_` and then
//     colinear edges at `epsilon_` (`RemoveDegenerates` and `Colinear` in
//     `src/edge_op.cpp`; upstream #1790/#1836 replaced `SimplifyTopology` and
//     deleted `tolerance_`, which this sentence used to cite). A caller
//     quoting those is quoting the mechanism instead of estimating, which is
//     the only reason to prefer this number to a guess.
//   * IT BOUNDS THE COLLAPSE MECHANISMS AND NOT THE WHOLE TAIL. A redundant
//     colinear edge need not be SHORT, and on that route `epsilon_` is the
//     tolerance of a PROJECTED colinearity test (`CCW(..., tol)`,
//     `src/edge_op.cpp:519-550`) rather than a Euclidean cap on how far the
//     removed vertex moves - the vertex is deleted and its star is rewired to
//     the far end of an edge of any length. Nothing composes a bound across
//     repeated collapses either; `CollapseShortEdges`' own comment names the
//     error stacking that is the reason old verts are held to `epsilon_`.
//   * AND THE COMPARISON IS NOT AN OUTWARD CERTIFICATE. Step 4 of
//     `MaterialSamples` compares `tolerance` against a half-interval computed
//     from `Kernel02`'s ORDINARY binary64 crossing heights - not from exact
//     crossings and not from an outward-rounded interval - so the computed half
//     can be SMALLER than the sample's true distance to the input's boundary.
//     (Since 2026-08-15 that half-interval is multiplied by `|n_z| / |n|` of
//     the face it was measured against, so the number compared against
//     `tolerance` is a PERPENDICULAR distance to that face's plane rather than
//     a distance along the ray. That fixes a units mismatch, not the rounding:
//     everything in this bullet still applies to the scaled number, and the
//     distance is to a PLANE rather than to a triangle, and a third face can be
//     nearer than either of the two the sample sits between.)
//     `cru-material-regate` built the instance: on an eight-triangle tilted
//     prism the two rounded crossings on one sampling line are
//     `0x1.000000000003bp+0` and `0x1.000000001fc6ep+0`, giving a smaller half
//     of `0x1.fc32p-37` = 1.4443779505768362e-11, while the exact-rational
//     distances from that midpoint to the two real triangles are
//     1.444392753550498e-11 and 1.4444149580109903e-11. At `tolerance` equal to
//     the computed half the sampler drops a point that is genuinely deeper than
//     `tolerance`. An interval a few hundred thousand ulps wide inherits the
//     crossings' own ulp as a RELATIVE error of about 1e-5, which is where the
//     gap comes from ([[an-exact-operation-on-rounded-inputs]]).
//
// SO A POSITIVE `tolerance` CAN MISS A REAL LOSS - not only a loss shallower
// than itself, which is the intended forgiveness, but one deeper than itself
// that rounded its way under the bar. That is a FALSE NEGATIVE, it is the
// direction to hold in mind whenever this answers `false`, and it is a third
// reason - beside the unsampled faces below and the projected-coplanar-edge
// false positive - that this is a DIAGNOSTIC and not a proof.
//
// AND IT USED TO DO THE OPPOSITE, WHICH IS WORSE AND IS FIXED (2026-08-15,
// `cru-material-gap`). Step 4 compared `tolerance` - a Euclidean length -
// against a distance measured ALONG THE +Z SAMPLING RAY, so on a face near
// PARALLEL to that ray it forgave nothing at all. MEASURED on `sponge1.sphere`:
// a wall of the Menger sponge's own tunnel in the plane `y = 1/6`, one of whose
// three vertices is a single ulp off that plane because the sponge is boolean
// output, so step 1's exact-equality degeneracy filter does not skip it
// (`lhs = 0` against `rhs = -9.25e-18`). The +Z line through its xy centroid
// grazes it; the interval that graze bounds is 0.0556 tall in `z`; the sample
// is 4.6e-18 from the wall. It cleared a `MaterialBand` of 7.5e-13 by eleven
// orders of magnitude while sitting five orders of magnitude INSIDE it, and
// demoted a pose whose published volume equals the truth to the last bit
// (symmetric difference 2.7e-20). Stepping the sample's `y` by one ulp puts it
// back inside the output: the "lost material" is a ONE-ULP notch in the input's
// own wall, and it is still reported at `tolerance == 0`, which is what says
// the fix is forgiveness rather than blindness.
// `RemoveOverlaps3.AWallOneUlpFromParallelIsNotAMaterialLoss` holds all four
// arms of that.
//
// A negative `tolerance` reads as zero. That is not defensive dressing: a
// `Manifold::Impl` that has never been through `CalculateBBox` carries
// `epsilon_ == -1` (`src/impl.h`), and a caller forwarding that must not
// silently get something WEAKER than the zero-tolerance test.
//
// WHY IT HAS TO EXIST, and it is a structural gap rather than a coverage one.
// The operator removes overlap; it never removes material, so the input's
// `{w >= 1}` solid is a LOWER BOUND on what the output must enclose. Nine of
// the ten assertions that stood before this one test a DIFFERENCE - the edge
// walk's steps around a cycle, two parities of point counts, equality across an
// uncut edge - and the wrong-solid class that motivated this is a per-component
// CONSTANT in the winding label. A constant cancels out of a difference, so no
// differential check could ever have seen it, however many of them there are.
// The witness is `test/b3_ring_dissect_test.cpp`: four bars in a flush ring,
// two of them dropped whole, volume 48 against a truth of 64, and all ten
// assertions silent.
//
// SAMPLED, AND THE SAMPLE IS SAID OUT LOUD. `false` is not a proof of
// containment. What is checked is one point per input face, taken strictly
// inside the material that face bounds - see `MaterialSamples` in
// `boolean3.cpp` for how the point is chosen and why it is robust where a
// point ON either surface is not. A loss with no input face over it is not
// sampled and is a named limit, not a claim.
//
// AND `true` IS NOT A PROOF OF LOSS EITHER (2026-08-10). A correct output CAN
// trip this: a constructed witness - a unit cube against the same cube with
// its two `z` quad diagonals flipped - answers winding 0 at a sample whose xy
// lands exactly on the output's new diagonal, because `Shadow01`'s y-tie takes
// its `dir` from the sum of two coplanar faces' normals and that sum is zero.
// The full account is at `MaterialSamples`, and
// `TheMaterialCheckFiresFalselyUnderAProjectedCoplanarEdge` pins it. No
// committed pose reaches it. THIS IS A DIAGNOSTIC IN BOTH DIRECTIONS, which is
// the second reason it is not an assertion anywhere.
//
// AND IT LOOKS ONE WAY - A DECLARED GAP, NOT AN OVERSIGHT. Every sample comes
// from an INPUT face, so this asks whether material was LOST and can say
// nothing about material GAINED. Filling a cavity gains material:
// `ACavityWhoseVerticesTouchTheWallsIsFilled` is a wrong solid, 116/3 too big,
// on which this answers `false`.
//
// THE OBVIOUS COMPANION IS THIS FUNCTION WITH ITS ARGUMENTS SWAPPED, AND THAT
// ONE DOES NOT WORK. `LosesInputMaterial(out, in)` does ask the gain question
// and it catches that cavity - but it fires on EIGHTEEN of the 150 committed
// `random.cylinder.*` poses, every one of which the ledger records as passing
// (`random.cylinder.3` measures both difference volumes against the truth at
// exactly 0; six of the eighteen measure a nonzero difference of order 1e-17,
// inside the ledger's own band). The discriminator is the QUERY MESH and not
// the samples: the same output samples asked of a CLEAN mesh enclosing the
// identical solid are right, and `LosesInputMaterial(in, in)` is right too. The
// loss direction queries the OUTPUT, a clean surface; the swap queries the
// OPERATOR'S INPUT, which self-overlaps by definition, and
// `Impl::PointWinding` is not reliable there.
//
// BUT THE DIRECTION IS NOT CLOSED, AND SAYING SO WAS THIS FUNCTION'S CONTRACT
// FOR A FEW HOURS (corrected 2026-08-10, `cru-material-gate` found the route).
// Winding is additive over shells, so inside one box `B` containing both
// surfaces, a mesh made of `B` wound outward plus every shell of `M` REVERSED
// has `w = 1 - w_M`, and its `{w >= 1}` solid is the complement of `M`'s.
// Material gained from `in` to `out` is material LOST from `C(in)` to `C(out)`,
// so THIS function answers the gain question as
// `LosesInputMaterial(C(in), C(out), tolerance)` with the self-overlapping mesh
// on the SAMPLING side only - exactly where the loss direction already puts it.
// `b3pose::Complement` builds it, `TheGainDirectionWorksInComplementSpace`
// separates the two roads on one pose, and
// `NoResolvedAnswerGainsMaterialTheInputDidNotHave` sweeps it. Same tier, same
// sampling limits, and not a proof of a sound gain oracle.
//
// AND IT IS SCOPED, not total. The identity `w = 1 - w_M` holds only STRICTLY
// INSIDE `B`, so the route needs a box strictly containing both surfaces;
// `b3pose::ComplementBox` builds one and REPORTS FAILURE rather than handing
// back a box that touches, and the sweep records such a pose as ungraded
// instead of answering "no gain". Measured at the top of the declared domain:
// the box is representable at `2^100` but the complement MESH is not - it goes
// through the MeshGL ingest, whose epsilon there is 1.27e18 against a box
// 5.6e14 wide, and comes back empty - so the route does not reach the domain
// edge, and what says so is the sweeps' anti-vacuity arm.
//
// NO TOLERANCE ON A VOLUME, WHICH IS A DIFFERENT THING FROM THE `tolerance`
// ABOVE. "Is the output's volume at least the input's material volume" is a
// metric claim about a rounded quantity and would need a certified bound
// ([[certified-bounds-not-exact-oracles]]); worse, that lower bound is not
// available without computing the union, which is the operator's own job. This
// asks a CONTAINMENT question instead, decided by `Impl::PointWinding` - the
// same shipped winding query `Manifold::WindingNumber` exposes - and
// `tolerance` is a DEPTH the sampler tests, not a slack on a comparison.
//
// THE POINTS ARE NOT "FAR FROM BOTH SURFACES", and an earlier version of this
// paragraph said they were. All that is established is the STRICT BETWEENNESS
// `MaterialSamples` tests: on an interval a few ulps wide the probe is one or
// two ulps from both crossings, and no bound is offered on the difference
// between the two meshes' interpolated heights in a shared plane. See the step
// 4 paragraph at `MaterialSamples`, which is the one that is right.
//
// BOTH MESHES MUST CARRY CURRENT VERTEX NORMALS, which is the precondition
// `Impl::PointWinding` and `Manifold::WindingNumber` already have and neither
// states: `Shadow01` reads `vertNormal_` off the FACE side as its symbolic
// perturbation term, so a surface whose `vertNormal_` is empty indexes out of
// range. Every mesh that reaches this in a real run has been through
// `RemoveDegenerates`, whose last statement is `CalculateVertNormals`
// (`src/edge_op.cpp`). Enforcement tier: DOCUMENTED LIFECYCLE CONTRACT -
// and it is stated because a test that interposes that call found the edge.
bool LosesInputMaterial(const Manifold::Impl& in, const Manifold::Impl& out,
                        double tolerance);

// THE WINDING STEP EACH CROSSING ROW CONTRIBUTES ALONG ITS SOURCE EDGE. One
// entry per row of `selfX` in each vector, both in `x12`'s own sign convention
// (the walk reads `winding - step`).
struct EdgeWindingSteps {
  /// What the walk CARRIES and what `LabelSides` accumulates - the row's whole
  /// contribution to the winding along its source edge, at the row's own
  /// point. (A separate at-point step used to differ from it on in-plane rows;
  /// it was deleted with the in-plane override.)
  Vec<int> net;
  /// WHERE ALONG THE SOURCE EDGE THE STEP ABOVE HAPPENS, as `dot(v12,
  /// edgeVec)` in the stored halfedge's own direction - the key the walk
  /// orders a source edge's rows by, and upstream's `AppendPartialEdges` key.
  Vec<double> eventAlongEdge;
  /// The same two values for the two source-edge views of every keyed event.
  /// The second index selects `Intersections::edgePair[event].edges[view]`.
  Vec<std::array<int, 2>> edgePairNet;
  Vec<std::array<double, 2>> edgePairAlongEdge;
  /// Which keyed event owns an ordinary row's topology transition, or -1.
  /// Such a row keeps its existing row policy but contributes no second step
  /// and no second delivery.
  Vec<int> rowEdgePair;
};

// `LabelSides`' third argument comes from here (`.net`), and the driver's own
// walk takes the SAME vectors - which is the point of it being one function.
// DEFINED in boolean_result.cpp, and declared here because this is where its
// consumer's contract is stated.
EdgeWindingSteps WindingStepAlongSourceEdge(const Manifold::Impl& in,
                                            const Intersections& selfX);

class Boolean3 {
 public:
  Boolean3(const Manifold::Impl& inP, const Manifold::Impl& inQ, OpType op,
           ExecutionContext::Impl* ctx = nullptr);
  Manifold::Impl Result(OpType op) const;

 private:
  const Manifold::Impl &inP_, &inQ_;
  const bool expandP_;
  Intersections xv12_, xv21_;
  Vec<int> w03_, w30_;
  bool valid = true;
  ExecutionContext::Impl* ctx_ = nullptr;
};
}  // namespace manifold
