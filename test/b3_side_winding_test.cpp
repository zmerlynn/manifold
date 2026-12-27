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

// THE SIDE QUERY, LANDED AS EVIDENCE BEFORE IT IS WIRED IN.
//
// WHAT `LabelSides` NEEDS AND CANNOT GET. It wants the winding just inside one
// sheet of a component, and it asks for it by picking a POSITION - the lex-max
// vertex lying on no other component's surface - and running a `+Z` ray count
// there. THREE REPAIRS OF THAT RULE HAVE BEEN KILLED BY GATES, and every one of
// them was graded only AFTER it was wired into the operator, where a wrong
// answer and a wiring mistake look the same. `ANCHOR-DESIGN.md` proposes asking
// for a SIDE instead: the winding on the minus side of face `f` at vertex `v`,
// at a point that is never built, only named as the limit
//
//     q = v + e1*(b - v) + e2*(c - v) - e3*cross(b - v, c - v)
//
// for infinitesimal `e1 >> e2 >> e3 > 0`, where `(v, b, c)` are `f`'s own
// corners. Every predicate a ray count needs is affine in the query point, so
// its sign is the first nonzero of a four-term sequence - the value at `v`,
// then one coefficient per direction - which is a fixed number of binary64
// operations with no coordinate moved and no arithmetic widened.
//
// THIS FILE CHANGES NOTHING THE OPERATOR DOES. `SideWinding` below is
// TEST-LOCAL and has no caller in `src/`; the commit that added this file
// touches no `src/` byte and leaves `test/b3_pose_ledger.txt` identical. What
// it buys is that attempt four is GRADEABLE BEFORE it goes near `LabelSides`.
//
// THE LOAD-BEARING ARM IS `TheSymbolicAnswerIsTheLimitOfTheRealOne`. A symbolic
// answer is worth nothing unless it is the limit of the real one, so the same
// query is asked of the SHIPPED `Impl::PointWinding` at three SHRINKING real
// displacements of the same shape. That grades the limit against the thing it
// is the limit of, with shipped code as the oracle and no oracle of ours.
//
// THE THREE HAZARDS ARE HERE AND THEY ARE NOT ADVICE. Each was found by
// measurement, each cost a rebuild, and each has its own arm:
//   R-A the projected edge test must be EXACTLY ANTISYMMETRIC in its endpoints;
//   R-B every structurally zero term must come FROM THE INDICES, never be
//       computed;
//   R-C the plane sequence's first three terms are HEIGHT READINGS of the
//       query's three POINTS, never plane determinants.
// A clean sphere - a shape with no contact anywhere - detects the absence of
// R-A and of R-B-with-determinants. R-C is detected by the two witness arms
// near the bottom of this file, which are `cru-sign-gate`'s own breaks.
//
// WHAT THE PLANE SEQUENCE MEASURES, SO THE NEXT READER DOES NOT RE-DERIVE IT.
// Everything in this block is a MEASUREMENT OVER A GENERATED CONTACT SET, with
// the sample named. It is not a law and it does not generalise past its sample.
// The measurements are `cru-sign-ideation`'s, entries 5-8 of its notebook, run
// as standalone binary64; `SIGN-SURFACE-DESIGN.md` section 3 is the write-up.
//
//   - THE HEIGHT READING IS AN INDEPENDENT SCANLINE MODEL, not `Kernel02`'s
//     own chain. Sample: 400,000 general-position triangles with the query
//     inside the projection, plus 200,238 dyadic 48-bit triangles with the
//     query at an edge midpoint. ZERO disagreements in those 600,238
//     comparisons, but that sample never varied the long edge's endpoint
//     order. `TheIndependentHeightModelHasADirectedProductionDivergence`
//     pins the resulting one-ulp disagreement. A wired-in version still calls
//     production. This copy remains valuable here because this file is testing
//     the proposed symbolic `SideWinding` independently before it is wired in.
//   - ON EXACT CONTACTS the two forms differ, and the row that separates them
//     is the SOURCE-EDGE one. Sample: 48-bit dyadic coordinates, 200,000 to
//     300,000 exactly-in-plane contacts of each kind, each search stopped at
//     its first FALSE NONZERO (true height exactly zero, form reports a sign,
//     which is what makes `LexSign` stop early on a garbage term).
//         query AT a corner of `g`         both clean
//         query at 1/2, 1/4, 11/32 along an edge of `g`
//                                          determinant FALSE NONZERO,
//                                          height reading clean
//         interior of a HORIZONTAL `g`     both clean
//         interior of a VERTICAL `g`       both clean (best chart)
//         interior of a TILTED `g`         BOTH false nonzero at draw 1
//     The mechanism for the separating row is not luck: interpolating the edge
//     that CONTAINS the query reproduces the query's own `(y, z)`, so stage 2
//     has `lambda` exactly 0 and returns that z unchanged. The determinant is
//     exact on AXIS-ALIGNED faces for a different structural reason - for a
//     face in `x = const` the normal comes out `(nx, 0, 0)` exactly - which is
//     why the small dyadic fixtures work with it and why "the CAD families
//     make it exact" is a statement about THOSE fixtures, not a general claim.
//   - AT A ONE-ULP GAP NEITHER FORM DOMINATES. At 48-bit coordinates the first
//     hit has the determinant WRONG and the height reading RIGHT; at 52-bit
//     coordinates the first hit has the height reading WRONG and the
//     determinant RIGHT. So "the interpolation is about 10x better" and
//     "1.945x" are both one-witness statements.
//   - CHART UNANIMITY IS REFUTED IN BOTH DIRECTIONS, so do not rebuild it.
//     Reading the height in every chart with `n[a] != 0` and accepting a sign
//     only when all agree produced a WRONG SIGN under unanimity at judged
//     point 228, and a FALSE NONZERO under unanimity at exact tilted-interior
//     contact 461.
//
// THE CONCLUSION THOSE MEASUREMENTS SUPPORT, stated no more strongly than they
// allow: at a gap below the chain's own error there is no predicate here, only
// a convention. Three independent evaluation graphs each produce a wrong sign
// on some one-ulp input and none dominates, and certifying the sign is
// `orient3d`, which this project's contract bans. What makes that survivable is
// the OUTCOME rather than the spelling - a tie here falls through to the next
// lexicographic term, which is a defined convention and not a refusal.
//
// WHAT IS PINNED AS FAILING, AND WHY THAT IS THE POINT. Two poses here are live
// defects nothing else in the tree names: the ENCASED CUBE, where every point
// of a component lies on another component's surface so the position search has
// nothing to find, and the STRADDLE, where one vertex star genuinely carries
// TWO different minus-side windings. The first is a defect. The second is a
// DECLARED GAP of the per-vertex label that exists today and is NOT closed by
// this design - it is pinned so the next lane cannot mistake it for a bug it
// caused.
//
// The design is `.claude/lane-reports/ANCHOR-DESIGN.md`; the measurements it
// rests on are `.claude/lane-reports/cru-anchor-ideation-notebook.md`.

#include <algorithm>
#include <array>
#include <string>
#include <utility>
#include <vector>

#include "../src/boolean3.h"
#include "../src/disjoint_sets.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"
#include "test.h"

using namespace manifold;

namespace {

using Impl = Manifold::Impl;

// ---------------------------------------------------------------------------
// THE SIDE QUERY
// ---------------------------------------------------------------------------

/// The first nonzero of a four-term sequence - the sign of an affine function
/// at `v + e1*t1 + e2*t2 + e3*t3` for `e1 >> e2 >> e3 > 0` infinitesimal, given
/// its value at `v` and its coefficient along each direction.
int LexSign(double s0, double s1, double s2, double s3) {
  if (s0 != 0.0) return s0 > 0 ? 1 : -1;
  if (s1 != 0.0) return s1 > 0 ? 1 : -1;
  if (s2 != 0.0) return s2 > 0 ? 1 : -1;
  if (s3 != 0.0) return s3 > 0 ? 1 : -1;
  return 0;
}

double Cross2(vec3 u, vec3 w) { return u.x * w.y - u.y * w.x; }

/// THE THREE RULES, AS A PARAMETER, SO THEIR ABSENCE IS TESTABLE. All three
/// are ON in every call but the hazard arms, which turn one off and watch
/// something break. They are a parameter rather than three copies of the query
/// for the ordinary reason: a second copy is a second thing to keep right.
struct Rules {
  /// R-A. The projected edge test is exactly antisymmetric in its two
  /// endpoints.
  bool antisymmetricEdge = true;
  /// R-B. Every structurally zero term of the plane sequence is taken from the
  /// indices.
  bool structuralZeros = true;
  /// R-C. The plane sequence's first three terms - the ones that ask about a
  /// POINT rather than about the facing of two planes - are HEIGHT READINGS
  /// and not plane determinants. Turned off, they are
  /// `dot(cross(c1-c0, c2-c0), p-c0)`, which is what the query did until
  /// `cru-anchor-gate2` published a wrong solid with it.
  bool heightReading = true;
};

/// THE HEIGHT OF `g`'s OWN SURFACE ALONG `+Z` AT `p.xy`, COMPARED WITH `p.z`.
///
/// This is deliberately an INDEPENDENT x-sorted scanline oracle for the
/// test-local `SideWinding`. It is not `Kernel02`'s chain. Production's
/// `LoadFaceEdges` directs each edge by vertex index, while this model directs
/// the long and short edges by x. At an exact midpoint, `Interpolate`'s strict
/// `<` selects the second endpoint, so reversing an edge can change a rounded
/// result. `Kernel02` can also feed the two edge readings to the second
/// interpolation in the opposite order. The earlier 600,238-comparison sample
/// did not vary that directed edge order and therefore could not establish
/// identity. `TheIndependentHeightModelHasADirectedProductionDivergence`
/// records a one-ulp counterexample through `LoadFaceEdges`, `Shadow01`, and
/// `Kernel02`.
///
/// WHY KEEP AN INDEPENDENT MODEL HERE. This file is grading a proposed
/// symbolic `SideWinding` before production uses it. `PointHeight`, the exact
/// corner contract, and the domain fallback are properties of that proposal.
/// Replacing them with production would make its limit cross-check circular.
/// The two frame tripwires in this binary already call the real operator and
/// never call this helper.
///
/// WHY A HEIGHT AND NOT A DETERMINANT. `dot(cross(c1-c0, c2-c0), p-c0)` forms
/// a normal whose components are `~5.5e16` on the witness below, so the
/// evaluation spends 55 bits of cancellation to reach a number binary64 holds
/// to 53. `Interpolate` is a CONVEX combination, so every intermediate here
/// sits at the scale of a z coordinate rather than of a product of two
/// coordinates.
///
/// `*inProjection` REPORTS THE DOMAIN, AND IT IS NOT A DETAIL - see
/// `PointHeight` below. Outside `g`'s CLOSED projected triangle there is no
/// surface to read: `Interpolate` raises `logicErr` under `MANIFOLD_DEBUG` if
/// asked to leave its domain, and its convex-combination error argument does
/// not survive extrapolation anyway. The scanline already computes both halves
/// of the containment test - `p.x` inside the x extent, then `p.y` inside the
/// bracket the two edge points make - so reporting it costs nothing.
int SurfaceHeightSign(const vec3& c0, const vec3& c1, const vec3& c2,
                      const vec3& p, bool* inProjection) {
  *inProjection = false;
  const vec3* c[3] = {&c0, &c1, &c2};
  // THE CORNERS BY x, BY COMPARISON AND NOT BY ARITHMETIC. Three swaps; the
  // vertical line `x = p.x` meets the long edge `lo -> hi` and exactly one of
  // the two short ones, which is the ordinary scanline decomposition.
  int lo = 0, mid = 1, hi = 2;
  if (c[lo]->x > c[mid]->x) std::swap(lo, mid);
  if (c[mid]->x > c[hi]->x) std::swap(mid, hi);
  if (c[lo]->x > c[mid]->x) std::swap(lo, mid);
  // No x extent at all: the projection is a vertical segment covering no area,
  // so there is no height to read.
  if (c[lo]->x == c[hi]->x) return 0;
  if (p.x < c[lo]->x || p.x > c[hi]->x) return 0;

  // STAGE 1 - the two points where `x = p.x` meets the boundary.
  const vec2 a = Interpolate(*c[lo], *c[hi], p.x);
  const bool low = !(p.x > c[mid]->x);
  const vec3& s0 = low ? *c[lo] : *c[mid];
  const vec3& s1 = low ? *c[mid] : *c[hi];
  // The short edge has no x extent only when `p.x` IS the middle corner's x -
  // the line then contains that whole edge, and the corner itself is the point
  // on it. `Interpolate` would divide by zero.
  const vec2 b =
      s0.x == s1.x ? vec2(c[mid]->y, c[mid]->z) : Interpolate(s0, s1, p.x);
  if ((p.y - a[0]) * (p.y - b[0]) > 0.0) return 0;

  // STAGE 2 - the height between those two points at `y = p.y`.
  const double z =
      Interpolate(vec3(a[0], a[1], a[1]), vec3(b[0], b[1], b[1]), p.y)[1];
  *inProjection = true;
  // A COMPARISON, NEVER A SUBTRACTION. Equality is the tie the caller's next
  // term answers.
  return p.z == z ? 0 : (p.z > z ? 1 : -1);
}

/// THE HEIGHT OF A POINT ABOVE `g`'s PLANE, IN `dot(n, .)` UNITS - ONE
/// QUESTION, asked below of each of the query's three points in turn.
///
/// The height reading answers in `+Z` units and the plane sequence's last term
/// answers in `dot(n, .)` units, so it is carried into theirs by `n.z`'s sign -
/// a POSITIVE factor of `|n.z|` between the two, which no sign can see.
///
/// AND THE DETERMINANT IS STILL HERE, FOR ONE REASON: THE DOMAIN. The height
/// reading only exists where `p.xy` lies in `g`'s closed projected triangle.
/// For the query VERTEX that is guaranteed - the edge sequence has already said
/// the ray hits `g`. For the two OTHER points it is not: `b` and `c` are
/// corners of the query's own face and may project anywhere. `SIGN-SURFACE-
/// DESIGN.md` 2.1 does not name this, and it is the one place its route (a)
/// needed a decision rather than a call. The two spellings answer the SAME
/// question - `H(p)` is the height of a point above the plane either way - so
/// the better-conditioned one is used wherever it is defined and the
/// determinant answers elsewhere. `TheHeightReadingHasADomainAndSaysSo` is
/// that boundary, kept runnable.
double PointHeight(const vec3 corner[3], const vec3& n, const vec3& p,
                   Rules rules = Rules()) {
  if (!rules.heightReading) return la::dot(n, p - corner[0]);
  bool inProjection = false;
  const int h =
      SurfaceHeightSign(corner[0], corner[1], corner[2], p, &inProjection);
  if (!inProjection) return la::dot(n, p - corner[0]);
  return (n.z > 0 ? 1.0 : -1.0) * h;
}

/// THE PLANE SEQUENCE - WHICH SIDE OF `g`'s PLANE THE SYMBOLIC QUERY POINT IS
/// ON. `pt` is the query's three points `v`, `b`, `c` in that order, `isCorner`
/// says of each whether it is a corner of `g`, and `ownFace` says `g` IS the
/// query's own face.
///
/// CALLER'S PRECONDITION: `n.z != 0`. A face whose projection has no area is
/// skipped before this is reached, and R-B's redundancy argument below rests on
/// it - a triangle whose three corners share one `x` has no scanline to read.
///
/// ALL THREE OF THE FIRST TERMS ARE ONE QUESTION ASKED OF ONE POINT, which is
/// why this is a loop and not four expressions. `dot(n, t1) = H(b) - H(v)` and
/// `LexSign` reaches term 1 only when term 0 is zero, so the subtraction is
/// against zero and the term IS `H(b)`; the same for term 2 and `H(c)`
/// (`SIGN-SURFACE-DESIGN.md` 2.1).
///
/// THE PRECONDITION OF THAT REDUCTION, NAMED BECAUSE IT CAN FAIL. It uses
/// `H(v) = 0` EXACTLY. A candidate face where term 0 COMPUTES zero while the
/// true height is not - a false zero - makes term 1 answer about `b`'s absolute
/// height where the old spelling answered about `t1`'s lean, and the two differ
/// by the true `H(v)`. That is not a new defect, the sequence's premise was
/// already violated there, but a reduction that does not name it is decorative.
///
/// R-B, AND IT IS NOW ONE RULE APPLIED THREE TIMES. Each of the first three
/// terms is mathematically zero exactly when its POINT lies in `g`'s plane, and
/// one index test names every case a `+Z` count can be certain of: IS THIS
/// POINT A CORNER OF `g`. The three conjunctions this file used to spell out -
/// `hasV`, `hasV && hasB`, `hasV && hasC` - were that one question asked about
/// a DIFFERENCE of two points; asked about the points themselves it is asked
/// once. `dot(cross(b - v, c - v), b - v)` is mathematically zero and is NOT
/// zero in binary64, and its rounded sign was deciding the query vertex's OWN
/// STAR. That is the defect class that killed the first repair - a rounded
/// quantity standing in for a structural fact - and it is the single thing most
/// likely to be got wrong when this is written into the operator.
/// `TheStructuralZerosMustComeFromTheIndices` is that measurement, kept
/// runnable.
///
/// TERM 3 IS LEFT AS A DETERMINANT, AND THAT WAS CONSIDERED AND REJECTED
/// RATHER THAN OVERLOOKED. When term 3 legitimately decides, `v`, `b` and `c`
/// all lie in `g`'s plane, so the query face is COPLANAR with `g` and the
/// term's true value is `-/+ |n_g| |n_f|` - the full product magnitude, with no
/// cancellation at all. It is the ONLY one of the four whose true value is
/// LARGE exactly when it decides, so its rounded sign is safe, and
/// `cru-sign-gate` searched for a wrong-sign term-3 witness and found none.
/// Reformulating it means choosing a chart and writing a second expression for
/// no measured gain (`SIGN-SURFACE-DESIGN.md` 2.2).
int PlaneSign(const vec3 corner[3], const vec3& n, const vec3 pt[3],
              const bool isCorner[3], const vec3& t3, bool ownFace,
              Rules rules = Rules()) {
  double s[3];
  for (int i = 0; i < 3; ++i)
    s[i] = (rules.structuralZeros && isCorner[i])
               ? 0.0
               : PointHeight(corner, n, pt[i], rules);
  return LexSign(s[0], s[1], s[2],
                 (rules.structuralZeros && ownFace) ? -1.0 : la::dot(n, t3));
}

/// THE WINDING ON THE MINUS SIDE OF FACE `fTri` AT VERTEX `vIdx`.
///
/// `(vIdx, bIdx, cIdx)` are `fTri`'s three corners rotated to start at the
/// query vertex, so `t1 = b - v` and `t2 = c - v` span the face's plane and
/// `t3 = -cross(t1, t2)` is its inward normal. The answer is the `+Z` ray count
/// at the symbolic point, summed over every face of the whole input - the query
/// is COMPONENT-BLIND by construction, which is what makes self-contact and
/// between-component contact the same thing to it.
///
/// TEST-LOCAL AND `O(T)` PER CALL. It walks every triangle rather than a
/// collider's candidate set, because a test wants the answer with no broadphase
/// between it and the geometry. A wired-in version queries the collider at
/// `v`, exactly as `LabelSides` and `PointWinding` already do, and
/// `Box::DoesOverlap(vec3)` is CLOSED so the perturbed ray's candidates are all
/// returned (`include/manifold/common.h`).
int SideWinding(const Impl& in, int vIdx, int bIdx, int cIdx, size_t fTri,
                Rules rules = Rules()) {
  const vec3 v = in.vertPos_[vIdx];
  // THE QUERY'S THREE POINTS AND THEIR THREE INDICES, side by side, because
  // the plane sequence below asks ONE question of each of them.
  const vec3 pt[3] = {v, in.vertPos_[bIdx], in.vertPos_[cIdx]};
  const int qi[3] = {vIdx, bIdx, cIdx};
  const vec3 t1 = pt[1] - v;
  const vec3 t2 = pt[2] - v;
  const vec3 t3 = -la::cross(t1, t2);
  int w = 0;
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    const int ci[3] = {in.halfedge_.Start(3 * tri),
                       in.halfedge_.Start(3 * tri + 1),
                       in.halfedge_.Start(3 * tri + 2)};
    const vec3 corner[3] = {in.vertPos_[ci[0]], in.vertPos_[ci[1]],
                            in.vertPos_[ci[2]]};

    // IS THE RAY INSIDE THE PROJECTED TRIANGLE? Three edge signs, and they must
    // agree.
    int side[3];
    bool degenerate = false;
    for (int i = 0; i < 3; ++i) {
      const vec3 p0 = corner[i];
      const vec3 p1 = corner[(i + 1) % 3];
      // R-A. THIS FORM IS EXACTLY ANTISYMMETRIC IN `(p0, p1)` AND THE OBVIOUS
      // ONE IS NOT. The two triangles sharing an edge visit it in opposite
      // orders, so they must read the same number with opposite signs or the
      // ray LEAKS between them and the count is wrong by one. Here swapping
      // `p0` and `p1` swaps the two products, and `fl(x) - fl(y)` and
      // `fl(y) - fl(x)` are exact negations of each other in binary64.
      // `Cross2(p1 - p0, v - p0)` is the natural spelling, it is NOT
      // antisymmetric - the subtractions round differently on the two sides -
      // and it leaked a clean sphere. `TheEdgeTestMustBeExactlyAntisymmetric`
      // is that measurement, kept runnable.
      const double base =
          rules.antisymmetricEdge
              ? (p0.x - v.x) * (p1.y - v.y) - (p0.y - v.y) * (p1.x - v.x)
              : Cross2(p1 - p0, v - p0);
      const vec3 e = p1 - p0;
      side[i] = LexSign(base, Cross2(e, t1), Cross2(e, t2), Cross2(e, t3));
      if (side[i] == 0) degenerate = true;
    }
    // An all-zero edge sequence means this triangle's projected edge is a
    // POINT, so the triangle projects degenerately and covers no area. It
    // contributes nothing, and there is no fourth level to appeal to: `t1, t2`
    // span the face's plane, so their projections span `R^2` whenever the
    // projection is not itself degenerate.
    if (degenerate) continue;
    if (!(side[0] == side[1] && side[1] == side[2])) continue;

    // A vertical triangle projects to a segment. No area, no crossing.
    const vec3 n = la::cross(corner[1] - corner[0], corner[2] - corner[0]);
    if (n.z == 0.0) continue;

    // WHICH SIDE OF THIS TRIANGLE'S PLANE IS THE QUERY POINT ON? One index
    // rule - IS THIS POINT A CORNER OF THIS TRIANGLE - asked of each of the
    // query's three points, and `PlaneSign` above carries the rest.
    bool isCorner[3];
    for (int i = 0; i < 3; ++i)
      isCorner[i] = ci[0] == qi[i] || ci[1] == qi[i] || ci[2] == qi[i];
    const int d = PlaneSign(corner, n, pt, isCorner, t3, tri == fTri, rules);
    if (d == 0) continue;

    // The hit is ABOVE the query point exactly when the point is on the
    // opposite side of the plane from the triangle's own up-facing.
    const int nz = n.z > 0 ? 1 : -1;
    if (d * nz < 0) w += nz;
  }
  return w;
}

// ---------------------------------------------------------------------------
// READING A WHOLE POSE
// ---------------------------------------------------------------------------

/// Vertex -> component, from the shipped `DisjointSets` over forward halfedges
/// - the same four lines `BuildSheetIndex` runs (`src/boolean3.cpp`), not a
/// union-find of our own.
std::vector<int> Components(const Impl& in, int* numComponent) {
  DisjointSets uf(in.NumVert());
  for (size_t edge = 0; edge < in.halfedge_.size(); ++edge)
    if (in.halfedge_.IsForward(edge))
      uf.unite(in.halfedge_.Start(edge), in.halfedge_.End(edge));
  std::vector<int> component;
  *numComponent = uf.connectedComponents(component);
  return component;
}

/// THE READING OVER EVERY `(vertex, incident face)` PAIR - never one chosen
/// candidate.
///
/// Attempt 2 lacked exactly this: it graded its rule at the one candidate its
/// own lex-max choice selected, and its theorem was false at a pair it never
/// looked at, which is how six of 24 rotations lost a bar. `lo`/`hi` per
/// component and per vertex is the smallest thing that cannot make that
/// mistake - a disagreement anywhere in a component shows up as `lo != hi`.
struct Readings {
  int numComponent = 0;
  std::vector<int> component;
  std::vector<int> compLo, compHi;
  std::vector<int> vertLo, vertHi;
  bool EveryComponentAgrees() const {
    for (int k = 0; k < numComponent; ++k)
      if (compLo[k] != compHi[k]) return false;
    return true;
  }
  /// The one value a component reads, sorted, one entry per component. Only
  /// meaningful when every component agrees.
  std::vector<int> SortedComponentValues() const {
    std::vector<int> v = compLo;
    std::sort(v.begin(), v.end());
    return v;
  }
};

Readings ReadPose(const Impl& in, Rules rules = Rules()) {
  Readings r;
  r.component = Components(in, &r.numComponent);
  const int kLo = 1 << 30, kHi = -(1 << 30);
  r.compLo.assign(r.numComponent, kLo);
  r.compHi.assign(r.numComponent, kHi);
  r.vertLo.assign(in.NumVert(), kLo);
  r.vertHi.assign(in.NumVert(), kHi);
  for (size_t tri = 0; tri < in.NumTri(); ++tri)
    for (int i = 0; i < 3; ++i) {
      const int v = in.halfedge_.Start(3 * tri + i);
      const int w =
          SideWinding(in, v, in.halfedge_.Start(3 * tri + (i + 1) % 3),
                      in.halfedge_.Start(3 * tri + (i + 2) % 3), tri, rules);
      const int k = r.component[v];
      r.compLo[k] = std::min(r.compLo[k], w);
      r.compHi[k] = std::max(r.compHi[k], w);
      r.vertLo[v] = std::min(r.vertLo[v], w);
      r.vertHi[v] = std::max(r.vertHi[v], w);
    }
  return r;
}

// ---------------------------------------------------------------------------
// THE TWO NEW WITNESSES
// ---------------------------------------------------------------------------

Manifold Blk(double x0, double y0, double z0, double x1, double y1, double z1) {
  return Manifold::Cube(vec3(x1 - x0, y1 - y0, z1 - z0))
      .Translate(vec3(x0, y0, z0));
}

/// THE ENCASED CUBE - the shape that refutes the POSITION SEARCH AS A FAMILY.
///
/// `[0,10]^3` with a plate flush on each of its six faces, every plate
/// overhanging to `[-2,12]` in the other two axes. Each face of the cube is
/// covered by a plate's face, so EVERY POINT of the cube's boundary lies on
/// another component's boundary - not merely every vertex - and NO TWO SHELLS
/// ARE COINCIDENT, so it is not the declared coplanar-stack gap wearing a hat.
/// It is an ordinary CAD shape: a part in a fixture.
///
/// A rule that picks a query POSITION ON the component is therefore
/// unsatisfiable here, however cleverly it picks. That is the argument the ring
/// makes with a handle attached and this one makes with nothing attached, and
/// `EveryCubeVertexLiesOnAPlateSurface` and `NoTwoShellsAreCoincident` below
/// check that the fixture really is what this paragraph says.
b3pose::Pose EncasedCubePose() {
  return b3pose::Pose{"encased",
                      {{Blk(0, 0, 0, 10, 10, 10), false},
                       {Blk(-2, -2, 10, 12, 12, 12), false},
                       {Blk(-2, -2, -2, 12, 12, 0), false},
                       {Blk(10, -2, -2, 12, 12, 12), false},
                       {Blk(-2, -2, -2, 0, 12, 12), false},
                       {Blk(-2, 10, -2, 12, 12, 12), false},
                       {Blk(-2, -2, -2, 12, 0, 12), false}}};
}

/// THE STRADDLE - one vertex star, two different minus-side windings.
///
/// The cube `[0,10]^3` with a triangular-prism notch cut out of it. The prism's
/// vertical face lies in the plane `x == y`, which passes through the cube's
/// corner `(0,0,0)` with cube material on BOTH sides of it. At five vertices
/// the faces of one star report DIFFERENT answers - 0 on the faces whose minus
/// side is in the notch and 1 on the faces whose minus side is not - and both
/// values survive the real-displacement limit check, so both are true.
///
/// THERE IS NO SINGLE `wMinus` AT SUCH A VERTEX. That is a property of the
/// per-vertex two-sided label the operator carries TODAY; the side query does
/// not introduce it and does not close it. See `ANCHOR-DESIGN.md` section 6.2.
///
/// The prism is given OUTWARD and marked `inward`, so `TruthSolid`'s
/// outward-minus-inward formula does the subtraction and no part of this
/// fixture leans on a negative-volume `Manifold`.
b3pose::Pose StraddlePose() {
  MeshGL64 wedge;
  wedge.numProp = 3;
  const double p[6][3] = {{0, 0, -5}, {10, 10, -5}, {10, 0, -5},
                          {0, 0, 5},  {10, 10, 5},  {10, 0, 5}};
  for (const auto& q : p)
    for (int i = 0; i < 3; ++i) wedge.vertProperties.push_back(q[i]);
  const uint64_t tri[8][3] = {{0, 1, 2}, {3, 5, 4}, {0, 4, 1}, {0, 3, 4},
                              {1, 5, 2}, {1, 4, 5}, {2, 3, 0}, {2, 5, 3}};
  for (const auto& t : tri)
    for (int i = 0; i < 3; ++i) wedge.triVerts.push_back(t[i]);
  return b3pose::Pose{
      "straddle", {{Blk(0, 0, 0, 10, 10, 10), false}, {Manifold(wedge), true}}};
}

/// THE RING - four bars laid in a square ring, each meeting the next FLUSH.
/// The pose `b3_ring_dissect_test` dissects, built here because this file reads
/// the SIDE QUERY on it rather than the operator's answer. Every one of a side
/// bar's eight vertices lies on another component's surface, which is what
/// leaves the position search with nothing to pick.
b3pose::Pose RingPose() {
  return b3pose::Pose{"ring",
                      {{Blk(0, 0, 0, 6, 2, 2), false},
                       {Blk(0, 4, 0, 6, 6, 2), false},
                       {Blk(0, 2, 0, 2, 4, 2), false},
                       {Blk(4, 2, 0, 6, 4, 2), false}}};
}

// ---------------------------------------------------------------------------
// THE FIXTURES ARE WHAT THEY CLAIM TO BE
// ---------------------------------------------------------------------------

// THE CLAIM THE ENCASED CUBE IS FOR: there is no unshared vertex to find. Each
// of the cube's eight corners lies ON some plate's surface - inside the closed
// box and on its boundary - so the anchor rule's candidate set for that
// component is EMPTY, and no better choice of position exists to be made.
TEST(SideWindingWitness, EveryCubeVertexLiesOnAPlateSurface) {
  const b3pose::Pose pose = EncasedCubePose();
  ASSERT_EQ(pose.parts.size(), 7u);
  for (double x : {0.0, 10.0})
    for (double y : {0.0, 10.0})
      for (double z : {0.0, 10.0}) {
        const vec3 corner(x, y, z);
        int on = 0;
        for (size_t part = 1; part < pose.parts.size(); ++part) {
          const Box box = pose.parts[part].shape.BoundingBox();
          if (!box.DoesOverlap(corner)) continue;
          // In the closed box AND on its boundary is on the surface, because
          // every plate IS its bounding box.
          for (int a = 0; a < 3; ++a)
            if (corner[a] == box.min[a] || corner[a] == box.max[a]) {
              ++on;
              break;
            }
        }
        EXPECT_GT(on, 0) << "cube corner (" << x << "," << y << "," << z
                         << ") lies on no plate - the encased cube has stopped "
                            "being the shape this file is about";
      }
}

// AND THE CLAIM IS ABOUT EVERY POINT, NOT ONLY EVERY VERTEX - which is what
// makes the encased cube refute the position search as a FAMILY rather than as
// eight awkward corners. Each of the cube's six faces lies inside a plate's own
// face: a plate flush against that face plane whose extent in the other two
// axes OVERHANGS `[0,10]` on both sides.
TEST(SideWindingWitness, EveryCubeFaceIsCoveredByAPlateFace) {
  const b3pose::Pose pose = EncasedCubePose();
  for (int axis = 0; axis < 3; ++axis)
    for (int side = 0; side < 2; ++side) {
      const double plane = side == 0 ? 0.0 : 10.0;
      int covering = 0;
      for (size_t part = 1; part < pose.parts.size(); ++part) {
        const Box box = pose.parts[part].shape.BoundingBox();
        // Flush against this face plane, from outside the cube.
        if ((side == 0 ? box.max[axis] : box.min[axis]) != plane) continue;
        bool covers = true;
        for (int other = 0; other < 3; ++other)
          if (other != axis)
            covers = covers && box.min[other] < 0.0 && box.max[other] > 10.0;
        covering += covers;
      }
      EXPECT_EQ(covering, 1)
          << "axis " << axis << " side " << side
          << ": the cube's face is no longer covered by exactly one "
             "overhanging "
             "plate - the encased cube has stopped being the shape this file "
             "is about";
    }
}

// AND NO TWO SHELLS ARE COINCIDENT, so this is NOT the declared
// coincident-stack gap in disguise. Two shells coincide when they enclose the
// SAME solid, and the reading for that is the symmetric difference - shipped
// calls, no geometry of ours. Every pair here differs.
TEST(SideWindingWitness, NoTwoShellsAreCoincident) {
  const b3pose::Pose pose = EncasedCubePose();
  for (size_t i = 0; i < pose.parts.size(); ++i)
    for (size_t j = i + 1; j < pose.parts.size(); ++j)
      EXPECT_GT(b3pose::SymmetricDifferenceVolume(pose.parts[i].shape,
                                                  pose.parts[j].shape),
                0.0)
          << "parts " << i << " and " << j
          << " enclose the same solid - the encased cube has become a "
             "coincident stack and its argument is gone";
}

// AND THE CONTACT WITH THE CUBE IS FLUSH: each plate meets the cube on a shared
// face plane with ZERO overlap volume. That is what makes every point of the
// cube's boundary lie on a plate's boundary rather than in a plate's interior.
//
// A BAND RATHER THAN AN EQUALITY, and the reason is measured: the shipped
// intersection of two boxes meeting on a plane returns a sliver whose volume is
// `-1.8e-15` rather than the empty mesh, so the claim graded here is "zero to
// 1e-9 against a plate of volume 392", not "exactly zero". Pinning the bits
// would be pinning the boolean's rounding, which is not what this fixture is
// about.
TEST(SideWindingWitness, EveryPlateMeetsTheCubeFlush) {
  const b3pose::Pose pose = EncasedCubePose();
  const Manifold cube = pose.parts[0].shape;
  for (size_t part = 1; part < pose.parts.size(); ++part)
    EXPECT_NEAR((cube ^ pose.parts[part].shape).Volume(), 0.0, 1e-9)
        << "plate " << part << " now shares volume with the cube";
}

// WHAT THIS POSE ALSO CARRIES, SAID OUT LOUD RATHER THAN LEFT TO BE FOUND. The
// six plates INTERPENETRATE EACH OTHER at the corners - the `+z` plate and the
// `+x` plate share the box `[10,12] x [-2,12] x [10,12]` - and two of their
// faces lie in the plane `z = 12` facing the same way. So the input carries a
// SAME-FACING doubled sheet as well as the flush contacts, and the doubled
// sheet belongs to the coplanar work, not to this file.
//
// IT IS PINNED, NOT HIDDEN, for two reasons. It is ordinary CAD - two
// overlapping boxes flush at the top is a shape anyone draws - and a lane
// reading the encased cube as a PURE anchor witness would be reading it wrong.
// What the pose proves is structural and needs none of this: the cube component
// has no vertex off every other component's surface, which is the two arms
// above.
TEST(SideWindingWitness, ThePlatesAlsoOverlapEachOther) {
  const Impl in = b3pose::PoseInput(EncasedCubePose());
  EXPECT_TRUE(HasCoplanarOverlap(in, SheetFacing::kSame))
      << "the plates have stopped overlapping each other - if the pose was "
         "deliberately changed, this paragraph is stale";
}

// THE ENCASED CUBE THROUGH THE OPERATOR, TODAY. It fails: an edge walk arrives
// at a label that does not match the endpoint it walked to. Pinned as failing
// in the same spirit as `b3_ring_dissect_test` - pinning it green would need
// the operator fixed and pinning it absent would leave the witness unbuilt.
TEST(SideWindingWitness, TheEncasedCubeFailsToday) {
  const b3pose::Pose pose = EncasedCubePose();
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  // The truth is the solid box `[-2,12]^3` - the six plates cover everything
  // outside the cube and the cube fills the rest.
  EXPECT_DOUBLE_EQ(rec.truthVolume, 14.0 * 14.0 * 14.0);
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_FALSE(rec.resolved)
      << "the encased cube now resolves - if that is a fix, flip this to "
         "EXPECT_TRUE and read the lane notebook";
  EXPECT_FALSE(rec.wrong) << "and it must never become a WRONG SOLID";
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // Which assertion, where an assert build can say so. Release cannot: the
  // assertion is inert there and the operator returns with the flag down.
  EXPECT_NE(rec.raisedAt.find("kEdgeWalkArrives"), std::string::npos)
      << rec.raisedAt;
#endif
}

// THE STRADDLE THROUGH THE OPERATOR, TODAY. Also a failed assertion, and also
// pinned as one.
TEST(SideWindingWitness, TheStraddleFailsToday) {
  const b3pose::PoseRecord rec = b3pose::RunPose(StraddlePose());
  // The notch really is cut out of the cube: 1000 less the prism's 250.
  EXPECT_DOUBLE_EQ(rec.truthVolume, 750.0);
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_FALSE(rec.resolved)
      << "the straddle now resolves - if that is a fix, flip this to "
         "EXPECT_TRUE and read the lane notebook";
  EXPECT_FALSE(rec.wrong) << "and it must never become a WRONG SOLID";
}

// ---------------------------------------------------------------------------
// CHECK 1 - THE CLEAN SOLIDS READ 1 EVERYWHERE
// ---------------------------------------------------------------------------

std::vector<std::pair<const char*, Manifold>> CleanSolids() {
  return {{"cube", Manifold::Cube(vec3(2, 3, 5))},
          {"sphere32", Manifold::Sphere(1.0, {32})},
          {"cylinder12", Manifold::Cylinder(3.0, 1.0, 1.0, {12})},
          {"tetrahedron", Manifold::Tetrahedron()}};
}

// A shape with NO CONTACT ANYWHERE has a minus-side winding of exactly 1 at
// every one of its own `(vertex, face)` pairs, and there is nothing subtle
// about why. This is the arm that catches both hazards below, and it is the
// reason a "clean" case is in a file otherwise made of degenerate ones.
TEST(SideWinding, CleanSolidsReadOneAtEveryVertexFacePair) {
  for (const auto& [name, shape] : CleanSolids()) {
    const Impl in = b3pose::PoseInput(b3pose::Pose{name, {{shape, false}}});
    const Readings r = ReadPose(in);
    ASSERT_EQ(r.numComponent, 1) << name;
    EXPECT_EQ(r.compLo[0], 1) << name;
    EXPECT_EQ(r.compHi[0], 1) << name;
  }
}

// ---------------------------------------------------------------------------
// CHECK 2 - THE LOAD-BEARING ONE. THE SYMBOLIC ANSWER IS THE LIMIT OF THE REAL
// ONE, GRADED BY SHIPPED CODE
// ---------------------------------------------------------------------------

/// Ask the SHIPPED `Impl::PointWinding` at a REAL displacement of the same
/// shape as the symbolic one, and count agreements.
///
/// `delta` shrinks by a decade each time, and the three directions are scaled
/// `delta`, `delta^2`, `delta^3` so their ORDER is the ordering the symbolic
/// answer assumes. The third is scaled by the face's own edge length so a shape
/// of any size gets a displacement of its own scale. THE ORACLE IS SHIPPED
/// CODE, which is the whole point: the query is graded against the function it
/// claims to be the limit of, not against an oracle of ours.
///
/// The pairs are taken by INDEX and not by search - the first eight
/// `(triangle, corner)` pairs, three displacements each, 24 comparisons. The
/// tetrahedron has only twelve pairs and the sphere has 1,536, so the count is
/// the same on every pose and the sampling is not chosen to flatter it.
constexpr int kLimitChecks = 24;

void CheckLimit(const Impl& in, const char* pose, int* checked, int* agree) {
  for (size_t tri = 0; tri < in.NumTri() && *checked < kLimitChecks; ++tri)
    for (int i = 0; i < 3 && *checked < kLimitChecks; ++i) {
      const int vIdx = in.halfedge_.Start(3 * tri + i);
      const int bIdx = in.halfedge_.Start(3 * tri + (i + 1) % 3);
      const int cIdx = in.halfedge_.Start(3 * tri + (i + 2) % 3);
      const vec3 v = in.vertPos_[vIdx];
      const vec3 t1 = in.vertPos_[bIdx] - v;
      const vec3 t2 = in.vertPos_[cIdx] - v;
      const vec3 n = la::cross(t1, t2);
      const int w = SideWinding(in, vIdx, bIdx, cIdx, tri);
      for (double delta : {1e-3, 1e-4, 1e-5}) {
        const vec3 q =
            v + delta * t1 + delta * delta * t2 -
            delta * delta * delta * la::normalize(n) * la::length(t1);
        const std::vector<vec3> pts{q};
        const Vec<int> real =
            in.PointWinding(VecView<const vec3>(pts.data(), 1));
        ++*checked;
        if (real[0] == w) {
          ++*agree;
        } else {
          ADD_FAILURE() << pose << ": triangle " << tri << " corner " << i
                        << " at delta " << delta << " - the symbolic answer is "
                        << w << " and the real one is " << real[0];
        }
      }
    }
}

// THE FALSIFIER, RUN RATHER THAN ARGUED. Every pose in this file, degenerate
// and clean alike: 24 comparisons each (the first eight triangles at three
// shrinking displacements), and all 24 must agree.
//
// WHAT WOULD MAKE IT FAIL: a query whose limit is not the winding at any point
// - which is exactly what the `Kernel02` cascade returns at an on-surface point
// today, and the reason this file exists. Note the scope honestly: eight
// triangles per pose, chosen by index and not by search, which is what the
// ideation measured.
TEST(SideWinding, TheSymbolicAnswerIsTheLimitOfTheRealOne) {
  std::vector<b3pose::Pose> poses = {
      RingPose(), b3pose::CavityTouchingTheWalls("cavity.walls", 0.0),
      EncasedCubePose(), StraddlePose()};
  for (const auto& [name, shape] : CleanSolids())
    poses.push_back(b3pose::Pose{name, {{shape, false}}});
  for (const b3pose::Pose& pose : poses) {
    int checked = 0, agree = 0;
    CheckLimit(b3pose::PoseInput(pose), pose.name.c_str(), &checked, &agree);
    EXPECT_EQ(checked, kLimitChecks) << pose.name;
    EXPECT_EQ(agree, kLimitChecks) << pose.name;
  }
}

// ---------------------------------------------------------------------------
// CHECK 3 - UNANIMITY OVER EVERY (VERTEX, FACE) PAIR, NOT ONE CANDIDATE
// ---------------------------------------------------------------------------

// THE RING, WHERE THE OPERATOR READS 2 AND DROPS TWO BARS. Four components,
// every one of them 1, unanimous over all 48 `(vertex, face)` pairs. The
// operator's own answer here is `b3_ring_dissect_test`'s subject and is not
// touched by this file.
TEST(SideWinding, TheRingIsUnanimousAtOne) {
  const Readings r = ReadPose(b3pose::PoseInput(RingPose()));
  ASSERT_EQ(r.numComponent, 4);
  EXPECT_TRUE(r.EveryComponentAgrees());
  EXPECT_EQ(r.SortedComponentValues(), (std::vector<int>{1, 1, 1, 1}));
}

// THE CAVITY, WHICH READS THE ERROR THE OTHER WAY. The operator FILLS this
// cavity and publishes 1000 for a solid of `2884/3`
// (`RemoveOverlaps3.ACavityWhoseVerticesTouchTheWallsIsFilled`), so its label
// error here is LOW where the ring's is HIGH. A repair graded on one of them
// alone is graded one-directionally, and that is how the second attempt died:
// it reached 24/24 on the ring with a safety argument that had a sign.
TEST(SideWinding, TheTouchingCavityIsUnanimousAtOne) {
  const Readings r = ReadPose(
      b3pose::PoseInput(b3pose::CavityTouchingTheWalls("cavity.walls", 0.0)));
  ASSERT_EQ(r.numComponent, 2);
  EXPECT_TRUE(r.EveryComponentAgrees());
  EXPECT_EQ(r.SortedComponentValues(), (std::vector<int>{1, 1}));
}

// THE ENCASED CUBE. The cube reads 1 and each plate reads 3 - a plate's corners
// are genuinely buried under three other plates, so 3 is the truth there and
// not a defect. Unanimous in every component, on the pose where no component
// has a well-posed query POSITION at all.
TEST(SideWinding, TheEncasedCubeIsUnanimousAtOneAndThree) {
  const Impl in = b3pose::PoseInput(EncasedCubePose());
  const Readings r = ReadPose(in);
  ASSERT_EQ(r.numComponent, 7);
  EXPECT_TRUE(r.EveryComponentAgrees());
  EXPECT_EQ(r.SortedComponentValues(), (std::vector<int>{1, 3, 3, 3, 3, 3, 3}));
  // And the 1 is the CUBE's, named by a vertex only the cube has: every one of
  // its eight corners has all three coordinates in `{0, 10}` and no plate
  // corner does.
  int cube = -1;
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == vec3(0.0, 0.0, 0.0)) cube = r.component[v];
  ASSERT_GE(cube, 0) << "the cube's corner (0,0,0) is not an input vertex";
  EXPECT_EQ(r.compLo[cube], 1);
}

// THE DECLARED GAP, PINNED AS ONE. Five vertices of the straddle report BOTH 0
// and 1 across one star, and the limit check above agrees with the query on
// this pose, so both values are real. There is no single `wMinus` at such a
// vertex and no per-vertex label can carry both.
//
// THIS IS NOT A DEFECT OF THE SIDE QUERY AND IT IS NOT INTRODUCED BY IT. It is
// a property of the per-vertex two-sided label the operator carries today,
// which the query makes VISIBLE - disagreement across one star is a `deg(v)`
// query test. Closing it means labelling per face-fragment, which is a
// different chunk (`ANCHOR-DESIGN.md` section 6.2). The next lane will see this
// test red if it starts reporting one value per star, and that red is a
// question, not a failure: read the notebook before flipping it.
TEST(SideWinding, TheStraddleStarsDisagreeAndThatIsTheDeclaredGap) {
  const Impl in = b3pose::PoseInput(StraddlePose());
  const Readings r = ReadPose(in);
  ASSERT_EQ(r.numComponent, 2);
  std::vector<vec3> disagreeing;
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (r.vertLo[v] != r.vertHi[v]) {
      disagreeing.push_back(in.vertPos_[v]);
      EXPECT_EQ(r.vertLo[v], 0) << "vertex " << v;
      EXPECT_EQ(r.vertHi[v], 1) << "vertex " << v;
    }
  std::sort(disagreeing.begin(), disagreeing.end(),
            [](const vec3& a, const vec3& b) {
              return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
            });
  const std::vector<vec3> expected = {vec3(0, 0, 0), vec3(0, 0, 5),
                                      vec3(10, 0, 5), vec3(10, 10, 0),
                                      vec3(10, 10, 5)};
  EXPECT_EQ(disagreeing, expected)
      << "the straddle's set of two-valued vertices moved - read "
         "ANCHOR-DESIGN.md section 6.2 before editing this";
  // And the gap is DETECTABLE the way the design proposes to detect it: a star
  // that disagrees is found by evaluating the query at every face of one
  // vertex, which costs `deg(v)` queries.
  EXPECT_FALSE(r.EveryComponentAgrees());
}

// ---------------------------------------------------------------------------
// CHECK 4 - THE 24 PROPER SIGNED-AXIS ROTATIONS, APPLIED TO THE POSE'S PARTS
// ---------------------------------------------------------------------------

/// Apply a signed axis permutation to every PART of a pose, so the pose's exact
/// coincidences carry through unchanged. `perm` is the axis permutation and
/// `sign` its three signs; only the 24 with determinant `+1` are proper
/// rotations, and an improper one is a mirror, which is a different question.
b3pose::Pose RotatePose(const b3pose::Pose& pose, const int perm[3],
                        const double sign[3]) {
  b3pose::Pose out = pose;
  out.name = pose.name + ".rot";
  for (b3pose::PosePart& part : out.parts) {
    MeshGL64 m = part.shape.GetMeshGL64();
    for (size_t i = 0; i + 2 < m.vertProperties.size(); i += m.numProp) {
      const double v[3] = {m.vertProperties[i], m.vertProperties[i + 1],
                           m.vertProperties[i + 2]};
      for (int a = 0; a < 3; ++a)
        m.vertProperties[i + a] = sign[a] * v[perm[a]];
    }
    part.shape = Manifold(m);
  }
  return out;
}

/// The 24 proper signed-axis rotations. Six axis permutations times eight sign
/// choices, keeping the half whose determinant is `+1`.
std::vector<b3pose::Pose> Orbit(const b3pose::Pose& pose) {
  const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                          {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  std::vector<b3pose::Pose> out;
  for (const auto& p : perm) {
    // An axis permutation is even exactly when it is a cyclic rotation.
    const int parity = (p[0] == 0 && p[1] == 1) || (p[0] == 1 && p[1] == 2) ||
                               (p[0] == 2 && p[1] == 0)
                           ? 1
                           : -1;
    for (int s = 0; s < 8; ++s) {
      const double sign[3] = {(s & 1) ? -1.0 : 1.0, (s & 2) ? -1.0 : 1.0,
                              (s & 4) ? -1.0 : 1.0};
      if (parity * sign[0] * sign[1] * sign[2] < 0) continue;
      out.push_back(RotatePose(pose, p, sign));
    }
  }
  return out;
}

TEST(SideWinding, TheOrbitHasTwentyFourProperRotations) {
  EXPECT_EQ(Orbit(RingPose()).size(), 24u);
}

// THE SIDE QUERY IS FRAME INDEPENDENT, MEASURED THE WAY A GATE WOULD MEASURE
// IT. The winding at a point does not depend on the frame; the `+Z` ray is only
// the instrument, and the symbolic perturbation is what makes that ray generic.
// So the orbit must give ONE READING, not 24 - and the reading must be the same
// unanimous 1 in each of them. Six of 24 frames lost a bar under attempt 2,
// which is what a per-frame reading looks like when it is wrong.
TEST(SideWinding, TheRingReadsTheSameInAllTwentyFourFrames) {
  for (const b3pose::Pose& frame : Orbit(RingPose())) {
    const Readings r = ReadPose(b3pose::PoseInput(frame));
    ASSERT_EQ(r.numComponent, 4);
    EXPECT_TRUE(r.EveryComponentAgrees()) << frame.name;
    EXPECT_EQ(r.SortedComponentValues(), (std::vector<int>{1, 1, 1, 1}));
  }
}

// THE OPERATOR'S OWN ORBIT TEST. It was written to catch a frame-dependent
// pass/fail receipt for one rigid ring, whichever verdict direction it takes.
// Its old all-unresolved pin stopped grading that property when the home frame
// began to resolve.
//
// THE HOME RESOLUTION IS NOT A SUCCESS PIN. On the diagonal from `(0,2,0)` to
// `(6,2,2)`, the production walk carries `0, -1, 0` where the box truth is
// `1, 0, 1`. Every inclusion decision on that edge is inverted. The walk only
// arrives because its two endpoint errors match, then the coplanar handoff
// delivers the correct final volume. Equality below deliberately accepts
// uniform resolution or uniform refusal. It does not call either one correct.
// The evidence does not distinguish a correct walk from cancellation in any
// other resolving frame, so none receives a success pin. The mixed receipts
// keep this covariance property red.
TEST(SideWinding, TheRingFailsInAllTwentyFourFrames) {
  const b3pose::PoseRecord base = b3pose::RunPose(RingPose());
  const std::vector<b3pose::Pose> frames = Orbit(RingPose());
  for (size_t i = 0; i < frames.size(); ++i) {
    const b3pose::Pose& frame = frames[i];
    const b3pose::PoseRecord rec = b3pose::RunPose(frame);
    EXPECT_EQ(rec.resolved, base.resolved)
        << "frame " << i << " (" << frame.name
        << "): one rigid ring has a frame-dependent receipt";
    EXPECT_FALSE(rec.wrong) << frame.name;
    // The rotation is an isometry, so it cannot have changed the truth.
    EXPECT_DOUBLE_EQ(rec.truthVolume, base.truthVolume) << frame.name;
    EXPECT_EQ(rec.truthGenus, base.truthGenus) << frame.name;
  }
}

// ---------------------------------------------------------------------------
// CHECK 4b - THE FRAME AND THE NUMBERING ARE TWO VARIABLES, NOT ONE
// ---------------------------------------------------------------------------

/// The signed axis permutation as a linear map, so the SAME 24 frames can be
/// applied to an assembled `Impl` instead of to a pose's parts. Same convention
/// as `RotatePose`: `new[a] = sign[a] * old[perm[a]]`.
mat3x4 FrameMatrix(const int perm[3], const double sign[3]) {
  mat3x4 m(0.0);
  for (int a = 0; a < 3; ++a) m[perm[a]][a] = sign[a];
  return m;
}

/// The 24 frames as matrices, in `Orbit`'s own order, so a frame index means
/// the same thing in both. One list, two consumers - `Orbit` builds poses from
/// it and this builds maps.
std::vector<mat3x4> OrbitMatrices() {
  const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                          {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  std::vector<mat3x4> out;
  for (const auto& p : perm) {
    const int parity = (p[0] == 0 && p[1] == 1) || (p[0] == 1 && p[1] == 2) ||
                               (p[0] == 2 && p[1] == 0)
                           ? 1
                           : -1;
    for (int s = 0; s < 8; ++s) {
      const double sign[3] = {(s & 1) ? -1.0 : 1.0, (s & 2) ? -1.0 : 1.0,
                              (s & 4) ? -1.0 : 1.0};
      if (parity * sign[0] * sign[1] * sign[2] < 0) continue;
      out.push_back(FrameMatrix(p, sign));
    }
  }
  return out;
}

/// The pose's own vertex positions, sorted, so two inputs can be compared
/// without going through either one's INDEXING.
std::vector<vec3> SortedPositions(const Impl& in) {
  std::vector<vec3> out(in.vertPos_.begin(), in.vertPos_.end());
  std::sort(out.begin(), out.end(), [](const vec3& a, const vec3& b) {
    return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
  });
  return out;
}

/// Every triangle named by its three corner POSITIONS, sorted within the
/// triangle and then across the list. Same reason as above: this is the
/// "is it the same mesh" question asked without reference to any numbering.
std::vector<std::array<vec3, 3>> SortedTriangles(const Impl& in) {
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

/// Every `SelfIntersect12` row named only by the physical source edge and
/// pierced face. The two edge endpoints and three face corners are sorted by
/// position. Duplicate rows remain duplicates. This deliberately grades row
/// existence, not `x12` or `v12`, whose spelling can depend on orientation.
using PhysicalIntersectionKey = std::array<double, 15>;
std::vector<PhysicalIntersectionKey> PhysicalIntersectionRows(const Impl& in) {
  const auto lex = [](const vec3& a, const vec3& b) {
    return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
  };
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  std::vector<PhysicalIntersectionKey> out;
  for (const std::array<int, 2>& pair : x.p1q2) {
    std::array<vec3, 2> edge = {
        in.vertPos_[in.halfedge_.Start(pair[0])],
        in.vertPos_[in.halfedge_.End(pair[0])],
    };
    if (lex(edge[1], edge[0])) std::swap(edge[0], edge[1]);
    std::array<vec3, 3> face;
    for (int k = 0; k < 3; ++k)
      face[k] = in.vertPos_[in.halfedge_.Start(3 * pair[1] + k)];
    std::sort(face.begin(), face.end(), lex);
    out.push_back({edge[0].x, edge[0].y, edge[0].z, edge[1].x, edge[1].y,
                   edge[1].z, face[0].x, face[0].y, face[0].z, face[1].x,
                   face[1].y, face[1].z, face[2].x, face[2].y, face[2].z});
  }
  std::sort(out.begin(), out.end());
  return out;
}

/// The operator's receipt plus the site it raised at, for one already-built
/// input. Deliberately NOT `b3pose::RunPose` - the whole point of the two tests
/// below is to hand the operator an `Impl` the pose machinery did not build.
std::pair<bool, std::string> RunInput(const Impl& in) {
  bool resolved = false;
  Impl out;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });
  return {resolved, raised};
}

/// The SAME mesh with a different numbering. `Manifold::Impl`'s `MeshGL`
/// constructor ends in `SortGeometry`, which Morton-sorts vertices and faces by
/// POSITION, so a round trip through `MeshGL64` renumbers an input that has
/// been moved and leaves an unmoved one alone. Nothing geometric changes and
/// the two tests below assert that rather than assuming it.
Impl Renumbered(const Impl& in) {
  return Impl{Manifold::FromImpl(std::make_shared<Impl>(in)).GetMeshGL64()};
}

// THIS TEST WAS WRITTEN TO CATCH A PURE RENUMBERING OF THE SAME PHYSICAL RING
// changing whether the operator answers and, in an assert build, where it first
// fails. `Impl::Transform` carries the assembled home numbering through each
// frame. `Renumbered` changes only the numbering, as the geometric self-checks
// below prove.
//
// THE OLD ALL-UNRESOLVED AND UNEQUAL-SITE PINS RECORDED THE DEFECT AS SUCCESS.
// The property is equality. It is checked at the final receipt and the raised
// site. It is also checked at the Release-visible producer boundary by naming
// every `SelfIntersect12` row with positions instead of indices. That extra arm
// prevents matching downstream cancellations from hiding a numbering-dependent
// crossing set.
//
// Frame 17 currently resolves with the carried numbering and refuses after
// renumbering. The evidence does not establish why the resolving arm arrives,
// so it is not pinned as correct. Equality stays red until the producer rows,
// failure site, and final receipt are all numbering-covariant.
TEST(OrbitNumbering, TheRingsFailureSiteMovesUnderARenumberingAlone) {
  const Impl home = b3pose::PoseInput(RingPose());
  const std::vector<mat3x4> frames = OrbitMatrices();
  ASSERT_EQ(frames.size(), 24u);
  for (size_t i = 0; i < frames.size(); ++i) {
    const Impl raw = home.Transform(frames[i]);
    const Impl renum = Renumbered(raw);
    // THE ONE NON-GEOMETRIC DRIFT, MEASURED AND THEN REMOVED SO THE COMPARISON
    // HAS ONE VARIABLE. `Impl::Transform` sets `epsilon_ *= SpectralNorm(...)`,
    // and the spectral norm of a SIGNED PERMUTATION does not come out exactly
    // `1.0` in binary64 - measured, frames 13 and 14 of these 24 land 2 ulp
    // high (6.0000000000000019e-12 against 6.0000000000000003e-12) and the
    // other 22 are bit-identical. That is a second variable, so it is written
    // out here rather than tolerated, and `rawOpenBag` below proves it decides
    // nothing.
    Impl kept = raw;
    kept.epsilon_ = renum.epsilon_;
    // THE FIXTURE'S OWN SELF-CHECK: the two are the same mesh, differing only
    // in how its vertices and faces are numbered.
    ASSERT_EQ(kept.NumVert(), renum.NumVert()) << i;
    ASSERT_EQ(kept.NumTri(), renum.NumTri()) << i;
    ASSERT_EQ(SortedPositions(kept), SortedPositions(renum)) << i;
    ASSERT_EQ(SortedTriangles(kept), SortedTriangles(renum)) << i;
    ASSERT_EQ(kept.epsilon_, renum.epsilon_) << i;
    // ...and the comparison can fail: the home pose is a different solid in
    // every frame but the identity.
    if (i > 0) {
      EXPECT_NE(SortedPositions(home), SortedPositions(kept)) << i;
    }
    const std::vector<PhysicalIntersectionKey> keptRows =
        PhysicalIntersectionRows(kept);
    const std::vector<PhysicalIntersectionKey> renumRows =
        PhysicalIntersectionRows(renum);
    EXPECT_TRUE(keptRows == renumRows)
        << "frame " << i
        << ": renumbering changed the physical SelfIntersect12 row multiset "
        << keptRows.size() << " versus " << renumRows.size();
    const auto a = RunInput(kept);
    const auto b = RunInput(renum);
    EXPECT_EQ(a.first, b.first)
        << "frame " << i << ": renumbering changed the operator's receipt";
    EXPECT_EQ(a.second, b.second)
        << "frame " << i << ": renumbering changed the first failure site";
    // The same receipt with the two ulp left in proves the normalization above
    // is not what decides either the final bit or the first raised site.
    EXPECT_EQ(RunInput(raw), a) << "frame " << i;
  }
}

// AND THE SAME LEVER MOVES THE RECEIPT ITSELF ON A POSE THAT ANSWERS, WHICH IS
// WHY THIS IS NOT A CURIOSITY ABOUT THE RING. `reflex.notch.69` resolves at
// home and `TwinHunter.TheReflexMirrorTwinIsFoundFromBothSides` records ELEVEN
// of its twelve isometries failing. NINE OF THOSE ELEVEN RESOLVE when the same
// isometry is applied to the assembled input instead of to the pose's parts -
// `mirror.x`, `mirror.y`, `mirror.z`, `point`, `half.x`, `half.y`, `half.z`,
// `quarter.x` and `quarter.z`. Measured at this tip, DEBUG+ASSERT,
// `MANIFOLD_PAR=OFF`, with the same four self-checks as above green on all
// twelve. It was FOUR until 2026-08-14; see the re-pin note below.
//
// SO A PURE RENUMBERING OF THE INPUT FLIPS `resolved`. That is a stronger
// statement than "the answer is frame dependent" and it is a different
// statement: two of the twelve fail in BOTH numberings, so there is a real
// frame dependence underneath, and the renumbering adds seven more. It was
// seven-in-both and four more from the renumbering until 2026-08-14.
//
// PINNED AS IT BEHAVES, AND THE DIRECTION OF A RED IS THE POINT. If the two
// lists converge that is the win - name the isometries that stopped moving. If
// `kept` shrinks, a pose that answered has stopped answering.
//
// RE-PINNED 2026-08-14 (`cru-step-authority`), AND BOTH LISTS GREW, WHICH IS
// THE WINNING DIRECTION ON BOTH HALVES. The same-facing coincidence's chord
// arm takes `kept` from FOUR of twelve to NINE - `mirror.z`, `point`,
// `half.x`, `half.y` and `quarter.x` join - and `renum` from ZERO to TWO,
// `mirror.z` and `quarter.x`. Nothing left either list, so no frame that
// answered has stopped answering. (`swap.xy` is in both lists and always was;
// the twelfth entry of each is it.) The two lists are still DIFFERENT, so the
// finding this test exists for stands: a pure renumbering of the input still
// flips `resolved` on seven of the twelve frames, down from ten.
TEST(OrbitNumbering, ARenumberingAloneFlipsTheOperatorsReceipt) {
  const char* names[12] = {"mirror.x",  "mirror.y",  "mirror.z", "point",
                           "half.x",    "half.y",    "half.z",   "quarter.x",
                           "quarter.y", "quarter.z", "cycle",    "swap.xy"};
  // The twin hunter's own twelve isometries, in its own order and convention
  // (`b3twin::Isometry(name, a0, a1, a2, s0, s1, s2)`).
  const int axis[12][3] = {{0, 1, 2}, {0, 1, 2}, {0, 1, 2}, {0, 1, 2},
                           {0, 1, 2}, {0, 1, 2}, {0, 1, 2}, {0, 2, 1},
                           {2, 1, 0}, {1, 0, 2}, {2, 0, 1}, {1, 0, 2}};
  const double sign[12][3] = {{-1, 1, 1},   {1, -1, 1},  {1, 1, -1},
                              {-1, -1, -1}, {1, -1, -1}, {-1, 1, -1},
                              {-1, -1, 1},  {1, -1, 1},  {1, 1, -1},
                              {-1, 1, 1},   {1, 1, 1},   {1, 1, 1}};
  const b3pose::Pose* target = nullptr;
  const std::vector<b3pose::Pose> reflex = b3pose::ReflexPoses();
  for (const b3pose::Pose& pose : reflex)
    if (pose.name == "reflex.notch.69") target = &pose;
  ASSERT_NE(target, nullptr) << "reflex.notch.69 left the family";
  const Impl home = b3pose::PoseInput(*target);
  EXPECT_TRUE(RunInput(home).first) << "reflex.notch.69 stopped resolving at "
                                       "home - that is a regression somewhere "
                                       "else and this test is downstream of it";
  std::vector<std::string> keptResolves, renumResolves;
  for (int i = 0; i < 12; ++i) {
    const Impl kept = home.Transform(FrameMatrix(axis[i], sign[i]));
    const Impl renum = Renumbered(kept);
    ASSERT_EQ(kept.NumVert(), renum.NumVert()) << names[i];
    ASSERT_EQ(kept.NumTri(), renum.NumTri()) << names[i];
    ASSERT_EQ(SortedPositions(kept), SortedPositions(renum)) << names[i];
    ASSERT_EQ(SortedTriangles(kept), SortedTriangles(renum)) << names[i];
    ASSERT_EQ(kept.epsilon_, renum.epsilon_) << names[i];
    EXPECT_NE(SortedPositions(home), SortedPositions(kept)) << names[i];
    if (RunInput(kept).first) keptResolves.push_back(names[i]);
    if (RunInput(renum).first) renumResolves.push_back(names[i]);
  }
  // RE-PINNED 2026-08-15 (`cru-bothends-land`), AND BOTH LISTS GREW AGAIN -
  // `kept` 10 -> 11 (`cycle` joins) and `renum` 3 -> 12, THE FULL TWELVE.
  // Nothing left either list. The both-ends delivery removes
  // `Halfedges::IsForward` - a comparison of two VERTEX INDICES - from which
  // end of an in-plane clip gets delivered, and a pure renumbering is exactly
  // a change of vertex indices, so the renumbered arm losing its dependence is
  // the mechanism rather than a coincidence.
  //
  // RE-PINNED 2026-08-22 (`cru-claude-fa2`), ON A RED, AND IT IS THE WIN THIS
  // TEST'S OWN MESSAGE NAMED. The last residue was ONE isometry in the kept
  // numbering, `quarter.y` - the renumbered input answered there and the
  // original did not - and the old text called it "the next address". It is
  // closed. **BOTH LISTS ARE NOW THE FULL TWELVE**, which the deleted
  // `EXPECT_NE`'s own failure message defines as the winning outcome:
  // *"If both lists are the full twelve that is the win"*. Nothing left either
  // list.
  //
  // THE MECHANISM IS THE ONE THIS FILE ALREADY POINTS AT, one stage further
  // back. `Kernel12`'s in-plane arm no longer keeps `Intersect`'s constructed
  // point when the `+z`-chart count is nonzero, so an in-plane row's point is
  // now always an END of that row's own clip. Check 4c below is about WHICH end
  // the list carries; this was about the point not being an end at all.
  //
  // AND THE GAIN IS HONEST, GRADED RATHER THAN COUNTED. Under `quarter.y` in
  // the kept numbering the base publishes the pass-through - `resolved = 0`,
  // volume 64, two components, genus -1, symmetric difference -5 against a
  // truth of 59 - and this tip publishes **volume 59, symmetric difference 0,
  // genus 0, one component**, manifold and 2-manifold. Measured by swapping
  // `libmanifold.so` under one probe binary with md5s proving the swap both
  // ways.
  //
  // WHY THE THREE ASSERTIONS ARE WHAT THEY ARE. The relaxed bar (preamble
  // 8.858045) permits a rotation or a renumbering to produce a DIFFERENT valid
  // solid, so this test must not require the two numberings to correspond. It
  // does not: it requires each of the twelve isometries to ANSWER in each
  // numbering, and "no answer at all" is a failure under every bar. The list
  // equality below is therefore a claim about answering, not about output
  // structure - no genus, component count, face mapping or vertex
  // correspondence is asserted anywhere in it.
  //
  // THE DIRECTION OF A RED IS STILL THE POINT. If either list SHRINKS, a pose
  // that answered has stopped answering and that is a regression. There is no
  // longer a way for this test to be green while a numbering-dependent receipt
  // survives on this pose, which is what the old unequal-lists pin allowed.
  const std::vector<std::string> allTwelve(names, names + 12);
  EXPECT_EQ(keptResolves, allTwelve)
      << "an isometry of reflex.notch.69 stopped answering in the carried "
         "numbering";
  EXPECT_EQ(renumResolves, allTwelve)
      << "an isometry of reflex.notch.69 stopped answering after a pure "
         "renumbering";
  EXPECT_EQ(keptResolves, renumResolves)
      << "a pure renumbering of reflex.notch.69 again changes WHETHER the "
         "operator answers on some isometry. This asserts only that both "
         "answer - a different valid solid on the two sides is permitted";
}

// ---------------------------------------------------------------------------
// CHECK 4c - WHICH END OF AN IN-PLANE CLIP THE CROSSING LIST CARRIES IS
// DECIDED BY A COMPARISON OF TWO VERTEX INDICES
// ---------------------------------------------------------------------------
//
// `ARenumberingAloneFlipsTheOperatorsReceipt` above says the RECEIPT moves
// under a renumbering. This says WHERE, and it stops one stage after the
// producer instead of at the far end of the operator, so a repair can be graded
// without reading eleven assertions.
//
// THE MECHANISM. `Kernel12`'s in-plane arm (`boolean3.cpp`, the
// `Tie::kAsksEdgeInFacePlane` block) sets the row's point to `seg.pos[0]`, and
// `InPlaneMeet` parameterizes the clip by `t` along
// `Start(edge) -> End(edge)` - so `pos[0]` is the clip's low end IN THE STORED
// HALFEDGE'S OWN DIRECTION. Which of an edge's two halfedges is stored is
// `Halfedges::IsForward` (`src/shared.h`), which is `Start(idx) < End(idx)`: a
// comparison of two VERTEX INDICES. Renumber the input and the same clip is
// named by its OTHER end.
//
// WHY IT IS NOT A HARMLESS CONVENTION. `AppendRowDelivery`
// (`boolean_result.cpp`, grep `ownCutDropped`) grades the row's OWN end and the
// clip's other end with DIFFERENT rules - `buriedOutsideTheClip` is asked of
// the own end only, and `grazed = seg.crossed[mine]` gives the own end the
// whole graze-and-wedge treatment that the other end never gets. So swapping
// which physical end is "own" changes the answer, which is what the receipt
// test above measures at the far end. `cru-index-keyed-notebook.md` has the
// dissection: on `reflex.notch.69` under `mirror.x` the point `(-2,3.5,2)`
// is dropped as buried when it is the own end and kept when it is the other.
//
// PINNED AS IT BEHAVES. A RED HERE IS THE WIN, and it must be read as one: if
// the two lists stop disagreeing, the in-plane row's point has stopped
// depending on the numbering and this test should be inverted, not deleted.
// The two ASSERTs above the interesting line are the falsifiers - the two runs
// must always agree on WHICH (edge, face) pairs are recorded, and every
// disagreement must be a row whose two points are the two ends of ONE clip.
TEST(OrbitNumbering, AnInPlaneRowsPointIsKeyedByTheHalfedgeDirection) {
  const b3pose::Pose* target = nullptr;
  const std::vector<b3pose::Pose> reflex = b3pose::ReflexPoses();
  for (const b3pose::Pose& pose : reflex)
    if (pose.name == "reflex.notch.69") target = &pose;
  ASSERT_NE(target, nullptr) << "reflex.notch.69 left the family";
  const int mirrorX[3] = {0, 1, 2};
  const double negX[3] = {-1.0, 1.0, 1.0};
  const Impl kept =
      b3pose::PoseInput(*target).Transform(FrameMatrix(mirrorX, negX));
  const Impl renum = Renumbered(kept);
  ASSERT_EQ(SortedPositions(kept), SortedPositions(renum));
  ASSERT_EQ(SortedTriangles(kept), SortedTriangles(renum));

  // A row named without reference to either input's numbering: the source
  // edge by its two endpoint positions in lex order, the face by its canonical
  // corner cycle (the same rotation-free spelling `HasCoincidentSheet` uses).
  struct Row {
    std::array<vec3, 2> edge;
    std::array<vec3, 3> face;
    int edgeIdx;
    int faceIdx;
    int x12;
    vec3 point;
  };
  const auto lex = [](const vec3& a, const vec3& b) {
    return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
  };
  const auto rowsOf = [&](const Impl& in) {
    const manifold::Intersections x = manifold::SelfIntersect12(in);
    std::vector<Row> out;
    for (size_t k = 0; k < x.p1q2.size(); ++k) {
      Row r;
      r.edgeIdx = x.p1q2[k][0];
      r.faceIdx = x.p1q2[k][1];
      r.edge = {in.vertPos_[in.halfedge_.Start(r.edgeIdx)],
                in.vertPos_[in.halfedge_.End(r.edgeIdx)]};
      if (lex(r.edge[1], r.edge[0])) std::swap(r.edge[0], r.edge[1]);
      std::array<vec3, 3> c;
      for (int i = 0; i < 3; ++i)
        c[i] = in.vertPos_[in.halfedge_.Start(3 * r.faceIdx + i)];
      int first = 0;
      for (int i = 1; i < 3; ++i)
        if (lex(c[i], c[first])) first = i;
      for (int i = 0; i < 3; ++i) r.face[i] = c[(first + i) % 3];
      r.x12 = x.x12[k];
      r.point = x.v12[k];
      out.push_back(r);
    }
    std::sort(out.begin(), out.end(), [&](const Row& a, const Row& b) {
      return std::tie(a.edge[0].x, a.edge[0].y, a.edge[0].z, a.edge[1].x,
                      a.edge[1].y, a.edge[1].z, a.face[0].x, a.face[0].y,
                      a.face[0].z, a.face[1].x, a.face[1].y, a.face[1].z) <
             std::tie(b.edge[0].x, b.edge[0].y, b.edge[0].z, b.edge[1].x,
                      b.edge[1].y, b.edge[1].z, b.face[0].x, b.face[0].y,
                      b.face[0].z, b.face[1].x, b.face[1].y, b.face[1].z);
    });
    return out;
  };
  const std::vector<Row> a = rowsOf(kept);
  const std::vector<Row> b = rowsOf(renum);

  // FALSIFIER 1 - the two runs record the SAME (edge, face) pairs. If they did
  // not, the difference below would not be about which END is named and this
  // whole reading would be wrong.
  ASSERT_EQ(a.size(), b.size());
  ASSERT_FALSE(a.empty());
  for (size_t i = 0; i < a.size(); ++i) {
    ASSERT_EQ(a[i].edge, b[i].edge) << i;
    ASSERT_EQ(a[i].face, b[i].face) << i;
  }

  std::vector<size_t> moved;
  for (size_t i = 0; i < a.size(); ++i)
    if (a[i].point != b[i].point) moved.push_back(i);

  // FALSIFIER 2 - every row whose point moved is an IN-PLANE row, and the two
  // points are the two ends of ONE clip. A transverse crossing is one point by
  // theorem and must never move; a moved point that is not a clip end would be
  // a different defect wearing this one's clothes.
  for (const size_t i : moved) {
    EXPECT_EQ(a[i].x12, 0) << "row " << i << " moved and is not in-plane";
    EXPECT_EQ(b[i].x12, 0) << "row " << i << " moved and is not in-plane";
    const manifold::InPlaneSegment sa =
        manifold::InPlaneMeet(kept, a[i].edgeIdx, a[i].faceIdx);
    const manifold::InPlaneSegment sb =
        manifold::InPlaneMeet(renum, b[i].edgeIdx, b[i].faceIdx);
    ASSERT_TRUE(sa.ok) << i;
    ASSERT_TRUE(sb.ok) << i;
    EXPECT_EQ(a[i].point, sa.pos[0]) << i;
    EXPECT_EQ(b[i].point, sb.pos[0]) << i;
    // ...and they are the SAME clip, named from its two ends.
    EXPECT_EQ(a[i].point, sb.pos[1]) << i;
    EXPECT_EQ(b[i].point, sa.pos[1]) << i;
  }

  // NINE of the 36 rows move, measured at `0a14b05c`. The COUNT is not
  // pinned - it is a
  // property of this one pose's triangulation and pinning it would red on any
  // unrelated change to the crossing list - but it is written down so a reader
  // knows the loop above is not vacuous, and flipping this line to
  // `EXPECT_TRUE` reds with `Which is: 9`.
  EXPECT_FALSE(moved.empty())
      << "the in-plane crossing list has stopped depending on the input's "
         "numbering. That is the WIN this test is waiting for - invert it, "
         "say which mechanism fixed it, and re-pin";
}

// ---------------------------------------------------------------------------
// CHECK 4d - THE TWO ENDS OF ONE CLIP LIE ON TWO DIFFERENT NEIGHBOUR FACES, SO
// AN ENUMERATION RUN AT ONE END CANNOT NAME WHAT THE OTHER END BOUNDS
// ---------------------------------------------------------------------------
//
// The check above says WHICH end the crossing list names is decided by a vertex
// index comparison. This one says why that matters for the SECOND of
// `AppendRowDelivery`'s two asymmetries - the one `cru-own-second` measured and
// did not repair.
//
// `AppendRowDelivery` sets `grazed = seg.crossed[mine]` and then runs the
// four-face wedge enumeration off THAT halfedge: the row's point bounds a piece
// of each pair made from the source edge's two faces and the face ACROSS the
// halfedge the clip end sits on. The other end gets exactly ONE delivery, the
// chord's, on the row's own key.
//
// THAT IS ONLY HARMLESS IF THE TWO ENDS SIT ON THE SAME NEIGHBOUR. They do not,
// and they cannot in general: the ends are where the source edge ENTERS and
// LEAVES one triangle of the coincident sheet, so they are on two different
// halfedges of it by construction. `InPlaneMeet` fills `crossed[0]` and
// `crossed[1]` from two different iterations of one loop over the face's three
// halfedges, and the loop cannot write the same halfedge to both (`ha`/`hb`
// take opposite signs at the two ends).
//
// MEASURED CONSEQUENCE, `cru-own-second` at `457b78a5`, Release, on this pose:
// `kFacePairSegmentParity` reports FOUR odd face pairs, and TWO of them are
// named exactly by a far end this enumeration never reaches -
//
//     clip {he 14, face 26}  far end (2, 0.5, 2)   neighbour face 10
//                            odd pair (4, 10) carries ONE point, at
//                            (1.5, 0.5, 2), on the same line
//     clip {he 76, face 26}  far end (2, 2, 0.5)   neighbour face 17
//                            odd pair (5, 17) carries ONE point, at
//                            (0.5, 2, 0.5), on the same line
//
// - both faces of each odd pair being the source edge's own coplanar face and
// the far end's neighbour. The other two odd pairs are not named by any far end
// on this pose and are a separate question.
//
// THE SCOPE IS ALREADY COMPUTED BESIDE THE GAP. The own end of `{he 14,
// face 26}` runs into face 22, which is COPLANAR - the sheet continues, and
// `ClipEndLeavesTheSheet` (since deleted) read false there (`insideSheet0`).
// The far end runs into face 10, which is not, and it read true. So the
// ends that owe the enumeration are exactly the ends that LEAVE THE SHEET, and
// that predicate is already called on both ends two lines above the split.
//
// WHAT THIS TEST WOULD READ IF THE CLAIM WERE FALSE: the two neighbour faces
// would be equal, the own end's enumeration would already name every pair the
// clip bounds, and there would be no gap to close. Flipping the `EXPECT_NE`
// below to `EXPECT_EQ` reds on both witnesses with the measured face numbers.
// The clip search is by POSITION and by exact plane membership - every
// coordinate in this pose is a half-integer, so both tests are exact - and it
// asserts it found something, so it cannot pass by finding nothing.
TEST(OrbitNumbering, TheTwoEndsOfOneClipNameTwoDifferentNeighbourFaces) {
  const b3pose::Pose* target = nullptr;
  const std::vector<b3pose::Pose> reflex = b3pose::ReflexPoses();
  for (const b3pose::Pose& pose : reflex)
    if (pose.name == "reflex.mirror.6") target = &pose;
  ASSERT_NE(target, nullptr) << "reflex.mirror.6 left the family";
  const Impl in = b3pose::PoseInput(*target);
  const manifold::Intersections x = manifold::SelfIntersect12(in);

  // Every clip with BOTH ends interior to the pierced face, named by the two
  // end positions rather than by any index.
  struct Clip {
    vec3 lo, hi;
    int neighbourLo, neighbourHi;
  };
  std::vector<Clip> clips;
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int edge = x.p1q2[k][0];
    const int face = x.p1q2[k][1];
    const vec3 c0 = in.vertPos_[in.halfedge_.Start(3 * face)];
    const vec3 c1 = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
    const vec3 c2 = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
    const vec3 n = la::cross(c1 - c0, c2 - c0);
    const vec3 a = in.vertPos_[in.halfedge_.Start(edge)];
    const vec3 b = in.vertPos_[in.halfedge_.End(edge)];
    // The row's source edge lies exactly in the pierced face's plane. This is
    // the fixture's own filter, not a second implementation of the operator's:
    // it selects which rows to ASK `InPlaneMeet` about and decides nothing.
    if (la::dot(n, a - c0) != 0.0 || la::dot(n, b - c0) != 0.0) continue;
    const manifold::InPlaneSegment seg = manifold::InPlaneMeet(in, edge, face);
    if (!seg.ok || seg.crossed[0] < 0 || seg.crossed[1] < 0) continue;
    clips.push_back({seg.pos[0], seg.pos[1],
                     in.halfedge_.Pair(seg.crossed[0]) / 3,
                     in.halfedge_.Pair(seg.crossed[1]) / 3});
  }
  ASSERT_FALSE(clips.empty())
      << "reflex.mirror.6 no longer carries an in-plane clip with two interior "
         "ends - the witness has moved and this test is measuring nothing";

  // THE CLAIM, over every such clip on this pose.
  for (const Clip& c : clips)
    EXPECT_NE(c.neighbourLo, c.neighbourHi)
        << "clip (" << c.lo.x << "," << c.lo.y << "," << c.lo.z << ")..("
        << c.hi.x << "," << c.hi.y << "," << c.hi.z << ")";

  // ...and the two witnesses the odd face pairs above were traced to, pinned by
  // POSITION so a renumbering cannot move them.
  int found = 0;
  for (const Clip& c : clips) {
    if (c.lo == vec3(2.0, 0.5, 1.5) && c.hi == vec3(2.0, 0.5, 2.0)) ++found;
    if (c.lo == vec3(2.0, 1.5, 0.5) && c.hi == vec3(2.0, 2.0, 0.5)) ++found;
  }
  EXPECT_EQ(found, 2)
      << "the two clips whose far ends name the odd pairs (4,10) and (5,17) "
         "are no longer where they were measured - re-dissect before trusting "
         "the paragraph above";
}

// THE OPERATOR'S OWN ORBIT TEST, HALF TWO - A POSE THAT RESOLVES TODAY. The
// same cavity with its tetrahedron half a unit clear of every wall resolves
// EXACTLY, so here the bar is the strong one: symmetric difference zero in
// every frame, same genus, same component count. Without this arm the orbit
// would only ever be measured on a pose that fails, which grades nothing about
// a working answer.
TEST(SideWinding, AResolvingPoseIsExactInAllTwentyFourFrames) {
  const b3pose::Pose pose = b3pose::CavityTouchingTheWalls("cavity.clear", 0.5);
  for (const b3pose::Pose& frame : Orbit(pose)) {
    const b3pose::PoseRecord rec = b3pose::RunPose(frame);
    ASSERT_FALSE(rec.Raised()) << frame.name << ": " << rec.raisedAt;
    EXPECT_TRUE(rec.resolved) << frame.name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << frame.name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << frame.name;
    EXPECT_EQ(rec.components, rec.truthComponents) << frame.name;
  }
}

// ---------------------------------------------------------------------------
// THE THREE IMPLEMENTATION HAZARDS, KEPT RUNNABLE
// ---------------------------------------------------------------------------

// R-A, MEASURED. Drop the exact antisymmetry of the projected edge test and a
// CLEAN SPHERE - a shape with no contact anywhere, where every answer must be 1
// - stops reading 1. The two triangles sharing an edge disagree about which
// side of it the ray passes, so the ray leaks between them and the count is
// wrong.
//
// This is why the natural spelling `Cross2(p1 - p0, v - p0)` is not in the
// query above. A build lane that writes it will pass every degenerate arm in
// this file and fail here.
TEST(SideWinding, TheEdgeTestMustBeExactlyAntisymmetric) {
  Rules dropped;
  dropped.antisymmetricEdge = false;
  const Impl in = b3pose::PoseInput(
      b3pose::Pose{"sphere32", {{Manifold::Sphere(1.0, {32}), false}}});
  const Readings r = ReadPose(in, dropped);
  ASSERT_EQ(r.numComponent, 1);
  EXPECT_FALSE(r.compLo[0] == 1 && r.compHi[0] == 1)
      << "the non-antisymmetric edge test now reads 1 everywhere on a clean "
         "sphere - if the leak is genuinely gone, say why in the notebook "
         "before deleting the rule it justifies";
}

// R-B, MEASURED, AND THE MEASUREMENT NOW HAS TWO HALVES BECAUSE R-C CHANGED
// ONE OF THEM.
//
// THE HALF THAT STILL BREAKS. Compute the first three terms as plane
// DETERMINANTS and drop the index-derived structural zeros, and a CLEAN SPHERE
// - a shape with no contact anywhere, where every answer must be 1 - stops
// reading 1. `dot(n, p - c0)` for a point `p` that IS a corner of that same
// triangle is mathematically zero and is not zero in binary64, and its rounded
// sign decides the query vertex's own star. That is the original measurement
// and it is unchanged.
//
// THE HALF THAT NO LONGER BREAKS, AND IT IS A RESULT RATHER THAN AN EROSION.
// With the height reading ON, dropping the same rule leaves the sphere reading
// 1 everywhere - measured, this lane, and it is why this arm is shaped like
// this instead of asserting a break. The reason is structural and is checked
// directly by `TheHeightReadingIsExactAtACorner` below: at a corner POSITION
// both `Interpolate` stages get `lambda == 0` and return that corner's own `z`
// unchanged, so the comparison is an exact tie. **The rounded stand-in R-B
// existed to prevent has been DELETED, not guarded.**
//
// SO WHY IS THE RULE STILL HERE. Because the exactness above is a property of
// `Interpolate`'s internals, and R-B states the structural fact directly for
// three integer comparisons. NAMING THE GAP HONESTLY: nothing detects the
// absence of the rule for the first three terms while R-C holds. What detects
// its absence is this arm's first half, and that is a claim about the
// determinant spelling.
TEST(SideWinding, TheStructuralZerosMustComeFromTheIndices) {
  const Impl in = b3pose::PoseInput(
      b3pose::Pose{"sphere32", {{Manifold::Sphere(1.0, {32}), false}}});
  Rules determinant;
  determinant.structuralZeros = false;
  determinant.heightReading = false;
  const Readings bad = ReadPose(in, determinant);
  ASSERT_EQ(bad.numComponent, 1);
  EXPECT_FALSE(bad.compLo[0] == 1 && bad.compHi[0] == 1)
      << "the computed structural zeros now read 1 everywhere on a clean "
         "sphere WITH THE DETERMINANT SPELLING - if that is real, say why in "
         "the notebook before deleting the rule it justifies";
  Rules height;
  height.structuralZeros = false;
  const Readings good = ReadPose(in, height);
  ASSERT_EQ(good.numComponent, 1);
  EXPECT_TRUE(good.compLo[0] == 1 && good.compHi[0] == 1)
      << "the height reading has stopped being exact at a corner - the first "
         "three terms now need R-B to be right rather than merely to say so, "
         "and this arm's paragraph is stale";
}

// R-C, MEASURED, AND THIS IS WHY R-B's SECOND HALF READS THE WAY IT DOES. At a
// point that IS one of the triangle's corners the height reading is EXACTLY a
// tie, and the plane determinant is not.
//
// The mechanism, and it is the whole argument: `Interpolate(aL, aR, x)` at
// `x == aL.x` has `dxL == 0`, so `lambda` is exactly 0 and it returns `aL`'s
// own `(y, z)` unchanged. At a corner that happens at BOTH stages - the
// scanline's `x = p.x` line meets the boundary AT the corner, and the second
// interpolation is then evaluated at that same point's `y` - so the returned
// `z` is the corner's `z` bit for bit and `p.z == z`.
//
// TWO DISTINCT VALUES IN THE DISTINGUISHING FIELD, which is what stops this
// being true by construction: the same corners through the determinant
// spelling produce a NONZERO on at least one corner of at least one triangle
// here, and the arm says so. The triangles cover the awkward scanline orders -
// two corners sharing an `x`, the query corner first, middle and last by `x` -
// because those are the branches that could return a different point.
TEST(SideWinding, TheHeightReadingIsExactAtACorner) {
  // Large mantissas on purpose: the exactness claimed above is about the
  // evaluation and not about small integers.
  const std::vector<std::array<vec3, 3>> tris = {
      {vec3(0.0, 0.0, 0.0), vec3(138213364.0, 127289770.0, -113955141.0),
       vec3(-61540330.0, 213827600.0, 243381137.0)},
      // Two corners sharing an x, so the short edge has no extent.
      {vec3(7.0, 1.0, 3.0), vec3(7.0, 90000001.0, -50000003.0),
       vec3(90000011.0, 5.0, 70000009.0)},
      // Nearly vertical, and the corners out of x order.
      {vec3(1e8, 3.0, 1.0), vec3(-1e8, 5.0, 123456789.0),
       vec3(1.0, 100000007.0, -87654321.0)},
  };
  const std::array<std::array<int, 3>, 6> orders = {
      {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}};
  int determinantNonzero = 0;
  for (const auto& tri : tris)
    // Every corner order, because the scanline sorts by x and a different
    // order takes a different branch to the same answer.
    for (const auto& order : orders)
      for (int k = 0; k < 3; ++k) {
        const vec3 corner[3] = {tri[order[0]], tri[order[1]], tri[order[2]]};
        const vec3 n = la::cross(corner[1] - corner[0], corner[2] - corner[0]);
        ASSERT_NE(n.z, 0.0) << "fixture triangle projects to a segment";
        bool inProjection = false;
        EXPECT_EQ(SurfaceHeightSign(corner[0], corner[1], corner[2], tri[k],
                                    &inProjection),
                  0)
            << "corner " << k << " of a triangle is not on its own surface";
        EXPECT_TRUE(inProjection) << "corner " << k << " projects outside";
        Rules determinant;
        determinant.heightReading = false;
        determinantNonzero +=
            PointHeight(corner, n, tri[k], determinant) != 0.0;
      }
  EXPECT_GT(determinantNonzero, 0)
      << "the determinant spelling is now exact at every corner of every "
         "fixture triangle too - this arm can no longer tell the two forms "
         "apart, so pick a sharper triangle before trusting it";
}

// THE INDEPENDENT MODEL AND PRODUCTION DISAGREE HERE. The old 600,238-case
// sample never reversed a midpoint edge, so it could not see this. Three real
// ordering choices separate the graphs: x-sorted endpoints here versus vertex
// index order in `LoadFaceEdges`, `Interpolate` selecting its second endpoint
// at an exact midpoint, and `Kernel02` receiving the short edge before the
// long edge for its second interpolation.
//
// This arm pins both spellings and then reaches shipped production through
// `Impl::PointWinding`. The raw tetrahedron avoids MeshGL ingestion changing
// the directed vertex indices. Its top face is the witness and the query is
// just below production's rounded height, so shipped production reads winding
// one. If either convention changes, this test must be reconsidered rather
// than silently claiming the two are identical again.
TEST(SideWinding, TheIndependentHeightModelHasADirectedProductionDivergence) {
  const vec3 c0(1.0, 0.0, 1e16);
  const vec3 c1(0.75, 1.0, 4.0);
  const vec3 c2(0.0, 0.0, 1.0);
  const vec3 p(0.5, 0.25, 0x1.6345785d8a003p+51);

  // Pin the independent model's exact tie and domain at the supplied witness.
  bool inProjection = false;
  EXPECT_EQ(SurfaceHeightSign(c0, c1, c2, p, &inProjection), 0);
  EXPECT_TRUE(inProjection);

  // Pin the directed intermediate that the old same-order sample omitted.
  const vec2 modelLong = Interpolate(c2, c0, p.x);
  const vec2 productionLong = Interpolate(c0, c2, p.x);
  EXPECT_DOUBLE_EQ(modelLong[1], 0x1.1c37937e08p+52);
  EXPECT_DOUBLE_EQ(productionLong[1], 0x1.1c37937e08001p+52);

  // The short edge is bit-identical in both directions on this witness.
  const vec2 modelShort = Interpolate(c2, c1, p.x);
  const vec2 productionShort = Interpolate(c1, c2, p.x);
  EXPECT_DOUBLE_EQ(modelShort[1], 0x1.8p+1);
  EXPECT_DOUBLE_EQ(productionShort[1], 0x1.8p+1);

  // Pin the final one-ulp separation and production's ordinary less-than arm.
  const double modelZ =
      Interpolate(vec3(modelLong[0], modelLong[1], modelLong[1]),
                  vec3(modelShort[0], modelShort[1], modelShort[1]), p.y)[1];
  const double productionZ = Interpolate(
      vec3(productionShort[0], productionShort[1], productionShort[1]),
      vec3(productionLong[0], productionLong[1], productionLong[1]), p.y)[1];
  EXPECT_DOUBLE_EQ(modelZ, p.z);
  EXPECT_DOUBLE_EQ(productionZ, 0x1.6345785d8a004p+51);
  EXPECT_LT(p.z, productionZ);

  // Exercise the shipped aggregate too, not only the documented edge graph.
  Impl production;
  production.vertPos_ =
      Vec<vec3>(std::vector<vec3>{c0, c1, c2, vec3(0.5, 0.25, -1e16)});
  production.CreateHalfedges(Vec<ivec3>(std::vector<ivec3>{
      ivec3(0, 1, 2), ivec3(0, 3, 1), ivec3(1, 3, 2), ivec3(2, 3, 0)}));
  production.CalculateBBox();
  production.InitializeOriginal();
  production.SetFaceAndVertNormals();
  Vec<Box> faceBox;
  Vec<uint32_t> faceMorton;
  production.GetFaceBoxMorton(faceBox, faceMorton);
  production.SortFaces(faceBox, faceMorton);
  production.collider_ = Collider(faceBox, faceMorton);
  const Vec<int> winding =
      production.PointWinding(VecView<const vec3>(&p, static_cast<size_t>(1)));
  ASSERT_EQ(winding.size(), 1u);
  EXPECT_EQ(winding[0], 1);
}

// ---------------------------------------------------------------------------
// THE GATE'S TWO DIRECTION-TERM WITNESSES, TURNED FROM A BREAK INTO AN ARM
// ---------------------------------------------------------------------------

// THE INPUT BOTH ARMS BELOW ARE BUILT FROM, and it is not this file's
// invention. `cru-anchor-gate2` found it by a deterministic exact-rational
// search against the first version of the side query, and it is the reason
// term 0 stopped being a determinant. At the STORED binary64 values:
//
//     exact   dot(cross(c1-c0, c2-c0), q-c0)  =  -3115607196955875 / 33554432
//                                             =  -92852330.11710271
//     rounded same expression                 =  +268435456
//
// The exact value says `q` is BELOW that plane - by 2.4835e-9 of height, 0.33
// of one ulp of `q.z`, in a model 4.9e8 across - and the rounded one says
// ABOVE. `q.xy` is strictly inside the projected triangle (all three exact
// `orient2` are +1.246e16), so the height reading is defined there and returns
// BELOW.
constexpr vec3 kWitnessC0(0.0, 0.0, 0.0);
constexpr vec3 kWitnessC1(138213364.0, 127289770.0, -113955141.0);
constexpr vec3 kWitnessC2(-61540330.0, 213827600.0, 243381137.0);
constexpr vec3 kWitnessQ(25557678.0, 113705790.0, 43141998.666666664);

/// The plane sequence asked of one synthetic configuration: `g` is the witness
/// triangle and `(v, b, c)` are the query's three points, each flagged as a
/// corner of `g` or not. `t3` is built from the points exactly as `SideWinding`
/// builds it, so nothing here is a shape the query cannot produce.
int WitnessPlaneSign(const vec3& v, const vec3& b, const vec3& c,
                     const bool isCorner[3], Rules rules) {
  const vec3 corner[3] = {kWitnessC0, kWitnessC1, kWitnessC2};
  const vec3 n = la::cross(corner[1] - corner[0], corner[2] - corner[0]);
  const vec3 pt[3] = {v, b, c};
  const vec3 t3 = -la::cross(b - v, c - v);
  return PlaneSign(corner, n, pt, isCorner, t3, false, rules);
}

// TERM 1 DECIDES ALONE, AND IT USED TO DECIDE WRONG. `cru-sign-gate` entry 5:
// `LexSign` means any term decides alone whenever all its predecessors are
// zero, and term 1 does so whenever `g` contains the query VERTEX but not the
// query's `b`. Set `v` to the witness triangle's own corner `c0` - so R-B
// zeroes term 0 structurally - and `b` to `q`. The exact term 1 is then the
// negative determinant quoted above, and the shipped `dot(n, t1)` was
// `+268435456`, so the sequence returned POSITIVE where the truth is NEGATIVE.
//
// WHAT MAKES THIS ARM NON-VACUOUS: it pins the wrong answer as well as the
// right one. If the numbers ever stop being a witness - if the determinant
// spelling becomes correct here - the first expectation reds and says so,
// rather than the arm passing for the wrong reason.
TEST(SideWinding, TheGateTermOneWitnessNowReadsBelow) {
  const bool isCorner[3] = {true, false, true};
  const vec3 n = la::cross(kWitnessC1 - kWitnessC0, kWitnessC2 - kWitnessC0);
  EXPECT_DOUBLE_EQ(la::dot(n, kWitnessQ - kWitnessC0), 268435456.0)
      << "the determinant no longer reads +268435456 on the gate's own "
         "numbers - this is no longer the witness the paragraph above "
         "describes";
  Rules determinant;
  determinant.heightReading = false;
  EXPECT_EQ(WitnessPlaneSign(kWitnessC0, kWitnessQ, kWitnessC1, isCorner,
                             determinant),
            1)
      << "the determinant spelling has stopped getting this wrong";
  EXPECT_EQ(
      WitnessPlaneSign(kWitnessC0, kWitnessQ, kWitnessC1, isCorner, Rules()),
      -1)
      << "term 1 is back to a direction determinant and the gate's witness is "
         "broken again";
}

// TERM 2 DECIDES ALONE TOO - the same construction one term further in, which
// `cru-sign-gate` entry 5 also built and also broke. `g` contains both the
// query vertex and `b`, so R-B zeroes terms 0 and 1, and the query's `c` is
// the witness point.
TEST(SideWinding, TheGateTermTwoWitnessNowReadsBelow) {
  const bool isCorner[3] = {true, true, false};
  Rules determinant;
  determinant.heightReading = false;
  EXPECT_EQ(WitnessPlaneSign(kWitnessC0, kWitnessC1, kWitnessQ, isCorner,
                             determinant),
            1)
      << "the determinant spelling has stopped getting this wrong";
  EXPECT_EQ(
      WitnessPlaneSign(kWitnessC0, kWitnessC1, kWitnessQ, isCorner, Rules()),
      -1)
      << "term 2 is back to a direction determinant and the gate's witness is "
         "broken again";
}

// THE DOMAIN, MEASURED, BECAUSE IT IS THE ONE DECISION ROUTE (a) NEEDED AND
// `SIGN-SURFACE-DESIGN.md` 2.1 DOES NOT NAME. The height reading exists only
// where the point's `xy` lies in `g`'s CLOSED projected triangle. The query
// VERTEX is always there - the edge sequence has already said the ray hits `g`
// - but `b` and `c` are corners of the query's OWN face and may project
// anywhere, and outside the projection there is no surface to read.
//
// So the reading reports its domain and the determinant answers outside it.
// Both spellings answer the same question, `H(p)`; only their conditioning
// differs. A build lane that calls the height reading on `b` and `c` without
// this test will get `Interpolate`'s `logicErr` under `MANIFOLD_DEBUG`, or a
// silent zero from a clamp, which is `SIGN-SURFACE-DESIGN.md` 3.3's trap.
TEST(SideWinding, TheHeightReadingHasADomainAndSaysSo) {
  const vec3 corner[3] = {kWitnessC0, kWitnessC1, kWitnessC2};
  const vec3 n = la::cross(corner[1] - corner[0], corner[2] - corner[0]);
  // Far outside in x, and outside in y while inside in x. Both are shapes a
  // query face's other corners really take.
  for (const vec3& outside : {vec3(-1e9, 0.0, 0.0), vec3(0.0, -1e9, 0.0)}) {
    bool inProjection = true;
    EXPECT_EQ(SurfaceHeightSign(corner[0], corner[1], corner[2], outside,
                                &inProjection),
              0);
    EXPECT_FALSE(inProjection)
        << "a point outside the projected triangle now reads as inside it";
    EXPECT_DOUBLE_EQ(PointHeight(corner, n, outside),
                     la::dot(n, outside - corner[0]))
        << "outside the reading's domain the term is no longer the "
           "determinant, so it is now something this file does not describe";
  }
  // And inside it the two forms are allowed to disagree - that is the whole
  // point of the witness arms above.
  bool inProjection = false;
  EXPECT_EQ(SurfaceHeightSign(corner[0], corner[1], corner[2], kWitnessQ,
                              &inProjection),
            -1);
  EXPECT_TRUE(inProjection);
}

// ---------------------------------------------------------------------------
// THE IN-PLANE CHORD COUNT REACHES THE RETENTION GUARD, AND THE ANSWER MOVES.
//
// WHAT THIS FIXTURE IS FOR. `RemoveOverlaps3D`'s per-source-edge walk retains a
// crossing record when
//
//     if (selfX.x12[k] != 0 || (seg.ok && seg.AlongRim())) RetainRow(...)
//
// and on an IN-PLANE row - one whose source edge lies IN the pierced face's
// plane - `x12` is not a crossing count at all. An edge lying in a plane
// crosses it nowhere. `Kernel12`'s in-plane block and
// `WindingStepAlongSourceEdge` both say so at their own symbols: the number is
// a CHORD ORIENTATION manufactured by a `Kernel02` tie so that the row exists.
// This guard asks that orientation whether a chord EXISTS, and the tie it comes
// from reads rounded `vertNormal_` values, a bracket pair picked in
// face-halfedge loop order, and a `dir` built from two rounded `faceNormal_` -
// none of which is a function of the SOLID.
//
// UNTIL THIS FIXTURE THAT WAS A PRODUCER CURIOSITY. `cru-claude-inplane`
// measured the count differing between two numberings of the four-bar ring in
// four of its 24 frames and then traced that on the ring those rows never reach
// this guard, so nothing downstream could see it. THIS POSE IS ONE WHERE THEY
// DO, and the two numberings then retain DIFFERENT ROWS: 10 against 12, the
// difference being exactly the two in-plane rows below.
//
// WHAT IS ASSERTED AND WHY IT IS THE BAR AND NOT MORE. A different-but-VALID
// solid within tolerance on volume is an ACCEPTABLE output under a renumbering,
// and structural properties need NOT match - so this does NOT compare triangle
// counts, genus, component counts, receipts or crossing multisets between the
// arms. It asserts only the three things the bar names as failures: no answer,
// volume outside tolerance, invalid topology. **The `renum` arm fails the first
// two today. That red is the finding.**
//
// THE ISOLATION ARMS ARE WHAT MAKE IT A WITNESS RATHER THAN A DIFFERENCE. A
// pose whose two numberings differ for some OTHER reason proves nothing here,
// so the fixture also asserts that the whole `SelfIntersect12` row set agrees
// by physical key over EVERY stratum and that the payload outside the in-plane
// stratum is identical. Those are green today and they stay green under a
// repair; if one ever reds, this fixture has stopped isolating and its main
// red must not be read as this defect.
//
// MEASURED WITH TWO CONTROLS, both numbering-INVARIANT substitutes for the
// count and in OPPOSITE directions (`cru-claude-consumer-guard-probe.patch`):
// with the in-plane arm reading `seg.ok` both arms fail identically, and with
// it reading `seg.ok && AlongRim` both arms resolve at the exact truth, 28 and
// 30 triangles. The arms differ ONLY in the mixed state, and the mixture is the
// count.
//
// WHERE THE EXTRA RETENTIONS LAND, named by the ASSERT build rather than
// guessed: `kSourceEdgeParity` - "a source edge carries an even number of
// retained points ... because every retained piece of it has two ends". Two
// extra retentions on one edge make its list odd, which is exactly the shape.
// NOTE FOR A READER OF AN ASSERT BUILD: a raise leaves the out-parameter
// default-constructed, so the volume expectation there reports `0`, not a
// published solid. In Release the same arm publishes the input at 48.
//
// NEITHER CONSTANT IS THE REPAIR, and each has a dissected witness against it:
// on `dyadic.86` seven guard-reaching in-plane rows all read `x12 == 0` with a
// non-rim clip and are correctly DROPPED, so always-retain gives genus -1; on
// `random.pile.28` six read `x12 != 0` with a non-rim clip and are correctly
// RETAINED, so never-retain gives genus -2. What is owed is a chord orientation
// the CLIP can produce.
// ---------------------------------------------------------------------------
TEST(OrbitNumbering, AnInPlaneChordCountDecidesWhetherTheTeeEdgeAnswersAtAll) {
  const std::vector<b3pose::Pose> contact = b3pose::CoplanarContactPoses();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : contact)
    if (p.name == "tee.edge") pose = &p;
  ASSERT_NE(pose, nullptr) << "the contact family no longer carries tee.edge";
  // THE FRAME IS NAMED BY ITS MATRIX, NOT BY ITS INDEX, so a change to
  // `OrbitMatrices`' order cannot silently move this fixture onto a different
  // rotation. It is the proper rotation (x, y, z) -> (y, -x, z).
  const std::vector<mat3x4> frames = OrbitMatrices();
  ASSERT_EQ(frames.size(), 24u);
  const mat3x4 f = frames[9];
  ASSERT_EQ(f[0], vec3(0, -1, 0));
  ASSERT_EQ(f[1], vec3(1, 0, 0));
  ASSERT_EQ(f[2], vec3(0, 0, 1));
  ASSERT_EQ(f[3], vec3(0, 0, 0));

  const Impl home = b3pose::PoseInput(*pose);
  const Impl raw = home.Transform(f);
  const Impl renum = Renumbered(raw);
  Impl keptMutable = raw;
  // The one non-geometric drift, written out exactly as the ring tripwire above
  // writes it out: `Impl::Transform` scales `epsilon_` by a spectral norm that
  // is not exactly 1 for every signed permutation.
  keptMutable.epsilon_ = renum.epsilon_;
  const Impl& kept = keptMutable;

  // ONE SOLID, TWO NUMBERINGS - and the second half is the falsifier. Without
  // it a `Renumbered` that became the identity would make everything below
  // pass while proving nothing.
  ASSERT_EQ(kept.NumVert(), renum.NumVert());
  ASSERT_EQ(kept.NumTri(), renum.NumTri());
  ASSERT_EQ(SortedPositions(kept), SortedPositions(renum));
  ASSERT_EQ(SortedTriangles(kept), SortedTriangles(renum));
  bool sameNumbering = true;
  for (size_t v = 0; sameNumbering && v < kept.NumVert(); ++v)
    sameNumbering = kept.vertPos_[v] == renum.vertPos_[v];
  ASSERT_FALSE(sameNumbering)
      << "the two arms carry the SAME numbering, so this fixture is vacuous";

  // THE ISOLATION. Every `SelfIntersect12` row, named by physical key over
  // every stratum, and then the payload of everything that is NOT in-plane.
  EXPECT_EQ(PhysicalIntersectionRows(kept), PhysicalIntersectionRows(renum))
      << "the producer's row set is no longer numbering-invariant here, so a "
         "red below is not necessarily the in-plane count";
  const auto outOfPlanePayload = [](const Impl& in) {
    const auto lex = [](const vec3& a, const vec3& b) {
      return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
    };
    const manifold::Intersections x = manifold::SelfIntersect12(in);
    std::vector<std::array<double, 19>> out;
    for (size_t r = 0; r < x.p1q2.size(); ++r) {
      const std::array<int, 2>& pr = x.p1q2[r];
      if (b3pose::EdgeLiesInFacePlane(in, pr[0], pr[1])) continue;
      std::array<vec3, 2> edge = {in.vertPos_[in.halfedge_.Start(pr[0])],
                                  in.vertPos_[in.halfedge_.End(pr[0])]};
      const bool flipped = lex(edge[1], edge[0]);
      if (flipped) std::swap(edge[0], edge[1]);
      std::array<vec3, 3> face;
      for (int k = 0; k < 3; ++k)
        face[k] = in.vertPos_[in.halfedge_.Start(3 * pr[1] + k)];
      std::sort(face.begin(), face.end(), lex);
      // `x12` is normalised to the physical edge's lex direction, because a
      // renumbering can force the row onto the other halfedge of one physical
      // edge and that spelling is not a difference.
      out.push_back({edge[0].x, edge[0].y, edge[0].z, edge[1].x, edge[1].y,
                     edge[1].z, face[0].x, face[0].y, face[0].z, face[1].x,
                     face[1].y, face[1].z, face[2].x, face[2].y, face[2].z,
                     static_cast<double>(flipped ? -x.x12[r] : x.x12[r]),
                     x.v12[r].x, x.v12[r].y, x.v12[r].z});
    }
    std::sort(out.begin(), out.end());
    return out;
  };
  EXPECT_EQ(outOfPlanePayload(kept), outOfPlanePayload(renum))
      << "a payload outside the in-plane stratum moved under the renumbering, "
         "so a red below is not necessarily the in-plane count";

  // THE BAR. `TruthSolid` is the union of the pose's parts and the frame is a
  // rotation, so the truth volume is 40 either way.
  const Manifold truth = b3pose::TruthSolid(*pose).Transform(f);
  const double truthVolume = truth.Volume();
  // THE BAND, WITH ITS FLOOR STATED. Every coordinate here is a small integer,
  // the truth is exactly 40, and a published volume is a sum of about thirty
  // triangle terms - so the arithmetic floor is a few ulps of 40, near 1e-14
  // absolute. A relative band of 1e-12 is two orders above that floor and nine
  // orders below the 8-unit error this defect produces, so it can neither
  // report noise nor miss the defect.
  const double band = 1e-12 * truthVolume;
  for (const std::pair<const char*, const Impl*> arm :
       {std::make_pair("kept", &kept), std::make_pair("renum", &renum)}) {
    bool resolved = false;
    Impl out;
    const std::string raised = b3pose::RunCatchingAssertion([&] {
      out = manifold::RemoveOverlaps3D(*arm.second, nullptr, &resolved);
    });
    // (1) AN ANSWER AT ALL.
    EXPECT_TRUE(resolved && raised.empty())
        << arm.first << ": no answer - resolved " << resolved << " raised '"
        << raised
        << "'. Two numberings of one solid, and this one does not "
           "answer.";
    // (2) VALID TOPOLOGY, on the RAW output before any cleanup pass.
    EXPECT_TRUE(out.IsManifold()) << arm.first;
    EXPECT_TRUE(out.Is2Manifold()) << arm.first;
    // (3) VOLUME WITHIN TOLERANCE.
    const double volume =
        Manifold::FromImpl(std::make_shared<Impl>(out)).Volume();
    EXPECT_NEAR(volume, truthVolume, band)
        << arm.first << ": published " << volume << " against a truth of "
        << truthVolume;
  }
}

}  // namespace
