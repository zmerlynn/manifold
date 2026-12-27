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

// THE OUTPUT ORACLE - the ruler a self-overlap remover's emitted mesh is
// graded by. Tier 3 (b) through (e) of TARGET-SHAPE.md section 4.4.
//
// WHY IT EXISTS AND WHY IT IS FIRST. The production driver
// (`RemoveOverlaps3D`) does not exist yet. Its own gate could not go red on
// it - "byte identity unchanged, suite green, digests unchanged" all assert
// that the driver changed NOTHING. So the ruler is built first, against a
// mesh emitter that ships TODAY, and red-first-verified there. That also
// stops the first byte pin on our output from pinning a defect in: a pin is
// only a ruler once this battery is green on the same output.
//
// THE INTERFACE THE DRIVER PLUGS INTO is `MeshEmitter` below, one mesh in and
// one mesh out, exactly `TARGET-SHAPE.md` 2.1's driver signature. Chunk 4a
// took that hook: `DriverEmit` is the one line, and
// `DriverViolatesExactlyItsPinnedList` runs the same `Grade` over the same
// fixtures. The driver is graded against a PINNED violation list rather than
// against emptiness, because a skeleton is deliberately incomplete and a pin
// reds in both directions - see `DriverPins` for what that buys.
//
// IT IS `Manifold::Impl`, NOT `Manifold`, ON PURPOSE. A `Manifold` cannot be
// non-manifold: the `Manifold(MeshGL64)` constructor calls
// `MakeEmpty(Error::NotManifold)` on a bad mesh (`src/impl.h:476`). Grading
// `Manifold` would make `output-is-manifold` and `output-is-2-manifold` true
// by construction, and those are precisely the two assertions that catch the
// silently non-manifold `Face2Tri` output the target-shape attack probed
// (`pairedHalfedge == -1`, `IsManifold() == false`, no error and no status).
//
// HOW RED-FIRST IS ENFORCED, PERMANENTLY. The battery is a GRADER that
// returns the list of VIOLATED ASSERTION NAMES rather than a pile of
// EXPECT_s. Three tests then hold it in place:
//
//   * `ReferenceEmitterHasNoViolations` - the shipped emitter is clean.
//   * `BrokenArmsAreCaught` - each deliberately broken arm produces its
//     named violation.
//   * `EveryPinnedAssertionIsFiredBySomeBrokenArm` - the gate. An assertion
//     no arm can make fail is not an assertion; this test fails the moment
//     one loses its teeth, instead of that being noticed by a person once.
//
// WHAT IS INERT UNTIL A DRIVER EXISTS (do not read this file as claiming
// otherwise):
//
//   * TIER 3 (a), the BYTE PIN on OUR output. Not here at all - there is no
//     output of ours to pin, and `TARGET-SHAPE.md` 6.1 forbids taking a first
//     pin before this battery is green on the same output.
//   * The CONNECTED self-overlap fixture. The reference emitter below removes
//     overlaps between separate COMPONENTS (`Decompose` + `BatchBoolean`); a
//     mesh that intersects itself within one connected shell is outside what
//     any shipped call can fix. STILL NOT REGISTERED at chunk 4a, and now for
//     two measured reasons rather than one: `Fixtures()` is shared with the
//     reference emitter, so registering it would red
//     `ReferenceEmitterHasNoViolations` and it needs a driver-only list; and
//     against the 4a driver it grades nothing the disconnected fixtures do
//     not, because with an empty crossing list every input is passed through.
//     Owner: chunk 4b, where a non-empty crossing list makes it distinguish.
//   * `clean-input.bytes` - MEASURED AGAINST THE DRIVER AND STILL NOT ADDED,
//     which settles the question chunk 2 left open. The driver's output is
//     the input with each triangle ROTATED to start at its smallest vertex,
//     because `ReorderHalfedges` canonicalizes face rotation
//     (`src/sort.cpp:570-586`) while `Impl(MeshGL64)` preserves whatever
//     rotation it was handed. Positions, triangle set and triangle order all
//     come back identical. The claim that IS true is asserted in
//     `b3_remove_overlaps3_test.cpp` as identity up to that rotation, which is
//     stronger than the four solid channels; a bare byte claim here would
//     simply be false.
//
// KNOWN GAP, declared rather than hidden: the membership samples are a
// lattice at a non-aligned offset, so on these fixtures they sit far from any
// surface relative to any admissible distortion. A driver whose distortion
// approaches the lattice spacing owes a margin rule here.

// ---------------------------------------------------------------------------
// THREE OBLIGATIONS RE-HOMED HERE, 2026-08-06, WHEN THE CAP SUBSYSTEM WAS
// DELETED (lane cru-cap-delete; the evidence is .claude/lane-reports/
// CAP-CENSUS.md). None of them is enforced today. They are written at THIS
// file because this is the operator's OUTPUT GATE - target-shape step (7) -
// and step (7) is the only one of the seven that needs a metric authority at
// all. Read them before adding an assertion to the battery below; each is
// what a future assertion here has to become.
//
// A note in a deleted file's place is not a home, and "declared open" is
// documentation rather than enforcement. These are recorded at the gate that
// will consume them precisely so the next chunk finds them, not to imply that
// deleting CAP retired anything.
//
// (1) THE CAP/DISTORTION STATION OF THE RATIFIED IDENTITY CONTRACT.
//     WHAT IT REQUIRES: under the 2026-08-01 identity ratification, a
//     coincidence that cannot be certified structurally "routes down the total
//     model path (global rounded-zero decision, conflict closure,
//     cap/distortion, oracle-equivalence grading)". Three of its four stations
//     have mechanisms. cap/distortion does not.
//     WHERE THAT SENTENCE LIVES, RE-POINTED 2026-08-07: it used to be quoted
//     in the tree at src/b3_arrangement_internal.h, at the
//     ArrangementRelationForm enum, and that file went with the b3 subsystem.
//     It is an OWNER RATIFICATION, so it does not live or die with a source
//     file: the authority is the wiki memory exact-vs-inexact-contract and the
//     V4 design docs. Do not read the deletion as a change to the contract.
//     WHAT ENFORCES IT TODAY: NOTHING. The 5,246 CAP lines that carried the
//     name never had a caller, certified a value no commit arm keeps (94.13%
//     of 200,000 random transversal configurations differ), and could not
//     reach K3 at all.
//     WHERE IT LIVES NOW: here. The mechanism it wants is an interval
//     evaluation of WHATEVER CONSTRUCTS THE OPERATOR'S COMMITTED POINTS,
//     reported as a per-run measured maximum. When this was first written that
//     meant the four b3 commit arms (K0SourceVertex, K1EdgeFace, K2EdgeEdge,
//     K3FaceTriple); those are gone, and the surviving constructor is
//     `SelfTriplePoints` in src/boolean_result.cpp. It must be an OBSERVER:
//     the ratified identity law bars an envelope from deciding anything.
//     The only outward-interval arithmetic in the tree is src/b3_cap.h's
//     surviving core, which is retained against exactly this.
//
// (2) U7 - PROMISE 2's BOUNDED-DISTORTION RESULT.
//     WHAT IT REQUIRES: the INEXACT contract promises (1) the same shape
//     within eps and (2) valid topology PLUS bounded geometric distortion.
//     Promise 1 is gated by the volume/genus/bounds/membership assertions
//     below; promise 2's validity half is gated by the halfedge checks. The
//     DISTORTION half is the open piece, and it has been open since the
//     contract was written.
//     WHAT ENFORCES IT TODAY: NOTHING, and CAP was not delivering it either.
//     WHERE IT LIVES NOW: here, as a per-run MEASURED MAXIMUM and never as a
//     published constant - 1/sin(phi) and 1/tau have no finite supremum on the
//     declared domain D(E=100), so there is no one number to publish. The
//     claim is METRIC, so certified outward bounds decide it and no exact
//     oracle is owed.
//
// (3) THE WIDEST ARITHMETIC'S RANGE DECLARATION.
//     WHAT IT REQUIRES: the widest arithmetic in the tree must not leave
//     binary64's normal range anywhere in the declared domain D(E=100).
//     ITS SUBJECT MOVED ON 2026-08-07 AND THAT IS A REAL CHANGE, NOT A
//     RESTATEMENT. The claim was written about H3, the P3 three-plane Cramer
//     graph in b3pred::EvaluateRelationPointSchedule: DECLARED degree 7 and
//     MEASURED at worst node exponent 707 against a ceiling of 1022, with
//     src/b3_predicates.h saying of that number "the measured pin is the
//     enforcement". H3 went with the b3 subsystem. The widest arithmetic the
//     operator actually ships is now the three-plane solve inside
//     `SelfTriplePoints` (src/boolean_result.cpp), which is the same degree-6
//     determinant family - so the CLAIM transfers and the MEASUREMENT does
//     not. Nobody has measured the surviving schedule.
//     WHAT ENFORCES IT TODAY: NOTHING, and nothing has since 2026-08-06. Both
//     halves of H3's pin were CAP - the exponent-tracking policy and the sweep
//     over the 2^9 per-vertex sign lattice at the domain edge - and the 1022
//     constant went with them.
//     WHERE IT LIVES NOW: here, because the same interval evaluation that
//     answers (1) and (2) sees every node of the surviving schedule and can
//     report an overflow at the point it happens. Until then this is a RECORD,
//     not a gate. The entry domain gate (src/boolean_result.cpp:740) is what
//     currently keeps the inputs small enough for the old measurement to be
//     believable, and believing it is not enforcing it.
//
// NOT FOUND BY THE CENSUS - obligation (3) came from re-reading the invariant
// record as a separate pass after the consumer census, which is what
// [[deleting-a-token-does-not-retire-its-obligation]] prescribes. A consumer
// census does not surface obligations; only reading the invariants does.
// ---------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"
#include "manifold/manifold.h"

namespace {

using manifold::Manifold;
using manifold::mat3;
using manifold::mat3x4;
using manifold::MeshGL64;
using manifold::OpType;
using manifold::Vec;
using manifold::vec3;
using Impl = Manifold::Impl;
namespace la = manifold::la;

// ---------------------------------------------------------------------------
// THE MESH EMITTER INTERFACE - what chunk 4's driver satisfies.
// ---------------------------------------------------------------------------

using MeshEmitter = std::function<Impl(const Impl&)>;

// ---------------------------------------------------------------------------
// Tolerances. Both are measured, not guessed.
// ---------------------------------------------------------------------------

// Worst relative volume difference observed on the reference emitter across
// 32 rotations of the two-cube fixture: 1.328e-16. The sphere-pair
// rotate/translate/scale differentials are exactly 0. 1e-12 is four orders
// looser than anything measured.
//
// This is deliberately a stated TOLERANCE and not machine precision: the
// operator's contract is oracle-equivalence within a band, not exact match
// (the gating corollary - grading an inexact operator against an exact target
// re-imports the exact-contract obstruction through the test). A driver that
// distorts more owes a WIDER band with a written reason, not a quiet edit.
constexpr double kVolumeRelBand = 1e-12;

// Same reasoning for positions, relative to the fixture's own extent.
constexpr double kBoundsRelBand = 1e-12;

// Membership lattice edge. 7^3 = 343 query points per comparison.
constexpr int kLatticeSteps = 7;

// ---------------------------------------------------------------------------
// Support - every geometric answer below comes from a shipped call.
// ---------------------------------------------------------------------------

Manifold Wrap(const Impl& impl) {
  return Manifold::FromImpl(std::make_shared<Impl>(impl));
}

Impl Unwrap(const Manifold& m) { return Impl(m.GetMeshGL64()); }

// Concatenate several closed meshes into ONE mesh that overlaps itself. This
// is how a self-overlapping input is expressed: valid halfedge topology,
// `IsSelfIntersecting() == true`.
MeshGL64 Concat(const std::vector<Manifold>& parts) {
  MeshGL64 out;
  out.numProp = 3;
  for (const Manifold& part : parts) {
    const MeshGL64 p = part.GetMeshGL64();
    const uint64_t base = out.vertProperties.size() / 3;
    for (size_t i = 0; i < p.vertProperties.size(); i += p.numProp) {
      out.vertProperties.push_back(p.vertProperties[i]);
      out.vertProperties.push_back(p.vertProperties[i + 1]);
      out.vertProperties.push_back(p.vertProperties[i + 2]);
    }
    for (uint64_t v : p.triVerts) out.triVerts.push_back(v + base);
  }
  return out;
}

mat3x4 Translation(vec3 v) { return mat3x4(mat3(la::identity), v); }

mat3x4 Scaling(double s) {
  return mat3x4(mat3({s, 0.0, 0.0}, {0.0, s, 0.0}, {0.0, 0.0, s}), vec3());
}

// Euler rotation, the same construction `CsgNode::Rotate` uses
// (`src/csg_tree.cpp:75-84`).
mat3x4 Rotation(double xDeg, double yDeg, double zDeg) {
  const mat3 rX({1.0, 0.0, 0.0},                                    //
                {0.0, manifold::cosd(xDeg), manifold::sind(xDeg)},  //
                {0.0, -manifold::sind(xDeg), manifold::cosd(xDeg)});
  const mat3 rY({manifold::cosd(yDeg), 0.0, -manifold::sind(yDeg)},  //
                {0.0, 1.0, 0.0},                                     //
                {manifold::sind(yDeg), 0.0, manifold::cosd(yDeg)});
  const mat3 rZ({manifold::cosd(zDeg), manifold::sind(zDeg), 0.0},   //
                {-manifold::sind(zDeg), manifold::cosd(zDeg), 0.0},  //
                {0.0, 0.0, 1.0});
  return mat3x4(rZ * rY * rX, vec3());
}

// Relabel the vertices of an Impl in reverse order, in place.
//
// It has to be the VERTICES, and that is a measured constraint rather than a
// preference. Reversing `triVerts` in a MeshGL64 and reconstructing gives a
// BYTE-IDENTICAL halfedge array - the constructor canonicalizes face order -
// so a source-face permutation is not expressible through it. Permuting an
// Impl's faces by hand is worse: `Collider`'s radix tree requires
// morton-SORTED leaves (`src/collider.h:269-285`, built that way at
// `src/sort.cpp:256-259`), so a hand-permuted face order leaves `collider_`
// pointing at the wrong triangles and `PointWinding` silently reads a
// different mesh.
//
// A vertex relabelling has neither problem - faces, boxes and the collider are
// untouched - and it is the permutation this operator actually cares about:
// upstream's per-face loop walk chains through a `std::multimap` KEYED BY
// VERTEX INDEX (`src/face_op.cpp:61`), so vertex labels decide the successor
// at a repeated vertex.
//
// DECLARED GAP: a source-FACE permutation is not covered here, and it is not
// reachable through any shipped constructor either.
Impl PermuteVertices(const Impl& in) {
  Impl out = in;
  out.halfedge_.MakeUnique();
  const int nVert = static_cast<int>(in.NumVert());
  const auto relabel = [nVert](int vert) { return nVert - 1 - vert; };
  for (int v = 0; v < nVert; ++v) {
    out.vertPos_[relabel(v)] = in.vertPos_[v];
    if (!in.vertNormal_.empty())
      out.vertNormal_[relabel(v)] = in.vertNormal_[v];
  }
  for (int e = 0; e < static_cast<int>(in.halfedge_.size()); ++e)
    out.halfedge_.SetStart(e, relabel(in.halfedge_.Start(e)));
  return out;
}

std::vector<vec3> LatticeOver(vec3 lo, vec3 hi, int k) {
  // A non-aligned fractional offset, so no sample lands on an axis-aligned
  // fixture plane where the winding number is undefined.
  const vec3 offset(0.0731, 0.1373, 0.2411);
  const vec3 pad = 0.2 * (hi - lo);
  const vec3 a = lo - pad;
  const vec3 b = hi + pad;
  std::vector<vec3> pts;
  pts.reserve(static_cast<size_t>(k) * k * k);
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < k; ++j)
      for (int l = 0; l < k; ++l) {
        const vec3 t((i + offset.x) / k, (j + offset.y) / k,
                     (l + offset.z) / k);
        pts.push_back(a + t * (b - a));
      }
  return pts;
}

// The `{w >= 1}` membership predicate - the oracle-equivalence contract's own
// words. `PointWinding` is the shipped path (`src/boolean3.cpp:1073`, public as
// `Manifold::WindingNumber`).
std::vector<uint8_t> Membership(const Impl& solid,
                                const std::vector<vec3>& pts) {
  if (solid.NumTri() == 0) return std::vector<uint8_t>(pts.size(), 0);
  const Vec<vec3> query(pts);
  const Vec<int> winding = solid.PointWinding(query.cview());
  std::vector<uint8_t> inside(pts.size());
  for (size_t i = 0; i < pts.size(); ++i) inside[i] = winding[i] >= 1 ? 1 : 0;
  return inside;
}

// The bounds of the emitted vertex positions. Computed here rather than read
// from `bBox_` because a broken arm may not have refreshed that cache, and an
// oracle must not depend on its subject's bookkeeping.
void VertexBounds(const Impl& impl, vec3& lo, vec3& hi) {
  lo = vec3(0.0);
  hi = vec3(0.0);
  if (impl.NumVert() == 0) return;
  lo = impl.vertPos_[0];
  hi = impl.vertPos_[0];
  for (size_t v = 1; v < impl.NumVert(); ++v) {
    lo = la::min(lo, impl.vertPos_[v]);
    hi = la::max(hi, impl.vertPos_[v]);
  }
}

// The MeshGL64 byte content, the same digest shape as
// `test/boolean3_byte_identity_test.cpp`.
struct MeshBytes {
  std::vector<double> vertProperties;
  std::vector<uint64_t> triVerts;
  bool operator==(const MeshBytes& o) const {
    return vertProperties == o.vertProperties && triVerts == o.triVerts;
  }
};

MeshBytes Bytes(const Impl& impl) {
  const MeshGL64 m = Wrap(impl).GetMeshGL64();
  return {m.vertProperties, m.triVerts};
}

// ---------------------------------------------------------------------------
// THE ASSERTION VOCABULARY. Closed, and pinned by name below.
// ---------------------------------------------------------------------------

// (b) is-it-a-valid-solid, one output.
constexpr const char* kStatusNoError = "status-no-error";
constexpr const char* kOutputNonempty = "output-nonempty";
constexpr const char* kOutputIsManifold = "output-is-manifold";
constexpr const char* kOutputIs2Manifold = "output-is-2-manifold";
constexpr const char* kOutputNotSelfIntersecting =
    "output-not-self-intersecting";

// (b) is-it-the-same-solid, against the fixture's declared truth.
constexpr const char* kTruthGenus = "truth.genus";
constexpr const char* kTruthVolume = "truth.volume";
constexpr const char* kTruthMembership = "truth.membership";
// ...and against an INDEPENDENT SOLID, which is the one thing the four names
// above cannot do. See `SymmetricDifferenceVolume` for why they cannot.
constexpr const char* kTruthSymmetricDifference = "truth.symmetric-difference";

// The comparison CONTEXTS. Each contributes the same four checks, named
// `<context>.<check>`, so the member list is stated once and every context
// sweeps it (a new check cannot skip a context).
constexpr const char* kContextRotate = "rotate";
constexpr const char* kContextTranslate = "translate";
constexpr const char* kContextScale = "scale";
constexpr const char* kContextPermute = "permute";
constexpr const char* kContextCleanInput = "clean-input";
constexpr const char* kContextIdempotent = "idempotent";

constexpr const char* kCheckGenus = "genus";
constexpr const char* kCheckVolume = "volume";
constexpr const char* kCheckBounds = "bounds";
constexpr const char* kCheckMembership = "membership";
// Only IDEMPOTENCE carries a byte claim. Rotation, translation and scaling
// move vertices, so a byte claim there would be false. Identity-on-a-clean-
// input does NOT carry one either, and that is a measurement rather than a
// choice: upstream's `BatchBoolean` returns the two-edge-touching fixture with
// the same solid but different bytes. `TARGET-SHAPE.md` 4.4(d) claims only
// "the same solid"; the stronger byte-level pass-through it traces through
// `AppendWholeEdges` is a property of the DRIVER, and chunk 4 adds
// `clean-input.bytes` if its own path delivers it.
constexpr const char* kCheckBytes = "bytes";

std::string Named(const char* context, const char* check) {
  return std::string(context) + "." + check;
}

// The violated-assertion list a grade produces.
class Violations {
 public:
  void Add(const std::string& name) { names_.push_back(name); }
  void AddIf(bool violated, const std::string& name) {
    if (violated) Add(name);
  }
  bool Has(const std::string& name) const {
    return std::find(names_.begin(), names_.end(), name) != names_.end();
  }
  bool Empty() const { return names_.empty(); }
  const std::vector<std::string>& Names() const { return names_; }
  std::string Join() const {
    std::string out;
    for (const std::string& n : names_) {
      if (!out.empty()) out += ", ";
      out += n;
    }
    return out.empty() ? "(none)" : out;
  }

 private:
  std::vector<std::string> names_;
};

bool WithinRelative(double a, double b, double band, double scale) {
  const double denom = std::max(std::abs(b), scale);
  return denom == 0.0 ? a == b : std::abs(a - b) / denom <= band;
}

// ---------------------------------------------------------------------------
// The comparisons.
// ---------------------------------------------------------------------------

// Does `lhs` enclose the same solid as `rhs`? Four channels, one name each.
// Used by every context: transform equivariance compares E(T(x)) with T(E(x)),
// identity-on-a-clean-input compares E(x) with x, idempotence compares
// E(E(x)) with E(x).
void CompareSolids(const char* context, const Impl& lhs, const Impl& rhs,
                   Violations& out) {
  const Manifold lm = Wrap(lhs);
  const Manifold rm = Wrap(rhs);
  out.AddIf(lm.Genus() != rm.Genus(), Named(context, kCheckGenus));

  vec3 lLo, lHi, rLo, rHi;
  VertexBounds(lhs, lLo, lHi);
  VertexBounds(rhs, rLo, rHi);
  const double extent = std::max(la::length(rHi - rLo), 1.0);
  out.AddIf(!WithinRelative(lm.Volume(), rm.Volume(), kVolumeRelBand,
                            extent * extent * extent),
            Named(context, kCheckVolume));

  bool boundsMoved = false;
  for (int axis = 0; axis < 3; ++axis) {
    boundsMoved |=
        !WithinRelative(lLo[axis], rLo[axis], kBoundsRelBand, extent);
    boundsMoved |=
        !WithinRelative(lHi[axis], rHi[axis], kBoundsRelBand, extent);
  }
  out.AddIf(boundsMoved, Named(context, kCheckBounds));

  const std::vector<vec3> pts =
      LatticeOver(la::min(lLo, rLo), la::max(lHi, rHi), kLatticeSteps);
  out.AddIf(Membership(lhs, pts) != Membership(rhs, pts),
            Named(context, kCheckMembership));
}

void CompareBytes(const char* context, const Impl& lhs, const Impl& rhs,
                  Violations& out) {
  out.AddIf(!(Bytes(lhs) == Bytes(rhs)), Named(context, kCheckBytes));
}

// THE SET DIFFERENCE, WHICH IS THE ONLY THING HERE THAT COMPARES SOLIDS RATHER
// THAN NUMBERS ABOUT SOLIDS. `(a - b) + (b - a)` is empty exactly when the two
// enclose the same solid, so its volume is 0 exactly then.
//
// WHY IT HAD TO BE ADDED (`cru-driver-attack` surface 5). Every other name in
// this file is a FUNCTION of the emitted solid - status, manifoldness,
// self-intersection, genus, volume, vertex bounds, membership on a 7^3
// lattice - and a wrong solid can agree with the right one on all of them at
// once. The attack constructed exactly that: the correct union with a half-in
// notch cut at one face and an identical half-out bump added at another, so
// the volumes cancel to the last bit. It matched on volume (relative
// difference 0.000e+00), genus, bounds and all 343 membership points, and its
// true symmetric-difference volume was 1.3e-3. The differential contexts do
// not help either: a deterministic emitter is equivariant and idempotent, so
// those arms compare a wrong answer against the same wrong answer.
//
// Built from shipped calls, and the reference is `ReferenceEmit` - upstream's
// own `Decompose` + `BatchBoolean`, which every fixture here is within the
// reach of because their shells are separate components. That makes this the
// DIFFERENTIAL AGAINST INDEPENDENT GEOMETRY `TARGET-SHAPE` 4.4 says tier 3
// does not have.
//
// STATED LIMIT: the arm is INERT FOR `ReferenceEmit` ITSELF, by construction -
// graded against itself it reads 0 whatever it does. It grades the DRIVER and
// the broken arms. The reference's own correctness is what
// `ReferenceEmitterHasNoViolations` and the other 33 names carry.
double SymmetricDifferenceVolume(const Impl& a, const Impl& b) {
  const Manifold am = Wrap(a);
  const Manifold bm = Wrap(b);
  return (am - bm).Volume() + (bm - am).Volume();
}

// ---------------------------------------------------------------------------
// The fixtures.
// ---------------------------------------------------------------------------

// `analyticVolume < 0` means "no known answer" - that fixture is graded by
// differentials only, which is the honest thing to do for a polyhedral sphere.
struct Fixture {
  const char* name;
  Impl input;
  bool selfIntersecting;
  int analyticGenus;
  double analyticVolume;
};

Manifold UnitCubeAt(double size, vec3 at) {
  return Manifold::Cube(vec3(size)).Translate(at);
}

std::vector<Fixture> MakeFixtures() {
  std::vector<Fixture> fixtures;

  // A cube with a square tunnel through it - used on its own and as the
  // second shell of the disjoint fixture.
  const Manifold tunnel =
      Manifold::Cube(vec3(4.0)) -
      Manifold::Cube(vec3(1.0, 1.0, 8.0)).Translate(vec3(1.5, 1.5, -2.0));

  // One clean shell. The identity-on-a-clean-input case.
  fixtures.push_back({"clean-cube",
                      Impl(Manifold::Cube(vec3(2.0)).GetMeshGL64()), false, 0,
                      8.0});

  // A clean shell with a handle, so `genus` takes a second value and the
  // genus check is not distinguishing 0 from 0 forever.
  fixtures.push_back(
      {"clean-genus-one", Impl(tunnel.GetMeshGL64()), false, 1, 60.0});

  // Two clean shells that do not touch, of DIFFERENT volume AND DIFFERENT
  // genus. The output must keep BOTH. A fixture whose components are
  // interchangeable cannot see a component-selection defect, so they are
  // deliberately not interchangeable.
  fixtures.push_back({"two-disjoint-shells",
                      Impl(Concat({Manifold::Cube(vec3(2.0)),
                                   tunnel.Translate(vec3(20.0, 0.0, 0.0))})),
                      false, 0, 68.0});

  // Two clean shells that TOUCH along one edge. Not self-intersecting, two
  // components, and its correct output holds two pairs of coincident-but-
  // distinct vertices - the configuration a false merge destroys.
  fixtures.push_back({"two-edge-touching-cubes",
                      Impl(Concat({UnitCubeAt(1.0, vec3(0.0)),
                                   UnitCubeAt(1.0, vec3(1, 1, 0))})),
                      false, -1, 2.0});

  // The main self-overlap case. Union volume by inclusion-exclusion:
  // 8 + 8 - (1 * 1.5 * 1.75) = 13.375.
  fixtures.push_back({"two-overlapping-cubes",
                      Impl(Concat({UnitCubeAt(2.0, vec3(0.0)),
                                   UnitCubeAt(2.0, vec3(1.0, 0.5, 0.25))})),
                      true, 0, 13.375});

  // Three sheets over one region - winding 3 at the core, which is what makes
  // vertex multiplicity a real decision rather than a `{0,1}` indicator.
  // 24 - (2.625 + 1.875 + 3.375) + 1.25 = 17.375.
  fixtures.push_back({"three-overlapping-cubes",
                      Impl(Concat({UnitCubeAt(2.0, vec3(0.0)),
                                   UnitCubeAt(2.0, vec3(1.0, 0.5, 0.25)),
                                   UnitCubeAt(2.0, vec3(0.5, 1.0, 0.75))})),
                      true, 0, 17.375});

  // Curved, many faces, no analytic answer - differentials only.
  fixtures.push_back({"two-overlapping-spheres",
                      Impl(Concat({Manifold::Sphere(1.0, {16}),
                                   Manifold::Sphere(1.0, {16}).Translate(
                                       vec3(0.75, 0.3, 0.1))})),
                      true, 0, -1.0});

  return fixtures;
}

const std::vector<Fixture>& Fixtures() {
  static const std::vector<Fixture> fixtures = MakeFixtures();
  return fixtures;
}

// ---------------------------------------------------------------------------
// THE BATTERY.
// ---------------------------------------------------------------------------

// Defined below with the rest of the emitters; declared here because the
// symmetric-difference arm needs an independent solid to compare against and
// this is the one shipped call that produces one.
Impl ReferenceEmit(const Impl& in);

Violations Grade(const MeshEmitter& emit, const Fixture& fx) {
  Violations out;
  const Impl emitted = emit(fx.input);

  // (b) IS IT A VALID SOLID.
  out.AddIf(emitted.status_ != Manifold::Error::NoError, kStatusNoError);
  out.AddIf(emitted.NumTri() == 0, kOutputNonempty);
  const bool manifold = emitted.IsManifold();
  const bool twoManifold = emitted.Is2Manifold();
  out.AddIf(!manifold, kOutputIsManifold);
  out.AddIf(!twoManifold, kOutputIs2Manifold);
  if (!manifold || !twoManifold) {
    // Stop here. Nothing metric means anything about a mesh that is not a
    // valid complex, and several shipped calls ASSERT on validity - reaching
    // `GetMeshGL64` with an unpaired halfedge throws out of `sort.cpp:303`
    // under `MANIFOLD_ASSERT=ON`. A grader has to be total over the outputs it
    // is handed, including the broken ones it exists to catch.
    return out;
  }
  out.AddIf(emitted.IsSelfIntersecting(), kOutputNotSelfIntersecting);

  // (b) IS IT THE SAME SOLID. Membership is asked against the INPUT, whose
  // `{w >= 1}` set IS the target solid - note the input's own `Volume()` is
  // the signed sum and is NOT the truth (16.0 for a fixture whose solid is
  // 13.375), which is why the volume truth is analytic and separate.
  const Manifold emittedManifold = Wrap(emitted);
  if (fx.analyticVolume >= 0.0) {
    out.AddIf(emittedManifold.Genus() != fx.analyticGenus, kTruthGenus);
    out.AddIf(!WithinRelative(emittedManifold.Volume(), fx.analyticVolume,
                              kVolumeRelBand, 1.0),
              kTruthVolume);
  }
  {
    vec3 inLo, inHi, outLo, outHi;
    VertexBounds(fx.input, inLo, inHi);
    VertexBounds(emitted, outLo, outHi);
    const std::vector<vec3> pts =
        LatticeOver(la::min(inLo, outLo), la::max(inHi, outHi), kLatticeSteps);
    out.AddIf(Membership(emitted, pts) != Membership(fx.input, pts),
              kTruthMembership);
  }
  {
    // THE SAME SOLID, not the same numbers about it. Graded relative to the
    // reference's own volume with the same band every other volume claim uses.
    const Impl reference = ReferenceEmit(fx.input);
    const double diff = SymmetricDifferenceVolume(emitted, reference);
    out.AddIf(!WithinRelative(diff, 0.0, kVolumeRelBand,
                              std::max(Wrap(reference).Volume(), 1.0)),
              kTruthSymmetricDifference);
  }

  // (c) TRANSFORM INVARIANCE. The only arm that generates new inputs:
  // rotating re-runs every predicate at a different rounding, so comparing
  // `E(T(x))` with `T(E(x))` is a real differential and not a restatement.
  const mat3x4 rotations[] = {Rotation(17.0, 23.0, 31.0),
                              Rotation(-41.0, 5.0, 97.0),
                              Rotation(180.0, 45.0, 0.0)};
  for (const mat3x4& r : rotations)
    CompareSolids(kContextRotate, emit(fx.input.Transform(r)),
                  emitted.Transform(r), out);

  const mat3x4 translations[] = {Translation(vec3(0.4, 0.0, 0.0)),
                                 Translation(vec3(-3.5, 2.25, 7.125))};
  for (const mat3x4& t : translations)
    CompareSolids(kContextTranslate, emit(fx.input.Transform(t)),
                  emitted.Transform(t), out);

  const mat3x4 scalings[] = {Scaling(4.0), Scaling(0.25)};
  for (const mat3x4& s : scalings)
    CompareSolids(kContextScale, emit(fx.input.Transform(s)),
                  emitted.Transform(s), out);

  // (c) VERTEX RELABELLING. Same solid, different storage order.
  CompareSolids(kContextPermute, emit(PermuteVertices(fx.input)), emitted, out);

  // (d) IDENTITY ON A CLEAN INPUT - a mesh with no self-intersection must come
  // back as the same solid, and in fact unchanged.
  if (!fx.selfIntersecting)
    CompareSolids(kContextCleanInput, emitted, fx.input, out);

  // (e) IDEMPOTENCE.
  const Impl twice = emit(emitted);
  CompareSolids(kContextIdempotent, twice, emitted, out);
  CompareBytes(kContextIdempotent, twice, emitted, out);

  return out;
}

// ---------------------------------------------------------------------------
// THE REFERENCE EMITTER - shipped code, no geometry of ours.
// ---------------------------------------------------------------------------

// `Decompose` + `BatchBoolean(Add)` IS a self-overlap remover for the case
// where the overlapping sheets are separate components, and every decision in
// it is upstream's `Boolean3::Result`. It is the emitter this battery is
// red-first-verified against.
Impl ReferenceEmit(const Impl& in) {
  return Unwrap(Manifold::BatchBoolean(Wrap(in).Decompose(), OpType::Add));
}

// ---------------------------------------------------------------------------
// THE DRIVER - the production entry point, plugged in with the one-line hook
// this file's header promised. Chunk 4a, the walking skeleton.
// ---------------------------------------------------------------------------

Impl DriverEmit(const Impl& in) {
  return manifold::RemoveOverlaps3D(in, nullptr);
}

// WHAT THE DRIVER VIOLATES TODAY, pinned per fixture BY NAME.
//
// The driver is graded by a PIN and not by "no violations", because it is still
// incomplete. Pinning the exact list makes the incompleteness a fact the build
// enforces in BOTH directions - a new failure reds, and so does a failure that
// disappears, which is what brings the next chunk back here to say what it
// fixed.
//
// The four clean fixtures pin to EMPTY, and that is the identity-on-a-clean-
// input witness in its strongest available form: all four solid channels, in
// all six comparison contexts, plus the byte-level idempotence claim.
//
// TWO OF THE THREE SELF-OVERLAPPING FIXTURES ARE NOW REMOVED CORRECTLY (chunk
// 4c). `two-overlapping-cubes` comes out at the analytic 13.375 with genus 0
// and no self-intersection, and the sphere pair comes out valid and
// non-self-intersecting; every differential, membership and idempotence-of-the-
// SOLID channel is green on both.
//
// WHAT THEY STILL VIOLATE IS `idempotent.bytes`, AND IT IS THE SAME MEASURED
// FACT THAT DELETED `clean-input.bytes`. Running the driver twice returns the
// SAME SOLID - same 20 vertices, same 36 triangles, volume equal to the last
// bit - but 39 of 108 `triVerts` entries differ, because pass one triangulates
// polygonal faces cut by the crossing curve and pass two triangulates the
// triangles that came out of it. A byte claim across a retriangulation is false
// for any emitter that cuts faces, which is why `idempotent.genus`,
// `idempotent.volume`, `idempotent.bounds` and `idempotent.membership` are the
// claims that carry the meaning and they are all green.
//
// `three-overlapping-cubes` RESOLVES TO ITS EXACT TRUTH SINCE `cru-triple-end`,
// and the four names that said otherwise have LEFT this pin.
//
// Its arrangement has exactly two points interior to three of its FACES, and
// both of them land on a triangulation DIAGONAL, so neither is interior to
// three TRIANGLES:
//
//   (1, 1, 2)     on the first cube's top face, whose square is [0,2]x[0,2] -
//                 (1,1) is its centre, which is exactly where the diagonal runs
//   (1, 2, 0.75)  on the second cube's `x=1` face, square [0.5,2.5]x[0.25,2.25]
//                 - and 0.75 = 2.75 - 2 puts it on that square's anti-diagonal
//
// A point on the diagonal is a point on a SOURCE EDGE of the face that owns it,
// so the face's two intersection-segments are both clipped exactly there and
// meet in a V rather than crossing in an X. That is the class `dyadic.99`
// dissects, and `SelfTriplePoints` produces those points now: measured base
// volume 17.375, genus 0, not self-intersecting, symmetric difference inside
// the band. `output-not-self-intersecting`, `truth.genus`, `truth.volume` and
// `truth.symmetric-difference` are gone from the pin below.
//
// THE TRANSFORM CHANNELS ARE CLEAN. The fixture has three parts, so the
// operator takes the join route (`JoinParts`): each cube is resolved alone
// and upstream's booleans compose them. Every rotated and translated variant
// resolves to the base's exact solid, so no `rotate.*` or `translate.*` name
// is violated.
//
// `idempotent.bytes` joined for the ordinary reason stated at the top of this
// comment: the driver now CUTS this fixture's faces, so pass two retriangulates
// what pass one produced. `idempotent.genus`, `.volume`, `.bounds` and
// `.membership` - the claims that carry the meaning - are all green, and the
// two other cutting fixtures carry exactly this name and nothing else.
//
// The triple-point capability itself is graded in `b3_remove_overlaps3_test`:
// `ATriplePointResolvesToTheUnion` (a non-degenerate three-cube pile at its
// exact analytic union, with both triple-point positions pinned) and
// `ThreeShellsResolveToTheAnalyticUnion` (40 random three-box poses).
struct DriverPin {
  const char* fixture;
  std::vector<std::string> violations;
};

std::vector<DriverPin> DriverPins() {
  return {
      {"clean-cube", {}},
      {"clean-genus-one", {}},
      {"two-disjoint-shells", {}},
      {"two-edge-touching-cubes", {}},
      {"two-overlapping-cubes", {"idempotent.bytes"}},
      // `idempotent.bytes` is the retriangulation claim every cutting fixture
      // here carries; the transform channels are clean (see above).
      //
      // STATE CHANGE DECLARED (cru-dyadic-fourth): `permute.genus` and
      // `permute.volume` LEAVE this pin. The VERTEX-RELABELLED variant used to
      // publish a different solid from the base and now publishes the same one.
      // The direction is readable off this list rather than assumed: the
      // `truth.*` names are absent before and after, so the base answer was and
      // is the exact truth, and what moved is the variant that disagreed with
      // it. Cause: this commit's widening of the two triple-point guards -
      // measured by rebuilding the base `src/` under this pin, where the two
      // names are violated again. WHICH of the two halves does it is NOT
      // established here and this comment does not claim it.
      {"three-overlapping-cubes", {"idempotent.bytes"}},
      // No analytic truth on the polyhedral sphere pair, so only the
      // differential and validity channels apply to it.
      {"two-overlapping-spheres", {"idempotent.bytes"}},
  };
}

// ---------------------------------------------------------------------------
// THE BROKEN ARMS. Each exists to make one assertion go red.
// ---------------------------------------------------------------------------

// Does nothing. The overlap survives.
Impl ArmPassThrough(const Impl& in) { return in; }

// Keeps one component and drops the rest.
Impl ArmDropComponent(const Impl& in) {
  const std::vector<Manifold> parts = Wrap(in).Decompose();
  return parts.empty() ? Impl() : Unwrap(parts.front());
}

// Answers the wrong question.
Impl ArmIntersectNotUnion(const Impl& in) {
  return Unwrap(
      Manifold::BatchBoolean(Wrap(in).Decompose(), OpType::Intersect));
}

// Emits nothing.
Impl ArmEmptyOutput(const Impl&) { return Impl(); }

// Fails closed. `failure-is-a-counterexample`: a driver that returns a status
// instead of a mesh is a defect, so the battery has to be able to say so.
Impl ArmErrorStatus(const Impl&) {
  Impl out;
  out.MakeEmpty(Manifold::Error::NotManifold);
  return out;
}

// One halfedge left unpaired - the exact shape of the target-shape attack's
// `C_NoCrossFacePair` probe, which triangulates happily and returns a silently
// non-manifold mesh.
Impl ArmUnpairOneHalfedge(const Impl& in) {
  Impl out = ReferenceEmit(in);
  out.halfedge_.MakeUnique();
  out.halfedge_.SetPair(0, -1);
  return out;
}

// IDENTITY COLLAPSE, the merge form: two vertices at the SAME position given
// one index. On shells that meet along an edge this leaves a valid halfedge
// pairing and an unchanged genus and volume - only `Is2Manifold` sees it.
Impl ArmWeldCoincidentVerts(const Impl& in) {
  Impl out = ReferenceEmit(in);
  out.halfedge_.MakeUnique();
  std::vector<int> alias(out.NumVert());
  for (size_t v = 0; v < out.NumVert(); ++v) {
    alias[v] = static_cast<int>(v);
    for (size_t u = 0; u < v; ++u)
      if (out.vertPos_[u] == out.vertPos_[v]) {
        alias[v] = static_cast<int>(u);
        break;
      }
  }
  for (int e = 0; e < static_cast<int>(out.halfedge_.size()); ++e)
    out.halfedge_.SetStart(e, alias[out.halfedge_.Start(e)]);
  return out;
}

// IDENTITY COLLAPSE, the near-merge form: one vertex displaced by 0.0122558
// model units, the measured displacement of the 4.714e9 R false merge.
Impl ArmNudgeOneVert(const Impl& in) {
  Impl out = ReferenceEmit(in);
  if (out.NumVert() > 0) out.vertPos_[0] += vec3(0.0122558, 0.0, 0.0);
  // Round-trip so `bBox_` and `collider_` match the moved vertex: an arm must
  // fail for the reason it names, not because it left a stale cache behind.
  return Unwrap(Wrap(out));
}

// A decision made from an ABSOLUTE coordinate grid - the rounded-scalar
// tie-break class. Correct-looking, and not equivariant under any transform
// that moves geometry off the grid.
Impl ArmAbsoluteGridQuantize(const Impl& in) {
  Impl out = ReferenceEmit(in);
  for (size_t v = 0; v < out.NumVert(); ++v) {
    out.vertPos_[v].x = std::round(out.vertPos_[v].x * 2.0) / 2.0;
    out.vertPos_[v].y = std::round(out.vertPos_[v].y * 2.0) / 2.0;
    out.vertPos_[v].z = std::round(out.vertPos_[v].z * 2.0) / 2.0;
  }
  return Unwrap(Wrap(out));
}

// A decision made from a DISCOVERY INDEX: keep whatever component vertex 0
// happens to belong to. Relabelling the vertices changes the answer.
Impl ArmComponentOfVertexZero(const Impl& in) {
  const int nTri = static_cast<int>(in.NumTri());
  if (nTri == 0) return Impl();
  int seed = 0;
  for (int e = 0; e < 3 * nTri; ++e)
    if (in.halfedge_.Start(e) == 0) {
      seed = e / 3;
      break;
    }
  std::vector<char> keep(nTri, 0);
  std::vector<int> stack{seed};
  keep[seed] = 1;
  while (!stack.empty()) {
    const int tri = stack.back();
    stack.pop_back();
    for (int e = 0; e < 3; ++e) {
      const int pair = in.halfedge_.Pair(3 * tri + e);
      if (pair < 0) continue;
      if (!keep[pair / 3]) {
        keep[pair / 3] = 1;
        stack.push_back(pair / 3);
      }
    }
  }
  MeshGL64 mesh;
  mesh.numProp = 3;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    mesh.vertProperties.push_back(in.vertPos_[v].x);
    mesh.vertProperties.push_back(in.vertPos_[v].y);
    mesh.vertProperties.push_back(in.vertPos_[v].z);
  }
  for (int tri = 0; tri < nTri; ++tri) {
    if (!keep[tri]) continue;
    for (int e = 0; e < 3; ++e)
      mesh.triVerts.push_back(in.halfedge_.Start(3 * tri + e));
  }
  return Impl(mesh);
}

// A decision anchored to an ABSOLUTE world position: union in a block that
// always sits at the same place. It merges with the input in one pose and
// stands apart in another, so the emitted solid's COMPONENT COUNT depends on
// where the caller happened to put the mesh.
Impl ArmAddWorldFixedBlock(const Impl& in) {
  const Manifold block =
      Manifold::Cube(vec3(0.5)).Translate(vec3(2.0, 2.0, 2.0));
  return Unwrap(
      Manifold::BatchBoolean({Wrap(ReferenceEmit(in)), block}, OpType::Add));
}

// Non-idempotent in TOPOLOGY rather than in geometry: append a block just
// beyond the CURRENT bounds, so every pass grows one more component.
Impl ArmAppendBlockBeyondBounds(const Impl& in) {
  const Impl base = ReferenceEmit(in);
  vec3 lo, hi;
  VertexBounds(base, lo, hi);
  const Manifold block =
      Manifold::Cube(vec3(0.5)).Translate(hi + vec3(0.5, 0.5, 0.5));
  return Unwrap(Manifold::BatchBoolean({Wrap(base), block}, OpType::Add));
}

// Moves the geometry a little on every pass - the shape a missing
// bounded-distortion result takes when it is wrong.
Impl ArmShrinkEachPass(const Impl& in) {
  return ReferenceEmit(in).Transform(Scaling(1.0 - 1.0 / 256));
}

// THE ARM THE SYMMETRIC-DIFFERENCE NAME EXISTS FOR - `cru-driver-attack`
// surface 5, rebuilt here so the blind spot has a permanent witness rather
// than a paragraph in a report.
//
// It MOVES MATERIAL on `two-overlapping-cubes`: a 0.2 cube centred on the
// `x = 0` face cuts a notch whose inside half is exactly `0.2^3 / 2`, and an
// identical cube centred on cube A's exposed `x = 2` face (at `y < 0.5`,
// `z < 0.25`, where cube B is not) adds a bump of exactly the same volume
// outside. The two cancel, and neither reaches the bounding box, so volume,
// genus, bounds and the 343 membership samples all still match.
//
// The positions are specific to that fixture ON PURPOSE - a generic
// construction would have to find a flat exposed face, which is a second
// implementation of a question the fixture already answers. On the other
// fixtures the arm still runs and still emits a valid solid; it simply is not
// the demonstration there.
Impl ArmMoveMaterial(const Impl& in) {
  const Manifold base = Wrap(ReferenceEmit(in));
  const double d = 0.2;
  const Manifold notch =
      Manifold::Cube(vec3(d), true).Translate(vec3(0.0, 1.3, 1.25));
  const Manifold bump =
      Manifold::Cube(vec3(d), true).Translate(vec3(2.0, 0.25, 0.125));
  return Unwrap(Manifold::BatchBoolean({base - notch, bump}, OpType::Add));
}

struct BrokenArm {
  const char* name;
  MeshEmitter emit;
  const char* fixture;
  std::string expected;
};

std::vector<BrokenArm> BrokenArms() {
  return {
      {"pass-through", ArmPassThrough, "two-overlapping-cubes",
       kOutputNotSelfIntersecting},
      {"drop-component", ArmDropComponent, "two-disjoint-shells", kTruthVolume},
      {"intersect-not-union", ArmIntersectNotUnion, "two-overlapping-cubes",
       kTruthVolume},
      {"empty-output", ArmEmptyOutput, "two-overlapping-cubes",
       kOutputNonempty},
      {"error-status", ArmErrorStatus, "two-overlapping-cubes", kStatusNoError},
      {"unpair-one-halfedge", ArmUnpairOneHalfedge, "two-overlapping-cubes",
       kOutputIsManifold},
      {"weld-coincident-verts", ArmWeldCoincidentVerts,
       "two-edge-touching-cubes", kOutputIs2Manifold},
      {"nudge-one-vert", ArmNudgeOneVert, "clean-cube",
       Named(kContextCleanInput, kCheckVolume)},
      {"absolute-grid-quantize", ArmAbsoluteGridQuantize,
       "two-overlapping-cubes", Named(kContextRotate, kCheckVolume)},
      {"component-of-vertex-zero", ArmComponentOfVertexZero,
       "two-disjoint-shells", Named(kContextPermute, kCheckGenus)},
      {"append-block-beyond-bounds", ArmAppendBlockBeyondBounds,
       "two-overlapping-cubes", Named(kContextIdempotent, kCheckGenus)},
      {"shrink-each-pass", ArmShrinkEachPass, "two-overlapping-cubes",
       Named(kContextIdempotent, kCheckVolume)},
      {"add-world-fixed-block", ArmAddWorldFixedBlock, "two-overlapping-cubes",
       Named(kContextTranslate, kCheckGenus)},
      {"move-material", ArmMoveMaterial, "two-overlapping-cubes",
       kTruthSymmetricDifference},
  };
}

const Fixture& FixtureNamed(const char* name) {
  for (const Fixture& fx : Fixtures())
    if (std::string(fx.name) == name) return fx;
  ADD_FAILURE() << "no fixture named " << name;
  return Fixtures().front();
}

// The pinned assertion list. Hand-enumerated on purpose: a self-deriving
// ratchet guards nothing.
std::vector<std::string> PinnedAssertions() {
  return {
      "status-no-error",
      "output-nonempty",
      "output-is-manifold",
      "output-is-2-manifold",
      "output-not-self-intersecting",
      "truth.genus",
      "truth.volume",
      "truth.membership",
      "truth.symmetric-difference",
      "rotate.genus",
      "rotate.volume",
      "rotate.bounds",
      "rotate.membership",
      "translate.genus",
      "translate.volume",
      "translate.bounds",
      "translate.membership",
      "scale.genus",
      "scale.volume",
      "scale.bounds",
      "scale.membership",
      "permute.genus",
      "permute.volume",
      "permute.bounds",
      "permute.membership",
      "clean-input.genus",
      "clean-input.volume",
      "clean-input.bounds",
      "clean-input.membership",
      "idempotent.genus",
      "idempotent.volume",
      "idempotent.bounds",
      "idempotent.membership",
      "idempotent.bytes",
  };
}

// ---------------------------------------------------------------------------
// TESTS.
// ---------------------------------------------------------------------------

TEST(OutputOracle, FixturesAreWhatTheyClaim) {
  for (const Fixture& fx : Fixtures()) {
    EXPECT_EQ(fx.input.status_, Manifold::Error::NoError) << fx.name;
    EXPECT_TRUE(fx.input.IsManifold()) << fx.name;
    EXPECT_TRUE(fx.input.Is2Manifold()) << fx.name;
    EXPECT_EQ(fx.input.IsSelfIntersecting(), fx.selfIntersecting) << fx.name;
    EXPECT_GT(fx.input.NumTri(), 0u) << fx.name;
  }
  // Every field a guarded claim distinguishes takes at least two values.
  bool sawSelfIntersecting = false, sawClean = false;
  bool sawAnalytic = false, sawNoAnalytic = false;
  std::vector<int> genera;
  for (const Fixture& fx : Fixtures()) {
    sawSelfIntersecting |= fx.selfIntersecting;
    sawClean |= !fx.selfIntersecting;
    sawAnalytic |= fx.analyticVolume >= 0.0;
    sawNoAnalytic |= fx.analyticVolume < 0.0;
    if (fx.analyticVolume >= 0.0) genera.push_back(fx.analyticGenus);
  }
  EXPECT_TRUE(sawSelfIntersecting);
  EXPECT_TRUE(sawClean);
  EXPECT_TRUE(sawAnalytic);
  EXPECT_TRUE(sawNoAnalytic);
  std::sort(genera.begin(), genera.end());
  genera.erase(std::unique(genera.begin(), genera.end()), genera.end());
  EXPECT_GE(genera.size(), 3u) << "genus must take more than one value";
}

TEST(OutputOracle, ReferenceEmitterHasNoViolations) {
  for (const Fixture& fx : Fixtures()) {
    const Violations v = Grade(ReferenceEmit, fx);
    EXPECT_TRUE(v.Empty()) << fx.name << ": " << v.Join();
  }
}

// THE DRIVER, GRADED. Every fixture is pinned, so a fixture added without a
// pin fails here rather than going ungraded.
TEST(OutputOracle, DriverViolatesExactlyItsPinnedList) {
  const std::vector<DriverPin> pins = DriverPins();
  ASSERT_EQ(pins.size(), Fixtures().size());
  for (const DriverPin& pin : pins) {
    // A FIXTURE THAT FAILS ONE OF THE OPERATOR'S NINE ASSERTIONS. Under
    // `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` that assertion RAISES, so the
    // driver emits nothing and every name below - which is a property of the
    // emitted solid - has nothing to grade. Release runs every branch,
    // publishes the pass-through and grades the whole pinned list.
    //
    // WHAT SURVIVES THE RAISE, AND IT IS NOT NOTHING: a fixture whose pin is
    // EMPTY is one the driver handles cleanly, so a raise on such a fixture is
    // a regression this reds on.
    Violations v;
    const std::string raisedAt = b3pose::RunCatchingAssertion(
        [&] { v = Grade(DriverEmit, FixtureNamed(pin.fixture)); });
    if (!raisedAt.empty()) {
      EXPECT_FALSE(pin.violations.empty())
          << pin.fixture << " is pinned as CLEAN and the operator raised on"
          << " it: " << raisedAt;
      continue;
    }
    std::vector<std::string> got = v.Names();
    std::vector<std::string> want = pin.violations;
    // Compare as SETS: the order `Grade` happens to add names in carries no
    // meaning, and pinning it would be a constraint on nothing.
    std::sort(got.begin(), got.end());
    std::sort(want.begin(), want.end());
    EXPECT_EQ(got, want) << pin.fixture << ": violated " << v.Join();
  }
}

// THE BLIND SPOT, SHOWN RATHER THAN DESCRIBED. `move-material` violates the
// symmetric-difference name AND NOTHING ELSE on this fixture: same volume,
// same genus, same bounds, same 343 membership samples, equivariant under
// every differential context, idempotent - and a different solid.
//
// This is the test that makes the new arm load-bearing. Without it the arm is
// just one more name that some broken emitter happens to fire; with it, the
// gap the attack found is a fact the build enforces.
TEST(OutputOracle, TheSymmetricDifferenceArmIsTheOnlyOneThatSeesMovedMaterial) {
  const Fixture& fx = FixtureNamed("two-overlapping-cubes");
  const Impl moved = ArmMoveMaterial(fx.input);
  const Impl reference = ReferenceEmit(fx.input);

  // EVERY QUANTITY THE OTHER `truth.*` NAMES ARE FUNCTIONS OF, asserted equal.
  // This is `cru-driver-attack` surface 5 made permanent: the four metric
  // names have a blind cone and this is a point inside it.
  EXPECT_EQ(Wrap(moved).Volume(), Wrap(reference).Volume());
  EXPECT_EQ(Wrap(moved).Genus(), Wrap(reference).Genus());
  vec3 mLo, mHi, rLo, rHi;
  VertexBounds(moved, mLo, mHi);
  VertexBounds(reference, rLo, rHi);
  EXPECT_EQ(mLo, rLo);
  EXPECT_EQ(mHi, rHi);
  const std::vector<vec3> pts =
      LatticeOver(la::min(mLo, rLo), la::max(mHi, rHi), kLatticeSteps);
  ASSERT_EQ(pts.size(), 343u);
  EXPECT_EQ(Membership(moved, pts), Membership(reference, pts));
  EXPECT_TRUE(moved.IsManifold());
  EXPECT_TRUE(moved.Is2Manifold());
  EXPECT_FALSE(moved.IsSelfIntersecting());

  // ...and it is a DIFFERENT SOLID, by four orders of magnitude more than the
  // volume band those names are graded with.
  EXPECT_NEAR(SymmetricDifferenceVolume(moved, reference), 0.008, 1e-9);

  // The battery agrees: of the eight `truth.*` and validity names, exactly one
  // fires.
  const Violations v = Grade(ArmMoveMaterial, fx);
  EXPECT_TRUE(v.Has(kTruthSymmetricDifference)) << v.Join();
  for (const char* quiet : {kStatusNoError, kOutputNonempty, kOutputIsManifold,
                            kOutputIs2Manifold, kOutputNotSelfIntersecting,
                            kTruthGenus, kTruthVolume, kTruthMembership})
    EXPECT_FALSE(v.Has(quiet)) << quiet << " should not fire; " << v.Join();
}

// THE HONEST LIMIT OF THAT ARM, stated as a test rather than as a sentence.
// It anchors its notch and bump to WORLD positions, so it is not equivariant
// and the differential contexts do catch it. The attack's claim was about the
// four metric names, and that is what the test above pins. An emitter that
// moved material equivariantly would be caught by NOTHING but the new name -
// there is no construction of one here, because deriving the notch from the
// mesh needs a rotation-stable feature of the output and `SortGeometry`'s
// Morton order is not one. DECLARED GAP, owner: whoever needs a stronger
// blind-spot witness than the metric cone.
TEST(OutputOracle, TheMovedMaterialArmIsWorldAnchoredAndSaysSo) {
  const Violations v =
      Grade(ArmMoveMaterial, FixtureNamed("two-overlapping-cubes"));
  EXPECT_TRUE(v.Has(Named(kContextRotate, kCheckVolume))) << v.Join();
}

TEST(OutputOracle, BrokenArmsAreCaught) {
  for (const BrokenArm& arm : BrokenArms()) {
    const Violations v = Grade(arm.emit, FixtureNamed(arm.fixture));
    EXPECT_TRUE(v.Has(arm.expected))
        << arm.name << " on " << arm.fixture << " should have violated "
        << arm.expected << "; it violated " << v.Join();
  }
}

// Every violation name any broken arm produces on any fixture, computed once
// and shared by the two tests below.
const std::vector<std::string>& FiredAssertions() {
  static const std::vector<std::string> fired = [] {
    std::vector<std::string> names;
    for (const BrokenArm& arm : BrokenArms())
      for (const Fixture& fx : Fixtures()) {
        // Bind the grade to a local: a range-for over `Grade(...).Names()`
        // iterates a reference into a temporary that is already dead.
        const Violations graded = Grade(arm.emit, fx);
        for (const std::string& name : graded.Names()) names.push_back(name);
      }
    std::sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    return names;
  }();
  return fired;
}

// THE GATE. An assertion no broken arm can make fail is not an assertion.
// This is the mechanized, permanent form of chunk 2's red-first requirement:
// it fails the day an assertion loses its teeth, rather than that being
// noticed by a person once.
TEST(OutputOracle, EveryPinnedAssertionIsFiredBySomeBrokenArm) {
  const std::vector<std::string>& fired = FiredAssertions();
  for (const std::string& name : PinnedAssertions())
    EXPECT_NE(std::find(fired.begin(), fired.end(), name), fired.end())
        << name
        << " is never violated by any broken arm - delete it or find an arm "
           "that reds it";
}

// The vocabulary is a closed list, pinned by name. An assertion that fires but
// is not on the list fails here, so a new check cannot arrive unannounced.
TEST(OutputOracle, AssertionVocabularyIsPinned) {
  std::vector<std::string> pinned = PinnedAssertions();
  std::sort(pinned.begin(), pinned.end());
  for (const std::string& name : FiredAssertions())
    EXPECT_NE(std::find(pinned.begin(), pinned.end(), name), pinned.end())
        << name << " is produced but not pinned";
  EXPECT_EQ(FiredAssertions().size(), pinned.size());
}

}  // namespace
