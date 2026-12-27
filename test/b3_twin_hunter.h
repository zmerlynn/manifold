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

#pragma once

// THE TWIN HUNTER - given a pose, which transforms CHANGE THE ANSWER?
//
// WHY THIS EXISTS. A TWIN is two inputs that differ by something which CANNOT
// matter - a mirror, an exact integer translation, a rotation, a reordering of
// the parts - and that get DIFFERENT answers. It removes the explanation
// space: no property of the geometry can explain the difference, so the
// difference is in the code, and the work becomes "find where the two runs
// first diverge" instead of "reason about what this decision should do". On
// 2026-08-08 three lanes picked their entry point that way and all three
// landed a fix (`cru-mirror-asymmetry`, `cru-translation-flip`,
// `cru-axis-twin`); every dissection that started at the symptom site instead
// did not, and one burned 23 rewrites of a decision its failing records never
// reach. Each of those three ALSO spent a large part of its budget building
// the twin by hand before it could start. This file is that step, done once.
//
// WHAT IT IS NOT. Transforming an INPUT to diagnose it is not a coordinate
// move in the shipped path. Nothing here recenters, rescales, snaps, or picks
// a canonical frame, and no transform this file builds is ever proposed as a
// FIX - those are rejected directions (`.claude/lane-preamble.md` section 5),
// and the trap that section names is exactly this one: a mirror-dependent
// refusal makes "check both mirrors" read like the definition of the fix. It
// is not. The question stays WHY an incidence goes missing, never WHICH FRAME
// we ask it in. This is a FINDER, not a FIXER: it names the pair of inputs a
// dissection should diff, and stops there.
//
// THREE THINGS THE PRIOR LANES LEARNED THE HARD WAY, ALL THREE BUILT IN HERE.
//
// 1. BUILD THE TWIN FROM THE POSE'S OWN PARTS, NEVER BY PAIRING TWO FAMILY
//    MEMBERS. `cru-mirror-asymmetry` compared the reflex family's `notch` arm
//    against its `mirror` arm, which are congruent AS A SOLID and NOT AS A
//    MESH - 16 of 36 triangles differ, because the two arms come from two
//    independent booleans that split their quads along opposite diagonals.
//    That confound cannot be separated from a reflection defect after the
//    fact. `Transformed()` below maps the pose's OWN parts, so the meshes stay
//    combinatorially identical (`Manifold::Impl::Transform` keeps `vertPos_`
//    and `halfedge_` order and only flips the winding when the determinant is
//    negative), and the isometry is the only variable.
//
// 2. AN EXACT TRANSFORM AND A ROUNDING ONE ARE DIFFERENT WITNESSES, SO EVERY
//    TRANSFORM IS LABELLED. An EXACT integer translation creates and destroys
//    no coincidence, so a changed answer cannot be blamed on the geometry at
//    all - it is the strongest witness available. One that ROUNDS has produced
//    a genuinely different mesh and proves nothing about the operator.
//    `cru-translation-flip` reported its first test of this as VACUOUS for
//    exactly that reason: it compared the stored coordinate against `a + d`,
//    which is the same rounding that produced it, so the check could only ever
//    pass. `InputCheck` below certifies the addition itself instead.
//
// 3. A DIFFERENT TRIANGULATION IS NOT A DEFECT. Equivariance is of the SOLID,
//    not of the mesh, so the verdict is THREE-WAY: `resolved` moved (a
//    totality defect - the twin), the SOLID moved (the worst case there is),
//    or only the MESH moved (fine under the contract, and reporting it as a
//    defect would bury the other two).
//
// THE ARITHMETIC. Every isometry here is a SIGNED PERMUTATION of the
// coordinates, so its matrix product is exact in binary64 for every input and
// so is its inverse - there is no such thing as a rounding mirror or a
// rounding quarter turn in this sweep. The only rounding a transform can do is
// in a translation's addition, and `ExactSum` certifies that per coordinate
// with a Knuth 2Sum: six binary64 operations, no wider type, no expansion, and
// it decides no geometry - it labels a DIAGNOSTIC transform EXACT or ROUNDING
// and nothing else. It would fail only if the sum overflowed, which the
// declared input domain (`|coord| <= 2^100`) and the shifts here (at most
// `2^99`, the octave ladder's far end) make impossible.
//
// TWO DIRECTIONS, AND THE SECOND ONE WAS MISSING UNTIL 2026-08-09. `Hunt`
// answers "does a transform make this REFUSING pose resolve"; `HuntTotality`,
// at the bottom of this file, answers the other one - "does a transform make
// this RESOLVING pose refuse". The full sweep only ever ran the first, over
// poses selected by `if (probe.resolved) continue;`, so the second direction
// was structurally unobservable over ~1,151 poses.
//
// COST. One `RemoveOverlaps3D` per (pose, transform), plus the truth boolean
// only where a pose RESOLVES and the caller asked for it, plus two booleans
// only where two resolved outputs disagree on their mesh but agree on their
// volume. The full sweep is expensive and must not run on every gate; see
// `b3_twin_hunter_test.cpp` for what is pinned and what is env-gated.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"

namespace b3twin {

using b3pose::Pose;
using b3pose::PosePart;
using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec3;
using Impl = Manifold::Impl;
using mat3x4 = manifold::mat3x4;

// ---------------------------------------------------------------------------
// THE EXACTNESS CERTIFICATE
// ---------------------------------------------------------------------------

/// Is `a + b` exactly representable? Knuth's 2Sum: `s` is the rounded sum and
/// `err` is the exact residual, so the sum is exact iff `err` is zero. This is
/// a CHECK ON THE INPUT, not arithmetic in any decision - it exists so a
/// transform can be labelled EXACT or ROUNDING, which is the difference
/// between a witness and a vacuous test.
inline bool ExactSum(double a, double b) {
  const double s = a + b;
  const double bb = s - a;
  const double err = (a - (s - bb)) + (b - bb);
  return err == 0.0;
}

// ---------------------------------------------------------------------------
// THE TRANSFORM VOCABULARY
// ---------------------------------------------------------------------------

/// The four kinds of twin the record names, cheapest first. `kInside` (two
/// instances of one configuration inside a single pose) is the fifth kind and
/// it is NOT here: it needs no transform, so there is nothing for a sweep to
/// do with it.
enum class TwinKind {
  /// A signed permutation of the coordinates. Exact for every input.
  kIsometry,
  /// A whole-pose integer translation. Exact or rounding, per pose.
  kTranslation,
  /// The pose's parts in another order. Changes nothing geometric at all.
  kReorder,
  /// The CONTROL: one part moved by a small dyadic amount, so whatever
  /// coincidence the pose carries is no longer exact. This one DOES change
  /// the solid on purpose, so it is graded on `resolved` alone.
  kNudge,
};

/// One transform of a pose. The linear part is `out[i] = sign[i] *
/// in[axis[i]]` - a signed permutation and nothing else, which is what makes
/// every isometry in this file exact in both directions.
struct TwinTransform {
  /// A `std::string` rather than a `const char*` because the octave ladder
  /// below NAMES ITS OWN TRANSFORMS - `shift.e52` is built from an integer, so
  /// there is no literal to point at and a table of static storage would be a
  /// second list to keep in step with the first.
  std::string name = "id";
  TwinKind kind = TwinKind::kIsometry;
  int axis[3] = {0, 1, 2};
  double sign[3] = {1.0, 1.0, 1.0};
  /// Applied to every part, after the linear map.
  vec3 shift = vec3(0.0);
  /// Applied to every part EXCEPT the first. This is what breaks a
  /// coincidence: translating the whole pose cannot, because the parts move
  /// together.
  vec3 partShift = vec3(0.0);
  /// Rotate the part list left by this many places.
  int rotateParts = 0;
  bool reverseParts = false;
};

inline TwinTransform Isometry(std::string name, int a0, int a1, int a2,
                              double s0, double s1, double s2) {
  TwinTransform t;
  t.name = std::move(name);
  t.kind = TwinKind::kIsometry;
  t.axis[0] = a0;
  t.axis[1] = a1;
  t.axis[2] = a2;
  t.sign[0] = s0;
  t.sign[1] = s1;
  t.sign[2] = s2;
  return t;
}

inline TwinTransform Translation(std::string name, vec3 d) {
  TwinTransform t;
  t.name = std::move(name);
  t.kind = TwinKind::kTranslation;
  t.shift = d;
  return t;
}

inline TwinTransform Reorder(std::string name, int rotate, bool reverse) {
  TwinTransform t;
  t.name = std::move(name);
  t.kind = TwinKind::kReorder;
  t.rotateParts = rotate;
  t.reverseParts = reverse;
  return t;
}

inline TwinTransform Nudge(std::string name, vec3 d) {
  TwinTransform t;
  t.name = std::move(name);
  t.kind = TwinKind::kNudge;
  t.partShift = d;
  return t;
}

/// The determinant of the signed permutation: the sign of the permutation
/// times the product of the three signs. Negative means the transform reverses
/// orientation, which `Manifold::Impl::Transform` answers by flipping the
/// winding - so a mirrored pose is still a solid, not an inside-out one.
inline double LinearDeterminant(const TwinTransform& t) {
  // Parity of the permutation `axis`, counted by inversions.
  int inversions = 0;
  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j)
      if (t.axis[i] > t.axis[j]) ++inversions;
  const double parity = (inversions % 2 == 0) ? 1.0 : -1.0;
  return parity * t.sign[0] * t.sign[1] * t.sign[2];
}

/// The matrix for one part. Column 3 is the translation, applied after the
/// linear map, so `Transform4x3` computes `linear * p + shift`.
inline mat3x4 PartMatrix(const TwinTransform& t, bool firstPart) {
  vec3 col[4] = {vec3(0.0), vec3(0.0), vec3(0.0),
                 t.shift + (firstPart ? vec3(0.0) : t.partShift)};
  for (int i = 0; i < 3; ++i) col[t.axis[i]][i] = t.sign[i];
  return mat3x4(col[0], col[1], col[2], col[3]);
}

/// The inverse of the whole map, as a matrix, for mapping an emitted SOLID
/// back to the home frame. `partShift` has no inverse here and needs none: the
/// nudge is never solid-compared, because it moves the geometry on purpose.
inline mat3x4 InverseMatrix(const TwinTransform& t) {
  vec3 col[4] = {vec3(0.0), vec3(0.0), vec3(0.0), vec3(0.0)};
  for (int i = 0; i < 3; ++i) {
    col[i][t.axis[i]] = t.sign[i];
    col[3][t.axis[i]] = -t.sign[i] * t.shift[i];
  }
  return mat3x4(col[0], col[1], col[2], col[3]);
}

/// Map a point in the TRANSFORMED frame back to the pose's home frame. Exact
/// whenever the subtraction is - which is always, for an isometry or a
/// reordering. `*exact` is cleared when it is not, so a comparison built on
/// this can say whether it is comparing values or roundings.
inline vec3 InverseApply(const TwinTransform& t, vec3 q, bool* exact) {
  vec3 r(0.0);
  for (int i = 0; i < 3; ++i) {
    if (!ExactSum(q[i], -t.shift[i])) *exact = false;
    r[i] = q[i] - t.shift[i];
  }
  vec3 p(0.0);
  // `out[i] = sign[i] * in[axis[i]]`, and every sign is +/-1, so the inverse
  // is the same multiplication read the other way.
  for (int i = 0; i < 3; ++i) p[t.axis[i]] = t.sign[i] * r[i];
  return p;
}

/// THE TWIN ITSELF: the pose's OWN parts, each mapped by the same transform.
/// Never a second family member - see note 1 in the file header.
inline Pose Transformed(const Pose& pose, const TwinTransform& t) {
  Pose out;
  out.name = pose.name + "|" + t.name;
  for (size_t i = 0; i < pose.parts.size(); ++i) {
    const PosePart& part = pose.parts[i];
    out.parts.push_back(
        {part.shape.Transform(PartMatrix(t, i == 0)), part.inward});
  }
  if (t.reverseParts)
    std::reverse(out.parts.begin(), out.parts.end());
  else if (t.rotateParts != 0 && !out.parts.empty())
    std::rotate(out.parts.begin(),
                out.parts.begin() + (t.rotateParts % out.parts.size()),
                out.parts.end());
  return out;
}

// ---------------------------------------------------------------------------
// WHAT THE TRANSFORM DID TO THE INPUT - measured, not assumed
// ---------------------------------------------------------------------------

/// `exact`: every coordinate of the transformed pose is the exact transform of
/// the coordinate it came from. `moved`: the transform actually changed a
/// coordinate or the part order. A transform that did NOT move the input is
/// VACUOUS and its agreement means nothing - which is how a nudge below one
/// ulp of the pose's own scale would otherwise read as evidence.
struct InputCheck {
  bool exact = true;
  bool moved = false;
};

inline InputCheck CheckInput(const Pose& pose, const TwinTransform& t) {
  InputCheck c;
  if (t.kind == TwinKind::kReorder) {
    const size_t n = pose.parts.size();
    c.exact = true;
    c.moved = n >= 2 && (t.reverseParts || (t.rotateParts % n) != 0);
    return c;
  }
  for (size_t i = 0; i < pose.parts.size(); ++i) {
    const MeshGL64 g = pose.parts[i].shape.GetMeshGL64();
    const size_t stride = g.numProp;
    const vec3 d = t.shift + (i == 0 ? vec3(0.0) : t.partShift);
    for (size_t v = 0; v + stride <= g.vertProperties.size(); v += stride) {
      for (int k = 0; k < 3; ++k) {
        // The linear map only permutes and negates, so it is exact and
        // magnitude-preserving; the only rounding available is the addition.
        const double before = t.sign[k] * g.vertProperties[v + t.axis[k]];
        if (!ExactSum(before, d[k])) c.exact = false;
        if (before + d[k] != before) c.moved = true;
      }
    }
  }
  // An isometry always re-addresses the input even when the vertex SET is
  // symmetric, so it is never vacuous in the sense this flag guards.
  if (t.kind == TwinKind::kIsometry) c.moved = true;
  return c;
}

// ---------------------------------------------------------------------------
// ONE RUN
// ---------------------------------------------------------------------------

/// `b3pose::RunPose` plus the one thing it drops - the emitted solid - and
/// minus the truth where the caller does not need it. The fields are computed
/// by the same calls `RunPose` uses, so this is not a second ruler.
struct TwinRun {
  bool resolved = false;
  int numTri = 0;
  double volume = 0.0;
  bool truthKnown = false;
  double truthVolume = 0.0;
  double symmetricDifference = 0.0;
  bool wrong = false;
  Manifold emitted;
  /// The raise's own text where the operator RAISED instead of returning; see
  /// `b3pose::PoseRecord::raisedAt`, which this mirrors field for field.
  /// `resolved` is false either way, so a twin verdict decided by the RECEIPT
  /// reads the same in both configurations. A verdict decided by the emitted
  /// COMPLEX cannot be taken here - there is none - so `Hunt` does not take
  /// one rather than compare two empty meshes and report them equal.
  std::string raisedAt;
  bool Raised() const { return !raisedAt.empty(); }
};

/// The operator on an input that has ALREADY BEEN BUILT. The totality sweep
/// below measures its input before handing it over - to tell an unconstructible
/// mesh from a refusal - and rebuilding it here to run it would be the same
/// `Impl` constructor twice per transform.
inline TwinRun RunTwinOnInput(const Impl& input) {
  TwinRun run;
  Impl out;
  run.raisedAt = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(input, nullptr, &run.resolved); });
  if (run.Raised()) {
    run.resolved = false;
    return run;
  }
  if (run.resolved && (b3pose::OutputCarriesDoubledSheet(out) ||
                       b3pose::OutputLosesInputMaterial(
                           input, out, b3pose::MaterialBand(out)))) {
    // THE TENTH ASSERTION WHERE IT IS INERT, PLUS THE MATERIAL QUESTION THE
    // OPERATOR DOES NOT ASK - the same two lines both ledger writers carry, and
    // for the same reason. Under `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` the
    // operator RAISES on a doubled sheet and the branch above has already taken
    // it; without them the operator returns the surface with `resolved ==
    // true`. A twin verdict that read differently in the two configurations
    // would be a twin of the BUILD.
    run.resolved = false;
    return run;
  }
  run.emitted = Manifold::FromImpl(std::make_shared<Impl>(out));
  run.numTri = static_cast<int>(out.NumTri());
  run.volume = run.emitted.Volume();
  return run;
}

inline TwinRun RunTwin(const Pose& pose, bool wantTruth) {
  TwinRun run = RunTwinOnInput(b3pose::PoseInput(pose));
  if (wantTruth) {
    const Manifold truth = b3pose::TruthSolid(pose);
    run.truthKnown = true;
    run.truthVolume = truth.Volume();
    // The truth is a function of the pose's own parts, so it survives a raise.
    // The DIFFERENCE against it is not - it needs the emitted solid, and a
    // raised run has none. `wrong` stays false, which is what it reads in
    // release too: a failed assertion publishes the pass-through, never a
    // wrong answer claimed as resolved.
    if (!run.Raised())
      run.symmetricDifference =
          b3pose::SymmetricDifferenceVolume(run.emitted, truth);
    run.wrong = run.resolved &&
                run.symmetricDifference >
                    b3pose::kSymDiffRelBand * std::max(run.truthVolume, 1.0);
  }
  return run;
}

// ---------------------------------------------------------------------------
// THE MESH SIGNATURE - equality of the emitted complex, up to the transform
// ---------------------------------------------------------------------------

/// The emitted mesh mapped back to the home frame and reduced to a
/// permutation-independent digest: the sorted vertex positions, and the sorted
/// triangles as position triples canonically rotated (which keeps the winding
/// and drops the vertex numbering). Two runs with the same signature emitted
/// the same complex; `exact` says whether the map back was exact, because a
/// signature built on a rounded map back can only say "these agree", never
/// "these differ for a reason".
struct MeshSignature {
  int numVert = 0;
  int numTri = 0;
  uint64_t digest = 0;
  bool exact = true;
};

inline uint64_t MixBits(uint64_t h, uint64_t v) {
  for (int b = 0; b < 8; ++b) {
    h ^= (v >> (8 * b)) & 0xffu;
    h *= 1099511628211ULL;
  }
  return h;
}

inline uint64_t BitsOf(double x) {
  uint64_t u = 0;
  // Normalize the two zeros so a mirror of a zero coordinate does not read as
  // a different mesh.
  if (x == 0.0) x = 0.0;
  std::memcpy(&u, &x, sizeof(u));
  return u;
}

inline MeshSignature SignatureOf(const Manifold& m, const TwinTransform& t) {
  MeshSignature sig;
  const MeshGL64 g = m.GetMeshGL64();
  const size_t stride = g.numProp;
  std::vector<vec3> pos;
  for (size_t v = 0; v + stride <= g.vertProperties.size(); v += stride)
    pos.push_back(
        InverseApply(t,
                     vec3(g.vertProperties[v], g.vertProperties[v + 1],
                          g.vertProperties[v + 2]),
                     &sig.exact));
  sig.numVert = static_cast<int>(pos.size());
  sig.numTri = static_cast<int>(g.triVerts.size() / 3);

  std::vector<uint64_t> vertKey;
  vertKey.reserve(pos.size());
  for (const vec3& p : pos) {
    uint64_t h = 1469598103934665603ULL;
    h = MixBits(h, BitsOf(p.x));
    h = MixBits(h, BitsOf(p.y));
    h = MixBits(h, BitsOf(p.z));
    vertKey.push_back(h);
  }

  // AN ODD ISOMETRY OWES A WINDING FLIP ON THE WAY BACK, and forgetting it
  // made every mirror in the sweep report `mesh-only` on the first run. The
  // emitted mesh is wound in the TRANSFORMED frame; mapping only the vertex
  // POSITIONS home leaves each triangle reversed against the base's.
  const bool odd = LinearDeterminant(t) < 0;
  std::vector<uint64_t> triKey;
  triKey.reserve(sig.numTri);
  for (size_t i = 0; i + 2 < g.triVerts.size(); i += 3) {
    uint64_t k[3] = {
        vertKey[static_cast<size_t>(g.triVerts[i])],
        vertKey[static_cast<size_t>(g.triVerts[i + (odd ? 2 : 1)])],
        vertKey[static_cast<size_t>(g.triVerts[i + (odd ? 1 : 2)])]};
    // Rotate the smallest key first - a cyclic rotation, so the winding
    // survives and only the starting corner is canonicalized.
    int start = 0;
    for (int j = 1; j < 3; ++j)
      if (k[j] < k[start]) start = j;
    uint64_t h = 1469598103934665603ULL;
    for (int j = 0; j < 3; ++j) h = MixBits(h, k[(start + j) % 3]);
    triKey.push_back(h);
  }

  std::sort(vertKey.begin(), vertKey.end());
  std::sort(triKey.begin(), triKey.end());
  uint64_t h = 1469598103934665603ULL;
  for (const uint64_t v : vertKey) h = MixBits(h, v);
  for (const uint64_t v : triKey) h = MixBits(h, v);
  sig.digest = h;
  return sig;
}

// ---------------------------------------------------------------------------
// THE THREE-WAY VERDICT
// ---------------------------------------------------------------------------

enum class Verdict {
  /// The transform did not move the input at all, so its agreement is not
  /// evidence of anything.
  kVacuous,
  /// Same answer, same solid, same complex.
  kSame,
  /// Same answer and the same solid, a different triangulation. FINE under the
  /// contract - equivariance is of the SOLID, not of the mesh.
  kMeshOnly,
  /// The emitted SOLID moved. The worst case there is.
  kSolidMoved,
  /// `resolved` moved. THIS IS THE TWIN.
  kResolvedMoved,
};

inline const char* VerdictName(Verdict v) {
  switch (v) {
    case Verdict::kVacuous:
      return "vacuous";
    case Verdict::kSame:
      return "same";
    case Verdict::kMeshOnly:
      return "mesh-only";
    case Verdict::kSolidMoved:
      return "SOLID-MOVED";
    case Verdict::kResolvedMoved:
      return "RESOLVED-MOVED";
  }
  return "?";
}

struct TwinFinding {
  std::string transform;
  TwinKind kind = TwinKind::kIsometry;
  Verdict verdict = Verdict::kSame;
  /// The transformed input is the EXACT transform of the pose. A rounding
  /// transform that changes the answer proves nothing: the input changed.
  bool exactInput = true;
  bool movedInput = false;
  bool resolved = false;
  bool wrong = false;
  int numTri = 0;
  double volume = 0.0;
  /// True when a `kSame`/`kMeshOnly`/`kSolidMoved` verdict rests on a
  /// symmetric difference between two proper solids. When both runs REFUSE,
  /// the published complex self-intersects and a boolean over it is not
  /// trustworthy (a refusing pose reads a NEGATIVE symmetric difference), so
  /// the solid test falls back to the winding-weighted volume integral, which
  /// is well defined on any closed complex. Say which was used.
  bool solidCheckedByBoolean = false;
  /// This transform's own raise, where there was one. `numTri` and `volume`
  /// are the pass-through's and are unmeasured when it is set.
  std::string raisedAt;
  bool Raised() const { return !raisedAt.empty(); }
};

struct TwinReport {
  std::string pose;
  bool baseResolved = false;
  int baseNumTri = 0;
  double baseVolume = 0.0;
  bool baseWrong = false;
  /// The base pose's raise, where there was one - see `TwinRun::raisedAt`.
  /// `baseNumTri` and `baseVolume` are the PASS-THROUGH's and are unmeasured
  /// when this is set, so a pin that reads them guards on `BaseRaised()`.
  std::string baseRaisedAt;
  bool BaseRaised() const { return !baseRaisedAt.empty(); }
  std::vector<TwinFinding> findings;
  /// Every transform that moved `resolved`, of any kind.
  int resolvedMoves = 0;
  /// THE TWIN COUNT, and the only one that means "two inputs that differ by
  /// something which cannot matter, with different answers": an EXACT
  /// isometry, exact translation or part reordering that moved `resolved`.
  int twinMoves = 0;
  /// A moved `resolved` under a transform whose input ROUNDED. The input
  /// genuinely changed, so this is a robustness reading and NOT a twin -
  /// `cru-translation-flip` reported exactly this class separately (52 answer
  /// changes across 14 `reflex.ell.*` poses under inexact shifts).
  int roundingMoves = 0;
  /// A moved `resolved` under the NUDGE, which is the control rather than a
  /// twin: it says the refusal depends on the coincidence being EXACT.
  int nudgeMoves = 0;
  /// A twin that RESOLVES to a solid that is not the truth. Worse than the
  /// refusal it replaces, and it would be invisible if `resolved` were the
  /// only reading - which is why the pose families lead with the symmetric
  /// difference and not with `resolved`.
  int wrongTwins = 0;
  int solidMoves = 0;
  int meshMoves = 0;
  int vacuous = 0;
  int rounding = 0;
  bool HasTwin() const { return twinMoves > 0; }
  /// The first transform that is a twin, for a report that wants one name.
  const TwinFinding* FirstTwin() const {
    for (const TwinFinding& f : findings)
      if (f.verdict == Verdict::kResolvedMoved && f.kind != TwinKind::kNudge &&
          f.exactInput)
        return &f;
    return nullptr;
  }
};

/// The sweep. Twelve isometries (three mirrors, three half turns, three
/// quarter turns, the point reflection, a 120-degree axis cycle and a mirror
/// through `x = y`), five integer translations from one unit to `2^20`, two
/// part reorderings, and two nudges. Every entry is a function of this file
/// alone.
inline std::vector<TwinTransform> DefaultSweep() {
  const double kNudgeStep = std::ldexp(1.0, -20);
  return {
      // Mirrors: orientation-reversing, one axis each.
      Isometry("mirror.x", 0, 1, 2, -1, 1, 1),
      Isometry("mirror.y", 0, 1, 2, 1, -1, 1),
      Isometry("mirror.z", 0, 1, 2, 1, 1, -1),
      // The point reflection: orientation-reversing, all three axes.
      Isometry("point", 0, 1, 2, -1, -1, -1),
      // Half turns: orientation-PRESERVING, two axes each. Carried because
      // they separate handedness from the axis - `cru-mirror-asymmetry` found
      // the reflex defect is a z-axis defect and NOT a handedness one, and it
      // took exactly this pairing to see it.
      Isometry("half.x", 0, 1, 2, 1, -1, -1),
      Isometry("half.y", 0, 1, 2, -1, 1, -1),
      Isometry("half.z", 0, 1, 2, -1, -1, 1),
      // Quarter turns: orientation-preserving, and they PERMUTE the axes,
      // which is what moves a coincident sheet from one coordinate plane to
      // another (`cru-axis-twin`'s witness).
      Isometry("quarter.x", 0, 2, 1, 1, -1, 1),
      Isometry("quarter.y", 2, 1, 0, 1, 1, -1),
      Isometry("quarter.z", 1, 0, 2, -1, 1, 1),
      // A 120-degree turn about (1,1,1): all three axes cycle at once.
      Isometry("cycle", 2, 0, 1, 1, 1, 1),
      // A mirror through the plane `x = y`: reversing AND permuting, the one
      // combination the entries above do not carry.
      Isometry("swap.xy", 1, 0, 2, 1, 1, 1),
      // Integer translations. Small, the `cru-translation-flip` witness, and
      // three large ones - a shift that stays EXACT creates and destroys no
      // coincidence at all.
      Translation("shift.unit", vec3(1.0, 1.0, 1.0)),
      Translation("shift.7311", vec3(-7.0, 3.0, 11.0)),
      Translation("shift.64", vec3(64.0, -64.0, 64.0)),
      Translation("shift.4k", vec3(1024.0, -2048.0, 4096.0)),
      Translation("shift.1m", vec3(1048576.0, 1048576.0, -1048576.0)),
      // Part order: nothing geometric changes at all, only the addressing.
      Reorder("reorder.rot1", 1, false),
      Reorder("reorder.rev", 0, true),
      // The controls: one part moved off the coincidence by a small dyadic
      // amount. These DO change the solid, on purpose.
      Nudge("nudge.z", vec3(0.0, 0.0, kNudgeStep)),
      Nudge("nudge.xyz", vec3(kNudgeStep, kNudgeStep, kNudgeStep)),
  };
}

/// Hunt for a twin of one pose.
///
/// `gradeAgainstTruth` computes the pose's truth solid wherever a run
/// RESOLVES, so a transform that turns a refusal into a WRONG answer is
/// visible as such. Pass false for the ulp ladder, whose truth is two boxes by
/// construction and whose `TruthSolid` would ask a boolean to union `k` sheets
/// one ulp apart - the very question that fixture is about.
inline TwinReport Hunt(const Pose& pose,
                       const std::vector<TwinTransform>& sweep,
                       bool gradeAgainstTruth = true) {
  TwinReport rep;
  rep.pose = pose.name;
  const TwinRun base = RunTwin(pose, gradeAgainstTruth);
  rep.baseResolved = base.resolved;
  rep.baseNumTri = base.numTri;
  rep.baseVolume = base.volume;
  rep.baseWrong = base.wrong;
  rep.baseRaisedAt = base.raisedAt;
  const TwinTransform identity;
  const MeshSignature baseSig = SignatureOf(base.emitted, identity);

  for (const TwinTransform& t : sweep) {
    const InputCheck check = CheckInput(pose, t);
    TwinFinding f;
    f.transform = t.name;
    f.kind = t.kind;
    f.exactInput = check.exact;
    f.movedInput = check.moved;
    if (!check.moved) {
      f.verdict = Verdict::kVacuous;
      ++rep.vacuous;
      rep.findings.push_back(f);
      continue;
    }
    const Pose twin = Transformed(pose, t);
    const TwinRun run = RunTwin(twin, gradeAgainstTruth);
    f.resolved = run.resolved;
    f.wrong = run.wrong;
    f.numTri = run.numTri;
    f.volume = run.volume;

    f.raisedAt = run.raisedAt;
    if (run.resolved != base.resolved) {
      f.verdict = Verdict::kResolvedMoved;
    } else if (base.Raised() || run.Raised()) {
      // THE RECEIPT AGREES AND THE COMPLEX CANNOT BE COMPARED. An assert build
      // RAISES at the first failing claim, so a run that failed one published
      // no complex at all - the verdict below rests on the emitted mesh and
      // there is none. Both runs failed an assertion, which is the same
      // agreement release reports, so the verdict stays `kSame` and the
      // COMPLEX half of it is a RELEASE-ONLY reading. Say it rather than
      // compare two empty meshes and call the answer equality: release runs
      // every branch, publishes the pass-through for both, and grades this
      // fully. Enforcement tier: TESTS, release configuration.
      f.verdict = Verdict::kSame;
    } else if (t.kind == TwinKind::kNudge) {
      // The nudge moves the geometry deliberately, so its solid and its mesh
      // are EXPECTED to differ. Only `resolved` is evidence here.
      f.verdict = Verdict::kSame;
    } else {
      const MeshSignature sig = SignatureOf(run.emitted, t);
      const double band =
          b3pose::kSymDiffRelBand * std::max(std::fabs(base.volume), 1.0);
      const bool volumeMoved = std::fabs(run.volume - base.volume) > band;
      const bool meshMoved = sig.numVert != baseSig.numVert ||
                             sig.numTri != baseSig.numTri ||
                             sig.digest != baseSig.digest;
      if (volumeMoved) {
        // The winding-weighted volume is a solid invariant of the emitted
        // complex, so a moved volume IS a moved solid whether or not the
        // complex is a proper solid.
        f.verdict = Verdict::kSolidMoved;
      } else if (!meshMoved) {
        f.verdict = Verdict::kSame;
      } else if (base.resolved && run.resolved) {
        // Two proper solids: ask the boolean whether they enclose the same
        // one. Equal volume is not equal solid.
        Manifold mapped = run.emitted.Transform(InverseMatrix(t));
        const double sym =
            b3pose::SymmetricDifferenceVolume(mapped, base.emitted);
        f.solidCheckedByBoolean = true;
        f.verdict =
            std::fabs(sym) > band ? Verdict::kSolidMoved : Verdict::kMeshOnly;
      } else {
        // Both refuse: the complex self-intersects, so the boolean above is
        // not trustworthy. Volume agrees and the complex differs; report the
        // benign bucket and say the check was the volume.
        f.verdict = Verdict::kMeshOnly;
      }
    }

    switch (f.verdict) {
      case Verdict::kResolvedMoved:
        ++rep.resolvedMoves;
        if (t.kind == TwinKind::kNudge) {
          ++rep.nudgeMoves;
        } else if (!f.exactInput) {
          ++rep.roundingMoves;
        } else {
          ++rep.twinMoves;
          if (f.wrong) ++rep.wrongTwins;
        }
        break;
      case Verdict::kSolidMoved:
        ++rep.solidMoves;
        break;
      case Verdict::kMeshOnly:
        ++rep.meshMoves;
        break;
      default:
        break;
    }
    if (!f.exactInput) ++rep.rounding;
    rep.findings.push_back(f);
  }
  return rep;
}

// ---------------------------------------------------------------------------
// THE OTHER DIRECTION - A POSE THAT RESOLVES, AND WHAT MAKES IT STOP
// ---------------------------------------------------------------------------
//
// WHY THIS HALF EXISTS. `Hunt` above is run by the full sweep over EVERY
// REFUSING POSE (`b3_twin_hunter_test.cpp`), and that sweep opens with
// `if (probe.resolved) continue;`. So every move it can observe is
// refused -> resolved, and it is structurally incapable of seeing a pose that
// RESOLVES today and STOPS resolving under a transform. The other ~1,151 poses
// had never been swept at all. This section is that direction.
//
// THE CONTRACT, OWNER 2026-08-09, AND IT SPLITS BY TRANSFORM. A translation
// does NOT have to produce the same object: at a large enough shift binary64
// rounding destroys the geometry and a different solid is the honest and
// correct outcome. What it may not do is REFUSE.
//
//   | transform                              | same solid? | must answer? |
//   | exact isometry / exact shift / reorder | YES         | YES          |
//   | ROUNDING translation                   | NO          | YES          |
//   | nudge (the control)                    | no          | YES          |
//
// So a rounding shift is graded ON THE ANSWER ALONE - not the solid, not the
// triangulation, not the code path. The input genuinely changed and a
// different internal path is CORRECT there, so anything else this harness
// compared would be noise burying the one signal.
//
// AND THE THIRD OUTCOME IS THE PART THAT MAKES THE OTHER TWO MEAN ANYTHING. A
// sweep that filed an unconstructible input as a REFUSAL would manufacture
// totality defects; one that filed a refusal as an unconstructible input would
// hide them. `InputHealth` is where they are told apart, at the code, before
// the operator is called at all.

/// The declared input domain, mirroring `kMaxInputCoordinate` in
/// `src/boolean_result.cpp` (`InDeclaredInputDomain`). A MIRROR of a shipped
/// constant is a second copy that can drift, so it is not trusted here:
/// `TheDomainMirrorAgreesWithTheShippedGate` puts a pose on each side of it and
/// checks the OPERATOR's own answer rather than this number.
inline constexpr double kMaxInputCoordinate = 0x1p100;

/// What became of the transformed pose BEFORE `RemoveOverlaps3D` saw it.
///
/// Every field is MEASURED. `reached` is the verdict and the three inputs to
/// it are kept beside it, because "the input was never valid" and "the input
/// collapsed but is still valid" are different facts and only the first
/// excuses an unanswered question.
struct InputHealth {
  /// Vertices in the pose's own parts, concatenated exactly as `PoseInput`
  /// concatenates them.
  int posePoints = 0;
  /// How many of those are DISTINCT as binary64 triples. THIS IS THE COLLAPSE
  /// MEASURE, and it is a number rather than a category: at a large shift the
  /// low bits of a coordinate cease to exist and two points that were an ulp
  /// apart become bit-identical. Compared against the pose's own base value it
  /// turns "single point soup" into a curve, and it is what says which band is
  /// PARTIAL collapse - the band where some points merge, the halfedge
  /// structure survives, and the operator therefore has a valid input it must
  /// answer.
  int distinctPoints = 0;
  /// Every coordinate satisfies `|x| <= 2^100`. Outside it the operator
  /// REJECTS AT ENTRY with `Error::InvalidConstruction` - a declared contract
  /// narrowing, not a refusal - so the input never reaches the algorithm.
  bool inDomain = true;
  /// What `Manifold::Impl`'s own MeshGL constructor made of it (`src/impl.h`).
  /// That constructor is not a formality: it runs `CleanupTopology`,
  /// `RemoveDegenerates` and `RemoveUnreferencedVerts` against a `tolerance_`
  /// that `SetEpsilon` derives from `bBox_.Scale()`, which is the ABSOLUTE
  /// largest coordinate - so a big translation raises the cleanup's own
  /// threshold above the pose's feature size and the mesh is eaten before the
  /// operator is called.
  Manifold::Error status = Manifold::Error::NoError;
  int implTri = 0;
  int implVert = 0;
  bool isManifold = false;
  bool is2Manifold = false;
  /// THE VERDICT: the operator was given a valid closed complex inside its
  /// declared domain, so it owes an answer. False is NOT OUR FAILURE and is
  /// counted separately and visibly.
  bool reached = false;
};

/// Measure the pose as an input, and build the `Impl` once for the caller.
inline InputHealth MeasureInput(const Pose& pose, Impl* input) {
  InputHealth h;
  std::vector<std::array<uint64_t, 3>> key;
  for (const PosePart& part : pose.parts) {
    const MeshGL64 g = part.shape.GetMeshGL64();
    const size_t stride = g.numProp;
    for (size_t v = 0; v + stride <= g.vertProperties.size(); v += stride) {
      ++h.posePoints;
      std::array<uint64_t, 3> k{};
      for (int j = 0; j < 3; ++j) {
        const double x = g.vertProperties[v + j];
        // The negation of `|x| <= K`, which is TRUE for a NaN - the same
        // spelling the shipped gate uses, and for the same reason.
        if (!(std::fabs(x) <= kMaxInputCoordinate)) h.inDomain = false;
        k[j] = BitsOf(x);
      }
      key.push_back(k);
    }
  }
  std::sort(key.begin(), key.end());
  h.distinctPoints =
      static_cast<int>(std::unique(key.begin(), key.end()) - key.begin());
  *input = b3pose::PoseInput(pose);
  h.status = input->status_;
  h.implTri = static_cast<int>(input->NumTri());
  h.implVert = static_cast<int>(input->NumVert());
  h.isManifold = input->IsManifold();
  h.is2Manifold = input->Is2Manifold();
  // `IsManifold` is the halfedge-pairing check and it is what the operator's
  // own header asks of a caller ("required to be a valid halfedge complex").
  // `implTri > 0` is the separate question of whether anything SURVIVED the
  // constructor - an erased mesh is `NoError` and vacuously manifold.
  h.reached = h.inDomain && h.status == Manifold::Error::NoError &&
              h.implTri > 0 && h.isManifold;
  return h;
}

/// WHY an input never reached the operator, in one word, because the four
/// causes are different facts about the transform and a sweep that reported
/// only the verdict could not say which one it had met.
inline const char* WhyNotReached(const InputHealth& h) {
  if (!h.inDomain) return "out-of-domain";
  if (h.status != Manifold::Error::NoError) return "rejected";
  if (h.implTri == 0) return "erased";
  if (!h.isManifold) return "not-manifold";
  return "-";
}

/// THE THREE OUTCOMES. Keeping them apart is the deliverable; collapsing any
/// two of them either manufactures defects or hides them.
enum class Totality {
  /// AN ANSWER CAME OUT. For a rounding shift that is the whole requirement.
  /// For an exact transform the solid is checked as well.
  kResolves,
  /// A TOTALITY DEFECT. The operator was handed a valid closed complex inside
  /// its declared domain and declined.
  kRefuses,
  /// THE INPUT NEVER REACHED US - out of the declared domain, rejected by the
  /// `Impl` constructor, or erased by that constructor's own cleanup. NOT our
  /// failure, and counted separately.
  kNeverReachedUs,
  /// The transform did not move the input, so its outcome is not evidence.
  kVacuous,
};

inline const char* TotalityName(Totality t) {
  switch (t) {
    case Totality::kResolves:
      return "resolves";
    case Totality::kRefuses:
      return "REFUSES";
    case Totality::kNeverReachedUs:
      return "never-reached-us";
    case Totality::kVacuous:
      return "vacuous";
  }
  return "?";
}

struct TotalityFinding {
  std::string transform;
  TwinKind kind = TwinKind::kIsometry;
  Totality outcome = Totality::kResolves;
  /// THE RAISE'S OWN TEXT where this transform stopped the pose by raising,
  /// empty otherwise - including everywhere in a build without both
  /// `MANIFOLD_DEBUG` and `MANIFOLD_ASSERT`, where `RunCatchingAssertion`
  /// returns `""` and nothing throws.
  ///
  /// WHY IT IS CARRIED (`cru-claude-repin16`, 2026-08-28). `TwinRun` has had
  /// this field all along and `HuntTotality` dropped it, so a stop list that
  /// disagrees with its pin could name the TRANSFORM and not the CAUSE - and a
  /// lane that reached exactly that red had to record "I did not decode it"
  /// because the report structurally could not say. A stop that exists only
  /// under `MANIFOLD_ASSERT` is a different fact from one the receipt reports
  /// in every build, and without this the two are indistinguishable here.
  std::string raisedAt;
  bool exactInput = true;
  bool movedInput = false;
  InputHealth health;
  int numTri = 0;
  double volume = 0.0;
  /// Set only where the SOLID was compared at all, which is only for an EXACT
  /// non-nudge transform whose two sides both resolve. A rounding shift is
  /// graded on the answer alone and never reaches this.
  bool solidChecked = false;
  bool solidMoved = false;
  /// The emitted solid's volume AFTER being mapped back to the home frame -
  /// the only volume that can be compared across a translation. See the
  /// cancellation note at the comparison.
  double homeVolume = 0.0;
  /// The map home was exact per coordinate, so the comparison is between
  /// VALUES rather than between roundings.
  bool mappedHomeExactly = true;
  /// THE COMPLEX THE OPERATOR ACTUALLY RECEIVED is the same size as the one it
  /// received at base - same triangles, same vertices, same distinct points.
  ///
  /// THIS IS NOT IMPLIED BY `exactInput` AND ASSUMING IT WOULD OVERSTATE EVERY
  /// COUNT. `exactInput` is about the pose's SOURCE COORDINATES: it says the
  /// transformed coordinate is the exact transform of the one it came from.
  /// The `Manifold::Impl` MeshGL constructor then runs `CleanupTopology`,
  /// `RemoveDegenerates` and `RemoveUnreferencedVerts` against a `tolerance_`
  /// derived from `bBox_.Scale()` - the ABSOLUTE largest coordinate - so an
  /// exactly-translated pose can still be handed over DECIMATED. Measured: at
  /// `shift.e41` the reflex family's inputs arrive with 10 triangles where the
  /// base had many more, under a shift that is exact on every coordinate.
  /// A stop under an exact transform with `sameComplexAsBase` is the strongest
  /// witness there is; one without it is a weaker reading and is counted
  /// apart.
  bool sameComplexAsBase = false;
  /// The comparison went through a boolean symmetric difference rather than
  /// stopping at the winding-weighted volume.
  bool solidUsedBoolean = false;
  /// The volume change this transform CANNOT do better than, in the frame it
  /// moves the pose into. Zero for anything that does not translate. See
  /// `FrameFloor`.
  double frameFloor = 0.0;
};

struct TotalityReport {
  std::string pose;
  bool baseResolved = false;
  int baseNumTri = 0;
  double baseVolume = 0.0;
  InputHealth baseHealth;
  std::vector<TotalityFinding> findings;
  /// THE HEADLINE: an EXACT isometry, exact translation or part reordering
  /// handed the operator a valid input and it REFUSED. Nothing about the
  /// geometry can explain this one.
  int exactStops = 0;
  /// The subset of `exactStops` where the operator also received the SAME
  /// COMPLEX it received at base - same triangle count, same vertex count,
  /// same distinct-point count. These are the pure ones: the coordinates are
  /// an exact transform AND nothing decimated them on the way in.
  int exactStopsSameComplex = 0;
  /// A ROUNDING translation did. The input genuinely changed and the solid is
  /// allowed to change with it - the answer is not.
  int roundingStops = 0;
  /// The nudge control did.
  int nudgeStops = 0;
  /// The transformed mesh never reached the operator. Not a defect.
  int neverReached = 0;
  /// An exact transform where both sides resolve and the SOLID moved.
  int solidMoves = 0;
  int vacuous = 0;
  int StopsResolving() const { return exactStops + roundingStops + nudgeStops; }
  /// The first transform that stopped it, for a report that wants one name.
  const TotalityFinding* FirstStop() const {
    for (const TotalityFinding& f : findings)
      if (f.outcome == Totality::kRefuses) return &f;
    return nullptr;
  }
};

/// THE VOLUME CHANGE A TRANSLATION CANNOT DO BETTER THAN, in the frame it
/// moves the pose into. Zero for anything that does not translate.
///
/// WHY THIS EXISTS. `solidMoved` used to be graded against
/// `kSymDiffRelBand` alone, which is 1e-9 RELATIVE. At `shift.e41` the frame's
/// own grid step is `2^(41-52)` = 4.88e-4, about 1e-4 relative on a pose of
/// this size - FIVE ORDERS ABOVE the band. A band below the floor cannot
/// report anything but noise, and on 2026-08-09 this one reported eleven
/// `random.tet` poses as operator-owned solid movers with a named hypothesis
/// attached ("a coordinate-sensitive operator ordering or predicate path").
/// All eleven were the inherited tolerance plus a residual strictly inside one
/// grid step; `AnExactOctaveShiftHoldsOnceTheCallersToleranceIsKept` is the
/// dissection. The floor is now stated rather than assumed away.
///
/// THE BOUND, AND IT IS FIRST ORDER RATHER THAN CERTIFIED. A constructed point
/// cannot be placed finer than the binary64 spacing at the largest coordinate
/// the shifted pose reaches, so no vertex is better placed than `step`. Moving
/// a closed surface of area `A` by at most `d` changes the volume it encloses
/// by at most `A * d` plus terms in `d^2`. Those terms are dropped: `d` here is
/// the grid step and the shapes are many steps across, so this is a working
/// bound and not a certified enclosure
/// ([[certified-bounds-not-exact-oracles]]). It is used to FORGIVE a reading,
/// never to accept one, which is the direction that stays safe when it is
/// slightly small.
inline double FrameFloor(const TwinTransform& t, const Manifold& base) {
  const manifold::Box box = base.BoundingBox();
  double reach = 0.0;
  for (int i = 0; i < 3; ++i)
    reach = std::max(
        reach, std::fabs(t.shift[i]) +
                   std::max(std::fabs(box.min[i]), std::fabs(box.max[i])));
  if (reach == 0.0) return 0.0;
  const double step =
      std::nextafter(reach, std::numeric_limits<double>::infinity()) - reach;
  return base.SurfaceArea() * step;
}

/// Hunt for a transform that stops one pose resolving.
///
/// The verdict is per transform and it is the three-way one above. A pose that
/// REFUSES at base is not excluded - the counters simply read zero for it,
/// because `exactStops` and friends only count a REFUSAL THAT WAS NOT THERE
/// BEFORE.
inline TotalityReport HuntTotality(const Pose& pose,
                                   const std::vector<TwinTransform>& sweep) {
  TotalityReport rep;
  rep.pose = pose.name;
  Impl baseInput;
  rep.baseHealth = MeasureInput(pose, &baseInput);
  const TwinRun base = RunTwinOnInput(baseInput);
  rep.baseResolved = base.resolved;
  rep.baseNumTri = base.numTri;
  rep.baseVolume = base.volume;
  const TwinTransform identity;
  const MeshSignature baseSig = SignatureOf(base.emitted, identity);

  for (const TwinTransform& t : sweep) {
    TotalityFinding f;
    f.transform = t.name;
    f.kind = t.kind;
    const InputCheck check = CheckInput(pose, t);
    f.exactInput = check.exact;
    f.movedInput = check.moved;
    if (!check.moved) {
      f.outcome = Totality::kVacuous;
      ++rep.vacuous;
      rep.findings.push_back(f);
      continue;
    }
    const Pose twin = Transformed(pose, t);
    Impl input;
    f.health = MeasureInput(twin, &input);
    if (!f.health.reached) {
      f.outcome = Totality::kNeverReachedUs;
      ++rep.neverReached;
      rep.findings.push_back(f);
      continue;
    }
    f.sameComplexAsBase =
        f.health.implTri == rep.baseHealth.implTri &&
        f.health.implVert == rep.baseHealth.implVert &&
        f.health.distinctPoints == rep.baseHealth.distinctPoints;
    const TwinRun run = RunTwinOnInput(input);
    f.numTri = run.numTri;
    f.volume = run.volume;
    f.raisedAt = run.raisedAt;
    f.outcome = run.resolved ? Totality::kResolves : Totality::kRefuses;
    if (f.outcome == Totality::kRefuses && base.resolved) {
      if (t.kind == TwinKind::kNudge) {
        ++rep.nudgeStops;
      } else if (!f.exactInput) {
        ++rep.roundingStops;
      } else {
        ++rep.exactStops;
        if (f.sameComplexAsBase) ++rep.exactStopsSameComplex;
      }
    }
    // THE SOLID, AND ONLY FOR AN EXACT TRANSFORM. Under a rounding shift a
    // different solid is the correct outcome, so comparing one there would
    // report the contract being honoured as a finding.
    if (run.resolved && base.resolved && f.exactInput &&
        t.kind != TwinKind::kNudge) {
      f.solidChecked = true;
      // MAP THE SOLID HOME BEFORE READING ITS VOLUME, and this is not a
      // refinement - the first version of this check reported TWO SOLID MOVES
      // per dyadic pose at `shift.e30` and `shift.e40` and both were the
      // MEASUREMENT. `Manifold::Volume` is a divergence-theorem sum over the
      // emitted triangles, so at a shift of `2^30` it adds terms of size
      // `2^90` to reach an answer of size 10 and loses thirty octaves to
      // cancellation. Comparing two raw volumes across a translation reports
      // that cancellation as a moved solid. The inverse of an EXACT shift is
      // exact - which is the whole reason this arm is restricted to exact
      // transforms - so the mapped-home volume is the one that can be
      // compared, and it is translation-invariant by construction.
      const Manifold mapped = run.emitted.Transform(InverseMatrix(t));
      f.homeVolume = mapped.Volume();
      const MeshSignature sig = SignatureOf(run.emitted, t);
      f.mappedHomeExactly = sig.exact;
      f.frameFloor = FrameFloor(t, base.emitted);
      const double band = std::max(
          b3pose::kSymDiffRelBand * std::max(std::fabs(base.volume), 1.0),
          f.frameFloor);
      if (std::fabs(f.homeVolume - base.volume) > band) {
        // The winding-weighted volume is a solid invariant of the emitted
        // complex, so a moved volume IS a moved solid.
        f.solidMoved = true;
      } else if (sig.numVert != baseSig.numVert ||
                 sig.numTri != baseSig.numTri || sig.digest != baseSig.digest) {
        // Equal volume is not equal solid: ask the boolean.
        const double sym =
            b3pose::SymmetricDifferenceVolume(mapped, base.emitted);
        f.solidUsedBoolean = true;
        f.solidMoved = std::fabs(sym) > band;
      }
      if (f.solidMoved) ++rep.solidMoves;
    }
    rep.findings.push_back(f);
  }
  return rep;
}

// ---------------------------------------------------------------------------
// THE OCTAVE LADDER - out to the edge of the declared domain
// ---------------------------------------------------------------------------
//
// `DefaultSweep`'s five translations stop at `2^20`, and the declared input
// domain is `|coord| <= 2^100`. EIGHTY OCTAVES were untested, which is the
// whole region where rounding actually destroys a mesh - and this project has
// a recorded case of an enclosure returning a WRONG SIGN at `2^700`/`2^-400`
// because nobody tested the extremes ([[enclosures-must-be-tested-at-scale-
// extremes]], which the E=100 ruling rebases onto the declared edge).
//
// WALK THE BAND, DO NOT JUMP TO THE END. Two different mechanisms live in the
// middle octaves and they are not the same boundary:
//   * the `Impl` constructor's own cleanup threshold, `kPrecision *
//     bBox_.Scale()` with `Scale()` the ABSOLUTE largest coordinate, which
//     passes a pose's feature size somewhere in the thirties;
//   * binary64 spacing, `2^(e-52)`, which passes a pose's own grid step in the
//     forties and its whole extent in the fifties.
// Which one arrives first depends on the pose's coordinates, so it is
// MEASURED per octave rather than derived.

/// A whole-pose translation by `2^e` on every axis. Every part moves together,
/// so no coincidence in the pose is broken by the shift itself - only by the
/// rounding it forces.
inline TwinTransform OctaveShift(int e) {
  return Translation("shift.e" + std::to_string(e), vec3(std::ldexp(1.0, e)));
}

inline std::vector<TwinTransform> OctaveShifts(const std::vector<int>& exps) {
  std::vector<TwinTransform> out;
  out.reserve(exps.size());
  for (const int e : exps) out.push_back(OctaveShift(e));
  return out;
}

/// The octaves the POPULATION sweep carries: enough to name the boundary
/// without paying for the dense ladder over 1,100 poses.
///
/// CHOSEN FROM THE DENSE LADDER, NOT GUESSED, and the first guess was WRONG in
/// a way worth recording: `{30, 40, 52, 60, 80, 99}` reads 0 refusals over the
/// whole random family, because every octave at which that family refuses -
/// 37, 38, 39 - falls between its samples. A ladder that steps over the band
/// reports a clean population.
///   30  below every boundary measured, so it is the control
///   37  the first octave at which anything refuses (random)
///   38  the band's interior
///   39  the band's peak (47 of 749 random poses)
///   41  the refusal spike in reflex, and where dyadic/contact/adversary
///       inputs stop being constructible
///   44  where the cavity family's inputs stop being constructible
///   52  the octave everyone expects to matter - binary64 spacing passes 1 -
///       and where, measured, NOTHING changes that has not already changed
///   99  the edge of the declared domain
inline std::vector<int> SparseOctaves() {
  return {30, 37, 38, 39, 41, 44, 52, 99};
}

/// The octaves the SHAPE sweep walks, over a sample. Every octave through the
/// transition band, then the far end. `99` rather than `100` because a pose's
/// own coordinates ride on top of the shift and `2^100` is the INCLUSIVE
/// bound.
inline std::vector<int> DenseOctaves() {
  std::vector<int> out;
  for (int e = 8; e <= 60; ++e) out.push_back(e);
  for (const int e : {64, 70, 80, 90, 99}) out.push_back(e);
  return out;
}

/// `DefaultSweep` plus the sparse octaves. `DefaultSweep` is left EXACTLY as
/// it was: `test/b3_twin_table.md` is its committed answer and a transform
/// added to it would silently invalidate that file.
inline std::vector<TwinTransform> TotalitySweep() {
  std::vector<TwinTransform> out = DefaultSweep();
  for (TwinTransform& t : OctaveShifts(SparseOctaves()))
    out.push_back(std::move(t));
  return out;
}

}  // namespace b3twin
