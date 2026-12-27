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

// THE POSE FAMILIES - the operator's population-scale ruler, COMMITTED.
//
// WHY THIS FILE EXISTS. Four lanes in a row measured `RemoveOverlaps3D` over a
// generated pose family, and every one of them BUILT ITS OWN on a private LCG
// that went with its worktree: 750/667, 390/91/299, 349/110/239. No two lanes'
// absolute numbers are comparable, the differences were reported as findings,
// and the numbers reached the owner as if one ruler had produced them. A family
// that is regenerated per lane is a lane's opinion, not a gate.
//
// AND A MEASURED CONSEQUENCE, which is the sharper reason. The campaign's
// stored mutation `MC-cavity-orientation-removed` (.claude/lane-reports/
// mutations/README.md) removes the orientation term from the label seed, which
// DROPPED every cavity shell and published `Cray_left.obj` at 33.7x its true
// volume as resolved. Under it the output battery stays 8/8 and the two
// uncommitted families moved 0 of 1,000 per-pose records - because every pose
// in them was a union of OUTWARD convex parts, so no component was ever
// inward-oriented and the defect class was not in the sample. The entire net
// for that class was four named fixtures in one binary. That is
// [[a-degenerate-fixture-cannot-see-its-defect-class]] with a number on it, and
// the README named committing the families as the first thing that fixes it.
// `CavityPoses()` below is that fix: it is the arm that makes MC red here too.
//
// WHAT MAKES IT A RATCHET RATHER THAN A REPORT. The generator has a FIXED SEED
// and no free parameters, so the population is a function of this file alone.
// The committed answer is `test/b3_pose_ledger.txt`, one line per pose, graded
// by `b3_remove_overlaps3_test` and by `b3_precleanup_audit_test` and failing
// in either direction with the pose NAMED. A family that reports numbers
// nobody compares is not a gate.
//
// THE HEADLINE READING IS SYMMETRIC-DIFFERENCE VOLUME, NEVER `resolved`. A
// producer that invents a point can raise `resolved` while publishing a wrong
// solid - the triple-point lane's own mechanism did exactly that mid-build and
// only volume caught it. `PoseRecord::symmetricDifference` is the reading;
// `resolved` is the diagnostic beside it.
//
// THE TRUTH ORACLE IS SHIPPED CODE, no geometry of ours: `Manifold::
// BatchBoolean` over the pose's own parts. Every pose is built from parts that
// are individually valid closed solids, which is what makes that legitimate -
// see `TruthSolid` for the one subtlety (an inward part is a CAVITY, so it
// subtracts).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include "../src/b3_cap.h"
#include "../src/boolean3.h"
#include "../src/disjoint_sets.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "manifold/manifold.h"

namespace b3pose {

using manifold::Manifold;
using manifold::MeshGL64;
using manifold::OpType;
using manifold::vec3;
using Impl = Manifold::Impl;

/// RUN THE OPERATOR AND RECEIVE A FAILED ASSERTION THE WAY RELEASE DOES.
///
/// The operator's receipt is the AND of nine named claims, each of them a
/// `DEBUG_ASSERT` at its own site as well as a branch. Under
/// `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` that assertion RAISES
/// (`include/manifold/optional_assert.h`) at the FIRST claim that fails, so
/// the call never returns; in every other configuration the assertion is inert
/// and the operator runs the remaining branches and hands back the input's own
/// solid with `resolved == false`. **THOSE ARE THE SAME OUTCOME - at least one
/// assertion failed** - and this is the one place a per-pose sweep says so.
///
/// WHY A SWEEP NEEDS THIS AND A SINGLE-POSE TEST DOES NOT. `EXPECT_THROW`
/// around a loop over 750 poses stops at the first pose that raises and throws
/// away the other 749, so in that configuration the sweep would not exist. A
/// test about ONE named input has nothing to lose and uses `EXPECT_THROW`
/// directly, which is a stronger claim: it names the exception TYPE. Do not
/// reach for this at such a site - it would hide the raise the test is for.
///
/// THE THREE TYPES ARE NAMED, never `std::exception`, so an unrelated
/// exception - a `std::bad_alloc`, anything a future site raises - still
/// leaves the test loudly. They are the complete list the nine assertions
/// raise (`geometryErr` for an exact positional predicate over the input,
/// `logicErr` where two derivations of one number disagree, `topologyErr`
/// where the claim is structural about the complex).
///
/// AND THE DYNAMIC TYPE MUST MATCH EXACTLY, WHICH NAMING THEM DOES NOT GIVE.
/// `logicErr` IS `std::logic_error` (`optional_assert.h`), so a handler for it
/// also catches every standard subclass - including the `std::out_of_range`
/// that `VecView::operator[]` raises under `MANIFOLD_ASSERT`
/// (`include/manifold/vec_view.h:59`). A bounds violation is a MEMORY-SAFETY
/// defect and not one of the operator's nine claims; absorbing it as "this
/// pose failed an assertion" is exactly the new failure hiding among the known
/// ones that this whole change exists to prevent. `AssertFail<Ex>` throws `Ex`
/// itself, so anything DERIVED from one of the three is rethrown.
/// Falsifier, run rather than argued: raising a `std::out_of_range` inside the
/// body leaves this function and reds the test.
///
/// @return The raise's own text - file, line, condition and the assertion's
/// name - or an EMPTY string when nothing was raised. The caller keeps it
/// beside the pose for a lane dissecting that one input. It is never
/// aggregated, never counted and never written to the ledger, which records
/// one bit per pose and does so deliberately.
template <typename Body>
inline std::string RunCatchingAssertion(Body&& body) {
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  try {
    body();
  } catch (const geometryErr& e) {
    if (typeid(e) != typeid(geometryErr)) throw;
    return e.what();
  } catch (const topologyErr& e) {
    if (typeid(e) != typeid(topologyErr)) throw;
    return e.what();
  } catch (const logicErr& e) {
    if (typeid(e) != typeid(logicErr)) throw;
    return e.what();
  }
  return std::string();
#else
  body();
  return std::string();
#endif
}

/// THE TENTH ASSERTION, ASKED WHERE IT IS INERT - does this emitted surface
/// carry a doubled coplanar sheet?
///
/// `kOutputDoubledSheet` (`boolean_result.cpp`, at `RemoveOverlaps3D`'s publish
/// point) is a `DEBUG_ASSERT`, so under `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT`
/// the operator RAISES on this class and `RunCatchingAssertion` above maps that
/// to a failed pose. In every other configuration the assertion is not compiled
/// at all and the operator publishes the surface with `resolved == true` - the
/// receipt is the AND of the NINE and it CANNOT see this, deliberately, because
/// running a whole face-face traversal of the output on every shipped call is a
/// quarter to a third of the operator's run at 100k faces.
///
/// WHY THE HARNESS ASKS IT ANYWAY. `test/b3_pose_ledger.h` rests on a property
/// stated in its own header - "the pass/fail bit and the ledger row are the
/// SAME in both configurations" - and `CompareFamily` reds on an `ok` mismatch
/// in EITHER direction, while both binaries that read the ledger run in both
/// configurations. Without this the ledger would have to be right for one build
/// and wrong for the other. So: one rule, one spelling, called from the two
/// functions that write ledger rows (`RunPose` here and `RunFamilyPreCleanup`
/// in `b3_precleanup_audit_test`). It calls the SAME shipped predicate the
/// assertion calls - there is no second implementation and no second policy.
///
/// The operator's own receipt is untouched by this; a release CALLER still gets
/// exactly the flag it always got. What this changes is what the LEDGER counts
/// as a pass, which is what "treat as failure" (owner, 2026-08-09) asks for.
/// NO `#if` HERE, DELIBERATELY. Under an assert build every caller has already
/// taken the raise branch, so this returns false by construction rather than by
/// a preprocessor arm - which means both configurations run the same line, and
/// a case where they disagree reds instead of quietly taking a different path.
inline bool OutputCarriesDoubledSheet(const Impl& out) {
  return manifold::HasCoplanarOverlap(out, manifold::SheetFacing::kEither);
}

/// THE MATERIAL QUESTION, ASKED WHERE THE LEDGER CAN ACT ON IT - did this
/// answer keep the input's own material?
///
/// Same shape as `OutputCarriesDoubledSheet` above and, since 2026-08-10, a
/// STRONGER reason. The operator does NOT ask this question: the publish-point
/// call was a `DEBUG_ASSERT` for one day and a `verbose` diagnostic for an
/// hour, and the owner removed it outright because the operator's own tail
/// moves vertices and so cannot promise the answer. So this call is not a
/// mirror of a raise that happens elsewhere - **it is the only thing that makes
/// a losing answer a failing ledger row**, in both build configurations,
/// through the SAME shipped predicate. The other half of the obligation is
/// `NoResolvedAnswerLosesTheInputsMaterial`, which sweeps every resolved answer
/// of the seven families.
///
/// AND IT INHERITS THE FALSE POSITIVES - PLURAL, AND ONE OF THEM HAS BEEN
/// REACHED. A correct answer whose output carries a projected coplanar edge
/// under one of the samples can be marked as failing here; no committed pose is
/// KNOWN to reach that one. A second one WAS reached: `sponge1.sphere` and
/// `sponge2.sphere` published their truth to the last bit and were demoted here
/// alone, because step 4 measured depth along its +Z ray while the tolerance is
/// a Euclidean length. That is fixed (`PerpFraction`, `src/boolean3.cpp`) and
/// those two rows are `ok`. The line that used to stand here - "no committed
/// pose reaches it, all seven families byte-identical through the demotion" -
/// was wrong on both halves: the ledger has EIGHT blocks and two of the
/// `sample` family's poses reached a false positive.
///
/// So the standing advice is unchanged and better founded: a NEW pose that
/// starts failing for no visible reason should be checked against this before
/// it is treated as a regression, and "no witness yet" is not "cannot happen".
///
/// THE BAND A CALLER GRADING `RemoveOverlaps3D`'s OUTPUT IS ENTITLED TO
/// FORGIVE, read off the emitted mesh rather than chosen.
///
/// The operator's tail is `outR.RemoveDegenerates(nSourceVert)`, whose
/// decimation collapses an edge shorter than `epsilon_` and, on the colinear
/// route, gates the collapse with a colinearity test at `epsilon_`
/// (`RemoveDegenerates` and `Colinear` in `src/edge_op.cpp`). Upstream #1836
/// deleted `tolerance_` and `SetEpsilon`; `epsilon_` is now the relative
/// precision times the mesh's bounding-box scale, written by `CalculateBBox`.
///
/// AND SINCE 2026-08-15 THE SAMPLER ACTUALLY APPLIES IT IN THE DIRECTION IT IS
/// STATED IN. Step 4 of `MaterialSamples` used to compare this Euclidean length
/// against a distance measured along its +Z sampling ray, which forgave nothing
/// on a face near parallel to that ray - `sponge1.sphere` and `sponge2.sphere`
/// were demoted by a sample 4.6e-18 from the input's own wall while this number
/// was 7.5e-13. See `manifold::LosesInputMaterial` (`src/boolean3.h`).
///
/// IT IS THE DECIMATION'S OWN NUMBER AND IT IS NOT A BOUND ON WHAT THE TAIL CAN
/// REMOVE - `cru-material-regate` broke that claim and it is not being restated
/// in a softer form ([[certified-bounds-not-exact-oracles]]). A colinear edge
/// need not be short, so the vertex a colinear collapse deletes can be rewired
/// across an edge of any length; nothing composes a bound over repeated
/// collapses; and the sampler's own comparison runs on rounded crossings. The
/// full account is at `manifold::LosesInputMaterial` (`src/boolean3.h`). What
/// this function is FOR is that the number is the mechanism's rather than a
/// caller's invention - which is what the owner asked for and all it claims.
///
/// IT IS A FUNCTION OF THE MESH, WHICH IS THE POINT. The same rule gives
/// `1e-12 * bBox_.Scale()` at home and 0.275 for a pose translated to `2^38`,
/// where `Box::Scale()` is the absolute largest coordinate and the decimation
/// really does eat features. A caller does not get to pick a number; it quotes
/// this one. The floor at zero is not decoration - an `Impl` that never went
/// through `CalculateBBox` carries `-1`.
inline double MaterialBand(const Impl& out) {
  return std::max(out.epsilon_, 0.0);
}

/// THE COMPLEMENT OF `m` INSIDE `b`, as a mesh: the box `b` wound outward, plus
/// every shell of `m` REVERSED.
///
/// WHY THIS EXISTS - it turns the GAIN question into the LOSS question. Winding
/// is additive over shells, so at any point strictly inside `b`,
///
///     w_Complement(m) = 1 - w_m,   hence   {w_Complement >= 1} = {w_m <= 0},
///
/// the complement of `m`'s own `{w >= 1}` solid. Material GAINED from `in` to
/// `out` is exactly material LOST from `Complement(in)` to `Complement(out)`,
/// so `LosesInputMaterial` answers the gain question with no new predicate.
///
/// AND ITS QUERY MESH IS CLEAN, which the obvious swap is not.
/// `LosesInputMaterial(out, in)` also asks about gain and CANNOT BE USED: it
/// queries the operator's self-overlapping INPUT and fires on eighteen
/// committed random cylinders whose answers are right. Here the query is
/// `Complement(out)` - a box plus the reversed CLEAN output - and the
/// self-overlapping mesh appears only on the SAMPLING side, which is exactly
/// where the loss direction already puts it. Same tier, same limits, no new
/// exposure. `TheGainDirectionWorksInComplementSpace` measures both.
///
/// `b` MUST BE THE SAME BOX FOR BOTH ARGUMENTS and must STRICTLY contain both
/// surfaces - a box that merely touched one would put the identity above on a
/// tie. That is a DOCUMENTED PRECONDITION and `ComplementBox` below is its
/// checked producer: it is the only supported way to obtain `b`, and it reports
/// failure rather than handing back a box that does not satisfy it. Read
/// straight off `vertPos_`/`halfedge_` rather than through `Manifold`, because
/// the input side self-intersects and nothing here needs it not to.
inline Impl Complement(const Impl& m, const manifold::Box& b) {
  MeshGL64 out;
  out.numProp = 3;
  const MeshGL64 box = Manifold::Cube(b.Size()).Translate(b.min).GetMeshGL64();
  out.vertProperties = box.vertProperties;
  out.triVerts = box.triVerts;
  // SNAP THE EIGHT CORNERS BACK ONTO `b`'s OWN ENDPOINTS, so the mesh really is
  // the box `ComplementBox` verified. `Cube(size).Translate(min)` realizes the
  // far corner as `fl(min + fl(max - min))`, which can land an ulp INSIDE
  // `max` when the two differ hugely in magnitude - and a verification of `b`
  // would then be a verification of a box nobody built. Every coordinate here
  // is either exactly `b.min[i]` or that far value, so the mapping is
  // unambiguous.
  for (size_t v = 0; 3 * v + 2 < out.vertProperties.size(); ++v)
    for (int i = 0; i < 3; ++i) {
      double& c = out.vertProperties[3 * v + i];
      c = c == b.min[i] ? b.min[i] : b.max[i];
    }
  const uint64_t base = out.vertProperties.size() / 3;
  for (size_t v = 0; v < m.vertPos_.size(); ++v) {
    out.vertProperties.push_back(m.vertPos_[v].x);
    out.vertProperties.push_back(m.vertPos_[v].y);
    out.vertProperties.push_back(m.vertPos_[v].z);
  }
  for (size_t t = 0; t < m.NumTri(); ++t) {
    // Reversed: the shell's outside becomes its inside.
    out.triVerts.push_back(base + m.halfedge_.Start(3 * t));
    out.triVerts.push_back(base + m.halfedge_.Start(3 * t + 2));
    out.triVerts.push_back(base + m.halfedge_.Start(3 * t + 1));
  }
  return Impl(out);
}

/// THE BOX `Complement` NEEDS, AND IT SAYS WHEN IT CANNOT BUILD ONE. Centred on
/// the two surfaces and twice as wide as the wider of them, so there is room
/// for the complement's material to be sampled, then stepped ONE REPRESENTABLE
/// VALUE OUTWARD on every face, and then VERIFIED strictly containing. Returns
/// `false` and writes nothing when no such box exists in binary64.
///
/// WHY THE OUTWARD STEP AND THE CHECK EXIST (added 2026-08-10 -
/// `cru-material-regate` broke the version without them). `center +/- h` is
/// three roundings, and at the top of the declared input domain they all land
/// on the input's own endpoints: for a cube with `x` in
/// `[nextafter(2^100, -inf), 2^100]` the union centre rounds to `2^100`,
/// `centre - h` rounds back to the low endpoint and `centre + h` ties to even
/// back to the high one, so the "containing" box was EXACTLY the input box and
/// the winding identity sat on the tie the precondition exists to avoid.
///
/// THE STEP FIXES THAT CASE RATHER THAN DECLARING IT UNREACHABLE. One step
/// outward is representable there - `nextafter` off a finite value below the
/// binary64 maximum always is - so inside the declared domain `D(E=100)` this
/// succeeds, and `TheComplementBoxIsStrictlyContainingAtTheDomainEdge` measures
/// it at the edge. WHAT IS NOT REPRESENTABLE is a box around a surface near the
/// binary64 maximum, where `max + h` is already infinite. There the honest
/// answer is that the gain question CANNOT BE ASKED, and this returns `false`
/// so the caller records it as ungraded. Answering `false` for "no gain" out of
/// a construction that failed would be a wrong answer wearing a right one.
///
/// A BOX IS NOT THE WHOLE PRECONDITION, AND AT THE DOMAIN EDGE THE ROUTE STILL
/// DOES NOT APPLY. `Complement` returns an `Impl`, so it goes through the
/// library's MeshGL ingest and its epsilon-scale cleanup; at `2^100` that
/// epsilon is 1.27e18 against a box 2^49 = 5.6e14 wide and the complement comes
/// back EMPTY (measured in the same test). This function cannot see that - it
/// reads two bounding boxes - so the thing that catches it is the ANTI-VACUITY
/// arm both sweeps carry, which turns an empty sampler into a named ungraded
/// pose instead of a green one. Do not read a box from here as a licence to
/// trust the answer; read the sweep's `silent` and `undecided` lists.
///
/// Enforcement tier: TESTS - the three arms of
/// `TheComplementBoxIsStrictlyContainingAtTheDomainEdge`.
inline bool ComplementBox(const Impl& in, const Impl& out, manifold::Box* box) {
  const manifold::Box both = in.bBox_.Union(out.bBox_);
  const manifold::vec3 size = both.Size();
  const double h = std::max({size.x, size.y, size.z, 1.0});
  manifold::vec3 lo, hi;
  for (int i = 0; i < 3; ++i) {
    // A surface with no finite box has nothing to be strictly outside of.
    if (!std::isfinite(both.min[i]) || !std::isfinite(both.max[i]))
      return false;
    // One step outward, the shipped spelling of it (`src/b3_cap.h`).
    lo[i] = manifold::b3cap::RoundDownOutward(both.min[i] - h);
    hi[i] = manifold::b3cap::RoundUpOutward(both.max[i] + h);
    // STRICT, and checked rather than argued. `<`/`>` are false for a NaN
    // endpoint too, so with the finiteness line this is the whole gate.
    if (!(lo[i] < both.min[i] && hi[i] > both.max[i])) return false;
    if (!std::isfinite(lo[i]) || !std::isfinite(hi[i])) return false;
  }
  *box = manifold::Box(lo, hi);
  return true;
}

/// A mesh guaranteed to contain NONE of `in`'s material samples: the unit cube
/// placed a whole bounding box beyond `in`'s own maximum corner.
///
/// WHAT IT IS FOR - falsifying a silent sampler. `LosesInputMaterial(in, X,
/// tol)` answers `false` when the sampler produced NO probe point, which is
/// indistinguishable at the call site from "every point was enclosed". Asking
/// the same question of this mesh answers `true` exactly when at least one
/// point exists, so a sweep can prove its own non-vacuity per pose instead of
/// reporting green for a check that never ran. It is also the guard on the
/// tolerance: a band so wide that no sample survives reds here.
inline Impl DisjointBoxBeyond(const Impl& in) {
  const manifold::vec3 size = in.bBox_.Size();
  const double step = std::max({size.x, size.y, size.z, 1.0});
  Impl out(Manifold::Cube(manifold::vec3(step))
               .Translate(in.bBox_.max + manifold::vec3(step))
               .GetMeshGL64());
  return out;
}

/// It takes the INPUT as well, which the tenth does not, because the question
/// is about the pair: the emitted solid has to enclose the `{w >= 1}` solid of
/// the mesh it was made from.
///
/// AND IT TAKES THE TOLERANCE FROM ITS CALLER, because the owner's ruling is
/// that this is a test-side check "with a tolerance that may be per test".
/// There is no default: a writer that grades `RemoveOverlaps3D`'s output states
/// `MaterialBand(out)` and a test that grades two hand-built meshes states
/// `0.0`. Passing a number of your own invention is the thing this signature
/// exists to make visible.
inline bool OutputLosesInputMaterial(const Impl& in, const Impl& out,
                                     double tolerance) {
  return manifold::LosesInputMaterial(in, out, tolerance);
}

/// WHAT A SECOND PASS OF THE OPERATOR FINDS IN THE FIRST PASS'S OUTPUT.
///
/// THE QUESTION, AND WHY IT IS NOT `f(f(x)) == f(x)`. The contract is promises
/// 1+2 - the same shape WITHIN EPS RESOLUTION, valid topology and bounded
/// distortion ([[exact-vs-inexact-contract]]) - and reading it as SET EQUALITY
/// of the enclosed solid is what produced three failed oracles
/// ([[oracle-equivalence-gate]], the correction at the top of that page). A
/// second pass may legitimately retriangulate, and a sub-representable handle
/// is ALLOWED to dissolve ([[handles-need-not-survive-only-shape-must]]), so
/// any equality assertion here would manufacture false reds. Measured, so it is
/// not a precaution: `random.cylinder.65` moves its volume by 1.9e-16 relative
/// between the two passes with nothing wrong, because `Volume()` sums a
/// re-sorted triangle list.
///
/// WHAT IS ASSERTED INSTEAD IS STRUCTURAL: **if the first pass removed the
/// self-overlap, the second must find nothing to do.** That is an exact fact
/// about the second pass's INPUT, which is exactly where exact equality on
/// coordinates is legitimate and a certified bound is not needed
/// ([[certified-bounds-not-exact-oracles]]). It needs no truth, no band and no
/// epsilon - which is why it can grade a mesh whose truth we can never
/// construct, and a published glTF asset is precisely that.
///
/// *** THREE HALVES, AND EACH ONE HAS A WITNESS THE OTHER TWO ARE BLIND TO.
/// Measured by `TheSecondPassReadingFiresOnEachOfItsThreeHalves`, which is the
/// falsification this reading owes; an instrument that cannot fail is worth
/// nothing. ***
///
///   `interiorPierces` - crossings of the surface with itself: the records of
///     `SelfIntersect12` that `StrictInteriorPierce` below reads as reaching
///     the face's interior, on the surface's own coordinates. The records it
///     reads as touches are counted in `touchesNotPierces`. Fires alone
///     on TWO OVERLAPPING CUBES (16), where
///     the second pass still resolves and does not empty.
///   `resolved` - the operator's own receipt on the second pass. Fires alone
///     on TWO COINCIDENT CUBES, which carry NO crossing at all - the crossing
///     count is structurally blind to a doubled sheet, and this is the half
///     that is not.
///   `emptied` - the second pass annihilated a non-empty surface. Fires alone
///     on `poke.z.through`'s own first-pass output: ten triangles at volume
///     -0.0276816... in, ZERO triangles out, `interiorPierces` 0 and `resolved`
///     true. The first pass published a surface and the second says that
///     surface encloses NOTHING; two runs of one operator cannot both be right
///     about that, and no band decides it.
///
/// IT IS A STRICT PIERCE AND NOT "ANY CROSSING". A raw count reds on CORRECT
/// answers whose surface only TOUCHES itself - grazes, vertex contacts and
/// in-plane edges - because the one-mesh move turns such a contact into a
/// record. MEASURED at `cru-claude-landmove`: counting every record flagged 35
/// correct answers (`dyadic.400`, `.401`, `.403`, `.404`, 23 `antidiag`, 4
/// `negz`, 4 `widemantissa.shift`). The old filter was the operator's
/// input-coordinate stratum (`CrossingStratumOf`, deleted with the strata).
/// `StrictInteriorPierce` asks a test-side question in its place. It is close
/// to that stratum's `kInsideFace` but NOT proven equal to it: both count a
/// strict pierce and an edge END strictly inside the face, but this one
/// decides with its own binary64 signs.
///
/// WHAT IT DOES NOT SEE, named rather than discovered later. The reading says
/// nothing about the VOLUME - see the note in `SecondPass` below.
///
/// *** A ZERO-AREA FACE CANNOT BE PIERCED, AND THE COUNT EXCLUDES IT
/// (`cru-claude-piercecheck`, 2026-08-26). *** A triangle whose three corners
/// are exactly collinear has an EMPTY relative interior, so nothing can be
/// strictly inside it. MEASURED: `antidiag.316`'s published surface carried
/// SIX such rows against FOUR zero-area faces, and in exact rationals every
/// one of the four has `cross(B-A, C-A)` the EXACT ZERO VECTOR and every
/// source segment is SKEW to the face's collapsed hull. There is no crossing
/// there to report.
///
/// THE DIRECTION OF THE RISK IS NAMED. This is one exact binary64 comparison
/// per axis on the face's OWN corners - the same spelling
/// `AZeroAreaFaceIsRetainedByItsSurroundings` already uses, and the same form
/// as `LabelSides`' zero-area abstention. A FALSE NONZERO leaves the screen
/// over-reporting, which is the safe direction. A FALSE ZERO would silence a
/// genuine pierce, so the exclusion is COUNTED rather than dropped -
/// `degeneratePierces` is printed by `Say()`, and a screen that has gone quiet
/// says so in its own readout.
///
/// `SelfIntersect12` is the operator's OWN call, not a second implementation.
struct SecondPassReading {
  /// Records of the graded surface against itself that reach a face's
  /// interior (`StrictInteriorPierce`).
  int interiorPierces = 0;
  /// The largest `PierceDepth` among them. Reported, never asserted on.
  double deepestPierce = 0;
  /// Records EXCLUDED from the count above because the pierced face
  /// has no area. Reported, never asserted on: it exists so an exclusion can
  /// never be invisible.
  int degeneratePierces = 0;
  /// Records `StrictInteriorPierce` reads as a TOUCH, not a pierce - a graze,
  /// a vertex on a face's edge or corner, an in-plane edge. Reported, never
  /// asserted on, for the same reason.
  int touchesNotPierces = 0;
  /// The second pass's receipt. False means at least one assertion failed.
  bool resolved = false;
  /// The raise's own text where the second pass RAISED instead of returning,
  /// which only an assert build can do. `resolved` is false either way.
  std::string raisedAt;
  bool Raised() const { return !raisedAt.empty(); }
  int firstTri = 0;
  int secondTri = 0;
  /// The first pass published triangles and the second published none.
  bool Emptied() const { return firstTri > 0 && secondTri == 0; }
  /// The two volumes, REPORTED AND NEVER ASSERTED ON. They are here so a lane
  /// reading a failure gets the numbers without rebuilding the probe.
  double firstVolume = 0.0;
  double secondVolume = 0.0;
  /// The whole bar. All three halves, and nothing metric.
  bool FoundNothingToDo() const {
    return interiorPierces == 0 && resolved && !Emptied();
  }
  std::string Say() const {
    std::ostringstream out;
    out.precision(17);
    out << "interiorPierces=" << interiorPierces
        << " degeneratePierces=" << degeneratePierces
        << " touchesNotPierces=" << touchesNotPierces
        << " resolved=" << resolved << " raisedAt='" << raisedAt << "' tri "
        << firstTri << " -> " << secondTri << " volume " << firstVolume
        << " -> " << secondVolume;
    return out.str();
  }
};

/// Run the operator AGAIN on a surface it already published.
///
/// THERE IS NO VOLUME ARM AND THAT IS A DELIVERED VERDICT, not an omission. A
/// metric claim is decided by a CERTIFIED OUTWARD BOUND
/// ([[certified-bounds-not-exact-oracles]]) and this tree has no bound to
/// quote: `MaterialBand` above says in its own contract that it "IS NOT A BOUND
/// ON WHAT THE TAIL CAN REMOVE", and inventing an epsilon is banned. So the
/// volumes are carried as diagnostics and graded by nothing. Measured over all
/// 1,438 resolved poses of the eight committed families, the worst relative
/// movement is 1.9e-16 on one pose and exactly zero on the other 1,437 - so a
/// bound, if one were ever derived, would have almost nothing to forgive.
///
/// @param firstOutput A surface `RemoveOverlaps3D` returned with
/// `resolved == true`. Passing anything else is legal and is what the
/// falsifiers do - the reading is a function of the surface alone.
/// HAS `face` NO AREA - are its three corners exactly collinear? Three exact
/// binary64 comparisons against zero on a cross product of the face's OWN
/// corners. `faceNormal_` is deliberately not read: on such a face it is a
/// normal borrowed from a coplanar neighbour, which is the whole reason this
/// question has to be asked separately.
///
/// The spelling is the one already committed at
/// `AZeroAreaFaceIsRetainedByItsSurroundings` rather than a second one. No
/// band, no epsilon, no tolerance.
inline bool FaceHasNoArea(const Impl& m, int face) {
  const vec3& a = m.vertPos_[m.halfedge_.Start(3 * face + 0)];
  const vec3& b = m.vertPos_[m.halfedge_.Start(3 * face + 1)];
  const vec3& c = m.vertPos_[m.halfedge_.Start(3 * face + 2)];
  return manifold::la::cross(b - a, c - a) == vec3(0.0);
}

/// Does source halfedge `edge` lie in the plane of face `face`, on the input's
/// own corners? Both heights against exact zero, by the shipped
/// `SegmentInTrianglePlane`. A test-side reading of the input geometry: the
/// operator reads no such class since the one-mesh move took the ties.
inline bool EdgeLiesInFacePlane(const Impl& m, int edge, int face) {
  return manifold::SegmentInTrianglePlane(
      m.vertPos_[m.halfedge_.Start(edge)], m.vertPos_[m.halfedge_.End(edge)],
      m.vertPos_[m.halfedge_.Start(3 * face + 0)],
      m.vertPos_[m.halfedge_.Start(3 * face + 1)],
      m.vertPos_[m.halfedge_.Start(3 * face + 2)]);
}

/// THE MOVE'S OWN DECISION, COMPUTED TEST-SIDE (`cru-claude-landmove`). The
/// one-mesh move `Moved::Self` (`src/boolean3.cpp`) is reproduced here: each
/// vertex moves along upstream's `Displacements` (copied below, the same
/// arithmetic) by its part's scale `step (1 + 0.125 f)` plus the part's shift
/// `step f (1/61, 1/89, 1/113)`, `f = rank / (count - 1)` from the shipped
/// `SelfMoveParts`, `step = epsilon_ / 4`.
inline std::vector<vec3> TestSideSelfMove(const Impl& m) {
  const size_t numVert = m.NumVert();
  std::vector<vec3> disp(numVert);
  for (size_t v = 0; v < numVert; ++v) disp[v] = m.vertNormal_[v];
  std::vector<std::array<vec3, 3>> planes(numVert);
  std::vector<int> numPlanes(numVert, 0);
  constexpr double kPlaneTolerance = 1e-9;
  for (size_t tri = 0; tri < m.NumTri(); ++tri) {
    const vec3 n = m.faceNormal_[tri];
    for (const int i : {0, 1, 2}) {
      const int v = m.halfedge_.Start(3 * static_cast<int>(tri) + i);
      if (v < 0 || numPlanes[v] < 0) continue;
      bool seen = false;
      for (int k = 0; k < numPlanes[v]; ++k)
        if (manifold::la::dot(planes[v][k], n) > 1 - kPlaneTolerance)
          seen = true;
      if (seen) continue;
      if (numPlanes[v] == 3) {
        numPlanes[v] = -1;
        continue;
      }
      planes[v][numPlanes[v]++] = n;
    }
  }
  for (size_t v = 0; v < numVert; ++v) {
    const std::array<vec3, 3>& n = planes[v];
    if (numPlanes[v] == 1) {
      disp[v] = n[0];
    } else if (numPlanes[v] == 2) {
      disp[v] = (n[0] + n[1]) / (1 + manifold::la::dot(n[0], n[1]));
    } else if (numPlanes[v] == 3) {
      const double det =
          manifold::la::dot(n[0], manifold::la::cross(n[1], n[2]));
      if (std::abs(det) > kPlaneTolerance)
        disp[v] =
            (manifold::la::cross(n[1], n[2]) + manifold::la::cross(n[2], n[0]) +
             manifold::la::cross(n[0], n[1])) /
            det;
    }
  }
  for (vec3& d : disp)
    if (manifold::la::length(d) > 2) d = 2.0 * manifold::la::normalize(d);
  const manifold::SelfParts parts = manifold::SelfMoveParts(m);
  const double step = m.epsilon_ / 4;
  const vec3 s0(1.0 / 61, 1.0 / 89, 1.0 / 113);
  std::vector<vec3> out(numVert);
  for (size_t v = 0; v < numVert; ++v) {
    const int r = parts.rank[v];
    const double f =
        parts.count > 1 ? static_cast<double>(r) / (parts.count - 1) : 0.0;
    out[v] =
        m.vertPos_[v] + (step * (1 + 0.125 * f)) * disp[v] + (step * f) * s0;
  }
  return out;
}

/// The label the move decides at each vertex of a mesh whose parts are each
/// CONVEX: 1 (its own part's side) plus the number of OTHER parts whose moved
/// solid strictly contains the vertex's moved position, read as "strictly
/// inside every moved face plane". `*decided` is false if any plane reads an
/// exact zero (the move left a tie), so the caller can refuse to grade.
inline std::vector<int> MovedConvexPartLabel(const Impl& m, bool* decided) {
  const std::vector<vec3> mv = TestSideSelfMove(m);
  const manifold::SelfParts parts = manifold::SelfMoveParts(m);
  *decided = true;
  std::vector<int> label(m.NumVert(), 1);
  for (size_t v = 0; v < m.NumVert(); ++v)
    for (int q = 0; q < parts.count; ++q) {
      if (q == parts.rank[v]) continue;
      bool inside = true;
      for (size_t t = 0; t < m.NumTri() && inside; ++t) {
        const int c0 = m.halfedge_.Start(3 * static_cast<int>(t));
        if (parts.rank[c0] != q) continue;
        const vec3 a = mv[c0];
        const vec3 b = mv[m.halfedge_.Start(3 * static_cast<int>(t) + 1)];
        const vec3 c = mv[m.halfedge_.Start(3 * static_cast<int>(t) + 2)];
        const double h =
            manifold::la::dot(manifold::la::cross(b - a, c - a), mv[v] - a);
        if (h == 0.0) *decided = false;
        if (h >= 0.0) inside = false;
      }
      if (inside) ++label[v];
    }
  return label;
}

/// Does the record of halfedge `e` against face `f` reach the face's INTERIOR?
/// Two classes count, read with binary64 signs on the mesh's own coordinates:
///   - a STRICT PIERCE: the edge's two endpoints strictly on opposite sides of
///     the face's plane, and its line strictly inside the triangle (the same
///     nonzero sign of `orient3d` against each of the triangle's three edges);
///   - an END INSIDE: exactly one endpoint lies in the plane, strictly inside
///     the triangle - a vertex of the surface in another face's interior,
///     which the deleted operator stratum also counted as inside the face.
/// A graze of the face's edge, a vertex at its corner or on its edge, and an
/// edge lying in its plane all read false.
inline bool StrictInteriorPierce(const Impl& m, int e, int f) {
  const vec3 a = m.vertPos_[m.halfedge_.Start(e)];
  const vec3 b = m.vertPos_[m.halfedge_.End(e)];
  const vec3 p[3] = {m.vertPos_[m.halfedge_.Start(3 * f)],
                     m.vertPos_[m.halfedge_.Start(3 * f + 1)],
                     m.vertPos_[m.halfedge_.Start(3 * f + 2)]};
  const vec3 n = manifold::la::cross(p[1] - p[0], p[2] - p[0]);
  const double ha = manifold::la::dot(n, a - p[0]);
  const double hb = manifold::la::dot(n, b - p[0]);
  const auto strictlyInside = [&](const vec3& q) {
    int sign = 0;
    for (int i = 0; i < 3; ++i) {
      const double o = manifold::la::dot(
          manifold::la::cross(p[(i + 1) % 3] - p[i], q - p[i]), n);
      const int s = o > 0 ? 1 : o < 0 ? -1 : 0;
      if (s == 0 || (sign != 0 && s != sign)) return false;
      sign = s;
    }
    return true;
  };
  if (ha == 0.0 && hb != 0.0) return strictlyInside(a);
  if (hb == 0.0 && ha != 0.0) return strictlyInside(b);
  if (!((ha > 0 && hb < 0) || (ha < 0 && hb > 0))) return false;
  int sign = 0;
  for (int i = 0; i < 3; ++i) {
    const double o = manifold::la::dot(manifold::la::cross(b - a, p[i] - a),
                                       p[(i + 1) % 3] - a);
    const int s = o > 0 ? 1 : o < 0 ? -1 : 0;
    if (s == 0 || (sign != 0 && s != sign)) return false;
    sign = s;
  }
  return true;
}

/// How far a pierce of face `f` by halfedge `e` is from not being one: the
/// smallest of the two ends' heights over the face's plane and the crossing
/// point's distances to the face's three sides.
inline double PierceDepth(const Impl& m, int e, int f) {
  const vec3 a = m.vertPos_[m.halfedge_.Start(e)];
  const vec3 b = m.vertPos_[m.halfedge_.End(e)];
  // Start at an end of the shortest side. Its two corners are close, so their
  // difference is exact. From the far corner of a needle, rounding turns the
  // normal by more than the needle is wide.
  int first = 0;
  double least = std::numeric_limits<double>::infinity();
  for (const int i : {0, 1, 2}) {
    const double side = manifold::la::length2(
        m.vertPos_[m.halfedge_.End(3 * f + i)] -
        m.vertPos_[m.halfedge_.Start(3 * f + i)]);
    if (side < least) least = side, first = i;
  }
  const vec3 p[3] = {m.vertPos_[m.halfedge_.Start(3 * f + first)],
                     m.vertPos_[m.halfedge_.Start(3 * f + (first + 1) % 3)],
                     m.vertPos_[m.halfedge_.Start(3 * f + (first + 2) % 3)]};
  const vec3 n = manifold::la::normalize(
      manifold::la::cross(p[1] - p[0], p[2] - p[0]));
  const double ha = manifold::la::dot(n, a - p[0]);
  const double hb = manifold::la::dot(n, b - p[0]);
  const vec3 x = a + (ha / (ha - hb)) * (b - a);
  double depth = std::min(std::abs(ha), std::abs(hb));
  if (depth == 0) depth = std::max(std::abs(ha), std::abs(hb));
  for (int i = 0; i < 3; ++i) {
    const vec3 side = manifold::la::normalize(p[(i + 1) % 3] - p[i]);
    depth = std::min(depth, std::abs(manifold::la::dot(
                                manifold::la::cross(side, x - p[i]), n)));
  }
  return depth;
}

/// The three crossing counts of `SecondPassReading` alone, with no run of the
/// operator: it reads any surface, whoever made it.
inline SecondPassReading SelfCrossings(const Impl& firstOutput) {
  SecondPassReading r;
  const manifold::Intersections x = manifold::SelfIntersect12(firstOutput);
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    if (!StrictInteriorPierce(firstOutput, x.p1q2[k][0], x.p1q2[k][1])) {
      // Counted, so an exclusion is never invisible. A face with no area has
      // no plane to pierce and is counted there instead.
      if (FaceHasNoArea(firstOutput, x.p1q2[k][1]))
        ++r.degeneratePierces;
      else
        ++r.touchesNotPierces;
      continue;
    }
    // A face with no area has no strict inside, so this row is not a pierce.
    // Counted rather than dropped - see the contract above.
    if (FaceHasNoArea(firstOutput, x.p1q2[k][1])) {
      ++r.degeneratePierces;
    } else {
      ++r.interiorPierces;
      r.deepestPierce =
          std::max(r.deepestPierce,
                   PierceDepth(firstOutput, x.p1q2[k][0], x.p1q2[k][1]));
    }
  }
  return r;
}

inline SecondPassReading SecondPass(const Impl& firstOutput) {
  SecondPassReading r = SelfCrossings(firstOutput);
  r.firstTri = static_cast<int>(firstOutput.NumTri());
  r.firstVolume = firstOutput.GetProperty(Impl::Property::Volume);
  Impl out;
  r.raisedAt = RunCatchingAssertion([&] {
    out = manifold::RemoveOverlaps3D(firstOutput, nullptr, &r.resolved);
  });
  if (r.Raised()) {
    // Same outcome release publishes: at least one assertion failed, and there
    // is no surface to read. `Emptied()` must NOT fire off an unmeasured zero,
    // so the triangle count stays at the first pass's.
    r.resolved = false;
    r.secondTri = r.firstTri;
    r.secondVolume = r.firstVolume;
    return r;
  }
  r.secondTri = static_cast<int>(out.NumTri());
  r.secondVolume = out.GetProperty(Impl::Property::Volume);
  return r;
}

// A 64-bit LCG with Knuth's multiplier. Deterministic, seeded once per family
// from a constant in this file, and never from a clock or an argument - the
// population must be a function of this source file and nothing else.
struct Lcg {
  uint64_t state;
  explicit Lcg(uint64_t seed) : state(seed) {}
  uint64_t Next() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return state >> 16;
  }
  /// Uniform in [lo, hi), quantized to 1/4096 so every coordinate is DYADIC
  /// and exactly representable - a family whose coordinates are decimal
  /// fractions cannot construct an exact incidence, and one lane discarded a
  /// whole run for exactly that reason.
  double Uniform(double lo, double hi) {
    const double t = static_cast<double>(Next() % 4096u) / 4096.0;
    return lo + (hi - lo) * t;
  }
  int Int(int lo, int hi) {
    return lo + static_cast<int>(Next() % static_cast<uint64_t>(hi - lo));
  }
};

/// One part of a pose. `inward` marks a shell whose normals point into what
/// was its inside - concatenated with a shell that contains it, that is a
/// CAVITY, and it is the configuration `MC-cavity-orientation-removed` breaks.
struct PosePart {
  Manifold shape;
  bool inward = false;
  /// HOW MANY TIMES `PoseInput` MIDPOINT-SUBDIVIDES THIS PART'S MESH BEFORE
  /// CONCATENATING IT. Zero for every pose in the six original families, so
  /// every committed row is byte-unchanged by construction.
  ///
  /// IT IS A PROPERTY OF THE TILING AND NOT OF THE SOLID, which is the whole
  /// reason it lives on the PART and not on the pose. `TruthSolid` reads
  /// `shape` and never this, because a midpoint subdivision moves no point of
  /// the surface: the midpoint of a triangle's edge lies ON that edge, so the
  /// four sub-triangles tile exactly the triangle they replace. The pose's
  /// truth is therefore the same object at every value of this field, and a
  /// difference between two values of it is an operator defect rather than two
  /// different questions.
  ///
  /// WHY THE CORPUS NEEDED IT (`cru-perp-contact`, `cru-fragment-cost`,
  /// `cru-face-bit`, `cru-refine-arrive`, `cru-scale-wrong`, `cru-ulp-pierce`,
  /// `cru-vertex-arrangement`, `cru-second-pass` - eight lanes flagged the same
  /// hole). Without it EVERY input part in EVERY committed pose is a primitive
  /// at its coarsest tiling, so no part has a mesh edge in the interior of any
  /// face, and the configuration where the two sheets' intersection curve runs
  /// ALONG mesh edges that already exist in both meshes cannot be built at all.
  /// A repair for that class measures zero against a corpus that cannot express
  /// it, which is [[the-generator-was-the-blind-instrument]].
  int subdivisions = 0;
};

/// TRUE WHEN `0.5 * (a + b)` IS EXACT IN BINARY64.
///
/// Halving is always exact (it decrements the exponent), so the midpoint is
/// exact exactly when the SUM is - and TwoSum's error term is zero exactly
/// then. Six ordinary binary64 operations, no wider type, no band and no chosen
/// epsilon: `err` is compared against exact zero.
///
/// WHY THE CHECK EXISTS RATHER THAN AN ARGUMENT. `Manifold::Refine` looks exact
/// on paper too - every coordinate it targets on a gridded cube needs
/// `log2(r) + 1` significant bits against binary64's 53 - and it is not,
/// because it evaluates a four-term barycentric combination rather than a
/// midpoint
/// (`ExactGridCube` carries the dissection). An exactness claim about an
/// arithmetic expression is worth exactly what checks it, so
/// `EveryRetessellatedPartSubdividesExactly` asks this of every edge of every
/// part the retessellated arm generates, and its falsifier arm asks it of a
/// sphere and gets FALSE.
inline bool MidpointIsExact(double a, double b) {
  const double s = a + b;
  const double bv = s - a;
  return (a - (s - bv)) + (b - bv) == 0.0;
}

/// EVERY TRIANGLE SPLIT FOUR WAYS AT ITS EDGE MIDPOINTS, `levels` times - the
/// retessellation an input part gets, and the reason it is not
/// `Manifold::Refine`.
///
/// WHAT IT PRODUCES. Each triangle `(a, b, c)` becomes `(a, ab, ca)`,
/// `(ab, b, bc)`, `(ca, bc, c)` and `(ab, bc, ca)`, where `ab` is the midpoint
/// of the edge. The split is CONFORMING - two triangles sharing an edge get the
/// same midpoint from the same pair of endpoints, keyed by vertex index - so no
/// T-junction is created and the complex stays closed.
///
/// WHAT IT DOES NOT DO, AND THIS IS THE POINT. It moves NO point of the
/// surface. A midpoint of an edge lies on that edge, so the four sub-triangles
/// tile exactly the triangle they replace and the enclosed solid is the same
/// point set. `ASubdivisionMovesNoSolid` measures that rather than assuming it.
///
/// WHY NOT `Manifold::Refine` - MEASURED, NOT PREFERRED (`cru-refine-arrive`,
/// 2026-08-15). `Impl::Refine` computes each new vertex as
/// `newVertPos[vert] = quadPos * bary.uvw`, a four-term barycentric combination
/// whose weights are themselves chained `la::lerp` results, so from `r = 8` up
/// a NOMINAL grid coordinate lands one or two ulps off and two sub-quads of one
/// face disagree about the same nominal value: at `r = 16` a cube's 17 nominal
/// values become **35 distinct doubles**. Every pose built on it would then
/// carry ulp-scale off-grid vertices, fail for the tessellator's rounding
/// rather than for its geometry, and grade the repair the arm exists for
/// against noise. A midpoint is ONE addition and ONE halving, and
/// `MidpointIsExact` above says whether that addition rounded.
///
/// WHY NOT `ExactGridCube`, WHICH IS COMMITTED AND CLEAN. It has no input mesh
/// - it GENERATES the boundary of a box from `(r, scale)`. Serving the reflex
/// arm through it means "grid the boundary of an arbitrary solid built from
/// axis-aligned boxes", which is a different function rather than a parameter
/// of that one. It stays what it is and this takes any part.
///
/// AT `levels` <= 0 THE MESH COMES BACK UNTOUCHED, which is what makes
/// `subdivisions = 0` byte-identical to the code before this existed.
inline MeshGL64 SubdivideMesh(MeshGL64 in, int levels) {
  if (levels <= 0) return in;
  // POSITIONS AND TRIANGLES ONLY, and this is not tidiness. `GetMeshGL64()`
  // also carries merge vectors, property runs and face ids that describe the
  // mesh BEFORE the split, and handing those back to the ingest lets it
  // re-merge against stale data: MEASURED, every subdivided part came back
  // EMPTY - `Manifold(fine).Volume()` 0 against 8, genus 1 against 0, at every
  // level of every shape. It is the same trap `MoveOneVertex` names, and the
  // reason it was caught here rather than in the ledger is that `PoseInput`
  // builds a fresh `MeshGL64` of its own and never saw it.
  MeshGL64 m;
  m.numProp = in.numProp;
  m.vertProperties = std::move(in.vertProperties);
  m.triVerts = std::move(in.triVerts);
  for (int pass = 0; pass < levels; ++pass) {
    std::map<std::pair<uint64_t, uint64_t>, uint64_t> mid;
    const auto midpoint = [&m, &mid](uint64_t p, uint64_t q) {
      const std::pair<uint64_t, uint64_t> key{std::min(p, q), std::max(p, q)};
      auto it = mid.find(key);
      if (it != mid.end()) return it->second;
      const uint64_t id = m.vertProperties.size() / m.numProp;
      for (uint32_t k = 0; k < m.numProp; ++k)
        m.vertProperties.push_back(0.5 * (m.vertProperties[m.numProp * p + k] +
                                          m.vertProperties[m.numProp * q + k]));
      mid[key] = id;
      return id;
    };
    std::vector<uint64_t> tris;
    tris.reserve(4 * m.triVerts.size());
    for (size_t t = 0; t + 2 < m.triVerts.size(); t += 3) {
      const uint64_t a = m.triVerts[t], b = m.triVerts[t + 1],
                     c = m.triVerts[t + 2];
      const uint64_t ab = midpoint(a, b), bc = midpoint(b, c),
                     ca = midpoint(c, a);
      tris.insert(tris.end(), {a, ab, ca});
      tris.insert(tris.end(), {ab, b, bc});
      tris.insert(tris.end(), {ca, bc, c});
      tris.insert(tris.end(), {ab, bc, ca});
    }
    m.triVerts = std::move(tris);
  }
  return m;
}

/// A pose is its PARTS, not its concatenated mesh: the parts are what the
/// truth oracle needs, and the input is derived from them.
struct Pose {
  std::string name;
  std::vector<PosePart> parts;

  /// AN INPUT THAT IS NOT THE CONCATENATION OF THE PARTS. Empty for every pose
  /// in every committed family, which is what `NoCommittedFamilyPoseCarriesAn
  /// ExplicitInput` pins - see that test before setting this.
  ///
  /// WHY IT EXISTS, and it is a correction to what the blocker was thought to
  /// be. A single closed shell that passes through ITSELF - the shape of a real
  /// mesh's self-intersection, `PokedShell` below - cannot be written as a
  /// concatenation of closed parts, so `PoseInput`'s derivation cannot produce
  /// it. `TruthSolid` was blamed for this and it is NOT the blocker: the
  /// `{w >= 1}` solid of a poked shell IS an outward-minus-inward parts
  /// formula (`cube - hull(link, apex)`, exact, checked by
  /// `ASelfIntersectingShellIsGradableByThePartsOracle`). What could not be
  /// derived is the INPUT, not the truth. So the parts stay the oracle's
  /// evidence and this field carries the one mesh the derivation cannot build.
  ///
  /// THE OBLIGATION IT CREATES, stated because deriving a pose from another
  /// pose's parts is a thing this suite does in six places (translated,
  /// mirrored and rescaled variants in `b3_remove_overlaps3_test.cpp` all
  /// rebuild a `Pose` from `pose.parts`): such a site DROPS this field, which
  /// would silently turn a self-intersecting shell into the two-component mesh
  /// that answers differently. No committed family sets it today, so no site is
  /// wrong today, and the guard test above is what reds the day one does.
  Manifold input;
};

/// A tetrahedron from three base points and an apex, oriented by the sign of
/// its volume rather than by asserting which way it came out.
///
/// IT LIVES HERE BECAUSE TWO BINARIES BUILD THE SAME CAVITY WITNESS
/// (`b3_remove_overlaps3_test` and `b3_side_winding_test`), and a fixture used
/// by two binaries goes in ONE header rather than being pasted. It was
/// file-local to `b3_remove_overlaps3_test.cpp` until 2026-08-10; that file
/// still spells it `Tet` through a `using`, so its fifteen call sites did not
/// move.
inline Manifold Tet(const vec3& a, const vec3& b, const vec3& c,
                    const vec3& apex) {
  MeshGL64 m;
  m.numProp = 3;
  for (const vec3& p : {a, b, c, apex})
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  const auto tri = [&m](uint64_t x, uint64_t y, uint64_t z) {
    m.triVerts.push_back(x);
    m.triVerts.push_back(y);
    m.triVerts.push_back(z);
  };
  tri(0, 1, 2);
  tri(0, 3, 1);
  tri(1, 3, 2);
  tri(2, 3, 0);
  if (Manifold(m).Volume() < 0.0)
    for (size_t t = 0; t + 2 < m.triVerts.size(); t += 3)
      std::swap(m.triVerts[t + 1], m.triVerts[t + 2]);
  return Manifold(m);
}

/// THE AXIS-ALIGNED CUBE `[0, 2 * scale]^3` TESSELLATED `r` x `r` PER FACE WITH
/// EXACTLY GRIDDED COORDINATES - the fixture that lets a retessellated pose be
/// graded on its GEOMETRY instead of on the tessellator's rounding.
///
/// WHY IT IS NOT A SECOND `Refine`, AND WHY `Manifold::Refine` CANNOT BE USED
/// HERE (`cru-refine-arrive` dissected this, 2026-08-15). `Impl::Refine`
/// computes every new vertex as `newVertPos[vert] = quadPos * bary.uvw`
/// (`src/subdivision.cpp`, `Impl::Refine`) - a four-term barycentric
/// combination whose weights are themselves chained `la::lerp` results. Both
/// roundings are ordinary binary64, so a NOMINAL grid coordinate comes out one
/// or two ulps off, and two sub-quads of one face produce DIFFERENT doubles for
/// the SAME nominal value. Measured at `r = 16` on `Cube({2,2,2})`: the 17
/// nominal grid values are represented by **35 distinct doubles**, `0.125`
/// appears as five of them, and `1.0` also appears as `0.99999999999999989`.
/// That is not a precision limit reached from either side - every target
/// coordinate here needs `log2(r) + 1` significant bits against binary64's 53,
/// so at `r = 16` the error sits 48 bits below where the exact answer is. It is
/// a rounded evaluation of an exactly representable target, and nothing is
/// wrong with it for `Refine`'s own contract: it interpolates a surface, it is
/// not a grid generator.
///
/// WHAT THAT COSTS A FIXTURE. Two `Refine(16)`d cubes an integer apart carry a
/// contact that is exactly welded almost everywhere and `2^-53` THROUGH in two
/// places, so the operator reports REAL crossings on it and fails three
/// assertions. A repair graded on that input is graded against the
/// tessellator's rounding.
///
/// THE COORDINATE IS `i * (2 * scale / r)` - a small integer times a power of
/// two, EXACT in binary64 with no exact-arithmetic library and no wider type,
/// for `r` and `scale` powers of two. Falsified across 298 octaves: at
/// `scale = 2^-200 .. 2^98` the off-grid count stays 0 and the published volume
/// is `8 * scale^3` exactly.
///
/// SAME TOPOLOGY AS `Refine`: `r` x `r` quads per face, two triangles per quad,
/// vertices welded across the six faces by integer index. That is DELIBERATE
/// and it is what makes the comparison one-variable - a different tessellation
/// would have left two things differing between the two runs instead of one.
///
/// `r` MUST BE A POWER OF TWO. For any other `r` the coordinate `i * 2 / r` is
/// not representable at all, so there is no exact grid to build and this
/// returns the `r = 1` cube rather than a mesh whose coordinates are not what
/// it claims. Its caller checks the grid explicitly
/// (`AnExactlyGriddedInputIsOnItsOwnGrid`), so a silent degradation is not the
/// failure mode available here.
///
/// `antiMask` PICKS EACH FACE'S SPLIT DIAGONAL, and it is the parameter that
/// makes this generator serve the diagonal experiment too (`cru-diag-confound`,
/// 2026-08-16) rather than a second box builder written beside it. Bit
/// `2 * axis + side` (side 0 = the face at coordinate 0, side 1 = the face at
/// `2 * scale`) splits that face's quads along the ANTI diagonal `u + v` of the
/// CYCLIC chart `(u, v) = ((axis+1)%3, (axis+2)%3)`; a clear bit is the MAIN
/// diagonal `u - v`, which is what every quad used before the parameter
/// existed.
/// **THE DEFAULT 0 IS THE OLD BEHAVIOUR EXACTLY** - all six faces MAIN - so no
/// existing caller moves.
///
/// WHY IT IS WORTH A PARAMETER. `Manifold::Cube`'s own six diagonals are NOT
/// all the same way round (measured at the mesh, not taken from a summary: MAIN
/// at `x = 0` and `y = 2`, ANTI at the other four), and the class of failures
/// this suite is chasing lives on a coincident same-facing quad pair split by
/// ONE shared diagonal. On that mesh "MAIN versus ANTI" and "the high face
/// versus the low face" are perfectly correlated across the four faces that can
/// carry the condition, so neither can be tested against the other. `antiMask`
/// is what breaks that: `kCubeDiagonals` below reproduces `Manifold::Cube`'s
/// pattern and the flipped masks beside it move the condition to the other
/// face.
inline Manifold ExactGridCube(int r, double scale = 1.0,
                              unsigned antiMask = 0) {
  if (r < 1 || (r & (r - 1)) != 0) r = 1;
  const double step = (2.0 / r) * scale;  // exact: both factors are powers of 2
  std::map<std::array<int, 3>, uint64_t> ids;
  MeshGL64 m;
  m.numProp = 3;
  auto vid = [&](int i, int j, int k) {
    const std::array<int, 3> key{i, j, k};
    auto it = ids.find(key);
    if (it != ids.end()) return it->second;
    const uint64_t id = m.vertProperties.size() / 3;
    m.vertProperties.push_back(i * step);
    m.vertProperties.push_back(j * step);
    m.vertProperties.push_back(k * step);
    ids[key] = id;
    return id;
  };
  for (int a = 0; a < 3; ++a) {
    const int u = (a + 1) % 3, v = (a + 2) % 3;
    for (int s = 0; s < 2; ++s) {
      const int fixed = s ? r : 0;
      for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) {
          auto at = [&](int du, int dj) {
            int c[3];
            c[a] = fixed;
            c[u] = du;
            c[v] = dj;
            return vid(c[0], c[1], c[2]);
          };
          const uint64_t p00 = at(i, j), p10 = at(i + 1, j),
                         p11 = at(i + 1, j + 1), p01 = at(i, j + 1);
          // (u, v, a) is right-handed, so CCW in (u,v) faces +a. Not asserted:
          // the disjoint control in `AnExactlyGriddedPairIsResolvedAtEvery
          // Refinement` reads a POSITIVE volume and two components, which a
          // reversed or unclosed generator cannot produce.
          //
          // The ANTI arm is the same two triangles across the OTHER diagonal,
          // `p10`-`p01`, wound the same way round. Both arms cover the quad
          // exactly once and reuse only its four corners, so the complex stays
          // closed and the vertex set is untouched - which is what makes a mask
          // change a ONE-VARIABLE change.
          const bool anti = (antiMask >> (2 * a + s)) & 1u;
          if (s && !anti) {
            m.triVerts.insert(m.triVerts.end(), {p00, p10, p11});
            m.triVerts.insert(m.triVerts.end(), {p00, p11, p01});
          } else if (s) {
            m.triVerts.insert(m.triVerts.end(), {p00, p10, p01});
            m.triVerts.insert(m.triVerts.end(), {p10, p11, p01});
          } else if (!anti) {
            m.triVerts.insert(m.triVerts.end(), {p00, p11, p10});
            m.triVerts.insert(m.triVerts.end(), {p00, p01, p11});
          } else {
            m.triVerts.insert(m.triVerts.end(), {p00, p01, p10});
            m.triVerts.insert(m.triVerts.end(), {p10, p01, p11});
          }
        }
    }
  }
  return Manifold(m);
}

/// THE FOUR DIAGONAL MASKS THE CONFOUND EXPERIMENT RUNS, named rather than
/// spelled as literals at four call sites. Bit `2 * axis + side`, ANTI when
/// set.
///
/// `kCubeDiagonals` REPRODUCES `Manifold::Cube`'s OWN PATTERN, measured at the
/// mesh: MAIN at `x = 0` and `y = 2`, ANTI at `x = 2`, `y = 0`, `z = 0`,
/// `z = 2`. It is the control - same solid, same twelve triangles as point
/// sets, so a verdict that differs from `Manifold::Cube`'s is about index and
/// triangle ORDER and nothing else.
///
/// `kFlippedXDiagonals` and `kFlippedYDiagonals` EXCHANGE the two faces normal
/// to one axis. That is the whole experiment: the collinear condition stays the
/// same offset, and the face that carries it moves from the low face to the
/// high one (or back) while its diagonal label moves with it - so the pair
/// (label, face parity) takes a combination `Manifold::Cube` cannot express.
///
/// `kRotationInvariantDiagonals` is `kCubeDiagonals` with `z = 2` flipped, and
/// it is a CONGRUENCE FORCER rather than a variation: with that one bit changed
/// the whole mesh is invariant under the 180-degree rotation about the `x` axis
/// through its centre (`(x,y,z) -> (x, 2-y, 2-z)`), which carries the `y = 2`
/// collinear configuration onto the `y = 0` one. Two poses that are one solid
/// in one mesh under a proper rotation MUST answer the same, so this mask turns
/// "does the local cell decide" into a measurement instead of an argument.
constexpr unsigned kCubeDiagonals = 0x36u;               // x2 y0 z0 z2 ANTI
constexpr unsigned kFlippedXDiagonals = 0x35u;           // ... x0 <-> x2
constexpr unsigned kFlippedYDiagonals = 0x3Au;           // ... y0 <-> y2
constexpr unsigned kRotationInvariantDiagonals = 0x16u;  // ... z2 -> MAIN

/// The coordinate values `ExactGridCube(r, scale).Translate(vec3(offset))` is
/// claiming to have on each axis, computed the same exact way the generator
/// computes them: `offset + i * (2 * scale / r)`.
///
/// It exists so a test can compare SETS rather than count off-grid values. A
/// count answers "how far off" and a set answers "is this the mesh you said it
/// was", which is the question - an extra value, a missing value and a
/// one-ulp-displaced value are all one comparison.
inline std::set<double> ExactGridValues(int r, double scale, double offset) {
  std::set<double> out;
  const double step = (2.0 / r) * scale;
  for (int i = 0; i <= r; ++i) out.insert(offset + i * step);
  return out;
}

/// THE ONE VERTEX AT `from` MOVED TO `to`, CONNECTIVITY UNTOUCHED - and an
/// EMPTY mesh if the position is not there exactly once.
///
/// It is the mechanism behind TWO fixtures with opposite purposes, which is why
/// it is one function rather than two copies (it was `PokedShell`'s body until
/// `cru-retess-arm` lifted it, 2026-08-15):
///
///   - MOVE THE VERTEX OFF ITS OWN FACE PLANE and the surface starts crossing
///     itself - `PokedShell` below.
///   - MOVE IT WITHIN its face plane and the surface is UNCHANGED as a point
///     set (the star's union is its link polygon wherever the apex sits inside
///     it), so only the TILING moved - `FlatSheetPiercePose`.
///
/// THE MATCH COUNT IS EXACT-EQUALITY ON THE POSITION AND THE GUARD IS LOUD. A
/// generator change that renames or removes the vertex must not read as a plain
/// cube and quietly pass the controls, so a miss returns an EMPTY mesh, which
/// reds every claim its callers make.
///
/// It rebuilds from a FRESH `MeshGL64` carrying positions and triangles only:
/// `GetMeshGL64()`'s merge vectors and runs describe the mesh BEFORE the move,
/// and feeding them back would let the ingest re-merge against stale data.
inline Manifold MoveOneVertex(const Manifold& shape, vec3 from, vec3 to) {
  const MeshGL64 grid = shape.GetMeshGL64();
  MeshGL64 m;
  m.numProp = 3;
  int matches = 0;
  for (size_t v = 0; v < grid.NumVert(); ++v) {
    vec3 p{grid.vertProperties[grid.numProp * v],
           grid.vertProperties[grid.numProp * v + 1],
           grid.vertProperties[grid.numProp * v + 2]};
    if (p == from) {
      ++matches;
      p = to;
    }
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  }
  m.triVerts = grid.triVerts;
  if (matches != 1) return Manifold();
  return Manifold(m);
}

/// ONE CLOSED SHELL THAT PASSES THROUGH ITSELF - the shape of a REAL mesh's
/// self-overlap, and the one thing no `Pose` can express.
///
/// Every pose in this file reaches the operator through `PoseInput`, which
/// CONCATENATES two or more separate closed `Manifold` parts. A published
/// asset does not come that way: its self-intersection is ONE connected shell
/// passing through itself, and the operator's own sheet reasoning is written
/// in components (`BuildSheetIndex`'s `onOtherSheet`, "a vertex of another
/// component at exactly this position"). On a single-component
/// self-intersection there is no other component to name.
///
/// THE CONSTRUCTION, and it is the smallest this generator can make.
/// `ExactGridCube(2, 4)` is `[0,8]^3` on a step-4 grid: 48 triangles, and each
/// of its six faces has EXACTLY ONE interior vertex with a convex hexagonal
/// link. `r = 1` has none, so 48 triangles is the floor for this shape. Move
/// that one vertex to `apex` and the six triangles around it become a cone;
/// connectivity is untouched, so the complex is still closed and
/// combinatorially manifold, but the SURFACE now crosses itself where the cone
/// leaves through the opposite face. `MoveOneVertex` above owns that move and
/// the loud guard on it.
inline Manifold PokedShell(vec3 from, vec3 apex) {
  return MoveOneVertex(ExactGridCube(2, 4.0), from, apex);
}

/// One arm of the poked-shell ROTATION TRIPLE: the same solid presented in
/// three frames.
///
/// `R(p) = (p.z, p.x, p.y)` is a PROPER rotation (determinant +1) that maps
/// `[0,8]^3` onto itself and permutes the six face-interior vertices, so
/// `turns` 0, 1 and 2 are ONE SOLID in three presentations and any difference
/// between their answers is an equivariance defect rather than three
/// different questions ([[equivariance-is-of-the-solid-not-the-mesh]]).
///
/// `through == false` leaves the apex short of the opposite face - a DENT,
/// with nothing crossing - and `through == true` drives it past. The pair is
/// what stops the fixture being degenerate in the field it distinguishes
/// ([[a-degenerate-fixture-cannot-see-its-defect-class]]).
///
/// THE TRUTH IS EXACT AND IS NOT A BOOLEAN OF THE INPUT. The six bottom
/// triangles pointed at `-normal`, so replacing them with the cone SUBTRACTS
/// the pyramid `hull(link, apex)` from the winding: `w = 1` in the cube and
/// `-1` in the part of the pyramid that pokes out, so `{w >= 1}` is
/// `cube \ pyramid` whether or not the pyramid leaves the cube. Every
/// coordinate is an integer or a half in all three frames.
struct PokedShellArm {
  std::string name;
  /// The input - ONE self-intersecting closed component.
  Manifold shell;
  /// The `{w >= 1}` solid it encloses.
  Manifold truth;
};

inline PokedShellArm PokedShellCase(int turns, bool through) {
  const auto R = [](vec3 p) { return vec3{p.z, p.x, p.y}; };
  std::vector<vec3> link = {{0, 0, 0}, {4, 0, 0}, {8, 4, 0},
                            {8, 8, 0}, {4, 8, 0}, {0, 4, 0}};
  vec3 from{4, 4, 0};
  vec3 apex{5, 3, through ? 8.5 : 7.5};
  for (int k = 0; k < turns; ++k) {
    from = R(from);
    apex = R(apex);
    for (vec3& q : link) q = R(q);
  }
  std::vector<vec3> pyramid = link;
  pyramid.push_back(apex);
  const char* axis[3] = {"z", "x", "y"};
  return PokedShellArm{
      std::string("poke.") + axis[turns % 3] + (through ? ".through" : ".dent"),
      PokedShell(from, apex), ExactGridCube(1, 4.0) - Manifold::Hull(pyramid)};
}

/// The same arm as a `Pose`, so the whole harness - `TruthSolid`,
/// `SymmetricDifferenceVolume`, `RunPose`, the ledger writers - can grade a
/// SINGLE SELF-INTERSECTING SHELL.
///
/// THE PARTS ARE THE TRUTH AND THEY ARE EXACT. The shell is the cube's boundary
/// with the pyramid's boundary REVERSED spliced into it, so its winding is
/// `1_cube - 1_pyramid` and `{w >= 1}` is `cube \ pyramid` - which is exactly
/// what `TruthSolid` computes from one outward part and one inward part. That
/// holds whether or not the pyramid leaves the cube, so the `through` and
/// `dent` arms take the same formula.
///
/// `TruthSolid`'s stated convention - "every inward part is placed strictly
/// inside the FIRST outward part" - is SUFFICIENT for its formula to be exact,
/// not necessary, and this pose is the case that shows the difference: the
/// `through` arm's pyramid pokes OUT of the cube. With one outward part the
/// formula is `cube - pyramid` regardless, and
/// `AnInwardPartIsClearOfEveryOtherOutwardPart` asks about OTHER outward parts,
/// of which there are none here.
///
/// WHAT IT DOES NOT DO: it is not in any committed family. Adding it is a
/// ledger decision (every `through` arm fails), and the guard test named on
/// `Pose::input` is what has to move with it.
inline Pose PokedShellPose(int turns, bool through) {
  const auto R = [](vec3 p) { return vec3{p.z, p.x, p.y}; };
  std::vector<vec3> link = {{0, 0, 0}, {4, 0, 0}, {8, 4, 0},
                            {8, 8, 0}, {4, 8, 0}, {0, 4, 0}};
  vec3 from{4, 4, 0};
  vec3 apex{5, 3, through ? 8.5 : 7.5};
  for (int k = 0; k < turns; ++k) {
    from = R(from);
    apex = R(apex);
    for (vec3& q : link) q = R(q);
  }
  std::vector<vec3> pyramid = link;
  pyramid.push_back(apex);
  const char* axis[3] = {"z", "x", "y"};
  Pose pose{
      std::string("poke.") + axis[turns % 3] + (through ? ".through" : ".dent"),
      {{ExactGridCube(1, 4.0), false}, {Manifold::Hull(pyramid), true}}};
  pose.input = PokedShell(from, apex);
  return pose;
}

/// THE BALANCED NEGATIVE EXCURSION - a source edge whose plus-side winding runs
/// `0 -> -1 -> 0` through TWO unit events, with BOTH endpoint labels equal.
///
/// WHY IT EXISTS. `cru-codex-gate4` item 9 refuted, on paper, a claim that the
/// landed walk retention fix cannot reach a passing input. Its counterexample
/// is exactly this profile: `kEdgeWalkArrives` compares the two ENDPOINT labels
/// and they are both `0`, so it passes; the source edge carries TWO retained
/// points, so its parity stays even; and the old `>= 1` threshold retains
/// NEITHER event while the `Include` test retains BOTH with opposite senses. No
/// cited assertion says such an input must already fail, so whether one does is
/// a MEASUREMENT and this is the input that takes it.
///
/// THE GEOMETRY, AND IT IS TWO BOXES. `A` is `[0,4]^3` outward. `B` is
/// `[1.5,2.5] x [-0.75,0.25] x [-0.25,0.75]`, and `inward` says which way its
/// normals point. A's source edge from `(0,0,0)` to `(4,0,0)` runs along the
/// bottom of the `y = 0` and `z = 0` walls, and B STRADDLES that edge - the
/// edge enters B at `x = 1.5` and leaves at `x = 2.5`, and the only two faces
/// of B it meets are those two walls. Just outside A beside that edge the
/// winding is `0`; inside an INWARD B it is `-1`. So the profile is `0 -> -1 ->
/// 0` and the two endpoints, both clear of B, are both `0`.
///
/// `inward = false` IS THE CONTROL AND IT IS THE SAME MESH WITH ONE BIT
/// FLIPPED. An OUTWARD B gives the same edge the profile `0 -> +1 -> 0`, where
/// `[w >= 1]` and `[w == 0]` are complements and the two rules AGREE. So the
/// fixture takes two distinct values in the field it distinguishes, and the
/// control is capable of showing a disagreement and does not
/// ([[a-degenerate-fixture-cannot-see-its-defect-class]]).
///
/// EVERY COORDINATE IS DYADIC AND EXACT. `ExactGridCube(1, 2.0)` is `[0,4]^3`
/// and `ExactGridCube(1, 0.5)` is `[0,1]^3`, both a small integer times a power
/// of two; the offsets `3/2`, `-3/4` and `-1/4` are exact binary64. 24
/// triangles, 12 per box, which is the coarsest tiling either generator has.
///
/// THE PIERCE POINTS ARE OFF THE DIAGONALS, DELIBERATELY. `ExactGridCube`
/// splits each face along `p00 -> p11`, so B's `x = 1.5` wall is split along `z
/// = y + 0.5`; the pierce point `(1.5, 0, 0)` has `y = z = 0` and is strictly
/// inside one triangle. The y and z offsets DIFFER for exactly this reason - at
/// equal offsets the edge would pierce both walls exactly on their diagonals
/// and the fixture would be grading a triple coincidence instead of the dip.
///
/// THE TRUTH IS EXACT WITH ONE OUTWARD PART. `TruthSolid` computes
/// `A - B` for the inward arm and `A + B` for the outward one, and with a
/// SINGLE outward part that is `{w >= 1}` whether or not B leaves A - the same
/// argument `PokedShellPose` above states. This pose is deliberately NOT in a
/// committed family, so `AnInwardPartIsClearOfEveryOtherOutwardPart` (which
/// grades `CavityPoses` and demands the stricter containment) does not reach
/// it.
inline Pose BalancedDipPose(bool inward) {
  return Pose{
      inward ? "dip.inward" : "dip.outward",
      {{ExactGridCube(1, 2.0), false},
       {ExactGridCube(1, 0.5).Translate(vec3(1.5, -0.75, -0.25)), inward}}};
}

/// THE SAME DIP WITH EVERY OTHER NEGATIVE EXCURSION REMOVED - 20 triangles.
///
/// WHY IT EXISTS, AND IT CORRECTS THE POSE ABOVE. A box straddling A's edge
/// always has two vertices INSIDE A and the rest outside, so eight of B's own
/// source edges cross A's walls with the profile `-1 -> 0` - UNBALANCED, with
/// `i03` reading `0` at one end and `1` at the other. Under the pre-fix rule
/// those crossings are dropped too, the edges stay uncut, and
/// `kWholeEdgeInclusion` fires on THEM. So `dip.inward` proves the dip is
/// REACHABLE and proves nothing about whether the dip ALONE is caught.
///
/// THE ISOLATION, and it is a property of the SHAPE rather than a filter. Every
/// vertex of B must be outside A, so that no source edge of B has one end in a
/// negative region and the other in a zero one. A convex body whose vertices
/// all avoid A's `{y >= 0, z >= 0}` corner can still contain a segment of A's
/// edge: the prism over the triangle `(-1,-1)`, `(2,-1)`, `(-1,2)` in `(y, z)`
/// has every vertex in the complement of that quadrant and the origin STRICTLY
/// inside (`y + z = 0 < 1` on the hypotenuse), so the edge runs through it. Its
/// hypotenuse then crosses INTO A and back OUT, giving `-1 -> 0 -> -1` - a
/// balanced excursion again, with `i03 = 0` at both ends.
///
/// SO EVERY DISAGREEMENT THIS POSE CONTAINS IS BALANCED, and the assertions the
/// counterexample names as blind are the only ones with anything to say.
///
/// EXACT DYADIC AND OFF EVERY DIAGONAL. The six vertices are integers and
/// halves. A's edge pierces the two triangular CAPS, which have no diagonal at
/// all. B's hypotenuses pierce A's `y = 0` wall at `z = 1` and its `z = 0` wall
/// at `y = 1`, while those walls are split along `x = z` and `x = y` - and
/// `x` is `1.5` or `2.5` there, so no pierce lands on a diagonal.
///
/// `Manifold::Hull` IS THE SHIPPED CALL for this and `PokedShellPose` above
/// already uses it, so the triangulation of the three rectangular sides is
/// upstream's choice rather than a hand-rolled mesh. Either diagonal of the
/// slanted side runs from a `z < 0` corner to a `y < 0` corner, so it crosses
/// into A and back out and is balanced whichever one is picked.
inline Pose BalancedDipOnlyPose(bool inward) {
  const std::vector<vec3> prism = {{1.5, -1, -1}, {1.5, 2, -1}, {1.5, -1, 2},
                                   {2.5, -1, -1}, {2.5, 2, -1}, {2.5, -1, 2}};
  return Pose{
      inward ? "dip.only.inward" : "dip.only.outward",
      {{ExactGridCube(1, 2.0), false}, {Manifold::Hull(prism), inward}}};
}

/// A SEAM-SPLIT CUBE - the shape every real glTF asset arrives in, in twelve
/// triangles.
///
/// An exporter that varies a UV or a normal across an edge writes the position
/// TWICE, with the same bits. Measured on published assets: the Duck is 2,399
/// vertices at 2,108 distinct positions, the Dragon 76,809 at 45,607. This is
/// that, minimally: every face carries its own four corners, so all 24
/// vertices are duplicates of the cube's 8 real ones.
///
/// It returns a RAW `MeshGL64` with no merge vectors, deliberately - the whole
/// point of the fixture is what the ingest does with it.
inline MeshGL64 SeamSplitCube(double scale = 1.0) {
  MeshGL64 m;
  m.numProp = 3;
  const double s = 2.0 * scale;
  for (int a = 0; a < 3; ++a) {
    const int u = (a + 1) % 3, v = (a + 2) % 3;
    for (int side = 0; side < 2; ++side) {
      const uint64_t base = m.vertProperties.size() / 3;
      for (const int i : {0, 1}) {
        for (const int j : {0, 1}) {
          double c[3];
          c[a] = side ? s : 0.0;
          c[u] = i ? s : 0.0;
          c[v] = j ? s : 0.0;
          for (const int k : {0, 1, 2}) m.vertProperties.push_back(c[k]);
        }
      }
      // corners in (i,j) order 00,01,10,11; (u, v, a) is right-handed, so CCW
      // in (u,v) faces `+a`.
      const uint64_t p00 = base, p01 = base + 1, p10 = base + 2, p11 = base + 3;
      if (side) {
        m.triVerts.insert(m.triVerts.end(), {p00, p10, p11});
        m.triVerts.insert(m.triVerts.end(), {p00, p11, p01});
      } else {
        m.triVerts.insert(m.triVerts.end(), {p00, p11, p10});
        m.triVerts.insert(m.triVerts.end(), {p00, p01, p11});
      }
    }
  }
  return m;
}

/// THE CAVITY WITNESS. The cube `[0,10]^3` with an INWARD tetrahedron in it,
/// `inset` units in from each wall. At `inset == 0` every one of the tet's four
/// vertices lies STRICTLY INSIDE A DIFFERENT VERTICAL CUBE FACE - the point
/// contact that is the whole fixture - and at any positive inset none of them
/// touches anything.
///
/// The tet is convex and contained in the cube either way, so the truth is the
/// cube minus the tet and `TruthSolid`'s outward-minus-inward formula is exact
/// here. Every coordinate is an integer or a half, so the pose is dyadic and
/// the contacts are EXACT.
///
/// WHO READS IT. `inset == 0` is a WRONG SOLID the operator publishes today
/// (`RemoveOverlaps3.ACavityWhoseVerticesTouchTheWallsIsFilled`), and it is the
/// LOW half of the anchor's error - the ring reads HIGH and this reads LOW, so
/// a repair graded on one of them alone is graded one-directionally. That is
/// why `b3_side_winding_test` reads it too, and why it is here rather than in
/// one of the two files.
inline Pose CavityTouchingTheWalls(const char* name, double inset) {
  const Manifold cube = Manifold::Cube(vec3(10.0));
  const Manifold tet =
      Tet(vec3(0.0 + inset, 5.0, 9.0), vec3(10.0 - inset, 3.0, 2.0),
          vec3(4.0, 0.0 + inset, 3.0), vec3(6.0, 10.0 - inset, 4.0));
  return Pose{name, {{cube, false}, {tet, true}}};
}

inline MeshGL64 Reversed(MeshGL64 m) {
  for (size_t t = 0; t + 2 < m.triVerts.size(); t += 3)
    std::swap(m.triVerts[t + 1], m.triVerts[t + 2]);
  return m;
}

/// THE SAME MESH UNDER ANOTHER NUMBERING, built in place. A round trip through
/// `MeshGL64` cannot do this for an unmoved input: the ingest ends in
/// `SortGeometry`, which sorts vertices and faces by position and so hands the
/// same numbering back. Here vertex indices are reversed and each face's three
/// corners are rotated by one, which renames every vertex and every halfedge
/// and flips which halfedge of an edge is the forward one wherever the two
/// indices swap order. Positions, normals, faces and their order are kept, so
/// the collider (built over face boxes) is still the mesh's own. For an input
/// that carries no properties beyond position.
inline Impl RenumberedInPlace(const Impl& in) {
  Impl out = in;
  // A copy shares its halfedges with `in` until it is detached (#1979).
  out.halfedge_.MakeUnique();
  const int numVert = static_cast<int>(in.NumVert());
  const auto newVert = [numVert](int v) { return numVert - 1 - v; };
  for (int v = 0; v < numVert; ++v) {
    out.vertPos_[newVert(v)] = in.vertPos_[v];
    out.vertNormal_[newVert(v)] = in.vertNormal_[v];
  }
  // New halfedge `3t + i` is old `3t + (i + 1) % 3`.
  const auto newHalfedge = [](int h) { return 3 * (h / 3) + (h % 3 + 2) % 3; };
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const int old =
        3 * (static_cast<int>(h) / 3) + (static_cast<int>(h) + 1) % 3;
    const int start = newVert(in.halfedge_.Start(old));
    out.halfedge_.Set(static_cast<int>(h), start,
                      newHalfedge(in.halfedge_.Pair(old)), start);
  }
  return out;
}

/// `SelfIntersect12`'s records named by POSITIONS ONLY, sorted: per record the
/// source edge's two endpoints in position order (the crossing sign taken in
/// that direction), the pierced face's three corners in position order, and
/// the carried point. A renumbering of one solid whose ties are decided alike
/// gives the same list.
inline std::vector<std::vector<double>> SelfRecordsByPosition(const Impl& in) {
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  const auto less = [](const vec3& a, const vec3& b) {
    if (a.x != b.x) return a.x < b.x;
    if (a.y != b.y) return a.y < b.y;
    return a.z < b.z;
  };
  std::vector<std::vector<double>> out;
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int h = x.p1q2[k][0], f = x.p1q2[k][1];
    vec3 a = in.vertPos_[in.halfedge_.Start(h)];
    vec3 b = in.vertPos_[in.halfedge_.End(h)];
    double sign = x.x12[k];
    if (less(b, a)) {
      std::swap(a, b);
      sign = -sign;
    }
    std::array<vec3, 3> c;
    for (const int i : {0, 1, 2})
      c[i] = in.vertPos_[in.halfedge_.Start(3 * f + i)];
    std::sort(c.begin(), c.end(), less);
    std::vector<double> row = {sign};
    for (const vec3& p : {a, b, c[0], c[1], c[2], x.v12[k]})
      for (const int i : {0, 1, 2}) row.push_back(p[i]);
    out.push_back(row);
  }
  std::sort(out.begin(), out.end());
  return out;
}

/// Concatenate the parts into ONE mesh that overlaps itself. This is the only
/// way to express a self-overlapping input to the operator.
inline Impl PoseInput(const Pose& pose) {
  // A pose that carries its own mesh uses it. See `Pose::input`: the parts
  // still state the truth, they just do not state THIS mesh.
  if (!pose.input.IsEmpty()) {
    Impl impl(pose.input.GetMeshGL64());
    // EXPERIMENT (rethink): B3_REL_PRECISION sets the input's relative
    // precision, the way Manifold::WithPrecision does.
    if (const char* env = std::getenv("B3_REL_PRECISION")) {
      impl.relPrecision_ = std::atof(env);
      impl.epsilon_ = impl.relPrecision_ * impl.bBox_.Scale();
    }
    return impl;
  }
  MeshGL64 out;
  out.numProp = 3;
  for (const PosePart& part : pose.parts) {
    // THE RETESSELLATION IS APPLIED HERE AND NOWHERE ELSE, which is what keeps
    // it a property of the INPUT and not of the truth: `TruthSolid` reads
    // `part.shape` and never comes through this function.
    MeshGL64 p = SubdivideMesh(part.shape.GetMeshGL64(), part.subdivisions);
    if (part.inward) p = Reversed(p);
    const uint64_t base = out.vertProperties.size() / 3;
    for (size_t i = 0; i < p.vertProperties.size(); i += p.numProp) {
      out.vertProperties.push_back(p.vertProperties[i]);
      out.vertProperties.push_back(p.vertProperties[i + 1]);
      out.vertProperties.push_back(p.vertProperties[i + 2]);
    }
    for (uint64_t v : p.triVerts) out.triVerts.push_back(v + base);
  }
  return Impl(out);
}

/// The operator's input for `pose`: `PoseInput`, or with `renumbered`
/// `RenumberedInPlace` of it. `RenumberedInPlace` is stated for an input with
/// no properties beyond position, so that is checked rather than assumed, and
/// the throw is loud because no caller catches `std::logic_error` around this.
inline Impl PoseInputAt(const Pose& pose, bool renumbered) {
  if (!renumbered) return PoseInput(pose);
  const Impl home = PoseInput(pose);
  if (home.NumProp() != 0)
    throw std::logic_error("RenumberedInPlace needs a position-only input: " +
                           pose.name);
  return RenumberedInPlace(home);
}

/// The `{w >= 1}` solid the pose encloses, from shipped calls only.
///
/// An OUTWARD part contributes +1 to the winding of the region it encloses and
/// an INWARD part contributes -1, so the solid is the union of the outward
/// parts MINUS the union of the inward ones. That is exact for the poses this
/// file generates because every inward part is placed strictly inside the
/// FIRST outward part and clear of the others; a generator that let an inward
/// part meet a second outward part would need the general winding expression
/// and this formula would be wrong. Stated here because it is a CONVENTION the
/// generator has to keep, and `AnInwardPartIsClearOfEveryOtherOutwardPart`
/// reds if it is broken.
inline Manifold TruthSolid(const Pose& pose) {
  std::vector<Manifold> outward, inward;
  for (const PosePart& part : pose.parts)
    (part.inward ? inward : outward).push_back(part.shape);
  Manifold solid = Manifold::BatchBoolean(outward, OpType::Add);
  if (!inward.empty())
    solid = solid - Manifold::BatchBoolean(inward, OpType::Add);
  return solid;
}

/// The reading that matters. Two solids differ exactly where one covers a
/// point the other does not, and no volume/genus/bounds/membership battery can
/// see that: an attack once matched the truth on volume to the last bit,
/// on genus, on bounds and on all 343 membership points while its true
/// symmetric-difference volume was 1.3e-3.
inline double SymmetricDifferenceVolume(const Manifold& a, const Manifold& b) {
  return (a - b).Volume() + (b - a).Volume();
}

/// What one pose produces.
///
/// THE INTEGER FIELDS ARE PROPERTIES OF THE SOLID, NOT OF THE TILING, and that
/// is the whole selection rule. `resolved` is the operator's own receipt;
/// `genus` and `components` are topological invariants that no retriangulation
/// can move. THE TRIANGLE COUNT IS DELIBERATELY ABSENT (it was here until
/// 2026-08-09 and it was the defect - see `test/b3_pose_ledger.h`). The two
/// doubles are the reading and are graded against a relative band, never
/// pinned by value.
struct PoseRecord {
  bool resolved = false;
  /// THE RAISE'S OWN TEXT, empty unless the operator RAISED instead of
  /// returning - which only an assert build can do (`RunCatchingAssertion`).
  /// `resolved` is false either way, so the pass/fail bit and the ledger row
  /// are the SAME in both configurations; what differs is that there is NO
  /// EMITTED SOLID here, so every field below `resolved` is unmeasured and
  /// stays at its default. A pin that reads one of them on a FAILING pose
  /// guards on `Raised()` and says so - see
  /// `TheAdversaryRefusalsArePinnedByName`.
  ///
  /// It is here so a lane dissecting ONE pose gets the site name - file, line,
  /// condition, assertion - instead of one bit. Do not aggregate it, do not
  /// count it, do not put it in the ledger.
  std::string raisedAt;
  bool Raised() const { return !raisedAt.empty(); }
  /// AN OBSERVATION, NEVER A PIN. It is a property of the TILING, so
  /// `EXPECT_EQ(rec.numTri, <a constant>)` on a RESOLVED pose is the defect
  /// this file was corrected for on 2026-08-09 - three of those were deleted
  /// that day. The one legitimate use is RELATIONAL and only on a pose that
  /// FAILED AN ASSERTION: when an assertion fails the operator hands back the
  /// input's own triangles, so `rec.numTri == PoseInput(pose).NumTri()` is a
  /// claim about that path which a retessellation of the input moves on BOTH
  /// sides.
  int numTri = 0;
  /// `1 - chi/2` over the emitted complex, and the same over the truth. Equal
  /// for every resolved pose is the claim; four adversary poses break it today
  /// and are named where that check lives.
  int genus = 0;
  int components = 0;
  int truthGenus = 0;
  int truthComponents = 0;
  double volume = 0.0;
  double truthVolume = 0.0;
  double symmetricDifference = 0.0;
  /// A resolved pose whose symmetric difference is outside the band IN EITHER
  /// DIRECTION. This is the WRONG SOLID count, and it is an invariant at zero
  /// rather than a baseline - a nonzero value is never a re-pin, it is a
  /// defect.
  ///
  /// THE TEST IS ON MAGNITUDE, AND IT USED TO BE `sym > band` ALONE, WHICH HAD
  /// A HOLE. `SymmetricDifferenceVolume` is `(a - b).Volume() + (b - a).
  /// Volume()`, so a one-sided test lets any NEGATIVE reading through however
  /// large. Measured on the sign witness by `cru-signrobust` (2026-08-11): the
  /// operator published two components against a truth of one and this field
  /// read **`sym = -500`** - a wrong solid sailing through the one number this
  /// file calls the headline reading.
  ///
  /// THAT LANE'S FIX DID NOT LAND, and the distinction matters for anyone
  /// reading this to decide whether the hole is still open. `cru-sign-gate`
  /// broke it on three surfaces the same day and it stays on
  /// `lane/cru-signrobust`. **The MEASUREMENT above is not what was broken** -
  /// the wrong solid was real and is why this test now reads magnitude. What
  /// was refuted is the repair: its replacement primitive returns the wrong
  /// sign one ulp from the plane inside the declared domain, and `LexSign`
  /// lets any of its four terms decide alone, so reconditioning one of them
  /// covered a quarter of the surface.
  ///
  /// AND THE ARM IS ON `abs(sym) > band`, NOT ON `sym < 0`, WHICH WAS TRIED
  /// AND WAS WRONG. "Two volumes cannot sum to a negative" is true of the
  /// exact quantity and false of this one: `random.cylinder.22/.39/.83/.91/
  /// .111/.123` all read between `-7e-18` and `-3e-17` with the emitted volume
  /// matching the truth to the last bit. That is rounding noise in two
  /// `Volume()` calls, not an inverted solid, and a sign test calls six correct
  /// answers wrong. The band already knows how much noise to forgive; it just
  /// needed to forgive it symmetrically.
  bool wrong = false;
};

/// Relative band on the symmetric difference, against the truth's own volume
/// floored at 1 so a tiny pose does not get a tiny band. Same shape as the
/// output battery's `kVolumeRelBand` use.
inline constexpr double kSymDiffRelBand = 1e-9;

/// The two discrete topological readings of one solid, from shipped calls
/// only. `Genus` is `1 - chi/2` over the WHOLE complex, so for `c` components
/// of total handle count `g` it is `1 - c + g` - a topological invariant, and
/// therefore exactly what a retriangulation cannot move. `ShellCount` is the
/// component count: closed shells joined by shared vertices. It is not
/// `Decompose().size()`, which keeps a cavity with the solid around it (#1964)
/// and so would not see a cavity that went missing.
///
/// A NOTE FOR THE NEXT READER: where an assertion FAILED, the operator hands
/// back the un-deduplicated pass-through, which SELF-INTERSECTS and is not a
/// solid. Both numbers are still well defined for that complex - `comp` is
/// then the number of parts the pose was built from - but do not read them as
/// facts about a solid there. The ledger leaves them out for that reason.
inline int ShellCount(const Manifold& m) {
  if (m.Status() != Manifold::Error::NoError) return 1;
  const Impl impl(m.GetMeshGL64());
  DisjointSets uf(static_cast<uint32_t>(impl.NumVert()));
  for (size_t h = 0; h < impl.halfedge_.size(); ++h)
    if (impl.halfedge_.IsForward(h))
      uf.unite(impl.halfedge_.Start(h), impl.halfedge_.End(h));
  std::vector<int> labels;
  return uf.connectedComponents(labels);
}

inline void ReadSolid(const Manifold& m, int* genus, int* components) {
  *genus = m.Genus();
  *components = ShellCount(m);
}

/// The operator under test. `B3_ONEPART_OP` unset is `RemoveOverlaps3D`,
/// `perplane` is `RemoveOverlapsPerPlane`, `passthrough` hands the input back
/// and calls it resolved, which is what a check has to catch. With verbose on,
/// prints the operator's own wall time.
inline Impl RunOperator(const Impl& input, manifold::ExecutionContext::Impl* ctx,
                        bool* resolved) {
  const char* env = std::getenv("B3_ONEPART_OP");
  const std::string op = env == nullptr ? "" : env;
  struct Clock {
    const std::chrono::steady_clock::time_point start =
        std::chrono::steady_clock::now();
    ~Clock() {
      if (manifold::ManifoldParams().verbose <= 0) return;
      const std::chrono::duration<double> s =
          std::chrono::steady_clock::now() - start;
      std::printf("operator alone: %.3f s\n", s.count());
      std::fflush(stdout);
    }
  } clock;
  if (op.empty()) return manifold::RemoveOverlaps3D(input, ctx, resolved);
  if (op == "perplane")
    return manifold::RemoveOverlapsPerPlane(input, ctx, resolved);
  // The Minkowski and Sweep arrangement on the mesh in one pose: `sweep1` as
  // Sweep runs it, and `arrangement` without the outward move.
  if (op == "sweep1" || op == "arrangement") {
    if (resolved) *resolved = input.status_ == Manifold::Error::NoError;
    if (input.status_ != Manifold::Error::NoError || input.IsEmpty())
      return input;
    return input.Sweep({manifold::la::identity}, ctx, op == "sweep1");
  }
  if (op != "passthrough")
    throw std::invalid_argument("B3_ONEPART_OP: unknown operator " + op);
  if (resolved) *resolved = true;
  return input;
}

/// @param published Out: the surface the operator PUBLISHED, and only where
/// this record's `resolved` survives every demotion below - so a caller can
/// grade the answer itself (`SecondPass` is the one caller today) without a
/// second run of the operator. Untouched on every other route, which is what
/// makes "there is no answer here" impossible to mistake for an empty one. Null
/// by default and free when null: the copy is the only cost and it is not paid.
/// @param renumbered Run the operator on `RenumberedInPlace` of the pose's
/// input instead of the input itself. The truth is unchanged, because a
/// renumbering does not move the solid, and every reading below (the two
/// demotions, the published surface, the solid columns) is of the renumbered
/// run. `RenumberedInPlace` is stated for an input with no properties beyond
/// position, so that is checked here rather than assumed.
inline PoseRecord RunPose(const Pose& pose,
                          manifold::ExecutionContext::Impl* ctx = nullptr,
                          Impl* published = nullptr, bool renumbered = false) {
  const Impl input = PoseInputAt(pose, renumbered);
  const Manifold truth = TruthSolid(pose);
  PoseRecord rec;
  // THE TRUTH IS READ FIRST AND UNCONDITIONALLY. It is a function of the
  // pose's own parts and calls none of the operator, so it is available even
  // where the operator raises - which is what lets a fixture keep its own
  // self-check ("the isometry did not change the truth solid") in both
  // configurations.
  ReadSolid(truth, &rec.truthGenus, &rec.truthComponents);
  rec.truthVolume = truth.Volume();
  Impl out;
  rec.raisedAt = RunCatchingAssertion(
      [&] { out = RunOperator(input, ctx, &rec.resolved); });
  if (rec.Raised()) {
    // The same outcome release publishes: at least one assertion failed. There
    // is no emitted solid to read, so nothing below is measured.
    rec.resolved = false;
    return rec;
  }
  if (rec.resolved &&
      (OutputCarriesDoubledSheet(out) ||
       OutputLosesInputMaterial(input, out, MaterialBand(out)))) {
    // THE TENTH ASSERTION WHERE IT IS INERT, AND THE MATERIAL QUESTION THE
    // OPERATOR DOES NOT ASK AT ALL - see `OutputCarriesDoubledSheet` and
    // `OutputLosesInputMaterial`. The tolerance this writer states is
    // `MaterialBand(out)`, the band the tail's own decimation applied to THIS
    // surface: a ledger row must not call a legitimate decimation a failure,
    // and it must not forgive anything deeper. The early return is not
    // incidental: it makes this pose's ledger row the ONE WORD an assert build
    // would write, so the committed answer is the same artifact in both
    // configurations rather than two forked ones.
    rec.resolved = false;
    return rec;
  }
  // PAST EVERY DEMOTION, so a caller holding this surface knows the record it
  // came with is the `ok` one. `rec.wrong` is decided below and does NOT gate
  // it: a wrong solid is still a published surface, and the reading its caller
  // takes is about what the operator DID rather than about whether it was
  // right.
  if (published != nullptr) *published = out;
  const Manifold emitted = Manifold::FromImpl(std::make_shared<Impl>(out));
  rec.numTri = static_cast<int>(out.NumTri());
  ReadSolid(emitted, &rec.genus, &rec.components);
  rec.volume = emitted.Volume();
  rec.symmetricDifference = SymmetricDifferenceVolume(emitted, truth);
  rec.wrong =
      rec.resolved && std::abs(rec.symmetricDifference) >
                          kSymDiffRelBand * std::max(rec.truthVolume, 1.0);
  return rec;
}

// ---------------------------------------------------------------------------
// THE FAMILIES. Five of them, each a function of this file alone.
// ---------------------------------------------------------------------------

inline constexpr uint64_t kRandomSeed = 0x5eed1234ULL;
inline constexpr uint64_t kCavitySeed = 0xca71735eULL;

/// THE RANDOM FAMILY - 750 poses in five arms of 150. Shapes in GENERAL
/// POSITION: this is the arm that says the operator works on ordinary input,
/// and it is deliberately NOT where the exact degeneracies live.
///
/// The five arms are cube / tetrahedron / sphere / cylinder PAIRS plus
/// three-cube PILES. Every arm carries at least two distinct shapes so no arm
/// is uniformly degenerate in the field it distinguishes.
inline std::vector<Pose> RandomPoses() {
  std::vector<Pose> poses;
  Lcg rng(kRandomSeed);
  const auto offset = [&rng]() {
    // ONE STATEMENT PER DRAW, AND THE ORDER IS Z THEN Y THEN X. Three
    // `rng.Uniform` calls inside ONE constructor's parenthesized argument list
    // are INDETERMINATELY SEQUENCED - the order is unspecified, and g++ 13.3.0
    // takes them right-to-left while clang++-18 takes them left-to-right. That
    // handed the two toolchains DIFFERENT INPUT MESHES (the offset with x and z
    // exchanged) and it is the whole of the "compiler divergence" this family
    // was blamed for: 265 ledger rows and two poses' resolution. The z-y-x
    // order below is g++'s, chosen so the committed ledger is unmoved.
    // `boolean2_test.cpp:52` already had this right by writing `{unit(),
    // unit()}` in BRACES, which is sequenced left-to-right by the standard.
    const double z = rng.Uniform(-1.5, 1.5);
    const double y = rng.Uniform(-1.5, 1.5);
    const double x = rng.Uniform(-1.5, 1.5);
    return vec3(x, y, z);
  };
  for (int i = 0; i < 150; ++i) {
    const Manifold c = Manifold::Cube(vec3(2.0));
    poses.push_back({"random.cube." + std::to_string(i),
                     {{c, false}, {c.Translate(offset()), false}}});
  }
  for (int i = 0; i < 150; ++i) {
    const Manifold t = Manifold::Tetrahedron();
    poses.push_back({"random.tet." + std::to_string(i),
                     {{t, false}, {t.Translate(offset()), false}}});
  }
  for (int i = 0; i < 150; ++i) {
    const Manifold s = Manifold::Sphere(1.0, {12});
    poses.push_back({"random.sphere." + std::to_string(i),
                     {{s, false}, {s.Translate(offset()), false}}});
  }
  for (int i = 0; i < 150; ++i) {
    const Manifold c = Manifold::Cylinder(2.0, 1.0, 1.0, {8});
    poses.push_back({"random.cylinder." + std::to_string(i),
                     {{c, false}, {c.Translate(offset()), false}}});
  }
  for (int i = 0; i < 150; ++i) {
    const Manifold c = Manifold::Cube(vec3(2.0));
    poses.push_back({"random.pile." + std::to_string(i),
                     {{c, false},
                      {c.Translate(offset()), false},
                      {c.Translate(offset()), false}}});
  }
  return poses;
}

/// THE DYADIC SWEEP - axis-aligned unit-2 cubes on a 1/4 grid. This is where
/// the EXACT degeneracies live, and it is the family every claim about them
/// must be measured on: a coordinate on a 1/4 grid is exact in binary64, so an
/// edge really does land on another edge rather than nearly doing so.
///
/// 9 x 9 x 5 offsets, THE WHOLE GRID; every third pose gets a THIRD cube,
/// placed by a rule rather than at random so the sweep stays a function of
/// nothing but this text.
///
/// NOTHING IS DROPPED, AND THAT CHANGED 2026-08-13. This function used to end
/// with `if (TruthSolid(pose).Volume() >= sum - 1e-9) continue;` and the
/// sentence "a pose with nothing to remove grades nothing". THE SENTENCE IS
/// FALSE ON THIS GRID and the arithmetic here is the proof: the largest offset
/// is `0.25 * 8 = 2.0`, EXACTLY the cube's own edge length, so a pose can never
/// separate its parts - the worst it can do is put two faces flush. Every pose
/// the filter dropped was therefore a TOUCH, and the operator's answer on a
/// touch is not nothing. It is "emit both blocks unchanged", which is a
/// perfectly gradeable answer and one the operator gets WRONG: `cru-dyadic-
/// fifth` measured every PARTIAL face-to-face touch failing an assertion in all
/// three axes while the full-face, edge and rim touches resolve. Two blocks
/// butted together and not aligned is about as ordinary as CAD gets, and the
/// family that owns exact degeneracies was generating 67 of them and throwing
/// them all away.
///
/// WHAT THE GRID GIVES THAT A LIST OF CASES CANNOT, which is the reason the
/// repair is a widening rather than five hand-written poses: `i = 8` puts the
/// contact plane on `x` and `j = 8` puts it on `y`; the third cube's `0.25 * i`
/// z-offset puts one on `z`; `i = j = 8` is an EDGE touch and `(8, 0, 0)` is a
/// FULL-FACE touch, so the two controls that BOUND the failing class are
/// generated beside it; and the contact rectangle's corner lands on the pierced
/// face's triangulation diagonal exactly when `j + k = 8`, so the tangency that
/// `cru-dyadic-fifth` left open takes both its values without anyone choosing
/// them.
///
/// THE OBLIGATION THE FILTER CARRIED IS NOW CHECKED RATHER THAN ASSUMED. It
/// meant to say that no pose holds a part which grades nothing, and
/// `EveryPartOfAGridPoseMeetsAnotherPart` (`b3_remove_overlaps3_test.cpp`) says
/// exactly that with a shipped distance query, over the whole grid.
inline std::vector<Pose> DyadicPoses() {
  std::vector<Pose> poses;
  int index = 0;
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j)
      for (int k = 0; k < 5; ++k) {
        const int at = index++;
        const vec3 d(0.25 * i, 0.25 * j, 0.25 * k);
        const Manifold c = Manifold::Cube(vec3(2.0));
        std::vector<PosePart> parts = {{c, false}, {c.Translate(d), false}};
        if (at % 3 == 0)
          parts.push_back(
              {c.Translate(vec3(0.25 * j, 0.25 * k, 0.25 * i)), false});
        poses.push_back(Pose{"dyadic." + std::to_string(at), std::move(parts)});
      }
  return poses;
}

// ---------------------------------------------------------------------------
// THE ANTI-DIAGONAL ARM - `cru-antidiag`, 2026-08-16.
//
// THE SECOND OFFSET OCTANT: the same quarter grid `DyadicPoses` sweeps, with
// the offset's `x` NEGATED. The family is named for the class that makes it
// worth generating, and the paragraphs below say what it IS as well as what it
// is for.
//
// WHY A SECOND OCTANT EXISTS TO SWEEP AT ALL. Two `Cube(2)`s at offset `d` are
// the same pair of boxes as two at `-d` with the parts exchanged - translate
// by `d` and they swap places - so the eight sign octants of `d` collapse to
// FOUR distinct configurations: `(+,+,+)`, `(-,+,+)`, `(+,-,+)`, `(+,+,-)`.
// `DyadicPoses` sweeps the first and NOTHING in the corpus sweeps any of the
// other three. That is not a redundancy the corpus was right to skip:
// `Manifold::Cube`'s own triangulation is NOT mirror symmetric, so negating a
// component of the offset leaves both SOLIDS congruent to a mirror image of
// the positive-octant pair while changing how the two meshes' face diagonals
// sit against each other. The solid is a mirror; the tiling relation is not.
//
// THE CUBE'S SIX DIAGONALS, MEASURED AT THE MESH rather than assumed. Every
// face of `Manifold::Cube(vec3(2.0))` is two triangles sharing a hypotenuse;
// this is that hypotenuse, read out of `vertPos_` (`cru-antidiag` Entry 3):
//
//     face      shared hypotenuse   line in the face's chart
//     x = 0     (0,0,0)-(0,2,2)     y - z = 0      MAIN
//     x = 2     (2,2,0)-(2,0,2)     y + z = 2      ANTI
//     y = 0     (2,0,0)-(0,0,2)     z + x = 2      ANTI
//     y = 2     (0,2,0)-(2,2,2)     z - x = 0      MAIN
//     z = 0     (0,2,0)-(2,0,0)     x + y = 2      ANTI
//     z = 2     (0,2,2)-(2,0,2)     x + y = 2      ANTI
//
// TWO SAME-FACING COINCIDENT QUADS ARE SPLIT ON ONE LINE when the offset's
// component along the shared normal is zero AND the other two combine to zero
// in the direction that face's own diagonal runs. Reading it off the table
// above, with `d[n] == 0` for the shared normal `n`:
//
//     n   low face       condition          high face      condition
//     x   MAIN  y - z    d.y == d.z         ANTI  y + z    d.y + d.z == 0
//     y   ANTI  z + x    d.x + d.z == 0     MAIN  z - x    d.x == d.z
//     z   ANTI  x + y    d.x + d.y == 0     ANTI  x + y    d.x + d.y == 0
//
// THE THREE `==` CONDITIONS ARE REACHABLE FROM A NON-NEGATIVE OFFSET AND THE
// THREE `+ == 0` ONES ARE NOT. So the corpus has been grading collinear
// same-facing diagonals of ONE SLOPE SIGN only, and the pose `cru-silent-hunt`
// dissected out of `dyadic.372` - `d = (-1.5, 0, 1.5)`, which fails while five
// exact isometries of it resolve - is the other sign. That is the sharper
// reading its notebook's ladder pointed at: the variable is not collinearity,
// it is the SLOPE SIGN of the collinear line in the chart, which is exactly
// what its mirror flipped.
//
// THE CONTROL IS ALREADY COMMITTED, WHICH IS WHY THIS ARM IS NOT A SET OF
// CASES CHOSEN BECAUSE THEY FAIL. `dyadic.46`, `.92` and `.184` are
// `d = (0.25, 0, 0.25)`, `(0.5, 0, 0.5)` and `(1, 0, 1)` - two parts each,
// `d.x == d.z`, so their `y = 2` quads are coincident, same-facing and split
// on the single line `z - x = 0` - and all three resolve at symmetric
// difference exactly 0. `antidiag`'s `d = (-0.25, 0, 0.25)`, `(-0.5, 0, 0.5)`
// and `(-1, 0, 1)` enclose the EXACT MIRROR of those three solids, built from
// the same un-mirrored `Cube(2)` mesh, with the collinear pair on `y = 0`
// instead and its line `z + x = 2`. One variable: the slope sign.
// `TheAntiDiagonalArmCarriesBothSlopeSigns` (`b3_remove_overlaps3_test`)
// asserts that pairing from the geometry rather than leaving it in this
// comment.
//
// WHAT THE CONTROLS WOULD READ IF THE DIAGONAL WERE NOT THE DISCRIMINATOR.
// If the difficulty were the coincident same-facing PLANE, `dyadic.46/.92/
// .184` would fail too - they carry two coincident same-facing pairs each. If
// it were the OVERLAP, the whole grid would fail rather than a line through
// it. If it were a NEGATIVE COORDINATE, every one of these 360 poses would
// fail. If it were collinearity ALONE, `dyadic.46/.92/.184` would fail,
// because their `y = 2` pair is collinear. Each of those four reads is a
// different pattern in the block below, and none of them is the one this arm
// predicts.
//
// WHY THE WHOLE GRID AND NOT THE LINE. A filter with a stated justification is
// a claim (preamble 8.81 - two generators once dropped 98 poses on a
// justification that was false by their own arithmetic, and 97 of the 98
// fail). The 12 members of the class are worth having BESIDE the 348 that are
// one or more steps off it, because those are what say the variable is the
// tiling relation and not the octant. Same argument `DyadicPoses` makes for
// sweeping its own grid whole.
//
// TWO PARTS, NEVER THREE, and this is the one place the arm deliberately
// differs from `DyadicPoses`. `dyadic.372` is exactly this class with a third
// cube on top, and the third cube raises `kCoincidentSurvivorIsExposed` FIRST,
// which is why the class was invisible for as long as it was. The part count
// is therefore constant across the arm on purpose; it is not the field the
// arm's claim distinguishes (that field is the diagonal relation, and it takes
// both of its values here), so this is not the degenerate-fixture defect
// [[a-degenerate-fixture-cannot-see-its-defect-class]] describes.
//
// WHAT THIS ARM STILL CANNOT EXPRESS, NAMED RATHER THAN LEFT TO BE FOUND.
// Negating `x` reaches `d.x + d.z == 0` (with `d.y == 0`) and
// `d.x + d.y == 0` (with `d.z == 0`). It CANNOT reach `d.y + d.z == 0` with
// `d.x == 0`, which needs a negative `y` or `z` - a THIRD octant, and a second
// block. Two of the three orientations of the class is what one negated
// component buys. The orbit dimension is covered instead by
// `SameFacing.TheFiveIsometriesThatFlipTheAnswer`
// (`b3_samefacing_dissect_test`), which runs the 24-triangle witness through
// every isometry in `b3twin::DefaultSweep()`.
//
// THAT GAP IS CLOSED - `NegatedZPoses` below is the third octant and the
// paragraph above is kept as the derivation of why it was needed, not as a
// live statement about the corpus.
// ---------------------------------------------------------------------------
inline std::vector<Pose> AntiDiagonalPoses() {
  std::vector<Pose> poses;
  int index = 0;
  // `i` starts at 1: `i == 0` is `d.x == 0`, which is `DyadicPoses`' own grid.
  for (int i = 1; i < 9; ++i)
    for (int j = 0; j < 9; ++j)
      for (int k = 0; k < 5; ++k) {
        const int at = index++;
        const vec3 d(-0.25 * i, 0.25 * j, 0.25 * k);
        const Manifold c = Manifold::Cube(vec3(2.0));
        poses.push_back(Pose{"antidiag." + std::to_string(at),
                             {{c, false}, {c.Translate(d), false}}});
      }
  return poses;
}

// ---------------------------------------------------------------------------
// THE THIRD OFFSET OCTANT - `cru-third-sum`, 2026-08-16. The same quarter grid
// `DyadicPoses` sweeps, with the offset's `z` NEGATED, and it exists to close
// the last third of the class `AntiDiagonalPoses` above opened. Read that
// comment first: it carries the cube's measured diagonal table and the whole
// derivation, and this one only says what is different.
//
// THE ONE CONDITION THE FIRST TWO OCTANTS CANNOT REACH. Of the three ways two
// coincident same-facing quads can be split on ONE line, a non-negative offset
// reaches none and a negated `x` reaches two:
//
//     shared normal   condition           reachable from
//     x               d.y + d.z == 0      y,z opposite in sign   <- HERE
//     y               d.x + d.z == 0      x,z opposite           antidiag, HERE
//     z               d.x + d.y == 0      x,y opposite           antidiag
//
// so `d.y + d.z == 0` needs an octant where `y` and `z` disagree, which is
// `(+,-,+)` or `(+,+,-)`.
//
// WHY `(+,+,-)` RATHER THAN `(+,-,+)`, since both would do it. The two reach
// the target with the SAME FOUR MEMBERS: `(0, -a, a)` is the NEGATION of
// `(0, a, -a)`, and two `Cube(2)`s at `d` and at `-d` are the same pair of
// boxes with the parts exchanged. Each also re-samples one already-covered
// condition, and those are negations of `antidiag`'s members too. So nothing
// separates them at the class, and what does separate them is COST: the base
// grid is not symmetric - `k` runs 0..4 where `i` and `j` run 0..8 - so
// negating `z` is 9*9*4 = 324 poses against the y-octant's 9*8*5 = 360. And
// nothing of the target is lost by negating the SHORT axis, because the
// condition needs `|d.y| == |d.z|` and the z component caps the class at
// `|d| = 1` wherever the negation is put.
//
// THE FOURTH OCTANT `(+,-,+)` IS DELIBERATELY NOT SWEPT. With this block the
// corpus covers three of the four configurations and ALL THREE conditions of
// the class; the fourth adds no condition, only a second sample of two that
// are already sampled. That is the gap in this arm, named the way the arm
// above named its own.
//
// THE CLASS IS ALREADY IN THE CORPUS, CONFOUNDED, WHICH IS WHY A CLEAN BLOCK
// IS WORTH 324 POSES. `DyadicPoses`' third cube sits at `e = 0.25(j, k, i)`
// against `d = 0.25(i, j, k)`, so the 2-3 relative offset is
// `0.25(j-i, k-j, i-k)` - and at `i == j` that is `(0, k-i, i-k)`, this exact
// condition. Ten committed poses realize it that way (`dyadic.3`, `.54`,
// `.150`, `.201`, `.252`, `.300`, `.303`, `.351`, `.354`, `.402`) and all ten
// FAIL, but each carries three cubes and several other coincident plane pairs,
// so a `fail` bit there names no relation. Two parts here, never three - same
// reason `antidiag` gives.
//
// WHAT THIS BLOCK WOULD READ IF THE DIAGONAL WERE NOT THE DISCRIMINATOR. If a
// NEGATIVE COORDINATE were the difficulty, all 324 would fail. If the
// coincident same-facing PLANE were, every `i == 0` and every `j == 0` pose
// would fail rather than a line through them. If the OVERLAP were, the whole
// grid would fail. `TheThirdSumArmCarriesBothSlopeSigns`
// (`b3_remove_overlaps3_test`) asserts the pairing from the geometry.
// ---------------------------------------------------------------------------
inline std::vector<Pose> NegatedZPoses() {
  std::vector<Pose> poses;
  int index = 0;
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j)
      // `k` starts at 1: `k == 0` is `d.z == 0`, which is `DyadicPoses`' own
      // grid, exactly as `i == 0` is for `AntiDiagonalPoses`.
      for (int k = 1; k < 5; ++k) {
        const int at = index++;
        const vec3 d(0.25 * i, 0.25 * j, -0.25 * k);
        const Manifold c = Manifold::Cube(vec3(2.0));
        poses.push_back(Pose{"negz." + std::to_string(at),
                             {{c, false}, {c.Translate(d), false}}});
      }
  return poses;
}

/// THE CAVITY FAMILY - 120 poses, each with an INWARD shell inside an outward
/// one. The arm the other two families cannot express, and the reason it is
/// here is measured rather than theoretical: under
/// `MC-cavity-orientation-removed` the other two move 0 of 1,000 records.
///
/// Half the poses add a third OUTWARD shell that overlaps the outer one, so
/// the family carries both "a cavity alone" and "a cavity plus a real
/// self-overlap" - the second is what stops a fix that special-cases a mesh
/// with no crossings at all.
///
/// The inward shell is placed strictly inside the FIRST part and the third
/// shell is placed against a far corner, which is what `TruthSolid`'s
/// subtraction requires. `AnInwardPartIsClearOfEveryOtherOutwardPart` checks
/// it rather than trusting the arithmetic here.
inline std::vector<Pose> CavityPoses() {
  std::vector<Pose> poses;
  Lcg rng(kCavitySeed);
  for (int i = 0; i < 120; ++i) {
    const Manifold outer = Manifold::Cube(vec3(10.0));
    const double s = rng.Uniform(2.0, 5.0);
    // ONE STATEMENT PER DRAW, Z THEN Y THEN X - see the note in `RandomPoses`.
    // Unsequenced draws in an argument list moved 85 of this family's 120 rows
    // between g++ and clang, and here they are not even a permutation: the
    // third part's three ranges DIFFER, so a reversed order places the cube
    // somewhere else entirely.
    const double atZ = rng.Uniform(1.0, 3.0);
    const double atY = rng.Uniform(1.0, 3.0);
    const double atX = rng.Uniform(1.0, 3.0);
    const vec3 at(atX, atY, atZ);
    std::vector<PosePart> parts = {
        {outer, false}, {Manifold::Cube(vec3(s)).Translate(at), true}};
    if (i % 2 == 0) {
      const double farZ = rng.Uniform(3.0, 6.0);
      const double farY = rng.Uniform(6.5, 8.0);
      const double farX = rng.Uniform(8.5, 9.5);
      parts.push_back(
          {Manifold::Cube(vec3(2.0)).Translate(vec3(farX, farY, farZ)), false});
    }
    poses.push_back({"cavity." + std::to_string(i), std::move(parts)});
  }
  return poses;
}

// ---------------------------------------------------------------------------
// THE REFLEX SWEEP - the arm the first three families are STRUCTURALLY BLIND
// TO, and the blindness was measured rather than suspected.
//
// A REFLEX EDGE is one whose interior dihedral angle is greater than 180
// degrees - the inside corner of an L-bracket, a pocket, a cube with a corner
// removed. Every part in `RandomPoses`, `DyadicPoses` and `CavityPoses` is
// CONVEX: cubes, tetrahedra, spheres, cylinders, and the cavity family's
// reversed cube, which is a shell rather than a reflex solid. So all 1,208
// poses carry ZERO reflex edges, and the owner has ruled that exact
// coordinates ARE CAD - where a pocket is the ordinary case, not the corner.
//
// WHAT THAT COST, MEASURED. `cru-label-fix-review` graded a fix whose headline
// was "no pose changes resolution". True of the committed population, and one
// step outside it FOUR POSES went from resolved with symmetric difference
// exactly 0 to REFUSING. The rule it added distinguishes a ONE-SIDED vertex
// star from a two-sided one; the star test and the thing it stands in for
// AGREE at every convex corner and can disagree at a reflex one. Firing census
// over the three convex families: 357 / 0 / 0 rows at an own endpoint and a
// TWO-SIDED star count of ZERO in all three. Over these two parts: 18 and 141.
// That is `[[a-degenerate-fixture-cannot-see-its-defect-class]]` at the scale
// of the whole suite.
//
// THE THREE PARTS. Two are the reviewer's own, recovered; the third is the
// second arm's POINT REFLECTION, and see below for why - the reason first
// written here was wrong.
//   notch  = Cube(4) - Cube(2)@(2,2,2)         volume 56, genus 0
//   ell    = Cube(4,2,2) + Cube(2,4,2)         volume 24, genus 0
//   mirror = Cube(4) - Cube(2)@(0,0,0)         volume 56, genus 0
// The notch is SUBTRACTIVE - a reflex VERTEX at (2,2,2) where three reflex
// edges meet, one along each axis, running toward the FAR corner. The ell is
// ADDITIVE - a single reflex edge along z with convex ends. The mirror is the
// notch point-reflected about (2,2,2), so its three reflex edges run toward the
// NEAR corner. `TheReflexFamilyIsTheOnlyOneCarryingAReflexEdge` counts them
// structurally rather than trusting this comment.
//
// **WHY THE MIRROR ARM IS HERE, CORRECTED TWICE AND NOW MEASURED.** It was
// first justified as "a reflex feature has a MIRROR, so one handedness is one
// value of a field that has two". THAT IS FALSE: a point reflection preserves
// interior dihedral angles, so the mirror part has the SAME dihedral profile as
// the notch - 3 reflex edges, one per axis - and the adequacy test's own
// `reflexAxis x 248 y 248 z 344` is `124 + 124` per axis from the two arms
// plus the ell's 96. `cru-fixture-gate` caught that and proposed REFLECTION
// EQUIVARIANCE instead. `cru-mirror-asymmetry` then measured it and the second
// reason is not right either:
//   - the two arms ARE reflection twins as SOLIDS - `mirror.(124-at)`'s vertex
//     set is `notch.at`'s under `R(p) = (4,4,4) - p`, checked on 124 of 124
//     pairs - and 121 of the 124 pairs behave identically;
//   - but they are NOT twins as MESHES. The two parts come from two
//     independent booleans and nothing made their triangulations correspond:
//     16 of 36 triangles differ, in 8 quads split along the other diagonal;
//   - and HANDEDNESS IS NOT THE VARIABLE ANYWAY. Transforming one pose's own
//     parts, the answer is unchanged under a 180-degree rotation about z AND
//     under an x mirror AND under a y mirror - two of which reverse
//     orientation - and flips under a z mirror alone.
// So it cannot separate a reflection defect from a triangulation-choice
// defect, and the property it was reached for is stated properly by
// `AReflexPoseKeepsItsAnswerUnderEveryIsometryButTheZMirror`, which builds its
// twin by transforming a pose's own parts instead.
//
// **WHAT THE ARM ACTUALLY BUYS, IN ONE SENTENCE, EVERY NUMBER MEASURED
// (`cru-equivariance-bar`, 2026-08-08): it is 124 INDEPENDENT TRIANGULATIONS
// OF SOLIDS THE NOTCH ARM ALREADY COVERS** - the two arms' vertex sets
// correspond under `R` in 124 of 124 pairs and **NOT ONE OF THE 124 PAIRS HAS
// THE SAME TRIANGLE SET** (0 of 124, comparing winding-blind; in the pair that
// was dissected, 16 of 36 triangles differ), so every pose in it is a mesh the
// notch arm does not contain over a solid the notch arm does. That is a real
// population axis for
// an operator whose output depends on the input tiling, and it is the axis that
// produced the 3 disagreements this file's comment above is about. KEEP THE
// ARM on that ground - not on "the digest already pins it", which is circular,
// and not on "its real content is 3 poses", which was the earlier wording and
// measures an arm by its disagreement with a sibling rather than by what it
// covers. Do not read its 3 disagreements as evidence about handedness.
//
// A NOTE ON NAMES, because the earlier wording called the mirror part "an
// L-shaped reflex solid" and this file already has an arm named `ell`: the
// mirror part is a 4-cube with a corner 2-cube removed. `ReflexEllPart` is the
// L.
//
// Each part is swept against a unit-2 cube translated over a 1/2 grid on
// [0,2]^3, and the pose index encodes the offset: `at = 25 i + 5 j + k` with
// `d = 0.5 (i,j,k)`, so `reflex.notch.89` IS the pose at `d = (1.5, 1, 2)`.
// NOTHING IS DROPPED and the indices are contiguous, all 125 of each arm. This
// sentence used to say the opposite - "non-overlapping poses are dropped
// exactly as the dyadic sweep drops them, which is why the indices have gaps" -
// and `4fe5e447` deleted the filter it described while leaving it standing
// here, twenty-six lines above the replacement it wrote at `ReflexPoses`
// itself. Found by `cru-codex-gate1`, a different model, and repaired by
// `cru-gate-repair`. Read the paragraph at `ReflexPoses` for why the filter's
// justification was false on this grid.
inline constexpr int kReflexSteps = 5;

inline Manifold ReflexNotchPart() {
  return Manifold::Cube(vec3(4.0)) -
         Manifold::Cube(vec3(2.0)).Translate(vec3(2.0, 2.0, 2.0));
}

// *** THIS PART IS NOT ON A DYADIC GRID, SO `reflex.ell.*` IS NOT AN
// EXACT-COORDINATE POSE. *** Every OTHER part in this file is, and the reflex
// and dyadic families are the ones the owner's workload ruling calls the
// primary gate ("exact coordinate is CAD"), so anyone reasoning about "the
// exact half of the corpus" needs to know this arm is outside it.
//
// WHERE THE OFF-GRID VERTEX COMES FROM. The two cubes' faces at `z = 0` and
// `z = 2` are COPLANAR and OVERLAP on `[0,2]^2`, so the union re-triangulates
// them, and the two rectangles' diagonals `y = 2 - x/2` (the 4x2 face) and
// `y = 4 - 2x` (the 2x4 face) cross at `x = y = 4/3`, which is not
// representable. Predicted algebraically and then MEASURED at the mesh
// (`cru-pierce-split`, 2026-08-15): of the part's 16 vertices, exactly two are
// off the quarter grid, and they are
//
//     (0x1.5555555555556p+0, 0x1.5555555555555p+0, 0x0p+0)
//     (0x1.5555555555556p+0, 0x1.5555555555555p+0, 0x1p+1)
//
// TWO THINGS THERE ARE SHARPER THAN THE FIRST WRITE-UP OF THIS, which named
// only the top faces and only one value. It is BOTH the `z = 0` and the
// `z = 2` face - the solid is a prism, so whatever happens on one happens on
// the other - and `x != y` in binary64: the two round in OPPOSITE directions
// off the same rational, one ulp apart. So the vertex is not even on the
// diagonal `y = x` that the algebra puts it on.
//
// WHY IT IS DOCUMENTED RATHER THAN FIXED. Moving this part moves 125 committed
// ledger rows, and the shape it makes - a reflex L with a re-triangulated
// coplanar overlap - is worth having. What is NOT acceptable is the family
// reading as exact when it is not. The retessellation arm already excludes it
// BY RUNNING THE ARITHMETIC rather than by naming it
// (`SubdividesExactly`/`RetessellatedPoses`), and
// `EveryRetessellatedPartSubdividesExactly` pins that in both directions - so
// if this part ever becomes dyadic, that test reds and says to re-pin rather
// than to delete the expectation.
inline Manifold ReflexEllPart() {
  return Manifold::Cube(vec3(4.0, 2.0, 2.0)) +
         Manifold::Cube(vec3(2.0, 4.0, 2.0));
}

inline Manifold ReflexMirrorPart() {
  return Manifold::Cube(vec3(4.0)) - Manifold::Cube(vec3(2.0));
}

/// THE SAME GRID RULE AS `DyadicPoses`, INCLUDING THE DROP THAT IS NO LONGER
/// THERE. This function carried a byte-identical copy of that filter with the
/// same false justification, and it is the second of exactly two instances in
/// the tree - so it is fixed here as a class rather than one at a time. The
/// bound is the same shape: the largest offset is `0.5 * 4 = 2.0` against a
/// `Cube(2)`, so no pose can separate its parts either, and all 31 slots the
/// filter dropped are touches. They are the touch class WITH A REFLEX PART -
/// the cube dropped exactly into a notch's void or an ell's missing quadrant,
/// flush on two or three faces at once - which no other family can express.
inline std::vector<Pose> ReflexPoses() {
  std::vector<Pose> poses;
  const Manifold cube = Manifold::Cube(vec3(2.0));
  const std::pair<std::string, Manifold> arms[] = {
      {"reflex.notch", ReflexNotchPart()},
      {"reflex.ell", ReflexEllPart()},
      {"reflex.mirror", ReflexMirrorPart()},
  };
  for (const auto& arm : arms) {
    int index = 0;
    for (int i = 0; i < kReflexSteps; ++i)
      for (int j = 0; j < kReflexSteps; ++j)
        for (int k = 0; k < kReflexSteps; ++k) {
          const int at = index++;
          const vec3 d(0.5 * i, 0.5 * j, 0.5 * k);
          poses.push_back(
              Pose{arm.first + "." + std::to_string(at),
                   {{arm.second, false}, {cube.Translate(d), false}}});
        }
  }
  return poses;
}

// ---------------------------------------------------------------------------
// THE COPLANAR-CONTACT FAMILY - coplanar face footprints that TOUCH or NEST
// WITHOUT CROSSING, so the coincident sheets carry no chord at all.
//
// The dyadic sweep cannot express it: two equal cubes on a grid always cross
// where they meet, and one can never sit strictly inside the other. That makes
// it a second blind spot with a different cause from the reflex one - the
// parts here are all ordinary convex boxes, so a fixture that adds reflex
// geometry does not cover it either.
//
// ALL SIX RESOLVE AT THEIR EXACT TRUTH (`test/b3_pose_ledger.txt`).
// `nest.plus.cross`' truth touches itself along an edge, which is what
// `b3_edgetouch_dissect_test.cpp` grades.
//
// Recovered from `probes/nested.cpp` on `lane/cru-inplane-meet-verify`
// (`65b3b490`), where they were built as the falsifier
// COPLANAR-ADJUDICATION-DESIGN named for its own recommendation and did not
// build. `tee.edge` is the pose that option-1 prototype broke.
inline Manifold ContactBlock(vec3 lo, vec3 hi) {
  return Manifold::Cube(hi - lo).Translate(lo);
}

inline std::vector<Pose> CoplanarContactPoses() {
  std::vector<Pose> poses;
  // Two coplanar bottoms at z=0, the small footprint STRICTLY INSIDE the large
  // one, so the footprint boundaries never meet. The solids still genuinely
  // overlap - the inner one sticks out the top - so there is real work to do.
  poses.push_back({"nest.strict",
                   {{ContactBlock({0, 0, 0}, {4, 4, 2}), false},
                    {ContactBlock({1, 1, 0}, {3, 3, 4}), false}}});
  // Same, with the inner shell FULLY CONTAINED: the union is the outer box and
  // the whole inner surface has to vanish.
  poses.push_back({"nest.contained",
                   {{ContactBlock({0, 0, 0}, {4, 4, 4}), false},
                    {ContactBlock({1, 1, 0}, {3, 3, 2}), false}}});
  // T-JUNCTION along a whole segment: the inner footprint's y=0 side lies ON
  // the outer footprint's y=0 side, touching without crossing.
  poses.push_back({"tee.edge",
                   {{ContactBlock({0, 0, 0}, {4, 4, 2}), false},
                    {ContactBlock({1, 0, 0}, {3, 2, 4}), false}}});
  // T-JUNCTION at exactly ONE CORNER.
  poses.push_back({"tee.corner",
                   {{ContactBlock({0, 0, 0}, {4, 4, 2}), false},
                    {ContactBlock({0, 0, 0}, {2, 2, 4}), false}}});
  // A nested pair PLUS a third shell that DOES cross, so one plane carries a
  // chord and a nested pair at once.
  poses.push_back({"nest.plus.cross",
                   {{ContactBlock({0, 0, 0}, {4, 4, 2}), false},
                    {ContactBlock({1, 1, 0}, {3, 3, 4}), false},
                    {ContactBlock({3, 3, 0}, {6, 6, 3}), false}}});
  // Nested with the inner shell's coplanar face pointing the OTHER way - the
  // inner box sits BELOW the plane, so the two coincident sheets are a top and
  // a bottom. The mirror half of the class, and it is here because this
  // operator's coincident-sheet behaviour is measurably mirror-antisymmetric.
  poses.push_back({"nest.mirror",
                   {{ContactBlock({0, 0, 0}, {4, 4, 2}), false},
                    {ContactBlock({1, 1, -2}, {3, 3, 1}), false}}});
  return poses;
}

// ---------------------------------------------------------------------------
// THE COPLANAR ADVERSARY FAMILY - the coplanar shapes NOBODY HAD IN MIND.
//
// WHY IT EXISTS, AND IT IS ABOUT OVERFITTING. `GrazeRecordedOnce` (since
// deleted)
// (`src/boolean_result.cpp`) landed on 2026-08-08 and fixed eight poses. It was
// DERIVED FROM the cases that were failing and then validated against the
// family that CONTAINS those cases, so its evidence is the population it was
// designed against. That is the setup [[a-degenerate-fixture-cannot-see-its-
// defect-class]] describes, and the answer to it is not another review - it is
// SHAPES THE RULE WAS NOT BUILT FROM.
//
// WHAT THE MEASURED EVIDENCE WAS BLIND TO, stated as the two holes this family
// fills:
//   * EVERY coplanar configuration measured so far is a PAIR of sheets, while
//     the yield rule is stated pairwise and applied to whatever the list holds.
//     Six arms here put THREE or FOUR faces in one plane.
//   * EVERY known contact plane is perpendicular to z, and the one live defect
//     class is mirror-dependent in z. Each shape below is also emitted with its
//     contact plane perpendicular to x and to y (a cyclic axis permutation is a
//     rotation, so the SOLID is the same shape seen from another side) and as
//     its own z mirror.
//
// A SIBLING RATHER THAN AN EXTENSION OF `CoplanarContactPoses()`, deliberately:
// extending that function would move a pinned digest of a family this lane is
// required not to disturb, and the two generators are different in kind - that
// one names `Manifold` calls directly, this one is a BOX EXPRESSION whose truth
// is computed in exact integers below.
//
// EVERY COORDINATE IS AN INTEGER NUMBER OF SIXTEENTHS, which is what makes the
// exact oracle possible: a pose's truth volume is an integer count of
// (1/16)^3 cells, computed by `ExactBoxPoseVolumeQ3` from the box list alone
// with no boolean, no tolerance and no rounding. `TruthSolid`'s own
// `Manifold::BatchBoolean` answer is CHECKED AGAINST IT rather than trusted
// (`TheAdversaryFamilysTruthIsExact`). A fixture that pins a wrong truth turns
// a defect into a requirement forever.
//
// NUDGED CONTROLS. Every shape also appears with each part after the first
// displaced along z by a distinct sixteenth, so no contact in the pose is
// exact. The control says whether a failure is about COINCIDENCE or about the
// geometry - the same technique as
// `AGrazeThatMissesByOneSixteenthIsNotATrigger` (since deleted).
//
// REFLEX EDGES: the `hole` and `split` arms are pockets and a groove, so they
// carry reflex edges. `TheReflexFamilyIsTheOnlyOneCarryingAReflexEdge`
// enumerates the four CONVEX families by name and does not read this one, so
// it does not red - but its title is now true only of the families it lists.
// ---------------------------------------------------------------------------

/// The grid. Every coordinate in this family is an integer number of `1/16`,
/// so every product of three of them is exact in binary64 and the volume
/// oracle below is integer arithmetic.
inline constexpr int kAdvQ = 16;

inline double AdvCoord(int q) { return static_cast<double>(q) / kAdvQ; }

/// An axis-aligned box in sixteenths, half-open in nothing - `lo` and `hi` are
/// the two corners and `lo[a] < hi[a]` on every axis.
struct BoxQ {
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
};

/// One part of a pose as a BOX EXPRESSION: the union of `plus` minus the union
/// of `minus`. Every part this family builds is a valid closed solid, which is
/// what `TruthSolid` requires of a pose's parts, and
/// `EveryAdversaryPartIsAValidSolid` checks it rather than trusting this
/// sentence.
struct BoxPart {
  std::vector<BoxQ> plus;
  std::vector<BoxQ> minus;
};

struct BoxPose {
  std::string name;
  std::vector<BoxPart> parts;
};

/// Box in WHOLE UNITS - the readable spelling for a shape's own text.
inline BoxQ BoxU(int x0, int y0, int z0, int x1, int y1, int z1) {
  BoxQ b;
  b.lo[0] = x0 * kAdvQ;
  b.lo[1] = y0 * kAdvQ;
  b.lo[2] = z0 * kAdvQ;
  b.hi[0] = x1 * kAdvQ;
  b.hi[1] = y1 * kAdvQ;
  b.hi[2] = z1 * kAdvQ;
  return b;
}

/// THE EXACT ORACLE, and it shares no line of code with `TruthSolid`.
///
/// The pose's solid is the union of its parts and each part is a union of
/// boxes minus a union of boxes, so the coordinate-plane arrangement of all
/// the boxes decomposes space into cells on which membership is CONSTANT. A
/// cell is inside a box exactly when the box contains it on all three axes -
/// an integer comparison, never a midpoint and never a tolerance. The answer
/// is the exact volume in (1/16)^3 units.
inline int64_t ExactBoxPoseVolumeQ3(const BoxPose& pose) {
  std::vector<int> cut[3];
  for (const BoxPart& part : pose.parts)
    for (const std::vector<BoxQ>* set : {&part.plus, &part.minus})
      for (const BoxQ& b : *set)
        for (int a = 0; a < 3; ++a) {
          cut[a].push_back(b.lo[a]);
          cut[a].push_back(b.hi[a]);
        }
  for (int a = 0; a < 3; ++a) {
    std::sort(cut[a].begin(), cut[a].end());
    cut[a].erase(std::unique(cut[a].begin(), cut[a].end()), cut[a].end());
  }
  const auto holds = [](const BoxQ& b, const int lo[3], const int hi[3]) {
    for (int a = 0; a < 3; ++a)
      if (b.lo[a] > lo[a] || b.hi[a] < hi[a]) return false;
    return true;
  };
  int64_t total = 0;
  for (size_t i = 0; i + 1 < cut[0].size(); ++i)
    for (size_t j = 0; j + 1 < cut[1].size(); ++j)
      for (size_t k = 0; k + 1 < cut[2].size(); ++k) {
        const int lo[3] = {cut[0][i], cut[1][j], cut[2][k]};
        const int hi[3] = {cut[0][i + 1], cut[1][j + 1], cut[2][k + 1]};
        bool inside = false;
        for (const BoxPart& part : pose.parts) {
          bool plus = false;
          for (const BoxQ& b : part.plus) plus = plus || holds(b, lo, hi);
          if (!plus) continue;
          bool minus = false;
          for (const BoxQ& b : part.minus) minus = minus || holds(b, lo, hi);
          if (!minus) {
            inside = true;
            break;
          }
        }
        if (!inside) continue;
        total += static_cast<int64_t>(hi[0] - lo[0]) *
                 static_cast<int64_t>(hi[1] - lo[1]) *
                 static_cast<int64_t>(hi[2] - lo[2]);
      }
  return total;
}

/// The exact volume in the pose's own units.
inline double ExactBoxPoseVolume(const BoxPose& pose) {
  return static_cast<double>(ExactBoxPoseVolumeQ3(pose)) /
         (static_cast<double>(kAdvQ) * kAdvQ * kAdvQ);
}

inline Manifold AdvBlock(const BoxQ& b) {
  const vec3 lo(AdvCoord(b.lo[0]), AdvCoord(b.lo[1]), AdvCoord(b.lo[2]));
  const vec3 hi(AdvCoord(b.hi[0]), AdvCoord(b.hi[1]), AdvCoord(b.hi[2]));
  return Manifold::Cube(hi - lo).Translate(lo);
}

inline Manifold AdvPartShape(const BoxPart& part) {
  std::vector<Manifold> plus, minus;
  for (const BoxQ& b : part.plus) plus.push_back(AdvBlock(b));
  Manifold shape = Manifold::BatchBoolean(plus, OpType::Add);
  if (!part.minus.empty()) {
    for (const BoxQ& b : part.minus) minus.push_back(AdvBlock(b));
    shape = shape - Manifold::BatchBoolean(minus, OpType::Add);
  }
  return shape;
}

inline Pose PoseFromBoxes(const BoxPose& boxes) {
  Pose pose;
  pose.name = boxes.name;
  for (const BoxPart& part : boxes.parts)
    pose.parts.push_back({AdvPartShape(part), false});
  return pose;
}

/// Cycle the axes `times` times, `(x, y, z) -> (z, x, y)`. A cyclic
/// permutation of the coordinates is a ROTATION, so the pose is the same
/// solid seen from another side - and a contact plane perpendicular to z
/// becomes one perpendicular to x, then to y. That is the point: the one
/// defect class known to be live here sits at the LAST stage of a comparison
/// cascade that reads x, then y, then z.
inline BoxQ CycledBox(const BoxQ& b, int times) {
  BoxQ out = b;
  for (int t = 0; t < times; ++t) {
    const BoxQ in = out;
    for (int a = 0; a < 3; ++a) {
      out.lo[a] = in.lo[(a + 2) % 3];
      out.hi[a] = in.hi[(a + 2) % 3];
    }
  }
  return out;
}

/// Reflect in `z = 0`. The mirror half of every shape, because the operator's
/// coincident-sheet behaviour is measurably mirror-antisymmetric in z.
inline BoxQ MirroredBox(const BoxQ& b) {
  BoxQ out = b;
  out.lo[2] = -b.hi[2];
  out.hi[2] = -b.lo[2];
  return out;
}

/// Displace by `dz` sixteenths - the NUDGE that breaks every exact contact in
/// the pose without moving anything else.
inline BoxQ NudgedBox(const BoxQ& b, int dz) {
  BoxQ out = b;
  out.lo[2] += dz;
  out.hi[2] += dz;
  return out;
}

/// THE FIVE VARIANTS OF EVERY SHAPE. `z` is the shape as written, `x` and `y`
/// rotate its contact plane onto the other two axes, `zm` is its z mirror, and
/// `n` is the NUDGED CONTROL - part `p` displaced by `p` sixteenths in z, so
/// no contact in the pose is exact any more and nothing else has moved.
inline constexpr const char* kAdvVariants[] = {"z", "x", "y", "zm", "n"};

inline BoxQ AdvVariantBox(const BoxQ& b, int variant, size_t part) {
  switch (variant) {
    case 1:
      return CycledBox(b, 1);
    case 2:
      return CycledBox(b, 2);
    case 3:
      return MirroredBox(b);
    case 4:
      return NudgedBox(b, static_cast<int>(part));
    default:
      return b;
  }
}

/// The variants of one shape, appended in a fixed order so the family is a
/// function of this file alone.
inline void AppendAdvVariants(const BoxPose& shape, std::vector<BoxPose>* out) {
  for (int v = 0; v < 5; ++v) {
    BoxPose moved;
    moved.name = shape.name + "." + kAdvVariants[v];
    for (size_t p = 0; p < shape.parts.size(); ++p) {
      BoxPart part;
      for (const BoxQ& b : shape.parts[p].plus)
        part.plus.push_back(AdvVariantBox(b, v, p));
      for (const BoxQ& b : shape.parts[p].minus)
        part.minus.push_back(AdvVariantBox(b, v, p));
      moved.parts.push_back(std::move(part));
    }
    out->push_back(std::move(moved));
  }
}

/// The shapes, in box expressions. Each one is named for what it puts in the
/// contact plane, and each is a part a machinist could actually make.
inline std::vector<BoxPose> CoplanarAdversaryShapes() {
  std::vector<BoxPose> shapes;
  // THREE SHEETS IN ONE PLANE, ALL FACING THE SAME WAY - three slabs flush at
  // the top `z = 2`, each one inside the last in footprint. The pairwise yield
  // rule meets three coincident faces at once for the first time.
  shapes.push_back({"cop.three.up",
                    {{{BoxU(0, 0, 0, 6, 6, 2)}, {}},
                     {{BoxU(1, 1, -1, 5, 5, 2)}, {}},
                     {{BoxU(2, 2, -2, 4, 4, 2)}, {}}}});
  // THREE SHEETS, MIXED ORIENTATION - one face pointing up into the plane and
  // two pointing down at it, so the plane carries both signs at once.
  shapes.push_back({"cop.three.face",
                    {{{BoxU(0, 0, 0, 6, 6, 2)}, {}},
                     {{BoxU(1, 1, 2, 5, 5, 5)}, {}},
                     {{BoxU(2, 2, 2, 4, 4, 6)}, {}}}});
  // THREE SHEETS PLUS A PART THAT CROSSES THE PLANE, so the coincident sheets
  // carry a chord as well as a nested footprint.
  shapes.push_back({"cop.three.cross",
                    {{{BoxU(0, 0, 0, 6, 6, 2)}, {}},
                     {{BoxU(1, 1, 2, 5, 5, 5)}, {}},
                     {{BoxU(2, 0, 1, 4, 6, 3)}, {}}}});
  // FOUR SHEETS IN ONE PLANE - two facing up and two facing down.
  shapes.push_back({"cop.four.stack",
                    {{{BoxU(0, 0, 0, 8, 8, 2)}, {}},
                     {{BoxU(1, 1, -1, 7, 7, 2)}, {}},
                     {{BoxU(2, 2, 2, 6, 6, 4)}, {}},
                     {{BoxU(3, 3, 2, 5, 5, 5)}, {}}}});
  // A CONTACT REGION WITH A HOLE. A blind pocket in the top face and a plate
  // with a boss that reaches through it, so the coplanar contact is an ANNULUS
  // - its boundary is two loops, not one - and the boss's four sides are
  // coincident with the pocket's four walls, which puts contact planes
  // perpendicular to x and y in the pose as well.
  shapes.push_back({"cop.hole",
                    {{{BoxU(0, 0, 0, 8, 8, 4)}, {BoxU(3, 3, 2, 5, 5, 4)}},
                     {{BoxU(1, 1, 4, 7, 7, 6), BoxU(3, 3, 1, 5, 5, 4)}, {}}}});
  // A DISCONNECTED CONTACT REGION - a through-groove instead of a pocket, so
  // the coplanar contact between ONE pair of parts is TWO separate patches.
  shapes.push_back({"cop.split",
                    {{{BoxU(0, 0, 0, 8, 4, 4)}, {BoxU(3, 0, 2, 5, 4, 4)}},
                     {{BoxU(1, 0, 4, 7, 4, 6), BoxU(3, 0, 1, 5, 4, 4)}, {}}}});
  // CONTACT AT EXACTLY ONE POINT - two blocks corner to corner on a table with
  // a third block bridging them, so two coplanar faces meet at a single vertex
  // and a fourth surface crosses right there.
  shapes.push_back({"cop.point",
                    {{{BoxU(0, 0, 0, 4, 4, 2)}, {}},
                     {{BoxU(4, 4, 2, 8, 8, 4)}, {}},
                     {{BoxU(2, 2, 1, 6, 6, 3)}, {}}}});
  // CONTACT ALONG A SEGMENT THAT ENDS AT A VERTEX of the other face - the
  // touching strip runs off the end of the lower block's corner.
  shapes.push_back({"cop.segend",
                    {{{BoxU(0, 0, 0, 4, 4, 2)}, {}},
                     {{BoxU(2, 4, 2, 6, 8, 4)}, {}},
                     {{BoxU(1, 1, 1, 5, 5, 3)}, {}}}});
  // A STAIRCASE - two contact planes active in one pose at different heights,
  // with a column through both of them.
  shapes.push_back({"cop.stair",
                    {{{BoxU(0, 0, 0, 6, 4, 2)}, {}},
                     {{BoxU(0, 0, 2, 4, 4, 4)}, {}},
                     {{BoxU(0, 0, 4, 2, 4, 6)}, {}},
                     {{BoxU(1, 1, -1, 3, 3, 7)}, {}}}});
  // A DIHEDRAL FOLDED FLAT. The upper block's vertical corner edge runs
  // through the CENTRE of the lower block's top face, which is where that
  // face's two triangles meet - so the two faces of the grazed halfedge are
  // COPLANAR WITH EACH OTHER, which is the most literal reading the claim
  // "one piece of surface" can be given.
  shapes.push_back(
      {"cop.diag.center",
       {{{BoxU(0, 0, 0, 4, 4, 4)}, {}}, {{BoxU(2, 2, 2, 6, 6, 6)}, {}}}});
  // The same fold WITH the contact: the upper block's bottom face is coplanar
  // with the lower block's top, its corner sitting on that face's centre, and
  // a third block crosses the plane there.
  shapes.push_back({"cop.diag.flush",
                    {{{BoxU(0, 0, 0, 4, 4, 4)}, {}},
                     {{BoxU(2, 2, 4, 6, 6, 8)}, {}},
                     {{BoxU(1, 1, 3, 3, 3, 5)}, {}}}});
  // A FOOTPRINT BOUNDARY THAT CROSSES the other's rather than touching it or
  // nesting inside it - two T-vertices instead of `tee.edge`'s two or
  // `tee.corner`'s one.
  shapes.push_back(
      {"cop.tee.through",
       {{{BoxU(0, 0, 0, 4, 4, 2)}, {}}, {{BoxU(1, -1, 0, 3, 2, 4)}, {}}}});
  // TWO BLOCKS GLUED FACE TO FACE - the coincident sheets are the WHOLE face
  // on both sides, vertex for vertex, and they face each other. The most
  // ordinary thing in CAD and the most degenerate pose here.
  shapes.push_back(
      {"cop.flip.out",
       {{{BoxU(0, 0, 0, 4, 4, 2)}, {}}, {{BoxU(0, 0, 2, 4, 4, 4)}, {}}}});
  // ---------------------------------------------------------------------
  // THE BUTT JOINT - two blocks pushed against each other, sharing a plane
  // and nothing else. A BUTT JOINT here means: the two solids are on
  // OPPOSITE sides of one plane, their faces in that plane are coincident
  // and ANTI-PARALLEL, and the intersection volume is exactly zero.
  //
  // THE PROPERTY THESE THREE EXIST TO EXERCISE, stated once so a reader
  // does not take the three shapes for the specification: HOW THE TWO
  // FOOTPRINTS SIT INSIDE EACH OTHER. That is the field, it has three
  // values, and the family carries all three - `cop.flip.out` above is
  // EQUAL (vertex for vertex), `cop.butt.nest` is CONTAINED (one footprint
  // strictly inside the other, so one face is covered entirely), and
  // `cop.butt.cross` and `cop.butt.diag` are the MUTUAL OVERHANG, where
  // each face keeps a piece the other does not cover and NEITHER is
  // entirely covered. Adding a fourth shape is fine; adding one that does
  // not take a position on that field is not what this group is for.
  //
  // WHY THE FIELD IS THE RIGHT ONE. `cru-dyadic-fifth` (2026-08-13)
  // measured the equal and the contained values RESOLVING and every mutual
  // overhang FAILING, in all three axes, and dissected it to a cause that
  // is about coverage and nothing else: the fuse is stated at whole-FACE
  // granularity ("a face is fused when all three of its halfedges are
  // covered"), so where neither face is covered nothing fuses, and the
  // chord test that asks "is the coplanar tile at this chord dead" has two
  // arms and both require something to have fused.
  //
  // ONE FACING ONLY, AND IT IS FORCED. A pure touch CANNOT be same-facing:
  // if two coincident faces point the same way, both solids lie on the same
  // side of the plane and they overlap in volume. The same-facing value of
  // that field is `cop.slab.cross` below - the same two blocks with the
  // upper one NOT lifted - which resolves, and `cop.butt.diag` is its exact
  // anti-parallel twin so the two differ in the facing and in nothing else.
  //
  // FOUR T-CORNERS - two bars crossing at right angles, butted face to
  // face. The contact rectangle's four corners are all rim-crossings, so
  // NOT ONE of them is a vertex of either face. The dyadic sweep cannot
  // make this: two equal cubes offset in a plane always meet in a rectangle
  // with two source-vertex corners and two rim-crossings.
  shapes.push_back(
      {"cop.butt.cross",
       {{{BoxU(0, 2, 0, 6, 4, 2)}, {}}, {{BoxU(2, 0, 2, 4, 6, 4)}, {}}}});
  // THE ANTI-PARALLEL TWIN OF `cop.slab.cross`, which is the SAME two
  // blocks with the second one lifted by 2 so the sheets face each other
  // instead of the same way. Its contact rectangle's corner `(2,2)` is the
  // CENTRE of the lower block's top face, which is where that face's two
  // triangles meet - so the corner lands exactly on a triangulation
  // diagonal at BOTH ends. That is the tangency `cru-dyadic-fifth` left
  // open: its repair takes the non-tangent members to their exact truth and
  // this one keeps failing on a pinch.
  shapes.push_back(
      {"cop.butt.diag",
       {{{BoxU(0, 0, 0, 4, 4, 2)}, {}}, {{BoxU(2, 2, 2, 6, 6, 4)}, {}}}});
  // THE CONTROL - a butt joint with NO mutual overhang, the block's 2x2
  // bottom face strictly inside the plate's 4x4 top, so the block's face is
  // covered entirely and the fuse has something to fuse. This is the
  // committed `RemoveOverlaps3.TwoBoxesFaceToFaceWithAnOverhang` given the
  // four variants it never had: that fixture is one pose on the z axis, and
  // a repair that broke the working case on x or y or under the mirror
  // would not have moved it.
  shapes.push_back(
      {"cop.butt.nest",
       {{{BoxU(0, 0, 0, 4, 4, 2)}, {}}, {{BoxU(1, 1, 2, 3, 3, 4)}, {}}}});
  // COINCIDENT SHEETS FACING THE SAME WAY - both solids below the plane, so
  // the two faces are back to back rather than face to face. This is the z
  // mirror of `nest.strict`, which is the mirror that matters here.
  shapes.push_back(
      {"cop.flip.same",
       {{{BoxU(0, 0, 0, 4, 4, 2)}, {}}, {{BoxU(1, 1, -2, 3, 3, 2)}, {}}}});
  // TWO COINCIDENT PLANES AT ONCE plus a real chord: equal z ranges, so both
  // the top and the bottom faces are coplanar, and the footprints CROSS.
  shapes.push_back(
      {"cop.slab.cross",
       {{{BoxU(0, 0, 0, 4, 4, 2)}, {}}, {{BoxU(2, 2, 0, 6, 6, 2)}, {}}}});
  return shapes;
}

/// The family in BOX form - the same list, in the same order, that
/// `CoplanarAdversaryPoses` builds meshes from. A test grades a pose against
/// the exact oracle through this, so the oracle and the mesh cannot drift
/// apart: they are two readings of ONE list.
inline std::vector<BoxPose> CoplanarAdversaryBoxPoses() {
  std::vector<BoxPose> out;
  for (const BoxPose& shape : CoplanarAdversaryShapes())
    AppendAdvVariants(shape, &out);
  return out;
}

inline std::vector<Pose> CoplanarAdversaryPoses() {
  std::vector<Pose> poses;
  for (const BoxPose& boxes : CoplanarAdversaryBoxPoses())
    poses.push_back(PoseFromBoxes(boxes));
  return poses;
}

// ---------------------------------------------------------------------------
// THE RETESSELLATED ARM - the same solids, tiled more finely, and the property
// the other seven families are uniformly degenerate in.
//
// WHAT WAS MISSING. Every input part in every one of the 1,796 committed poses
// is a primitive at its COARSEST tiling: a `Cube`, a `Tetrahedron`, a `Sphere`,
// a `Cylinder`, a boolean of two boxes. None of them has a mesh edge in the
// interior of a face, so the two sheets' intersection curve can never run ALONG
// an edge that already exists in both meshes, and it can never pass through a
// triangulation vertex that is not also a corner of the solid. That is one
// value of the distinguishing field in 1,796 poses
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]), and it has cost eight
// lanes: a 72-line repair that creates the missing crossing exactly once
// (`cru-vertex-arrangement-flatsheet-pierce.patch`) moves ZERO poses and cannot
// land; a wrong solid with one whole operand deleted needed a hand-built
// fixture because no family could express it; the immersed single-shell class
// was unreachable for the same reason.
//
// WHY IT IS A PROPERTY OF A PART AND NOT A FAMILY OF ITS OWN. `PosePart::
// subdivisions` is one field and `PoseInput` is one call; the truth oracle, the
// record, the ledger writer and the sweep are all unchanged, because a midpoint
// subdivision moves no point of the surface. So this generator DERIVES from the
// two source families rather than restating them - the parts, the offsets, the
// truth and the names all come from `DyadicPoses()` and `ReflexPoses()`, and
// the only thing this file states is which poses get retessellated and how far.
//
// WHY IT IS A SEPARATE LEDGER BLOCK ANYWAY, and this is a deviation from the
// brief that is argued rather than absorbed (`cru-retess-arm`, 2026-08-15).
// Appending these poses INTO `DyadicPoses()` and `ReflexPoses()` would move
// every aggregate taken over those two vectors - `ExpectFamily`'s per-family
// digest, `ExpectPreCleanup`'s two pinned counts, and roughly 110 call sites
// across 25 test files, many of which index a pose by its raw sweep position.
// The re-pin would be larger than the arm and it would bury the arm's own
// movement inside it. A block of its own also makes the headline readable BOTH
// WAYS, which is what the owner asked for: the seven original blocks keep their
// number and the new one carries its own.
//
// DYADIC AND REFLEX, NEVER RANDOM. Retessellation only creates the degeneracy
// when the offset is a whole multiple of the resulting mesh step, and a random
// irrational-ish offset never is - refining it would change the tiling without
// creating the coincidence and read as evidence of health
// ([[exact-coordinates-are-the-workload]]).
//
// THE CONTROLS ARE STRUCTURAL RATHER THAN HAND-PICKED, and there are two of
// them:
//
//   1. THE COARSE CONTROL is the source pose itself, already in the ledger at
//      `subdivisions = 0`. Same solid, same offset, same truth - so a pose that
//      passes there and fails here has had exactly one thing changed.
//   2. THE OFF-GRID CONTROL is carried by the sweep and needs no extra pose. A
//      subdivided `Cube(2)` has mesh step `2 / 2^s`, so at `s = 1` only the
//      dyadic offsets that are whole multiples of 1.0 put the intersection
//      curve on existing edges and at `s = 2` only the multiples of 0.5; every
//      other offset in the same grid is the SAME retessellation with the
//      coincidence absent. If retessellation alone were the difficulty, the
//      off-grid members would fail with the on-grid ones. If the ARM is the
//      variable rather than the TILING, the coarse control would fail too.
//
// AND THE `pierce` ARM AT THE END IS THE ONE INPUT A SUBDIVISION CANNOT REACH -
// see `FlatSheetPiercePose`.
// ---------------------------------------------------------------------------

/// A SOURCE EDGE THROUGH A MESH VERTEX WHOSE WHOLE STAR IS FLAT - the one
/// configuration a uniform retessellation cannot reach, and the input the held
/// vertex-pierce repair needs.
///
/// THE CONSTRUCTION, and it is `cru-ulp-pierce-delta.cpp` made committable
/// rather than a second fixture invented beside it. `A` is `ExactGridCube(r)` =
/// `[0,2]^3` with `r` x `r` quads per face; `B` is `A` translated along the
/// diagonal, so `A`'s top face `z = 2` and `B`'s `-y` wall `y = 1` meet along
/// the line `{y = 1, z = 2}`, and at `offset = 1` both meshes already carry
/// edges along it. ONE of `A`'s top-face vertices, the interior one at nominal
/// `(1.5, 1, 2)`, then moves to `(1.5, 1 - delta, 2)`.
///
/// WHAT THAT MOVE DOES, and it is why `delta` is a PARAMETER rather than one
/// ulp: it takes the crossing OFF the shared edge and puts it exactly ON a
/// vertex. `A`'s top-face edge from the moved vertex to `(1.5, 1.5, 2)` is
/// axis-parallel in `y`, so it meets the plane `y = 1` at exactly `(1.5, 1, 2)`
/// - which is a VERTEX of `B` whose six incident faces all lie in `y = 1`. Two
/// FLAT sheets, crossing, with the crossing point in the relative interior of
/// one's source edge and at a triangulation vertex of the other. `delta = 0` is
/// the same pose with the vertex left alone and is the arm's own control.
///
/// THE SOLID IS THE SAME AT EVERY `delta`, EXACTLY. The moved vertex is
/// INTERIOR to the top face, so its star's union is its link hexagon wherever
/// the apex sits inside it, and `delta` is far smaller than the step to the
/// nearest link vertex. So the input is `[0,2]^3` twice at every rung, the
/// truth is the same union at every rung, and `delta` moves nothing but the
/// TILING. That is what makes the ladder a one-variable probe.
///
/// EVERY COORDINATE IS EXACT. `step = 2 / r` and `1.5 = 0.75 * r * step` are
/// powers of two times small integers for `r` a power of two divisible by 4,
/// and `1 - 2^-k` needs `k + 1` bits. No band, no chosen epsilon, no snapping.
inline Pose FlatSheetPierceCase(const std::string& name, int r, int deltaExp,
                                double offset) {
  const double step = 2.0 / r;  // exact: both factors are powers of two
  const vec3 from(0.75 * r * step, 0.5 * r * step, r * step);
  const double delta = deltaExp == 0 ? 0.0 : std::ldexp(1.0, -deltaExp);
  const Manifold part =
      MoveOneVertex(ExactGridCube(r), from, from - vec3(0.0, delta, 0.0));
  return Pose{name, {{part, false}, {part.Translate(vec3(offset)), false}}};
}

/// THE LADDER AND ITS THREE CONTROLS. The distinguishing field here is
/// `delta`, and it takes FOUR distinct values across the arm rather than one
/// ([[a-degenerate-fixture-cannot-see-its-defect-class]]).
///
///   `d0`   - the vertex is NOT moved. The intersection curve runs along edges
///            both meshes already have, nothing is at a vertex interior to a
///            source edge, and the operator answers this correctly today. If
///            the arm's reds were "a finely tiled pair is hard" this would be
///            red too.
///   `d5`   - MACROSCOPIC displacement, `2^-5`. The pierce is unambiguous at
///            any precision.
///   `d40`  - the same configuration at `2^-40`, which is still exactly
///            representable and still forty octaves above anything the
///            arithmetic could confuse. A rung that behaved differently from
///            `d5` would say the answer depends on the SIZE of the
///            displacement, which is a separate and much worse finding.
///   `off`  - `d5` at an offset that is NOT a whole multiple of the mesh step,
///            so the two sheets' curve crosses face interiors and the pierce is
///            an ordinary transversal crossing. This is the control that says
///            the difficulty is the COINCIDENCE and not the displacement.
///
/// TWO REFINEMENTS, `r = 4` and `r = 8`, so the arm is not a single tiling
/// either.
inline std::vector<Pose> FlatSheetPiercePoses() {
  const double offGrid = 1.0 + 0x1p-8;  // dyadic, never a multiple of 2 / r
  return {
      FlatSheetPierceCase("retess.pierce.r4.d0", 4, 0, 1.0),
      FlatSheetPierceCase("retess.pierce.r4.d5", 4, 5, 1.0),
      FlatSheetPierceCase("retess.pierce.r4.d40", 4, 40, 1.0),
      FlatSheetPierceCase("retess.pierce.r4.d5.off", 4, 5, offGrid),
      FlatSheetPierceCase("retess.pierce.r8.d0", 8, 0, 1.0),
      FlatSheetPierceCase("retess.pierce.r8.d5", 8, 5, 1.0),
      FlatSheetPierceCase("retess.pierce.r8.d40", 8, 40, 1.0),
      FlatSheetPierceCase("retess.pierce.r8.d5.off", 8, 5, offGrid),
  };
}

/// TRUE WHEN `SubdivideMesh(m, levels)` TAKES NO ROUNDED MIDPOINT - asked of
/// every level, because level `s` takes the midpoints of level `s - 1`'s output
/// and those are new numbers.
///
/// IT IS THE ARM'S ADMISSION RULE AND ITS TEST, one spelling with two callers.
/// `RetessellatedPoses()` admits a source pose only when this holds of every
/// part, so the arm's claim that only the TILING moved is enforced rather than
/// asserted, and `EveryRetessellatedPartSubdividesExactly` asks the same
/// question of what came out.
///
/// WHAT IT ACTUALLY EXCLUDES, MEASURED (`cru-retess-arm`, 2026-08-15), and it
/// was a surprise: **`ReflexEllPart()` IS NOT ON A DYADIC GRID.** It is
/// `Cube({4,2,2}) + Cube({2,4,2})`, whose two top faces are COPLANAR, and the
/// union crosses their triangulation diagonals - `y = 2 - x/2` against
/// `y = 4 - 2x` - at `x = y = 4/3`, which is `0x1.5555555555555p+0` and not a
/// dyadic number. So the committed `reflex.ell.*` poses carry an irrational-ish
/// vertex while sitting in the exact-coordinate half of the corpus, and
/// subdividing them would put an ulp-scale sliver on every edge that touches
/// it. That is precisely the artefact `Manifold::Refine` was rejected for, so
/// admitting them would have graded the repair against the same noise from a
/// different source.
///
/// A FILTER WITH A STATED JUSTIFICATION IS A CLAIM (preamble 8.81 - two
/// generators once dropped 98 poses on a justification that was false by their
/// own arithmetic). This one is CHECKED, not argued: it runs the actual
/// subdivision's actual arithmetic, and if `ReflexEllPart` ever becomes dyadic
/// the arm gains 125 source poses and the ledger reds, which is loud.
inline bool SubdividesExactly(const MeshGL64& mesh, int levels) {
  MeshGL64 m = mesh;
  for (int pass = 0; pass < levels; ++pass) {
    for (size_t t = 0; t + 2 < m.triVerts.size(); t += 3)
      for (const int e : {0, 1, 2}) {
        const uint64_t p = m.triVerts[t + e], q = m.triVerts[t + (e + 1) % 3];
        for (uint32_t k = 0; k < m.numProp; ++k)
          if (!MidpointIsExact(m.vertProperties[m.numProp * p + k],
                               m.vertProperties[m.numProp * q + k]))
            return false;
      }
    m = SubdivideMesh(std::move(m), 1);
  }
  return true;
}

/// The subdivision depths the arm runs. TWO of them, because one value of the
/// distinguishing field is exactly the defect this arm exists to repair: at
/// `s = 1` a `Cube(2)`'s faces carry a mesh step of 1.0 and at `s = 2` a step
/// of 0.5, so the two depths put the coincidence on DIFFERENT subsets of the
/// same offset grid rather than on more of the same one.
inline constexpr int kRetessDepths[] = {1, 2};

/// TAKE EVERY `kRetessStride`-th POSE OF EACH SOURCE FAMILY. A rule and not a
/// list - the arm must not be a set of cases someone chose because they fail
/// ([[acceptance-must-be-invariant-not-enumerated]]). The stride is set by
/// MEASURED COST and nothing else; see the notebook for the timing that picked
/// it. Both source grids are swept in `k` fastest, so a stride coprime with the
/// grid's period walks all three axes rather than one slice of one.
inline constexpr int kRetessStride = 7;

inline std::vector<Pose> RetessellatedPoses() {
  std::vector<Pose> out;
  const auto arm = [&out](const std::vector<Pose>& src) {
    for (size_t at = 0; at < src.size(); at += kRetessStride)
      for (const int s : kRetessDepths) {
        Pose pose = src[at];
        bool exact = true;
        for (const PosePart& part : pose.parts)
          exact = exact && SubdividesExactly(part.shape.GetMeshGL64(), s);
        if (!exact) continue;
        pose.name = "retess." + pose.name + ".s" + std::to_string(s);
        for (PosePart& part : pose.parts) part.subdivisions = s;
        out.push_back(std::move(pose));
      }
  };
  arm(DyadicPoses());
  arm(ReflexPoses());
  for (const Pose& pose : FlatSheetPiercePoses()) out.push_back(pose);
  return out;
}

// ---------------------------------------------------------------------------
// THE ENDPOINT-ON-PARTNER-CREASE MINIMAL WITNESS.
//
// Let
//
//   A = boundary(square pyramid((0,2,0), (2,2,0), (2,2,2), (0,2,2);
//                               apex=(1,0,1))),
//
// with its square y = 2 face fanned from p = (0.5,2,1), and let
//
//   B = boundary(tetra((0.5,1.25,1), (0.5,3.25,1),
//                      (2.5,1.25,1), (0.5,1.25,3))).
//
// A and B are each CLOSED generator-built shells. B's first edge is the
// partner crease through p. The input is A union B: 12 faces / 13 crossings.
// It reaches `kWholeEdgeInclusion` - CORRECTED 2026-09-08. This paragraph said
// `kEdgeWalkArrives` via `EdgeEndAtFaceIsNoTransition`, and both halves are
// false at this tip: the committed fixture was re-pinned to
// `kWholeEdgeInclusion` on 2026-09-08 and `EdgeEndAtFaceIsNoTransition` is not
// on the path at all. `cru-claude-creasepartner` dissected it and found the
// false claim is upstream of any walk: the operator believes a source edge
// carrying NO crossing lies wholly inside or wholly outside, so its two
// endpoints must agree. That fails when an endpoint lies exactly ON the other
// part's surface - the material stops AT the vertex, so there is no interior
// point for the crossing list to record, and the edge is classified whole
// while its ends honestly disagree. Note also that over-fill versus under-fill
// is decided by vertex numbering, so ONE defect can report
// `kWholeEdgeInclusion`, `kFacePolygonSlots` or `kEdgeWalkArrives` - do not
// treat those three names as three classes here. This
// is not the shared-flat-star class: that existing 12-face MinRepro fixture
// has two flat stars at one position, while this one has a single ordinary
// endpoint-on-partner-crease row. The `MinReproWitness` suite is therefore not
// uniformly this stratum.
//
// The controls already live in their generator-owned ledger blocks and are
// deliberately referenced rather than duplicated here. `dyadic.119` is 24
// faces / 14 crossings and its strictly interior row has x12 = net = atPoint
// = +1. `retess.dyadic.119.s1` is 96 faces / 42 crossings and its live
// in-plane row changes x12 = 0 to net = atPoint = -1. Both publish the exact
// union by work, not avoidance. This hand-built reduction belongs with those
// MinRepro tests, not in `RetessellatedPoses()`: it preserves the incidence
// while intentionally replacing the broad grid generator.
inline Manifold EndpointCreaseWitnessPartA() {
  MeshGL64 mesh;
  mesh.numProp = 3;
  for (const vec3 p : {vec3(0, 2, 0), vec3(2, 2, 0), vec3(2, 2, 2),
                       vec3(0, 2, 2), vec3(1, 0, 1), vec3(0.5, 2, 1)})
    mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
  mesh.triVerts = {0, 5, 1, 1, 5, 2, 2, 5, 3, 3, 5, 0,
                   0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4};
  return Manifold(mesh);
}

inline Manifold EndpointCreaseWitnessPartB() {
  MeshGL64 mesh;
  mesh.numProp = 3;
  for (const vec3 p : {vec3(0.5, 1.25, 1), vec3(0.5, 3.25, 1),
                       vec3(2.5, 1.25, 1), vec3(0.5, 1.25, 3)})
    mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
  mesh.triVerts = {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2};
  return Manifold(mesh);
}

inline std::vector<Pose> EndpointCreaseWitnessPoses() {
  return {{"creaseend.partner-crease",
           {{EndpointCreaseWitnessPartA(), false},
            {EndpointCreaseWitnessPartB(), false}}}};
}

// ---------------------------------------------------------------------------
// THE WIDE-MANTISSA FAMILY - the SIGNIFICAND-WIDTH axis, which no other family
// in this file varies. `cru-claude-widemantissa`, 2026-08-30.
//
// WHY IT EXISTS. `cru-claude-sharedzero` found six sites sharing the degree-3
// plane term `h = dot(cross(p1 - p0, p2 - p0), q - p0)`. At `q == p0` the
// difference is exactly `(0,0,0)` and `h` is exactly zero with no cancellation
// at all. At `q == p1` or `q == p2` the true value is zero only after a
// SIX-MONOMIAL CANCELLATION between products that were already formed and
// rounded - so A CORNER OF A TRIANGLE WAS READ AS NOT LYING IN ITS OWN PLANE,
// 96,737 of 243,606 such calls over the whole ledger, both signs, 14,470 of
// them changing the predicate's answer. THE CORPUS COULD NOT SEE ANY OF IT.
// The repair (`PointInTrianglePlane`, `src/shared.h`) moved zero ledger rows,
// and that zero is the reason this family is here: a repair nothing can grade
// can be reverted silently.
//
// THE MEMBERSHIP PROPERTY, stated as a property rather than as a list of cases
// ([[acceptance-must-be-invariant-not-enumerated]]). A pose is a member when it
// carries a SHARED-CORNER PLANE QUERY AT A GENERAL-POSITION FACE OF WIDTH > 17:
//
//   1. EXACT STRUCTURAL INCIDENCE. Some source-edge endpoint `q` is
//      BIT-IDENTICAL to a corner `p1` or `p2` of a face the operator pairs it
//      with. The true answer - `q` is in that face's plane - is then fixed by
//      the input's combinatorics alone and needs no arithmetic to know, which
//      is what makes the pose gradeable without an oracle of ours.
//   2. GENERAL POSITION. No coordinate is constant across the face's three
//      corners, the edge `p0 -> q` is not axis-parallel, and the face's plane
//      coefficients are not small integers.
//   3. WIDTH. The edge vectors `p1 - p0` and `p2 - p0` carry MORE THAN ABOUT 17
//      SIGNIFICANT BITS, so the cancellation in clause 1 is not exact.
//
// ALL THREE ARE NECESSARY, AND THE RECORDED BLIND SPOT NAMED ONLY THE THIRD.
// Measured at the expression, 200,000 triangles per cell, integer coordinates
// of `m` bits (`cru-claude-widemantissa` Entry 1):
//
//     m     tilted, general    axis-aligned face    axis-parallel edge p0->q
//     15            0                  0                      0
//     18       15,369                  0                      0
//     30      131,871                  0                      0
//     52      132,264                  0                      0
//
// THE AXIS-ALIGNED COLUMN IS ZERO AT EVERY WIDTH UP TO 52 BITS, and it is
// algebra rather than sampling: for a face with a constant `z`, `cross(u, v)`
// is `(uy*0 - 0*vy, 0*vx - ux*0, ux*vy - uy*vx)`, whose first two components
// are EXACTLY zero, and whose third is multiplied by `uz == 0`. Every product
// carries an exact zero factor. `DyadicPoses` is `Manifold::Cube(vec3(2.0))`
// on a quarter grid - axis-aligned boxes at about five significant bits - so it
// is blind on clauses 2 AND 3, AND WIDENING IT ALONE WOULD NOT HAVE HELPED.
//
// Clause 2's last requirement is not decoration either. An integer unimodular
// SHEAR of an axis-aligned box - the cheapest way to make a tilted fixture -
// is also exactly zero: `(x,y,z) -> (x, x+y, x+y+z)` sends `z = c` to
// `Z - Y = c`, so every edge vector in that face has `uz == uy` EXACTLY, and
// then `Cx = fl(uy*vy) - fl(uy*vy)` is exactly 0, `Cz` is exactly `-Cy`
// (because `fl(A-B) == -fl(B-A)`), and `h` cancels exactly. A SMALL-INTEGER
// PLANE MAKES THE CANCELLATION STRUCTURAL RATHER THAN NUMERICAL.
//
// THE GENERATING TRANSFORMATION, which is what makes this a family and not a
// list. Realize one fixed combinatorial construction on the integer lattice at
// width `b`, then scale by `2^-b`:
//
//   * every vertex is `T * 2^b + r`, an exact `int64`, with `T` a small
//     well-conditioned template and `r` a lattice jitter of at most a quarter
//     unit drawn from this file's own fixed-seed generator. The jitter is what
//     supplies general position: three jittered lattice points span a plane
//     whose coefficients are about `2b` bits wide, which a sheared box's are
//     not;
//   * every incidence - a shared corner, a shared face, a translation - is
//     computed IN INTEGERS, so two coincident points are BIT-IDENTICAL by
//     construction rather than by rounding agreement;
//   * the published coordinate is that integer times `2^-b`. A power-of-two
//     scaling CHANGES EVERY EXPONENT ALIKE AND NOT ONE SIGNIFICAND BIT, so the
//     shape sits in a unit-scale box - well inside D(E=100), with an `Impl`
//     tolerance far below the lattice step - while carrying exactly `b + 2`
//     significant bits. IT IS NOT A RECENTERING: no origin is chosen and
//     nothing is translated.
//
// `b` IS THE ONLY PARAMETER, AND THAT IS THE POINT. `kWideWidths` carries one
// value BELOW the threshold and three above it, so the family SHIPS ITS OWN
// SEPARATING CONTROL ([[require-the-separating-control-before-the-cause]]): the
// same construction, the same combinatorics, the same incidences, differing in
// nothing but how many significand bits the coordinates use. A pose that
// resolves at `b = 12` and fails at `b = 30` has isolated mantissa width as the
// single variable, which no other family in this file can do.
//
// THIS DOES NOT DISPLACE THE DYADIC FAMILY AND IS NOT BETTER THAN IT. Exact and
// dyadic coordinates ARE the CAD workload and that family is the primary gate.
// This is a second family covering what the first structurally cannot.
// ---------------------------------------------------------------------------

/// The seed. Fixed here, never from a clock or an argument, so the population
/// is a function of this file alone.
inline constexpr uint64_t kWideSeed = 0x1de3a71dULL;

/// The widths. `12` is the CONTROL - the construction's edge vectors reach
/// `b + 2 = 14` significant bits there, and `3 * 14 + 6` is inside binary64's
/// 53, so the cancellation is exact and every member must resolve exactly as
/// its narrow self does. The other three are live: `3 * 22`, `3 * 32` and
/// `3 * 42` all exceed 53.
///
/// `40` IS THE TOP RATHER THAN `50` FOR A MEASURED REASON, not caution: the
/// lattice step is `2^-b` against an `Impl` tolerance of about `2^-50` on a
/// unit-scale box, so at `b = 50` the step and the tolerance are the same size
/// and the ingest would weld vertices the family means to keep distinct. At
/// `b = 40` the step is about 900x the tolerance.
inline constexpr int kWideWidths[] = {12, 20, 30, 40};

/// The base template, in units. A fat tetrahedron - the jitter below is a
/// quarter unit, so no member is anywhere near degenerate and a failure cannot
/// be blamed on a sliver.
inline constexpr int64_t kWideTet[4][3] = {
    {0, 0, 0}, {4, 0, 0}, {0, 4, 0}, {0, 0, 4}};

/// The `stack` arm's second apex, strictly inside the template tetrahedron
/// (`1 + 1 + 1 < 4`, and a quarter-unit jitter cannot reach the far face).
inline constexpr int64_t kWideInnerApex[3] = {1, 1, 1};

/// One vertex in LATTICE units. Exact `int64` throughout: this is where the
/// incidences are made bit-identical.
struct WideVert {
  int64_t x = 0, y = 0, z = 0;
};

inline WideVert operator+(const WideVert& a, const WideVert& b) {
  return {a.x + b.x, a.y + b.y, a.z + b.z};
}
inline WideVert operator-(const WideVert& a, const WideVert& b) {
  return {a.x - b.x, a.y - b.y, a.z - b.z};
}

/// THE JITTER IS DRAWN ONCE AND EVERY WIDTH TRUNCATES THE SAME DRAW.
///
/// THIS IS WHAT MAKES THE WIDTHS ONE CONSTRUCTION AT FOUR LATTICE RESOLUTIONS
/// RATHER THAN FOUR DIFFERENT SHAPES, and it is not a refinement - it is the
/// difference between having a control and believing you have one. The first
/// version of this family seeded the generator per width (`Lcg rng(kWideSeed +
/// b)`), so shape and width varied TOGETHER and the `b12` control was a
/// different solid from the members it was controlling for. It failed, and the
/// failure said nothing about width. Truncation makes the narrow member the
/// SAME shape resolved on a coarser lattice, which is the only spelling under
/// which a difference between two widths is attributable to width.
///
/// `kWideJitterBits` is the precision of the draw. It exceeds the widest
/// member's jitter (`40 - 2`), so no width is shifted by a negative amount and
/// the widest member still gets a full-precision offset.
inline constexpr int kWideJitterBits = 44;

/// IT DOES NOT USE `Lcg::Uniform` OR `Lcg::Int`, deliberately. Both quantize to
/// 1/4096, which is exactly the narrowness this family exists to escape, and
/// the six original families depend on their current spelling - a change there
/// would move every committed row in the ledger.
///
/// Fifteen draws in a fixed order: four base corners by three coordinates, then
/// the `stack` arm's inner apex.
inline std::array<uint64_t, 15> WideDraws() {
  Lcg rng(kWideSeed);
  std::array<uint64_t, 15> out{};
  for (uint64_t& d : out) d = rng.Next() % (uint64_t{1} << kWideJitterBits);
  return out;
}

/// One draw realized at width `b`: a lattice offset in `[-2^(b-2), 2^(b-2))`,
/// a quarter unit either way.
inline int64_t WideJitterAt(uint64_t draw, int b) {
  const int shift = kWideJitterBits - (b - 1);
  return static_cast<int64_t>(draw >> shift) - (int64_t{1} << (b - 2));
}

/// The published coordinate: an exact `int64` times `2^-b`.
///
/// Both steps are exact. The integer is smaller than `2^53` at every width in
/// `kWideWidths` (the largest is `4 * 2^40 + 2^38`, which is `2^42 + 2^38`), so
/// the conversion is exact, and `ldexp` by a negative power of two only
/// decrements the exponent. NOT ONE SIGNIFICAND BIT MOVES.
inline vec3 WidePos(const WideVert& v, int b) {
  const double s = std::ldexp(1.0, -b);
  return vec3(static_cast<double>(v.x) * s, static_cast<double>(v.y) * s,
              static_cast<double>(v.z) * s);
}

/// The four jittered lattice corners of one member's base tetrahedron, at
/// width `b`, from the shared draw.
inline std::array<WideVert, 4> WideCorners(const std::array<uint64_t, 15>& draw,
                                           int b) {
  const int64_t unit = int64_t{1} << b;
  std::array<WideVert, 4> out;
  for (int i = 0; i < 4; ++i)
    out[i] = {kWideTet[i][0] * unit + WideJitterAt(draw[3 * i], b),
              kWideTet[i][1] * unit + WideJitterAt(draw[3 * i + 1], b),
              kWideTet[i][2] * unit + WideJitterAt(draw[3 * i + 2], b)};
  return out;
}

/// Every wide-mantissa pose, in a fixed order: arm-major, then width.
///
/// THE THREE ARMS ARE THREE WAYS FOR CLAUSE 1 TO HOLD, not three shapes chosen
/// because they fail:
///
///   * `fuse`  - two tetrahedra sharing a triangular face EXACTLY, on opposite
///               sides of it. The apex `e = a + b + c - d` is the reflection of
///               `d` through the centroid of the shared face, so its signed
///               height above that plane is exactly `-1` times `d`'s and the
///               two parts cannot interpenetrate. An exactly coincident
///               OPPOSITE-facing pair, which must fuse.
///   * `stack` - the same shared face with both apexes on the SAME side, the
///               inner one strictly inside the outer tetrahedron. An exactly
///               coincident SAME-facing pair with a fully buried part, which is
///               the harder half of the coincident class.
///   * `shift` - a tetrahedron and a copy of itself translated by `v1 - v2`, an
///               exact difference of two of its own lattice vertices, so the
///               copy's vertex 2 lands BIT-IDENTICALLY on the original's vertex
///               1 while the two solids interpenetrate transversally. This is
///               the arm where the shared corner is not part of a coincident
///               sheet at all.
///
/// Each arm's edges also meet clause 1 through ordinary ADJACENCY: two faces of
/// one tetrahedron share an edge, so that edge's endpoints are two corners of
/// the neighbour, and the collider pairs them.
inline std::vector<Pose> WideMantissaPoses() {
  std::vector<Pose> poses;
  const auto arm = [&poses](const char* name, int b,
                            std::vector<PosePart> parts) {
    poses.push_back(
        Pose{std::string("widemantissa.") + name + ".b" + std::to_string(b),
             std::move(parts)});
  };
  const std::array<uint64_t, 15> draw = WideDraws();
  for (const int b : kWideWidths) {
    const std::array<WideVert, 4> v = WideCorners(draw, b);
    const vec3 a = WidePos(v[0], b), c1 = WidePos(v[1], b),
               c2 = WidePos(v[2], b);
    const vec3 d = WidePos(v[3], b);

    // fuse: the reflected apex, computed in integers so the shared face is
    // bit-identical in both parts.
    const WideVert e = v[0] + v[1] + v[2] - v[3];
    arm("fuse", b,
        {{Tet(a, c1, c2, d), false}, {Tet(a, c1, c2, WidePos(e, b)), false}});

    // stack: the inner apex, same side, strictly inside.
    const int64_t unit = int64_t{1} << b;
    const WideVert g = {kWideInnerApex[0] * unit + WideJitterAt(draw[12], b),
                        kWideInnerApex[1] * unit + WideJitterAt(draw[13], b),
                        kWideInnerApex[2] * unit + WideJitterAt(draw[14], b)};
    arm("stack", b,
        {{Tet(a, c1, c2, d), false}, {Tet(a, c1, c2, WidePos(g, b)), false}});

    // shift: the translate that makes vertex 2 of the copy land exactly on
    // vertex 1 of the original.
    const WideVert t = v[1] - v[2];
    arm("shift", b,
        {{Tet(a, c1, c2, d), false},
         {Tet(WidePos(v[0] + t, b), WidePos(v[1] + t, b), WidePos(v[2] + t, b),
              WidePos(v[3] + t, b)),
          false}});
  }
  return poses;
}

// ---------------------------------------------------------------------------
// THE ULP LADDER, AND ITS CLUSTER CONTROL.
//
// WHAT THIS IS FOR. Merging committed points by an EPSILON band is rejected
// (`.claude/lane-preamble.md` section 5, and the transitivity trap in
// [[identity-collapse-is-the-silent-direction]]). The argument that keeps
// coming back is that a small ULP band is a different animal, and it has a
// citation: `HYBRID-COMMIT-ONCE-DESIGN.md` section 5.5 grades adversarial
// family F4 - sub-ulp k-copies - as "BENIGN UNDER EITHER OUTCOME", because if
// the copies commit EQUAL they merge and "the merge distance is sub-ulp".
//
// THAT VERDICT IS RIGHT ABOUT THE SHAPE IT DESCRIBES AND SAYS NOTHING ABOUT
// THE OTHER ONE. F4 is `k` copies WITHIN ONE ULP - a CLUSTER - and its whole
// bound is that the merge distance stays sub-ulp no matter how large `k` is. A
// CHAIN is `k` points each ONE ULP FROM THE NEXT: it spans `k - 1` ulps, so
// under a band that merges anything within one ulp the merge distance is
// UNBOUNDED IN `k` and F4's bound does not apply to it. A band is not
// transitive, and a chain is exactly what non-transitivity costs.
//
// AND THE CHAIN IS TRIVIALLY CONSTRUCTIBLE, which is the part a paragraph
// cannot enforce: `H`, `nextafter(H)`, `nextafter(nextafter(H))`, ... are all
// distinct legal doubles well inside the declared input domain
// `|coord| <= 2^100`. `LadderHeights` below builds one.
//
// SO THE PAIR IS THE FIXTURE. `chain` is the ladder and `cluster` is the
// control, identical in every other respect. The design is right that the
// cluster is benign; nobody analysed the ladder.
//
// WHY THE RUNGS GRAZE. The exact-bits point grouping in the operator
// (`PositionBits`, `src/boolean_result.cpp`) has five consumers, and the only
// one not gated on a crossing being RETAINED is the since-deleted
// `GrazeRecordedOnce`'s survivor-at-a-point sort. A ladder built from ordinary
// interior pierces would therefore reach no grouping at all and a band would
// leave it green - a fixture that cannot express the class it guards is a
// defect. Each rung box is hand-authored so its top face's triangulation
// diagonal runs corner to corner along `y = x`, and the post's vertical edges
// at `(0, 0)` and
// `(u, u)` sit ON that diagonal. So every rung contributes TWO graze records
// per face, and the ladder is two chains of `k` graze points, one ulp apart.
//
// WHY THERE IS NO POINT READING THIS OFF THE PUBLISHED MESH. The operator's
// tail runs `SimplifyTopology`, whose `CollapseShortEdges` merges by
// `epsilon_` - about `1e-12` of the model scale, where one ulp is about
// `2.2e-16` of it. The inherited cleanup therefore collapses a 1-ulp ladder at
// EVERY exponent, by construction. That is DECIMATION on a complex that is
// meant to be correct already, and it is `Simplify`'s job; the distinctness
// that this fixture is about is the operator's OWN committed points, upstream
// of it.
// ---------------------------------------------------------------------------

/// One ulp above `x`, as a signed distance. `x` is positive here.
inline double UlpAbove(double x) { return std::nextafter(x, 2.0 * x) - x; }

/// The `k` rung heights, `spacing` ULPS apart. Three spacings are used and
/// the three are the whole experiment:
///
///   0        THE CLUSTER CONTROL. `k` copies of ONE double - what "inside a
///            single ulp" means once the points are committed, and the branch
///            `HYBRID-COMMIT-ONCE-DESIGN.md` gives its contract argument for.
///   1        THE LADDER. Consecutive representable doubles, `k - 1` ulps end
///            to end. Nobody analysed this one.
///   1 << 20  THE RESOLVED-APART CONTROL. The same shape with the rungs a
///            million ulps apart, so a narrow band cannot chain them. It says
///            whether a red is about the 1-ulp SPACING or merely about having
///            `k` rungs.
///
/// A NOTE THE NEXT READER NEEDS: a cluster with a NONZERO sub-ulp spread
/// cannot be authored as source coordinates, because there is no double
/// between two consecutive doubles. Its committed points therefore land on at
/// most two adjacent values - which is a 2-rung ladder. That is why `k = 2`
/// proves nothing here and the fixture carries a long ladder as well as a
/// short one.
inline std::vector<double> LadderHeights(double base, int rungs, int spacing) {
  std::vector<double> out;
  double h = base;
  for (int j = 0; j < rungs; ++j) {
    out.push_back(h);
    for (int s = 0; s < spacing; ++s) h = std::nextafter(h, 2.0 * base);
  }
  return out;
}

/// An axis-aligned box, authored vertex by vertex so the TRIANGULATION is
/// ours: the top and bottom faces are split along the `lo -> hi` diagonal.
/// `Manifold::Cube` would place that diagonal itself, and where the diagonal
/// runs is what decides whether the post's edge grazes.
inline Manifold LadderBox(vec3 lo, vec3 hi) {
  MeshGL64 m;
  m.numProp = 3;
  const vec3 corner[8] = {{lo.x, lo.y, lo.z}, {hi.x, lo.y, lo.z},
                          {hi.x, hi.y, lo.z}, {lo.x, hi.y, lo.z},
                          {lo.x, lo.y, hi.z}, {hi.x, lo.y, hi.z},
                          {hi.x, hi.y, hi.z}, {lo.x, hi.y, hi.z}};
  for (const vec3& c : corner) {
    m.vertProperties.push_back(c.x);
    m.vertProperties.push_back(c.y);
    m.vertProperties.push_back(c.z);
  }
  // Outward-wound. The TOP pair (4,5,6)/(4,6,7) and the BOTTOM pair
  // (0,3,2)/(0,2,1) both split along the `y = x` diagonal through corners 0
  // and 2 (and 4 and 6), which is the halfedge the post's vertical edges land
  // on.
  const uint64_t tri[12][3] = {{4, 5, 6}, {4, 6, 7}, {0, 3, 2}, {0, 2, 1},
                               {0, 1, 5}, {0, 5, 4}, {1, 2, 6}, {1, 6, 5},
                               {2, 3, 7}, {2, 7, 6}, {3, 0, 4}, {3, 4, 7}};
  for (const auto& t : tri)
    for (const uint64_t v : t) m.triVerts.push_back(v);
  return Manifold(m);
}

/// One ladder case. Every coordinate is a dyadic multiple of `2^(E-6)` except
/// the rung TOP heights, which are the nextafter chain above `2^E`, so the
/// whole shape is exact in binary64 and the truth below is box arithmetic.
///
/// THE SHAPE. A square POST standing in the middle of `k` nested RUNG plates.
/// Rung `j` sits inside rung `j + 1` - wider footprint, lower bottom, and a
/// top that is higher by `spacing` ulps - so the solid the pose encloses is
/// exactly `post + rung[k-1]`, two boxes, and the 1-ulp structure is entirely
/// in the rung TOPS.
///
/// THE CONTAINMENT IS NOT STRICT ON THE CLUSTER ARM, AND THAT IS THE POINT.
/// `spacing == 0` makes every rung top the SAME height, so the tops are
/// exactly coplanar with nesting footprints - a doubled coplanar sheet in the
/// INPUT. Containment still holds, so `post + rung[k-1]` is still the truth
/// and the volume below is still right. But that arm fails an assertion at
/// every exponent by construction, which the note at the end of this section
/// explains. Do not read "nested" here as "no coincidence anywhere".
struct UlpLadderCase {
  std::string name;
  int exponent = 0;
  int rungs = 0;
  /// Rung separation in ULPS: 0 cluster, 1 ladder, 1<<20 resolved apart.
  int spacing = 1;
  /// `2^exponent`, the base rung height.
  double base = 0.0;
  /// One ulp there. At `exponent = 99` this is `2^47`, about `1.4e14` - an
  /// enormous ABSOLUTE distance for a merge to swallow, which is the reason
  /// [[enclosures-must-be-tested-at-scale-extremes]] exists.
  double ulp = 0.0;
  std::vector<double> height;
  /// The two horizontal columns the graze chains stand on: `(0, 0)` and
  /// `(u, u)`, both on every rung's top-face diagonal.
  double column[2] = {0.0, 0.0};
  vec3 postLo, postHi;
  vec3 rungLo, rungHi;  ///< the LAST rung, which is the one the truth needs.
  std::vector<PosePart> parts;
};

/// The exponents. `99` is the domain-edge arm: the shape's largest coordinate
/// is `2^100` exactly, the inclusive bound `RemoveOverlaps3D` declares.
inline constexpr int kLadderExponents[] = {0, 20, 60, 99};
/// Short and long. A 2-rung case cannot tell a chain from a cluster, and the
/// cascade a band causes grows with `k`, so both ends are carried.
inline constexpr int kLadderRungCounts[] = {3, 16};
/// The three rung separations, in ulps, and their arm names.
inline constexpr int kLadderSpacings[] = {0, 1, 1 << 20};
inline constexpr const char* kLadderArms[] = {"cluster", "chain", "apart"};

inline UlpLadderCase MakeUlpLadder(int exponent, int rungs, int spacingIndex) {
  UlpLadderCase c;
  c.name = std::string("ulpladder.") + kLadderArms[spacingIndex] + ".e" +
           std::to_string(exponent) + ".k" + std::to_string(rungs);
  c.exponent = exponent;
  c.rungs = rungs;
  c.spacing = kLadderSpacings[spacingIndex];
  const double H = std::ldexp(1.0, exponent);
  const double d = std::ldexp(1.0, exponent - 6);
  const double u = std::ldexp(1.0, exponent - 2);
  c.base = H;
  c.ulp = UlpAbove(H);
  c.height = LadderHeights(H, rungs, c.spacing);
  c.column[0] = 0.0;
  c.column[1] = u;
  c.postLo = vec3(0.0, 0.0, 0.5 * H);
  c.postHi = vec3(u, u, 2.0 * H);
  c.parts.push_back({LadderBox(c.postLo, c.postHi), false});
  for (int j = 0; j < rungs; ++j) {
    const double w = std::ldexp(1.0, exponent - 1) + (j + 1) * d;
    const vec3 lo(-w, -w, H - (j + 1) * d);
    const vec3 hi(w, w, c.height[j]);
    if (j + 1 == rungs) {
      c.rungLo = lo;
      c.rungHi = hi;
    }
    c.parts.push_back({LadderBox(lo, hi), false});
  }
  return c;
}

inline Pose UlpLadderPose(const UlpLadderCase& c) {
  return Pose{c.name, c.parts};
}

/// THE TRUTH, DERIVED INDEPENDENTLY - three boxes of arithmetic and no
/// boolean. Every rung is contained in the last one (strictly on the `chain`
/// and `apart` arms, and with coplanar tops on `cluster`), so the solid is
/// `post | lastRung`, and inclusion-exclusion on two axis-aligned boxes is
/// exact up to the rounding of three products. Running
/// `Manifold::BatchBoolean` over all `k + 1` parts (what `TruthSolid` would
/// do) would grade the operator against a boolean asked to union `k` sheets
/// one ulp apart, which is the very question under test.
inline double UlpLadderTruthVolume(const UlpLadderCase& c) {
  const auto boxVolume = [](vec3 lo, vec3 hi) {
    return (hi.x - lo.x) * (hi.y - lo.y) * (hi.z - lo.z);
  };
  const vec3 meetLo = linalg::max(c.postLo, c.rungLo);
  const vec3 meetHi = linalg::min(c.postHi, c.rungHi);
  return boxVolume(c.postLo, c.postHi) + boxVolume(c.rungLo, c.rungHi) -
         boxVolume(meetLo, meetHi);
}

/// The same solid as a `Manifold`, for a symmetric-difference reading. TWO
/// parts, so the boolean that builds it never sees the ladder.
inline Manifold UlpLadderTruthSolid(const UlpLadderCase& c) {
  return LadderBox(c.postLo, c.postHi) + LadderBox(c.rungLo, c.rungHi);
}

/// Every ladder case, in a fixed order: arm-major, then exponent, then rung
/// count. The list is a function of this file alone.
inline std::vector<UlpLadderCase> UlpLadderCases() {
  std::vector<UlpLadderCase> out;
  for (int s = 0; s < 3; ++s)
    for (const int e : kLadderExponents)
      for (const int k : kLadderRungCounts)
        out.push_back(MakeUlpLadder(e, k, s));
  return out;
}

// WHAT THE OPERATOR DOES WITH THE LADDER IS IN `test/b3_pose_ledger.txt`, as
// the `ulpladder` family, alongside the other six. The `UlpLadderPin` table
// that stood here until 2026-08-09 pinned `(name, resolved, numTri)` per case
// and is DELETED: the ledger carries `resolved` by name and the triangle count
// was the mesh-level quantity this whole change exists to remove. The two
// ladder tests keep the assertions that are RELATIONAL rather than pinned -
// "a failed assertion hands back the input, triangle for triangle" compares
// the output to its own input, so a retessellation of the input moves both
// sides together and the claim survives.
//
// THE CLUSTER ARM FAILS AN ASSERTION AT EVERY EXPONENT AND THE LEDGER RECORDS
// IT THAT WAY. Its `k` rung tops are EXACTLY coplanar and their footprints
// nest, which is a doubled coplanar sheet - not an accident of this fixture but
// a fact about the shape: `k` faces at one height all containing one point in
// their interiors necessarily overlap in positive area. It is a totality defect
// and it is in the same class the coplanar-contact family already carries.

}  // namespace b3pose
