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

#pragma once
#include <optional>
#include <utility>
#include <vector>

#include "boolean3.h"
#include "execution_impl.h"
#include "impl.h"

namespace manifold {

#ifdef MANIFOLD_DEBUG
/** @ingroup Private
 *
 * WHICH LISTS THE TWO PARITY ASSERTIONS FOUND ODD - the operator's own tally,
 * read out. `kSourceEdgeParity` and `kFacePairSegmentParity` are the sixth and
 * seventh of the ten (`boolean_result.cpp`, step 6): every list the assembler
 * pairs up must hold an even number of points, because a retained piece of an
 * edge or of a face-face segment has two ends.
 *
 * IT IS THE ASSERTIONS' OWN CONDITION, NOT A SECOND EVALUATION. The two
 * `DEBUG_ASSERT`s read `oddSourceEdges.empty()` and
 * `oddFacePairSegments.empty()` off this very object, so a readout that
 * disagreed with the assertion is not expressible: there is one loop, one
 * parity test and one place the odd entry is recorded. That is the whole
 * reason this is an out-parameter of the operator rather than a predicate a
 * test could call - a predicate would be a SECOND implementation, and the rule
 * this header states below (`SegmentEndpointFacePairs`,
 * `OnePointPerEdgeAndPlane`, `HasCoplanarOverlap`) is
 * that what gets exported is a READOUT OF A SHIPPED DECISION.
 *
 * WHY IT EXISTS. A change can make a source edge's point count even - which is
 * a real repair, because an odd list is a segment arriving with one end - and
 * move NO verdict, no volume and no ledger row. `52a9fe81` is exactly that: it
 * removes 42 odd source edges across 21 poses and adds nothing anywhere, and
 * the committed suite could not see it, so nothing red when it was reverted
 * ([[a-fixture-that-proves-something-must-be-committed]]). This is what the
 * suite reads instead.
 *
 * *** THE THREE STATES ARE IN THE TYPE, AND THAT IS THE 2026-08-14 REPAIR
 * (`cru-tally-blind`). ***
 *
 * A `std::vector` cannot carry three states, and the missing one was the
 * dangerous one. This readout used to be a pair of bare vectors, so
 * COMPUTED-AND-EMPTY and NEVER-COMPUTED were the same value - and the second
 * covered **192 of the 1,770 committed poses**, including 23 of the 47 where
 * the `|| buriedOutsideTheClip` term is load bearing. Both lanes that reported
 * that term as monotone ("42 removed, 0 added") were reading an instrument
 * that returned `{}` on half the population it was grading, and neither said
 * so. So:
 *
 *   - `ParityTally` is a `std::optional`. **`std::nullopt` means NOT
 *     COMPUTED** - the operator returned before the crossing set was counted.
 *   - A value that IS present means the count RAN. Its two lists may then be
 *     empty, and THAT is the clean answer.
 *   - A null `ParityTally*` means the caller never asked, which is the third
 *     state and lives in the pointer.
 *
 * `RemoveOverlaps3D` `reset()`s the object at ENTRY, so an early return leaves
 * NOT COMPUTED rather than a previous call's lists, and `emplace()`s it where
 * the count starts.
 *
 * *** WHAT THIS INSTRUMENT STILL CANNOT SEE - read this before quoting an
 * empty list as a clean answer. ***
 *
 *   - **NOT COMPUTED IS STILL A REACHABLE ANSWER, AND IN AN ASSERT BUILD IT IS
 *     THE COMMON ONE.** `DEBUG_ASSERT` throws, so under `MANIFOLD_DEBUG` +
 *     `MANIFOLD_ASSERT` an input that fails one of the FIVE EARLIER
 *     assertions - `kCoincidentSheet`, `kEdgeWalkArrives`, or any of the three
 *     inside `SelfTriplePoints` - leaves this function before step 6 and the
 *     tally reads `nullopt`. So does every input that returns earlier still: a
 *     non-`NoError` status, a coordinate outside the declared domain,
 *     cancellation, and the empty mesh. **The build that answers for those
 *     inputs is `MANIFOLD_DEBUG=ON` with `MANIFOLD_ASSERT=OFF`**, where
 *     nothing throws and the count below runs anyway.
 *   - **IT IS COMPUTED ON REQUEST, NOT ALWAYS.** Past a failed earlier
 *     assertion the count runs only when a caller passed a non-null
 *     `ParityTally*`. A `nullptr` caller pays nothing and learns nothing -
 *     which is the same trade the whole readout makes with release.
 *   - **IT COVERS TWO OF THE FIVE STEP-6 ASSERTIONS, NOT ALL FIVE.** The other
 *     three - whole-edge inclusion, face polygon slots and coincident-contact
 *     removal - are still evaluated ONLY when the earlier five held, and this
 *     object says nothing about them. Their blindness is the same shape and is
 *     NOT fixed here.
 *   - IT SAYS WHICH LISTS ARE ODD, NEVER BY HOW MUCH. A source edge carrying
 *     three retained points and one carrying one read identically here.
 *   - IT IS NOT COMPILED IN A RELEASE BUILD, AND THAT IS THE DESIGN - release
 *     trusts between layers and checks invariants in debug (owner,
 *     2026-08-07). The parameter does not exist there, so a release caller
 *     cannot ask for this and cannot be handed a stale or empty answer by
 *     mistake.
 *   - IT IS ABOUT THE CROSSING SET, NOT ABOUT THE EMITTED SURFACE. An even
 *     tally is a well-formedness fact about what the assembler was handed. It
 *     says nothing about volume, genus, components or the symmetric
 *     difference.
 *   - **A COUNT PAST A FAILED EARLIER ASSERTION IS A DIAGNOSTIC, NOT A
 *     VERDICT.** `consistent` is already false there, so the crossing set is
 *     dropped whole whatever these lists say. The lists are still WELL POSED -
 *     `i12`, `i03`, `delivery`, `triples` and `selfX` are all fully built by
 *     then, and the count is a structural fact about the data that exists -
 *     but it grades data an earlier stage already got wrong. An EVEN tally
 *     there certifies nothing about the answer, and an ODD one is not
 *     independent evidence of a second defect: it may be the first one's
 *     shadow. Dissect the raise before the list.
 *   - **THE EDGE LIST IS KEYED BY HALFEDGE, NOT BY EDGE, SO A DIFF CAN LIE IN
 *     BOTH DIRECTIONS AT ONCE.** An edge is recorded under whichever of its two
 *     halves the crossing list names. A change that flips which half is named,
 *     without touching the parity at all, therefore reads as one entry ADDED
 *     and one REMOVED in a set diff of two runs. Nothing here canonicalises it,
 *     and `pointsOnEdge` cannot: the two halves are separate keys in it. If a
 *     comparison shows a matched add/remove pair, check whether the two indices
 *     are `halfedge_` partners before calling it a regression.
 *
 * BOTH LISTS ARE SORTED, and that is a contract rather than an accident.
 * `pointsOnEdge` is a `std::unordered_map`, so the order entries are visited
 * in is a hash-bucket order that MOVES when the set of keys changes: two lanes
 * comparing two runs line by line read 24 poses moved where the answer was 21,
 * three of them with character-identical content (`8.815`). Sorting here means
 * a caller diffing two runs is comparing SETS whatever it does.
 */
struct ParityCounts {
  /// Source halfedge indices whose retained-point count, plus the inclusion of
  /// their two endpoints, is ODD. Sorted ascending. Note an edge is keyed by
  /// the halfedge the crossing list names, not by the canonical half.
  std::vector<int> oddSourceEdges;
  /// Face-pair segments carrying an odd number of retained points, as the
  /// `{face, face}` key the delivery uses. Sorted ascending.
  std::vector<std::pair<int, int>> oddFacePairSegments;
};

/// The three-state readout described above: `std::nullopt` is NOT COMPUTED, a
/// present `ParityCounts` is a count that RAN. Deliberately an alias rather
/// than a struct wrapping one optional - two independent optionals could
/// disagree about whether the count happened, and a one-field wrapper is a
/// second name for the same question.
using ParityTally = std::optional<ParityCounts>;

/** @ingroup Private
 *
 * HOW MANY FACES THE ASSEMBLY LEFT AS OPEN CHAINS - the count behind
 * `kFaceBagsCloseIntoCycles`, which is a bool.
 *
 * IT IS THE ASSERTION'S OWN LOOP, NOT A SECOND EVALUATION, and that is the
 * same rule `ParityTally` states above. `FaceBagsCloseIntoCycles` in
 * `boolean_result.cpp` already visits every face and compares the multiset of
 * its bag's start vertices against the multiset of its end vertices; asking
 * for this count only tells that one loop not to stop at its first failure.
 * The bool the assertion reads is `*count == 0` from the same pass, so a
 * readout that disagreed with the assertion is not expressible.
 *
 * WHY IT EXISTS. Eleven face bags were open on the one-axis cube pair when
 * that number was first measured, and today two are, and NOTHING COMMITTED
 * COULD READ EITHER - `openBag` is a local `bool` in the driver and
 * `FaceBagsCloseIntoCycles` is file-local, so every arm that moved the count
 * without moving the bool was graded by a lane's private probe and by nothing
 * afterwards ([[a-fixture-that-proves-something-must-be-committed]]). A
 * one-bit receipt cannot tell "eleven bags open" from "one bag open", and the
 * work between those two states is exactly the work this operator is doing.
 *
 * THE THREE STATES ARE IN THE TYPE, for the reason `ParityTally`'s header
 * gives at length: a bare `int` reset to 0 at entry reads NEVER ASSEMBLED and
 * CLEANLY ASSEMBLED identically, and that collapse is what `cru-tally-blind`
 * had to repair once already.
 *
 *   - `std::nullopt` means NO ASSEMBLY RAN. The operator returned before it -
 *     a non-`NoError` status, a coordinate outside the declared domain,
 *     cancellation, or the empty mesh.
 *   - A present value is the count from the FIRST `AssembleRetainedSurface`
 *     call, the one that graded the surface the operator wanted to publish.
 *   - A null pointer means the caller never asked.
 *
 * WHAT IT CANNOT SEE, and read this before quoting a zero.
 *
 *   - **A ZERO IS NOT A CORRECT SOLID.** It says every face's bag is a closed
 *     set of loops, which is the assembly's own well-formedness. It says
 *     nothing about volume, genus, components, or whether the right faces were
 *     retained. `resolved` and the ledger answer those.
 *   - **IT COUNTS FACES, NOT CHAINS.** One face whose bag falls into three
 *     open chains counts once, and so does one with a single unpaired end.
 *   - **THE ZERO-LENGTH PIECE IS COUNTED WITH THE REST.** A bag holding a
 *     piece whose two ends are one vertex fails the same face, because the
 *     multiset comparison cannot see it - that is the predicate's own first
 *     test, kept here rather than split out.
 *   - **IT IS THE FIRST ASSEMBLY, SO A DROPPED CROSSING SET READS 0
 *     HONESTLY.** When an earlier assertion already failed, the driver drops
 *     the crossings BEFORE assembling, so the surface this counts is the
 *     pass-through, whose bags are the input's own triangles. Read it beside
 *     `resolved`, never alone.
 *   - IT IS NOT COMPILED IN A RELEASE BUILD, and that is the design - release
 *     trusts between layers (owner, 2026-08-07). The parameter does not exist
 *     there, so a release caller cannot be handed a stale answer by mistake.
 *     The counting pass is Debug-only too: a null pointer leaves the shipped
 *     early-return at the first open face exactly as it is.
 */
using OpenFaceBagCount = std::optional<int>;

#endif

/** @ingroup Private
 *
 * Remove a mesh's overlap with itself: take one mesh whose sheets may pass
 * through each other and return one enclosing the same solid, with valid
 * topology.
 *
 * This is the operator's entry point. It is INTERNAL - there is no public
 * `Manifold` API for it yet, and the public cutover is a later chunk.
 *
 * DECLARED INPUT DOMAIN. Every input vertex coordinate must satisfy
 * `|x| <= 2^100`; NaN and infinity fail the same comparison. Input outside
 * the domain is REJECTED AT ENTRY, with `Error::InvalidConstruction` and an
 * empty result, and inside the domain the operator is total. Enforcement
 * tier: TESTS - `RemoveOverlaps3.AcceptsTheDomainEdge` and
 * `RemoveOverlaps3.RejectsOutsideTheDeclaredDomain`.
 *
 * `InvalidConstruction` is the narrowest existing code that does not make a
 * false claim (`NonFiniteVertex` would, about a perfectly finite 2^600 cube).
 * A distinct `Error::OutOfDeclaredDomain` is owed when this becomes public
 * API and a caller can read the code - today no consumer can tell them apart.
 *
 * DECLARED ARITHMETIC - IEEE-754 BINARY64, DEFAULT ENVIRONMENT, NO
 * REASSOCIATION. The operator decides STRUCTURE from exact signs and exact
 * zeros of binary64 expressions over the input's own coordinates, and
 * `Shadows` (`src/shared.h:121`) is a bit-equality. Correct rounding is
 * therefore the semantics here, not an accuracy preference. A build that lets
 * the compiler re-associate a sum, or that starts the process in a non-default
 * floating-point environment, is OUT OF CONTRACT and this operator promises
 * nothing under it. Named concretely, because a precondition nobody can aim a
 * test at is decoration: `-ffast-math` and MSVC `/fp:fast` are out of
 * contract.
 *
 * The library already states the ENVIRONMENT half for one header -
 * `src/b3_cap.h:55` requires "round-to-nearest-even, no flush-to-zero, no
 * denormals-are-zero, and no caller-installed directed rounding mode" - and
 * the build already appends `-ffp-contract=off`, `-fexcess-precision=standard`
 * and MSVC `/fp:precise` (`CMakeLists.txt:163,200-210`) for the targets it
 * owns. What was missing is the COMPILE-TIME half, at the scope of the whole
 * operator rather than of one header. This is that statement.
 *
 * MEASURED, so it is not a precaution. On this tree, Clang 18 at
 * `-O2 -ffast-math -ffp-contract=off` re-associates `LinesCoplanar`
 * (`src/boolean_result.cpp`) and costs it the endpoint-order invariance its
 * comment derives: over 200,000 random quadruples the source-edge swap loses
 * the value on 79790 and flips the exact-zero verdict on 4455, the
 * face-halfedge swap on 93890 and 5971. GCC 13.3 at the same flags moves 0 of
 * 200,000 - a fact about one compiler's passes, not a guarantee. A real
 * Release configured with `CMAKE_CXX_FLAGS=-ffast-math` fails
 * `RemoveOverlaps3.TheCoplanarityZeroDoesNotMoveWithTheEndpointOrder` 0/1 and
 * then SEGFAULTS 7 tests into 116, where the same Clang without that flag runs
 * the binary to completion. `-ffast-math` also links `crtfastmath` and starts
 * the process with FTZ and DAZ set in MXCSR on BOTH compilers, which breaks
 * `b3_cap.h`'s environment precondition on its own.
 *
 * WHY NOT A BUILD FLAG - `-fno-associative-math` was measured and REJECTED. It
 * does repair the reassociation: the same Clang probe then moves 0 of 200,000.
 * But `MANIFOLD_FLAGS` reaches the test binaries too, so under
 * `-ffast-math -fno-associative-math` the known-answer test above PASSES 1/1
 * while the operator still segfaults at the same test with FTZ and DAZ still
 * set. It buys one third of this precondition and spends the only live
 * detector for the rest of it. A partial guard that silences its own detector
 * is worse than a stated contract.
 *
 * Enforcement tier: DOCUMENTED LIFECYCLE CONTRACT + REVIEW, with TESTS as the
 * detection net - the known-answer test named above, which is the same shape
 * `src/b3_cap.h:74` uses for its precondition. A precondition with a live
 * detector is worth more than one without, so that test is load bearing for
 * this paragraph and not just for the expression it pins.
 *
 * PROGRESS ACCOUNTING. This entry point uses `ctx` for CANCELLATION ONLY and
 * publishes NO phases. `kPhasesPerBoolean` counts the `phase()` sites of one
 * `Boolean3::Result`, and `totalPhases` is sized from a count of BOOLEANS
 * (`src/manifold.cpp:199`), so crediting `donePhases` from here would report
 * progress against a denominator that does not include this call. Nothing in
 * `Boolean3::Result` needed changing for a second entry point in its file:
 * `PhaseBalance` is a local of that function and its
 * `DEBUG_ASSERT(published == kPhasesPerBoolean)` cannot see anything outside
 * it, and `execution_impl.h`'s constant is already documented as Result's
 * count rather than the file's.
 *
 * A future public entry that wants progress adds its own `kPhasesPer...`
 * constant and sizes `totalPhases` with it - the route `execution_impl.h:75`
 * already describes for non-Boolean ops. Enforcement tier: TESTS -
 * `RemoveOverlaps3.PublishesNoPhases` (which would go red the moment a phase
 * site appeared here without a denominator) and
 * `RemoveOverlaps3.HonoursCancellation` (so "publishes nothing" cannot be
 * satisfied by ignoring `ctx`).
 *
 * THE POSTCONDITION A CALLER CAN CHECK - `resolved`. There are TWO successful
 * outcomes and `Error::NoError` cannot tell them apart, because both return a
 * valid closed 2-manifold complex:
 *
 *   - `*resolved == true`: the operator DID THE WORK. The result encloses the
 *     input's `{w >= 1}` solid with the overlap removed.
 *   - `*resolved == false`: AT LEAST ONE ASSERTION FAILED, so the operator
 *     handed back the INPUT's own solid, retriangulated. Where the one-part
 *     fuse below changed the input, that is the FUSED input's solid: the same
 *     `{w >= 1}`, without the exactly coincident opposed faces it removed,
 *     and renumbered. That is the right
 *     answer for a mesh with no self-overlap and the WRONG one for a mesh with
 *     one - the overlap is still in it. It also covers every non-`NoError`
 *     return, where nothing was resolved either.
 *
 *     Read it as a FAILURE REPORT, not as a decision. The operator does not
 *     choose to sit one out: some internal fact it asserted did not hold, and
 *     the input's own solid is what it can still emit safely. Every false
 *     receipt names a defect that is ours to find.
 *
 * FIRST, THE ONE-PART FUSES (`FusePartialOpposedSheets` and
 * `FuseExactOpposedSheets`, below and in `boolean_result.cpp`). Faces of one
 * part lying in one plane, facing opposite ways and overlapping in part of
 * each, are cut until the overlap is faces on one position triple each, and
 * fused. Then faces of one part on the same three positions, as many facing
 * each way, are removed and the hole is closed, repeated until nothing
 * fuses. Where nothing fuses, both routes below take `in` itself.
 * Where something does, they take the fused mesh and count ITS parts. An
 * input every face of which fuses becomes the empty mesh and the receipt is
 * `true`.
 *
 * TWO ROUTES, BY PART COUNT. An input of one or two parts (`SelfMoveParts`)
 * takes the one-pass operator. An input of three or more takes the JOIN
 * (`JoinParts`, `boolean_result.cpp`): each part is resolved alone by that
 * same pass, at the levels the composition needs and also reversed for its
 * inward levels, and upstream's booleans compose the answers. There the
 * receipt is the AND of every pass's receipt and of every boolean returning
 * `NoError`. Nothing in the operator catches a failed assertion: with
 * assertions on it raises out of the call. Without them a failing pass
 * republishes its part's own input mesh and the join composes that, so a
 * false receipt on this route means the published surface is upstream's
 * boolean of the parts' answers with that part unresolved - NOT the answer,
 * and not the input's own solid either. The debug
 * readouts `tally` and `openBags` are about one pass's crossing set and read
 * NOT COMPUTED on this route.
 *
 * THE FIRST HALF OF THAT PROMISE IS CHECKED AGAINST THE OUTPUT ITSELF, and it
 * was a promise nothing checked until 2026-08-09: four committed poses
 * published `true` with two coincident sheets still in the emitted surface,
 * where volume, symmetric difference, `IsManifold` and `Is2Manifold` are all
 * exactly right. `kOutputDoubledSheet`, the tenth assertion, asks
 * `HasCoplanarOverlap` of the surface at the publish point and raises when the
 * answer is yes. It is a `DEBUG_ASSERT`, so it is INERT unless a build sets
 * `MANIFOLD_DEBUG` and `MANIFOLD_ASSERT` (`CMakeLists.txt:41`), and a release
 * caller's receipt keeps exactly the shape and meaning described above.
 *
 * WHY THIS EXISTS. Every public predicate reads the same on both outcomes:
 * `status_` is `NoError`, `IsManifold()` and `Is2Manifold()` are true, and on
 * two COINCIDENT cubes even `IsSelfIntersecting()` reads false while the
 * volume is 16 for a solid whose volume is 8. A caller had no way at all to
 * tell a failed assertion from a success, and under
 * [[failure-is-a-counterexample]] a silent failure is not a lawful outcome.
 * The receipt does not reject any input and does not add an `Error` code for
 * something that is not an error. It makes the operator SAY which of the two
 * things it did.
 *
 * Passing `nullptr` (the default) is legal and means the caller does not want
 * the receipt - the same shape every other out-parameter in this tree has.
 * Enforcement tier: DOCUMENTED LIFECYCLE CONTRACT + REVIEW for "check it";
 * TESTS for the value itself (`RemoveOverlaps3.ADeclineIsVisibleToTheCaller`,
 * which is the permanent form of the attack's surface 3). That test name keeps
 * the old word on purpose: a name is an ADDRESS, and renaming one to follow a
 * vocabulary change costs every reference that already points at it.
 *
 * WHY AN OUT-PARAMETER AND NOT A RESULT TYPE. The tree used to carry a shared
 * success-or-gate return, `b3util::GatedBuildResult` in
 * `src/b3_gated_build_result.h`, deleted with the b3 subsystem on 2026-08-07.
 * This entry point deliberately did not use it: that template names its
 * constructing class as a template parameter, so a result owned by a free
 * function could not use it, and it was the wrong shape anyway - a failed
 * assertion here still publishes a payload, so there is no gate arm without
 * one. Both
 * reasons outlive the template. Do not reintroduce one for this signature
 * without answering them.
 *
 * @param in The mesh to regularize. Not required to be free of
 * self-intersection; required to be a valid halfedge complex.
 * @param ctx Cancellation context, or null.
 * @param resolved Out: true only when the overlap was actually removed. May
 * be null.
 * @param tally Out (DEBUG BUILDS ONLY, see `ParityTally`): which source edges
 * and which face-pair segments carried an ODD number of retained points, or
 * `std::nullopt` if the count never ran. `reset()` at entry, so a reused
 * object never reports a previous call. May be null, and a null one also turns
 * the count OFF past a failed earlier assertion.
 * @param openBags Out (DEBUG BUILDS ONLY, see `OpenFaceBagCount`): how many
 * faces the first assembly left as open chains, or `std::nullopt` if no
 * assembly ran. `reset()` at entry, so a reused object never reports a
 * previous call. May be null, and a null one also turns the counting pass OFF
 * so the shipped early-return stands.
 */
Manifold::Impl RemoveOverlaps3D(const Manifold::Impl& in,
                                ExecutionContext::Impl* ctx = nullptr,
                                bool* resolved = nullptr
#ifdef MANIFOLD_DEBUG
                                ,
                                ParityTally* tally = nullptr,
                                OpenFaceBagCount* openBags = nullptr
#endif
);

/** @ingroup Private
 *
 * PROTOTYPE. The same solid as `RemoveOverlaps3D`, by one 2D sweep per input
 * plane (`overlap_per_plane.cpp`). It snaps within `in.epsilon_` and keeps
 * positions only. Always returns. Where the planes' answers do not join into a
 * closed mesh, `*resolved` is false and the result is empty with status
 * NotManifold.
 */
Manifold::Impl RemoveOverlapsPerPlane(const Manifold::Impl& in,
                                      ExecutionContext::Impl* ctx = nullptr,
                                      bool* resolved = nullptr);

/** @ingroup Private
 *
 * THE ONE-PART FUSE that `RemoveOverlaps3D` runs before everything else
 * (`boolean_result.cpp` has the contract): faces of one part of `parts` on the
 * same three positions, as many facing each way, removed and the hole closed.
 * `std::nullopt` wherever it leaves the input as it is: nothing to fuse, or a
 * case its contract leaves alone. Declared for its tests.
 */
std::optional<Manifold::Impl> FuseExactOpposedSheets(const Manifold::Impl& in,
                                                     const SelfParts& parts);

/** @ingroup Private
 *
 * THE ONE-PART PARTIAL FUSE that `RemoveOverlaps3D` runs in front of
 * `FuseExactOpposedSheets` (`boolean_result.cpp` has the contract): faces of
 * one part of `parts` lying in one plane, facing opposite ways and
 * overlapping in part of each, cut at each other's corners and edge crossings
 * until the overlap is faces on one position triple each, then fused.
 * `std::nullopt` wherever it leaves the input as it is.
 */
std::optional<Manifold::Impl> FusePartialOpposedSheets(
    const Manifold::Impl& in, const SelfParts& parts,
    ExecutionContext::Impl* ctx = nullptr);

/** @ingroup Private
 *
 * THE ONE-PASS OPERATOR ASKED FOR `{w >= level}` instead of `{w >= 1}`. It is
 * the pass `RemoveOverlaps3D` runs on an input of one or two parts, with every
 * site that encodes the threshold reading `level` (the list is at `Include`,
 * `shared.h`), and at `level == 1` it is that pass exactly. It does not split
 * the input into parts: the join route in `RemoveOverlaps3D` asks it of one
 * part at a time, and of that part reversed, for the levels its composition
 * needs.
 *
 * IT DOES NOT RUN THE ONE-PART FUSES, and that is deliberate. So it is
 * `RemoveOverlaps3D` at `level == 1` only on an input where neither fuse finds
 * anything. On an input with an opposed coplanar overlap in one part it
 * answers the UNFUSED input, and can fail an assertion where
 * `RemoveOverlaps3D` resolves. The non-avoidance controls of the fuse
 * (`ExactOpposedFuse.*`) read it as "the operator without the step" and check
 * that it still is one.
 *
 * Same input domain, receipt contract and totality as `RemoveOverlaps3D`.
 * `level` must be at least 1 (`{w >= 0}` is not bounded).
 */
Manifold::Impl RemoveOverlaps3DAtLevel(const Manifold::Impl& in, int level,
                                       ExecutionContext::Impl* ctx = nullptr,
                                       bool* resolved = nullptr);

/** @ingroup Private
 *
 * WHICH FACE PAIRS the crossing of source halfedge `edge` with face `face`
 * bounds a retained piece of - the operator's per-row delivery decision, on
 * its own. It is the two-face rule (`AppendTwoFaceDelivery`): the pierced face
 * paired with each of the source edge's two faces. Under the per-part move
 * every record is a pierce of the moved face's interior, so that is the whole
 * answer. (A graze delivery used to answer differently where a crossing lay
 * exactly on an edge of the face it pierces; `cru-claude-landmove` deleted it
 * with the input-coordinate stratum it read.)
 *
 * IT IS DECLARED HERE RATHER THAN LEFT FILE-LOCAL because the decision is only
 * visible through the emitted solid otherwise. It calls the same function the
 * shipped path calls per row, so what is exported is a READOUT of a shipped
 * decision, not a test oracle.
 *
 * The answer depends on nothing but the row's `{halfedge, face}` key, so no
 * retention information is needed and none is taken. The order of the
 * returned pairs is the order they are delivered in.
 *
 * @param in The mesh. `faceNormal_` must be current.
 * @param edge A halfedge index of `in`.
 * @param face A face index of `in` that `edge` crosses.
 */
std::vector<std::pair<int, int>> SegmentEndpointFacePairs(
    const Manifold::Impl& in, int edge, int face);

/** @ingroup Private
 *
 * WHICH SIDE OF FACE `h`'s PLANE A CROSSING RECORD'S POINT IS ON, as the
 * triple-point scan in `SelfTriplePoints` asks it: `-1`, `0` (on the plane) or
 * `+1`, and `decided` false where the record's own bracket is degenerate.
 *
 * IT IS DECLARED HERE RATHER THAN LEFT FILE-LOCAL for the reason
 * `SegmentEndpointFacePairs` and `PlaneTripleDet` give: the side answer moves
 * no committed pose where it was repaired, so with the function file-local the
 * only test that could exist is a copy of it. This calls the same function
 * the scan calls, so what is exported is a READOUT of a shipped decision.
 *
 * @param in The mesh.
 * @param selfX `SelfIntersect12`'s records of `in` (sorted, as produced).
 * @param record An index into `selfX.p1q2`.
 * @param h A face index of `in`.
 * @param decided Out: whether the answer is decided.
 */
int SelfCrossingSide(const Manifold::Impl& in, const Intersections& selfX,
                     size_t record, int h, bool* decided = nullptr);

/** @ingroup Private
 *
 * THE PLANE-TRIPLE DETERMINANT `det(a, b, c)`, IN ONE SPELLING - the sign that
 * decides whether three face planes meet in a point, evaluated by a rule that
 * is a function of the three normals AS A SET.
 *
 * `SelfTriplePoints` asks that question three times - the candidate scan, the
 * position it then divides by, and the winding walk's step - and before this
 * existed it asked in three different spellings, which disagree about zero in
 * binary64. See the definition for both witnesses by value.
 *
 * IT IS DECLARED HERE RATHER THAN LEFT FILE-LOCAL again in this
 * header, and for the same reason as `SegmentEndpointFacePairs` and
 * `OnePointPerEdgeAndPlane`: the repair moves NO
 * committed pose - the ledger is byte-identical through it - so with the
 * function file-local the only test that could exist is a copy of it in the
 * test file, which passes whether or not `src/` contains the repair at all.
 * That is measured, not feared: `cru-sweep-gate` removed the entire source
 * repair and the committed test caught it 0/1. THE TEST THIS HEADER'S OWN RULE
 * DEMANDS IT PASS - THIS IS THE SAME FUNCTION THE SHIPPED PATH CALLS, at three
 * sites in `SelfTriplePoints`, so what is exported is a READOUT of a shipped
 * decision rather than a test oracle living in `src/`.
 *
 * NOT EXACT, AND WELL-DEFINED IS ALL IT CLAIMS. Every relabeling of the three
 * arguments gives one magnitude and the caller's own parity sign, so the three
 * sites cannot disagree with each other. Two coincident normals still do not
 * always read zero, and a mirror can still move the value - both are named at
 * the definition.
 *
 * @param a,b,c Three plane normals. Nothing requires them normalized.
 */
double PlaneTripleDet(const vec3& a, const vec3& b, const vec3& c);

/** @ingroup Private
 *
 * WHICH FACINGS COUNT AS A DOUBLED SHEET, for `HasCoplanarOverlap` below.
 *
 * FACING IS NOT PART OF THE QUESTION, IT IS PART OF THE ANSWER, and writing it
 * into the question is what hid `cop.flip.out.{z,x,y,zm}` for a month. Two
 * faces are a DOUBLED SHEET when they lie in the same UNORIENTED plane and
 * their interiors overlap in positive area; what their facings decide is how
 * many fragments survive over that region, not whether the region is doubled:
 *
 *   - SAME facing - the winding jumps by 2 across the region, so at most ONE of
 *     the two may survive.
 *   - OPPOSITE facing - the jump is 0, so if those two are the whole cover the
 *     region is not on the boundary of `{w >= 1}` at all and NEITHER survives.
 *
 * Both are "must not both survive", which is why the shipped consumer asks
 * `kEither`. There is NO DEFAULT: every call says which of the two questions it
 * is asking, because the one that was implicit is the one that went unasked.
 */
enum class SheetFacing {
  /// `dot(nF, nG) > 0`. What the predicate asked before the parameter existed,
  /// and what the pinned same-facing fixtures still ask.
  kSame,
  /// `dot(nF, nG) < 0`. The half that could not be written down before, and the
  /// one `cop.flip.out.*` live in.
  kOpposite,
  /// Either sign - the general doubled-sheet question, and the one the tenth
  /// assertion asks of the surface the operator is about to publish.
  kEither,
};

/** @ingroup Private
 *
 * DOES THIS MESH CARRY A DOUBLED SHEET? Two nondegenerate faces that lie in one
 * plane with the facing the caller asks for, whose interiors overlap in a set
 * of positive area. Two bit-identical triangles are only the special case
 * `CoincidentSheetGroups` (file-local to `boolean_result.cpp`) already covers,
 * by partitioning the source faces rather than answering a bare bit. It named
 * the deleted `HasCoincidentSheet` until 2026-08-25; the function went when the
 * partition replaced it and this sentence was not swept with it.
 *
 * ITS SHIPPED CONSUMER IS `kOutputDoubledSheet`, the tenth assertion, at
 * `RemoveOverlaps3D`'s publish point - the operator asking its own question of
 * its own output. That consumer is why this is declared here at all, and it is
 * the same test `SegmentEndpointFacePairs` below has to pass: THIS IS THE SAME
 * FUNCTION THE SHIPPED PATH CALLS, so what is exported is a READOUT of a
 * shipped decision rather than a test oracle living in `src/`. It failed that
 * test on 2026-08-09 and was moved out to `test/b3_remove_overlaps3_test.cpp`
 * for exactly that reason (`6577ebd8`, net shipped mechanism delta -3); the
 * owner's ruling the same day created the consumer, so it came back with it.
 * SAY WHICH BUILD: the assertion is a `DEBUG_ASSERT`, so the shipped call is
 * live only under `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` and compiles out
 * everywhere else. `kSame` has no shipped consumer - it is asked by the tests
 * that established the class, and it is here because the alternative is a
 * second copy of the predicate. `kOpposite` has one, in every build: the
 * one-part partial fuse at the start of `RemoveOverlaps3D` nominates with it
 * through `CoplanarOverlapPairs` below.
 *
 * NOT EXACT, AND THE LIMIT IS MEASURED IN BOTH DIRECTIONS. The QUESTION is a
 * structural fact about a mesh's own coordinates; every evaluation that answers
 * it is binary64 and rounds. A FALSE POSITIVE exists on two valid tetrahedra
 * with coordinates below `2^28` and a FALSE NEGATIVE on a literal coincident
 * stack at corners near `2^25` - both are fixtures in
 * `b3_remove_overlaps3_test` (`ADoubledSheetIsDetectedOnAPairThatIsNotCoplanar`
 * and `ADoubledSheetIsMissedOnACoincidentStack`), quoted at their own sites.
 * THE REPAIR IS NOT WIDER ARITHMETIC - it is banned in every shipped path here
 * - so what is delivered is a NAMED LIMIT. A caller needing certainty asks a
 * different question that binary64 decides (bit-identical positions) or grades
 * the answer as a certified bound.
 *
 * BROADPHASE IS `Collider::SelfCollisions` over face boxes - the owner's gate,
 * and the same call `Impl::IsSelfIntersecting` makes. It is COMPLETE for this
 * question: two triangles overlapping in positive area have overlapping
 * bounding boxes.
 *
 * @param in Any mesh. `faceNormal_` is NOT read - the normals come from the
 * corners.
 * @param facing Which halves of the question to answer.
 */
bool HasCoplanarOverlap(const Manifold::Impl& in, SheetFacing facing);

/** @ingroup Private
 *
 * THE PAIRS BEHIND `HasCoplanarOverlap`: every pair of faces it would answer
 * yes for, each once as `(t0, t1)` with `t0 < t1`, sorted. The same traversal
 * and the same per-pair test (`CoplanarFacePairRelation`, `kInteriorsOverlap`),
 * so the two cannot disagree about what a doubled sheet is. With `onePart`,
 * only pairs whose faces are in one part of it (the rank of each face's first
 * corner), and the per-pair test is not asked of the others. `firstOnly`
 * stops at the first pair, which is `HasCoplanarOverlap`'s early exit.
 *
 * ITS SECOND CALLER is the one-part partial fuse at the start of
 * `RemoveOverlaps3D` (`FusePartialOpposedSheets`, `boolean_result.cpp`),
 * which asks `kOpposite` on every call. That makes the traversal a RELEASE
 * cost there, where `HasCoplanarOverlap` itself is reached only through a
 * `DEBUG_ASSERT`. Same named limit as above: binary64, wrong in both
 * directions with a fixture each.
 */
std::vector<std::pair<int, int>> CoplanarOverlapPairs(
    const Manifold::Impl& in, SheetFacing facing,
    const SelfParts* onePart = nullptr, bool firstOnly = false);

/** @ingroup Private
 *
 * ONE TRANSVERSE EDGE, ONE PLANE, ONE POINT - the operator's canonical
 * construction path for a crossing point, applied to the crossing list.
 *
 * A line meets a plane in EXACTLY ONE point unless it is parallel to it, so
 * one source edge transverse to a plane pierces every face of the mesh lying
 * in that plane at the SAME point. `Kernel12` does not deliver that: it builds
 * the point from the PIERCED FACE'S OWN boundary events, so two coplanar faces
 * can commit values one ulp apart. This rewrites every such record to one
 * canonical value. See the definition for the measurement and the theorem.
 *
 * IT IS DECLARED HERE RATHER THAN LEFT FILE-LOCAL for the same reason as
 * `SegmentEndpointFacePairs`: on today's committed poses it moves 4 positions
 * in 2 poses whose receipt is already false for an unrelated failed assertion,
 * so it changes no emitted solid and a test cannot otherwise tell it from its
 * absence. It is the same function the shipped path calls, not a second
 * implementation.
 *
 * THE CLASSES ARE PUBLISHED, NOT DISCARDED. The pass forms them to pick a
 * canonical position; the survivor order at a coincident stack
 * (`SURVIVOR-CHOICE-DESIGN.md` 2.1) needs the SAME relation to know which
 * tied crossings are one stack, and re-spelling a union-find is how one
 * decision becomes two. `planeClass[k]` is an opaque LABEL, equal for two
 * records exactly when this pass put them in one class of size two or more,
 * and `-1` for a record in no such class. It is a label and not an index: a
 * later filter may drop the record the label is named after, and the
 * surviving members still compare equal.
 *
 * @param in The mesh. `faceNormal_` must be current.
 * @param selfX `SelfIntersect12(in)` for the SAME mesh, sorted by source
 * halfedge as that function returns it.
 * @param planeClass Optional out: one label per record of the RETURNED list,
 * as above. Untouched when null.
 */
Intersections OnePointPerEdgeAndPlane(const Manifold::Impl& in,
                                      Intersections selfX,
                                      std::vector<int>* planeClass = nullptr);

}  // namespace manifold
