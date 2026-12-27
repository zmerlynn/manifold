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

// THE PRE-CLEANUP BAR, MEASURED OVER ALL SEVEN POSE FAMILIES.
//
// WHY THIS FILE EXISTS. The owner's finish line, stated 2026-08-07: "100%
// passing through the operator, and structurally correct so it could be
// consumed downstream, WITHOUT CLEANUP PASSES ... I consider needing to add a
// repair pass as evidence that a previous layer didn't do its job." The
// operator's tail calls `outR.RemoveDegenerates(nSourceVert)`
// (`src/boolean_result.cpp`; upstream #1790 replaced `SimplifyTopology` with
// it, and `Boolean3::Result` makes the same call), which does two different
// jobs:
//
//   REPAIR     - `CleanupTopology` = `SplitPinchedVerts`, `DedupeEdges`:
//                mending a BROKEN complex. Needing this is the defect the
//                owner objects to.
//   DECIMATION - collapsing edges shorter than `epsilon_`,
//                `SwapDegenerateEdges`, collapsing colinear edges: removing
//                REDUNDANCY from an already correct complex. That is
//                `Simplify`'s job and wanting it is NOT a defect (owner
//                correction, same day: "When did I say it needed to be minimal?
//                We have a decimator").
//
// So the bar is `IsManifold` && `Is2Manifold` && the right volume on the
// complex the operator hands to the cleanup. IT IS NOT BYTE-IDENTITY with the
// cleanup on, and IT IS NOT MINIMALITY - a triangle count that drops under
// decimation is expected and fine. This file grades exactly that bar, over
// every pose each family currently counts as RESOLVED, and pins the answer.
//
// BEFORE THIS FILE THE BAR HAD BEEN READ ON SIXTEEN POSES OF 1,208, by
// `cru-chord-not-step` on 2026-08-07, through a scratch `CNS_NOSIMPLIFY` block
// edited into `src/boolean_result.cpp` and REMOVED BEFORE THAT LANE'S COMMITS.
// A measurement whose harness dies with the worktree is one we pay for twice
// ([[a-fixture-that-proves-something-must-be-committed]]), which is why the
// mechanism below is committed rather than scratch.
//
// HOW THE PRE-CLEANUP COMPLEX IS OBTAINED, AND WHY NOT BY EDITING THE OPERATOR.
// This is TEST-SIDE ONLY: no operator source is touched, so nothing here can
// change what ships. The executable defines `Manifold::Impl::RemoveDegenerates`
// itself, which the dynamic linker binds ahead of the copy in `libmanifold`
// (ordinary ELF symbol interposition - the library's own calls go through the
// PLT, verified at the ELF level). The definition SNAPSHOTS `*this` on entry
// and then forwards to the library's real function via
// `dlsym(RTLD_NEXT, ...)`, so:
//
//   - the operator runs COMPLETELY UNCHANGED. `resolved`, the final triangle
//     count and the emitted solid are bit-for-bit what `RemoveOverlaps3D`
//     produces in any other binary. `TheSevenFamiliesAreUnmovedByTheHook`
//     proves that against the committed digests rather than asserting it.
//   - the snapshot is the exact complex the tail hands to the cleanup.
//
// Reading it at the cleanup's entry rather than at the publish point differs
// from `cru-chord-not-step`'s reading only by `RemoveUnreferencedVerts`,
// `CalculateBBox`, `SortGeometry` and `IncrementMeshIDs`, none of which can
// change `IsManifold`, `Is2Manifold` or the volume - and it cannot hang or
// crash on an invalid complex, which the publish-point route can.
//
// ENFORCEMENT TIER: TESTS. The hook is falsifiable by construction - a run
// where it never fired, or where `dlsym` did not find the real function, FAILS
// (`ThePreCleanupHookIsLive`) instead of reporting a vacuous "everything
// passes". A harness that cannot go red is not a measurement.
//
// PORTABILITY. The interposition is glibc/ELF and needs `libmanifold` built
// shared, which is this project's default (`BUILD_SHARED_LIBS` is ON,
// `CMakeLists.txt`). Under a static link the hook cannot find the real
// function, and `ThePreCleanupHookIsLive` says so out loud rather than letting
// the other tests report nonsense.

#include <dlfcn.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_exact_cells.h"
#include "b3_pose_families.h"
#include "b3_pose_ledger.h"
#include "b3_sample_poses.h"
#include "b3_shared_position_poses.h"
#include "gtest/gtest.h"

namespace {

using manifold::Manifold;
using Impl = Manifold::Impl;

/// The interposer's state. One process-wide instance, armed only around the
/// single `RemoveOverlaps3D` call it is measuring - the truth oracle
/// (`b3pose::TruthSolid`) runs `Manifold::BatchBoolean`, which reaches the
/// same cleanup, and grading a truth built without it would be measuring the
/// two-operand boolean instead of us.
struct HookState {
  bool armed = false;
  /// While armed, do not run the real cleanup at all. This is the reading
  /// `cru-chord-not-step` took on sixteen poses, and the operator's own return
  /// value is then the raw surface.
  bool skip = false;
  int calls = 0;
  bool realResolved = false;
  bool realLookupTried = false;
  Impl snapshot;
};

HookState& Hook() {
  static HookState state;
  return state;
}

using RealFn = void (*)(Impl*, int);

/// The library's own `RemoveDegenerates`, found past this executable.
RealFn RealRemoveDegenerates() {
  HookState& state = Hook();
  static RealFn fn = reinterpret_cast<RealFn>(
      dlsym(RTLD_NEXT, "_ZN8manifold8Manifold4Impl17RemoveDegeneratesEi"));
  state.realLookupTried = true;
  state.realResolved = fn != nullptr;
  return fn;
}

}  // namespace

namespace manifold {

// THE INTERPOSED DEFINITION. Declared by `src/impl.h`; defined here so this
// executable's copy binds ahead of the library's. Every call in the process
// lands here, which is why `armed` is scoped as tightly as it is.
void Manifold::Impl::RemoveDegenerates(int firstNewVert) {
  HookState& state = Hook();
  if (state.armed) {
    state.snapshot = *this;
    ++state.calls;
    if (state.skip) {
      // THE ONE LINE OF THE REAL FUNCTION THAT IS NOT CLEANUP, KEPT. Its last
      // statement is `CalculateVertNormals()` (`RemoveDegenerates` in
      // `src/edge_op.cpp`, as it was in `SimplifyTopology`), which is
      // neither repair nor decimation - it is the bookkeeping the tail owes,
      // and `vertNormal_` is the symbolic perturbation term every `Shadow01`
      // reads off the FACE side of a winding query. Skipping it hands the rest
      // of the tail a surface with no normals at all, and the material
      // check's `Impl::PointWinding` then indexes an empty vector and
      // raises `std::out_of_range` - a memory-safety failure reported as a
      // family bar, on 1,657 poses, from an artifact of this hook's
      // granularity rather than from anything the operator did.
      CalculateVertNormals();
      return;
    }
  }
  const RealFn real = RealRemoveDegenerates();
  if (real == nullptr) return;
  real(this, firstNewVert);
}

}  // namespace manifold

namespace {

/// THE BAR, for one surface. The three booleans are exactly what the owner's
/// finish line asks for and nothing else - no triangle count, no byte
/// comparison, no minimality.
struct BarReading {
  /// How many times the tail reached the cleanup. The operator assembles the
  /// retained surface a SECOND time when it declines its own answer at step
  /// (7), so this is also how a decline is visible from here.
  int assemblies = 0;
  bool resolvedHere = false;
  bool isManifold = false;
  bool is2Manifold = false;
  bool volumeOk = false;
  double volume = 0.0;
  int numTri = 0;
  /// THE BAR: the surface is a valid complex and encloses the right solid.
  /// `assemblies >= 1` is in it so a run where the hook never fired cannot
  /// score as a pass on an empty mesh - `IsManifold` and `Is2Manifold` are
  /// both true of nothing.
  bool MeetsBar() const {
    return assemblies >= 1 && isManifold && is2Manifold && volumeOk;
  }
};

/// One pose, read TWO ways, because they answer two different questions.
///
///   `captured` - the complex the operator HANDS to the cleanup. This is THE
///     BAR: is the surface we emit valid before anything tidies it?
///   `skipped`  - what the operator PUBLISHES when the cleanup does nothing.
///     IT WAS STRICTLY STRONGER while step (7) existed: the operator inspected
///     its own answer with `HasCoplanarOverlap` (which is not in `src/` at all
///     any more - it went test-side, to `b3_remove_overlaps3_test.cpp`, on
///     2026-08-09) and DECLINED a surface it did
///     not like, so this reading also failed when a pose only resolved BECAUSE
///     the cleanup ran. `cru-cleanup-dependency` deleted that arm on
///     2026-08-08 and nothing else reads the emitted surface back, so the two
///     readings now differ only where the cleanup changes what is published.
///     The pin below - no pose resolves only because the cleanup ran - is
///     therefore about the operator alone, which is what makes its emptiness
///     the owner's finish line rather than a formality.
struct PreCleanupRecord {
  std::string name;
  bool resolved = false;
  /// The raise's own text where the operator RAISED instead of returning - see
  /// `b3pose::PoseRecord::raisedAt`. `resolved` is false either way, so the
  /// ledger row this record produces is IDENTICAL in both configurations: a
  /// `fail` row is one word and nothing else in it is written. What is
  /// unmeasured here is the pre-cleanup BAR, which needs a surface handed to
  /// the cleanup, and a raise means the tail was never reached.
  std::string raisedAt;
  bool Raised() const { return !raisedAt.empty(); }
  /// THE SAME, FOR READING TWO, and it is new on 2026-08-09 because reading
  /// two can now raise where reading one did not. `kOutputDoubledSheet` (the
  /// tenth assertion) is decided at the publish point, AFTER the tail - so
  /// unlike the nine it sees a surface that differs between the two readings,
  /// and on the skipped-cleanup reading it sees one nothing has decimated yet.
  std::string rawRaisedAt;
  /// Did reading two raise THE TENTH ASSERTION specifically? That is the
  /// DECIMATION half of the cleanup and this file's own header says wanting
  /// decimation is not a defect: measured over the seven families, every pose
  /// that raises here has a RAW surface that is `IsManifold`, `Is2Manifold`
  /// and encloses the truth exactly (`captured.MeetsBar()`), and what the
  /// detector finds in it is the sliver class `cru-cleanup-dependency`
  /// measured at doubled area 1.7e-17. Any OTHER raise here is the real
  /// finding the reading-two comment describes and is treated as one.
  bool RawDoubledSheet() const {
    return rawRaisedAt.find("kOutputDoubledSheet") != std::string::npos;
  }
  double truthVolume = 0.0;
  int finalTri = 0;
  /// HOW MANY VERTICES OF READING ONE'S SURFACE HAVE MORE THAN ONE FAN, which
  /// is `SplitPinchedVerts`' own question (`src/edge_op.cpp`) read out instead
  /// of acted on. IT IS HERE BECAUSE THE BAR CANNOT SEE IT: `Is2Manifold`
  /// calls `IsManifold` and then rejects only a DUPLICATE `(startVert,
  /// endVert)` pair (`src/properties.cpp`), and two cones sharing one vertex
  /// and no edge produce no duplicate pair. A pinch is REPAIR work, not
  /// decimation, so a nonzero value here is the dependency this file's own
  /// header calls the finish line - invisible to `isManifold`,
  /// `is2Manifold`, the volume, the symmetric difference, the genus and the
  /// component count alike.
  int pinchedVerts = 0;
  /// The ledger's five published-output columns, read from READING ONE's
  /// return value - the operator completely unperturbed. `valid` is the sixth
  /// and it is the only one that needs this binary's hook.
  b3pose::LedgerRow row;
  /// The published solid's volume and symmetric difference against the
  /// truth, measured for EVERY resolved pose. `row` carries them only where
  /// the ledger's bit is `ok`, and that bit also needs the second pass - so a
  /// solid that is both wrong and self-crossing has a one-word row, and the
  /// wrong-solid invariant (`IsWrongSolid`) reads these instead.
  double volume = 0.0;
  double symmetricDifference = 0.0;
  BarReading captured;
  BarReading skipped;
  /// Resolved with the cleanup on, failed an assertion with it off. THE TENTH
  /// ASSERTION IS EXCLUDED, and the exclusion is the whole of what changed
  /// here: it is the only one of the ten that can fail on the un-decimated
  /// surface and hold on the published one, so counting it would report the
  /// operator as depending on the cleanup for REPAIR when the dependency is on
  /// DECIMATION. That distinction is this file's own opening argument, not a
  /// convenience.
  bool DeclinesWithoutCleanup() const {
    return resolved && !skipped.resolvedHere && !RawDoubledSheet();
  }
  /// Where the tenth assertion raised, reading two published no surface to
  /// grade, so the bar is read from `captured` - which IS the same complex,
  /// snapshotted at the cleanup's entry rather than after the tail. This
  /// file's header already argues that the four tail steps between them cannot
  /// change `IsManifold`, `Is2Manifold` or the volume.
  bool StillResolvesWithoutCleanup() const {
    if (RawDoubledSheet()) return captured.MeetsBar();
    return skipped.resolvedHere && skipped.MeetsBar();
  }
};

/// Same relative band the families grade their symmetric difference against,
/// against the truth's own volume floored at 1 so a tiny pose does not get a
/// tiny band.
constexpr double kVolumeRelBand = 1e-9;

void GradeSurface(const Impl& surface, const HookState& state, bool resolved,
                  double truthVolume, BarReading* out) {
  out->assemblies = state.calls;
  out->resolvedHere = resolved;
  if (state.calls < 1) return;
  out->numTri = static_cast<int>(surface.NumTri());
  out->isManifold = surface.IsManifold();
  out->is2Manifold = surface.Is2Manifold();
  out->volume = surface.GetProperty(Impl::Property::Volume);
  out->volumeOk = std::abs(out->volume - truthVolume) <=
                  kVolumeRelBand * std::max(truthVolume, 1.0);
}

/// Vertices whose star is more than one fan. This is the walk
/// `Manifold::Impl::SplitPinchedVerts` does - `ForVert` from every halfedge,
/// naming each cycle by its least halfedge index - stopped one step short of
/// the repair, so a test can ask whether the repair would have anything to do.
int CountPinchedVerts(const Impl& s) {
  if (s.halfedge_.size() == 0) return 0;
  std::vector<std::set<int>> fans(s.NumVert());
  for (size_t h = 0; h < s.halfedge_.size(); ++h) {
    const int v = s.halfedge_.Start(static_cast<int>(h));
    if (v < 0) continue;
    int least = static_cast<int>(h);
    const_cast<Impl&>(s).ForVert(
        static_cast<int>(h), [&](int cur) { least = std::min(least, cur); });
    fans[v].insert(least);
  }
  int pinched = 0;
  for (const std::set<int>& f : fans)
    if (f.size() > 1) ++pinched;
  return pinched;
}

/// One pose against a truth volume the CALLER supplies, because the seventh
/// family's truth is not `TruthSolid`. `b3pose::TruthSolid` is
/// `Manifold::BatchBoolean` over the pose's own parts, which is right for six
/// families and WRONG for the ulp ladder: its parts are `k` nested plates whose
/// tops are one ulp apart, so that boolean is "asked to union `k` sheets one
/// ulp apart, which is the very question under test"
/// (`b3_pose_families.h`, `UlpLadderTruthVolume`). The ladder's truth is three
/// box volumes and no boolean. Same bar, different truth source.
PreCleanupRecord RunPreCleanupPose(const b3pose::Pose& pose, double truthVolume,
                                   const Manifold& truthSolid,
                                   bool renumbered = false) {
  PreCleanupRecord rec;
  rec.name = pose.name;

  // Built BEFORE arming: `PoseInput` evaluates CSG nodes and reaches the same
  // cleanup itself, as does whatever the caller used to get `truthVolume`.
  const Impl input = b3pose::PoseInputAt(pose, renumbered);
  rec.truthVolume = truthVolume;

  HookState& state = Hook();

  // READING ONE - snapshot at the cleanup's entry, cleanup still runs. The
  // operator is completely unperturbed here, so `resolved` and `finalTri` are
  // the shipped values.
  state.calls = 0;
  state.skip = false;
  state.snapshot = Impl();
  state.armed = true;
  Impl out;
  rec.raisedAt = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(input, nullptr, &rec.resolved); });
  // DISARMED ON BOTH ROUTES, and the ORDER matters: a raise leaves this scope
  // through the catch inside `RunCatchingAssertion`, so an `armed` left true
  // here would let the NEXT pose's own `PoseInput` or truth boolean overwrite
  // the snapshot and silently grade somebody else's surface.
  state.armed = false;
  if (rec.Raised()) {
    // The same outcome release publishes: at least one assertion failed. The
    // tail was never reached, so there is no surface to grade against the bar
    // and no second reading to take - both `BarReading`s stay at zero
    // assemblies, which is what `MeetsBar()` already refuses to score.
    rec.resolved = false;
    rec.row.name = pose.name;
    rec.row.ok = false;
    return rec;
  }
  if (rec.resolved && (b3pose::OutputCarriesDoubledSheet(out) ||
                       b3pose::OutputLosesInputMaterial(
                           input, out, b3pose::MaterialBand(out)))) {
    // THE TENTH ASSERTION WHERE IT IS INERT, PLUS THE MATERIAL QUESTION THE
    // OPERATOR DOES NOT ASK (`b3pose::OutputCarriesDoubledSheet`,
    // `b3pose::OutputLosesInputMaterial`). Same
    // exit as a raise and for the same reason: this is the binary that WRITES
    // the ledger, so the row it writes has to be the row an assert build would
    // write. The tolerance is `b3pose::MaterialBand(out)`, the same rule
    // `b3pose::RunPose` states - one band, read off the emitted mesh, so the
    // two ledgers cannot disagree about what counts as a loss.
    rec.resolved = false;
    rec.row.name = pose.name;
    rec.row.ok = false;
    return rec;
  }
  rec.finalTri = static_cast<int>(out.NumTri());
  GradeSurface(state.snapshot, state, rec.resolved, rec.truthVolume,
               &rec.captured);
  // READING ONE'S SNAPSHOT ONLY. Reading two below clears and rewrites
  // `state.snapshot`, so this cannot be deferred to the caller.
  rec.pinchedVerts = CountPinchedVerts(state.snapshot);

  // THE LEDGER ROW, built DISARMED - `Genus`, `Decompose` and the two
  // difference booleans below all reach the cleanup themselves, and a snapshot
  // taken from one of them would be somebody else's surface.
  const Manifold emitted = Manifold::FromImpl(std::make_shared<Impl>(out));
  // THE SECOND PASS, also DISARMED: it runs the operator again, whose tail
  // reaches the cleanup. Its reading goes into the ledger's bit through
  // `b3pose::LedgerOk`, the function `RunFamily` and `DyadicFirst.Sweep` also
  // grade the bit with, so the row this binary writes is the row the sweep
  // counts. `rec.resolved` is the operator's own receipt and is left alone -
  // every pre-cleanup reading in this file is about that receipt, not about
  // the ledger's bit.
  b3pose::SecondPassReading second;
  if (rec.resolved) {
    second = b3pose::SecondPass(out);
    // Measured whatever the bit says, for the wrong-solid invariant.
    rec.volume = emitted.Volume();
    rec.symmetricDifference =
        b3pose::SymmetricDifferenceVolume(emitted, truthSolid);
  }
  rec.row.name = pose.name;
  rec.row.ok = b3pose::LedgerOk(rec.resolved, rec.resolved ? &second : nullptr);
  if (rec.row.ok) {
    rec.row.valid =
        (rec.captured.isManifold && rec.captured.is2Manifold) ? 1 : 0;
    b3pose::ReadSolid(emitted, &rec.row.genus, &rec.row.comp);
    rec.row.vol = rec.volume;
    rec.row.hasSym = true;
    rec.row.sym = rec.symmetricDifference;
  }

  // READING TWO - the cleanup does nothing and the operator publishes the raw
  // surface through its own tail (`RemoveUnreferencedVerts`, `CalculateBBox`,
  // `SortGeometry`, `IncrementMeshIDs`).
  //
  // IT CATCHES NOW, AND THE COMMENT THAT SAID IT MUST NOT WAS RIGHT UNTIL
  // 2026-08-09. It read: all nine claims are decided BEFORE the surface is
  // assembled, and this reading only happens when reading one did not raise on
  // the same input, so a raise here would be an assertion the SKIPPED-CLEANUP
  // path failed and the shipped path did not - a real finding that should red
  // loudly rather than be absorbed. The premise is now false: the TENTH
  // assertion is decided at the publish point, after the tail, on a surface
  // that differs between the two readings. So a raise here is REACHABLE
  // WITHOUT ANY DEFECT and it is measured - about sixty poses, every one of
  // them a `random.cylinder` or a `reflex.ell`, every one with a raw surface
  // that meets the bar exactly.
  //
  // AND AN UNCAUGHT RAISE HERE IS NOT A LOUD RED, WHICH IS WHY THIS IS NOT A
  // JUDGEMENT CALL. It leaves this scope past `state.armed = false`, so the
  // interposer stays ARMED AND SKIPPING into the next test - measured, the
  // first run of this file with the tenth assertion live reported "Vec out of
  // range" from three unrelated families whose real fault was the leaked hook.
  // The raise is recorded and classified instead; see `RawDoubledSheet`.
  state.calls = 0;
  state.skip = true;
  state.snapshot = Impl();
  state.armed = true;
  bool skippedResolved = false;
  Impl rawOut;
  rec.rawRaisedAt = b3pose::RunCatchingAssertion([&] {
    rawOut = manifold::RemoveOverlaps3D(input, nullptr, &skippedResolved);
  });
  state.armed = false;
  state.skip = false;
  // A raise published nothing, so nothing resolved and `rawOut` is empty.
  if (!rec.rawRaisedAt.empty()) skippedResolved = false;
  GradeSurface(rawOut, state, skippedResolved, rec.truthVolume, &rec.skipped);

  return rec;
}

/// THE WRONG-SOLID INVARIANT's predicate: a resolved pose whose published
/// solid is outside the band of its truth. It reads the record's own
/// `symmetricDifference`, measured for every resolved pose, and NOT
/// `row.sym`, which is written only where the ledger's bit is `ok` - that bit
/// also needs the second pass, so reading the row would let a solid that is
/// both wrong and self-crossing through. `IsWrongSolidReadsTheRecordNotTheRow`
/// is its control.
///
/// The comparison is one-sided (`sym > band`), as it was before the second
/// pass reached the bit. `b3pose::PoseRecord::wrong` explains why a magnitude
/// test is the sounder spelling; changing it here is a separate decision.
bool IsWrongSolid(const PreCleanupRecord& r) {
  return r.resolved && r.symmetricDifference > b3pose::kSymDiffRelBand *
                                                   std::max(r.truthVolume, 1.0);
}

struct FamilyPreCleanup {
  int total = 0;
  int resolved = 0;
  int meetingBar = 0;
  int stillResolving = 0;
  int decimated = 0;
  std::vector<std::string> decliningWithoutCleanup;
  /// The resolved poses whose RAW surface does NOT meet the bar. Pinned as a
  /// list of names for the same reason `decliningWithoutCleanup` is: a count
  /// stays green when one pose starts failing while another stops.
  std::vector<std::string> failingTheBar;
  /// The resolved poses whose UN-DECIMATED surface raises the tenth assertion.
  /// REPORTED AND DELIBERATELY NOT PINNED, for the same reason the decimation
  /// residue beside it is not: which slivers a raw surface still carries is a
  /// property of the TILING, and pinning it would turn this gate into the
  /// minimality gate the owner ruled out. It is ZERO in a build where that
  /// assertion is inert, which is every build but one.
  int rawDoubledSheet = 0;
  std::vector<PreCleanupRecord> records;
};

void AccumulatePreCleanup(PreCleanupRecord rec, FamilyPreCleanup* out) {
  if (rec.resolved) {
    ++out->resolved;
    if (rec.captured.MeetsBar())
      ++out->meetingBar;
    else
      out->failingTheBar.push_back(rec.name);
    if (rec.StillResolvesWithoutCleanup()) ++out->stillResolving;
    if (rec.DeclinesWithoutCleanup())
      out->decliningWithoutCleanup.push_back(rec.name);
    if (rec.captured.numTri > rec.finalTri) ++out->decimated;
    if (rec.RawDoubledSheet()) ++out->rawDoubledSheet;
  }
  out->records.push_back(std::move(rec));
}

FamilyPreCleanup RunFamilyPreCleanup(const std::vector<b3pose::Pose>& poses,
                                     bool renumbered = false) {
  FamilyPreCleanup out;
  out.total = static_cast<int>(poses.size());
  for (const b3pose::Pose& pose : poses) {
    const Manifold truth = b3pose::TruthSolid(pose);
    AccumulatePreCleanup(
        RunPreCleanupPose(pose, truth.Volume(), truth, renumbered), &out);
  }
  return out;
}

/// THE SEVENTH FAMILY. Same bar, same two readings, and the ONLY difference is
/// where the truth comes from - see `RunPreCleanupPose`.
FamilyPreCleanup RunUlpLadderPreCleanup(bool renumbered = false) {
  const std::vector<b3pose::UlpLadderCase> cases = b3pose::UlpLadderCases();
  FamilyPreCleanup out;
  out.total = static_cast<int>(cases.size());
  for (const b3pose::UlpLadderCase& c : cases)
    AccumulatePreCleanup(
        RunPreCleanupPose(b3pose::UlpLadderPose(c),
                          b3pose::UlpLadderTruthVolume(c),
                          b3pose::UlpLadderTruthSolid(c), renumbered),
        &out);
  return out;
}

/// The pin, with the diagnostic a bare count cannot give: when it moves, say
/// WHICH poses fail and on WHICH check.
///
/// WHAT MOVED OUT OF HERE 2026-08-09. `expectedResolved`, `expectedMeetingBar`
/// and `expectedFailingBar` are gone: `res` and `valid` are columns in
/// `test/b3_pose_ledger.txt` now, per pose and by name, and a count in a test
/// file beside a file that derives the same count is a second source of truth
/// that drifts. What stays here is what the ledger does NOT carry:
///
///   * `expectedDeclining` - the poses that resolve ONLY BECAUSE THE CLEANUP
///     RAN. That is a different question from `valid`: it is the operator's
///     own step-(7) inspection changing its mind, not the surface being
///     malformed. Pinned as a LIST OF NAMES because a count stays green when
///     one pose starts needing the cleanup while another stops.
///   * the RAW volume reading. The ledger's `vol` is the PUBLISHED volume;
///     this is the volume of the complex handed to the cleanup, and nothing
///     else reads it. It is an invariant at zero failures rather than a
///     baseline.
void GradePreCleanup(const char* family, const FamilyPreCleanup& got,
                     const std::vector<std::string>& expectedDeclining) {
  // ASSERTED AFTER THE RUN, NOT BEFORE IT: `realResolved` is set by the
  // interposed definition itself, so before any pose has run there is nothing
  // to assert. Reading it up front made every arm depend on
  // `ThePreCleanupHookIsLive` having run first, which held in a full run and
  // FAILED under any `--gtest_filter` that skipped it.
  ASSERT_TRUE(Hook().realResolved)
      << "the pre-cleanup hook never resolved the library's own "
         "RemoveDegenerates - every reading below is meaningless";
  ASSERT_FALSE(got.records.empty()) << family << " ran no poses";
  EXPECT_EQ(got.stillResolving,
            got.resolved - static_cast<int>(expectedDeclining.size()))
      << family << " still resolving with the cleanup skipped";
  EXPECT_EQ(got.decliningWithoutCleanup, expectedDeclining)
      << family << " - the poses that resolve ONLY because the cleanup runs";
  EXPECT_EQ(got.failingTheBar, std::vector<std::string>{})
      << family << " - the resolved poses whose RAW surface is not valid";

  // The DECIMATION residue, reported and deliberately NOT pinned. A pose whose
  // raw surface has more triangles than the cleaned one wanted decimation, and
  // wanting decimation is not a defect - it is `Simplify`'s job. Pinning it
  // would turn this gate into the minimality gate the owner ruled out.
  std::cout << "[ PRE-CLEANUP ] " << family << ": " << got.meetingBar << "/"
            << got.resolved << " resolved poses meet the bar; "
            << got.stillResolving << "/" << got.resolved
            << " still resolve with the cleanup skipped; " << got.decimated
            << " shed triangles under decimation; " << got.rawDoubledSheet
            << " raise the tenth assertion on the UN-DECIMATED surface ("
            << got.total << " poses in the family)" << std::endl;

  // THE PER-POSE TABLE, behind an env var and OFF by default. Its consumer is
  // the next lane to move one of these numbers: the counts above say a family
  // moved and this says which pose and on which check, without that lane
  // rebuilding the probe.
  if (getenv("PRECLEANUP_DUMP") != nullptr)
    for (const PreCleanupRecord& r : got.records)
      std::cout << "[ DUMP ] " << family << " " << r.name
                << " res=" << r.resolved << " finalTri=" << r.finalTri
                << " rawTri=" << r.captured.numTri
                << " man=" << r.captured.isManifold
                << " man2=" << r.captured.is2Manifold
                << " vol=" << r.captured.volume << " truth=" << r.truthVolume
                << " volOk=" << r.captured.volumeOk << std::endl;
  for (const PreCleanupRecord& r : got.records) {
    if (!r.resolved) continue;
    const bool declineNamed =
        std::find(expectedDeclining.begin(), expectedDeclining.end(), r.name) !=
        expectedDeclining.end();
    if (r.captured.MeetsBar() &&
        (r.StillResolvesWithoutCleanup() || declineNamed))
      continue;
    ADD_FAILURE() << "PRE-CLEANUP " << r.name
                  << " truthVolume=" << r.truthVolume
                  << " finalTri=" << r.finalTri
                  << " | captured: assemblies=" << r.captured.assemblies
                  << " IsManifold=" << r.captured.isManifold
                  << " Is2Manifold=" << r.captured.is2Manifold
                  << " tri=" << r.captured.numTri
                  << " volume=" << r.captured.volume
                  << " | skipped: resolved=" << r.skipped.resolvedHere
                  << " assemblies=" << r.skipped.assemblies
                  << " IsManifold=" << r.skipped.isManifold
                  << " Is2Manifold=" << r.skipped.is2Manifold
                  << " tri=" << r.skipped.numTri
                  << " volume=" << r.skipped.volume;
  }
}

void ExpectPreCleanup(const char* family,
                      const std::vector<b3pose::Pose>& poses,
                      const std::vector<std::string>& expectedDeclining = {}) {
  GradePreCleanup(family, RunFamilyPreCleanup(poses), expectedDeclining);
}

}  // namespace

// THE HOOK'S OWN FALSIFICATION, and it runs first on purpose. Two ways this
// harness could report "everything passes" while measuring nothing: the
// interposed definition is never bound (so no snapshot is ever taken), or
// `dlsym` fails (so the real cleanup never runs and every later reading grades
// a mesh no shipped build produces). Both are checked BY VALUE here.
TEST(PreCleanupAudit, ThePreCleanupHookIsLive) {
  // THE POSE HAS TO REACH THE TAIL, which is why this is RANDOM and not the
  // dyadic sweep it used to read `poses[0]` from. Every one of the 750 random
  // poses resolves, while `dyadic.0` fails `kCoincidentSheet` - and an assert
  // build RAISES there, before a single triangle is assembled, so the hook
  // could never fire and this falsification graded nothing in exactly the
  // configuration that is meant to be the loudest. The choice of pose was
  // always arbitrary; it is now arbitrary WITHIN a family that answers.
  const std::vector<b3pose::Pose> poses = b3pose::RandomPoses();
  ASSERT_FALSE(poses.empty());
  HookState& state = Hook();

  const Impl input = b3pose::PoseInput(poses[0]);
  state.calls = 0;
  state.armed = true;
  bool resolved = false;
  const Impl out = manifold::RemoveOverlaps3D(input, nullptr, &resolved);
  state.armed = false;

  // Stated rather than assumed: if this pose stopped resolving the reading
  // below would be a pass-through's and the paragraph above would be stale.
  EXPECT_TRUE(resolved) << poses[0].name
                        << " no longer resolves - pick another pose that does,"
                           " the hook needs one that reaches the tail";
  EXPECT_TRUE(state.realLookupTried);
  EXPECT_TRUE(state.realResolved)
      << "dlsym(RTLD_NEXT) did not find the library's RemoveDegenerates - is "
         "libmanifold linked statically?";
  EXPECT_EQ(state.calls, 1)
      << "the operator's tail reached the cleanup " << state.calls
      << " times, not once - the interposition is not bound, or the tail "
         "changed";
  EXPECT_GT(out.NumTri(), 0u);
}

// THE COMMITTED ANSWER, AND THE PROOF THE MEASUREMENT IS NON-INVASIVE.
//
// THIS BINARY IS THE LEDGER'S GENERATOR because it is the only one that can
// see the `valid` column - `IsManifold` && `Is2Manifold` on the complex the
// operator hands to its tail's cleanup, reached through the interposition at
// the top of this file. The other five columns come from READING ONE's return
// value, where the operator runs completely unperturbed.
//
// WHY THAT IS EVIDENCE AND NOT A TAUTOLOGY. `b3_remove_overlaps3_test` - a
// binary with NO interposition in it - grades those same five columns against
// this same file, pose by pose and by name. If the hook moved any answer, that
// binary reds. A baseline this file measured for itself could not detect its
// own hook moving a value, because the hook would move the baseline with it;
// ONE shared artifact read by two differently linked binaries is what closes
// that. It replaces `TheSevenFamiliesAreUnmovedByTheHook`, which made the same
// argument through six copied 19-digit digests over `(resolved, numTri)`.
//
// REGENERATION IS EXPLICIT AND LANDS ALONE. `B3_LEDGER_REGENERATE=1` rewrites
// the file and nothing else does - a normal run only ever reads it. The commit
// that carries a regeneration says what moved and why; line one of each family
// block is the derived aggregate, so a blind regeneration shows up as
// `resolved=156` going to `resolved=140` directly above the per-pose lines
// that name which poses moved.
TEST(PreCleanupAudit, TheLedgerIsTheCommittedAnswer) {
  const bool renumbered = getenv("B3_LEDGER_RENUM") != nullptr;
  std::vector<b3pose::LedgerFamily> measured;
  const auto collect = [&measured](const char* name,
                                   const FamilyPreCleanup& run) {
    b3pose::LedgerFamily f;
    f.name = name;
    for (const PreCleanupRecord& r : run.records) f.rows.push_back(r.row);
    // THE WRONG-SOLID INVARIANT, asserted rather than counted into the
    // checksum: a pose that passes every assertion must enclose its own truth
    // to within the band. It is an invariant at ZERO and never a baseline.
    // It reads the RECORD, not the row - see `IsWrongSolid`.
    for (const PreCleanupRecord& r : run.records)
      EXPECT_FALSE(IsWrongSolid(r))
          << "WRONG SOLID at pose " << r.name << ": volume " << r.volume
          << " truth " << r.truthVolume << " symmetric difference "
          << r.symmetricDifference;
    b3pose::FinishFamily(&f);
    measured.push_back(std::move(f));
  };
  collect("random", RunFamilyPreCleanup(b3pose::RandomPoses(), renumbered));
  collect("dyadic", RunFamilyPreCleanup(b3pose::DyadicPoses(), renumbered));
  // THE ANTI-DIAGONAL ARM, and like `retess` below it its block is expected to
  // carry failures the seven original blocks do not. It is the SECOND OFFSET
  // OCTANT of the same quarter grid `dyadic` sweeps - see `AntiDiagonalPoses`
  // - and the class it exists to reach (`d.x + d.z == 0`, two coincident
  // same-facing quads split on ONE line of NEGATIVE slope) is unreachable from
  // a non-negative offset. Read its number BESIDE the blocks above it, never
  // folded into them: the corpus got harder, it did not get worse.
  collect("antidiag",
          RunFamilyPreCleanup(b3pose::AntiDiagonalPoses(), renumbered));
  // THE THIRD OFFSET OCTANT, the same quarter grid with the offset's `z`
  // negated - see `NegatedZPoses`. It closes the last of the three ways two
  // coincident same-facing quads can be split on ONE line: `d.y + d.z == 0`
  // needs `y` and `z` to disagree in sign, so neither `dyadic` nor `antidiag`
  // can express it. Read its number BESIDE the blocks above it, never folded
  // into them: the corpus got harder, it did not get worse.
  collect("negz", RunFamilyPreCleanup(b3pose::NegatedZPoses(), renumbered));
  collect("cavity", RunFamilyPreCleanup(b3pose::CavityPoses(), renumbered));
  collect("reflex", RunFamilyPreCleanup(b3pose::ReflexPoses(), renumbered));
  collect("contact",
          RunFamilyPreCleanup(b3pose::CoplanarContactPoses(), renumbered));
  collect("adversary",
          RunFamilyPreCleanup(b3pose::CoplanarAdversaryPoses(), renumbered));
  collect("sample", RunFamilyPreCleanup(b3pose::SamplePoses(), renumbered));
  // THE RETESSELLATED ARM, and its block is expected to be mostly `fail`. It
  // is the same solids the `dyadic` and `reflex` blocks already carry, tiled
  // more finely, and the operator's answer is not invariant under that -
  // which is the whole reason the arm was added (`cru-retess-arm`,
  // 2026-08-15). Read its number BESIDE the seven blocks above it, never
  // folded into them: the corpus got harder, it did not get worse.
  collect("retess",
          RunFamilyPreCleanup(b3pose::RetessellatedPoses(), renumbered));
  // The closed 12-face endpoint-on-partner-crease reduction is a negative
  // pin with a distinct first raise. It is generated beside the other pose
  // families so the ledger and the sweep cannot forget it.
  collect("creaseend", RunFamilyPreCleanup(b3pose::EndpointCreaseWitnessPoses(),
                                           renumbered));
  // THE SIGNIFICAND-WIDTH ARM. Its `b12` members are the CONTROL and are
  // expected to behave exactly as a narrow-coordinate pose does; the wider
  // members are the only poses in this file that can grade a mantissa-width
  // defect at all. Read the widths against each other, never as a total.
  collect("widemantissa",
          RunFamilyPreCleanup(b3pose::WideMantissaPoses(), renumbered));
  collect("ulpladder", RunUlpLadderPreCleanup(renumbered));

  ASSERT_TRUE(Hook().realResolved)
      << "the pre-cleanup hook never resolved the library's own "
         "RemoveDegenerates - the `valid` column would be meaningless";

  if (renumbered) {
    // THE RENUMBERED ARM. Every pose's input went through
    // `b3pose::RenumberedInPlace`, truth unchanged. The committed ledger was
    // written at each pose's own numbering, so this arm neither compares with
    // it nor rewrites it: it prints every row, in the ledger's own format, for
    // a row-by-row comparison with a home run.
    ASSERT_FALSE(b3pose::RegenerateRequested())
        << "the ledger is written at home numbering only";
    for (const b3pose::LedgerFamily& f : measured)
      for (const b3pose::LedgerRow& r : f.rows)
        std::cout << "LEDGER RENUM " << b3pose::FormatRow(r) << "\n";
    std::cout << std::flush;
    return;
  }

  if (b3pose::RegenerateRequested()) {
    std::string error;
    b3pose::WriteLedger(measured, &error);
    ASSERT_TRUE(error.empty()) << error;
    std::cout << "[ LEDGER ] rewrote " << b3pose::LedgerPath()
              << " - review the `git diff`, and land it as its own commit"
              << std::endl;
    return;
  }

  std::string error;
  const std::vector<b3pose::LedgerFamily> want = b3pose::ReadLedger(&error);
  ASSERT_TRUE(error.empty())
      << error << "\nRegenerate with " << b3pose::kRegenerateEnv << "=1";
  ASSERT_EQ(want.size(), measured.size());
  for (const b3pose::LedgerFamily& got : measured) {
    const b3pose::LedgerFamily* pinned = b3pose::FindFamily(want, got.name);
    ASSERT_NE(pinned, nullptr)
        << "no family '" << got.name << "' in the ledger";
    for (const std::string& complaint : b3pose::CompareFamily(got, *pinned))
      ADD_FAILURE() << complaint;
  }
}

// THE WRONG-SOLID CHECK CAN FIRE ON A POSE WHOSE ROW IS ONE WORD. A record
// built by hand: resolved, a symmetric difference far outside the band, and a
// `fail` row with no `sym` - the shape a solid that is both wrong and
// self-crossing produces. Reading `row.sym` (0 there) would call it right.
TEST(PreCleanupAudit, IsWrongSolidReadsTheRecordNotTheRow) {
  PreCleanupRecord r;
  r.name = "hand.built";
  r.resolved = true;
  r.truthVolume = 8.0;
  r.volume = 9.0;
  r.symmetricDifference = 1.0;
  r.row.name = r.name;
  r.row.ok = false;
  EXPECT_TRUE(IsWrongSolid(r));
  // And it stays quiet on the matching solid and on an unresolved pose.
  r.symmetricDifference = 0.0;
  EXPECT_FALSE(IsWrongSolid(r));
  r.symmetricDifference = 1.0;
  r.resolved = false;
  EXPECT_FALSE(IsWrongSolid(r));
}

// THE THREE READINGS, AND EACH PINS TWO NUMBERS.
//
//   MEETING THE BAR - the complex the operator hands to the cleanup is
//     `IsManifold`, `Is2Manifold` and encloses the right solid. This is the
//     owner's finish line and nothing else: not byte-identity, not minimality.
//   STILL RESOLVING WITH THE CLEANUP SKIPPED - strictly stronger, because the
//     operator inspects its own answer at step (7) and declines a surface
//     carrying a doubled coplanar sheet. A pose that meets the bar and still
//     declines here resolves ONLY BECAUSE THE CLEANUP RAN, and it is named.
//
// A FALL in either number is a regression. A RISE is a re-pin that owes a
// named cause, the same rule the family baselines carry.
TEST(PreCleanupAudit, TheDyadicSweepMeetsThePreCleanupBar) {
  ExpectPreCleanup("dyadic", b3pose::DyadicPoses());
}

// NO POSE RESOLVES ONLY BECAUSE THE CLEANUP RAN. This list was four here and
// two in REFLEX until `cru-cleanup-dependency` deleted the step (7) arm on
// 2026-08-08. It is EMPTY in every family now, and the emptiness is the point
// of the pin rather than a formality: it is the owner's finish line, measured.
//
// WHAT THE SIX WERE, because the next lane to touch step (7) needs it.
// `random.cylinder.51`'s raw surface has 100 triangles against the 68 it
// publishes. Exactly ONE face pair in it was coplanar, same-facing and
// interior-overlapping, and one of the two was a SLIVER:
// `(0,1,1.28027) (0.110045,0.954418,1.28027) (0.452645,0.812508,1.28027)`,
// three almost-collinear points in the plane `z = 1.28027`, whose doubled area
// is `1.73e-17` - tiny, and NOT the exact zero that `HasCoplanarOverlap`'s
// `n0 == vec3(0.0)` guard excludes. (That guard is not an exact degeneracy
// oracle either: `ADoubledSheetIsMissedOnACoincidentStack` in
// `b3_remove_overlaps3_test.cpp` is a face whose own corners do not read height
// zero over its own computed normal.) `.60`, `.111` and `.114` were the same
// shape. `reflex.ell.87` and `.88` were a DIFFERENT mode with NO degenerate
// face at all: two triangles of ONE source face (`triRef.SameFace()` true,
// both `coplanarID 4`, doubled areas 2.0 and 0.5) whose shared vertex was split
// by one ulp - `(1.5, 1.0000000000000002, 2)` against `(1.5, 1, 2)` - so they
// crossed in a wedge of area ~5e-17 instead of sharing an edge. THAT is why
// widening the degeneracy guard was not the repair: it fixes four of six.
//
// In every one of the six the operator refused a surface it had already
// computed CORRECTLY, over an overlap an independent clip measures at 0.0 to
// 6.9e-18.
TEST(PreCleanupAudit, TheRandomFamilyMeetsThePreCleanupBar) {
  ExpectPreCleanup("random", b3pose::RandomPoses());
}

TEST(PreCleanupAudit, TheCavityFamilyMeetsThePreCleanupBar) {
  ExpectPreCleanup("cavity", b3pose::CavityPoses());
}

// THE TWO FAMILIES THAT LANDED AFTER THIS FILE DID. `cru-fixture-gate` measured
// them with this harness in scratch and left extending it as a follow-up; this
// is that extension. The pre-cleanup bar now covers all 1,103 resolved poses
// rather than 1,026, and `reflex.ell.87/.88` are INSIDE the population pinning
// an empty list rather than outside it.
// RE-PINNED 2026-08-08 by `cru-graze-move`, 73 -> 81, and the DECLINING LIST IS
// STILL EMPTY. The eight are `reflex.ell.41 42 43 61 63 81 82 83`, moved by the
// graze convention at `GrazeRecordedOnce` (`boolean_result.cpp`). Measured with
// the tail's cleanup SKIPPED: 81 of 81 meet the bar and 81 of 81 still resolve,
// so every one of the eight is fixed by the owner's standard - a structurally
// valid surface BEFORE anything tidies it - and not merely resolving. The
// population this file covers goes 1,103 -> 1,111.
TEST(PreCleanupAudit, TheReflexFamilyMeetsThePreCleanupBar) {
  // RE-PINNED 2026-08-08 by `cru-axis-twin`, 81 -> 83. Both new poses
  // (`reflex.mirror.120`, `reflex.mirror.124`) MEET THE BAR, so the fix is not
  // "it resolves now" - the raw surface is valid before anything tidies it.
  // RE-PINNED 2026-08-09 by `cru-b-partner`, 83 -> 92, and THE DECLINING LIST
  // IS STILL EMPTY. Measured with the tail's cleanup SKIPPED: 92 of 92 meet
  // the bar and 92 of 92 still resolve, so all nine new poses clear the
  // owner's standard - a structurally valid surface BEFORE anything tidies it.
  ExpectPreCleanup("reflex", b3pose::ReflexPoses());
}

TEST(PreCleanupAudit, TheCoplanarContactFamilyMeetsThePreCleanupBar) {
  // RE-PINNED 2026-08-09 by `cru-b-partner`, 4 -> 5. `nest.plus.cross` MEETS
  // THE BAR and still resolves with the cleanup skipped.
  ExpectPreCleanup("contact", b3pose::CoplanarContactPoses());
}

// THE SIXTH FAMILY, ADDED 2026-08-08 by `cru-precleanup-seven`. It was outside
// this binary entirely until now, which `CRU-AXIS-TWIN-GATE-REPORT.md` section
// 2 names: "the two ADVERSARY poses are graded by nothing at all" - the poses
// being `cop.three.up.x` and `cop.flip.same.x`, fixed hours earlier by
// `cru-axis-twin` and covered by no reading of this bar.
TEST(PreCleanupAudit, TheCoplanarAdversaryFamilyMeetsThePreCleanupBar) {
  ExpectPreCleanup("adversary", b3pose::CoplanarAdversaryPoses());
}

// THE SEVENTH FAMILY. Same three checks, and the truth is
// `UlpLadderTruthVolume` rather than `TruthSolid` for the reason given at
// `RunPreCleanupPose`.
TEST(PreCleanupAudit, TheUlpLadderMeetsThePreCleanupBar) {
  GradePreCleanup("ulpladder", RunUlpLadderPreCleanup(), {});
}

// ---------------------------------------------------------------------------
// THE PINCHED VERTEX - A CLASS THE BAR ABOVE CANNOT SEE (`cru-bypos-merge`,
// 2026-08-14). Both tests below were built while grading the two
// position-keyed merges in `AssembleRetainedSurface`.
//
// THE MERGE THEY CAME FROM. The first of those two - the fuse's WELD - joins
// every run of bit-identical SOURCE positions among the corners of dropped
// faces, collapsing each run to its least index. Its comment argues the merge
// is admissible because it is "conditioned on a CONTACT". That condition is a
// property of ONE vertex (it is a corner of some fused face); the merge needs
// a property of the PAIR (the two vertices are corners of two faces in
// anti-parallel coincident contact, the seam whose removal is the whole reason
// the weld exists). Measured over all 1,770 generated poses: 48 weld merges,
// and all 48 have the pair property - so nothing enforces it and nothing needs
// it enforced, TODAY.
//
// WHAT REACHES PAST IT is the pose below, and the finding is NOT that the
// merge is wrong. Scoping the weld to that pair property makes this pose FAIL
// `bagsClose` outright, so the wide merge is what closes the bags at a shared
// corner and narrowing it is a regression. The finding is that the wide answer
// carries a PINCHED VERTEX and every reading this file takes says it is
// perfect.
// ---------------------------------------------------------------------------

// TWO SOLIDS TOUCHING AT EXACTLY ONE POINT, EACH A BUTT JOINT THROUGH THAT
// POINT. `P` is a tetrahedron in `z <= 0` with its apex at the origin, split by
// the plane `x = 0` into two tets sharing the triangle
// `{(0,0,0), (0,-2,-2), (0,2,-2)}`. `Q` is its counterpart in `z >= 0`, split
// by `y = 0`. Equality in `z` holds only at the apex, so `P` and `Q` meet at
// the origin and nowhere else, and the analytic truth is `32/3`.
//
// IT IS NOT A BOX POSE AND IT CANNOT BE ONE. Two axis-aligned boxes whose
// fused walls share a corner always share a whole EDGE as well - each needs
// material on both sides of its contact plane - so the generated families
// cannot express this configuration at all, which is why the corpus scan below
// is clean.
//
// FOUR source vertices sit at the origin, one per part, all four corners of a
// dropped face. P's fused faces have normals along `x` and Q's along `y`, so
// the two PAIRS are in no contact with each other, and the position-keyed weld
// in `AssembleRetainedSurface` joined them anyway - it had no fan in its key.
// THAT IS FIXED: `PosKey` now carries the `endpointClass` fan the producer
// already names, so the two fans keep two records and the four face bags close.
//
// RENAMED 2026-08-21 by `cru-claude-fanland`. This test used to be called
// `TwoButtJointsMeetingAtOnePointNeedThePinchRepair`, which no longer exists
// anywhere and must not be revived. That name asserted
// that this pose NEEDS `SplitPinchedVerts`, and the owner's ruling of the same
// day says the opposite: a pinched vertex is not a publishable output, the
// operator emits two coincident vertex records - one per surface fan - and
// delegating that split to the cleanup is not an acceptable implementation.
// The name stated a requirement the ruling inverts, so it had to move with the
// expectation below rather than outlive it.
TEST(PreCleanupAudit, TwoButtJointsMeetingAtOnePointKeepTheirFansApart) {
  using manifold::vec3;
  const vec3 o(0, 0, 0);
  const b3pose::Pose pose = {
      "witness.twobutt",
      {{{b3pose::Tet(o, vec3(-2, -2, -2), vec3(0, -2, -2), vec3(0, 2, -2))},
        {}},
       {{b3pose::Tet(o, vec3(0, -2, -2), vec3(2, -2, -2), vec3(0, 2, -2))}, {}},
       {{b3pose::Tet(o, vec3(2, -2, 2), vec3(2, 0, 2), vec3(-2, 0, 2))}, {}},
       {{b3pose::Tet(o, vec3(2, 0, 2), vec3(2, 2, 2), vec3(-2, 0, 2))}, {}}}};
  const Manifold truth = b3pose::TruthSolid(pose);
  // THE POSE'S OWN SELF-CHECK, so a later edit to the four tets cannot quietly
  // stop building the configuration under test.
  EXPECT_NEAR(truth.Volume(), 32.0 / 3.0, 1e-12);
  const PreCleanupRecord rec = RunPreCleanupPose(pose, truth.Volume(), truth);

  // EVERY READING THIS FILE HAS SAYS THE ANSWER IS PERFECT.
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_EQ(rec.captured.assemblies, 1);
  EXPECT_TRUE(rec.captured.isManifold);
  EXPECT_TRUE(rec.captured.is2Manifold);
  EXPECT_TRUE(rec.captured.volumeOk) << rec.captured.volume;
  EXPECT_TRUE(rec.captured.MeetsBar());
  EXPECT_NEAR(rec.row.vol, 32.0 / 3.0, 1e-12);
  EXPECT_NEAR(rec.row.sym, 0.0, 1e-12);

  // AND THE LAST READING NOW AGREES. This expectation used to pin a GAP at 1 -
  // the surface handed to the cleanup had a vertex with two fans, so
  // `SplitPinchedVerts`, REPAIR rather than decimation, had work to do before
  // the published surface was sound. Its own text said: "If a later change
  // makes this ZERO, that is the gap closing and the right edit is to flip the
  // expectation and say what closed it."
  //
  // WHAT CLOSED IT, 2026-08-21: `AssembleRetainedSurface`'s `byPos` weld keys
  // on POSITION AND FAN instead of position alone. The producer already
  // separated the two fans - the lower fan's boundary rows carried one output
  // record and the upper fan's another - and the fanless key rewrote the whole
  // run to one record, leaving four face bags with a mismatch they could not
  // close. `PosKey::fan` is the `endpointClass` root of the substitution's own
  // `endpointSourceVertex`, a combinatorial name, so nothing here is a
  // tolerance or a coordinate rule.
  //
  // ZERO IS NOW THE TARGET AND NOT A GAP, by the owner's ruling of the same
  // day: a pinched vertex is not a publishable output, and the producer must
  // keep the fans apart ITSELF - handing the split to the cleanup is exactly
  // the dependency the no-repair finish line exists to remove. If this ever
  // reads nonzero again the producer has gone back to emitting a pinch. It
  // must never be deleted to make a build green.
  //
  // THE TWO RECORDS THEMSELVES are pinned next door by
  // `PinchData.WhatEveryPublicQueryReadsOnAPinchedSurface`, which asserts two
  // vertices at the origin on this same witness - zero pinches alone would
  // also be true of a producer that emitted one record and no second fan.
  EXPECT_EQ(rec.pinchedVerts, 0);
}

// AND THE SAME QUESTION ASKED OF EVERY GENERATED POSE, which is the reason the
// test above is allowed to pin a nonzero number: the gap it names is not live
// anywhere in the corpus, and this is what would say so if it became live.
//
// IT IS THE MISSING ELEVENTH READING OF THE BAR. `MeetsBar()` is deliberately
// left alone - it is pinned by six committed family tests and by the ledger's
// own `valid` column - so this asks the question beside it instead of inside
// it. Fold it in when the two agree on more than one input.
TEST(PreCleanupAudit, NoGeneratedPoseHandsThePinchRepairToTheCleanup) {
  const std::vector<std::pair<const char*, std::vector<b3pose::Pose>>> fams = {
      {"dyadic", b3pose::DyadicPoses()},
      {"antidiag", b3pose::AntiDiagonalPoses()},
      {"negz", b3pose::NegatedZPoses()},
      {"contact", b3pose::CoplanarContactPoses()},
      {"adversary", b3pose::CoplanarAdversaryPoses()},
      {"reflex", b3pose::ReflexPoses()},
      {"cavity", b3pose::CavityPoses()},
      {"random", b3pose::RandomPoses()},
      {"retess", b3pose::RetessellatedPoses()},
      {"creaseend", b3pose::EndpointCreaseWitnessPoses()},
      {"widemantissa", b3pose::WideMantissaPoses()}};
  std::vector<std::string> pinched;
  int graded = 0;
  for (const auto& fam : fams)
    for (const b3pose::Pose& pose : fam.second) {
      const Manifold truth = b3pose::TruthSolid(pose);
      const PreCleanupRecord rec =
          RunPreCleanupPose(pose, truth.Volume(), truth);
      // A raise assembled nothing, so there is no surface to ask about.
      if (rec.captured.assemblies < 1) continue;
      ++graded;
      if (rec.pinchedVerts > 0)
        pinched.push_back(pose.name + "(" + std::to_string(rec.pinchedVerts) +
                          ")");
    }
  // NOT A COUNT PIN - the list, by name, so an added pose cannot make this
  // green by moving the total.
  EXPECT_TRUE(pinched.empty())
      << "poses whose PRE-CLEANUP surface needs SplitPinchedVerts: " << [&] {
           std::string s;
           for (const std::string& n : pinched) s += n + " ";
           return s;
         }();
  // AND IT GRADED A REAL POPULATION rather than skipping everything.
  //
  // WHERE THE COUNTER'S LIVENESS NOW COMES FROM, 2026-08-21. This used to say
  // "the counter can fire - `TwoButtJointsMeetingAtOnePointNeedThePinchRepair`
  // reads 1 through this same function". That witness now reads ZERO, because
  // the producer keeps its two fans apart, so it is no longer the proof that
  // `CountPinchedVerts` is capable of a nonzero answer. The proof moved to
  // `PinchData.WhatEveryPublicQueryReadsOnAPinchedSurface`, which welds this
  // witness's two origin records back into one and reads 1 off the result -
  // a positive control that survives the producer being right. Without it an
  // empty list here would be indistinguishable from a counter that cannot
  // count ([[both-witnesses-agreed-and-neither-could-disagree]]).
  EXPECT_GT(graded, 1000);
}

// ===========================================================================
// cru-pinch-data, 2026-08-14. IS A PINCHED VERTEX A DEFENSIBLE OUTPUT?
//
// RESEARCH ONLY - nothing here changes `MeetsBar()` or any pinned expectation.
// The question the owner refused to let the orchestrator settle from first
// principles: two solids meeting at exactly one point genuinely HAVE a pinch
// there (two cones joined at their apex), so rejecting a pinch at the
// pre-cleanup bar might reject a TRUE output. THE DECISIVE TEST IS WHETHER
// ANYTHING DOWNSTREAM MINDS.
//
// THE THREE READINGS, and B is what makes the comparison honest: the only
// difference between A and B is the REPAIR, so anything that differs between
// them is the pinch and not the decimation.
//
//   A - the operator's published surface with the WHOLE cleanup skipped
//       (the hook's `skip` reading: no repair, no decimation).
//   B - A with `SplitPinchedVerts()` applied and nothing else. Repair only.
//   C - the operator's actual shipped output (repair AND decimation).
// ===========================================================================

namespace {

/// One reading of a surface, taken through the PUBLIC API a caller would use.
struct Downstream {
  bool ok = false;
  std::string note;
  size_t numVert = 0;
  size_t numTri = 0;
  int pinched = 0;
  bool isManifold = false;
  bool is2Manifold = false;
  int status = -999;
  double volume = 0.0;
  double area = 0.0;
  int genus = 0;
  size_t comps = 0;
  bool selfIntersecting = false;
};

Downstream Read(const Impl& s) {
  Downstream d;
  d.numVert = s.NumVert();
  d.numTri = s.NumTri();
  d.pinched = CountPinchedVerts(s);
  d.isManifold = s.IsManifold();
  d.is2Manifold = s.Is2Manifold();
  const Manifold m = Manifold::FromImpl(std::make_shared<Impl>(s));
  d.status = static_cast<int>(m.Status());
  d.volume = m.Volume();
  d.area = m.SurfaceArea();
  d.genus = m.Genus();
  d.comps = m.Decompose().size();
  d.selfIntersecting = s.IsSelfIntersecting();
  d.ok = true;
  return d;
}

std::ostream& operator<<(std::ostream& o, const Downstream& d) {
  o << "V=" << d.numVert << " T=" << d.numTri << " pinch=" << d.pinched
    << " isM=" << d.isManifold << " is2M=" << d.is2Manifold
    << " status=" << d.status << " vol=" << d.volume << " area=" << d.area
    << " genus=" << d.genus << " comps=" << d.comps
    << " selfX=" << d.selfIntersecting;
  return o;
}

b3pose::Pose TwoButtPose() {
  using manifold::vec3;
  const vec3 o(0, 0, 0);
  return {
      "witness.twobutt",
      {{{b3pose::Tet(o, vec3(-2, -2, -2), vec3(0, -2, -2), vec3(0, 2, -2))},
        {}},
       {{b3pose::Tet(o, vec3(0, -2, -2), vec3(2, -2, -2), vec3(0, 2, -2))}, {}},
       {{b3pose::Tet(o, vec3(2, -2, 2), vec3(2, 0, 2), vec3(-2, 0, 2))}, {}},
       {{b3pose::Tet(o, vec3(2, 0, 2), vec3(2, 2, 2), vec3(-2, 0, 2))}, {}}}};
}

/// How many vertices of `s` sit at exactly `p`, bit for bit.
int VertsAt(const Impl& s, manifold::vec3 p) {
  int n = 0;
  for (size_t v = 0; v < s.NumVert(); ++v)
    if (s.vertPos_[v].x == p.x && s.vertPos_[v].y == p.y &&
        s.vertPos_[v].z == p.z)
      ++n;
  return n;
}

/// The same pinch question asked of a `MeshGL64` DIRECTLY, so a boolean's
/// output can be graded without passing it back through the ingest gate (which
/// runs `CleanupTopology` and would repair the very thing being measured).
/// Returns -1 if the mesh is not even-manifold, so a pinch count of 0 cannot
/// be confused with "the walk could not run".
int CountPinchedVertsMesh(const manifold::MeshGL64& m) {
  const size_t V = m.NumVert();
  const size_t T = m.NumTri();
  if (T == 0) return 0;
  std::vector<int> remap(V);
  for (size_t v = 0; v < V; ++v) remap[v] = static_cast<int>(v);
  for (size_t i = 0; i < m.mergeFromVert.size(); ++i)
    remap[m.mergeFromVert[i]] = static_cast<int>(m.mergeToVert[i]);
  std::vector<int> start(3 * T), end(3 * T);
  std::map<std::pair<int, int>, int> byPair;
  for (size_t t = 0; t < T; ++t)
    for (int k = 0; k < 3; ++k) {
      const int a = remap[m.triVerts[3 * t + k]];
      const int b = remap[m.triVerts[3 * t + (k + 1) % 3]];
      start[3 * t + k] = a;
      end[3 * t + k] = b;
      if (!byPair.emplace(std::make_pair(a, b), static_cast<int>(3 * t + k))
               .second)
        return -1;
    }
  std::vector<int> pair(3 * T, -1);
  for (size_t h = 0; h < 3 * T; ++h) {
    auto it = byPair.find({end[h], start[h]});
    if (it == byPair.end()) return -1;
    pair[h] = it->second;
  }
  auto Next = [](int h) { return 3 * (h / 3) + (h + 1) % 3; };
  std::vector<std::set<int>> fans(V);
  for (size_t h = 0; h < 3 * T; ++h) {
    int cur = static_cast<int>(h);
    int least = cur;
    do {
      cur = Next(pair[cur]);
      least = std::min(least, cur);
    } while (cur != static_cast<int>(h));
    fans[start[h]].insert(least);
  }
  int pinched = 0;
  for (const std::set<int>& f : fans)
    if (f.size() > 1) ++pinched;
  return pinched;
}

/// Run the operator on `pose`, returning READING TWO (cleanup skipped) in
/// `raw` and the shipped output in `shipped`.
void RunBothWays(const b3pose::Pose& pose, Impl* raw, Impl* shipped,
                 bool* rawResolved, bool* shippedResolved) {
  const Impl input = b3pose::PoseInput(pose);
  HookState& state = Hook();

  state.calls = 0;
  state.skip = false;
  state.snapshot = Impl();
  state.armed = true;
  bool res = false;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { *shipped = manifold::RemoveOverlaps3D(input, nullptr, &res); });
  state.armed = false;
  *shippedResolved = res && raised.empty();

  state.calls = 0;
  state.skip = true;
  state.snapshot = Impl();
  state.armed = true;
  bool res2 = false;
  const std::string raised2 = b3pose::RunCatchingAssertion(
      [&] { *raw = manifold::RemoveOverlaps3D(input, nullptr, &res2); });
  state.armed = false;
  state.skip = false;
  *rawResolved = res2 && raised2.empty();
}

}  // namespace

// (1) THE THREE READINGS SIDE BY SIDE. Everything a caller can ask through the
// public API, on the pinched surface and on the same surface with ONLY the
// pinch repaired.
TEST(PinchData, WhatEveryPublicQueryReadsOnAPinchedSurface) {
  const b3pose::Pose pose = TwoButtPose();
  Impl raw, shipped;
  bool rawRes = false, shipRes = false;
  RunBothWays(pose, &raw, &shipped, &rawRes, &shipRes);
  ASSERT_TRUE(shipRes);
  ASSERT_TRUE(rawRes);

  Impl repaired = raw;
  repaired.halfedge_.MakeUnique();
  repaired.SplitPinchedVerts();
  repaired.CalculateVertNormals();

  const Downstream A = Read(raw);
  const Downstream B = Read(repaired);
  const Downstream C = Read(shipped);
  std::cout << "[PINCH-DATA] A raw-no-cleanup   " << A << "\n";
  std::cout << "[PINCH-DATA] B repair-only      " << B << "\n";
  std::cout << "[PINCH-DATA] C shipped          " << C << "\n";
  std::cout << "[PINCH-DATA] verts at origin: A=" << VertsAt(raw, {0, 0, 0})
            << " B=" << VertsAt(repaired, {0, 0, 0})
            << " C=" << VertsAt(shipped, {0, 0, 0}) << "\n";
  // A AGREES WITH B ON EVERY READING NOW, AND THAT IS THE GAP CLOSING. The
  // text here used to say "if a later change makes A agree with B on genus and
  // components, the gap has closed and the right edit is to say what closed
  // it." It has, and what closed it is `AssembleRetainedSurface`'s `byPos`
  // weld keying on POSITION AND FAN rather than position alone (2026-08-21,
  // `cru-claude-fanland`, landing `cru-codex-pinchwitness`'s diagnosis).
  //
  // SO THE REPAIR HAS NOTHING LEFT TO DO ON THIS WITNESS - B is A with
  // `SplitPinchedVerts` run over it, and every field is identical. That is the
  // owner's finish line stated as a measurement rather than as an aspiration:
  // the raw pre-cleanup surface is already what the repaired one used to be.
  EXPECT_EQ(A.pinched, 0);
  EXPECT_EQ(B.pinched, 0);
  EXPECT_EQ(A.genus, -1);
  EXPECT_EQ(B.genus, -1);
  EXPECT_EQ(C.genus, -1);
  EXPECT_EQ(A.comps, 2u);
  EXPECT_EQ(B.comps, 2u);
  EXPECT_EQ(C.comps, 2u);
  // TWO COINCIDENT RECORDS AT THE CONTACT POINT, one per surface fan. This is
  // the owner's ruling of 2026-08-21 stated at the witness: the point-contact
  // SOLID is legitimate, that solid's one-record encoding is not.
  EXPECT_EQ(VertsAt(raw, {0, 0, 0}), 2);
  EXPECT_EQ(VertsAt(repaired, {0, 0, 0}), 2);
  EXPECT_EQ(VertsAt(shipped, {0, 0, 0}), 2);
  // GENUS -1 IS THE LIBRARY'S DOCUMENTED FORMULA OUTSIDE ITS DOCUMENTED
  // DOMAIN, not a defect of ours and not a defect of it. `Manifold::Genus()`
  // is `1 - chi / 2` and its own doc comment says it "is only meaningful for a
  // single mesh, so it is best to call Decompose() first". For `n` closed
  // components of genus `g_i` the whole complex has `chi = 2n - 2*sum(g_i)`,
  // so the formula returns `1 - n + sum(g_i)` - here two spheres give -1. It
  // is NOT the integer division truncating: `chi` is 4, and truncation was the
  // old PINCHED reading's problem, where `chi` was the odd 3. Decomposed, each
  // part reads the 0 a sphere should.
  const std::vector<Manifold> parts =
      Manifold::FromImpl(std::make_shared<Impl>(raw)).Decompose();
  ASSERT_EQ(parts.size(), 2u);
  for (const Manifold& part : parts) EXPECT_EQ(part.Genus(), 0);
  // AND THE PINCH COUNTER IS PROVED ABLE TO ANSWER 1, on this very witness,
  // by welding its two origin records back into the single record the fanless
  // weld used to emit. Without this control `A.pinched == 0` above and the
  // corpus-wide empty list in `NoGeneratedPoseHandsThePinchRepairToTheCleanup`
  // would both be satisfied by a counter that cannot count. Reading 1 here is
  // also the sharpest statement of what the fix changed: the OLD output is
  // exactly this, and it is a pinch.
  manifold::MeshGL64 welded;
  welded.numProp = 3;
  int firstAtOrigin = -1;
  std::vector<uint64_t> remap(raw.NumVert());
  for (size_t v = 0; v < raw.NumVert(); ++v) {
    const manifold::vec3& p = raw.vertPos_[v];
    const bool atOrigin = p.x == 0.0 && p.y == 0.0 && p.z == 0.0;
    if (atOrigin && firstAtOrigin < 0) firstAtOrigin = static_cast<int>(v);
    remap[v] = atOrigin ? static_cast<uint64_t>(firstAtOrigin)
                        : static_cast<uint64_t>(v);
    for (int k : {0, 1, 2}) welded.vertProperties.push_back(p[k]);
  }
  for (size_t t = 0; t < raw.NumTri(); ++t)
    for (int k : {0, 1, 2})
      welded.triVerts.push_back(
          remap[raw.halfedge_.Start(3 * static_cast<int>(t) + k)]);
  std::cout << "[PINCH-WELD] two origin records welded to one: pinch="
            << CountPinchedVertsMesh(welded) << "\n";
  EXPECT_EQ(CountPinchedVertsMesh(welded), 1);
  // AND EVERY OTHER READING AGREES, which is why the class is silent.
  EXPECT_TRUE(A.isManifold);
  EXPECT_TRUE(A.is2Manifold);
  EXPECT_EQ(A.status, 0);
  EXPECT_DOUBLE_EQ(A.volume, B.volume);
  EXPECT_DOUBLE_EQ(A.area, B.area);
  EXPECT_EQ(A.selfIntersecting, B.selfIntersecting);
}

// (2) THE NEXT BOOLEAN. A caller's most likely next move. Four of them, two
// that touch the pinch and two that do not.
TEST(PinchData, DoesTheNextBooleanMindAPinch) {
  const b3pose::Pose pose = TwoButtPose();
  Impl raw, shipped;
  bool rawRes = false, shipRes = false;
  RunBothWays(pose, &raw, &shipped, &rawRes, &shipRes);
  ASSERT_TRUE(rawRes);
  Impl repaired = raw;
  repaired.halfedge_.MakeUnique();
  repaired.SplitPinchedVerts();
  repaired.CalculateVertNormals();

  const Manifold A = Manifold::FromImpl(std::make_shared<Impl>(raw));
  const Manifold B = Manifold::FromImpl(std::make_shared<Impl>(repaired));
  const Manifold C = Manifold::FromImpl(std::make_shared<Impl>(shipped));

  // A slab straddling the origin, so its faces pass THROUGH the pinch.
  const Manifold slab = Manifold::Cube({8, 8, 1}, true).Translate({0, 0, 0});
  // A cube well away from everything.
  const Manifold far = Manifold::Cube({1, 1, 1}, true).Translate({20, 20, 20});
  // A cube whose CORNER is exactly the pinch point.
  const Manifold corner =
      Manifold::Cube({1, 1, 1}, true).Translate({0.5, 0.5, 0.5});

  struct Case {
    const char* name;
    Manifold m;
  };
  const std::vector<Case> ops = {{"A", A}, {"B", B}, {"C", C}};
  // THE FINDING IS AN EQUALITY: the next boolean answers the same on the
  // pinched surface as on the repaired one, because its own tail runs
  // `SplitPinchedVerts` before anyone can see the difference. Keyed by
  // "<reading> <op>" so a divergence names itself.
  std::map<std::string, std::string> seen;
  for (const Case& c : ops) {
    const std::vector<std::pair<const char*, Manifold>> results = {
        {"+far", c.m + far},
        {"^slab", c.m ^ slab},
        {"-slab", c.m - slab},
        {"+corner", c.m + corner}};
    for (const auto& r : results) {
      const manifold::MeshGL64 rm = r.second.GetMeshGL64();
      std::ostringstream key;
      key << r.second.Volume() << "|" << r.second.SurfaceArea() << "|"
          << r.second.Genus() << "|" << r.second.Decompose().size() << "|"
          << rm.NumTri() << "|" << rm.NumVert() << "|"
          << CountPinchedVertsMesh(rm) << "|"
          << static_cast<int>(r.second.Status());
      auto it = seen.find(r.first);
      if (it == seen.end())
        seen.emplace(r.first, key.str());
      else
        EXPECT_EQ(it->second, key.str())
            << "reading " << c.name << " diverges on " << r.first;
      // The output of a boolean is never pinched - the tail repairs it.
      EXPECT_EQ(CountPinchedVertsMesh(rm), 0) << c.name << " " << r.first;
      std::cout << "[PINCH-BOOL] " << c.name << " " << r.first
                << " vol=" << r.second.Volume()
                << " area=" << r.second.SurfaceArea()
                << " genus=" << r.second.Genus()
                << " comps=" << r.second.Decompose().size()
                << " T=" << rm.NumTri() << " V=" << rm.NumVert()
                << " pinch=" << CountPinchedVertsMesh(rm)
                << " st=" << static_cast<int>(r.second.Status()) << "\n";
    }
  }
}

// (3) THE EXPORT / ROUND TRIP. Does the pinch survive `GetMeshGL64` and a
// re-import, and does the import gate reject it?
TEST(PinchData, DoesTheExportRoundTripMindAPinch) {
  const b3pose::Pose pose = TwoButtPose();
  Impl raw, shipped;
  bool rawRes = false, shipRes = false;
  RunBothWays(pose, &raw, &shipped, &rawRes, &shipRes);
  ASSERT_TRUE(rawRes);
  Impl repaired = raw;
  repaired.halfedge_.MakeUnique();
  repaired.SplitPinchedVerts();
  repaired.CalculateVertNormals();

  const std::vector<std::pair<const char*, Impl>> cases = {
      {"A", raw}, {"B", repaired}, {"C", shipped}};
  for (const auto& c : cases) {
    const Manifold m = Manifold::FromImpl(std::make_shared<Impl>(c.second));
    const manifold::MeshGL64 mgl = m.GetMeshGL64();
    const Manifold back(mgl);
    const Impl bi(back.GetMeshGL64());
    // A ROUND TRIP IS NOT AN IDENTITY ON A PINCHED SURFACE: the ingest gate
    // splits the vertex and reports `Error::NoError` while doing it.
    EXPECT_EQ(CountPinchedVertsMesh(back.GetMeshGL64()), 0) << c.first;
    EXPECT_EQ(static_cast<int>(back.Status()), 0) << c.first;
    EXPECT_EQ(bi.NumVert(), 10u) << c.first;
    EXPECT_EQ(back.Genus(), -1) << c.first;
    EXPECT_EQ(back.Decompose().size(), 2u) << c.first;
    std::cout << "[PINCH-TRIP] " << c.first << " exported V=" << mgl.NumVert()
              << " T=" << mgl.NumTri() << " -> reimported V=" << bi.NumVert()
              << " T=" << bi.NumTri() << " pinch=" << CountPinchedVerts(bi)
              << " status=" << static_cast<int>(back.Status())
              << " vol=" << back.Volume() << " area=" << back.SurfaceArea()
              << " genus=" << back.Genus()
              << " comps=" << back.Decompose().size() << "\n";
  }
}

// (4) `Simplify` / the repair pass itself. Does the library's own decimator
// terminate on the pinched surface, and what does it produce?
TEST(PinchData, DoesSimplifyMindAPinch) {
  const b3pose::Pose pose = TwoButtPose();
  Impl raw, shipped;
  bool rawRes = false, shipRes = false;
  RunBothWays(pose, &raw, &shipped, &rawRes, &shipRes);
  ASSERT_TRUE(rawRes);
  Impl repaired = raw;
  repaired.halfedge_.MakeUnique();
  repaired.SplitPinchedVerts();
  repaired.CalculateVertNormals();

  const std::vector<std::pair<const char*, Impl>> cases = {
      {"A", raw}, {"B", repaired}, {"C", shipped}};
  for (const auto& c : cases) {
    const Manifold m = Manifold::FromImpl(std::make_shared<Impl>(c.second));
    const Manifold s = m.Simplify(0);
    const Impl si(s.GetMeshGL64());
    EXPECT_EQ(CountPinchedVerts(si), 0) << c.first;
    EXPECT_NEAR(s.Volume(), 32.0 / 3.0, 1e-12) << c.first;
    std::cout << "[PINCH-SIMP] " << c.first << " V=" << si.NumVert()
              << " T=" << si.NumTri() << " pinch=" << CountPinchedVerts(si)
              << " vol=" << s.Volume()
              << " status=" << static_cast<int>(s.Status()) << "\n";
  }
}

// (5) WHAT DOES THE LIBRARY'S OWN BOOLEAN ANSWER FOR A POINT CONTACT? This is
// the precedent question asked of the code rather than of the documentation.
TEST(PinchData, WhatUpstreamsOwnBooleanEmitsForAPointContact) {
  // The same four tets, unioned by `BatchBoolean` instead of by the operator.
  const Manifold truth = b3pose::TruthSolid(TwoButtPose());
  const Impl ti(truth.GetMeshGL64());
  std::cout << "[PINCH-UP] twobutt BatchBoolean V=" << ti.NumVert()
            << " T=" << ti.NumTri() << " pinch=" << CountPinchedVerts(ti)
            << " vertsAtOrigin=" << VertsAt(ti, {0, 0, 0})
            << " vol=" << truth.Volume() << " genus=" << truth.Genus()
            << " comps=" << truth.Decompose().size() << "\n";

  // Two cubes sharing exactly one CORNER, through `operator+`.
  const Manifold a = Manifold::Cube({1, 1, 1}, false);
  const Manifold b = Manifold::Cube({1, 1, 1}, false).Translate({1, 1, 1});
  const Manifold ab = a + b;
  const Impl abi(ab.GetMeshGL64());
  std::cout << "[PINCH-UP] corner cubes a+b V=" << abi.NumVert()
            << " T=" << abi.NumTri() << " pinch=" << CountPinchedVerts(abi)
            << " vertsAt(1,1,1)=" << VertsAt(abi, {1, 1, 1})
            << " vol=" << ab.Volume() << " area=" << ab.SurfaceArea()
            << " genus=" << ab.Genus() << " comps=" << ab.Decompose().size()
            << "\n";

  // Two cubes sharing exactly one EDGE, for contrast.
  const Manifold c = Manifold::Cube({1, 1, 1}, false).Translate({1, 1, 0});
  const Manifold ac = a + c;
  const Impl aci(ac.GetMeshGL64());
  std::cout << "[PINCH-UP] edge cubes a+c V=" << aci.NumVert()
            << " T=" << aci.NumTri() << " pinch=" << CountPinchedVerts(aci)
            << " vol=" << ac.Volume() << " area=" << ac.SurfaceArea()
            << " genus=" << ac.Genus() << " comps=" << ac.Decompose().size()
            << "\n";

  // And the same corner contact handed to the library as ONE mesh, which is
  // what our operator is given: does the INGEST gate reject a pinch?
  // Built from bare positions and triangles so no run/faceID metadata can
  // fail the import for an unrelated reason.
  manifold::MeshGL64 both;
  both.numProp = 3;
  const manifold::MeshGL64 ag = a.GetMeshGL64();
  const manifold::MeshGL64 bg = b.GetMeshGL64();
  for (double x : ag.vertProperties) both.vertProperties.push_back(x);
  for (uint64_t t : ag.triVerts) both.triVerts.push_back(t);
  const uint64_t off = ag.NumVert();
  for (double x : bg.vertProperties) both.vertProperties.push_back(x);
  for (uint64_t t : bg.triVerts) both.triVerts.push_back(t + off);
  const Manifold joined(both);
  std::cout << "[PINCH-UP] two shells as one mesh: status="
            << static_cast<int>(joined.Status()) << " vol=" << joined.Volume()
            << " comps=" << joined.Decompose().size() << "\n";

  // THIS LIBRARY'S OWN ENCODING OF A POINT CONTACT IS TWO COINCIDENT VERTICES,
  // asked three ways. If any of these ever reads ONE vertex with a pinch, the
  // library has changed its answer and the pre-cleanup question changes with
  // it.
  EXPECT_EQ(VertsAt(ti, {0, 0, 0}), 2);
  EXPECT_EQ(CountPinchedVerts(ti), 0);
  EXPECT_EQ(truth.Genus(), -1);
  EXPECT_EQ(truth.Decompose().size(), 2u);
  EXPECT_EQ(VertsAt(abi, {1, 1, 1}), 2);
  EXPECT_EQ(CountPinchedVerts(abi), 0);
  EXPECT_EQ(ab.Decompose().size(), 2u);
  // AND TWO DISJOINT SHELLS IN ONE MESH ARE A LEGAL `Manifold`, so "we had to
  // weld or we could not represent it" is false.
  EXPECT_EQ(static_cast<int>(joined.Status()), 0);
  EXPECT_EQ(joined.Decompose().size(), 2u);
}

// (6) UPSTREAM'S OWN PINCHED-VERTEX TEST, verbatim from
// `test/manifold_test.cpp` (`Manifold, PinchedVert`, added by the same commit
// that added `SplitPinchedVerts` - `96c57c05`, "Fix Merge manifoldness issues
// (#481)"). It asserts `Error::NoError`, which reads as "a pinch is legal
// input". The question this probe asks is whether it is legal because the
// library ACCEPTS it or because the ingest REPAIRS it.
TEST(PinchData, DoesTheIngestGateAcceptOrRepairAPinch) {
  manifold::MeshGL64 shape;
  shape.numProp = 3;
  const std::vector<manifold::vec3> pos = {
      {0, 0, 0},   {1, 1, 0},  {1, -1, 0}, {-0.00001, 0, 0},
      {-1, -1, 0}, {-1, 1, 0}, {0, 0, 2},  {0, 0, -2}};
  for (const manifold::vec3& p : pos)
    for (int k : {0, 1, 2}) shape.vertProperties.push_back(p[k]);
  const std::vector<std::array<uint64_t, 3>> tris = {
      {0, 2, 6}, {2, 1, 6}, {1, 0, 6}, {4, 3, 6}, {3, 5, 6},
      {5, 4, 6}, {2, 0, 4}, {0, 3, 4}, {3, 0, 1}, {3, 1, 5},
      {7, 2, 4}, {7, 4, 5}, {7, 5, 1}, {7, 1, 2}};
  for (const auto& t : tris)
    for (uint64_t v : t) shape.triVerts.push_back(v);

  std::cout << "[PINCH-IN] as handed to the library: V=" << shape.NumVert()
            << " T=" << shape.NumTri()
            << " pinch=" << CountPinchedVertsMesh(shape) << "\n";
  const Manifold touch(shape);
  const manifold::MeshGL64 out = touch.GetMeshGL64();
  std::cout << "[PINCH-IN] after ingest: status="
            << static_cast<int>(touch.Status()) << " V=" << out.NumVert()
            << " T=" << out.NumTri() << " pinch=" << CountPinchedVertsMesh(out)
            << " genus=" << touch.Genus()
            << " comps=" << touch.Decompose().size()
            << " vol=" << touch.Volume() << "\n";

  // THE POINT OF THE PROBE. Upstream's test asserts `Error::NoError`, which
  // reads as "a pinch is legal input". It is legal because the ingest REPAIRS
  // it: eight vertices in, nine out, no diagnostic of any kind.
  EXPECT_EQ(CountPinchedVertsMesh(shape), 1);
  EXPECT_EQ(shape.NumVert(), 8u);
  EXPECT_EQ(static_cast<int>(touch.Status()), 0);
  EXPECT_EQ(out.NumVert(), 9u);
  EXPECT_EQ(CountPinchedVertsMesh(out), 0);
}

// (7) THE VERTEX NORMAL. `src/impl.h` says the ingest must split pinched verts
// "before calculating vertex normals, because the algorithm doesn't work with
// pinched verts". `CalculateVertNormals` picks the LEAST halfedge at each
// vertex and walks ONE fan, so on a pinch it averages one cone and hands that
// answer to the other cone's triangles too. Measured rather than asserted.
TEST(PinchData, WhatVertexNormalAPinchGets) {
  const b3pose::Pose pose = TwoButtPose();
  Impl raw, shipped;
  bool rawRes = false, shipRes = false;
  RunBothWays(pose, &raw, &shipped, &rawRes, &shipRes);
  ASSERT_TRUE(rawRes);
  Impl repaired = raw;
  repaired.halfedge_.MakeUnique();
  repaired.SplitPinchedVerts();
  repaired.CalculateVertNormals();

  for (size_t v = 0; v < raw.NumVert(); ++v) {
    if (raw.vertPos_[v] != manifold::vec3(0, 0, 0)) continue;
    std::cout << "[PINCH-N] pinched vert " << v << " normal ("
              << raw.vertNormal_[v].x << ", " << raw.vertNormal_[v].y << ", "
              << raw.vertNormal_[v].z << ")\n";
  }
  std::vector<manifold::vec3> repairedNormals;
  for (size_t v = 0; v < repaired.NumVert(); ++v) {
    if (repaired.vertPos_[v] != manifold::vec3(0, 0, 0)) continue;
    repairedNormals.push_back(repaired.vertNormal_[v]);
    std::cout << "[PINCH-N] repaired vert " << v << " normal ("
              << repaired.vertNormal_[v].x << ", " << repaired.vertNormal_[v].y
              << ", " << repaired.vertNormal_[v].z << ")\n";
  }
  // THE REPAIR PRODUCES TWO NORMALS POINTING NEARLY OPPOSITE WAYS. The pinch
  // produces ONE, and the second cone's triangles read the first cone's
  // answer. `src/impl.h` says the normal algorithm "doesn't work with pinched
  // verts"; this is that sentence measured.
  ASSERT_EQ(repairedNormals.size(), 2u);
  const double d = manifold::la::dot(repairedNormals[0], repairedNormals[1]);
  EXPECT_LT(d, -0.9) << "the two cones' normals should nearly oppose";
}

// (8) THE EULER CHARACTERISTIC, which is the reading that does not depend on
// any convention of this library. A closed orientable surface has
// `chi = 2 - 2g`, always EVEN. `Manifold::Genus()` is `1 - chi / 2` in INTEGER
// arithmetic (`src/manifold.cpp`), so an odd `chi` is truncated silently.
//
// THE ODD `chi` IS GONE as of 2026-08-21 - see the derivation at the bottom of
// this test. It is kept as a test because parity is the cheapest statement of
// "we published a closed surface", and because the number it now pins, 4, is
// the one an emitted PINCH would break by exactly one.
TEST(PinchData, TheEulerCharacteristicOfAPinchedComplex) {
  const b3pose::Pose pose = TwoButtPose();
  Impl raw, shipped;
  bool rawRes = false, shipRes = false;
  RunBothWays(pose, &raw, &shipped, &rawRes, &shipRes);
  ASSERT_TRUE(rawRes);
  Impl repaired = raw;
  repaired.halfedge_.MakeUnique();
  repaired.SplitPinchedVerts();
  repaired.CalculateVertNormals();
  const std::vector<std::pair<const char*, Impl>> cases = {
      {"A raw", raw}, {"B repaired", repaired}, {"C shipped", shipped}};
  std::vector<int> chis;
  for (const auto& c : cases) {
    const int V = static_cast<int>(c.second.NumVert());
    const int E = static_cast<int>(c.second.halfedge_.size() / 2);
    const int F = static_cast<int>(c.second.NumTri());
    const int chi = V - E + F;
    std::cout << "[PINCH-CHI] " << c.first << " V=" << V << " E=" << E
              << " F=" << F << " chi=" << chi
              << (chi % 2 == 0 ? " (even)" : " (ODD - NOT A CLOSED SURFACE)")
              << " Genus()=" << (1 - chi / 2) << "\n";
    chis.push_back(chi);
  }
  // A CLOSED ORIENTABLE SURFACE HAS `chi = 2 - 2g`, ALWAYS EVEN. This is the
  // one reading that depends on no convention of this library and no CAD
  // kernel's taste, and it is the reason this test outlives the defect: it can
  // say "closed" or "not closed" without asking anything about genus.
  //
  // ALL THREE READ 4 NOW, AND 4 IS DERIVED RATHER THAN OBSERVED. Each solid is
  // two tetrahedra butt-jointed on a shared triangle, and that exactly
  // coincident opposite-facing pair fuses, so the wall goes: 5 vertices,
  // 2 * 4 - 2 = 6 triangles, 3 * 6 / 2 = 9 edges, `chi = 5 - 9 + 6 = 2`, a
  // sphere. The output is the two of them meeting only at the origin, where
  // each fan keeps its own record, so `V = 10`, `F = 12`, `E = 18` and
  // `chi = 10 - 18 + 12 = 4 = 2 + 2`.
  //
  // `chis[0]` WAS 3, AND ODD, AND THAT WAS THE DEFECT. The old raw surface
  // shared ONE record between the two fans, which is one vertex fewer, so
  // `chi` came out 3 - not a closed surface at all - and `Manifold::Genus()`
  // (`1 - chi / 2` in INTEGER arithmetic) truncated the resulting -0.5 to 0 in
  // silence. Both halves of that are gone: the complex is closed, and with an
  // even `chi` the integer division truncates nothing.
  ASSERT_EQ(chis.size(), 3u);
  EXPECT_EQ(chis[0], 4);
  EXPECT_EQ(chis[0] % 2, 0) << "the emitted complex must be a closed surface";
  EXPECT_EQ(chis[1], 4);
  EXPECT_EQ(chis[2], 4);
}

// (9) DOES THE DECIMATOR ITSELF MIND? `src/edge_op.cpp` says pinched verts
// "must be removed before edge collapse", and `RemoveDegenerates` (which
// replaced `SimplifyTopology` upstream, #1790) runs `CleanupTopology()` (the
// repair) BEFORE its short-edge collapse, `SwapDegenerateEdges` and colinear
// collapse. `UpdateVert` carries a
// `DEBUG_ASSERT(current != startEdge, logicErr, "infinite loop in decimator!")`
// which is the enforcement of that ordering. This runs the decimation steps
// DIRECTLY on the pinched surface with the repair skipped, with the tolerance
// raised so the collapse paths actually fire. RUN IT UNDER A TIMEOUT - the
// failure mode this is looking for is a HANG, not a red.
TEST(PinchData, DoesTheDecimatorMindAPinch) {
  const b3pose::Pose pose = TwoButtPose();
  Impl raw, shipped;
  bool rawRes = false, shipRes = false;
  RunBothWays(pose, &raw, &shipped, &rawRes, &shipRes);
  ASSERT_TRUE(rawRes);
  for (const double tol : {0.0, 0.5, 1.5, 3.0}) {
    Impl s = raw;
    s.halfedge_.MakeUnique();
    s.epsilon_ = tol;
    std::cout << "[PINCH-DEC] tol=" << tol << " in V=" << s.NumVert()
              << " T=" << s.NumTri() << " pinch=" << CountPinchedVerts(s)
              << std::flush;
    // UPSTREAM'S DECIMATION WITH ITS REPAIR SKIPPED. #1790/#1869 replaced
    // `CollapseShortEdges` / `CollapseColinearEdges` / `SwapDegenerates` with
    // `RemoveDegenerates`, whose body is `CleanupTopology()` then the three
    // steps below; these are those steps, in its order, without the repair.
    {
      manifold::Vec<int> scratch;
      const int numHalfedge = s.halfedge_.size();
      for (int edge = 0; edge < numHalfedge; ++edge) {
        if (!s.halfedge_.Valid(edge) ||
            manifold::la::length2(s.vertPos_[s.halfedge_.End(edge)] -
                                  s.vertPos_[s.halfedge_.Start(edge)]) >
                s.epsilon_ * s.epsilon_)
          continue;
        s.CollapseDegenerate(
            s.halfedge_.IsForward(edge) ? edge : s.halfedge_.Pair(edge),
            scratch);
      }
      s.SwapDegenerateEdges(scratch, false);
      for (int edge = 0; edge < static_cast<int>(s.halfedge_.size()); ++edge)
        if (s.halfedge_.Valid(edge) && s.Colinear(edge))
          s.CollapseDegenerate(edge, scratch);
    }
    std::cout << " -> out V=" << s.NumVert() << " T=" << s.NumTri()
              << " isM=" << s.IsManifold() << " is2M=" << s.Is2Manifold()
              << " pinch=" << (s.IsManifold() ? CountPinchedVerts(s) : -1)
              << "\n";
  }
}

// `gyroid.self`'S RAW SURFACE MEETS THE BAR. It resolves at its own numbering
// with `sym = 0`, genus and components equal to the truth's and a clean second
// pass, and the surface handed to the cleanup is `IsManifold`, `Is2Manifold`
// and has no pinched vertex. It did not until `Kernel12` placed a crossing
// whose two bracket gaps are both inside `TieTol` by the move
// (`PlaceByTheMove`, `src/boolean3.cpp`): `Intersect`'s `0/0 -> aR` put edge
// `e`'s crossing with a sliver of the other part's coplanar bottom facet at
// the bits of `e`'s real crossing with the wall beside it, the two faces
// either side of `e` each welded the zero-width slit between those two
// coincident vertices, and one edge carried four halfedges (ledger
// `valid=0`). Renumbered, the pose still raises
// `kTriplePointOnAllThreeSegments`, a different site and mechanism (a rounded
// side test inside one part's flat facet).
TEST(PreCleanupAudit, TheGyroidSelfPoseMeetsTheBarBeforeTheCleanup) {
  const std::vector<b3pose::Pose> sample = b3pose::SamplePoses();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : sample)
    if (p.name == "gyroid.self") pose = &p;
  ASSERT_NE(pose, nullptr) << "gyroid.self is no longer generated";
  const Manifold truth = b3pose::TruthSolid(*pose);
  const PreCleanupRecord rec = RunPreCleanupPose(*pose, truth.Volume(), truth);
  ASSERT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_TRUE(rec.captured.isManifold);
  EXPECT_TRUE(rec.captured.is2Manifold)
      << "the surface handed to the cleanup is not 2-manifold";
  EXPECT_EQ(rec.pinchedVerts, 0);
}

// ONE PART, GRADED AGAINST AN EXACT TRUTH AT BOTH NUMBERINGS: no raise,
// resolved, the captured and the cleanup-skipped surfaces meet the bar, no
// pinched vertex, `|sym|` within the band, ledger bit ok, the truth's genus,
// one component. `premises` asserts what the pose is built to be, per
// numbering, before it is run.
void ExpectOnePartPoseMeetsTheBar(
    const b3pose::Pose& pose, double truthVolume, int truthGenusWanted,
    const char* tag,
    const std::function<void(const Impl&, const std::string&)>& premises) {
  const Manifold truth = b3pose::TruthSolid(pose);
  const double band = kVolumeRelBand * std::max(truthVolume, 1.0);
  ASSERT_LE(std::abs(truth.Volume() - truthVolume), band)
      << "the truth oracle does not agree with the exact union";
  const int truthGenus = truth.Genus();
  EXPECT_EQ(truthGenus, truthGenusWanted);
  for (const bool renumbered : {false, true}) {
    const std::string name = pose.name + (renumbered ? " renumbered" : "");
    const Impl in = b3pose::PoseInputAt(pose, renumbered);
    EXPECT_EQ(manifold::SelfMoveParts(in).count, 1) << name;
    premises(in, name);
    const PreCleanupRecord rec =
        RunPreCleanupPose(pose, truthVolume, truth, renumbered);
    std::cout << tag << " " << name << " res=" << rec.resolved << " raise=["
              << rec.raisedAt.substr(0, 80)
              << "] captured=" << rec.captured.MeetsBar()
              << " skipped=" << rec.skipped.MeetsBar()
              << " pinched=" << rec.pinchedVerts
              << " sym=" << rec.symmetricDifference << "\n";
    EXPECT_FALSE(rec.Raised()) << name << " raise=[" << rec.raisedAt << "]";
    EXPECT_TRUE(rec.resolved) << name;
    if (!rec.resolved) continue;
    EXPECT_TRUE(rec.captured.MeetsBar())
        << name << ": the surface handed to the cleanup";
    EXPECT_TRUE(rec.skipped.resolvedHere)
        << name << " raw raise=[" << rec.rawRaisedAt << "]";
    EXPECT_TRUE(rec.skipped.MeetsBar())
        << name << ": the surface published with the cleanup skipped";
    EXPECT_EQ(rec.pinchedVerts, 0) << name;
    EXPECT_LE(std::abs(rec.symmetricDifference), band) << name;
    EXPECT_TRUE(rec.row.ok) << name;
    if (rec.row.ok) {
      EXPECT_EQ(rec.row.genus, truthGenus) << name;
      EXPECT_EQ(rec.row.comp, 1) << name;
    }
  }
}

// TWO APEX VERTICES OF ONE PART AT ONE POSITION. The premises the shared-
// vertex charge rests on, as the parity control
// `SharedPosition.OnePartPyramidsOweTheirCommonApexAnEnd` asserts them:
// exactly one shared position, and either both copies' vertex normals
// `(0,0,1)` (more than three face planes at each apex, so the move's
// displacement there IS the vertex normal and the two are one point after the
// move) or, with `oneMovedPoint` false, one copy with exactly three faces.
void ExpectSharedApexPoseMeetsTheBar(const b3pose::Pose& pose,
                                     double truthVolume, int truthGenusWanted,
                                     const char* tag,
                                     bool oneMovedPoint = true) {
  ExpectOnePartPoseMeetsTheBar(
      pose, truthVolume, truthGenusWanted, tag,
      [&](const Impl& in, const std::string& name) {
        std::vector<std::pair<size_t, size_t>> shared;
        for (size_t u = 0; u < in.NumVert(); ++u)
          for (size_t v = u + 1; v < in.NumVert(); ++v)
            if (in.vertPos_[u] == in.vertPos_[v]) shared.push_back({u, v});
        EXPECT_EQ(shared.size(), 1u) << name;
        for (const auto& [u, v] : shared) {
          if (oneMovedPoint) {
            EXPECT_EQ(in.vertNormal_[u], manifold::vec3(0, 0, 1)) << name;
            EXPECT_EQ(in.vertNormal_[v], manifold::vec3(0, 0, 1)) << name;
          } else {
            // Two points after the move: one copy has exactly three faces, so
            // its displacement is the three-plane offset, not the vertex normal
            // the other copy's eight faces give.
            std::array<int, 2> faces = {0, 0};
            for (size_t h = 0; h < in.halfedge_.size(); ++h) {
              const int s = in.halfedge_.Start(static_cast<int>(h));
              if (s == static_cast<int>(u)) ++faces[0];
              if (s == static_cast<int>(v)) ++faces[1];
            }
            EXPECT_TRUE(std::min(faces[0], faces[1]) == 3 &&
                        std::max(faces[0], faces[1]) > 3)
                << name << " " << faces[0] << " " << faces[1];
          }
        }
      });
}

// THE ONE-PART PYRAMIDS ANSWER THE EXACT UNION, AND THE RAW SURFACE MEETS THE
// BAR, AT BOTH NUMBERINGS (`cru-claude-pyramidfill`, made green by
// `cru-claude-pyramidbuild`).
//
// `sharedpos::OnePartPyramids` is one part with two apex vertices at one
// position (the shape is described at `SharedPosition.OnePartPyramidsOweTheir
// CommonApexAnEnd`, the parity control in `b3_samefacing_dissect_test`). Both
// parity accounts balance, and before the repair the operator then raised
// `kFaceBagFillsExactly` on all eight faces at the apex, each OVER-filled by
// one halfedge.
//
// THE BAG WAS RIGHT AND THE SIZE WAS WRONG. Each apex face keeps two wedges
// joined only at the apex (B's face `(-10,0,-3) (0,-10,-3) (0,0,12)` loses the
// triangle `apex (-6,-2,0) (-2,-6,0)`, which is inside A and touches the face's
// boundary only at the apex), so its retained boundary passes through the apex
// TWICE: 7 halfedges where `SizeOutput` funded 6. The corner term funds a
// corner once (`|i03|`), and a shared-vertex segment end
// (`ChargeSharedVertexSegmentEnds`) reached the parity count and the (5.17)
// writer but not the budget. `AssembleRetainedSurface` now funds the second
// visit (`writtenEndHalfSlots`).
//
// A SECOND DEFECT SAT BEHIND THE FIRST, AND IT WAS WHICH COPY THE WRITER
// NAMES. The charge names each end by the FIRST face's corner, which is B's
// apex copy on all eight pairs, and `AppendNewEdges` gives both faces of a pair
// one edge. So A's four faces carried their own corner edges at A's copy and
// the segment ends at B's: two output vertices at one point, which the
// triangulator bridged with a zero-length edge in each of A's faces. With the
// size repaired alone the solid is right and the surface handed to the cleanup
// is not 2-manifold (one pinched vertex); the assembly now welds the two
// copies' output vertices where a written end joins them. MEASURED, each half
// switched off alone: no budget raises the over-fill again, no weld leaves
// `pinched=1`. The apex cannot be shared by INDEX at the operator's boundary to
// separate the two: the import splits a pinched vertex back into two copies,
// so such an input is this pose again.
//
// THE TRUTH IS EXACT AND TEST-SIDE (`sharedpos::OnePartPyramidsTruthVolume`,
// derived from the parts' coordinates). `b3pose::TruthSolid` is checked
// against it rather than trusted, and supplies the genus and the symmetric
// difference.
TEST(PreCleanupAudit, TheOnePartPyramidsMeetTheBarBeforeTheCleanup) {
  // "A, B and the bridge make one handle."
  ExpectSharedApexPoseMeetsTheBar(sharedpos::OnePartPyramids(),
                                  sharedpos::OnePartPyramidsTruthVolume(), 1,
                                  "PYRAMIDS");
}

// THE SLOT BUDGET'S NAMED GAP, SEARCHED FOR AND NOT REACHED
// (`cru-claude-pyramidbuild`). `AssembleRetainedSurface` used to fund a face
// `floor(k / 2)` further visits to a corner with `k` written shared-vertex
// ends. That is exact when at least one of the face's own source edges there
// is kept (`r >= 1`) and one visit too many when both are buried (`r = 0`,
// `k >= 2`); such a face would read UNDER-filled at `kFaceBagFillsExactly`.
// The budget now funds the visits the face makes, `(r + k) / 2`
// (`CornerVisitExtraHalfSlots`, `cru-claude-shellbuild`), which closes that
// corner by arithmetic; nothing below reaches it, so nothing grades it.
// `r = 0` means the surface passes through itself AT the corner, with both
// of the face's edges inside the other sheet and its middle outside. These
// three poses build exactly that. The first two are
// RED today on an assertion that runs BEFORE the assembly, at both
// numberings and against the library without the budget alike - so they
// stop the search rather than grade the gap:
//   * `StarAndDiamond`: two apex vertices of one part, one point after the
//     move. The buried edges are recorded as pierces of the partner AT the
//     apex, each delivered to both faces of the edge, and on three of the four
//     arms the face across from the one the partner meets there takes it:
//     `kFacePairSegmentParity`.
//   * `StarAndTetra`: the same corner with the two copies two points after
//     the move (three planes at one apex). The partner's edges are recorded
//     going in and out at the apex position: `kFacePairSegmentParity`.
//   * `SelfWindingBipyramid`: ONE vertex, where no record can sit
//     (`DistinctSourcePairs::Admit` rejects a shared index). It raised
//     `kEdgeWalkArrives` until each edge at such a vertex got its own label
//     (`CornerOffsets`), and it now meets the bar.
// When one of them stops raising first, it grades the budget at an `r = 0`
// corner.
TEST(PreCleanupAudit, TheStarAndDiamondPyramidsMeetTheBarBeforeTheCleanup) {
  ExpectSharedApexPoseMeetsTheBar(sharedpos::StarAndDiamond(),
                                  sharedpos::StarAndDiamondTruthVolume(), 1,
                                  "STARDIAMOND");
}

TEST(PreCleanupAudit, TheSelfWindingBipyramidMeetsTheBarBeforeTheCleanup) {
  // One vertex at each apex, and no two vertices at one position.
  ExpectOnePartPoseMeetsTheBar(
      sharedpos::SelfWindingBipyramid(),
      sharedpos::SelfWindingBipyramidTruthVolume(), 0, "SELFWINDING",
      [](const Impl& in, const std::string& name) {
        for (size_t u = 0; u < in.NumVert(); ++u)
          for (size_t v = u + 1; v < in.NumVert(); ++v)
            EXPECT_NE(in.vertPos_[u], in.vertPos_[v]) << name;
      });
}

TEST(PreCleanupAudit, TheStarAndTetraConesMeetTheBarBeforeTheCleanup) {
  ExpectSharedApexPoseMeetsTheBar(sharedpos::StarAndTetra(),
                                  sharedpos::StarAndTetraTruthVolume(), 1,
                                  "STARTETRA", /*oneMovedPoint=*/false);
}

// A RIDGE AND AN EDGE OF ONE PART CROSSING AT ONE POINT, AND NO TWO VERTICES
// AT ONE POSITION (`cru-claude-dedupbits`). The second defect
// `cru-claude-starparity` named behind the star-and-tetra pose, built small.
//
// THE SHAPE. `A` is the tetrahedron apex `(0,0,4)` over the base `(4,0,0)
// (1,1,0) (1,-1,0)`; its ridge `a`, apex to `(4,0,0)`, lies in `y = 0` with
// one face on each side. `B` is the tetrahedron apex `(2,0,3)` over the base
// `(2,0,1) (3,1,1) (1,1,1)`; its edge `b`, `(2,0,1)` to `(2,0,3)`, lies in
// `y = 0` too, with BOTH of its faces in `y >= 0`. `b` starts inside `A` and
// leaves it exactly through `a`, at `P = (2,0,2)`, so `a` and `b` cross at `P`
// and `A n B` is the corner of `B` at `(2,0,1)` cut off by `A`'s face over
// `y >= 0`. The handle (post 1 into `A`'s base, a bar below, post 2 into `B`'s
// base, `B` lifted into place by a warp) makes the input ONE closed shell,
// so the move treats it as one part.
//
// THE EXACT TRUTH, from the coordinates and no boolean. `A`'s face over
// `y >= 0` lies in `x + 3y + z = 4` and `B` lies in `y >= 0`, where that plane
// bounds `A`. Of `B`'s vertices only `(2,0,1)` is below it, so `A n B` is the
// tetrahedron `(2,0,1)`, `P`, `(2.25,0.25,1)`, `(1.5,0.5,1)` (where `B`'s three
// edges at that corner meet the plane), volume `1/24`. `|A| = 3 * 4 / 3 = 4`,
// `|B| = 1 * 2 / 3 = 2/3`, so `|A u B| = 4 + 2/3 - 1/24 = 4.625`. Post 1
// `[3,3.25] x [-1/8,1/8] x [-10.5,1/16]`: `0.66015625`, of which `1/256` is
// inside `A` (its half-width at `x = 3.25`, `z = 1/16` is `0.229`) and
// `1/32` inside the bar. The bar `[2.125,3.375] x [-0.25,1] x [-11,-10]`:
// `1.5625`. Post 2 `[2.25,2.5] x [0.625,0.875] x [-10.5,1.0625]`:
// `0.72265625`, of which `1/32` is inside the bar and `1/256` inside `B`
// (`B`'s section there is `|x - 2| <= y <= (3 - z) / 2`), none inside `A`
// (`A`'s base reaches `y = (4 - x) / 3 < 0.625` at `x >= 2.25`). Total `7.5`.
// Genus 1: `A`, `B` and the handle make one loop.
//
// WHAT IT RAISES TODAY, RENUMBERED ONLY: `kFacePairSegmentParity`, on the two
// pairs of `A`'s `y <= 0` face with `B`'s two faces at `b`. Both pairs meet
// only at `P` in the input (the face is in `y <= 0`, `B` in `y >= 0`, and
// their lines in `y = 0` cross only at `P`); under the move each is a
// zero-length arc whose two ends are `b`'s pierce of `A` and `a`'s pierces of
// `B`, so each must get one start and one end there. `a`'s two pierces of `B`
// tie exactly on their place along `a`, and the edge walk visits a tie in row
// order, which is face index, whichever way the numbering points `a`. At home
// that order is the one the moved ridge meets them in and the arcs close; at
// the other numbering it is reversed, `a`'s two ends carry the same senses as
// `b`'s, and the delivery dedup correctly reads each pair's two ends as one.
//
// WHAT IT WOULD SAY IF THE CLAIM WERE FALSE: the same shape as two parts
// resolves at both numberings (the walk orders a tie into another part by that
// part's winding), and reversing every tied run swaps which numbering raises,
// both measured in the lane notebook. Red until the walk orders a tied run
// within one part the way the move does.
inline b3pose::Pose RidgeThroughAnEdgeOfOnePart() {
  using manifold::vec3;
  const Manifold a = sharedpos::Pyramid(
      {vec3(4, 0, 0), vec3(1, 1, 0), vec3(1, -1, 0)}, vec3(0, 0, 4));
  const Manifold b = sharedpos::Pyramid(
      {vec3(2, 0, 1), vec3(3, 1, 1), vec3(1, 1, 1)}, vec3(2, 0, 3));
  const Manifold post1 =
      sharedpos::Box(vec3(3, -0.125, -10.5), vec3(3.25, 0.125, 0.0625));
  const Manifold bar =
      sharedpos::Box(vec3(2.125, -0.25, -11), vec3(3.375, 1, -10));
  const vec3 post2Lo(2.25, 0.625, -10.5);
  const vec3 post2Hi(2.5, 0.875, 1.0625);
  const Manifold post2 = sharedpos::Box(post2Lo, post2Hi);
  const double shift = 8;
  Manifold joined = Manifold::BatchBoolean(
      {a, post1, bar,
       sharedpos::Box(post2Lo, vec3(post2Hi.x, post2Hi.y, post2Hi.z - shift)),
       b.Translate(vec3(0, 0, -shift))},
      manifold::OpType::Add);
  joined = joined.Warp([shift](vec3& p) {
    const bool onPost1 = p.x >= 2.9 && p.y < 0.5;
    if (!onPost1 && p.z >= -0.5 - shift && p.z <= 3.5 - shift) p.z += shift;
  });
  b3pose::Pose pose;
  pose.name = "dedupbits.ridge.onepart";
  pose.input = joined;
  for (const Manifold& part : {a, b, post1, bar, post2})
    pose.parts.push_back({part, false});
  return pose;
}

TEST(PreCleanupAudit, ARidgeThroughAnEdgeOfOnePartMeetsTheBarBeforeTheCleanup) {
  ExpectOnePartPoseMeetsTheBar(
      RidgeThroughAnEdgeOfOnePart(), 7.5, 1, "RIDGEPOKE",
      [](const Impl& in, const std::string& name) {
        bool ridge = false, edge = false;
        for (size_t u = 0; u < in.NumVert(); ++u)
          for (size_t v = u + 1; v < in.NumVert(); ++v)
            EXPECT_NE(in.vertPos_[u], in.vertPos_[v]) << name;
        for (size_t h = 0; h < in.halfedge_.size(); ++h) {
          const manifold::vec3 s = in.vertPos_[in.halfedge_.Start(h)];
          const manifold::vec3 e = in.vertPos_[in.halfedge_.End(h)];
          ridge = ridge || (s == manifold::vec3(0, 0, 4) &&
                            e == manifold::vec3(4, 0, 0));
          edge = edge ||
                 (s == manifold::vec3(2, 0, 1) && e == manifold::vec3(2, 0, 3));
        }
        EXPECT_TRUE(ridge && edge) << name << ": both edges through P";
      });
}

// A prism: the closed polygon `ring`, counter-clockwise seen from `d`'s side,
// swept along `d`. `capTris` triangulate the ring, counter-clockwise from the
// same side; the sides are one quad per ring edge, split from its low corner.
inline Manifold Prism(const std::vector<manifold::vec3>& ring, manifold::vec3 d,
                      const std::vector<std::array<uint64_t, 3>>& capTris) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  for (const manifold::vec3& off : {manifold::vec3(0.0), d})
    for (const manifold::vec3& p : ring)
      for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k] + off[k]);
  const uint64_t n = ring.size();
  for (uint64_t i = 0; i < n; ++i) {
    const uint64_t j = (i + 1) % n;
    for (const uint64_t v : {i, j, j + n, i, j + n, i + n})
      m.triVerts.push_back(v);
  }
  for (const std::array<uint64_t, 3>& t : capTris) {
    for (const uint64_t v : {t[0], t[2], t[1]}) m.triVerts.push_back(v);
    for (const uint64_t v : {t[0], t[1], t[2]}) m.triVerts.push_back(v + n);
  }
  return Manifold(m);
}

// A RIDGE THROUGH A NOTCH OF ONE PART, AND NO TWO VERTICES AT ONE POSITION
// (`cru-claude-wedgeorder`). The witness above with the pierced wedge turned
// inside out: the tied run sits at a CONCAVE edge.
//
// THE SHAPE. `B` is a block with a V notch: the pentagon `(1,0) (3,0) (3,1.5)
// (2,1) (1,1.5)` in `(x, y)`, swept along `z` from -1 to 1. Its notch bottom
// `h`, `(2,1,-1)` to `(2,1,1)`, is a CONCAVE edge (the notch faces rise at
// slope 1/2 either side). `A` is a triangular prism along `x` from 0 to 4,
// cross-section `(y, z)` = `(1,0) (0.25,0.5625) (0.25,-0.5625)`; its ridge
// `a`, `(0,1,0)` to `(4,1,0)`, crosses `h` at `P = (2,1,0)`, lies inside `B`
// on both sides of `P`, and touches `B`'s surface only there (the notch faces
// are at `y = 1 + |x - 2| / 2`, `A` is at `y <= 1`). The handle (post 1 under
// `A`, a bar, post 2 into `B`, `B` shifted along `y` and warped back) makes
// the input ONE closed shell, so the move treats it as one part.
//
// WHY THE RUN IS AT A CONCAVE WEDGE. One part, so the move offsets every face
// plane outward by the same step: `h` moves `sqrt(1.25)` steps along `y`, `a`
// `1/0.6` steps, so `a` passes `h` on the notch side and crosses BOTH notch
// faces at `P` - a two-record tied run on `a` whose pierced faces share `h`,
// with the stretch between the two crossings in the notch, outside `B`. And
// `h` passes inside `A` and crosses both of `A`'s ridge faces: a second tied
// run, on `h`, at `A`'s CONVEX ridge.
//
// THE EXACT TRUTH, from the coordinates and no boolean. Inside the slab
// `1 <= x <= 3` `A` is below the notch and inside `B`'s other bounds, so
// `A n B` is `A` cut to that slab. `A`'s cross-section is `1.125 * 0.75 / 2 =
// 0.421875`, so `|A| = 1.6875`, `|A n B| = 0.84375`, `|B| = 2.5 * 2 = 5` and
// `|A u B| = 5.84375`. Post 1 `[0.25,0.5] x [-10.5,0.3125] x [-1/8,1/8]`:
// `0.67578125`, of which `1/256` is inside `A` (`A`'s half-width at
// `y = 0.3125` is `0.515625`) and `1/32` inside the bar. The bar
// `[0.125,2.875] x [-11,-10] x [-1/4,1/4]`: `1.375`. Post 2
// `[2.25,2.5] x [-10.5,0.0625] x [-1/8,1/8]`: `0.66015625`, of which `1/32` is
// inside the bar and `1/256` inside `B`, none inside `A` (`A` is at
// `y >= 0.25`). Total `8.484375`. Genus 1.
//
// WHAT IT RAISES, AT EVERY VERTEX ORDER, ONCE THE WALK ORDERS THE TWO RUNS
// BY THEIR WEDGES: the debug check after the delivery, "a row the edge walk
// cancels as one end of a zero-length piece delivers no face-pair end of its
// own". At the true order `a`'s run is the notch, winding 1 -> 0 -> 1, a kept
// stretch of zero length, and the walk cancels the pair - which also
// withdraws their face-pair ends, and the four face pairs of `A`'s ridge
// faces with `B`'s notch faces, meeting only at `P`, are owed one end from
// each edge's crossing. That is the case the check's comment names; the SAME
// TWO SOLIDS AS TWO PARTS raise it too, at every order, with the landed
// multi-part rule ordering both runs exactly as the wedge rule does. Before
// the wedge rule the raise depended on the numbering: the cancelled-row check
// at home, `kFacePairSegmentParity` renumbered (lane notebook, entry 1).
// Red until a cancelled zero-length piece keeps the face-pair ends it owes.
inline b3pose::Pose RidgeThroughANotchOfOnePart() {
  using manifold::vec3;
  const Manifold a =
      Prism({vec3(0, 1, 0), vec3(0, 0.25, 0.5625), vec3(0, 0.25, -0.5625)},
            vec3(4, 0, 0), {{0, 1, 2}});
  const Manifold b = Prism({vec3(1, 0, -1), vec3(3, 0, -1), vec3(3, 1.5, -1),
                            vec3(2, 1, -1), vec3(1, 1.5, -1)},
                           vec3(0, 0, 2), {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}});
  const Manifold post1 =
      sharedpos::Box(vec3(0.25, -10.5, -0.125), vec3(0.5, 0.3125, 0.125));
  const Manifold bar =
      sharedpos::Box(vec3(0.125, -11, -0.25), vec3(2.875, -10, 0.25));
  const vec3 post2Lo(2.25, -10.5, -0.125);
  const vec3 post2Hi(2.5, 0.0625, 0.125);
  const Manifold post2 = sharedpos::Box(post2Lo, post2Hi);
  const double shift = 8;
  Manifold joined = Manifold::BatchBoolean(
      {a, post1, bar,
       sharedpos::Box(post2Lo, vec3(post2Hi.x, post2Hi.y - shift, post2Hi.z)),
       b.Translate(vec3(0, -shift, 0))},
      manifold::OpType::Add);
  joined = joined.Warp([shift](vec3& p) {
    const bool onPost1 = p.x < 0.75;
    if (!onPost1 && p.y >= -0.5 - shift && p.y <= 2 - shift) p.y += shift;
  });
  b3pose::Pose pose;
  pose.name = "wedgeorder.ridge.notch";
  pose.input = joined;
  for (const Manifold& part : {a, b, post1, bar, post2})
    pose.parts.push_back({part, false});
  return pose;
}

TEST(PreCleanupAudit, ARidgeThroughANotchOfOnePartMeetsTheBarBeforeTheCleanup) {
  ExpectOnePartPoseMeetsTheBar(
      RidgeThroughANotchOfOnePart(), 8.484375, 1, "RIDGENOTCH",
      [](const Impl& in, const std::string& name) {
        bool ridge = false, notch = false;
        for (size_t u = 0; u < in.NumVert(); ++u)
          for (size_t v = u + 1; v < in.NumVert(); ++v)
            EXPECT_NE(in.vertPos_[u], in.vertPos_[v]) << name;
        for (size_t h = 0; h < in.halfedge_.size(); ++h) {
          const manifold::vec3 s = in.vertPos_[in.halfedge_.Start(h)];
          const manifold::vec3 e = in.vertPos_[in.halfedge_.End(h)];
          ridge = ridge || (s == manifold::vec3(0, 1, 0) &&
                            e == manifold::vec3(4, 1, 0));
          notch = notch || (s == manifold::vec3(2, 1, -1) &&
                            e == manifold::vec3(2, 1, 1));
        }
        EXPECT_TRUE(ridge && notch) << name << ": both edges through P";
      });
}

// A WALL FOLDED BACK ONTO ITS OWN BOX (`cru-claude-fanvisit`). ONE closed
// shell, 18 vertices and 32 triangles: the box B = `[1,5] x [2,6] x [0.5,4.5]`
// with a hole `y in [4.5,5], z in [3,3.5]` in its `x = 1` face, and a tube
// over the box `[0.5,1] x [4,5] x [3,3.5]` that opens into the hole and is
// closed everywhere else. The tube's `x = 1` side over `y in [4,4.5]` is a
// wall (normal `+x`) lying EXACTLY on B's `x = 1` face (normal `-x`): an
// opposite-facing coincident pair, with `w = 1` on both sides of it.
//
// THE EXACT TRUTH, from the coordinates and no boolean: the shell's winding is
// `[p in B] + [p in tube box]`, the two boxes meet only in the plane `x = 1`,
// so `{w >= 1}` is their union, volume `64 + 1/4`, genus 0. At the hole's
// corner `c = (1,4.5,3)` its boundary is the crease `x = 1, z = 3`, flat on
// both sides, and the star of `c` in the answer is ONE fan.
//
// WHAT THE STEP DOES (`cru-claude-fanvisit` and `cru-claude-fusetile`
// notebooks). The one-part partial fuse (`FusePartialOpposedSheets`) cuts both
// sheets at each other's corners and crossings. Point insertion alone left
// one triangle unfused, `(1,4.1875,3.1875) (1,4,3) (1,4.5,3)`: the wall's
// edge from `c` to its corner `(1,4,3)`, which lies strictly inside B's face,
// was not an edge of B's side, so the wall had the triangle as one piece and
// B as parts of two. The step is all or nothing and handed on the input; the
// move then tilted the coincident pair into a crossing through `c` and kept
// part of it as a slit. At `c` the writers joined B's face
// `(1,2,4.5) (1,4.5,3) (1,2,0.5)` to four neighbours, two cycles through one
// face corner, and `CornerRecordsPerFan` raised
// `degree[i] == 0 || degree[i] == 2` at home; renumbered, step 6 raised
// `kFacePolygonSlots` first. The step's tiling (b2) now makes that edge an
// edge of B's side by one flip (the wall's bottom edge is an outline edge
// inside B's face, its pass A), the fuse finishes, and this test passes at
// both numberings. This is the shape of
// `JoinRoute.AFailingPartEndsItsOwnLevels`' part with its first box removed.
manifold::MeshGL64 WallOnItsBoxMesh() {
  using manifold::vec3;
  std::vector<vec3> verts;
  std::vector<std::array<int, 3>> tris;
  const auto vert = [&](const vec3& p) {
    for (size_t i = 0; i < verts.size(); ++i)
      if (verts[i] == p) return static_cast<int>(i);
    verts.push_back(p);
    return static_cast<int>(verts.size() - 1);
  };
  // one triangle wound so that its normal points along `n`
  const auto tri = [&](vec3 a, vec3 b, vec3 c, const vec3& n) {
    if (manifold::la::dot(manifold::la::cross(b - a, c - a), n) < 0)
      std::swap(b, c);
    tris.push_back({vert(a), vert(b), vert(c)});
  };
  // the rectangle `x_a = at`, `x_u` in [u0,u1], `x_w` in [w0,w1]
  // (u = a+1, w = a+2 mod 3), normal `s e_a`, optionally with a hole
  const auto rect = [&](int a, double at, double u0, double u1, double w0,
                        double w1, int s, const std::array<double, 4>* hole) {
    const int u = (a + 1) % 3, w = (a + 2) % 3;
    vec3 n(0.0);
    n[a] = s;
    const auto P = [&](double x, double y) {
      vec3 p;
      p[a] = at;
      p[u] = x;
      p[w] = y;
      return p;
    };
    const vec3 O[4] = {P(u0, w0), P(u1, w0), P(u1, w1), P(u0, w1)};
    if (hole == nullptr) {
      tri(O[0], O[1], O[2], n);
      tri(O[0], O[2], O[3], n);
      return;
    }
    const std::array<double, 4>& h = *hole;
    const vec3 I[4] = {P(h[0], h[2]), P(h[1], h[2]), P(h[1], h[3]),
                       P(h[0], h[3])};
    for (int k = 0; k < 4; ++k) {
      tri(O[k], O[(k + 1) % 4], I[(k + 1) % 4], n);
      tri(O[k], I[(k + 1) % 4], I[k], n);
    }
  };
  // B, outward, the hole in its face `x = 1` (`y` in [4.5,5], `z` in [3,3.5])
  const vec3 lo(1, 2, 0.5), hi(5, 6, 4.5);
  const std::array<double, 4> hole = {4.5, 5.0, 3.0, 3.5};
  for (int a = 0; a < 3; ++a)
    for (int side = 0; side < 2; ++side) {
      const int u = (a + 1) % 3, w = (a + 2) % 3;
      rect(a, side ? hi[a] : lo[a], lo[u], hi[u], lo[w], hi[w], side ? 1 : -1,
           a == 0 && side == 0 ? &hole : nullptr);
    }
  // the tube: the polygon `(0.5,4) (1,4) (1,4.5) (1,5) (0.5,5)` in (x, y),
  // counter-clockwise, over `z` in [3,3.5]; its edge `(1,4.5)-(1,5)` is the
  // opening into the hole, and `(1,4)-(1,4.5)` is the wall on B's face
  const std::array<std::array<double, 2>, 5> poly = {
      {{0.5, 4}, {1, 4}, {1, 4.5}, {1, 5}, {0.5, 5}}};
  const auto at = [&](int i, double z) {
    return vec3(poly[i][0], poly[i][1], z);
  };
  for (int i = 0; i < 5; ++i) {
    if (i == 2) continue;
    const int j = (i + 1) % 5;
    const vec3 n(poly[j][1] - poly[i][1], poly[i][0] - poly[j][0], 0);
    tri(at(i, 3.0), at(j, 3.0), at(j, 3.5), n);
    tri(at(i, 3.0), at(j, 3.5), at(i, 3.5), n);
  }
  for (const std::array<int, 3>& c :
       std::vector<std::array<int, 3>>{{4, 0, 1}, {4, 1, 2}, {4, 2, 3}}) {
    tri(at(c[0], 3.0), at(c[1], 3.0), at(c[2], 3.0), vec3(0, 0, -1));
    tri(at(c[0], 3.5), at(c[1], 3.5), at(c[2], 3.5), vec3(0, 0, 1));
  }
  manifold::MeshGL64 mesh;
  mesh.numProp = 3;
  for (const vec3& p : verts)
    for (const int c : {0, 1, 2}) mesh.vertProperties.push_back(p[c]);
  for (const auto& t : tris)
    for (const int i : {0, 1, 2}) mesh.triVerts.push_back(t[i]);
  return mesh;
}

TEST(PreCleanupAudit, AWallFoldedOntoItsOwnBoxMeetsTheBarBeforeTheCleanup) {
  using manifold::vec3;
  b3pose::Pose pose;
  pose.name = "fanvisit.wall.on.box";
  pose.input = Manifold(WallOnItsBoxMesh());
  ASSERT_EQ(pose.input.Status(), Manifold::Error::NoError);
  pose.parts.push_back(
      {Manifold::Cube(vec3(4.0)).Translate(vec3(1, 2, 0.5)), false});
  pose.parts.push_back(
      {Manifold::Cube(vec3(0.5, 1, 0.5)).Translate(vec3(0.5, 4, 3)), false});
  ExpectOnePartPoseMeetsTheBar(
      pose, 64.25, 0, "WALLONBOX", [](const Impl& in, const std::string& name) {
        EXPECT_EQ(in.NumTri(), 32u) << name;
        EXPECT_EQ(in.NumVert(), 18u) << name;
        EXPECT_TRUE(
            manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite))
            << name;
      });
}

// ============================================================================
// THE ONE-PART FUSE OF EXACTLY COINCIDENT OPPOSED SHEETS
// (`FuseExactOpposedSheets`, `src/boolean_result.cpp`).
//
// Faces of ONE part on the same three positions, as many facing one way as
// the other, cancel exactly in the winding number of every point off them, so
// the step removes them and closes the hole by welding their corners. The
// witnesses below are each such a group in one part, and the step is the
// only thing that touches them: the per-part move separates coincident faces
// of two parts and cannot separate faces of one.
//
// EVERY WITNESS IS GRADED AGAINST AN EXACT TRUTH THAT IS A FACT ABOUT ITS
// INPUT, decided by position equality on stored coordinates with no
// arithmetic, or by `b3exact::GradeAgainstInputWinding` (integer signs) where
// every triangle lies in a coordinate plane. It is graded at both numberings
// (`b3pose::RenumberedInPlace`) and on the RAW surface, the tail's cleanup
// skipped through this binary's hook.
// ============================================================================

namespace {

using manifold::MeshGL64;
using manifold::vec3;

MeshGL64 FuseMesh(const std::vector<vec3>& verts,
                  const std::vector<std::array<int, 3>>& tris) {
  MeshGL64 m;
  m.numProp = 3;
  for (const vec3& p : verts)
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  for (const auto& t : tris)
    for (const int k : {0, 1, 2}) m.triVerts.push_back(t[k]);
  return m;
}

/// THE SIX-TRIANGLE BICONE WITH ITS TWO APEXES AT ONE POSITION
/// (`bicone.coincident` in `b3_minrepro_dissect_test.cpp`): inner cone
/// `(0,1,3) (1,2,3) (2,0,3)` and outer cone `(1,0,4) (2,1,4) (0,2,4)`, apexes 3
/// and 4 both at `(0,0,-4)`. Each inner face has an outer face on its three
/// positions facing the other way, and they share two vertex indices. One
/// part. Its winding is zero everywhere, so its truth is the empty solid.
MeshGL64 CoincidentBicone() {
  return FuseMesh(
      {vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0), vec3(0, 0, -4),
       vec3(0, 0, -4)},
      {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {1, 0, 4}, {2, 1, 4}, {0, 2, 4}});
}

/// A frame for the pinch. `Tilted(p)` is `p` rotated by `0.7` about z and `0.4`
/// about x and moved by `(0.1, 0.2, 0.3)`: every coordinate a full-width
/// binary64 and no face in a coordinate plane. Two copies of one position
/// stay bit-identical because they go through the same expression.
vec3 Tilted(const vec3& p) {
  const double cz = std::cos(0.7), sz = std::sin(0.7);
  const double cx = std::cos(0.4), sx = std::sin(0.4);
  const vec3 a(cz * p.x - sz * p.y, sz * p.x + cz * p.y, p.z);
  return vec3(a.x + 0.1, cx * a.y - sx * a.z + 0.2, sx * a.y + cx * a.z + 0.3);
}

/// THE PINCH WHOSE TWO SLIT WALLS ARE AN EXACT PAIR (`pinch.samediag`). The
/// square `[0,2]^2 x [0,1]` with a slit along `x = 1` from `y = 0` to `y = 1`:
/// contour `(1,0) (2,0) (2,2) (0,2) (0,0) (1,0) (1,1)`, extruded, each cap a
/// fan from the slit's tip. The two walls `(1,0)->(1,1)` and `(1,1)->(1,0)` are
/// split on the same diagonal, so their four triangles are two pairs on one
/// position triple each, facing opposite ways, sharing the tip edge's
/// indices. One part. The truth is the whole square prism: the slit has no
/// width.
MeshGL64 SameDiagonalPinch(bool tilted) {
  const int n = 7;
  const double px[7] = {1, 2, 2, 0, 0, 1, 1};
  const double py[7] = {0, 0, 2, 2, 0, 0, 1};
  std::vector<vec3> v;
  for (const int z : {0, 1})
    for (int i = 0; i < n; ++i) {
      const vec3 p(px[i], py[i], z);
      v.push_back(tilted ? Tilted(p) : p);
    }
  std::vector<std::array<int, 3>> t;
  for (int i = 0; i < 5; ++i) {
    t.push_back({n + 6, n + i, n + i + 1});
    t.push_back({6, i + 1, i});
  }
  for (int i = 0; i < n; ++i) {
    const int j = (i + 1) % n;
    if (i == 6) {
      // the wall `(1,1)->(1,0)`, split on the other wall's diagonal
      t.push_back({i, j, n + i});
      t.push_back({j, n + j, n + i});
      continue;
    }
    t.push_back({i, j, n + j});
    t.push_back({i, n + j, n + i});
  }
  return FuseMesh(v, t);
}

/// THE SQUARE `[0,2]^2 x [0,1]` WITH ITS CONTOUR RUN TWICE, so one part
/// encloses the prism twice. `slit` puts the slit `(1,0)->(1,1)->(1,0)` at the
/// start of each run. Each wall's diagonal runs from its position-smaller
/// bottom corner to the other top corner, so coincident walls share it, and
/// each cap is a fan from `(1.5, 1.25)`, which is on no contour edge.
/// Without the slit every face has one same-facing copy and no opposite one.
/// With it, each slit wall and each slit cap triangle is a group of four,
/// two each way, and the four kept faces around each of the slit's mouth
/// edges meet on one welded vertex pair, two each way.
MeshGL64 RunTwiceSquare(bool slit) {
  std::vector<std::array<double, 2>> run;
  if (slit) run = {{1, 0}, {1, 1}, {1, 0}};
  for (const auto& p :
       std::vector<std::array<double, 2>>{{2, 0}, {2, 2}, {0, 2}, {0, 0}})
    run.push_back(p);
  if (!slit) run.insert(run.begin(), {1, 0});
  std::vector<std::array<double, 2>> contour = run;
  contour.insert(contour.end(), run.begin(), run.end());
  const int n = static_cast<int>(contour.size());
  std::vector<vec3> v;
  for (const int z : {0, 1})
    for (const auto& p : contour) v.push_back(vec3(p[0], p[1], z));
  const int cb = static_cast<int>(v.size());
  v.push_back(vec3(1.5, 1.25, 0));
  v.push_back(vec3(1.5, 1.25, 1));
  const int ct = cb + 1;
  std::vector<std::array<int, 3>> t;
  for (int i = 0; i < n; ++i) {
    const int j = (i + 1) % n;
    t.push_back({cb, j, i});
    t.push_back({ct, n + i, n + j});
    const bool iFirst = contour[i] < contour[j];
    if (iFirst) {
      t.push_back({i, j, n + j});
      t.push_back({i, n + j, n + i});
    } else {
      t.push_back({i, j, n + i});
      t.push_back({j, n + j, n + i});
    }
  }
  return FuseMesh(v, t);
}

/// TWO PARTS FACE TO FACE: `[0,2]^3` and `[0,2]^2 x [2,4]`, the first's top
/// on the second's bottom, the same diagonal (`Manifold::Cube`'s), facing
/// opposite ways. The move separates the two parts and fuses this contact.
MeshGL64 TwoBlocksFaceToFace() {
  const MeshGL64 a = Manifold::Cube(vec3(2.0)).GetMeshGL64();
  const MeshGL64 b =
      Manifold::Cube(vec3(2.0)).Translate(vec3(0, 0, 2)).GetMeshGL64();
  MeshGL64 out;
  out.numProp = 3;
  for (const MeshGL64* p : {&a, &b}) {
    const uint64_t base = out.vertProperties.size() / 3;
    for (size_t i = 0; i < p->vertProperties.size(); i += p->numProp)
      for (int k = 0; k < 3; ++k)
        out.vertProperties.push_back(p->vertProperties[i + k]);
    for (const uint64_t v : p->triVerts) out.triVerts.push_back(v + base);
  }
  return out;
}

/// A face as its three positions, rotated to start at the position-smallest
/// one, so two faces on the same points in the same cyclic order compare
/// equal. Exact: copies and comparisons of stored coordinates.
using OrientedFace = std::array<std::array<double, 3>, 3>;
std::vector<OrientedFace> OrientedFaces(const Impl& m) {
  std::vector<OrientedFace> out;
  for (size_t t = 0; t < m.NumTri(); ++t) {
    OrientedFace f;
    for (const int i : {0, 1, 2}) {
      const vec3& p =
          m.vertPos_[m.halfedge_.Start(3 * static_cast<int>(t) + i)];
      f[i] = {p.x, p.y, p.z};
    }
    const int first =
        static_cast<int>(std::min_element(f.begin(), f.end()) - f.begin());
    std::rotate(f.begin(), f.begin() + first, f.end());
    out.push_back(f);
  }
  std::sort(out.begin(), out.end());
  return out;
}

OrientedFace Reversed(OrientedFace f) {
  std::swap(f[1], f[2]);
  const int first =
      static_cast<int>(std::min_element(f.begin(), f.end()) - f.begin());
  std::rotate(f.begin(), f.begin() + first, f.end());
  return f;
}

/// THE TRUTH'S BOUNDARY AS THE INPUT TRIANGULATES IT: the input's faces with
/// every face that has a copy facing the other way removed together with that
/// copy. A face and its opposite copy cancel in the winding number of every
/// point off them, so what is left has the input's winding everywhere. Exact,
/// and independent of `src/`: it reads positions and nothing else.
std::vector<OrientedFace> FacesLessOpposedCopies(const Impl& in) {
  std::multiset<OrientedFace> left;
  for (const OrientedFace& f : OrientedFaces(in)) {
    const auto it = left.find(Reversed(f));
    if (it != left.end())
      left.erase(it);
    else
      left.insert(f);
  }
  return std::vector<OrientedFace>(left.begin(), left.end());
}

/// Bit for bit: positions (including the sign of a zero), and every halfedge's
/// start, pair and property vertex.
bool SameComplex(const Impl& a, const Impl& b) {
  if (a.NumVert() != b.NumVert() || a.halfedge_.size() != b.halfedge_.size())
    return false;
  for (size_t v = 0; v < a.NumVert(); ++v)
    if (std::memcmp(&a.vertPos_[v], &b.vertPos_[v], sizeof(vec3)) != 0)
      return false;
  for (size_t h = 0; h < a.halfedge_.size(); ++h) {
    const int i = static_cast<int>(h);
    if (a.halfedge_.Start(i) != b.halfedge_.Start(i) ||
        a.halfedge_.Pair(i) != b.halfedge_.Pair(i) ||
        a.halfedge_.Prop(i) != b.halfedge_.Prop(i))
      return false;
  }
  return true;
}

/// One input, read with the cleanup and with it skipped.
struct FuseRun {
  std::string raised;
  bool resolved = false;
  Impl out;
  std::string rawRaised;
  bool rawResolved = false;
  Impl raw;
};

FuseRun RunFuse(const Impl& in) {
  HookState& state = Hook();
  FuseRun r;
  state.calls = 0;
  state.skip = false;
  state.armed = true;
  r.raised = b3pose::RunCatchingAssertion(
      [&] { r.out = manifold::RemoveOverlaps3D(in, nullptr, &r.resolved); });
  state.armed = false;
  if (!r.raised.empty()) r.resolved = false;
  state.calls = 0;
  state.skip = true;
  state.armed = true;
  r.rawRaised = b3pose::RunCatchingAssertion(
      [&] { r.raw = manifold::RemoveOverlaps3D(in, nullptr, &r.rawResolved); });
  state.armed = false;
  state.skip = false;
  if (!r.rawRaised.empty()) r.rawResolved = false;
  return r;
}

/// THE STEP LEFT THE INPUT ALONE: the operator's answer is bit for bit the
/// one-pass operator's (`RemoveOverlaps3DAtLevel` at level 1, which does not
/// run the step), with the same receipt and the same raise. For an input of
/// one or two parts those are the same pass on the same object, so any
/// difference is the step having changed the input.
///
/// IT DEPENDS ON `RemoveOverlaps3DAtLevel` NOT RUNNING THE STEP. If that
/// changed, every reading here would compare the step with itself and pass
/// whatever the step did. So it first checks the dependence on a witness the
/// step changes: on the coincident bicone the two answers must DIFFER (the
/// operator fuses it to nothing and resolves, the bare pass does not get the
/// empty mesh). That check also reds the day the bare pass answers the bicone
/// by itself, empty and resolved, and then this comparison needs another
/// witness the step changes.
void ExpectTheStepLeftItAlone(const Impl& in, const std::string& what) {
  {
    const Impl bicone(CoincidentBicone());
    bool fusedResolved = false, bareResolved = false;
    Impl fusedOut, bareOut;
    const std::string fusedRaise = b3pose::RunCatchingAssertion([&] {
      fusedOut = manifold::RemoveOverlaps3D(bicone, nullptr, &fusedResolved);
    });
    const std::string bareRaise = b3pose::RunCatchingAssertion([&] {
      bareOut =
          manifold::RemoveOverlaps3DAtLevel(bicone, 1, nullptr, &bareResolved);
    });
    ASSERT_TRUE(fusedRaise.empty() && fusedResolved && fusedOut.NumTri() == 0)
        << "the operator no longer fuses the coincident bicone";
    ASSERT_FALSE(bareRaise.empty() && bareResolved && bareOut.NumTri() == 0)
        << "RemoveOverlaps3DAtLevel answers the coincident bicone as the "
           "operator does, so it can no longer stand for the operator "
           "without the step: "
        << what;
  }
  ASSERT_LT(manifold::SelfMoveParts(in).count, 3) << what;
  bool resolved = false, levelResolved = false;
  Impl out, levelOut;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });
  const std::string levelRaised = b3pose::RunCatchingAssertion([&] {
    levelOut =
        manifold::RemoveOverlaps3DAtLevel(in, 1, nullptr, &levelResolved);
  });
  EXPECT_EQ(raised, levelRaised) << what;
  EXPECT_EQ(resolved, levelResolved) << what;
  EXPECT_TRUE(SameComplex(out, levelOut)) << what;
}

}  // namespace

// THE COINCIDENT BICONE FUSES TO NOTHING. Its six faces are three opposed
// pairs on one position triple each, in one part, so its winding is zero
// everywhere and the truth is empty - read off the input below by position
// equality, not assumed. Before the step it raised `kFacePairSegmentParity`
// at both numberings.
TEST(ExactOpposedFuse, TheCoincidentBiconeFusesToNothing) {
  const Impl home(CoincidentBicone());
  ASSERT_EQ(home.NumTri(), 6u);
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  EXPECT_TRUE(FacesLessOpposedCopies(home).empty())
      << "the truth is not empty: some face has no opposite copy";
  for (const bool renumbered : {false, true}) {
    const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
    const FuseRun r = RunFuse(in);
    EXPECT_TRUE(r.raised.empty()) << renumbered << " " << r.raised;
    EXPECT_TRUE(r.resolved) << renumbered;
    EXPECT_EQ(r.out.NumTri(), 0u) << renumbered;
    EXPECT_TRUE(r.rawRaised.empty()) << renumbered << " " << r.rawRaised;
    EXPECT_TRUE(r.rawResolved) << renumbered;
    EXPECT_EQ(r.raw.NumTri(), 0u) << renumbered;
  }
}

// THE SAME-DIAGONAL PINCH FUSES TO ONE BLOCK. Its slit walls are two opposed
// pairs in one part. The step removes them and the slit closes: the raw
// surface is the square prism's boundary as the input triangulates it, face
// for face by position, and the exact cell grade against the input's own
// winding finds no wrong cell. Before the step it raised
// `kFacePairSegmentParity` at both numberings.
TEST(ExactOpposedFuse, TheSameDiagonalPinchFusesToOneBlock) {
  const Impl home(SameDiagonalPinch(false));
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  const std::vector<OrientedFace> truth = FacesLessOpposedCopies(home);
  ASSERT_EQ(truth.size(), home.NumTri() - 4);
  for (const bool renumbered : {false, true}) {
    const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
    const FuseRun r = RunFuse(in);
    ASSERT_TRUE(r.raised.empty()) << renumbered << " " << r.raised;
    EXPECT_TRUE(r.resolved) << renumbered;
    ASSERT_TRUE(r.rawRaised.empty()) << renumbered << " " << r.rawRaised;
    EXPECT_TRUE(r.rawResolved) << renumbered;
    EXPECT_TRUE(r.raw.IsManifold()) << renumbered;
    EXPECT_TRUE(r.raw.Is2Manifold()) << renumbered;
    EXPECT_EQ(CountPinchedVerts(r.raw), 0) << renumbered;
    EXPECT_EQ(OrientedFaces(r.raw), truth) << renumbered;
    const b3exact::CellGrade g = b3exact::GradeAgainstInputWinding(
        b3exact::FromMeshGL(manifold::GetMeshGLImpl<double, uint64_t>(in)),
        b3exact::FromMeshGL(manifold::GetMeshGLImpl<double, uint64_t>(r.raw)));
    ASSERT_TRUE(g.graded) << g.why;
    EXPECT_GT(g.cells, 0);
    EXPECT_EQ(g.cellsWrong, 0) << renumbered;
    EXPECT_EQ(g.cellsNotSolid, 0) << renumbered;
    const Manifold published =
        Manifold::FromImpl(std::make_shared<Impl>(r.out));
    EXPECT_EQ(published.Genus(), 0) << renumbered;
    EXPECT_EQ(published.Decompose().size(), 1u) << renumbered;
  }
}

// THE SAME PINCH ON A TILTED, FULL-WIDTH FRAME FUSES THE SAME WAY. The step
// reads no arithmetic - position equality and position order only - so its
// answer cannot depend on the frame, and it does not: the raw surface is the
// input less its two opposed pairs, face for face, with every position the
// input's own bits. No face lies in a coordinate plane, so this is the exact
// grade here. Before the step it raised `kFacePairSegmentParity` at both
// numberings.
TEST(ExactOpposedFuse, ATiltedWideMantissaPinchFusesTheSameWay) {
  const Impl home(SameDiagonalPinch(true));
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  const std::vector<OrientedFace> truth = FacesLessOpposedCopies(home);
  ASSERT_EQ(truth.size(), home.NumTri() - 4);
  for (const bool renumbered : {false, true}) {
    const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
    const FuseRun r = RunFuse(in);
    ASSERT_TRUE(r.raised.empty()) << renumbered << " " << r.raised;
    EXPECT_TRUE(r.resolved) << renumbered;
    ASSERT_TRUE(r.rawRaised.empty()) << renumbered << " " << r.rawRaised;
    EXPECT_TRUE(r.rawResolved) << renumbered;
    EXPECT_TRUE(r.raw.IsManifold()) << renumbered;
    EXPECT_TRUE(r.raw.Is2Manifold()) << renumbered;
    EXPECT_EQ(CountPinchedVerts(r.raw), 0) << renumbered;
    EXPECT_EQ(OrientedFaces(r.raw), truth) << renumbered;
    const Manifold published =
        Manifold::FromImpl(std::make_shared<Impl>(r.out));
    EXPECT_EQ(published.Genus(), 0) << renumbered;
    EXPECT_EQ(published.Decompose().size(), 1u) << renumbered;
  }
}

// THE NON-AVOIDANCE CONTROLS. A step reaching too far changes these and a step
// that does nothing does not, so they are read against the operator without
// the step, bit for bit.
//
// ONE PART, SAME-FACING COPIES: the square run twice. Every face has a copy
// on its positions facing the SAME way and none facing the other, so no group
// nets to zero and nothing is fused - a step that fused any coincident pair
// would weld this away.
//
// TWO PARTS, OPPOSED: two blocks face to face. The pair is opposed and exact
// but spans two parts, and the move fuses it. A step that ignored the part
// would fuse and renumber this.
TEST(ExactOpposedFuse, SameFacingCopiesAndATwoPartPairAreLeftAlone) {
  const Impl twice(RunTwiceSquare(false));
  ASSERT_EQ(manifold::SelfMoveParts(twice).count, 1);
  // every face has a same-facing copy and none has an opposite one
  const std::vector<OrientedFace> f = OrientedFaces(twice);
  for (size_t i = 0; i < f.size(); ++i) {
    EXPECT_EQ(std::count(f.begin(), f.end(), f[i]), 2);
    EXPECT_EQ(std::count(f.begin(), f.end(), Reversed(f[i])), 0);
  }
  const Impl blocks(TwoBlocksFaceToFace());
  ASSERT_EQ(manifold::SelfMoveParts(blocks).count, 2);
  EXPECT_EQ(FacesLessOpposedCopies(blocks).size(), blocks.NumTri() - 4);
  for (const bool renumbered : {false, true}) {
    ExpectTheStepLeftItAlone(
        renumbered ? b3pose::RenumberedInPlace(twice) : twice,
        renumbered ? "square run twice, renumbered" : "square run twice");
    ExpectTheStepLeftItAlone(
        renumbered ? b3pose::RenumberedInPlace(blocks) : blocks,
        renumbered ? "two blocks, renumbered" : "two blocks");
  }
}

// WHERE THE WELD WOULD LEAVE A CHOICE, THE STEP LEAVES THE INPUT ALONE. The
// square run twice with a slit at the start of each run: each slit face is a
// group of four, two each way, so the groups net to zero, but around each of
// the slit's mouth edges four kept faces land on one welded vertex pair, two
// each way, and which pairs with which would be a choice no fact about the
// solid makes. The operator still answers, on the input as it is. (With that
// guard switched off, a scratch arm, the step pairs by search order and the
// call does not return.)
TEST(ExactOpposedFuse, ADoubledSlitIsLeftAsItIs) {
  const Impl home(RunTwiceSquare(true));
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  // the slit faces are groups of four, two each way
  const std::vector<OrientedFace> f = OrientedFaces(home);
  int fourWay = 0;
  for (const OrientedFace& face : f)
    if (std::count(f.begin(), f.end(), face) == 2 &&
        std::count(f.begin(), f.end(), Reversed(face)) == 2)
      ++fourWay;
  EXPECT_EQ(fourWay, 16);
  for (const bool renumbered : {false, true})
    ExpectTheStepLeftItAlone(
        renumbered ? b3pose::RenumberedInPlace(home) : home,
        renumbered ? "doubled slit, renumbered" : "doubled slit");
}

// THE STEP KEEPS THE INPUT'S OWN NORMALS ON WHAT IT KEEPS. The move
// (`Displacements`, `src/boolean3.cpp`) reads `vertNormal_` and `faceNormal_`,
// so a step that recomputed them would move every kept vertex by different
// bits than the same input with nothing to fuse. An input that came through
// `Impl::Transform` carries normals from `TransformNormals`, whose bits differ
// from a recomputation on tilted faces, which is what makes this a witness:
// the same pinch, rotated by a full-width rotation, and every kept face's
// normal and every kept vertex's normal must be bit for bit an input normal at
// the same place. The face is matched by its oriented position triple and the
// vertex by its position (a welded vertex keeps one of its copies' normals).
TEST(ExactOpposedFuse, TheStepKeepsTheInputsNormals) {
  const double c = std::cos(0.7), s = std::sin(0.7);
  const double cx = std::cos(0.4), sx = std::sin(0.4);
  const manifold::mat3x4 turn(vec3(c, s * cx, s * sx), vec3(-s, c * cx, c * sx),
                              vec3(0, -sx, cx), vec3(0.1, 0.2, 0.3));
  const Impl in = Impl(SameDiagonalPinch(false)).Transform(turn);
  ASSERT_EQ(in.status_, Manifold::Error::NoError);
  // THROUGH `dlsym`, NOT A DIRECT CALL, so this binary still loads against a
  // library without the step - which is how every other test in it is run on
  // an older source. There this test alone reds, at the line below.
  using FuseFn =
      std::optional<Impl> (*)(const Impl&, const manifold::SelfParts&);
  const FuseFn fuse = reinterpret_cast<FuseFn>(
      dlsym(RTLD_DEFAULT,
            "_ZN8manifold22FuseExactOpposedSheetsERKNS_8Manifold4ImplERKNS_"
            "9SelfPartsE"));
  ASSERT_NE(fuse, nullptr)
      << "FuseExactOpposedSheets is not reachable by name in this process (a "
         "library without the step, or a static build that does not export "
         "it)";
  const std::optional<Impl> fused = fuse(in, manifold::SelfMoveParts(in));
  ASSERT_TRUE(fused.has_value());
  ASSERT_EQ(fused->NumTri(), in.NumTri() - 4);
  ASSERT_EQ(fused->faceNormal_.size(), fused->NumTri());
  ASSERT_EQ(fused->vertNormal_.size(), fused->NumVert());
  const auto face = [](const Impl& m, size_t t) {
    OrientedFace f;
    for (const int i : {0, 1, 2}) {
      const vec3& p =
          m.vertPos_[m.halfedge_.Start(3 * static_cast<int>(t) + i)];
      f[i] = {p.x, p.y, p.z};
    }
    std::rotate(f.begin(), std::min_element(f.begin(), f.end()), f.end());
    return f;
  };
  const auto same = [](const vec3& a, const vec3& b) {
    return std::memcmp(&a, &b, sizeof(vec3)) == 0;
  };
  int facesKept = 0, vertsKept = 0;
  for (size_t t = 0; t < fused->NumTri(); ++t) {
    bool found = false;
    for (size_t u = 0; u < in.NumTri(); ++u)
      if (face(in, u) == face(*fused, t) &&
          same(in.faceNormal_[u], fused->faceNormal_[t]))
        found = true;
    EXPECT_TRUE(found) << "face " << t << " lost its input normal";
    facesKept += found;
  }
  for (size_t v = 0; v < fused->NumVert(); ++v) {
    bool found = false;
    for (size_t w = 0; w < in.NumVert(); ++w)
      if (same(in.vertPos_[w], fused->vertPos_[v]) &&
          same(in.vertNormal_[w], fused->vertNormal_[v]))
        found = true;
    EXPECT_TRUE(found) << "vertex " << v << " lost its input normal";
    vertsKept += found;
  }
  EXPECT_EQ(facesKept, static_cast<int>(fused->NumTri()));
  EXPECT_EQ(vertsKept, static_cast<int>(fused->NumVert()));
}

// A WELDED VERTEX'S NORMAL IS NOT A NUMBERING. The move reads `vertNormal_`, so
// the normal the step leaves on a vertex it welds must be the same for every
// numbering of the same solid. Here the pinch through `Impl::Transform`, and
// `b3pose::RenumberedInPlace` of it, which reverses the vertex indices. The
// union-find root of two copies of equal rank is the LOWER index, so the
// reversal makes the other copy the root: checked below on the input itself
// (the two mouth copies carry different normals, and their index order flips).
// The fused meshes, matched vertex by vertex on position (each position is one
// vertex after the fuse), must carry bit-identical normals.
TEST(ExactOpposedFuse, AWeldedVertexNormalIsNotANumbering) {
  const double c = std::cos(0.7), s = std::sin(0.7);
  const double cx = std::cos(0.4), sx = std::sin(0.4);
  const manifold::mat3x4 turn(vec3(c, s * cx, s * sx), vec3(-s, c * cx, c * sx),
                              vec3(0, -sx, cx), vec3(0.1, 0.2, 0.3));
  const Impl home = Impl(SameDiagonalPinch(false)).Transform(turn);
  const Impl renum = b3pose::RenumberedInPlace(home);
  // The renumbering flips which copy of each welded position is lower, and the
  // copies' normals differ, so a root's normal would show it.
  const auto same = [](const vec3& a, const vec3& b) {
    return std::memcmp(&a, &b, sizeof(vec3)) == 0;
  };
  int welded = 0;
  for (size_t v = 0; v < home.NumVert(); ++v)
    for (size_t w = v + 1; w < home.NumVert(); ++w) {
      if (!same(home.vertPos_[v], home.vertPos_[w])) continue;
      ++welded;
      EXPECT_FALSE(same(home.vertNormal_[v], home.vertNormal_[w]))
          << "copies " << v << " and " << w << " share a normal";
      const int n = static_cast<int>(home.NumVert());
      // `RenumberedInPlace` sends vertex `v` to `n - 1 - v`
      EXPECT_TRUE(same(renum.vertPos_[n - 1 - v], home.vertPos_[v]));
      EXPECT_GT(n - 1 - v, n - 1 - w) << "the lower copy stayed lower";
    }
  ASSERT_EQ(welded, 2) << "the pinch's two mouth positions";
  using FuseFn =
      std::optional<Impl> (*)(const Impl&, const manifold::SelfParts&);
  const FuseFn fuse = reinterpret_cast<FuseFn>(
      dlsym(RTLD_DEFAULT,
            "_ZN8manifold22FuseExactOpposedSheetsERKNS_8Manifold4ImplERKNS_"
            "9SelfPartsE"));
  ASSERT_NE(fuse, nullptr)
      << "FuseExactOpposedSheets is not reachable by name in this process (a "
         "library without the step, or a static build that does not export "
         "it)";
  const std::optional<Impl> a = fuse(home, manifold::SelfMoveParts(home));
  const std::optional<Impl> b = fuse(renum, manifold::SelfMoveParts(renum));
  ASSERT_TRUE(a.has_value() && b.has_value());
  ASSERT_EQ(a->NumVert(), b->NumVert());
  for (size_t v = 0; v < a->NumVert(); ++v) {
    int match = -1;
    for (size_t w = 0; w < b->NumVert(); ++w)
      if (same(a->vertPos_[v], b->vertPos_[w])) match = static_cast<int>(w);
    ASSERT_GE(match, 0) << "vertex " << v << " has no counterpart";
    EXPECT_TRUE(same(a->vertNormal_[v], b->vertNormal_[match]))
        << "vertex " << v << " at (" << a->vertPos_[v].x << ", "
        << a->vertPos_[v].y << ", " << a->vertPos_[v].z
        << ") moves by another normal under a renumbering";
  }
}

// ============================================================================
// THE ONE-PART PARTIAL FUSE (`FusePartialOpposedSheets`,
// `src/boolean_result.cpp`)
//
// Two faces of one part lying in one plane, facing opposite ways and
// overlapping in part of each, are cut at each other's corners and at their
// edge crossings until the overlap is faces on one position triple each, which
// the exact fuse then removes. Every witness below is read at both numberings
// (`b3pose::RenumberedInPlace`) and on the RAW surface, the tail's cleanup
// skipped through this binary's hook, against a truth read off the input
// exactly: a face set derived by hand from the input's own positions, or the
// exact cell grade where every face is in a coordinate plane.
// ============================================================================

namespace {

/// THE SIX-TRIANGLE BICONE (`SixTriangleBicone` in
/// `b3_minrepro_dissect_test.cpp`): base `b0 = (0,0,0)`, `b1 = (4,0,0)`,
/// `b2 = (0,4,0)`, outer apex `(0,0,-4)`, inner apex `innerApex`, inner cone
/// `(0,1,3) (1,2,3) (2,0,3)` and outer cone `(1,0,4) (2,1,4) (0,2,4)`. One
/// part.
MeshGL64 SixTriangleShell(const vec3& innerApex) {
  return FuseMesh(
      {vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0), innerApex, vec3(0, 0, -4)},
      {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {1, 0, 4}, {2, 1, 4}, {0, 2, 4}});
}

/// Oriented faces given as position triples, in the form `OrientedFaces`
/// returns, so a hand-derived truth can be compared with a surface exactly.
std::vector<OrientedFace> FacesOf(
    const std::vector<std::array<vec3, 3>>& faces) {
  std::vector<OrientedFace> out;
  for (const auto& f : faces) {
    OrientedFace o;
    for (const int i : {0, 1, 2}) o[i] = {f[i].x, f[i].y, f[i].z};
    std::rotate(o.begin(), std::min_element(o.begin(), o.end()), o.end());
    out.push_back(o);
  }
  std::sort(out.begin(), out.end());
  return out;
}

/// THE PINCH (`PinchMesh` in `b3_remove_overlaps3_test.cpp`): the square
/// `[0,2]^2 x [0,1]` with a slit along `x = 1` from `y = 0` to `y = 1`, each
/// wall split on its own diagonal, so the two walls are one rectangle on two
/// different diagonals: four partial overlaps of half a triangle each, one
/// part. `tilted` moves every vertex through `Tilted`.
MeshGL64 PinchWalls(bool tilted) {
  const int n = 7;
  const double px[7] = {1, 2, 2, 0, 0, 1, 1};
  const double py[7] = {0, 0, 2, 2, 0, 0, 1};
  std::vector<vec3> v;
  for (const int z : {0, 1})
    for (int i = 0; i < n; ++i) {
      const vec3 p(px[i], py[i], z);
      v.push_back(tilted ? Tilted(p) : p);
    }
  std::vector<std::array<int, 3>> t;
  for (int i = 0; i < 5; ++i) {
    t.push_back({n + 6, n + i, n + i + 1});
    t.push_back({6, i + 1, i});
  }
  for (int i = 0; i < n; ++i) {
    const int j = (i + 1) % n;
    t.push_back({i, j, n + j});
    t.push_back({i, n + j, n + i});
  }
  return FuseMesh(v, t);
}

/// THE SLIT RING (`SlitRing(0.0)` in `b3_remove_overlaps3_test.cpp`): a square
/// ring, outer `[0,3]^2`, hole `[1,2]^2`, height 1, cut along `(1,0)-(1,1)` and
/// authored as a keyhole, so its two slit walls are one rectangle at `x = 1`
/// on two diagonals. One component that touches itself, genus 1.
MeshGL64 SlitRingMesh() {
  const manifold::SimplePolygon keyhole = {{1, 0}, {3, 0}, {3, 3}, {0, 3},
                                           {0, 0}, {1, 0}, {1, 1}, {1, 2},
                                           {2, 2}, {2, 1}, {1, 1}};
  return Manifold::Extrude(manifold::Polygons{keyhole}, 1.0).GetMeshGL64();
}

/// AN ARM WHOSE END FACE LIES ON A WALL. One part: a block `[0,1] x [0,2] x
/// [0,1]` on a base slab, and a triangular prism along `x` whose end face, the
/// triangle `b0 = (1, 1, 0.9)`, `b1 = (1, 0.2, 1.3)`, `b2 = (1, 1.9, 1.2)`,
/// lies in the block's wall `x = 1`, facing the other way, with a post down
/// to the slab. The end face covers the wall only below `z = 1`: its corner
/// `b0` is inside the wall and its edges `b0-b1` and `b0-b2` cross the wall's
/// top edge, so the overlap is the triangle `b0, X1, X2` with two CONSTRUCTED
/// corners at `z = 1`, and those survive as corners of the faces left around
/// it. The in-plane coordinates are decimals, so `X1` and `X2` are rounded.
/// Built by upstream's booleans with the prism `gap` away from the wall, and
/// then, unless `gap` is to stay, moved onto it by an exact assignment of the
/// one coordinate `x = 1 + gap` (nothing else is at that `x`).
///
/// `zeroWall` moves the whole input by `x - 1`, so the wall is the plane
/// `x = 0`: the block's wall corners store `0.0` (from `-1 + 1`) and the end
/// face's corners are assigned `-0.0`. The two compare equal and differ in
/// their sign bit.
MeshGL64 ArmOnWall(bool onWall, bool zeroWall = false) {
  const double gap = 0.25;
  const double x0 = zeroWall ? -1.0 : 0.0;
  const Manifold block =
      Manifold::Cube(vec3(1, 2, 1)).Translate(vec3(x0, 0, 0));
  const Manifold slab =
      Manifold::Cube(vec3(3, 2, 1)).Translate(vec3(x0, 0, -1));
  const manifold::SimplePolygon end = {{1.0, 0.9}, {1.9, 1.2}, {0.2, 1.3}};
  // (u, v, w) -> (x, y, z) = (w, u, v): a permutation, exact
  const manifold::mat3x4 turn(vec3(0, 1, 0), vec3(0, 0, 1), vec3(1, 0, 0),
                              vec3(0.0));
  const Manifold prism = Manifold::Extrude(manifold::Polygons{end}, 1.5)
                             .Transform(turn)
                             .Translate(vec3(x0 + 1 + gap, 0, 0));
  const Manifold post = Manifold::Cube(vec3(0.4, 0.1, 1.5))
                            .Translate(vec3(x0 + 2.05, 0.95, -0.5));
  MeshGL64 m = (block + slab + prism + post).GetMeshGL64();
  if (onWall)
    for (size_t i = 0; i < m.vertProperties.size(); i += m.numProp)
      if (m.vertProperties[i] == x0 + 1 + gap)
        m.vertProperties[i] = zeroWall ? -0.0 : 1.0;
  return m;
}

/// THE SQUARE RUN TWICE (`RunTwiceSquare(false)`) with the second run's walls
/// split on the OTHER diagonal: each wall of the first run and its copy are
/// one rectangle facing the same way on two diagonals, so they overlap in part
/// of each, SAME-facing. One part.
MeshGL64 RunTwiceSquareCrossed() {
  std::vector<std::array<double, 2>> run = {
      {1, 0}, {2, 0}, {2, 2}, {0, 2}, {0, 0}};
  std::vector<std::array<double, 2>> contour = run;
  contour.insert(contour.end(), run.begin(), run.end());
  const int n = static_cast<int>(contour.size());
  std::vector<vec3> v;
  for (const int z : {0, 1})
    for (const auto& p : contour) v.push_back(vec3(p[0], p[1], z));
  const int cb = static_cast<int>(v.size());
  v.push_back(vec3(1.5, 1.25, 0));
  v.push_back(vec3(1.5, 1.25, 1));
  const int ct = cb + 1;
  std::vector<std::array<int, 3>> t;
  for (int i = 0; i < n; ++i) {
    const int j = (i + 1) % n;
    t.push_back({cb, j, i});
    t.push_back({ct, n + i, n + j});
    if (i < n / 2) {
      t.push_back({i, j, n + j});
      t.push_back({i, n + j, n + i});
    } else {
      t.push_back({i, j, n + i});
      t.push_back({j, n + j, n + i});
    }
  }
  return FuseMesh(v, t);
}

/// THE U WITH ONE SHORT ARM: the profile `(0,0) (2,0) (2,2) (1,2) (1,1) (1,3)
/// (0,3)` extruded by 1 by hand (caps on five non-degenerate triangles), so
/// the right arm's wall `x = 1, y in [1,2]` lies inside the left arm's wall
/// `x = 1, y in [1,3]`, facing the other way: an overlap that is the whole of
/// one wall's rectangle and part of the other's. One part.
MeshGL64 ShortArmU() {
  const int n = 7;
  const double px[7] = {0, 2, 2, 1, 1, 1, 0};
  const double py[7] = {0, 0, 2, 2, 1, 3, 3};
  std::vector<vec3> v;
  for (const int z : {0, 1})
    for (int i = 0; i < n; ++i) v.push_back(vec3(px[i], py[i], z));
  std::vector<std::array<int, 3>> t;
  for (const auto& c : std::vector<std::array<int, 3>>{
           {0, 1, 4}, {1, 2, 4}, {4, 2, 3}, {0, 4, 5}, {0, 5, 6}}) {
    t.push_back({n + c[0], n + c[1], n + c[2]});
    t.push_back({c[0], c[2], c[1]});
  }
  for (int i = 0; i < n; ++i) {
    const int j = (i + 1) % n;
    t.push_back({i, j, n + j});
    t.push_back({i, n + j, n + i});
  }
  return FuseMesh(v, t);
}

/// TWO BLOCKS, THE SECOND ON THE FIRST AND SHIFTED: `[0,2]^3` and
/// `[0.5,2.5]^2 x [2,4]`, the first's top under part of the second's bottom,
/// facing the other way. Two parts.
MeshGL64 TwoBlocksOffset() {
  const MeshGL64 a = Manifold::Cube(vec3(2.0)).GetMeshGL64();
  const MeshGL64 b =
      Manifold::Cube(vec3(2.0)).Translate(vec3(0.5, 0.5, 2)).GetMeshGL64();
  MeshGL64 out;
  out.numProp = 3;
  for (const MeshGL64* p : {&a, &b}) {
    const uint64_t base = out.vertProperties.size() / 3;
    for (size_t i = 0; i < p->vertProperties.size(); i += p->numProp)
      for (int k = 0; k < 3; ++k)
        out.vertProperties.push_back(p->vertProperties[i + k]);
    for (const uint64_t v : p->triVerts) out.triVerts.push_back(v + base);
  }
  return out;
}

/// THE SQUARE RUN TWICE WITH A SLIT BETWEEN THE RUNS: the contour `(1,0)
/// (2,0) (2,2) (0,2) (0,0)`, then the slit `(1,0) -> (1,1) -> (1,0)`, then the
/// square again, extruded by 1, each cap a fan from the slit's tip `(1,1)` as
/// in the pinch. The two slit walls are one rectangle on two diagonals, facing
/// both ways (the pinch's partial cover). The first run's walls and the second
/// run's are one rectangle on crossed diagonals, facing the SAME way, and the
/// two runs' cap triangles are copies on the same positions. One part.
MeshGL64 RunTwiceSquareSlitBetween() {
  const std::vector<std::array<double, 2>> contour = {
      {1, 0}, {2, 0}, {2, 2}, {0, 2}, {0, 0}, {1, 0},
      {1, 1}, {1, 0}, {2, 0}, {2, 2}, {0, 2}, {0, 0}};
  const int n = static_cast<int>(contour.size());
  const int tip = 6;
  std::vector<vec3> v;
  for (const int z : {0, 1})
    for (const auto& p : contour) v.push_back(vec3(p[0], p[1], z));
  std::vector<std::array<int, 3>> t;
  for (int i = 0; i < n; ++i) {
    const int j = (i + 1) % n;
    if (i != tip && j != tip) {
      t.push_back({n + tip, n + i, n + j});
      t.push_back({tip, j, i});
    }
    // the first run and the slit on one rule (each wall's diagonal from its
    // first corner's foot), the second run on the other
    if (i <= tip) {
      t.push_back({i, j, n + j});
      t.push_back({i, n + j, n + i});
    } else {
      t.push_back({i, j, n + i});
      t.push_back({j, n + j, n + i});
    }
  }
  return FuseMesh(v, t);
}

/// THE PINCH WITH A BLOCK ON ITS TOP: `PinchWalls(false)` and the block
/// `[0.5,1.5]^2 x [1,2]`, whose bottom lies on part of the pinch's top cap,
/// facing the other way. Two parts: the slit is one part's, the block's
/// contact is the move's.
MeshGL64 PinchUnderABlock() {
  const MeshGL64 a = PinchWalls(false);
  const MeshGL64 b =
      Manifold::Cube(vec3(1.0)).Translate(vec3(0.5, 0.5, 1)).GetMeshGL64();
  MeshGL64 out;
  out.numProp = 3;
  for (const MeshGL64* p : {&a, &b}) {
    const uint64_t base = out.vertProperties.size() / 3;
    for (size_t i = 0; i < p->vertProperties.size(); i += p->numProp)
      for (int k = 0; k < 3; ++k)
        out.vertProperties.push_back(p->vertProperties[i + k]);
    for (const uint64_t v : p->triVerts) out.triVerts.push_back(v + base);
  }
  return out;
}

/// THE SAME MESH WITH ITS FACES IN REVERSE ORDER, a renumbering
/// `b3pose::RenumberedInPlace` does not make (it keeps every face's index).
/// Face `t` becomes face `n - 1 - t` with its corners in the same order;
/// positions, normals and vertex indices are kept. The collider is rebuilt
/// over the new face order with every Morton code equal, which makes the
/// radix tree order its leaves by index alone (`CreateRadixTree` breaks equal
/// codes by index), so it is a valid tree for this order and its traversal is
/// complete. For an input that carries no properties beyond position.
Impl FacesReversed(const Impl& in) {
  Impl out = in;
  out.halfedge_.MakeUnique();
  const int n = static_cast<int>(in.NumTri());
  const auto newHalfedge = [n](int h) { return 3 * (n - 1 - h / 3) + h % 3; };
  for (int h = 0; h < 3 * n; ++h)
    out.halfedge_.Set(newHalfedge(h), in.halfedge_.Start(h),
                      newHalfedge(in.halfedge_.Pair(h)), in.halfedge_.Prop(h));
  for (int t = 0; t < n; ++t) {
    out.faceNormal_[n - 1 - t] = in.faceNormal_[t];
    if (in.meshRelation_.triRef.size() == static_cast<size_t>(n))
      out.meshRelation_.triRef[n - 1 - t] = in.meshRelation_.triRef[t];
  }
  manifold::Vec<manifold::Box> box(n, manifold::Box());
  manifold::Vec<uint32_t> morton(n, 0);
  for (int t = 0; t < n; ++t)
    for (const int i : {0, 1, 2})
      box[t].Union(out.vertPos_[out.halfedge_.Start(3 * t + i)]);
  out.collider_ = manifold::Collider(box, morton);
  return out;
}

/// THE SAME MESH WITH ITS VERTICES INTERLEAVED, a third vertex order beside
/// home and `RenumberedInPlace`'s reversal: vertex `v` becomes
/// `(v * k) mod n` for the smallest `k > 1` coprime to `n`, so neighbours in
/// the old numbering land `k` apart. Faces, their order and their corners'
/// order are kept, so the collider is still the mesh's own. For an input that
/// carries no properties beyond position.
Impl VertsInterleaved(const Impl& in) {
  Impl out = in;
  out.halfedge_.MakeUnique();
  const int n = static_cast<int>(in.NumVert());
  int k = 2;
  while (std::gcd(k, n) != 1) ++k;
  const auto newVert = [n, k](int v) {
    return static_cast<int>((static_cast<int64_t>(v) * k) % n);
  };
  for (int v = 0; v < n; ++v) {
    out.vertPos_[newVert(v)] = in.vertPos_[v];
    out.vertNormal_[newVert(v)] = in.vertNormal_[v];
  }
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const int start = newVert(in.halfedge_.Start(static_cast<int>(h)));
    out.halfedge_.Set(static_cast<int>(h), start,
                      in.halfedge_.Pair(static_cast<int>(h)), start);
  }
  return out;
}

/// Every vertex position of a surface as its raw bits, sorted, so two
/// surfaces can be compared bit for bit by position (`-0.0` and `0.0` differ
/// here, where `==` would call them one point).
std::vector<std::array<uint64_t, 3>> PositionBits(const Impl& m) {
  std::vector<std::array<uint64_t, 3>> out;
  for (const vec3& p : m.vertPos_) {
    std::array<uint64_t, 3> b;
    for (const int k : {0, 1, 2}) std::memcpy(&b[k], &p[k], sizeof(double));
    out.push_back(b);
  }
  std::sort(out.begin(), out.end());
  return out;
}

/// `FusePartialOpposedSheets` by name, so this binary still loads against a
/// library without it (where the tests that need it red at this lookup).
using PartialFuseFn = std::optional<Impl> (*)(
    const Impl&, const manifold::SelfParts&, manifold::ExecutionContext::Impl*);
PartialFuseFn PartialFuse() {
  return reinterpret_cast<PartialFuseFn>(
      dlsym(RTLD_DEFAULT,
            "_ZN8manifold24FusePartialOpposedSheetsERKNS_8Manifold4ImplERKNS_"
            "9SelfPartsEPNS_16ExecutionContext4ImplE"));
}

/// The raw surface is a valid complex with no pinched vertex, both numberings.
void ExpectRawValid(const FuseRun& r, const std::string& what) {
  EXPECT_TRUE(r.raised.empty()) << what << " " << r.raised;
  EXPECT_TRUE(r.resolved) << what;
  EXPECT_TRUE(r.rawRaised.empty()) << what << " " << r.rawRaised;
  EXPECT_TRUE(r.rawResolved) << what;
  EXPECT_TRUE(r.raw.IsManifold()) << what;
  EXPECT_TRUE(r.raw.Is2Manifold()) << what;
  EXPECT_EQ(CountPinchedVerts(r.raw), 0) << what;
}

}  // namespace

// THE BICONE MEMBERS WHOSE INNER FACE LIES INSIDE AN OUTER ONE.
// `bicone.edge`: the inner apex `(0,0,-2)` is on the outer edge `b0-oA`, so the
// inner faces `(b0,b1,iA)` and `(b2,b0,iA)` lie inside the outer faces
// `(b1,b0,oA)` and `(b0,b2,oA)`, facing the other way, and the truth (outer
// tetrahedron less inner) is the tetrahedron `b1, b2, iA, oA`.
// `bicone.face`: the inner apex `(0.5,0,-2)` is inside the outer face
// `(b1,b0,oA)`, and the truth has that face less the inner one, `(b0,oA,iA)`
// and
// `(oA,b1,iA)` (the only triangulation of that region on its corners), with the
// four faces neither cone shares. `bicone.axis.through`: the inner apex
// `(0,0,-6)` is past the outer one, so the inner cone holds the outer and the
// truth is empty. Each face of the truth is read off the input's own positions,
// with the input's own orientation. Before the step all three raised (minrepro:
// `kFacePairSegmentParity`, `kOutputDoubledSheet`, `kSourceEdgeParity`).
TEST(PartialOpposedFuse, AContainedBiconeFaceFusesAway) {
  const vec3 b0(0, 0, 0), b1(4, 0, 0), b2(0, 4, 0), oA(0, 0, -4);
  const vec3 edgeApex(0, 0, -2), faceApex(0.5, 0, -2), throughApex(0, 0, -6);
  const std::vector<std::pair<vec3, std::vector<OrientedFace>>> members = {
      {edgeApex, FacesOf({{b1, b2, edgeApex},
                          {b2, b1, oA},
                          {b1, edgeApex, oA},
                          {b2, oA, edgeApex}})},
      {faceApex, FacesOf({{b1, b2, faceApex},
                          {b2, b0, faceApex},
                          {b2, b1, oA},
                          {b0, b2, oA},
                          {b0, oA, faceApex},
                          {oA, b1, faceApex}})},
      {throughApex, {}},
  };
  for (const auto& [apex, truth] : members) {
    const Impl home(SixTriangleShell(apex));
    ASSERT_EQ(home.NumTri(), 6u);
    ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
    ASSERT_TRUE(
        manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
    for (const bool renumbered : {false, true}) {
      const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
      std::ostringstream what;
      what << "apex (" << apex.x << "," << apex.y << "," << apex.z << ") "
           << (renumbered ? "renumbered" : "home");
      const FuseRun r = RunFuse(in);
      ExpectRawValid(r, what.str());
      EXPECT_EQ(OrientedFaces(r.raw), truth) << what.str();
      EXPECT_EQ(OrientedFaces(r.out), truth) << what.str();
    }
  }
}

// THE SLIT RING AND THE PINCH: one rectangle on two diagonals, facing both
// ways, in one part. The cut is the crossing of the two diagonals, built from
// the four corners' positions, and after it both walls are the same four
// quadrants around it, which the exact fuse removes. The crossing is then no
// face's corner. Graded EXACTLY against the input's own winding, cell for
// cell (every face is in a coordinate plane), on the raw surface. The ring is
// one component of genus 1, the pinch one of genus 0. Before the step both
// raised `kFacePairSegmentParity` at both numberings.
TEST(PartialOpposedFuse, TheSlitWallsFuseAway) {
  const std::vector<std::pair<std::string, int>> shapes = {{"slit ring", 1},
                                                           {"pinch", 0}};
  for (const auto& [name, genus] : shapes) {
    const Impl home(name == "pinch" ? PinchWalls(false) : SlitRingMesh());
    ASSERT_EQ(manifold::SelfMoveParts(home).count, 1) << name;
    ASSERT_TRUE(
        manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite))
        << name;
    for (const bool renumbered : {false, true}) {
      const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
      const std::string what = name + (renumbered ? " renumbered" : " home");
      const FuseRun r = RunFuse(in);
      ExpectRawValid(r, what);
      EXPECT_FALSE(
          manifold::HasCoplanarOverlap(r.raw, manifold::SheetFacing::kEither))
          << what;
      const b3exact::CellGrade g = b3exact::GradeAgainstInputWinding(
          b3exact::FromMeshGL(manifold::GetMeshGLImpl<double, uint64_t>(in)),
          b3exact::FromMeshGL(
              manifold::GetMeshGLImpl<double, uint64_t>(r.raw)));
      ASSERT_TRUE(g.graded) << what << " " << g.why;
      EXPECT_GT(g.cells, 0) << what;
      EXPECT_TRUE(g.Exact()) << what << " " << g.Say();
      const Manifold published =
          Manifold::FromImpl(std::make_shared<Impl>(r.out));
      EXPECT_EQ(published.Genus(), genus) << what;
      EXPECT_EQ(published.Decompose().size(), 1u) << what;
    }
  }
}

// A CONSTRUCTED CORNER IS NOT A NUMBERING. The arm whose end face lies on a
// wall: the overlap is the triangle `b0, X1, X2`, with `X1` and `X2` where the
// end face's edges cross the wall's top edge, and both SURVIVE, as corners of
// the wall, the block's top, the end face and the prism's sides around the
// fused triangle. The input and its renumbering must publish the same surface
// bit for bit, read by position: the same oriented faces, the same vertex
// positions, the same vertex normals.
//
// THIS WITNESS CAN DISAGREE, and that is checked rather than assumed:
// `InPlaneMeet`, which builds a cut end as `a + t (b - a)`, is asked for every
// wall edge clipped against every wall face, and it builds each of the two
// crossings on TWO different bits, depending on which of the two edges is the
// one clipped. A step built on it has to pick one spelling, and a pick by
// index is a numbering (`RenumberedInPlace` reverses every index). The
// published surface carries one point per crossing.
TEST(PartialOpposedFuse, AConstructedCornerIsTheSameAtEveryNumbering) {
  const Impl home(ArmOnWall(true));
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  ASSERT_TRUE(
      manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
  const Impl renum = b3pose::RenumberedInPlace(home);
  // The crossings `InPlaneMeet` builds, by position, at each numbering: every
  // cut end of a wall edge clipped against a wall face that is not a stored
  // vertex.
  const auto inPlaneCuts = [](const Impl& m) {
    std::set<std::array<double, 3>> cuts;
    const auto onWall = [&](int v) { return m.vertPos_[v].x == 1.0; };
    for (int h = 0; h < static_cast<int>(m.halfedge_.size()); ++h) {
      if (!onWall(m.halfedge_.Start(h)) || !onWall(m.halfedge_.End(h)))
        continue;
      for (int f = 0; f < static_cast<int>(m.NumTri()); ++f) {
        if (f == h / 3) continue;
        bool wall = true;
        for (const int i : {0, 1, 2})
          wall = wall && onWall(m.halfedge_.Start(3 * f + i));
        if (!wall) continue;
        const manifold::InPlaneSegment seg = manifold::InPlaneMeet(m, h, f);
        if (!seg.ok) continue;
        for (const int e : {0, 1})
          if (seg.SourceVertex(e) < 0)
            cuts.insert({seg.pos[e].x, seg.pos[e].y, seg.pos[e].z});
      }
    }
    return cuts;
  };
  EXPECT_EQ(inPlaneCuts(home).size(), 4u)
      << "InPlaneMeet builds each crossing on one set of bits, so this input "
         "cannot show which spelling was picked";
  EXPECT_EQ(inPlaneCuts(renum).size(), 4u);

  const FuseRun a = RunFuse(home);
  const FuseRun b = RunFuse(renum);
  ExpectRawValid(a, "home");
  ExpectRawValid(b, "renumbered");
  EXPECT_FALSE(
      manifold::HasCoplanarOverlap(a.raw, manifold::SheetFacing::kEither));
  // The constructed corners survive: positions on the surface that are not
  // positions of the input.
  std::set<std::array<double, 3>> inputPos;
  for (const vec3& p : home.vertPos_) inputPos.insert({p.x, p.y, p.z});
  int constructed = 0;
  for (const vec3& p : a.out.vertPos_)
    constructed += inputPos.count({p.x, p.y, p.z}) == 0;
  EXPECT_EQ(constructed, 2) << "X1 and X2";
  for (const auto& [x, y, what] :
       {std::tuple<const Impl*, const Impl*, const char*>{&a.out, &b.out,
                                                          "published"},
        {&a.raw, &b.raw, "raw"}}) {
    EXPECT_EQ(OrientedFaces(*x), OrientedFaces(*y)) << what;
    ASSERT_EQ(x->NumVert(), y->NumVert()) << what;
    std::map<std::array<double, 3>, vec3> normalAt;
    for (size_t v = 0; v < y->NumVert(); ++v)
      normalAt[{y->vertPos_[v].x, y->vertPos_[v].y, y->vertPos_[v].z}] =
          y->vertNormal_[v];
    for (size_t v = 0; v < x->NumVert(); ++v) {
      const vec3& p = x->vertPos_[v];
      const auto it = normalAt.find({p.x, p.y, p.z});
      ASSERT_NE(it, normalAt.end()) << what << " vertex " << v;
      EXPECT_EQ(std::memcmp(&it->second, &x->vertNormal_[v], sizeof(vec3)), 0)
          << what << " vertex " << v << " normal";
    }
  }
}

// A FACE KEPT IN TWO WEDGES AT ONE CORNER LEAVES NO PINCHED VERTEX. Two other
// faces of the corner cross it and the part between them is buried. Grouping
// the corner as one node put both wedges on one output vertex, whose two fans
// the cleanup had to split.
TEST(PreCleanupAudit, AFaceKeptInTwoWedgesAtACornerLeavesNoPinchedVertex) {
  const Impl home = b3pose::PoseInput(sharedpos::BridgedBoxesPose(2));
  for (const bool renumbered : {false, true}) {
    const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
    ExpectRawValid(RunFuse(in), renumbered ? "renumbered" : "home");
  }
}

// THE ROUNDED COPLANARITY READING ON TILTED INPUT, RECORDED (owner ruling
// 2026-11-10: rounded is fine for now, with a tilted test that records the
// known gap). Two inputs moved through `Tilted`, a rotation and shift with
// full-width results, so a corner of one face is in the other face's plane
// only up to rounding.
//
// THE PINCH: the reading calls its walls NOT coplanar at both numberings, so
// the step does not see them. At home the operator now answers without it, with
// the untilted input's volume. Renumbered it raises at a corner whose written
// edges do not pair up: there an edge ending at a crossing vertex is recorded
// on a face that corners there too, the first case `CornerOffsets` names as
// not covered. `bicone.face`: the reading calls the inner
// apex off the outer face's plane at home and IN it renumbered (the
// renumbering rotates each face's corners, and the plane's normal is taken
// from the first corner): renumbered the step fuses and the operator answers,
// at home it does not and the publish check raises (`kOutputDoubledSheet`).
// So the reading, and with it whether the step fires, can depend on the
// numbering on such input. Either outcome changing reds this.
TEST(PartialOpposedFuse, TheTiltedReadingIsRecorded) {
  {
    const Impl home(PinchWalls(true));
    for (const bool renumbered : {false, true}) {
      const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
      EXPECT_FALSE(
          manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite))
          << renumbered;
      const FuseRun r = RunFuse(in);
      if (renumbered) {
        EXPECT_NE(r.raised.find("a face corner at a vertex where sheets cross "
                                "is kept in at most two wedges"),
                  std::string::npos)
            << r.raised;
      } else {
        ExpectRawValid(r, "tilted pinch");
        const FuseRun flat = RunFuse(Impl(PinchWalls(false)));
        ASSERT_TRUE(flat.resolved) << flat.raised;
        EXPECT_NEAR(r.out.GetProperty(Impl::Property::Volume),
                    flat.out.GetProperty(Impl::Property::Volume), 1e-12);
      }
    }
  }
  {
    const vec3 apex(0.5, 0, -2);
    std::vector<vec3> v = {vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0), apex,
                           vec3(0, 0, -4)};
    for (vec3& p : v) p = Tilted(p);
    const Impl home(FuseMesh(
        v, {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {1, 0, 4}, {2, 1, 4}, {0, 2, 4}}));
    const Impl renum = b3pose::RenumberedInPlace(home);
    EXPECT_FALSE(
        manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
    EXPECT_TRUE(
        manifold::HasCoplanarOverlap(renum, manifold::SheetFacing::kOpposite));
    const FuseRun h = RunFuse(home);
    EXPECT_NE(h.raised.find("kOutputDoubledSheet"), std::string::npos)
        << h.raised;
    const FuseRun r = RunFuse(renum);
    ExpectRawValid(r, "tilted bicone.face renumbered");
    EXPECT_EQ(r.raw.NumTri(), 6u);
  }
}

// THE NON-AVOIDANCE CONTROLS, read against the operator without the step
// (`ExpectTheStepLeftItAlone`, bit for bit). Each carries the overlap the
// step must NOT take, checked rather than assumed:
//   * ONE PART, SAME-FACING, IN PART OF EACH: the square run twice with the
//     second run's walls on the other diagonal. A step that cut every coplanar
//     overlap would cut these walls.
//   * TWO PARTS, OPPOSITE, IN PART OF EACH: one block on another, shifted.
//     The move's case. A step that ignored the part would cut it.
//   * NOTHING COPLANAR: the arm a quarter away from the wall. One part, and
//     the step must hand on the input itself (`std::nullopt`).
TEST(PartialOpposedFuse, WhatTheStepMustNotTakeIsLeftAlone) {
  const Impl twice(RunTwiceSquareCrossed());
  ASSERT_EQ(manifold::SelfMoveParts(twice).count, 1);
  ASSERT_TRUE(
      manifold::HasCoplanarOverlap(twice, manifold::SheetFacing::kSame));
  ASSERT_FALSE(
      manifold::HasCoplanarOverlap(twice, manifold::SheetFacing::kOpposite));
  // the crossed walls have no copy on their own positions
  const std::vector<OrientedFace> f = OrientedFaces(twice);
  int noCopy = 0;
  for (const OrientedFace& face : f)
    noCopy += std::count(f.begin(), f.end(), face) == 1;
  EXPECT_GT(noCopy, 0);

  const Impl blocks(TwoBlocksOffset());
  ASSERT_EQ(manifold::SelfMoveParts(blocks).count, 2);
  ASSERT_TRUE(
      manifold::HasCoplanarOverlap(blocks, manifold::SheetFacing::kOpposite));

  const Impl apart(ArmOnWall(false));
  ASSERT_EQ(manifold::SelfMoveParts(apart).count, 1);
  ASSERT_FALSE(
      manifold::HasCoplanarOverlap(apart, manifold::SheetFacing::kEither));
  const PartialFuseFn fuse = PartialFuse();
  ASSERT_NE(fuse, nullptr) << "FusePartialOpposedSheets is not reachable";

  for (const bool renumbered : {false, true}) {
    const auto at = [&](const Impl& m) {
      return renumbered ? b3pose::RenumberedInPlace(m) : m;
    };
    const std::string tag = renumbered ? ", renumbered" : "";
    ExpectTheStepLeftItAlone(at(twice), "same-facing crossed walls" + tag);
    ExpectTheStepLeftItAlone(at(blocks), "two blocks offset" + tag);
    ExpectTheStepLeftItAlone(at(apart), "arm off the wall" + tag);
    const Impl in = at(apart);
    EXPECT_FALSE(fuse(in, manifold::SelfMoveParts(in), nullptr).has_value())
        << tag;
  }
}

// AN OVERLAP CUT DIFFERENTLY ON EACH SIDE IS TILED ONCE AND FUSED. The U with
// one short arm: the short arm's wall is a rectangle inside the long arm's,
// facing the other way, and the long arm's diagonal crosses both the short
// wall's diagonal and its edge `y = 2`. Cut at those points, the two walls
// tile one quad of the overlap on two different diagonals, so before the
// step's tiling (b2) the exact fuse could not remove the overlap and the step
// handed on the input (this test was `...IsLeftAlone`, and the operator then
// raised the degree assert in `CornerRecordsPerFan` at both numberings). Now
// one face's tiling, the template's, is copied onto the other by one flip,
// and the overlap fuses away.
//
// THE TRUTH, from the input's own winding: the L `[0,2]^2 u [0,1] x [2,3]` of
// unit height, the doubled wall over `y in [1,2]` cancelling. Every face lies
// in a coordinate plane, so the raw surface is graded exactly, cell for cell.
//
// AT FOUR ORDERS: home, `RenumberedInPlace` (every vertex index reversed,
// every face's corners rotated), the faces in reverse order, and the vertices
// interleaved (a third vertex order). The published surface must be the same
// bit for bit by position. WHAT THIS CANNOT SEE, said plainly: which face is
// the template. Its tiling is put only on pieces inside the overlap, and the
// fuse removes exactly those, so no published surface carries it; the choice
// (by position, `PositionLess` on the sorted corners) is read by the lane's
// instrument at these four orders, not here.
TEST(PartialOpposedFuse, AnOverlapCutDifferentlyOnEachSideIsTiledOnceAndFused) {
  const Impl home(ShortArmU());
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  ASSERT_TRUE(
      manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
  const PartialFuseFn fuse = PartialFuse();
  ASSERT_NE(fuse, nullptr) << "FusePartialOpposedSheets is not reachable";
  const std::vector<std::pair<std::string, Impl>> inputs = {
      {"home", home},
      {"renumbered", b3pose::RenumberedInPlace(home)},
      {"faces reversed", FacesReversed(home)},
      {"vertices interleaved", VertsInterleaved(home)}};
  std::vector<std::array<uint64_t, 3>> first;
  std::vector<OrientedFace> firstFaces;
  for (const auto& [what, in] : inputs) {
    EXPECT_TRUE(fuse(in, manifold::SelfMoveParts(in), nullptr).has_value())
        << what;
    const FuseRun r = RunFuse(in);
    ExpectRawValid(r, what);
    EXPECT_FALSE(
        manifold::HasCoplanarOverlap(r.raw, manifold::SheetFacing::kEither))
        << what;
    const b3exact::CellGrade g = b3exact::GradeAgainstInputWinding(
        b3exact::FromMeshGL(manifold::GetMeshGLImpl<double, uint64_t>(in)),
        b3exact::FromMeshGL(manifold::GetMeshGLImpl<double, uint64_t>(r.raw)));
    ASSERT_TRUE(g.graded) << what << " " << g.why;
    EXPECT_GT(g.cells, 0) << what;
    EXPECT_TRUE(g.Exact()) << what << " " << g.Say();
    const Manifold published =
        Manifold::FromImpl(std::make_shared<Impl>(r.out));
    EXPECT_EQ(published.Volume(), 5.0) << what;
    EXPECT_EQ(published.Genus(), 0) << what;
    EXPECT_EQ(published.Decompose().size(), 1u) << what;
    if (first.empty()) {
      first = PositionBits(r.out);
      firstFaces = OrientedFaces(r.out);
    } else {
      EXPECT_EQ(PositionBits(r.out), first) << what;
      EXPECT_EQ(OrientedFaces(r.out), firstFaces) << what;
    }
  }
}

// A THIRD SHEET IN THE PLANE IS LEFT ALONE. The six-triangle bicone with its
// inner apex `iA = (2,0,-3)` in the outer face's plane `y = 0` but poking out
// of that face, and its inner face `(b1, b2, iA)` replaced by a fan to a new
// corner `q = (2,0,-1)` folded back onto `y = 0`. One part, seven faces. In
// the plane `y = 0` three faces: the inner face `Fi = (b0, b1, iA)` facing
// `+y`, the outer face `Fo = (b1, b0, oA)` and the fold `Fn = (iA, b1, q)`,
// both facing `-y`, so the nominated pairs are `Fi, Fo` and `Fi, Fn`.
// `Fo`'s edge `oA - b1` and `Fn`'s edge `q - iA` cross at `(2,0,-2)`, inside
// `Fi` (exact: `z = x - 4` and `x = 2`, `z` in `[-3,-1]`), and no step inserts
// that crossing, because `Fo` and `Fn` face the same way and are no pair.
// The tiling (b2) is asked to make both edges' pieces inside `Fi` edges of
// `Fi`; the second crosses the first, which an earlier insertion made, so no
// flip inside `Fi` can do it, and the step hands on the input itself. The
// operator answers on it exactly as without the step: MEASURED, it raises
// `kFacePairSegmentParity` at all four orders below, before and after the
// tiling, and that is printed rather than pinned. Read with the lane's
// instrument: the block is the insertion of `Fn`'s edge, against `Fo`'s
// piece `(1.6,0,-2.4) - (4,0,0)` made just before it (position order puts
// `Fo`'s first), at every order. This is the case `(b2)` names in WHERE IT
// DOES NOT FUSE; with two sheets in the plane it does not arise.
MeshGL64 FoldedOntoTheInnerFace() {
  return FuseMesh({vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0), vec3(2, 0, -3),
                   vec3(0, 0, -4), vec3(2, 0, -1)},
                  {{0, 1, 3},
                   {1, 2, 5},
                   {2, 3, 5},
                   {3, 1, 5},
                   {2, 0, 3},
                   {1, 0, 4},
                   {2, 1, 4},
                   {0, 2, 4}});
}

TEST(PartialOpposedFuse, AThirdSheetInThePlaneIsLeftAlone) {
  const Impl home(FoldedOntoTheInnerFace());
  ASSERT_EQ(home.status_, Manifold::Error::NoError);
  ASSERT_EQ(home.NumTri(), 8u);
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  ASSERT_TRUE(
      manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
  ASSERT_TRUE(manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kSame))
      << "the outer face and the fold overlap, facing the same way";
  const PartialFuseFn fuse = PartialFuse();
  ASSERT_NE(fuse, nullptr) << "FusePartialOpposedSheets is not reachable";
  const std::vector<std::pair<std::string, Impl>> inputs = {
      {"home", home},
      {"renumbered", b3pose::RenumberedInPlace(home)},
      {"faces reversed", FacesReversed(home)},
      {"vertices interleaved", VertsInterleaved(home)}};
  for (const auto& [what, in] : inputs) {
    EXPECT_FALSE(fuse(in, manifold::SelfMoveParts(in), nullptr).has_value())
        << what;
    ExpectTheStepLeftItAlone(in, "folded onto the inner face, " + what);
    const FuseRun r = RunFuse(in);
    std::cout << "THIRDSHEET " << what << " res=" << r.resolved << " raise=["
              << r.raised << "] out=" << r.out.NumTri() << "\n";
  }
}

// WHAT THE STEP MUST NOT TAKE, BESIDE WHAT IT TAKES. The controls above are
// inputs where the step finds nothing to fuse, and there the exact fuse's own
// one-part grouping and zero-net rule would stop a step that cut too much
// before anything changed. These two give the step an overlap it fuses, so a
// cut it should not make would be published:
//   * ONE PART, a slit beside same-facing overlaps: the slit's walls go, and
//     every other face of the input is in the step's output unchanged.
//   * TWO PARTS, a slit in one and a block on its top: the walls go, and every
//     face of the block and every other face of the pinch is in the output
//     unchanged.
TEST(PartialOpposedFuse, WhatTheStepMustNotTakeBesideWhatItTakes) {
  const PartialFuseFn fuse = PartialFuse();
  ASSERT_NE(fuse, nullptr) << "FusePartialOpposedSheets is not reachable";
  const auto isSlitWall = [](const OrientedFace& f) {
    for (const auto& p : f)
      if (p[0] != 1.0 || p[1] > 1.0) return false;
    return true;
  };
  for (const bool twoParts : {false, true}) {
    const Impl home(twoParts ? PinchUnderABlock()
                             : RunTwiceSquareSlitBetween());
    ASSERT_EQ(manifold::SelfMoveParts(home).count, twoParts ? 2 : 1);
    ASSERT_TRUE(
        manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
    if (!twoParts)
      ASSERT_TRUE(
          manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kSame));
    std::vector<OrientedFace> kept;
    int walls = 0;
    for (const OrientedFace& f : OrientedFaces(home)) {
      if (isSlitWall(f))
        ++walls;
      else
        kept.push_back(f);
    }
    ASSERT_EQ(walls, 4);
    for (const bool renumbered : {false, true}) {
      const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
      const std::string what =
          std::string(twoParts ? "two parts" : "one part") +
          (renumbered ? ", renumbered" : "");
      const std::optional<Impl> out =
          fuse(in, manifold::SelfMoveParts(in), nullptr);
      ASSERT_TRUE(out.has_value()) << what;
      EXPECT_EQ(OrientedFaces(*out), kept) << what;
    }
  }
}

// A CARRIED ZERO HAS ONE SIGN. The arm on the wall moved to the plane
// `x = 0`: the wall's corners store `0.0` and the end face's `-0.0`, which
// compare equal. Both constructed corners lie on segments whose ends share
// `x` (each crossing is of a wall edge with an end-face edge, all in that
// plane), so their `x` is carried rather than computed, and carrying one end's
// bits would make the sign a fact about which segment is named first, which
// the face order decides. The surface the operator publishes, read as raw
// position bits, must be the same at home, renumbered, and with the faces in
// reverse order, and the two constructed corners must read `x = +0.0`.
TEST(PartialOpposedFuse, ACarriedZeroHasOneSign) {
  const Impl home(ArmOnWall(true, true));
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  ASSERT_TRUE(
      manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
  int negativeZero = 0, positiveZero = 0;
  for (const vec3& p : home.vertPos_) {
    if (p.x != 0.0) continue;
    (std::signbit(p.x) ? negativeZero : positiveZero) += 1;
  }
  ASSERT_GT(negativeZero, 0);
  ASSERT_GT(positiveZero, 0);
  std::set<std::array<double, 3>> inputPos;
  for (const vec3& p : home.vertPos_) inputPos.insert({p.x, p.y, p.z});
  std::vector<std::array<uint64_t, 3>> first;
  const std::vector<std::pair<std::string, Impl>> inputs = {
      {"home", home},
      {"renumbered", b3pose::RenumberedInPlace(home)},
      {"faces reversed", FacesReversed(home)}};
  for (const auto& [what, in] : inputs) {
    const FuseRun r = RunFuse(in);
    ExpectRawValid(r, what);
    int constructed = 0;
    for (const vec3& p : r.out.vertPos_) {
      if (inputPos.count({p.x, p.y, p.z}) != 0) continue;
      ++constructed;
      EXPECT_EQ(p.x, 0.0) << what;
      EXPECT_FALSE(std::signbit(p.x)) << what << " a constructed corner "
                                      << "carries -0.0";
    }
    EXPECT_EQ(constructed, 2) << what;
    if (first.empty())
      first = PositionBits(r.out);
    else
      EXPECT_EQ(PositionBits(r.out), first) << what;
  }
}

// THE REFERENCE FACE OF THE ROUNDED READING, RECORDED (owner ruling
// 2026-11-11: recorded and queued, not repaired). `CoplanarFacePairRelation`
// tests `t1`'s corners against `t0`'s plane, and `SelfCollisions` hands each
// pair as `t0 <= t1` by face index, so which face is the plane is a numbering
// of the faces. `RenumberedInPlace` keeps every face's index, so no other
// witness here can see it. With the faces in reverse order every pair's two
// faces swap roles. Recorded on the two tilted inputs of
// `TheTiltedReadingIsRecorded`, where the reading rounds, and checked on the
// axis-aligned slit ring, where it cannot: there the step must answer alike.
// MEASURED: the tilted pinch reads not coplanar both ways. The tilted
// `bicone.face` reads NOT coplanar at home and coplanar with its faces
// reversed, where the step fuses and the operator resolves (6 faces, raw
// valid), while at home the publish check raises. Either outcome changing
// reds this.
TEST(PartialOpposedFuse, TheReferenceFaceIsRecorded) {
  {
    const Impl ring(SlitRingMesh());
    const FuseRun a = RunFuse(ring);
    const FuseRun b = RunFuse(FacesReversed(ring));
    ExpectRawValid(a, "slit ring");
    ExpectRawValid(b, "slit ring, faces reversed");
    EXPECT_EQ(OrientedFaces(a.raw), OrientedFaces(b.raw));
  }
  {
    const Impl pinch(PinchWalls(true));
    EXPECT_FALSE(
        manifold::HasCoplanarOverlap(pinch, manifold::SheetFacing::kOpposite));
    EXPECT_FALSE(manifold::HasCoplanarOverlap(
        FacesReversed(pinch), manifold::SheetFacing::kOpposite));
  }
  {
    std::vector<vec3> v = {vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0),
                           vec3(0.5, 0, -2), vec3(0, 0, -4)};
    for (vec3& p : v) p = Tilted(p);
    const Impl home(FuseMesh(
        v, {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {1, 0, 4}, {2, 1, 4}, {0, 2, 4}}));
    const Impl reversed = FacesReversed(home);
    EXPECT_FALSE(
        manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
    EXPECT_TRUE(manifold::HasCoplanarOverlap(reversed,
                                             manifold::SheetFacing::kOpposite));
    const FuseRun r = RunFuse(reversed);
    ExpectRawValid(r, "tilted bicone.face, faces reversed");
    EXPECT_EQ(r.raw.NumTri(), 6u);
  }
}

// ============================================================================
// AN INCLUDED CORNER A FACE NEVER VISITS (`cru-claude-shellfill`).
//
// THE SHAPE. A = `[0,4]^3` with a hole in its face `y = 4` (`x` in [0.5,1],
// `z` in [3,3.5]); B = `[1,5] x [2,6] x [0.5,4.5]` with a hole in its face
// `x = 1` (`y` in [4,5], `z` in [3,3.5]); the box tube
// `T = [0.5,1] x [4,5] x [3,3.5]` without its faces `y = 4` and `x = 1`, which
// are the two holes. A's hole rim at `x = 1` and B's hole rim at `y = 4` are
// ONE edge, so A's face `y = 4` and B's face `x = 1` meet along it. One part,
// 44 triangles, 24 vertices, every coordinate dyadic, no coplanar overlap of
// either facing. It is the join test's two-box shell (`TwoBoxShell(vec3(1, 2,
// 0.5))`) as the one-part partial fuse leaves it, built directly, so no fuse
// runs here.
//
// THE EXACT TRUTH, from the coordinates and no boolean: the winding is
// `[p in A] + [p in B] + [p in T]`, so `{w >= 1}` is `A u B u T`, volume
// `64 + 64 - 21 + 1/4 = 107.25`, genus 0 (T fills the notch about the shared
// edge, all four quadrants about it are solid).
//
// WHY IT FAILS. B's face `x = 1` passes through A. At the corners
// `(1,4,3)` and `(1,4,3.5)`, which ARE on the true boundary (`i03 = 1`), a
// triangle of B's face (and one of A's face `y = 4`) is buried on both sides
// near the corner: neither of its two source edges is emitted there and no
// segment end is written there (`r = 0, k = 0`), so it visits the corner zero
// times. `SizeOutput`'s corner term funded `|i03|` = one visit, the writers
// write the face's true retained polygon, and `kFaceBagFillsExactly` reported
// the face UNDER-filled, at both numberings.
//
// GREEN since the allocator funds the visits the writers make, `(r + k) / 2`
// per face corner (`CornerVisitExtraHalfSlots`, `cru-claude-shellbuild`): the
// exact truth with the cleanup skipped, at both numberings. Red on the
// library before that.
namespace {
MeshGL64 TubeIntoTwoBoxesMesh() {
  std::vector<vec3> verts;
  std::vector<std::array<int, 3>> tris;
  const auto vert = [&](const vec3& p) {
    for (size_t i = 0; i < verts.size(); ++i)
      if (verts[i] == p) return static_cast<int>(i);
    verts.push_back(p);
    return static_cast<int>(verts.size() - 1);
  };
  // one triangle wound so that its normal points along `n`
  const auto tri = [&](vec3 a, vec3 b, vec3 c, const vec3& n) {
    if (manifold::la::dot(manifold::la::cross(b - a, c - a), n) < 0)
      std::swap(b, c);
    tris.push_back({vert(a), vert(b), vert(c)});
  };
  // the rectangle `x_a = at`, `x_u` in [u0,u1], `x_w` in [w0,w1]
  // (u = a+1, w = a+2 mod 3), normal `s e_a`, optionally with a hole
  const auto rect = [&](int a, double at, double u0, double u1, double w0,
                        double w1, int s, const std::array<double, 4>* hole) {
    const int u = (a + 1) % 3, w = (a + 2) % 3;
    vec3 n(0.0);
    n[a] = s;
    const auto P = [&](double x, double y) {
      vec3 p;
      p[a] = at;
      p[u] = x;
      p[w] = y;
      return p;
    };
    const vec3 O[4] = {P(u0, w0), P(u1, w0), P(u1, w1), P(u0, w1)};
    if (hole == nullptr) {
      tri(O[0], O[1], O[2], n);
      tri(O[0], O[2], O[3], n);
      return;
    }
    const std::array<double, 4>& h = *hole;
    const vec3 I[4] = {P(h[0], h[2]), P(h[1], h[2]), P(h[1], h[3]),
                       P(h[0], h[3])};
    for (int k = 0; k < 4; ++k) {
      tri(O[k], O[(k + 1) % 4], I[(k + 1) % 4], n);
      tri(O[k], I[(k + 1) % 4], I[k], n);
    }
  };
  // a box, outward, with a hole in its face `2 a + side`
  const auto box = [&](const vec3& lo, const vec3& hi, int holeFace,
                       const std::array<double, 4>& hole) {
    for (int a = 0; a < 3; ++a)
      for (int side = 0; side < 2; ++side) {
        const int u = (a + 1) % 3, w = (a + 2) % 3;
        rect(a, side ? hi[a] : lo[a], lo[u], hi[u], lo[w], hi[w], side ? 1 : -1,
             2 * a + side == holeFace ? &hole : nullptr);
      }
  };
  // A's hole in `y = 4` is `z` in [3,3.5], `x` in [0.5,1] (u = z, w = x)
  box(vec3(0.0), vec3(4.0), 3, {3.0, 3.5, 0.5, 1.0});
  // B's hole in `x = 1` is `y` in [4,5], `z` in [3,3.5] (u = y, w = z)
  box(vec3(1, 2, 0.5), vec3(5, 6, 4.5), 0, {4.0, 5.0, 3.0, 3.5});
  // T: walls `x = 0.5` and `y = 5`, caps `z = 3` and `z = 3.5`
  rect(0, 0.5, 4, 5, 3, 3.5, -1, nullptr);
  rect(1, 5, 3, 3.5, 0.5, 1, 1, nullptr);
  rect(2, 3, 0.5, 1, 4, 5, -1, nullptr);
  rect(2, 3.5, 0.5, 1, 4, 5, 1, nullptr);
  return FuseMesh(verts, tris);
}
}  // namespace

TEST(PreCleanupAudit, ATubeIntoTwoOverlappingBoxesMeetsTheBarBeforeTheCleanup) {
  b3pose::Pose pose;
  pose.name = "shellfill.tube.two.boxes";
  pose.input = Manifold(TubeIntoTwoBoxesMesh());
  ASSERT_EQ(pose.input.Status(), Manifold::Error::NoError);
  pose.parts.push_back({Manifold::Cube(vec3(4.0)), false});
  pose.parts.push_back(
      {Manifold::Cube(vec3(4.0)).Translate(vec3(1, 2, 0.5)), false});
  pose.parts.push_back(
      {Manifold::Cube(vec3(0.5, 1, 0.5)).Translate(vec3(0.5, 4, 3)), false});
  ExpectOnePartPoseMeetsTheBar(pose, 107.25, 0, "TUBETWOBOXES",
                               [](const Impl& in, const std::string& name) {
                                 EXPECT_EQ(in.NumTri(), 44u) << name;
                                 EXPECT_EQ(in.NumVert(), 24u) << name;
                                 EXPECT_FALSE(manifold::HasCoplanarOverlap(
                                     in, manifold::SheetFacing::kOpposite))
                                     << name;
                                 EXPECT_FALSE(manifold::HasCoplanarOverlap(
                                     in, manifold::SheetFacing::kSame))
                                     << name;
                               });
  // AND EXACT, cell for cell, on the surface published with the cleanup
  // skipped, against the input's own winding (`b3_exact_cells.h`).
  const Impl home(TubeIntoTwoBoxesMesh());
  for (const bool renumbered : {false, true}) {
    const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
    const FuseRun r = RunFuse(in);
    ExpectRawValid(r, renumbered ? "renumbered" : "home");
    if (!r.rawResolved) continue;
    const b3exact::CellGrade g = b3exact::GradeAgainstInputWinding(
        b3exact::FromMeshGL(manifold::GetMeshGLImpl<double, uint64_t>(in)),
        b3exact::FromMeshGL(manifold::GetMeshGLImpl<double, uint64_t>(r.raw)));
    ASSERT_TRUE(g.graded) << g.why;
    EXPECT_GT(g.cells, 0);
    EXPECT_EQ(g.cellsWrong, 0) << renumbered << " " << g.Say();
    EXPECT_EQ(g.cellsNotSolid, 0) << renumbered << " " << g.Say();
  }
}
