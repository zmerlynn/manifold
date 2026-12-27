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

// THE POSE LEDGER - what the operator does to every committed pose, NAMED.
// `test/b3_pose_ledger.txt` is the committed answer; this is how it is read,
// written and compared.
//
//     # dyadic  ok=156 fail=182
//     dyadic.0                   ok valid=1 genus=0 comp=1 vol=13.5 sym=0
//     dyadic.1                   fail
//
// A `fail` row is ONE WORD, and `LedgerOk` says when a row is one. Three
// routes reach it:
//   - at least one of the operator's internal assertions did not hold, and it
//     handed back the input's own solid retriangulated;
//   - the operator resolved and a ledger-side check demoted the answer
//     (`OutputCarriesDoubledSheet`, `OutputLosesInputMaterial`);
//   - the operator resolved and a SECOND PASS still found work in its answer
//     (`SecondPass`).
// On the first route the volume, genus and component count would describe the
// pass-through, would read the same whatever we did, and would churn on any
// change to how faces are cut - which is the mesh-level pinning this file
// exists to remove, wearing a different column. On the other two there IS a
// solid of ours, but it is not an answer, and the ledger records only that.
// Its measured fields are not lost to the invariants: the writers read the
// symmetric difference off the record, not off the row.
//
// On an `ok` row `sym=-` means something else entirely: we DID produce a solid
// and no truth is known to difference it against. Do not read the two absences
// as the same thing.
//
// WHY IT REPLACED A 64-BIT DIGEST. The old pin hashed `(resolved, numTri)` per
// pose. A triangle count is a property of the TILING, so a legitimate
// retessellation reddened six baseline tests while the emitted SOLID stayed
// exactly as right - against the owner's standing ruling that decimation is
// `Simplify`'s job. And a hash is a list with the names thrown away: a re-pin
// was a 19-digit literal plus unverifiable prose about which poses moved. Here
// the `git diff` is the evidence. THERE IS NO TRIANGLE COUNT IN THIS FILE.
//
// NOTHING IS COPIED INTO CODE - not the rows and not the counts. `ok=`/`fail=`
// is a CHECKSUM derived from the rows beneath it, so a blind regeneration
// shows up as line one of the diff moving above the named rows that moved.
//
// THE BAND IS `b3pose::kSymDiffRelBand`, reused rather than reinvented, and it
// is a TEST tolerance on a measured volume - not a merge radius in the
// operator. **NEVER ACROSS FRAMES:** every comparison here is a pose's
// measured value against THE SAME POSE's recorded value, relative to that
// pose's own scale.
//
// REGENERATE (and land that as its own commit, saying what moved and why):
//   B3_LEDGER_REGENERATE=1 ./build/test/b3_precleanup_audit_test \
//       --gtest_filter='*TheLedgerIsTheCommittedAnswer*'

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "b3_pose_families.h"

namespace b3pose {

/// One pose's answer. When `ok` is false NOTHING else in the row is meaningful
/// or written. `valid` is `-1` where the reading binary cannot measure it -
/// only a binary that interposes `SimplifyTopology` can see the raw surface.
struct LedgerRow {
  std::string name;
  bool ok = false;
  int valid = -1;
  int genus = 0;
  int comp = 0;
  double vol = 0.0;
  bool hasSym = false;
  double sym = 0.0;
};

/// One family block: its checksum line and its poses, sorted by name.
struct LedgerFamily {
  std::string name;
  int ok = 0;
  int fail = 0;
  std::vector<LedgerRow> rows;
};

/// THE LEDGER'S ONE BIT: the operator's receipt, after the two demotions both
/// writers apply (`OutputCarriesDoubledSheet`, `OutputLosesInputMaterial`),
/// AND a second pass that finds nothing to do in the published answer (owner
/// ruling 2026-11-03). `second` is `SecondPass` of that answer, or null where
/// it was not asked because the pose did not resolve.
///
/// WHY THE SECOND PASS IS IN THE BIT. The solid columns grade volume, genus,
/// components and symmetric difference, and none of them asks whether the
/// published surface still crosses itself: a resolved answer at its exact
/// truth volume with `sym=0` can carry interior pierces. `SecondPassReading`
/// carries the argument and the three halves.
///
/// A pose that fails it is a `fail` row - one word, exactly like a failed
/// assertion - so the ledger stays one bit per pose, and `DyadicFirst.Sweep`
/// counts its `ok` with this same function.
inline bool LedgerOk(bool resolved, const SecondPassReading* second) {
  return resolved && second != nullptr && second->FoundNothingToDo();
}

/// One measured pose as a row. `valid` is the caller's; pass `-1` when it
/// cannot be measured. `second` is as for `LedgerOk`.
inline LedgerRow RowFromRecord(const std::string& name, const PoseRecord& rec,
                               int valid, const SecondPassReading* second) {
  LedgerRow r;
  r.name = name;
  r.ok = LedgerOk(rec.resolved, second);
  if (!r.ok) return r;
  r.valid = valid;
  r.genus = rec.genus;
  r.comp = rec.components;
  r.vol = rec.volume;
  r.hasSym = true;
  r.sym = rec.symmetricDifference;
  return r;
}

/// The committed answer, beside this header in the source tree. The
/// `__FILE__`-relative route is what makes a regeneration show up as a `git
/// diff`, and `b3_remove_overlaps3_test` already reads `test/models` this way.
inline std::string LedgerPath() {
  std::filesystem::path path(__FILE__);
  return (path.parent_path() / "b3_pose_ledger.txt").string();
}

inline constexpr const char* kRegenerateEnv = "B3_LEDGER_REGENERATE";

inline bool RegenerateRequested() {
  const char* v = getenv(kRegenerateEnv);
  return v != nullptr && v[0] != '\0' && v[0] != '0';
}

inline std::string FormatDouble(double v) {
  std::ostringstream out;
  out.precision(17);
  out << v;
  return out.str();
}

inline std::string FormatRow(const LedgerRow& r) {
  std::string name = r.name;
  while (name.size() < 26) name.push_back(' ');
  std::ostringstream out;
  out << name << " " << (r.ok ? "ok" : "fail");
  if (!r.ok) return out.str();
  out << " valid=" << r.valid << " genus=" << r.genus << " comp=" << r.comp
      << " vol=" << FormatDouble(r.vol)
      << " sym=" << (r.hasSym ? FormatDouble(r.sym) : std::string("-"));
  return out.str();
}

inline std::string FormatFamily(const LedgerFamily& f) {
  std::ostringstream out;
  out << "# " << f.name << "  ok=" << f.ok << " fail=" << f.fail << "\n";
  for (const LedgerRow& r : f.rows) out << FormatRow(r) << "\n";
  return out.str();
}

/// Sort by name and derive the checksum from the rows. It has no other source.
inline void FinishFamily(LedgerFamily* f) {
  std::sort(
      f->rows.begin(), f->rows.end(),
      [](const LedgerRow& a, const LedgerRow& b) { return a.name < b.name; });
  f->ok = 0;
  f->fail = 0;
  for (const LedgerRow& r : f->rows) {
    if (r.ok)
      ++f->ok;
    else
      ++f->fail;
  }
}

inline bool ParseInt(const std::string& token, const char* key, int* out) {
  const std::string prefix = std::string(key) + "=";
  if (token.compare(0, prefix.size(), prefix) != 0) return false;
  *out = std::stoi(token.substr(prefix.size()));
  return true;
}

/// Read the committed answer. On any problem `*error` is set and the caller
/// FAILS rather than skipping - a ratchet that silently does nothing is worse
/// than no ratchet.
inline std::vector<LedgerFamily> ReadLedger(std::string* error) {
  std::vector<LedgerFamily> out;
  std::ifstream stream(LedgerPath());
  if (!stream.is_open()) {
    *error = "could not open " + LedgerPath();
    return {};
  }
  std::string line;
  while (std::getline(stream, line)) {
    if (line.empty()) continue;
    std::istringstream in(line);
    // A FAMILY line is `# <name>  ok=...`. Any other `#` line is a comment -
    // the file opens with a block of them, and a parser that took every `#`
    // for a family invented one family per comment line.
    if (line[0] == '#' && line.find(" ok=") != std::string::npos) {
      LedgerFamily f;
      std::string hash;
      in >> hash >> f.name;
      std::string token;
      while (in >> token) {
        int v = 0;
        if (ParseInt(token, "ok", &v)) f.ok = v;
        if (ParseInt(token, "fail", &v)) f.fail = v;
      }
      out.push_back(std::move(f));
      continue;
    }
    if (line[0] == '#') continue;
    if (out.empty()) {
      *error = "a pose line before any family line: " + line;
      return {};
    }
    LedgerRow r;
    std::string verdict;
    in >> r.name >> verdict;
    r.ok = verdict == "ok";
    std::string token;
    while (in >> token) {
      int v = 0;
      if (ParseInt(token, "valid", &v)) r.valid = v;
      if (ParseInt(token, "genus", &v)) r.genus = v;
      if (ParseInt(token, "comp", &v)) r.comp = v;
      if (token.compare(0, 4, "vol=") == 0) r.vol = std::stod(token.substr(4));
      if (token.compare(0, 4, "sym=") == 0 && token != "sym=-") {
        r.hasSym = true;
        r.sym = std::stod(token.substr(4));
      }
    }
    out.back().rows.push_back(std::move(r));
  }
  return out;
}

/// The band, applied to ONE pose against ITS OWN recorded value. Same frame,
/// always - see the header note.
inline bool WithinBand(double got, double want, double scale) {
  return std::abs(got - want) <= kSymDiffRelBand * std::max(scale, 1.0);
}

/// Grade a measured family against the committed one. One complaint per
/// disagreement, each naming the POSE and the FIELD - the diagnostic a hash
/// cannot give. `valid` is compared only where the reading binary measured it.
inline std::vector<std::string> CompareFamily(const LedgerFamily& got,
                                              const LedgerFamily& want) {
  std::vector<std::string> out;
  const auto say = [&out](const std::string& s) { out.push_back(s); };
  if (got.ok != want.ok)
    say(want.name + ": ok " + std::to_string(got.ok) + ", ledger says " +
        std::to_string(want.ok));
  if (got.fail != want.fail)
    say(want.name + ": fail " + std::to_string(got.fail) + ", ledger says " +
        std::to_string(want.fail));

  size_t i = 0, j = 0;
  while (i < got.rows.size() || j < want.rows.size()) {
    if (j == want.rows.size() ||
        (i < got.rows.size() && got.rows[i].name < want.rows[j].name)) {
      say(got.rows[i].name + ": in the run, NOT in the ledger");
      ++i;
      continue;
    }
    if (i == got.rows.size() || want.rows[j].name < got.rows[i].name) {
      say(want.rows[j].name + ": in the ledger, NOT in the run");
      ++j;
      continue;
    }
    const LedgerRow& a = got.rows[i];
    const LedgerRow& b = want.rows[j];
    ++i;
    ++j;
    if (a.ok != b.ok) {
      say(a.name +
          (a.ok ? ": is `ok` now (resolves, no demotion, second pass finds"
                  " nothing), the ledger has it `fail`"
                : ": is `fail` now (an assertion, a demotion or the second"
                  " pass), the ledger has it `ok`"));
      continue;  // Nothing else in a failing row is written or meaningful.
    }
    if (!a.ok) continue;
    const auto whole = [&say, &a](const char* field, int mine, int theirs) {
      if (mine != theirs)
        say(a.name + ": " + field + " " + std::to_string(mine) +
            ", ledger says " + std::to_string(theirs));
    };
    whole("genus", a.genus, b.genus);
    whole("comp", a.comp, b.comp);
    if (a.valid >= 0) whole("valid", a.valid, b.valid);
    if (!WithinBand(a.vol, b.vol, std::abs(b.vol)))
      say(a.name + ": vol " + FormatDouble(a.vol) + ", ledger says " +
          FormatDouble(b.vol));
    if (a.hasSym != b.hasSym)
      say(a.name + ": sym is " + (a.hasSym ? "a number" : "absent") +
          ", ledger says it is " + (b.hasSym ? "a number" : "absent"));
    else if (a.hasSym && !WithinBand(a.sym, b.sym, std::abs(b.vol)))
      say(a.name + ": sym " + FormatDouble(a.sym) + ", ledger says " +
          FormatDouble(b.sym));
  }
  return out;
}

inline const LedgerFamily* FindFamily(const std::vector<LedgerFamily>& all,
                                      const std::string& name) {
  for (const LedgerFamily& f : all)
    if (f.name == name) return &f;
  return nullptr;
}

inline void WriteLedger(const std::vector<LedgerFamily>& families,
                        std::string* error) {
  std::ofstream stream(LedgerPath(), std::ios::trunc);
  if (!stream.is_open()) {
    *error = "could not write " + LedgerPath();
    return;
  }
  stream
      << "# THE POSE LEDGER, generated. A `fail` row means at least one of "
         "the\n"
         "# operator's internal assertions did not hold, or a second pass\n"
         "# still found work in its answer, so there is no answer of ours to\n"
         "# characterise and the rest of the row is empty. On an\n"
         "# `ok` row `sym=-` means the opposite: a solid was produced and no\n"
         "# truth is known for it. `ok=`/`fail=` is a checksum derived from\n"
         "# the rows. No triangle count, by design - see b3_pose_ledger.h.\n"
         "# Regenerate:  B3_LEDGER_REGENERATE=1 "
         "./build/test/b3_precleanup_audit_test \\\n"
         "#              --gtest_filter='*TheLedgerIsTheCommittedAnswer*'\n";
  for (const LedgerFamily& f : families) stream << FormatFamily(f);
}

}  // namespace b3pose
