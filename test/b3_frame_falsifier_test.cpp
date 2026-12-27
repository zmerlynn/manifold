// Copyright 2024 The Manifold Authors.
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

// THE FRAME FALSIFIER - A FROZEN MODEL OF A RANK, NOT A GATE ON `src/`.
// `COPLANAR-ADJUDICATION-DESIGN-V2.md` Stage 1, built by `cru-v2-stage1`,
// re-graded and re-labelled by `cru-falsifier-wire` (2026-08-14).
//
// ==========================================================================
// READ THIS SENTENCE BEFORE QUOTING ANY NUMBER IN THIS FILE.
//
// ON EVERY POSE THIS BINARY LOOKS AT, THE OPERATOR DOES NOT COMPUTE THE RANK
// THIS FILE REPORTS. `RemoveOverlaps3D` builds `SheetOrder` only when
// `anyCoincidentClass` is true (`src/boolean_result.cpp`, at the
// `anyCoincidentClass ? CoincidentSheetOrder(in, sides) : SheetOrder{}` line),
// and that value is ZERO on all three notch frames, on all three slab frames
// and on the identical-twin fixture - MEASURED from the operator's own
// exported `OnePointPerEdgeAndPlane`, pinned by
// `TheOperatorNeverBuildsThisRankOnAnyGatePose` below. So `patchMin`, `depth`
// and the B/A/B winner are readings of a computation `src/` skips there.
//
// THAT DOES NOT MAKE THE READING WORTHLESS - it is what killed V1, and it
// remains a counterexample generator for any design that would promote the
// rank to a PATCH-WIDE OWNERSHIP AUTHORITY, because such a design would make
// the operator compute it everywhere. IT DOES MEAN THIS BINARY IS NOT A
// PERMANENT GATE ON CURRENT SOURCE BEHAVIOUR, and the header used to claim it
// was. `cru-codex-gate3` verdict 7 caught that; the measurements below are
// this lane's, taken at the code.
// ==========================================================================
//
// WHY IT EXISTS. V1 of that design (`COPLANAR-ADJUDICATION-DESIGN.md`) was
// KILLED before a line of it was built, by one measurement: the patch rank it
// wanted to promote to a patch-wide ownership authority is decided by
// `patchMin`, which is a FACE INDEX, and an axis cycle permutes face indices
// with no relation to the geometry. `cru-rank-reversal` ran one solid through
// three exact integer frames and got three different winners. That cost one
// lane instead of three stages ONLY BECAUSE THE MEASUREMENT WAS CHEAP.
//
// THE NAME IS AN ADDRESS AND IT DID NOT CHANGE. "Frame falsifier" is accurate
// - the file falsifies frame-invariance of a rank - and V2 and three lane
// notebooks already point at it by this name. What was wrong was the header's
// claim to be "wired to a gate", which is deleted, and one test name, which is
// corrected below.
//
// ==========================================================================
// WHAT THIS INSTRUMENT CANNOT SEE. This list has been wrong before and is
// expected to be incomplete now.
// ==========================================================================
//
// (1) IT IS A MIRROR OF `src/`, NOT A CALL INTO IT, AND NOTHING GRADES THE
//     MIRROR'S AGREEMENT. `HalfedgeIsFlat`, `SheetOrder`,
//     `CoincidentSheetOrder`, `SourceNormal` and `EdgeFaceInFacePlane` all
//     live in the SECOND anonymous namespace of `src/boolean_result.cpp` and
//     no test can call them. The copies below are re-spellings, which is an
//     established shape here (`b3_reflexscreen2_dissect_test.cpp` spells
//     `SourceNormal` and `EdgeFaceInFacePlane`'s question the same way).
//
//     THE PREVIOUS HEADER SAID `TheMirrorReproducesWhatTheOperatorMeasured`
//     NARROWED THIS. IT DOES NOT. That test compares a MIRROR-computed value
//     with a constant transcribed out of a since-deleted `src/` probe, so both
//     sides move together when the mirror is edited and neither side moves
//     when `src/` is. It is renamed below to say what it pins. MEASURED by
//     `cru-falsifier-wire`, four deliberate source-only breaks, assert tree:
//
//       `SheetSortKey`: `dir *` -> `-dir *` ......... THIS BINARY 15/15 GREEN,
//                                                     1,770-row ledger RED
//       `CoincidentSheetOrder`: patchMin takes MAX .. GREEN, ledger GREEN
//       `CoincidentSheetOrder`: union-find OFF,
//           every patch a singleton in `src/` ...... GREEN, ledger GREEN
//       `HalfedgeIsFlat`: `return false;` .......... 2 of 15 RED, ledger RED
//
//     Read those four rows together and they say three things. The function
//     that DECIDES the winner (`SheetSortKey`) can be reversed in `src/` with
//     this binary fully green - that is the pass-while-property-false
//     construction, demonstrated rather than argued, and the LEDGER is what
//     catches it. `HalfedgeIsFlat` is the exception: this binary DOES red on
//     it, not through the mirror but through the exported
//     `WindingStepAlongSourceEdge`, which calls `EdgeEndAtFaceIsNoTransition`,
//     which calls it - so `wMinus` moves, `depth` moves and two rank tests
//     red. And the flat-patch aggregation itself can be DELETED FROM `src/`
//     with nothing in this tree noticing, this binary and the whole ledger
//     included.
//
// (2) THE WINDING HALF NO LONGER MISSES A GRAZE PASS. `depth` reads
// `sides.wMinus[v] - 1`, and
//     `sides` here is `LabelSides(in, OnePointPerEdgeAndPlane(in,
//     SelfIntersect12(in)),
//     ...)`. The operator used to insert a graze dedup between those two.
//     `cru-claude-landmove` deleted it with the input-coordinate stratum, so
//     the gap is gone.
//     THE `patchMin` HALF IS UNAFFECTED - it is pure halfedge connectivity and
//     reads no winding at all.
//
// (3) IT MEASURES A RANK, NOT A SOLID. Nothing here says a frame-dependent
//     winner produces a wrong output. V2 section 1.2 is explicit that it need
//     not: what must be frame-stable is the emitted solid, not the
//     provenance. `cru-rank-reversal` measured the reversal to be a strict
//     no-op on all 1,770 poses, and this lane's break 2 is an independent
//     confirmation of that from the other direction. So a red here is a
//     statement about an ORDERING AUTHORITY and about nothing else, and a
//     design is entitled to answer it by not building one.
//
// (4) IT SEES ONLY TWO-PATCH SAME-FACING COPLANAR CONTACTS, and only on the
//     six committed poses it is pointed at. A third patch in one plane, an
//     anti-facing stack, a contact with no positive-length in-plane clip, and
//     every pose outside the two orbits are all outside it. V2 section 7 lists
//     these as out of scope for the design too; that does not make them out of
//     scope for reality.
//
// (5) THE ENDPOINT PROBE IS A SUPERSET OF THE REAL KEY POPULATIONS. It reads
//     every positive-length clip between two coplanar same-facing cross-part
//     faces. `CutKey` (since deleted) and `PosKey` see a NARROWER set -
//     retained rows, after `i12` and delivery. That is deliberate (V2 3.2 calls
//     it the charitable reading) and it means a "no frame-stable order exists
//     here" reading is evidence, while a "one exists" reading would not have
//     been.
//
// (6) IT IS QUADRATIC IN THE MESH. `Contacts` walks halfedges against faces.
//     That is fine for a 48-triangle pose and it is NOT a shape any shipped
//     path may take (V2 section 6 fails a design on exactly this). Nothing
//     here is on a shipped path.
//
// (7) THE PINCH READOUT IS NOT IN THIS FILE, ON PURPOSE. `CountPinchedVerts`
//     already exists in `test/b3_precleanup_audit_test.cpp`, with a whole-
//     corpus sweep (`NoGeneratedPoseHandsThePinchRepairToTheCleanup`) and a
//     firing witness. RE-POINTED 2026-08-21: the witness used to be
//     `TwoButtJointsMeetingAtOnePointNeedThePinchRepair` expecting 1, which is
//     now `TwoButtJointsMeetingAtOnePointKeepTheirFansApart` expecting 0 -
//     the producer keeps the two fans apart, so the firing control moved to
//     `PinchData.WhatEveryPublicQueryReadsOnAPinchedSurface`, which welds that
//     witness's two origin records into one and reads 1 off the result.
//     Stage 1's brief says to reuse the count, not rebuild it, and no
//     binary needs it in two places yet - the first stage that does moves it
//     to a shared header.
//     THIS PARAGRAPH IS THE WHOLE MECHANISM. There used to be a test named
//     `ThePinchReadoutIsSomebodyElsesAndItIsCited` whose entire body was
//     `SUCCEED()`. It could not fail, so it enforced nothing this comment does
//     not, and it read on a test list as though the pinch count were graded
//     here. `cru-falsifier-wire` deleted it. The obligation it named - that a
//     later stage reuses the count rather than rebuilding it - was never
//     enforced by anything and is still not; it is documentation, and saying so
//     is more honest than a green row ([[deleting-a-token-does-not-retire-its-
//     obligation]]).
//
// (8) ON THE SIX GATE POSES THE MIRROR'S TWO HALVES ARE ONLY JOINTLY GRADED,
//     AND THAT WAS MEASURED RATHER THAN ASSUMED. Deliberate breaks, Release,
//     2026-08-14 (`cru-v2-stage1`):
//
//       `HalfedgeIsFlat` loses `EdgeFaceInFacePlane` .......... 13/13 GREEN
//       `HalfedgeIsFlat`'s `<= 0.0` weakened to `< 0.0` ....... 13/13 GREEN
//       BOTH AT ONCE .......................................... 9 of 13 RED
//       `WinnerOf`'s two branches swapped ..................... 2 of 13 RED
//
//     THE FIRST ROW IS NOW CLOSED and the row is kept because it says why the
//     pyramid exists: with `TheMirrorsTwoHalvesAreBothLoadBearing` added, the
//     same break reds 1 of 14. The second row is still open.
//
//     The two halves are REDUNDANT WITH EACH OTHER on these poses: every
//     crease in a notch or a slab is at 90 or 270 degrees, so an adjacent
//     non-coplanar pair has a source-normal dot of EXACTLY ZERO and either
//     half rejects it alone. That is preamble 8.8's shape - term by term
//     invisible, jointly load bearing - and it is the reason
//     `TheMirrorsTwoHalvesAreBothLoadBearing` below builds a squat pyramid,
//     whose 45-degree creases have a POSITIVE dot and are not coplanar, so
//     the coplanarity half decides alone there.
//     STILL NOT GRADED, and it is named rather than papered over: the
//     `<= 0.0` boundary itself is only reachable on a DEGENERATE face, where
//     `SourceNormal` is exactly zero (the `src` comment says so at
//     `HalfedgeIsFlat`), and no `Manifold::Impl` this file can build carries
//     one.
//
// (9) THE ONE ROUTE THAT WOULD MAKE THIS A REAL GATE IS NOT AVAILABLE TO A
//     TEST-ONLY LANE, AND IT IS NAMED HERE SO THE NEXT `src/`-OWNING LANE CAN
//     TAKE IT. `RemoveOverlaps3D` already carries a DEBUG-only out-parameter
//     for exactly this shape of problem - `ParityTally`, `std::optional` so
//     that NOT COMPUTED and COMPUTED-AND-EMPTY are distinguishable, `reset()`
//     at entry, absent from the release signature. A second such readout
//     carrying the operator's own `SheetOrder` (or just the ranked winner per
//     coincident class) would let every number in this file be a DIFFERENTIAL
//     against `src/` instead of a mirror. Until then the mirror's agreement is
//     ungraded and the four breaks in limit (1) are the size of that hole.
//     `PreCleanupRecord` is NOT a second precedent for this, though it is
//     sometimes cited as one: it is a struct in
//     `test/b3_precleanup_audit_test.cpp`, not a `src/` readout.
//
// (10) IT SAYS NOTHING ABOUT WHETHER THE RANK IS NEEDED. Breaks 2 and 4 in
//     limit (1) reach further than this file's subject: on the 1,770 committed
//     poses, `patchMin`'s DIRECTION and the flat-patch AGGREGATION are both
//     inert, while the SIGN of the sheet sort is load bearing (break 1 costs
//     `cop.four.stack.{x,y,z,zm}` and eight `ulpladder.cluster.*`). That is a
//     necessity question about `src/`, it belongs to a lane that owns `src/`,
//     and nothing here enforces it.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {

namespace la = linalg;

using manifold::InPlaneSegment;
using manifold::Intersections;
using manifold::vec3;
using Impl = manifold::Manifold::Impl;

// ---------------------------------------------------------------------------
// MIRRORS. See limit (1) in the header.
// ---------------------------------------------------------------------------

/// `SourceNormal` in `src/boolean_result.cpp` - the RAW cross product of the
/// face's stored corners, not `faceNormal_`, which is normalized and
/// overwritable by `SetNormalsAndCoplanar`.
vec3 SourceNormal(const Impl& in, int tri) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
  return la::cross(p1 - p0, p2 - p0);
}

/// `EdgeFaceInFacePlane` in `src/boolean_result.cpp`. Despite the name it is a
/// FACE-vs-FACE coplanarity test: the HIGHER-indexed of the two triangles has
/// all three corners at exactly zero height above the LOWER-indexed one's
/// plane. Taking the lower index as the origin is what makes it symmetric in
/// the pair; the src comment says the height itself is still an ordinary
/// binary64 degree-3 determinant and a rotation of the origin face's corners
/// can flip it.
bool EdgeFaceInFacePlane(const Impl& in, int he, int face) {
  const int tri = std::max(he / 3, face);
  face = std::min(he / 3, face);
  const vec3 nf = SourceNormal(in, face);
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  for (const int c : {0, 1, 2})
    if (la::dot(nf, in.vertPos_[in.halfedge_.Start(3 * tri + c)] - p0) != 0.0)
      return false;
  return true;
}

/// THE MIRROR OF `HalfedgeIsFlat` IS DELETED AND THE SHIPPED ONE IS CALLED
/// INSTEAD - `cru-claude-clipend` exported it from `boolean_result.cpp` through
/// `boolean3.h` for `Kernel12`, and a copy beside the original is a second
/// implementation of one decision. The copy's only difference was a
/// `Pair(he) < 0` guard, which no input this file builds can reach: every one
/// is a valid closed `Manifold::Impl`, where `Pair` is a permutation. THE
/// MUTATION STUDY IN THIS FILE'S HEADER IS UNCHANGED AND IS NOW STRICTLY
/// STRONGER: it mutates the symbol in `src/`, and this readout used to be blind
/// to that because it carried its own copy.
using manifold::HalfedgeIsFlat;

/// `SheetOrder` and `CoincidentSheetOrder` in `src/boolean_result.cpp`, minus
/// the `Any()` gate, which is about whether the operator BUILDS it. This file
/// always builds it - that is the whole point of a readout, and it is also the
/// reason a number here can exist on a pose where the operator never consults
/// one (measured by `cru-rank-reversal`: `anyCoincidentClass = 0` on all three
/// notch frames, so `src/` does not build this there at all).
struct SheetOrder {
  std::vector<int> depth;
  std::vector<int> patchMin;
};

SheetOrder CoincidentSheetOrder(const Impl& in,
                                const manifold::TwoSidedWinding& sides) {
  const int numTri = static_cast<int>(in.NumTri());
  std::vector<int> up(numTri);
  for (int t = 0; t < numTri; ++t) up[t] = t;
  const auto root = [&up](int x) {
    while (up[x] != x) x = up[x] = up[up[x]];
    return x;
  };
  for (int he = 0; he < 3 * numTri; ++he) {
    const int pair = in.halfedge_.Pair(he);
    if (pair <= he) continue;
    if (!HalfedgeIsFlat(in, he)) continue;
    up[root(he / 3)] = root(pair / 3);
  }
  SheetOrder out;
  out.depth.assign(numTri, std::numeric_limits<int>::max());
  out.patchMin.assign(numTri, numTri);
  for (int tri = 0; tri < numTri; ++tri) {
    const int r = root(tri);
    out.patchMin[r] = std::min(out.patchMin[r], tri);
    for (int c = 0; c < 3; ++c)
      out.depth[r] = std::min(
          out.depth[r], sides.wMinus[in.halfedge_.Start(3 * tri + c)] - 1);
  }
  for (int tri = 0; tri < numTri; ++tri) {
    const int r = root(tri);
    out.depth[tri] = out.depth[r];
    out.patchMin[tri] = out.patchMin[r];
  }
  return out;
}

/// `PositionBits` in `src/boolean_result.cpp` - the raw binary64 bits per
/// coordinate, with `-0.0` normalized to `+0.0`. V2 1.1 is explicit that raw
/// `uint64_t` order is NOT numeric order across the sign boundary; every
/// coordinate in the two committed orbits is non-negative, so on THESE poses
/// the two orders agree, and `TheRawBitOrderIsNotNumericOrderBelowZero` pins
/// that they do not agree in general.
using Bits = std::array<uint64_t, 3>;

Bits PositionBits(const vec3& v) {
  Bits out{};
  for (const int c : {0, 1, 2}) {
    const double x = v[c] == 0.0 ? 0.0 : v[c];
    uint64_t bits = 0;
    std::memcpy(&bits, &x, sizeof(bits));
    out[c] = bits;
  }
  return out;
}

std::string ShowBits(const Bits& b) {
  std::string s = "(";
  for (const int c : {0, 1, 2}) {
    double x = 0.0;
    std::memcpy(&x, &b[c], sizeof(x));
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%g", x);
    s += buf;
    if (c < 2) s += ",";
  }
  return s + ")";
}

// ---------------------------------------------------------------------------
// THE POSE UNDER THE INSTRUMENT
// ---------------------------------------------------------------------------

/// The label pipeline the operator runs. Limit (2): a graze pass it used to
/// skip is since deleted from the operator.
struct Scene {
  Impl in;
  Intersections selfX;
  /// `OnePointPerEdgeAndPlane`'s own per-record class label, taken from the
  /// EXPORTED out-parameter rather than re-derived - so this one field is the
  /// operator's answer and not a mirror's. It is what `src/` gates
  /// `CoincidentSheetOrder` on, and on every pose in this file it is `-1`
  /// everywhere: see the header banner.
  std::vector<int> planeClass;
  manifold::TwoSidedWinding sides;
  SheetOrder sheets;
  /// Per FACE: which source part it came from. `PoseInput` concatenates the
  /// parts, and `PartOfFace` CHECKS that the concatenation survived into the
  /// `Impl` rather than assuming it.
  std::vector<int> part;
  int numPart = 0;
};

/// Which source part each face belongs to, established STRUCTURALLY and not by
/// arithmetic: the parts share no vertex (`PoseInput` concatenates MeshGL64s
/// with disjoint index bases and the ingest does not merge across them -
/// `cru-rank-reversal`'s `[DUPVERT]` probe measured three distinct vertex
/// indices at one position on `dyadic.0`), so each part is one halfedge-
/// connected component. Components are numbered by their least face index,
/// which is the concatenation order.
std::vector<int> PartOfFace(const Impl& in, int* numPart) {
  const int numTri = static_cast<int>(in.NumTri());
  std::vector<int> up(numTri);
  for (int t = 0; t < numTri; ++t) up[t] = t;
  const auto root = [&up](int x) {
    while (up[x] != x) x = up[x] = up[up[x]];
    return x;
  };
  for (int he = 0; he < 3 * numTri; ++he) {
    const int pair = in.halfedge_.Pair(he);
    if (pair <= he) continue;
    up[root(he / 3)] = root(pair / 3);
  }
  std::map<int, int> label;
  std::vector<int> out(numTri, -1);
  for (int t = 0; t < numTri; ++t) {
    const int r = root(t);
    const auto it = label.find(r);
    if (it == label.end()) {
      const int next = static_cast<int>(label.size());
      label[r] = next;
      out[t] = next;
    } else {
      out[t] = it->second;
    }
  }
  *numPart = static_cast<int>(label.size());
  return out;
}

Scene Look(const b3pose::Pose& pose) {
  Scene s{b3pose::PoseInput(pose), {}, {}, {}, {}, {}, 0};
  s.selfX = manifold::OnePointPerEdgeAndPlane(
      s.in, manifold::SelfIntersect12(s.in), &s.planeClass);
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(s.in, s.selfX);
  s.sides = manifold::LabelSides(s.in, s.selfX, steps.net);
  s.sheets = CoincidentSheetOrder(s.in, s.sides);
  s.part = PartOfFace(s.in, &s.numPart);
  return s;
}

/// THE OPERATOR'S OWN GATE VALUE, spelled the way `src/` spells it:
/// `std::any_of(planeClass, c >= 0)`. Not a mirror - `planeClass` above comes
/// out of the exported producer.
///
/// NO SLACK LEFT. `src/` used to run a graze dedup between the producer and
/// this test that only FILTERED the class vector, so this was an UPPER BOUND.
/// That pass is since deleted, so this reads the class vector the operator
/// reads.
bool AnyCoincidentClass(const Scene& s) {
  for (const int c : s.planeClass)
    if (c >= 0) return true;
  return false;
}

int CoincidentClassMembers(const Scene& s) {
  int n = 0;
  for (const int c : s.planeClass) n += c >= 0 ? 1 : 0;
  return n;
}

// ---------------------------------------------------------------------------
// READOUT 1 - flat-patch depth and `patchMin`
// ---------------------------------------------------------------------------

struct Patch {
  int patchMin = -1;
  int depth = 0;
  int faces = 0;
  int part = -1;
  /// READOUT 3 - the least source position over the whole patch. A CONTROL,
  /// never a candidate: V2 3.3 measures it passing both committed orbits and
  /// then refuses to propose it, because the exact `p,q` witness of 1.1
  /// reverses it under the same axis cycle and two identical patches tie.
  Bits leastVert{};
};

std::map<int, Patch> FlatPatches(const Scene& s) {
  std::map<int, Patch> out;
  for (int t = 0; t < static_cast<int>(s.in.NumTri()); ++t) {
    const int key = s.sheets.patchMin[t];
    Patch& p = out[key];
    if (p.faces == 0) {
      p.patchMin = key;
      p.depth = s.sheets.depth[t];
      p.part = s.part[t];
      p.leastVert = PositionBits(s.in.vertPos_[s.in.halfedge_.Start(3 * t)]);
    }
    ++p.faces;
    for (int c = 0; c < 3; ++c)
      p.leastVert = std::min(
          p.leastVert,
          PositionBits(s.in.vertPos_[s.in.halfedge_.Start(3 * t + c)]));
  }
  return out;
}

// ---------------------------------------------------------------------------
// READOUT 2 - least same-facing in-plane construction endpoint per source
// patch, and the contacts those endpoints belong to
// ---------------------------------------------------------------------------

/// One SAME-FACING COPLANAR CONTACT between two flat patches of two different
/// source parts, keyed by the pair of `patchMin` values.
///
/// THE RULE, stated so it can be wrong. A directed halfedge `he` and a face
/// `f` contribute when: their two faces are in different parts, their raw
/// source normals have a STRICTLY POSITIVE dot (same-facing), the two faces
/// are exactly coplanar (`EdgeFaceInFacePlane`), and `InPlaneMeet(in, he, f)`
/// has POSITIVE LENGTH. Both ends of that clip are attributed to the patch of
/// `he`'s OWN face - the construction is an event ON THAT PATCH's boundary or
/// interior, whoever it was clipped against.
///
/// V2 3.2's probe is described as "both endpoints of every positive-length
/// cross-part same-facing `InPlaneSegment`", which does not say which patch an
/// endpoint is attributed to. This file states the rule; if the design meant
/// another one, the reproduced table is the place it shows.
struct Contact {
  int patchA = -1;  // the lower `patchMin`, always
  int patchB = -1;
  int segmentsA = 0;
  int segmentsB = 0;
  std::set<Bits> endsA;
  std::set<Bits> endsB;
};

std::map<std::pair<int, int>, Contact> Contacts(const Scene& s) {
  std::map<std::pair<int, int>, Contact> out;
  const int numTri = static_cast<int>(s.in.NumTri());
  for (int he = 0; he < 3 * numTri; ++he) {
    const int owner = he / 3;
    for (int f = 0; f < numTri; ++f) {
      if (s.part[owner] == s.part[f]) continue;
      if (la::dot(SourceNormal(s.in, owner), SourceNormal(s.in, f)) <= 0.0)
        continue;
      if (!EdgeFaceInFacePlane(s.in, he, f)) continue;
      const InPlaneSegment seg = manifold::InPlaneMeet(s.in, he, f);
      if (!seg.ok) continue;
      const int po = s.sheets.patchMin[owner];
      const int pf = s.sheets.patchMin[f];
      const std::pair<int, int> key{std::min(po, pf), std::max(po, pf)};
      Contact& c = out[key];
      c.patchA = key.first;
      c.patchB = key.second;
      const bool ownerIsA = po == key.first;
      (ownerIsA ? c.segmentsA : c.segmentsB) += 1;
      std::set<Bits>& ends = ownerIsA ? c.endsA : c.endsB;
      ends.insert(PositionBits(seg.pos[0]));
      ends.insert(PositionBits(seg.pos[1]));
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// READOUT 4 - does a normal versus reversed representative order actually
// change a representative?
// ---------------------------------------------------------------------------

/// The winner of one contact under the existing rank, and under its reversal.
///
/// `SheetSortKey` (`src/boolean_result.cpp`) orders
/// `{side, dir * depth, dir * patchMin, row}`, so at equal depth the winner is
/// the SMALLEST `patchMin` and the reversal is the largest. `changed` is the
/// nonzero claim - a rank that never separates the two patches cannot be
/// reversed, and an unmoved answer would then be no evidence at all
/// ([[both-witnesses-agreed-and-neither-could-disagree]]).
struct Winner {
  int normal = -1;
  int reversed = -1;
  bool changed = false;
  bool depthDecided = false;
};

Winner WinnerOf(const std::map<int, Patch>& patches, const Contact& c) {
  const Patch& a = patches.at(c.patchA);
  const Patch& b = patches.at(c.patchB);
  Winner w;
  if (a.depth != b.depth) {
    w.depthDecided = true;
    w.normal = a.depth < b.depth ? c.patchA : c.patchB;
    w.reversed = w.normal;
  } else {
    w.normal = c.patchA;  // the smaller `patchMin`, by construction of the key
    w.reversed = c.patchB;
  }
  w.changed = w.normal != w.reversed;
  return w;
}

// ---------------------------------------------------------------------------
// NAMING THE TWO SIDES. `A` is the pose's FIRST part, `B` its second - the
// same convention `COPLANAR-ADJUDICATION-DESIGN-V2.md` uses throughout, where
// A is the reflex notch / the first slab and B the cube / the second slab.
// ---------------------------------------------------------------------------

struct Reading {
  std::string pose;
  int contacts = 0;
  int patchOfA = -1;
  int patchOfB = -1;
  int depthA = 0;
  int depthB = 0;
  int facesA = 0;
  int facesB = 0;
  Bits leastVertA{};
  Bits leastVertB{};
  Bits leastEndA{};
  Bits leastEndB{};
  int endsA = 0;
  int endsB = 0;
  int segsA = 0;
  int segsB = 0;
  /// "A" or "B" - which part's patch the existing rank picks, and which the
  /// reversed rank picks.
  char rank = '?';
  char rankReversed = '?';
  bool changed = false;
  /// Did `depth` decide, so that `patchMin` was never consulted? Reversing the
  /// last-resort key cannot move a contact where this is true, which is what
  /// makes `changed` a measurement rather than a constant of this file.
  bool depthDecided = false;
  /// "A", "B" or "tie" - which part's patch has the smaller least in-plane
  /// construction endpoint (V2 3.2's "Bit-prefix result" column).
  std::string endResult;
  /// The same for the whole-patch source position (V2 3.3's control).
  std::string vertResult;
};

std::string Which(const Bits& a, const Bits& b) {
  if (a == b) return "tie";
  return a < b ? "A" : "B";
}

/// Read the ONE same-facing coplanar two-patch contact of `pose`. Fails the
/// caller's expectation rather than guessing if the pose has a different
/// number of them - `contacts` is reported so the caller can pin it.
Reading Read(const b3pose::Pose& pose, size_t contactIndex) {
  const Scene s = Look(pose);
  const std::map<int, Patch> patches = FlatPatches(s);
  const std::map<std::pair<int, int>, Contact> contacts = Contacts(s);
  Reading r;
  r.pose = pose.name;
  r.contacts = static_cast<int>(contacts.size());
  if (contactIndex >= contacts.size()) return r;
  auto it = contacts.begin();
  std::advance(it, contactIndex);
  const Contact& c = it->second;
  const Patch& p0 = patches.at(c.patchA);
  const Patch& p1 = patches.at(c.patchB);
  // A is the pose's FIRST part whichever way the `patchMin` key sorted them.
  const bool firstIsA = p0.part == 0;
  const Patch& pa = firstIsA ? p0 : p1;
  const Patch& pb = firstIsA ? p1 : p0;
  r.patchOfA = pa.patchMin;
  r.patchOfB = pb.patchMin;
  r.depthA = pa.depth;
  r.depthB = pb.depth;
  r.facesA = pa.faces;
  r.facesB = pb.faces;
  r.leastVertA = pa.leastVert;
  r.leastVertB = pb.leastVert;
  const std::set<Bits>& ea = firstIsA ? c.endsA : c.endsB;
  const std::set<Bits>& eb = firstIsA ? c.endsB : c.endsA;
  r.endsA = static_cast<int>(ea.size());
  r.endsB = static_cast<int>(eb.size());
  r.segsA = firstIsA ? c.segmentsA : c.segmentsB;
  r.segsB = firstIsA ? c.segmentsB : c.segmentsA;
  if (!ea.empty()) r.leastEndA = *ea.begin();
  if (!eb.empty()) r.leastEndB = *eb.begin();
  const Winner w = WinnerOf(patches, c);
  r.rank = w.normal == pa.patchMin ? 'A' : 'B';
  r.rankReversed = w.reversed == pa.patchMin ? 'A' : 'B';
  r.changed = w.changed;
  r.depthDecided = w.depthDecided;
  r.endResult =
      (ea.empty() || eb.empty()) ? "none" : Which(r.leastEndA, r.leastEndB);
  r.vertResult = Which(r.leastVertA, r.leastVertB);
  return r;
}

/// Every contact of one pose, read once. `Read` re-runs the whole label
/// pipeline per contact; this does it once, which is what a caller looking at
/// a six-contact pose wants.
std::vector<Reading> ReadAll(const b3pose::Pose& pose) {
  const Scene s = Look(pose);
  const size_t n = Contacts(s).size();
  std::vector<Reading> out;
  for (size_t i = 0; i < n; ++i) out.push_back(Read(pose, i));
  if (n == 0) out.push_back(Read(pose, 0));
  return out;
}

void Print(const Reading& r) {
  std::printf(
      "[FRAME] %-22s contacts=%d  A(min=%d depth=%d faces=%d) "
      "B(min=%d depth=%d faces=%d)  rank=%c rev=%c changed=%d "
      "depthDecided=%d\n",
      r.pose.c_str(), r.contacts, r.patchOfA, r.depthA, r.facesA, r.patchOfB,
      r.depthB, r.facesB, r.rank, r.rankReversed, r.changed ? 1 : 0,
      r.depthDecided ? 1 : 0);
  std::printf(
      "         leastEnd  A=%-12s B=%-12s -> %-4s   pop A=%d/%d B=%d/%d "
      "(ends/segs)\n",
      ShowBits(r.leastEndA).c_str(), ShowBits(r.leastEndB).c_str(),
      r.endResult.c_str(), r.endsA, r.segsA, r.endsB, r.segsB);
  std::printf("         leastVert A=%-12s B=%-12s -> %-4s   (CONTROL)\n",
              ShowBits(r.leastVertA).c_str(), ShowBits(r.leastVertB).c_str(),
              r.vertResult.c_str());
}

const b3pose::Pose& Find(const std::vector<b3pose::Pose>& poses,
                         const std::string& name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return p;
  ADD_FAILURE() << "no pose named " << name;
  return poses.front();
}

b3pose::Pose NotchPose(const std::string& name) {
  return Find(b3pose::ReflexPoses(), name);
}

b3pose::Pose SlabPose(const std::string& name) {
  return Find(b3pose::CoplanarAdversaryPoses(), name);
}

/// TWO IDENTICAL COINCIDENT SAME-FACING CUBES. This is V2's impossibility
/// proof made into an input: "An automorphism can swap two identical
/// coincident same-facing patches. A rank invariant under that automorphism
/// must tie them, while a total rank must separate them."
///
/// It is NOT a committed pose and it does not go in a family - it is a
/// two-line construction whose whole job is to be the firing witness for every
/// geometric key in this file. The ingest keeps the two cubes as two
/// components (measured: 24 triangles, 16 vertices, two parts), so the pose is
/// expressible.
b3pose::Pose IdenticalTwinPose() {
  return b3pose::Pose{"twin.identical.cubes",
                      {{manifold::Manifold::Cube(vec3(2.0)), false},
                       {manifold::Manifold::Cube(vec3(2.0)), false}}};
}

}  // namespace

// ===========================================================================
// THE GATE. `COPLANAR-ADJUDICATION-DESIGN-V2.md` Stage 1.
// ===========================================================================

// V2 1.1's exact two-point witness, and it needs no mesh at all. Bit-lexical
// order over coordinates is NOT invariant under the axis cycle
// `C(x,y,z) = (z,x,y)`; both points are exactly representable binary64 and no
// rounding argument is involved.
TEST(FrameFalsifier, TheExactTwoPointWitnessReversesLexicalOrder) {
  const auto C = [](const vec3& v) { return vec3(v.z, v.x, v.y); };
  const vec3 p(0.0, 0.0, 1.0);
  const vec3 q(1.0, 0.0, 0.0);
  EXPECT_LT(PositionBits(p), PositionBits(q));
  EXPECT_EQ(C(p), vec3(1.0, 0.0, 0.0));
  EXPECT_EQ(C(q), vec3(0.0, 1.0, 0.0));
  EXPECT_LT(PositionBits(C(q)), PositionBits(C(p)));

  // THE FIRING WITNESS. A pair that does NOT reverse, so the assertion above
  // is a measurement rather than a property of the comparator.
  const vec3 a(0.0, 0.0, 0.0);
  const vec3 b(1.0, 1.0, 1.0);
  EXPECT_LT(PositionBits(a), PositionBits(b));
  EXPECT_LT(PositionBits(C(a)), PositionBits(C(b)));
}

// V2 1.1's second correction to the premise, and it is the reason a raw bit
// prefix cannot be promoted to a geometric authority even with the index tails
// removed: raw `uint64_t` order is not numeric order once a coordinate goes
// negative, so an exact TRANSLATION across zero can change a winner with no
// axis cycle in sight.
TEST(FrameFalsifier, TheRawBitOrderIsNotNumericOrderBelowZero) {
  const vec3 lo(-1.0, 0.0, 0.0);
  const vec3 hi(1.0, 0.0, 0.0);
  EXPECT_LT(lo.x, hi.x);
  EXPECT_GT(PositionBits(lo), PositionBits(hi));
  // And it is the SIGN and not the magnitude: two negatives compare backwards
  // against each other too.
  EXPECT_LT(vec3(-2.0, 0, 0).x, vec3(-1.0, 0, 0).x);
  EXPECT_GT(PositionBits(vec3(-2.0, 0, 0)), PositionBits(vec3(-1.0, 0, 0)));
  // FIRING WITNESS: above zero the two orders agree, which is why every
  // reading on the two committed orbits is unaffected by this.
  EXPECT_LT(PositionBits(vec3(1.0, 0, 0)), PositionBits(vec3(2.0, 0, 0)));
}

// THE MIRROR STILL READS WHAT A DELETED PROBE READ. `cru-rank-reversal`
// printed these four numbers from the REAL `CoincidentSheetOrder`, on
// `reflex.notch.112`:
//
//     [PATCH] min=10 depth=0 faces=2 n=(4,0,0) off=16   <- B, the 2x2 square
//     [PATCH] min=15 depth=0 faces=4 n=(8,0,0) off=32   <- A, the L
//
// AND IT HAD TO BYPASS THE OPERATOR'S OWN GATE TO PRINT THEM. That probe built
// `CoincidentSheetOrder` UNCONDITIONALLY behind an env gate inside
// `boolean_result.cpp`; the shipped call is
// `anyCoincidentClass ? CoincidentSheetOrder(in, sides) : SheetOrder{}` and
// `anyCoincidentClass` is FALSE on this pose
// (`TheOperatorNeverBuildsThisRankOnAnyGatePose`). The same lane's notebook
// says so in as many words. So there was never a version of `src/` that
// produced these numbers on this pose in an ordinary run.
//
// THIS TEST WAS NAMED `TheMirrorReproducesWhatTheOperatorMeasured` AND THE
// HEADER CALLED IT LIMIT (1)'s NARROWING EVIDENCE. It is neither. The probe is
// deleted, so the constants below are a TRANSCRIPTION, and the value they are
// compared against is computed by the MIRROR - both sides move together when
// the mirror is edited, and neither moves when `src/` is. Renamed and demoted
// by `cru-falsifier-wire` (`cru-codex-gate3` verdict 7). What it still does:
// it pins the mirror against its own history, so a mirror edit that changes
// these four values is visible. That is worth keeping and it is not agreement
// with `src/`.
//
// WHAT IT WOULD READ IF THE MIRROR WERE EDITED: any other pair of `patchMin`
// values, any nonzero depth, or a different face count. WHAT IT WOULD READ IF
// `src/`'s `CoincidentSheetOrder` WERE REVERSED, DISABLED OR DELETED:
// unchanged - measured, header limit (1), breaks 2 and 4.
TEST(FrameFalsifier, TheMirrorStillReadsTheDeletedProbesFourValues) {
  const Reading r = Read(NotchPose("reflex.notch.112"), 0);
  Print(r);
  EXPECT_EQ(r.contacts, 1);
  EXPECT_EQ(r.patchOfA, 15);
  EXPECT_EQ(r.facesA, 4);
  EXPECT_EQ(r.depthA, 0);
  EXPECT_EQ(r.patchOfB, 10);
  EXPECT_EQ(r.facesB, 2);
  EXPECT_EQ(r.depthB, 0);
}

// THE FRAME FALSIFIER ITSELF. One solid, three exact integer frames related by
// `C(x,y,z) = (z,x,y)`:
//
//     reflex.notch.112 --C--> reflex.notch.72 --C--> reflex.notch.64
//
// (`at = 25i + 5j + k`, `d = 0.5(i,j,k)`, so `d` runs (2,1,1) -> (1,2,1) ->
// (1,1,2), and the notch part itself is invariant under `C` as a point set.)
//
// V2 3.1's table says the existing rank reads B, A, B and its reversal A, B,
// A. THIS TEST IS THE INSTRUMENT THAT KILLED V1, and its whole value is that
// it CAN read three equal letters: the slab test below does exactly that on
// the same code path.
TEST(FrameFalsifier, TheNotchOrbitRankFlipsAcrossThreeExactFrames) {
  const char* kFrames[3] = {"reflex.notch.112", "reflex.notch.72",
                            "reflex.notch.64"};
  const char kRank[3] = {'B', 'A', 'B'};
  const char kReversed[3] = {'A', 'B', 'A'};
  for (int f = 0; f < 3; ++f) {
    const Reading r = Read(NotchPose(kFrames[f]), 0);
    Print(r);
    EXPECT_EQ(r.contacts, 1) << kFrames[f];
    EXPECT_EQ(r.depthA, 0) << kFrames[f];
    EXPECT_EQ(r.depthB, 0) << kFrames[f];
    EXPECT_EQ(r.rank, kRank[f]) << kFrames[f];
    EXPECT_EQ(r.rankReversed, kReversed[f]) << kFrames[f];
    // NEITHER DIRECTION IS A CONVENTION TO CHOOSE: the two rows above are each
    // other's complement, so `changed` is true in every frame and the reversal
    // is exactly as frame-dependent as the rank.
    EXPECT_TRUE(r.changed) << kFrames[f];
  }
}

// THE CONTROL, and it is what makes the row above evidence rather than a
// property of the instrument. `cop.slab.cross.{z,x,y}` is the other committed
// exact three-frame orbit in V2's equal-depth class - two 4x4x2 slabs with
// equal z ranges, so BOTH the top and the bottom faces are coincident and
// same-facing. V2 3.1 says the rank reads A, A, A there, on both contact
// planes.
//
// Two orbits examined, one flips. That is the sample size and it is stated
// rather than generalized ([[one-instance-is-not-a-law]]).
TEST(FrameFalsifier, TheSlabOrbitRankIsStableOnBothContactPlanes) {
  for (const char* name :
       {"cop.slab.cross.z", "cop.slab.cross.x", "cop.slab.cross.y"}) {
    const std::vector<Reading> all = ReadAll(SlabPose(name));
    ASSERT_EQ(all.size(), 2u) << name << " (two contact planes)";
    for (size_t i = 0; i < all.size(); ++i) {
      const Reading& r = all[i];
      Print(r);
      EXPECT_EQ(r.depthA, 0) << name << " contact " << i;
      EXPECT_EQ(r.depthB, 0) << name << " contact " << i;
      EXPECT_EQ(r.rank, 'A') << name << " contact " << i;
      EXPECT_EQ(r.rankReversed, 'B') << name << " contact " << i;
      EXPECT_TRUE(r.changed) << name << " contact " << i;
      EXPECT_FALSE(r.depthDecided) << name << " contact " << i;
    }
  }
}

// V2 3.2 BY VALUE. The strongest charitable reading of the quoted construction
// keys: every positive-length cross-part same-facing in-plane clip, which is a
// generous SUPERSET of what `CutKey` (since deleted) and `PosKey` can ever see
// (limit 5). If a
// frame-stable patch order existed anywhere in the existing construction
// positions, it would be in here.
TEST(FrameFalsifier, TheEndpointBitTableReproducesByValue) {
  struct Row {
    const char* pose;
    bool notch;
    size_t contact;
    double a[3];
    double b[3];
    const char* result;
  };
  // V2 SECTION 3.2, TRANSCRIBED, AND ALL SIX QUOTED ROWS REPRODUCE EXACTLY.
  //
  // `cop.slab.cross` has TWO contact planes and the design quotes ONE row per
  // frame. Contact index 0 - the map is keyed by the `patchMin` pair - is the
  // one it quotes, and index 0 is the SAME orbit member in all three frames:
  // the whole-patch controls map under `C` as
  // `(0,0,0),(2,2,0)` -> `(0,0,0),(0,2,2)` -> `(0,0,0),(2,0,2)`, so the
  // instrument is comparing the image of one plane and not two unrelated ones.
  const Row kTable[] = {
      {"reflex.notch.112", true, 0, {4, 1, 1}, {4, 1, 1}, "tie"},
      {"reflex.notch.72", true, 0, {1, 4, 1}, {1, 4, 1}, "tie"},
      {"reflex.notch.64", true, 0, {1, 1, 4}, {1, 1, 4}, "tie"},
      {"cop.slab.cross.z", false, 0, {2, 4, 0}, {2, 2, 0}, "B"},
      {"cop.slab.cross.x", false, 0, {0, 2, 2}, {0, 2, 2}, "tie"},
      {"cop.slab.cross.y", false, 0, {2, 0, 4}, {2, 0, 2}, "B"},
  };
  for (const Row& row : kTable) {
    const b3pose::Pose pose =
        row.notch ? NotchPose(row.pose) : SlabPose(row.pose);
    const Reading r = Read(pose, row.contact);
    Print(r);
    EXPECT_EQ(r.leastEndA, PositionBits(vec3(row.a[0], row.a[1], row.a[2])))
        << row.pose << " A";
    EXPECT_EQ(r.leastEndB, PositionBits(vec3(row.b[0], row.b[1], row.b[2])))
        << row.pose << " B";
    EXPECT_EQ(r.endResult, row.result) << row.pose;
  }
}

// THE SECOND CONTACT PLANE IS FRAME-DEPENDENT TOO, AND V2 DOES NOT REPORT IT.
// `cru-v2-stage1`, 2026-08-14. Section 3.2 grades ONE of `cop.slab.cross`'s
// two contact planes per frame and reads `B, tie, B` on it. The OTHER plane -
// the image of the same plane under the same cycle - reads `B, B, tie`. Same
// defect, second instance, unreported.
//
// This STRENGTHENS the design's conclusion rather than refuting it: the
// endpoint bit prefix is frame-dependent on both planes of the control orbit,
// not only on the one that was quoted. It is recorded because an unreported
// instance is how a class gets fixed one at a time
// ([[grep-the-shape-before-fixing-the-instance]]).
TEST(FrameFalsifier, TheUnquotedSlabContactPlaneIsAlsoFrameDependent) {
  struct Row {
    const char* pose;
    double a[3];
    double b[3];
    const char* result;
  };
  const Row kTable[] = {
      {"cop.slab.cross.z", {2, 4, 2}, {2, 2, 2}, "B"},
      {"cop.slab.cross.x", {2, 2, 4}, {2, 2, 2}, "B"},
      {"cop.slab.cross.y", {2, 2, 2}, {2, 2, 2}, "tie"},
  };
  for (const Row& row : kTable) {
    const Reading r = Read(SlabPose(row.pose), 1);
    Print(r);
    EXPECT_EQ(r.leastEndA, PositionBits(vec3(row.a[0], row.a[1], row.a[2])))
        << row.pose << " A";
    EXPECT_EQ(r.leastEndB, PositionBits(vec3(row.b[0], row.b[1], row.b[2])))
        << row.pose << " B";
    EXPECT_EQ(r.endResult, row.result) << row.pose;
  }
}

// THE POPULATIONS BEHIND SECTION 3.2 DO NOT REPRODUCE, AND THIS TEST SAYS SO
// BY VALUE INSTEAD OF ADJUSTING TO MATCH. `cru-v2-stage1`, 2026-08-14.
//
// V2 3.2: "The row populations were `7/8, 6/6, 7/8` for A and B on the notch
// orbit and `4/4, 6/6, 6/6` on the slab orbit. The probe therefore saw both
// directions in every frame."
//
// FOUR ATTRIBUTIONS OF "ROW" WERE MEASURED against the design's rule as
// written (`both endpoints of every positive-length cross-part same-facing
// InPlaneSegment`), on the notch orbit, A/B in the design's own sense:
//
//   directed (halfedge, face) clips  12/12, 10/8, 12/12
//   undirected edge clips             7/7,   6/4,  7/6
//   raw endpoints (2 per clip)       24/24, 20/16, 24/24
//   DISTINCT endpoint positions       6/6,   6/6,  6/6
//   structural (`vert` to the edge's patch, `crossed` to the face's)
//                                     3/5,   3/5,  3/5
//
// NONE of them is `7/8, 6/6, 7/8`. The A column of the undirected count is
// `7, 6, 7` and matches; no reading reproduces the B column. On the slab the
// spread is worse - the design's `4/4, 6/6, 6/6` matches no column of any
// attribution across the three frames.
//
// WHAT SURVIVES, AND IT IS THE LOAD-BEARING HALF: the sentence the populations
// exist to support. Both sides are NON-EMPTY in every frame and on every
// contact under every attribution, so the probe genuinely saw both directions
// and the `tie`/`B` readings above are not an artifact of an empty side. The
// least-endpoint table itself - the part the conclusion rests on - reproduces
// exactly, all six rows.
//
// This test pins THIS file's numbers, which are reproducible by construction
// because the rule is written down at `Contact`. It is not a claim that the
// design's are wrong about the geometry; it is a claim that they cannot be
// recovered from what the design says its probe did.
TEST(FrameFalsifier, TheSectionThreeTwoPopulationsDoNotReproduce) {
  struct Row {
    const char* pose;
    bool notch;
    size_t contact;
    int endsA, endsB, segsA, segsB;
  };
  const Row kTable[] = {
      {"reflex.notch.112", true, 0, 6, 6, 12, 12},
      {"reflex.notch.72", true, 0, 6, 6, 10, 8},
      {"reflex.notch.64", true, 0, 6, 6, 12, 12},
      {"cop.slab.cross.z", false, 0, 3, 3, 2, 2},
      {"cop.slab.cross.x", false, 0, 4, 4, 6, 6},
      {"cop.slab.cross.y", false, 0, 3, 3, 2, 2},
  };
  for (const Row& row : kTable) {
    const b3pose::Pose pose =
        row.notch ? NotchPose(row.pose) : SlabPose(row.pose);
    const Reading r = Read(pose, row.contact);
    EXPECT_EQ(r.endsA, row.endsA) << row.pose;
    EXPECT_EQ(r.endsB, row.endsB) << row.pose;
    EXPECT_EQ(r.segsA, row.segsA) << row.pose;
    EXPECT_EQ(r.segsB, row.segsB) << row.pose;
    // THE ANTI-VACUITY THE POPULATIONS WERE THERE FOR, asserted directly so it
    // does not depend on any of the counts above being the design's.
    EXPECT_GT(r.endsA, 0) << row.pose;
    EXPECT_GT(r.endsB, 0) << row.pose;
    EXPECT_NE(r.endResult, "none") << row.pose;
  }
}

// V2 3.3's CONTROL, and the design's own reason for not proposing it: the
// least whole-patch source position picks A in all three frames of both
// orbits, which is a two-orbit success and not an invariant. The exact `p,q`
// witness above reverses under the same cycle, and two identical patches tie.
TEST(FrameFalsifier, TheWholePatchSourcePositionIsAControlNotACandidate) {
  const char* kFrames[3] = {"reflex.notch.112", "reflex.notch.72",
                            "reflex.notch.64"};
  const double kA[3][3] = {{4, 0, 0}, {0, 4, 0}, {0, 0, 4}};
  const double kB[3][3] = {{4, 1, 1}, {1, 4, 1}, {1, 1, 4}};
  for (int f = 0; f < 3; ++f) {
    const Reading r = Read(NotchPose(kFrames[f]), 0);
    EXPECT_EQ(r.leastVertA, PositionBits(vec3(kA[f][0], kA[f][1], kA[f][2])))
        << kFrames[f];
    EXPECT_EQ(r.leastVertB, PositionBits(vec3(kB[f][0], kB[f][1], kB[f][2])))
        << kFrames[f];
    EXPECT_EQ(r.vertResult, "A") << kFrames[f];
  }
}

// ===========================================================================
// THE FIRING WITNESSES. "The instrument has a deliberate firing witness for
// every nonzero claim" is a Stage 1 gate line, and it is here rather than
// scattered because a reader checking it should be able to check it in one
// place. Every claim above reads one of a small set of values; each test below
// makes the instrument read a DIFFERENT one on the same code path.
// ===========================================================================

// V2'S IMPOSSIBILITY PROOF, AS AN INPUT. "No frame-invariant total patch rank
// exists for the general class, because an automorphism can swap two identical
// coincident same-facing patches - a rank invariant under it must TIE them, a
// total rank must SEPARATE them."
//
// Two identical `Cube(2)` parts at the same place. Every one of the six
// contacts is two identical two-triangle patches, and the readouts split
// exactly as the theorem says they must:
//
//   * BOTH GEOMETRIC KEYS TIE. `leastVert` (V2 3.3's control) and `leastEnd`
//     (V2 3.2's candidate) are equal on all six. So neither can be a total
//     order, and 3.3's "A in all three frames of both orbits" is a two-orbit
//     success and not a law - which is the design's own reading of it.
//   * THE INDEX SEPARATES THEM ANYWAY. `patchMin` differs on all six, so the
//     existing rank is total here and its answer is pure relabeling.
//
// THIS IS ALSO THE FIRING WITNESS FOR `vertResult` AND `endResult`: everywhere
// else in this file `vertResult` reads "A", and here it reads "tie", so it is
// a measurement.
//
// WHAT IT WOULD HAVE READ IF THE THEOREM WERE FALSE: some geometric key
// separating two point-set-identical patches, which no function of their
// positions can do.
//
// *** RE-PINNED BY `cru-claude-landmove` (2026-10-24): THE GEOMETRIC KEYS
// STILL TIE, AND DEPTH NOW DECIDES. *** `depth` is read from the LABEL
// (`min wMinus - 1` over the patch), not from positions. Each shell's label is
// its seed's MOVED count, and the per-part move puts the rank-1 shell outside
// the rank-0 one, so the two depths differ, depth decides, and reversing the
// last-resort key moves nothing (`changed == false`). Which shell is rank 1
// comes from `SelfMoveParts`' vertex-index tie-break (both parts share their
// smallest vertex position), queued for a numbering-free fix.
TEST(FrameFalsifier, TwoIdenticalPatchesTieEveryGeometricKey) {
  const b3pose::Pose twin = IdenticalTwinPose();
  const Scene s = Look(twin);
  ASSERT_EQ(s.numPart, 2) << "the ingest merged the twins - pose unusable";
  ASSERT_EQ(s.in.NumTri(), 24u);
  ASSERT_EQ(s.in.NumVert(), 16u);
  const std::vector<Reading> all = ReadAll(twin);
  ASSERT_EQ(all.size(), 6u) << "one contact per cube face";
  for (const Reading& r : all) {
    Print(r);
    EXPECT_EQ(r.leastVertA, r.leastVertB) << "geometric key must tie";
    EXPECT_EQ(r.vertResult, "tie");
    EXPECT_EQ(r.leastEndA, r.leastEndB) << "geometric key must tie";
    EXPECT_EQ(r.endResult, "tie");
    EXPECT_NE(r.patchOfA, r.patchOfB) << "the index separates them";
    EXPECT_EQ(r.facesA, 2);
    EXPECT_EQ(r.facesB, 2);
    EXPECT_NE(r.depthA, r.depthB) << "the moved label separates the shells";
    EXPECT_TRUE(r.depthDecided);
    EXPECT_FALSE(r.changed) << "depth decides, so the last key is not read";
  }
}

// THE FIRING WITNESS FOR THE CONTACT COUNTER, in both directions. The gate
// pins `contacts == 1` on the notch and `== 2` on the slab; a detector that
// answered a constant would pass one of those and this pins that it does not.
//
//   * `cop.flip.same.z` - two boxes below one plane, back to back - has
//     exactly ONE same-facing coplanar contact.
//   * `cop.hole.z` has NONE. Its coincidences are all ANTI-facing: the plate's
//     underside meets the block's top face to face, and the boss's four walls
//     meet the pocket's four walls the same way. A zero here is the detector
//     correctly declining a pose full of coincident geometry, which is the
//     reading that would expose a same-facing test stuck at true.
//   * The twin above reads 6.
TEST(FrameFalsifier, TheContactCounterReadsZeroOneAndSix) {
  const Scene one = Look(SlabPose("cop.flip.same.z"));
  EXPECT_EQ(Contacts(one).size(), 1u) << "cop.flip.same.z";
  const Scene none = Look(SlabPose("cop.hole.z"));
  EXPECT_EQ(Contacts(none).size(), 0u) << "cop.hole.z is all anti-facing";
  const Scene six = Look(IdenticalTwinPose());
  EXPECT_EQ(Contacts(six).size(), 6u) << "twin";
}

// THE MIRROR'S TWO HALVES, GRADED SEPARATELY. Limit (8) says why this pose is
// here: on the six gate poses every crease is at 90 or 270 degrees, so an
// adjacent non-coplanar pair has a source-normal dot of EXACTLY ZERO and
// either half of `HalfedgeIsFlat` rejects it alone. Deleting `EdgeFaceIn
// FacePlane` from it therefore leaves the whole gate green.
//
// A SQUAT SQUARE PYRAMID SEPARATES THEM. Base `[0,4]^2` at `z = 0`, apex at
// `(2,2,1)`, all dyadic. Its four side faces meet each other at creases whose
// source normals have a dot of `+64` and which are NOT coplanar, so the plane
// half decides alone; its base is two coplanar same-facing triangles at `+256`
// and is the positive control; and a side against the base reads `-128`, where
// the sign half decides alone.
//
// WHAT IT WOULD HAVE READ IF THE PLANE HALF WERE MISSING: `flat` true on the
// `+64` creases, and 2 patches instead of 5.
TEST(FrameFalsifier, TheMirrorsTwoHalvesAreBothLoadBearing) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const double v[5][3] = {
      {0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {0, 4, 0}, {2, 2, 1}};
  for (const auto& p : v)
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  const uint64_t t[6][3] = {{0, 2, 1}, {0, 3, 2}, {0, 1, 4},
                            {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
  for (const auto& tri : t)
    for (const int k : {0, 1, 2}) m.triVerts.push_back(tri[k]);
  const Impl in(m);
  ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
  ASSERT_EQ(in.NumTri(), 6u);

  int sameFacingNotCoplanar = 0;  // the plane half decides alone
  int antiFacing = 0;             // the sign half decides alone
  int genuinelyFlat = 0;          // the positive control
  for (int he = 0; he < 3 * static_cast<int>(in.NumTri()); ++he) {
    const int pair = in.halfedge_.Pair(he);
    if (pair <= he) continue;
    const double dot =
        la::dot(SourceNormal(in, he / 3), SourceNormal(in, pair / 3));
    const bool coplanar = EdgeFaceInFacePlane(in, pair, he / 3);
    const bool flat = HalfedgeIsFlat(in, he);
    EXPECT_NE(dot, 0.0) << "no 90-degree crease in this pose, he=" << he;
    if (dot > 0.0 && !coplanar) {
      ++sameFacingNotCoplanar;
      EXPECT_FALSE(flat) << "he=" << he << " dot=" << dot;
    } else if (dot < 0.0) {
      ++antiFacing;
      EXPECT_FALSE(flat) << "he=" << he << " dot=" << dot;
    } else {
      ++genuinelyFlat;
      EXPECT_TRUE(flat) << "he=" << he;
    }
  }
  EXPECT_EQ(sameFacingNotCoplanar, 4) << "the four side-to-side creases";
  EXPECT_EQ(antiFacing, 4) << "each side against the base";
  EXPECT_EQ(genuinelyFlat, 1) << "the base's own diagonal";

  // AND THE PATCH DECOMPOSITION AGREES: five flat patches, one of two faces.
  // A missing plane half fuses the four sides into one and reads 2.
  const manifold::Intersections selfX = manifold::OnePointPerEdgeAndPlane(
      in, manifold::SelfIntersect12(in), nullptr);
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  const SheetOrder sheets =
      CoincidentSheetOrder(in, manifold::LabelSides(in, selfX, steps.net));
  std::set<int> roots;
  std::map<int, int> size;
  for (int f = 0; f < static_cast<int>(in.NumTri()); ++f) {
    roots.insert(sheets.patchMin[f]);
    ++size[sheets.patchMin[f]];
  }
  EXPECT_EQ(roots.size(), 5u);
  int twoFacePatches = 0;
  for (const auto& kv : size)
    if (kv.second == 2) ++twoFacePatches;
  EXPECT_EQ(twoFacePatches, 1) << "only the base is two triangles";
}

// THE HEADER BANNER, AS A MEASUREMENT INSTEAD OF A SENTENCE.
//
// `src/` builds the rank only under `anyCoincidentClass`. This reads that
// value from the operator's OWN exported producer for every pose this binary
// looks at, and it is ZERO on all of them - so `CoincidentSheetOrder` is never
// called there, `SheetSortKey` is never called there, and the B/A/B winner the
// tests above report is a reading of a computation `src/` skips.
//
// `cru-rank-reversal` MEASURED THIS FIRST and wrote it in its own notebook -
// "THE BREADTH FALSIFIER AS WRITTEN CANNOT FIRE ... reversing the rank there
// is a no-op by construction, not by measurement". It then survived into this
// file as one parenthesis inside a mirror's doc comment, where nothing could
// act on it, until `cru-codex-gate3` verdict 7 found it again. This test is
// that fact wired to something that can fail (preamble 8.83).
//
// THE FIRING WITNESS IS `cop.four.stack.z`, and it is what makes the six zeros
// a measurement rather than a property of the reader: four stacked coincident
// slabs put 32 of 100 records into classes, so the same expression reads TRUE
// on an input that has a coincident stack. WHAT THIS WOULD READ IF THE CLAIM
// WERE FALSE: a nonzero member count on a gate pose, which is exactly the
// state in which the rest of this binary WOULD be gating source behaviour.
TEST(FrameFalsifier, TheOperatorNeverBuildsThisRankOnAnyGatePose) {
  const auto check = [](const b3pose::Pose& pose) {
    const Scene s = Look(pose);
    std::printf("[GATE ] %-22s rows=%zu classMembers=%d any=%d\n",
                pose.name.c_str(), s.planeClass.size(),
                CoincidentClassMembers(s), AnyCoincidentClass(s) ? 1 : 0);
    EXPECT_EQ(CoincidentClassMembers(s), 0) << pose.name;
    EXPECT_FALSE(AnyCoincidentClass(s)) << pose.name;
  };
  for (const char* n :
       {"reflex.notch.112", "reflex.notch.72", "reflex.notch.64"})
    check(NotchPose(n));
  for (const char* n :
       {"cop.slab.cross.z", "cop.slab.cross.x", "cop.slab.cross.y"})
    check(SlabPose(n));
  check(IdenticalTwinPose());
  // AND THE TWIN CARRIES NOTHING AT ALL. Two exactly coincident cubes produce
  // an EMPTY crossing list, so its `depth` is `LabelSides` on no crossings.
  // The impossibility fixture is a statement about keys, not about a pipeline.
  EXPECT_EQ(Look(IdenticalTwinPose()).selfX.p1q2.size(), 0u);

  const Scene live = Look(SlabPose("cop.four.stack.z"));
  std::printf("[GATE ] %-22s rows=%zu classMembers=%d any=%d\n",
              "cop.four.stack.z", live.planeClass.size(),
              CoincidentClassMembers(live), AnyCoincidentClass(live) ? 1 : 0);
  EXPECT_EQ(live.planeClass.size(), 100u);
  EXPECT_EQ(CoincidentClassMembers(live), 32);
  EXPECT_TRUE(AnyCoincidentClass(live));
}
