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

// THE DYADIC SCREEN, THE COLLINEAR-DIAGONAL CAUSE, AND ITS REPAIR
// (`cru-dyadic-first` screened and dissected it 2026-08-13; `cru-dyadic-chord`
// re-verified it, corrected it and landed the fix the same day). The dyadic
// family is the owner's PRIMARY gate - exact coordinates are CAD - and it had
// had almost no attention.
//
// *** THE CONFIGURATION - TWO COINCIDENT SAME-FACING FACES WHOSE TRIANGULATION
// DIAGONALS ARE EXACTLY COLLINEAR. *** Dissected on `dyadic.91` (resolves,
// volume exactly the truth 10.75) against `dyadic.92` (used to fail), one 0.25
// step apart in `z`. Both are `Cube(2)` at the origin plus `Cube(2)` translated
// by `d` with `d.y == 0`, so BOTH carry the same two coincident SAME-FACING
// sheets at `y = 0` and `y = 2`. What the step changes is one line in that
// sheet: each cube's `y = 2` square is triangulated across the diagonal
// `z = x + (d.z - d.x)` in the `(x,z)` plane, so at `d.x == d.z` - and only
// there - THE TWO DIAGONALS ARE THE SAME LINE.
//
// *** THE CAUSE - THE OPERATOR RECORDED BOTH OF TWO VALID ANSWERS. *** Write
// `A = (0.5,2,0.5)`, `B = (0.5,2,2)`, `C = (2,2,2)` for `dyadic.92`. Four
// coplanar faces meet along the shared line: 10 and 11 above it, 18 and 19
// below. The overlap of faces 10 and 11 is the triangle `A-B-C`, whose sides
// are one rim of face 11 (`A-B`), one rim of face 10 (`B-C`) and the two
// collinear diagonals (`C-A`) - so EITHER sheet may be the truncated one:
//
//   convention 1 - truncate part 1: `(10,11)` chord `A-B`, `(18,19)` chord
//                  `A-(2,2,0.5)`, four tiles meet at `A`;
//   convention 2 - truncate part 2: `(10,11)` chord `B-C`, `(18,19)` chord
//                  `(2,2,0.5)-C`, four tiles meet at `C`.
//
// `B` and `(2,2,0.5)` are needed under BOTH and were always delivered. The two
// collinear diagonals each filed a record for the SAME stretch and the
// two-coplanar-faces fallback in `AppendRowDelivery` delivered `A` from one and
// `C` from the other - one point from each convention. `(10,11)` therefore read
// THREE points against `kFacePairSegmentParity`, and three OTHER pairs were
// wrong at the same time: `(10,19)` and `(11,18)`, whose overlap is the line
// itself and which owe NO point, each got one, and `(18,19)` was left one
// SHORT.
//
// *** THE FIX, in `AppendRowDelivery`'s `coplanarCount != 1` fallback, scoped
// to `coplanarCount == 2 && seg.AlongRim()`. *** Three parts, each measured to
// move ZERO poses on its own: (1) each of the source edge's two faces takes the
// pierced-SHEET face on ITS OWN SIDE of the line rather than both taking the
// pierced face; (2) only the lower-indexed of the two collinear halfedges
// delivers - a CANONICALISATION, and the two directions are byte-identical over
// all 1,657 committed poses, which is what a real tie looks like; (3) the
// delivering row splits the PARTNER source edge at the same point and the
// silenced row stops cutting its own, which needs the split-drop guard to spare
// a split at a source vertex whose `i03` is 0.
//
// MEASURED, whole ledger: **1,280 -> 1,284 of 1,657 with nothing lost** -
// `dyadic.46`, `dyadic.92`, `dyadic.184` and `cop.slab.cross.y`, the last in
// the coplanar ADVERSARY family, so the class is not family-local. All four
// publish their pose's exact analytic truth (`sym=0` in `b3_pose_ledger.txt`).
//
// ONCE FAILING AND NOT THIS CLASS - ALL THREE RESOLVE NOW, and the paragraph
// that said otherwise was a dated measurement written as current state
// (corrected 2026-08-20 by `cru-claude-rimscope`; `cru-claude-cubepair` found
// it stale on 2026-08-19 and owned no `test/` change). `dyadic.55` and `.7`
// used to raise `kFacePairSegmentParity` with the pair reading ONE point,
// where the missing end was an in-plane row's FAR end that
// `ClipEndLeavesTheSheet` drops because the edge runs on into the next
// triangle of the same sheet. That is closed: `cru-chord-sense` (2026-08-14)
// took `.7` and `cru-bothends-land` (2026-08-15) took `.55`, and the two
// `Want` rows below already pin both as resolving at their exact truth 10.75 -
// so this header contradicted the fixture directly beneath it. `dyadic.47` was
// in the same list and closed earlier still: a THIRD producer gap on the same
// assertion - the same-facing coincidence's chord, lost because the walk's
// decision was written as `-x12` - which `cru-step-authority` closed on
// 2026-08-14.
//
// IT MATTERS THAT THIS ONE WAS WRONG rather than merely dated, because it
// names `ClipEndLeavesTheSheet` - a live symbol under active repair, whose own
// first-line contract is the subject of preamble 8.8577 - so a reader arrives
// at the false claim exactly where it misleads most.
//
// The screening record, the traces, the arm table and the whole-ledger numbers
// are in `.claude/lane-reports/cru-dyadic-first-notebook.md` and
// `.claude/lane-reports/cru-dyadic-chord-notebook.md`.

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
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
#include "gtest/gtest.h"

namespace {
namespace la = linalg;
using Impl = manifold::Manifold::Impl;
using manifold::vec3;

/// EVERY POSE THE LEDGER GRADES, IN LEDGER ORDER. ONE LIST, THREE CONSUMERS.
///
/// THIS FILE CARRIED THREE HAND-MAINTAINED COPIES OF ONE LIST and each fell
/// behind separately. `OddSets`' own comment records two of them - *"it was
/// blind to a whole family until 2026-08-15, exactly as the sweep above was"* -
/// and ends with **"THE LIST HERE AND THE LIST IN THE SWEEP MUST STAY THE SAME
/// LIST"**. `Find` was the third copy and nobody had checked it against the
/// other two: it held ELEVEN families where the sweep grades TWELVE plus the
/// ladder, so `SamplePoses()` and every `ulpladder.*` pose were GRADED BY THE
/// LEDGER AND UNREACHABLE BY NAME.
///
/// A LIST THAT MUST BE KEPT IN STEP BY HAND IS THE DEFECT, and this is the
/// second time it was repaired by copying rather than by joining. Adding a
/// family to `GradedFamilies` now reaches all three consumers at once.
const std::vector<std::pair<const char*, std::vector<b3pose::Pose>>>&
GradedFamilies() {
  static const std::vector<std::pair<const char*, std::vector<b3pose::Pose>>>
      fams = {
          {"random", b3pose::RandomPoses()},
          {"dyadic", b3pose::DyadicPoses()},
          {"antidiag", b3pose::AntiDiagonalPoses()},
          {"negz", b3pose::NegatedZPoses()},
          {"cavity", b3pose::CavityPoses()},
          {"reflex", b3pose::ReflexPoses()},
          {"contact", b3pose::CoplanarContactPoses()},
          {"adversary", b3pose::CoplanarAdversaryPoses()},
          {"sample", b3pose::SamplePoses()},
          {"retess", b3pose::RetessellatedPoses()},
          {"creaseend", b3pose::EndpointCreaseWitnessPoses()},
          {"widemantissa", b3pose::WideMantissaPoses()},
      };
  return fams;
}

/// The graded poses flattened, families in order and then the ladder - exactly
/// the order the sweep prints and `OddSets` walks. Pointers, so the poses are
/// stored once rather than once per consumer.
const std::vector<const b3pose::Pose*>& GradedPoses() {
  static const std::vector<const b3pose::Pose*> all = [] {
    std::vector<const b3pose::Pose*> out;
    for (const auto& fam : GradedFamilies())
      for (const b3pose::Pose& p : fam.second) out.push_back(&p);
    static const std::vector<b3pose::Pose> ladder = [] {
      std::vector<b3pose::Pose> l;
      for (const b3pose::UlpLadderCase& c : b3pose::UlpLadderCases())
        l.push_back(b3pose::UlpLadderPose(c));
      return l;
    }();
    for (const b3pose::Pose& p : ladder) out.push_back(&p);
    return out;
  }();
  return all;
}

/// THE POSE OF THAT NAME. A FAILED LOOKUP RAISES AND SAYS WHAT IT SEARCHED.
///
/// IT USED TO RETURN `nullptr`, AND THAT IS AN INSTRUMENT WHOSE "NOTHING FOUND"
/// AND "NOTHING THERE" ARE THE SAME OUTPUT. `cru-claude-touchvsoverlap` asked
/// for `cover.rounded.origin`, got `NULL vs (nullptr)` from a caller's
/// `ASSERT_NE`, and its probe printed zero lines - which it nearly wrote
/// down as three poses of a class behaving differently. The bare message
/// also cannot
/// separate a MISSPELLED name from a family this instrument does not hold:
/// `nosuchpose.zzz` produced a byte-identical failure.
///
/// SO THE MESSAGE NAMES THE SEARCHED POPULATION. A raise reading "no pose named
/// X among the 2695 the ledger grades" cannot be read as a measurement, and it
/// says which of the two happened - a count that is not the ledger's total is
/// itself the report that the instrument is short.
///
/// AND IT CLOSES TWO UNCHECKED DEREFERENCES. `*Find("dyadic.91")` and
/// `*Find("dyadic.258")` never test the result; today those names resolve, so
/// the null dereference is unreachable and would become live the day a family
/// is renamed. A throw cannot be dereferenced.
const b3pose::Pose* Find(const std::string& name) {
  for (const b3pose::Pose* p : GradedPoses())
    if (p->name == name) return p;
  throw std::runtime_error("no pose named '" + name + "' among the " +
                           std::to_string(GradedPoses().size()) +
                           " the ledger grades");
}

/// The halfedge whose two source vertices are exactly `a` and `b`, or -1.
/// Exact binary64 on dyadic source coordinates - the family is on a 1/4 grid.
int FindHalfedge(const Impl& in, const vec3& a, const vec3& b) {
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    if (in.vertPos_[in.halfedge_.Start(h)] == a &&
        in.vertPos_[in.halfedge_.End(h)] == b)
      return static_cast<int>(h);
  return -1;
}

/// Are the segments `a0->a1` and `b0->b1` on ONE line? Exact on this family:
/// every coordinate is a quarter-integer, so both cross products are exact.
bool Collinear(const vec3& a0, const vec3& a1, const vec3& b0, const vec3& b1) {
  return la::cross(a1 - a0, b1 - b0) == vec3(0.0) &&
         la::cross(a1 - a0, b0 - a0) == vec3(0.0);
}
}  // namespace

// THE DECODING, RE-DERIVED AND PRINTED rather than taken from a brief - two
// decodings handed to earlier lanes were wrong. `DyadicPoses()`
// (`test/b3_pose_families.h:748`) names a pose by `at = 45i + 5j + k`, offsets
// the second `Cube(2)` by `d = 0.25 (i,j,k)`, and adds a THIRD cube at
// `0.25 (j,k,i)` exactly when `at % 3 == 0`.
//
// THE ONE-STEP CONTROL PAIRS FOLLOW FROM THAT and are not guesses: a `k`-step
// `(at, at+1)` is clean only at `at % 3 == 1`, a `j`-step is `(at, at+5)` at
// `at % 3 == 2`, and an `i`-step `(at, at+45)` PRESERVES `at % 3`, so it is
// clean whenever `at % 3 != 0`. `91 -> 92` below is a `k`-step, `91 % 3 == 1`.
TEST(DyadicFirst, TheCandidateDecodingsArePrinted) {
  for (const int at : {7, 46, 47, 51, 52, 55, 56, 91, 92, 97, 137}) {
    const std::string name = "dyadic." + std::to_string(at);
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const int i = at / 45, j = (at % 45) / 5, k = at % 5;
    printf("%-12s (i,j,k)=(%d,%d,%d) parts=%zu", name.c_str(), i, j, k,
           pose->parts.size());
    for (const b3pose::PosePart& p : pose->parts) {
      const manifold::Box b = p.shape.BoundingBox();
      printf("  [%g %g %g]", b.min.x, b.min.y, b.min.z);
    }
    printf("  truth=%.17g\n", b3pose::TruthSolid(*pose).Volume());
    EXPECT_EQ(pose->parts.size(), at % 3 == 0 ? 3u : 2u) << name;
    EXPECT_EQ(pose->parts[0].shape.BoundingBox().min, vec3(0.0)) << name;
    EXPECT_EQ(pose->parts[1].shape.BoundingBox().min,
              vec3(0.25 * i, 0.25 * j, 0.25 * k))
        << name;
    if (at % 3 == 0) {
      EXPECT_EQ(pose->parts[2].shape.BoundingBox().min,
                vec3(0.25 * j, 0.25 * k, 0.25 * i))
          << name;
    }
  }
  // THE DISSECTION PAIR IS A CLEAN ONE IN THE ONE WAY THAT MATTERS HERE: the
  // step moves the second cube and NOTHING ELSE, and both sides keep the same
  // coincident structure. (Their truth volumes DIFFER - 10.75 against 11.5 -
  // because a 0.25 step changes how much the cubes overlap. That is expected
  // and is why the fixture compares STRUCTURE below, not volume.)
  EXPECT_EQ(b3pose::TruthSolid(*Find("dyadic.91")).Volume(), 10.75);
  EXPECT_EQ(b3pose::TruthSolid(*Find("dyadic.92")).Volume(), 11.5);
}

// THE SCREEN, PINNED BY ASSERTION NAME, because a pass/fail bit cannot say that
// a pose moved from one cause to another. Only an assert build reads the name.
TEST(DyadicFirst, TheScreenIsPinnedByAssertionName) {
  struct Want {
    const char* name;
    const char* assertion;  // nullptr means it must resolve
    double volume;
  };
  for (const Want& w : {
           // THE COUNT-ONE SHAPE - an in-plane row's far end, dropped. It sat
           // here as `kFacePairSegmentParity` until `cru-chord-sense`
           // (2026-08-14) let the same-facing chord arm ask its facing dot
           // about the face IN THE PLANE rather than the face that owns the
           // halfedge, and gave the walk's retained rows their sense from the
           // step rather than from the `+z`-chart count. It resolves at its
           // exact truth 10.75 now.
           Want{"dyadic.7", nullptr, 10.75},
           // THE COLLINEAR DIAGONALS, second instance (d.x == d.z == 0.25).
           // FIXED by `cru-dyadic-chord`; the volume is its exact truth.
           Want{"dyadic.46", nullptr, 9.875},
           // `dyadic.47` USED TO SIT HERE as `kFacePairSegmentParity`. It is
           // FIXED (`cru-step-authority`, 2026-08-14) and its resolved verdict
           // moved to `DyadicSeventh.TheWitnessAndItsSwappedTwinAreOneSolid`,
           // exactly as that test said it would when the defect closed - one
           // fact, one owner.
           // *** RE-PINNED 2026-08-25 by `cru-claude-onenumber`: IT RESOLVES,
           // at its exact truth 10.640625. *** Parts 2 and 3 are the SAME cube
           // in the same place - a coincident stack - and TWELVE of its
           // twenty-four stack faces are also CUT by the part at the origin. It
           // sat here as `kCoincidentSheet` because the adjudication stood
           // behind a gate requiring a face's three corners to carry ONE
           // winding, which is a whole-face test that a cut face cannot pass.
           // The copy question is whole-face even on a cut face and needs no
           // winding, so it is now asked above that gate.
           Want{"dyadic.51", nullptr, 10.640625},
           // *** RE-PINNED 2026-08-25 by `cru-claude-land-delivery`: IT
           // RESOLVES, at its exact truth 13. *** It sat here as
           // `kCoincidentSheet` because an UNCUT stack member had to have its
           // three corners agree on a winding before the sheet question was
           // asked, and a corner on a stack's rim also corners faces outside
           // the stack. The uncut arm now reads the face's OWN label, which the
           // exact coincidence partition makes available at an axis-aligned
           // stack for the first time.
           Want{"retess.dyadic.14.s2", nullptr, 13.0},
           // *** THE REPLACEMENT NON-NULL ENTRY, AND IT IS NOT DECORATION. ***
           // The entry above was the ONLY one in this list carrying an
           // assertion name, so re-pinning it to `nullptr` would have left the
           // `else` arm below with no input at all - the fixture would stop
           // distinguishing "resolves at its truth" from "refuses with the
           // right name" while still appearing to test both
           // ([[a-degenerate-fixture-cannot-see-its-defect-class]]). That is
           // the second time in two days this list has had to be re-fed, and
           // this time the assertion could not be kept: measured in
           // DEBUG+ASSERT over all 2,676 ledger poses, `kCoincidentSheet` is
           // the first raise on **five** poses at base behaviour and on
           // **NONE** at this tip - the five are exactly the five this change
           // fixes. So the replacement carries a DIFFERENT name.
           // `retess.dyadic.7.s1` is the first hit of a search for a pose of
           // this family that still raises one, it raises the same name at base
           // and at tip, and it is unmoved by this change. Release reads
           // `resolved=0` with an empty `raisedAt`, DEBUG+ASSERT reads the
           // name, so both arms are live in both builds.
           Want{"retess.dyadic.7.s1", "kFacePairSegmentParity", 0.0},
           Want{"dyadic.52", nullptr, 11.40625},
           // RE-PINNED 2026-08-15 (`cru-bothends-land`): it RESOLVES at its
           // exact truth 10.75. The both-ends delivery gives the in-plane
           // clip's far end its face pairs and its cut, so the face-pair
           // segment this pose left odd carries an even number of points.
           Want{"dyadic.55", nullptr, 10.75},
           Want{"dyadic.56", nullptr, 11.40625},
           // THE DISSECTION PAIR. Both resolve now, at their exact truths,
           // and they are 0.25 apart in `z` - the CONTROL is that `.91` was
           // already right and did not move.
           Want{"dyadic.91", nullptr, 10.75},
           Want{"dyadic.92", nullptr, 11.5},
           // THE THIRD MEMBER OF THE SIGNATURE, d = (1,0,1).
           Want{"dyadic.184", nullptr, 14.0},
           // THE FALSIFIER - d.x == d.z, but d.y != 0 so there is no
           // coincident sheet for the collinear diagonals to live in.
           Want{"dyadic.97", nullptr, 12.0625},
           Want{"dyadic.137", nullptr, 12.25},
       }) {
    const b3pose::Pose* pose = Find(w.name);
    ASSERT_NE(pose, nullptr) << w.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    printf("%-12s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", w.name,
           rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
           rec.raisedAt.c_str());
    if (w.assertion == nullptr) {
      EXPECT_TRUE(rec.resolved) << w.name;
      EXPECT_EQ(rec.volume, w.volume) << w.name;
      EXPECT_EQ(rec.raisedAt, "") << w.name;
    } else {
      EXPECT_FALSE(rec.resolved) << w.name;
      // Only an assert build carries the name; a release build reads "".
      if (rec.Raised()) {
        EXPECT_NE(rec.raisedAt.find(w.assertion), std::string::npos)
            << w.name << " " << rec.raisedAt;
      }
    }
  }
}

// THE FIRST DIVERGENCE, CHECKED ON THE INPUT AND NOT ON A TRACE. `dyadic.92`'s
// two coincident `y = 2` faces have EXACTLY COLLINEAR triangulation diagonals;
// `dyadic.91`'s are parallel and 0.25 apart. Both resolve now, so this is the
// PRECONDITION of the repaired class rather than a symptom of it - which is why
// it is still worth pinning: the class is defined on the INPUT.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the step changed the
// coincidence itself - if `.91` had no coincident sheet, or `.92` gained one -
// the two `HasCoplanarOverlap` rows below would disagree. They do not: BOTH
// poses carry a same-facing coincident sheet, and only the diagonals move.
TEST(DyadicFirst, OnlyOneOfTheTwoPosesHasCollinearDiagonals) {
  const b3pose::Pose* good = Find("dyadic.91");
  const b3pose::Pose* bad = Find("dyadic.92");
  ASSERT_NE(good, nullptr);
  ASSERT_NE(bad, nullptr);
  // The step moves the second cube in `z` only, and `d.y` is 0 on both sides -
  // which is what makes the `y = 0` and `y = 2` sheets coincident on both.
  EXPECT_EQ(good->parts[1].shape.BoundingBox().min, vec3(0.5, 0.0, 0.25));
  EXPECT_EQ(bad->parts[1].shape.BoundingBox().min, vec3(0.5, 0.0, 0.5));

  const Impl gIn = b3pose::PoseInput(*good);
  const Impl bIn = b3pose::PoseInput(*bad);
  EXPECT_TRUE(manifold::HasCoplanarOverlap(gIn, manifold::SheetFacing::kSame));
  EXPECT_TRUE(manifold::HasCoplanarOverlap(bIn, manifold::SheetFacing::kSame));

  // Part 1's `y = 2` diagonal is the same halfedge in both poses.
  const vec3 a0(0.0, 2.0, 0.0), a1(2.0, 2.0, 2.0);
  ASSERT_NE(FindHalfedge(gIn, a0, a1), -1) << "part 1's y=2 diagonal";
  ASSERT_NE(FindHalfedge(bIn, a0, a1), -1) << "part 1's y=2 diagonal";
  // Part 2's is the same line translated by `d`.
  const vec3 gb0(0.5, 2.0, 0.25), gb1(2.5, 2.0, 2.25);
  const vec3 bb0(0.5, 2.0, 0.5), bb1(2.5, 2.0, 2.5);
  ASSERT_NE(FindHalfedge(gIn, gb0, gb1), -1) << "part 2's y=2 diagonal";
  ASSERT_NE(FindHalfedge(bIn, bb0, bb1), -1) << "part 2's y=2 diagonal";

  EXPECT_FALSE(Collinear(a0, a1, gb0, gb1)) << "dyadic.91: 0.25 apart";
  EXPECT_TRUE(Collinear(a0, a1, bb0, bb1)) << "dyadic.92: ONE line";
}

// NEITHER CANDIDATE POINT IS A CORNER OF THE UNION'S SHEET, and that is a fact
// about the INPUT rather than about our bookkeeping: part 1's corner `(2,2,2)`
// lies in the STRICT INTERIOR of part 2's `y = 2` square in BOTH poses, so the
// union's `y = 2` sheet is flat there. (The mirror statement holds for part 2's
// corner `A` inside part 1's square, which is why the two conventions in the
// file header are BOTH valid: neither point is forced by the geometry, so
// exactly one of them has to be chosen.)
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if `(2,2,2)` were a corner of
// the union's sheet, it would lie on part 2's rim rather than inside it, and
// convention 2 would be the only admissible one.
TEST(DyadicFirst, NeitherCandidatePointIsACornerOfTheOutputSheet) {
  for (const char* name : {"dyadic.91", "dyadic.92"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const manifold::Box box = pose->parts[1].shape.BoundingBox();
    // Part 1's corner, and part 2's `y = 2` square in `(x,z)`.
    EXPECT_EQ(box.max.y, 2.0) << name << ": the sheets are coincident";
    EXPECT_LT(box.min.x, 2.0) << name;
    EXPECT_GT(box.max.x, 2.0) << name;
    EXPECT_LT(box.min.z, 2.0) << name;
    EXPECT_GT(box.max.z, 2.0) << name;
    // AND IT IS A REAL SOURCE VERTEX of the input, which is what makes it
    // available to be delivered at all.
    const Impl in = b3pose::PoseInput(*pose);
    bool found = false;
    for (size_t v = 0; v < in.NumVert(); ++v)
      if (in.vertPos_[v] == vec3(2.0, 2.0, 2.0)) found = true;
    EXPECT_TRUE(found) << name << ": part 1's corner (2,2,2)";
  }
}

// THE CLASS, PINNED ON THE INPUT SIGNATURE AND NOT ON A POSE LIST. Within the
// two-part dyadic poses the configuration is exactly `d.y == 0` (so the `y = 0`
// and `y = 2` sheets coincide) AND `d.x == d.z` (so the two squares' diagonals
// fall on one line). `at = 45i + 5j + k` with `d = 0.25 (i,j,k)`, so that is
// `j == 0 && i == k`, which is `at = 46i` for `i` in `0..4`: 0, 46, 92, 138,
// 184. Of those, 0 and 138 are THREE-part poses (`at % 3 == 0`) and carry a
// third cube as well; `at = 0` is also the degenerate `d = 0`. The two-part
// members are 46, 92 and 184, and ALL THREE resolve at their exact truth.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the signature were not the
// whole story - if some other two-part pose carried collinear diagonals in a
// coincident sheet - the arithmetic below would name it and the loop would test
// it, because the loop is derived from the generator rather than from the
// poses that happen to have moved.
TEST(DyadicFirst, TheCollinearDiagonalSignatureResolvesAtItsExactTruth) {
  std::vector<int> signature;
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j)
      for (int k = 0; k < 5; ++k)
        if (j == 0 && i == k) signature.push_back(45 * i + 5 * j + k);
  EXPECT_EQ(signature, (std::vector<int>{0, 46, 92, 138, 184}));
  int twoPart = 0;
  for (const int at : signature) {
    const std::string name = "dyadic." + std::to_string(at);
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    if (pose->parts.size() != 2) continue;
    ++twoPart;
    // The two cubes really are offset equally in `x` and `z` and flush in `y`,
    // which is what puts the two diagonals on one line inside one plane.
    const manifold::Box box = pose->parts[1].shape.BoundingBox();
    EXPECT_EQ(box.min.y, 0.0) << name;
    EXPECT_EQ(box.min.x, box.min.z) << name;
    const Impl in = b3pose::PoseInput(*pose);
    EXPECT_TRUE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame))
        << name;
    const vec3 a0(0.0, 2.0, 0.0), a1(2.0, 2.0, 2.0);
    const vec3 b0(box.min.x, 2.0, box.min.z);
    const vec3 b1(box.min.x + 2.0, 2.0, box.min.z + 2.0);
    ASSERT_NE(FindHalfedge(in, a0, a1), -1)
        << name << ": part 1's y=2 diagonal";
    ASSERT_NE(FindHalfedge(in, b0, b1), -1)
        << name << ": part 2's y=2 diagonal";
    EXPECT_TRUE(Collinear(a0, a1, b0, b1)) << name << ": ONE line";
    // AND THE ANSWER IS THE EXACT TRUTH, not merely a resolved one.
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.raisedAt, "") << name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << name;
    EXPECT_EQ(rec.components, rec.truthComponents) << name;
  }
  EXPECT_EQ(twoPart, 3);
}

// THE SAME CONFIGURATION REACHED FROM A DIFFERENT FAMILY, which is the evidence
// that this is a CAD class and not an artifact of the dyadic generator.
// `cop.slab.cross` is two `4 x 4 x 2` slabs with EQUAL `z` ranges offset by
// `(2,2)` in the plane - equal in both in-plane axes, so the two square faces'
// triangulation diagonals are collinear exactly as in `dyadic.92`, at a
// different scale and on two coincident planes at once rather than one.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: an offset that was not equal in
// the two in-plane axes would leave the diagonals parallel and distinct, the
// `EXPECT_EQ` on the two offsets would red, and the pose would have nothing to
// do with this class.
TEST(DyadicFirst, TheAdversarySlabCrossIsTheSameConfiguration) {
  const std::vector<b3pose::Pose> poses = b3pose::CoplanarAdversaryPoses();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : poses)
    if (p.name == "cop.slab.cross.y") pose = &p;
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 2u);
  const manifold::Box b0 = pose->parts[0].shape.BoundingBox();
  const manifold::Box b1 = pose->parts[1].shape.BoundingBox();
  const vec3 d = b1.min - b0.min;
  // The `.y` variant is the base pose turned about `y`, so the flush axis is
  // the one whose offset is zero and the other two are equal and nonzero.
  int flush = -1;
  for (const int c : {0, 1, 2})
    if (d[c] == 0.0 && b1.max[c] == b0.max[c]) flush = c;
  ASSERT_NE(flush, -1) << "no axis with a coincident pair of sheets";
  const int u = (flush + 1) % 3;
  const int v = (flush + 2) % 3;
  EXPECT_EQ(d[u], d[v]) << "the in-plane offsets must be equal for the two "
                           "diagonals to be collinear";
  EXPECT_NE(d[u], 0.0);
  const Impl in = b3pose::PoseInput(*pose);
  EXPECT_TRUE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame));
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_EQ(rec.volume, 56.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE KNOWN CLASS IN THE SCREEN, pinned so a later reader does not re-dissect
// it: `dyadic.51`'s second and third parts are the SAME cube at the SAME place.
TEST(DyadicFirst, TheThirdCubeCanCoincideWithTheSecond) {
  const b3pose::Pose* pose = Find("dyadic.51");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 3u);
  EXPECT_EQ(pose->parts[1].shape.BoundingBox().min,
            pose->parts[2].shape.BoundingBox().min);
  EXPECT_EQ(pose->parts[1].shape.BoundingBox().max,
            pose->parts[2].shape.BoundingBox().max);
}

namespace {
/// ONE SHAPE'S ROW IN THE SWEEP, and it carries what the COMMITTED LEDGER'S row
/// carries. **The `ok`/`fail` word alone cannot see a shape that was already
/// failing and starts passing WRONG**, because a resolved answer with a wrong
/// solid scores `fail` exactly like a failed assertion - so a lane reading only
/// the word scores a damaged solid as "no change". MEASURED by
/// `cru-fusion-rank-chunk` (2026-08-13): its prototype took `dyadic.5` and
/// `dyadic.10` to `resolved = 1`, every assertion green, volume 8 against
/// truths of 9 and 10, and the word-only diff read CLEAN.
///
/// So every row states the SYMMETRIC DIFFERENCE, the volume it came from and
/// the truth it was measured against. A nonzero `sym` is then impossible to
/// read as a pass, and a `diff` of two sweeps shows a solid that got worse on a
/// shape that failed both times - the direction the pass/fail bit has never
/// covered.
///
/// WHAT IS UNMEASURED, AND THE ROW SAYS SO RATHER THAN PRINTING A ZERO AS IF IT
/// WERE A READING: under `MANIFOLD_ASSERT` a failed assertion RAISES, so there
/// is no emitted solid and every field but the truth is a default. `raised=1`
/// is that state. A RELEASE run has no raise and publishes the pass-through, so
/// its failing shapes carry a real `sym` - **the sym comparison is a RELEASE
/// instrument**, and comparing the two builds' rows is a comparison of the
/// VERDICT plus the resolved shapes' fields.
///
/// The solid fields cost no operator call: `RunPose` already computes every
/// one, because `wrong` is derived from them. The `second=` field costs one,
/// on a resolved shape only - see `GradeShape` below.
///
/// AND THE ROW ENDS WITH THE ASSERTION'S NAME, WHICH IS THE THIRD BLIND SPOT
/// THIS PRINT HAS HAD IN ONE DAY. Under `MANIFOLD_ASSERT` a failing shape reads
/// `res=0 wrong=0 raised=1` with every measured field at its default, so a pose
/// that moves from ONE raise to ANOTHER - closing four of its seven defects on
/// the way - is BYTE-IDENTICAL in the row. MEASURED by `cru-reflex-screen`
/// (2026-08-13) on `reflex.notch.112` and again by `cru-overhang-tile`: a
/// prototype that closed four odd face-pair segments read as a **zero-line
/// full-row diff**, and two lanes reported "0 rows changed" for a real change.
/// `at=` is appended at the END so every existing field keeps its column and a
/// diff of the row prefix still means what it always meant; it is EMPTY on a
/// resolving pose and on every RELEASE row, because a release build raises
/// nothing. It names the assertion only - `raisedAt`'s file and line move with
/// every edit to the operator and would make the diff say "everything changed".
std::string RaisedAssertion(const std::string& raisedAt) {
  static const std::string kMark = "is false: ";
  const size_t at = raisedAt.find(kMark);
  if (at == std::string::npos) return raisedAt.substr(0, 40);
  const size_t start = at + kMark.size();
  const size_t colon = raisedAt.find(':', start);
  return raisedAt.substr(
      start, colon == std::string::npos ? std::string::npos : colon - start);
}

/// ONE GRADED SHAPE: the record, and what a second pass found in its answer.
///
/// `ok` IS `resolved && !wrong && second.FoundNothingToDo()`. `wrong` grades
/// the solid against its truth - volume, symmetric difference - and none of
/// that asks whether the published surface still crosses itself: a resolved
/// answer at its exact truth volume with `sym=0` can carry interior pierces
/// (`knot.self` with nine, on a branch that made it resolve). The second pass
/// is the question that sees it, and it needs no truth at all; its contract is
/// at `b3pose::SecondPassReading`. The ledger's two writers grade their bit
/// with the same function, `b3pose::LedgerOk`, so the sweep's bit and the
/// ledger's are one rule; `!wrong` is the sweep's own addition, as it always
/// was (the writers hold it as an invariant at zero instead).
///
/// It is asked only of a RESOLVED answer, which is the only route on which
/// `RunPose` hands back a published surface. `secondAsked` is false otherwise
/// and the row says `second=-`.
struct GradedShape {
  b3pose::PoseRecord rec;
  bool secondAsked = false;
  b3pose::SecondPassReading second;
  bool Ok() const {
    return !rec.wrong &&
           b3pose::LedgerOk(rec.resolved, secondAsked ? &second : nullptr);
  }
};

/// Run the operator on `pose` and, where it resolved, run it again on its own
/// answer. One extra operator call per resolved shape. `renumbered` runs both
/// on `b3pose::RenumberedInPlace` of the input (see `b3pose::RunPose`), so the
/// second pass reads that run's published surface.
GradedShape GradeShape(const b3pose::Pose& pose, bool renumbered = false) {
  GradedShape g;
  Impl published;
  g.rec = b3pose::RunPose(pose, nullptr, &published, renumbered);
  if (g.rec.resolved) {
    g.secondAsked = true;
    g.second = b3pose::SecondPass(published);
  }
  return g;
}

/// What the second pass found, as one token. `-` where it was not asked (the
/// shape did not resolve), `none` where it found nothing to do, and otherwise
/// each half of `SecondPassReading` that fired, comma-separated:
/// `pierces=<n>` (the published surface crosses itself), `raised:<name>` or
/// `unresolved` (the second pass failed an assertion), `emptied` (it published
/// nothing from a non-empty surface).
std::string SecondPassToken(const GradedShape& g) {
  if (!g.secondAsked) return "-";
  const b3pose::SecondPassReading& s = g.second;
  if (s.FoundNothingToDo()) return "none";
  std::string out;
  const auto add = [&out](const std::string& t) {
    out += (out.empty() ? "" : ",") + t;
  };
  if (s.interiorPierces != 0)
    add("pierces=" + std::to_string(s.interiorPierces));
  if (s.Raised())
    add("raised:" + RaisedAssertion(s.raisedAt));
  else if (!s.resolved)
    add("unresolved");
  if (s.Emptied()) add("emptied");
  return out;
}

/// WHICH CHECK FAILED, so a volume failure and a self-crossing failure read
/// differently. `-` on an `ok` row. Otherwise the FIRST of: `assertion` (the
/// operator did not resolve - a raise, an unmet receipt, or one of `RunPose`'s
/// two demotions), `solid` (`wrong`: the solid is not the truth's),
/// `secondpass` (the solid matches and a second pass still found work).
std::string FailedCheck(const GradedShape& g) {
  if (g.Ok()) return "-";
  if (!g.rec.resolved) return "assertion";
  if (g.rec.wrong) return "solid";
  return "secondpass";
}

/// `second=` and `failed=` are appended AFTER `at=`, for the reason `at=` was
/// appended after `sym=`: every existing field keeps its column, so a diff of
/// the row prefix still means what it meant.
std::string SweepRow(const std::string& name, const GradedShape& g) {
  const b3pose::PoseRecord& rec = g.rec;
  std::string padded = name;
  while (padded.size() < 28) padded.push_back(' ');
  std::ostringstream out;
  out << padded << " " << (g.Ok() ? "ok" : "fail")
      << " res=" << (rec.resolved ? 1 : 0) << " wrong=" << (rec.wrong ? 1 : 0)
      << " raised=" << (rec.Raised() ? 1 : 0) << " genus=" << rec.genus << "/"
      << rec.truthGenus << " comp=" << rec.components << "/"
      << rec.truthComponents << " vol=" << b3pose::FormatDouble(rec.volume)
      << " truth=" << b3pose::FormatDouble(rec.truthVolume)
      << " sym=" << b3pose::FormatDouble(rec.symmetricDifference)
      << " at=" << RaisedAssertion(rec.raisedAt)
      << " second=" << SecondPassToken(g) << " failed=" << FailedCheck(g);
  return out.str();
}
}  // namespace

// THE WHOLE-LEDGER SWEEP, env-gated so it costs nothing by default. ONE LINE
// PER SHAPE - it counts no population and characterises none, so it is the
// "re-run and see what moved" instrument an experiment needs rather than a
// census. With `src/` clean it reproduces the committed ledger's own totals,
// measured 2026-08-15 at `c8648abe`: **1,438 ok of 1,796**, the same number in
// all three builds (no-assert Release, DEBUG+ASSERT, DEBUG+no-assert).
//
// AND IT WAS NOT A WHOLE-LEDGER SWEEP WHEN THAT NAME WAS WRITTEN. It listed six
// families plus the ulp ladder and reached 1,770 rows, while the ledger had
// 1,796 - the `sample` family was invisible to it from the day that family
// landed, and so was `OddSets` below it. `cru-perp-depth-land` found it the
// only way anyone would have: its change moved TWO ledger rows and this sweep
// printed an unchanged total, because both rows are in the family the sweep
// could not see. **A sweep that misses a family is exactly the instrument this
// project keeps rediscovering - one that cannot show what it exists to show.**
// `sample` is in both lists now, and the row count is the ledger's own; if the
// two ever disagree again, the ledger is right and this test is wrong.
//
// *** DO NOT READ THE NUMBER IN THE PARAGRAPH ABOVE. READ THE `SWEEP TOTAL`
// LINE THE RUN ITSELF PRINTS. *** It carries the measured total AND the
// committed ledger's own, side by side, and says `AGREES` or `DISAGREES` - so
// a lane checking its base run compares two numbers taken in the same process
// rather than one number a human had to remember to update.
//
// THAT LINE EXISTS BECAUSE THE PARAGRAPH WENT STALE FOUR TIMES. It read
// `1,300 of 1,657` before the corpus repair that deleted the two generators'
// touch filters, then `1,356 of 1,770` measured at `0a14b05c` - and it still
// said 1,356 at `4370cb7b`, where the answer was 1,402, three landings later.
// It then said 1,435 at `33f48f8d`, where the answer was 1,438.
// `cru-bothends` flagged it twice and could not fix it, because another lane
// owned this file both times, and `cru-stack-land` could not fix it either for
// the same reason. A STALE TOTAL IN THE ONE INSTRUMENT LANES GRADE REPAIRS
// WITH IS EXACTLY THE NUMBER A LANE CHECKS ITS OWN BASE RUN AGAINST, so a lane
// that trusts it measures its delta against a base that never existed.
//
// It is a PRINT and not an assertion, deliberately: this sweep's whole job is
// to be run over a MODIFIED `src/`, where the total is supposed to move, and a
// hard pin here would red on every experiment. `DISAGREES` on a run with `src/`
// clean is the finding; `DISAGREES` on a run with a change in is the point.
//
// COST, MEASURED, because it is the reason a lane might be tempted to trim the
// list again: the six original families plus the ladder run in **3.7 s**
// Release, and `sample` takes it to **20.8 s** - it carries a 42,988-triangle
// Menger sponge. Report crossings beside faces there
// (`test/b3_sample_poses.h`). Twenty seconds is not a reason to go blind on
// twenty-six poses.
//
// AND IT AGREES WITH THE LEDGER PER POSE, which is the property that makes two
// instruments worth having rather than one: measured at `63c7797e`, the 1,796
// `ok`/`fail` bits printed here are IDENTICAL to `test/b3_pose_ledger.txt`'s,
// name by name, from a binary with no `SimplifyTopology` interposition in it.
//
// The row is `SweepRow` above, which states the symmetric difference beside the
// verdict. Read BOTH: `ok`/`fail` is the manifold's one bit, and `sym` is the
// only thing that can tell a shape that started passing WRONG from one that
// did not move.
//
// AND `ok` ASKS A SECOND PASS (owner ruling 2026-11-03). Every resolved row
// runs the operator again on its own answer (`GradeShape`), prints what that
// found as `second=`, and is `ok` only where it found nothing to do; `failed=`
// names which check a `fail` row failed. It is one more operator call per
// resolving row. MEASURED on 2,731 rows at `3031b5505`, where every resolved
// answer was already clean: 45.8 s -> 51.2 s DEBUG+ASSERT and 44.9 s -> 49.1 s
// Release. A second pass over a surface with no crossings is cheap; one that
// finds work costs what that work costs.
//
// `B3_SWEEP_RENUM` (set to anything, "" included) runs every pose at
// `b3pose::RenumberedInPlace` of its input instead: the same rows in the same
// format, the operator and its second pass both on the renumbered input, the
// truth unchanged. The committed ledger was written at each pose's own
// numbering, so the total line then states both counts and does NOT say
// `AGREES` or `DISAGREES` - a renumbered count equal to the ledger's is not
// agreement pose by pose. Compare a renumbered run with a home run ROW BY ROW.
//
// `B3_SWEEP_POSE=<text>` runs only the poses whose name contains the text, and
// `B3_SWEEP_SHARD=i/n` only every n-th pose from the i-th, so n processes cover
// the list between them. Either one prints its rows and no total line.
TEST(DyadicFirst, Sweep) {
  if (getenv("B3_SWEEP") == nullptr) GTEST_SKIP();
  const bool renumbered = getenv("B3_SWEEP_RENUM") != nullptr;
  int ok = 0, total = 0;
  // THE TWO HAND-OFF DEDUPS' POSTCONDITIONS ARE ROUTED HERE, AND THIS IS THE
  // ONLY NAMED GATE THAT CAN CONSULT THEM.
  //
  // `GrazeRecordedOnce` and `WindingStepAlongSourceEdge` are both file-local in
  // `boolean_result.cpp`, so nothing in the tree can call them and no test can
  // grade their output directly. Each ends in a `DEBUG_ASSERT` that its own
  // hand-off charged the thing exactly once, and until now those asserts were
  // ORPHANED: they run on every operator call in DEBUG+ASSERT, but the only
  // place a raise SURFACES is the `at=` column of the row above, and the
  // `dyadic-sweep` gate pins the sweep's required TEXT, not that column. Every
  // pose either postcondition can reach today ALREADY FAILS, so a raise moves
  // `at=` and leaves the total at 2256 - invisible to the gate.
  //
  // WHY THIS FORM AND NOT A PINNED POSE LIST. Naming the poses would pin
  // today's WRONG state and would red the day someone repairs
  // `kEdgeWalkArrives` on them. This claim carries no verdict and no count: it
  // says only that neither postcondition fired anywhere, so it stays true
  // through every legitimate repair and reds exactly when one of the two
  // hand-offs breaks. It is the same shape as the pose-count claim at the
  // bottom of this test - a structural statement beside a moving verdict.
  //
  // WHAT IT CANNOT SEE, said rather than left implicit. A `DEBUG_ASSERT`
  // THROWS, so `raisedAt` is a pose's FIRST failure and nothing after it
  // (preamble 8.815): a pose that raises something EARLIER masks a
  // postcondition here. Both of these run before the winding walk, which is
  // where the poses they reach fail today - measured, by reverting each
  // hand-off in turn and watching the raise move to the postcondition - so
  // neither is masked at this tip. That is a fact about this tip, not a
  // theorem. It also grades NOTHING in Release or in DEBUG/no-assert, where
  // `DEBUG_ASSERT` expands to nothing and `raisedAt` is always empty.
  //
  // BOTH PASSES ARE READ. The second pass runs the same two hand-offs on the
  // published answer, so its raise is routed here too, named as the second
  // pass's.
  std::vector<std::string> postconditionRaises;
  const auto run = [&ok, &total, &postconditionRaises,
                    renumbered](const b3pose::Pose& pose) {
    const GradedShape g = GradeShape(pose, renumbered);
    const b3pose::PoseRecord& rec = g.rec;
    ++total;
    if (g.Ok()) ++ok;
    for (const char* postcondition :
         {"both views of one grazed crossing kept a record",
          "a qualifying seam run is charged by other than one view"})
      for (const std::string* raisedAt : {&rec.raisedAt, &g.second.raisedAt})
        if (raisedAt->find(postcondition) != std::string::npos)
          postconditionRaises.push_back(
              pose.name + (raisedAt == &rec.raisedAt ? " " : " second pass: ") +
              postcondition);
    printf("SWEEP %s\n", SweepRow(pose.name, g).c_str());
  };
  // `GradedPoses` IS the list this loop used to spell out - the twelve families
  // in order and then the ladder - so the row order and the total are unchanged
  // by construction.
  const char* only = getenv("B3_SWEEP_POSE");
  const char* shard = getenv("B3_SWEEP_SHARD");
  int shardIndex = 0, shardCount = 1;
  if (shard != nullptr) {
    ASSERT_EQ(sscanf(shard, "%d/%d", &shardIndex, &shardCount), 2) << shard;
    ASSERT_TRUE(shardIndex >= 0 && shardIndex < shardCount) << shard;
  }
  int visited = 0;
  for (const b3pose::Pose* pose : GradedPoses()) {
    if (visited++ % shardCount != shardIndex) continue;
    if (only != nullptr && pose->name.find(only) == std::string::npos) continue;
    run(*pose);
    fflush(stdout);
  }
  if (only != nullptr || shard != nullptr) {
    EXPECT_GT(total, 0) << "no pose matches";
    EXPECT_TRUE(postconditionRaises.empty());
    return;
  }

  // THE TOTAL, AGAINST THE COMMITTED LEDGER'S OWN, IN THE SAME PROCESS. This
  // replaces the number a lane used to read out of the comment above - see that
  // comment for why. `ok=`/`fail=` on the ledger's family lines is derived from
  // its rows, so this compares a measurement with a committed artifact and
  // never with a remembered constant.
  std::string error;
  const std::vector<b3pose::LedgerFamily> ledger = b3pose::ReadLedger(&error);
  int ledgerOk = 0, ledgerTotal = 0;
  for (const b3pose::LedgerFamily& f : ledger) {
    ledgerOk += f.ok;
    ledgerTotal += f.ok + f.fail;
  }
  if (!error.empty()) {
    printf("SWEEP TOTAL measured %d ok of %d - LEDGER UNREADABLE: %s\n", ok,
           total, error.c_str());
    return;
  }
  if (renumbered)
    printf(
        "SWEEP TOTAL renumbered measured %d ok of %d | home-numbering ledger "
        "%d ok of %d | compare row by row\n",
        ok, total, ledgerOk, ledgerTotal);
  else
    printf("SWEEP TOTAL measured %d ok of %d | ledger %d ok of %d | %s\n", ok,
           total, ledgerOk, ledgerTotal,
           (ok == ledgerOk && total == ledgerTotal) ? "AGREES" : "DISAGREES");
  // The POSE COUNT is a different claim from the pass count and it must never
  // be allowed to drift silently: a sweep that misses a whole family is the
  // defect this instrument was repaired for on 2026-08-15. A verdict count is
  // free to move under an experiment; the number of shapes visited is not.
  EXPECT_EQ(total, ledgerTotal)
      << "the sweep and the ledger no longer cover the same poses - a family "
         "is missing from one of them.";
  // See the comment beside `postconditionRaises` above for what this routes,
  // why it names no pose, and what it structurally cannot see.
  std::string raised;
  for (const std::string& one : postconditionRaises) raised += one + "; ";
  EXPECT_EQ(postconditionRaises.size(), 0u)
      << "a hand-off dedup in boolean_result.cpp charged something other than "
         "once: "
      << raised;
}

// THE ODD SETS, WHICH ARE WHAT AN `at=` DIFF CANNOT SHOW (preamble 8.815).
// `DEBUG_ASSERT` throws, so in an ASSERT build `raisedAt` is the FIRST failure
// a pose hits and nothing after it - a change that removes one defect makes the
// next appear and the `at=` diff reads as "N relocated", which is
// indistinguishable there from a change that traded one defect for another.
// This runs the parity count in a build where nothing throws and both loops
// complete, so a relocation can be settled by asking whether the underlying
// sets got strictly smaller.
//
// Env-gated so it costs nothing by default, and it prints SETS: the operator
// already sorts both vectors (`ParityCounts`), which is the fix for the
// `unordered_map` bucket order that once made 24 poses look moved where 21 had.
// Run it in `MANIFOLD_DEBUG=ON MANIFOLD_ASSERT=OFF` (8.817); in a plain Release
// build the tally is not compiled and this prints nothing but the pose names.
//
// AND IT WAS BLIND TO A WHOLE FAMILY UNTIL 2026-08-15, exactly as the sweep
// above was: six families plus the ladder, 1,770 poses, while the corpus was
// 1,796. `sample` is the family the operator finds hardest - twenty of its
// twenty-six poses fail - so the instrument that measures whether a change
// makes the odd bookkeeping strictly smaller was not looking at the hardest
// fifth of the evidence. **THE LIST HERE AND THE LIST IN THE SWEEP MUST STAY
// THE SAME LIST** - that is the whole reason this paragraph exists, and it is
// why `retess` was added to both on the same day it landed.
TEST(DyadicFirst, OddSets) {
  if (getenv("B3_ODD") == nullptr) GTEST_SKIP();
  // ONE LIST, and the paragraph above is why. `GradedPoses` is the sweep's own
  // order - twelve families then the ladder - so the two instruments still line
  // up pose by pose and neither can fall behind the other again.
  {
    for (const b3pose::Pose* posePtr : GradedPoses()) {
      const b3pose::Pose& pose = *posePtr;
#if defined(MANIFOLD_DEBUG)
      bool resolved = false;
      manifold::ParityTally tally;
      manifold::RemoveOverlaps3D(b3pose::PoseInput(pose), nullptr, &resolved,
                                 &tally);
      printf("ODD %s edges=[", pose.name.c_str());
      if (tally.has_value())
        for (const int e : tally->oddSourceEdges) printf("%d ", e);
      printf("] pairs=[");
      if (tally.has_value())
        for (const auto& p : tally->oddFacePairSegments)
          printf("%d,%d ", p.first, p.second);
      printf("]%s\n", tally.has_value() ? "" : " NOTCOMPUTED");
#else
      printf("ODD %s NOTALLY\n", pose.name.c_str());
#endif
    }
  }
}

// THE SIX POKED-SHELL ARMS ON THE SAME INSTRUMENT AS THE LEDGER.
//
// `b3pose::PokedShellPose` is the one committed input that is a SINGLE
// SELF-INTERSECTING SHELL rather than a concatenation of closed outward parts,
// so it is the only thing in the tree whose winding can go NEGATIVE - which is
// the premise the whole-ledger sweep above cannot express. It is deliberately
// not in a family (adding it is a ledger decision), so it needs its own row
// printer or a change to it is invisible to every instrument we have.
//
// Env-gated so it costs nothing by default. Same `SweepRow`, so the rows line
// up character for character with the sweep's.
TEST(DyadicFirst, PokedShellSweep) {
  if (getenv("B3_POKE") == nullptr) GTEST_SKIP();
  for (const bool through : {false, true})
    for (const int turns : {0, 1, 2}) {
      const b3pose::Pose pose = b3pose::PokedShellPose(turns, through);
      printf("SWEEP %s\n", SweepRow(pose.name, GradeShape(pose)).c_str());
    }
}

// THE BALANCED NEGATIVE EXCURSION ON THE SAME INSTRUMENT AS THE LEDGER.
//
// `b3pose::BalancedDipPose` is the input `cru-codex-gate4` item 9 described on
// paper: one source edge whose plus-side winding runs `0 -> -1 -> 0` with both
// endpoint labels equal, which every cited consistency assertion is blind to.
// Like the poked shell it is deliberately not in a family, so without a row
// printer of its own no instrument in the tree can see it.
//
// Env-gated so it costs nothing by default. Same `SweepRow`, so the rows line
// up character for character with the sweep's.
TEST(DyadicFirst, BalancedDipSweep) {
  if (getenv("B3_DIP_SWEEP") == nullptr) GTEST_SKIP();
  for (const bool inward : {false, true}) {
    const b3pose::Pose pose = b3pose::BalancedDipPose(inward);
    printf("SWEEP %s\n", SweepRow(pose.name, GradeShape(pose)).c_str());
  }
  for (const bool inward : {false, true}) {
    const b3pose::Pose pose = b3pose::BalancedDipOnlyPose(inward);
    printf("SWEEP %s\n", SweepRow(pose.name, GradeShape(pose)).c_str());
  }
  // THE TWO PARITY SETS, because the counterexample's whole argument is that
  // they stay EVEN. Same shape as `DyadicFirst.OddSets` above; a fresh
  // `ParityTally` per pose, and `NOTCOMPUTED` said out loud rather than read as
  // an empty set.
#if defined(MANIFOLD_DEBUG)
  for (const bool only : {false, true})
    for (const bool inward : {false, true}) {
      const b3pose::Pose pose = only ? b3pose::BalancedDipOnlyPose(inward)
                                     : b3pose::BalancedDipPose(inward);
      bool resolved = false;
      manifold::ParityTally tally;
      manifold::RemoveOverlaps3D(b3pose::PoseInput(pose), nullptr, &resolved,
                                 &tally);
      printf("ODD %s edges=[", pose.name.c_str());
      if (tally.has_value())
        for (const int e : tally->oddSourceEdges) printf("%d ", e);
      printf("] pairs=[");
      if (tally.has_value())
        for (const auto& p : tally->oddFacePairSegments)
          printf("%d,%d ", p.first, p.second);
      printf("]%s\n", tally.has_value() ? "" : " NOTCOMPUTED");
    }
#endif
}

// `Plus` IS WRONG AT A COINCIDENT-SURFACE VERTEX, AND `dyadic.40` IS THE
// SMALLEST INPUT THAT SHOWS IT (`cru-claude-pluscoin`, 2026-08-20, acting on
// `cru-claude-rimscope`'s handback).
//
// *** THIS TEST PINS TODAY'S BEHAVIOUR AND TODAY'S BEHAVIOUR IS WRONG. *** It
// is NOT a contract. It exists because the defect is invisible to every other
// gate we have: `dyadic.40` reads `ok res=1 vol=16 truth=16 sym=0 genus=0/0
// comp=1/1` in all three builds while the label the operator acts on
// contradicts the two cubes' own integer coordinates. A row can be `ok`
// BECAUSE TWO FAULTS AGREE (preamble 8.8578), and nothing in the ledger can
// say so. When the coincident-sheet correction lands, `EXPECT_EQ(plus, 0)`
// below MUST red - that red is the signal, not a regression, and the fix is to
// change the 0 to a 1 and delete this paragraph.
//
// THE INPUT. Two axis-aligned cubes stacked exactly:
//
//     A = [0,2]^3            top wall y = 2, source normal (0,+,0)
//     B = [0,2]x[2,4]x[0,2]  bottom wall y = 2, source normal (0,-,0)
//
// so the two walls are exactly coincident and OPPOSITE-facing, and the union is
// the exact box [0,2]x[0,4]x[0,2] of volume 16. Every coordinate is an integer,
// so nothing here is about rounding.
//
// THE TRUTH, FROM THE BOXES THEMSELVES. Just above A's top wall at an interior
// point of the contact - `(1, 2 + eps, 1)` - the point is inside B, so the
// winding on the side A's normals point to is ONE. The walk and
// `CoincidentSheetOrder` derive that side as `wMinus - 1`, which assumes
// crossing A's wall DROPS the winding by one; here it drops by one and
// immediately gains one back from B's coincident wall, so the true answer is
// `wMinus`, not `wMinus - 1`.
//
// WHY NO SINGLE PER-VERTEX NUMBER FIXES IT, which is why this is a pin and not
// a repair. The same vertex feeds `i03` through
// `Include(wMinus[v] - 1, wMinus[v])`, which today is `[wMinus == 1] = 1`
// - and 1 is RIGHT, the vertex sits on the union box's own vertical edge and
// must be emitted. Substituting the walk's truth gives `Include(1, 1) = 0` and
// the vertex is DROPPED. One consumer needs 0 and the other needs 1 at one
// vertex, so the quantity is a property of the STAR - the (vertex, face,
// direction) triple - and not of the vertex. See
// `.claude/lane-reports/cru-claude-pluscoin-notebook.md` Entry 4.
TEST(DyadicFirst,
     TheStackedCubePairLabelsItsSharedWallWithTheWrongOutsideSide) {
  const b3pose::Pose* pose = Find("dyadic.40");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 2u);

  // The two boxes, read off the pose rather than written down twice.
  const manifold::Box lower = pose->parts[0].shape.BoundingBox();
  const manifold::Box upper = pose->parts[1].shape.BoundingBox();
  EXPECT_EQ(lower.min, vec3(0, 0, 0));
  EXPECT_EQ(lower.max, vec3(2, 2, 2));
  EXPECT_EQ(upper.min, vec3(0, 2, 0));
  EXPECT_EQ(upper.max, vec3(2, 4, 2));

  // THE GEOMETRIC TRUTH, decided by exact comparisons on the boxes' own
  // coordinates - no epsilon and no sampled point. A point immediately above
  // the shared wall, over the interior of the contact rectangle, is inside the
  // upper box and outside the lower one, so the winding there is 1.
  const auto strictlyInsideInXZ = [](const manifold::Box& b, double x,
                                     double z) {
    return b.min.x < x && x < b.max.x && b.min.z < z && z < b.max.z;
  };
  ASSERT_TRUE(strictlyInsideInXZ(lower, 1.0, 1.0));
  ASSERT_TRUE(strictlyInsideInXZ(upper, 1.0, 1.0));
  // Above `y = 2`: inside the upper box, outside the lower one.
  ASSERT_EQ(lower.max.y, 2.0);
  ASSERT_EQ(upper.min.y, 2.0);
  const int truthAboveTheSharedWall = 1;

  const Impl in = b3pose::PoseInput(*pose);
  ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
  const manifold::Intersections selfX =
      manifold::OnePointPerEdgeAndPlane(in, manifold::SelfIntersect12(in));
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  const manifold::TwoSidedWinding sides =
      manifold::LabelSides(in, selfX, steps.net);

  // Both vertex indices at the shared corner `(0,2,0)` - one from each cube.
  // Two of them is the point: the position is a vertex of BOTH parts, which is
  // what "coincident-surface vertex" means here.
  std::vector<size_t> atTheCorner;
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == vec3(0, 2, 0)) atTheCorner.push_back(v);
  ASSERT_EQ(atTheCorner.size(), 2u);

  // *** RE-PINNED TO THE MOVE'S DECISION by `cru-claude-landmove`, 2026-10-24
  // (owner-approved landing bookkeeping). *** A vertex lying on another part's
  // surface in the input reads what the per-part move decides there: 1 plus
  // the number of other parts whose MOVED solid contains its MOVED position,
  // computed test-side by `b3pose::MovedConvexPartLabel` (the move reproduced,
  // each part convex), never by re-reading the label. Where two parts' same-
  // facing surfaces tie, the side comes from the rank gap and, for parts that
  // share their smallest position, the vertex-index tie-break.
  bool decided = false;
  const std::vector<int> moved = b3pose::MovedConvexPartLabel(in, &decided);
  ASSERT_TRUE(decided) << "the move left an exact tie the oracle cannot read";
  (void)truthAboveTheSharedWall;
  for (const size_t v : atTheCorner)
    EXPECT_EQ(sides.wMinus[v], moved[v]) << "vertex " << v;
  // `dyadic.40` itself now resolves at its exact truth 16.
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// ENV-DRIVEN SCAFFOLDING for the next lane's dissection - `B3_POSE=dyadic.92`.
TEST(DyadicFirst, OnePose) {
  const char* want = getenv("B3_POSE");
  if (want == nullptr) GTEST_SKIP();
  const b3pose::Pose* pose = Find(want);
  ASSERT_NE(pose, nullptr) << want;
  for (size_t p = 0; p < pose->parts.size(); ++p) {
    const manifold::Box b = pose->parts[p].shape.BoundingBox();
    printf("  part %zu box [%g %g %g] .. [%g %g %g]\n", p, b.min.x, b.min.y,
           b.min.z, b.max.x, b.max.y, b.max.z);
  }
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  printf("%-12s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", want,
         rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
         rec.raisedAt.c_str());
}

// TWO EXACTLY DISTINCT CUTS OF ONE SOURCE EDGE COMMIT TO ONE BINARY64 POINT.
//
// Let B be an integer and D = B^2 - 1. The second tetrahedron has adjacent
// faces in the exact planes
//
//   P: x = 1
//   Q: D*x + y - B*z = D + 1.
//
// The first tetrahedron's source edge is the x axis from 0 to 3. It meets P at
// p = 1 and Q at q = 1 + 1/D. The two values of B below are ADJACENT integers
// straddling D = 2^53. For the control, 1/D is above the midpoint between 1
// and its next double, so q commits to nextafter(1,2). For the witness it is
// below that midpoint, so the genuinely different q commits to 1. The integer
// products and inequalities below are the exact test-side oracle; no widened
// arithmetic or tolerance enters the operator.
//
// `SegmentEndpointDelivery` REPAIR 4b groups ordinary cuts by
// `(source edge, PositionBits)` and reads two opposite senses as one retained
// piece of zero length. That conclusion is right only when the two cuts are
// one true point. Here it drops both ends of the real interval `(p,q)`, and
// `FaceBagsCloseIntoCycles` reports the missing halfedges. A temporary
// diagnostic mutation that kept exactly this two-cut group made all four
// source-edge quadrant spellings resolve as raw manifolds; it was removed and
// is not a proposed repair. The missing authority is a structural name for
// one true cut, not a wider positional key.
TEST(DyadicFirst, WideCutCollisionHasAnAdjacentResolvingControl) {
  constexpr int64_t kControlB = 94906265;
  constexpr int64_t kWitnessB = kControlB + 1;
  constexpr int64_t kTwo53 = int64_t{1} << 53;
  const auto d = [](int64_t b) { return b * b - 1; };
  ASSERT_LT(d(kControlB), kTwo53);
  ASSERT_GT(d(kWitnessB), kTwo53);

  const auto makePose = [](int64_t b, const char* name) {
    const double bd = static_cast<double>(b);
    // Write Q as P0 +/- u and P0 + v, where
    // P0=(1,1,0), u=(0,B,1), v=(1,1,B). Then
    // u x v = (B^2-1, 1, -B), exactly the normal stated above.
    const vec3 q0(1, bd + 1, 1);
    const vec3 q1(1, 1 - bd, -1);
    const vec3 onP(1, 0, bd);
    const vec3 onQ(2, 2, bd);
    return b3pose::Pose{name,
                        {{b3pose::Tet(vec3(0, 0, 0), vec3(3, 0, 0),
                                      vec3(0, 4, 0), vec3(0, 0, 4)),
                          false},
                         {b3pose::Tet(q0, q1, onP, onQ), false}}};
  };
  const auto axisCrossings = [](const Impl& input) {
    const int edge = FindHalfedge(input, vec3(0, 0, 0), vec3(3, 0, 0));
    EXPECT_GE(edge, 0);
    std::vector<vec3> out;
    if (edge < 0) return out;
    const manifold::Intersections x = manifold::SelfIntersect12(input);
    for (size_t k = 0; k < x.v12.size(); ++k)
      if (x.p1q2[k][0] == edge) out.push_back(x.v12[k]);
    std::sort(out.begin(), out.end(),
              [](const vec3& a, const vec3& b) { return a.x < b.x; });
    return out;
  };

  const b3pose::Pose control = makePose(kControlB, "wide-cut.control");
  const Impl controlInput = b3pose::PoseInput(control);
  ASSERT_EQ(controlInput.NumVert(), 8u);
  const std::vector<vec3> controlCuts = axisCrossings(controlInput);
  ASSERT_EQ(controlCuts.size(), 2u);
  EXPECT_EQ(controlCuts[0], vec3(1, 0, 0));
  EXPECT_EQ(controlCuts[1], vec3(std::nextafter(1.0, 2.0), 0, 0));

  Impl controlOut;
  const b3pose::PoseRecord controlRec =
      b3pose::RunPose(control, nullptr, &controlOut);
  EXPECT_EQ(controlRec.raisedAt, "");
  EXPECT_TRUE(controlRec.resolved);
  EXPECT_FALSE(controlRec.wrong) << controlRec.symmetricDifference;
  EXPECT_EQ(controlRec.genus, controlRec.truthGenus);
  EXPECT_EQ(controlRec.components, controlRec.truthComponents);
  EXPECT_TRUE(controlOut.IsManifold());
  EXPECT_TRUE(controlOut.Is2Manifold());

  const b3pose::Pose witness = makePose(kWitnessB, "wide-cut.witness");
  const Impl witnessInput = b3pose::PoseInput(witness);
  ASSERT_EQ(witnessInput.NumVert(), 8u);
  const std::vector<vec3> witnessCuts = axisCrossings(witnessInput);
  ASSERT_EQ(witnessCuts.size(), 2u);
  EXPECT_EQ(witnessCuts[0], vec3(1, 0, 0));
  EXPECT_EQ(witnessCuts[1], vec3(1, 0, 0));

  bool witnessResolved = false;
  const std::string witnessRaise = b3pose::RunCatchingAssertion([&] {
    (void)manifold::RemoveOverlaps3D(witnessInput, nullptr, &witnessResolved);
  });
  EXPECT_FALSE(witnessResolved);
  EXPECT_NE(witnessRaise.find("kFaceBagsCloseIntoCycles"), std::string::npos)
      << witnessRaise;
}

// The input is quarter-grid aligned, so integer cross products decide whether
// each receipt's point lies on both physical source edges named by its key.
// The key checks are structural provenance. No tolerance or input-derived band
// participates in either decision.
TEST(DyadicFirst, Notch117KeyedEventsUsePhysicalSourceEdgeMeets) {
  const b3pose::Pose* pose = Find("reflex.notch.117");
  ASSERT_NE(pose, nullptr);
  const Impl input = b3pose::PoseInput(*pose);
  const manifold::Intersections crossings = manifold::SelfIntersect12(input);

  using GridPoint = std::array<int64_t, 3>;
  const auto toGrid = [](const vec3& p) {
    GridPoint out;
    for (int a = 0; a < 3; ++a) {
      const double scaled = 4.0 * p[a];
      EXPECT_EQ(scaled, std::trunc(scaled));
      out[a] = static_cast<int64_t>(scaled);
    }
    return out;
  };
  const auto onSegment = [](const GridPoint& p, const GridPoint& a,
                            const GridPoint& b) {
    const GridPoint u = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const GridPoint v = {p[0] - a[0], p[1] - a[1], p[2] - a[2]};
    const GridPoint cross = {u[1] * v[2] - u[2] * v[1],
                             u[2] * v[0] - u[0] * v[2],
                             u[0] * v[1] - u[1] * v[0]};
    if (cross != GridPoint{0, 0, 0}) return false;
    for (int axis = 0; axis < 3; ++axis)
      if (p[axis] < std::min(a[axis], b[axis]) ||
          p[axis] > std::max(a[axis], b[axis]))
        return false;
    return true;
  };

  ASSERT_FALSE(crossings.edgePair.empty());
  for (size_t event = 0; event < crossings.edgePair.size(); ++event) {
    const manifold::EdgePairEvent& receipt = crossings.edgePair[event];
    EXPECT_LT(receipt.edges[0], receipt.edges[1]);
    EXPECT_EQ(receipt.producerMask, 3u);
    const GridPoint p = toGrid(receipt.pos);
    for (int view = 0; view < 2; ++view) {
      const int edge = receipt.edges[view];
      EXPECT_EQ(edge, std::min(edge, input.halfedge_.Pair(edge)));
      const GridPoint a = toGrid(input.vertPos_[input.halfedge_.Start(edge)]);
      const GridPoint b = toGrid(input.vertPos_[input.halfedge_.End(edge)]);
      EXPECT_TRUE(onSegment(p, a, b))
          << "event " << event << " point (" << receipt.pos.x << ","
          << receipt.pos.y << "," << receipt.pos.z << ") is not on source edge "
          << edge;
    }
  }
}

// ---------------------------------------------------------------------------
// THE SECOND CLASS - A THREE-PLANE MEET ON MORE THAN ONE TRIANGULATION
// DIAGONAL (`cru-dyadic-second`, 2026-08-13). Where the class above needed two
// coincident faces, this one needs NO coincidence at all: `dyadic.144` is three
// `Cube(2)`s at `[0,2]^3`, `+(0.75,0.25,1)` and `+(0.25,1,0.75)`, and no two of
// its faces share a plane anywhere. All three of its PAIRS resolve at their
// exact truth; only the triple failed.
//
// THE CONFIGURATION, ON THE INPUT. Three planes - one per cube - meet at a
// point, and the quarter grid puts MORE THAN ONE of those three squares'
// triangulation diagonals exactly through it. At `dyadic.144` it is all three:
// `x = 2` (diagonal `y + z = 2`), `z = 1` (`x + y = 3`) and `y = 1`
// (`x + z = 3`) meeting at `(2,1,1)`, so **SIX faces of the input contain that
// one point**. `dyadic.156` and `dyadic.234` split two of the three and read
// FIVE. The ordinary triple point - one split square - reads FOUR, and that is
// what `dyadic.99` reads: it puts the SAME three planes through the SAME
// `(2,1,1)` with the other two diagonals missing by 0.25, and it resolved all
// along. The count is a fact about the INPUT, which is why the fixture below
// reads it rather than a trace, and `> 4` is the class.
//
// THE SIX WAS A GUESS AND THE FIXTURE CORRECTED IT: this comment said "six" for
// all three poses until the check above was run.
//
// WHY IT FAILED. The outside near the point is one octant, so the surface there
// is a corner of three arcs, and at `dyadic.144` they are `{6,18}`, `{18,19}`
// and `{22,28}` - FIVE faces. `SelfTriplePoints` named a point by a sorted face
// TRIPLE and emitted it only when all three of that triple's pairs were
// retained, so it could not express a corner whose arcs span five faces: the
// scan retained two arcs under `{6,18,19}` and the third under `{20,22,28}`,
// neither spelling was complete, and nothing was emitted. The pose failed
// `kSourceEdgeParity` - the spurious half of the same defect, because the graze
// at the point also split cube A's diagonal, whose two sides there are both
// buried.
//
// THE FIX, three parts, each measured to move ZERO poses on its own and one of
// them a REGRESSION alone: (1) the record carries a MASK of the pairs it
// delivers and is deduplicated by (position, pair) rather than by triple;
// (2) where a triple point is emitted its record owns every delivery and every
// split at that position, so the graze stops handing its point to both rays of
// a line the third sheet cuts; (3) a triple point at a retained crossing's
// position is ONE output vertex, through the merge that was already there.
// Whole ledger 1,284 -> 1,287 with nothing lost: `dyadic.144`, `dyadic.156`
// and `dyadic.234`, all at their exact analytic truth.
//
// The screening record, the traces and the arm table are in
// `.claude/lane-reports/cru-dyadic-second-notebook.md`.
// ---------------------------------------------------------------------------

namespace {
/// Is `p` in the CLOSED triangle `f`? Exact on this family: every coordinate is
/// a quarter-integer, so every product below is exact in binary64.
bool InClosedTriangle(const Impl& in, size_t f, const vec3& p) {
  const vec3 a = in.vertPos_[in.halfedge_.Start(3 * f)];
  const vec3 b = in.vertPos_[in.halfedge_.Start(3 * f + 1)];
  const vec3 c = in.vertPos_[in.halfedge_.Start(3 * f + 2)];
  const vec3 n = la::cross(b - a, c - a);
  if (la::dot(n, p - a) != 0.0) return false;
  return la::dot(n, la::cross(b - a, p - a)) >= 0.0 &&
         la::dot(n, la::cross(c - b, p - b)) >= 0.0 &&
         la::dot(n, la::cross(a - c, p - c)) >= 0.0;
}

/// The most faces of `in` that meet at one point which is NOT a source vertex,
/// together with how many distinct PLANES those faces lie in. Candidates are
/// the meets of the mesh's own axis-aligned plane constants, which is every
/// three-plane meet this family can produce.
std::pair<int, int> BusiestNonVertexMeet(const Impl& in) {
  std::vector<double> at[3];
  for (size_t f = 0; f < in.NumTri(); ++f)
    for (const int c : {0, 1, 2})
      if (in.faceNormal_[f][c] != 0.0)
        at[c].push_back(in.vertPos_[in.halfedge_.Start(3 * f)][c]);
  for (const int c : {0, 1, 2}) {
    std::sort(at[c].begin(), at[c].end());
    at[c].erase(std::unique(at[c].begin(), at[c].end()), at[c].end());
  }
  std::pair<int, int> best{0, 0};
  for (const double x : at[0])
    for (const double y : at[1])
      for (const double z : at[2]) {
        const vec3 p(x, y, z);
        bool isVert = false;
        for (size_t v = 0; v < in.NumVert(); ++v)
          if (in.vertPos_[v] == p) isVert = true;
        if (isVert) continue;
        int faces = 0;
        std::vector<vec3> planes;
        for (size_t f = 0; f < in.NumTri(); ++f) {
          if (!InClosedTriangle(in, f, p)) continue;
          ++faces;
          const vec3 key = in.faceNormal_[f] * la::dot(in.faceNormal_[f], p);
          bool seen = false;
          for (const vec3& q : planes) seen = seen || q == key;
          if (!seen) planes.push_back(key);
        }
        if (faces > best.first) best = {faces, static_cast<int>(planes.size())};
      }
  return best;
}
}  // namespace

// THE CLASS ON ITS INPUT SIGNATURE, AND ITS ONE-STEP CONTROL IN THE SAME LOOP.
// `dyadic.99` is `dyadic.144`'s `i`-step neighbour (`at - 45`, which preserves
// `at % 3` so both are three-part), it puts the same three planes through the
// same `(2,1,1)`, and its other two diagonals miss by 0.25.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the six-face meet were not
// what separates them, `dyadic.99` would read 6 as well and the fixture could
// not tell the fixed class from the case that always worked. It reads 4, in
// three planes - one square split, two not.
TEST(DyadicSecond, AThreePlaneMeetOnThreeDiagonalsResolvesAtItsExactTruth) {
  struct Want {
    const char* name;
    int faces;
    double volume;
  };
  for (const Want& w :
       {// THE CONTROL - one split square, the ordinary case.
        Want{"dyadic.99", 4, 16.96875},
        // ALL THREE SPLIT.
        Want{"dyadic.144", 6, 17.59375},
        // TWO OF THREE SPLIT - the same class, one step in.
        Want{"dyadic.156", 5, 17.59375}, Want{"dyadic.234", 5, 19.75}}) {
    const b3pose::Pose* pose = Find(w.name);
    ASSERT_NE(pose, nullptr) << w.name;
    ASSERT_EQ(pose->parts.size(), 3u) << w.name;
    const Impl in = b3pose::PoseInput(*pose);
    // NO COINCIDENCE ANYWHERE - the landed collinear-diagonal fix is
    // inapplicable to this class by construction, in either facing.
    EXPECT_FALSE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame))
        << w.name;
    EXPECT_FALSE(
        manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kEither))
        << w.name;
    const std::pair<int, int> busiest = BusiestNonVertexMeet(in);
    printf("%-12s busiest non-vertex meet: %d faces in %d planes\n", w.name,
           busiest.first, busiest.second);
    EXPECT_EQ(busiest.first, w.faces) << w.name;
    EXPECT_EQ(busiest.second, 3) << w.name;
    // THE CLASS IS `> 4`, AND THE CONTROL IS THE ONLY ROW BELOW IT.
    EXPECT_EQ(busiest.first > 4, std::string(w.name) != "dyadic.99") << w.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << w.name << " " << rec.raisedAt;
    EXPECT_EQ(rec.raisedAt, "") << w.name;
    EXPECT_EQ(rec.volume, w.volume) << w.name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << w.name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << w.name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << w.name;
    EXPECT_EQ(rec.components, rec.truthComponents) << w.name;
  }
}

// `dyadic.144` NEEDS ALL THREE CUBES, which is what makes it material the
// two-part screens could not reach: every one of its three PAIRS publishes its
// exact truth and only the triple failed.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: a failing pair, which would put
// the defect in two-body geometry and make the six-face meet a coincidence.
TEST(DyadicSecond, EveryPairOfTheTriplePoseAlreadyResolved) {
  const b3pose::Pose* pose = Find("dyadic.144");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 3u);
  for (const unsigned mask : {3u, 5u, 6u}) {
    b3pose::Pose sub;
    sub.name = "dyadic.144.sub" + std::to_string(mask);
    for (size_t i = 0; i < 3; ++i)
      if (mask & (1u << i)) sub.parts.push_back(pose->parts[i]);
    const b3pose::PoseRecord rec = b3pose::RunPose(sub);
    EXPECT_TRUE(rec.resolved) << sub.name << " " << rec.raisedAt;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << sub.name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << sub.name;
  }
}

// ---------------------------------------------------------------------------
// THE THIRD CLASS - A SOURCE EDGE CUT TWICE AT ONE POSITION IN OPPOSITE SENSES
// (`cru-dyadic-third`, 2026-08-13). This is the SECOND defect `cru-dyadic-
// second` dissected under `dyadic.246` and could only stand down over, and the
// stand-down it left in `SegmentEndpointDelivery` is deleted with this repair.
//
// THE CONFIGURATION, ON THE INPUT. `dyadic.246` is three `Cube(2)`s at
// `[0,2]^3`, `+(1.25,1,0.25)` and `+(1,0.25,1.25)`. Its three planes `y = 2`,
// `x = 1.25` and `z = 1.25` meet at `(1.25,2,1.25)`, all three squares are
// split by a triangulation diagonal through that point, so SIX faces contain
// it - the class `cru-dyadic-second` closed. What is new is one of those three
// diagonals: `(1.25,1,0.25) -> (1.25,3,2.25)` runs INTO the second cube on one
// side of the point and INTO the third cube on the other, so it is BURIED BOTH
// WAYS there and owes NO cut. The operator charged TWO - one row against each
// of the other two sheets - and their senses are opposite, so they opened and
// closed a piece of the edge of ZERO LENGTH.
//
// WHY NEITHER PARITY ARM SAW IT: two cuts at one place are EVEN. The pose
// failed `kFacePairSegmentParity` on a different count until the arc mask made
// that count even, and then it reached the assembly with a face bag that does
// not close - a DEBUG raise from `polygon_internal.h`'s `edge2halfedge.empty()`
// and an INFINITE LOOP in Release. **THE DEBUG SUITE CANNOT SEE THAT CLASS AND
// THE LEDGER BIT DOES NOT MOVE FOR IT.** The detector is the whole-ledger
// `B3_SWEEP=1` run on a RELEASE build, checked for COMPLETION.
//
// THE REPAIR is REPAIR 4b beside REPAIR 4 in `SegmentEndpointDelivery`: two
// ordinary cuts of one source edge at one position with opposite senses are
// both dropped. MEASURED, whole ledger: **1,287 -> 1,288 of 1,657 with nothing
// lost**, DEBUG+ASSERT and RELEASE byte-identical per shape, and the Release
// sweep completes. Neither half moves a pose alone - deleting the stand-down
// alone moves 0 and the cancellation alone moves 0.
//
// *** THE INPUT SIGNATURE DOES NOT SELECT THE DEFECT, AND THE FIXTURE SAYS SO
// BY NAMING A POSE THAT CARRIES IT AND ALWAYS WORKED. *** `dyadic.144` also
// puts six faces at its meet AND has a diagonal buried both ways there
// (`(2,0,2) -> (2,2,0)` through `(2,1,1)`), and it resolved before this repair.
// So a later lane must not read this fixture as "every pose with a buried
// diagonal at a six-face meet used to fail".
//
// The dump, the arm table and the whole-ledger numbers are in
// `.claude/lane-reports/cru-dyadic-third-notebook.md`.

namespace {
/// Is `p` STRICTLY inside some part of `pose`? Every part of this family is a
/// `Cube(2)` translate, so the part's bounding box IS the solid and a strict
/// box test is exact - the samples below live on the same 1/8 grid.
bool StrictlyInsideSomePart(const b3pose::Pose& pose, const vec3& p) {
  for (const b3pose::PosePart& part : pose.parts) {
    const manifold::Box b = part.shape.BoundingBox();
    if (p.x > b.min.x && p.x < b.max.x && p.y > b.min.y && p.y < b.max.y &&
        p.z > b.min.z && p.z < b.max.z)
      return true;
  }
  return false;
}

/// The halfedge whose two source vertices are `a` and `b` in EITHER order.
int FindEdge(const Impl& in, const vec3& a, const vec3& b) {
  const int f = FindHalfedge(in, a, b);
  return f >= 0 ? f : FindHalfedge(in, b, a);
}
}  // namespace

// WHAT EACH ROW WOULD READ IF THE CLAIM WERE FALSE:
//   * the edge exists and `meet` is its exact midpoint - if the diagonal did
//     not pass through the three-plane meet, `FindEdge` would still find it but
//     the midpoint check would fail, and the class would be something else;
//   * BOTH samples strictly inside a part - if the edge were EXPOSED on one
//     side, that sample would be inside NO part and the edge would owe exactly
//     one cut there, which is what the other two diagonals of `dyadic.246`
//     legitimately have;
//   * `dyadic.144` carries the same signature and its `fixedHere` is false -
//     if the signature DID select the defect, that row could not be written.
// *** KNOWN FAILURE AT LANDING (`cru-claude-landmove`, 2026-10-24), in the
// owner-accepted cross-part tie and triple-point class. *** `dyadic.246`
// (three parts) raises `kFaceBagsCloseIntoCycles` at a six-face meet: a cross-
// part tie or triple point. The assertions are the truth, so a fix of that
// class turns this green.
TEST(DyadicThird, ADiagonalBuriedBothWaysAtASixFaceMeetIsNotCutThere) {
  struct Want {
    const char* name;
    vec3 meet;
    vec3 edgeA;
    vec3 edgeB;
    vec3 sampleLow;
    vec3 sampleHigh;
    double volume;
    bool fixedHere;
  };
  for (const Want& w :
       {// THE POSE THIS REPAIR MOVES. `x = 1.25` is the middle sheet; the
        // low side of its diagonal is inside `[0,2]^3` and the high side is
        // inside `+(1,0.25,1.25)`.
        Want{"dyadic.246", vec3(1.25, 2, 1.25), vec3(1.25, 1, 0.25),
             vec3(1.25, 3, 2.25), vec3(1.25, 1.5, 0.75),
             vec3(1.25, 2.125, 1.375), 19.75, true},
        // SAME SIGNATURE, RESOLVED ALL ALONG - so the signature is a
        // configuration, not a defect.
        Want{"dyadic.144", vec3(2, 1, 1), vec3(2, 0, 2), vec3(2, 2, 0),
             vec3(2, 0.875, 1.125), vec3(2, 1.125, 0.875), 17.59375, false}}) {
    const b3pose::Pose* pose = Find(w.name);
    ASSERT_NE(pose, nullptr) << w.name;
    ASSERT_EQ(pose->parts.size(), 3u) << w.name;
    const Impl in = b3pose::PoseInput(*pose);
    // SIX FACES AT A NON-VERTEX MEET OF THREE PLANES - all three squares
    // split by a diagonal through the point.
    const std::pair<int, int> busiest = BusiestNonVertexMeet(in);
    EXPECT_EQ(busiest.first, 6) << w.name;
    EXPECT_EQ(busiest.second, 3) << w.name;
    // THE DIAGONAL, AND THE MEET IS ITS MIDPOINT.
    const int edge = FindEdge(in, w.edgeA, w.edgeB);
    EXPECT_GE(edge, 0) << w.name;
    EXPECT_EQ((w.edgeA + w.edgeB) * 0.5, w.meet) << w.name;
    // BURIED BOTH WAYS: an exact dyadic sample on each side of the meet, each
    // strictly inside a DIFFERENT part, so no piece of the edge near the meet
    // is on the output and it owes no cut there.
    EXPECT_TRUE(StrictlyInsideSomePart(*pose, w.sampleLow)) << w.name;
    EXPECT_TRUE(StrictlyInsideSomePart(*pose, w.sampleHigh)) << w.name;
    EXPECT_FALSE(StrictlyInsideSomePart(*pose, w.meet)) << w.name;
    // AND THE SAMPLES ARE ON THE EDGE, so they say something about it.
    for (const vec3& s : {w.sampleLow, w.sampleHigh})
      EXPECT_EQ(la::cross(w.edgeB - w.edgeA, s - w.edgeA), vec3(0.0)) << w.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << w.name << " " << rec.raisedAt;
    EXPECT_EQ(rec.raisedAt, "") << w.name;
    EXPECT_EQ(rec.volume, w.volume) << w.name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << w.name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << w.name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << w.name;
    EXPECT_EQ(rec.components, rec.truthComponents) << w.name;
    printf("%-12s busiest=%d faces/%d planes edge=%d fixedHere=%d vol=%.17g\n",
           w.name, busiest.first, busiest.second, edge, w.fixedHere ? 1 : 0,
           rec.volume);
  }
}

// THE TWIN THAT ALREADY RESOLVED MUST NOT MOVE. `dyadic.234` is `(5,1,4)`, the
// j/k swap of `dyadic.246`'s `(5,4,1)` - the same three cubes with two of the
// offsets exchanged - and `cru-dyadic-second`'s arc mask fixed it. It reads
// FIVE faces at its busiest meet against `.246`'s six, which is what makes the
// two a control pair rather than the same case twice.
//
// WHAT IT WOULD READ IF THE CLAIM WERE FALSE: `.234` failing, which would mean
// this repair took back a pose the previous one gained.
TEST(DyadicThird, TheTwinThatAlreadyResolvedStillDoes) {
  const b3pose::Pose* pose = Find("dyadic.234");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 3u);
  const Impl in = b3pose::PoseInput(*pose);
  EXPECT_EQ(BusiestNonVertexMeet(in).first, 5);
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_EQ(rec.volume, 19.75);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// ---------------------------------------------------------------------------
// THE FOURTH CLASS - AN ORDINARY CROSSING WHOSE POINT IS A TRIPLE POINT
// (`cru-dyadic-fourth`, 2026-08-13). The two classes above needed FIVE or SIX
// faces at the meet - two or three of the squares split by a triangulation
// diagonal through it. This one needs FOUR, which is the ORDINARY triple point
// the class above pins as the case that always worked.
//
// THE CONFIGURATION, ON THE INPUT. `dyadic.279` is three `Cube(2)`s at
// `[0,2]^3`, `+(1.5,0.25,1)` and `+(0.25,1,1.5)`, and no two of its faces share
// a plane anywhere. Its three planes `y = 2`, `x = 1.5` and `z = 1.5` meet at
// `(1.5,2,1.5)`; exactly ONE of the three squares is split by a diagonal
// through that point (A's `y = 2` square, by `z = x`), so FOUR faces contain
// it, and that diagonal is a source edge PIERCING the other two sheets there.
//
// WHY IT FAILED. Two mechanisms already existed for a crossing that lands on a
// triple point - the delivery stand-down in `SegmentEndpointDelivery` and the
// output-vertex merge in `AssembleRetainedSurface` - and BOTH were scoped to
// GRAZE rows, while both of their comments stated the rule about the POSITION.
// A row grazes only when the sheet it pierces is ALSO split through the point,
// which is the five- and six-face meet. Here the pierced sheet is not split, so
// the crossing is an ordinary interior pierce: it delivered its two face pairs
// by the ordinary two-face rule on top of the triple record's own arcs, leaving
// `{12,14}` with three points and `{11,14}` - the pair whose common ray is
// BURIED behind the third sheet - with one. The pose failed
// `kFacePairSegmentParity`.
//
// THE REPAIR is the two guards at the scope their own comments state: any
// retained crossing whose own point is at an emitted triple position delivers
// nothing, splits nothing, and shares the triple's output vertex. Its own cut
// is untouched, and on this pose that cut is owed - the diagonal is buried on
// one side of the meet and exposed on the other. MEASURED, whole ledger:
// **1,288 -> 1,300 of 1,657 with nothing lost**, DEBUG+ASSERT and RELEASE
// byte-identical per shape, and the Release sweep completes. Neither half moves
// the pose alone (the merge alone moves 0 of 1,657).
//
// *** THE INPUT SIGNATURE DOES NOT SELECT THE DEFECT, AND THE SECOND ROW BELOW
// SAYS SO. *** `dyadic.99` puts four faces at ITS meet `(2,1,1)` with the meet
// on a source edge in exactly the same way, and it resolved before this repair
// - the difference is whether the crossing there is RETAINED, which is not a
// fact about the input. A later lane must not read this fixture as "every pose
// with a four-face meet on a source edge used to fail".
//
// The dump, the arm table and the whole-ledger numbers are in
// `.claude/lane-reports/cru-dyadic-fourth-notebook.md`.
// ---------------------------------------------------------------------------

namespace {
/// How many faces of `in` contain `p`, and the halfedge that carries `p`
/// STRICTLY between its two vertices (or -1). Exact on this family: every
/// coordinate is a quarter-integer, so every product below is exact.
int FacesAt(const Impl& in, const vec3& p) {
  int faces = 0;
  for (size_t f = 0; f < in.NumTri(); ++f)
    if (InClosedTriangle(in, f, p)) ++faces;
  return faces;
}

int SourceEdgeThrough(const Impl& in, const vec3& p) {
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const vec3& a = in.vertPos_[in.halfedge_.Start(h)];
    const vec3& b = in.vertPos_[in.halfedge_.End(h)];
    if (a == p || b == p) continue;
    if (la::cross(b - a, p - a) != vec3(0.0)) continue;
    if (la::dot(p - a, b - a) > 0.0 && la::dot(p - b, a - b) > 0.0)
      return static_cast<int>(h);
  }
  return -1;
}
}  // namespace

// WHAT EACH ROW WOULD READ IF THE CLAIM WERE FALSE:
//   * FOUR faces at the meet - if the pierced sheet were split there too it
//     would read five or six, the crossing would GRAZE, and the two guards
//     would already have covered it before this repair;
//   * the meet strictly INSIDE a source edge - if it were not, no crossing row
//     would be produced at the position at all and there would be nothing to
//     stand down;
//   * `dyadic.99` carrying both facts with `fixedHere` false - if the signature
//     DID select the defect, that row could not be written.
TEST(DyadicFourth, AnOrdinaryCrossingAtATriplePointResolvesAtItsExactTruth) {
  struct Want {
    const char* name;
    vec3 meet;
    double volume;
    bool fixedHere;
  };
  for (const Want& w : {// THE POSE THIS REPAIR MOVES.
                        Want{"dyadic.279", vec3(1.5, 2, 1.5), 21.09375, true},
                        // SAME SIGNATURE, RESOLVED ALL ALONG.
                        Want{"dyadic.99", vec3(2, 1, 1), 16.96875, false}}) {
    const b3pose::Pose* pose = Find(w.name);
    ASSERT_NE(pose, nullptr) << w.name;
    ASSERT_EQ(pose->parts.size(), 3u) << w.name;
    const Impl in = b3pose::PoseInput(*pose);
    // NO COINCIDENCE ANYWHERE, in either facing.
    EXPECT_FALSE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame))
        << w.name;
    EXPECT_FALSE(
        manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kEither))
        << w.name;
    // FOUR FACES AT THE MEET - ONE split square, the ordinary triple point.
    EXPECT_EQ(FacesAt(in, w.meet), 4) << w.name;
    EXPECT_EQ(BusiestNonVertexMeet(in).first, 4) << w.name;
    // AND THE MEET IS NOT A SOURCE VERTEX but IS strictly inside a source edge,
    // which is what puts a crossing row at the triple point's own position.
    for (size_t v = 0; v < in.NumVert(); ++v)
      EXPECT_NE(in.vertPos_[v], w.meet) << w.name;
    EXPECT_GE(SourceEdgeThrough(in, w.meet), 0) << w.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << w.name << " " << rec.raisedAt;
    EXPECT_EQ(rec.raisedAt, "") << w.name;
    EXPECT_EQ(rec.volume, w.volume) << w.name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << w.name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << w.name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << w.name;
    EXPECT_EQ(rec.components, rec.truthComponents) << w.name;
    printf(
        "%-12s faces at meet: %d, source edge through it: %d, fixedHere=%d\n",
        w.name, FacesAt(in, w.meet), SourceEdgeThrough(in, w.meet),
        w.fixedHere ? 1 : 0);
  }
}

// THE THREE POSES THE EARLIER CLASSES GAINED MUST NOT MOVE. They are the ones
// whose crossings at a triple point DO graze, so they are the cases the two
// guards already covered - and this repair widens exactly those guards.
//
// WHAT IT WOULD READ IF THE CLAIM WERE FALSE: any of them failing, which would
// mean the widening took back a pose an earlier repair gained.
// *** KNOWN FAILURE AT LANDING (`cru-claude-landmove`, 2026-10-24), in the
// owner-accepted cross-part tie and triple-point class. *** `dyadic.246`
// (three parts) raises `kFaceBagsCloseIntoCycles`; it resolved before the per-
// part move. It resolves under 8 exact isometries and a nudge, so the frame
// decides: a cross-part tie or triple point. The assertions are the truth, so
// a fix of that class turns this green.
TEST(DyadicFourth, TheGrazingCousinsStillResolve) {
  for (const char* name : {"dyadic.144", "dyadic.234", "dyadic.246"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_GT(BusiestNonVertexMeet(b3pose::PoseInput(*pose)).first, 4) << name;
  }
}

// ---------------------------------------------------------------------------
// THE FIFTH CLASS - A MUTUAL-OVERHANG ANTI-PARALLEL CONTACT, i.e. TWO BLOCKS
// BUTTED FACE TO FACE AND NOT ALIGNED (`cru-dyadic-fifth`, 2026-08-13).
// **PINNED AS IT BEHAVES, WHICH IS FAILING.**
//
// WHY IT IS HERE AT ALL. The committed families cannot express this class as a
// two-part pose, so it had never been graded on its own: `DyadicPoses` DROPS a
// pose whose parts do not overlap (`TruthSolid(pose).Volume() >= sum - 1e-9`),
// and the contact family's only anti-facing member, `cop.flip.out`, is the
// FULL-face glue. The class reaches the ledger only as a sub-configuration of a
// three-part pose - `dyadic.369`, `.384` and `.399`, the three survivors of the
// `(8,j,4)` row, whose `i = 8` puts an offset of exactly 2 between parts.
//
// THE CONFIGURATION, ON THE INPUT. Two `Cube(2)`s whose faces meet in one
// plane, facing EACH OTHER (a TOUCH, zero intersection volume), whose two
// square footprints OVERLAP WITHOUT EITHER CONTAINING THE OTHER. The truth is
// the fused union: volume 16, ONE component, genus 0.
//
// WHY IT FAILS, dissected. `FindCoplanarFusion` is stated at WHOLE-FACE
// granularity - "a FACE is fused when all three of its halfedges are covered" -
// so where the two footprints cross, each face keeps a remainder, nothing is
// covered and NOTHING FUSES. `FusedChordRow` then declines every chord bounding
// the contact rectangle, because both of its arms require a whole face to have
// fused, and each face-pair segment along that rectangle arrives with ONE end
// instead of two. The pose fails `kFacePairSegmentParity`.
//
// WHAT SEPARATES IT FROM THE ANTI-PARALLEL CONTACTS THAT ALREADY WORK, and the
// controls below are exactly those: the FULL-face touch (`cop.flip.out`, and
// the `+(2,0,0)` row here), the 1D and 0D touches, and the NESTED partial
// contact where one footprint is strictly inside the other
// (`RemoveOverlaps3.TwoBoxesFaceToFaceWithAnOverhang`, `strip`, `stack.inside`)
// - in every one of those at least one face IS covered whole. Here neither is.
//
// **CLOSED 2026-08-14, IN TWO STEPS, AND THE SECOND ONE IS WHY IT TOOK TWO.**
// `cru-overhang-tile` fixed the RETENTION half - the chords bounding the
// contact are retained now, by `ChordHandsOverAcrossTheRim` in
// `src/boolean_result.cpp`, and this pose's face-pair and source-edge lists
// both come out even. What it stopped at then was `kCoincidentContactRemoved`:
// the two contacting faces are BOTH still emitted, which at a mutual overhang
// is the CORRECT answer for the faces and is not a doubled sheet.
// `cru-receipt-truth` scoped the fuse's stood-down list to a contact it could
// not CERTIFY removed, and this pose reaches its target.
//
// WHY THE RECEIPT SCOPE WAS REFUSED THE FIRST TIME AND LANDS NOW.
// `cru-dyadic-fifth`'s version of it scoped the receipt away wherever the
// contact's boundary carried a retained chord, and `cru-overhang-tile` measured
// what that does at the TANGENCY variant (`pair.opposite` in
// `b3_notch_dissect_test`, two `Cube(2)`s at `+(2,1,1)`, where the contact
// rectangle's corner lands exactly on the partner's triangulation diagonal): a
// caught `kFacePairSegmentParity` became `Vec out of range` in `Face2Tri` under
// DEBUG and a SEGFAULT in Release. THAT READING STILL STANDS, and it is why the
// scope landed as TWO terms rather than one: the second term keeps the receipt
// wherever a contact face's own edge carries a retained crossing, which is
// exactly the tangency's signature, so `dyadic.86` and `cop.butt.diag.x`/`.y`
// are still reported and neither crash is reachable. Dropping that term gains
// three more shapes and costs the rotation invariance of the tangency - the
// measurement is at `FindCoplanarFusion`'s tail in `src/boolean_result.cpp`.
//
// THE TARGET, NOW MET: `resolved`, volume 16, symmetric difference 0, genus 0,
// ONE component.
namespace {
b3pose::Pose TwoTouchingCubes(const char* name, vec3 offset) {
  const manifold::Manifold cube = manifold::Manifold::Cube(vec3(2.0));
  return b3pose::Pose{name,
                      {b3pose::PosePart{cube, false},
                       b3pose::PosePart{cube.Translate(offset), false}}};
}

// Do the two boxes' extents on axis `c` overlap in positive length with
// NEITHER containing the other? That is the mutual overhang, read off the
// input's own bounding boxes rather than off a trace.
bool MutualOverhangOn(const manifold::Box& a, const manifold::Box& b, int c) {
  const bool overlaps = a.min[c] < b.max[c] && b.min[c] < a.max[c];
  const bool aInB = b.min[c] <= a.min[c] && a.max[c] <= b.max[c];
  const bool bInA = a.min[c] <= b.min[c] && b.max[c] <= a.max[c];
  return overlaps && !aInB && !bInA;
}
}  // namespace

// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: the structural block below
// states the mutual overhang on the INPUT rather than asserting it about a
// trace, so a pose that stopped being one would red there rather than on the
// answer. The class it names used to be the OPEN one and is now the CLOSED
// one; the three touches with no mutual overhang, in the test below, resolved
// throughout and are what keeps "a touch" from reading as the discriminator.
TEST(DyadicFifth, AMutualOverhangTouchResolvesAtItsTruth) {
  const b3pose::Pose pose =
      TwoTouchingCubes("touch.overhang", vec3(2, 0.25, 1));
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_TRUE(in.IsManifold());
  ASSERT_TRUE(in.Is2Manifold());
  EXPECT_EQ(in.NumTri(), 24u);

  // THE CONTACT IS ANTI-PARALLEL AND THE PARTS DO NOT OVERLAP AT ALL.
  EXPECT_TRUE(
      manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite));
  EXPECT_FALSE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame));
  const manifold::Box a = pose.parts[0].shape.BoundingBox();
  const manifold::Box b = pose.parts[1].shape.BoundingBox();
  EXPECT_EQ(a.max.x, b.min.x) << "the two blocks meet in the plane x = 2";
  // THE MUTUAL OVERHANG, WHICH IS THE WHOLE CLASS: on BOTH axes of the contact
  // plane the two faces overlap and neither contains the other, so neither is
  // covered and the fuse has nothing to fuse.
  EXPECT_TRUE(MutualOverhangOn(a, b, 1));
  EXPECT_TRUE(MutualOverhangOn(a, b, 2));

  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  ASSERT_EQ(rec.truthVolume, 16.0) << "a touch removes no volume";
  ASSERT_EQ(rec.truthComponents, 1)
      << "2D contact fuses; the truth is one body";
  // THE TARGET, REACHED 2026-08-14. There is no `#if` here any more and that
  // is the point of a closed class: an assert build raises nothing, a release
  // build publishes the same solid, and one set of rows grades both. The
  // fixture used to fork on the macro because a raised pose has no solid to
  // read (preamble 8.84's shape).
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_TRUE(rec.raisedAt.empty()) << rec.raisedAt;
  EXPECT_EQ(rec.volume, 16.0);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.components, 1) << "the 2D contact fuses into one body";
}

// THE THREE ANTI-PARALLEL TOUCHES THAT ALREADY RESOLVE, in one loop with the
// failing one above, so a reader cannot take "a touch" for the defect. Every
// field here is measured, not predicted.
TEST(DyadicFifth, TheTouchesWithNoMutualOverhangResolve) {
  struct Want {
    const char* name;
    vec3 offset;
    double volume;
    int genus;
    int components;
  };
  const Want wants[] = {
      // The whole face, vertex for vertex - `cop.flip.out`'s shape.
      {"touch.full", vec3(2, 0, 0), 16.0, 0, 1},
      // 1D contact: the two blocks share only an edge, so the union is two
      // bodies and nothing is removed.
      {"touch.edge", vec3(2, 2, 0), 16.0, -1, 2},
      // 0D-ish contact: an edge of one lies on a face of the other only at a
      // rim, again with nothing of positive area shared.
      {"touch.rim", vec3(2, 0.25, 2), 16.0, -1, 2},
  };
  for (const Want& want : wants) {
    const b3pose::Pose pose = TwoTouchingCubes(want.name, want.offset);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    EXPECT_TRUE(rec.resolved) << want.name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, want.volume) << want.name;
    EXPECT_EQ(rec.truthVolume, want.volume) << want.name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << want.name;
    EXPECT_EQ(rec.genus, want.genus) << want.name;
    EXPECT_EQ(rec.components, want.components) << want.name;
    EXPECT_EQ(rec.components, rec.truthComponents) << want.name;
  }
}

// AND THE COMMITTED POSE, WHOSE PAIRS ARE ALL RIGHT AND WHICH RESOLVES AS A
// TRIPLE. `dyadic.369` is `(i,j,k) = (8,1,4)`: three `Cube(2)`s at `[0,2]^3`,
// `+(2,0.25,1)` and `+(0.25,1,2)`. Parts 1-2 and 1-3 only TOUCH - each of them
// is the class above - and the ONLY genuine overlap is between parts 2 and 3,
// worth 0.3125. Each pair resolves through the one-pass operator; the triple
// has three parts, so it takes the join route (`JoinParts`), each cube
// resolved alone and upstream's booleans composing them.
TEST(DyadicFifth, TheCommittedPoseResolvesAsAWholeTriple) {
  const b3pose::Pose* pose = Find("dyadic.369");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 3u);
  const auto sub = [&pose](const char* name, int i, int j) {
    return b3pose::Pose{name, {pose->parts[i], pose->parts[j]}};
  };
  const b3pose::PoseRecord p12 = b3pose::RunPose(sub("dyadic.369.p12", 0, 1));
  const b3pose::PoseRecord p13 = b3pose::RunPose(sub("dyadic.369.p13", 0, 2));
  const b3pose::PoseRecord p23 = b3pose::RunPose(sub("dyadic.369.p23", 1, 2));
  // The two TOUCHING pairs were the open class and are now closed.
  EXPECT_EQ(p12.truthVolume, 16.0);
  EXPECT_EQ(p13.truthVolume, 16.0);
  EXPECT_TRUE(p12.resolved) << p12.raisedAt;
  EXPECT_TRUE(p13.resolved) << p13.raisedAt;
  EXPECT_EQ(p12.volume, 16.0);
  EXPECT_EQ(p13.volume, 16.0);
  EXPECT_EQ(p12.symmetricDifference, 0.0);
  EXPECT_EQ(p13.symmetricDifference, 0.0);
  // The one pair that genuinely OVERLAPS is right, and has been all along.
  EXPECT_TRUE(p23.resolved) << p23.raisedAt;
  EXPECT_EQ(p23.volume, 15.6875);
  EXPECT_EQ(p23.symmetricDifference, 0.0);
  // And the pose itself, at its exact truth, valid on the raw output.
  Impl published;
  const b3pose::PoseRecord all = b3pose::RunPose(*pose, nullptr, &published);
  EXPECT_TRUE(all.resolved) << all.raisedAt;
  EXPECT_TRUE(published.IsManifold());
  EXPECT_TRUE(published.Is2Manifold());
  EXPECT_EQ(all.truthVolume, 23.6875);
  EXPECT_EQ(all.symmetricDifference, 0.0);
  EXPECT_EQ(all.components, all.truthComponents);
  EXPECT_EQ(all.genus, all.truthGenus);
}

// THE CREASE THROUGH A TRIPLE POINT, AND WHY THE STAND-DOWN DOES NOT ASK ABOUT
// IT (`cru-gate-repair`, 2026-08-14, answering `cru-codex-gate1`'s refutation
// of `79a628eb`).
//
// That commit stood a retained crossing down whenever its own point was at an
// emitted triple point, on the POSITION alone, and the review was right that
// the position cannot say whether the crossing has anything to do with the
// corner. The stand-down now also asks that the PIERCED sheet is one of the
// sheets meeting there and that the source edge runs on at least one of the
// others - so the row's own pair-segment passes through the corner.
//
// *** IT DOES NOT ASK ABOUT THE SOURCE EDGE'S OTHER FACE, AND THESE TWO POSES
// ARE WHY. *** The obvious tighter rule - every face the row names is a sheet
// that meets here - is FALSE on committed input. At `dyadic.258` the row's
// source edge is the CREASE between two faces, one of which meets at the
// corner and one of which does not:
//
//     row  he=41  faces 13 and 8   pierced 7, and a second row pierced 15
//     the recorded triples at that position name faces  7, 8, 15
//
// Face 13 is a FOURTH sheet through the same point that no recorded triple
// names, so the tighter rule leaves both rows standing and the pose goes back
// to failing `kFacePairSegmentParity`. MEASURED, whole ledger, DEBUG+ASSERT:
// the tighter rule reads 1,314 ok of 1,770 against 1,316, and the two it loses
// are exactly these. `dyadic.264` is the same configuration.
//
// GREEN BEFORE AND AFTER THE REPAIR, AND SAID OUT LOUD RATHER THAN DRESSED UP:
// the repair is byte-identical per shape over all 1,770 poses in both builds,
// so no test of it can be red-then-green. This one is red under the REJECTED
// tightening, which is the thing a later reader is most likely to try.
// *** KNOWN FAILURE AT LANDING (`cru-claude-landmove`, 2026-10-24), in the
// owner-accepted cross-part tie and triple-point class. *** `dyadic.258` and
// `dyadic.264` (three parts each) raise `kFaceBagsCloseIntoCycles`: a three-
// part triple point. The assertions are the truth, so a fix of that class
// turns this green.
TEST(GateRepair, ACreaseThroughATriplePointDoesNotKeepItsRowStanding) {
  for (const char* name : {"dyadic.258", "dyadic.264"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    ASSERT_EQ(pose->parts.size(), 3u) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_FALSE(rec.Raised()) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << name;
    EXPECT_EQ(rec.components, rec.truthComponents) << name;
  }
  // THE TWO TRUTHS BY VALUE, so a later change cannot satisfy this with a
  // different solid: both poses are three `Cube(2)`s, and the volumes are the
  // ones `test/b3_pose_ledger.txt` carries.
  EXPECT_EQ(b3pose::RunPose(*Find("dyadic.258")).truthVolume, 19.96875);
  EXPECT_EQ(b3pose::RunPose(*Find("dyadic.264")).truthVolume, 20.390625);
}

// ---------------------------------------------------------------------------
// THE FIRST COMMITTED INPUT THAT REACHES `FindCoincidentCuts`' DECLARED
// `cuts >= 2` GAP (`cru-monotone-probe`, 2026-08-14).
//
// WHAT THE GAP IS, in that function's own words at the `if (cuts != 1)` line:
// "TWO CUTS SPLIT THE CHORD INTO THREE PIECES and the ends of the middle one
// are not this rule's to name. Left alone, which is today's answer." Nothing
// in the 1,770-pose ledger reaches it - measured, over every in-plane row that
// reaches the second-end block in `AppendRowDelivery`, the MAXIMUM number of
// ordinary pierces strictly inside an admitted clip is ONE, on eight rows, all
// `cop.stair.*`. So the arm has never been graded on an input.
//
// THE SHAPE. Plate A `[0,16]^2 x [0,4]`, top face in `z = 4`, its top square
// triangulated across `y = 16 - x`. Plate B `[12,40] x [2,18] x [4,10]`,
// bottom face in `z = 4`. The two footprints OVERHANG each other, so neither
// coplanar face is covered and nothing fuses - the contact is admitted by
// `CoplanarContactFace` at a convex rim. The source edge under test is B's
// bottom rim at `x = 12`; its clip against A's upper top triangle runs from
// `y = 4` (the diagonal, which does NOT leave the sheet) to `y = 16` (A's own
// rim, which does). The intruding part crosses that clip at `y = 8, 10, 14`.
//
// WHY THE INTRUDER IS TWO PLUS BOXES OF ONE PART rather than two parts: it
// gives THREE crossings - an odd number, so the outside winding differs at the
// two ends of the clip - with one solid instead of two.
//
// WHY THE THIRD BOX IS OFF-CENTRE IN BOTH `x` AND `z`. Nineteen earlier
// candidates put the intruder symmetric about the crossing point, which puts
// that point on the intruder wall's own triangulation DIAGONAL - so the
// crossing came back a GRAZE and not an ordinary pierce, and the scan this
// fixture exists to reach never saw it.
//
// IT IS ENV-GATED AND WIRED INTO NO SUITE. It FAILS - `kSourceEdgeParity` on
// the source edge above, with and without `52a9fe81`'s second-end term - so it
// is a recorded witness for the gap, not a ratchet. Run it with
// `B3_MONO_CAND=1`.
// ---------------------------------------------------------------------------
namespace {
using b3pose::BoxPose;
using b3pose::BoxU;

/// `cuts` is how many times the intruding part crosses the clip: 3 (one part,
/// two boxes), 2 (two parts, so the near end reads a winding of two), or 0 for
/// the CONTROL, which is the same contact with nothing crossing it and which
/// resolves at its exact truth.
BoxPose MonoGapPose(const char* name, int cuts, bool mirror) {
  BoxPose p;
  p.name = name;
  std::vector<std::vector<b3pose::BoxQ>> parts = {{BoxU(0, 0, 0, 16, 16, 4)},
                                                  {BoxU(12, 2, 4, 40, 18, 10)}};
  if (cuts == 3) {
    parts.push_back({BoxU(6, 1, 2, 14, 8, 6), BoxU(6, 10, 2, 14, 14, 6)});
  } else if (cuts == 2) {
    parts.push_back({BoxU(6, 1, 2, 14, 8, 6)});
    parts.push_back({BoxU(5, 3, 1, 13, 12, 5)});
  }
  for (std::vector<b3pose::BoxQ>& part : parts) {
    // The y mirror, because which end of a clip the crossing list names is
    // `Halfedges::IsForward` and nothing in the pose controls it.
    if (mirror)
      for (b3pose::BoxQ& b : part) {
        const int lo = b.lo[1];
        b.lo[1] = 20 * b3pose::kAdvQ - b.hi[1];
        b.hi[1] = 20 * b3pose::kAdvQ - lo;
      }
    p.parts.push_back({part, {}});
  }
  return p;
}
}  // namespace

TEST(DyadicFirst, TheInterveningCutGapHasAnInput) {
  if (getenv("B3_MONO_CAND") == nullptr) GTEST_SKIP();
  std::vector<BoxPose> cands;
  for (const bool mir : {false, true}) {
    const std::string s = mir ? ".m" : ".p";
    cands.push_back(MonoGapPose(("mono3.ctl" + s).c_str(), 0, mir));
    cands.push_back(MonoGapPose(("mono3.two" + s).c_str(), 2, mir));
    cands.push_back(MonoGapPose(("mono3.three" + s).c_str(), 3, mir));
  }
  for (const BoxPose& boxes : cands) {
    const b3pose::Pose pose = b3pose::PoseFromBoxes(boxes);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf("CANDROW %s res=%d vol=%.17g truth=%.17g sym=%.17g raise=[%s]\n",
           boxes.name.c_str(), rec.resolved ? 1 : 0, rec.volume,
           rec.truthVolume, rec.symmetricDifference, rec.raisedAt.c_str());
  }
}

// ---------------------------------------------------------------------------
// THE SIXTH CLASS - A BURIED SOURCE VERTEX HAS NO OUTPUT SLOT, AND `vP2R` AT
// ONE IS NOT "NONE" BUT THE NEXT VERTEX'S (`cru-dyadic-sixth`, 2026-08-14).
//
// THE SHAPE, on the two-cube grid the family already generates. `dyadic.86` is
// `(i,j,k) = (1,8,1)`: `Cube(2)` at `[0,2]^3` and the same cube at
// `+(0.25,2,0.25)`. `j = 8` puts the offset at `0.25 * 8 = 2`, EXACTLY the
// cube's edge, so the two parts only TOUCH, anti-parallel, on `y = 2`, and the
// contact rectangle is `[0.25,2] x [0.25,2]` in `(x,z)`. The lower cube's top
// square is split by the diagonal `x = z` - and `(0.25, 0.25)`, the upper
// cube's own bottom corner, is ON it. THAT is the tangency, and on this grid it
// is exactly `i == k` or `i + k == 8` (the two coincident faces carry
// perpendicular diagonals, so one condition is each face's).
//
// THE CONTROL IS ONE QUARTER-STEP AWAY. `dyadic.131` is `(2,8,1)`, the same
// touch with the contact rectangle `[0.5,2] x [0.25,2]`, whose corner
// `(0.5,0.25)` is NOT on `x = z`. It resolved before this repair and still
// does, so the pair differs by the tangency and by nothing else.
//
// WHAT WAS WRONG. That corner vertex lies ON the lower cube's surface, so its
// `i03` is 0 - BURIED, contributing no output vertex. The in-plane chords
// leaving it are `rowVert`-named at it, and `AssembleRetainedSurface` gave them
// that vertex's output slot as `vP2R[rowVert]`. `vP2R` is an EXCLUSIVE SCAN of
// `|i03|`, so at a buried vertex it reads back the NEXT INCLUDED VERTEX'S slot
// - here the corner two units above, at `(0.25,4,0.25)`. The upper cube's two
// wall triangles at that corner came out `3->6, 3->3, 6->3` and
// `3->3, 10->21, 21->3, 3->10`: a piece from an output vertex to ITSELF.
//
// WHY THE TEST BELOW ASKS FOR THE COMPONENT COUNT. Before the repair this pose
// published `vol = 16` with `sym = 0` and FAILED, because the two blocks came
// back UNCHANGED - two components, genus -1, the doubled sheet on `y = 2` still
// there. A volume assertion alone cannot see that (`8.82`), which is why the
// row the sweep prints carries `genus` and `comp` and why this test reads them.
TEST(DyadicSixth, ATangentTouchWeldsInsteadOfPublishingTwoBlocks) {
  const struct {
    const char* name;
    int truthComponents;
  } kCases[] = {{"dyadic.86", 1}, {"dyadic.131", 1}};
  for (const auto& c : kCases) {
    const b3pose::Pose* pose = Find(c.name);
    ASSERT_NE(pose, nullptr) << c.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << c.name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, 16.0) << c.name;
    EXPECT_EQ(rec.volume, rec.truthVolume) << c.name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << c.name;
    EXPECT_EQ(rec.components, c.truthComponents) << c.name;
    EXPECT_EQ(rec.genus, 0) << c.name;
  }
}

// AND THE TANGENCY IS A RULE ON THE GRID RATHER THAN THESE TWO POSES. Over the
// `j = 8` touch plane at `k = 3`, every `i` from 1 to 7 is the same two blocks
// butted on `y = 2` with a mutual overhang; the only thing that changes is
// where the contact rectangle's corner falls relative to the two diagonals.
// Before this repair `i == k` and `i + k == 8` failed and the rest resolved.
// The row is here so that a later change cannot fix the two poses above while
// leaving their family behind - and `i = 2` and `i = 4` are in it as the
// controls that passed all along.
TEST(DyadicSixth, TheWholeTouchRowResolvesAtItsTruth) {
  for (int i = 1; i <= 7; ++i) {
    const std::string name = "dyadic." + std::to_string(45 * i + 5 * 8 + 3);
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
    EXPECT_EQ(rec.components, 1) << name;
  }
}

// ---------------------------------------------------------------------------
// THE SEVENTH SCREEN, AS A RATCHET (`cru-dyadic-seventh`, 2026-08-14).
//
// With the sixth class's tangency closed, EVERY remaining dyadic failure
// carries a coincident plane pair between two of its parts - a component of a
// pairwise offset exactly `0` (SAME-FACING, a genuine overlap) or exactly `2`
// (ANTI-FACING, a touch). Read off the grid: parts 1 and 2 coincide iff a
// component of `(i,j,k)` is 0 or 8; parts 1 and 3 iff a component of `(j,k,i)`
// is, which is the same condition; parts 2 and 3 iff `i == j`, `j == k` or
// `k == i`. In the three-part block with every index in `1..7` - where the
// only coincidence available is between parts 2 and 3 - the family fails
// EXACTLY when one of those three equalities holds, 40 of 40 with it and 0 of
// 30 without.
//
// SO THE COMPLEMENT IS THE RATCHET, and it is the half that must never
// regress: a two-part pose with every index in `1..7` has no coincident plane
// pair anywhere, and all 126 of them resolve at their exact truth. A change
// that gains coincident poses by disturbing general position reds HERE rather
// than in a total.
//
// IT IS A LOOP OVER THE GRID RULE, NOT A LIST OF POSES, so a pose added to the
// family joins it automatically, and the count is stated so a filter that
// emptied the loop reds rather than passing vacuously.
//
// The defect the screen found - the same-facing coincidence whose chord the
// `+z` crossing count loses, witness `dyadic.47` against its `x`/`z`-swapped
// twin `dyadic.91` - is CLOSED (`cru-step-authority`, 2026-08-14) and the arm
// that closes it is written up beside the fused-chord arm in
// `src/boolean_result.cpp`. The dissections are
// `.claude/lane-reports/cru-dyadic-seventh-notebook.md` and
// `cru-step-authority-notebook.md`.
// ---------------------------------------------------------------------------
TEST(DyadicSeventh, EveryTwoPartPoseInGeneralPositionResolvesAtItsTruth) {
  int checked = 0;
  for (int i = 1; i <= 7; ++i)
    for (int j = 1; j <= 7; ++j)
      for (int k = 1; k <= 4; ++k) {
        const int at = 45 * i + 5 * j + k;
        if (at % 3 == 0) continue;  // the three-part poses have their own rule
        const std::string name = "dyadic." + std::to_string(at);
        const b3pose::Pose* pose = Find(name);
        ASSERT_NE(pose, nullptr) << name;
        ASSERT_EQ(pose->parts.size(), 2u) << name;
        const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
        EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
        EXPECT_EQ(rec.volume, rec.truthVolume) << name;
        EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
        EXPECT_EQ(rec.components, 1) << name;
        ++checked;
      }
  EXPECT_EQ(checked, 126);
}

// AND THE TWIN THAT FOUND IT, PINNED AS THE PAIR IT IS. `dyadic.47` is
// `(1,0,2)` and `dyadic.91` is `(2,0,1)` - the SAME SOLID with `x` and `z`
// exchanged, which is why their truth volumes agree to the last bit. The twin
// resolved at that truth while the witness failed `kFacePairSegmentParity` and
// published both blocks unchanged; both resolve now. Under
// [[equivariance-is-of-the-solid-not-the-mesh]] a coordinate swap may change
// the tiling and the tie winner - it may NOT turn `res=1` into `res=0`, so the
// pair is a TOTALITY failure rather than an equivariance one.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the swap did not carry one
// pose onto the other the two truth volumes would differ, and that equality is
// asserted here rather than assumed.
//
// **THE DEFECT IS CLOSED AND THIS TEST HAS TAKEN THE WITNESS'S VERDICT**
// (`cru-step-authority`, 2026-08-14), exactly as the paragraph that used to
// stand here said it would - `TheScreenIsPinnedByAssertionName` no longer
// carries `dyadic.47`, and one fact still has one owner. Both halves of the
// twin now resolve at the same truth, which is what the pair was written to
// demand: a coordinate swap may change the tiling and the tie winner, it may
// not change WHETHER the operator answers.
TEST(DyadicSeventh, TheWitnessAndItsSwappedTwinAreOneSolid) {
  const b3pose::Pose* witness = Find("dyadic.47");
  const b3pose::Pose* twin = Find("dyadic.91");
  ASSERT_NE(witness, nullptr);
  ASSERT_NE(twin, nullptr);
  EXPECT_EQ(witness->parts[1].shape.BoundingBox().min, vec3(0.25, 0.0, 0.5));
  EXPECT_EQ(twin->parts[1].shape.BoundingBox().min, vec3(0.5, 0.0, 0.25));

  const b3pose::PoseRecord w = b3pose::RunPose(*witness);
  const b3pose::PoseRecord t = b3pose::RunPose(*twin);
  EXPECT_EQ(w.truthVolume, t.truthVolume) << "the swap is an isometry";
  for (const b3pose::PoseRecord* rec : {&w, &t}) {
    EXPECT_TRUE(rec->resolved) << rec->raisedAt;
    EXPECT_EQ(rec->volume, rec->truthVolume);
    EXPECT_EQ(rec->symmetricDifference, 0.0);
    EXPECT_EQ(rec->components, 1);
  }
  EXPECT_EQ(w.truthVolume, 10.75);
}

// ============================================================================
// A TIE BETWEEN TWO PIECES OF ONE CONNECTED PART, WHICH THE ONE-MESH MOVE
// CANNOT SEPARATE AND ITS VERTEX ORDER DECIDES.
//
// The part is ONE closed component: the prism `z in [0,1]` over an IMMERSED
// polygon - a width-1 strip that turns three corners and lays its free end
// back over its own start. 10 polygon vertices, an 8-triangle cap whose every
// triangle is positively oriented, 20 vertices and 36 triangles in all. Over
// `[1,2] x [0.5,2]` the cap covers itself twice, so:
//   K1 within one part - top cap triangles T7/T8 and T1/T2 are coplanar
//      (`z = 1`) and same-facing and overlap;
//   K3 within one part - the top edges over `x = 1` (V3-V4) and `y = 2`
//      (V8-V9) meet at `(1, 2, 1)`, in their common plane.
//
// WHY THE MOVE KEEPS BOTH. `Moved::Self` gives a part one scale and one
// shift, and each vertex moves along its own `Displacements`. Every
// polygon corner is a right angle, so every displacement is `(+-1, +-1, +-1)`:
// `d.z = +1` on every top vertex, `d.x = -1` on both ends of V3-V4 and
// `d.y = +1` on both ends of V8-V9. So both ties survive the move EXACTLY.
// That holds on the moved bits, compared in the operator's own build and in
// exact rationals test-side. This test checks the premise it can see from
// here: one part, and both ties in the input.
//
// WHAT DECIDES THEM. Where the move leaves two compared values moved by
// exactly the same amount, `Shadows` reads the move's vertex order: the
// lowest-ranked vertex (position order) whose weight in the comparison is
// nonzero decides it (`Moved::Self`, boolean3.cpp). In this frame the tie that
// matters is `Kernel11`'s height comparison: switching off only that site's
// third rung in a scratch build brings back `kFacePairSegmentParity`.
//
// TRUTH: the cap's union has area 16, so the solid's volume is 16, genus 1 (a
// ring around the hole `[2,4] x [2,3]`). Cross-part tie order is a separate
// known failure and does not reach this pose (one part).
namespace {
manifold::Manifold StripPrism(const std::vector<manifold::vec2>& poly) {
  const int n = static_cast<int>(poly.size());
  const std::vector<std::array<int, 3>> cap = {{0, 1, 8}, {0, 8, 9}, {1, 2, 8},
                                               {8, 2, 7}, {7, 2, 3}, {7, 3, 6},
                                               {6, 3, 4}, {6, 4, 5}};
  manifold::MeshGL64 mesh;
  mesh.numProp = 3;
  for (const double z : {0.0, 1.0})  // bottom 0..n-1, top n..2n-1
    for (const manifold::vec2& p : poly)
      for (const double c : {p.x, p.y, z}) mesh.vertProperties.push_back(c);
  const auto tri = [&](int a, int b, int c) {
    for (const int v : {a, b, c}) mesh.triVerts.push_back(v);
  };
  for (const auto& t : cap) {
    tri(n + t[0], n + t[1], n + t[2]);  // top, normal +z
    tri(t[0], t[2], t[1]);              // bottom, normal -z
  }
  for (int i = 0; i < n; ++i) {
    const int j = (i + 1) % n;
    tri(i, j, n + j);
    tri(i, n + j, n + i);
  }
  return manifold::Manifold(mesh);
}
}  // namespace

TEST(MoveOrderFixture, ATieInsideOnePartIsDecidedByTheVertexOrder) {
  const std::vector<manifold::vec2> poly = {{0, 0},   {5, 0},   {5, 4}, {1, 4},
                                            {1, 0.5}, {2, 0.5}, {2, 3}, {4, 3},
                                            {4, 2},   {0, 2}};
  const manifold::Manifold part = StripPrism(poly);
  ASSERT_EQ(part.Status(), manifold::Manifold::Error::NoError);
  ASSERT_EQ(part.NumTri(), 36u);

  // THE PREMISE. One part, so every vertex takes one scale and one shift.
  const Impl in(part.GetMeshGL64());
  EXPECT_EQ(manifold::SelfMoveParts(in).count, 1);
  // K1 in the input: the top point `(1.5, 1)` is strictly inside TWO of the
  // cap's triangles. Exact: dyadic coordinates, degree-2 orientations.
  const std::vector<std::array<int, 3>> cap = {{0, 1, 8}, {0, 8, 9}, {1, 2, 8},
                                               {8, 2, 7}, {7, 2, 3}, {7, 3, 6},
                                               {6, 3, 4}, {6, 4, 5}};
  const manifold::vec2 q(1.5, 1.0);
  const auto orient = [](manifold::vec2 a, manifold::vec2 b, manifold::vec2 c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
  };
  int covering = 0;
  for (const auto& t : cap)
    if (orient(poly[t[0]], poly[t[1]], q) > 0 &&
        orient(poly[t[1]], poly[t[2]], q) > 0 &&
        orient(poly[t[2]], poly[t[0]], q) > 0)
      ++covering;
  EXPECT_EQ(covering, 2);
  // K3 in the input: V3-V4 runs along `x = 1` over `y in [0.5, 4]` and V8-V9
  // along `y = 2` over `x in [0, 4]`, so they cross at `(1, 2)`, inside both.
  EXPECT_EQ(poly[3].x, 1.0);
  EXPECT_EQ(poly[4].x, 1.0);
  EXPECT_EQ(poly[8].y, 2.0);
  EXPECT_EQ(poly[9].y, 2.0);

  // The truth: the union of four convex prisms that tile the cap's image.
  const auto prism = [](std::vector<manifold::vec2> p4) {
    std::vector<manifold::vec3> pts;
    for (const manifold::vec2& p : p4)
      for (const double z : {0.0, 1.0}) pts.push_back({p.x, p.y, z});
    return manifold::Manifold::Hull(pts);
  };
  b3pose::Pose pose{"moveorder.onepart.strip",
                    {{prism({{0, 0}, {5, 0}, {4, 2}, {0, 2}}), false},
                     {prism({{5, 0}, {5, 4}, {4, 3}, {4, 2}}), false},
                     {prism({{4, 3}, {5, 4}, {1, 4}, {2, 3}}), false},
                     {prism({{1, 4}, {1, 0.5}, {2, 0.5}, {2, 3}}), false}}};
  pose.input = part;
  const GradedShape g = GradeShape(pose);
  const b3pose::PoseRecord& rec = g.rec;
  printf("FIXTURE %s\n", SweepRow(pose.name, g).c_str());
  ASSERT_EQ(rec.truthVolume, 16.0);
  ASSERT_EQ(rec.truthGenus, 1);
  EXPECT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  // The row prints `second=`; the test grades it too, so a fixture cannot
  // print `failed=secondpass` and stay green.
  EXPECT_TRUE(g.Ok()) << SweepRow(pose.name, g) << " | " << g.second.Say();
  EXPECT_DOUBLE_EQ(rec.volume, 16.0);
  EXPECT_EQ(rec.genus, 1);
  EXPECT_EQ(rec.components, 1);
}

// ITS CONTROL: the same strip with its free end stopped at `y = 2.5`, short of
// the start, so the polygon is SIMPLE - no self-overlap, no tie inside the
// part. Same construction, same operator; it separates "a tie inside one part"
// from "this strip shape". It resolves at its exact truth, 15.5.
TEST(MoveOrderFixture, TheSameStripWithoutTheOverlapIsTheControl) {
  const manifold::Manifold part = StripPrism({{0, 0},
                                              {5, 0},
                                              {5, 4},
                                              {1, 4},
                                              {1, 2.5},
                                              {2, 2.5},
                                              {2, 3},
                                              {4, 3},
                                              {4, 2},
                                              {0, 2}});
  ASSERT_EQ(part.Status(), manifold::Manifold::Error::NoError);
  b3pose::Pose pose{"moveorder.onepart.strip.control", {{part, false}}};
  pose.input = part;
  const GradedShape g = GradeShape(pose);
  const b3pose::PoseRecord& rec = g.rec;
  printf("FIXTURE %s\n", SweepRow(pose.name, g).c_str());
  EXPECT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  // The row prints `second=`; the test grades it too, so a fixture cannot
  // print `failed=secondpass` and stay green.
  EXPECT_TRUE(g.Ok()) << SweepRow(pose.name, g) << " | " << g.second.Say();
  EXPECT_EQ(rec.truthVolume, 15.5);
  EXPECT_DOUBLE_EQ(rec.volume, 15.5);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE STRIP IN ALL 48 SIGNED AXIS FRAMES, EVERY ONE AT ITS EXACT TRUTH. Each
// is an exact coordinate permutation with signs, so the solid is the same and
// only which comparisons the move leaves tied, and which way the vertex order
// reads them, changes: volume 16, genus 1, one component in every frame.
//
// WHAT IT GUARDS. The eight frames each of `(y, x, z)`, `(y, z, x)` and
// `(z, y, x)` turn on in-plane rows: at `(y, x, z)` an edge lying in the bottom
// cap's plane, `(0.5,1,0)-(4,1,0)`, pierces the cap at `(2,1,0)` in the vertex
// order's configuration (the kernel's 21 records and their points equal an
// exact symbolic evaluation of that configuration, test-side). The edge walk
// reads such a row as the kernel wrote it wherever the order decided it
// (`Intersections::abstained` is 0); with the walk deciding every in-plane
// row by its own clip and chord rule instead, those 24 frames raise
// `kFacePairSegmentParity`. `(z, y, x)` failed under the earlier key too.
TEST(MoveOrderFixture, TheStripInEverySignedAxisFrame) {
  const std::vector<manifold::vec2> poly = {{0, 0},   {5, 0},   {5, 4}, {1, 4},
                                            {1, 0.5}, {2, 0.5}, {2, 3}, {4, 3},
                                            {4, 2},   {0, 2}};
  const auto prism = [](std::vector<manifold::vec2> p4) {
    std::vector<manifold::vec3> pts;
    for (const manifold::vec2& p : p4)
      for (const double z : {0.0, 1.0}) pts.push_back({p.x, p.y, z});
    return manifold::Manifold::Hull(pts);
  };
  // `perm[i]` is the original axis the new axis `i` takes.
  const int perms[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                           {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  const char* axis = "xyz";
  int resolving = 0;
  for (const auto& perm : perms) {
    for (int signs = 0; signs < 8; ++signs) {
      manifold::vec3 column[3] = {manifold::vec3(0.0), manifold::vec3(0.0),
                                  manifold::vec3(0.0)};
      std::string name = "(";
      for (int i = 0; i < 3; ++i) {
        const double sign = (signs >> i) & 1 ? -1.0 : 1.0;
        column[perm[i]][i] = sign;
        name +=
            std::string(i ? "," : "") + (sign < 0 ? "-" : "") + axis[perm[i]];
      }
      name += ")";
      SCOPED_TRACE(name);
      const manifold::mat3x4 m(column[0], column[1], column[2],
                               manifold::vec3(0.0));
      const auto T = [&m](const manifold::Manifold& x) {
        return x.Transform(m);
      };
      const manifold::Manifold part = T(StripPrism(poly));
      ASSERT_EQ(part.NumTri(), 36u);
      b3pose::Pose pose{
          std::string("moveorder.onepart.strip ") + name,
          {{T(prism({{0, 0}, {5, 0}, {4, 2}, {0, 2}})), false},
           {T(prism({{5, 0}, {5, 4}, {4, 3}, {4, 2}})), false},
           {T(prism({{4, 3}, {5, 4}, {1, 4}, {2, 3}})), false},
           {T(prism({{1, 4}, {1, 0.5}, {2, 0.5}, {2, 3}})), false}}};
      pose.input = part;
      const GradedShape g = GradeShape(pose);
      const b3pose::PoseRecord& rec = g.rec;
      printf("FIXTURE %s\n", SweepRow(pose.name, g).c_str());
      ASSERT_EQ(rec.truthVolume, 16.0);
      ++resolving;
      EXPECT_FALSE(rec.Raised()) << rec.raisedAt;
      EXPECT_TRUE(rec.resolved);
      EXPECT_FALSE(rec.wrong);
      // The row prints `second=`; the test grades it too, so a fixture cannot
      // print `failed=secondpass` and stay green.
      EXPECT_TRUE(g.Ok()) << SweepRow(pose.name, g) << " | " << g.second.Say();
      EXPECT_DOUBLE_EQ(rec.volume, 16.0);
      EXPECT_EQ(rec.symmetricDifference, 0.0);
      EXPECT_EQ(rec.genus, 1);
      EXPECT_EQ(rec.components, 1);
    }
  }
  EXPECT_EQ(resolving, 48);
}

// THE SAME STRIP UNDER ANOTHER NUMBERING GIVES THE SAME RECORDS AND THE SAME
// SOLID. The vertex order is each vertex's POSITION rank, so no index reaches
// a tie it decides. `RenumberedInPlace` reverses the vertex indices and rotates
// every face's corners (a `MeshGL64` round trip would hand the same numbering
// back: its ingest sorts by position). The records named by positions must not
// move, and both numberings must publish the same solid.
//
// IT CAN DISAGREE: with the order read off the vertex INDEX instead, in a
// scratch build, this test reds at the record comparison.
TEST(MoveOrderFixture, ARenumberingOfTheStripGivesTheSameRecordsAndSolid) {
  const std::vector<manifold::vec2> poly = {{0, 0},   {5, 0},   {5, 4}, {1, 4},
                                            {1, 0.5}, {2, 0.5}, {2, 3}, {4, 3},
                                            {4, 2},   {0, 2}};
  const Impl in(StripPrism(poly).GetMeshGL64());
  ASSERT_EQ(in.NumProp(), 0);
  const Impl renum = b3pose::RenumberedInPlace(in);
  ASSERT_TRUE(renum.IsManifold());
  bool renamed = false;
  for (size_t v = 0; v < in.NumVert(); ++v)
    renamed = renamed || in.vertPos_[v] != renum.vertPos_[v];
  ASSERT_TRUE(renamed);
  const auto records = b3pose::SelfRecordsByPosition(in);
  EXPECT_FALSE(records.empty());
  EXPECT_EQ(records, b3pose::SelfRecordsByPosition(renum));
  double volume[2] = {0, 0};
  int genus[2] = {0, 0};
  for (int i : {0, 1}) {
    bool resolved = false;
    Impl out;
    const std::string raise = b3pose::RunCatchingAssertion([&] {
      out = manifold::RemoveOverlaps3D(i == 0 ? in : renum, nullptr, &resolved);
    });
    ASSERT_EQ(raise, "");
    EXPECT_TRUE(resolved);
    EXPECT_TRUE(out.IsManifold());
    const manifold::Manifold solid =
        manifold::Manifold::FromImpl(std::make_shared<Impl>(out));
    volume[i] = solid.Volume();
    genus[i] = solid.Genus();
  }
  EXPECT_EQ(volume[0], 16.0);
  EXPECT_EQ(volume[1], volume[0]);
  EXPECT_EQ(genus[0], 1);
  EXPECT_EQ(genus[1], 1);
}

// THE SAME STRIP SCALED AND MOVED, AT BOTH NUMBERINGS, EACH AT THE EXACT SOLID
// OF ITS OWN ROUNDED INPUT. `Scale(s).Translate(t)` rounds every coordinate,
// so the input is not the grid strip moved and its exact volume is not
// `16 s^3`. It is still the same closed self-overlapping solid: the map is
// diagonal, so each new coordinate is a function of one old one and the walls
// stay exactly coplanar (5 distinct x, 5 y, 2 z, checked below). Every output
// is graded cell for cell against the ROUNDED input's own winding
// (`b3_exact_cells.h`, exact and boolean-free), never by a volume.
//
// WHAT IT GUARDS. With `t.z = fl(1/11)` the bottom cap sits at a z for which
// `(z + z + z) / 3` rounds one ulp below `z`. `LabelSides`' per-face producer
// then read the centroid of the bottom triangle `(V6, V5, V4)` as off its own
// plane, so the coplanar half of the cap that overlaps it did not blind it, it
// published 2 for a minus side that is 2 on one part of it and 1 on another,
// and step 5 wrote 2 onto the cap corner V5. The walk along the edges at V5
// starts at their stored first vertex, so the two numberings read that one
// label from opposite ends: one raised `kFacePairSegmentParity`, the other
// `kSourceEdgeParity`. The centroid now takes a coordinate the three corners
// share exactly. `t = (0.1, 0.2, 0.3)` puts the bottom at 0.3, where the mean
// rounds back, and both numberings already resolved: it is the control. There
// one crossing point's z differs across the numberings (`Interpolate` picks
// the nearer end at an exact midpoint by argument order), and the two outputs
// are still one surface, which is checked; their `Volume()` sums it in two
// orders and differs in the last bit.
TEST(MoveOrderFixture, TheShiftedStripResolvesAtBothNumberings) {
  const std::vector<manifold::vec2> poly = {{0, 0},   {5, 0},   {5, 4}, {1, 4},
                                            {1, 0.5}, {2, 0.5}, {2, 3}, {4, 3},
                                            {4, 2},   {0, 2}};
  struct Shift {
    double s;
    manifold::vec3 t;
    bool meanMissesTheBottom;
  };
  const Shift shifts[] = {
      {1.0, manifold::vec3(1.0 / 3, 1.0 / 7, 1.0 / 11), true},
      {3.0, manifold::vec3(1.0 / 3, 1.0 / 7, 1.0 / 11), true},
      {3.0, manifold::vec3(0.1, 0.2, 0.3), false}};
  const auto cells = [](const Impl& m) {
    return b3exact::FromMeshGL(
        manifold::Manifold::FromImpl(std::make_shared<Impl>(m)).GetMeshGL64());
  };
  // The output's triangles named by positions, each rotated to start at its
  // smallest corner, sorted: one surface gives one list.
  const auto surface = [](const Impl& m) {
    std::vector<std::array<double, 9>> tris;
    for (size_t t = 0; t < m.NumTri(); ++t) {
      std::array<manifold::vec3, 3> c;
      for (const int i : {0, 1, 2})
        c[i] = m.vertPos_[m.halfedge_.Start(3 * static_cast<int>(t) + i)];
      int lo = 0;
      for (const int i : {1, 2})
        if (std::make_tuple(c[i].x, c[i].y, c[i].z) <
            std::make_tuple(c[lo].x, c[lo].y, c[lo].z))
          lo = i;
      std::array<double, 9> row;
      for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k) row[3 * i + k] = c[(lo + i) % 3][k];
      tris.push_back(row);
    }
    std::sort(tris.begin(), tris.end());
    return tris;
  };
  for (const Shift& shift : shifts) {
    SCOPED_TRACE("s=" + std::to_string(shift.s) +
                 " t.z=" + std::to_string(shift.t.z));
    const Impl in(StripPrism(poly)
                      .Scale(manifold::vec3(shift.s))
                      .Translate(shift.t)
                      .GetMeshGL64());
    ASSERT_EQ(in.NumProp(), 0);
    ASSERT_TRUE(in.IsManifold());
    ASSERT_EQ(in.NumTri(), 36u);
    // THE PREMISE: the same strip, walls exactly coplanar, only the spacings
    // moved, and the bottom's mean does or does not round back.
    std::array<std::vector<double>, 3> coord;
    for (size_t v = 0; v < in.NumVert(); ++v)
      for (const int k : {0, 1, 2}) coord[k].push_back(in.vertPos_[v][k]);
    for (auto& axis : coord) {
      std::sort(axis.begin(), axis.end());
      axis.erase(std::unique(axis.begin(), axis.end()), axis.end());
    }
    ASSERT_EQ(coord[0].size(), 5u);
    ASSERT_EQ(coord[1].size(), 5u);
    ASSERT_EQ(coord[2].size(), 2u);
    const double z0 = coord[2][0];
    EXPECT_EQ((z0 + z0 + z0) / 3.0 != z0, shift.meanMissesTheBottom);
    // The grade reaches this input (its coordinates fit the grade's integers),
    // and the input agrees with its own `{w >= 1}` on every cell. It is not a
    // solid itself: the overlap cell has winding 2.
    const b3exact::CellGrade self =
        b3exact::GradeAgainstInputWinding(cells(in), cells(in));
    ASSERT_TRUE(self.graded) << self.Say();
    EXPECT_EQ(self.cellsWrong, 0) << self.Say();
    EXPECT_EQ(self.cellsNotSolid, 1) << self.Say();

    const Impl renum = b3pose::RenumberedInPlace(in);
    ASSERT_TRUE(renum.IsManifold());
    std::vector<std::array<double, 9>> published[2];
    for (const int i : {0, 1}) {
      SCOPED_TRACE(i == 0 ? "as built" : "renumbered");
      bool resolved = false;
      Impl out;
      const std::string raise = b3pose::RunCatchingAssertion([&] {
        out =
            manifold::RemoveOverlaps3D(i == 0 ? in : renum, nullptr, &resolved);
      });
      EXPECT_EQ(raise, "");
      if (!raise.empty()) {
        printf("SHIFTSTRIP s=%g t.z=%.17g %s RAISED %s\n", shift.s, shift.t.z,
               i == 0 ? "num0" : "num1",
               raise.substr(raise.find(": k") + 2, 24).c_str());
        continue;
      }
      EXPECT_TRUE(resolved);
      EXPECT_TRUE(out.IsManifold());
      const b3exact::CellGrade g =
          b3exact::GradeAgainstInputWinding(cells(in), cells(out));
      printf("SHIFTSTRIP s=%g t=(%.17g,%.17g,%.17g) %s tri=%zu vol=%.17g %s\n",
             shift.s, shift.t.x, shift.t.y, shift.t.z, i == 0 ? "num0" : "num1",
             out.NumTri(), out.GetProperty(Impl::Property::Volume),
             g.Say().c_str());
      EXPECT_TRUE(g.Exact()) << g.Say();
      published[i] = surface(out);
    }
    EXPECT_EQ(published[0], published[1]);
  }
}

// TWO PARTS SHARING CORNERS: A CORNER'S HEIGHT OVER ITS OWN FACE IS ZERO.
//
// `widemantissa.stack.b20` is two tetrahedra sharing a face at bit-identical
// corners, the inner one buried. The kernel's nine records all sit at a shared
// corner and agree with an exact evaluation of the moved configuration, which
// has no three-sheet point. The triple-point scan reads plane heights in the
// input, where the edge from the outer apex to a shared corner meets an inner
// face exactly at that corner - a corner of the neighbouring inner face too.
// That height was a rounded dot reading `-0x1p-55`, so three planes meeting in
// one line passed for a triple point and the pose raised
// `kTriplePointOnAllThreeSegments`. `PlaneHeight` now answers a face's own
// corner with an exact zero.
//
// WHAT THE TEST CHECKS, and what each check could have said instead:
//   1. the premise - another vertex of the input sits bit-identically on
//      corner 1 or 2 of a face and its rounded height over that face is
//      nonzero, so the guarded arm is reached (a family edit that made every
//      such dot exact would turn this check red rather than leave the rest
//      vacuous);
//   2. the four poses resolve at truth: `stack.b20` and `fuse.b30` (both
//      raised `kTriplePointOnAllThreeSegments` before), with `stack.b12` and
//      `fuse.b20` as same-construction controls that resolved before too.
// `stack.b30` and `.b40` failed on a different assertion; they are graded by
// `SamePositionSetAside` below.
TEST(SharedCornerHeight, TwoTetrahedraSharingAFaceResolveAtWideMantissas) {
  const auto reached = [](const Impl& in) {
    for (size_t f = 0; f < in.NumTri(); ++f) {
      const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * f)];
      for (int c = 1; c <= 2; ++c) {
        const int corner = in.halfedge_.Start(3 * f + c);
        for (size_t v = 0; v < in.NumVert(); ++v) {
          if (static_cast<int>(v) == corner) continue;
          if (in.vertPos_[v] != in.vertPos_[corner]) continue;
          if (la::dot(in.faceNormal_[f], in.vertPos_[v] - p0) != 0.0)
            return true;
        }
      }
    }
    return false;
  };
  const b3pose::Pose* witness = Find("widemantissa.stack.b20");
  ASSERT_NE(witness, nullptr);
  EXPECT_TRUE(reached(b3pose::PoseInput(*witness)))
      << "no shared corner reads a nonzero rounded height: the guarded arm "
         "is not reached by this witness";
  for (const char* name : {"widemantissa.stack.b12", "widemantissa.stack.b20",
                           "widemantissa.fuse.b20", "widemantissa.fuse.b30"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_FALSE(rec.wrong) << name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << name;
    EXPECT_EQ(rec.components, rec.truthComponents) << name;
    EXPECT_LE(std::abs(rec.symmetricDifference),
              b3pose::kSymDiffRelBand * std::max(rec.truthVolume, 1.0))
        << name;
  }
}

// TWO PARTS' FACES ON THE SAME THREE POSITIONS: THE LABEL SETS BOTH ASIDE.
//
// `widemantissa.stack.*` is two tetrahedra of two parts sharing their base at
// bit-identical corners, same facing, the inner apex buried. The two bases are
// not one sheet (the coincidence partition is within one part), so each base's
// per-face label must abstain: its sample lies on the other base. The producer
// detected that with a rounded plane value at the rounded centroid, which reads
// 0 at `b12` and `b20` and 2^-52 at `b30` and `b40` - and is nonzero at `b20`
// too once the corners are renumbered. Missed, the outer base published the
// doubled stack's 2, `LabelSides` step 5 copied it onto the three outer base
// corners, and the apex edges ending there counted three retained points:
// `kSourceEdgeParity`. The answer is now the structural one: a face on another
// face's three positions that is not its own duplicate is set aside.
//
// WHAT THE TEST CHECKS, and what each check could have said instead:
//   1. the premise - at `stack.b30` the rounded plane value of one base at the
//      other's centroid is NOT zero, so the rounded test alone misses there (a
//      family edit that made it exact would turn this red rather than leave the
//      rest vacuous), and at `stack.b20` it reads zero as built and nonzero
//      renumbered;
//   2. all four widths at their own numbering AND at `RenumberedInPlace`: no
//      assertion, resolved, a manifold, symmetric difference against the truth
//      inside the ledger's band, genus and components equal to the truth, and
//      a second pass that finds nothing to do. `b30` and `b40` at both
//      numberings and `b20` renumbered raised `kSourceEdgeParity` before;
//      `b12` at both and `b20` as built are the controls that resolved before.
TEST(SamePositionSetAside, TwoPartsSharingAFaceResolveAtBothNumberings) {
  const auto mean3 = [](double p, double q, double r) {
    return p == q && q == r ? p : (p + q + r) / 3.0;
  };
  const auto missed = [&](const Impl& in) {
    for (size_t t = 0; t < in.NumTri(); ++t)
      for (size_t g = 0; g < in.NumTri(); ++g) {
        if (g == t) continue;
        std::array<vec3, 3> ct, cg;
        for (const int i : {0, 1, 2}) {
          ct[i] = in.vertPos_[in.halfedge_.Start(3 * t + i)];
          cg[i] = in.vertPos_[in.halfedge_.Start(3 * g + i)];
        }
        if (!std::is_permutation(ct.begin(), ct.end(), cg.begin())) continue;
        const vec3 mid(mean3(ct[0].x, ct[1].x, ct[2].x),
                       mean3(ct[0].y, ct[1].y, ct[2].y),
                       mean3(ct[0].z, ct[1].z, ct[2].z));
        const vec3 n = la::cross(cg[1] - cg[0], cg[2] - cg[0]);
        if (la::dot(n, mid - cg[0]) != 0.0) return true;
      }
    return false;
  };
  const b3pose::Pose* witness = Find("widemantissa.stack.b30");
  ASSERT_NE(witness, nullptr);
  EXPECT_TRUE(missed(b3pose::PoseInput(*witness)))
      << "the rounded plane value reads zero at every same-position pair: "
         "the structural set-aside is not reached by this witness";
  // And the narrow control's zero, which is what let it resolve before: at
  // 22 bits as built the rounded value reads zero at every same-position pair,
  // and renumbered it does not.
  const b3pose::Pose* narrow = Find("widemantissa.stack.b20");
  ASSERT_NE(narrow, nullptr);
  EXPECT_FALSE(missed(b3pose::PoseInput(*narrow)));
  EXPECT_TRUE(missed(b3pose::RenumberedInPlace(b3pose::PoseInput(*narrow))));
  for (const char* name :
       {"widemantissa.stack.b12", "widemantissa.stack.b20",
        "widemantissa.stack.b30", "widemantissa.stack.b40"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const manifold::Manifold truth = b3pose::TruthSolid(*pose);
    int truthGenus = 0, truthComps = 0;
    b3pose::ReadSolid(truth, &truthGenus, &truthComps);
    const Impl in = b3pose::PoseInput(*pose);
    for (const int i : {0, 1}) {
      SCOPED_TRACE(std::string(name) + (i == 0 ? " as built" : " renumbered"));
      const Impl m = i == 0 ? in : b3pose::RenumberedInPlace(in);
      bool resolved = false;
      Impl out;
      const std::string raise = b3pose::RunCatchingAssertion(
          [&] { out = manifold::RemoveOverlaps3D(m, nullptr, &resolved); });
      ASSERT_EQ(raise, "");
      EXPECT_TRUE(resolved);
      EXPECT_TRUE(out.IsManifold());
      const manifold::Manifold emitted =
          manifold::Manifold::FromImpl(std::make_shared<Impl>(out));
      int genus = 0, comps = 0;
      b3pose::ReadSolid(emitted, &genus, &comps);
      EXPECT_EQ(genus, truthGenus);
      EXPECT_EQ(comps, truthComps);
      EXPECT_LE(std::abs(b3pose::SymmetricDifferenceVolume(emitted, truth)),
                b3pose::kSymDiffRelBand * std::max(truth.Volume(), 1.0));
      const b3pose::SecondPassReading second = b3pose::SecondPass(out);
      EXPECT_TRUE(second.FoundNothingToDo())
          << "pierces=" << second.interiorPierces
          << " raised=" << second.raisedAt;
    }
  }
}

// THE POSES THE JOIN ROUTE GAINED, GRADED WITHOUT ITS ROUTE. Every pose
// below failed under the one-pass operator and passes once an input of three
// or more parts is resolved part by part and composed by upstream's booleans
// (`JoinParts`). The sweep's own grade cannot see a defect of that route:
// `TruthSolid` IS a `BatchBoolean` of the parts. So each published solid is
// graded here against its INPUT's own winding by the exact cell grade
// (`b3_exact_cells.h`), which calls no boolean. A pose whose input or output
// has a triangle off the coordinate planes, or whose coordinates do not fit
// the grade's integers, is NOT GRADED here and is listed by name, so its only
// grade is `TruthSolid`'s:
//   `matter.self` - its coordinates span more than the grade's 61 bits;
//   `ulpladder.chain.*` (eight) - the input is axis-aligned boxes and the
//     published surface carries triangles off the coordinate planes, so it is
//     not exactly the box union (ulp-scale tilts at the rung tops; upstream's
//     own boolean of the same boxes tilts too).
// Every other gain must grade, so the grade's reach cannot shrink silently,
// and a listed pose that starts to grade must grade exactly.
TEST(DyadicFirst, TheJoinGainsAreTheirInputsOwnSolid) {
  const std::vector<std::string> gains = {
      "dyadic.6",
      "dyadic.12",
      "dyadic.18",
      "dyadic.24",
      "dyadic.42",
      "dyadic.69",
      "dyadic.114",
      "dyadic.120",
      "dyadic.132",
      "dyadic.138",
      "dyadic.150",
      "dyadic.159",
      "dyadic.180",
      "dyadic.189",
      "dyadic.201",
      "dyadic.240",
      "dyadic.243",
      "dyadic.246",
      "dyadic.252",
      "dyadic.258",
      "dyadic.264",
      "dyadic.282",
      "dyadic.300",
      "dyadic.312",
      "dyadic.321",
      "dyadic.360",
      "dyadic.363",
      "dyadic.366",
      "dyadic.369",
      "dyadic.372",
      "dyadic.375",
      "dyadic.378",
      "dyadic.381",
      "dyadic.384",
      "dyadic.387",
      "dyadic.390",
      "dyadic.393",
      "dyadic.396",
      "dyadic.399",
      "dyadic.402",
      "nest.plus.cross",
      "cop.diag.flush.z",
      "cop.diag.flush.zm",
      "matter.self",
      "retess.dyadic.21.s1",
      "retess.dyadic.21.s2",
      "retess.dyadic.42.s1",
      "retess.dyadic.42.s2",
      "retess.dyadic.63.s2",
      "retess.dyadic.84.s1",
      "retess.dyadic.84.s2",
      "retess.dyadic.105.s2",
      "retess.dyadic.126.s2",
      "retess.dyadic.147.s2",
      "retess.dyadic.168.s2",
      "retess.dyadic.189.s1",
      "retess.dyadic.189.s2",
      "retess.dyadic.210.s1",
      "retess.dyadic.210.s2",
      "retess.dyadic.231.s1",
      "retess.dyadic.231.s2",
      "retess.dyadic.252.s1",
      "retess.dyadic.252.s2",
      "retess.dyadic.273.s2",
      "retess.dyadic.294.s1",
      "retess.dyadic.294.s2",
      "retess.dyadic.315.s2",
      "retess.dyadic.357.s2",
      "retess.dyadic.378.s1",
      "retess.dyadic.378.s2",
      "retess.dyadic.399.s1",
      "retess.dyadic.399.s2",
      "ulpladder.cluster.e0.k16",
      "ulpladder.cluster.e20.k16",
      "ulpladder.cluster.e60.k16",
      "ulpladder.cluster.e99.k16",
      "ulpladder.chain.e0.k3",
      "ulpladder.chain.e0.k16",
      "ulpladder.chain.e20.k3",
      "ulpladder.chain.e20.k16",
      "ulpladder.chain.e60.k3",
      "ulpladder.chain.e60.k16",
      "ulpladder.chain.e99.k3",
      "ulpladder.chain.e99.k16",
  };
  int exact = 0, notGraded = 0;
  for (const std::string& name : gains) {
    const b3pose::Pose& pose = *Find(name);
    Impl published;
    const b3pose::PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
    ASSERT_EQ(rec.raisedAt, "") << name;
    ASSERT_TRUE(rec.resolved) << name;
    const b3exact::CellGrade g = b3exact::GradeAgainstInputWinding(
        b3exact::FromMeshGL(manifold::Manifold::FromImpl(
                                std::make_shared<Impl>(b3pose::PoseInput(pose)))
                                .GetMeshGL64()),
        b3exact::FromMeshGL(
            manifold::Manifold::FromImpl(std::make_shared<Impl>(published))
                .GetMeshGL64()));
    std::printf("JOINGAIN %s %s\n", name.c_str(), g.Say().c_str());
    const bool listed =
        name == "matter.self" || name.rfind("ulpladder.chain.", 0) == 0;
    if (!g.graded) {
      EXPECT_TRUE(listed) << name << ": " << g.Say();
      ++notGraded;
      continue;
    }
    EXPECT_TRUE(g.Exact()) << name << ": " << g.Say();
    ++exact;
  }
  std::printf("JOINGAIN TOTAL exact=%d notGraded=%d\n", exact, notGraded);
}

// A WITHIN-PART EXACT STACK, ALONE AND HELD BY ANOTHER PART: A RED WITNESS.
//
// THIS TEST IS RED, ON PURPOSE, BECAUSE THE OPERATOR DOES NOT ANSWER A
// WITHIN-PART STACK TODAY. It asserts the right answer, so it turns green only
// when that is repaired; it does not separate base from tip (red at both).
//
// THE SHAPE. A within-part same-facing exact stack (`coincidentRep`
// multiplicity >= 2) needs ONE connected shell that covers a sheet twice.
// Here: an UNBRANCHED double cover of a square annulus prism (outer [-3,3]^2,
// inner [-1,1]^2, z in [0,1]) built as a ring of four mitred segments taken
// round twice - one genus-1 shell, 64 faces, every face's three positions held
// twice with the same facing. Its winding is 2 inside the annulus, so the
// `{w >= 1}` solid is the single annulus. The `copy` arm adds a single annulus
// as a SECOND PART (winding 3 inside, same solid), so every stack face's
// positions are also held by another class. Vertices are lattice points
// jittered at width `b`. No sweep pose carries a within-part stack, so the
// sweep cannot see this class at all.
//
// THE ROUTE IT WATCHES. The per-face label sets a face aside when another face
// that is not its own duplicate holds its three positions (`samePositionRep` in
// `LabelSides`). A face of a within-part stack set aside that way is a stack
// member nobody adjudicates, and the operator raises `kCoincidentSheet`. Where
// the stack alone answers, that route would turn an answer into a decline.
//
// WHY THERE IS NO NEW DECLINE TODAY, measured cell by cell, DEBUG+ASSERT,
// against a base library without the set-aside (n0 as built, n1 renumbered):
//
//   arm    width  base                       tip
//   alone  all    uniform-stack oracle       uniform-stack oracle
//   copy   12 n0  edge-walk cancel           kCoincidentSheet
//   copy   12 n1  edge-walk cancel           kCoincidentSheet
//   copy   20 n0  edge-walk cancel           edge-walk cancel
//   copy   20 n1  edge-walk cancel           kCoincidentSurvivorIsExposed
//   copy   30 n0  edge-walk cancel           kCoincidentSheet
//   copy   30 n1  edge-walk cancel           kCoincidentSurvivorIsExposed
//   copy   40 n0  edge-walk cancel           edge-walk cancel
//   copy   40 n1  edge-walk cancel           kCoincidentSurvivorIsExposed
//
// No cell resolves at either, so no answer was lost. A branched double cover of
// an octahedron behaves the same way (the stack alone raises the same oracle).
//
// WHAT IT ASSERTS, per width {20, 30}, numbering and arm: no raise, resolved,
// manifold, the single annulus's genus and components, symmetric difference 0
// against it, and a second pass with nothing to do - all RED today. And ONE
// GUARD THAT IS GREEN TODAY AND MUST STAY GREEN: wherever `alone` resolves,
// `copy` resolves too. That is the no-new-decline check on the route above.
namespace {
using manifold::Manifold;
using manifold::MeshGL64;

struct DoubleRing {
  MeshGL64 cover, single;
};

DoubleRing MakeDoubleRing(int b) {
  const int64_t unit = int64_t{1} << b;
  std::array<vec3, 16> pos;
  const int sx[4] = {1, -1, -1, 1}, sy[4] = {1, 1, -1, -1};
  for (int k = 0; k < 4; ++k)
    for (int j = 0; j < 4; ++j) {
      const int r = (j == 0 || j == 1) ? 3 : 1;
      const int z = (j == 1 || j == 2) ? 1 : 0;
      const int64_t lat[3] = {sx[k] * r * unit, sy[k] * r * unit, z * unit};
      vec3 p;
      for (int c = 0; c < 3; ++c) {
        // A fixed jitter of under a quarter unit, exact in int64.
        const int64_t h = ((k * 4 + j) * 7919 + c * 104729) % 97 - 48;
        p[c] = std::ldexp(static_cast<double>(lat[c] + h * (unit / 200)), -b);
      }
      pos[4 * k + j] = p;
    }
  const auto build = [&](int sections) {
    MeshGL64 m;
    m.numProp = 3;
    for (int cs = 0; cs < sections; ++cs)
      for (int j = 0; j < 4; ++j)
        for (int c = 0; c < 3; ++c)
          m.vertProperties.push_back(pos[4 * (cs % 4) + j][c]);
    for (int a = 0; a < sections; ++a) {
      const int bb = (a + 1) % sections;
      for (int j = 0; j < 4; ++j) {
        const uint64_t a0 = 4 * a + j, a1 = 4 * a + (j + 1) % 4;
        const uint64_t b0 = 4 * bb + j, b1 = 4 * bb + (j + 1) % 4;
        for (const uint64_t v : {a0, b0, b1, a0, b1, a1})
          m.triVerts.push_back(v);
      }
    }
    return m;
  };
  DoubleRing r;
  r.single = build(4);
  r.cover = build(8);
  if (Manifold(r.single).Volume() < 0) {
    r.single = b3pose::Reversed(r.single);
    r.cover = b3pose::Reversed(r.cover);
  }
  return r;
}
}  // namespace

TEST(SamePositionSetAside, AWithinPartStackResolvesAloneAndHeldByAnotherPart) {
  for (const int b : {20, 30}) {
    const DoubleRing ring = MakeDoubleRing(b);
    // The premise: one part, and every face of the cover has another face on
    // the same three positions in the same cyclic order (the same facing).
    const Impl cover(ring.cover);
    ASSERT_EQ(cover.NumTri(), 64u);
    ASSERT_EQ(manifold::SelfMoveParts(cover).count, 1);
    ASSERT_TRUE(cover.IsManifold());
    const auto corner = [&cover](size_t t, int c) {
      return cover.vertPos_[cover.halfedge_.Start(3 * static_cast<int>(t) + c)];
    };
    for (size_t t = 0; t < cover.NumTri(); ++t) {
      bool twin = false;
      for (size_t u = 0; u < cover.NumTri() && !twin; ++u)
        for (int r = 0; u != t && r < 3 && !twin; ++r)
          twin = corner(u, r) == corner(t, 0) &&
                 corner(u, (r + 1) % 3) == corner(t, 1) &&
                 corner(u, (r + 2) % 3) == corner(t, 2);
      ASSERT_TRUE(twin) << "face " << t;
    }
    const Manifold truth(ring.single);
    int truthGenus = 0, truthComps = 0;
    b3pose::ReadSolid(truth, &truthGenus, &truthComps);
    for (const int i : {0, 1}) {
      bool answered[2] = {false, false};
      Impl published[2];
      std::string raised[2];
      for (const bool copy : {false, true}) {
        MeshGL64 mesh = ring.cover;
        if (copy) {
          const uint64_t base = mesh.vertProperties.size() / 3;
          for (double d : ring.single.vertProperties)
            mesh.vertProperties.push_back(d);
          for (uint64_t v : ring.single.triVerts)
            mesh.triVerts.push_back(v + base);
        }
        const Impl in(mesh);
        ASSERT_EQ(manifold::SelfMoveParts(in).count, copy ? 2 : 1);
        const Impl m = i == 0 ? in : b3pose::RenumberedInPlace(in);
        bool resolved = false;
        raised[copy] = b3pose::RunCatchingAssertion([&] {
          published[copy] = manifold::RemoveOverlaps3D(m, nullptr, &resolved);
        });
        answered[copy] = raised[copy].empty() && resolved;
      }
      const std::string cell =
          "b" + std::to_string(b) + (i == 0 ? " as built" : " renumbered");
      // THE GUARD: green today, and it must stay green.
      EXPECT_TRUE(!answered[0] || answered[1])
          << cell << ": the stack alone resolves and the copy does not - a "
          << "new decline. copy raised: " << raised[1];
      // THE WITNESS: red today.
      for (const bool copy : {false, true}) {
        SCOPED_TRACE(cell + (copy ? " copy" : " alone"));
        EXPECT_EQ(raised[copy], "");
        EXPECT_TRUE(answered[copy]);
        if (!answered[copy]) continue;
        const Impl& out = published[copy];
        EXPECT_TRUE(out.IsManifold());
        const Manifold emitted =
            Manifold::FromImpl(std::make_shared<Impl>(out));
        int genus = 0, comps = 0;
        b3pose::ReadSolid(emitted, &genus, &comps);
        EXPECT_EQ(genus, truthGenus);
        EXPECT_EQ(comps, truthComps);
        EXPECT_LE(std::abs(b3pose::SymmetricDifferenceVolume(emitted, truth)),
                  b3pose::kSymDiffRelBand * std::max(truth.Volume(), 1.0));
        EXPECT_TRUE(b3pose::SecondPass(out).FoundNothingToDo());
      }
    }
  }
}

// A FACE AND ITS TWIN ONE ULP APART ARE ORDERED BY THE MOVE, NOT BY ROUNDING.
//
// Two parts are the same tetrahedron, except that one corner of the second's
// `x = a` face sits one ulp off in `x`. No face of one crosses a face of the
// other, so no crossing record is made, and the three faces through the moved
// corner are each a fraction of an ulp from their twin at the twin's sample.
// `LabelSides`' per-face producer compared those two depths as rounded
// numbers: bit-equal (the twin dropped) or one ulp apart either way (counted
// by luck), so the two triangles of one face pair could keep one copy from
// each part, and the labels at their corners disagreed along an uncut edge
// (`kWholeEdgeInclusion`, `kFacePolygonSlots`, `kOutputDoubledSheet`). The
// rule at the producer (owner ruling 2026-11-08) orders every depth within
// `TieTol` of the sample by the move. Red on the old source at 10 of the 12
// poses as built and 4 of 12 renumbered. `a = fl(1/6)` is the
// sponge's coordinate, and `a = 1` shows the class is not about thirds.
//
// `sponge1.twin90` is the committed sample pose of the class: a level-1
// sponge and its 90-degree rotation, whose four hole corners per part are
// spelled one ulp apart. It raised `kWholeEdgeInclusion` at both numberings.
namespace {
void ExpectTwinPoseResolves(const b3pose::Pose& pose) {
  const manifold::Manifold truth = b3pose::TruthSolid(pose);
  int truthGenus = 0, truthComps = 0;
  b3pose::ReadSolid(truth, &truthGenus, &truthComps);
  const Impl in = b3pose::PoseInput(pose);
  for (const int i : {0, 1}) {
    SCOPED_TRACE(pose.name + (i == 0 ? " as built" : " renumbered"));
    const Impl m = i == 0 ? in : b3pose::RenumberedInPlace(in);
    bool resolved = false;
    Impl out;
    const std::string raise = b3pose::RunCatchingAssertion(
        [&] { out = manifold::RemoveOverlaps3D(m, nullptr, &resolved); });
    EXPECT_EQ(raise, "");
    if (!raise.empty()) continue;
    EXPECT_TRUE(resolved);
    EXPECT_TRUE(out.IsManifold());
    EXPECT_TRUE(out.Is2Manifold());
    const manifold::Manifold emitted =
        manifold::Manifold::FromImpl(std::make_shared<Impl>(out));
    int genus = 0, comps = 0;
    b3pose::ReadSolid(emitted, &genus, &comps);
    EXPECT_EQ(genus, truthGenus);
    EXPECT_EQ(comps, truthComps);
    EXPECT_LE(std::abs(b3pose::SymmetricDifferenceVolume(emitted, truth)),
              b3pose::kSymDiffRelBand * std::max(truth.Volume(), 1.0));
    const b3pose::SecondPassReading second = b3pose::SecondPass(out);
    EXPECT_TRUE(second.FoundNothingToDo()) << second.Say();
  }
}
}  // namespace

TEST(TwinFaceDepth, TwoTetrahedraOneCornerAnUlpApartResolve) {
  for (const double a : {0x1.5555555555555p-3, 1.0})
    for (const double toward : {2.0, -1.0})
      for (int corner = 1; corner < 4; ++corner) {
        const vec3 p[4] = {vec3(-1, 0, 0), vec3(a, 0, 0), vec3(a, 1, 0),
                           vec3(a, 0, 1)};
        vec3 q[4] = {p[0], p[1], p[2], p[3]};
        q[corner].x = std::nextafter(a, toward);
        ASSERT_NE(q[corner].x, a);
        const b3pose::Pose pose{"twin.tet a=" + std::to_string(a) + " corner " +
                                    std::to_string(corner) +
                                    (toward > a ? " up" : " down"),
                                {{b3pose::Tet(p[0], p[1], p[2], p[3]), false},
                                 {b3pose::Tet(q[0], q[1], q[2], q[3]), false}}};
        ExpectTwinPoseResolves(pose);
      }
}

TEST(TwinFaceDepth, TheLevelOneSpongeTwinResolvesAtBothNumberings) {
  const b3pose::Pose* pose = Find("sponge1.twin90");
  ASSERT_NE(pose, nullptr);
  ExpectTwinPoseResolves(*pose);
}

// TWO CROSSINGS OF ONE EDGE THAT THE MOVE SEPARATES ARE TWO POSITIONS, AND
// THE SIDE OF SUCH A CROSSING IS ITS OWN. The eight vertices of
// `gyroid.self`'s one non-2-manifold edge, at their own bits, closed into two
// parts: a pyramid on the two part-0 bottom triangles `F1`, `F2` (their shared
// edge `e` is `v4206 - v4248`) and a tetrahedron on the part-1 sliver `G1` and
// the wall `G2` rising from its edge `g`. Both bottoms lie on `z = 0` up to the
// `2^-49` the module's rotation leaves, so `e` against `G1` is a tie inside
// `TieTol` that the move decides, with both RL gaps inside `tol`, and `e`
// against `G2` is a real crossing just inside `g`.
//
// POSITIONS. On the old source `Intersect`'s `0/0 -> aR` put the `G1` record
// at `e`'s crossing with `g`, the same bits as the `G2` record: two crossings,
// one position. In `gyroid.self` the two faces either side of `e` each welded
// the zero-width slit between them. This shape reproduces the coincident
// records (red on the old source as built, green renumbered, where the face's
// corner order made the other RL point the right one) but not the second
// weld, so its surface was already 2-manifold.
//
// SIDES. Where an edge's ends are both on one side of the plane it crosses,
// inside `TieTol`, the side test's input-height formula reads the edge's
// extension. The record of `v4212 - v4213` against `F2` is such a crossing
// (moved inside the edge by the move at apex 1), and so is `v4202 - v4212`
// against `F2` (never at an end, apex 0.5). Their exact sides, by rational
// arithmetic on the kernel's point, are `-1` against `G2` and against the
// tetrahedron's face `v4211 v4212 v4213` respectively. Both queries name a
// face that shares a vertex with the record's edge, so no record of the edge
// against it exists and the side is read off the point's own height (step 2).
// RED CELLS, measured: `SelfCrossingSide` does not exist on the old source,
// so "red" means the side step disabled on the tip kernel, where all four
// cells read `+1`. On the old kernel with the old side test (the readout
// added to it), apex 0.5 is red at both numberings, while apex 1 answers
// `-1` as built (the old point sat at `v4212`, so that answer was right and
// the cell is green there) and `0` renumbered (the old point sat at `v4213`,
// on `G2`, right for that point, red here only because the point moved).
namespace {
manifold::Manifold MeshPart(const std::vector<vec3>& verts,
                            const std::vector<std::array<int, 3>>& tris) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  for (const vec3& v : verts)
    for (const int c : {0, 1, 2}) m.vertProperties.push_back(v[c]);
  for (const auto& t : tris)
    for (const int i : t) m.triVerts.push_back(i);
  return manifold::Manifold(m);
}

const vec3 kV4206(0x1.6a09e667f3bccp+1, -0x1.e5afca4a32eb4p+1, 0);
const vec3 kV4207(0x1.79532ca8ba1bep+1, -0x1.e5afca4a32eb3p+1, 0x1p-49);
const vec3 kV4248(0x1.6a09e667f3bcbp+2, -0x1.03bc284859d05p+0, 0x1p-49);
const vec3 kV4205(0x1.5d829143f736cp+1, -0x1.e760ecf6846acp+1, 0);
const vec3 kV4212(0x1.ccf537d5de794p+1, -0x1.8041049b98401p+1, 0);
const vec3 kV4202(0x1.5363a76efd6bp+1, -0x1.15b7d2ad53242p+2, -0x1p-49);
const vec3 kV4213(0x1.cbf82250f24d8p+1, -0x1.80ca58d10dd0cp+1, 0);
const vec3 kV4211(0x1.cafb0ccc0621ap+1, -0x1.085d5d93de004p+2,
                  0x1.6a09e667f3bc8p+0);

Impl GyroidSite(double apexHeight) {
  const vec3 apex =
      (kV4206 + kV4207 + kV4248 + kV4205) / 4.0 + vec3(0, 0, apexHeight);
  const manifold::Manifold pyramid = MeshPart(
      {kV4207, kV4206, kV4205, kV4248, apex},
      {{0, 1, 3}, {1, 2, 3}, {1, 0, 4}, {2, 1, 4}, {3, 2, 4}, {0, 3, 4}});
  const manifold::Manifold tet =
      MeshPart({kV4212, kV4202, kV4213, kV4211},
               {{0, 1, 2}, {3, 2, 1}, {3, 0, 2}, {3, 1, 0}});
  EXPECT_EQ(pyramid.Status(), manifold::Manifold::Error::NoError);
  EXPECT_EQ(tet.Status(), manifold::Manifold::Error::NoError);
  return b3pose::PoseInput(
      b3pose::Pose{"gyroid.site", {{pyramid, false}, {tet, false}}});
}

bool IsFace(const Impl& m, int f, const vec3& a, const vec3& b, const vec3& c) {
  int hit = 0;
  for (const int i : {0, 1, 2}) {
    const vec3 p = m.vertPos_[m.halfedge_.Start(3 * f + i)];
    hit += p == a || p == b || p == c;
  }
  return hit == 3;
}

bool IsEdge(const Impl& m, int h, const vec3& a, const vec3& b) {
  const vec3 s = m.vertPos_[m.halfedge_.Start(h)];
  const vec3 e = m.vertPos_[m.halfedge_.End(h)];
  return (s == a && e == b) || (s == b && e == a);
}

// The sign of the xy orientation of `p` against the directed segment `a, b`.
int Orient2(const vec3& a, const vec3& b, const vec3& p) {
  const double d = (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
  return (d > 0) - (d < 0);
}
}  // namespace

TEST(MovePlacesThePoint, TwoCrossingsOfOneEdgeAreTwoPositions) {
  const Impl in = GyroidSite(1.0);
  for (const int i : {0, 1}) {
    SCOPED_TRACE(i == 0 ? "as built" : "renumbered");
    const Impl m = i == 0 ? in : b3pose::RenumberedInPlace(in);
    const manifold::Intersections x = manifold::SelfIntersect12(m);
    vec3 atG1(NAN), atG2(NAN);
    for (size_t k = 0; k < x.p1q2.size(); ++k) {
      const int h = x.p1q2[k][0], f = x.p1q2[k][1];
      if (!IsEdge(m, h, kV4206, kV4248)) continue;
      if (IsFace(m, f, kV4212, kV4202, kV4213)) atG1 = x.v12[k];
      if (IsFace(m, f, kV4211, kV4213, kV4202)) atG2 = x.v12[k];
    }
    ASSERT_TRUE(std::isfinite(atG1.x)) << "no record of e against G1";
    ASSERT_TRUE(std::isfinite(atG2.x)) << "no record of e against G2";
    EXPECT_NE(atG1, atG2) << "two crossings of e carry one position";
    // Both on `e`, inside its closed box (`e` rises in x and y).
    for (const vec3& p : {atG1, atG2})
      for (const int c : {0, 1, 2}) {
        EXPECT_GE(p[c], std::min(kV4206[c], kV4248[c]));
        EXPECT_LE(p[c], std::max(kV4206[c], kV4248[c]));
      }
    // The `G2` crossing is at `g`, the near end of `G1`'s bracket, and the
    // `G1` crossing is strictly past it, strictly inside `G1`'s shadow: between
    // `e`'s crossings with `g` and with `G1`'s edge `v4212 - v4202`.
    EXPECT_LT(atG2.x, atG1.x);
    EXPECT_LT(atG2.y, atG1.y);
    const int turn = Orient2(kV4212, kV4202, kV4213);
    EXPECT_EQ(Orient2(kV4212, kV4202, atG1), turn);
    EXPECT_EQ(Orient2(kV4202, kV4213, atG1), turn);
    EXPECT_EQ(Orient2(kV4213, kV4212, atG1), turn);
  }
}

TEST(MovePlacesThePoint, TheSideOfACrossingInsideTheTieIsItsOwn) {
  struct Case {
    double apex;
    vec3 a, b;        // the record's edge
    vec3 h0, h1, h2;  // the queried face
  };
  const Case cases[] = {
      {1.0, kV4212, kV4213, kV4211, kV4213, kV4202},
      {0.5, kV4202, kV4212, kV4211, kV4212, kV4213},
  };
  for (const Case& c : cases) {
    const Impl in = GyroidSite(c.apex);
    for (const int i : {0, 1}) {
      SCOPED_TRACE("apex " + std::to_string(c.apex) +
                   (i == 0 ? " as built" : " renumbered"));
      const Impl m = i == 0 ? in : b3pose::RenumberedInPlace(in);
      const manifold::Intersections x = manifold::SelfIntersect12(m);
      int h = -1;
      for (size_t f = 0; f < m.NumTri(); ++f)
        if (IsFace(m, f, c.h0, c.h1, c.h2)) h = f;
      ASSERT_GE(h, 0);
      int found = 0;
      for (size_t k = 0; k < x.p1q2.size(); ++k) {
        if (!IsEdge(m, x.p1q2[k][0], c.a, c.b) ||
            !IsFace(m, x.p1q2[k][1], kV4206, kV4205, kV4248))
          continue;
        ++found;
        bool decided = false;
        EXPECT_EQ(manifold::SelfCrossingSide(m, x, k, h, &decided), -1);
        EXPECT_TRUE(decided);
      }
      EXPECT_GE(found, 1) << "no record of the edge against F2";
    }
  }
}

// STEP 1 OF THE SIDE STEP: THE KERNEL'S OWN RECORD DECIDES. On `gyroid.site`
// the record of `v4202 - v4212` (apex 0.5) or `v4202 - v4213` (apex 2)
// against `F2` has both ends on one side of `F2`'s plane inside `TieTol`, and
// the same edge has a record against the pyramid's side face
// `v4207 v4248 apex`, which shares no vertex with it. So the side of the first
// record's point against that face is read off the second record (its point
// and its `x12`), not off the point's own height. The exact side of the
// kernel's point, by rational arithmetic test-side, is `-1` in all four cells.
// Flipping step 1's sign reds all four.
TEST(MovePlacesThePoint, TheKernelsRecordDecidesTheSideWhereItHasOne) {
  struct Case {
    double apex;
    vec3 a, b;
  };
  const Case cases[] = {{0.5, kV4202, kV4212}, {2.0, kV4202, kV4213}};
  for (const Case& c : cases) {
    const vec3 apex =
        (kV4206 + kV4207 + kV4248 + kV4205) / 4.0 + vec3(0, 0, c.apex);
    const Impl in = GyroidSite(c.apex);
    for (const int i : {0, 1}) {
      SCOPED_TRACE("apex " + std::to_string(c.apex) +
                   (i == 0 ? " as built" : " renumbered"));
      const Impl m = i == 0 ? in : b3pose::RenumberedInPlace(in);
      const manifold::Intersections x = manifold::SelfIntersect12(m);
      int h = -1;
      for (size_t f = 0; f < m.NumTri(); ++f)
        if (IsFace(m, f, kV4207, kV4248, apex)) h = f;
      ASSERT_GE(h, 0);
      int queried = 0, witnessed = 0;
      for (size_t k = 0; k < x.p1q2.size(); ++k) {
        if (!IsEdge(m, x.p1q2[k][0], c.a, c.b)) continue;
        if (x.p1q2[k][1] == h) ++witnessed;
        if (!IsFace(m, x.p1q2[k][1], kV4206, kV4205, kV4248)) continue;
        ++queried;
        bool decided = false;
        EXPECT_EQ(manifold::SelfCrossingSide(m, x, k, h, &decided), -1);
        EXPECT_TRUE(decided);
      }
      EXPECT_EQ(queried, 1) << "no record of the edge against F2";
      EXPECT_EQ(witnessed, 1) << "no record of the edge against the side face";
    }
  }
}

// A KNOWN OPEN CASE, RED ON PURPOSE: the side step's narrow scope does not
// reach it. On `gyroid.site` (apex 1) the record of `e` (`v4206 - v4248`)
// against `G1` has its ends on OPPOSITE sides of `G1`'s plane at input
// (`t = 0.88` inside `[0, 1]`), so the input-height formula runs, but the
// kernel's crossing was decided by the move inside `TieTol`, near `t = 0.24`.
// Against the tetrahedron's faces `v4211 v4202 v4212` and `v4211 v4212 v4213`
// the formula reads `+1` where the kernel's point is exactly on the `-1` side
// (rational arithmetic test-side), at both numberings. Queued: widening the
// scope to "both ends inside `TieTol` of plane `x`" (owner ruling 2026-11-10,
// for a later round).
TEST(MovePlacesThePoint,
     KnownOpenCaseAStraddlingTiedEdgeIsReadAtTheInputCrossing) {
  const Impl in = GyroidSite(1.0);
  for (const int i : {0, 1}) {
    SCOPED_TRACE(i == 0 ? "as built" : "renumbered");
    const Impl m = i == 0 ? in : b3pose::RenumberedInPlace(in);
    const manifold::Intersections x = manifold::SelfIntersect12(m);
    int hA = -1, hB = -1;
    for (size_t f = 0; f < m.NumTri(); ++f) {
      if (IsFace(m, f, kV4211, kV4202, kV4212)) hA = f;
      if (IsFace(m, f, kV4211, kV4212, kV4213)) hB = f;
    }
    ASSERT_GE(hA, 0);
    ASSERT_GE(hB, 0);
    int found = 0;
    for (size_t k = 0; k < x.p1q2.size(); ++k) {
      if (!IsEdge(m, x.p1q2[k][0], kV4206, kV4248) ||
          !IsFace(m, x.p1q2[k][1], kV4212, kV4202, kV4213))
        continue;
      ++found;
      EXPECT_EQ(manifold::SelfCrossingSide(m, x, k, hA), -1);
      EXPECT_EQ(manifold::SelfCrossingSide(m, x, k, hB), -1);
    }
    EXPECT_EQ(found, 1) << "no record of e against G1";
  }
}
