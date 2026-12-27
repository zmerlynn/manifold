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

// THE TWO-SIDED-LABEL WITNESS, from the `reflex.mirror.23` dissection
// (`cru-mirror-step`, 2026-08-11).
//
// `reflex.mirror.23` fails `kEdgeWalkArrives` AND PUBLISHES VOLUME 0;
// `reflex.mirror.24` resolves at exactly the truth. The two differ by ONE STEP
// in `z`. Both are `Cube(4)` minus `Cube(2)` AT THE ORIGIN - a 4-cube with a
// corner bitten out - against a unit-2 cube BURIED in it at `y >= 2`, where the
// bite is at `y < 2`. Truth volume is 56, the part's own, in both.
//
// WHAT THE STEP CHANGES. At `d = (0, 2, 2)` the box's coincident faces meet the
// part's walls in regions whose corners are the part's own vertices and all six
// crossings step zero. At `d = (0, 2, 1.5)` the box's `y = 2` face partially
// covers the part's `y = 2` bite wall, and of 45 crossings THREE charge `+/-1`:
// two wall diagonals running ONTO a coincident partner and one running off.
//
// AND THE NUMBER THOSE STEPS MOVE IS THE WRONG ONE, MEASURED RATHER THAN
// ARGUED. Running onto a coincident SAME-FACING partner raises the winding just
// INSIDE the sheet by one and leaves the winding just OUTSIDE alone. The walk
// runs the OUTSIDE number - `src/shared.h` says the two remaining `Include`
// call sites are its retention tests, both `Include(w, w + 1)` on the walk's
// running OUTSIDE winding - so a step charged there is a transition its own
// quantity does not take.
//
// *** THE TWO SENTENCES THAT USED TO FOLLOW BLAMED THE PER-VERTEX LABEL AND
// BOTH ARE FALSE AT THIS TIP. *** They read: "`TwoSidedWinding` stores only the
// inside number and DERIVES the outside as `wMinus - 1`, and `Include` plus the
// edge walk both read the DERIVED value", and "`Include(1, 2)` drops all three;
// the true pair `(0, 1)` / `(0, 2)` keeps them" - on the premise that the
// operator labels `(0,0,2)`, `(0,2,2)` and `(2,2,2)` with `wMinus = 2`.
//
// MEASURED at the failing edge by `cru-claude-pinwork` (2026-08-31), reading
// `sides.wMinus` at the assertion site itself: **`wMinus` is 1 at BOTH ends of
// the edge that fails**, `stackM` is 1, so the seed and the target are both 0 -
// and `TheWalksQuantityDoesNotMoveAcrossTheCharge` below measures that the
// outside winding really IS 0 at both ends and everywhere between, in three
// independent outside directions. **The labels on that edge are RIGHT.** And
// `Include` has NO per-vertex call site to be wrong at: `src/shared.h` says at
// its own definition that `i03` used to be `Include(wMinus - 1, wMinus)`, that
// this is `[w == 1]` for every `int w`, and that `boolean_result.cpp` now
// writes the reduced form and "does not call this function at a vertex at all".
// The deleted sentences cited a call that does not exist.
//
// `TheDroppedCornersAreCornersOfTheTruth` below is UNAFFECTED and still passes:
// every number in it comes from the shipped winding query on the INPUT, so it
// measures the input's own truth and never claimed anything about `wMinus`.
// What it does NOT establish is the label claim the deleted sentences hung on
// it.
//
// WHERE THE FAULT IS INSTEAD - the PRODUCER, one layer up from the walk that
// reports it. `WindingStepAlongSourceEdge`'s in-plane arm charges `net = -1` on
// the row against the coincident same-facing `x = 0` partner face, from
// `steps[0] && !steps[1]`, with a clip of `(0,2,1.5)..(0,2,2)` whose far end is
// the source edge's OWN ENDPOINT. Everything else on that edge is identical to
// the passing control: same `stackM`, same two endpoint labels, same seed and
// target, same two rows, both `inPlane`, and the crease-rim seam hand-off
// (`seamFace < face`) picks the same charging face in both. **One field of one
// row is the whole difference.**
//
// THIS IS THE DECLARED GAP AT `src/shared.h`, not a new class - "a coplanar
// adjudication that decides which of several coincident sheets bounds the cell
// needs the two sides measured SEPARATELY". It is NOT the reflex-rim run-on
// (`ClipEndLeavesAcrossAReflexRim` reads 0 at every end of all three rows), NOT
// the triangulation-diagonal crease (`EdgeEndAtFaceIsNoTransition` reads 0 on
// all three), NOT a coincident stack (`planeClass` is -1 on all 45 rows) and
// NOT a tie.
//
// WHAT THE CONTROLS BUY, and it is the part a reader is most likely to get
// wrong: NEITHER COINCIDENT CONTACT ALONE FAILS **IN THIS FAMILY**. A partial
// same-facing coincident overlap on the bite wall alone resolves, nested or
// crossing; the outer-wall contact alone resolves; it takes TWO same-facing
// contact planes that MEET along an edge the box shares, and two contacts on
// PARALLEL planes resolve.
//
// **THAT IS A STATEMENT ABOUT THE TWELVE BOXES BELOW AND NOTHING WIDER, AND IT
// USED TO BE WRITTEN AS THOUGH IT WERE GENERAL** ("so 'a partial same-facing
// coincident overlap' is not by itself the failing configuration"). It is
// FALSE as a general statement: `dyadic.47` is a partial same-facing
// coincident overlap, ALONE, and it failed `kFacePairSegmentParity` until
// `cru-step-authority` landed the same-facing chord arm on 2026-08-14.
// Flagged by `cru-dyadic-seventh`, corrected here. What separates these twelve
// from `dyadic.47` is the box being BURIED - every corner of its coincident
// face reads `i03 == 0`, so that face contributes no tile and there is no
// chord to draw - which is what the arm's source-edge-endpoint scope tests.
//
// The full dissection, with the operator's own numbers and the measured cost of
// gating that step, is `.claude/lane-reports/cru-mirror-step-notebook.md`.

#include <cstdio>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;

const b3pose::Pose* Find(const std::string& name) {
  static const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// One box against the bitten 4-cube, run through the operator. `lo`/`hi` are
/// the box's own corners, which is how the dissection names them.
b3pose::PoseRecord RunAgainstMirror(const char* name, vec3 lo, vec3 hi) {
  b3pose::Pose pose{name,
                    {{b3pose::ReflexMirrorPart(), false},
                     {manifold::Manifold::Cube(hi - lo).Translate(lo), false}}};
  return b3pose::RunPose(pose);
}

void PrintBox(const char* label, const manifold::Manifold& m) {
  const manifold::Box b = m.BoundingBox();
  printf("  %-8s bbox [%g %g %g] .. [%g %g %g]  vol=%.17g tri=%zu\n", label,
         b.min.x, b.min.y, b.min.z, b.max.x, b.max.y, b.max.z, m.Volume(),
         static_cast<size_t>(m.NumTri()));
}
}  // namespace

// THE TWO POSES ARE WHAT THE INDEX SAYS THEY ARE. `ReflexPoses()` names a pose
// by its raw sweep index, `at = 25i + 5j + k` with `d = 0.5 (i,j,k)`, so `.23`
// is `d = (0, 2, 1.5)` and `.24` is `d = (0, 2, 2)` - PRINTED here rather than
// re-derived by a reader, because every claim below rests on it.
TEST(MirrorStep, TheTwoPosesDifferByOneStepInZ) {
  const b3pose::Pose* a = Find("reflex.mirror.23");
  const b3pose::Pose* b = Find("reflex.mirror.24");
  ASSERT_NE(a, nullptr);
  ASSERT_NE(b, nullptr);
  for (const b3pose::Pose* pose : {a, b}) {
    printf("%s:\n", pose->name.c_str());
    ASSERT_EQ(pose->parts.size(), 2u);
    PrintBox("part", pose->parts[0].shape);
    PrintBox("box", pose->parts[1].shape);
    PrintBox("truth", b3pose::TruthSolid(*pose));
  }
  const manifold::Box ab = a->parts[1].shape.BoundingBox();
  const manifold::Box bb = b->parts[1].shape.BoundingBox();
  EXPECT_EQ(ab.min, vec3(0, 2, 1.5));
  EXPECT_EQ(bb.min, vec3(0, 2, 2));
  EXPECT_EQ(bb.min - ab.min, vec3(0, 0, 0.5));
  // THE PART IS THE ORIGIN-CORNER BITE, not a shell with a cavity, and the box
  // is BURIED in both - which is what makes the two comparable: the truth is
  // the part's own solid either way.
  EXPECT_EQ(a->parts[0].shape.BoundingBox().min, vec3(0, 0, 0));
  EXPECT_EQ(b3pose::TruthSolid(*a).Volume(), 56.0);
  EXPECT_EQ(b3pose::TruthSolid(*b).Volume(), 56.0);
}

// THE RAISE, NAMED, AND THE OUTPUT BESIDE IT. `.24` resolves at exactly the
// truth; `.23` fails `kSourceEdgeParity`.
//
// **RE-PINNED 2026-09-08 (`cru-claude-narrowewa`), FROM `kEdgeWalkArrives`,
// AND THE POSE DID NOT MOVE.** The owner narrowed `kEdgeWalkArrives` to
// endpoints `LabelSides` step 5 did not overwrite, so at `.23` - where a
// step-5 vertex is what the walk stopped on - the earlier claim is no longer
// asserted and the pose reaches the parity account underneath it. Every other
// reading here is character-identical: `.23` still fails, still publishes 64
// against a truth of 56 in Release, and `.24` still resolves at 56. What
// changed is WHICH claim `.23` stops at, which is exactly what this line
// exists to record.
//
// **THE OUTPUT IS CONFIGURATION DEPENDENT AND THIS TEST USED TO PIN ONE HALF OF
// IT.** As landed it asserted `volume == 0` unconditionally, which is the
// ASSERT build's answer - the raise fires, `RunPose` catches it, and there is
// no solid to measure. In RELEASE the assertion is not compiled, and the
// operator PUBLISHES A WRONG SOLID: **volume 64 against a truth of 56**, with
// the receipt already false. Caught at the campaign tip when the committed
// fixture went red in Release having been verified only under assertions - the
// same error the octave-shift test made on 2026-08-11.
//
// The Release number is the more useful of the two, so it is pinned as a
// number and not as "nothing": this pose is NOT a near miss, it is 8 units of
// material too much, and the three corners the dissection shows `Include`
// discarding are why.
TEST(MirrorStep, TheControlResolvesAndTheWitnessPublishesAWrongSolid) {
  for (const char* name : {"reflex.mirror.23", "reflex.mirror.24"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    printf("%-18s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", name,
           rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
           rec.raisedAt.c_str());
    EXPECT_EQ(rec.truthVolume, 56.0) << name;
    if (std::string(name) == "reflex.mirror.24") {
      EXPECT_TRUE(rec.resolved);
      EXPECT_EQ(rec.volume, 56.0);
      EXPECT_EQ(rec.raisedAt, "");
    } else {
      EXPECT_FALSE(rec.resolved);
      // Two configurations, two right answers, and the branch is on the RAISE
      // rather than on a macro so the test states which world it is in.
      if (rec.raisedAt.empty()) {
        EXPECT_EQ(rec.volume, 64.0)
            << "Release publishes a wrong solid here, 8 units over the truth";
        EXPECT_NE(rec.volume, rec.truthVolume);
      } else {
        EXPECT_EQ(rec.volume, 0.0) << "an assert build has no solid to measure";
      }
      // Under an assert build the site names itself; in every other
      // configuration nothing is raised and only the receipt above is read.
      // PINNED BY THE ASSERTION NAME rather than by the bit, because the bit is
      // `false` either side of a fix and it is WHICH claim this pose stops at
      // that carries the information.
      if (!rec.raisedAt.empty()) {
        EXPECT_NE(rec.raisedAt.find("kSourceEdgeParity"), std::string::npos)
            << rec.raisedAt;
      }
    }
  }
}

// THE THREE VERTICES `.23` DROPS ARE CORNERS OF THE TRUTH, and this is the
// measurement the whole dissection rests on.
//
// `wMinus` is the winding just inside the sheet at a source vertex and `Plus()`
// derives the other side as `wMinus - 1`; `Include` keeps the vertex when
// exactly one of the two is `>= 1`. The operator labels `(0,0,2)`, `(0,2,2)`
// and `(2,2,2)` with `wMinus = 2`, so it reads the outside as 1 and drops all
// three. Probe the shipped query a dyadic step off each of them:
//
//   * `(0,0,2)` is NOWHERE NEAR the box and is unambiguously `(inside 1,
//     outside 0)`. The operator is wrong by one at a vertex the box cannot
//     reach - its label arrived by propagation from `(0,2,2)`.
//   * at the two bite corners the winding just INSIDE is not one number - 2
//     where the box's coincident face covers the part's wall, 1 where it does
//     not - but just OUTSIDE it is 0 in every direction, so `Include` must keep
//     both whichever inside value is stored.
TEST(MirrorStep, TheDroppedCornersAreCornersOfTheTruth) {
  const b3pose::Pose* pose = Find("reflex.mirror.23");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const double e = 0.0625;  // 2^-4, exact, and far wider than any tolerance.
  struct P {
    const char* what;
    vec3 p;
    int want;
  };
  for (const P& probe : {
           // `(0,0,2)`, dropped, and the box is at `y >= 2`.
           P{"(0,0,2) in ", vec3(e, e, 2 + e), 1},
           P{"(0,0,2) out", vec3(e, e, 2 - e), 0},
           // `(0,2,2)`, dropped. Inside is 2 under the box's coincident face
           // and 1 beside it; outside is 0 either way.
           P{"(0,2,2) in ", vec3(e, 2 + e, 2 + e), 2},
           P{"(0,2,2) in ", vec3(e, 2 - e, 2 + e), 1},
           P{"(0,2,2) out", vec3(e, 2 - e, 2 - e), 0},
           P{"(0,2,2) out", vec3(-e, 2 + e, 2 + e), 0},
           // `(2,2,2)`, the bite's own corner, dropped.
           P{"(2,2,2) in ", vec3(2 - e, 2 + e, 2 + e), 2},
           P{"(2,2,2) in ", vec3(2 - e, 2 - e, 2 + e), 1},
           P{"(2,2,2) in ", vec3(2 + e, 2 + e, 2 + e), 1},
           P{"(2,2,2) out", vec3(2 - e, 2 - e, 2 - e), 0},
       }) {
    const manifold::Vec<int> w =
        in.PointWinding(manifold::VecView<const vec3>(&probe.p, 1));
    printf("  %-12s (%g,%g,%g) winding=%d\n", probe.what, probe.p.x, probe.p.y,
           probe.p.z, w[0]);
    EXPECT_EQ(w[0], probe.want) << probe.what;
  }
}

// WHAT THE VARIABLE IS, AND WHAT IT IS NOT. Twelve boxes against the same
// bitten 4-cube, each changing one thing about the coincident contacts. Every
// one has truth volume 56 - the box is buried in all twelve - so none of these
// is a different-shape comparison.
//
// The headline WAS the pair of negatives: neither contact ALONE fails, and two
// contacts on PARALLEL planes do not fail either. What failed was two
// same-facing coincident contact planes that MEET along an edge the box
// shares - and until 2026-08-18 that included `two.x0.y2*` (meeting at the
// part's interior notch edge `x=0,y=2`) but NOT `no.y2` (meeting at
// `x=0,y=4`, an edge of the un-bitten outer cube, away from the notch).
//
// `998e9592` (2026-08-18, `overlap: qualify chart-zero rim delivery repair`)
// NARROWS THAT HEADLINE: `no.y2` now ALSO fails, at `kFacePairSegmentParity`.
// Confirmed by a direct before/after differential on `src/boolean_result.cpp`
// alone (`998e9592^` vs `998e9592`, `cru-claude-repin3` 2026-08-18): `no.y2`
// resolves at the pre-repair source and fails at the post-repair source, same
// test binary, same probe - so this is the repair's own effect, not drift
// elsewhere. What still holds, unchanged: every contact tried ALONE
// (`y2.only.*`, `x0.only.*`) resolves, and the one PARALLEL pair
// (`two.y4.y2`) resolves. So "meeting the part's interior notch edge
// specifically" is no longer what separates the failing pairs from the
// resolving ones - `no.y2`'s edge is not that one and it fails too now. The
// narrower claim left standing is "two meeting same-facing contacts, full
// stop" - this fixture no longer separates that from the notch-edge-specific
// reading, and a later lane dissecting `no.y2` should not assume the old
// reading still holds.
TEST(MirrorStep, TheVariableIsTwoMeetingContactsNotOne) {
  struct Probe {
    const char* name;
    vec3 lo;
    vec3 hi;
    bool resolves;
    /// What it stops at under an assert build, empty where it resolves. PINNED
    /// BY NAME, because a failing pose's whole value is WHICH claim it reaches.
    const char* raises;
  };
  for (const Probe& p : {
           // `.23` and `.24` themselves, as boxes.
           Probe{"pose.23", vec3(0, 2, 1.5), vec3(2, 4, 3.5), false,
                 "kSourceEdgeParity"},
           Probe{"pose.24", vec3(0, 2, 2), vec3(2, 4, 4), true, ""},
           // `.23` with the box lifted off the `y = 2` bite wall: the `x = 0`
           // and `y = 4` contacts remain, meeting at an edge of the un-bitten
           // outer cube rather than at the notch. RESOLVES AGAIN since
           // 2026-08-22 (`cru-claude-wedgeland`): the same-wedge `atPoint`
           // repair reverses the `998e9592` loss the class comment describes.
           Probe{"no.y2", vec3(0, 2.25, 1.5), vec3(2, 4, 3.5), true, ""},
           // The bite-wall contact ALONE, three ways - partially covering the
           // wall, strictly inside it, and flush against its reflex rim. All
           // resolve.
           Probe{"y2.only.cross", vec3(0.25, 2, 1.5), vec3(1.75, 3.5, 3.5),
                 true, ""},
           Probe{"y2.only.nested", vec3(0.25, 2, 0.25), vec3(1.75, 3.5, 1.75),
                 true, ""},
           Probe{"y2.only.flushrim", vec3(0.25, 2, 0.25), vec3(1.75, 3.5, 2),
                 true, ""},
           // The OUTER-wall contact alone, crossing and nested. Both resolve.
           Probe{"x0.only.cross", vec3(0, 2.25, 1.5), vec3(1.5, 3.75, 3.5),
                 true, ""},
           Probe{"x0.only.nested", vec3(0, 2.25, 2.25), vec3(1.5, 3.75, 3.75),
                 true, ""},
           // BOTH AT ONCE - the box shares the edge `x = 0, y = 2` where the
           // two contact planes meet. The two CROSSING ones still fail.
           Probe{"two.x0.y2", vec3(0, 2, 1.5), vec3(1.5, 3.5, 3), false,
                 "kSourceEdgeParity"},
           Probe{"two.x0.y2.wide", vec3(0, 2, 1.5), vec3(2, 3.5, 3), false,
                 "kSourceEdgeParity"},
           // THE STRICTLY NESTED ONE RESOLVED FROM 2026-08-13
           // (`cru-crease-land`)
           // TO 2026-08-18. Before `cru-crease-land` it failed
           // `kSourceEdgeParity` and its failure was read here as ruling out "a
           // footprint boundary cutting a wall's interior" as the variable.
           // THAT READING RETIRED THEN: the nested box was carrying the
           // coplanar-partner cause, and with that closed the three no longer
           // behaved alike.
           // NO LONGER RESOLVES since `998e9592` (2026-08-18) - now
           // `kFacePairSegmentParity`, a DIFFERENT assertion from either of
           // its two earlier states (`kSourceEdgeParity` pre-2026-08-13,
           // resolving in between). Confirmed by the same before/after
           // differential as `no.y2` above. So a CROSSING footprint at the
           // shared edge is no longer what separates this probe from
           // `two.x0.y2`/`two.x0.y2.wide` either - all three of the meeting
           // pairs at this notch edge now fail, crossing or nested.
           // RESOLVES AGAIN since 2026-08-22 (`cru-claude-wedgeland`), same
           // repair. So the NESTED meeting pair separates from the two
           // CROSSING ones again, which is the differential the paragraph
           // above says had collapsed.
           Probe{"two.x0.y2.nest", vec3(0, 2, 0.25), vec3(1.5, 3.5, 1.75), true,
                 ""},
           // Two contacts on PARALLEL planes (`y = 2` and `y = 4`), which
           // therefore never meet. Resolves.
           Probe{"two.y4.y2", vec3(0.25, 2, 1.5), vec3(1.75, 4, 3.5), true, ""},
       }) {
    const b3pose::PoseRecord rec = RunAgainstMirror(p.name, p.lo, p.hi);
    printf("%-18s truth=%g out=%g resolved=%d raise=[%s]\n", p.name,
           rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
           rec.raisedAt.c_str());
    EXPECT_EQ(rec.truthVolume, 56.0) << p.name;
    EXPECT_EQ(rec.resolved, p.resolves) << p.name;
    if (p.resolves) {
      EXPECT_EQ(rec.volume, 56.0) << p.name;
    }
    // THREE boxes fail now (`pose.23`, `two.x0.y2`, `two.x0.y2.wide`), all at
    // `kSourceEdgeParity`. **RE-PINNED 2026-09-08
    // (`cru-claude-narrowewa`) FROM `kEdgeWalkArrives`, AND THE THREE DID NOT
    // MOVE**: the owner narrowed that assertion to endpoints `LabelSides`
    // step 5 did not overwrite, so all three reach the parity account beneath
    // it. Which three fail, and the resolving nine, are unchanged - the
    // differential this probe exists for is untouched. It was five until
    // 2026-08-22: `no.y2` and
    // `two.x0.y2.nest` were the two that stopped at `kFacePairSegmentParity`,
    // both added by `998e9592`, and the same-wedge `atPoint` repair
    // (`cru-claude-wedgeland`) reverses both. Still pinned apart by name
    // rather than lumped together.
    if (!rec.raisedAt.empty()) {
      EXPECT_NE(rec.raisedAt.find(p.raises), std::string::npos)
          << p.name << " " << rec.raisedAt;
    }
  }
}

// ---------------------------------------------------------------------------
// THE OBSTRUCTION THE FIX RUNS INTO, PINNED AS GEOMETRY.
// ---------------------------------------------------------------------------

// **THE WINDING OUTSIDE A SOURCE VERTEX IS NOT ONE NUMBER**, and `dyadic.91` is
// the witness. This is the falsifier `cru-mirror-step` named for its own
// proposal - "a vertex whose OUTSIDE is entered by a third solid on one side
// only... I did not construct one" - and it is a COMMITTED POSE, not a
// constructed corner case.
//
// The pose is two unit-2 cubes at `d = (0.5, 0, 0.25)`, so they share the
// `y = 0` and `y = 2` planes and both contacts are same-facing coincident.
// `(0.5, 0, 0.25)` is B's own corner and it lies in the INTERIOR of A's `y = 0`
// face. Three faces of B meet there, and the winding immediately outside B
// differs by which of them you leave through:
//
//   * out through B's `y = 0` face is `y < 0`, which is outside A too - 0;
//   * out through B's `x = 0.5` wall is `x < 0.5, y > 0`, INSIDE A - so 1;
//   * out through B's `z = 0.25` wall is inside A as well - 1.
//
// WHY THAT IS AN OBSTRUCTION AND NOT A CURIOSITY. `TwoSidedWinding` stores ONE
// number per vertex, and the driver's edge walk seeds itself at
// `sides.wMinus[startVert] - 1` and reconciles against the same expression at
// the end vertex. Three source
// edges leave this vertex through those three different faces, so whatever one
// number is stored, at least one of those walks is seeded with a value that is
// not the winding outside ITS sheet. A `wPlus` measured as the geometric
// outside answers 0 here and the walk along B's `x = 0.5` diagonal then wants
// 1; today's derived `wMinus - 1` answers 1 and the walk along B's `y = 0` rim
// wants 0. Neither convention is right for both, and the choice is not free -
// it is what makes the reconciliation fire.
//
// MEASURED, `cru-wplus-build`: storing `wPlus` and stepping the two sides apart
// fixes `reflex.mirror.23` at exactly 56 and gains 35 poses, and it costs 16 -
// `cop.tee.through.y`, `cop.tee.through.zm` and 14 dyadic including this one -
// every one of them `kEdgeWalkArrives`. The same 16 the one-number gating cost.
//
// AND THE CONTRAST IS THE POINT. At `reflex.mirror.23`'s `(0,0,2)` the outside
// IS one number - 0 in every direction, pinned by
// `TheDroppedCornersAreCornersOfTheTruth` above - which is why a measured
// `wPlus` is right there. Any future two-sided design has to answer THIS
// vertex, so it is pinned here rather than left in a report.
TEST(MirrorStep, TheWindingOutsideAVertexIsNotOneNumber) {
  const std::vector<b3pose::Pose> poses = b3pose::DyadicPoses();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : poses)
    if (p.name == "dyadic.91") pose = &p;
  ASSERT_NE(pose, nullptr);
  // THE DECODING, PRINTED RATHER THAN RE-DERIVED - every claim below rests on
  // which two cubes this pose is.
  ASSERT_EQ(pose->parts.size(), 2u);
  for (const b3pose::PosePart& part : pose->parts) PrintBox("part", part.shape);
  const manifold::Box b = pose->parts[1].shape.BoundingBox();
  ASSERT_EQ(b.min, vec3(0.5, 0.0, 0.25));

  const Impl in = b3pose::PoseInput(*pose);
  const double e = 0.0625;  // 2^-4, exact, and far wider than any tolerance.
  struct P {
    const char* what;
    vec3 p;
    int want;
  };
  for (const P& probe : {
           P{"inside B     ", vec3(0.5 + e, e, 0.25 + e), 2},
           P{"out via y=0  ", vec3(0.5 + e, -e, 0.25 + e), 0},
           P{"out via x=0.5", vec3(0.5 - e, e, 0.25 + e), 1},
           P{"out via z=.25", vec3(0.5 + e, e, 0.25 - e), 1},
       }) {
    const manifold::Vec<int> w =
        in.PointWinding(manifold::VecView<const vec3>(&probe.p, 1));
    printf("  (0.5,0,0.25) %-13s (%g,%g,%g) winding=%d\n", probe.what,
           probe.p.x, probe.p.y, probe.p.z, w[0]);
    EXPECT_EQ(w[0], probe.want) << probe.what;
  }

  // THE CONTROL, so a later change cannot make this pose agree by breaking it:
  // `dyadic.91` RESOLVES today, at its exact union volume.
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  printf("dyadic.91 truth=%.17g out=%.17g resolved=%d raise=[%s]\n",
         rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
         rec.raisedAt.c_str());
  EXPECT_EQ(rec.truthVolume, 10.75);
  EXPECT_TRUE(rec.resolved);
  EXPECT_EQ(rec.volume, 10.75);
  EXPECT_EQ(rec.raisedAt, "");
}

// AND THE FALSIFIER FOR THE OTHER HALF: A SOURCE SHEET WITH MATERIAL ON THE
// SIDE ITS NORMALS POINT TO.
//
// `Include(wPlus, wMinus)` is `(wMinus >= 1) - (wPlus >= 1)` and its negative
// arm means "keep this sheet REVERSED". `src/shared.h` argues today that this
// operator never reaches it, and the argument it gives is about the DEFINITION
// of its input rather than about geometry: `Plus(v)` IS `wMinus[v] - 1`, so
// `Include` collapses to `[wMinus == 1]` whatever the mesh does. The day
// `LabelSides` measures the two sides separately that defence evaporates and
// the argument has to be re-made about the geometry - which needs an input that
// could reach `-1` if the label let it. THIS IS THAT INPUT.
//
// Four shells in one mesh: a `[0,2]^3` cube, TWO exactly coincident cubes on
// top of it at `z` in `[2,4]`, and an INWARD shell enclosing all three. Winding
// inside the enclosing shell is `-1`, so:
//
//   * just BELOW the first cube's top face the winding is `1 - 1 = 0` - void;
//   * just ABOVE it, inside both coincident cubes, it is `2 - 1 = 1` -
//   material.
//
// So `{w >= 1}` is the upper box alone, that top face BOUNDS it, and the face's
// own normals point `+z` INTO the material. A correct answer emits it reversed,
// which is `Include(1, 0) == -1`. A measured `wPlus` reads 1 there and a
// derived one reads `0 - 1 = -1`, so the two conventions disagree about the
// sign of a sheet and not merely about a threshold.
//
// WHAT THIS DOES AND DOES NOT SHOW. It is a fact about the WINDING of a valid
// closed input, measured with the shipped query - nothing here claims the
// operator reaches `-1` today, and it cannot while `Plus` is derived. It is the
// falsifier that argument owes: the range `{0, 1}` is a property of the label's
// arithmetic, and the geometry does not supply it.
TEST(MirrorStep, AReversedSheetIsReachableGeometry) {
  const manifold::Manifold c = manifold::Manifold::Cube(vec3(2.0));
  b3pose::Pose pose{
      "reversed.sheet",
      {{c, false},
       {c.Translate(vec3(0, 0, 2)), false},
       {c.Translate(vec3(0, 0, 2)), false},
       {manifold::Manifold::Cube(vec3(8.0)).Translate(vec3(-3.0, -3.0, -3.0)),
        true}}};
  const Impl in = b3pose::PoseInput(pose);
  const double e = 0.0625;  // 2^-4, exact.
  struct P {
    const char* what;
    vec3 p;
    int want;
  };
  for (const P& probe : {
           P{"below the face", vec3(e, e, 2 - e), 0},
           P{"above the face", vec3(e, e, 2 + e), 1},
           // Inside the enclosing shell and nothing else - it IS doing the
           // subtracting, which is what makes the two readings above real.
           P{"the shell only", vec3(-e, -e, 1.0), -1},
           P{"outside it all", vec3(-4.0, -4.0, -4.0), 0},
       }) {
    const manifold::Vec<int> w =
        in.PointWinding(manifold::VecView<const vec3>(&probe.p, 1));
    printf("  %-14s (%g,%g,%g) winding=%d\n", probe.what, probe.p.x, probe.p.y,
           probe.p.z, w[0]);
    EXPECT_EQ(w[0], probe.want) << probe.what;
  }
}

// THE WALK'S OWN QUANTITY DOES NOT MOVE WHERE THE PRODUCER CHARGES IT, AND THE
// PASSING CONTROL IS PASSING BY CANCELLATION. This is the measurement the
// header's corrected paragraph rests on, and it is the win condition for the
// pin-ledger row `TheControlResolvesAndTheWitnessPublishesAWrongSolid` stated
// as something a reader can run.
//
// THE SITE. All three failing probes in the table above fail at ONE source
// edge and it is the same one - the part's own notch edge `(0,2,0) -> (0,2,2)`,
// where its `x = 0` outer wall meets its `y = 2` bite wall, which is exactly
// the edge the box shares when the two contact planes meet. The row against the
// coincident same-facing `x = 0` partner carries `net = -1` there; in
// `two.x0.y2.nest` the same row carries `0`.
//
// WHAT THE STEP IS ABOUT. The walk is seeded `wMinus[startVert] - stackM` and
// runs the OUTSIDE winding. So the question a charge on this edge answers is
// "does the winding OUTSIDE the part change as we slide along the edge past the
// partner's footprint boundary". Probe it with the shipped query, a dyadic
// `2^-4` off the edge, in every direction that is outside:
//
//   * `reflex.mirror.23`, across `z = 1.5` where the partner's footprint
//     begins: INSIDE goes 1 -> 2, and OUTSIDE stays 0 through `x < 0`, through
//     `y < 2`, and through both at once. **The charge is the INSIDE
//     transition.**
//   * `two.x0.y2.nest`, whose footprint begins at `z = 0.25` and ENDS at
//     `z = 1.75`, both strictly inside the edge: INSIDE goes 1 -> 2 -> 1 and
//     OUTSIDE is 0 at all three samples. Its producer charges BOTH ends
//     (`steps = 1,1`), so both charges are equally spurious and they CANCEL to
//     `net = 0`.
//
// SO THE NINE RESOLVING PROBES ARE NOT EVIDENCE THAT THE STEP RULE IS RIGHT
// (8.8578 - a pose can pass by a cancellation of two errors). The three failing
// probes differ by having exactly ONE interior clip end: their partner's
// footprint runs off the source edge's own endpoint `(0,2,2)`, where the
// producer correctly declines to charge (its own comment: "an end that is a
// SOURCE VERTEX of this edge steps nothing the walk should count"), so the
// other end's charge survives uncancelled.
//
// THE ARM THAT REDS ON A REPAIR is the interior-end count against the verdict.
// It is a PROPERTY and carries no pinned volume or crossing count: a pose whose
// partner footprint has one interior end on this edge fails, and one with zero
// or two resolves. **The day `reflex.mirror.23` resolves this test reds at
// `pose.23`, and that red is the point** - re-pin it by deleting the
// `interiorEnds` column and asserting all five resolve at volume 56.
//
// WHAT THIS DOES NOT CLAIM. It does not say the repair is to stop charging at
// both ends - that is a `src/` decision and this lane does not own `src/`. It
// says which quantity the existing charge is about and that it is the wrong one
// for this consumer, measured rather than argued.
TEST(MirrorStep, TheWalksQuantityDoesNotMoveAcrossTheCharge) {
  const double e = 0.0625;  // 2^-4, exact, and far wider than any tolerance.

  // (1) THE WITNESS. One interior clip end, at `z = 1.5`.
  {
    const b3pose::Pose* pose = Find("reflex.mirror.23");
    ASSERT_NE(pose, nullptr);
    const Impl in = b3pose::PoseInput(*pose);
    struct P {
      const char* what;
      vec3 p;
      int want;
    };
    for (const P& probe : {
             P{".23 inside  below", vec3(e, 2 + e, 0.75), 1},
             P{".23 inside  above", vec3(e, 2 + e, 1.75), 2},
             P{".23 out x<0 below", vec3(-e, 2 + e, 0.75), 0},
             P{".23 out x<0 above", vec3(-e, 2 + e, 1.75), 0},
             P{".23 out y<2 below", vec3(e, 2 - e, 0.75), 0},
             P{".23 out y<2 above", vec3(e, 2 - e, 1.75), 0},
             P{".23 out both below", vec3(-e, 2 - e, 0.75), 0},
             P{".23 out both above", vec3(-e, 2 - e, 1.75), 0},
         }) {
      const manifold::Vec<int> w =
          in.PointWinding(manifold::VecView<const vec3>(&probe.p, 1));
      printf("  %-19s (%g,%g,%g) winding=%d\n", probe.what, probe.p.x,
             probe.p.y, probe.p.z, w[0]);
      EXPECT_EQ(w[0], probe.want) << probe.what;
    }
  }

  // (2) THE CONTROL. Two interior clip ends, at `z = 0.25` and `z = 1.75`, so
  // the inside winding goes up and back down while the outside never moves.
  {
    b3pose::Pose pose{"two.x0.y2.nest",
                      {{b3pose::ReflexMirrorPart(), false},
                       {manifold::Manifold::Cube(vec3(1.5, 1.5, 1.5))
                            .Translate(vec3(0, 2, 0.25)),
                        false}}};
    const Impl in = b3pose::PoseInput(pose);
    struct P {
      const char* what;
      vec3 p;
      int want;
    };
    for (const P& probe : {
             P{"nest inside  0.1", vec3(e, 2 + e, 0.1), 1},
             P{"nest inside  1.0", vec3(e, 2 + e, 1.0), 2},
             P{"nest inside  1.9", vec3(e, 2 + e, 1.9), 1},
             P{"nest out x<0 0.1", vec3(-e, 2 + e, 0.1), 0},
             P{"nest out x<0 1.0", vec3(-e, 2 + e, 1.0), 0},
             P{"nest out x<0 1.9", vec3(-e, 2 + e, 1.9), 0},
             P{"nest out y<2 0.1", vec3(e, 2 - e, 0.1), 0},
             P{"nest out y<2 1.0", vec3(e, 2 - e, 1.0), 0},
             P{"nest out y<2 1.9", vec3(e, 2 - e, 1.9), 0},
         }) {
      const manifold::Vec<int> w =
          in.PointWinding(manifold::VecView<const vec3>(&probe.p, 1));
      printf("  %-19s (%g,%g,%g) winding=%d\n", probe.what, probe.p.x,
             probe.p.y, probe.p.z, w[0]);
      EXPECT_EQ(w[0], probe.want) << probe.what;
    }
  }

  // (3) THE SEPARATION, over the five probes whose partner meets the notch edge
  // `x = 0, y = 2`. `interiorEnds` is how many ends of the partner's footprint
  // along that edge fall STRICTLY inside the edge's own span `z in (0, 2)`,
  // computed from the box's own dyadic corners rather than from the operator.
  struct Row {
    const char* name;
    vec3 lo;
    vec3 hi;
    int interiorEnds;
  };
  for (const Row& r : {
           Row{"pose.23", vec3(0, 2, 1.5), vec3(2, 4, 3.5), 1},
           Row{"two.x0.y2", vec3(0, 2, 1.5), vec3(1.5, 3.5, 3), 1},
           Row{"two.x0.y2.wide", vec3(0, 2, 1.5), vec3(2, 3.5, 3), 1},
           Row{"two.x0.y2.nest", vec3(0, 2, 0.25), vec3(1.5, 3.5, 1.75), 2},
           Row{"pose.24", vec3(0, 2, 2), vec3(2, 4, 4), 0},
       }) {
    // Re-derive the count here so the table cannot drift from its own boxes.
    int ends = 0;
    if (r.lo.z > 0.0 && r.lo.z < 2.0) ++ends;
    if (r.hi.z > 0.0 && r.hi.z < 2.0) ++ends;
    ASSERT_EQ(ends, r.interiorEnds) << r.name;
    const b3pose::PoseRecord rec = RunAgainstMirror(r.name, r.lo, r.hi);
    printf("  %-16s interiorEnds=%d resolved=%d vol=%.17g\n", r.name, ends,
           rec.resolved ? 1 : 0, rec.volume);
    EXPECT_EQ(rec.truthVolume, 56.0) << r.name;
    // ONE uncancelled charge fails; zero or two resolve.
    EXPECT_EQ(rec.resolved, ends != 1)
        << r.name
        << ": if this reds at a one-end row the uncancelled charge is "
        << "gone and the pin-ledger row is WON - re-pin to all five resolving";
    if (ends != 1) EXPECT_EQ(rec.volume, 56.0) << r.name;
  }
}
