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

// THE FOURTH REFLEX CAUSE, and it is the THIRD STRATUM of one partner face
// (`cru-notch-fourth`, 2026-08-13). A reflex corner sitting on a coincident
// same-facing partner face can land in three places on it, and only two of them
// are handled:
//
//   * ON THE PARTNER'S RIM - `GrazedHalfedge` returns a crease halfedge,
//     `HalfedgeIsFlat` is false, `EdgeEndAtFaceIsNoTransition` zeroes the step.
//     `reflex.notch.25` (`cru-notch-third`) and `reflex.mirror.9` are here.
//   * ON THE PARTNER'S TRIANGULATION DIAGONAL - a flat halfedge, so the arm
//     `cru-overhang-walk` added declines, and `cru-crease-land`'s star scope
//     (`VertStarCarriesTheSheet`) is what zeroes it. `reflex.notch.26` is here
//     and it resolves since `36944120`.
//   * STRICTLY INSIDE ONE OF THE PARTNER'S TRIANGLES - `GrazedHalfedge`
//     answers `kPointInsideFace`. THIS WAS THE UNHANDLED ONE: the predicate
//     returned FALSE three lines ABOVE the star scope, which never ran.
//     `cru-interior-land` LANDED the arm on 2026-08-13 - that line now asks
//     `VertStarCarriesTheSheet` - so the pins below record the four witnesses
//     RESOLVING and the three controls still failing.
//
// Which stratum a pose lands in is a fact about how the PARTNER WAS TILED and
// about where the box happens to sit. The geometry - a reflex corner on a
// coincident same-facing sheet, edges rising out of the plane that cross
// nothing - is identical in all three.
//
// THE PAIR. `reflex.notch.26` resolves; `reflex.notch.27` fails
// `kEdgeWalkArrives`. One step apart in `k`, same part, same buried unit-2 box,
// same truth volume 56, the same coincident same-facing partner face (the
// box's `y = 2` face against the part's `y = 2` notch wall) and the same two
// part edges `he96`/`he99` rising out of the reflex corner `(2,2,2)`. Traced on
// one build, every field of the predicate's inputs agrees except one:
//
//   .26  he96/he99  vert=14 farSide=1 grazed=37 star=1 flat=1  verdict=1
//   .27  he96/he99  vert=14 farSide=1 grazed=-1 star=1 flat=-1 verdict=0
//
// `-1` is `kPointInsideFace`. The star scope reads TRUE in BOTH poses; only one
// of them is allowed to ask.
//
// WHAT GOES WRONG WHEN IT IS NOT ASKED, measured on `reflex.mirror.34` (the
// same shape on the mirror arm, where the coincident plane is `z = 2`): the two
// part edges rising to the reflex corner each charge `-1` at their own
// endpoint, `LabelSides` propagates `wMinus = 2` into the corner, `Plus()`
// derives 1 for an outside that is measurably 0, and `Include` drops a corner
// of the truth solid. Every other part vertex reads `wMinus = 1`.
//
// THE FIX, LANDED 2026-08-13 by `cru-interior-land`: the `kPointInsideFace`
// arm asks the same scope the diagonal arm already asks -
// `return VertStarCarriesTheSheet(in, he, e.vert, face)` instead of
// `return false`. Over the committed ledger that is **+24 poses with 0 lost**
// measured whole-ledger (reflex 137 -> 161, and 25 changed lines in
// `b3_pose_ledger.txt`: the family header plus 24 rows, every one
// `fail -> ok valid=1 genus=0 comp=1 vol=56 sym=0`, nothing outside `reflex`).
// The three material/doubled-sheet sweeps stay green on every newly resolved
// pose - only their pinned COUNT moves, 1256 -> 1280, which is exactly the 24.
// It is INDEPENDENT of the two-sided winding work: one existing predicate
// returns a different bool, nothing stores a second winding.
//
// The screening record, the traces and the falsification controls are in
// `.claude/lane-reports/cru-notch-fourth-notebook.md`. `cru-wplus-build.patch`
// was NOT used - it moves zero reflex poses at recent tips.

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;
namespace la = linalg;

const b3pose::Pose* Find(const std::string& name) {
  static const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// The un-normalized source normal of triangle `t` - the same cross product
/// `SourceNormal` forms inside `boolean_result.cpp`. That one is file-local, so
/// this is a test-local spelling of it and NOT a second authority: nothing here
/// feeds the operator.
vec3 TriNormal(const Impl& in, int t) {
  const vec3& a = in.vertPos_[in.halfedge_.Start(3 * t)];
  const vec3& b = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
  const vec3& c = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
  return la::cross(b - a, c - a);
}

/// Is `v` one of the eight corners of the box part's bounding box? The poses
/// are dyadic and the box is an axis-aligned unit-2 cube, so this is an exact
/// comparison and not a tolerance.
bool IsBoxVert(const manifold::Box& box, const vec3& p) {
  return (p.x == box.min.x || p.x == box.max.x) &&
         (p.y == box.min.y || p.y == box.max.y) &&
         (p.z == box.min.z || p.z == box.max.z);
}

/// WHERE A POINT LANDS ON A TRIANGLE, projected out of `axis`: the number of
/// the three edge orientations that are EXACTLY zero, or -1 when the point is
/// outside the closed triangle. 0 means strictly inside (the unhandled
/// stratum), 1 means on the relative interior of one edge, 2 means at a corner.
///
/// Exact binary64 on dyadic source coordinates - the same evidence class the
/// operator's own `GrazedHalfedge` uses, asked test-locally so this fixture
/// does not need a file-local predicate.
int ZerosInTriangle(const Impl& in, int t, const vec3& p, int axis) {
  const int u = (axis + 1) % 3;
  const int w = (axis + 2) % 3;
  int zeros = 0;
  for (int c = 0; c < 3; ++c) {
    const vec3& a = in.vertPos_[in.halfedge_.Start(3 * t + c)];
    const vec3& b = in.vertPos_[in.halfedge_.Start(3 * t + (c + 1) % 3)];
    const double cross =
        (b[u] - a[u]) * (p[w] - a[w]) - (b[w] - a[w]) * (p[u] - a[u]);
    if (cross == 0.0) ++zeros;
    // The two triangles of an axis-aligned box face are wound consistently, so
    // a point inside sees the same strict sign on every edge. A strict sign
    // opposite to the first one puts it outside.
    if (cross != 0.0) {
      const vec3& a0 = in.vertPos_[in.halfedge_.Start(3 * t)];
      const vec3& b0 = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
      const vec3& c0 = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
      const double area =
          (b0[u] - a0[u]) * (c0[w] - a0[w]) - (b0[w] - a0[w]) * (c0[u] - a0[u]);
      if ((cross > 0.0) != (area > 0.0)) return -1;
    }
  }
  return zeros;
}
}  // namespace

// THE CANDIDATES ARE WHAT THE INDEX SAYS THEY ARE, PRINTED rather than
// re-derived by a reader. `ReflexPoses()` names a pose by its raw sweep index
// `at = 25i + 5j + k` with `d = 0.5 (i,j,k)`, and `index++` runs BEFORE the
// non-overlap drop, so the index counts all 125 offsets.
TEST(NotchFourth, TheCandidateDecodingsArePrinted) {
  for (const char* name :
       {"reflex.notch.8", "reflex.notch.9", "reflex.notch.26",
        "reflex.notch.27", "reflex.notch.50", "reflex.notch.51",
        "reflex.ell.30", "reflex.ell.31", "reflex.mirror.9", "reflex.mirror.33",
        "reflex.mirror.34", "reflex.mirror.58", "reflex.mirror.59"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    ASSERT_EQ(pose->parts.size(), 2u);
    const manifold::Box part = pose->parts[0].shape.BoundingBox();
    const manifold::Box box = pose->parts[1].shape.BoundingBox();
    printf(
        "%-18s part [%g %g %g]..[%g %g %g]  box [%g %g %g]..[%g %g %g]  "
        "truth %.17g\n",
        name, part.min.x, part.min.y, part.min.z, part.max.x, part.max.y,
        part.max.z, box.min.x, box.min.y, box.min.z, box.max.x, box.max.y,
        box.max.z, b3pose::TruthSolid(*pose).Volume());
  }
  // THE DISSECTION PAIR, and the one step between them is in `z`. The box is
  // BURIED in both, so the truth is the part's own solid either way and this is
  // not a different-shape comparison.
  const b3pose::Pose* a = Find("reflex.notch.26");
  const b3pose::Pose* b = Find("reflex.notch.27");
  ASSERT_NE(a, nullptr);
  ASSERT_NE(b, nullptr);
  EXPECT_EQ(a->parts[1].shape.BoundingBox().min, vec3(0.5, 0, 0.5));
  EXPECT_EQ(b->parts[1].shape.BoundingBox().min, vec3(0.5, 0, 1));
  EXPECT_EQ(b3pose::TruthSolid(*a).Volume(), 56.0);
  EXPECT_EQ(b3pose::TruthSolid(*b).Volume(), 56.0);
  // THE MIRROR ARM'S CONTROL IS NOT THE SAME EXPERIMENT and a reader must not
  // take it for one: `reflex.mirror.33`'s box pokes into the notch, so its
  // truth volume is 57.125 rather than 56. `reflex.mirror.34` is where the box
  // becomes flush.
  const b3pose::Pose* m = Find("reflex.mirror.33");
  ASSERT_NE(m, nullptr);
  EXPECT_EQ(b3pose::TruthSolid(*m).Volume(), 57.125);

  // THE `reflex.mirror.59` TRUTH-VOLUME FLAG, SETTLED HERE RATHER THAN LEFT AS
  // PROSE (`cru-interior-land`, 2026-08-13). `.34` and `.59` are the same
  // configuration one grid step apart in `x`: the part is `Cube(4)` less
  // `[0,2]^3` and each box meets the removed corner only in a `z`-degenerate
  // slab, so the union's ANALYTIC volume is the part's own 56 for BOTH. The
  // truth MESH disagrees with itself between them - one reads exactly 56 and
  // the other 55.999999999999993 - while the operator publishes exactly 56 with
  // a zero symmetric difference on both. That is the truth solid's own volume
  // sum rounding, not an operator reading, and no pin in this file records the
  // 55.999999999999993 as a target.
  //
  // WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if `.59`'s solid really were
  // 7.1e-15 smaller than ours, the symmetric difference would be that size
  // rather than 0, and `.34` - identical in every way that can affect a volume
  // - would read the same non-56 truth.
  //
  // THE `EXPECT_NE` PINS TODAY'S FLOATING POINT ON PURPOSE. If it ever reds,
  // the truth mesh started summing to exactly 56 and this row should be
  // deleted, not repaired.
  const b3pose::Pose* m34 = Find("reflex.mirror.34");
  const b3pose::Pose* m59 = Find("reflex.mirror.59");
  ASSERT_NE(m34, nullptr);
  ASSERT_NE(m59, nullptr);
  EXPECT_EQ(b3pose::TruthSolid(*m34).Volume(), 56.0);
  EXPECT_NE(b3pose::TruthSolid(*m59).Volume(), 56.0);
  const b3pose::PoseRecord r34 = b3pose::RunPose(*m34);
  const b3pose::PoseRecord r59 = b3pose::RunPose(*m59);
  EXPECT_TRUE(r34.resolved);
  EXPECT_TRUE(r59.resolved);
  EXPECT_EQ(r34.volume, 56.0);
  EXPECT_EQ(r59.volume, 56.0);
  EXPECT_EQ(r34.symmetricDifference, 0.0);
  EXPECT_EQ(r59.symmetricDifference, 0.0);
}

// THE SCREEN, PINNED BY ASSERTION NAME. The name is the information: a
// pass/fail bit cannot say that a fix moved a pose from one cause to another,
// and it cannot say that three of these poses fail the SAME assertion for a
// DIFFERENT reason. Only an assert build can read it.
//
// `reflex.notch.9`, `reflex.ell.30` and `reflex.mirror.9` are in the list as
// FALSIFICATION CONTROLS - they stop at `kEdgeWalkArrives` like the four
// witnesses were and are NOT this class, and they STILL FAIL with the arm
// landed. If the arm were a blunt suppression they would have moved. Keeping
// them pinned as failing is what makes the four resolves below evidence about
// this class rather than about the assertion.
//
// `reflex.mirror.59`'s TRUTH VOLUME READS `55.999999999999993`, AND THAT IS THE
// TRUTH MESH's OWN ROUNDING, NOT AN OPERATOR READING. Its box is
// `[1,3] x [0.5,2.5] x [2,4]` and the part is `Cube(4)` less `[0,2]^3`, so the
// box meets the removed corner only in `[1,2] x [0.5,2] x [2,2]` - degenerate
// in `z` - and the union's ANALYTIC volume is the part's own 56 exactly.
// `reflex.mirror.34` is the same configuration one grid step over in `x`, has
// the same analytic truth by the same argument, and its `TruthSolid().Volume()`
// reads EXACTLY 56. Two poses whose analytic truth is identical reading two
// different numbers is the artifact itself.
// WHAT THIS WOULD HAVE SAID IF THE CLAIM WERE FALSE - if the operator really
// published a solid 7.1e-15 too large - the symmetric difference against the
// truth solid would be that size instead of 0, and `.34` would read the same
// non-56 truth. The ledger row is `vol=56 sym=0`, and the pin below is on the
// OUTPUT volume, so no pin here encodes the 55.999999999999993.
TEST(NotchFourth, TheScreenIsPinnedByAssertionName) {
  struct Want {
    const char* name;
    const char* assertion;  // nullptr means it must resolve
    double volume;
  };
  for (const Want& w : {
           Want{"reflex.notch.8", nullptr, 56.0},
           // FALSIFICATION CONTROL - not this class, still fails.
           Want{"reflex.notch.9", "kEdgeWalkArrives", 0.0},
           // THE DIAGONAL STRATUM, fixed by `36944120`.
           Want{"reflex.notch.26", nullptr, 56.0},
           // THE INTERIOR STRATUM - fixed by `cru-interior-land`.
           Want{"reflex.notch.27", nullptr, 56.0},
           // `.50` STOPPED RESOLVING 2026-08-18 (`998e9592`, `overlap:
           // qualify chart-zero rim delivery repair`) - one of the 21
           // accepted losses in `.claude/lane-preamble.md` section 8.857.
           // Verified directly at the ledger (`git show
           // 17385243:test/b3_pose_ledger.txt` has `reflex.notch.50 ok`; the
           // regenerated ledger at `d267196e` has `reflex.notch.50 fail`).
           // Declines and republishes the input (Release volume 64) without
           // raising; under `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` it raises
           // `kFacePairSegmentParity`, measured directly rather than assumed,
           // `cru-claude-repin3` 2026-08-18. `.50` is one of the four
           // interior-stratum witnesses this file's class comment names as
           // fixed by `cru-interior-land` - it still carries that fix (its
           // reflex corner still lands strictly inside the partner's
           // triangle and the star scope still applies there), but a SEPARATE,
           // later cause now reaches it first: the same chart-zero rim
           // qualification the SameFacing and other Notch files' pins
           // describe. Both remain true; only which claim is reached first
           // moved.
           // *** AND THAT LATER CAUSE IS REPAIRED, 2026-08-22
           // (`cru-claude-wedgeland`). *** The same-wedge `atPoint` fix in
           // `WindingStepAlongSourceEdge` reverses the regression the
           // paragraph above accepted: `.50` resolves again, at its exact
           // truth 56, genus 0, one component, symmetric difference 0. Both
           // claims in that paragraph still hold - what changed is that the
           // chart-zero rim qualification no longer reaches it first.
           Want{"reflex.notch.50", nullptr, 56.0},
           Want{"reflex.notch.51", nullptr, 56.0},
           // FALSIFICATION CONTROL - not this class, still fails.
           Want{"reflex.ell.30", "kEdgeWalkArrives", 0.0},
           Want{"reflex.ell.31", nullptr, 26.375},
           // FALSIFICATION CONTROL - not this class, still fails.
           Want{"reflex.mirror.9", "kEdgeWalkArrives", 0.0},
           Want{"reflex.mirror.33", nullptr, 57.125},
           Want{"reflex.mirror.34", nullptr, 56.0},
           Want{"reflex.mirror.58", nullptr, 56.75},
           // The output is EXACTLY 56; only the truth mesh reads
           // 55.999999999999993. See the block above this test.
           Want{"reflex.mirror.59", nullptr, 56.0},
       }) {
    const b3pose::Pose* pose = Find(w.name);
    ASSERT_NE(pose, nullptr) << w.name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    printf("%-18s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", w.name,
           rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
           rec.raisedAt.c_str());
    if (w.assertion == nullptr) {
      EXPECT_TRUE(rec.resolved) << w.name;
      EXPECT_EQ(rec.volume, w.volume) << w.name;
      EXPECT_EQ(rec.raisedAt, "") << w.name;
    } else {
      EXPECT_FALSE(rec.resolved) << w.name;
      if (rec.Raised()) {
        EXPECT_NE(rec.raisedAt.find(w.assertion), std::string::npos)
            << w.name << " " << rec.raisedAt;
      }
    }
  }
}

// THE ONE FIELD THE PAIR DIFFERS IN, CHECKED ON THE INPUT rather than asserted
// in prose. In both poses the part's reflex corner `(2,2,2)` lies on the box's
// `y = 2` face, which is coincident and SAME-FACING with the part's own `y = 2`
// notch wall. In `.26` it lies on that face's triangulation DIAGONAL - one
// exact zero - and in `.27` it lies strictly INSIDE one of the two triangles -
// no zeros.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the corner were outside the
// box's face in `.27`, or on its RIM, the zero count would be -1 or the corner
// would be shared by two triangles of the same stratum, and the cause would be
// somewhere else entirely.
TEST(NotchFourth, TheCornerIsOnThePartnersDiagonalInTheControlAndInsideIt) {
  struct Case {
    const char* name;
    int wantZeros;  // 1 = on the diagonal, 0 = strictly inside a triangle
  };
  for (const Case& c :
       {Case{"reflex.notch.26", 1}, Case{"reflex.notch.27", 0}}) {
    const b3pose::Pose* pose = Find(c.name);
    ASSERT_NE(pose, nullptr) << c.name;
    const Impl in = b3pose::PoseInput(*pose);
    const manifold::Box box = pose->parts[1].shape.BoundingBox();
    const vec3 corner(2, 2, 2);
    // The box's `y = 2` face is its own `y` maximum, and it faces `+y` - the
    // same direction as the part's `y = 2` notch wall, whose material is
    // BELOW it. That is what makes the contact same-facing.
    ASSERT_EQ(box.max.y, 2.0) << c.name;
    int hits = 0;
    int zeros = -2;
    for (size_t t = 0; t < in.NumTri(); ++t) {
      const int tri = static_cast<int>(t);
      bool allBox = true;
      bool allOnPlane = true;
      for (const int k : {0, 1, 2}) {
        const vec3& p = in.vertPos_[in.halfedge_.Start(3 * tri + k)];
        allBox = allBox && IsBoxVert(box, p);
        allOnPlane = allOnPlane && p.y == 2.0;
      }
      if (!allBox || !allOnPlane) continue;
      const vec3 n = TriNormal(in, tri);
      ASSERT_TRUE(n.x == 0 && n.z == 0 && n.y > 0) << c.name << " tri " << tri;
      const int z = ZerosInTriangle(in, tri, corner, 1);
      if (z < 0) continue;  // outside this triangle of the face
      ++hits;
      zeros = z;
      printf("%-18s tri %3d of the box's y=2 face carries (2,2,2), zeros=%d\n",
             c.name, tri, z);
    }
    // ON THE DIAGONAL the corner is carried by BOTH triangles; strictly inside,
    // by exactly one. That count is itself the stratum.
    EXPECT_EQ(hits, c.wantZeros == 1 ? 2 : 1) << c.name;
    EXPECT_EQ(zeros, c.wantZeros) << c.name;
  }
}

// THE REFLEX CORNER IS A CORNER OF THE TRUTH SOLID IN THE WITNESS, so dropping
// it is wrong and not a matter of convention. `wMinus` is the winding just
// inside the sheet at a source vertex, `Plus()` DERIVES the other side as
// `wMinus - 1`, and `Include` keeps the vertex when exactly one of the two is
// `>= 1`. The operator labels `(2,2,2)` with `wMinus = 2` in `reflex.notch.27`,
// so it reads the outside as 1 and drops the corner.
//
// WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the notch octant read
// anything but 0, `Plus = 1` would be defensible and the drop would be right.
// It reads 0, and it reads 0 in the RESOLVING control too.
TEST(NotchFourth, TheReflexCornerIsACornerOfTheTruthInBothPoses) {
  const double e = 0.0625;  // 2^-4, exact, and far wider than any tolerance.
  for (const char* name : {"reflex.notch.26", "reflex.notch.27"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const Impl in = b3pose::PoseInput(*pose);
    for (const int sx : {-1, 1})
      for (const int sy : {-1, 1})
        for (const int sz : {-1, 1}) {
          const vec3 q(2 + sx * e, 2 + sy * e, 2 + sz * e);
          const manifold::Vec<int> w =
              in.PointWinding(manifold::VecView<const vec3>(&q, 1));
          printf("%-18s (%+d,%+d,%+d) winding=%d\n", name, sx, sy, sz, w[0]);
          // The part is `Cube(4)` with `[2,4]^3` bitten out, so the `(+,+,+)`
          // octant at `(2,2,2)` is the notch - outside the part - and the box
          // does not reach it (its `y` maximum is exactly 2).
          if (sx > 0 && sy > 0 && sz > 0) {
            EXPECT_EQ(w[0], 0) << name << " the notch octant is outside";
          } else {
            EXPECT_GE(w[0], 1) << name;
            EXPECT_LE(w[0], 2) << name;
          }
        }
  }
}

// THE FALSIFIER FOR THE INTERIOR-STRATUM ARM, BUILT BY `cru-notch-fifth`
// (2026-08-13) BECAUSE `cru-interior-land` LANDED THAT ARM AND SAID PLAINLY IT
// HAD NOT BUILT THE INPUT THAT WOULD SHOW ITS SCOPE TOO WIDE.
//
// WHAT WOULD SHOW IT TOO WIDE. The arm zeroes the winding step at a source
// edge's own endpoint when that endpoint's OWN STAR carries a face coincident
// and SAME-FACING with the pierced one, now also when the endpoint lands
// STRICTLY INSIDE one of the pierced face's triangles. The input that breaks it
// is a rising edge at such a corner that GENUINELY LEAVES A THIRD SOLID there -
// the arm would zero a real transition.
//
// THE CONSTRUCTION is `ARisingEdgeAtACoincidentSameFacingCornerIsADeclaredGap`
// (`b3_remove_overlaps3_test`) MOVED OFF THE DIAGONAL, and that is the only
// difference. Same one-shell `part` (a 4x4x2 slab under a 4x2x2 block, so the
// reflex edge `(2,0,2) -> (6,0,2)` is real geometry and `(2,0,2)` is one vertex
// of one mesh), same 2x2x2 `box` flush UNDER the slab's top plane with the same
// `+z` facing, same truth volume 52. The box is at `y = -1.5` instead of `y =
// -1`, which moves `(2,0,2)` off its top face's triangulation diagonal and
// STRICTLY INSIDE one of the two triangles - the stratum the landed arm added.
// The rising edge `(2,0,2) -> (2,0,4)` still leaves the box at that vertex:
// just below is inside it and just above is outside, checked below with
// `PointWinding` on the box alone rather than argued.
//
// *** AND THE ANSWER IS THE SAME AS THE DIAGONAL VERSION'S: THIS INPUT CANNOT
// DECIDE IT. *** It fails an assertion with the arm and WITHOUT it - measured
// by `cru-notch-fifth` on one build with the arm behind a temporary env gate,
// the SAME assertion either way (`kEdgeWalkArrives` when that was measured,
// `kFacePairSegmentParity` since `cru-claude-narrowewa` narrowed it), and by
// the diagonal twin above it which fails at the base too. A falsifier has to be
// an input the operator gets RIGHT and the change gets WRONG; this one was
// already wrong, so it accuses nothing. WHAT IT WOULD HAVE SAID IF THE SCOPE
// WERE TOO WIDE: resolved at 52 with the arm off, failed with it on. It said
// failed both ways.
//
// SO IT IS PINNED AS A DECLARED GAP AT TODAY'S BEHAVIOUR WITH THE TARGET NAMED,
// exactly as its diagonal twin is. The day something resolves it this test REDS
// and the target is volume 52, symmetric difference 0, genus 0, one component.
// Do not delete the row - it is the only committed input of this shape, and it
// is the interior stratum's half of a pair.
TEST(NotchFourth, ARisingEdgeInsideAPartnerTriangleIsADeclaredGap) {
  const manifold::Manifold slab =
      manifold::Manifold::Cube(vec3(4.0, 4.0, 2.0)).Translate(vec3(2, -2, 0));
  const manifold::Manifold block =
      manifold::Manifold::Cube(vec3(4.0, 2.0, 2.0)).Translate(vec3(2, 0, 2));
  const manifold::Manifold part = slab + block;
  ASSERT_EQ(part.Volume(), 48.0);
  ASSERT_EQ(part.Decompose().size(), 1u);
  // THE ONE DIFFERENCE FROM THE DIAGONAL TWIN: `-1.5` where that one has `-1`.
  const manifold::Manifold box =
      manifold::Manifold::Cube(vec3(2.0)).Translate(vec3(1, -1.5, 0));
  const b3pose::Pose pose{"notch5.interior.falsifier",
                          {{part, false}, {box, false}}};
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_TRUE(in.IsManifold());
  ASSERT_TRUE(in.Is2Manifold());

  // THE CORNER IS ONE VERTEX INDEX - two `Concat`ed shells would give that
  // position two indices and the star could not carry both faces.
  const vec3 corner(2.0, 0.0, 2.0);
  int cornerVert = -1;
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == corner) {
      EXPECT_EQ(cornerVert, -1) << "two vertex indices at (2,0,2)";
      cornerVert = static_cast<int>(v);
    }
  ASSERT_NE(cornerVert, -1);

  // THE CONTACT IS SAME-FACING, which is the arm's own condition.
  EXPECT_TRUE(manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame));

  // AND THE CORNER IS IN THE STRATUM THIS TEST EXISTS FOR: strictly inside ONE
  // triangle of the box's `z = 2` top face, not on its diagonal and not on its
  // rim. `hits == 1` is the stratum - on a diagonal BOTH triangles carry it.
  const manifold::Box bb = box.BoundingBox();
  ASSERT_EQ(bb.max.z, 2.0);
  int hits = 0;
  int zeros = -2;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const int tri = static_cast<int>(t);
    bool allBox = true;
    bool allOnPlane = true;
    for (const int k : {0, 1, 2}) {
      const vec3& p = in.vertPos_[in.halfedge_.Start(3 * tri + k)];
      allBox = allBox && IsBoxVert(bb, p);
      allOnPlane = allOnPlane && p.z == 2.0;
    }
    if (!allBox || !allOnPlane) continue;
    const vec3 n = TriNormal(in, tri);
    ASSERT_TRUE(n.x == 0 && n.y == 0 && n.z > 0) << "tri " << tri;
    const int z = ZerosInTriangle(in, tri, corner, 2);
    if (z < 0) continue;
    ++hits;
    zeros = z;
    printf("box top tri %3d carries (2,0,2), zeros=%d\n", tri, z);
  }
  EXPECT_EQ(hits, 1) << "on the diagonal both triangles carry it";
  EXPECT_EQ(zeros, 0) << "0 = strictly inside, 1 = on the diagonal";

  // AND THE RISING EDGE REALLY DOES LEAVE THE BOX AT THAT VERTEX - checked on
  // the BOX ALONE with a shipped winding query, not argued from coordinates.
  // WHAT THIS WOULD SAY IF THE CLAIM WERE FALSE: if the box did not reach the
  // corner, or reached past it, the two readings would be equal and the
  // suppressed transition would be imaginary.
  const Impl boxOnly = b3pose::PoseInput(b3pose::Pose{"box", {{box, false}}});
  const double e = 0.0625;  // 2^-4, exact, far wider than any tolerance.
  const vec3 below(2.0, 0.0, 2.0 - e);
  const vec3 above(2.0, 0.0, 2.0 + e);
  const manifold::Vec<int> wBelow =
      boxOnly.PointWinding(manifold::VecView<const vec3>(&below, 1));
  const manifold::Vec<int> wAbove =
      boxOnly.PointWinding(manifold::VecView<const vec3>(&above, 1));
  EXPECT_EQ(wBelow[0], 1) << "just below the corner is inside the box";
  EXPECT_EQ(wAbove[0], 0) << "just above the corner is outside the box";

  const manifold::Manifold truth = b3pose::TruthSolid(pose);
  ASSERT_EQ(truth.Volume(), 52.0);
  ASSERT_EQ(truth.Decompose().size(), 1u);

  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  printf("interior falsifier: resolved=%d out=%.17g raise=[%s]\n",
         rec.resolved ? 1 : 0, rec.volume, rec.raisedAt.c_str());
  // *** PROMOTED by `cru-claude-landmove`, 2026-10-24 (owner-approved landing
  // bookkeeping): THE DECLARED GAP CLOSED UNDER THE PER-PART MOVE, and the row
  // now asserts the target its own message named - volume 52, symmetric
  // difference 0, genus 0, one component. The name is an address. ***
  EXPECT_TRUE(rec.raisedAt.empty()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.volume, 52.0);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.components, 1);
}

// LANE SCAFFOLDING - runs ONE pose named by `B3_POSE`, so a temporary trace in
// the operator prints one pose's list and not the whole arm's.
TEST(NotchFourth, OnePose) {
  const char* want = getenv("B3_POSE");
  if (want == nullptr) GTEST_SKIP();
  const b3pose::Pose* pose = Find(want);
  ASSERT_NE(pose, nullptr) << want;
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  printf("%-18s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", want,
         rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
         rec.raisedAt.c_str());
}
