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

// THE COLLINEAR FAN EDGE AT A SAME-FACING COINCIDENCE, GRADED
// (`cru-reflex-screen2`, 2026-08-14). `cru-reflex-screen` named this as its
// second next dissection and asked ONE question about it:
//
//     "`cru-dyadic-chord`'s fix is scoped to `coplanarCount == 2 &&
//      seg.AlongRim()`; grade whether that scope is what excludes this."
//
// **IT IS NOT, AND THE ROWS THAT CARRY THE MISSING CHORDS DO NOT MATCH THAT
// SCOPE AT ALL.** Measured at `c1babca1` on `reflex.notch.112`, which by then
// had only THREE odd face-pair segments left (`{18,32}`, `{24,35}`, `{26,32}`)
// and ZERO odd source edges - the mutual-overhang four the first screen listed
// beside them are closed.
//
// THE GEOMETRY. Write A for the notch part `[0,4]^3 \ (2,4]^3` and B for the
// box `[2,4] x [1,3] x [1,3]`. In the plane `x = 4` both parts have a face and
// both face `+x`, so this is a SAME-FACING coincident overlap - a genuine
// overlap, not a touch. In `(y,z)` A's face is the L `{y <= 2 or z <= 2}`
// inside `[0,4]^2`, fan-triangulated about its reflex corner `(2,2)`; B's is
// the square `[1,3]^2` split by the diagonal `y + z = 4`. A's fan edge
// `(2,2)-(4,0)` and B's diagonal `(1,3)-(3,1)` lie on ONE line, which is the
// configuration `cru-dyadic-chord` closed for two square diagonals.
//
// THE TWO MISSING CHORDS both end at A's fan apex `(4,2,2)`, and the rows that
// carry them are NOT the collinear ones:
//
//   source edge (4,2,2)->(4,2,4)  vs B's diagonal triangle   ->  {18,32}
//   source edge (4,2,2)->(4,4,2)  vs B's diagonal triangle   ->  {26,32}
//
// Each has ONE coplanar face and its clip runs through the pierced triangle's
// INTERIOR, so `coplanarCount == 2 && seg.AlongRim()` is false on both. The
// rows that DO match that scope - A's fan edge against B's triangles, and B's
// diagonal against A's four fan triangles - all arrive with `i12 == 0`, so they
// never reach `AppendRowDelivery` where the branch lives. The branch's own
// comment already said so ("in every one the collinear row exists with
// `i12 == 0`, so it never arrives here"); this file measures it on a committed
// pose.
//
// WHAT ACTUALLY EXCLUDES THEM IS RETENTION. `x12` is zero on both, and the one
// retention route that did not multiply by `x12` was `FusedChordRow` (since
// deleted), which was reached only through `ChordHandsOverAcrossTheRim` ->
// `CoplanarContactFace` -
// and that predicate sets a bit only for an incident face whose source normal
// OPPOSES the pierced face's. At a SAME-FACING coincidence it is 0 by
// construction, so no route can retain these chords. Measured on the same pose:
// the ANTI-facing contact at `x = 2` reaches `FusedChordRow` and is retained;
// the same-facing one at `x = 4` is not.
//
// TWO REPAIR CANDIDATES WERE MEASURED AND BOTH ARE REFUTED, whole ledger of
// 1,770 in RELEASE against a 1,357 control:
//
//   drop any in-plane row whose clip ends at a BURIED source vertex   1,275
//   (-82)
//   ... the same, only where `FusedChordRow` would not have kept it   1,309
//   (-48)
//
// So the buried-end chord is LOAD BEARING in ~50 poses and the incoherence here
// is not reachable by dropping rows. Full record:
// `.claude/lane-reports/cru-reflex-screen2-notebook.md`.

#include <algorithm>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;
namespace la = linalg;

const b3pose::Pose& Named(const std::vector<b3pose::Pose>& poses,
                          const char* name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return p;
  ADD_FAILURE() << "no pose " << name;
  static const b3pose::Pose kNone;
  return kNone;
}

/// The face normal a face's own three source vertices give, never
/// `faceNormal_`, which `SetNormalsAndCoplanar` tolerance-propagates. Unscaled:
/// every use below is a SIGN or an exact zero.
vec3 SourceNormal(const Impl& in, int tri) {
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
  return la::cross(in.vertPos_[in.halfedge_.Start(3 * tri + 1)] - p0,
                   in.vertPos_[in.halfedge_.Start(3 * tri + 2)] - p0);
}

/// Does the face on this side of `he` lie in `face`'s plane? The same exact
/// question `EdgeFaceInFacePlane` asks inside the operator, asked here from the
/// source coordinates so the fixture calls none of the machinery it grades.
bool SideIsInPlane(const Impl& in, int he, int face) {
  const vec3 n = SourceNormal(in, face);
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  for (const int c : {0, 1, 2})
    if (la::dot(n, in.vertPos_[in.halfedge_.Start(he - he % 3 + c)] - p0) !=
        0.0)
      return false;
  return true;
}

int CoplanarCount(const Impl& in, int edge, int face) {
  int n = 0;
  for (const int he : {edge, static_cast<int>(in.halfedge_.Pair(edge))})
    if (SideIsInPlane(in, he, face)) ++n;
  return n;
}

/// The halfedge running from `a` to `b`, by POSITION - the pose's face and
/// vertex indices are not stable across a change to the family or to the
/// ingest, and this lane has watched `file:line` and index citations drift.
int HalfedgeAt(const Impl& in, const vec3& a, const vec3& b) {
  for (size_t h = 0; h < in.halfedge_.size(); ++h)
    if (in.vertPos_[in.halfedge_.Start(h)] == a &&
        in.vertPos_[in.halfedge_.End(h)] == b)
      return static_cast<int>(h);
  return -1;
}

/// The face on exactly these three positions, in any rotation.
int FaceAt(const Impl& in, const vec3& a, const vec3& b, const vec3& c) {
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * t)];
    const vec3 p1 = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
    const vec3 p2 = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
    if ((p0 == a && p1 == b && p2 == c) || (p0 == b && p1 == c && p2 == a) ||
        (p0 == c && p1 == a && p2 == b))
      return static_cast<int>(t);
  }
  return -1;
}

/// The crossing row for this (halfedge, face), or -1. There is at most one:
/// `SelfIntersect12` writes one record per admitted pair.
int RowFor(const manifold::Intersections& x, int edge, int face) {
  for (size_t k = 0; k < x.p1q2.size(); ++k)
    if (x.p1q2[k][0] == edge && x.p1q2[k][1] == face)
      return static_cast<int>(k);
  return -1;
}

/// `(x,y,z) -> (y,z,x)`, applied `k` times - the exact integer rotation
/// `b3_remove_overlaps3_test` already uses for its frame twins.
manifold::MeshGL64 CycleAxes(manifold::MeshGL64 m, int k) {
  for (int r = 0; r < k; ++r)
    for (size_t i = 0; i + 2 < m.vertProperties.size(); i += 3) {
      const double x = m.vertProperties[i];
      m.vertProperties[i] = m.vertProperties[i + 1];
      m.vertProperties[i + 1] = m.vertProperties[i + 2];
      m.vertProperties[i + 2] = x;
    }
  return m;
}

bool HasVertex(const Impl& in, const vec3& p) {
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == p) return true;
  return false;
}

b3pose::Pose Turned(const b3pose::Pose& pose, int k) {
  b3pose::Pose out{pose.name, {}};
  for (const b3pose::PosePart& part : pose.parts)
    out.parts.push_back(
        {manifold::Manifold(CycleAxes(part.shape.GetMeshGL64(), k)),
         part.inward});
  return out;
}

}  // namespace

// THE SCOPE IS NOT WHAT EXCLUDES IT. Two rows, named by POSITION rather than by
// index, and each field the claim distinguishes takes both of its values inside
// this one test: `coplanarCount` reads 1 on the carriers and 2 on the collinear
// rows, and `AlongRim()` reads false on the carriers and true on the collinear
// ones. A fixture that only looked at one of the two pairs could not tell "the
// scope excludes them" from "the scope does not describe them".
TEST(ReflexScreen2,
     TheChordScopeDoesNotDescribeTheRowsThatCarryTheMissingEnds) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const Impl in = b3pose::PoseInput(Named(poses, "reflex.notch.112"));
  // B's `x = 4` triangle on the diagonal `y + z = 4`.
  const int bDiag = FaceAt(in, vec3(4, 3, 3), vec3(4, 1, 3), vec3(4, 3, 1));
  ASSERT_GE(bDiag, 0);
  const manifold::Intersections x = manifold::SelfIntersect12(in);

  // THE TWO CARRIERS - A's own rim edges out of the fan apex `(4,2,2)`, each
  // clipped by B's triangle to the chord that is missing an end.
  for (const vec3& far : {vec3(4, 2, 4), vec3(4, 4, 2)}) {
    SCOPED_TRACE(far.y);
    const int he = HalfedgeAt(in, vec3(4, 2, 2), far);
    ASSERT_GE(he, 0);
    const int k = RowFor(x, he, bDiag);
    ASSERT_GE(k, 0) << "the row exists - it is admitted and recorded";
    EXPECT_TRUE(b3pose::EdgeLiesInFacePlane(in, he, bDiag));
    const manifold::InPlaneSegment seg = manifold::InPlaneMeet(in, he, bDiag);
    EXPECT_TRUE(seg.ok) << "the clip is a real chord, not a touch";
    // THE TWO FIELDS THE BRIEF'S QUESTION IS ABOUT.
    EXPECT_EQ(CoplanarCount(in, he, bDiag), 1);
    EXPECT_FALSE(seg.AlongRim());
    // AND WHY NOTHING RETAINS IT: `x12` is zero, so every route but
    // `FusedChordRow` multiplies by zero, and that one is scoped to an
    // ANTI-parallel contact by `CoplanarContactFace`.
    EXPECT_EQ(x.x12[k], 0);
  }

  // THE COLLINEAR ROWS - A's fan edge `(4,4,0)->(4,2,2)` against B's triangle,
  // and B's diagonal against A's fan triangle across that same line. These DO
  // match the scope, and they are exactly the rows nothing retains either.
  const int fanEdge = HalfedgeAt(in, vec3(4, 4, 0), vec3(4, 2, 2));
  ASSERT_GE(fanEdge, 0);
  const int kFan = RowFor(x, fanEdge, bDiag);
  ASSERT_GE(kFan, 0);
  const manifold::InPlaneSegment fan =
      manifold::InPlaneMeet(in, fanEdge, bDiag);
  EXPECT_EQ(CoplanarCount(in, fanEdge, bDiag), 2);
  EXPECT_TRUE(fan.AlongRim());
  EXPECT_EQ(x.x12[kFan], 0);
}

// THE CONTACT IS SAME-FACING, WHICH IS THE FIELD THAT DECIDES WHETHER
// `FusedChordRow` CAN RUN AT ALL. Stated from the input's own normals, and with
// the ANTI-facing contact in the SAME pose beside it so the fixture is not
// uniformly degenerate in the field it distinguishes.
TEST(ReflexScreen2,
     TheCoincidenceAtTheFanApexIsSameFacingAndTheOneAtXTwoIsNot) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const Impl in = b3pose::PoseInput(Named(poses, "reflex.notch.112"));
  for (const double wall : {2.0, 4.0}) {
    SCOPED_TRACE(wall);
    bool same = false;
    bool anti = false;
    for (size_t s = 0; s < in.NumTri(); ++s) {
      const vec3 ns = SourceNormal(in, static_cast<int>(s));
      if (ns.y != 0.0 || ns.z != 0.0) continue;
      if (in.vertPos_[in.halfedge_.Start(3 * s)].x != wall) continue;
      for (size_t t = s + 1; t < in.NumTri(); ++t) {
        const vec3 nt = SourceNormal(in, static_cast<int>(t));
        if (nt.y != 0.0 || nt.z != 0.0) continue;
        if (in.vertPos_[in.halfedge_.Start(3 * t)].x != wall) continue;
        if (ns.x * nt.x > 0.0) same = true;
        if (ns.x * nt.x < 0.0) anti = true;
      }
    }
    // `x = 4` is A's L against B's square, both facing `+x`. `x = 2` is A's
    // reflex wall against B's `x = 2` face, which point opposite ways.
    EXPECT_EQ(same, true);
    EXPECT_EQ(anti, wall == 2.0);
  }
}

// AND THE CROSSING LIST AT THIS SAME-FACING CONTACT IS FRAME DEPENDENT, WHICH
// NO ROW OF THE 1,770-POSE LEDGER CAN SEE - the corpus holds no rotated
// variants, so a defect that only shows up under an exact integer rotation is
// invisible to the whole sweep.
//
// **THESE THREE NUMBERS ARE PINNED AS THE CURRENT WRONG STATE.** Equivariance
// is a property of the SOLID: `CycleAxes` is an exact integer isometry, so all
// three frames are one solid and the three counts MUST be equal. They are not.
// A lane that makes them equal must update this test, which is the point of
// pinning them rather than leaving the class unnamed.
//
// The committed `RemoveOverlaps3.TheInPlaneCrossingListIsTheSameInEveryFrame`
// is green and does not cover this: its fixtures are ANTI-parallel glued boxes
// and the slit ring, and the clip criterion that made those frame-invariant
// decides RECORD EXISTENCE, not `x12` - which is what retention multiplies by.
//
// The answer the operator publishes IS the same in all three frames (the
// pass-through, volume 64 against a truth of 58), so the pose-level bit alone
// would report equivariance. The disagreement is one level down.
TEST(ReflexScreen2, TheCrossingListDiffersInThreeExactFramesOfOneSolid) {
  // THE VECTOR IS HELD, NOT THE REFERENCE. `ReflexPoses()` returns by value,
  // so a reference bound to an element of the temporary dangles - it
  // segfaulted inside `GetMeshGL64` before this line was written this way.
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const b3pose::Pose& pose = Named(poses, "reflex.notch.112");
  // RE-PINNED 2026-08-23 by `cru-claude-land8`, frame 0 only, 35 -> 36, landing
  // the transverse midpoint substitute in `Shadow01`. **THE THREE ARE STILL
  // UNEQUAL AND STILL PINNED AS THE CURRENT WRONG STATE** - that arm closes the
  // RENUMBERING covariance failure on the four-bar ring and does not close this
  // ROTATION-frame one, and on this pose it widens the spread from 4 to 5. Said
  // here rather than left for a reader to infer, because the two levers get
  // confused. Note that under lane-preamble 8.858045 an unequal INTERMEDIATE
  // crossing count across frames is not itself a failure - the bar is an
  // answer, a volume within tolerance and valid topology - so this line is a
  // named open question rather than a red the operator owes. The two
  // shape-level assertions in the loop below did NOT move: this pose refuses in
  // all three frames at a truth volume of 58, before and after.
  const int expect[3] = {36, 31, 33};
  for (const int k : {0, 1, 2}) {
    SCOPED_TRACE(k);
    const b3pose::Pose turned = Turned(pose, k);
    const Impl in = b3pose::PoseInput(turned);
    // THE ROTATION IS REALLY IN THE INPUT, AND THE BOUNDING BOX CANNOT SAY SO
    // - the notch part is `[0,4]^3` minus a corner, so its box is
    // `CycleAxes`-invariant and a box check would pass on three copies of one
    // mesh. The witness is the BOX PART's corner `(2,1,1)`, whose image is a
    // position no other frame holds.
    EXPECT_EQ(in.NumTri(), b3pose::PoseInput(pose).NumTri());
    const vec3 corner[3] = {vec3(2, 1, 1), vec3(1, 1, 2), vec3(1, 2, 1)};
    for (const int j : {0, 1, 2})
      EXPECT_EQ(HasVertex(in, corner[j]), j == k) << "corner " << j;
    EXPECT_EQ(static_cast<int>(manifold::SelfIntersect12(in).p1q2.size()),
              expect[k]);
    const b3pose::PoseRecord rec = b3pose::RunPose(turned);
    EXPECT_FALSE(rec.resolved);
    EXPECT_EQ(rec.truthVolume, 58.0);
  }
}

// ---------------------------------------------------------------------------
// THE ROUTE, THE TIE AND THE LAYER (`cru-samefacing-route`, 2026-08-14). This
// lane verified the gap above on its own instruments, and two of its three
// findings CORRECT the reading directly above.
//
// ONE - THE GAP IS REAL AND SHARPER THAN "NO ROUTE RETAINS IT". `i12` is
// written at exactly THREE sites in `RemoveOverlaps3D` and nowhere else (every
// later consumer takes `const Vec<int>&`). The edge walk writes `-x12`; the
// third-face cut writes `-x12` and can only fire on an ORDINARY pierce row that
// serves an ALREADY-retained chord, so it can never START one; `FusedChordRow`
// writes `1` and is the only chart-free route. All three of that one's
// disjuncts ran through `CoplanarContactFace` (the fuse that set `covered[he]`
// is since deleted). So at a same-facing
// coincidence the ONLY live route is the walk, and the walk asks `x12`.
//
// TWO - THE TRIM IS DECIDED BY A CHART TIE, MEASURED ACROSS AN EXACT ISOMETRY.
// At an exactly coincident contact every one of `x12`'s five terms is a tie,
// and there are TWO tie conventions, of which the one-operand policy patched
// only the first: `TieCoincidentSheet::VertBelowFace`, which is `Kernel02`'s
// forward branch and is REACHED only when the shared plane is transverse to the
// `+z` ray; and `Shadow01`'s `dir` plus `Kernel11`'s `dirP - dirQ` branch,
// which are upstream's CROSS-MESH conventions with no coincident-sheet scope
// and are all that is left when the plane contains the ray. Under the three
// axis-cycle frames the wall sits on `x = 4`, `z = 4` and `y = 4`, so only
// frame 1 reaches the first tie - and `0`, `2` and `1` of the two apex carriers
// are retained. `i03` at the apex is `0` in all three.
//
// THREE - AND IT SEPARATES TWO DEFECTS THE `35/31/33` PIN ABOVE CONFLATES. The
// IN-PLANE stratum is frame-INVARIANT at 23 rows (15 same-facing, 8
// anti-facing) - the clip criterion works. The whole of `35/31/33` is the
// TRANSVERSE stratum, `12/8/10`, and every transverse row in all three frames
// is a GRAZE with zero ordinary pierces, which is the class `Kernel11`'s own
// comment says cannot be repaired at that tie.
//
// FOUR - AND THE RETENTION HYPOTHESIS IS ITSELF REFUTED. Two arms were measured
// over the whole ledger of 1,770 in RELEASE against a 1,357 control: retaining
// EVERY in-plane row whose walk threshold fires reads 1,313 (-44, 2 gained),
// and the same scoped to `coplanarCount == 1` reads 1,352 (**-5, ZERO
// gained**). The scoped arm gives both carriers `i12 = 1` at this pose and
// `{18,32}` and
// `{26,32}` STAY ODD while two more open. The reason: `named0 = 0` on both
// carriers whether or not they are retained, because the clip end at the fan
// apex is a source vertex with `i03 == 0` and `InPlaneEndIsNamed` (since
// deleted) drops it. THE
// FIRST DIVERGENCE IS NOT AT RETENTION - it is what `i03` says about the fan
// apex, one layer above. Full record:
// `.claude/lane-reports/cru-samefacing-route-notebook.md`.

namespace {
/// `(x,y,z) -> (y,z,x)` applied `k` times to ONE position - the scalar twin of
/// `CycleAxes`, so a fixture can name a point in frame 0 and ask for its image.
vec3 TurnedPoint(vec3 p, int k) {
  for (int r = 0; r < k; ++r) p = vec3(p.y, p.z, p.x);
  return p;
}
}  // namespace

// THE TWO STRATA MOVE DIFFERENTLY UNDER AN EXACT INTEGER ROTATION, AND THE
// COMMITTED `35/31/33` PIN CANNOT TELL THEM APART. Both values of the
// distinguished field are in this one test: a count that IS frame-invariant
// beside one that is NOT.
TEST(ReflexScreen2, TheInPlaneStratumIsFrameInvariantAndTheTransverseOneIsNot) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const b3pose::Pose& pose = Named(poses, "reflex.notch.112");
  // RE-PINNED 2026-08-23 by `cru-claude-land8`, frame 0 only, 12 -> 13, landing
  // the transverse midpoint substitute in `Shadow01`. **THIS TEST IS THE
  // SHARPEST EVIDENCE IN THE TREE THAT THAT ARM'S `!edgeInFacePlane` SCOPE DOES
  // WHAT IT SAYS**: it splits one pose's crossing list with the shipped
  // `CrossingStratumOf` (since deleted, now the test-side in-plane test), and
  // the three in-plane numbers below - `inPlane` 23,
  // `same` 15, `anti` 8 - are BYTE-UNCHANGED in all three frames while only
  // this transverse one moves. The `35/31/33` pin above moved by exactly the
  // same one row, so the two lines still say the same thing. Still pinned as
  // the current wrong state, and still unequal.
  const int expectTransverse[3] = {13, 8, 10};
  for (const int f : {0, 1, 2}) {
    SCOPED_TRACE(f);
    const Impl in = b3pose::PoseInput(Turned(pose, f));
    const manifold::Intersections x = manifold::SelfIntersect12(in);
    int inPlane = 0, same = 0, anti = 0, transverse = 0;
    for (size_t k = 0; k < x.p1q2.size(); ++k) {
      const int he = x.p1q2[k][0];
      const int face = x.p1q2[k][1];
      if (!b3pose::EdgeLiesInFacePlane(in, he, face)) {
        ++transverse;
        continue;
      }
      ++inPlane;
      // The facing of the COPLANAR incident face against the pierced one, from
      // the source coordinates - the same sign `ContactMask` forms, asked here
      // without calling it.
      double dot = 0.0;
      for (const int side : {he, static_cast<int>(in.halfedge_.Pair(he))})
        if (SideIsInPlane(in, side, face))
          dot = la::dot(SourceNormal(in, side / 3), SourceNormal(in, face));
      EXPECT_NE(dot, 0.0);
      if (dot > 0.0)
        ++same;
      else
        ++anti;
    }
    // FRAME-INVARIANT - three equal numbers, and they are the ones a lane
    // reading the pin above would expect to be the moving part.
    EXPECT_EQ(inPlane, 23);
    EXPECT_EQ(same, 15);
    EXPECT_EQ(anti, 8);
    // NOT FRAME-INVARIANT, and this is where all of 35/31/33 lives. PINNED AS
    // THE CURRENT WRONG STATE: equivariance is a property of the SOLID, so
    // three exact frames owe one number. A lane that makes them agree updates
    // this line.
    EXPECT_EQ(transverse, expectTransverse[f]);
  }
}

// AND THE RETENTION OF A SAME-FACING IN-PLANE CHORD FOLLOWS THE CHART, NOT THE
// SOLID. Every one of `x12`'s terms is an exact tie at a coincident contact, so
// the answer is whichever tie the chart reaches - and only the frame that puts
// the wall PERPENDICULAR to the `+z` ray reaches the one-operand policy's own
// `TieCoincidentSheet::VertBelowFace`.
//
// `x12 != 0` IS retention for these rows and the test above is why: no
// chart-free route is open at a same-facing contact, which the next test pins
// on the same pose.
TEST(ReflexScreen2, TheSameFacingRetentionIsDecidedByAChartTieAcrossFrames) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const b3pose::Pose& pose = Named(poses, "reflex.notch.112");
  // Frame 0 names: A's fan apex, the two rim edges out of it, and B's diagonal
  // triangle. Every other frame is their exact image.
  const vec3 apex(4, 2, 2);
  const vec3 far[2] = {vec3(4, 2, 4), vec3(4, 4, 2)};
  const vec3 diag[3] = {vec3(4, 3, 3), vec3(4, 1, 3), vec3(4, 3, 1)};
  // PINNED AS THE CURRENT WRONG STATE. One solid, three exact integer frames,
  // and the same two chords are retained 0, 2 and 1 times.
  const int expect[3][2] = {{0, 0}, {1, 1}, {1, 0}};
  for (const int f : {0, 1, 2}) {
    SCOPED_TRACE(f);
    const Impl in = b3pose::PoseInput(Turned(pose, f));
    const int bDiag = FaceAt(in, TurnedPoint(diag[0], f),
                             TurnedPoint(diag[1], f), TurnedPoint(diag[2], f));
    ASSERT_GE(bDiag, 0);
    const manifold::Intersections x = manifold::SelfIntersect12(in);
    for (const int c : {0, 1}) {
      SCOPED_TRACE(c);
      const int he =
          HalfedgeAt(in, TurnedPoint(apex, f), TurnedPoint(far[c], f));
      ASSERT_GE(he, 0);
      const int k = RowFor(x, he, bDiag);
      ASSERT_GE(k, 0) << "the row exists in every frame - the clip criterion "
                         "is what records it, and that IS frame-invariant";
      EXPECT_TRUE(b3pose::EdgeLiesInFacePlane(in, he, bDiag));
      EXPECT_EQ(CoplanarCount(in, he, bDiag), 1);
      EXPECT_EQ(x.x12[k] != 0 ? 1 : 0, expect[f][c]);
    }
  }
}

// NO CHART-FREE ROUTE IS OPEN AT A SAME-FACING CONTACT, and the ANTI-facing
// contact in the SAME pose is what proves the instrument can say otherwise.
// `CoplanarContactFace` is the single comparison all three of `FusedChordRow`'s
// disjuncts run through, so its answer IS whether the one route that does not
// multiply by `x12` can fire.
TEST(ReflexScreen2, NoChartFreeRetentionRouteIsOpenAtASameFacingContact) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const Impl in = b3pose::PoseInput(Named(poses, "reflex.notch.112"));
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  int same = 0, anti = 0;
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int he = x.p1q2[k][0];
    const int face = x.p1q2[k][1];
    if (!b3pose::EdgeLiesInFacePlane(in, he, face)) continue;
    double dot = 0.0;
    for (const int side : {he, static_cast<int>(in.halfedge_.Pair(he))})
      if (SideIsInPlane(in, side, face))
        dot = la::dot(SourceNormal(in, side / 3), SourceNormal(in, face));
    ASSERT_NE(dot, 0.0);
    const bool contact =
        manifold::CoplanarContactFace(in, he, face) ||
        manifold::CoplanarContactFace(in, in.halfedge_.Pair(he), face);
    if (dot > 0.0) {
      ++same;
      EXPECT_FALSE(contact) << "a same-facing coincidence never opens the "
                               "chart-free route - the mask bit needs an "
                               "incident face whose normal OPPOSES this one";
    } else {
      ++anti;
      EXPECT_TRUE(contact) << "and the anti-facing one always does, which is "
                              "what makes this fixture able to disagree";
    }
  }
  EXPECT_EQ(same, 15);
  EXPECT_EQ(anti, 8);
}
