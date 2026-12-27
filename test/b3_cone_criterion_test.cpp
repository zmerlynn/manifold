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
//
// THE CONE CRITERION, MEASURED AGAINST THE SHIPPED DELIVERY -
// `.claude/lane-reports/CONE-TEST-DESIGN.md` (`cru-cone-design`, 2026-08-11),
// built by `cru-cone-build` the same day.
//
// THE CRITERION, stated in its own terms rather than as a copy of the shipped
// spelling: at the crossing point `P`, the meet of triangles `X` and `Y` leaves
// `P` along a direction admitted by BOTH triangles' local cones, and each cone
// is bounded by the halfedges of that triangle which touch `P` - TWO of them
// when `P` is a CORNER, one when `P` is inside a halfedge. The delivery is real
// exactly when some direction is admitted by both.
//
// `MeetLeavesBothFaces` (`src/boolean_result.cpp`) USED TO TEST ONE HALFEDGE
// PER FACE, so at a corner it tested a HALF-PLANE strictly larger than the cone
// and over-admitted. It takes the corner's second bound now, through the `at`
// argument, and the numbers below moved with it: the four graze deliveries that
// bounded no arc are gone and the four that bound one are kept. The counts are
// stated as GRADES of that decision, so weakening the cone reds them from the
// other side.
//
// THE PROBE IS BUILT TO BE ABLE TO DISAGREE (lane-preamble section 7). Three
// independent verdicts per delivered pair:
//   * the shipped delivery itself, through `SegmentEndpointFacePairs`;
//   * the LOCAL cone above;
//   * the GLOBAL "these two triangles meet in at most a point" that
//     `b3_pointcontact_delivery_test` already uses - a different expression of
//     a different quantity, which for two CONVEX sets sharing `P` must agree
//     with the local cone.
// It also runs the STRICT cone, where a direction running exactly ALONG a
// bounding halfedge is rejected. That variant is what the design does NOT do,
// and the assertion below records why: it rejects every delivery on this pose,
// including the ones that bound a real arc.

#include <algorithm>
#include <cstdio>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "../src/shared.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::vec3;
namespace la = linalg;

// The plate `[0,4]x[0,4]x[0,2]` with the block `[1,3]x[1,3]x[2,4]` standing on
// it - `TwoBoxesFaceToFaceWithAnOverhang`'s on-diagonal position. Two of the
// block's bottom corners, `(1,3,2)` and `(3,1,2)`, land exactly on the plate's
// top-face triangulation diagonal `x + y = 4`.
Impl OverhangInput() {
  const b3pose::Pose pose{
      "overhang",
      {{Manifold::Cube(vec3(4, 4, 2)), false},
       {Manifold::Cube(vec3(2, 2, 2)).Translate(vec3(1, 1, 2)), false}}};
  return b3pose::PoseInput(pose);
}

int FindVert(const Impl& in, vec3 p) {
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == p) return static_cast<int>(v);
  return -1;
}

int FindHalfedge(const Impl& in, vec3 a, vec3 b) {
  const int va = FindVert(in, a);
  const int vb = FindVert(in, b);
  for (size_t e = 0; e < in.halfedge_.size(); ++e)
    if (in.halfedge_.Start(e) == va && in.halfedge_.End(e) == vb)
      return static_cast<int>(e);
  return -1;
}

/// The shipped spelling of "which way does this halfedge's own face lie",
/// `cross(faceNormal, dir(he))`.
vec3 IntoFace(const Impl& in, int he) {
  const vec3 t =
      in.vertPos_[in.halfedge_.End(he)] - in.vertPos_[in.halfedge_.Start(he)];
  return la::cross(in.faceNormal_[he / 3], t);
}

/// Which halfedges of `tri` bound its local cone at `p` - the ones `p` touches.
/// Two when `p` is a corner, one when `p` is strictly inside a halfedge, none
/// when `p` is off the boundary. Exact on this pose's integer coordinates.
std::vector<int> ConeEdges(const Impl& in, int tri, vec3 p) {
  std::vector<int> out;
  for (const int c : {0, 1, 2}) {
    const int h = 3 * tri + c;
    const vec3 a = in.vertPos_[in.halfedge_.Start(h)];
    const vec3 b = in.vertPos_[in.halfedge_.End(h)];
    if (a == p || b == p) {
      out.push_back(h);
      continue;
    }
    if (la::cross(b - a, p - a) == vec3(0.0) && la::dot(p - a, b - a) > 0.0 &&
        la::dot(p - b, a - b) > 0.0)
      out.push_back(h);
  }
  return out;
}

/// The cone criterion. `strict` rejects a direction running exactly along a
/// bounding halfedge; the design's policy is `strict = false`. Returns +1/-1
/// for the admitted direction along `cross(nX, nY)`, 0 for an isolated contact,
/// and 2 when BOTH are admitted (which on this pose means `cross(nX, nY)` is
/// itself zero - the coplanar pair, where the shipped test reads UNDECIDED).
int ConeDirection(const Impl& in, int x, int y, vec3 p, bool strict) {
  const vec3 d = la::cross(in.faceNormal_[x], in.faceNormal_[y]);
  int found = 0;
  for (const int s : {1, -1}) {
    bool ok = true;
    for (const int t : {x, y})
      for (const int h : ConeEdges(in, t, p)) {
        const double v = la::dot(static_cast<double>(s) * d, IntoFace(in, h));
        if (strict ? !(v > 0.0) : v < 0.0) ok = false;
      }
    if (ok) found = found == 0 ? s : 2;
  }
  return found;
}

/// How many corners of `tri` lie in `face`'s plane, and on which sides.
void SidesOf(const Impl& in, int face, int tri, int* on, int* pos, int* neg) {
  *on = *pos = *neg = 0;
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3 n = la::cross(in.vertPos_[in.halfedge_.Start(3 * face + 1)] - p0,
                           in.vertPos_[in.halfedge_.Start(3 * face + 2)] - p0);
  for (const int j : {0, 1, 2}) {
    const double h =
        la::dot(n, in.vertPos_[in.halfedge_.Start(3 * tri + j)] - p0);
    if (h == 0.0)
      ++*on;
    else if (h > 0.0)
      ++*pos;
    else
      ++*neg;
  }
}

/// `b3_pointcontact_delivery_test`'s GLOBAL test, unchanged: do these two
/// triangles meet in at most a point? Sufficient, not complete.
bool AtMostAPoint(const Impl& in, int a, int b) {
  for (const std::pair<int, int>& o :
       {std::make_pair(a, b), std::make_pair(b, a)}) {
    int on = 0, pos = 0, neg = 0;
    SidesOf(in, o.first, o.second, &on, &pos, &neg);
    if (on <= 1 && (pos == 0 || neg == 0)) return true;
  }
  return false;
}

/// Is `he` a triangulation diagonal INSIDE one flat sheet - its two faces in
/// one plane, facing the same way? The test-side spelling of the question
/// `HalfedgeIsFlat` asks in `src/`, from source coordinates only.
bool FlatDiagonal(const Impl& in, int he) {
  const int pair = in.halfedge_.Pair(he);
  const auto normalOf = [&in](int tri) {
    const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
    return la::cross(in.vertPos_[in.halfedge_.Start(3 * tri + 1)] - p0,
                     in.vertPos_[in.halfedge_.Start(3 * tri + 2)] - p0);
  };
  if (la::dot(normalOf(he / 3), normalOf(pair / 3)) <= 0.0) return false;
  int on = 0, pos = 0, neg = 0;
  SidesOf(in, he / 3, pair / 3, &on, &pos, &neg);
  return on == 3;
}

// EVERY DELIVERY AT THE TWO DIAGONAL CORNERS, three ways.
//
// *** REINSTATED BY `cru-claude-landmove` (review finding 7), with its strata
// read test-side. *** The shipped delivery is now the two-face rule for every
// record, so the pairs graded below are that rule's. The expected numbers are
// the ones this test held at `a2b19a773`, the cone criterion's truth on the
// UNMOVED input. Where they differ it is the deleted graze and star delivery
// that is missing, and the red says so. MEASURED at `cru-claude-landmove`: the
// graze rows deliver 8 pairs (pinned 4) of which the cone rejects 6 (pinned
// 0), and the in-loop cross-check reds on `{10,20}` and `{3,15}`, where the
// test-side cone reads 0 and `AtMostAPoint` reads false. Those two pairs were
// never delivered before, so the two test-side instruments had not been
// asked about them. A KNOWN FAILURE.
//
// The rows are the block's two vertical edges rising off the plate's diagonal,
// each against every face of the mesh whose boundary contains the corner and
// whose plane is the contact plane `z = 2`.
TEST(ConeCriterion, TheLocalConeAndTheGlobalPointContactAgreeOnEveryDelivery) {
  const Impl in = OverhangInput();
  int delivered[2] = {0, 0};
  int rejected[2] = {0, 0};
  int keptStrict = 0;
  int flatSecondBound = 0;
  int creaseSecondBound = 0;
  // Deliveries naming the SOURCE EDGE'S OWN TWO FACES - see the block below the
  // counts. Neither of this test's two criteria can reject one, so it is
  // counted here rather than left invisible.
  int adjacency = 0;
  for (const vec3& p : {vec3(1, 3, 2), vec3(3, 1, 2)}) {
    const int edge = FindHalfedge(in, p, p + vec3(0, 0, 2));
    ASSERT_GE(edge, 0);
    printf("\n=== corner (%g,%g,%g)  source edge he%d  faces f%d f%d\n", p.x,
           p.y, p.z, edge, edge / 3, in.halfedge_.Pair(edge) / 3);
    // Both of the source edge's faces have the corner AS A CORNER. That is the
    // configuration the half-plane test cannot see.
    for (const int he : {edge, in.halfedge_.Pair(edge)}) {
      EXPECT_EQ(ConeEdges(in, he / 3, p).size(), 2u)
          << "f" << he / 3 << " should touch the point at a corner";
      // THE SECOND BOUND, and whether the direction the cone rejects leaves
      // this triangle across a FLAT diagonal of its own sheet. Where it does,
      // the arc continues on the NEIGHBOURING pair and nothing in the four-face
      // enumeration can name it - the under-fill this design leaves standing.
      const int other = in.halfedge_.Start(he) == FindVert(in, p)
                            ? manifold::PrevHalfedge(he)
                            : manifold::NextHalfedge(he);
      printf("  X f%d second bound he%d -> f%d flatDiagonal=%d\n", he / 3,
             other, in.halfedge_.Pair(other) / 3, FlatDiagonal(in, other));
      if (FlatDiagonal(in, other))
        ++flatSecondBound;
      else
        ++creaseSecondBound;
    }
    for (size_t f = 0; f < in.NumTri(); ++f) {
      const int face = static_cast<int>(f);
      if (face == edge / 3 || face == in.halfedge_.Pair(edge) / 3) continue;
      if (ConeEdges(in, face, p).empty()) continue;
      if (in.faceNormal_[face].z == 0.0) continue;
      // WHERE THE POINT SITS ON THE PIERCED FACE, read test-side from the
      // input (`CrossingStratumOf`, which this used to call, is deleted with
      // the strata the operator no longer reads). `ConeEdges` names the
      // face's halfedges through `p`: ONE when `p` is inside a halfedge (the
      // GRAZE), TWO when `p` is a corner. Bucket 0 is the graze.
      const size_t through = ConeEdges(in, face, p).size();
      EXPECT_TRUE(through == 1 || through == 2) << "f" << face;
      const int bucket = through == 1 ? 0 : 1;
      printf("  pierced f%d %s\n", face, bucket == 0 ? "graze" : "corner");
      for (const std::pair<int, int>& q :
           manifold::SegmentEndpointFacePairs(in, edge, face)) {
        const int cone = ConeDirection(in, q.first, q.second, p, false);
        const int strict = ConeDirection(in, q.first, q.second, p, true);
        const bool point = AtMostAPoint(in, q.first, q.second);
        printf("    DELIVERED {%d,%d} cone=%+d strict=%+d atMostAPoint=%d\n",
               q.first, q.second, cone, strict, point);
        ++delivered[bucket];
        if (cone == 0) ++rejected[bucket];
        if (strict != 0) ++keptStrict;
        if ((q.first == edge / 3 && q.second == in.halfedge_.Pair(edge) / 3) ||
            (q.second == edge / 3 && q.first == in.halfedge_.Pair(edge) / 3))
          ++adjacency;
        // THE CROSS-CHECK. Two convex triangles sharing `P` meet in a segment
        // through `P`, so "no direction leaves `P` into both" and "the two
        // triangles meet in at most a point" are the same fact reached by two
        // different expressions.
        EXPECT_EQ(cone == 0, point)
            << "pair {" << q.first << "," << q.second << "} at (" << p.x << ","
            << p.y << "," << p.z << ")";
      }
    }
  }
  // THE GRAZE ROWS - four of them, two per corner, because the two top
  // triangles share the grazed diagonal and enumerate the same four faces.
  // Each named TWO pairs of which exactly ONE bounds no arc, and now names the
  // one. **THIS IS THE GRADE OF THE CORNER ARM AND IT IS TWO-SIDED**: 8 and 4
  // is the defect this file was written to pin, and any number other than 4 and
  // 0 means the shipped delivery and the criterion have stopped agreeing -
  // more delivered is the over-admission coming back, fewer is a cone that
  // rejects an arc it should keep.
  EXPECT_EQ(delivered[0], 4);
  EXPECT_EQ(rejected[0], 0);
  // THE VERTEX-STRATUM ROWS. **THIS BLOCK USED TO READ 8 AND 6 AND SAY "this
  // design does not enter that stratum" - IT DOES NOW** (`cru-claude-landchunk`
  // landed the D3 star product, re-pinned by `cru-claude-repin` 2026-08-27).
  //
  // 6 OF 8 BOUNDING NO ARC BECAME 0 OF 12, and the ZERO is the load-bearing
  // half. `rejected[1]` counts deliveries the cone criterion says bound NO ARC,
  // so it is the same statement the graze bucket makes one line up: **every
  // delivery at this stratum bounds a real arc.** The in-loop cross-check
  // `EXPECT_EQ(cone == 0, point)` grades all twelve against the independent
  // global test as well, and passes on all twelve.
  //
  // The count is the enumeration and the 0 is the criterion. **More delivered
  // with a nonzero `rejected` is the over-admission coming back, and fewer
  // delivered is a cone or a fan walk that drops a real arc end.** Either way,
  // read the printout above before changing a number here.
  //
  // **12 IS NOW 4, AND THE PRINTOUT WAS READ** (`cru-claude-inertstrata`). The
  // eight that left are exactly the adjacency deliveries the block below
  // names, and they left because the `2 x k` product stopped forming that key
  // at all - not because a cone changed its mind. `rejected[1]` is still 0 and
  // the in-loop `EXPECT_EQ(cone == 0, point)` still passes on every delivery,
  // so the criterion's own grade is unmoved; what shrank is what it is asked
  // about. Base and tip in ONE binary against a base-source library:
  //
  //     base  f5: {5,10} {10,11} {10,11}   f19: {10,11} {10,11} {5,10}
  //           f5: {14,15} {14,15} {15,19}  f19: {15,19} {14,15} {14,15}
  //     tip   f5: {5,10}                   f19: {5,10}
  //           f5: {15,19}                  f19: {15,19}
  EXPECT_EQ(delivered[1], 4);
  EXPECT_EQ(rejected[1], 0);
  // **AND HERE IS WHAT NEITHER CRITERION IN THIS FILE CAN SEE, PINNED SO IT IS
  // NOT INVISIBLE.** Eight of those twelve name the SOURCE EDGE'S OWN TWO
  // FACES - `{f10,f11}` at one corner and `{f14,f15}` at the other, each
  // delivered twice because both of those faces lie in the pierced vertex's
  // fan, so the `2 x k` product reaches the same key once in each order. Two
  // faces sharing a source halfedge meet ALONG it, and the sibling test below
  // already says that **is not an arrangement arc**. The cone admits that
  // direction and `AtMostAPoint` is false, so `rejected[1]` cannot count it.
  //
  // IT WAS A DECLARED GAP WITH A NAMED OWNER, AND **THE PREDICTION IN THIS
  // BLOCK CAME TRUE - BUT NOT FROM THE OWNER IT NAMED.** It said "when the
  // stand-down lands this number goes to 0 and `delivered[1]` to 4". Both
  // landed, at `cru-claude-inertstrata`, and **the CREASE STAND-DOWN is still
  // held and unlanded**. So the attribution is corrected here rather than left
  // to read as history.
  //
  // WHAT ACTUALLY CLOSED IT, and it is one condition rather than a policy. The
  // paragraph above had the mechanism exactly right - "each delivered twice
  // because both of those faces lie in the pierced vertex's fan, so the
  // `2 x k` product reaches the same key once in each order" - and that is an
  // ENUMERATION defect, not a question about creases. `AppendRowDelivery`'s
  // guard now excludes `y` when it is EITHER face of the row's own source
  // edge, which subsumes the old `x == y` and is the ONLY key both orders of
  // the product can spell, so the enumeration is antisymmetric by
  // construction. Two faces sharing a source edge meet in exactly that edge -
  // the sibling test below already says that is not an arrangement arc - so
  // nothing is owed there and nothing is lost by not spelling it.
  //
  // WHY THAT MATTERS FOR THE STAND-DOWN, which remains a separate question:
  // the stand-down was held because it moves
  // `AGrazeThatMissesByOneSixteenthIsNotATrigger` from 128 to 272. **This
  // guard reaches the same 0 and 4 while moving that number to 112**, so the
  // cost that kept the stand-down held is not the price of closing this gap.
  // The whole-ledger diff is zero, the fixture still reads
  // `resolved=1 IsManifold=1 Is2Manifold=1 vol=40 truth=40 sym=0` through the
  // operator, and the stand-down's own question - whether a meet running along
  // a CREASE source edge should deliver - is untouched and still open.
  EXPECT_EQ(adjacency, 0);
  // AND THE CLOSED CONE IS LOAD BEARING. Under the strict variant nothing at
  // all survives, because at a corner the surviving arc RUNS ALONG the other
  // bounding halfedge - the block's own bottom edge - so its dot is exactly
  // zero. **Of the EIGHT deliveries this probe now sees the closed cone keeps
  // ALL EIGHT and the strict variant keeps NONE** (it read sixteen and none
  // while the adjacency keys were still enumerated, and six of twelve before
  // the star product landed), so rejecting on zero would delete every arc end
  // on this pose rather than six of them.
  EXPECT_EQ(keptStrict, 0);
  // AND THE TWO SECOND BOUNDS ARE OF TWO DIFFERENT KINDS, one per corner each
  // way. On the face whose delivery the criterion REJECTS the second bound is a
  // FLAT triangulation diagonal - the wall's own - so the arc continues into
  // the neighbouring triangle of the same sheet, on a pair the four-face
  // enumeration cannot name. On the face whose delivery it KEEPS the second
  // bound is a CREASE and the arc runs exactly along it, which is the zero the
  // closed cone must not reject. Both halves of the design's section 4.2 are in
  // these four numbers.
  EXPECT_EQ(flatSecondBound, 2);
  EXPECT_EQ(creaseSecondBound, 2);
}

// ---------------------------------------------------------------------------
// THE SECOND BOUND MUST BE ABLE TO DECIDE, NOT ONLY TO VETO - `cru-cone-enum`,
// 2026-08-12.
//
// `MeetLeavesBothFaces` signs ONE nominated halfedge per face and used to
// return UNDECIDED on `sx == 0 || sy == 0` BEFORE the corner arm ran, so the
// corner's second bound could only ever REJECT. Which of a corner's two bounds
// arrives as `heX` is decided by the caller's four-face enumeration - it is the
// source edge's own halfedge - and is not a property of the geometry, so a rule
// that gives up on that one halfedge's zero is answering a question about the
// enumeration. The criterion at the head of this file is the intersection of
// the CLOSED half-planes of every touching halfedge, and constraints `{0, +2}`
// are the half-plane of the second bound: they DECIDE.
//
// WHAT THIS GRADES, and it is three independent verdicts again rather than one
// implementation agreeing with itself:
//   * the LOCAL cone (`ConeDirection` above), over every face whose closed
//     triangle contains the point;
//   * ADJACENCY - two faces sharing a source halfedge meet ALONG it, which is
//     not an arrangement arc, and the cone admits that direction. Without this
//     filter the grade reports five phantom gaps per point.
//   * the shipped delivery, through `SegmentEndpointFacePairs` for every row of
//     the crossing list whose committed point IS the point.
//
// AND THE PAIRS IT RECOVERS WERE ALREADY ENUMERATED. At each witness the newly
// delivered pair is inside the four-face enumeration of a row that is already
// there - `dyadic.1` row `{he4, f4}` enumerates `{f1,f3} x {f4,f0}` and `(0,3)`
// is in it. So this is NOT the missing star enumeration of
// `VERTEX-PIERCE-DESIGN.md` 5.2; it is the criterion evaluated over the bound
// that decides.
//
// WHICH BUILD: measured identical in Release
// (`-DCMAKE_BUILD_TYPE=Release -DMANIFOLD_PAR=OFF`) and in DEBUG+ASSERT
// (`-DMANIFOLD_DEBUG=ON -DMANIFOLD_ASSERT=ON -DMANIFOLD_OPTIMIZED=ON`). Nothing
// here runs the operator to a verdict, so no assertion can raise and there is
// no macro to branch on - the numbers are source geometry and `faceNormal_`.

/// Does `p` lie in the CLOSED triangle `tri`? Exact, on source coordinates.
bool TouchesPoint(const Impl& in, int tri, vec3 p) {
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
  const vec3 p1 = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
  const vec3 p2 = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
  const vec3 n = la::cross(p1 - p0, p2 - p0);
  if (n == vec3(0.0)) return false;
  if (la::dot(n, p - p0) != 0.0) return false;
  return la::dot(n, la::cross(p1 - p0, p - p0)) >= 0.0 &&
         la::dot(n, la::cross(p2 - p1, p - p1)) >= 0.0 &&
         la::dot(n, la::cross(p0 - p2, p - p2)) >= 0.0;
}

bool ShareAHalfedge(const Impl& in, int a, int b) {
  for (const int c : {0, 1, 2})
    if (in.halfedge_.Pair(3 * a + c) / 3 == b) return true;
  return false;
}

struct ArcGrade {
  int arcWithPoint = 0;
  int arcWithoutPoint = 0;
  int pointWithoutArc = 0;
  std::vector<std::pair<int, int>> missing;
};

ArcGrade GradeIncidence(const Impl& in, vec3 p) {
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  std::vector<int> touch;
  for (size_t f = 0; f < in.NumTri(); ++f)
    if (TouchesPoint(in, static_cast<int>(f), p))
      touch.push_back(static_cast<int>(f));

  std::set<std::pair<int, int>> delivered;
  for (size_t k = 0; k < selfX.x12.size(); ++k) {
    if (selfX.x12[k] == 0) continue;
    if (!(selfX.v12[k] == p)) continue;
    for (const std::pair<int, int>& q : manifold::SegmentEndpointFacePairs(
             in, selfX.p1q2[k][0], selfX.p1q2[k][1]))
      delivered.insert(
          {std::min(q.first, q.second), std::max(q.first, q.second)});
  }

  ArcGrade g;
  for (size_t i = 0; i < touch.size(); ++i)
    for (size_t j = i + 1; j < touch.size(); ++j) {
      const int a = touch[i], b = touch[j];
      if (ShareAHalfedge(in, a, b)) continue;
      const int cone = ConeDirection(in, a, b, p, false);
      const bool got = delivered.count({std::min(a, b), std::max(a, b)}) > 0;
      const bool arc = cone == 1 || cone == -1;
      if (arc && got) ++g.arcWithPoint;
      if (arc && !got) {
        ++g.arcWithoutPoint;
        g.missing.push_back({std::min(a, b), std::max(a, b)});
      }
      if (!arc && got) ++g.pointWithoutArc;
    }
  return g;
}

const b3pose::Pose& NamedPose(const std::vector<b3pose::Pose>& poses,
                              const char* name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return p;
  ADD_FAILURE() << "pose " << name << " is not in its family";
  return poses.front();
}

// RE-PINNED 2026-08-23 by `cru-claude-land8`, landing the transverse midpoint
// substitute in `Shadow01` (`src/boolean3.cpp`). **TWO OF THE THREE WITNESSES
// STOP BEING FED AND THAT IS RECORDED HERE RATHER THAN SOFTENED.** The grades
// were `3 / 1 / 2` on all three; they are now `3 / 1 / 2` on `reflex.notch.0`,
// `0 / 4 / 2` on `dyadic.1` and `0 / 4 / 1` on `tee.corner`, so the
// expectations are per case instead of shared.
//
// THE DECODE, dissected rather than read off the counts. The grading loop
// filters rows by `x12 != 0` AND `v12 == p`, and the substitute does not move a
// point - it removes ROWS, all of them in the `kOnFaceHalfedge` graze stratum
// and none of them in-plane, measured through `CrossingStratumOf` (since
// deleted).
// `dyadic.1` goes 52 rows to 48 and `tee.corner` 26 to 22, while
// `reflex.notch.0` - the one of the three that RESOLVES at its exact truth -
// is character-identical and stays fully graded, as does the `cop.three.up.x`
// control at the bottom of this test. Neither moved pose changes its published
// answer: both already refuse at base and their ledger rows are identical
// before and after (`dyadic.1` vol 16 against a truth of 9, `tee.corner` vol 48
// against 40).
//
// WHAT IS GENUINELY LOST, SAID PLAINLY BECAUSE IT IS NOT BOOKKEEPING. On
// `tee.corner` face 15 goes from two graze records to ZERO, and one of them is
// a true crossing that ends up recorded nowhere: source edge `(0,0,0)-(0,4,2)`
// meets the plane `y = 2` of triangle `(0,2,4) (2,2,4) (0,2,0)` at exactly
// `(0,2,1)`, which lies on that triangle's `x = 0` boundary, and the face
// across that boundary holds no row for the edge either. Over the whole dyadic
// family the exact-rational census in
// `RemoveOverlaps3.TheBoundaryIncidenceCensusHoldsOnTheDyadicSweep` says this
// shape occurs nowhere - `grazeNobodyHasIt` is unmoved at 84 - so it is one
// witness and not a class, but it is a debt.
TEST(ConeCriterion, TheCornersSecondBoundDecidesAndDoesNotOnlyVeto) {
  struct Case {
    const char* pose;
    vec3 point;
    std::vector<b3pose::Pose> family;
    std::pair<int, int> recovered;
    int arcWithPoint;
    int arcWithoutPoint;
    int pointWithoutArc;
    size_t missing;
    /// Whether the pair `recovered` names still receives a point. When this is
    /// false the loop asserts the OPPOSITE - that the pair IS unfed - so a lane
    /// that feeds it again reds this test instead of passing silently.
    bool secondBoundStillFeeds;
  };
  const std::vector<Case> cases{
      // The pair each row's four-face enumeration already named and the wedge
      // used to call undecided, with the constraint values in the notebook:
      //   dyadic.1        d=(1,0,0)   f0 +2 | f3 {0, +2}  -> admits +1
      //   reflex.notch.0  d=(-1,0,0)  f4 -4 | f8 {0, -2}  -> admits -1
      //   tee.corner      the same shape at the tee's shared corner
      // `pointWithoutArc` 2 -> 1 on 2026-08-24 (`cru-claude-clipend`), and it
      // moved DOWN - one of the two pairs that carried a point without an arc
      // lost its row entirely, which is the same sentence `tee.corner` below
      // already carries. `dyadic.1` is `d = (0.25, 0, 0)`, a ONE-AXIS offset,
      // so it is the class the clip-end repair reaches: an in-plane row now
      // names the end of its clip that is not a source vertex of the mesh, and
      // a row whose only end was already an output vertex stops feeding a pair
      // it never bounded. `arcWithPoint` and `arcWithoutPoint` are UNMOVED at
      // 0 and 4, so the rule this test grades did not change - only the
      // over-fill count did.
      {"dyadic.1",
       vec3(0, 0, 0.25),
       b3pose::DyadicPoses(),
       {0, 3},
       0,
       4,
       1,
       4u,
       false},
      {"reflex.notch.0",
       vec3(0, 0, 2),
       b3pose::ReflexPoses(),
       {4, 8},
       3,
       1,
       2,
       1u,
       true},
      {"tee.corner",
       vec3(0, 0, 2),
       b3pose::CoplanarContactPoses(),
       {1, 10},
       0,
       4,
       1,
       4u,
       false},
  };
  for (const Case& c : cases) {
    const Impl in = b3pose::PoseInput(NamedPose(c.family, c.pose));
    const ArcGrade g = GradeIncidence(in, c.point);
    // On `reflex.notch.0`: THREE arc ends fed, ONE still unfed, TWO points on
    // pairs with no arc. The 3 and the 1 are the grade of the second-bound rule
    // and they are two-sided: 2 and 2 is the defect this test was written to
    // pin, and a 4 would mean the wedge had started admitting the pair that has
    // no arc. On the other two the grade is now 0 and 4, for the reason in the
    // paragraph above this test.
    EXPECT_EQ(g.arcWithPoint, c.arcWithPoint) << c.pose;
    EXPECT_EQ(g.arcWithoutPoint, c.arcWithoutPoint) << c.pose;
    // NOTHING INVENTED. This is the over-fill half, which the corner arm's VETO
    // already owns and which this rule must not reopen. It is UNMOVED at 2 on
    // `dyadic.1` and on `reflex.notch.0`; `tee.corner` reads 1 because one of
    // the pairs that carried a point without an arc lost its row entirely.
    EXPECT_EQ(g.pointWithoutArc, c.pointWithoutArc) << c.pose;
    // The pair that is still unfed on `reflex.notch.0` is cause (b) - the zero
    // falls on a face where the point is strictly INSIDE a halfedge, so there
    // is no second bound to ask and the meet runs exactly ALONG that source
    // edge. Named so that a lane repairing it knows which one it is.
    // EXPECT, NOT ASSERT: an ASSERT here returns from the whole test and the
    // other two witnesses go ungraded, which is the shape the lane preamble
    // warns about for a per-case loop.
    EXPECT_EQ(g.missing.size(), c.missing) << c.pose;
    bool recoveredIsUnfed = false;
    for (const std::pair<int, int>& m : g.missing)
      if (m == c.recovered) recoveredIsUnfed = true;
    if (c.secondBoundStillFeeds) {
      EXPECT_FALSE(recoveredIsUnfed)
          << c.pose << ": the pair the second bound decides is unfed again";
    } else {
      // PINNED AS AN OPEN DEFECT, not deleted. If a lane makes this pose fed
      // again this line reds and the table above must be updated - which is the
      // point of asserting the wrong state instead of dropping the case.
      EXPECT_TRUE(recoveredIsUnfed)
          << c.pose
          << ": the pair the second bound decides is fed again - the open"
             " defect was repaired for this pose, update the table";
    }
  }
  // THE CONTROL, AND IT IS THE REASON THIS IS NOT A ONE-SIDED FIXTURE. The same
  // configuration at `cop.three.up.x` is ALREADY fully fed - every arc end has
  // a point and no point sits on a pair without an arc - so a rule that simply
  // delivered more would red here.
  const Impl fed = b3pose::PoseInput(
      NamedPose(b3pose::CoplanarAdversaryPoses(), "cop.three.up.x"));
  const ArcGrade g = GradeIncidence(fed, vec3(2, 2, 4));
  EXPECT_EQ(g.arcWithPoint, 4);
  EXPECT_EQ(g.arcWithoutPoint, 0);
  EXPECT_EQ(g.pointWithoutArc, 0);
}
}  // namespace
