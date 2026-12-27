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

// THE SAFE PAIR'S THIRD GAP (`cru-claude-pairgaps`, 2026-10-10), REPAIRED BY
// `cru-claude-cornerweld` (2026-10-12). It was committed RED in its own binary
// so a green target would not turn red, went green, and is gated by name
// (`pairgaps-third` in `.claude/scripts/b3-named-gates.tsv`). Its test was
// re-pinned failing since; the test's own header says what it pins today.
//
// `a2e4166a` landed two halves of one repair. `AppendTwoFaceDelivery` withholds
// the charge to a pair whose two source triangles meet in at most a point, and
// the `byPos` weld keys a row at its own edge's source vertex `V` by that
// vertex (`SourceVertexOccurrence`). Each alone is `+0 / -191`, so they must
// act on the same rows. `RemoveOverlaps3.AFalseNonzeroAtATouchingVertexSplits
// NeitherHalf` is the first way they split - a rounded plane test - and it is
// repaired. THIS IS THE SECOND, AND IT NEEDS NO ROUNDED PREDICATE AT ALL.
//
// THE INPUT, 8 triangles and 3 crossings. Tetrahedron `A` = `(p0, p1, p2, D)`
// with face `F = (p0, p1, p2)`; tetrahedron `B` = `(b0, b1, b2, V)` with its
// apex `V` at the CENTROID of `F` and its base outside `A`, so `B` touches `A`
// at `V` alone. Integer coordinates; `V` is exactly in `F`'s plane and the
// binary64 height reads exactly zero. It is `RemoveOverlaps3.AnExactTouching
// VertexStillTakesBothHalves`'s shape from the same first-hit search, a few
// trials on.
//
// WHAT HAPPENED, dissected with the probe held at
// `.claude/lane-reports/cru-claude-pairgaps-probe.patch`. The input says the
// three source edges of `B` ending at `V` meet `F`'s plane only at `V`, and
// the plane test agrees, so all six two-face pairs are withheld - correctly,
// each pair meets in exactly the point `V`. But `Kernel12` CONSTRUCTS each
// row's point, and only ONE of the three lands on `V`'s bits; the other two
// are one ulp off it (`706.99999999999955` against `707`, `-5418.0000000000009`
// against `-5418`). The weld's admission started from bit equality
// (`SourceEndpointAtPoint`), so it joined one row and said no to two, and with
// their phantom pieces withheld nothing stitched them:
// `kFaceBagsCloseIntoCycles`. With both halves switched back to their
// pre-`a2e4166a` answer, the same binary resolved the pose at its truth.
//
// THE REPAIR, under the owner's ruling of 2026-10-11 that a crossing the INPUT
// proves is an input corner takes that corner's own stored coordinates. Each
// of the three rows' edges has exactly one endpoint in `F`'s plane - `V` - so
// `SourceVertexOccurrence` names `V` from the input alone, the weld keys all
// three by `V`'s bits and `V`'s class, and their slots sit at `vertPos_[V]`.
// The two one-ulp points are not compared to anything and are not "snapped":
// the input says where the crossing is. Read at the probe
// (`.claude/lane-reports/cru-claude-cornerweld-probe.patch`): `V` is source
// vertex 5 with `i03 == 0`, the rows are edges `0->5`, `3->5`, `1->5` against
// face 4, and only the middle one was bit-equal.
//
// GRADED AGAINST THE TRUTH'S SURFACE IN EXACT ARITHMETIC, not only by volume
// (`ExpectPublishedSurfaceIsTheTruthsExactly`): the published mesh is eight
// triangles on eight vertices, every vertex an input integer point and every
// triangle covering its input face exactly once - `A` and `B` meet in the one
// point `V`, so the truth's surface is the input's own. The grader was made to
// fail on purpose before it was trusted: moving the published `V` by one ulp
// reds the vertex clause, swapping two published vertices reds the face clause.
// The two counts were stated here and checked nowhere until
// `cru-claude-flatedge` added them; each reds alone under a test-side break arm
// (an extra vertex at an input position reds only `NumVert`; a triangle
// published twice reds `NumTri` and the area clause).
//
// THE WITHHOLDING IS DECIDED PER PAIR, from the input, and must be: a pair
// receives one end from each of its two edges at `V`, so withholding row by row
// leaves it odd. So the weld had to join every row whose INPUT says it is at
// `V`, whatever bits the kernel built - which is the repair.

#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "../src/shared.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {

using manifold::Manifold;
using manifold::vec3;
using Impl = Manifold::Impl;
using Int = __int128;
namespace la = manifold::la;

struct I3 {
  Int x, y, z;
};
I3 Of(const vec3& p) {
  return {static_cast<Int>(p.x), static_cast<Int>(p.y), static_cast<Int>(p.z)};
}
I3 Sub(const I3& a, const I3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
I3 Cross(const I3& a, const I3& b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
int Sign(Int v) { return v > 0 ? 1 : v < 0 ? -1 : 0; }
int HeightSign(const vec3& q, const vec3& a, const vec3& b, const vec3& c) {
  const I3 n = Cross(Sub(Of(b), Of(a)), Sub(Of(c), Of(a)));
  const I3 d = Sub(Of(q), Of(a));
  return Sign(n.x * d.x + n.y * d.y + n.z * d.z);
}

const vec3 kP[3] = {vec3(-110451, 7973, -132399), vec3(-36586, -239501, 56578),
                    vec3(-204797, 215274, 77942)};
const vec3 kD(128078, 84319, 22319);
const vec3 kB[3] = {vec3(-139998, -20473, 3190), vec3(-144534, -7713, 1695),
                    vec3(-140909, -14988, -9248)};
const vec3 kV(-117278, -5418, 707);

b3pose::Pose ThePose() {
  return b3pose::Pose{"pairgaps.third",
                      {{b3pose::Tet(kP[0], kP[1], kP[2], kD), false},
                       {b3pose::Tet(kB[0], kB[1], kB[2], kV), false}}};
}

// THE PUBLISHED SURFACE IS THE TRUTH'S SURFACE, IN EXACT INTEGER ARITHMETIC.
// `A` and `B` meet in the single point `V`, so the truth solid's surface is all
// eight input faces. The grade: every published vertex is one of the eight
// input vertices' stored coordinates (so neither one-ulp point survives);
// every published triangle lies in the closed triangle of one input face with
// the same facing; and per input face, the published triangles' doubled vector
// areas sum to that face's own. No published coordinate is rounded here - all
// of them are asserted to be input integers first.
void ExpectPublishedSurfaceIsTheTruthsExactly(const Impl& out) {
  std::vector<std::array<vec3, 3>> faces;
  const vec3 a[4] = {kP[0], kP[1], kP[2], kD};
  const vec3 b[4] = {kB[0], kB[1], kB[2], kV};
  const Impl in = b3pose::PoseInput(ThePose());
  for (size_t f = 0; f < in.NumTri(); ++f)
    faces.push_back({in.vertPos_[in.halfedge_.Start(3 * f)],
                     in.vertPos_[in.halfedge_.Start(3 * f + 1)],
                     in.vertPos_[in.halfedge_.Start(3 * f + 2)]});
  ASSERT_EQ(faces.size(), 8u);
  // THE COUNTS THE HEADER CLAIMS, checked rather than stated
  // (`cru-claude-flatedge`). Each reds on its own under a test-side break arm:
  // one extra vertex at an input position passes every clause below and fails
  // only `NumVert`; one triangle published twice fails `NumTri` (and, since its
  // face is then covered twice, the area clause too).
  EXPECT_EQ(out.NumVert(), 8u);
  EXPECT_EQ(out.NumTri(), 8u);
  for (size_t v = 0; v < out.NumVert(); ++v) {
    bool isInput = false;
    for (const vec3& q : a) isInput = isInput || out.vertPos_[v] == q;
    for (const vec3& q : b) isInput = isInput || out.vertPos_[v] == q;
    ASSERT_TRUE(isInput) << "published vertex " << v
                         << " is not an input vertex";
  }
  std::vector<I3> area(faces.size(), I3{0, 0, 0});
  for (size_t t = 0; t < out.NumTri(); ++t) {
    const I3 c[3] = {Of(out.vertPos_[out.halfedge_.Start(3 * t)]),
                     Of(out.vertPos_[out.halfedge_.Start(3 * t + 1)]),
                     Of(out.vertPos_[out.halfedge_.Start(3 * t + 2)])};
    const I3 nt = Cross(Sub(c[1], c[0]), Sub(c[2], c[0]));
    int home = -1;
    for (size_t f = 0; f < faces.size() && home < 0; ++f) {
      const I3 p[3] = {Of(faces[f][0]), Of(faces[f][1]), Of(faces[f][2])};
      const I3 nf = Cross(Sub(p[1], p[0]), Sub(p[2], p[0]));
      const I3 par = Cross(nt, nf);
      if (par.x != 0 || par.y != 0 || par.z != 0) continue;
      if (nt.x * nf.x + nt.y * nf.y + nt.z * nf.z <= 0) continue;
      bool inside = true;
      for (const I3& q : c) {
        const I3 d = Sub(q, p[0]);
        if (nf.x * d.x + nf.y * d.y + nf.z * d.z != 0) inside = false;
        for (const int i : {0, 1, 2}) {
          const I3 e = Cross(Sub(p[(i + 1) % 3], p[i]), Sub(q, p[i]));
          if (e.x * nf.x + e.y * nf.y + e.z * nf.z < 0) inside = false;
        }
      }
      if (inside) home = static_cast<int>(f);
    }
    ASSERT_GE(home, 0) << "published triangle " << t
                       << " lies in no input face with its facing";
    area[home] = {area[home].x + nt.x, area[home].y + nt.y,
                  area[home].z + nt.z};
  }
  for (size_t f = 0; f < faces.size(); ++f) {
    const I3 p[3] = {Of(faces[f][0]), Of(faces[f][1]), Of(faces[f][2])};
    const I3 nf = Cross(Sub(p[1], p[0]), Sub(p[2], p[0]));
    EXPECT_TRUE(area[f].x == nf.x && area[f].y == nf.y && area[f].z == nf.z)
        << "input face " << f << " is not covered exactly once";
  }
}

}  // namespace

// RED before `cru-claude-cornerweld`, at `kFaceBagsCloseIntoCycles` in
// DEBUG+ASSERT and as `resolved == false` in every build. Everything before the
// last block held then too, and is what makes the red attributable: the rows
// still MISS `V`'s bits (`rowsAtV == 1`) and the repair does not change that -
// it changes what the weld does with them.
//
// *** RE-PINNED FAILING 2026-10-20 (`cru-claude-kerneltie`), AS A COST OF THE
// *** OWNER'S RULING OF THAT DAY. *** (Its name then ended `...Resolves`;
// `cru-claude-tieclean` renamed it for what it does now.) The weld's
// "does this row sit at `V`" no longer reads the exact HEIGHT of `V` over `F`
// (zero here) - an OR over three origins of it was ruled voting - but the
// KERNEL'S OWN TIE (`Intersections::tie12`). Here the kernel's height at `V`
// is `z02 = 706.99999999998545` against `V.z = 707`: no tie, so by the kernel
// the crossing is strictly inside each edge and it constructed all three
// points. Nothing names `V`, nothing is withheld, and the three positions are
// three cuts at or one ulp from `V`: `Non-manifold edge! Not an even number of
// points` (`boolean_result.cpp`, the edge-point pairing). It is the same class
// as `RemoveOverlaps3.AFalseNonzeroFromEveryCornerLeavesMixed24Rotation
// Dependent`'s `mixed24` cell, whose kernel height rounds the other way and
// whose points land ON `V`'s bits.
//
// IF THIS GOES RED, THAT IS THE WIN: it resolved. Restore the four
// assertions below the `withheld` line to the truth (`resolved`, `!wrong`,
// volume, symmetric difference 0, the exact surface grade) and say what named
// the rows at `V`.
TEST(PairGapsThird, AnExactTouchingVertexWhoseRowsMissItsBitsFailsToResolve) {
  // THE INPUT, EXACTLY: integers, `V` in `F`'s plane, `D` behind `F`, `B`'s
  // base in front of it, `V` strictly inside `F`.
  for (const vec3& q : {kP[0], kP[1], kP[2], kD, kB[0], kB[1], kB[2], kV})
    for (const int k : {0, 1, 2}) ASSERT_EQ(q[k], std::trunc(q[k]));
  EXPECT_EQ(HeightSign(kV, kP[0], kP[1], kP[2]), 0);
  EXPECT_LT(HeightSign(kD, kP[0], kP[1], kP[2]), 0);
  for (const vec3& b : kB) EXPECT_GT(HeightSign(b, kP[0], kP[1], kP[2]), 0);
  const I3 n = Cross(Sub(Of(kP[1]), Of(kP[0])), Sub(Of(kP[2]), Of(kP[0])));
  for (const int i : {0, 1, 2}) {
    const I3 c =
        Cross(Sub(Of(kP[(i + 1) % 3]), Of(kP[i])), Sub(Of(kV), Of(kP[i])));
    EXPECT_GT(Sign(c.x * n.x + c.y * n.y + c.z * n.z), 0) << "edge " << i;
  }

  const Impl in = b3pose::PoseInput(ThePose());
  int face = -1, vert = -1;
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v] == kV) vert = static_cast<int>(v);
  for (size_t f = 0; f < in.NumTri(); ++f) {
    int hits = 0;
    for (const int c : {0, 1, 2})
      for (const vec3& q : kP)
        hits += in.vertPos_[in.halfedge_.Start(3 * f + c)] == q;
    if (hits == 3) face = static_cast<int>(f);
  }
  ASSERT_GE(face, 0);
  ASSERT_GE(vert, 0);
  // THE BINARY64 PLANE TEST AGREES WITH THE INPUT - no rounded predicate is
  // involved in this gap.
  const vec3& c0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3& c1 = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
  const vec3& c2 = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
  EXPECT_TRUE(manifold::PointInTrianglePlane(
      in.vertPos_[vert], la::cross(c1 - c0, c2 - c0), c0, c1, c2));
  // THE KERNEL'S ROWS: three, on `B`'s three edges at `V`, and only one of
  // them on `V`'s bits. The kernel's tie names `V` on none of them, so no
  // two-face pair is withheld (it was all six while the height named `V`).
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  int rows = 0, rowsAtV = 0, withheld = 0;
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int e = x.p1q2[k][0];
    if (x.p1q2[k][1] != face) continue;
    if (in.halfedge_.Start(e) != vert && in.halfedge_.End(e) != vert) continue;
    ++rows;
    if (x.v12[k] == kV) ++rowsAtV;
    withheld += 2 - static_cast<int>(
                        manifold::SegmentEndpointFacePairs(in, e, face).size());
  }
  EXPECT_EQ(rows, 3);
  EXPECT_EQ(rowsAtV, 1);
  EXPECT_EQ(withheld, 0);

  // THE PIN. Resolved at the truth before `a2e4166a`, red after it, resolved
  // at the truth again with the input-proven corner, and failing again since
  // the corner is read off the kernel's tie (see the header).
  Impl published;
  const b3pose::PoseRecord rec =
      b3pose::RunPose(ThePose(), nullptr, &published);
  EXPECT_FALSE(rec.resolved);
  if (rec.resolved) ExpectPublishedSurfaceIsTheTruthsExactly(published);
}
