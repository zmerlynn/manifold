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

// AN IN-PLANE CUT END THAT ROUNDS ONTO ITS OWN EDGE'S ENDPOINT
// (`cru-claude-flatedge`, 2026-10-14).
//
// THE CLAIM IT REFUTES. `SourceVertexOccurrence`'s flat-edge route (both
// endpoints of the row's source edge in the pierced face's plane) compared the
// row's point with the two endpoints' bits, on the ground that "`InPlaneMeet`
// copies a clip end, it does not construct one". A CUT end is constructed:
// `InPlaneMeet` writes `a + t * (b - a)` wherever a halfedge of the face clips
// the edge, and `Kernel12` carries that end bit for bit. Here it rounds onto
// `a`'s bits while the true end is a different point, so the bits name `a` and
// the clip names no vertex - the two readings DISAGREE, checked exactly below.
//
// THE INPUT, in the plane `z = 0`, at `x, y` near `2^52` so the ulp there is 1.
// `A` is a square pyramid over `P0 Q P1 P2`, apex above, its bottom split by
// the diagonal `g = P0 -> P1` of direction `(2^32, 2^12)` into `F = P0 P1 P2`
// and `F' = P0 Q P1`. `B` is a tetrahedron whose base `a b e` lies in `z = 0`
// facing up, apex below - an anti-facing contact with `A`'s bottom. Its corner
// `a` sits ONE lattice cross product off `g`, on `F'`'s side: `2^-20` away. The
// base edge `a -> b` runs straight up into `F`, crossing `g` at
// `c = a + (0, 2^-20, 0)`, and `c` rounds to `a`. So the row `{a -> b, F}`
// carries a cut end whose bits are `a`'s, and the row `{a -> b, F'}` carries
// the clip `[a, c]` whose two ends have the SAME bits.
//
// WHAT HAPPENED, dissected at the weld (`.claude/lane-reports/cru-claude-
// flatedge-probe.patch`). Both rows' `c` ends were joined into `a`'s output
// vertex - one way each. The `F` row's end was named `a` by the bit route; the
// `F'` row's SECOND end (`c`, a cut end with no vertex name) had no class of
// its own and adopted `a`'s through the weld's `soleFan` rule, which joins an
// unnamed entry to the one class found at its position. Two true points became
// one output vertex and `kFaceBagsCloseIntoCycles` reported the open bag.
//
// THE REPAIR is the clip's own answer, read twice: the flat-edge route returns
// `seg.vert[mine]` (carried as `InPlaneSecondEnd::rowVert`), and a cut end does
// not adopt its OWN edge's endpoint's class by position. Each half alone leaves
// the pose failing at the same assertion; together it resolves at truth.
//
// THE CONTROL is the same pose with `a` moved `2^22` further from `g`, where
// `c` keeps bits of its own: it resolves before and after the repair, so the
// failure was the rounding coincidence and nothing else about the shape.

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

constexpr double kX0 = 4503599627370496.0;  // 2^52: the ulp of x and y is 1
constexpr double k2_10 = 1024.0, k2_12 = 4096.0, k2_20 = 1048576.0,
                 k2_24 = 16777216.0, k2_25 = 33554432.0, k2_30 = 1073741824.0,
                 k2_32 = 4294967296.0;

vec3 At(double x, double y, double z) { return vec3(kX0 + x, kX0 + y, z); }

const vec3 kP0 = At(0, 0, 0);
const vec3 kP1 = At(k2_32, k2_12, 0);
const vec3 kP2 = At(0, k2_32, 0);
const vec3 kQ = At(2 * k2_30, -2 * k2_30, 0);
const vec3 kApexA = At(k2_30, k2_30, k2_30);
const vec3 kB = At(k2_30 + 1, k2_10 + k2_25, 0);
const vec3 kE = At(k2_30 + k2_24 + 1, k2_10 - k2_24, 0);
const vec3 kApexB = At(k2_30 + k2_20, k2_10, -k2_24);
// `a`, one lattice cross product off `g` - or, for the control, `2^22` lower.
vec3 CornerA(bool control) {
  return At(k2_30 + 1, control ? k2_10 - 4 * k2_20 : k2_10, 0);
}

Manifold Solid(const std::vector<vec3>& v,
               const std::vector<std::array<int, 3>>& t) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  for (const vec3& p : v)
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  for (const auto& f : t)
    for (const int c : f) m.triVerts.push_back(c);
  if (Manifold(m).Volume() < 0.0)
    for (size_t i = 0; i + 2 < m.triVerts.size(); i += 3)
      std::swap(m.triVerts[i + 1], m.triVerts[i + 2]);
  return Manifold(m);
}

b3pose::Pose ThePose(bool control) {
  const Manifold a =
      Solid({kP0, kQ, kP1, kP2, kApexA},
            {{0, 2, 1}, {0, 3, 2}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}});
  const Manifold b = b3pose::Tet(CornerA(control), kB, kE, kApexB);
  return b3pose::Pose{control ? "flatedge.control" : "flatedge.roundsonto",
                      {{a, false}, {b, false}}};
}

// EXACT INTEGERS, in offsets from `(2^52, 2^52, 0)`: every input coordinate is
// an integer there, and every product below fits in 128 bits.
struct I3 {
  Int x, y, z;
};
I3 Of(const vec3& p) {
  return {static_cast<Int>(p.x - kX0), static_cast<Int>(p.y - kX0),
          static_cast<Int>(p.z)};
}
I3 Sub(const I3& a, const I3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
I3 Add(const I3& a, const I3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
I3 Cross(const I3& a, const I3& b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
Int Dot(const I3& a, const I3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
bool Zero(const I3& a) { return a.x == 0 && a.y == 0 && a.z == 0; }
bool Same(const I3& a, const I3& b) { return Zero(Sub(a, b)); }
using Tri = std::array<I3, 3>;
I3 Normal(const Tri& t) { return Cross(Sub(t[1], t[0]), Sub(t[2], t[0])); }
Int Gcd(Int a, Int b) {
  if (a < 0) a = -a;
  if (b < 0) b = -b;
  while (b != 0) {
    const Int r = a % b;
    a = b;
    b = r;
  }
  return a;
}
// The normal's DIRECTION, as the primitive integer vector along it. Comparing
// these instead of crossing two normals keeps every product inside 128 bits:
// normals here reach `2^65`, and a cross or dot of two of them would not.
I3 Direction(const I3& n) {
  const Int d = Gcd(Gcd(n.x, n.y), n.z);
  return d == 0 ? n : I3{n.x / d, n.y / d, n.z / d};
}
// `t` lies in the plane of `f` and faces the same way.
bool InPlaneOf(const Tri& t, const Tri& f) {
  const I3 n = Direction(Normal(f));
  for (const I3& p : t)
    if (Dot(n, Sub(p, f[0])) != 0) return false;
  return Same(Direction(Normal(t)), n);
}

// THE PUBLISHED SURFACE IS THE TRUTH'S SURFACE, IN EXACT INTEGER ARITHMETIC.
// The truth is `A`'s four sides, `B`'s three sides, and `A`'s bottom quad with
// `B`'s base cut out of it - the anti-facing contact is removed from both
// solids. `g` is a triangulation diagonal of that flat bottom and `c` lies on
// it, so `c` is NOT a vertex of the truth's surface: every published vertex
// must be one of the input vertices. Each published triangle must lie in the
// plane of an input face with that face's facing, and per oriented plane the
// published doubled vector areas must sum to the truth's: each side plane its
// input face's own, the down-facing bottom `F + F'` less `B`'s base, and the
// up-facing base plane nothing. No published coordinate is rounded here -
// each is asserted to be an input vertex first.
void ExpectPublishedSurfaceIsTheTruthsExactly(const Impl& out) {
  const Impl in = b3pose::PoseInput(ThePose(false));
  std::vector<Tri> faces;
  for (size_t f = 0; f < in.NumTri(); ++f)
    faces.push_back({Of(in.vertPos_[in.halfedge_.Start(3 * f)]),
                     Of(in.vertPos_[in.halfedge_.Start(3 * f + 1)]),
                     Of(in.vertPos_[in.halfedge_.Start(3 * f + 2)])});
  ASSERT_EQ(faces.size(), 10u);
  for (size_t v = 0; v < out.NumVert(); ++v) {
    bool isInput = false;
    for (size_t w = 0; w < in.NumVert(); ++w)
      isInput = isInput || out.vertPos_[v] == in.vertPos_[w];
    ASSERT_TRUE(isInput) << "published vertex " << v
                         << " is not an input vertex";
  }
  // Oriented planes: each input face joins the first face whose plane and
  // facing it shares.
  std::vector<int> plane(faces.size(), -1);
  int planes = 0;
  for (size_t f = 0; f < faces.size(); ++f) {
    if (plane[f] >= 0) continue;
    plane[f] = planes;
    for (size_t g = f + 1; g < faces.size(); ++g)
      if (InPlaneOf(faces[g], faces[f])) plane[g] = planes;
    ++planes;
  }
  // The truth per oriented plane. `B`'s base faces UP and lies entirely in
  // `A`'s down-facing bottom, so it contributes nothing to its own plane and
  // removes its area from the bottom's: the bottom's doubled vector area is
  // `-z`, the base's is `+z`, and their SUM is the bottom less the base.
  const I3 a = Of(CornerA(false)), b = Of(kB), e = Of(kE);
  const auto isBase = [&](const Tri& t) {
    int hits = 0;
    for (const I3& p : t) hits += Same(p, a) || Same(p, b) || Same(p, e);
    return hits == 3;
  };
  int bottom = -1, baseFace = -1;
  for (size_t f = 0; f < faces.size(); ++f) {
    if (isBase(faces[f])) baseFace = static_cast<int>(f);
    const I3 n = Normal(faces[f]);
    if (faces[f][0].z == 0 && n.x == 0 && n.y == 0 && n.z < 0)
      bottom = plane[f];
  }
  ASSERT_GE(baseFace, 0);
  ASSERT_GE(bottom, 0);
  std::vector<I3> truth(planes, I3{0, 0, 0});
  for (size_t f = 0; f < faces.size(); ++f) {
    const int to = static_cast<int>(f) == baseFace ? bottom : plane[f];
    truth[to] = Add(truth[to], Normal(faces[f]));
  }
  std::vector<I3> area(planes, I3{0, 0, 0});
  for (size_t t = 0; t < out.NumTri(); ++t) {
    const Tri c = {Of(out.vertPos_[out.halfedge_.Start(3 * t)]),
                   Of(out.vertPos_[out.halfedge_.Start(3 * t + 1)]),
                   Of(out.vertPos_[out.halfedge_.Start(3 * t + 2)])};
    int home = -1;
    for (size_t f = 0; f < faces.size() && home < 0; ++f)
      if (InPlaneOf(c, faces[f])) home = plane[f];
    ASSERT_GE(home, 0) << "published triangle " << t
                       << " lies in no input face's plane with its facing";
    area[home] = Add(area[home], Normal(c));
  }
  for (int p = 0; p < planes; ++p)
    EXPECT_TRUE(Same(area[p], truth[p]))
        << "oriented plane " << p << " is not covered as the truth covers it";
}

}  // namespace

// RED before `cru-claude-flatedge`, at `kFaceBagsCloseIntoCycles` in
// DEBUG+ASSERT and as `resolved == false` in every build. Everything before the
// last block holds before and after: the input facts are the input's, and the
// kernel's rows are unchanged by the repair - it changes what the weld does
// with them.
TEST(FlatEdge, ACutEndThatRoundsOntoItsEndpointIsNotThatEndpoint) {
  // THE INPUT, EXACTLY. `a` is strictly on `F'`'s side of `g` - one lattice
  // step, `cross(P1 - P0, a - P0) = -2^12` - and `b` strictly on `F`'s. The
  // true crossing of `a -> b` with `g` is `c = a + s (b - a)`, `s = ha / (ha -
  // hb)`, and with `b - a = (0, 2^25, 0)` its offset from `a` is
  // `(0, 2^25 (-ha) / (hb - ha), 0)`: NONZERO, so the true end is not `a`, and
  // under half of `a`'s ulp of 1, so it rounds to `a`.
  const vec3 kA = CornerA(false);
  const I3 g = Sub(Of(kP1), Of(kP0));
  const Int ha = Cross(g, Sub(Of(kA), Of(kP0))).z;
  const Int hb = Cross(g, Sub(Of(kB), Of(kP0))).z;
  EXPECT_EQ(ha, -static_cast<Int>(4096));
  EXPECT_GT(hb, 0);
  const Int num = static_cast<Int>(k2_25) * -ha;
  const Int den = hb - ha;
  EXPECT_GT(num, 0) << "the true end is not `a`";
  EXPECT_LT(2 * num, den) << "and it is within half an ulp of `a`";

  // THE BINARY64 VIEW. The kernel makes the two in-plane rows on `a -> b`.
  // Against `F` the clip CUTS the `a` end (`vert < 0`) and that cut end is
  // bit-equal to `a`; against `F'` the clip keeps `a` as a vertex end and its
  // cut end `c` has `a`'s bits too. The bits say `a` on both rows; the clip
  // says `a` on one row only.
  const Impl in = b3pose::PoseInput(ThePose(false));
  int va = -1, vb = -1, faceF = -1, faceF2 = -1;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    if (in.vertPos_[v] == kA) va = static_cast<int>(v);
    if (in.vertPos_[v] == kB) vb = static_cast<int>(v);
  }
  const auto isFace = [&](size_t f, const vec3& p, const vec3& q,
                          const vec3& r) {
    int hits = 0;
    for (const int c : {0, 1, 2})
      for (const vec3* w : {&p, &q, &r})
        hits += in.vertPos_[in.halfedge_.Start(3 * f + c)] == *w;
    return hits == 3;
  };
  for (size_t f = 0; f < in.NumTri(); ++f) {
    if (isFace(f, kP0, kP1, kP2)) faceF = static_cast<int>(f);
    if (isFace(f, kP0, kQ, kP1)) faceF2 = static_cast<int>(f);
  }
  ASSERT_GE(va, 0);
  ASSERT_GE(vb, 0);
  ASSERT_GE(faceF, 0);
  ASSERT_GE(faceF2, 0);
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  int seenF = 0, seenF2 = 0;
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int edge = x.p1q2[k][0];
    const int s = in.halfedge_.Start(edge), t = in.halfedge_.End(edge);
    if (!((s == va && t == vb) || (s == vb && t == va))) continue;
    const manifold::InPlaneSegment seg =
        manifold::InPlaneMeet(in, edge, x.p1q2[k][1]);
    ASSERT_TRUE(seg.ok);
    const int atA = s == va ? 0 : 1;
    EXPECT_EQ(x.v12[k], kA) << "the row's bits are `a`'s";
    EXPECT_EQ(seg.pos[atA], kA);
    if (x.p1q2[k][1] == faceF) {
      ++seenF;
      EXPECT_LT(seg.vert[atA], 0) << "against F the clip CUTS the `a` end";
      EXPECT_GE(seg.crossed[atA], 0);
    } else if (x.p1q2[k][1] == faceF2) {
      ++seenF2;
      EXPECT_EQ(seg.vert[atA], va) << "against F' the clip keeps `a`";
      EXPECT_LT(seg.vert[1 - atA], 0);
      EXPECT_EQ(seg.pos[1 - atA], kA) << "and its cut end `c` has `a`'s bits";
    }
  }
  EXPECT_EQ(seenF, 1);
  EXPECT_EQ(seenF2, 1);

  // THE PIN THAT WAS RED. Resolved at the truth with the clip's answer read at
  // both places the weld used to read bits.
  Impl published;
  const b3pose::PoseRecord rec =
      b3pose::RunPose(ThePose(false), nullptr, &published);
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
  if (rec.resolved) ExpectPublishedSurfaceIsTheTruthsExactly(published);
}

// THE CONTROL: `a` `2^22` further from `g`, so the cut end `c` keeps bits of
// its own. It resolves at truth before and after the repair - the failure
// above is the rounding coincidence and not the shape.
TEST(FlatEdge, TheSameCutWithBitsOfItsOwnResolves) {
  const vec3 kA = CornerA(true);
  const Impl in = b3pose::PoseInput(ThePose(true));
  int va = -1, vb = -1;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    if (in.vertPos_[v] == kA) va = static_cast<int>(v);
    if (in.vertPos_[v] == kB) vb = static_cast<int>(v);
  }
  ASSERT_GE(va, 0);
  ASSERT_GE(vb, 0);
  // Every CUT end on `a -> b` keeps bits of its own here.
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  int cutEnds = 0;
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int edge = x.p1q2[k][0];
    const int s = in.halfedge_.Start(edge), t = in.halfedge_.End(edge);
    if (!((s == va && t == vb) || (s == vb && t == va))) continue;
    const manifold::InPlaneSegment seg =
        manifold::InPlaneMeet(in, edge, x.p1q2[k][1]);
    ASSERT_TRUE(seg.ok);
    for (const int end : {0, 1})
      if (seg.vert[end] < 0) {
        ++cutEnds;
        EXPECT_NE(seg.pos[end], kA);
        EXPECT_NE(seg.pos[end], kB);
      }
  }
  EXPECT_EQ(cutEnds, 2);
  const b3pose::PoseRecord rec = b3pose::RunPose(ThePose(true));
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}
