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

// THE JOIN ROUTE AND THE LEVEL OF THE ONE-PASS OPERATOR.
//
// `RemoveOverlaps3D` resolves an input of three or more parts by resolving
// each part alone and composing the answers with upstream's booleans
// (`JoinParts`, `boolean_result.cpp`). A part's levels `{w_i >= k}` come from
// the one-pass operator at level `k` (`RemoveOverlaps3DAtLevel`), and its
// inward levels from the same pass on the part reversed.
//
// EVERY GRADE HERE IS EXACT AND BOOLEAN-FREE, computed test-side from the
// INPUT's own winding (`b3_exact_cells.h`, or the exact prism predicate for
// the one slanted witness), so nothing here can agree with the route by
// sharing its booleans.
//
// THE WITNESSES. Each separates one composition from its neighbours; a far
// unit cube that touches nothing makes each one three parts, so it takes the
// join:
//   W1  a cavity (an inward cube inside a box);
//   W2  an inward box over two overlapping outward ones - solid where both
//       outward boxes cover it, empty elsewhere inside it;
//   W3  two overlapping inward boxes inside one outward box;
//   W4  one part winding 2 on its own (two boxes joined by a tube) over an
//       inward box - solid where the part winds 2, empty where it winds 1;
//   W5  one part both outward and inward (a box with an inward box spliced
//       through its bottom, poking out of its top) under an outward box;
//   row.overlap.bar.n  n outward bricks, each overlapping the next, and one
//       inward bar through all of them - solid exactly in the overlaps;
// plus an all-outward control for W1, W2 and W4, the dip poses, and the brick
// wall corner.
#include <dlfcn.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_exact_cells.h"
#include "b3_pose_families.h"
#include "b3_shared_position_poses.h"
#include "gtest/gtest.h"

using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec3;
using Impl = manifold::Manifold::Impl;
namespace la = manifold::la;

namespace {

// An orthogonal mesh built triangle by triangle at dyadic coordinates.
struct OrthoMesh {
  std::vector<vec3> v;
  std::vector<std::array<int, 3>> t;
  int Vert(const vec3& p) {
    for (size_t i = 0; i < v.size(); ++i)
      if (v[i] == p) return static_cast<int>(i);
    v.push_back(p);
    return static_cast<int>(v.size() - 1);
  }
  // One triangle, wound so that its normal points along `n`.
  void Tri(vec3 a, vec3 b, vec3 c, const vec3& n) {
    if (la::dot(la::cross(b - a, c - a), n) < 0) std::swap(b, c);
    t.push_back({Vert(a), Vert(b), Vert(c)});
  }
  // The rectangle `x_a = at`, `x_u` in [u0,u1], `x_w` in [w0,w1] (u = a+1,
  // w = a+2 mod 3), normal `s e_a`, optionally with a rectangular hole
  // `{hu0, hu1, hw0, hw1}` strictly inside it.
  void Rect(int a, double at, double u0, double u1, double w0, double w1, int s,
            const std::array<double, 4>* hole) {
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
      Tri(O[0], O[1], O[2], n);
      Tri(O[0], O[2], O[3], n);
      return;
    }
    const std::array<double, 4>& h = *hole;
    const vec3 I[4] = {P(h[0], h[2]), P(h[1], h[2]), P(h[1], h[3]),
                       P(h[0], h[3])};
    for (int k = 0; k < 4; ++k) {
      Tri(O[k], O[(k + 1) % 4], I[(k + 1) % 4], n);
      Tri(O[k], I[(k + 1) % 4], I[k], n);
    }
  }
  // A box, outward (`s = 1`) or inward (`s = -1`). Face `2 a + side` may be
  // skipped or carry a hole.
  void Box(vec3 lo, vec3 hi, int s, int skip = -1,
           std::vector<std::pair<int, std::array<double, 4>>> holes = {}) {
    for (int a = 0; a < 3; ++a)
      for (int side = 0; side < 2; ++side) {
        const int f = 2 * a + side;
        if (f == skip) continue;
        const std::array<double, 4>* hole = nullptr;
        for (const auto& h : holes)
          if (h.first == f) hole = &h.second;
        const int u = (a + 1) % 3, w = (a + 2) % 3;
        Rect(a, side ? hi[a] : lo[a], lo[u], hi[u], lo[w], hi[w],
             (side ? 1 : -1) * s, hole);
      }
  }
  // A tube whose cross-section is the polygon `poly` in the plane of axes
  // (`pa`, `pb`), counter-clockwise, extruded over `[e0, e1]` along the third
  // axis. Side walls on every edge except those listed in `open` (the
  // openings into a hole), and the two end caps triangulated as `caps`.
  void Tube(int pa, int pb, const std::vector<std::array<double, 2>>& poly,
            double e0, double e1, const std::vector<int>& open,
            const std::vector<std::array<int, 3>>& caps) {
    const int pe = 3 - pa - pb;
    const auto P = [&](const std::array<double, 2>& q, double e) {
      vec3 p;
      p[pa] = q[0];
      p[pb] = q[1];
      p[pe] = e;
      return p;
    };
    const int n = static_cast<int>(poly.size());
    for (int i = 0; i < n; ++i) {
      if (std::find(open.begin(), open.end(), i) != open.end()) continue;
      const auto& p = poly[i];
      const auto& q = poly[(i + 1) % n];
      vec3 nrm(0.0);  // outward for a counter-clockwise polygon
      nrm[pa] = q[1] - p[1];
      nrm[pb] = p[0] - q[0];
      Tri(P(p, e0), P(q, e0), P(q, e1), nrm);
      Tri(P(p, e0), P(q, e1), P(p, e1), nrm);
    }
    vec3 lo(0.0), hi(0.0);
    lo[pe] = -1;
    hi[pe] = 1;
    for (const auto& c : caps) {
      Tri(P(poly[c[0]], e0), P(poly[c[1]], e0), P(poly[c[2]], e0), lo);
      Tri(P(poly[c[0]], e1), P(poly[c[1]], e1), P(poly[c[2]], e1), hi);
    }
  }
  OrthoMesh Reversed() const {
    OrthoMesh r = *this;
    for (auto& tri : r.t) std::swap(tri[1], tri[2]);
    return r;
  }
};

MeshGL64 Concat(const std::vector<OrthoMesh>& parts) {
  MeshGL64 out;
  out.numProp = 3;
  for (const OrthoMesh& p : parts) {
    const uint64_t base = out.vertProperties.size() / 3;
    for (const vec3& q : p.v)
      for (const int c : {0, 1, 2}) out.vertProperties.push_back(q[c]);
    for (const auto& tri : p.t)
      for (const int i : {0, 1, 2}) out.triVerts.push_back(base + tri[i]);
  }
  return out;
}

OrthoMesh BoxMesh(vec3 lo, vec3 hi, int s) {
  OrthoMesh m;
  m.Box(lo, hi, s);
  return m;
}

// Two outward boxes `[0,4]^3` and `b + [0,4]^3` joined into ONE connected
// shell by an L tube over `z` in `[3,3.5]`, from A's `y = 4` face to B's
// `x = b.x` face. It winds 2 on the overlap. `extraB` adds holes to B's other
// faces for further tubes.
OrthoMesh TwoBoxShell(
    vec3 b, std::vector<std::pair<int, std::array<double, 4>>> extraB = {}) {
  OrthoMesh m;
  m.Box(vec3(0.0), vec3(4.0), 1, -1, {{3, {3.0, 3.5, 0.5, 1.0}}});
  extraB.push_back({0, {4.5, 5.0, 3.0, 3.5}});
  m.Box(b, b + vec3(4.0), 1, -1, extraB);
  // the L in (x, y), counter-clockwise; edges 0 and 3 are the two openings
  m.Tube(0, 1, {{0.5, 4}, {1, 4}, {1, 4.5}, {b.x, 4.5}, {b.x, 5}, {0.5, 5}},
         3.0, 3.5, {0, 3}, {{5, 0, 1}, {5, 1, 2}, {5, 2, 3}, {5, 3, 4}});
  return m;
}

// THREE boxes in ONE connected shell, winding 3 where all three overlap:
// A `[0,4]^3`, B `b + [0,4]^3` (by default `b = (2.75,2.25,2.5)`),
// C `(3.25,1.25,1.75) + [0,4]^3`,
// A and B joined by the L tube above and B and C by a U tube under both,
// over `y` in `[4.5,4.75]`, from B's bottom to C's bottom. No two boxes share
// a coordinate plane, and both tubes run outside every box.
// Levels: `{w >= 3}` is the box `[3.25,4]x[2.25,4]x[2.5,4]`.
OrthoMesh ThreeBoxShell(vec3 b = vec3(2.75, 2.25, 2.5)) {
  const vec3 c(3.25, 1.25, 1.75);
  // B's bottom (face 4, z = 2.5): hole x in [2.875,3.125], y in [4.5,4.75]
  OrthoMesh m = TwoBoxShell(b, {{4, {2.875, 3.125, 4.5, 4.75}}});
  // C's bottom (face 4, z = 1.75): hole x in [5,5.25], y in [4.5,4.75]
  m.Box(c, c + vec3(4.0), 1, -1, {{4, {5.0, 5.25, 4.5, 4.75}}});
  // the U in (x, z), counter-clockwise, extruded along y; edges 3 and 7 are
  // the openings into C's and B's bottoms
  m.Tube(0, 2,
         {{2.875, 2.5},
          {2.875, 0.5},
          {5.25, 0.5},
          {5.25, 1.75},
          {5.0, 1.75},
          {5.0, 0.75},
          {3.125, 0.75},
          {3.125, 2.5}},
         4.5, 4.75, {3, 7},
         {{0, 1, 6}, {0, 6, 7}, {1, 2, 5}, {1, 5, 6}, {2, 3, 4}, {2, 4, 5}});
  return m;
}

// W5's part: `[0,4]^3` outward with the inward box `[1,2]x[2.5,3.5]x[0,5]`
// spliced into its bottom face; the inward box pokes out of the top.
OrthoMesh PokedBox() {
  OrthoMesh m;
  m.Box(vec3(0.0), vec3(4.0), 1, -1, {{4, {1.0, 2.0, 2.5, 3.5}}});
  m.Box(vec3(1, 2.5, 0), vec3(2, 3.5, 5), -1, 4);
  return m;
}

struct Witness {
  std::string name;
  std::vector<OrthoMesh> parts;
};

std::vector<Witness> Witnesses() {
  const OrthoMesh far = BoxMesh(vec3(10.0), vec3(11.0), 1);
  std::vector<Witness> w;
  w.push_back({"W1.cavity",
               {BoxMesh(vec3(0.0), vec3(4.0), 1),
                BoxMesh(vec3(1.0), vec3(2.0), -1), far}});
  w.push_back({"W1o.control",
               {BoxMesh(vec3(0.0), vec3(4.0), 1),
                BoxMesh(vec3(1.0), vec3(2.0), 1), far}});
  w.push_back({"W2.inward.over.two",
               {BoxMesh(vec3(0.0), vec3(4.0), 1),
                BoxMesh(vec3(2, 0.5, 0.5), vec3(6, 4.5, 4.5), 1),
                BoxMesh(vec3(1, 1, 1), vec3(5, 3, 3), -1)}});
  w.push_back({"W2o.control",
               {BoxMesh(vec3(0.0), vec3(4.0), 1),
                BoxMesh(vec3(2, 0.5, 0.5), vec3(6, 4.5, 4.5), 1),
                BoxMesh(vec3(1, 1, 1), vec3(5, 3, 3), 1)}});
  w.push_back(
      {"W3.two.inward",
       {BoxMesh(vec3(0.0), vec3(8.0), 1), BoxMesh(vec3(1.0), vec3(4.0), -1),
        BoxMesh(vec3(3, 2, 2), vec3(6, 5, 5), -1)}});
  w.push_back({"W4.wind2.inward",
               {TwoBoxShell(vec3(2.75, 2.25, 2.5)),
                BoxMesh(vec3(3, 2.75, 2.75), vec3(5, 3.25, 3.25), -1), far}});
  w.push_back({"W4p.wind2.control",
               {TwoBoxShell(vec3(2.75, 2.25, 2.5)), far,
                BoxMesh(vec3(20.0), vec3(21.0), 1)}});
  w.push_back(
      {"W5.poked.under.box",
       {PokedBox(), BoxMesh(vec3(0.5, 2, 4.5), vec3(2.5, 4.25, 6), 1), far}});
  w.push_back({"W5p.poked.control",
               {PokedBox(), far, BoxMesh(vec3(20.0), vec3(21.0), 1)}});
  for (const int n : {2, 3, 10}) {
    Witness bar{"row.overlap.bar." + std::to_string(n), {}};
    // n outward bricks `[3k,3k+4] x (o_k + [0,4])^2`, `o_k = 0.5 (k mod 2)`,
    // each overlapping the next by one unit in x, and ONE inward bar
    // `[1,3n] x [1,3]^2` through all of them
    for (int k = 0; k < n; ++k) {
      const double o = 0.5 * (k % 2);
      bar.parts.push_back(
          BoxMesh(vec3(3.0 * k, o, o), vec3(3.0 * k + 4, o + 4, o + 4), 1));
    }
    bar.parts.push_back(BoxMesh(vec3(1, 1, 1), vec3(3.0 * n, 3, 3), -1));
    w.push_back(bar);
  }
  return w;
}

b3exact::CellMesh Cells(const Impl& m) {
  return b3exact::FromMeshGL(
      Manifold::FromImpl(std::make_shared<Impl>(m)).GetMeshGL64());
}

struct Outcome {
  bool resolved = false;
  std::string raised;
  Impl out;
};

Outcome Resolve(const Impl& in) {
  Outcome r;
  r.raised = b3pose::RunCatchingAssertion(
      [&] { r.out = manifold::RemoveOverlaps3D(in, nullptr, &r.resolved); });
  return r;
}

Outcome AtLevel(const Impl& in, int level) {
  Outcome r;
  r.raised = b3pose::RunCatchingAssertion([&] {
    r.out = manifold::RemoveOverlaps3DAtLevel(in, level, nullptr, &r.resolved);
  });
  return r;
}

}  // namespace

// EVERY HOLLOW WITNESS IS ITS INPUT'S OWN `{w >= 1}`, EXACTLY, THROUGH THE
// JOIN. What each composition that is not (e) gets wrong is the witness's
// reason to exist: the plain union fills W1-W5 and the bar; outward minus
// inward empties W2's double-covered middle, W4's winding-2 overlap and the
// bar's overlaps. A control with every part outward rides beside W1, W2, W4
// and W5, so a route that answered "outward minus nothing" everywhere would
// also be graded.
TEST(JoinRoute, EveryHollowWitnessIsItsInputsOwnSolid) {
  for (const Witness& w : Witnesses()) {
    const Impl in(Concat(w.parts));
    ASSERT_EQ(in.status_, Manifold::Error::NoError) << w.name;
    EXPECT_GE(manifold::SelfMoveParts(in).count, 3)
        << w.name << ": three or more parts, so the join route is taken";
    const Outcome r = Resolve(in);
    ASSERT_EQ(r.raised, "") << w.name;
    EXPECT_TRUE(r.resolved) << w.name;
    EXPECT_TRUE(r.out.IsManifold()) << w.name;
    const b3exact::CellGrade g =
        b3exact::GradeAgainstInputWinding(Cells(in), Cells(r.out));
    EXPECT_TRUE(g.Exact()) << w.name << ": " << g.Say();
  }
}

// THE LEVEL OF THE ONE-PASS OPERATOR. On ONE part that winds up to 2 (W4's
// two-box shell), the pass at level `k` is `{w >= k}` for `k = 1, 2` and
// empty at 3, graded exactly against the part's own winding.
TEST(JoinLevel, ALevelIsWhereThePartWindsThatMuch) {
  const Impl in(Concat({TwoBoxShell(vec3(2.75, 2.25, 2.5))}));
  ASSERT_EQ(in.status_, Manifold::Error::NoError);
  ASSERT_EQ(manifold::SelfMoveParts(in).count, 1);
  for (int k = 1; k <= 3; ++k) {
    const Outcome r = AtLevel(in, k);
    ASSERT_EQ(r.raised, "") << "level " << k;
    EXPECT_TRUE(r.resolved) << "level " << k;
    EXPECT_EQ(r.out.IsEmpty(), k == 3) << "level " << k;
    const b3exact::CellGrade g =
        b3exact::GradeAgainstInputWinding(Cells(in), Cells(r.out), k);
    EXPECT_TRUE(g.Exact()) << "level " << k << ": " << g.Say();
  }
}

// THREE SHEETS OF ONE PART, AT EVERY LEVEL. One part winding 3
// (`ThreeBoxShell`). Around a point where three sheets of one part cross, with
// `w0` the winding of the octant every normal points at, the octants read
// `w0 + c` for `c` sheets one is behind, so `{w >= k}` holds 7, 4 or 1 of the
// eight octants when `w0` is `k-1`, `k-2` or `k-3`: a CONCAVE corner, a
// SADDLE and a CONVEX corner. The shell has exactly two such points, both at
// `w0 = 0`, read exactly from its own winding (`b3exact::ThreeSheetCorners`),
// so level 1 meets two concave corners, level 2 two saddles and level 3 two
// convex corners. A convex crease's face keeps the other half from a concave
// one, so its edge runs the other way, and at a saddle each of the point's
// three segments is kept on both sides of it, so the point is owed twice on
// each list with one flag (`SelfTriplePoints`). Every level is exact against
// the part's own winding, and level 4 is empty.
TEST(JoinLevel, ThreeSheetsOfOnePartAreExactAtEveryLevel) {
  const Impl in(Concat({ThreeBoxShell()}));
  ASSERT_EQ(in.status_, Manifold::Error::NoError);
  ASSERT_EQ(manifold::SelfMoveParts(in).count, 1);
  const b3exact::CornerCensus census = b3exact::ThreeSheetCorners(Cells(in));
  ASSERT_TRUE(census.graded) << census.why;
  ASSERT_EQ(census.corners.size(), 2u);
  for (const b3exact::Corner& c : census.corners) {
    EXPECT_FALSE(c.sourceVertex);
    EXPECT_EQ(c.Front(), 0);
    EXPECT_EQ(c.OctantsIn(1), 7) << "level 1: a concave corner";
    EXPECT_EQ(c.OctantsIn(2), 4) << "level 2: a saddle";
    EXPECT_EQ(c.OctantsIn(3), 1) << "level 3: a convex corner";
    EXPECT_EQ(c.OctantsIn(4), 0);
  }
  for (int k = 1; k <= 4; ++k) {
    const Outcome r = AtLevel(in, k);
    ASSERT_EQ(r.raised, "") << "level " << k;
    EXPECT_TRUE(r.resolved) << "level " << k;
    EXPECT_TRUE(r.out.IsManifold()) << "level " << k;
    EXPECT_EQ(r.out.IsEmpty(), k == 4) << "level " << k;
    const b3exact::CellGrade g =
        b3exact::GradeAgainstInputWinding(Cells(in), Cells(r.out), k);
    EXPECT_TRUE(g.Exact()) << "level " << k << ": " << g.Say();
  }
}

// A THREE-SHEET POINT ON A SOURCE EDGE, AT EVERY LEVEL. The shell with B moved
// to `y = 3.25` puts its point `(3.25, 3.25, 4)` exactly on the diagonal
// `y = x` that splits A's top face into two triangles, so the point is an END
// of the four segments those two triangles carry and interior to B and C's,
// and A's diagonal meets B's and C's planes at that one point. The winding is
// unchanged (a flat seam steps nothing), so the census reads the same 7 / 4 /
// 1 / 0 octants in. Level 3 (convex corners) needs the convex half of the
// segment rule at a segment's END. Level 2 (a saddle) needs that as well and
// one more thing: along the diagonal the two records at the point step
// `0 -> 1 -> 2`, the middle stretch has no length and is the kept one, and it
// must not become a piece of the edge.
TEST(JoinLevel, AThreeSheetPointOnASourceEdgeIsExactAtEveryLevel) {
  const Impl in(Concat({ThreeBoxShell(vec3(2.75, 3.25, 2.5))}));
  ASSERT_EQ(in.status_, Manifold::Error::NoError);
  ASSERT_EQ(manifold::SelfMoveParts(in).count, 1);
  const b3exact::CornerCensus census = b3exact::ThreeSheetCorners(Cells(in));
  ASSERT_TRUE(census.graded) << census.why;
  ASSERT_EQ(census.corners.size(), 2u);
  bool onTheDiagonal = false;
  for (const b3exact::Corner& c : census.corners) {
    EXPECT_FALSE(c.sourceVertex);
    EXPECT_EQ(c.Front(), 0);
    EXPECT_EQ(c.OctantsIn(1), 7);
    EXPECT_EQ(c.OctantsIn(2), 4);
    EXPECT_EQ(c.OctantsIn(3), 1);
    onTheDiagonal = onTheDiagonal || c.pos == vec3(3.25, 3.25, 4.0);
  }
  EXPECT_TRUE(onTheDiagonal);
  for (int k = 1; k <= 4; ++k) {
    const Outcome r = AtLevel(in, k);
    ASSERT_EQ(r.raised, "") << "level " << k;
    EXPECT_TRUE(r.resolved) << "level " << k;
    EXPECT_TRUE(r.out.IsManifold()) << "level " << k;
    EXPECT_EQ(r.out.IsEmpty(), k == 4) << "level " << k;
    const b3exact::CellGrade g =
        b3exact::GradeAgainstInputWinding(Cells(in), Cells(r.out), k);
    EXPECT_TRUE(g.Exact()) << "level " << k << ": " << g.Say();
  }
}

// THE THREE CORNER TYPES AT LEVEL 1. The same shell inside `j` reversed boxes
// (nested, none touching it) has its whole winding shifted by `-j`, so its two
// three-sheet points sit at `w0 = -j`: at level 1 they are concave corners for
// `j = 0`, saddles for `j = 1` and convex corners for `j = 2`. The census says
// so from the input's own winding, and the pass at level 1 is exact against
// it each time. A census control: the two-box shell has no such point at all,
// so the census is not just listing grid vertices.
TEST(JoinLevel, TheThreeCornerTypesAtLevelOne) {
  const b3exact::CornerCensus none = b3exact::ThreeSheetCorners(
      Cells(Impl(Concat({TwoBoxShell(vec3(2.75, 2.25, 2.5))}))));
  ASSERT_TRUE(none.graded) << none.why;
  EXPECT_EQ(none.corners.size(), 0u);
  const OrthoMesh shell = ThreeBoxShell();
  vec3 lo(1e300), hi(-1e300);
  for (const vec3& q : shell.v) {
    lo = la::min(lo, q);
    hi = la::max(hi, q);
  }
  const int octantsIn[3] = {7, 4, 1};
  for (int j = 0; j <= 2; ++j) {
    std::vector<OrthoMesh> nested = {shell};
    for (int b = 1; b <= j; ++b)
      nested.push_back(BoxMesh(lo - vec3(8.0 * b), hi + vec3(8.0 * b), -1));
    const Impl in(Concat(nested));
    ASSERT_EQ(in.status_, Manifold::Error::NoError) << j;
    const b3exact::CornerCensus census = b3exact::ThreeSheetCorners(Cells(in));
    ASSERT_TRUE(census.graded) << census.why;
    ASSERT_EQ(census.corners.size(), 2u) << j;
    for (const b3exact::Corner& c : census.corners) {
      EXPECT_EQ(c.Front(), -j);
      EXPECT_EQ(c.OctantsIn(1), octantsIn[j]) << j;
    }
    const Outcome r = AtLevel(in, 1);
    ASSERT_EQ(r.raised, "") << j;
    EXPECT_TRUE(r.resolved) << j;
    EXPECT_TRUE(r.out.IsManifold()) << j;
    const b3exact::CellGrade g =
        b3exact::GradeAgainstInputWinding(Cells(in), Cells(r.out));
    EXPECT_TRUE(g.Exact()) << j << ": " << g.Say();
  }
}

// THE LEVEL AGAINST THE NESTED-BOX TRICK. `{w >= k}` of a part is also the
// level-1 pass on the part plus `k - 1` nested REVERSED boxes around it,
// which shift the ambient winding by `-(k - 1)`. On every part of every
// witness and on the three-box shell, forward and reversed, at levels 1 to 4,
// the two must give the same answer: both exact against the part's own
// winding, or both failing alike (the same raise with assertions on, a false
// receipt without them).
TEST(JoinLevel, TheLevelAgreesWithTheNestedBoxTrick) {
  std::vector<std::pair<std::string, OrthoMesh>> parts = {
      {"three.box.shell", ThreeBoxShell()}};
  for (const Witness& w : Witnesses()) {
    if (w.name.rfind("row.overlap.bar.10", 0) == 0) continue;
    for (size_t i = 0; i < w.parts.size(); ++i)
      parts.push_back({w.name + "." + std::to_string(i), w.parts[i]});
  }
  int exact = 0, failedAlike = 0;
  for (const auto& [name, part] : parts)
    for (const bool reversed : {false, true}) {
      const OrthoMesh p = reversed ? part.Reversed() : part;
      const Impl one(Concat({p}));
      ASSERT_EQ(manifold::SelfMoveParts(one).count, 1) << name;
      vec3 lo(1e300), hi(-1e300);
      for (const vec3& q : p.v) {
        lo = la::min(lo, q);
        hi = la::max(hi, q);
      }
      for (int k = 1; k <= 4; ++k) {
        const std::string tag =
            name + (reversed ? ".rev" : "") + " level " + std::to_string(k);
        const Outcome level = AtLevel(one, k);
        std::vector<OrthoMesh> nested = {p};
        for (int j = 1; j < k; ++j)
          nested.push_back(BoxMesh(lo - vec3(8.0 * j), hi + vec3(8.0 * j), -1));
        const Outcome trick = AtLevel(Impl(Concat(nested)), 1);
        // With assertions on a failure raises, without them it reads a false
        // receipt; either way the two arms must fail alike.
        EXPECT_EQ(level.raised, trick.raised) << tag;
        const bool levelOk = level.raised.empty() && level.resolved;
        const bool trickOk = trick.raised.empty() && trick.resolved;
        EXPECT_TRUE(levelOk == trickOk) << tag;
        if (!levelOk || !trickOk) {
          ++failedAlike;
          continue;
        }
        const b3exact::CellGrade gl =
            b3exact::GradeAgainstInputWinding(Cells(one), Cells(level.out), k);
        const b3exact::CellGrade gt =
            b3exact::GradeAgainstInputWinding(Cells(one), Cells(trick.out), k);
        EXPECT_TRUE(gl.Exact()) << tag << " parameter: " << gl.Say();
        EXPECT_TRUE(gt.Exact()) << tag << " box trick: " << gt.Say();
        ++exact;
      }
    }
  // Agreement is asserted per cell above. That enough cells grade is what
  // keeps it from passing on raises alone.
  EXPECT_GT(exact, 100);
  std::printf("JOINLEVEL exact=%d failedAlike=%d\n", exact, failedAlike);
}

// THE DIP POSES THROUGH THE JOIN. `dip.inward` is a cube with an inward box
// straddling one of its edges; `dip.only.inward` the same with a prism whose
// every vertex is outside the cube, so the winding is `-1` beside the edge.
// A far cube makes each three parts. The truth is exact and test-side: the
// cube and box by coordinate comparisons, and the prism by its two x planes
// and the three half-planes of its triangle `y > -1`, `z > -1`, `y + z < 1`.
// The output is read by upstream's winding query (not a boolean) at sample
// points that avoid every plane of the input, and its volume is the exact
// hand truth.
TEST(JoinRoute, TheDipPosesThroughTheJoinAreTheirExactSolid) {
  const auto truth = [](bool only, bool inward, const vec3& p) {
    const bool inCube =
        0 < p.x && p.x < 4 && 0 < p.y && p.y < 4 && 0 < p.z && p.z < 4;
    const bool inFar =
        10 < p.x && p.x < 11 && 10 < p.y && p.y < 11 && 10 < p.z && p.z < 11;
    const bool inSecond =
        only ? (1.5 < p.x && p.x < 2.5 && -1 < p.y && -1 < p.z && p.y + p.z < 1)
             : (1.5 < p.x && p.x < 2.5 && -0.75 < p.y && p.y < 0.25 &&
                -0.25 < p.z && p.z < 0.75);
    return static_cast<int>(inCube) + static_cast<int>(inFar) +
           (inSecond ? (inward ? -1 : 1) : 0);
  };
  for (const bool only : {false, true})
    for (const bool inward : {false, true}) {
      const b3pose::Pose pose = only ? b3pose::BalancedDipOnlyPose(inward)
                                     : b3pose::BalancedDipPose(inward);
      const MeshGL64 base =
          Manifold::FromImpl(std::make_shared<Impl>(b3pose::PoseInput(pose)))
              .GetMeshGL64();
      OrthoMesh dip;
      for (size_t v = 0; v * base.numProp < base.vertProperties.size(); ++v)
        dip.v.push_back(vec3(base.vertProperties[base.numProp * v],
                             base.vertProperties[base.numProp * v + 1],
                             base.vertProperties[base.numProp * v + 2]));
      for (size_t t = 0; t + 2 < base.triVerts.size(); t += 3)
        dip.t.push_back({static_cast<int>(base.triVerts[t]),
                         static_cast<int>(base.triVerts[t + 1]),
                         static_cast<int>(base.triVerts[t + 2])});
      const Impl in(Concat({dip, BoxMesh(vec3(10.0), vec3(11.0), 1)}));
      ASSERT_EQ(manifold::SelfMoveParts(in).count, 3) << pose.name;
      const Outcome r = Resolve(in);
      ASSERT_EQ(r.raised, "") << pose.name;
      EXPECT_TRUE(r.resolved) << pose.name;
      EXPECT_TRUE(r.out.IsManifold()) << pose.name;
      // hand truth: the cube 64, the far cube 1, and the second part's share
      // outside the cube (outward) or removed from inside it (inward); the
      // box is 1 x 1 x 1 with a quarter-by-three-quarters corner inside the
      // cube, the prism 4.5 with its unit corner triangle inside
      const double second =
          only ? (inward ? -0.5 : 4.0) : (inward ? -0.1875 : 0.8125);
      EXPECT_NEAR(Manifold::FromImpl(std::make_shared<Impl>(r.out)).Volume(),
                  65.0 + second, 1e-12)
          << pose.name;
      std::vector<vec3> samples;
      std::vector<int> want;
      for (int i = 0; i < 48; ++i)
        for (int j = 0; j < 48; ++j)
          for (int k = 0; k < 48; ++k) {
            // offsets that miss every input plane, the slanted one included
            const vec3 p(-1.25 + (i + 0.5) / 8.0, -1.25 + (j + 0.25) / 8.0,
                         -1.25 + (k + 0.5) / 8.0);
            samples.push_back(p);
            want.push_back(truth(only, inward, p) >= 1 ? 1 : 0);
          }
      const manifold::Vec<int> got = r.out.PointWinding(
          manifold::VecView<const vec3>(samples.data(), samples.size()));
      int wrong = 0;
      for (size_t s = 0; s < samples.size(); ++s)
        if (got[s] != want[s]) ++wrong;
      EXPECT_EQ(wrong, 0) << pose.name << " of " << samples.size()
                          << " sample points";
    }
}

// THE SHELL BESIDE A CAVITY, THROUGH THE JOIN. The three-box shell, an inward
// cube inside its box A, and a far cube. With an inward region present the
// join asks every part for its level 2, where the shell's two three-sheet
// points are saddles (`ThreeSheetsOfOnePartAreExactAtEveryLevel`). Today's
// pass, asked of the whole input at level 1, resolves it too - the control.
// Both are exact against the input's own winding.
TEST(JoinRoute, AShellWindingThreeBesideACavityIsItsOwnSolid) {
  const Impl in(Concat({ThreeBoxShell(), BoxMesh(vec3(0.5), vec3(1.0), -1),
                        BoxMesh(vec3(10.0), vec3(11.0), 1)}));
  ASSERT_EQ(manifold::SelfMoveParts(in).count, 3);
  const Outcome today = AtLevel(in, 1);
  ASSERT_EQ(today.raised, "") << "control: the one-pass operator";
  EXPECT_TRUE(today.resolved) << "control";
  EXPECT_TRUE(
      b3exact::GradeAgainstInputWinding(Cells(in), Cells(today.out)).Exact())
      << "control";
  const Outcome r = Resolve(in);
  ASSERT_EQ(r.raised, "");
  EXPECT_TRUE(r.resolved);
  EXPECT_TRUE(r.out.IsManifold());
  const b3exact::CellGrade g =
      b3exact::GradeAgainstInputWinding(Cells(in), Cells(r.out));
  EXPECT_TRUE(g.Exact()) << g.Say();
}

// `W4x`, ONE part - two boxes joined by a tube, the second at `(2.5, 2.5,
// 2.5)` - RESOLVES ALONE. The two boxes are one part, so the move's per-part
// rank cannot order them, and the move's vertex order (`Moved::Self`,
// boolean3.cpp) decides what the move leaves exactly tied between them.
// Exact against the input's own winding.
TEST(JoinRoute, TheTwoBoxShellResolvesAlone) {
  const Impl in(Concat({TwoBoxShell(vec3(2.5))}));
  ASSERT_EQ(manifold::SelfMoveParts(in).count, 1);
  const Outcome alone = AtLevel(in, 1);
  ASSERT_EQ(alone.raised, "");
  EXPECT_TRUE(alone.resolved);
  EXPECT_TRUE(alone.out.IsManifold());
  const b3exact::CellGrade g =
      b3exact::GradeAgainstInputWinding(Cells(in), Cells(alone.out));
  EXPECT_TRUE(g.Exact()) << g.Say();
}

// ONE PART WOUND TWICE ANSWERS AT BOTH ITS LEVELS. The self-winding bipyramid's
// own faces cross at both apexes. `{w >= 1}` has the exact volume the fixture
// gives, and `{w >= 1}` and `{w >= 2}` together have the input's signed volume,
// since its winding is 0, 1 or 2 everywhere. Reversed beside two far cubes it
// goes through the join and leaves the cubes.
TEST(JoinRoute, ASelfWindingPartAnswersBothItsLevels) {
  const MeshGL64 part = sharedpos::SelfWindingBipyramid().input.GetMeshGL64();
  MeshGL64 joined = Concat(
      {BoxMesh(vec3(10.0), vec3(11.0), 1), BoxMesh(vec3(20.0), vec3(21.0), 1)});
  const uint64_t base = joined.vertProperties.size() / 3;
  joined.vertProperties.insert(joined.vertProperties.end(),
                               part.vertProperties.begin(),
                               part.vertProperties.end());
  for (size_t t = 0; t + 2 < part.triVerts.size(); t += 3)
    for (const int k : {0, 2, 1})
      joined.triVerts.push_back(base + part.triVerts[t + k]);
  const auto volume = [](const Impl& m) {
    return m.GetProperty(Impl::Property::Volume);
  };
  for (const bool renumbered : {false, true}) {
    SCOPED_TRACE(renumbered);
    const Impl home(part);
    const Impl one = renumbered ? b3pose::RenumberedInPlace(home) : home;
    const Outcome first = AtLevel(one, 1), second = AtLevel(one, 2);
    EXPECT_EQ(first.raised + second.raised, "");
    EXPECT_TRUE(first.resolved && second.resolved);
    EXPECT_NEAR(volume(first.out), sharedpos::SelfWindingBipyramidTruthVolume(),
                1e-10);
    EXPECT_NEAR(volume(first.out) + volume(second.out), volume(one), 1e-10);
    const Impl homeIn(joined);
    const Impl in = renumbered ? b3pose::RenumberedInPlace(homeIn) : homeIn;
    ASSERT_EQ(manifold::SelfMoveParts(in).count, 3);
    const Outcome r = Resolve(in);
    EXPECT_EQ(r.raised, "");
    EXPECT_TRUE(r.resolved);
    EXPECT_NEAR(volume(r.out), 2.0, 1e-10);
  }
}

// A FAILING PART ENDS ITS OWN LEVELS. The part is ONE closed shell that the
// one-pass operator does not resolve, handed over REVERSED, an inward shell,
// beside two far cubes, so the join asks for its inward levels from the pass
// on the part itself. Without assertions a failing pass republishes its
// part's own mesh, never empty, and the join's level loop used to end only on
// an empty answer. It now also ends at the first failing pass and at the
// part's triangle count, so it ends on every input by construction. With
// assertions on the call raises, and without them it RETURNS with the receipt
// false. THE LIMIT, said plainly: this part's pass fails at levels 1 and 2 and
// no level past them was run, so whether the earlier loop would have ended
// here is not known; this test grades the new loop's answer and not the old
// one's hang.
//
// WHICH PART, AND WHY THIS ONE. `sharedpos::StarAndDiamond`
// (`b3_shared_position_poses.h`), one part with two apex vertices at one point,
// committed red at
// `PreCleanupAudit.TheStarAndDiamondPyramidsMeetTheBarBeforeTheCleanup`. Its
// pass raises `kFacePairSegmentParity`, before the assembly, at levels 1 and 2
// and at both numberings. Two earlier parts now resolve, as this comment said
// they might: the two-box shell (`ThePartialFuseFinishesTheTwoBoxShell`) and
// the self-winding bipyramid (`ASelfWindingPartAnswersBothItsLevels`). The
// raise is named so that the day it is repaired this reds and the part is
// re-read: it may then resolve, and this test needs another failing part.
// In a build without assertions this grades less than
// the old part did: the join's answer is upstream's boolean of the part's
// republished mesh, not the input's solid, so only the return, the false
// receipt and the status are checked there.
TEST(JoinRoute, AFailingPartEndsItsOwnLevels) {
  const MeshGL64 part = sharedpos::StarAndDiamond().input.GetMeshGL64();
  MeshGL64 reversed = part;
  for (size_t t = 0; t + 2 < reversed.triVerts.size(); t += 3)
    std::swap(reversed.triVerts[t + 1], reversed.triVerts[t + 2]);
  MeshGL64 joined = Concat(
      {BoxMesh(vec3(10.0), vec3(11.0), 1), BoxMesh(vec3(20.0), vec3(21.0), 1)});
  const uint64_t base = joined.vertProperties.size() / 3;
  joined.vertProperties.insert(joined.vertProperties.end(),
                               reversed.vertProperties.begin(),
                               reversed.vertProperties.end());
  for (const uint64_t v : reversed.triVerts)
    joined.triVerts.push_back(base + v);
  const Impl homeOne(part);
  const Impl homeIn(joined);
  for (const bool renumbered : {false, true}) {
    const Impl one = renumbered ? b3pose::RenumberedInPlace(homeOne) : homeOne;
    ASSERT_EQ(manifold::SelfMoveParts(one).count, 1);
    // control: the part alone does not resolve, in any build
    for (const int level : {1, 2}) {
      const Outcome alone = AtLevel(one, level);
      EXPECT_FALSE(alone.resolved) << renumbered << " level " << level;
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
      EXPECT_NE(alone.raised.find("kFacePairSegmentParity"), std::string::npos)
          << renumbered << " level " << level << " " << alone.raised;
#else
      EXPECT_EQ(alone.raised, "") << renumbered << " level " << level;
#endif
    }
    const Impl in = renumbered ? b3pose::RenumberedInPlace(homeIn) : homeIn;
    ASSERT_EQ(manifold::SelfMoveParts(in).count, 3);
    const Outcome r = Resolve(in);
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
    EXPECT_NE(r.raised.find("kFacePairSegmentParity"), std::string::npos)
        << renumbered << " " << r.raised;
#else
    // The join RETURNS, receipt false. What it publishes is upstream's boolean
    // of the part's republished mesh with the far cubes, which is not the
    // answer (`JoinParts`' receipt paragraph), so it is not graded here.
    EXPECT_EQ(r.raised, "") << renumbered;
    EXPECT_FALSE(r.resolved) << renumbered;
    EXPECT_EQ(r.out.status_, Manifold::Error::NoError) << renumbered;
#endif
  }
}

// THE ONE-PART PARTIAL FUSE FINISHES THE TWO-BOX SHELL. The same two-box
// shell, one part, carries opposite-facing coplanar overlaps where its tube
// meets the second box: the tube's wall lies on the box's face `x = 1`.
// `FusePartialOpposedSheets` (`src/boolean_result.cpp`) cuts them, and its
// tiling (b2) makes the wall's bottom edge an edge of the box's face by one
// flip, so the exact fuse removes the whole overlap. Before the tiling the
// fuse fused part of the cut and left one triangle, and the step handed on
// the input (this test was `ThePartialFuseLeavesAnOverlapItCannotFinish`).
// Read at both numberings: the fused shell has no opposite-facing coplanar
// overlap left, and its `{w >= 1}` is the input's, cell for cell.
//
// AND THE PASS ON THE FUSED SHELL AT LEVEL 1 IS THE EXACT TRUTH, at both
// numberings: receipt true, nothing raised, a manifold, and its `{w >= 1}` is
// the input's, cell for cell. It used to raise `kFaceBagFillsExactly` (two
// output faces under-filled, each funded a visit to a corner where it is
// buried on both sides and so never reaches; `cru-claude-shellfill`). The
// allocator now funds the visits the writers make (`CornerVisitExtraHalfSlots`,
// `cru-claude-shellbuild`). Reached through `dlsym` so this binary still loads
// against a library without the step, where this test reds at the lookup.
TEST(JoinRoute, ThePartialFuseFinishesTheTwoBoxShell) {
  const Impl home(Concat({TwoBoxShell(vec3(1, 2, 0.5))}));
  ASSERT_EQ(manifold::SelfMoveParts(home).count, 1);
  ASSERT_TRUE(
      manifold::HasCoplanarOverlap(home, manifold::SheetFacing::kOpposite));
  using FuseFn =
      std::optional<Impl> (*)(const Impl&, const manifold::SelfParts&,
                              manifold::ExecutionContext::Impl*);
  const FuseFn fuse = reinterpret_cast<FuseFn>(
      dlsym(RTLD_DEFAULT,
            "_ZN8manifold24FusePartialOpposedSheetsERKNS_8Manifold4ImplERKNS_"
            "9SelfPartsEPNS_16ExecutionContext4ImplE"));
  ASSERT_NE(fuse, nullptr) << "FusePartialOpposedSheets is not reachable";
  for (const bool renumbered : {false, true}) {
    const Impl in = renumbered ? b3pose::RenumberedInPlace(home) : home;
    const std::optional<Impl> fused =
        fuse(in, manifold::SelfMoveParts(in), nullptr);
    ASSERT_TRUE(fused.has_value()) << renumbered;
    EXPECT_FALSE(
        manifold::HasCoplanarOverlap(*fused, manifold::SheetFacing::kOpposite))
        << renumbered;
    EXPECT_EQ(manifold::SelfMoveParts(*fused).count, 1) << renumbered;
    const b3exact::CellGrade g =
        b3exact::GradeAgainstInputWinding(Cells(in), Cells(*fused));
    ASSERT_TRUE(g.graded) << g.why;
    EXPECT_GT(g.cells, 0);
    EXPECT_EQ(g.cellsWrong, 0) << renumbered << " " << g.Say();
    const Outcome next = AtLevel(*fused, 1);
    EXPECT_EQ(next.raised, "") << renumbered;
    if (!next.raised.empty()) continue;  // so the other numbering still reads
    EXPECT_TRUE(next.resolved) << renumbered;
    EXPECT_TRUE(next.out.IsManifold()) << renumbered;
    const b3exact::CellGrade exact =
        b3exact::GradeAgainstInputWinding(Cells(in), Cells(next.out));
    EXPECT_TRUE(exact.graded) << renumbered << " " << exact.why;
    if (!exact.graded) continue;
    EXPECT_GT(exact.cells, 0);
    EXPECT_EQ(exact.cellsWrong, 0) << renumbered << " " << exact.Say();
    EXPECT_EQ(exact.cellsNotSolid, 0) << renumbered << " " << exact.Say();
  }
}

// RELATION AND PROPERTIES SURVIVE THE JOIN. Three boxes - all outward, then
// with the third an inward cube inside the first, so its faces reach the
// answer through the reversed part - each its
// own run with its own original ID, every triangle its own face ID, and a
// fourth vertex property `p = x + 2y + 4z`. Through the join every output
// triangle must name one of the three originals and a face ID that original
// carried, lie in that input triangle's plane, and carry `p` as the same
// linear function of its position - which is what the booleans' barycentric
// interpolation gives when relation and properties reach them intact.
TEST(JoinRoute, RelationAndPropertiesSurviveTheJoin) {
  for (const bool hollow : {false, true}) {
    const std::vector<OrthoMesh> boxes = {
        BoxMesh(vec3(0.0), vec3(4.0), 1),
        BoxMesh(vec3(2, 0.5, 0.75), vec3(6, 4.5, 4.75), 1),
        hollow ? BoxMesh(vec3(1.0), vec3(1.75), -1)
               : BoxMesh(vec3(1, 2.25, 1.5), vec3(5, 6.25, 5.5), 1)};
    SCOPED_TRACE(hollow ? "hollow" : "three outward boxes");
    MeshGL64 mesh;
    mesh.numProp = 4;
    std::vector<std::array<vec3, 3>> inputTri;
    for (size_t b = 0; b < boxes.size(); ++b) {
      const uint64_t base = mesh.vertProperties.size() / 4;
      mesh.runIndex.push_back(mesh.triVerts.size());
      mesh.runOriginalID.push_back(static_cast<uint32_t>(100 + b));
      for (const vec3& q : boxes[b].v) {
        for (const int c : {0, 1, 2}) mesh.vertProperties.push_back(q[c]);
        mesh.vertProperties.push_back(q.x + 2 * q.y + 4 * q.z);
      }
      for (const auto& tri : boxes[b].t) {
        for (const int i : {0, 1, 2}) mesh.triVerts.push_back(base + tri[i]);
        mesh.faceID.push_back(static_cast<uint64_t>(inputTri.size()));
        inputTri.push_back(
            {boxes[b].v[tri[0]], boxes[b].v[tri[1]], boxes[b].v[tri[2]]});
      }
    }
    mesh.runIndex.push_back(mesh.triVerts.size());
    const Impl in(mesh);
    ASSERT_EQ(in.status_, Manifold::Error::NoError);
    ASSERT_EQ(manifold::SelfMoveParts(in).count, 3);
    const Outcome r = Resolve(in);
    ASSERT_EQ(r.raised, "");
    EXPECT_TRUE(r.resolved);
    const MeshGL64 out =
        Manifold::FromImpl(std::make_shared<Impl>(r.out)).GetMeshGL64();
    ASSERT_EQ(out.numProp, 4u);
    ASSERT_GT(out.NumTri(), 0u);
    int badRun = 0, badFace = 0, badPlane = 0, badProp = 0, backSide = 0;
    bool sawThird = false;
    for (size_t run = 0; run + 1 < out.runIndex.size(); ++run) {
      const uint32_t id = out.runOriginalID[run];
      if (id < 100 || id > 102) ++badRun;
      if (out.Backside(run)) ++backSide;
      if (id == 102) sawThird = true;
      for (size_t k = out.runIndex[run]; k < out.runIndex[run + 1]; k += 3) {
        const size_t tri = k / 3;
        const uint64_t f = out.faceID[tri];
        if (f >= inputTri.size() || f / 12 != id - 100) {
          ++badFace;
          continue;
        }
        const std::array<vec3, 3>& src = inputTri[f];
        const vec3 n = la::cross(src[1] - src[0], src[2] - src[0]);
        for (const int i : {0, 1, 2}) {
          const size_t v = out.triVerts[k + i];
          const vec3 p(out.vertProperties[4 * v], out.vertProperties[4 * v + 1],
                       out.vertProperties[4 * v + 2]);
          if (la::dot(n, p - src[0]) != 0.0) ++badPlane;
          if (std::abs(out.vertProperties[4 * v + 3] -
                       (p.x + 2 * p.y + 4 * p.z)) > 1e-12)
            ++badProp;
        }
      }
    }
    EXPECT_EQ(badRun, 0);
    EXPECT_EQ(badFace, 0);
    EXPECT_EQ(badPlane, 0);
    EXPECT_EQ(badProp, 0);
    // Every input run shows its front side, and so does every face of the
    // answer: a cavity face is the inward cube's own face with its own
    // orientation, though it reached the answer through the part reversed and
    // then subtracted.
    EXPECT_EQ(backSide, 0);
    EXPECT_TRUE(sawThird) << "the third part's faces reach the answer";
  }
}

// THE EXACT GRADE CAN DISAGREE. W1's input graded against itself is EXACT (an
// outward box with an inward cube inside it winds 0 or 1 everywhere, so it is
// its own `{w >= 1}`), and against the box alone - the cavity filled, what a
// plain union of the parts' answers publishes - it DIFFERS by the cube's unit
// volume. Without the second reading an EXACT above would not be evidence.
TEST(JoinRoute, TheExactGradeCanDisagree) {
  const OrthoMesh box = BoxMesh(vec3(0.0), vec3(4.0), 1);
  const OrthoMesh cube = BoxMesh(vec3(1.0), vec3(2.0), -1);
  const b3exact::CellMesh in = b3exact::FromMeshGL(Concat({box, cube}));
  const b3exact::CellGrade self = b3exact::GradeAgainstInputWinding(in, in);
  EXPECT_TRUE(self.Exact()) << self.Say();
  const b3exact::CellGrade filled =
      b3exact::GradeAgainstInputWinding(in, b3exact::FromMeshGL(Concat({box})));
  EXPECT_TRUE(filled.graded);
  EXPECT_FALSE(filled.Exact()) << filled.Say();
  EXPECT_EQ(filled.symDiff, 1.0) << filled.Say();
  const b3exact::CellGrade doubled = b3exact::GradeAgainstInputWinding(
      in, b3exact::FromMeshGL(Concat({box, cube.Reversed()})));
  EXPECT_GT(doubled.cellsNotSolid, 0) << doubled.Say();
}

// TWO HOLLOW FAMILIES FOR COST, env-gated and SKIPPED without
// `B3_JOIN_SCALE=n` (`B3_JOIN_SCALE_FAM` = `row.cavities` or
// `row.overlap.bar`, both when unset):
//   row.cavities.n     n flush bricks `[3k,3k+3]x[0,3]^2`, each with an inward
//                      unit cube, truth `26 n`;
//   row.overlap.bar.n  the witness above at `n` bricks, truth
//                      `43.75 n + 12.25`.
// Prints the operator's own wall time, the face and part counts and whether
// the volume is the truth. A timing harness, not a grade.
TEST(JoinRoute, Scale) {
  const char* env = std::getenv("B3_JOIN_SCALE");
  if (env == nullptr) GTEST_SKIP() << "set B3_JOIN_SCALE=n to time";
  const int n = std::atoi(env);
  const char* fam = std::getenv("B3_JOIN_SCALE_FAM");
  for (const std::string name : {"row.cavities", "row.overlap.bar"}) {
    if (fam != nullptr && name != fam) continue;
    std::vector<OrthoMesh> parts;
    double truth = 0;
    if (name == "row.cavities") {
      for (int k = 0; k < n; ++k) {
        parts.push_back(
            BoxMesh(vec3(3.0 * k, 0, 0), vec3(3.0 * k + 3, 3, 3), 1));
        parts.push_back(
            BoxMesh(vec3(3.0 * k + 1, 1, 1), vec3(3.0 * k + 2, 2, 2), -1));
      }
      truth = 26.0 * n;
    } else {
      for (int k = 0; k < n; ++k) {
        const double o = 0.5 * (k % 2);
        parts.push_back(
            BoxMesh(vec3(3.0 * k, o, o), vec3(3.0 * k + 4, o + 4, o + 4), 1));
      }
      parts.push_back(BoxMesh(vec3(1, 1, 1), vec3(3.0 * n, 3, 3), -1));
      truth = 43.75 * n + 12.25;
    }
    const Impl in(Concat(parts));
    // the join (`RemoveOverlaps3D`), then the one-pass operator on the whole
    // input (`RemoveOverlaps3DAtLevel` at 1), which is what the input took
    // before the join existed
    for (const bool join : {true, false}) {
      bool resolved = false;
      Impl out;
      const auto t0 = std::chrono::steady_clock::now();
      const std::string raised = b3pose::RunCatchingAssertion([&] {
        out =
            join ? manifold::RemoveOverlaps3D(in, nullptr, &resolved)
                 : manifold::RemoveOverlaps3DAtLevel(in, 1, nullptr, &resolved);
      });
      const double secs =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
              .count();
      const double vol =
          raised.empty()
              ? Manifold::FromImpl(std::make_shared<Impl>(out)).Volume()
              : 0.0;
      std::printf(
          "JOINSCALE %s.%d %s parts=%zu faces=%zu res=%d raised=%d "
          "vol=%.17g truth=%.17g secs=%.3f\n",
          name.c_str(), n, join ? "join" : "pass", parts.size(), in.NumTri(),
          resolved ? 1 : 0, raised.empty() ? 0 : 1, vol, truth, secs);
      std::fflush(stdout);
    }
  }
}
