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

// MANY FLUSH-TOUCHING PARTS IN ONE MESH - `cru-claude-brickwall`.
//
// The one-mesh move (`Moved::Self`, `src/boolean3.cpp`) gives the part of rank
// `r` of `count` the fraction `f = r / (count - 1)`, so two parts' moves differ
// by `step (0.125 + s) (f_a - f_b)` along an axis where their displacements
// agree. That gap shrinks as `1 / (count - 1)`, and at a tie `Shadows` decides
// on the difference of two ROUNDED displacements. This file asks, with inputs
// whose truth is known exactly, at what part count that stops working.
//
// Every input is a union of axis-aligned boxes at exact dyadic coordinates,
// each box its own closed part (12 triangles, `Manifold::Cube`'s tiling), the
// parts concatenated into one `MeshGL64` with no vertex shared between parts.
// The truth solid is the union of the boxes. The test grades in two ways:
//   - here, in floating point: the operator's receipt, the raise if any,
//     `IsManifold`, volume against the exact box-union volume (a relative
//     band, as the ledger uses), genus 0 and one component;
//   - test-side exact, out of process: with `B3_BRICK_DUMP=<file>` every box
//     and every resolved output is written in hex, and
//     `.claude/lane-reports/cru-claude-brickwall-grade.py` grades the output
//     surface against the box union in exact rationals.
//
// ENV-GATED, because a full ladder is minutes and a measurement, not a gate:
//   B3_BRICK=1                run at all (SKIP otherwise - a skip is no
//                             measurement)
//   B3_BRICK_ONLY=fam:xf,...  only these family:transform pairs
//   B3_BRICK_DUMP=<file>      write the exact-grading dump
//   B3_BRICK_SIZES=a,b,...    override the ladder for every family
//
// STOP RULE (the brief's): a family stops at its first failure plus one
// larger size.

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_exact_cells.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec3;

struct Box {
  vec3 lo, hi;
};

struct Shape {
  std::string name;
  std::vector<Box> boxes;
  // The truth's component count (each component genus 0, so the truth genus
  // is `1 - comps`). Every family is one connected solid; the two controls
  // for the row of three are two.
  int truthComps = 1;
};

// Transform applied to every box coordinate. All exact for the dyadic boxes
// built below: a power-of-two scale, and a 2^20 translation of coordinates
// below 2^9.
struct Xform {
  const char* name;
  double scale;
  double shift;
};
constexpr Xform kXforms[] = {
    {"home", 1.0, 0.0},
    {"t20", 1.0, 1048576.0},
    {"sm10", 1.0 / 1024, 0.0},
    {"sp10", 1024.0, 0.0},
};

vec3 Apply(const Xform& xf, vec3 p) {
  return vec3(xf.shift + xf.scale * p.x, xf.shift + xf.scale * p.y,
              xf.shift + xf.scale * p.z);
}

// Unit-cube tiling from the library, so the tessellation is the one every
// committed cube pose uses.
const MeshGL64& UnitCube() {
  static const MeshGL64 m = Manifold::Cube(vec3(1.0)).GetMeshGL64();
  return m;
}

MeshGL64 ShapeMesh(const Shape& s, const Xform& xf) {
  const MeshGL64& c = UnitCube();
  MeshGL64 out;
  out.numProp = 3;
  for (const Box& b : s.boxes) {
    const vec3 lo = Apply(xf, b.lo), hi = Apply(xf, b.hi);
    const uint64_t base = out.vertProperties.size() / 3;
    for (size_t i = 0; i < c.vertProperties.size(); i += c.numProp) {
      // c is the unit cube [0,1]^3, so each coordinate is 0 or 1 exactly.
      out.vertProperties.push_back(c.vertProperties[i] == 0 ? lo.x : hi.x);
      out.vertProperties.push_back(c.vertProperties[i + 1] == 0 ? lo.y : hi.y);
      out.vertProperties.push_back(c.vertProperties[i + 2] == 0 ? lo.z : hi.z);
    }
    for (uint64_t v : c.triVerts) out.triVerts.push_back(v + base);
  }
  return out;
}

double ExactUnionVolumeOfDisjointBoxes(const Shape& s, const Xform& xf) {
  // Every family below tiles its boxes without interior overlap, so the union
  // volume is the sum. Each term is a product of exact dyadics.
  double v = 0;
  for (const Box& b : s.boxes) {
    const vec3 lo = Apply(xf, b.lo), hi = Apply(xf, b.hi);
    v += (hi.x - lo.x) * (hi.y - lo.y) * (hi.z - lo.z);
  }
  return v;
}

Box UnitAt(double x, double y, double z) {
  return {vec3(x, y, z), vec3(x + 1, y + 1, z + 1)};
}

// ROW: N unit cubes along x. Rank order is spatial order (lowest corner x).
Shape Row(int n) {
  Shape s{"row." + std::to_string(n), {}};
  for (int i = 0; i < n; ++i) s.boxes.push_back(UnitAt(i, 0, 0));
  return s;
}

// WALL: N x N unit cubes in the xz plane. Rank is i N + k (x first, then z),
// so z-neighbours are rank-adjacent and x-neighbours are N apart.
Shape Wall(int n) {
  Shape s{"wall." + std::to_string(n), {}};
  for (int i = 0; i < n; ++i)
    for (int k = 0; k < n; ++k) s.boxes.push_back(UnitAt(i, 0, k));
  return s;
}

// BLOCK: N x N x N unit cubes.
Shape Block(int n) {
  Shape s{"block." + std::to_string(n), {}};
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < n; ++k) s.boxes.push_back(UnitAt(i, j, k));
  return s;
}

// RUNNING BOND: N rows of N bricks 2 x 1 x 1, row r shifted by r % 2 in x,
// so every vertical joint ends in the middle of a brick below (a T-junction)
// and three bricks meet along each joint's bottom edge.
Shape Bond(int n) {
  Shape s{"bond." + std::to_string(n), {}};
  for (int r = 0; r < n; ++r)
    for (int b = 0; b < n; ++b) {
      const double x = 2.0 * b + (r % 2);
      s.boxes.push_back({vec3(x, 0, r), vec3(x + 2, 1, r + 1)});
    }
  return s;
}

int Coprime(int n) {
  // The smallest m >= n / 2 coprime with n: a stride that sends neighbours far
  // apart in rank.
  auto gcd = [](int a, int b) {
    while (b) {
      const int t = a % b;
      a = b;
      b = t;
    }
    return a;
  };
  for (int m = n / 2; m < n; ++m)
    if (m > 0 && gcd(m, n) == 1) return m;
  return 1;
}

// SKEW: N unit cubes stacked in z, cube k shifted in x by o_k / 256. The rank
// (lowest corner, x first) follows o_k. `perm` sends z-neighbours far apart in
// rank; the control `skewmono` uses o_k = k, so z-neighbours are
// rank-adjacent. Adjacent cubes share a PARTIAL face. o_k / 256 <= 0.5 for
// N <= 128.
Shape Skew(int n, bool permuted) {
  Shape s{std::string(permuted ? "skewperm." : "skewmono.") + std::to_string(n),
          {}};
  const int m = Coprime(n);
  for (int k = 0; k < n; ++k) {
    const int o = permuted ? (k * m) % n : k;
    s.boxes.push_back(UnitAt(o / 256.0, 0, k));
  }
  return s;
}

// CONTROLS FOR THE ROW OF THREE. A flush pair plus one cube that touches
// nothing (a gap of one unit). `pairfar`: the pair first, ranks 0 and 1 of 3,
// fractions 0 and 0.5. `farpair`: the lone cube first, so the pair has
// fractions 0.5 and 1. `n` is ignored.
Shape PairFar(int) {
  return Shape{
      "pairfar", {UnitAt(0, 0, 0), UnitAt(1, 0, 0), UnitAt(3, 0, 0)}, 2};
}
Shape FarPair(int) {
  return Shape{
      "farpair", {UnitAt(-2, 0, 0), UnitAt(0, 0, 0), UnitAt(1, 0, 0)}, 2};
}

// CUSTOM, for minimal-repro searches: `B3_BRICK_BOXES="x,y,z;x,y,z;..."`,
// unit cubes at those origins (or `x,y,z,X,Y,Z` for a box), and
// `B3_BRICK_COMPS` its truth component count (default 1). `n` is ignored.
Shape Custom(int) {
  Shape s{"custom", {}};
  const char* spec = std::getenv("B3_BRICK_BOXES");
  if (spec == nullptr) return s;
  std::stringstream ss(spec);
  std::string item;
  while (std::getline(ss, item, ';')) {
    std::vector<double> c;
    std::stringstream is(item);
    std::string num;
    while (std::getline(is, num, ',')) c.push_back(std::stod(num));
    if (c.size() == 3) s.boxes.push_back(UnitAt(c[0], c[1], c[2]));
    if (c.size() == 6)
      s.boxes.push_back({vec3(c[0], c[1], c[2]), vec3(c[3], c[4], c[5])});
  }
  if (const char* k = std::getenv("B3_BRICK_COMPS"))
    s.truthComps = std::stoi(k);
  return s;
}

struct Family {
  const char* name;
  Shape (*make)(int);
  std::vector<int> ladder;
};

Shape SkewPerm(int n) { return Skew(n, true); }
Shape SkewMono(int n) { return Skew(n, false); }

const std::vector<Family>& Families() {
  static const std::vector<Family> f = {
      {"row", Row, {2, 3, 5, 10, 25, 50, 100, 250}},
      {"wall", Wall, {2, 3, 5, 10, 25, 50, 100}},
      {"block", Block, {2, 3, 5, 10, 15, 20, 25}},
      {"bond", Bond, {2, 3, 5, 10, 25, 50}},
      {"skewperm", SkewPerm, {2, 3, 5, 10, 25, 50, 100}},
      {"skewmono", SkewMono, {2, 3, 5, 10, 25, 50, 100}},
      {"pairfar", PairFar, {3}},
      {"farpair", FarPair, {3}},
      {"custom", Custom, {1}},
  };
  return f;
}

bool Wanted(const char* fam, const char* xf) {
  const char* only = std::getenv("B3_BRICK_ONLY");
  if (only == nullptr || *only == 0) return std::string(fam) != "custom";
  const std::string key = std::string(fam) + ":" + xf;
  std::stringstream ss(only);
  std::string item;
  while (std::getline(ss, item, ','))
    if (item == key) return true;
  return false;
}

std::vector<int> SizesFor(const Family& f) {
  const char* s = std::getenv("B3_BRICK_SIZES");
  if (s == nullptr || *s == 0) return f.ladder;
  std::vector<int> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, ',')) out.push_back(std::stoi(item));
  return out;
}

std::string FirstLine(const std::string& s) {
  const size_t nl = s.find('\n');
  return nl == std::string::npos ? s : s.substr(0, nl);
}

struct Outcome {
  bool ok = false;
};

Outcome RunOne(const Shape& s, const Xform& xf, FILE* dump) {
  const std::string tag = s.name + "@" + xf.name;
  const Impl input(ShapeMesh(s, xf));
  const double truthVol = ExactUnionVolumeOfDisjointBoxes(s, xf);
  Impl out;
  bool resolved = false;
  const auto t0 = std::chrono::steady_clock::now();
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(input, nullptr, &resolved); });
  const double secs =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
  if (!raised.empty()) resolved = false;
  int genus = 0, comps = 0;
  double vol = 0;
  bool manifold = false;
  if (raised.empty()) {
    const Manifold emitted = Manifold::FromImpl(std::make_shared<Impl>(out));
    b3pose::ReadSolid(emitted, &genus, &comps);
    vol = emitted.Volume();
    manifold = out.IsManifold();
  }
  const bool volOk =
      std::abs(vol - truthVol) <= 1e-9 * std::max(std::abs(truthVol), 1.0);
  Outcome o;
  o.ok = resolved && raised.empty() && manifold && volOk &&
         genus == 1 - s.truthComps && comps == s.truthComps;
  std::printf(
      "BRICK %s parts=%zu faces=%zu verdict=%s res=%d man=%d genus=%d comp=%d "
      "vol=%.17g truth=%.17g secs=%.3f at=%s\n",
      tag.c_str(), s.boxes.size(), input.NumTri(), o.ok ? "ok" : "FAIL",
      resolved ? 1 : 0, manifold ? 1 : 0, genus, comps, vol, truthVol, secs,
      raised.empty() ? "-" : FirstLine(raised).c_str());
  std::fflush(stdout);
  if (dump != nullptr) {
    std::fprintf(dump, "SHAPE %s %d %d\n", tag.c_str(), resolved ? 1 : 0,
                 s.truthComps);
    for (const Box& b : s.boxes) {
      const vec3 lo = Apply(xf, b.lo), hi = Apply(xf, b.hi);
      std::fprintf(dump, "BOX %s %a %a %a %a %a %a\n", tag.c_str(), lo.x, lo.y,
                   lo.z, hi.x, hi.y, hi.z);
    }
    if (resolved) {
      const MeshGL64 m =
          Manifold::FromImpl(std::make_shared<Impl>(out)).GetMeshGL64();
      for (size_t i = 0; i < m.vertProperties.size(); i += m.numProp)
        std::fprintf(dump, "V %s %a %a %a\n", tag.c_str(), m.vertProperties[i],
                     m.vertProperties[i + 1], m.vertProperties[i + 2]);
      for (size_t i = 0; i < m.triVerts.size(); i += 3)
        std::fprintf(dump, "T %s %llu %llu %llu\n", tag.c_str(),
                     (unsigned long long)m.triVerts[i],
                     (unsigned long long)m.triVerts[i + 1],
                     (unsigned long long)m.triVerts[i + 2]);
    }
    std::fflush(dump);
  }
  return o;
}

}  // namespace

// THE LADDER. A measurement, env-gated; it asserts nothing about the operator,
// because the point is to find where it stops answering, not to pin today.
TEST(BrickWall, Ladder) {
  const char* on = std::getenv("B3_BRICK");
  if (on == nullptr || std::string(on) != "1")
    GTEST_SKIP() << "set B3_BRICK=1 to run the ladder";
  FILE* dump = nullptr;
  if (const char* path = std::getenv("B3_BRICK_DUMP"))
    dump = std::fopen(path, "w");
  for (const Family& fam : Families()) {
    for (const Xform& xf : kXforms) {
      if (!Wanted(fam.name, xf.name)) continue;
      bool failed = false;
      for (int n : SizesFor(fam)) {
        const Outcome o = RunOne(fam.make(n), xf, dump);
        if (failed) break;  // the one larger size after the first failure
        if (!o.ok) failed = true;
      }
    }
  }
  if (dump != nullptr) std::fclose(dump);
}

// THE GENERATORS' OWN PREMISES, checked so the ladder's truth is the truth:
// every family's boxes are pairwise interior-disjoint (so the union volume is
// the sum), and the two skew stacks' rank orders differ from and equal the
// spatial order as claimed. Exact: all coordinates are small dyadics.
TEST(BrickWall, TheGeneratorsTileWithoutOverlapAndRankAsClaimed) {
  auto overlap = [](const Box& a, const Box& b) {
    return a.lo.x < b.hi.x && b.lo.x < a.hi.x && a.lo.y < b.hi.y &&
           b.lo.y < a.hi.y && a.lo.z < b.hi.z && b.lo.z < a.hi.z;
  };
  for (const Family& fam : Families())
    for (int n : {2, 3, 5, 10}) {
      if (std::string(fam.name) == "custom") continue;
      const Shape s = fam.make(n);
      for (size_t i = 0; i < s.boxes.size(); ++i)
        for (size_t j = i + 1; j < s.boxes.size(); ++j)
          ASSERT_FALSE(overlap(s.boxes[i], s.boxes[j]))
              << s.name << " boxes " << i << " " << j;
    }
  // Rank by lowest corner (x, then y, then z), as `SelfMoveParts` ranks.
  for (bool permuted : {true, false}) {
    const Shape s = Skew(10, permuted);
    const Impl in(ShapeMesh(s, kXforms[0]));
    const manifold::SelfParts parts = manifold::SelfMoveParts(in);
    ASSERT_EQ(parts.count, 10);
    // The rank of the part holding box k is the rank of its lowest corner.
    std::vector<int> rankOfBox(10, -1);
    for (size_t v = 0; v < in.NumVert(); ++v) {
      const vec3 p = in.vertPos_[v];
      for (int k = 0; k < 10; ++k)
        if (p == s.boxes[k].lo) rankOfBox[k] = parts.rank[v];
    }
    int maxStep = 0;
    for (int k = 0; k + 1 < 10; ++k)
      maxStep = std::max(maxStep, std::abs(rankOfBox[k + 1] - rankOfBox[k]));
    if (permuted)
      EXPECT_GE(maxStep, 4) << "z-neighbours should be far apart in rank";
    else
      EXPECT_EQ(maxStep, 1) << "z-neighbours should be rank-adjacent";
  }
}

namespace {
Shape NamedShape(const std::string& fam, int n) {
  for (const Family& f : Families())
    if (fam == f.name) return f.make(n);
  return Shape{};
}
const Xform& NamedXform(const std::string& name) {
  for (const Xform& xf : kXforms)
    if (name == xf.name) return xf;
  return kXforms[0];
}
}  // namespace

// ONE SHAPE, DUMPED. `B3_BRICK_DISSECT=fam:n:xf`. Prints the parts, every
// crossing record with both ends' parts, and the parity tally the raise reads.
TEST(BrickWall, Dissect) {
  const char* spec = std::getenv("B3_BRICK_DISSECT");
  if (spec == nullptr || *spec == 0)
    GTEST_SKIP() << "set B3_BRICK_DISSECT=fam:n:xf";
  std::stringstream ss(spec);
  std::string fam, nstr, xfs;
  std::getline(ss, fam, ':');
  std::getline(ss, nstr, ':');
  std::getline(ss, xfs, ':');
  const Shape s = NamedShape(fam, std::stoi(nstr));
  const Xform& xf = NamedXform(xfs.empty() ? "home" : xfs);
  const Impl in(ShapeMesh(s, xf));
  const manifold::SelfParts parts = manifold::SelfMoveParts(in);
  std::printf("SHAPE %s@%s verts=%zu tris=%zu parts=%d eps=%a\n",
              s.name.c_str(), xf.name, in.NumVert(), in.NumTri(), parts.count,
              in.epsilon_);
  for (size_t v = 0; v < in.NumVert(); ++v)
    std::printf("VERT %zu part=%d (%.17g %.17g %.17g)\n", v, parts.rank[v],
                in.vertPos_[v].x, in.vertPos_[v].y, in.vertPos_[v].z);
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const int a = in.halfedge_.Start(3 * t), b = in.halfedge_.Start(3 * t + 1),
              c = in.halfedge_.Start(3 * t + 2);
    std::printf("FACE %zu part=%d verts=%d,%d,%d n=(%g %g %g)\n", t,
                parts.rank[a], a, b, c, in.faceNormal_[t].x,
                in.faceNormal_[t].y, in.faceNormal_[t].z);
  }
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int h = x.p1q2[k][0], f = x.p1q2[k][1];
    const int a = in.halfedge_.Start(h), b = in.halfedge_.End(h);
    const int fv = in.halfedge_.Start(3 * f);
    std::printf(
        "REC %zu he=%d (%d->%d) edgePart=%d face=%d facePart=%d x12=%d "
        "v12=(%.17g %.17g %.17g)\n",
        k, h, a, b, parts.rank[a], f, parts.rank[fv], x.x12[k], x.v12[k].x,
        x.v12[k].y, x.v12[k].z);
  }
#ifdef MANIFOLD_DEBUG
  manifold::ParityTally tally;
  bool resolved = false;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally); });
  std::printf("RAISED %s\n", raised.empty() ? "-" : FirstLine(raised).c_str());
  if (tally.has_value()) {
    for (int e : tally->oddSourceEdges)
      std::printf("ODDEDGE he=%d (%d->%d)\n", e, in.halfedge_.Start(e),
                  in.halfedge_.End(e));
    for (const auto& p : tally->oddFacePairSegments)
      std::printf("ODDPAIR %d %d (parts %d %d)\n", p.first, p.second,
                  parts.rank[in.halfedge_.Start(3 * p.first)],
                  parts.rank[in.halfedge_.Start(3 * p.second)]);
  } else {
    std::printf("TALLY not computed\n");
  }
#endif
}

// ============================================================================
// THE NAMED BRICK TESTS. Not env-gated: each asserts the exact truth.
namespace {
// The truth solid: the union of the boxes, by upstream's booleans.
Manifold TruthOf(const Shape& s) {
  std::vector<Manifold> boxes;
  for (const Box& b : s.boxes)
    boxes.push_back(Manifold::Cube(b.hi - b.lo).Translate(b.lo));
  return Manifold::BatchBoolean(boxes, manifold::OpType::Add);
}

// Runs the operator at home and asserts the exact answer: resolved with no
// raise, manifold output, the box union's genus and component count, a
// symmetric difference of zero against the union, and the exact cell grade
// against the input's own winding (`b3_exact_cells.h`). The union is built by
// upstream's booleans, which is also how the operator composes three or more
// parts, so the cell grade is the one that cannot agree with the operator by
// sharing its route. A float `Volume()` equality is not asserted: it is a
// rounded sum whose bits depend on the triangle order.
void ExpectTheExactUnion(const Shape& s) {
  const Impl input(ShapeMesh(s, kXforms[0]));
  Impl out;
  bool resolved = false;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(input, nullptr, &resolved); });
  ASSERT_TRUE(raised.empty()) << s.name << ": " << FirstLine(raised);
  EXPECT_TRUE(resolved) << s.name;
  EXPECT_TRUE(out.IsManifold()) << s.name;
  const Manifold emitted = Manifold::FromImpl(std::make_shared<Impl>(out));
  int genus = 0, comps = 0;
  b3pose::ReadSolid(emitted, &genus, &comps);
  EXPECT_EQ(comps, s.truthComps) << s.name;
  EXPECT_EQ(genus, 1 - s.truthComps) << s.name;
  EXPECT_EQ(b3pose::SymmetricDifferenceVolume(emitted, TruthOf(s)), 0.0)
      << s.name;
  const b3exact::CellGrade g = b3exact::GradeAgainstInputWinding(
      b3exact::FromMeshGL(ShapeMesh(s, kXforms[0])),
      b3exact::FromMeshGL(emitted.GetMeshGL64()));
  EXPECT_TRUE(g.Exact()) << s.name << ": " << g.Say();
}
}  // namespace

// A ROW OF THREE FLUSH UNIT CUBES, ONE MESH. It failed at
// `kFacePairSegmentParity` until `LabelSides`' step 2b was deleted: every
// vertex of the middle cube lies on a neighbour's wall, the label fell back to
// the seed, and step 2b replaced the seed's moved count with an unmoved edge
// midpoint's, which sat on cube 0's wall and read "inside".
TEST(BrickWall, ARowOfThreeFlushCubesResolves) { ExpectTheExactUnion(Row(3)); }

// THE SAME ROW AT 250 CUBES (3,000 triangles). At home every same-facing tie
// of a row sits at y, z in {0, 1}, far below the bounding box's scale, so the
// move's per-part margin stays several ulps at every length
// (`cru-claude-brickwall` entry 5).
TEST(BrickWall, ARowOf250FlushCubesResolves) { ExpectTheExactUnion(Row(250)); }

// Three unit cubes in an L in the xz plane: `(0,0,0)`, `(1,0,0)` and `(0,0,1)`.
// Cube `(0,0,1)`'s bottom face meets cube `(1,0,0)`'s left wall only along the
// line where all three cubes meet, a triple point of three parts. Three parts
// take the join (`JoinParts`): each cube is resolved alone and upstream's
// booleans compose them, so the three-part corner is decided pair by pair
// inside the booleans. Volume 3, one component.
TEST(BrickWall, AnLOfThreeCubesResolves) {
  Shape l{"l.xz", {UnitAt(0, 0, 0), UnitAt(1, 0, 0), UnitAt(0, 0, 1)}};
  ExpectTheExactUnion(l);
}

// The 2x2 wall of unit cubes in the xz plane: every 2x2 corner is the L above,
// plus a fourth part. The truth is a 2x1x2 box, volume 4.
TEST(BrickWall, ATwoByTwoWallResolves) { ExpectTheExactUnion(Wall(2)); }
