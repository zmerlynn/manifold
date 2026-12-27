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

// Small shapes for RemoveOverlapsPerPlane. Every coordinate is dyadic, so every
// tie is exact, and each volume was computed in exact arithmetic.

#include <array>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {

using manifold::ivec3;
using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec2;
using manifold::vec3;
using Impl = Manifold::Impl;

struct Shape {
  MeshGL64 mesh;
  Shape() { mesh.numProp = 3; }
  int Vert(vec3 p) {
    mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
    return static_cast<int>(mesh.NumVert()) - 1;
  }
  void Tri(int a, int b, int c) {
    for (const int v : {a, b, c}) mesh.triVerts.push_back(v);
  }
};

// Closed walls between copies of `ring` at each of `rings`, with `caps`
// triangulating the first ring (turned over) and the last.
Shape Walls(const std::vector<std::vector<vec3>>& rings,
            const std::vector<ivec3>& caps) {
  Shape s;
  const int n = static_cast<int>(rings[0].size());
  for (const auto& ring : rings)
    for (const vec3& p : ring) s.Vert(p);
  const int last = static_cast<int>(rings.size()) - 1;
  for (int k = 0; k < last; ++k)
    for (int j = 0; j < n; ++j) {
      const int a = k * n + j, b = k * n + (j + 1) % n;
      s.Tri(a, b, a + n);
      s.Tri(b, b + n, a + n);
    }
  for (const ivec3& c : caps) {
    s.Tri(c[0], c[2], c[1]);
    s.Tri(last * n + c[0], last * n + c[1], last * n + c[2]);
  }
  return s;
}

// A section, counterclockwise in (sideways, up), swept along a path whose runs
// are parallel to x or y in plan.
Shape Tube(const std::vector<vec3>& path, const std::vector<vec2>& section,
           const std::vector<ivec3>& caps) {
  const int last = static_cast<int>(path.size()) - 1;
  const auto left = [&](int k) {
    const vec3 d = path[k + 1] - path[k];
    const double length = std::abs(d.x) + std::abs(d.y);
    return vec2(-d.y / length, d.x / length);
  };
  std::vector<std::vector<vec3>> rings;
  for (int k = 0; k <= last; ++k) {
    const vec2 n0 = left(std::max(k - 1, 0)), n1 = left(std::min(k, last - 1));
    const vec2 side = n0 == n1 ? n0 : n0 + n1;
    rings.emplace_back();
    for (const vec2& o : section)
      rings.back().push_back(path[k] + vec3(o.x * side, o.y));
  }
  return Walls(rings, caps);
}

const std::vector<vec2> kSquare = {
    {0.25, -0.25}, {0.25, 0.25}, {-0.25, 0.25}, {-0.25, -0.25}};
const std::vector<ivec3> kSquareCap = {{0, 1, 2}, {0, 2, 3}};

void AddBox(Shape& s, vec3 lo, vec3 hi) {
  const MeshGL64 box = Manifold::Cube(hi - lo).Translate(lo).GetMeshGL64();
  const int base = static_cast<int>(s.mesh.NumVert());
  for (size_t v = 0; v < box.NumVert(); ++v) s.Vert(box.GetVertPos(v));
  for (const auto v : box.triVerts) s.mesh.triVerts.push_back(base + v);
}

// The one operator under test unless B3_ONEPART_OP names another.
Impl Run(const Impl& in, bool* resolved) {
  if (std::getenv("B3_ONEPART_OP") != nullptr)
    return b3pose::RunOperator(in, nullptr, resolved);
  return manifold::RemoveOverlapsPerPlane(in, nullptr, resolved);
}

// Everything wrong with `out` as the solid of volume `volume`.
std::string Faults(const Impl& out, double volume) {
  if (out.status_ != Manifold::Error::NoError || !out.IsManifold())
    return "not closed";
  std::string faults;
  const int pierces = b3pose::SelfCrossings(out).interiorPierces;
  if (pierces > 0) faults += "crosses itself " + std::to_string(pierces) + " ";
  if (b3pose::OutputCarriesDoubledSheet(out)) faults += "doubled sheet ";
  const double got = out.GetProperty(Impl::Property::Volume);
  if (std::abs(got - volume) > 1e-9 * volume)
    faults += "volume " + std::to_string(got);
  return faults;
}

// The shape comes out right, and the check can see that it did not go in right.
void Check(const Shape& s, double volume, bool overlaps = true) {
  const Impl in(s.mesh);
  ASSERT_EQ(in.status_, Manifold::Error::NoError);
  EXPECT_EQ(Faults(in, volume).empty(), !overlaps);
  bool resolved = false;
  const Impl out = Run(in, &resolved);
  EXPECT_TRUE(resolved);
  EXPECT_EQ(Faults(out, volume), "");
}

TEST(PerPlane, Cube) {
  Shape s;
  AddBox(s, vec3(0.0), vec3(1.0));
  Check(s, 1, false);
}

TEST(PerPlane, TwoBoxes) {
  Shape s;
  AddBox(s, vec3(0.0), vec3(2.0));
  // Off the diagonals of the faces it crosses, where the crossing count is
  // blind.
  AddBox(s, vec3(1, 0.5, 0.75), vec3(3.0));
  Check(s, 17.375);
}

TEST(PerPlane, TubeCrossesItselfFlush) {
  Check(Tube({{0, 0, 0}, {4, 0, 0}, {4, 3, 0}, {2, 3, 0}, {2, -2, 0}}, kSquare,
             kSquareCap),
        3.375);
}

TEST(PerPlane, TubeRunsOverItselfTwice) {
  Check(Tube({{1, 0, 0},
              {4, 0, 0},
              {6, 0, 0},
              {6, 6, 0},
              {-2, 6, 0},
              {-2, 0, 0},
              {1, 0, 0},
              {4, 0, 0},
              {5, 0, 0},
              {5, -3, 0},
              {2.5, -3, 0.125},
              {2.5, 3, 0.125}},
             kSquare, kSquareCap),
        233.0 / 24);
}

// A flat top and, level with it, a separate ridge.
TEST(PerPlane, RidgedTube) {
  Check(Tube({{0, 0, 0}, {5, 0, 0}, {5, 4, 0}, {2.5, 4, 0}, {2.5, -2, 0}},
             {{-0.5, -0.25},
              {0.5, -0.25},
              {0.5, 0},
              {0.25, 0.25},
              {0, 0},
              {-0.125, 0.25},
              {-0.5, 0.25}},
             {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {0, 4, 6}, {4, 5, 6}}),
        2725.0 / 384);
}

// A prism whose outline runs back over itself, so that opposite walls lie on
// one another.
TEST(PerPlane, FlushOppositePrism) {
  const std::vector<vec2> outline = {
      {0, 0},   {2, 0},   {2, 2}, {1, 2}, {1, 4},    {3.5, 4},     {3.5, 3},
      {2, 3},   {2, 1},   {4, 1}, {4, 3}, {3.75, 3}, {3.75, 4.25}, {0.5, 4.25},
      {0.5, 2}, {0, 2}};
  std::vector<std::vector<vec3>> rings(2);
  for (const vec2& p : outline)
    for (const int k : {0, 1}) rings[k].push_back(vec3(p, 2.0 * k));
  Check(Walls(rings, {{0, 1, 2},
                      {0, 2, 3},
                      {0, 3, 14},
                      {0, 14, 15},
                      {8, 9, 10},
                      {8, 10, 11},
                      {8, 11, 6},
                      {8, 6, 7},
                      {14, 3, 4},
                      {14, 4, 13},
                      {4, 5, 12},
                      {4, 12, 13},
                      {5, 6, 11},
                      {5, 11, 12}}),
        20.125);
}

}  // namespace
