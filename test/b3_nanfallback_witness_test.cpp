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

// A retained coincident stretch whose two ends are constructed reaches
// Kernel12's fixed-index fallback and then the coincident-cut delivery. The
// current pos[0] choice makes the operator publish no answer; changing that one
// endpoint in a temporary source counterfactual made the exact-truth solid.
// This fixture commits the real failure and its nearest resolving shape
// control without committing that speculative producer change.

#include <memory>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"
#include "manifold/manifold.h"

namespace {
using manifold::Intersections;
using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec3;
using Impl = Manifold::Impl;

MeshGL64 Concat(const std::vector<Manifold>& parts) {
  MeshGL64 out;
  out.numProp = 3;
  for (const Manifold& part : parts) {
    const MeshGL64 p = part.GetMeshGL64();
    const uint64_t base = out.vertProperties.size() / 3;
    for (size_t i = 0; i < p.vertProperties.size(); i += p.numProp) {
      out.vertProperties.push_back(p.vertProperties[i]);
      out.vertProperties.push_back(p.vertProperties[i + 1]);
      out.vertProperties.push_back(p.vertProperties[i + 2]);
    }
    for (uint64_t v : p.triVerts) out.triVerts.push_back(v + base);
  }
  return out;
}

Impl ThreeBoxes(double thirdLow) {
  const Manifold cutter =
      Manifold::Cube(vec3(2.0)).Translate(vec3(0.0, -2.0, 0.0));
  const Manifold overlap = Manifold::Cube(vec3(2.0)).Translate(
      vec3(-1.401123046875, -1.91943359375, 0.862060546875));
  const double thirdHigh = 3.087646484375;
  const Manifold third =
      Manifold::Cube(vec3(2.0, 2.0, thirdHigh - thirdLow))
          .Translate(vec3(0.56396484375, -1.91943359375, thirdLow));
  return Impl(Concat({cutter, overlap, third}));
}

void ExpectSolid(const Impl& out, bool resolved, size_t triangles,
                 double truthVolume) {
  ASSERT_EQ(out.status_, Manifold::Error::NoError);
  EXPECT_TRUE(resolved);
  EXPECT_TRUE(out.IsManifold());
  EXPECT_TRUE(out.Is2Manifold());
  EXPECT_FALSE(out.IsSelfIntersecting());
  EXPECT_EQ(out.NumTri(), triangles);
  const Manifold solid = Manifold::FromImpl(std::make_shared<Impl>(out));
  EXPECT_NEAR(solid.Volume(), truthVolume, 1e-12);
}

TEST(NanFallbackWitness, TwoConstructedEndsReachTheFixedIndexFallback) {
  const Impl in = ThreeBoxes(0.5);
  const Intersections rows = manifold::SelfIntersect12(in);
  const vec3 low(0.56396484375, -1.91943359375, 0.89697265625);
  const vec3 high(0.56396484375, -1.91943359375, 2.862060546875);
  const vec3 cut(0.56396484375, -1.91943359375, 2.0);
  int fallbackEdge = -1;
  int fallbackRows = 0;
  for (size_t k = 0; k < rows.p1q2.size(); ++k) {
    const int edge = rows.p1q2[k][0];
    const int face = rows.p1q2[k][1];
    if (!b3pose::EdgeLiesInFacePlane(in, edge, face)) continue;
    const manifold::InPlaneSegment seg = manifold::InPlaneMeet(in, edge, face);
    if (!seg.ok || seg.pos[0] != low || seg.pos[1] != high) continue;
    ++fallbackRows;
    fallbackEdge = edge;
    EXPECT_EQ(seg.vert[0], -1);
    EXPECT_EQ(seg.vert[1], -1);
    EXPECT_EQ(rows.x12[k], 0);
    EXPECT_EQ(rows.v12[k], low);
  }
  ASSERT_EQ(fallbackRows, 1);

  int cuts = 0;
  for (size_t k = 0; k < rows.p1q2.size(); ++k) {
    if (rows.p1q2[k][0] != fallbackEdge || rows.v12[k] != cut) continue;
    EXPECT_FALSE(
        b3pose::EdgeLiesInFacePlane(in, fallbackEdge, rows.p1q2[k][1]));
    ++cuts;
  }
  EXPECT_EQ(cuts, 1);

  bool resolved = false;
  const Impl out = manifold::RemoveOverlaps3D(in, nullptr, &resolved);
  ExpectSolid(out, resolved, 54, 20.844564750499558);
}

TEST(NanFallbackWitness, OneBuriedEndpointIsTheNearestResolvingControl) {
  const Impl in = ThreeBoxes(1.087646484375);
  bool resolved = false;
  const Impl out = manifold::RemoveOverlaps3D(in, nullptr, &resolved);
  ExpectSolid(out, resolved, 54, 20.114386889967136);
}
}  // namespace
