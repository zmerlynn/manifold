// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     https://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include <memory>
#include <string>
#include <vector>

#include "b3_pose_families.h"
#include "gtest/gtest.h"
#include "test.h"

using namespace manifold;

namespace {

constexpr double kVolumeTolerance = 1e-9;

Manifold Blk(double x0, double y0, double z0, double x1, double y1, double z1) {
  return Manifold::Cube(vec3(x1 - x0, y1 - y0, z1 - z0))
      .Translate(vec3(x0, y0, z0));
}

b3pose::Pose RingPose() {
  return b3pose::Pose{"ring",
                      {{Blk(0, 0, 0, 6, 2, 2), false},
                       {Blk(0, 4, 0, 6, 6, 2), false},
                       {Blk(0, 2, 0, 2, 4, 2), false},
                       {Blk(4, 2, 0, 6, 4, 2), false}}};
}

b3pose::Pose RotatePose(const b3pose::Pose& pose, const int perm[3],
                        const double sign[3]) {
  b3pose::Pose out = pose;
  out.name = pose.name + ".rot";
  for (b3pose::PosePart& part : out.parts) {
    MeshGL64 m = part.shape.GetMeshGL64();
    for (size_t i = 0; i + 2 < m.vertProperties.size(); i += m.numProp) {
      const double v[3] = {m.vertProperties[i], m.vertProperties[i + 1],
                           m.vertProperties[i + 2]};
      for (int a = 0; a < 3; ++a)
        m.vertProperties[i + a] = sign[a] * v[perm[a]];
    }
    part.shape = Manifold(m);
  }
  return out;
}

std::vector<b3pose::Pose> RingOrientations() {
  const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                          {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  std::vector<b3pose::Pose> out;
  for (const auto& p : perm) {
    const int parity = (p[0] == 0 && p[1] == 1) || (p[0] == 1 && p[1] == 2) ||
                               (p[0] == 2 && p[1] == 0)
                           ? 1
                           : -1;
    for (int s = 0; s < 8; ++s) {
      const double sign[3] = {(s & 1) ? -1.0 : 1.0, (s & 2) ? -1.0 : 1.0,
                              (s & 4) ? -1.0 : 1.0};
      if (parity * sign[0] * sign[1] * sign[2] < 0) continue;
      out.push_back(RotatePose(RingPose(), p, sign));
    }
  }
  return out;
}

class RingOrientationGate : public testing::TestWithParam<size_t> {};

TEST_P(RingOrientationGate, MatchesTheMeasuredAnswerState) {
  const std::vector<b3pose::Pose> orientations = RingOrientations();
  ASSERT_EQ(orientations.size(), 24u);

  const size_t index = GetParam();
  ASSERT_LT(index, orientations.size());
  const b3pose::Pose& orientation = orientations[index];
  const double truthVolume = b3pose::TruthSolid(orientation).Volume();
  EXPECT_DOUBLE_EQ(truthVolume, 64.0);

  bool resolved = false;
  b3pose::Impl output;
  const std::string raised = b3pose::RunCatchingAssertion([&] {
    output = manifold::RemoveOverlaps3D(b3pose::PoseInput(orientation), nullptr,
                                        &resolved);
  });
  ASSERT_TRUE(raised.empty()) << raised;

  // Every one of the 24 orientations answers. Four of them (16 to 19) were
  // pinned here as expected refusals when this gate was written and were
  // repaired the same day, at the row-own-end spelling: an in-plane row's own
  // end was charged at its clip end but keyed at the carried point, so the
  // delivery dedup and the at-a-source-vertex split rule both read a point
  // that is not an end of the row. This list moved because the pin went red.
  //
  // Genus and component count are deliberately NOT asserted. A rotation may
  // legitimately produce a different-but-valid solid, so the bar per
  // orientation is: an answer exists, the topology is valid, and the volume is
  // the truth. No correspondence between orientations is claimed.
  ASSERT_TRUE(resolved);
  EXPECT_TRUE(output.IsManifold());
  EXPECT_TRUE(output.Is2Manifold());
  const Manifold emitted =
      Manifold::FromImpl(std::make_shared<b3pose::Impl>(output));
  EXPECT_NEAR(emitted.Volume(), truthVolume, kVolumeTolerance);
}

std::string OrientationName(const testing::TestParamInfo<size_t>& info) {
  std::string name = "Orientation";
  if (info.param < 10) name += "0";
  name += std::to_string(info.param);
  name += "Answers";
  return name;
}

INSTANTIATE_TEST_SUITE_P(AllTwentyFour, RingOrientationGate,
                         testing::Range(size_t{0}, size_t{24}),
                         OrientationName);

}  // namespace
