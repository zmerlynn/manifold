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

// Byte-identity pin on the SHIPPED cross-mesh boolean and winding paths.
//
// WHY IT EXISTS. The self-overlap work parameterizes upstream's `boolean3`
// instead of copying it (the reuse hierarchy: parameterize > reuse as-is >
// adapter > build). Every such change owes proof that upstream's own
// behaviour did not move. `manifold_test` proves the results stay VALID; this
// proves they stay THE SAME BYTES.
//
// WHAT IT PINS. One row per (input, operation): the digest of the emitted
// `MeshGL64` - every vertex property bit and every triangle index - plus the
// emitted `Status()`. The rows are enumerated by name, never by count, so an
// added, removed, renamed or reordered row fails.
//
// HOW TO READ A FAILURE. A moved digest means the shipped boolean's output
// changed. That is a red for any refactor claiming inertness. If a deliberate
// upstream change moved it, re-pin in the same commit and say what moved it.
//
// Values taken from UPSTREAM MASTER ITSELF, `0f6bf5200` (#2395), with this
// file added to a scratch worktree of it and nothing else changed: the bytes
// upstream's own two-operand boolean emits, in DEBUG+ASSERT
// (`MANIFOLD_OPTIMIZED=ON`, `MANIFOLD_PAR=OFF`). Re-pinned 2026-12-26 when the
// campaign was rebased from `d056b8fb7`: upstream's boolean and its default
// precision changed on purpose in between. So this pins that the one-operand
// operator's changes leave upstream's boolean byte-identical.
//
// Public API only, deliberately: this file must compile unchanged against
// both the parameterized and the unmodified `boolean3`.

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "gtest/gtest.h"
#include "manifold/manifold.h"

namespace {

using manifold::Manifold;
using manifold::MeshGL64;
using manifold::OpType;
using manifold::vec3;

uint64_t Mix(uint64_t h, uint64_t v) {
  h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
  return h;
}

uint64_t Digest(const MeshGL64& m) {
  uint64_t h = 1469598103934665603ULL;
  h = Mix(h, m.numProp);
  h = Mix(h, m.vertProperties.size());
  h = Mix(h, m.triVerts.size());
  for (double v : m.vertProperties) {
    uint64_t bits;
    std::memcpy(&bits, &v, sizeof(bits));
    h = Mix(h, bits);
  }
  for (uint64_t i : m.triVerts) h = Mix(h, i);
  return h;
}

std::filesystem::path ModelPath(const std::string& name) {
  std::filesystem::path path(__FILE__);
  return path.parent_path() / "models" / name;
}

Manifold Load(const std::string& name) {
  std::ifstream stream(ModelPath(name));
  EXPECT_TRUE(stream.is_open()) << name;
  return Manifold(manifold::ReadOBJ(stream));
}

// One pinned row. `status` is the integer value of `Manifold::Error`.
struct Row {
  const char* name;
  int status;
  uint64_t digest;
};

void CheckBoolean(const Manifold& left, const Manifold& right, OpType op,
                  const Row& row) {
  const Manifold out = left.Boolean(right, op);
  EXPECT_EQ(static_cast<int>(out.Status()), row.status) << row.name;
  EXPECT_EQ(Digest(out.GetMeshGL64()), row.digest) << row.name;
}

const char* const kCorpus[][2] = {
    {"Havocglass8_left.obj", "Havocglass8_right.obj"},
    {"Generic_Twin_7863.1.t0_left.obj", "Generic_Twin_7863.1.t0_right.obj"},
    {"Cray_left.obj", "Cray_right.obj"},
};

TEST(Boolean3ByteIdentity, CorpusBooleans) {
  const Row rows[] = {
      {"Havocglass8 Add", 0, 10382877272371673439ULL},
      {"Havocglass8 Subtract", 0, 13885178361051291125ULL},
      {"Havocglass8 Intersect", 0, 1792998845110122470ULL},
      {"GT7863 Add", 0, 17293891937292109082ULL},
      {"GT7863 Subtract", 0, 4634578286111193022ULL},
      {"GT7863 Intersect", 0, 9745466213625116750ULL},
      {"Cray Add", 0, 86239718444259268ULL},
      {"Cray Subtract", 0, 13562900192981284981ULL},
      {"Cray Intersect", 0, 14822312922513072430ULL},
  };
  int row = 0;
  for (const auto& pair : kCorpus) {
    const Manifold left = Load(pair[0]);
    const Manifold right = Load(pair[1]);
    for (const OpType op : {OpType::Add, OpType::Subtract, OpType::Intersect})
      CheckBoolean(left, right, op, rows[row++]);
  }
  EXPECT_EQ(row, static_cast<int>(std::size(rows)));
}

TEST(Boolean3ByteIdentity, SyntheticBooleans) {
  const Row rows[] = {
      {"sphere op cube Add", 0, 14227536229608446801ULL},
      {"cube op sphere Add", 0, 8675945353616740122ULL},
      {"sphere op cube Subtract", 0, 3580838302122480027ULL},
      {"cube op sphere Subtract", 0, 15910390160794760258ULL},
      {"sphere op cube Intersect", 0, 16414502664491476121ULL},
      {"cube op sphere Intersect", 0, 2311000269686146152ULL},
  };
  const Manifold a = Manifold::Sphere(1.0, {32});
  const Manifold b = Manifold::Cube(vec3(1.5)).Translate(vec3(0.3, 0.2, 0.1));
  int row = 0;
  for (const OpType op : {OpType::Add, OpType::Subtract, OpType::Intersect}) {
    CheckBoolean(a, b, op, rows[row++]);
    CheckBoolean(b, a, op, rows[row++]);
  }
  EXPECT_EQ(row, static_cast<int>(std::size(rows)));
}

// `Manifold::WindingNumber` runs `Kernel02` through `PointWinding`, a path no
// boolean above reaches with a zero-normal query operand.
TEST(Boolean3ByteIdentity, WindingQuery) {
  const Manifold a = Manifold::Sphere(1.0, {32});
  const std::vector<vec3> pts = {vec3(0.0), vec3(0.4, 0.1, 0.2),
                                 vec3(2.0, 0.0, 0.0)};
  const std::vector<int> w = a.WindingNumber(pts);
  ASSERT_EQ(w.size(), pts.size());
  EXPECT_EQ(w[0], 1) << "centre of the sphere";
  EXPECT_EQ(w[1], 1) << "inside the sphere";
  EXPECT_EQ(w[2], 0) << "outside the sphere";
}

}  // namespace
