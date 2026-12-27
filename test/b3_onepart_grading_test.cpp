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

// One-part grading set. Every input here is ONE connected closed shell that
// crosses itself: a tube swept along a polyline. The truth is the union of the
// tube's segments, each a closed solid of its own. Neighbouring segments share
// one cap with the same triangulation, so the union is the tube's {w >= 1}
// solid.
//
// The readouts are not gates: they print one row per pose and never fail on
// what the operator did.
//
// The second family (OnePartInvert) is one shell with parts turned inside out
// by moving a surface further than the local feature size. The insets have
// winding -1 and -2 inside, the square wavy rings -1, the elbows 2. Its truth
// is stated at `WindingSolids` and checked, without a 3D boolean, by
// OnePartInvert.Truth.
//
// The third family (OnePartSeam) is one shell with one place where two sheets
// come close. It is graded in units of the mesh's own epsilon.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "b3_pose_families.h"
#include "b3_ray_winding.h"
#include "gtest/gtest.h"

namespace {

using b3pose::Pose;
using b3pose::PosePart;
using b3pose::PoseRecord;
namespace la = linalg;
using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec2;
using manifold::vec3;

// The cross-section, as (u, v) offsets listed counter-clockwise from the
// horizontal axis toward +z.
std::vector<vec2> Square(double h) {
  return {{h, -h}, {h, h}, {-h, h}, {-h, -h}};
}

std::vector<vec2> Ngon(double r, int n) {
  std::vector<vec2> out;
  const double kPi = 3.14159265358979323846;
  for (int j = 0; j < n; ++j) {
    const double a = 2 * kPi * (j + 0.5) / n;
    out.push_back({r * std::cos(a), r * std::sin(a)});
  }
  return out;
}

// B3_ONEPART_JITTER=<size> moves every vertex by a fixed pseudo-random offset
// of that size. Every truth here is built from the moved vertices, so it
// follows the moved shape. A test of one pose sets the size itself.
double jitterSize = [] {
  const char* env = std::getenv("B3_ONEPART_JITTER");
  return env != nullptr ? std::atof(env) : 0.0;
}();

class Jitter {
 public:
  void operator()(vec3& p) {
    if (jitterSize == 0) return;
    const double x = Unit(), y = Unit(), z = Unit();
    p += jitterSize * vec3(x, y, z);
  }

 private:
  double Unit() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) / 9007199254740992.0 * 2 - 1;
  }
  uint64_t state_ = 0x9e3779b97f4a7c15ULL;
};

// Ring k sits in the vertical plane that bisects the path's turn at point k.
// The path must never be vertical. A closed path does not repeat its first
// point.
std::vector<std::vector<vec3>> Rings(const std::vector<vec3>& path,
                                     const std::vector<vec2>& section,
                                     bool closed = false) {
  const int K = static_cast<int>(path.size());
  const auto dir = [&](int k) {
    const vec3 step = path[(k + 1) % K] - path[k];
    const vec2 d(step.x, step.y);
    return d / std::sqrt(d.x * d.x + d.y * d.y);
  };
  std::vector<std::vector<vec3>> rings(K);
  for (int k = 0; k < K; ++k) {
    const vec2 d0 = dir(k > 0 ? k - 1 : closed ? K - 1 : 0);
    const vec2 d1 = dir(k < K - 1 || closed ? k : K - 2);
    vec2 bis = d0 + d1;
    bis = bis / std::sqrt(bis.x * bis.x + bis.y * bis.y);
    const double stretch = 1.0 / (bis.x * d1.x + bis.y * d1.y);
    const vec3 H(-bis.y * stretch, bis.x * stretch, 0.0);
    for (const vec2& o : section)
      rings[k].push_back(path[k] + o.x * H + vec3(0, 0, o.y));
  }
  return rings;
}

// The closed shell over rings [k0, k1], capped at both ends by a fan, or with
// `closed` the shell that joins ring k1 back to ring k0 and has no caps.
MeshGL64 ShellMesh(const std::vector<std::vector<vec3>>& rings, int k0, int k1,
                   bool closed = false) {
  const int n = static_cast<int>(rings[0].size());
  MeshGL64 m;
  m.numProp = 3;
  for (int k = k0; k <= k1; ++k)
    for (const vec3& p : rings[k])
      m.vertProperties.insert(m.vertProperties.end(), {p.x, p.y, p.z});
  const auto id = [&](int k, int j) {
    return static_cast<uint64_t>((k > k1 ? 0 : k - k0) * n + (j % n));
  };
  for (int k = k0; k < (closed ? k1 + 1 : k1); ++k)
    for (int j = 0; j < n; ++j) {
      m.triVerts.insert(m.triVerts.end(),
                        {id(k, j), id(k, j + 1), id(k + 1, j)});
      m.triVerts.insert(m.triVerts.end(),
                        {id(k, j + 1), id(k + 1, j + 1), id(k + 1, j)});
    }
  for (int j = 1; j + 1 < n && !closed; ++j) {
    m.triVerts.insert(m.triVerts.end(), {id(k0, 0), id(k0, j + 1), id(k0, j)});
    m.triVerts.insert(m.triVerts.end(), {id(k1, 0), id(k1, j), id(k1, j + 1)});
  }
  return m;
}

Manifold Shell(const std::vector<std::vector<vec3>>& rings, int k0, int k1) {
  return Manifold(ShellMesh(rings, k0, k1));
}

Pose TubePose(const std::string& name, const std::vector<vec3>& path,
              const std::vector<vec2>& section) {
  auto rings = Rings(path, section);
  const int K = static_cast<int>(path.size());
  Jitter jitter;
  for (auto& ring : rings)
    for (vec3& p : ring) jitter(p);
  Pose pose;
  pose.name = name;
  pose.input = Shell(rings, 0, K - 1);
  for (int k = 0; k + 1 < K; ++k) {
    PosePart part;
    part.shape = Shell(rings, k, k + 1);
    pose.parts.push_back(part);
  }
  return pose;
}

// Two straight arms that cross at the origin at `degrees`, joined by a wide
// detour so the whole thing is one tube. Arm B rides `dz` above arm A.
std::vector<vec3> CrossPath(double degrees, double dz) {
  const double t = std::tan(degrees * 3.14159265358979323846 / 180.0);
  return {{-3, 0, 0},  {3, 0, 0},        {6, 0, 0},  {6, 5, dz / 2},
          {-6, 5, dz}, {-6, -6 * t, dz}, {0, 0, dz}, {4.5, 4.5 * t, dz}};
}

// A screw thread: `turns` turns of `perTurn` straight segments at radius 2.
std::vector<vec3> ThreadPath(double pitch, int turns, int perTurn) {
  std::vector<vec3> path;
  const double kPi = 3.14159265358979323846;
  for (int i = 0; i <= turns * perTurn; ++i) {
    const double a = 2 * kPi * i / perTurn;
    path.push_back({2 * std::cos(a), 2 * std::sin(a), pitch * i / perTurn});
  }
  return path;
}

// A bar folded back over itself: out along +x, around a square U-turn, and
// back along -x at `gap` in y from the first arm.
std::vector<vec3> FoldPath(double gap, double dz) {
  return {{-3, 0, 0}, {3, 0, 0},    {5, 0, 0},
          {5, 3, dz}, {3, gap, dz}, {-3, gap, dz}};
}

std::vector<Pose> OnePartPoses() {
  std::vector<Pose> poses;
  const auto name = [](const char* fam, const char* sec, double a, double b) {
    char buf[96];
    std::snprintf(buf, sizeof buf, "%s.%s.%g.%g", fam, sec, a, b);
    return std::string(buf);
  };
  const std::vector<std::pair<const char*, std::vector<vec2>>> sections = {
      {"sq", Square(0.25)}, {"oct", Ngon(0.25, 8)}};
  for (const auto& [sec, section] : sections) {
    // dz = 0.75 is the control: the arms miss each other.
    for (const double deg : {60.0, 30.0, 10.0, 3.0, 1.0})
      for (const double dz : {0.0, 0.125, 0.25, 0.5, 0.75})
        poses.push_back(
            TubePose(name("cross", sec, deg, dz), CrossPath(deg, dz), section));
    // pitch = 0.75 is the control: the turns do not touch.
    for (const double pitch : {0.75, 0.5, 0.375, 0.25, 0.125})
      poses.push_back(TubePose(name("thread", sec, pitch, 12),
                               ThreadPath(pitch, 3, 12), section));
    // gap = 1 is the control.
    for (const double gap : {1.0, 0.5, 0.375, 0.25, 0.0})
      for (const double dz : {0.0, 0.125})
        poses.push_back(
            TubePose(name("fold", sec, gap, dz), FoldPath(gap, dz), section));
  }
  return poses;
}

// Larger overlapping threads, off unless B3_ONEPART_SCALE is set.
std::vector<Pose> ScalePoses() {
  std::vector<Pose> poses;
  for (const auto& [n, perTurn, turns] :
       {std::array<int, 3>{8, 24, 6}, std::array<int, 3>{16, 48, 10},
        std::array<int, 3>{24, 96, 14}}) {
    char buf[96];
    std::snprintf(buf, sizeof buf, "spring.%d.%d.%d", n, perTurn, turns);
    poses.push_back(
        TubePose(buf, ThreadPath(0.3125, turns, perTurn), Ngon(0.25, n)));
  }
  return poses;
}

void Readout(const std::vector<Pose>& poses);

TEST(OnePartGrading, Readout) { Readout(OnePartPoses()); }

TEST(OnePartGrading, Scale) {
  if (std::getenv("B3_ONEPART_SCALE") == nullptr) GTEST_SKIP();
  Readout(ScalePoses());
}

// What is wrong with a published surface on its own terms, whoever made it:
// "open" where it is no closed oriented manifold, "crosses" where an edge of it
// passes through the inside of one of its faces, empty where neither.
std::string Invalid(const Manifold::Impl& out, double* deepest) {
  *deepest = 0;
  if (out.status_ != Manifold::Error::NoError || !out.IsManifold())
    return "open";
  b3pose::SecondPassReading r;
  const std::string raise =
      b3pose::RunCatchingAssertion([&] { r = b3pose::SelfCrossings(out); });
  if (!raise.empty()) return "unread";
  if (r.interiorPierces == 0) return "";
  *deepest = r.deepestPierce;
  char buf[96];
  std::snprintf(buf, sizeof buf, "crosses %d, deepest %.1e", r.interiorPierces,
                r.deepestPierce);
  return buf;
}

// How a row of a readout came out. The first three pass.
enum Grade { kOk, kEps, kXeps, kXdeep, kFail, kWrong, kNumGrades };
constexpr const char* kGradeNames[] = {"ok",    "eps",  "xeps",
                                       "XDEEP", "fail", "WRONG"};

void Readout(const std::vector<Pose>& poses) {
  int ok = 0, raised = 0, unresolved = 0, wrongs = 0, total = 0;
  int invalid = 0, failedCheck = 0;
  int grades[kNumGrades] = {};
  std::printf("%-24s %5s %-10s %12s %12s %10s %8s  %-5s %s\n", "pose", "tris",
              "verdict", "truth vol", "out vol", "symdiff", "ms", "grade",
              "raise");
  // B3_ONEPART_ONLY=<name> runs one pose and lets the operator talk.
  const char* only = std::getenv("B3_ONEPART_ONLY");
  if (only != nullptr) manifold::ManifoldParams().verbose = 1;
  for (const Pose& pose : poses) {
    if (only != nullptr && pose.name != only) continue;
    const auto input = b3pose::PoseInput(pose);
    // The premises of this file, checked per pose.
    ASSERT_EQ(pose.input.Status(), Manifold::Error::NoError) << pose.name;
    ASSERT_EQ(b3pose::ShellCount(pose.input), 1) << pose.name;
    for (const PosePart& part : pose.parts) {
      ASSERT_EQ(part.shape.Status(), Manifold::Error::NoError) << pose.name;
      ASSERT_GT(part.shape.Volume(), 0.0) << pose.name;
    }
    const auto t0 = std::chrono::steady_clock::now();
    Manifold::Impl published;
    const PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
    const double ms = std::chrono::duration<double, std::milli>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
    // `RunPose` clears `resolved` when the operator published an answer that
    // lost input material or has a doubled sheet. If the operator itself called
    // that answer resolved, measure it: it reads WRONG by the usual band, or
    // "demoted" where the solid is right and only the harness objects.
    double volume = rec.volume, difference = rec.symmetricDifference;
    bool wrong = rec.wrong, demoted = false;
    if (!rec.Raised() && !rec.resolved) {
      published = b3pose::RunOperator(input, nullptr, &demoted);
      const Manifold out =
          Manifold::FromImpl(std::make_shared<Manifold::Impl>(published));
      Manifold truth;
      for (const PosePart& part : pose.parts) truth += part.shape;
      volume = out.Volume();
      difference = b3pose::SymmetricDifferenceVolume(out, truth);
      wrong = demoted &&
              std::abs(difference) >
                  b3pose::kSymDiffRelBand * std::max(rec.truthVolume, 1.0);
    }
    double deepest = 0;
    const std::string fault = rec.Raised() ? "" : Invalid(published, &deepest);
    if (!fault.empty()) ++failedCheck;
    // The grade against the mesh's own epsilon. A surface moved by eps changes
    // the solid by eps times its area, so that is the band.
    //   ok     closed, no crossing, the strict band
    //   eps    closed, no crossing, inside the band
    //   xeps   closed, inside the band, crosses itself no deeper than eps: two
    //          sheets that close may come out either way round
    //   XDEEP  closed, crosses itself deeper than eps, whatever the band says
    //   fail   an answer the caller can see is none: raised, open, unresolved
    //   WRONG  closed, called resolved, outside the band
    const double eps = input.epsilon_;
    const double band = eps * b3pose::TruthSolid(pose).SurfaceArea();
    const bool crosses = !fault.empty() && fault != "open" && fault != "unread";
    const bool strict =
        std::abs(difference) <=
        b3pose::kSymDiffRelBand * std::max(rec.truthVolume, 1.0);
    Grade grade = kFail;
    if (!rec.Raised() && (rec.resolved || demoted) &&
        (fault.empty() || crosses))
      grade = crosses && !(deepest <= eps)      ? kXdeep
              : strict && !demoted && !crosses  ? kOk
              : !(std::abs(difference) <= band) ? kWrong
              : crosses                         ? kXeps
                                                : kEps;
    ++grades[grade];
    const bool bad = rec.resolved && !fault.empty();
    const char* verdict = rec.Raised()    ? "RAISED"
                          : wrong         ? "WRONG"
                          : bad           ? "INVALID"
                          : demoted       ? "demoted"
                          : !rec.resolved ? "unresolved"
                                          : "ok";
    ++total;
    if (rec.Raised())
      ++raised;
    else if (wrong)
      ++wrongs;
    else if (!rec.resolved)
      ++unresolved;
    else if (bad)
      ++invalid;
    else
      ++ok;
    std::string raise = rec.raisedAt + fault;
    for (char& c : raise)
      if (c == '\n') c = ' ';
    const size_t cut = raise.find("boolean_result.cpp");
    if (cut != std::string::npos) raise = raise.substr(cut + 18);
    std::printf("%-24s %5d %-10s %12.6f %12.6f %10.2e %8.1f  %-5s %.150s\n",
                pose.name.c_str(), static_cast<int>(input.NumTri()), verdict,
                rec.truthVolume, volume, difference, ms, kGradeNames[grade],
                raise.c_str());
    std::fflush(stdout);
  }
  std::printf("GRADE %d:", total);
  for (int g = 0; g < kNumGrades; ++g)
    std::printf(" %s %d%s", kGradeNames[g], grades[g],
                g + 1 < kNumGrades ? "," : "\n");
  std::printf(
      "TOTAL %d: ok %d, raised %d, unresolved %d, wrong %d, invalid only %d\n",
      total, ok, raised, unresolved, wrongs, invalid);
  std::printf("  TOTAL rows that failed the validity check: %d\n", failedCheck);
}

// ---------------------------------------------------------------------------
// The fold-back family.
// ---------------------------------------------------------------------------

// The winding of a closed mesh as solids. `atLeast[k]` is where it is k + 1 or
// more, `atMost[k]` where it is -(k + 1) or less.
struct WindingLevels {
  std::vector<Manifold> atLeast, atMost;
};

// For any closed mesh that carries positions only. Join every triangle to one
// apex: the signed tetrahedra sum to the winding, because each inner face is
// used once each way. `P[k]` is where at least k + 1 positive tetrahedra
// overlap, `N[k]` the same for negative ones. The winding is at least 1 exactly
// where, for some k, the first holds and the second does not. Upstream booleans
// of convex tetrahedra do the rest. They can leave a seam with no gap inside a
// solid, so its volume is meant and its genus and shell count are not.
WindingLevels WindingSolids(const MeshGL64& mesh) {
  const auto at = [&](uint64_t v) {
    return vec3(mesh.vertProperties[3 * v], mesh.vertProperties[3 * v + 1],
                mesh.vertProperties[3 * v + 2]);
  };
  vec3 lo(at(0)), hi(at(0));
  for (uint64_t v = 0; v < mesh.NumVert(); ++v) {
    lo = la::min(lo, at(v));
    hi = la::max(hi, at(v));
  }
  // Off the centre, so that few faces have the apex in their plane. A face that
  // does has a flat tetrahedron and is skipped.
  const vec3 apex = (lo + hi) / 2.0 + (hi - lo) * vec3(0.0137, 0.0219, 0.0171);
  std::vector<Manifold> P, N;
  for (size_t t = 0; t < mesh.NumTri(); ++t) {
    const vec3 a = at(mesh.triVerts[3 * t]), b = at(mesh.triVerts[3 * t + 1]),
               c = at(mesh.triVerts[3 * t + 2]);
    const double volume = la::dot(a - apex, la::cross(b - apex, c - apex));
    if (volume == 0) continue;
    std::vector<Manifold>& level = volume > 0 ? P : N;
    const Manifold tet = b3pose::Tet(a, b, c, apex);
    level.push_back(Manifold());
    for (size_t k = level.size() - 1; k > 0; --k)
      level[k] += level[k - 1] ^ tet;
    level[0] += tet;
    // Asking for the size evaluates the booleans now, so no tree builds up.
    for (Manifold& solid : level) solid.NumTri();
    if (level.back().IsEmpty()) level.pop_back();
  }
  // Where the first count beats the second by more than `k`.
  const auto beats = [](const std::vector<Manifold>& A,
                        const std::vector<Manifold>& B) {
    std::vector<Manifold> out;
    for (size_t k = 0; k < A.size(); ++k) {
      Manifold solid;
      for (size_t j = 0; j + k < A.size(); ++j)
        solid += j < B.size() ? A[j + k] - B[j] : A[j + k];
      out.push_back(solid);
    }
    return out;
  };
  return {beats(P, N), beats(N, P)};
}

struct InvertPose {
  Pose pose;
  bool folds = false;  // false for a control
  // A fold whose walls stack in shared planes, so that a failure may be a tie
  // and not the fold. Reported apart.
  bool flat = false;
  // Where the winding is stated from the construction, and what it is there.
  std::vector<std::pair<vec3, int>> known;
  // The volume of the truth from a formula, or negative where there is none.
  double volume = -1;
  // The integral of the winding, from its level solids.
  double integral = 0;
  // Volume of a level solid outside the level below it. There is none unless
  // the booleans moved a piece from one level to another.
  double stray = 0;
};

InvertPose MakeInvertPose(const std::string& name, const MeshGL64& mesh) {
  InvertPose out;
  out.pose.name = name;
  out.pose.input = Manifold(mesh);
  PosePart truth;
  const WindingLevels levels = WindingSolids(mesh);
  truth.shape = levels.atLeast[0];
  for (const Manifold& solid : levels.atLeast) out.integral += solid.Volume();
  for (const Manifold& solid : levels.atMost) out.integral -= solid.Volume();
  for (size_t k = 1; k < levels.atLeast.size(); ++k)
    out.stray += (levels.atLeast[k] - levels.atLeast[k - 1]).Volume();
  out.pose.parts.push_back(truth);
  return out;
}

// The inner wall of a mesh shell tool: every vertex pushed in by the wall
// thickness and nothing trimmed. The rounded box has half-size `h`, and its
// edges and corners have radius `r`, `m` steps to a quarter turn. Every vertex
// is pushed in by `d` along its own normal. Where `d > r` the rounding turns
// inside out: the flat faces pass through each other near every edge. `tilt`
// turns the result to a general direction, which changes the vertex that is
// highest.
InvertPose InsetPose(const std::string& name, vec3 h, int m, double r, double d,
                     bool tilt) {
  MeshGL64 mesh;
  mesh.numProp = 3;
  // Octant `s` (bit i set: the negative side of axis i) carries the directions
  // (i, j, m - i - j) / m, normalized.
  const int perOctant = (m + 1) * (m + 2) / 2;
  std::vector<vec3> round;  // the box corner plus the direction, to orient by
  for (int s = 0; s < 8; ++s)
    for (int i = 0; i <= m; ++i)
      for (int j = 0; i + j <= m; ++j) {
        const vec3 sign(s & 1 ? -1 : 1, s & 2 ? -1 : 1, s & 4 ? -1 : 1);
        const vec3 n = la::normalize(vec3(i, j, m - i - j)) * sign;
        const vec3 p = sign * (h - r) + r * n - d * n;
        round.push_back(sign + n);
        mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
      }
  const auto id = [&](int s, std::array<int, 3> n) {
    int before = 0;
    for (int i = 0; i < n[0]; ++i) before += m + 1 - i;
    return static_cast<uint64_t>(s * perOctant + before + n[1]);
  };
  const auto tri = [&](uint64_t a, uint64_t b, uint64_t c) {
    const vec3 A = round[a], B = round[b], C = round[c];
    if (la::dot(la::cross(B - A, C - A), A + B + C) < 0) std::swap(b, c);
    mesh.triVerts.insert(mesh.triVerts.end(), {a, b, c});
  };
  for (int s = 0; s < 8; ++s)
    for (int i = 0; i < m; ++i)
      for (int j = 0; i + j < m; ++j) {
        const int k = m - i - j;
        tri(id(s, {i, j, k}), id(s, {i + 1, j, k - 1}),
            id(s, {i, j + 1, k - 1}));
        if (k > 1)
          tri(id(s, {i + 1, j, k - 1}), id(s, {i + 1, j + 1, k - 2}),
              id(s, {i, j + 1, k - 1}));
      }
  for (int a = 0; a < 3; ++a) {
    const int b = (a + 1) % 3, c = (a + 2) % 3;
    // The rounded edges along axis a, then the flat face across it.
    for (int s = 0; s < 8; ++s) {
      if (s & (1 << a)) continue;
      const int far = s | (1 << a);
      for (int t = 0; t < m; ++t) {
        std::array<int, 3> n0{0, 0, 0}, n1{0, 0, 0};
        n0[b] = t, n0[c] = m - t;
        n1[b] = t + 1, n1[c] = m - t - 1;
        tri(id(s, n0), id(s, n1), id(far, n1));
        tri(id(s, n0), id(far, n1), id(far, n0));
      }
    }
    std::array<int, 3> n{0, 0, 0};
    n[a] = m;
    for (int side = 0; side < 2; ++side) {
      const int s = side << a;
      const uint64_t q0 = id(s, n), q1 = id(s | (1 << b), n),
                     q2 = id(s | (1 << b) | (1 << c), n),
                     q3 = id(s | (1 << c), n);
      tri(q0, q1, q2);
      tri(q0, q2, q3);
    }
  }
  const auto turn = [tilt](vec3 p) {
    if (!tilt) return p;
    const vec3 deg(11, 23, 37);
    for (int i = 0; i < 3; ++i) {
      const double a = deg[i] * 3.14159265358979323846 / 180.0;
      double &u = p[(i + 1) % 3], &v = p[(i + 2) % 3];
      const double u0 = u;
      u = std::cos(a) * u0 - std::sin(a) * v;
      v = std::sin(a) * u0 + std::cos(a) * v;
    }
    return p;
  };
  Jitter jitter;
  for (size_t v = 0; v < mesh.vertProperties.size(); v += 3) {
    vec3 p(mesh.vertProperties[v], mesh.vertProperties[v + 1],
           mesh.vertProperties[v + 2]);
    p = turn(p);
    jitter(p);
    for (int i = 0; i < 3; ++i) mesh.vertProperties[v + i] = p[i];
  }
  InvertPose out = MakeInvertPose(name, mesh);
  const double q = d - r;  // how far the surface went past its own rounding
  const vec3 core = h - r;
  out.folds = q > 0;
  if (out.folds && q < std::min({core.x, core.y, core.z})) {
    // Past one face only, past two faces beside an edge, and the middle.
    out.known = {{{core.x - 0.5 * q, 0.013, 0.007}, 0},
                 {{core.x - 0.75 * q, core.y - 0.7 * q, 0.007}, -1},
                 {{0.017, 0.013, 0.007}, 1}};
    for (auto& [at, w] : out.known) at = turn(at);
    // m == 1: the box the pushed faces bound, plus a separate bit of winding 1
    // at each corner, q^3 / 12 each, where three folds overlap. The bits are no
    // part of what the tool's user wants, but they are in {w >= 1}.
    if (m == 1)
      out.volume = 8 * (core.x - q) * (core.y - q) * (core.z - q) +
                   2.0 / 3.0 * q * q * q;
  }
  return out;
}

InvertPose SweepPose(const std::string& name, const std::vector<vec3>& path,
                     const std::vector<vec2>& section, bool closed) {
  auto rings = Rings(path, section, closed);
  Jitter jitter;
  for (auto& ring : rings)
    for (vec3& p : ring) jitter(p);
  return MakeInvertPose(
      name, ShellMesh(rings, 0, static_cast<int>(path.size()) - 1, closed));
}

// A pipe bend: a straight arm, `degrees` of turn at bend radius `R` in six
// steps, a straight arm. The path climbs by `slope` per unit of length.
// With `R` below the pipe's half-width the inside of the bend turns inside out.
// Both arms cover that part, so the winding there is 1 again, with 2 beside it:
// this pose has reversed walls but no enclosed winding of 0 or less.
std::vector<vec3> ElbowPath(double degrees, double R, double slope) {
  const double turn = degrees * 3.14159265358979323846 / 180.0;
  std::vector<vec3> path = {{-2, 0, 0}};
  for (int i = 0; i <= 6; ++i) {
    const double a = turn * i / 6;
    path.push_back(
        {R * std::sin(a), R * (1 - std::cos(a)), slope * (2 + R * a)});
  }
  path.push_back(path.back() +
                 2.0 * vec3(std::cos(turn), std::sin(turn), slope));
  return path;
}

// A closed ring of 12 steps: a sweep around a circle tighter than its own
// section. The level square ring comes out as a plain washer whose top and
// bottom are folded onto themselves. With `wave` the ring is an ellipse that
// rises and falls, so its rings share no axis.
std::vector<vec3> RingPath(double R, double wave) {
  std::vector<vec3> path;
  for (int i = 0; i < 12; ++i) {
    const double a = 2 * 3.14159265358979323846 * i / 12;
    path.push_back({R * (1 + wave) * std::cos(a), R * std::sin(a),
                    wave * R * std::sin(2 * a + 0.3)});
  }
  return path;
}

std::vector<InvertPose> InvertPoses() {
  std::vector<InvertPose> poses;
  char buf[96];
  const std::vector<std::pair<const char*, vec3>> boxes = {
      {"cube", {1, 1, 1}}, {"slab", {1, 0.75, 0.4375}}};
  // r = 0.125. d = 0.0625 is the control. At d = 0.375 the folds of the slab
  // outweigh its middle and the signed volume of the input is negative.
  for (const auto& [box, h] : boxes)
    for (const auto& [m, tilt] :
         std::vector<std::pair<int, bool>>{{1, false}, {1, true}, {2, false}})
      for (const double d : {0.0625, 0.1875, 0.375}) {
        std::snprintf(buf, sizeof buf, "inset%s.%s.%d.%g", tilt ? ".tilt" : "",
                      box, m, d);
        poses.push_back(InsetPose(buf, h, m, 0.125, d, tilt));
      }
  const std::vector<std::pair<const char*, std::vector<vec2>>> sections = {
      {"sq", Square(0.25)}, {"oct", Ngon(0.25, 8)}};
  const auto add = [&](InvertPose p, double R, bool flat) {
    p.folds = R < 0.25;
    p.flat = p.folds && flat;
    poses.push_back(p);
  };
  // R = 0.5 is the control: the pipe is thinner than its bend. A path in one
  // level plane folds its top and bottom walls onto themselves.
  for (const double R : {0.5, 0.05})
    for (const double slope : {0.0, 0.1}) {
      std::snprintf(buf, sizeof buf, "elbow.oct.%g.%g", R, slope);
      add(SweepPose(buf, ElbowPath(150, R, slope), Ngon(0.25, 8), false), R,
          slope == 0);
    }
  for (const auto& [sec, section] : sections)
    for (const double R : {0.5, 0.15, 0.05})
      for (const double wave : {0.0, 0.25}) {
        std::snprintf(buf, sizeof buf, "ring.%s.%g.%g", sec, R, wave);
        add(SweepPose(buf, RingPath(R, wave), section, true), R, wave == 0);
      }
  return poses;
}

// A ball whose vertices are pulled along their own radius by random amounts,
// some of them through the center and out the other side. No shell tool makes
// this. It is here because a vertex can have a fan of faces that crosses
// itself, which no other pose has. Radii all above 0 give a star shape with no
// fold: every third one is such a control.
std::vector<InvertPose> BallPoses() {
  std::vector<InvertPose> poses;
  b3pose::Lcg rng(0xabcdef);
  const MeshGL64 ball = Manifold::Sphere(1.0, {8}).GetMeshGL64();
  for (int i = 0; i < 15; ++i) {
    const double low = std::array<double, 3>{0.2, -0.6, -1.2}[i % 3];
    MeshGL64 mesh;
    mesh.numProp = 3;
    mesh.triVerts = ball.triVerts;
    Jitter jitter;
    for (size_t v = 0; v < ball.NumVert(); ++v) {
      vec3 p = ball.GetVertPos(v) * rng.Uniform(low, 1.4);
      for (int c = 0; c < 3; ++c) p[c] += 1e-3 * rng.Uniform(-1, 1);
      jitter(p);
      mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
    }
    poses.push_back(MakeInvertPose("ball." + std::to_string(i), mesh));
    poses.back().folds = low < 0;
  }
  return poses;
}

// Four tables: the folds, the folds with stacked walls, the balls that fold,
// the controls.
TEST(OnePartInvert, Readout) {
  std::vector<Pose> folds, flat, balls, controls;
  for (const InvertPose& p : InvertPoses())
    (p.flat ? flat : p.folds ? folds : controls).push_back(p.pose);
  for (const InvertPose& p : BallPoses())
    (p.folds ? balls : controls).push_back(p.pose);
  std::printf("FOLDS\n");
  Readout(folds);
  std::printf("FLAT FOLDS\n");
  Readout(flat);
  std::printf("BALLS\n");
  Readout(balls);
  std::printf("CONTROLS\n");
  Readout(controls);
}

// The input's winding at `p` by counting ray crossings, no shipped query.
int WindingAt(const manifold::Manifold::Impl& mesh, vec3 p) {
  const b3ray::RayCount count = b3ray::PlusZWinding(mesh, p);
  EXPECT_FALSE(count.degenerate) << p.x << " " << p.y << " " << p.z;
  return count.w;
}

// How many of `count` fixed pseudo-random points in the input's box `solid`
// calls wrong, against the input's winding. `range` gets the lowest and highest
// winding seen.
int SampledMisses(const Manifold& input, const Manifold& solid, int count,
                  std::array<int, 2>* range) {
  const Manifold::Impl in(input.GetMeshGL64()), out(solid.GetMeshGL64());
  const manifold::Box box = input.BoundingBox();
  b3pose::Lcg rng{0x1234567ULL};
  int misses = 0;
  *range = {1000, -1000};
  for (int i = 0; i < count; ++i) {
    const double x = rng.Uniform(0, 1), y = rng.Uniform(0, 1),
                 z = rng.Uniform(0, 1);
    // The offset keeps the dyadic draws off the poses' dyadic planes.
    const vec3 p = box.min + vec3(x, y, z) * (box.max - box.min) +
                   vec3(1.23e-5, 2.71e-5, 3.14e-5);
    const int w = WindingAt(in, p);
    (*range)[0] = std::min((*range)[0], w);
    (*range)[1] = std::max((*range)[1], w);
    // A solid winds 0 or 1 times. The input itself would pass a looser test.
    if (WindingAt(out, p) != (w >= 1 ? 1 : 0)) ++misses;
  }
  return misses;
}

// The truth is right where it can be checked another way, and the family folds
// where it says it does. The integral of the winding is the signed volume of
// the input, which a lost or doubled piece of any level would break.
TEST(OnePartInvert, Truth) {
  std::printf("%-24s %6s %6s %6s %11s %11s %11s %11s  %s\n", "pose", "w low",
              "w high", "misses", "signed vol", "integral", "truth vol",
              "formula", "winding at named points");
  std::vector<InvertPose> poses = InvertPoses();
  for (const InvertPose& p : BallPoses()) poses.push_back(p);
  for (const InvertPose& p : poses) {
    const std::string& name = p.pose.name;
    const Manifold& input = p.pose.input;
    const Manifold& truth = p.pose.parts[0].shape;
    std::array<int, 2> range;
    const int misses = SampledMisses(input, truth, 4096, &range);
    std::printf("%-24s %6d %6d %6d %11.6f %11.6f %11.6f ", name.c_str(),
                range[0], range[1], misses, input.Volume(), p.integral,
                truth.Volume());
    if (p.volume >= 0)
      std::printf("%11.6f ", p.volume);
    else
      std::printf("%11s ", "-");
    const Manifold::Impl mesh(input.GetMeshGL64());
    for (const auto& [at, w] : p.known) {
      const int got = WindingAt(mesh, at);
      std::printf(" (%g %g %g)=%d", at.x, at.y, at.z, got);
      EXPECT_EQ(got, w) << name;
    }
    std::printf("\n");
    EXPECT_EQ(misses, 0) << name;
    EXPECT_NEAR(p.integral, input.Volume(), 1e-9) << name;
    EXPECT_NEAR(p.stray, 0, 1e-9) << name;
    if (p.volume >= 0 && std::getenv("B3_ONEPART_JITTER") == nullptr) {
      EXPECT_NEAR(truth.Volume(), p.volume, 1e-9) << name;
    }
    // A fold covers something twice or leaves surface that bounds nothing.
    EXPECT_EQ(range[1] > 1 || input.SurfaceArea() > truth.SurfaceArea() + 1e-3,
              p.folds)
        << name;
    // A shell with no fold is its own solid.
    if (!p.folds) {
      EXPECT_NEAR(truth.Volume(), input.Volume(), 1e-9) << name;
      EXPECT_EQ(range, (std::array<int, 2>{0, 1})) << name;
    }
  }
}

// The verdict can fail: a pose the operator resolves right reads WRONG against
// a truth that lacks a cube of side 0.01 at one of its vertices. One fold and
// one control of each kind.
TEST(OnePartInvert, AWrongTruthReadsWrong) {
  int graded = 0;
  for (const InvertPose& p : InvertPoses()) {
    const std::string& name = p.pose.name;
    if (name != "inset.slab.1.0.1875" && name != "elbow.oct.0.5.0.1") continue;
    const PoseRecord right = b3pose::RunPose(p.pose);
    EXPECT_TRUE(right.resolved && !right.wrong) << name;
    ++graded;
    Pose bitten = p.pose;
    const vec3 v = bitten.parts[0].shape.GetMeshGL64().GetVertPos(0);
    bitten.parts[0].shape -= Manifold::Cube(vec3(0.01), true).Translate(v);
    const PoseRecord wrong = b3pose::RunPose(bitten);
    EXPECT_TRUE(wrong.wrong) << p.pose.name;
    std::printf("%-24s symdiff right %9.2e, bitten %9.2e\n",
                p.pose.name.c_str(), right.symmetricDifference,
                wrong.symmetricDifference);
  }
  EXPECT_EQ(graded, 2);
}

// `make`'s pose at one jitter and relative precision comes out of the per-plane
// operator closed, without crossing itself, and with the truth's volume to
// within epsilon times its area.
void ExpectClosed(const std::function<Pose()>& make, double jitter,
                  double precision) {
  const double before = std::exchange(jitterSize, jitter);
  const Pose pose = make();
  jitterSize = before;
  Manifold::Impl in = b3pose::PoseInput(pose);
  in.relPrecision_ = precision;
  in.epsilon_ = precision * in.bBox_.Scale();
  bool resolved = false;
  const Manifold::Impl out =
      manifold::RemoveOverlapsPerPlane(in, nullptr, &resolved);
  EXPECT_TRUE(resolved) << pose.name;
  double deepest;
  EXPECT_EQ(Invalid(out, &deepest), "") << pose.name;
  const Manifold truth = b3pose::TruthSolid(pose);
  EXPECT_NEAR(out.GetProperty(Manifold::Impl::Property::Volume), truth.Volume(),
              in.epsilon_ * truth.SurfaceArea())
      << pose.name;
}

// ---------------------------------------------------------------------------
// The seam family.
// ---------------------------------------------------------------------------

// One closed shell with one seam: two sheets a distance `d` from meeting. With
// d < 0 there is a gap, at 0 they meet, with d > 0 they overlap. The seam is in
// or near the plane y = 0, so that the smallest `d` is not rounded away. Only
// the seam's own vertices move with `d`.
struct SeamShape {
  const char* name;
  int corners;  // of the ring. 0 is the ball with a cavity.
  double a;     // from the axis to the middle of an arm, or to a wedge's corner
  std::vector<vec2> section;
  // The end caps lie in two planes through the axis, not in parallel planes,
  // and the ring has a corner at the seam. The others are cut across an arm, so
  // where they overlap their side walls are flush.
  bool wedge = false;
  // One cap has its section turned by half a step and each cap has a point of
  // its own inside, so the caps' vertices do not match.
  bool mismatched = false;
  vec2 tilt = {0, 0};  // the cut is y = tilt.x * (x - a) + tilt.y * z

  int ClosedGenus() const { return corners == 0 ? -1 : 1; }
  int ClosedShells() const { return corners == 0 ? 2 : 1; }
};

std::vector<SeamShape> SeamShapes() {
  const std::vector<vec2> sq = Square(0.25), oct = Ngon(0.25, 8);
  return {{"wedge.sq", 12, 2, sq, true},
          {"wedge.oct", 12, 2, oct, true},
          {"flat.sq", 12, 2, sq},
          {"flat.oct", 12, 2, oct},
          {"mismatch.sq", 12, 2, sq, false, true},
          {"mismatch.oct", 12, 2, oct, false, true},
          {"frame", 4, 1.5, Square(0.5)},
          {"frame.tilt", 4, 1.5, Square(0.5), false, false, {0.125, 0.25}},
          {"cavity", 0, 0, {}}};
}

// `ShellMesh` whose end caps fan from a point inside them where one is given.
MeshGL64 ShellMeshCapped(const std::vector<std::vector<vec3>>& rings, int k0,
                         int k1, const vec3* first, const vec3* last) {
  MeshGL64 m = ShellMesh(rings, k0, k1);
  const uint64_t n = rings[0].size();
  if (first == nullptr && last == nullptr) return m;
  m.triVerts.resize(m.triVerts.size() - 6 * (n - 2));
  const auto cap = [&](uint64_t base, const vec3* point, bool flip) {
    const uint64_t hub = point != nullptr ? m.NumVert() : base;
    if (point != nullptr)
      m.vertProperties.insert(m.vertProperties.end(),
                              {point->x, point->y, point->z});
    for (uint64_t j = 0; j < n; ++j) {
      uint64_t b = base + j, c = base + (j + 1) % n;
      if (b == hub || c == hub) continue;
      if (flip) std::swap(b, c);
      m.triVerts.insert(m.triVerts.end(), {hub, b, c});
    }
  };
  cap(0, first, true);
  cap((k1 - k0) * n, last, false);
  return m;
}

Pose RingSeam(const SeamShape& s, double d) {
  const int n = s.corners;
  const double kPi = 3.14159265358979323846;
  // The section's first coordinate points at the axis.
  double reach = 0;
  for (const vec2& o : s.section) reach = std::max(reach, s.a - o.x);
  // `side` is -1 for the cap the sweep starts at and 1 for the one it ends at.
  const auto onCap = [&](vec2 o, int side) {
    const double x = s.a - o.x;
    if (s.wedge) {  // `d` is the distance at the far side from the axis
      const double phi = side * d / (2 * reach);
      return vec3(x * std::cos(phi), x * std::sin(phi), o.y);
    }
    const double stretch = std::sqrt(1 + la::dot(s.tilt, s.tilt));
    return vec3(
        x, s.tilt.x * (x - s.a) + s.tilt.y * o.y + side * 0.5 * d * stretch,
        o.y);
  };
  const auto turned = [&](int k, vec3 p) {
    double c = std::cos(2 * kPi * k / n), v = std::sin(2 * kPi * k / n);
    if (n == 4) c = std::round(c), v = std::round(v);
    return vec3(c * p.x - v * p.y, v * p.x + c * p.y, p.z);
  };
  std::vector<std::vector<vec3>> rings(1);
  const double turn = s.mismatched ? kPi / s.section.size() : 0;
  for (const vec2& o : s.section)
    rings[0].push_back(
        onCap(s.mismatched ? vec2(std::cos(turn) * o.x - std::sin(turn) * o.y,
                                  std::sin(turn) * o.x + std::cos(turn) * o.y)
                           : o,
              -1));
  const double t = s.wedge ? 0 : n == 4 ? 1 : std::tan(kPi / n);
  for (int k = s.wedge ? 1 : 0; k < n; ++k) {
    rings.emplace_back();
    for (const vec2& o : s.section) {
      const double x = s.a - o.x;
      // The last corner is the first one mirrored, to the bit, so that the two
      // halves of the cut arm have the same walls.
      rings.back().push_back(!s.wedge && k == n - 1
                                 ? vec3(x, -x * t, o.y)
                                 : turned(k, vec3(x, x * t, o.y)));
    }
  }
  rings.emplace_back();
  for (const vec2& o : s.section) rings.back().push_back(onCap(o, 1));

  const vec3 first = onCap({0.05, 0.03}, -1), last = onCap({-0.04, 0.06}, 1);
  const int K = static_cast<int>(rings.size()) - 1;
  const auto shell = [&](int k0, int k1) {
    return Manifold(ShellMeshCapped(rings, k0, k1,
                                    s.mismatched && k0 == 0 ? &first : nullptr,
                                    s.mismatched && k1 == K ? &last : nullptr));
  };
  Pose pose;
  pose.input = shell(0, K);
  for (int k = 0; k < K; ++k) {
    PosePart part;
    part.shape = shell(k, k + 1);
    pose.parts.push_back(part);
  }
  return pose;
}

// A ball of radius 2 with a cavity of radius 1, cut in the plane y = 0 except
// for one of its 16 sectors. That sector is the bridge. A cut that goes part of
// the way needs no extra solid to join the halves, and it adds no third
// contact. The two sides of the cut meet in the bridge's two edges, so the gap
// closes to nothing there. `half` is 1 or -1 for the half above or below y = 0
// as a solid of its own, which has the bridge as part of its flat side, and 0
// for the whole shell.
MeshGL64 CavityMesh(double d, int half) {
  constexpr int kLon = 16, kLat = 4;
  const double kPi = 3.14159265358979323846;
  MeshGL64 m;
  m.numProp = 3;
  std::map<std::array<int, 4>, uint64_t> ids;
  // `lat` counts from the cut to the pole.
  const auto id = [&](int side, int radius, int lat, int lon) {
    lon = lat == kLat ? 0 : lon % kLon;
    const bool bridge = lat == 0 && lon < 2;
    const auto [it, fresh] =
        ids.insert({{bridge ? 0 : side, radius, lat, lon}, m.NumVert()});
    if (fresh) {
      const double u = 0.5 * kPi * lat / kLat, v = 2 * kPi * lon / kLon;
      const double y = lat > 0  ? side * radius * std::sin(u)
                       : bridge ? 0
                                : -side * 0.5 * d;
      const double out = lat == kLat ? 0 : radius * std::cos(u);
      m.vertProperties.insert(m.vertProperties.end(),
                              {out * std::cos(v), y, out * std::sin(v)});
    }
    return it->second;
  };
  const auto at = [&](uint64_t v) {
    return vec3(m.vertProperties[3 * v], m.vertProperties[3 * v + 1],
                m.vertProperties[3 * v + 2]);
  };
  // `facing` is 1 away from the centre, -1 toward it. 0 is a side of the cut.
  const auto tri = [&](uint64_t a, uint64_t b, uint64_t c, int facing,
                       int side) {
    if (a == b || b == c || c == a) return;
    const vec3 want = facing == 0 ? vec3(0, -side, 0)
                                  : double(facing) * (at(a) + at(b) + at(c));
    if (la::dot(la::cross(at(b) - at(a), at(c) - at(a)), want) < 0)
      std::swap(b, c);
    m.triVerts.insert(m.triVerts.end(), {a, b, c});
  };
  for (const int side : {1, -1}) {
    if (half == -side) continue;
    for (int lon = 0; lon < kLon; ++lon) {
      for (const int radius : {1, 2})
        for (int lat = 0; lat < kLat; ++lat) {
          const uint64_t p = id(side, radius, lat, lon),
                         q = id(side, radius, lat, lon + 1),
                         r = id(side, radius, lat + 1, lon + 1),
                         s = id(side, radius, lat + 1, lon);
          tri(p, q, r, 2 * radius - 3, side);
          tri(p, r, s, 2 * radius - 3, side);
        }
      if (half == 0 && lon == 0) continue;
      const uint64_t p = id(side, 1, 0, lon), q = id(side, 1, 0, lon + 1),
                     r = id(side, 2, 0, lon + 1), s = id(side, 2, 0, lon);
      tri(p, q, r, 0, side);
      tri(p, r, s, 0, side);
    }
  }
  return m;
}

Pose SeamPose(const SeamShape& s, double d) {
  Pose pose;
  if (s.corners > 0) {
    pose = RingSeam(s, d);
  } else {
    pose.input = Manifold(CavityMesh(d, 0));
    for (const int half : {1, -1}) {
      PosePart part;
      part.shape = Manifold(CavityMesh(d, half));
      pose.parts.push_back(part);
    }
  }
  pose.name = s.name;
  return pose;
}

double SeamEps(const SeamShape& s) {
  return b3pose::PoseInput(SeamPose(s, 0)).epsilon_;
}

// The two solids a seam can end up as, for the seam `d` epsilons from meeting.
// Within epsilon both are right, and each is built with its seam three epsilons
// to its own side: at one epsilon the Boolean that builds the open one closes
// the gap. Further out only one is right, and it is built from the pose's own
// pieces.
struct SeamTruth {
  bool closed;
  Manifold solid;
};

std::vector<SeamTruth> SeamTruths(const SeamShape& s, double d, double eps) {
  std::vector<SeamTruth> out;
  if (d <= 1)
    out.push_back(
        {false, b3pose::TruthSolid(SeamPose(s, (d < -1 ? d : -3) * eps))});
  if (d >= -1)
    out.push_back(
        {true, b3pose::TruthSolid(SeamPose(s, (d > 1 ? d : 3) * eps))});
  return out;
}

struct SeamRun {
  Manifold::Impl out;
  bool resolved = false;
  std::string raise;
};

// Two meshes, or two numberings of one, triangle by triangle.
bool SameMesh(const Manifold::Impl& a, const Manifold::Impl& b) {
  if (a.NumVert() != b.NumVert() || a.NumTri() != b.NumTri()) return false;
  for (size_t v = 0; v < a.NumVert(); ++v)
    if (a.vertPos_[v] != b.vertPos_[v]) return false;
  for (size_t h = 0; h < 3 * a.NumTri(); ++h)
    if (a.halfedge_.Start(h) != b.halfedge_.Start(h)) return false;
  return true;
}

// The triangles as positions alone, each started at its lowest corner with its
// direction kept, in sorted order. Equal lists are one mesh under two
// numberings. It cannot tell apart two vertices at one position.
std::vector<std::array<double, 9>> TrianglesByPosition(
    const Manifold::Impl& m) {
  std::vector<std::array<double, 9>> out;
  for (size_t t = 0; t < m.NumTri(); ++t) {
    std::array<double, 9> least;
    for (int first = 0; first < 3; ++first) {
      std::array<double, 9> tri;
      for (int i = 0; i < 9; ++i)
        tri[i] =
            m.vertPos_[m.halfedge_.Start(3 * t + (first + i / 3) % 3)][i % 3];
      if (first == 0 || tri < least) least = tri;
    }
    out.push_back(least);
  }
  std::sort(out.begin(), out.end());
  return out;
}

// How two runs compare. "same" is to the bit and in the same order. "relabel"
// is one mesh under another numbering. "retile" has the same vertex positions
// and other triangles, "moved" has other positions. "raise" is two raises with
// other texts, which can name indices. "OUTCOME" is one answer and one raise.
const char* CompareRuns(const SeamRun& a, const SeamRun& b) {
  if (a.resolved != b.resolved || a.raise.empty() != b.raise.empty())
    return "OUTCOME";
  if (a.raise != b.raise) return "raise";
  if (SameMesh(a.out, b.out)) return "same";
  const auto positions = [](const Manifold::Impl& m) {
    std::vector<std::array<double, 3>> out;
    for (size_t v = 0; v < m.NumVert(); ++v)
      out.push_back({m.vertPos_[v].x, m.vertPos_[v].y, m.vertPos_[v].z});
    std::sort(out.begin(), out.end());
    return out;
  };
  if (positions(a.out) != positions(b.out)) return "moved";
  return TrianglesByPosition(a.out) == TrianglesByPosition(b.out) ? "relabel"
                                                                  : "retile";
}

// How much of a shuffle is left after ingest, which sorts by position:
// "nothing", only the triangles' first "corner"s, or the "order" of vertices or
// triangles too.
const char* ShuffleLeft(const Manifold::Impl& a, const Manifold::Impl& b) {
  if (SameMesh(a, b)) return "nothing";
  for (size_t v = 0; v < a.NumVert(); ++v)
    if (a.vertPos_[v] != b.vertPos_[v]) return "order";
  for (size_t t = 0; t < a.NumTri(); ++t) {
    bool turned = false;
    for (int first = 0; first < 3; ++first) {
      bool match = true;
      for (int i = 0; i < 3; ++i)
        match = match && a.halfedge_.Start(3 * t + i) ==
                             b.halfedge_.Start(3 * t + (first + i) % 3);
      turned = turned || match;
    }
    if (!turned) return "order";
  }
  return "corner";
}

// The pose with its vertices, its triangles and each triangle's first corner in
// a fixed random order.
Pose Shuffled(const Pose& pose) {
  b3pose::Lcg rng(0x5ea3);
  const MeshGL64 in = pose.input.GetMeshGL64();
  const auto order = [&](size_t n) {
    std::vector<uint64_t> to(n);
    for (size_t i = 0; i < n; ++i) to[i] = i;
    for (size_t i = n; i > 1; --i) std::swap(to[i - 1], to[rng.Next() % i]);
    return to;
  };
  MeshGL64 out;
  out.numProp = 3;
  out.vertProperties.resize(3 * in.NumVert());
  const std::vector<uint64_t> vert = order(in.NumVert());
  for (size_t v = 0; v < in.NumVert(); ++v)
    for (int i = 0; i < 3; ++i)
      out.vertProperties[3 * vert[v] + i] = in.GetVertPos(v)[i];
  for (const uint64_t t : order(in.NumTri())) {
    const uint64_t first = rng.Next() % 3;
    for (int i = 0; i < 3; ++i)
      out.triVerts.push_back(vert[in.triVerts[3 * t + (first + i) % 3]]);
  }
  Pose shuffled = pose;
  shuffled.input = Manifold(out);
  return shuffled;
}

SeamRun RunSeam(const Manifold::Impl& input) {
  SeamRun run;
  run.raise = b3pose::RunCatchingAssertion([&] {
    run.out = b3pose::RunOperator(input, nullptr, &run.resolved);
  });
  return run;
}

// A row passes when the output is a closed manifold, its volume is off one of
// the right solids by no more than epsilon times the surface area, and it
// crosses itself no deeper than epsilon.
//
// Two things the bar cannot see are reported beside it. A gap of a few epsilon
// has less volume than the band, so `side` says by genus and shell count which
// solid came out. And a crossing with flush side walls has no edge through the
// inside of a face, so its depth reads 0. That one shows up in `side` as well.
struct SeamGrade {
  std::string verdict;
  double off[2] = {-1, -1};  // from the open and the closed solid, -1 for none
  double depth = 0;
  std::string side = "-";
  bool sideRight = true;
  bool Pass() const { return verdict == "ok" || verdict == "xeps"; }
};

SeamGrade GradeSeam(const SeamShape& s, const SeamRun& run,
                    const std::vector<SeamTruth>& truths, double eps) {
  SeamGrade g;
  if (!run.raise.empty() || !run.resolved) {
    g.verdict = run.raise.empty() ? "unresolved" : "RAISED";
    return g;
  }
  if (run.out.status_ != Manifold::Error::NoError || !run.out.IsManifold()) {
    g.verdict = "OPEN";
    return g;
  }
  const Manifold out =
      Manifold::FromImpl(std::make_shared<Manifold::Impl>(run.out));
  int genus, shells;
  b3pose::ReadSolid(out, &genus, &shells);
  const bool isClosed = genus == s.ClosedGenus() && shells == s.ClosedShells();
  const bool isOpen = genus == 0 && shells == 1;
  g.side = isClosed ? "closed"
           : isOpen
               ? "open"
               : "g" + std::to_string(genus) + "/" + std::to_string(shells);
  g.sideRight = false;
  double best = 1e300;
  for (const SeamTruth& truth : truths) {
    const double off =
        std::max(
            std::abs(out.Volume() - truth.solid.Volume()),
            std::abs(b3pose::SymmetricDifferenceVolume(out, truth.solid))) /
        (eps * truth.solid.SurfaceArea());
    g.off[truth.closed] = off;
    best = std::min(best, off);
    if (truth.closed ? isClosed : isOpen) g.sideRight = true;
  }
  b3pose::SecondPassReading crossings;
  const std::string unread = b3pose::RunCatchingAssertion(
      [&] { crossings = b3pose::SelfCrossings(run.out); });
  g.depth = crossings.deepestPierce / eps;
  g.verdict = !(best <= 1)                     ? "WRONG"
              : !unread.empty()                ? "UNREAD"
              : crossings.interiorPierces == 0 ? "ok"
              : crossings.deepestPierce <= eps ? "xeps"
                                               : "XDEEP";
  return g;
}

// What the family says about its own poses. Nothing here is about the operator.
void CheckSeamPose(const SeamShape& s, const Pose& pose, size_t numVert,
                   const std::vector<SeamTruth>& truths) {
  ASSERT_EQ(pose.input.Status(), Manifold::Error::NoError);
  int genus, shells;
  b3pose::ReadSolid(pose.input, &genus, &shells);
  EXPECT_EQ(shells, 1);
  EXPECT_EQ(genus, 0);
  // The two sides of the seam were not merged on the way in.
  EXPECT_EQ(b3pose::PoseInput(pose).NumVert(), numVert);
  double sum = 0;
  for (const PosePart& part : pose.parts) {
    ASSERT_EQ(part.shape.Status(), Manifold::Error::NoError);
    EXPECT_GT(part.shape.Volume(), 0);
    sum += part.shape.Volume();
  }
  EXPECT_NEAR(sum, pose.input.Volume(), 1e-12);
  for (const SeamTruth& truth : truths) {
    b3pose::ReadSolid(truth.solid, &genus, &shells);
    EXPECT_EQ(genus, truth.closed ? s.ClosedGenus() : 0) << truth.closed;
    // Two shells for the closed ball: its outside and its cavity.
    EXPECT_EQ(shells, truth.closed ? s.ClosedShells() : 1) << truth.closed;
    EXPECT_NEAR(truth.solid.Volume(), sum, 0.05 * sum);
  }
}

TEST(OnePartSeam, Readout) {
  const std::vector<double> sizes = {-1e4, -100, -3,  -1, -0.3, -1e-2, -1e-4, 0,
                                     1e-4, 1e-2, 0.3, 1,  3,    100,   1e4};
  std::map<std::string, int> totals;
  std::string table;
  char buf[256];
  int rows = 0, passed = 0, wrongSide = 0;
  std::map<std::string, int> repeats;
  std::snprintf(buf, sizeof buf, "%-13s", "shape");
  table += buf;
  for (const double d : sizes) {
    std::snprintf(buf, sizeof buf, " %8g", d);
    table += buf;
  }
  std::printf(
      "%-13s %8s %9s %5s %-10s %10s %10s %9s %-7s %-7s %-8s %-7s %-7s %s\n",
      "shape", "d/eps", "d", "tris", "verdict", "off open", "off closed",
      "depth/eps", "side", "again", "shuffled", "left", "renum", "raise");
  for (const SeamShape& s : SeamShapes()) {
    const double eps = SeamEps(s);
    // A gap far wider than any epsilon here, so nothing can have been merged.
    const size_t numVert = SeamPose(s, -0.01).input.NumVert();
    std::snprintf(buf, sizeof buf, "\n%-13s", s.name);
    table += buf;
    for (const double d : sizes) {
      SCOPED_TRACE(std::string(s.name) + " " + std::to_string(d));
      const Pose pose = SeamPose(s, d * eps);
      const std::vector<SeamTruth> truths = SeamTruths(s, d, eps);
      CheckSeamPose(s, pose, numVert, truths);
      const Manifold::Impl input = b3pose::PoseInput(pose);
      const SeamRun run = RunSeam(input);
      const std::string again =
          CompareRuns(run, RunSeam(b3pose::PoseInput(SeamPose(s, d * eps))));
      // Ingest undoes much of a shuffle, so what is left of it is printed. The
      // next column renumbers the vertices and corners after ingest. It keeps
      // the order of the triangles.
      const Manifold::Impl mixed = b3pose::PoseInput(Shuffled(pose));
      const std::string left = ShuffleLeft(input, mixed);
      const std::string shuffled = CompareRuns(run, RunSeam(mixed));
      const std::string renumbered =
          CompareRuns(run, RunSeam(b3pose::RenumberedInPlace(input)));
      ++repeats["run again: " + again];
      ++repeats["shuffled: " + shuffled + ", left after ingest: " + left];
      ++repeats["renumbered: " + renumbered];
      const SeamGrade g = GradeSeam(s, run, truths, eps);
      ++rows;
      ++totals[g.verdict];
      passed += g.Pass();
      wrongSide += !g.sideRight;
      std::string raise = run.raise;
      for (char& c : raise)
        if (c == '\n') c = ' ';
      const size_t cut = raise.find("boolean_result.cpp");
      if (cut != std::string::npos) raise = raise.substr(cut + 18);
      std::printf(
          "%-13s %8g %9.2e %5d %-10s %10.3g %10.3g %9.3g %-7s %-7s %-8s %-7s "
          "%-7s "
          "%.120s\n",
          s.name, d, d * eps, static_cast<int>(pose.input.NumTri()),
          g.verdict.c_str(), g.off[0], g.off[1], g.depth, g.side.c_str(),
          again.c_str(), shuffled.c_str(), left.c_str(), renumbered.c_str(),
          raise.c_str());
      std::fflush(stdout);
      std::snprintf(buf, sizeof buf, " %8s",
                    ((g.verdict == "unresolved" ? "unres" : g.verdict) +
                     (g.sideRight ? "" : "*"))
                        .c_str());
      table += buf;
    }
  }
  std::printf("\n%s\n* the genus or shell count is of no right solid\n",
              table.c_str());
  std::printf("SEAM %d rows: passed %d, wrong side %d\n", rows, passed,
              wrongSide);
  for (const auto& [verdict, count] : totals)
    std::printf("  %s %d\n", verdict.c_str(), count);
  for (const auto& [how, count] : repeats)
    std::printf("  %s %d\n", how.c_str(), count);
}

// The grader goes green on a plain gap and red on the solid with the seam on
// the wrong side. It also goes red when it is handed the overlapping input
// itself as the answer.
TEST(OnePartSeam, Controls) {
  for (const SeamShape& s : SeamShapes()) {
    SCOPED_TRACE(s.name);
    const double eps = SeamEps(s);
    const SeamRun gap = RunSeam(b3pose::PoseInput(SeamPose(s, -1e4 * eps)));
    const SeamGrade right = GradeSeam(s, gap, SeamTruths(s, -1e4, eps), eps);
    const SeamGrade wrong = GradeSeam(s, gap, SeamTruths(s, 1e4, eps), eps);
    SeamRun untouched;
    untouched.out = b3pose::PoseInput(SeamPose(s, 1e4 * eps));
    untouched.resolved = true;
    const SeamGrade lazy =
        GradeSeam(s, untouched, SeamTruths(s, 1e4, eps), eps);
    std::printf(
        "%-13s gap: %s (%.3g). Seam on the wrong side: %s (%.3g). Overlap "
        "handed back: %s (%.3g, depth %.3g, side %s)\n",
        s.name, right.verdict.c_str(), right.off[0], wrong.verdict.c_str(),
        wrong.off[1], lazy.verdict.c_str(), lazy.off[1], lazy.depth,
        lazy.side.c_str());
    EXPECT_TRUE(right.Pass() && right.sideRight);
    EXPECT_EQ(wrong.verdict, "WRONG");
    EXPECT_FALSE(lazy.Pass());
  }
}

}  // namespace

// EXPERIMENT (rethink): the stock two-operand union of a self-crossing shell
// with a copy of itself, applied one, two and three times. A readout only.
namespace {

constexpr double kDefaultPrecision = 1.1920929e-07;

// Two planes used to cut one mesh edge at two places: with a class's plane, and
// with a face of the class that was not in that plane.
TEST(OnePartRegression, ClassMemberOffItsPlane) {
  ExpectClosed(
      [] {
        return TubePose("cross.sq.10.0.125", CrossPath(10, 0.125),
                        Square(0.25));
      },
      1e-6, kDefaultPrecision);
}

// Two mesh edges pass each other within epsilon, and only some of the planes
// used to join them.
TEST(OnePartRegression, SkewEdgesWithinEpsilon) {
  ExpectClosed(
      [] {
        return InsetPose("inset.cube.2.0.1875", {1, 1, 1}, 2, 0.125, 0.1875,
                         false)
            .pose;
      },
      1e-6, kDefaultPrecision);
}

// A vertex within epsilon of a plane that is almost parallel to its own used to
// be on that plane in one problem and off it in the other.
TEST(OnePartRegression, VertexNearAnAlmostParallelPlane) {
  ExpectClosed(
      [] { return TubePose("fold.sq.0.5.0", FoldPath(0.5, 0), Square(0.25)); },
      1e-11, 1e-12);
}

// The triangles of a surface as nine coordinates each, every triangle turned
// to start at its smallest corner, the list sorted. Two meshes with the same
// list are the same triangulation, whatever their numbering.
std::vector<std::array<double, 9>> Triangles(const Manifold::Impl& m) {
  std::vector<std::array<double, 9>> out;
  if (m.status_ != Manifold::Error::NoError) return out;
  for (size_t t = 0; t < m.NumTri(); ++t) {
    std::array<std::array<double, 3>, 3> p;
    for (const int i : {0, 1, 2}) {
      const vec3 v = m.vertPos_[m.halfedge_.Start(3 * t + i)];
      p[i] = {v.x, v.y, v.z};
    }
    const int first = static_cast<int>(std::min_element(p.begin(), p.end()) -
                                       p.begin());
    std::array<double, 9> tri;
    for (int i = 0; i < 3; ++i)
      for (int c = 0; c < 3; ++c) tri[3 * i + c] = p[(first + i) % 3][c];
    out.push_back(tri);
  }
  std::sort(out.begin(), out.end());
  return out;
}

// Input order must not change the output mesh. Each pose is run as built and
// again with its verts renumbered, its triangles listed in another order and
// each triangle's corners rotated, all by a fixed pseudo-random draw. The two
// outputs must hold the same triangles. A readout: it prints and does not
// fail, so that a pose that differs is named.
TEST(OnePartGrading, Shuffle) {
  if (std::getenv("B3_ONEPART_SHUFFLE") == nullptr) GTEST_SKIP();
  const std::vector<std::string> names = {
      "cross.sq.10.0.125",   "cross.sq.60.0",     "cross.oct.30.0",
      "thread.sq.0.25.12",   "fold.sq.0.5.0",     "fold.oct.0.25.0",
      "inset.cube.2.0.1875", "ring.sq.0.15.0.25", "elbow.oct.0.05.0.1",
      "ball.1"};
  std::vector<Pose> poses = OnePartPoses();
  for (const InvertPose& p : InvertPoses()) poses.push_back(p.pose);
  for (const InvertPose& p : BallPoses()) poses.push_back(p.pose);
  int same = 0, differ = 0, empty = 0;
  std::printf("%-24s %-10s %-10s %7s %7s  %s\n", "pose", "as built",
              "shuffled", "tris", "tris", "same mesh");
  for (const Pose& pose : poses) {
    if (std::find(names.begin(), names.end(), pose.name) == names.end())
      continue;
    const Manifold::Impl home = b3pose::PoseInput(pose);
    const MeshGL64 mesh = pose.input.GetMeshGL64();
    const size_t numVert = mesh.NumVert(), numTri = mesh.NumTri();
    b3pose::Lcg rng(0x51aff1e);
    const auto shuffled = [&rng](size_t n) {
      std::vector<size_t> order(n);
      for (size_t i = 0; i < n; ++i) order[i] = i;
      for (size_t i = n; i > 1; --i)
        std::swap(order[i - 1],
                  order[static_cast<size_t>(rng.Uniform(0, 1) * i) % i]);
      return order;
    };
    const std::vector<size_t> vertTo = shuffled(numVert);
    const std::vector<size_t> triFrom = shuffled(numTri);
    MeshGL64 other;
    other.numProp = 3;
    other.vertProperties.resize(3 * numVert);
    for (size_t v = 0; v < numVert; ++v)
      for (int c = 0; c < 3; ++c)
        other.vertProperties[3 * vertTo[v] + c] =
            mesh.vertProperties[mesh.numProp * v + c];
    for (size_t t = 0; t < numTri; ++t)
      for (int i = 0; i < 3; ++i)
        other.triVerts.push_back(
            vertTo[mesh.triVerts[3 * triFrom[t] + (i + t) % 3]]);
    Manifold::Impl moved(other);
    ASSERT_EQ(moved.status_, Manifold::Error::NoError) << pose.name;
    moved.relPrecision_ = home.relPrecision_;
    moved.epsilon_ = home.epsilon_;
    // The premise: both inputs are the same triangles.
    ASSERT_EQ(Triangles(home), Triangles(moved)) << pose.name;
    Manifold::Impl out[2];
    bool resolved[2] = {false, false};
    std::string raise[2];
    for (const int k : {0, 1})
      raise[k] = b3pose::RunCatchingAssertion([&] {
        out[k] = b3pose::RunOperator(k == 0 ? home : moved, nullptr,
                                     &resolved[k]);
      });
    const auto word = [&](int k) {
      return !raise[k].empty() ? "RAISED" : resolved[k] ? "resolved" : "not";
    };
    const auto a = Triangles(out[0]), b = Triangles(out[1]);
    const bool equal = raise[0].empty() == raise[1].empty() &&
                       resolved[0] == resolved[1] && a == b;
    const bool noAnswer = equal && a.empty();
    ++(!equal ? differ : noAnswer ? empty : same);
    std::printf("%-24s %-10s %-10s %7d %7d  %s\n", pose.name.c_str(), word(0),
                word(1), static_cast<int>(a.size()), static_cast<int>(b.size()),
                !equal ? "NO" : noAnswer ? "both empty" : "yes");
    std::fflush(stdout);
  }
  std::printf("SHUFFLE %d: same %d, differs %d, both empty %d\n",
              same + differ + empty, same, differ, empty);
}

// ---------------------------------------------------------------------------
// A doubled wall with negative winding in front.
// ---------------------------------------------------------------------------

// A tetrahedron from its base, which is listed the way it faces, and its apex.
// The rest of the faces follow. An apex on the side that the base faces turns
// the whole thing inside out: winding -1.
struct GapTet {
  vec3 a, b, c, apex;
  bool IsInsideOut() const {
    return la::dot(a - apex, la::cross(b - apex, c - apex)) < 0;
  }
};

struct GapPose {
  Pose pose;
  // Points and what the winding of the input has to be there.
  std::vector<std::pair<vec3, int>> known;
  double volume;  // of the expected solid, by hand
};

// Each tetrahedron is a closed part with its own verts. The truth is the union
// of those that are not inside out, which must not overlap the others.
GapPose GapParts(const std::string& name, const std::vector<GapTet>& tets,
                 const std::vector<std::pair<vec3, int>>& known,
                 double volume) {
  GapPose out;
  out.pose.name = name;
  out.known = known;
  out.volume = volume;
  MeshGL64 mesh;
  mesh.numProp = 3;
  for (const GapTet& t : tets) {
    const uint64_t v = mesh.NumVert();
    for (const vec3& p : {t.a, t.b, t.c, t.apex})
      mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
    for (const uint64_t i : {0, 1, 2, 1, 0, 3, 2, 1, 3, 0, 2, 3})
      mesh.triVerts.push_back(v + i);
    if (t.IsInsideOut()) continue;
    PosePart part;
    part.shape = b3pose::Tet(t.a, t.b, t.c, t.apex);
    out.pose.parts.push_back(part);
  }
  out.pose.input = Manifold(mesh);
  return out;
}

// The arrangement comes back with the expected solid, closed and not crossing
// itself. B3_ONEPART_OP can name another operator. With isWithinEps, the solid
// can differ by eps times its area, as in the readouts.
void ExpectSolid(const GapPose& p, bool isWithinEps = false) {
  const std::string& name = p.pose.name;
  ASSERT_EQ(p.pose.input.Status(), Manifold::Error::NoError) << name;
  const Manifold::Impl in = b3pose::PoseInput(p.pose);
  for (const auto& [at, w] : p.known)
    ASSERT_EQ(WindingAt(in, at), w)
        << name << " at " << at.x << " " << at.y << " " << at.z;
  const Manifold truth = b3pose::TruthSolid(p.pose);
  ASSERT_NEAR(truth.Volume(), p.volume, 1e-12) << name;

  bool resolved = true;
  const Manifold::Impl out =
      std::getenv("B3_ONEPART_OP") != nullptr
          ? b3pose::RunOperator(in, nullptr, &resolved)
          : in.Sweep({la::identity}, nullptr, false);
  double deepest;
  const std::string fault = Invalid(out, &deepest);
  const Manifold solid =
      Manifold::FromImpl(std::make_shared<Manifold::Impl>(out));
  const double difference = b3pose::SymmetricDifferenceVolume(solid, truth);
  std::printf(
      "%-18s in %3d tris %d shells, out %3d tris, volume %.9f of %.9f, "
      "symdiff %.3g, closed %s, crossings '%s'\n",
      name.c_str(), static_cast<int>(in.NumTri()),
      b3pose::ShellCount(p.pose.input), static_cast<int>(out.NumTri()),
      solid.Volume(), p.volume, difference, out.IsManifold() ? "yes" : "no",
      fault.c_str());
  EXPECT_TRUE(resolved) << name;
  EXPECT_EQ(fault, "") << name;
  const double slack =
      isWithinEps ? std::max(1e-9, in.epsilon_ * truth.SurfaceArea()) : 1e-9;
  EXPECT_NEAR(solid.Volume(), p.volume, slack) << name;
  EXPECT_NEAR(difference, 0, slack) << name;
}

// The body stands on the plane z = 0 and the fold hangs below it. Both have
// their base there, and both bases face down, into the fold.
const GapTet kGapBody = {{0, 0, 0}, {0, 4, 0}, {4, 0, 0}, {0, 0, 4}};
const GapTet kGapFold = {{0, 0, 0}, {0, 4, 0}, {4, 0, 0}, {0, 0, -4}};
const GapTet kGapSmallFold = {
    {1, 0, 0}, {1, 0.0625, 0}, {1.0625, 0, 0}, {1, 0, -0.0625}};
const std::pair<vec3, int> kInGapBody = {{0.51, 0.53, 0.57}, 1};
const std::pair<vec3, int> kInGapFold = {{0.51, 0.53, -0.57}, -1};

GapTet Moved(GapTet t, vec3 by) {
  for (vec3* p : {&t.a, &t.b, &t.c, &t.apex}) *p += by;
  return t;
}

GapTet Turned(GapTet t) {
  std::swap(t.b, t.c);
  return t;
}

// The body and the fold as one connected shell. Both have their edge along x
// slit open at its middle, and each lip of one slit is joined to the other.
GapPose GapOneShell() {
  GapPose out = GapParts("one shell", {kGapBody, kGapFold},
                         {kInGapBody, kInGapFold}, 32.0 / 3);
  enum : uint64_t { A, B, C, D, C2, E, M, M2 };
  MeshGL64 mesh;
  mesh.numProp = 3;
  mesh.vertProperties = {0, 0, 0, 4, 0, 0,  0, 4, 0, 0, 0, 4,
                         0, 4, 0, 0, 0, -4, 2, 0, 0, 2, 0, 0};
  mesh.triVerts = {A, C, M, M, C, B, A, M2, D,  M2, B,  D,
                   B, C, D, C, A, D, A, C2, M2, M2, C2, B,
                   A, M, E, M, B, E, B, C2, E,  C2, A,  E};
  out.pose.input = Manifold(mesh);
  return out;
}

// The same topological splice as GapOneShell, but with a tiny common base and
// a far apex in every axis. The common loop is below the point-test threshold
// in grid coordinates, while the positive body reaches far away.
Manifold GapOneShellNoRoom(double s = 8) {
  const double h = std::ldexp(1.0, 40);
  enum : uint64_t { A, B, C, D, C2, E, M, M2 };
  MeshGL64 mesh;
  mesh.numProp = 3;
  mesh.vertProperties = {0,     0,  0, s,     0,  0, 0, s, 0,
                         h,     h,  h, 0,     s,  0, 0, 0, -s,
                         s / 2, 0,  0, s / 2, 0,  0};
  mesh.triVerts = {A, C, M, M, C, B, A, M2, D,  M2, B,  D,
                   B, C, D, C, A, D, A, C2, M2, M2, C2, B,
                   A, M, E, M, B, E, B, C2, E,  C2, A,  E};
  return Manifold(mesh);
}

// The same shapes where no wall is doubled, where the winding in front of the
// doubled wall is 0, or where it is not joined to the rest of the body.
TEST(OnePartDoubledWall, Controls) {
  // The fold hangs one lower, so that the walls are apart.
  ExpectSolid(GapParts(
      "apart", {kGapBody, Moved(kGapFold, {0, 0, -1})},
      {kInGapBody, {{0.51, 0.53, -0.57}, 0}, {{0.51, 0.53, -1.57}, -1}},
      32.0 / 3));
  ExpectSolid(GapParts("fold beside", {kGapBody, Moved(kGapFold, {8, 0, 0})},
                       {kInGapBody, {{8.51, 0.53, -0.57}, -1}}, 32.0 / 3));
  ExpectSolid(GapParts("body twice", {kGapBody, kGapBody},
                       {{{0.51, 0.53, 0.57}, 2}, {{0.51, 0.53, -0.57}, 0}},
                       32.0 / 3));
  // Two bodies on one base. The taller one holds the other.
  GapTet tall = kGapBody;
  tall.apex = {0, 0, 8};
  ExpectSolid(GapParts("two bodies", {kGapBody, tall},
                       {{{0.51, 0.53, 0.57}, 2},
                        {{0.51, 0.53, 4.57}, 1},
                        {{0.51, 0.53, -0.57}, 0}},
                       64.0 / 3));
  // The wall is doubled and has -2 in front, but the body does not touch it.
  ExpectSolid(GapParts(
      "fold twice, apart", {Moved(kGapBody, {0, 0, 1}), kGapFold, kGapFold},
      {{{0.51, 0.53, 1.57}, 1}, {{0.51, 0.53, -0.57}, -2}}, 32.0 / 3));
  // A small fold in the middle of the base. The wall is doubled there with -1
  // in front, and its rim touches no other edge of the base.
  ExpectSolid(GapParts("small, in middle",
                       {kGapBody, Moved(kGapSmallFold, {0, 1, 0})},
                       {kInGapBody, {{1.011, 1.013, -0.017}, -1}}, 32.0 / 3));
}

// The base of the body and that of the fold are one polygon. In front of it the
// winding is -1, behind it 1.
TEST(OnePartDoubledWall, SameWallOnAFold) {
  ExpectSolid(GapParts("same wall", {kGapBody, kGapFold},
                       {kInGapBody, kInGapFold}, 32.0 / 3));
}

// The same solid boundary, but the input is one connected shell.
TEST(OnePartDoubledWall, SameWallOnAFoldOneShell) {
  const GapPose p = GapOneShell();
  ASSERT_EQ(b3pose::ShellCount(p.pose.input), 1);
  ExpectSolid(p);
}

// Two different triangles in one plane that overlap in part.
TEST(OnePartDoubledWall, WallsOverlapInPart) {
  ExpectSolid(GapParts("partly", {kGapBody, Moved(kGapFold, {1, 1, 0})},
                       {{{1.51, 1.53, 0.27}, 1},
                        {{1.51, 1.53, -0.57}, -1},
                        {{0.51, 0.53, -0.57}, 0}},
                       32.0 / 3));
}

// A small fold on the base of a body, at its edge.
TEST(OnePartDoubledWall, SmallFoldAtTheEdgeOfAWall) {
  ExpectSolid(GapParts("small, at edge", {kGapBody, kGapSmallFold},
                       {kInGapBody, {{1.011, 0.013, -0.017}, -1}}, 32.0 / 3));
}

// The doubled loop is shorter than the point-test threshold in every
// direction. If its front stays unknown, pairing must not fall back to one
// bracket and silently lose the large body.
TEST(OnePartDoubledWall, NoRoomForAFrontSample) {
  const Manifold input = GapOneShellNoRoom();
  ASSERT_EQ(input.Status(), Manifold::Error::NoError);
  ASSERT_EQ(b3pose::ShellCount(input), 1);
  Manifold::Impl in(input.GetMeshGL64());
  in.relPrecision_ = 1e-12;
  in.epsilon_ = in.relPrecision_ * in.bBox_.Scale();
  ASSERT_EQ(in.NumTri(), 12);
  ASSERT_GT(input.Volume(), 1e10);
  const Manifold::Impl out = in.Sweep({la::identity}, nullptr, false);
  EXPECT_TRUE(out.IsManifold());
  // The body without the fold: its base has an area of 32, 2^40 below the apex.
  EXPECT_NEAR(out.GetProperty(Manifold::Impl::Property::Volume) /
                  std::ldexp(32.0 / 3, 40),
              1, 1e-9);
}

// No wall of the body is doubled. It only shares an edge with two folds that
// have a wall in common. Around that edge the winding goes 1, 0, -2, -1, 0, 1.
TEST(OnePartDoubledWall, BodyMeetsDoubledFoldAtAnEdge) {
  const vec3 a(0, 0, 0), b(4, 0, 0), wall(0, -4, 0);
  ExpectSolid(GapParts(
      "edge", {kGapBody, {a, b, wall, {0, 0, -4}}, {a, b, wall, {0, -4, -4}}},
      {kInGapBody, {{0.51, -0.93, -0.57}, -2}, {{0.51, -0.53, -0.97}, -1}},
      32.0 / 3));
}

// Three same-facing copies of the base have winding -1 in front and 2 behind.
// The kept level is the second of the three brackets.
TEST(OnePartDoubledWall, ThreeLevelWallWithNegativeFront) {
  ExpectSolid(GapParts(
      "three levels", {kGapBody, kGapBody, kGapFold},
      {{{0.51, 0.53, 0.57}, 2}, {{0.51, 0.53, -0.57}, -1}},
      32.0 / 3));
}

// At the base this has four down pieces and one up piece. The net count is
// three, with winding -1 in front and 2 behind. This checks that cancellation
// within a sheet and the per-level bracket order agree.
TEST(OnePartDoubledWall, ThreeLevelWallWithBothDirections) {
  ExpectSolid(GapParts(
      "three mixed",
      {kGapBody, kGapBody, kGapBody, Turned(kGapBody), kGapFold},
      {{{0.51, 0.53, 0.57}, 2}, {{0.51, 0.53, -0.57}, -1}},
      32.0 / 3));
}

Manifold::Impl RunArrangement(const Manifold& input) {
  Manifold::Impl in(input.GetMeshGL64());
  in.relPrecision_ = 1e-12;
  in.epsilon_ = in.relPrecision_ * in.bBox_.Scale();
  return in.Sweep({la::identity}, nullptr, false);
}

TEST(OnePartTotality, SmallExactControls) {
  const GapTet flat = {{0, 0, 0}, {0, 4, 0}, {4, 0, 0}, {1, 1, 0}};
  const Manifold flatInput = GapParts("flat", {flat}, {}, 0).pose.input;
  ASSERT_EQ(flatInput.Status(), Manifold::Error::NoError);
  EXPECT_TRUE(RunArrangement(flatInput).IsEmpty());

  const Manifold cancelled =
      GapParts("opposite", {kGapBody, Turned(kGapBody)}, {}, 0).pose.input;
  ASSERT_EQ(cancelled.Status(), Manifold::Error::NoError);
  EXPECT_TRUE(RunArrangement(cancelled).IsEmpty());

  const Manifold shortEdges = Manifold::Cube(vec3(1.0)).Refine(8);
  const Manifold::Impl shortOut = RunArrangement(shortEdges);
  EXPECT_TRUE(shortOut.IsManifold());
  EXPECT_NEAR(shortOut.GetProperty(Manifold::Impl::Property::Volume), 1.0,
              1e-12);

  const double top = std::ldexp(1.0, 100);
  const double side = std::ldexp(1.0, 92);
  const Manifold offset =
      Manifold::Cube(vec3(side)).Translate(vec3(top - side));
  ASSERT_EQ(offset.Status(), Manifold::Error::NoError);
  const Manifold::Impl offsetOut = RunArrangement(offset);
  EXPECT_TRUE(offsetOut.IsManifold());
  EXPECT_GT(offsetOut.NumTri(), 0);
}

// The body is a needle much thinner than eps, whose base is one point on the
// grid. It comes out empty.
TEST(OnePartTotality, DISABLED_BaseRoundsToOneGridPoint) {
  const Manifold input = GapOneShellNoRoom(std::ldexp(1.0, -20));
  ASSERT_EQ(input.Status(), Manifold::Error::NoError);
  ASSERT_EQ(b3pose::ShellCount(input), 1);
  ASSERT_GT(input.Volume(), 0.1);
  EXPECT_GT(RunArrangement(input).NumTri(), 0);
}

}  // namespace

// Input order must not change what the arrangement returns, to the bit and in
// the numbering too. Ingest sorts by position and hides most of an order, so
// these change it after ingest.
namespace {

// The same mesh with its triangles in another order, each started at another
// corner, and its vertices renumbered.
Manifold::Impl ShuffledInPlace(const Manifold::Impl& in) {
  Manifold::Impl out = b3pose::RenumberedInPlace(in);
  const Manifold::Impl from = out;
  out.halfedge_.MakeUnique();
  b3pose::Lcg rng(0x0de5);
  const int numTri = static_cast<int>(in.NumTri());
  std::vector<int> old(numTri), now(numTri), turn(numTri);
  for (int t = 0; t < numTri; ++t) old[t] = t;
  for (int t = numTri; t > 1; --t) std::swap(old[t - 1], old[rng.Next() % t]);
  for (int t = 0; t < numTri; ++t) {
    now[old[t]] = t;
    turn[old[t]] = static_cast<int>(rng.Next() % 3);
  }
  // Halfedge `3t + i` goes to triangle `now[t]`, back by the turn.
  const auto to = [&](int h) {
    return 3 * now[h / 3] + (h % 3 + 3 - turn[h / 3]) % 3;
  };
  for (int h = 0; h < 3 * numTri; ++h) {
    const int start = from.halfedge_.Start(h);
    out.halfedge_.Set(to(h), start, to(from.halfedge_.Pair(h)), start);
  }
  for (int t = 0; t < numTri; ++t) {
    out.faceNormal_[now[t]] = from.faceNormal_[t];
    out.meshRelation_.triRef[now[t]] = from.meshRelation_.triRef[t];
  }
  return out;
}

// The largest distance from a vertex of one mesh to the nearest of the other.
double VertsApart(const Manifold::Impl& a, const Manifold::Impl& b) {
  double most = 0;
  for (const auto& [from, to] : {std::pair(&a, &b), std::pair(&b, &a)})
    for (const vec3& p : from->vertPos_) {
      double least = std::numeric_limits<double>::infinity();
      for (const vec3& q : to->vertPos_)
        least = std::min(least, la::distance(p, q));
      most = std::max(most, least);
    }
  return most;
}

// The connected doubled-wall shell with different properties on the two
// coincident copies of its base. Swapping those four triangles changes only
// input order, not positions, oriented triangles, topology, or properties.
Manifold::Impl PropertyGapShell(bool swapped) {
  MeshGL64 mesh;
  mesh.numProp = 4;
  mesh.vertProperties = {
      0, 0, 0, 0,   4, 0, 0, 0,    0, 4, 0, 10, 0, 0, 4, 10,
      0, 4, 0, 20,  0, 0, -4, 20,  2, 0, 0, 10, 2, 0, 0, 20};
  enum : uint64_t { A, B, C, D, C2, E, M, M2 };
  const std::array<std::array<uint64_t, 3>, 12> tri = {
      std::array<uint64_t, 3>{A, C, M},  {M, C, B},  {A, M2, D},
      {M2, B, D},                          {B, C, D},  {C, A, D},
      {A, C2, M2},                         {M2, C2, B}, {A, M, E},
      {M, B, E},                           {B, C2, E}, {C2, A, E}};
  const int order[12] = {swapped ? 6 : 0, swapped ? 7 : 1, 2, 3, 4, 5,
                         swapped ? 0 : 6, swapped ? 1 : 7, 8, 9, 10, 11};
  for (const int t : order)
    mesh.triVerts.insert(mesh.triVerts.end(), tri[t].begin(), tri[t].end());
  const Manifold input(mesh);
  EXPECT_EQ(input.Status(), Manifold::Error::NoError);
  EXPECT_EQ(b3pose::ShellCount(input), 1);
  return Manifold::Impl(input.GetMeshGL64());
}

std::vector<double> PropertyValues(const Manifold::Impl& in) {
  return {in.properties_.begin(), in.properties_.end()};
}

// Out of the prototype's scope: of equal triangles, the first in input order
// gives the properties.
TEST(OnePartOrder, DISABLED_EqualTrianglesWithPropertiesOneShell) {
  Manifold::Impl a = PropertyGapShell(false);
  Manifold::Impl b = PropertyGapShell(true);
  ASSERT_EQ(TrianglesByPosition(a), TrianglesByPosition(b));
  a = a.Sweep({la::identity}, nullptr, false);
  b = b.Sweep({la::identity}, nullptr, false);
  ASSERT_TRUE(SameMesh(a, b));
  ASSERT_EQ(a.NumProp(), 1);
  EXPECT_EQ(PropertyValues(a), PropertyValues(b));
}

void CheckOrder(const std::vector<Pose>& poses, double precision) {
  const char* only = std::getenv("B3_ONEPART_ONLY");
  std::map<std::string, int> totals;
  for (const Pose& pose : poses) {
    if (only != nullptr && pose.name.find(only) == std::string::npos) continue;
    Manifold::Impl home = b3pose::PoseInput(pose);
    home.relPrecision_ = precision;
    home.epsilon_ = precision * home.bBox_.Scale();
    const auto run = [](const Manifold::Impl& in) {
      SeamRun r;
      r.resolved = true;
      r.out = in.Sweep({la::identity}, nullptr, false);
      return r;
    };
    const SeamRun base = run(home);
    EXPECT_GT(base.out.NumTri(), 0) << pose.name;
    const std::pair<const char*, Manifold::Impl> others[] = {
        {"renumbered", b3pose::RenumberedInPlace(home)},
        {"shuffled", ShuffledInPlace(home)}};
    for (const auto& [how, input] : others) {
      ASSERT_TRUE(input.IsManifold()) << pose.name;
      ASSERT_EQ(TrianglesByPosition(home), TrianglesByPosition(input))
          << pose.name;
      const SeamRun other = run(input);
      const std::string word = CompareRuns(base, other);
      ++totals[std::string(how) + ": " + word];
      EXPECT_EQ(word, "same") << pose.name << " " << how;
      if (word == "same" || word == "relabel") continue;
      const double apart = VertsApart(base.out, other.out);
      const double half = la::maxelem(home.bBox_.Size()) / 2;
      const double step = std::ldexp(1.0, std::ilogb(half) + 1 - 50);
      std::printf(
          "%-24s %-10s %-7s verts %d %d, apart %.3g = %.3g eps = %.3g steps\n",
          pose.name.c_str(), how, word.c_str(),
          static_cast<int>(base.out.NumVert()),
          static_cast<int>(other.out.NumVert()), apart, apart / home.epsilon_,
          apart / step);
    }
  }
  std::printf("ORDER at %g:\n", precision);
  for (const auto& [how, count] : totals)
    std::printf("  %s %d\n", how.c_str(), count);
}

TEST(OnePartOrder, Seam) {
  for (const double precision : {1e-12, kDefaultPrecision}) {
    std::vector<Pose> poses;
    for (const SeamShape& s : SeamShapes()) {
      const double eps =
          precision * b3pose::PoseInput(SeamPose(s, 0)).bBox_.Scale();
      for (const double d :
           {-1e4, -3., -1., -1e-2, 0., 1e-4, 1e-2, 0.3, 1., 3., 100., 1e4}) {
        poses.push_back(SeamPose(s, d * eps));
        poses.back().name += "." + std::to_string(d);
      }
    }
    CheckOrder(poses, precision);
  }
}

TEST(OnePartOrder, Grading) {
  std::vector<Pose> poses = OnePartPoses();
  for (const InvertPose& p : InvertPoses()) poses.push_back(p.pose);
  for (const InvertPose& p : BallPoses()) poses.push_back(p.pose);
  for (const double precision : {1e-12, kDefaultPrecision})
    CheckOrder(poses, precision);
}

}  // namespace

// ---------------------------------------------------------------------------
// Review round B1.
// ---------------------------------------------------------------------------
namespace {

// Runs GapParts, but only the first part is in the truth.
GapPose FirstPartOnly(const std::string& name, const std::vector<GapTet>& tets,
                      const std::vector<std::pair<vec3, int>>& known,
                      double volume) {
  GapPose out = GapParts(name, tets, known, volume);
  out.pose.parts.resize(1);
  return out;
}

// A wall that counts three times, with -1 or -2 in front of it.
TEST(OnePartDoubledWall, ThreeLevels) {
  ExpectSolid(GapParts("body twice, fold", {kGapBody, kGapBody, kGapFold},
                       {{{0.51, 0.53, 0.57}, 2}, kInGapFold}, 32.0 / 3));
  ExpectSolid(GapParts("body, fold twice", {kGapBody, kGapFold, kGapFold},
                       {kInGapBody, {{0.51, 0.53, -0.57}, -2}}, 32.0 / 3));
}

// Three pieces of the wall face down and one faces up. Below it is a body that
// is shallower than the two folds around it, so that it stays negative.
TEST(OnePartDoubledWall, UnequalUpAndDown) {
  GapTet below = kGapBody;
  std::swap(below.b, below.c);
  below.apex = {0, 0, -2};
  ASSERT_FALSE(below.IsInsideOut());
  ExpectSolid(FirstPartOnly("three down, one up",
                            {kGapBody, kGapFold, kGapFold, below},
                            {kInGapBody,
                             {{0.51, 0.53, -0.57}, -1},
                             {{0.51, 0.53, -2.57}, -2}},
                            32.0 / 3));
}

// The same wall as in SameWallOnAFold, but the fold is shallow. It is still
// much deeper than eps. Next to its edges there is no room for a test point.
TEST(OnePartDoubledWall, ShallowFold) {
  for (const double depth : {1.0 / 64, 1.0 / 256, 1.0 / 4096}) {
    GapTet fold = kGapFold;
    fold.apex = {1.25, 1.25, -depth};
    ExpectSolid(GapParts("shallow " + std::to_string(depth), {kGapBody, fold},
                         {kInGapBody, {{1.25, 1.2501, -depth / 2}, -1}},
                         32.0 / 3));
  }
}

// The base of the fold overlaps the one of the body in a strip along its edge.
// A strip narrower than eps can move a vert by its width.
TEST(OnePartDoubledWall, NarrowOverlap) {
  for (const int bits : {10, 30, 36, 38, 40, 44}) {
    const double w = std::ldexp(1.0, -bits);
    const GapTet fold = {{0, w, 0}, {4, w, 0}, {0, w - 4, 0}, {0, w - 4, -4}};
    ASSERT_TRUE(fold.IsInsideOut());
    ExpectSolid(GapParts("strip 2^-" + std::to_string(bits), {kGapBody, fold},
                         {kInGapBody, {{0.51, -2.93, -0.57}, -1}}, 32.0 / 3),
                true);
  }
}

// A tiny body given twice, beside a large one. None of its edges is long enough
// for a point test, and it touches nothing else that has one. This reaches the
// assertion in PairAround.
TEST(OnePartDoubledWall, DISABLED_TinyBodyTwice) {
  GapTet tiny = kGapBody;
  for (vec3* p : {&tiny.a, &tiny.b, &tiny.c, &tiny.apex}) *p *= 0x1p-38;
  tiny = Moved(tiny, vec3(-1));
  ExpectSolid(GapParts("tiny twice", {kGapBody, tiny, tiny}, {kInGapBody},
                       32.0 / 3));
}

// Random tetrahedra with corners on a small lattice, so that walls and edges
// often coincide, each turned inside out or not, some twice. Points tell
// whether the result is where the winding is at least 1.
TEST(OnePartDoubledWall, RandomOnALattice) {
  const char* env = std::getenv("RB1_FUZZ");
  const int num = env ? std::atoi(env) : 300;
  // The height of the lowest layer, and whether the shapes keep clear of each
  // other's walls.
  const double thin =
      std::getenv("RB1_THIN") ? std::atof(std::getenv("RB1_THIN")) : 1;
  const bool isGeneral = std::getenv("RB1_GENERAL") != nullptr;
  int bad = 0, order = 0, open = 0, multi = 0;
  for (int seed = 1; seed <= num; ++seed) {
    b3pose::Lcg rng(seed * 7919);
    for (int i = 0; i < 5; ++i) rng.Next();
    const int size = 2 + seed % 3;
    std::vector<GapTet> tets;
    const int numTet = 2 + rng.Next() % 6;
    const auto corner = [&] {
      const int x = rng.Int(0, size), y = rng.Int(0, size),
                z = rng.Int(0, size);
      if (isGeneral)
        return vec3(rng.Uniform(0, size - 1), rng.Uniform(0, size - 1),
                    rng.Uniform(0, size - 1));
      return vec3(x, y, z == 0 ? 1 - thin : z);
    };
    while (static_cast<int>(tets.size()) < numTet) {
      if (!isGeneral && !tets.empty() && rng.Next() % 4 == 0) {
        tets.push_back(tets[rng.Next() % tets.size()]);
        continue;
      }
      const GapTet t = {corner(), corner(), corner(), corner()};
      if (la::dot(t.a - t.apex, la::cross(t.b - t.apex, t.c - t.apex)) != 0)
        tets.push_back(t);
    }
    const GapPose p = GapParts("random", tets, {}, 0);
    if (p.pose.input.Status() != Manifold::Error::NoError) continue;
    const Manifold::Impl in = b3pose::PoseInput(p.pose);
    if (in.NumTri() != 4 * tets.size()) continue;
    ++multi;
    const Manifold::Impl out = in.Sweep({la::identity}, nullptr, false);
    if (!out.IsManifold()) ++open;
    int misses = 0;
    vec3 at;
    for (int i = 0; i < 200; ++i) {
      // Another prime for each axis keeps them off the planes of the lattice.
      const auto x = [&](int prime) {
        return (rng.Next() % prime + 0.5) * (size - 1.0) / prime;
      };
      const double a = x(1000003), b = x(1000033), c = x(1000037);
      const vec3 q(a, b, c);
      if (WindingAt(out, q) != (WindingAt(in, q) >= 1 ? 1 : 0)) {
        ++misses;
        at = q;
      }
    }
    if (misses > 0) {
      if (++bad <= 10)
        std::printf("seed %d: %d tets, %d of 200 wrong, one at %g %g %g\n",
                    seed, static_cast<int>(tets.size()), misses, at.x, at.y,
                    at.z);
    }
    SeamRun r0, r1;
    r0.resolved = r1.resolved = true;
    r0.out = out;
    r1.out = ShuffledInPlace(in).Sweep({la::identity}, nullptr, false);
    const std::string word = CompareRuns(r0, r1);
    if (word != "same" && ++order <= 10)
      std::printf("seed %d: order %s\n", seed, word.c_str());
  }
  std::printf("RANDOM: %d runs, %d wrong, %d not manifold, %d order\n", multi,
              bad, open, order);
  EXPECT_EQ(bad, 0);
  EXPECT_EQ(open, 0);
  EXPECT_EQ(order, 0);
}

// One body given twice, with another property each time. Swapping the two in
// the input must not change the result.
// Out of the prototype's scope: of equal triangles, the first in input order
// gives the properties.
TEST(OnePartOrder, DISABLED_EqualTrianglesWithProperties) {
  std::vector<double> value[2];
  for (const int first : {0, 1}) {
    MeshGL64 mesh;
    mesh.numProp = 4;
    for (const int body : {first, 1 - first}) {
      const uint64_t v = mesh.NumVert();
      for (const vec3& p : {kGapBody.a, kGapBody.b, kGapBody.c, kGapBody.apex})
        mesh.vertProperties.insert(mesh.vertProperties.end(),
                                   {p.x, p.y, p.z, 10.0 + body});
      for (const uint64_t i : {0, 1, 2, 1, 0, 3, 2, 1, 3, 0, 2, 3})
        mesh.triVerts.push_back(v + i);
    }
    const Manifold::Impl in(mesh);
    const Manifold::Impl out = in.Sweep({la::identity}, nullptr, false);
    for (size_t i = 0; i < out.properties_.size(); ++i)
      value[first].push_back(out.properties_[i]);
    std::printf("first %d: %d values, first of them %g\n", first,
                static_cast<int>(value[first].size()),
                value[first].empty() ? 0.0 : value[first][0]);
  }
  EXPECT_EQ(value[0], value[1]);
}

GapTet Scaled(GapTet t, vec3 by) {
  for (vec3* p : {&t.a, &t.b, &t.c, &t.apex}) *p *= by;
  return t;
}

void Report(const char* name, const std::vector<GapTet>& tets, double volume) {
  const GapPose p = GapParts(name, tets, {}, volume);
  std::printf("%s: status %d\n", name,
              static_cast<int>(p.pose.input.Status()));
  std::fflush(stdout);
  if (p.pose.input.Status() != Manifold::Error::NoError) return;
  const Manifold::Impl in = b3pose::PoseInput(p.pose);
  std::printf("%s: in %d tris, eps %g\n", name, static_cast<int>(in.NumTri()),
              in.epsilon_);
  std::fflush(stdout);
  if (in.IsEmpty()) return;
  const Manifold::Impl out = in.Sweep({la::identity}, nullptr, false);
  const Manifold solid =
      Manifold::FromImpl(std::make_shared<Manifold::Impl>(out));
  std::printf("%s: out %d tris, volume %.12g of %.12g, status %d\n", name,
              static_cast<int>(out.NumTri()), solid.Volume(), volume,
              static_cast<int>(out.status_));
  EXPECT_TRUE(out.IsManifold());
  if (volume > 0) {
    EXPECT_NEAR(solid.Volume() / volume, 1, 1e-6);
  } else {
    EXPECT_NEAR(solid.Volume(), 0, 1e-9);
  }
}

TEST(OnePartTotal, Flat) {
  Report("flat", {Scaled(kGapBody, {1, 1, 0})}, 0);
}
TEST(OnePartTotal, FlatDenormal) {
  Report("z 1e-310", {Scaled(kGapBody, {1, 1, 1e-310})}, 0);
}
TEST(OnePartTotal, FlatTiny) {
  Report("z 1e-290", {Scaled(kGapBody, {1, 1, 1e-290})}, 0);
}
TEST(OnePartTotal, FlatSmall) {
  Report("z 1e-100", {Scaled(kGapBody, {1, 1, 1e-100})}, 0);
}
TEST(OnePartTotal, AllDenormal) {
  Report("all 1e-310", {Scaled(kGapBody, vec3(1e-310))}, 0);
}
TEST(OnePartTotal, Huge) {
  const double s = std::ldexp(1.0, 98);
  Report("2^100", {Scaled(kGapBody, vec3(s))}, 32.0 / 3 * s * s * s);
}
TEST(OnePartTotal, HugeOffset) {
  const double s = std::ldexp(1.0, 90), o = std::ldexp(1.0, 100) - 4 * s;
  Report("offset", {Moved(Scaled(kGapBody, vec3(s)), vec3(o))},
         32.0 / 3 * s * s * s);
}
TEST(OnePartTotal, TriangleBothWays) {
  const GapTet flat = {{0, 0, 0}, {0, 4, 0}, {4, 0, 0}, {1, 1, 0}};
  Report("pillow on the wall", {kGapBody, flat}, 32.0 / 3);
  Report("pillow across", {kGapBody, Moved(flat, {-1, -1, 1})}, 32.0 / 3);
}

// A fine sphere given twice, so that every wall counts twice.
TEST(OnePartSweeps, DoubledSphereTime) {
  const char* env = std::getenv("RB1_SPHERE");
  if (env == nullptr) GTEST_SKIP();
  const MeshGL64 one = Manifold::Sphere(1, {std::atoi(env)}).GetMeshGL64();
  MeshGL64 two;
  two.numProp = 3;
  two.triVerts = one.triVerts;
  for (int i : {0, 1})
    two.vertProperties.insert(two.vertProperties.end(),
                              one.vertProperties.begin(),
                              one.vertProperties.end());
  for (const uint64_t v : one.triVerts)
    two.triVerts.push_back(v + one.NumVert());
  const MeshGL64* const meshes[] = {&one, &two};
  for (const MeshGL64* mesh : meshes) {
    const Manifold::Impl in(*mesh);
    const auto start = std::chrono::steady_clock::now();
    const Manifold::Impl out = in.Sweep({la::identity}, nullptr, false);
    const std::chrono::duration<double> s =
        std::chrono::steady_clock::now() - start;
    std::printf("SPHERE in %d tris, out %d, %.2f s\n",
                static_cast<int>(in.NumTri()), static_cast<int>(out.NumTri()),
                s.count());
  }
}

}  // namespace
