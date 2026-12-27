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

// THE REFLEX SCREEN (`cru-reflex-screen`, 2026-08-13) - WHAT IS LEFT IN THE
// `reflex` FAMILY, AND WHETHER IT NEEDS THE WINDING REBUILD.
//
// Eleven structural lanes were aimed at the `reflex` family's supposed
// blocker - a rebuild of the per-vertex winding label - and nine measured
// ZERO. That whole programme rested on an assumption nobody had tested since
// three ordinary bug fixes took the family 107 -> 161: that its remaining
// failures need that fix. THEY DO NOT, and this file is the measurement.
//
// *** WHAT THE SCREEN FOUND. Every reflex pose whose two parts share NO plane
// resolves - all 81 of them - and every remaining failure carries a coincident
// plane. *** That is `EveryReflexPoseWithNoCoincidentPlaneResolves` below,
// computed from the input's own faces rather than from the family's index
// arithmetic, so a change to either survives it.
//
// *** AND THE DISCRIMINATOR IS THE FACING, NOT THE COINCIDENCE. *** The notch
// arm's reflex wall meets the sweeping box's face at `x = 2` either way; what
// the pose index changes is whether the two sheets face the SAME way or EACH
// OTHER. Measured on the two nine-pose slabs where that is the only variable
// (`i = 0` against `i = 4`, `j` and `k` held off every plane): all nine
// same-facing poses resolve, all nine anti-facing poses fail. The `mirror`
// arm, whose bite is at the near corner instead of the far one, INVERTS both
// answers - which is what says the facing is the variable and the index is
// not. `TheFacingAtTheReflexWallDecidesTheAnswer` pins the four named
// representatives with the facing read off the input.
//
// *** THE ANTI-FACING CLASS IS ONE THE RECORD ALREADY HAS. *** It is
// `cru-dyadic-fifth`'s MUTUAL OVERHANG - two blocks butted face to face and
// not aligned - which that lane dissected on constructed two-cube witnesses
// and reported as unreachable from any committed two-part pose
// (`DyadicFifth.AMutualOverhangTouchIsTheOpenClass`). IT IS REACHABLE: the
// notch arm's `i = 4` slab and the mirror arm's `i = 0` slab are committed
// two-part poses that carry exactly it. Its patch
// (`.claude/lane-reports/cru-dyadic-fifth-contact-chord.patch`) applied at
// `cbd562b1` retains the four in-plane rows at `reflex.notch.112`'s contact
// and closes FOUR of that pose's SEVEN odd face-pair segments - and the
// whole-ledger sweep still reads 1,300 with a ZERO-line row diff, because the
// pose fails a second time. A sweep row cannot see WHICH assertion raised, so
// "moves nothing" was true and hid this.
//
// *** WHY THE WINDING REBUILD CANNOT BE THE ANSWER, AND IT IS A THEOREM RATHER
// THAN A COUNT. *** The reflex failures raise `kSourceEdgeParity`,
// `kFacePairSegmentParity` or `kEdgeWalkArrives`. The first two are structural
// counts over the CROSSING LIST and name no label at all. The third is the
// reconciliation `Plus(end) - Plus(start) == -sum(edgeStep.net)`, and
// `cru-edgestep-question` closed that line by proving `edgeStep` is a
// 1-cochain for which any per-vertex label is a potential: replacing the label
// adds a COBOUNDARY, and a coboundary cannot make a non-exact cochain exact.
// So an arrival failure accuses the STEPS - a missing or spurious crossing at
// a coincident sheet - and no per-vertex winding can repair it.
//
// The screen, the dissection of `reflex.notch.112` to its seven odd segments,
// and the two next dissections are in
// `.claude/lane-reports/cru-reflex-screen-notebook.md`.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;
namespace la = linalg;

/// The face normal a face's own three source vertices give, never
/// `faceNormal_`, which `SetNormalsAndCoplanar` tolerance-propagates.
/// Unscaled: every use below is a SIGN or an exact zero.
vec3 SourceNormal(const Impl& in, int tri) {
  const vec3 a = in.vertPos_[in.halfedge_.Start(3 * tri)];
  const vec3 b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
  const vec3 c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
  return la::cross(b - a, c - a);
}

/// Which connected shell each face belongs to, from the halfedge pairing
/// alone. The pose's parts arrive interleaved in the composed input - face 8
/// of `reflex.notch.112` is the box's - so "which part" is not an index range
/// and has to be asked of the structure.
std::vector<int> FaceShell(const Impl& in) {
  const int n = static_cast<int>(in.NumTri());
  std::vector<int> id(n, -1);
  int next = 0;
  std::vector<int> stack;
  for (int t = 0; t < n; ++t) {
    if (id[t] >= 0) continue;
    id[t] = next;
    stack.push_back(t);
    while (!stack.empty()) {
      const int u = stack.back();
      stack.pop_back();
      for (const int c : {0, 1, 2}) {
        const int pair = in.halfedge_.Pair(3 * u + c);
        if (pair < 0) continue;
        const int v = pair / 3;
        if (id[v] >= 0) continue;
        id[v] = next;
        stack.push_back(v);
      }
    }
    ++next;
  }
  return id;
}

/// A COINCIDENT PLANE ACROSS TWO SHELLS - two faces of DIFFERENT shells lying
/// in one plane, whichever way they face. Exact binary64: this family is on a
/// half-integer grid, so both tests below are exact zeros and no tolerance is
/// involved. It says nothing about whether the two footprints overlap - that
/// is the next question, asked separately below.
bool HasCoincidentPlaneAcrossShells(const Impl& in) {
  const std::vector<int> shell = FaceShell(in);
  const int n = static_cast<int>(in.NumTri());
  for (int t = 0; t < n; ++t) {
    const vec3 nt = SourceNormal(in, t);
    const vec3 pt = in.vertPos_[in.halfedge_.Start(3 * t)];
    for (int u = t + 1; u < n; ++u) {
      if (shell[u] == shell[t]) continue;
      if (la::cross(nt, SourceNormal(in, u)) != vec3(0.0)) continue;
      if (la::dot(nt, in.vertPos_[in.halfedge_.Start(3 * u)] - pt) != 0.0)
        continue;
      return true;
    }
  }
  return false;
}

/// Do two faces of DIFFERENT shells lie in the plane `axis = at` facing EACH
/// OTHER? `+1` anti-facing, `0` same-facing only, `-1` no such pair at all.
/// The three answers are three distinct values of the field the claim above
/// turns on, which is what stops this reading as a two-state test.
int FacingInPlane(const Impl& in, int axis, double at) {
  const std::vector<int> shell = FaceShell(in);
  const int n = static_cast<int>(in.NumTri());
  int found = -1;
  for (int t = 0; t < n; ++t) {
    const vec3 nt = SourceNormal(in, t);
    if (nt[(axis + 1) % 3] != 0.0 || nt[(axis + 2) % 3] != 0.0) continue;
    if (in.vertPos_[in.halfedge_.Start(3 * t)][axis] != at) continue;
    for (int u = 0; u < n; ++u) {
      if (shell[u] == shell[t]) continue;
      const vec3 nu = SourceNormal(in, u);
      if (nu[(axis + 1) % 3] != 0.0 || nu[(axis + 2) % 3] != 0.0) continue;
      if (in.vertPos_[in.halfedge_.Start(3 * u)][axis] != at) continue;
      found = std::max(found, 0);
      if (nt[axis] * nu[axis] < 0.0) return 1;
    }
  }
  return found;
}

const b3pose::Pose& Named(const std::vector<b3pose::Pose>& poses,
                          const std::string& name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return p;
  ADD_FAILURE() << "no pose named " << name;
  return poses.front();
}
}  // namespace

// THE HEADLINE, AND IT IS THE THING THE WINDING PROGRAMME NEEDED TO KNOW: the
// reflex family's remaining failures ALL need two parts to share a plane.
// Stated as a property of the INPUT, so it survives a change to the family's
// index arithmetic, to the arms, and to the drop rule.
//
// IT IS NOT VACUOUS IN EITHER DIRECTION. The clean population is pinned at 81
// and the coincident one at more than zero, so a predicate that quietly
// matched nothing cannot pass this. And the EXCLUSION is load bearing rather
// than an escape hatch: `reflex.notch.112` and `reflex.mirror.12` in the test
// below are excluded poses that FAIL, so dropping the filter would red this.
TEST(ReflexScreen, EveryReflexPoseWithNoCoincidentPlaneResolves) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  int clean = 0;
  int coincident = 0;
  for (const b3pose::Pose& pose : poses) {
    const Impl in = b3pose::PoseInput(pose);
    if (HasCoincidentPlaneAcrossShells(in)) {
      ++coincident;
      continue;
    }
    ++clean;
    SCOPED_TRACE(pose.name);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    // THE FULL BAR, not just "did not raise": the right solid, at the pose's
    // own analytic truth.
    //
    // THE BAND IS THE LEDGER'S OWN AND EXACT ZERO WOULD BE BELOW THE FLOOR.
    // `symmetricDifference` is a difference of two `Volume()` calls over two
    // independently triangulated solids, so it carries their rounding:
    // measured here, `reflex.ell.31`, `.61` and `.86` publish the exact truth
    // and read `8.3e-17`, `5.6e-17` and `5.6e-17`. An exact-zero assertion
    // calls three correct answers wrong, which is the class the ledger's own
    // sign arm was corrected for.
    EXPECT_TRUE(rec.resolved) << rec.raisedAt;
    EXPECT_FALSE(rec.wrong);
    if (rec.resolved)
      EXPECT_LE(std::abs(rec.symmetricDifference),
                b3pose::kSymDiffRelBand * std::max(rec.truthVolume, 1.0));
  }
  EXPECT_EQ(clean, 81);
  EXPECT_GT(coincident, 0);
}

// THE DISCRIMINATOR, ON FOUR NAMED POSES. One arm's reflex wall against the
// sweeping box's face in the plane `x = 2`, with the two arms' bites at
// opposite corners so the facing INVERTS between them while the pose index
// does not. Each row states the facing read off the input and the answer the
// operator gives, so neither half can drift without the other being seen.
//
// THE ANTI-FACING TWO WERE PINNED AS FAILING and a lane that fixes the mutual
// overhang MUST update them - that is the point of pinning them here rather
// than leaving the class unnamed. The same-facing two are the controls and
// they are graded strictly.
//
// *** ONE OF THE TWO IS UPDATED 2026-08-24 (`cru-claude-grazeface`), ON THAT
// *** INSTRUCTION. `reflex.mirror.12` RESOLVES at `vol = 58 = truth`,
// `sym = 0`, genus 0, one component. `reflex.notch.112` still fails, so the
// facing STILL discriminates on this table and the test's name still states
// what it grades - the anti-facing member is the harder one, and one of the
// two has moved. The cause is a grazed-edge split following the row's own ARC
// into whichever face of the grazed edge it enters, instead of asking only the
// face the crossing list RECORDED.
//
// AND A RESOLVING ROW IS NOW GRADED AS HARD AS THE CONTROLS - not wrong, right
// genus and components against the truth - so a re-pin cannot be satisfied by
// a pose that merely stops raising.
TEST(ReflexScreen, TheFacingAtTheReflexWallDecidesTheAnswer) {
  struct Row {
    const char* name;
    int facing;  // 1 anti, 0 same
    bool resolves;
    double truth;
  };
  const Row rows[] = {
      {"reflex.notch.12", 0, true, 56.0},
      {"reflex.notch.112", 1, false, 58.0},
      {"reflex.mirror.112", 0, true, 56.0},
      {"reflex.mirror.12", 1, true, 58.0},
  };
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  for (const Row& row : rows) {
    SCOPED_TRACE(row.name);
    const b3pose::Pose& pose = Named(poses, row.name);
    const Impl in = b3pose::PoseInput(pose);
    // THE INPUT'S OWN FACING, in the plane the reflex wall lives in.
    EXPECT_EQ(FacingInPlane(in, 0, 2.0), row.facing);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    EXPECT_EQ(rec.truthVolume, row.truth);
    EXPECT_EQ(rec.resolved, row.resolves) << rec.raisedAt;
    if (row.resolves) {
      EXPECT_EQ(rec.symmetricDifference, 0.0);
      EXPECT_FALSE(rec.wrong);
      EXPECT_EQ(rec.volume, row.truth);
      EXPECT_EQ(rec.genus, rec.truthGenus);
      EXPECT_EQ(rec.components, rec.truthComponents);
    }
  }
}

// AND THE ANTI-FACING CONTACT IS A MUTUAL OVERHANG, WHICH IS WHAT TIES IT TO
// `DyadicFifth.AMutualOverhangTouchIsTheOpenClass`. Neither sheet's footprint
// contains the other's: the notch part's `x = 2` wall spans `[2,4]^2` in
// `(y,z)` and the box's `x = 2` face spans `[1,3]^2`, so each has a corner the
// other does not reach. Asserted from the input's own vertices, in the plane,
// rather than from the coordinates written in this sentence.
TEST(ReflexScreen, TheAntiFacingContactIsAMutualOverhang) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const Impl in = b3pose::PoseInput(Named(poses, "reflex.notch.112"));
  const std::vector<int> shell = FaceShell(in);
  ASSERT_EQ(FacingInPlane(in, 0, 2.0), 1);
  // The two shells' extents WITHIN the plane x = 2, over the faces that lie
  // in it. A mutual overhang is each extent reaching past the other on some
  // axis - which is exactly why no face is covered and nothing fuses.
  double lo[2][2] = {{1e30, 1e30}, {1e30, 1e30}};
  double hi[2][2] = {{-1e30, -1e30}, {-1e30, -1e30}};
  int seen[2] = {0, 0};
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const vec3 n = SourceNormal(in, static_cast<int>(t));
    if (n.y != 0.0 || n.z != 0.0) continue;
    if (in.vertPos_[in.halfedge_.Start(3 * t)].x != 2.0) continue;
    const int s = shell[t] == shell[0] ? 0 : 1;
    ++seen[s];
    for (const int c : {0, 1, 2}) {
      const vec3& p = in.vertPos_[in.halfedge_.Start(3 * t + c)];
      lo[s][0] = std::min(lo[s][0], p.y);
      hi[s][0] = std::max(hi[s][0], p.y);
      lo[s][1] = std::min(lo[s][1], p.z);
      hi[s][1] = std::max(hi[s][1], p.z);
    }
  }
  ASSERT_GT(seen[0], 0);
  ASSERT_GT(seen[1], 0);
  // EACH REACHES PAST THE OTHER. Two `EXPECT`s in opposite directions, because
  // one of them alone is CONTAINMENT and that is the case the fuse already
  // handles right (`TwoBoxesFaceToFaceWithAnOverhang`).
  EXPECT_LT(lo[1][0], lo[0][0]);
  EXPECT_LT(lo[1][1], lo[0][1]);
  EXPECT_GT(hi[0][0], hi[1][0]);
  EXPECT_GT(hi[0][1], hi[1][1]);
}
