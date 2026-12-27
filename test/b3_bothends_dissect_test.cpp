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

// WHICH POSITION MOVED - the direction the rotation SET cannot carry
// (`cru-bothends`, 2026-08-15).
//
// `RemoveOverlaps3.ACoplanarAnswerIsNotInvariantUnderRotation` pins a SET of
// pose names whose answer moves under a proper rotation, and a pose enters that
// set for two opposite reasons: a position was BROKEN, or a position was FIXED.
// Its own comment history has had to argue the direction in prose four times,
// and `cru-graze-delivery` (2026-08-14) read a JOIN as a blocker and held a
// measured +5 back on it - at that base `cop.tee.through.z` failed in all four
// positions and the prototype made two of them publish the exact truth, so the
// set grew because the answer got BETTER.
//
// THIS ROW READS THE SOLID IN EACH POSITION. `B3_CS_ROT` (`bd335ddb`) prints
// the home/rotated pair of BITS, which separates the two reasons; the volume is
// what says the resolving position is also RIGHT, and 8.82 is the reason to
// want it - in release a raised pose publishes the pass-through, so a
// loud-to-silent transition can read as a win on the verdict alone.
//
// THE CASE THIS WAS WRITTEN FOR IS CLOSED, AND THE ROW OUTLIVED IT ON PURPOSE.
// At `54bcc36e` `cop.tee.through.z` resolved at its exact truth at home and
// under the 120-degree cycle and FAILED under the quarter and half turns about
// z, publishing 56 against a truth of 48 - the two blocks unmerged. It was in
// the pinned set for rotations 0 and 1 because two positions were WRONG, not
// because two were right, and that is the distinction this file exists to make.
//
// LANDED 2026-08-15 (`cru-bothends-land`): asking the delivery question at BOTH
// ends of an in-plane clip - a second `AppendRowDelivery` call, the spelling
// `SegmentEndpointFacePairs` has always used - makes all four positions publish
// 48 and takes `cop.tee.through.z` OUT of the pinned set. Whole ledger
// 1,402 -> 1,429 of 1,770 in all three builds with nothing lost. Measurements:
// `.claude/lane-reports/cru-bothends-notebook.md` and
// `.claude/lane-reports/cru-bothends-land-notebook.md`.
//
// SO THE ROW NOW CARRIES TWO POSES RATHER THAN ONE, and the reason is a law
// rather than tidiness: with the tee closed, `resolved` was the same value in
// all four positions, and a fixture uniformly degenerate in the field it
// distinguishes passes every check while its defect class is live. The tee is
// the GUARD (any position failing again is a regression) and
// `cop.slab.cross.y` - the pose still left in the rotation gate's set, with
// exactly the shape the tee had - is the WITNESS.
//
// UPDATE 2026-08-18 - THE WITNESS CLOSED TOO, AND THE SAME LAW APPLIES AGAIN.
// `998e9592` (`overlap: qualify chart-zero rim delivery repair`) makes
// `cop.slab.cross.y` resolve at 56 with symmetric difference 0 in `quarter.z`
// and `half.z` as well - the two positions it used to fail - so all four
// positions now agree, exactly the "WIN" this test's own comment predicted:
// "At 56 and 0 that is the WIN - re-pin this row and take the pose out of
// ACoplanarAnswerIsNotInvariantUnderRotation." `cru-codex-repin2` already
// took it out of that set (`test/b3_remove_overlaps3_test.cpp`,
// `ACoplanarAnswerIsNotInvariantUnderRotation`'s rotation-0 and rotation-1
// sets are now empty; `cop.slab.cross.y` was never in rotation-2's set). This
// file's own pin is repinned here to match, `cru-claude-repin3` 2026-08-18.
//
// BOTH NAMED WITNESSES ARE NOW GUARDS AND NEITHER IS A WITNESS, which is
// exactly the shape the law above warns about: a fixture uniformly resolving
// in the field it distinguishes cannot see a new instance of this defect
// class if one appears. `test/b3_remove_overlaps3_test.cpp`'s
// `ACoplanarAnswerIsNotInvariantUnderRotation` still has one pose,
// `cop.butt.diag.zm`, in its rotation-2 (120-degree) set - a live witness for
// the class, just not one this file's fixture happens to carry. Flagging
// this rather than adding a new witness here: choosing and building one is a
// design decision, not a repin, and this lane's brief is test-only value
// updates against an already-accepted repair.

#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using manifold::Manifold;
using manifold::MeshGL64;

const b3pose::Pose* Find(const std::vector<b3pose::Pose>& poses,
                         const std::string& name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

/// The three PROPER rotations `ACoplanarAnswerIsNotInvariantUnderRotation`
/// applies, in its own order and by its own arithmetic, so a pose that moves
/// there is the same pose that moves here. Proper, so the solid is congruent to
/// the original and no winding fix is owed.
b3pose::Pose Moved(const b3pose::Pose& pose, int kind) {
  b3pose::Pose out;
  out.name = pose.name;
  for (const b3pose::PosePart& part : pose.parts) {
    MeshGL64 m = part.shape.GetMeshGL64();
    for (size_t i = 0; i + 2 < m.vertProperties.size(); i += m.numProp) {
      const double v[3] = {m.vertProperties[i], m.vertProperties[i + 1],
                           m.vertProperties[i + 2]};
      if (kind == 0) {  // quarter turn about z
        m.vertProperties[i] = -v[1];
        m.vertProperties[i + 1] = v[0];
      } else if (kind == 1) {  // half turn about z
        m.vertProperties[i] = -v[0];
        m.vertProperties[i + 1] = -v[1];
      } else {  // 120 degrees about (1,1,1): (x,y,z) -> (z,x,y)
        m.vertProperties[i] = v[2];
        m.vertProperties[i + 1] = v[0];
        m.vertProperties[i + 2] = v[1];
      }
    }
    out.parts.push_back({Manifold(m), part.inward});
  }
  return out;
}

const char* kPosition[4] = {"home", "quarter.z", "half.z", "cycle"};
}  // namespace

// THE FOUR POSITIONS OF TWO ADVERSARY POSES, WITH THE SOLID.
//
// UNTIL 2026-08-18 the fixture was not degenerate in the field it
// distinguishes: `resolved` took BOTH values across the eight (pose,
// position) readings, and so did the published volume. `998e9592` closed the
// slab's remaining two false readings (see the class comment above), so as
// of this tip `resolved` is now a CONSTANT `true` across all eight - the
// exact degenerate shape the earlier law warns about
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]). Both poses are now
// GUARDS ONLY: this test can catch a REGRESSION on either named pose, but it
// cannot see a NEW instance of the class the way it could while the slab was
// still open. See the class comment's flag about `cop.butt.diag.zm`.
TEST(BothEnds, TheTeeResolvesEverywhereAndTheSlabStillDoesNot) {
  // The family is bound to a NAMED local: `Find` returns a pointer INTO it, so
  // handing it a temporary leaves that pointer dangling the moment the full
  // expression ends. It segfaults, which is how this was caught.
  const std::vector<b3pose::Pose> family = b3pose::CoplanarAdversaryPoses();

  // (1) THE CLOSED CASE. RE-PINNED 2026-08-15 (`cru-bothends-land`) from
  // `kResolves = {true, false, false, true}`, and this row asked for the
  // re-pin in its own words: "At 48 and 0 that is the WIN - re-pin this row and
  // take the pose out of ACoplanarAnswerIsNotInvariantUnderRotation." It reads
  // 48 and 0 in all four positions, so both halves were done.
  //
  // WHY IT CLOSED: the quarter and half turns used to publish 56 - the two
  // blocks UNMERGED - because the in-plane clip's delivery was asked at one
  // end only, and which end that is is `Halfedges::IsForward`, a comparison of
  // two vertex indices that a rotation can reorder. Asking at both ends
  // removes the term the frame was entering through, so the answer stops
  // depending on the frame. THE POSE IS NOW A GUARD RATHER THAN A WITNESS: any
  // position failing again, or resolving at anything but 48, is a regression.
  const b3pose::Pose* tee = Find(family, "cop.tee.through.z");
  ASSERT_NE(tee, nullptr) << "cop.tee.through.z left the adversary family";
  // Two axis-aligned blocks whose union is 48 - the same truth in every
  // position, because all three transforms are proper rotations.
  const double kTeeTruth = 48.0;
  for (int p = 0; p < 4; ++p) {
    const b3pose::Pose at = p == 0 ? *tee : Moved(*tee, p - 1);
    const b3pose::PoseRecord rec = b3pose::RunPose(at);
    EXPECT_DOUBLE_EQ(rec.truthVolume, kTeeTruth) << kPosition[p];
    EXPECT_TRUE(rec.resolved)
        << "cop.tee.through.z STOPPED resolving at " << kPosition[p]
        << " - it resolved in all four positions from 2026-08-15, so that is a"
           " LOSS and the frame dependence has re-opened.";
    if (rec.resolved) {
      EXPECT_DOUBLE_EQ(rec.volume, kTeeTruth) << kPosition[p];
      EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0) << kPosition[p];
      EXPECT_EQ(rec.components, 1) << kPosition[p];
      EXPECT_EQ(rec.genus, 0) << kPosition[p];
    }
  }

  // (2) THE FORMERLY-OPEN CASE, NOW CLOSED TOO (`998e9592`, 2026-08-18) - see
  // the class comment above `TEST(BothEnds, ...)`. `cop.slab.cross.y` used to
  // be LEFT in `ACoplanarAnswerIsNotInvariantUnderRotation`'s rotation 0 and 1
  // sets, resolving at its exact truth at home and under the 120-degree cycle
  // while publishing 64 against a truth of 56 under the quarter and half
  // turns about z - the two parts unmerged, symmetric difference -8, genus
  // -1, two components. It now resolves at 56 with symmetric difference 0 in
  // ALL FOUR positions, same as the tee. `kSlabResolves` below is now a
  // REGRESSION PIN like `kTeeTruth`'s loop above it: any position reading
  // `false` again is a loss, not a re-pin.
  const b3pose::Pose* slab = Find(family, "cop.slab.cross.y");
  ASSERT_NE(slab, nullptr) << "cop.slab.cross.y left the adversary family";
  const double kSlabTruth = 56.0;
  const bool kSlabResolves[4] = {true, true, true, true};
  for (int p = 0; p < 4; ++p) {
    const b3pose::Pose at = p == 0 ? *slab : Moved(*slab, p - 1);
    const b3pose::PoseRecord rec = b3pose::RunPose(at);
    EXPECT_DOUBLE_EQ(rec.truthVolume, kSlabTruth) << kPosition[p];
    if (kSlabResolves[p]) {
      EXPECT_TRUE(rec.resolved)
          << "cop.slab.cross.y STOPPED resolving at " << kPosition[p]
          << " - that is a LOSS, not a re-pin.";
      if (rec.resolved) {
        EXPECT_DOUBLE_EQ(rec.volume, kSlabTruth) << kPosition[p];
        EXPECT_DOUBLE_EQ(rec.symmetricDifference, 0.0) << kPosition[p];
      }
      continue;
    }
    // UNREACHABLE AT TIP - `kSlabResolves` is all `true` since `998e9592`
    // closed the last two positions. Kept rather than deleted: it is the
    // record of what a regression back to the OLD frame-dependent answer
    // would look like (64 against a truth of 56, the two parts unmerged), so
    // a future change that reopens the class on this exact pose fails loudly
    // here with a volume and a name instead of only flipping a bit elsewhere.
    // The failing half, and the volume is the point: it publishes the two
    // parts unmerged. A change that makes this resolve AT 56 is the frame
    // dependence CLOSING and takes `cop.slab.cross.y` out of
    // `ACoplanarAnswerIsNotInvariantUnderRotation`'s rotation 0 and 1 sets -
    // which would empty them. A change that makes it resolve at anything else
    // is a WRONG SOLID.
    EXPECT_FALSE(rec.resolved)
        << "cop.slab.cross.y RESOLVES at " << kPosition[p]
        << " now, publishing " << rec.volume << " against a truth of "
        << kSlabTruth << " with symmetric difference "
        << rec.symmetricDifference
        << ". At 56 and 0 that is the WIN - re-pin this row and take the pose"
           " out of ACoplanarAnswerIsNotInvariantUnderRotation. At anything"
           " else it is a wrong solid published silently.";
    // GUARDED ON `Raised()`, as `PoseRecord` requires: when the operator RAISES
    // there is no emitted solid and every field below `resolved` is an
    // unmeasured default, so only a build where nothing throws can read them.
    // That is why this half is scoped rather than unconditional - DEBUG+ASSERT
    // reads `vol=0 comp=0` here and it means "no answer", not "volume zero".
    if (!rec.resolved && !rec.Raised()) {
      EXPECT_DOUBLE_EQ(rec.volume, 64.0) << kPosition[p];
      EXPECT_EQ(rec.components, 2) << kPosition[p];
    }
  }
}

// THE INPUT PROPERTY THE DART RULE DID NOT HAVE IN ITS DERIVATION WITNESSES.
// Face 14's binary64 centroid lies strictly inside face 12, and the normal ray
// used to measure face 14 lies in face 12's plane. The base of a face-local
// transport is therefore on a transverse trace rather than inside one trace
// cell. Face 1 is the other triangle of the same source quad and supplies the
// outside control. Exact operations on the input's integer coordinates only.
TEST(BothEnds, TheTeePlacesTheDartBaseOnATransverseTrace) {
  const std::vector<b3pose::Pose> family = b3pose::CoplanarAdversaryPoses();
  const b3pose::Pose* tee = Find(family, "cop.tee.through.z");
  ASSERT_NE(tee, nullptr) << "cop.tee.through.z left the adversary family";
  const Manifold::Impl in = b3pose::PoseInput(*tee);
  ASSERT_GT(in.NumTri(), 14u);

  const auto expectPos = [&](int face, int corner, double x, double y,
                             double z) {
    const manifold::vec3& p =
        in.vertPos_[in.halfedge_.Start(3 * face + corner)];
    EXPECT_DOUBLE_EQ(p.x, x);
    EXPECT_DOUBLE_EQ(p.y, y);
    EXPECT_DOUBLE_EQ(p.z, z);
  };
  expectPos(14, 0, 3, -1, 4);
  expectPos(14, 1, 3, -1, 0);
  expectPos(14, 2, 3, 2, 0);
  expectPos(12, 0, 4, 0, 2);
  expectPos(12, 1, 0, 0, 2);
  expectPos(12, 2, 4, 0, 0);
  expectPos(1, 0, 0, 0, 2);
  expectPos(1, 1, 0, 0, 0);
  expectPos(1, 2, 4, 0, 0);

  const auto point = [&](int face, int corner) -> const manifold::vec3& {
    return in.vertPos_[in.halfedge_.Start(3 * face + corner)];
  };
  const manifold::vec3 centroid3 = point(14, 0) + point(14, 1) + point(14, 2);
  EXPECT_DOUBLE_EQ(centroid3.x, 9);
  EXPECT_DOUBLE_EQ(centroid3.y, 0);
  EXPECT_DOUBLE_EQ(centroid3.z, 4);

  const auto normal = [&](int face) {
    return manifold::la::cross(point(face, 1) - point(face, 0),
                               point(face, 2) - point(face, 0));
  };
  const manifold::vec3 n14 = normal(14);
  const manifold::vec3 n12 = normal(12);
  EXPECT_DOUBLE_EQ(manifold::la::dot(n12, centroid3 - 3.0 * point(12, 0)), 0);
  EXPECT_DOUBLE_EQ(manifold::la::dot(n12, n14), 0);

  // The scaled point avoids division by three. Every edge determinant is an
  // integer here. If the diagnosis were wrong, face 12 would read outside or
  // face 1 would read inside.
  const auto insideScaled3 = [&](int face) {
    const manifold::vec3 n = normal(face);
    double side[3];
    for (int c = 0; c < 3; ++c) {
      const manifold::vec3& a = point(face, c);
      const manifold::vec3& b = point(face, (c + 1) % 3);
      side[c] =
          manifold::la::dot(manifold::la::cross(b - a, centroid3 - 3.0 * a), n);
    }
    return (side[0] >= 0 && side[1] >= 0 && side[2] >= 0) ||
           (side[0] <= 0 && side[1] <= 0 && side[2] <= 0);
  };
  EXPECT_TRUE(insideScaled3(12));
  EXPECT_FALSE(insideScaled3(1));
}

// B3_BEROT=1 - the WHOLE adversary family in all four positions with its solid,
// which is the 8.82 counter-check in the ROTATED frames. The committed rotation
// gate compares one bit per (pose, rotation), so a position that starts
// publishing a wrong solid is invisible to it.
TEST(BothEnds, RotationSweep) {
  if (getenv("B3_BEROT") == nullptr) GTEST_SKIP();
  for (const b3pose::Pose& pose : b3pose::CoplanarAdversaryPoses())
    for (int p = 0; p < 4; ++p) {
      const b3pose::Pose at = p == 0 ? pose : Moved(pose, p - 1);
      const b3pose::PoseRecord rec = b3pose::RunPose(at);
      printf(
          "BEROT %-22s %-9s res=%d wrong=%d genus=%d/%d comp=%d/%d"
          " vol=%.17g truth=%.17g sym=%.17g\n",
          pose.name.c_str(), kPosition[p], rec.resolved ? 1 : 0,
          rec.wrong ? 1 : 0, rec.genus, rec.truthGenus, rec.components,
          rec.truthComponents, rec.volume, rec.truthVolume,
          rec.symmetricDifference);
    }
}

// B3_BEPOSE=<name> - the same readout for ONE adversary pose, with the raise.
TEST(BothEnds, Positions) {
  const char* want = getenv("B3_BEPOSE");
  if (want == nullptr) GTEST_SKIP();
  const std::vector<b3pose::Pose> family = b3pose::CoplanarAdversaryPoses();
  const b3pose::Pose* pose = Find(family, want);
  ASSERT_NE(pose, nullptr) << want;
  for (int p = 0; p < 4; ++p) {
    const b3pose::Pose at = p == 0 ? *pose : Moved(*pose, p - 1);
    const b3pose::PoseRecord rec = b3pose::RunPose(at);
    printf(
        "BEPOS %-22s %-9s res=%d raised=[%s] genus=%d/%d comp=%d/%d"
        " vol=%.17g truth=%.17g sym=%.17g\n",
        want, kPosition[p], rec.resolved ? 1 : 0, rec.raisedAt.c_str(),
        rec.genus, rec.truthGenus, rec.components, rec.truthComponents,
        rec.volume, rec.truthVolume, rec.symmetricDifference);
  }
}

// ---------------------------------------------------------------------------
// THE ABSTENTION CANNOT SEE A SHEET ITS OWN CHART RAY LIES IN
// (`cru-claude-darttee`, 2026-08-21).
//
// `LabelSides`' per-face producer publishes `faceWMinus[t]`, the winding on the
// minus side of face `t`, measured by a ray count at `t`'s centroid. Its
// contract names ONE thing it detects rather than counts: another face
// CONTAINING the sample, where "its minus side is not one cell, and no per-face
// scalar exists - so the producer abstains". That abstention is
// `kFaceLabelAbstain`.
//
// THE CONTRACT IS WIDER THAN THE TEST BEHIND IT. The detection is written as
// `isfinite(z02)` - the sample's chart ray MEETS that face inside its shadow -
// AND the exact `dot(cross_g, m - p0_g) == 0`. A face whose plane the chart ray
// lies IN is never reached by the first half: its projection along the chart
// axis has zero area, `Kernel02` returns a non-finite height, and it never
// enters the line profile the abstention loop walks. So the sample can lie
// EXACTLY on another face and the producer will publish a number anyway.
//
// WHY THAT IS NOT A WRONG ANSWER TODAY, and this is the property these tests
// GUARD rather than assume: the sample is an INTERIOR point of `t`, so a face
// containing it intersects `t`'s interior, so the arrangement records the
// crossing and `t` is CUT. Both live consumers of `faceWMinus` read it only on
// UNCUT faces - `LabelSides`' own per-face-to-corner rule opens with
// `if (cut[t]) continue;`, and `ProtoFaceBitRetention` (boolean_result.cpp)
// decides `keep[t]` from it only inside `if (cut[t]) ... else`. So the number
// is published and not read.
//
// WHAT IT COST, and why these are committed rather than written down. The held
// dart producer (`cru-codex-rimside-three-clause.patch`, refuted at 0 gains and
// 327 losses) transported `faceWMinus` per DART onto CUT faces.
// `cru-codex-next327` dissected one loss to `cop.tee.through.z` and recorded
// "the centroid measurement is 2 ... while the coordinate truth is 1". That is
// exactly this hole, read through a consumer that left the range where the
// producer's contract holds. Nothing in the tree could red for it.
//
// THESE TESTS PIN TODAY'S INCOMPLETE DETECTION IN THOSE WORDS, and they carry
// the guard that makes it survivable. If a hole face ever stops being cut, a
// consumer starts reading a number where none exists, and `EveryHoleFaceIsCut`
// reds.
struct DtFace {
  manifold::vec3 cross;
  manifold::vec3 mid;
  int chart;
};

DtFace DtFaceOf(const Manifold::Impl& in, size_t t) {
  const manifold::vec3& a = in.vertPos_[in.halfedge_.Start(3 * t)];
  const manifold::vec3& b = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
  const manifold::vec3& c = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
  DtFace f;
  f.cross = manifold::la::cross(b - a, c - a);
  // The producer's own sample, spelled its way - three sums then one divide.
  f.mid = manifold::vec3((a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0,
                         (a.z + b.z + c.z) / 3.0);
  const manifold::vec3 q = manifold::la::abs(f.cross);
  f.chart = (q.z >= q.x && q.z >= q.y) ? 2 : (q.y >= q.x) ? 1 : 0;
  return f;
}

/// Is `m` inside triangle `g`, by exact signs on the input's own coordinates?
bool DtInside(const Manifold::Impl& in, size_t g, const manifold::vec3& m) {
  const manifold::vec3 n = DtFaceOf(in, g).cross;
  double side[3];
  for (int c = 0; c < 3; ++c) {
    const manifold::vec3& a = in.vertPos_[in.halfedge_.Start(3 * g + c)];
    const manifold::vec3& b =
        in.vertPos_[in.halfedge_.Start(3 * g + (c + 1) % 3)];
    side[c] = manifold::la::dot(manifold::la::cross(b - a, m - a), n);
  }
  return (side[0] >= 0 && side[1] >= 0 && side[2] >= 0) ||
         (side[0] <= 0 && side[1] <= 0 && side[2] <= 0);
}

/// The faces the arrangement subdivides, spelled exactly as `LabelSides`' own
/// per-face-to-corner rule spells it - a superset of what
/// `ProtoFaceBitRetention` calls cut, so a face uncut HERE is uncut for both
/// consumers.
std::vector<char> DtCutSet(const Manifold::Impl& in,
                           const manifold::Intersections& selfX) {
  std::vector<char> cut(in.NumTri(), 0);
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    cut[selfX.p1q2[k][1]] = 1;
    const int e = selfX.p1q2[k][0];
    cut[e / 3] = 1;
    cut[in.halfedge_.Pair(e) / 3] = 1;
  }
  for (const manifold::EdgePairEvent& ev : selfX.edgePair)
    for (const int edge : ev.edges) {
      cut[edge / 3] = 1;
      cut[in.halfedge_.Pair(edge) / 3] = 1;
    }
  return cut;
}

struct DtHole {
  size_t face;
  size_t on;
  int published;
  bool cut;
};

/// Every face whose centroid lies exactly on ANOTHER face while the producer
/// published a number rather than abstaining. The plane expression is the
/// producer's own, term for term.
std::vector<DtHole> DtHoles(const Manifold::Impl& in,
                            const manifold::Intersections& selfX,
                            const manifold::Vec<int>& faceW) {
  const std::vector<char> cut = DtCutSet(in, selfX);
  std::vector<DtHole> out;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    if (faceW[t] == manifold::kFaceLabelAbstain) continue;
    const DtFace ft = DtFaceOf(in, t);
    for (size_t g = 0; g < in.NumTri(); ++g) {
      if (g == t) continue;
      const DtFace fg = DtFaceOf(in, g);
      if (manifold::la::dot(
              fg.cross, ft.mid - in.vertPos_[in.halfedge_.Start(3 * g)]) != 0.0)
        continue;
      if (!DtInside(in, g, ft.mid)) continue;
      out.push_back({t, g, faceW[t], cut[t] != 0});
      break;
    }
  }
  return out;
}

manifold::Vec<int> DtRun(const Manifold::Impl& in,
                         manifold::Intersections* selfX) {
  *selfX = manifold::OnePointPerEdgeAndPlane(in, manifold::SelfIntersect12(in));
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(in, *selfX);
  manifold::Vec<int> faceW;
  manifold::LabelSides(in, *selfX, steps.net, &faceW);
  return faceW;
}

/// Locate a face by its three corner POSITIONS rather than by a raw index, so
/// the assertion names geometry and survives a renumbering
/// (`cru-codex-rawid`'s rule: locate by position, then compare identity).
int DtFind(const Manifold::Impl& in, const manifold::vec3& a,
           const manifold::vec3& b, const manifold::vec3& c) {
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const manifold::vec3& p = in.vertPos_[in.halfedge_.Start(3 * t)];
    const manifold::vec3& q = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
    const manifold::vec3& r = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
    if (p == a && q == b && r == c) return static_cast<int>(t);
  }
  return -1;
}

// THE TEE, at the exact face
// `BothEnds.TheTeePlacesTheDartBaseOnATransverseTrace` already isolates. That
// test proves the INPUT property in exact integers; this one reads what the
// producer does with it.
TEST(BothEnds, TheChartRayCannotSeeTheSheetTheTeeSampleLiesIn) {
  const std::vector<b3pose::Pose> family = b3pose::CoplanarAdversaryPoses();
  const b3pose::Pose* tee = Find(family, "cop.tee.through.z");
  ASSERT_NE(tee, nullptr) << "cop.tee.through.z left the adversary family";
  const Manifold::Impl in = b3pose::PoseInput(*tee);
  manifold::Intersections selfX;
  const manifold::Vec<int> faceW = DtRun(in, &selfX);

  const int wall = DtFind(in, manifold::vec3(3, -1, 4),
                          manifold::vec3(3, -1, 0), manifold::vec3(3, 2, 0));
  const int sheet = DtFind(in, manifold::vec3(4, 0, 2), manifold::vec3(0, 0, 2),
                           manifold::vec3(4, 0, 0));
  ASSERT_GE(wall, 0) << "B's x=3 wall triangle left the tee";
  ASSERT_GE(sheet, 0) << "A's y=0 wall triangle left the tee";

  const DtFace w = DtFaceOf(in, wall);
  const DtFace s = DtFaceOf(in, sheet);
  // The sample is exactly ON the other sheet, and the chart ray lies IN its
  // plane - the two halves of the configuration, both exact.
  EXPECT_EQ(w.mid, manifold::vec3(3, 0, 4.0 / 3.0));
  EXPECT_DOUBLE_EQ(
      manifold::la::dot(s.cross,
                        w.mid - in.vertPos_[in.halfedge_.Start(3 * sheet)]),
      0);
  EXPECT_TRUE(DtInside(in, sheet, w.mid));
  EXPECT_DOUBLE_EQ(s.cross[w.chart], 0);

  // *** THE INCOMPLETE DETECTION, PINNED. The producer's contract says it
  // abstains when another face contains the sample. It does not here, and the
  // published 2 is a number where none exists: the minus-side neighbour
  // (3-, 0, 4/3) is strictly inside B and exactly ON A's y=0 wall, so the
  // winding there is 1 on one side of that wall and 2 on the other. ***
  EXPECT_NE(faceW[wall], manifold::kFaceLabelAbstain)
      << "the detection was completed - re-derive this whole file";
  EXPECT_EQ(faceW[wall], 2);

  // AND THE GUARD. Every consumer reads `faceWMinus` only on an uncut face.
  EXPECT_TRUE(DtCutSet(in, selfX)[wall]);
}

// THE SAME HOLE WITH NO COPLANAR CONTACT ANYWHERE - so the ingredient is not a
// coplanar tee. Two bars that CROSS: A = [0,4]^3, B = [1,3]x[-1,2]x[1,3]. Their
// face planes are x=0,4 y=0,4 z=0,4 against x=1,3 y=-1,2 z=1,3 and share
// nothing. B's y-extent satisfies 2*(-1) + 2 = 0, so a triangle of B with two
// corners at y=-1 and one at y=2 has centroid y=0 exactly - on A's y=0 wall,
// whose normal is perpendicular to that triangle's chart axis.
TEST(BothEnds, ATransversalCrossReachesTheSameHoleWithNoCoplanarContact) {
  b3pose::BoxPose boxes;
  boxes.name = "dt.cross";
  boxes.parts.push_back({{b3pose::BoxU(0, 0, 0, 4, 4, 4)}, {}});
  boxes.parts.push_back({{b3pose::BoxU(1, -1, 1, 3, 2, 3)}, {}});
  const Manifold::Impl in = b3pose::PoseInput(b3pose::PoseFromBoxes(boxes));
  manifold::Intersections selfX;
  const manifold::Vec<int> faceW = DtRun(in, &selfX);

  // NO TWO FACES OF THE TWO PARTS ARE COPLANAR, checked rather than asserted in
  // prose: no plane of one part contains a corner of a parallel face of the
  // other. Exact, on the input's own integer coordinates.
  int coplanarPairs = 0;
  for (size_t t = 0; t < in.NumTri(); ++t)
    for (size_t g = 0; g < in.NumTri(); ++g) {
      if (g == t) continue;
      const DtFace ft = DtFaceOf(in, t), fg = DtFaceOf(in, g);
      if (manifold::la::cross(ft.cross, fg.cross) != manifold::vec3(0.0))
        continue;
      const manifold::vec3& a = in.vertPos_[in.halfedge_.Start(3 * t)];
      const manifold::vec3& b = in.vertPos_[in.halfedge_.Start(3 * g)];
      if (manifold::la::dot(fg.cross, a - b) != 0.0) continue;
      // Same plane. Only legitimate between two triangles of ONE source quad,
      // which share two corner positions.
      int shared = 0;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          if (in.vertPos_[in.halfedge_.Start(3 * t + i)] ==
              in.vertPos_[in.halfedge_.Start(3 * g + j)])
            ++shared;
      if (shared < 2) ++coplanarPairs;
    }
  EXPECT_EQ(coplanarPairs, 0) << "this pose is supposed to have no coplanar "
                                 "contact - the second case has drifted";

  // The producer abstains on NOTHING here, and still four faces have their
  // centroid exactly on the other part's sheet.
  int abstain = 0;
  for (size_t t = 0; t < in.NumTri(); ++t)
    if (faceW[t] == manifold::kFaceLabelAbstain) ++abstain;
  EXPECT_EQ(abstain, 0);

  const std::vector<DtHole> holes = DtHoles(in, selfX, faceW);
  EXPECT_EQ(holes.size(), 4u)
      << "the transversal cross stopped reaching the hole";
  for (const DtHole& h : holes) {
    EXPECT_EQ(h.published, 2) << "face " << h.face;
    // THE LOAD-BEARING GUARD. A hole face is cut BY CONSTRUCTION - the sample
    // is interior to it and lies on another face, so the two intersect in its
    // interior. If this ever reds, a consumer has started reading a number
    // where none exists.
    EXPECT_TRUE(h.cut) << "face " << h.face << " carries the hole and is UNCUT";
  }
}

// AND THE SAME GUARD ON THE TEE ITSELF, both frames, because a guard that holds
// on one construction is not a guard.
TEST(BothEnds, EveryHoleFaceIsCutInBothTeeFrames) {
  const std::vector<b3pose::Pose> family = b3pose::CoplanarAdversaryPoses();
  for (const char* name : {"cop.tee.through.z", "cop.tee.through.x"}) {
    const b3pose::Pose* pose = Find(family, name);
    ASSERT_NE(pose, nullptr) << name;
    const Manifold::Impl in = b3pose::PoseInput(*pose);
    manifold::Intersections selfX;
    const manifold::Vec<int> faceW = DtRun(in, &selfX);
    const std::vector<DtHole> holes = DtHoles(in, selfX, faceW);
    EXPECT_EQ(holes.size(), 1u) << name;
    for (const DtHole& h : holes) {
      EXPECT_EQ(h.published, 2) << name << " face " << h.face;
      EXPECT_TRUE(h.cut) << name << " face " << h.face << " is UNCUT";
    }
  }
}
