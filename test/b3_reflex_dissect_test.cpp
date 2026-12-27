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

// THE ONE-COINCIDENT-PLANE WITNESS, from the `reflex.ell.30` dissection
// (`cru-reflex-dissect`, 2026-08-10).
//
// `reflex.ell.30` is the ell part swept against a unit-2 cube at
// `d = (0.5, 0.5, 0)`. Both solids span `z [0, 2]` EXACTLY, so the pose shares
// TWO face planes with the moving part, `z = 0` and `z = 2`, and the family
// cannot separate them: the cube is exactly as tall as the ell, so any `d.z`
// that gives one coincidence gives both.
//
// A box TALLER than the ell separates them. It pokes out of the free end, so
// the only horizontal contact left is the single shared plane and no new
// buried face is introduced - `tall.neither`, which shares no plane at all and
// pokes out of BOTH ends, is the control that says the protrusion itself is
// not the variable.
//
// WHAT THIS PINS, AND IT IS THE FINDING: ONE coincident plane is enough, and
// EITHER one alone is enough. The `z = 2` witness reproduces `reflex.ell.30`
// exactly - same failing source edge `(0,0,2) -> (4/3,4/3,2)`, same crossing
// point `(0.50000000000000011, 0.5, 2)`, same `kEdgeWalkArrives` - while the
// `z = 0` witness fails at a different site (every failing edge there touches
// the ell's reflex vertex `(2,2,0)`). So the pose carries at least two
// separable defects and the dissected one is the `z = 2` half.
//
// The failing arms are PINNED AS FAILING, in the same spirit as the
// coplanar-contact family's two pinned refusals: pinning them green would
// require fixing the operator and pinning them absent would leave the witness
// unbuilt. When the `z = 2` defect is fixed, `TopPlaneAloneIsEnough` reds and
// the `EXPECT_FALSE` there becomes an `EXPECT_TRUE` - that red is the point of
// the test.
//
// The full dissection, with the operator's own numbers, is
// `.claude/lane-reports/cru-reflex-dissect-notebook.md`.

#include <string>
#include <vector>

#include "b3_pose_families.h"
#include "gtest/gtest.h"
#include "test.h"

using namespace manifold;

namespace {

// The ell swept against an axis-aligned box, run through the operator.
b3pose::PoseRecord RunBox(vec3 size, vec3 d) {
  b3pose::Pose pose{"box",
                    {{b3pose::ReflexEllPart(), false},
                     {Manifold::Cube(size).Translate(d), false}}};
  return b3pose::RunPose(pose);
}

// The ell spans `z [0, 2]`. A box of height 3 at `z [-1, 2]` shares only the
// TOP plane; at `z [0, 3]` only the BOTTOM one; at `z [-0.5, 2.5]` neither.
constexpr double kTall = 3.0;

TEST(ReflexOneCoincidentPlane, NeitherPlaneResolves) {
  const b3pose::PoseRecord rec =
      RunBox(vec3(2, 2, kTall), vec3(0.5, 0.5, -0.5));
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  // The control has to be a REAL overlap or it grades nothing.
  EXPECT_LT(rec.truthVolume, 24.0 + 2.0 * 2.0 * kTall);
}

// THE DISSECTED DEFECT. Sharing only `z = 2` reproduces `reflex.ell.30`.
//
// *** RE-PINNED TO THE RESOLVING STATE by `cru-claude-landmove`, 2026-10-24
// (owner-approved landing bookkeeping), as its own message asked: under the
// per-part move the pose resolves at its exact truth. The name is an
// address. ***
TEST(ReflexOneCoincidentPlane, TopPlaneAloneIsEnough) {
  const b3pose::PoseRecord rec = RunBox(vec3(2, 2, kTall), vec3(0.5, 0.5, -1));
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
}

// A SECOND, SEPARABLE FAILURE, NOT DISSECTED BY THAT LANE.
//
// *** RE-PINNED TO THE RESOLVING STATE by `cru-claude-landmove`, 2026-10-24,
// as for the top plane above. ***
TEST(ReflexOneCoincidentPlane, BottomPlaneAloneIsAlsoEnough) {
  const b3pose::PoseRecord rec = RunBox(vec3(2, 2, kTall), vec3(0.5, 0.5, 0));
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
}

}  // namespace

// A ZERO-MEASURE CONTACT IS NOT A FUSION - `cru-silent-hunt`, 2026-08-16.
//
// `reflex.ell.124` is the ell against `Cube(2)` at `[2,4]^3`: the cube sits in
// the L's missing quadrant and one octave UP, so the two solids meet ONLY
// along the L-shaped line at `z = 2`. Zero contact area, no coincident face
// patch, no volume overlap - there is nothing to remove, and handing the
// input back unchanged is the right answer.
//
// IT IS THE ONE `ok` ROW IN THE WHOLE LEDGER WHOSE EMITTED TOPOLOGY DISAGREES
// WITH ITS TRUTH'S: two components against one, `genus = -1` against `0`, at
// a symmetric difference of exactly 0 in BOTH directions. The disagreement is
// whether the coincident contact POSITIONS become one vertex or two.
// `TruthSolid`'s `BatchBoolean` welds them (24 verts to 22, one component);
// the operator does not (24 verts, two clean shells). Both are manifold and
// 2-manifold, and both enclose the same solid, which is the contract.
//
// SO THIS TEST EXISTS TO STOP A REPAIR THAT WOULD BE WRONG. `PoseRecord`
// measures `truthGenus` and `truthComponents` and the ledger throws them
// away, which looks like a gap worth closing with a corpus-wide
// `components == truthComponents`. **That check reds HERE, on an answer that
// is right.** Close the gap some other way, or scope it to poses whose parts
// meet in positive area.
TEST(ReflexOneCoincidentPlane, AZeroMeasureContactStaysTwoComponents) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : poses)
    if (p.name == "reflex.ell.124") pose = &p;
  ASSERT_NE(pose, nullptr);

  // THE CONTACT IS ZERO-MEASURE, asserted rather than described: the two
  // parts' boxes meet in the single plane `z = 2`.
  ASSERT_EQ(pose->parts.size(), 2u);
  const manifold::Box ell = pose->parts[0].shape.BoundingBox();
  const manifold::Box cube = pose->parts[1].shape.BoundingBox();
  EXPECT_EQ(ell.max.z, 2.0);
  EXPECT_EQ(cube.min.z, 2.0);

  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  ASSERT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved);
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  // The reading this test is here to keep legible, in both directions so a
  // reader cannot mistake which side is which.
  EXPECT_EQ(rec.components, 2);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_EQ(rec.genus, -1);
  EXPECT_EQ(rec.truthGenus, 0);
  // The CONTROL, one step away in the same arm: the same two parts with the
  // cube dropped into the quadrant instead of above it meet in POSITIVE area,
  // fuse, and agree with the truth on both integers. Without it this test
  // would read as "the operator never fuses".
  const b3pose::Pose* control = nullptr;
  for (const b3pose::Pose& p : poses)
    if (p.name == "reflex.ell.120") control = &p;
  ASSERT_NE(control, nullptr);
  const b3pose::PoseRecord ctl = b3pose::RunPose(*control);
  ASSERT_FALSE(ctl.Raised()) << ctl.raisedAt;
  EXPECT_TRUE(ctl.resolved);
  EXPECT_EQ(ctl.components, ctl.truthComponents);
  EXPECT_EQ(ctl.genus, ctl.truthGenus);
}
