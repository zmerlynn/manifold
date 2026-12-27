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

// THE LEVEL DISAGREEMENT AT AN ON-SHEET VERTEX, DISSECTED (`cru-notch8-level`,
// 2026-08-13) - and it is the SAME cause as the in-plane one, not a second.
//
// `cru-star-wire-design` wired five variants of a direction-dependent winding
// just outside a source vertex into the operator, measured the whole ledger
// (1,284 ok with the gate off; 1,274 / 1,158 / 1,145 / 1,193 / 1,193 with it
// on; ZERO gains five times) and reported its sharpest residue like this:
//
//     "At `reflex.notch.8` `v14 = (2,2,2)` the directed query reads 1 on all
//      three outgoing halfedges and the shipped propagation reads 0. The same
//      in EVERY direction. Arity does not touch it."
//
// **`v14` HAS FOUR OUTGOING HALFEDGES AND THE FOURTH READS 0.** That lane's
// dump prints only halfedges that MOVED, so the direction that agreed with the
// propagation was filtered out of its own evidence. The split is exactly one
// line, and it is pinned below:
//
//     h=90 -> (2,2,4)  u=(0,0,2)  u.x == 0   query 1, propagation 0
//     h=93 -> (4,2,2)  u=(2,0,0)  u.x != 0   query 0, propagation 0
//     h=96 -> (2,4,4)  u=(0,2,2)  u.x == 0   query 1, propagation 0
//     h=99 -> (2,4,2)  u=(0,2,0)  u.x == 0   query 1, propagation 0
//
// WHY. `reflex.notch.8` is the notch part `Cube(4) - Cube(2)@(2,2,2)` against a
// unit-2 box at `d = (0, 0.5, 1.5)`, so the box is `[0,2] x [0.5,2.5] x
// [1.5,3.5]` and BURIED (every point of it has `x <= 2`; truth volume 56). The
// reflex corner `(2,2,2)` lies in the RELATIVE INTERIOR of the box's `x = 2`
// face. The box is locally the half-space `x <= 2`, so a displacement with
// `u.x == 0` never leaves that face and the winding there is not a geometric
// fact at all - it is whatever `Shadow01`'s `x` tie says. Only `u = (2,0,0)`
// leaves, and there the query is well posed and answers 0.
//
// WHICH IS RIGHT: THE PROPAGATION. The walk that fails runs along `v14 ->
// (2,2,4)`, the part's reflex edge between its `y = 2` and `x = 2` notch walls,
// so the cell `Plus` names is the quadrant `{x > 2 AND y > 2}` - and the box
// does not reach it. The far end `(2,2,4)` is OUTSIDE the box's bounding box
// entirely, so no convention can read it as anything but 0, and the edge never
// crosses the box transversally. A walk with no step between an end that must
// be 0 and an end that is asked has to be seeded at 0.
//
// THE ONE-STEP CONTROL, and it is what makes this a dissection rather than a
// story: `reflex.notch.33` is the same pose with the box moved half a unit in
// `x` (`d = (0.5, 0.5, 1.5)`). The reflex corner is then STRICTLY INSIDE the
// box, the query is well posed, and the directed variant agrees with the
// propagation at all four halfedges - `moved = 0` over the whole mesh, pose
// resolves. The single variable between the pair is whether the query point
// lies ON a foreign sheet.
//
// THE MEASURED ANSWER TO "WOULD FIXING IT MOVE POSES": NO, a SIXTH zero. A
// variant that keeps the propagated number wherever the displacement cannot
// leave a foreign sheet through the vertex (`dir4`, two exact binary64 signs
// per nominated face) reads **1,266 of 1,657 against a 1,284 control - 0
// gained, 18 lost** - and ten of the eighteen are the anchor's tie policy,
// which every variant changes and which has nothing to do with direction.
//
// AND THE ESCAPE, because it is what actually settles which mechanism is wrong:
// at `cop.four.stack.x` the directed query is WELL POSED and GEOMETRICALLY
// RIGHT and the pose still breaks. `(2,2,2)` toward `(4,2,2)` has
// `u = (2,0,0)`, which leaves every foreign sheet through it; the true foreign
// winding just past it is 0 (the two parts ending at `x = 2` are behind, and
// the part at `[2,5] x [3,5] x [3,5]` needs `y >= 3`); the query reads 0; the
// operator's label carries 2; **and the pose resolves with 2 and fails with
// 0.** So the consumer's contract is not "the geometric winding along this
// edge" - it is "a labelling consistent with `edgeStep`", which is
// `cru-wplus-build`'s refutation arriving from the other side.
//
// Full record, with the sweeps and the per-face dumps:
// `.claude/lane-reports/cru-notch8-level-notebook.md`.

#include <cstdio>
#include <cstdlib>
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

const std::vector<b3pose::Pose>& AllPoses() {
  static const std::vector<b3pose::Pose> all = [] {
    std::vector<b3pose::Pose> v;
    for (auto* f :
         {b3pose::RandomPoses, b3pose::DyadicPoses, b3pose::CavityPoses,
          b3pose::ReflexPoses, b3pose::CoplanarContactPoses,
          b3pose::CoplanarAdversaryPoses})
      for (b3pose::Pose& p : f()) v.push_back(std::move(p));
    return v;
  }();
  return all;
}

const b3pose::Pose* Find(const std::string& name) {
  for (const b3pose::Pose& p : AllPoses())
    if (p.name == name) return &p;
  return nullptr;
}

/// The face normal a face's own three source vertices give, never
/// `faceNormal_`, which `SetNormalsAndCoplanar` tolerance-propagates. Unscaled:
/// every use below is a SIGN or an exact zero.
vec3 SourceNormal(const Impl& in, int tri) {
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
  return la::cross(in.vertPos_[in.halfedge_.Start(3 * tri + 1)] - p0,
                   in.vertPos_[in.halfedge_.Start(3 * tri + 2)] - p0);
}

/// An `Impl` holding only the named parts of a pose - the foreign half of the
/// input, so a winding query against it is the FOREIGN winding and nothing
/// else.
Impl PartsOnly(const b3pose::Pose& pose, const std::vector<size_t>& which) {
  b3pose::Pose sub{pose.name, {}};
  for (const size_t i : which) sub.parts.push_back(pose.parts[i]);
  return b3pose::PoseInput(sub);
}

int WindingAt(const Impl& in, const vec3& q) {
  return in.PointWinding(manifold::VecView<const vec3>(&q, 1))[0];
}

/// Does some face of `in` whose plane contains `p` also contain the direction
/// `u`? That is exactly "a displacement by `eps * u` cannot leave this sheet",
/// two exact degree-3 signs against zero.
bool DirectionStaysOnASheet(const Impl& in, const vec3& p, const vec3& u) {
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3 n = SourceNormal(in, static_cast<int>(tri));
    if (la::dot(n, p - p0) == 0.0 && la::dot(n, u) == 0.0) return true;
  }
  return false;
}

}  // namespace

// THE POSE IS WHAT THE INDEX SAYS IT IS. `ReflexPoses()` names poses by
// `at = 25i + 5j + k` with `d = 0.5 (i,j,k)`, so `.8` is `d = (0, 0.5, 1.5)`
// and `.33` is that plus half a unit in `x`. Decoding index arithmetic has been
// wrong twice in this campaign, so both are read off the parts.
TEST(Notch8, ThePairIsTheBoxMovedHalfAUnitInX) {
  const b3pose::Pose* at8 = Find("reflex.notch.8");
  const b3pose::Pose* at33 = Find("reflex.notch.33");
  ASSERT_NE(at8, nullptr);
  ASSERT_NE(at33, nullptr);
  ASSERT_EQ(at8->parts.size(), 2u);
  ASSERT_EQ(at33->parts.size(), 2u);
  // The notch part is the same object in both.
  EXPECT_EQ(at8->parts[0].shape.BoundingBox().min, vec3(0.0));
  EXPECT_EQ(at8->parts[0].shape.BoundingBox().max, vec3(4.0));
  EXPECT_EQ(at8->parts[0].shape.Volume(), 56.0);
  EXPECT_EQ(at33->parts[0].shape.BoundingBox().min, vec3(0.0));
  EXPECT_EQ(at33->parts[0].shape.BoundingBox().max, vec3(4.0));
  // The box, and the ONE variable between the pair.
  EXPECT_EQ(at8->parts[1].shape.BoundingBox().min, vec3(0.0, 0.5, 1.5));
  EXPECT_EQ(at8->parts[1].shape.BoundingBox().max, vec3(2.0, 2.5, 3.5));
  EXPECT_EQ(at33->parts[1].shape.BoundingBox().min, vec3(0.5, 0.5, 1.5));
  EXPECT_EQ(at33->parts[1].shape.BoundingBox().max, vec3(2.5, 2.5, 3.5));
  // The failing pose's box is BURIED, so its truth is the notch part itself. If
  // that stops holding the pose is no longer the one this file dissects.
  EXPECT_EQ(b3pose::TruthSolid(*at8).Volume(), 56.0);
}

// THE REFLEX CORNER IS ON THE BOX'S FACE IN ONE POSE AND STRICTLY INSIDE IT IN
// THE OTHER. This is the whole difference, stated as a property of the input
// rather than as a claim about either mechanism.
//
// WHAT IT WOULD READ IF THAT WERE FALSE: `.33` would also carry a foreign face
// whose plane contains `(2,2,2)`, and the pair would not separate "on a foreign
// sheet" from anything else.
TEST(Notch8, OnlyTheFailingPoseHasAForeignSheetThroughTheReflexCorner) {
  const vec3 corner(2.0, 2.0, 2.0);
  struct Row {
    const char* name;
    int foreignFacesThroughTheCorner;
  };
  for (const Row& row : {Row{"reflex.notch.8", 2}, Row{"reflex.notch.33", 0}}) {
    const b3pose::Pose* pose = Find(row.name);
    ASSERT_NE(pose, nullptr) << row.name;
    const Impl box = PartsOnly(*pose, {1});
    int through = 0;
    for (size_t tri = 0; tri < box.NumTri(); ++tri) {
      const vec3 p0 = box.vertPos_[box.halfedge_.Start(3 * tri)];
      if (la::dot(SourceNormal(box, static_cast<int>(tri)), corner - p0) == 0.0)
        ++through;
    }
    EXPECT_EQ(through, row.foreignFacesThroughTheCorner) << row.name;
    // In both poses a point just inside the box on the `x < 2` side reads 1, so
    // the fixture cannot be satisfied by a box that simply moved away.
    EXPECT_EQ(WindingAt(box, vec3(1.75, 2.0, 2.0)), 1) << row.name;
  }
}

// THE FOUR DIRECTIONS, AND THE SPLIT. Three of the four outgoing halfedges at
// the reflex corner run IN the box's `x = 2` face; the fourth leaves it. The
// predecessor's dump could only show the three.
//
// WHAT IT WOULD READ IF THE "same in every direction" CLAIM WERE TRUE: four
// directions with `u.x == 0`, or a fourth halfedge that does not exist.
TEST(Notch8, ThreeOfTheFourDirectionsCannotLeaveTheForeignSheet) {
  const b3pose::Pose* pose = Find("reflex.notch.8");
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  const Impl box = PartsOnly(*pose, {1});
  const vec3 corner(2.0, 2.0, 2.0);
  std::vector<vec3> dirs;
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    if (in.vertPos_[in.halfedge_.Start(h)] != corner) continue;
    dirs.push_back(in.vertPos_[in.halfedge_.End(h)] - corner);
  }
  ASSERT_EQ(dirs.size(), 4u) << "the reflex corner has FOUR outgoing halfedges";
  int stays = 0, leaves = 0;
  for (const vec3& u : dirs) {
    if (DirectionStaysOnASheet(box, corner, u)) {
      ++stays;
      EXPECT_EQ(u.x, 0.0) << "a direction that stays on the box's x=2 face";
    } else {
      ++leaves;
      EXPECT_NE(u.x, 0.0);
    }
  }
  EXPECT_EQ(stays, 3);
  EXPECT_EQ(leaves, 1);
  // And the one that leaves goes to `x > 2`, where the box is absent. This is
  // the geometric oracle for "the propagation's 0 is the right number": the
  // cell the walk names is on that side.
  EXPECT_EQ(WindingAt(box, vec3(2.25, 2.0, 2.0)), 0);
  EXPECT_EQ(WindingAt(box, vec3(1.75, 2.0, 2.0)), 1);
}

// THE FAR END IS NOT TIE-DEPENDENT, WHICH IS WHAT MAKES THE ARGUMENT CLOSE.
// The walk that breaks runs `(2,2,2) -> (2,2,4)`; `(2,2,4)` is outside the
// box's bounding box, so `PointWinding` returns 0 before any predicate runs and
// no convention could read it as 1. With no transverse crossing along the edge
// the two ends must carry the same foreign number, so it is 0 at both.
TEST(Notch8, TheFarEndOfTheFailingWalkIsOutsideTheBoxEntirely) {
  const b3pose::Pose* pose = Find("reflex.notch.8");
  ASSERT_NE(pose, nullptr);
  const Impl box = PartsOnly(*pose, {1});
  EXPECT_FALSE(box.bBox_.Contains(vec3(2.0, 2.0, 4.0)));
  EXPECT_EQ(WindingAt(box, vec3(2.0, 2.0, 4.0)), 0);
  // The edge lies IN the box's `x = 2` face for `z` in `[2, 3.5]` - it grazes
  // rather than crosses - so nothing along it can step the foreign winding.
  for (const double z : {2.5, 3.0, 3.25}) {
    EXPECT_EQ(WindingAt(box, vec3(2.25, 2.0, z)), 0);
    EXPECT_EQ(WindingAt(box, vec3(1.75, 2.0, z)), 1);
  }
}

// THE CONTROL RUN. Both poses of the pair resolve at their truth today, which
// is the other half of "the propagation is right at the reflex corner" - the
// value it delivers is the one that makes the walk arrive.
TEST(Notch8, BothPosesOfTheControlPairResolveToday) {
  for (const char* name : {"reflex.notch.8", "reflex.notch.33"}) {
    const b3pose::Pose* pose = Find(name);
    ASSERT_NE(pose, nullptr) << name;
    const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
    EXPECT_TRUE(rec.resolved) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, rec.truthVolume) << name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
  }
}

// THE ESCAPE, AND IT IS THE PART THAT DECIDES WHICH MECHANISM IS WRONG. At
// `cop.four.stack.x` the query direction DOES leave every foreign sheet, the
// directed answer is the geometrically true one, and the pose resolves with the
// OTHER number. So "measure it where it is well posed" is not the repair
// either: the consumer wants a labelling consistent with `edgeStep`, not the
// geometric winding along the edge.
//
// WHAT IT WOULD READ IF THAT WERE FALSE: the true foreign winding just past
// `(2,2,2)` toward `(4,2,2)` would be 2, matching the label the resolving run
// carries, and there would be nothing to explain.
TEST(Notch8, AWellPosedDirectionCanStillCarryTheWrongNumberForTheWalk) {
  const b3pose::Pose* pose = Find("cop.four.stack.x");
  ASSERT_NE(pose, nullptr);
  ASSERT_EQ(pose->parts.size(), 4u);
  // Four sheets in the plane `x = 2`: two parts end there, two begin there.
  EXPECT_EQ(pose->parts[0].shape.BoundingBox().max.x, 2.0);
  EXPECT_EQ(pose->parts[1].shape.BoundingBox().max.x, 2.0);
  EXPECT_EQ(pose->parts[2].shape.BoundingBox().min.x, 2.0);
  EXPECT_EQ(pose->parts[3].shape.BoundingBox().min.x, 2.0);
  // `(2,2,2)` is a corner of part 2; the other three are the foreign half.
  EXPECT_EQ(pose->parts[2].shape.BoundingBox().min, vec3(2.0, 2.0, 2.0));
  const Impl foreign = PartsOnly(*pose, {0, 1, 3});
  const vec3 corner(2.0, 2.0, 2.0);
  const vec3 u(2.0, 0.0, 0.0);
  EXPECT_FALSE(DirectionStaysOnASheet(foreign, corner, u))
      << "the direction leaves every foreign sheet, so the query is well posed";
  // TRUE foreign winding on each side. The directed query reads the first; the
  // operator's label carries the second; the pose resolves with the second.
  EXPECT_EQ(WindingAt(foreign, vec3(2.25, 2.0, 2.0)), 0);
  EXPECT_EQ(WindingAt(foreign, vec3(1.75, 2.0, 2.0)), 2);
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
}

// SCAFFOLD - runs ONE pose named by `B3_POSE`, across every committed family,
// so a temporary trace in the operator prints one pose.
TEST(Notch8, OnePose) {
  const char* want = getenv("B3_POSE");
  if (want == nullptr) GTEST_SKIP();
  const b3pose::Pose* pose = Find(want);
  ASSERT_NE(pose, nullptr) << want;
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  printf("%-22s truth=%.17g out=%.17g resolved=%d raise=[%s]\n", want,
         rec.truthVolume, rec.volume, rec.resolved ? 1 : 0,
         rec.raisedAt.c_str());
}

// SCAFFOLD - prints one pose's geometry so a dissection is measured rather than
// decoded from the family's index arithmetic.
TEST(Notch8, Probe) {
  const char* want = getenv("B3_PROBE");
  if (want == nullptr) GTEST_SKIP();
  const b3pose::Pose* pose = Find(want);
  ASSERT_NE(pose, nullptr);
  for (size_t i = 0; i < pose->parts.size(); ++i) {
    const manifold::Box b = pose->parts[i].shape.BoundingBox();
    printf("PART %zu box (%g,%g,%g)-(%g,%g,%g) vol=%.17g\n", i, b.min.x,
           b.min.y, b.min.z, b.max.x, b.max.y, b.max.z,
           pose->parts[i].shape.Volume());
  }
  const Impl in = b3pose::PoseInput(*pose);
  printf("VERTS %zu TRIS %zu\n", in.NumVert(), in.NumTri());
  for (size_t v = 0; v < in.NumVert(); ++v)
    printf("V %zu (%g,%g,%g)\n", v, in.vertPos_[v].x, in.vertPos_[v].y,
           in.vertPos_[v].z);
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const vec3 a = in.vertPos_[in.halfedge_.Start(h)];
    if (a != vec3(2.0, 2.0, 2.0)) continue;
    const vec3 b = in.vertPos_[in.halfedge_.End(h)];
    const vec3 n = SourceNormal(in, static_cast<int>(h / 3));
    printf("H %zu v%d -> v%d u=(%g,%g,%g) tri=%zu n=(%g,%g,%g)\n", h,
           in.halfedge_.Start(h), in.halfedge_.End(h), b.x - a.x, b.y - a.y,
           b.z - a.z, h / 3, n.x, n.y, n.z);
  }
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3 n = SourceNormal(in, static_cast<int>(tri));
    if (la::dot(n, vec3(2.0, 2.0, 2.0) - p0) != 0.0) continue;
    printf("FACE %zu n=(%g,%g,%g)\n", tri, n.x, n.y, n.z);
  }
}
