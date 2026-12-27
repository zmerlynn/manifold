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
//
// CAN A GEOMETRIC CLAIM BE MADE BEFORE THE WINDING EXISTS? - the owner's
// question, asked of `BuildSheetIndex`'s `outward[k]` in `src/boolean3.cpp`.
//
// THE CLAIM UNDER TEST. `BuildSheetIndex` sums `dot(cross(b - a, c - a), a)`
// over a component's triangles about that component's own first vertex and
// publishes the SIGN as `outward[k]`. `LabelSides` reads it as
// `wMinus[seed] = outward ? 1 : 0` - the whole own-component half of the label
// at the component's lex-max vertex. The comment at the site calls it "a
// structural fact about the INPUT, not a metric claim and not a tolerance".
//
// THAT SUM IS SIX TIMES THE SIGNED VOLUME, WHICH IS `integral of w dV` - a
// WINDING-WEIGHTED quantity. Its sign is the orientation of the shell only when
// the surface is EMBEDDED. The value the consumer needs is LOCAL: which side of
// the sheet at the lex-max vertex is the point just above it on. For an
// IMMERSED component - one that crosses itself - a global integral over lobes
// of different winding cannot answer a local question, and the source comment
// already concedes this as a DECLARED GAP on the ground that "No such input is
// known here and none is in any measured family".
//
// THAT GROUND IS FALSE AT THIS TIP AND THESE TESTS ARE THE MEASUREMENT. The
// committed `PokedShell` fixture is an immersed component, it is a named gate,
// and its own test comment says its "label is off by a per-component `+1` at
// the seed" - the two comments contradict each other and nobody joined them.
//
// THE INSTRUMENT IS A `+Z` RAY COUNT IN EXACT BINARY64 ON DYADIC INPUT, test
// side. It calls none of the machinery under test, which is the point
// (section 9: a validator checks STRUCTURE and must not be able to fail the
// same way as its subject). `Impl::PointWinding` is deliberately NOT used - the
// contract at `LosesInputMaterial` in `src/boolean3.h` says in as many words
// that it "is not reliable" on a self-overlapping mesh, which is every input
// here.
//
// NOTHING HERE PROPOSES A REPAIR. Whether this label should exist at this point
// in the pipeline is an owner decision in flight; these tests are evidence.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "b3_ray_winding.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::vec3;
namespace la = linalg;

Manifold Wrap(const Impl& impl) {
  return Manifold::FromImpl(std::make_shared<Impl>(impl));
}

// THE WINDING NUMBER AT `p` BY AN EXACT `+Z` RAY COUNT - NOW SHARED.
//
// `RayCount` and `PlusZWinding` were defined here and are now in
// `b3_ray_winding.h`, unchanged, because a second dissection
// (`cru-claude-nowitness2`) asks the same question of a different shape and
// writing a second spelling of one oracle is the thing
// `reuse-is-the-default-prove-otherwise` forbids. The body moved character for
// character; every test below still grades exactly what it graded.
using b3ray::PlusZWinding;
using b3ray::RayCount;

// `BuildSheetIndex`'s own sum, spelled here so the test can read the quantity
// the SIGN of which becomes `outward[k]`. Single component only, which every
// fixture in this file is - so the reference vertex is vertex 0, exactly what
// `BuildSheetIndex` picks.
double SignedVolumeSum(const Impl& in) {
  double volume = 0.0;
  const vec3 origin = in.vertPos_[0];
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    const vec3 a = in.vertPos_[in.halfedge_.Start(3 * tri)] - origin;
    const vec3 b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)] - origin;
    const vec3 c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)] - origin;
    volume += la::dot(la::cross(b - a, c - a), a);
  }
  return volume;
}

// The seed `LabelSides` uses: lex-max by (z, then y, then x).
int LexMaxVertex(const Impl& in) {
  int best = 0;
  for (size_t v = 1; v < in.NumVert(); ++v) {
    const vec3& p = in.vertPos_[v];
    const vec3& q = in.vertPos_[best];
    if (p.z > q.z || (p.z == q.z && (p.y > q.y || (p.y == q.y && p.x > q.x))))
      best = static_cast<int>(v);
  }
  return best;
}

// THE LOCAL ORIENTATION AT A LEX-MAX VERTEX, which is the question the sign of
// the signed volume is standing in for. Every face of the star lies at or below
// `v`, so the point just above `v` is on that face's plus side exactly when the
// face's `n_z` is positive. Returns +1 if every star face agrees on plus, -1 if
// every one agrees on minus, and 0 otherwise.
//
// IT IS SOUND WHERE IT ANSWERS AND INCOMPLETE WHERE IT DOES NOT, and that is
// stated because the difference is the whole honesty of the thing. A `+1` or
// `-1` is a certificate. A `0` means only that THIS CHEAP TEST cannot tell -
// it is NOT a proof that the winding outside the vertex is not one number.
// `TheStarRuleIsReadOutOnTheCorpusModelsThatCarryCavities` below measures how
// often the abstention actually happens, and the answer is not "rarely".
int StarFacingAbove(const Impl& in, int v) {
  int sign = 0;
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    bool touches = false;
    for (const int k : {0, 1, 2})
      if (in.halfedge_.Start(3 * tri + k) == v) touches = true;
    if (!touches) continue;
    const vec3 a = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3 b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
    const vec3 c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
    const double nz = la::cross(b - a, c - a).z;
    if (nz == 0.0) continue;
    const int s = nz > 0.0 ? 1 : -1;
    if (sign == 0)
      sign = s;
    else if (sign != s)
      return 0;
  }
  return sign;
}

// `BuildSheetIndex`'s own component labelling - union-find over FORWARD
// halfedges - so a per-component readout is keyed the same way the label is.
std::vector<int> Components(const Impl& in, int& numComponent) {
  std::vector<int> parent(in.NumVert());
  for (size_t v = 0; v < in.NumVert(); ++v) parent[v] = static_cast<int>(v);
  const auto find = [&](int x) {
    while (parent[x] != x) x = parent[x] = parent[parent[x]];
    return x;
  };
  for (size_t e = 0; e < in.halfedge_.size(); ++e)
    if (in.halfedge_.IsForward(e)) {
      const int a = find(in.halfedge_.Start(e));
      const int b = find(in.halfedge_.End(e));
      if (a != b) parent[a] = b;
    }
  std::vector<int> comp(in.NumVert(), -1);
  numComponent = 0;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    const int root = find(static_cast<int>(v));
    if (comp[root] < 0) comp[root] = numComponent++;
    comp[v] = comp[root];
  }
  return comp;
}

// The star-facing rule at ONE component's lex-max vertex, restricted to that
// component's own faces. +1 / -1 when every star face agrees, 0 when they do
// not - which is the third state, not a defaulted answer.
int StarFacingInComponent(const Impl& in, const std::vector<int>& comp, int k,
                          int& seedOut, int* graded = nullptr) {
  int seed = -1;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    if (comp[v] != k) continue;
    if (seed < 0) {
      seed = static_cast<int>(v);
      continue;
    }
    const vec3& p = in.vertPos_[v];
    const vec3& q = in.vertPos_[seed];
    if (p.z > q.z || (p.z == q.z && (p.y > q.y || (p.y == q.y && p.x > q.x))))
      seed = static_cast<int>(v);
  }
  seedOut = seed;
  int sign = 0;
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    bool touches = false;
    for (const int j : {0, 1, 2})
      if (in.halfedge_.Start(3 * tri + j) == seed) touches = true;
    if (!touches) continue;
    const vec3 a = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3 b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
    const vec3 c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
    const double nz = la::cross(b - a, c - a).z;
    if (nz == 0.0) continue;
    if (graded != nullptr) ++*graded;
    const int s = nz > 0.0 ? 1 : -1;
    if (sign == 0)
      sign = s;
    else if (sign != s)
      sign = 2;  // marked mixed; keep counting so `graded` is complete
  }
  return sign == 2 ? 0 : sign;
}

Impl ReadModel(const char* model) {
  std::filesystem::path path(__FILE__);
  path = path.parent_path() / "models" / model;
  std::ifstream stream(path);
  if (!stream.is_open()) {
    ADD_FAILURE() << "could not open " << path;
    return {};
  }
  return Impl(manifold::ReadOBJ(stream));
}

// `LabelSides`' SPANNING-TREE LABEL - NOT the label `RemoveOverlaps3D`
// publishes, and on this file's fixture the difference is nearly total.
// `cru-claude-stepfive`, 2026-09-07.
//
// `faceWMinus` null skips `LabelSides` step 5, which overwrites the
// spanning-tree integral with a per-face measurement. Measured on
// `poke.z.through`, the committed fixture
// `TheCommittedImmersedShellDisagreesWithItsOwnSeedSign` grades: of its 26
// vertices step 5 writes 25 and MOVES ALL 25.
//
// *** THE TEST IS RIGHT TODAY BECAUSE OF WHICH VERTEX IT NAMES, NOT BECAUSE
// THIS HELPER IS THE OPERATOR. *** It reads `wMinus[seed]` and the seed is the
// APEX, `v14 = (5,3,8.5)` - the ONE vertex of the 26 that step 5 leaves alone,
// because the apex is where the shell pokes through itself so every face of its
// star is cut. Passing `&faceW` here changes not one printed number and not one
// verdict in this binary, measured. A future assertion on any OTHER vertex of
// this fixture would be reading a label the operator does not publish.
//
// It is not repaired to the operator's spelling: `coincidentRep` comes from
// `CoincidentSheetGroups`, file-local to `boolean_result.cpp`. (A second
// argument, `sameFacingCover`, is since deleted.)
manifold::TwoSidedWinding Sides(const Impl& in) {
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  return manifold::LabelSides(
      in, selfX, manifold::WindingStepAlongSourceEdge(in, selfX).net);
}

// The poked shell at an arbitrary apex height, reusing the committed generator.
// `PokedShellCase(0, true)` is exactly `PokeAtHeight(8.5)`.
Manifold PokeAtHeight(double h) {
  return b3pose::PokedShell(vec3{4, 4, 0}, vec3{5, 3, h});
}

Impl PokeInput(double h, const std::string& name) {
  return b3pose::PoseInput(b3pose::Pose{name, {{PokeAtHeight(h), false}}});
}

// The two points that decide which side of the apex's sheet is the minus side.
// `wMinus = wPlus + 1` always, so measuring the winding in BOTH local regions
// names them: the region reading `k` beside a region reading `k - 1` is the
// minus side. No reasoning about caps is needed.
//
// `apex + (0,0,1)` is above everything, so its winding is zero by the same
// extremality the source comment's own argument uses. The second point walks
// 1/32 of the way from the apex toward the link's centroid `(4,4,0)`, so it is
// strictly inside the cone and (for `h > 8 * 32/31`) strictly above the cube's
// top face, where the only material is the poked-out part of the pyramid.
vec3 AboveApex(double h) { return vec3{5, 3, h + 1}; }
vec3 InsideConeNearApex(double h) {
  const vec3 apex{5, 3, h};
  const vec3 centroid{4, 4, 0};
  return apex + (centroid - apex) / 32.0;
}

struct Reading {
  double h = 0.0;
  double signedVolume = 0.0;
  int seed = -1;
  int codeSaysWMinus = 0;
  int truthWMinus = 0;
  int starFacing = 0;
  int wAbove = 0;
  int wInsideCone = 0;
};

Reading Measure(double h, const std::string& name) {
  Reading r;
  r.h = h;
  const Impl in = PokeInput(h, name);
  EXPECT_EQ(in.NumTri(), 48u) << name;
  EXPECT_EQ(Wrap(in).Decompose().size(), 1u)
      << name << ": the fixture must be ONE component.";
  EXPECT_FALSE(manifold::SelfIntersect12(in).p1q2.empty())
      << name << ": the shell must cross itself, or it is not immersed.";

  r.signedVolume = SignedVolumeSum(in);
  r.seed = LexMaxVertex(in);
  const vec3 seedPos = in.vertPos_[r.seed];
  EXPECT_EQ(seedPos.z, h) << name << ": the apex must be the lex-max vertex.";

  r.starFacing = StarFacingAbove(in, r.seed);

  const RayCount above = PlusZWinding(in, AboveApex(h));
  const RayCount cone = PlusZWinding(in, InsideConeNearApex(h));
  EXPECT_FALSE(above.degenerate) << name << ": above-apex ray is ill posed.";
  EXPECT_FALSE(cone.degenerate) << name << ": in-cone ray is ill posed.";
  r.wAbove = above.w;
  r.wInsideCone = cone.w;
  // The two local regions differ by exactly one, and the HIGHER one is the
  // minus side. That is the definition, not a fitted rule.
  EXPECT_EQ(r.wAbove - r.wInsideCone, 1)
      << name << ": the two sides of the apex must differ by one.";
  r.truthWMinus = std::max(r.wAbove, r.wInsideCone);

  r.codeSaysWMinus = Sides(in).wMinus[r.seed];
  printf(
      "  h=%-6g signedVolume=%-8g seed=(%g,%g,%g) starFacing=%+d  "
      "w(above)=%+d w(cone)=%+d  truth wMinus=%d  code wMinus=%d  %s\n",
      h, r.signedVolume, seedPos.x, seedPos.y, seedPos.z, r.starFacing,
      r.wAbove, r.wInsideCone, r.truthWMinus, r.codeSaysWMinus,
      r.truthWMinus == r.codeSaysWMinus ? "agree" : "*** DISAGREE ***");
  return r;
}
}  // namespace

// THE INSTRUMENT FIRES, AND IT CAN DISAGREE. Before any zero or any claim about
// the poked shell is worth reading, the ray count has to be shown right on
// shapes whose winding is not in question, and shown able to report something
// other than what the hypothesis wants.
TEST(PreWinding, TheRayWindingInstrumentIsRightWhereTheAnswerIsNotInQuestion) {
  const Impl cube = b3pose::PoseInput(
      b3pose::Pose{"one.cube", {{b3pose::ExactGridCube(1, 4.0), false}}});
  const RayCount inside = PlusZWinding(cube, vec3{1, 2, 3});
  const RayCount outside = PlusZWinding(cube, vec3{1, 2, 11});
  const RayCount below = PlusZWinding(cube, vec3{1, 2, -3});
  EXPECT_FALSE(inside.degenerate);
  EXPECT_FALSE(outside.degenerate);
  EXPECT_FALSE(below.degenerate);
  EXPECT_EQ(inside.w, 1) << "inside a plain outward cube the winding is 1.";
  EXPECT_EQ(outside.w, 0) << "above it the winding is 0.";
  EXPECT_EQ(below.w, 0) << "below it too - the ray crosses both caps and the "
                           "two signs cancel.";
  EXPECT_EQ(inside.crossings, 1);
  EXPECT_EQ(below.crossings, 2)
      << "and it is not zero by not looking: two crossings, cancelling.";

  // It refuses rather than guessing. A query on a corner of the cube is not a
  // well posed ray count and must say so.
  EXPECT_TRUE(PlusZWinding(cube, vec3{0, 0, 0}).degenerate)
      << "a query exactly at a vertex must be reported ill posed.";

  // And the seed reading agrees with the code on a shape where nothing is in
  // dispute, so a later disagreement is about the geometry and not the harness.
  const int seed = LexMaxVertex(cube);
  EXPECT_EQ(StarFacingAbove(cube, seed), +1)
      << "a plain outward cube faces up at its top corner.";
  EXPECT_EQ(Sides(cube).wMinus[seed], 1);
  EXPECT_GT(SignedVolumeSum(cube), 0.0);
}

// THE COMMITTED IMMERSED SHELL. `poke.z.through` is the fixture the named gate
// `ASelfIntersectingShellAnswersDifferentlyInEachFrame` grades, and its apex is
// the component's lex-max vertex. The source comment's "no such input is known
// here" is measured against this.
TEST(PreWinding, TheCommittedImmersedShellDisagreesWithItsOwnSeedSign) {
  printf("poke.z.through, the committed fixture:\n");
  const Reading r = Measure(8.5, "poke.z.through");

  EXPECT_EQ(r.signedVolume, 6.0 * 376.0)
      << "six times the signed volume 512 - 16 * 8.5 = 376.";
  EXPECT_GT(r.signedVolume, 0.0) << "so `outward` is 1 and the seed gets 1.";
  EXPECT_EQ(r.starFacing, -1)
      << "every face of the apex's star faces DOWN - the cone's normals point "
         "into the cone, because these are the old bottom face's triangles.";
  EXPECT_EQ(r.wInsideCone, -1)
      << "the poked-out part of the pyramid carries winding -1.";
  EXPECT_EQ(r.wAbove, 0);
  EXPECT_EQ(r.truthWMinus, 0);

  // *** THIS IS THE FINDING. The two must be equal and they are not. ***
  EXPECT_EQ(r.codeSaysWMinus, r.truthWMinus)
      << "THE DECLARED GAP AT `BuildSheetIndex` IS FIRING ON A COMMITTED "
         "FIXTURE. The component's signed volume is positive, so `outward` is "
         "1, while the sheet at its lex-max vertex faces the other way and the "
         "true `wMinus` there is 0. A global winding-weighted integral cannot "
         "answer a local orientation question.";
}

// THE SAME SOLID IN THE OTHER TWO FRAMES IS THE CONTROL, and it is a control
// nothing else in the tree supplies: one proper rotation apart, so any
// difference is about where the immersed lobe sits and not about three
// different shapes.
TEST(PreWinding, TheOtherTwoFramesOfTheSameSolidPutTheApexOffTheTop) {
  for (const int turns : {1, 2}) {
    const b3pose::PokedShellArm arm = b3pose::PokedShellCase(turns, true);
    const Impl in =
        b3pose::PoseInput(b3pose::Pose{arm.name, {{arm.shell, false}}});
    ASSERT_EQ(Wrap(in).Decompose().size(), 1u) << arm.name;
    ASSERT_FALSE(manifold::SelfIntersect12(in).p1q2.empty()) << arm.name;

    const int seed = LexMaxVertex(in);
    const vec3 p = in.vertPos_[seed];
    printf("  %s seed=(%g,%g,%g) starFacing=%+d signedVolume=%g\n",
           arm.name.c_str(), p.x, p.y, p.z, StarFacingAbove(in, seed),
           SignedVolumeSum(in));
    EXPECT_EQ(p.z, 8.0) << arm.name
                        << ": the apex pokes sideways, so the lex-max vertex "
                           "is a plain cube corner.";
    EXPECT_EQ(StarFacingAbove(in, seed), +1) << arm.name;
    EXPECT_GT(SignedVolumeSum(in), 0.0) << arm.name;
    EXPECT_EQ(Sides(in).wMinus[seed], 1)
        << arm.name
        << ": with the seed on an ordinary outward corner the sign is right, "
           "which is why only the z frame fails.";
  }
}

// THE SEPARATING SHAPE, AND IT IS ONE PARAMETER OF THE COMMITTED GENERATOR.
// The component's signed volume is `512 - 16h` and changes sign at `h = 32`.
// NOTHING LOCAL TO THE APEX CHANGES WITH `h` - it is the same cone tip with the
// same facing at every height. So the label at the seed is decided by a volume
// comparison 32 units away from the vertex it is about.
TEST(PreWinding, TheSeedLabelFlipsOnAVolumeThresholdFarFromTheVertexItIsAbout) {
  printf("apex height sweep - signed volume is 512 - 16h, sign flips at 32:\n");
  int wrong = 0;
  int right = 0;
  for (const double h : {8.5, 16.0, 24.0, 31.0, 32.0, 33.0, 40.0}) {
    const Reading r = Measure(h, "poke.h" + std::to_string(h));
    EXPECT_EQ(r.signedVolume, 6.0 * (512.0 - 16.0 * h))
        << "h=" << h << ": the sum is six times 512 - 16h.";
    // The local truth is the same at every height - that is the whole point.
    EXPECT_EQ(r.starFacing, -1) << "h=" << h;
    EXPECT_EQ(r.truthWMinus, 0) << "h=" << h;
    EXPECT_EQ(r.wInsideCone, -1) << "h=" << h;
    (r.codeSaysWMinus == r.truthWMinus ? right : wrong)++;
  }
  printf("  code agrees with the truth on %d heights, disagrees on %d\n", right,
         wrong);

  // NOTHING HERE PINS THE NUMBER OF DISAGREEMENTS, and that is deliberate. The
  // named gate `ASelfIntersectingShellAnswersDifferentlyInEachFrame` pins
  // `EXPECT_EQ(resolved, false)` on this very shape, so it reads GREEN while
  // the defect is live and it has done for weeks - which is a large part of why
  // the `BuildSheetIndex` comment could still say no such input is known. A
  // second pin of today's wrong state would repeat that. The disagreement is
  // asserted ONCE, as a red, in
  // `TheCommittedImmersedShellDisagreesWithItsOwnSeedSign`.
  //
  // What IS asserted here is anti-vacuity in the direction that survives a
  // repair: the harness must be capable of AGREEING with the code, or a
  // disagreement everywhere would be evidence about the harness rather than
  // about the label.
  EXPECT_GT(right, 0)
      << "the sweep must contain a height where the code and the truth agree, "
         "or it is not a separator - it is a broken instrument.";
}

// THE ZERO ARM, AND ITS STATED PREMISE IS FALSE FOR AN IMMERSED COMPONENT.
// `ZERO IS OUTWARD` is justified in the source as "a component enclosing no
// volume encloses nothing to be inside of, its own contribution to the winding
// is the same on both sides". At `h = 32` the two lobes cancel exactly: the
// signed volume is exactly 0.0 in binary64 - every term is a small integer -
// and the component still encloses a solid of volume 512 - 16*32*(something
// under one), which is nowhere near nothing.
TEST(PreWinding, AZeroSignedVolumeComponentCanStillEncloseMaterial) {
  const Impl in = PokeInput(32.0, "poke.h32");
  const double sum = SignedVolumeSum(in);
  const int seed = LexMaxVertex(in);
  printf("  poke.h32: signedVolume=%g (exactly zero: %s)\n", sum,
         sum == 0.0 ? "yes" : "no");
  EXPECT_EQ(sum, 0.0)
      << "the -1 lobe cancels the +1 lobe exactly, in binary64, with no "
         "rounding involved - every term is a small integer.";
  // The zero arm is `volume >= 0.0`, so this component takes it. Printed rather
  // than pinned - a pin here would turn red on the day the label is repaired,
  // for the wrong reason.
  printf("  poke.h32: the zero arm gives the seed wMinus = %d\n",
         Sides(in).wMinus[seed]);
  EXPECT_EQ(StarFacingAbove(in, seed), -1)
      << "while the sheet at the seed faces down - a fact about the input, "
         "true whatever the label does.";

  // AND IT ENCLOSES PLENTY. The `{w >= 1}` solid is the cube minus the part of
  // the pyramid inside it, which is most of the cube.
  const Manifold truth = b3pose::ExactGridCube(1, 4.0) -
                         Manifold::Hull(std::vector<vec3>{{0, 0, 0},
                                                          {4, 0, 0},
                                                          {8, 4, 0},
                                                          {8, 8, 0},
                                                          {4, 8, 0},
                                                          {0, 4, 0},
                                                          {5, 3, 32}});
  printf("  poke.h32 truth solid volume = %.17g\n", truth.Volume());
  EXPECT_EQ(truth.Volume(), 216.0)
      << "a component whose signed volume is exactly zero, enclosing a solid "
         "of 216 cubic units - 42% of the cube it started as. The zero arm's "
         "premise - 'a component enclosing no volume encloses nothing to be "
         "inside of' - is a statement about an EMBEDDED shell and is false "
         "here. `integral of w dV` being zero is cancellation between lobes, "
         "not emptiness.";
}

// WHAT THE OPERATOR DOES WITH IT, recorded rather than pinned green. These
// shapes are witnesses; per the brief there is standing owner approval to
// commit poses nothing can clear yet, and nothing here is tuned to pass.
TEST(PreWinding, WhatTheOperatorPublishesOnTheseShapesIsRecorded) {
  for (const double h : {8.5, 16.0, 32.0, 33.0, 40.0}) {
    const std::string name = "poke.h" + std::to_string(h);
    const Impl in = PokeInput(h, name);
    const Manifold truth = b3pose::ExactGridCube(1, 4.0) -
                           Manifold::Hull(std::vector<vec3>{{0, 0, 0},
                                                            {4, 0, 0},
                                                            {8, 4, 0},
                                                            {8, 8, 0},
                                                            {4, 8, 0},
                                                            {0, 4, 0},
                                                            {5, 3, h}});
    bool resolved = false;
    Impl out;
    const std::string raised = b3pose::RunCatchingAssertion(
        [&] { out = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });
    // NOTE: `RunCatchingAssertion` leaves `out` DEFAULT CONSTRUCTED when the
    // lambda throws, so a `tri=0` row below is the harness and NOT the operator
    // publishing an empty mesh. Only a row with an empty `raised` is a
    // published solid.
    const Manifold got = Wrap(out);
    printf("  h=%-6g resolved=%d tri=%-4zu volume=%-20.17g truth=%-20.17g %s\n",
           h, static_cast<int>(resolved), static_cast<size_t>(out.NumTri()),
           got.Volume(), truth.Volume(), raised.empty() ? "" : "RAISED");
    if (raised.empty())
      printf("       sym=%.17g\n",
             b3pose::SymmetricDifferenceVolume(got, truth));
    else
      printf("       raised: %s\n", raised.c_str());
  }
  SUCCEED() << "readout only - nothing here is pinned.";
}

// GRADING MY OWN ANSWER AGAINST THE CASE THAT REFUTED THE LAST ONE.
//
// The candidate previously tried for this label was "the sign of the seed
// star's PROJECTED AREA", held REFUTED at
// `.claude/lane-reports/cru-poked-shell-star-REFUTED.patch`. Its recorded cause
// is that it "DROPS THE WHOLE SOLID of `Havocglass8_left_degenerate.obj`, whose
// lex-max vertex sits on a top ridge whose star projects with the other sign".
//
// A SUM OVER THE STAR AND AN ALL-AGREE TEST OVER THE STAR ARE NOT THE SAME
// RULE, and the difference is exactly a ridge: a sum can come out negative
// while the individual faces disagree, which is the case where the winding
// outside the vertex is not one number at all and no single answer is right.
// This readout asks which of those the corpus models actually are. It pins
// nothing about the repair - the repair is not this lane's - it only refuses to
// let me propose a rule without looking at the input that killed the last one.
TEST(PreWinding, TheStarRuleIsReadOutOnTheCorpusModelsThatCarryCavities) {
  for (const char* model :
       {"Havocglass8_left_degenerate.obj", "Cray_left.obj"}) {
    const Impl in = ReadModel(model);
    if (in.NumTri() == 0) continue;
    int numComponent = 0;
    const std::vector<int> comp = Components(in, numComponent);
    std::vector<double> volume(numComponent, 0.0);
    std::vector<int> reference(numComponent, -1);
    for (size_t v = 0; v < in.NumVert(); ++v)
      if (reference[comp[v]] < 0) reference[comp[v]] = static_cast<int>(v);
    for (size_t tri = 0; tri < in.NumTri(); ++tri) {
      const int corner = in.halfedge_.Start(3 * tri);
      const int k = comp[corner];
      const vec3 origin = in.vertPos_[reference[k]];
      const vec3 a = in.vertPos_[corner] - origin;
      const vec3 b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)] - origin;
      const vec3 c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)] - origin;
      volume[k] += la::dot(la::cross(b - a, c - a), a);
    }
    printf("%s: %d components, %zu tri\n", model, numComponent,
           static_cast<size_t>(in.NumTri()));
    for (int k = 0; k < numComponent; ++k) {
      int seed = -1;
      int graded = 0;
      const int facing = StarFacingInComponent(in, comp, k, seed, &graded);
      const vec3 p = in.vertPos_[seed];
      printf(
          "   component %d: sum=%-14.6g volumeSign=%s  starFacing=%-2d"
          " gradedStarFaces=%-3d (%s)  seed=(%.6g,%.6g,%.6g)\n",
          k, volume[k], volume[k] >= 0.0 ? "outward" : "cavity ", facing,
          graded,
          facing != 0 ? (facing > 0 ? "up   - agrees with outward"
                                    : "down - agrees with cavity")
          : graded == 0
              ? "NO ORIENTATION AT ALL - every star face has zero projected "
                "area, so there is nothing to read"
              : "ABSTAINS - the star's faces disagree. NOT a proof that the "
                "question is ill posed, only that this cheap test cannot tell",
          p.x, p.y, p.z);
    }
  }
  SUCCEED() << "readout only - nothing here is pinned and no rule is proposed.";
}
