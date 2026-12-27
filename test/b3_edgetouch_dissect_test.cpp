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

// A SOLID THAT TOUCHES ITSELF ALONG AN EDGE.
//
// THE INPUT. One closed mesh, one part: a slab `[0,2]^2 x [0,1]` with two
// columns standing on it, B `[0,1]^2 x [1,hb]` and C `[1,2]^2 x [1,hc]`. B and
// C meet only along `x = y = 1`, from `z = 1` to the shorter column's top, and
// `(1,1,1)` is ONE vertex at the foot of both columns' corner edges. The
// shorter column's top corner lies in the interior of the taller one's corner
// edge. It is a valid manifold with winding 0 or 1 everywhere, so the right
// answer is the input's own solid, and the contact stays an edge of it.
// Upstream's own union of `nest.plus.cross`' three boxes has this shape
// (`TruthSolid`, 46 triangles), which is how the second pass of
// `TheCoplanarContactFamilyHoldsItsBaseline` reached it. Upstream's booleans
// build a duplicated vertex for these smaller inputs, so they are built here
// face by face.
//
// WHAT WENT WRONG (the dissection is in
// `.claude/lane-reports/cru-claude-edgetouch-notebook.md`). Under the move the
// two corners move toward each other and overlap in a sliver that pinches to
// the shared vertex, and the crossings AT that vertex have no record - the
// move cannot separate a vertex from itself. Its one label is right for the
// slab's edges and wrong for both corner edges. Four consumers read that one
// label for those edges: `LabelSides`' spanning tree, the walk's seed, the
// copy count of an uncut edge, and the writer's endpoint copy; and step 6
// carried a slot debit the allocator does not have.
//
// HOW IT IS GRADED. Exactly and without a boolean: `b3_exact_cells.h` grades
// the output cell by cell against the INPUT's own winding. The RAW surface the
// operator hands to its cleanup is read through the same interposition
// `b3_precleanup_audit_test` uses, so the bar - valid without a repair pass -
// is graded too. The second pass runs the operator on its own answer.
//
// AT THE SHARED FOOT THE RAW SURFACE CARRIES TWO RECORDS, ONE PER FAN. The
// pass joins each column's wall to the other's across the contact, which
// makes the faces around the foot two cycles, and the producer gives each its
// own record at the same position (`CornerRecordsPerFan`) rather than leaving
// a pinched vertex for the cleanup to split
// (`TheRawSurfaceGivesEachFanAtTheFootItsOwnRecord`).
//
// A COLUMN TOP WHOSE TRIANGULATION HAS AN EDGE starting at the top of a
// contact that lies inside the other column's corner edge, in that edge's
// plane, leaves a tie inside one part that the one-mesh move cannot decide;
// the move's vertex order decides it (`ATopFannedFromAContactCornerResolves
// Exactly`). ONE INPUT NOT COVERED: two columns of EQUAL height, whose two
// corner edges coincide whole. It fails.
#include <dlfcn.h>

#include <algorithm>
#include <array>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_exact_cells.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec3;
using Impl = manifold::Manifold::Impl;
namespace la = manifold::la;

namespace {

// THE RAW SURFACE. This executable defines `Manifold::Impl::RemoveDegenerates`
// itself, which binds ahead of the library's copy (see
// `b3_precleanup_audit_test.cpp` for the mechanism and its checks). While
// `skip` is set it keeps only the tail's normal bookkeeping, so the operator
// returns the surface it built; otherwise it forwards to the library.
struct Hook {
  bool skip = false;
  int calls = 0;
  bool realFound = true;
};
Hook& TheHook() {
  static Hook hook;
  return hook;
}
using RealFn = void (*)(Impl*, int);

}  // namespace

namespace manifold {
void Manifold::Impl::RemoveDegenerates(int firstNewVert) {
  Hook& hook = TheHook();
  if (hook.skip) {
    ++hook.calls;
    CalculateVertNormals();
    return;
  }
  static RealFn real = reinterpret_cast<RealFn>(
      dlsym(RTLD_NEXT, "_ZN8manifold8Manifold4Impl17RemoveDegeneratesEi"));
  hook.realFound = real != nullptr;
  if (real != nullptr) real(this, firstNewVert);
}
}  // namespace manifold

namespace {

// A closed mesh built polygon by polygon, one vertex per position.
struct Soup {
  std::vector<vec3> v;
  std::vector<std::array<int, 3>> t;
  int Vert(const vec3& p) {
    for (size_t i = 0; i < v.size(); ++i)
      if (v[i] == p) return static_cast<int>(i);
    v.push_back(p);
    return static_cast<int>(v.size() - 1);
  }
  void Tri(vec3 a, vec3 b, vec3 c, const vec3& n) {
    if (la::dot(la::cross(b - a, c - a), n) < 0) std::swap(b, c);
    t.push_back({Vert(a), Vert(b), Vert(c)});
  }
  // A polygon fanned from its first point, which must see every other.
  void Fan(const std::vector<vec3>& p, const vec3& n) {
    for (size_t i = 1; i + 1 < p.size(); ++i) Tri(p[0], p[i], p[i + 1], n);
  }
  MeshGL64 Mesh() const {
    MeshGL64 m;
    m.numProp = 3;
    for (const vec3& p : v)
      for (int c = 0; c < 3; ++c) m.vertProperties.push_back(p[c]);
    for (const auto& tri : t)
      for (int c = 0; c < 3; ++c) m.triVerts.push_back(tri[c]);
    return m;
  }
};

// The input described in the header. Each column's top is fanned so that its
// diagonal does NOT pass through the contact corner `(1,1)` - unless
// `topFromContact`, which fans C's top from its corner `(1,1,hc)`. `w` is the
// slab's and C's far `x`, so C is `[1,w] x [1,2]`; at the default `w = 2` C's
// top is a unit square and its diagonal from `(1,1)` runs along `x = y`.
MeshGL64 SlabTwoColumns(double hb, double hc, bool topFromContact = false,
                        double w = 2) {
  Soup s;
  const vec3 X(1, 0, 0), Y(0, 1, 0), Z(0, 0, 1);
  s.Fan({{0, 0, 0}, {w, 0, 0}, {w, 2, 0}, {0, 2, 0}}, -Z);
  // x = 0 and y = 0: the slab's wall plus B's wall above it.
  s.Fan({{0, 0, 0}, {0, 2, 0}, {0, 2, 1}, {0, 1, 1}, {0, 1, hb}, {0, 0, hb}},
        -X);
  s.Fan({{0, 0, 0}, {w, 0, 0}, {w, 0, 1}, {1, 0, 1}, {1, 0, hb}, {0, 0, hb}},
        -Y);
  // x = w and y = 2: the slab's wall plus C's wall above it.
  s.Fan({{w, 2, 0}, {w, 0, 0}, {w, 0, 1}, {w, 1, 1}, {w, 1, hc}, {w, 2, hc}},
        X);
  s.Fan({{w, 2, 0}, {0, 2, 0}, {0, 2, 1}, {1, 2, 1}, {1, 2, hc}, {w, 2, hc}},
        Y);
  // The two tops.
  s.Fan({{1, 0, hb}, {1, 1, hb}, {0, 1, hb}, {0, 0, hb}}, Z);
  if (topFromContact)
    s.Fan({{1, 1, hc}, {w, 1, hc}, {w, 2, hc}, {1, 2, hc}}, Z);
  else
    s.Fan({{w, 1, hc}, {w, 2, hc}, {1, 2, hc}, {1, 1, hc}}, Z);
  // The slab's top: two rectangles meeting at (1,1,1).
  s.Fan({{1, 0, 1}, {w, 0, 1}, {w, 1, 1}, {1, 1, 1}}, Z);
  s.Fan({{0, 1, 1}, {1, 1, 1}, {1, 2, 1}, {0, 2, 1}}, Z);
  // B's two inner walls and C's two inner walls.
  s.Fan({{1, 0, 1}, {1, 1, 1}, {1, 1, hb}, {1, 0, hb}}, X);
  s.Fan({{0, 1, 1}, {1, 1, 1}, {1, 1, hb}, {0, 1, hb}}, Y);
  s.Fan({{1, 1, 1}, {1, 2, 1}, {1, 2, hc}, {1, 1, hc}}, -X);
  s.Fan({{1, 1, 1}, {w, 1, 1}, {w, 1, hc}, {1, 1, hc}}, -Y);
  return s.Mesh();
}

// THREE COLUMNS ON A WIDER SLAB `[0,3] x [0,2] x [0,1]`: B `[0,1]^2 x [1,hb]`,
// C `[1,2] x [1,2] x [1,hc]`, D `[2,3] x [0,1] x [1,hd]`. Two edge contacts, C
// against B along `x = y = 1` and C against D along `x = 2, y = 1`, with feet
// `(1,1,1)` and `(2,1,1)` joined by one slab-top edge. With `cornerFan` C's top
// is fanned from its corner `(1,1)`, so a diagonal of C's top runs to the
// top of the B contact; otherwise C's top and its `y = 1` wall carry a vertex
// at the midpoint `(1.5,1,hc)` and no top edge ends at a contact's top.
MeshGL64 SlabThreeColumns(double hb, double hc, double hd, bool cornerFan) {
  Soup s;
  const vec3 X(1, 0, 0), Y(0, 1, 0), Z(0, 0, 1);
  s.Fan({{0, 0, 0}, {3, 0, 0}, {3, 2, 0}, {0, 2, 0}}, -Z);
  s.Fan({{0, 0, 0}, {0, 2, 0}, {0, 2, 1}, {0, 1, 1}, {0, 1, hb}, {0, 0, hb}},
        -X);
  s.Fan({{3, 0, 0}, {3, 2, 0}, {3, 2, 1}, {3, 1, 1}, {3, 1, hd}, {3, 0, hd}},
        X);
  // y = 0: slab, B and D.
  s.Tri({0, 0, 0}, {1, 0, 1}, {0, 0, hb}, -Y);
  s.Tri({0, 0, hb}, {1, 0, 1}, {1, 0, hb}, -Y);
  s.Tri({0, 0, 0}, {1.5, 0, 1}, {1, 0, 1}, -Y);
  s.Tri({0, 0, 0}, {2, 0, 1}, {1.5, 0, 1}, -Y);
  s.Tri({0, 0, 0}, {3, 0, 0}, {2, 0, 1}, -Y);
  s.Tri({3, 0, 0}, {2, 0, hd}, {2, 0, 1}, -Y);
  s.Tri({3, 0, 0}, {3, 0, hd}, {2, 0, hd}, -Y);
  // y = 2: slab and C.
  s.Fan({{0, 2, 0}, {3, 2, 0}, {3, 2, 1}, {2, 2, 1}, {1, 2, 1}, {0, 2, 1}}, Y);
  s.Fan({{1, 2, 1}, {2, 2, 1}, {2, 2, hc}, {1, 2, hc}}, Y);
  // Tops.
  s.Fan({{1, 0, hb}, {1, 1, hb}, {0, 1, hb}, {0, 0, hb}}, Z);
  if (cornerFan) {
    s.Fan({{1, 1, hc}, {2, 1, hc}, {2, 2, hc}, {1, 2, hc}}, Z);
  } else {
    s.Tri({1, 1, hc}, {1.5, 1, hc}, {1, 2, hc}, Z);
    s.Tri({1.5, 1, hc}, {2, 1, hc}, {2, 2, hc}, Z);
    s.Tri({1.5, 1, hc}, {2, 2, hc}, {1, 2, hc}, Z);
  }
  s.Fan({{2, 0, hd}, {3, 0, hd}, {3, 1, hd}, {2, 1, hd}}, Z);
  // The slab's exposed top.
  s.Tri({1, 1, 1}, {1, 0, 1}, {1.5, 0, 1}, Z);
  s.Tri({2, 1, 1}, {1.5, 0, 1}, {2, 0, 1}, Z);
  s.Tri({1, 1, 1}, {1.5, 0, 1}, {2, 1, 1}, Z);
  s.Fan({{0, 1, 1}, {1, 1, 1}, {1, 2, 1}, {0, 2, 1}}, Z);
  s.Fan({{3, 1, 1}, {3, 2, 1}, {2, 2, 1}, {2, 1, 1}}, Z);
  // B's inner walls.
  s.Fan({{1, 0, 1}, {1, 1, 1}, {1, 1, hb}, {1, 0, hb}}, X);
  s.Fan({{0, 1, 1}, {1, 1, 1}, {1, 1, hb}, {0, 1, hb}}, Y);
  // C's walls.
  s.Fan({{1, 1, 1}, {1, 2, 1}, {1, 2, hc}, {1, 1, hc}}, -X);
  if (cornerFan)
    s.Fan({{1, 1, 1}, {2, 1, 1}, {2, 1, hc}, {1, 1, hc}}, -Y);
  else
    s.Fan({{1, 1, 1}, {2, 1, 1}, {2, 1, hc}, {1.5, 1, hc}, {1, 1, hc}}, -Y);
  s.Fan({{2, 1, 1}, {2, 2, 1}, {2, 2, hc}, {2, 1, hc}}, X);
  // D's inner walls.
  s.Fan({{2, 0, 1}, {2, 1, 1}, {2, 1, hd}, {2, 0, hd}}, -X);
  s.Fan({{2, 1, 1}, {3, 1, 1}, {3, 1, hd}, {2, 1, hd}}, Y);
  return s.Mesh();
}

MeshGL64 MeshOf(const Impl& impl) {
  MeshGL64 m;
  m.numProp = 3;
  for (size_t v = 0; v < impl.NumVert(); ++v)
    for (int c = 0; c < 3; ++c) m.vertProperties.push_back(impl.vertPos_[v][c]);
  for (size_t t = 0; t < impl.NumTri(); ++t)
    for (int c = 0; c < 3; ++c)
      m.triVerts.push_back(impl.halfedge_.Start(3 * static_cast<int>(t) + c));
  return m;
}

// HOW MANY VERTICES HAVE MORE THAN ONE FAN - a pinched vertex, which is not a
// publishable output (owner ruling, 2026-08-21) and which neither `IsManifold`
// nor `Is2Manifold` reads (the second only rejects a duplicated edge). Each
// halfedge is visited once; a vertex whose outgoing halfedges do not form ONE
// cycle under `NextHalfedge(Pair(h))` has two fans or more.
int PinchedVertices(const Impl& impl) {
  const size_t numHalfedge = impl.halfedge_.size();
  std::vector<char> seen(numHalfedge, 0);
  std::vector<int> fans(impl.NumVert(), 0);
  for (size_t h = 0; h < numHalfedge; ++h) {
    if (seen[h]) continue;
    ++fans[impl.halfedge_.Start(static_cast<int>(h))];
    int cur = static_cast<int>(h);
    do {
      seen[cur] = 1;
      cur = manifold::NextHalfedge(impl.halfedge_.Pair(cur));
    } while (cur != static_cast<int>(h) && !seen[cur]);
  }
  return static_cast<int>(
      std::count_if(fans.begin(), fans.end(), [](int f) { return f > 1; }));
}

// The operator's RAW surface - the one it hands to its cleanup - on `in`.
Impl RawSurface(const Impl& in, bool* resolved) {
  Impl raw;
  TheHook().calls = 0;
  TheHook().skip = true;
  const std::string raise = b3pose::RunCatchingAssertion(
      [&] { raw = manifold::RemoveOverlaps3D(in, nullptr, resolved); });
  TheHook().skip = false;
  EXPECT_EQ(raise, "");
  EXPECT_EQ(TheHook().calls, 1) << "the cleanup hook did not run exactly once";
  return raw;
}

// THE BAR, on one input: resolved; the raw surface valid, carrying no pinched
// vertex and exactly the input's own solid; the published surface exactly the
// same and carrying no pinched vertex; and a second pass on the published
// surface finding nothing to do.
void ExpectTheBar(const MeshGL64& input, double volume) {
  const Impl in(input);
  ASSERT_EQ(in.status_, Manifold::Error::NoError);
  ASSERT_TRUE(in.IsManifold());
  ASSERT_EQ(PinchedVertices(in), 0);
  const b3exact::CellMesh inCells = b3exact::FromMeshGL(input);

  // THE RAW SURFACE, with the cleanup skipped.
  bool rawResolved = false;
  const Impl raw = RawSurface(in, &rawResolved);
  EXPECT_TRUE(rawResolved);
  EXPECT_TRUE(raw.IsManifold());
  EXPECT_TRUE(raw.Is2Manifold());
  EXPECT_EQ(PinchedVertices(raw), 0);
  EXPECT_EQ(raw.GetProperty(Impl::Property::Volume), volume);
  const b3exact::CellGrade rawGrade = b3exact::GradeAgainstInputWinding(
      inCells, b3exact::FromMeshGL(MeshOf(raw)));
  EXPECT_TRUE(rawGrade.Exact()) << rawGrade.Say();

  // THE PUBLISHED SURFACE.
  bool resolved = false;
  Impl published;
  const std::string raise = b3pose::RunCatchingAssertion(
      [&] { published = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });
  ASSERT_EQ(raise, "");
  ASSERT_TRUE(TheHook().realFound) << "the library's cleanup was not found";
  EXPECT_TRUE(resolved);
  EXPECT_TRUE(published.IsManifold());
  EXPECT_TRUE(published.Is2Manifold());
  EXPECT_EQ(PinchedVertices(published), 0);
  EXPECT_EQ(published.GetProperty(Impl::Property::Volume), volume);
  const b3exact::CellGrade grade = b3exact::GradeAgainstInputWinding(
      inCells, b3exact::FromMeshGL(MeshOf(published)));
  EXPECT_TRUE(grade.Exact()) << grade.Say();

  const b3pose::SecondPassReading second = b3pose::SecondPass(published);
  EXPECT_TRUE(second.FoundNothingToDo()) << second.Say();
}

// The input's own structure, which the tests below depend on: one vertex at
// the foot of both columns' corner edges, the shorter column's top corner on
// the taller one's corner edge, and no two vertices at one position.
void ExpectTheContactShape(const MeshGL64& input, double hb, double hc) {
  const Impl in(input);
  EXPECT_EQ(in.NumTri(), 34u);
  EXPECT_EQ(in.NumVert(), 19u);
  int foot = -1, top = -1, low = -1;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    for (size_t w = v + 1; w < in.NumVert(); ++w)
      EXPECT_NE(in.vertPos_[v], in.vertPos_[w]) << v << " " << w;
    if (in.vertPos_[v] == vec3(1, 1, 1)) foot = static_cast<int>(v);
    if (in.vertPos_[v] == vec3(1, 1, std::max(hb, hc)))
      top = static_cast<int>(v);
    if (in.vertPos_[v] == vec3(1, 1, std::min(hb, hc)))
      low = static_cast<int>(v);
  }
  ASSERT_GE(foot, 0);
  ASSERT_GE(top, 0);
  ASSERT_GE(low, 0);
  bool toTop = false, toLow = false;
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    if (in.halfedge_.Start(h) != foot) continue;
    toTop = toTop || in.halfedge_.End(h) == top;
    toLow = toLow || in.halfedge_.End(h) == low;
  }
  EXPECT_TRUE(toTop);
  EXPECT_TRUE(toLow);
}

}  // namespace

// THE WITNESS, B the taller column. 34 triangles, 3 crossing records, all at
// C's top corner `(1,1,2)`. Before the repair it raised
// `kFacePairSegmentParity`: B's corner-edge record was retained with the wrong
// sense.
TEST(EdgeTouch, TheTallerColumnBesideTheContactResolvesExactly) {
  const MeshGL64 input = SlabTwoColumns(3, 2);
  ExpectTheContactShape(input, 3, 2);
  ExpectTheBar(input, 7);
}

// THE SAME SOLID WITH THE COLUMNS' HEIGHTS SWAPPED. 34 triangles, 5 records.
// With every other part of the repair in, this one still raised
// `kFaceBagFillsExactly`: `LabelSides`' spanning tree reached B's top corner
// from the shared vertex across the unrecorded corner edge and labelled it 1,
// where the move buries it inside C. It is what grades the spanning tree's
// expansion order.
TEST(EdgeTouch, TheShorterColumnBesideTheContactResolvesExactly) {
  const MeshGL64 input = SlabTwoColumns(2, 3);
  ExpectTheContactShape(input, 2, 3);
  ExpectTheBar(input, 7);
}

// THE CONTROL THE BRIEF NAMED: upstream's own answer for `nest.plus.cross`
// (`TruthSolid`, 46 triangles, `(3,3,2)` one vertex at the foot of both corner
// edges), run through the operator as an input. It raised the same
// `kFacePairSegmentParity` as the second pass of
// `TheCoplanarContactFamilyHoldsItsBaseline`, which runs the operator on the
// join's exact answer for that pose.
TEST(EdgeTouch, UpstreamsOwnAnswerForTheContactPoseResolvesExactly) {
  for (const b3pose::Pose& pose : b3pose::CoplanarContactPoses()) {
    if (pose.name != "nest.plus.cross") continue;
    ExpectTheBar(b3pose::TruthSolid(pose).GetMeshGL64(), 65);
    return;
  }
  FAIL() << "nest.plus.cross is not in the contact family";
}

// ONE RECORD PER FAN AT THE SHARED FOOT, ON THE RAW SURFACE.
//
// The true solid's boundary at the shared foot is TWO cones - one around each
// empty quadrant between the columns - meeting along the contact. The input
// encodes it as ONE fan that crosses from one cone to the other at the two
// corner edges. The operator answers the moved configuration, where the
// corners overlap, by joining each column's wall to the other column's wall
// across the contact (owner ruling 2026-10-28: an edge contact joins across),
// so the faces around the foot form two cycles. A pinched vertex is not a
// publishable output (owner ruling 2026-08-21: the producer emits one record
// per fan, at the same position, and leaves nothing for the cleanup to
// split), and `CornerRecordsPerFan` gives each cycle one. With one record the
// raw surface carries ONE pinched vertex here on all three inputs, which the
// cleanup's `SplitPinchedVerts` would split. `ExpectTheBar` asserts no pinched
// raw vertex on every input; this test says where the two records are:
// exactly two raw vertices at the foot's position.
TEST(EdgeTouch, TheRawSurfaceGivesEachFanAtTheFootItsOwnRecord) {
  std::vector<std::pair<MeshGL64, vec3>> inputs = {
      {SlabTwoColumns(3, 2), vec3(1, 1, 1)},
      {SlabTwoColumns(2, 3), vec3(1, 1, 1)}};
  for (const b3pose::Pose& pose : b3pose::CoplanarContactPoses())
    if (pose.name == "nest.plus.cross")
      inputs.push_back({b3pose::TruthSolid(pose).GetMeshGL64(), vec3(3, 3, 2)});
  ASSERT_EQ(inputs.size(), 3u);
  for (const auto& [input, foot] : inputs) {
    const Impl in(input);
    bool resolved = false;
    const Impl raw = RawSurface(in, &resolved);
    ASSERT_TRUE(resolved);
    EXPECT_EQ(PinchedVertices(raw), 0);
    int atFoot = 0;
    for (size_t v = 0; v < raw.NumVert(); ++v)
      if (raw.vertPos_[v] == foot) ++atFoot;
    EXPECT_EQ(atFoot, 2);
  }
}

// TWO EDGE CONTACTS ON ONE SLAB, EACH COLUMN TOP SPLIT SO THAT NO TOP EDGE ENDS
// AT A CONTACT'S TOP: the three-column input with a vertex at the midpoint of
// C's `y = 1` top edge. 52 triangles; the two feet `(1,1,1)` and `(2,1,1)` are
// joined by one slab-top edge. Resolves exactly at every height order tried,
// which is the control for the known failure below.
TEST(EdgeTouch, ATopSplitAtItsMidpointBesideTwoContactsResolvesExactly) {
  for (const auto& h : std::vector<std::array<double, 3>>{
           {3, 2, 4}, {3, 2, 3}, {4, 2, 3}, {2, 3, 2}, {2, 3, 4}}) {
    SCOPED_TRACE(testing::Message()
                 << "heights " << h[0] << " " << h[1] << " " << h[2]);
    const MeshGL64 input = SlabThreeColumns(h[0], h[1], h[2], false);
    EXPECT_EQ(Impl(input).NumTri(), 52u);
    ExpectTheBar(input, 6 + (h[0] - 1) + (h[1] - 1) + (h[2] - 1));
  }
}

// A COLUMN TOP FANNED FROM THE TOP OF A CONTACT THAT LIES INSIDE THE OTHER
// COLUMN'S CORNER EDGE. The smallest input is the two-column witness with C's
// top fanned from `(1,1,2)` (34 triangles, B taller); the three-column input
// with C's top fanned from its corner `(1,1)` (50 triangles) is the same shape
// at heights (3,2,4), (3,2,3) and (4,2,3). All resolve exactly.
//
// WHAT DECIDES IT: A TIE INSIDE ONE PART THAT THE ONE-MESH MOVE LEAVES, AND
// THE MOVE'S VERTEX ORDER (`Moved::Self`, boolean3.cpp). C's top diagonal from
// `(1,1,hc)` to `(2,2,hc)` and B's corner edge both lie in the plane `x = y`,
// and they meet at C's top corner. Every vertex on them moves along a
// displacement that also lies in `x = y` (`(-1,-1,1)`, `(1,1,1)`, and the
// foot's vertex normal), so the moved edges still meet: `Shadow01`'s y test
// of B's corner vertices against the diagonal sees exactly equal moves. The
// two `Kernel12` calls that meet there (B's corner edge against C's top, C's
// diagonal against B's `y = 1` wall) compare those values in opposite roles.
// Without the vertex order each read its own edge as the upper side, giving two
// records from two configurations and one face-pair segment three ends
// (`kFacePairSegmentParity`). The vertex order decides each such tie by the
// lowest-ranked vertex whose weight in the comparison is nonzero, the same
// answer in either role, so both calls read one configuration. Switching off
// only `Shadow01`'s y test's third rung in a scratch build reds all four
// inputs again.
//
// WHY THE CONTROL RESOLVES. With C taller its diagonal is above B's top and
// meets no corner edge; with C's top split at a midpoint no top edge runs
// along `x = y`; and with C's top a rectangle (the test below) the diagonal
// from the contact corner leaves the plane `x = y`.
TEST(EdgeTouch, ATopFannedFromAContactCornerResolvesExactly) {
  const MeshGL64 control = SlabThreeColumns(2, 3, 4, true);
  ASSERT_EQ(Impl(control).NumTri(), 50u);
  {
    SCOPED_TRACE("control: C taller than B");
    ExpectTheBar(control, 12);
  }
  const MeshGL64 smallest = SlabTwoColumns(3, 2, true);
  ExpectTheContactShape(smallest, 3, 2);
  std::vector<std::pair<MeshGL64, double>> inputs = {{smallest, 7}};
  for (const auto& h :
       std::vector<std::array<double, 3>>{{3, 2, 4}, {3, 2, 3}, {4, 2, 3}})
    inputs.push_back({SlabThreeColumns(h[0], h[1], h[2], true),
                      6 + (h[0] - 1) + (h[1] - 1) + (h[2] - 1)});
  for (const auto& [input, volume] : inputs) {
    const Impl in(input);
    SCOPED_TRACE(testing::Message()
                 << in.NumTri() << " triangles, volume " << volume);
    ASSERT_TRUE(in.NumTri() == 34u || in.NumTri() == 50u);
    // THE PREMISE: an edge of C's top from the contact's top `(1,1,hc)` to
    // `(2,2,hc)`, in the plane `x = y` of B's corner edge.
    const double hc = 2;
    bool diagonal = false;
    for (size_t h = 0; h < in.halfedge_.size(); ++h)
      diagonal =
          diagonal || (in.vertPos_[in.halfedge_.Start(h)] == vec3(1, 1, hc) &&
                       in.vertPos_[in.halfedge_.End(h)] == vec3(2, 2, hc));
    EXPECT_TRUE(diagonal);
    ExpectTheBar(input, volume);
  }
}

// THE SAME INPUTS UNDER ANOTHER NUMBERING GIVE THE SAME SOLID, AND THE
// 34-TRIANGLE INPUT THE SAME RECORDS. The vertex order is each vertex's
// POSITION rank, so no vertex or face index reaches a tie it decides.
// `RenumberedInPlace` reverses the vertex indices and rotates every face's
// corners, renaming every vertex and halfedge (a `MeshGL64` round trip would
// hand the same numbering back: its ingest sorts by position).
//
// WHAT USED TO MOVE THE RECORDS, and it was not a missing key alone. B's
// corner edge `(1,1,1)-(1,1,3)` is ONE POINT in `Kernel11`'s `+z` chart before
// the move, and the move tilts it into a tiny segment lying exactly on the
// chart line of C's diagonal, so the two edges are collinear there. Upstream's
// `Intersect` then has no gap at either RL point and read the left one, whose
// order is the stored halfedge's: B's height at the crossing came out 3 at one
// numbering and 1 at the other. The vertex order puts that crossing at the
// partner of the lowest-ranked of the four ends, B's `(1,1,3)`, at both. With
// that rule switched off in a scratch build the records differ again and the
// solids still agree; with the order read off the vertex INDEX they differ too.
//
// THE 50-TRIANGLE INPUT'S RECORDS ARE NOT ASSERTED, and that is measured: they
// differ between the numberings by one record at C's foot `(2,1,1)`, where the
// slab's corner and C's corner are two vertices at ONE position. They share a
// rank, so the vertex order cannot separate them and the tie stays dead, as it
// does under the move alone. Both numberings still publish the input's solid.
TEST(EdgeTouch, ARenumberingOfTheFannedCornerGivesTheSameSolid) {
  for (const MeshGL64& input :
       {SlabTwoColumns(3, 2, true), SlabThreeColumns(3, 2, 4, true)}) {
    const Impl in(input);
    SCOPED_TRACE(testing::Message() << in.NumTri() << " triangles");
    ASSERT_EQ(in.NumProp(), 0);
    const Impl renum = b3pose::RenumberedInPlace(in);
    ASSERT_TRUE(renum.IsManifold());
    ASSERT_TRUE(renum.Is2Manifold());
    // THE NUMBERING DID CHANGE: some vertex index names another position.
    bool renamed = false;
    for (size_t v = 0; v < in.NumVert(); ++v)
      renamed = renamed || in.vertPos_[v] != renum.vertPos_[v];
    ASSERT_TRUE(renamed);
    const b3exact::CellMesh inCells = b3exact::FromMeshGL(input);
    double volume[2] = {0, 0};
    int i = 0;
    for (const Impl* numbering : {&in, &renum}) {
      bool resolved = false;
      Impl out;
      const std::string raise = b3pose::RunCatchingAssertion([&] {
        out = manifold::RemoveOverlaps3D(*numbering, nullptr, &resolved);
      });
      ASSERT_EQ(raise, "");
      EXPECT_TRUE(resolved);
      EXPECT_TRUE(out.IsManifold());
      EXPECT_EQ(PinchedVertices(out), 0);
      const b3exact::CellGrade grade = b3exact::GradeAgainstInputWinding(
          inCells, b3exact::FromMeshGL(MeshOf(out)));
      EXPECT_TRUE(grade.Exact()) << grade.Say();
      volume[i++] = out.GetProperty(Impl::Property::Volume);
    }
    EXPECT_EQ(volume[0], volume[1]);
    if (in.NumTri() == 34u)
      EXPECT_EQ(b3pose::SelfRecordsByPosition(in),
                b3pose::SelfRecordsByPosition(renum));
  }
}

// THE TWIN OF THE TEST ABOVE: the same two-column solid, C's top
// fanned from the same contact corner `(1,1,2)`, but C is `[1,w] x [1,2]` with
// `w` 3 and 2.5, so the diagonal runs to `(w,2,2)` and leaves the plane
// `x = y` of B's corner edge. Nothing else changes, and it resolves exactly
// whether or not the vertex order decides the move's ties, which is what places
// the test above on the tie in that plane.
TEST(EdgeTouch, ATopFannedFromAContactCornerOffTheCornerPlaneResolvesExactly) {
  for (const double w : {3.0, 2.5}) {
    SCOPED_TRACE(testing::Message() << "C's far x " << w);
    const MeshGL64 input = SlabTwoColumns(3, 2, true, w);
    const Impl in(input);
    EXPECT_EQ(in.NumTri(), 34u);
    bool diagonal = false;
    for (size_t h = 0; h < in.halfedge_.size(); ++h)
      diagonal =
          diagonal || (in.vertPos_[in.halfedge_.Start(h)] == vec3(1, 1, 2) &&
                       in.vertPos_[in.halfedge_.End(h)] == vec3(w, 2, 2));
    EXPECT_TRUE(diagonal);
    ExpectTheBar(input, 2 * w + 2 + (w - 1));
  }
}
