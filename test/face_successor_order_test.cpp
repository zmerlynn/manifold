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

// THE SUCCESSOR ORDER AT A REPEATED VERTEX.
//
// The witness here is not new: the target-shape attack lane built it and this
// file is where it becomes permanent. One output face, its boundary two unit
// squares meeting at a single shared vertex - closed and balanced, which is
// all `AssembleHalfedges` requires. The SAME EIGHT HALFEDGES in two storage
// orders gave two different meshes, silently, with assertions live: six
// triangles including two zero-length halfedges one way, four clean triangles
// the other.
//
// The cause is that `AssembleHalfedges` continues the walk with a lookup that
// returns whichever slot was filled first, so at a vertex a face meets twice
// the answer is decided by storage order. The two-operand boolean never meets
// that vertex - `expandP` perturbs coincident points apart - which is why the
// lookup was allowed to be a policy nobody had written down. A one-operand run
// meets it routinely and cannot perturb, so it needs a successor built from
// the geometry. Both policies live in src/shared.h.

#include <gtest/gtest.h>

#include <initializer_list>
#include <vector>

#include "../src/impl.h"
#include "../src/shared.h"

using namespace manifold;

namespace {

template <typename T>
Vec<T> MakeVec(std::initializer_list<T> xs) {
  Vec<T> v;
  for (const T& x : xs) v.push_back(x);
  return v;
}

/// One output face's worth of input to `Face2Tri`: the bag of boundary
/// halfedges, the per-face offsets into it, and the `outR` state the call
/// reads (positions, one face normal, epsilon).
struct OneFace {
  Manifold::Impl outR;
  Vec<int> faceEdge;
  Vec<Halfedge> bag;

  template <class Successor>
  void Triangulate() {
    Vec<TriRef> halfedgeRef;
    halfedgeRef.resize(bag.size());
    for (size_t i = 0; i < bag.size(); ++i) halfedgeRef[i] = {0, -1, 0, -1};
    outR.Face2Tri<Successor>(faceEdge, bag.cview(), halfedgeRef,
                             /*allowConvex=*/false, nullptr);
  }

  size_t NumZeroLengthHalfedges() const {
    size_t n = 0;
    for (size_t i = 0; i < outR.halfedge_.size(); ++i)
      if (outR.halfedge_.Start(i) == outR.halfedge_.End(i)) ++n;
    return n;
  }

  /// Everything the triangulation decided, in one comparable value.
  std::vector<int> Signature() const {
    std::vector<int> sig;
    for (size_t i = 0; i < outR.halfedge_.size(); ++i) {
      sig.push_back(outR.halfedge_.Start(i));
      sig.push_back(outR.halfedge_.End(i));
      sig.push_back(outR.halfedge_.Pair(i));
    }
    return sig;
  }
};

/// TWO UNIT SQUARES MEETING AT ONE VERTEX, as one face's boundary.
/// Sheet one is 6->3->4->5->6, sheet two is 6->0->1->2->6, and vertex 6 at the
/// origin is the shared corner. `sheetOneFirst` chooses which sheet's four
/// halfedges occupy the first four slots - the ONLY difference between the two
/// arms, and enough to change the mesh under upstream's policy.
OneFace TwoSheetsAtOneVertex(bool sheetOneFirst) {
  OneFace face;
  face.outR.vertPos_ = MakeVec<vec3>({{-1, 0, 0},
                                      {-1, -1, 0},
                                      {0, -1, 0},
                                      {1, 0, 0},
                                      {1, 1, 0},
                                      {0, 1, 0},
                                      {0, 0, 0}});
  face.outR.faceNormal_ = MakeVec<vec3>({{0, 0, 1}});
  face.outR.epsilon_ = 1e-9;
  face.faceEdge = MakeVec<int>({0, 8});
  const std::vector<Halfedge> sheetOne = {
      {6, 3, -1, -1}, {3, 4, -1, -1}, {4, 5, -1, -1}, {5, 6, -1, -1}};
  const std::vector<Halfedge> sheetTwo = {
      {6, 0, -1, -1}, {0, 1, -1, -1}, {1, 2, -1, -1}, {2, 6, -1, -1}};
  for (const Halfedge& he : sheetOneFirst ? sheetOne : sheetTwo)
    face.bag.push_back(he);
  for (const Halfedge& he : sheetOneFirst ? sheetTwo : sheetOne)
    face.bag.push_back(he);
  return face;
}

/// A single square, the case that has never been in doubt: no vertex is met
/// twice, so no policy has anything to decide.
OneFace OneSquare() {
  OneFace face;
  face.outR.vertPos_ =
      MakeVec<vec3>({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}});
  face.outR.faceNormal_ = MakeVec<vec3>({{0, 0, 1}});
  face.outR.epsilon_ = 1e-9;
  face.faceEdge = MakeVec<int>({0, 4});
  face.bag = MakeVec<Halfedge>(
      {{0, 1, -1, -1}, {1, 2, -1, -1}, {2, 3, -1, -1}, {3, 0, -1, -1}});
  return face;
}

/// AN UNBALANCED BAG - five halfedges in an open chain, so the walk reaches a
/// vertex nothing leaves and `lower_bound` returns `end()`.
/// `AssembleHalfedges` requires closed loops and both production callers are
/// supposed to deliver them; this is what the code does when one does not.
OneFace OpenChainOfFive() {
  OneFace face;
  // The five chain starts are a convex pentagon; the sixth vertex is only ever
  // an endVert, so its position does not enter the triangulation.
  face.outR.vertPos_ = MakeVec<vec3>({{0, 0, 0},
                                      {1, 0, 0},
                                      {1.5, 1, 0},
                                      {0.5, 1.7, 0},
                                      {-0.5, 1, 0},
                                      {2, 2, 0}});
  face.outR.faceNormal_ = MakeVec<vec3>({{0, 0, 1}});
  face.outR.epsilon_ = 1e-9;
  face.faceEdge = MakeVec<int>({0, 5});
  for (int i = 0; i < 5; ++i) face.bag.push_back({i, i + 1, -1, -1});
  return face;
}

/// THE OTHER SHAPE THE LOOKUP CAN FAIL IN, and the one that is not a memory
/// fault on its own: the walk reaches a vertex nothing leaves, but a LARGER
/// vertex index still has entries, so `lower_bound` hands back a live entry for
/// a DIFFERENT vertex. The unguarded arm took it, splicing an unrelated loop
/// into this one - and then ran off the end one step later anyway.
///
/// A square (verts 0..3, CCW, chain ending at vert 4) plus a triangular HOLE
/// (verts 5..7, CW). Correctly assembled these are two contours and the face is
/// a square with a hole; spliced they are one.
OneFace SquareChainPlusAHole() {
  OneFace face;
  face.outR.vertPos_ = MakeVec<vec3>({{0, 0, 0},
                                      {4, 0, 0},
                                      {4, 4, 0},
                                      {0, 4, 0},
                                      {2, 2, 0},
                                      {1, 1, 0},
                                      {1, 2, 0},
                                      {2, 1, 0}});
  face.outR.faceNormal_ = MakeVec<vec3>({{0, 0, 1}});
  face.outR.epsilon_ = 1e-9;
  face.faceEdge = MakeVec<int>({0, 7});
  face.bag = MakeVec<Halfedge>({{0, 1, -1, -1},
                                {1, 2, -1, -1},
                                {2, 3, -1, -1},
                                {3, 4, -1, -1},
                                {5, 6, -1, -1},
                                {6, 7, -1, -1},
                                {7, 5, -1, -1}});
  return face;
}

}  // namespace

// THE SECOND MEMORY-SAFETY BREAK from `cru-driver-attack`, in its narrowest
// form. In the SHIPPING build (`MANIFOLD_ASSERT` off) the rotational arm did
// `std::next`, `->second` and `erase` on the iterator `lower_bound` returned
// without checking it, and ASan reported "attempting free on address which was
// not malloc()-ed" out of `AssembleHalfedges`. The whole-mesh reproduction is
// `RemoveOverlaps3.TheRotationalWalkNeverStepsPastItsCandidates`; these are the
// direct ones, one per shape the lookup can fail in.
//
// What the walk does now: abandon the open chain as its own polygon and carry
// on. Five halfedges, one contour, three triangles - a possibly-wrong answer
// for a bag that was already wrong, rather than undefined behaviour.
TEST(FaceSuccessorOrder, RotationalWalkSurvivesAnOpenChain) {
  OneFace face = OpenChainOfFive();
  face.Triangulate<RotationalSuccessor>();
  EXPECT_EQ(face.outR.NumTri(), 3u);
  EXPECT_EQ(face.outR.halfedge_.size(), 9u);
}

// The same bag under UPSTREAM's policy, which reaches the same lookup through
// `find`. Its arm was never the one the attack broke - upstream's own callers
// keep it away from an unbalanced bag - but the guard that catches this lives
// in the shared walk, so it covers both policies and `Project` with them.
//
// TWO ARMS, because the two builds differ and both are true. Upstream states
// this precondition as a `DEBUG_ASSERT` and keeps it, so under MANIFOLD_ASSERT
// the bad bag is LOUD. In a default build that assert does not exist, and what
// used to happen there was a bad free; now it is the abandoned chain. The
// rotational arm has no such assert on purpose - it is the one-operand path and
// it must stay total.
TEST(FaceSuccessorOrder, TheDefaultPolicySurvivesTheSameUnbalancedBag) {
  OneFace face = OpenChainOfFive();
#if defined(MANIFOLD_ASSERT) && defined(MANIFOLD_DEBUG)
  EXPECT_THROW(face.Triangulate<FirstStoredSuccessor>(), topologyErr);
#else
  face.Triangulate<FirstStoredSuccessor>();
  EXPECT_EQ(face.outR.NumTri(), 3u);
  EXPECT_EQ(face.outR.halfedge_.size(), 9u);
#endif
}

// THE WRONG-KEY SHAPE. The chain is abandoned where it dies and the hole stays
// a separate contour, so the face is a square with a triangular hole: 7 loop
// halfedges triangulate into 7 triangles. The unguarded arm spliced the hole
// onto the chain and then bad-freed.
TEST(FaceSuccessorOrder, RotationalWalkDoesNotSpliceALaterVertexsLoop) {
  OneFace face = SquareChainPlusAHole();
  face.Triangulate<RotationalSuccessor>();
  EXPECT_EQ(face.outR.NumTri(), 7u);
  EXPECT_EQ(face.NumZeroLengthHalfedges(), 0u);
}

// THE DEFECT, as the attack found it. With sheet one stored first the walk
// arrives at the shared vertex from sheet two and leaves along sheet one: the
// two squares fuse into one 8-gon and the triangulator answers with six
// triangles, two of whose halfedges have start == end.
//
// ENFORCEMENT TIER, stated because it differs by build: `Face2Tri` now asserts
// this precondition on the bag it is handed (`OneOutgoingPerVertex`), so under
// MANIFOLD_ASSERT the splice is LOUD. `MANIFOLD_ASSERT` defaults to OFF, so
// the silent wrong answer below is still what a default build produces - which
// is exactly why the policy, and not the assert, is the fix.
TEST(FaceSuccessorOrder, UpstreamPolicySplicesTwoSheets) {
  OneFace face = TwoSheetsAtOneVertex(/*sheetOneFirst=*/true);
#if defined(MANIFOLD_ASSERT) && defined(MANIFOLD_DEBUG)
  EXPECT_THROW(face.Triangulate<FirstStoredSuccessor>(), topologyErr);
#else
  face.Triangulate<FirstStoredSuccessor>();
  EXPECT_EQ(face.outR.NumTri(), 6u);
  EXPECT_EQ(face.outR.halfedge_.size(), 18u);
  EXPECT_EQ(face.NumZeroLengthHalfedges(), 2u);
#endif
}

// ...and the same bag in the other storage order is fine, which is the whole
// point: the halfedges are a set, the answer is not a function of the set.
TEST(FaceSuccessorOrder, UpstreamPolicyIsCorrectInTheOtherStorageOrder) {
  OneFace face = TwoSheetsAtOneVertex(/*sheetOneFirst=*/false);
#if defined(MANIFOLD_ASSERT) && defined(MANIFOLD_DEBUG)
  EXPECT_THROW(face.Triangulate<FirstStoredSuccessor>(), topologyErr);
#else
  face.Triangulate<FirstStoredSuccessor>();
  EXPECT_EQ(face.outR.NumTri(), 4u);
  EXPECT_EQ(face.outR.halfedge_.size(), 12u);
  EXPECT_EQ(face.NumZeroLengthHalfedges(), 0u);
#endif
}

// THE FIX. The rotational successor takes the outgoing halfedge reached first
// sweeping clockwise from the arrival, so the walk stays on the sheet it came
// in on: two loops, four triangles, no zero-length halfedge, and the area of
// the two squares it was handed.
TEST(FaceSuccessorOrder, RotationalPolicySeparatesTwoSheets) {
  OneFace face = TwoSheetsAtOneVertex(/*sheetOneFirst=*/true);
  face.Triangulate<RotationalSuccessor>();
  EXPECT_EQ(face.outR.NumTri(), 4u);
  EXPECT_EQ(face.outR.halfedge_.size(), 12u);
  EXPECT_EQ(face.NumZeroLengthHalfedges(), 0u);
  EXPECT_DOUBLE_EQ(face.outR.GetProperty(Manifold::Impl::Property::SurfaceArea),
                   2.0);
}

// THE PROPERTY, which is what actually has to hold. Not "these two fixtures
// give 4 and 4" but "the answer is a function of the bag, not of the order it
// was stored in" - the invariant a per-fixture pair of counts only samples.
TEST(FaceSuccessorOrder, RotationalPolicyDoesNotDependOnStorageOrder) {
  OneFace sheetOneFirst = TwoSheetsAtOneVertex(true);
  OneFace sheetTwoFirst = TwoSheetsAtOneVertex(false);
  sheetOneFirst.Triangulate<RotationalSuccessor>();
  sheetTwoFirst.Triangulate<RotationalSuccessor>();
  EXPECT_EQ(sheetOneFirst.Signature(), sheetTwoFirst.Signature());
  EXPECT_EQ(sheetOneFirst.outR.NumTri(), 4u);
}

// The parameter changes nothing where there is nothing to decide. This is the
// shape of every face the two-operand boolean ever builds, and it is why the
// default can be upstream's policy without a byte moving.
TEST(FaceSuccessorOrder, ThePoliciesAgreeWhereNoVertexRepeats) {
  OneFace byDefault = OneSquare();
  OneFace rotational = OneSquare();
  byDefault.Triangulate<FirstStoredSuccessor>();
  rotational.Triangulate<RotationalSuccessor>();
  EXPECT_EQ(byDefault.outR.NumTri(), 2u);
  EXPECT_EQ(byDefault.Signature(), rotational.Signature());
}

// The relation the policy is built out of owes strict-weak-ordering
// properties, because a minimum taken with a comparator that is not one is
// undefined, not merely wrong. A fan of eight directions around the shared
// vertex, checked for irreflexivity, asymmetry and transitivity - properties
// of the relation, not a second derivation of the answer.
TEST(FaceSuccessorOrder, PrecedesIsAStrictTotalOrder) {
  Vec<vec3> vertPos = MakeVec<vec3>({{0, 0, 0},
                                     {1, 0, 0},
                                     {1, 1, 0},
                                     {0, 1, 0},
                                     {-1, 1, 0},
                                     {-1, 0, 0},
                                     {-1, -1, 0},
                                     {0, -1, 0},
                                     {1, -1, 0}});
  // Slot 0 arrives at vertex 0 from vertex 1; slots 1..8 leave vertex 0 for
  // each of the eight surrounding vertices, so every quarter of the sweep and
  // both collinear cases are present.
  std::vector<Halfedge> face = {{1, 0, -1, -1}};
  for (int v = 1; v <= 8; ++v) face.push_back({0, v, -1, -1});

  const RotationalSuccessor successor(GetAxisAlignedProjection({0, 0, 1}),
                                      vertPos.cview());
  const int n = static_cast<int>(face.size());
  for (int a = 1; a < n; ++a) {
    EXPECT_FALSE(successor.Precedes(a, a, 0, face.data()));
    for (int b = 1; b < n; ++b) {
      if (a == b) continue;
      EXPECT_NE(successor.Precedes(a, b, 0, face.data()),
                successor.Precedes(b, a, 0, face.data()));
      for (int c = 1; c < n; ++c) {
        if (successor.Precedes(a, b, 0, face.data()) &&
            successor.Precedes(b, c, 0, face.data())) {
          EXPECT_TRUE(successor.Precedes(a, c, 0, face.data()));
        }
      }
    }
  }
}

// A zero-length halfedge has no direction at all, so it cannot be placed in
// the sweep. It is taken LAST and ties break on the earlier slot, which is
// what makes the pick total rather than a case the policy declines.
TEST(FaceSuccessorOrder, PrecedesIsTotalOnDegenerateDirections) {
  Vec<vec3> vertPos =
      MakeVec<vec3>({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 0}});
  // Slot 0 arrives from vertex 1; slot 1 leaves for vertex 2; slot 2 leaves
  // for vertex 3, which sits exactly on vertex 0; slot 3 is a copy of slot 2.
  const std::vector<Halfedge> face = {
      {1, 0, -1, -1}, {0, 2, -1, -1}, {0, 3, -1, -1}, {0, 3, -1, -1}};
  const RotationalSuccessor successor(GetAxisAlignedProjection({0, 0, 1}),
                                      vertPos.cview());
  EXPECT_TRUE(successor.Precedes(1, 2, 0, face.data()));
  EXPECT_FALSE(successor.Precedes(2, 1, 0, face.data()));
  // Two candidates with no direction still order, on the earlier slot.
  EXPECT_TRUE(successor.Precedes(2, 3, 0, face.data()));
  EXPECT_FALSE(successor.Precedes(3, 2, 0, face.data()));
}
