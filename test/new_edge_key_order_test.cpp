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

// The new-edge list naming policy (src/shared.h), used by AddNewEdgeVerts.
//
// Two things are checked and they are different in kind:
//
//   1. CrossMeshKeyOrder computes exactly what AddNewEdgeVerts used to spell
//      inline - the pair AND the two direction bits. This is the equivalence
//      the parameterization rests on, and it is a known-answer test against
//      the literal, not a second derivation.
//   2. SelfKeyOrder, the one-operand policy, puts both ends of one segment in
//      ONE list and keeps them opposite. This is a property of the policy in
//      isolation. It is NOT a claim that a one-operand boolean is correct -
//      there is no one-operand caller yet.

#include <utility>

#include "../src/shared.h"
#include "gtest/gtest.h"

namespace {

using manifold::CrossMeshKeyOrder;
using manifold::NewEdgeKey;
using manifold::SelfKeyOrder;

// The literal AddNewEdgeVerts carried before the policy existed:
//   std::pair<int, int> key = {first, second};
//   if (!forward) std::swap(key.first, key.second);
std::pair<int, int> ShippedLiteral(int first, int second, bool forward) {
  std::pair<int, int> key = {first, second};
  if (!forward) std::swap(key.first, key.second);
  return key;
}

TEST(NewEdgeKeyOrder, CrossMeshReproducesTheShippedLiteral) {
  for (const int first : {2, 7}) {
    for (const int second : {7, 2}) {
      for (const bool forward : {true, false}) {
        const NewEdgeKey k = CrossMeshKeyOrder::Key(first, second, forward);
        EXPECT_EQ(k.faces, ShippedLiteral(first, second, forward))
            << first << " " << second << " " << forward;
        EXPECT_EQ(k.swapped, !forward);
      }
    }
  }
}

// The direction bits are the other half of the substitution, and they are the
// half a pair-only comparison would miss: the right edge used to XOR !forward
// and the left edge XORed forward.
TEST(NewEdgeKeyOrder, CrossMeshReproducesBothDirectionBits) {
  // The two calls in AddNewEdgeVerts differ in their first argument - the two
  // faces on either side of the crossed edge - and share `forward`.
  const int faceRight = 2, faceLeft = 6, faceQ = 7;
  for (const bool forward : {true, false}) {
    for (const bool direction : {true, false}) {
      const NewEdgeKey right =
          CrossMeshKeyOrder::Key(faceRight, faceQ, forward);
      const NewEdgeKey left = CrossMeshKeyOrder::Key(faceLeft, faceQ, forward);
      EXPECT_EQ(direction ^ right.swapped, direction ^ !forward);
      EXPECT_EQ(direction ^ !left.swapped, direction ^ forward);
      EXPECT_EQ(right.faces, ShippedLiteral(faceRight, faceQ, forward));
      EXPECT_EQ(left.faces, ShippedLiteral(faceLeft, faceQ, forward));
    }
  }
}

TEST(NewEdgeKeyOrder, SelfNamesAPairTheSameWayFromEitherEnd) {
  for (const int f : {0, 3, 11}) {
    for (const int g : {0, 3, 11}) {
      const NewEdgeKey a = SelfKeyOrder::Key(f, g, true);
      const NewEdgeKey b = SelfKeyOrder::Key(g, f, true);
      EXPECT_EQ(a.faces, b.faces) << f << " " << g;
      EXPECT_LE(a.faces.first, a.faces.second);
      if (f != g) EXPECT_NE(a.swapped, b.swapped) << f << " " << g;
    }
  }
}

// `forward` is ignored by the one-operand policy - with one operand there is
// no other operand to be walking.
TEST(NewEdgeKeyOrder, SelfIgnoresForward) {
  for (const int f : {4, 9}) {
    for (const int g : {9, 4}) {
      const NewEdgeKey yes = SelfKeyOrder::Key(f, g, true);
      const NewEdgeKey no = SelfKeyOrder::Key(f, g, false);
      EXPECT_EQ(yes.faces, no.faces);
      EXPECT_EQ(yes.swapped, no.swapped);
    }
  }
}

// The documented edge case, asserted so the comment and the code cannot drift:
// a face paired with itself names one list unswapped. AddNewEdgeVerts cannot
// produce it - a face's own edge does not cut it.
TEST(NewEdgeKeyOrder, SelfOnTheSameFaceTwiceIsUnswapped) {
  const NewEdgeKey k = SelfKeyOrder::Key(5, 5, true);
  EXPECT_EQ(k.faces, std::make_pair(5, 5));
  EXPECT_FALSE(k.swapped);
}

// THE POINT OF THE POLICY. One operand, one index space. Faces 4 and 9 cut
// each other: walking 4's edge into 9 names one end, walking 9's edge into 4
// names the other. The shipped cross-mesh policy - which has only `forward` to
// order by, and a single operand is walked one way - sends them to two
// different lists, each holding one point, which is not a segment. The
// one-operand policy sends them to the same list, opposite ends.
TEST(NewEdgeKeyOrder, SelfPutsBothEndsOfOneSegmentInOneList) {
  const int f = 4, g = 9;

  const NewEdgeKey crossA = CrossMeshKeyOrder::Key(f, g, true);
  const NewEdgeKey crossB = CrossMeshKeyOrder::Key(g, f, true);
  EXPECT_NE(crossA.faces, crossB.faces) << "the defect the policy exists for";

  const NewEdgeKey selfA = SelfKeyOrder::Key(f, g, true);
  const NewEdgeKey selfB = SelfKeyOrder::Key(g, f, true);
  EXPECT_EQ(selfA.faces, selfB.faces);
  EXPECT_NE(selfA.swapped, selfB.swapped)
      << "both ends in one list must still be a start and an end";
}

}  // namespace
