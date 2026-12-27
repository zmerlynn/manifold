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
// AN IMMERSED SHELL CARRYING AN EXACTLY COINCIDENT STACK - the one combination
// `src/boolean_result.cpp` says the corpus does not contain.
//
// THE PARKING. The edge walk seeds its running OUTSIDE winding as
// `sides.wMinus[startVert] - stackM`, where `stackM` is the walked edge's own
// exact-coincidence multiplicity, and then asks its two retention tests as
// `Include(w, w + 1)` rather than `Include(w, w + stackM)`. The comment at the
// seed defends leaving the `+ 1` alone with an identity and an escape clause:
//
//     For `m >= 1` and `w >= 0`,
//     `Include(w, w + m) = 1 - [w >= 1] = [w == 0] = Include(w, w + 1)`, so
//     the multiplicity cannot reach either test on any input whose winding is
//     non-negative ... They differ only at `w < 0`, which needs an immersed
//     shell (`b3pose::PokedShellPose`), and an immersed shell carrying an
//     exactly coincident stack is not something the corpus contains. Said
//     plainly: that combination is UNGRADED here.
//
// THE IDENTITY IS RIGHT AND THE ESCAPE CLAUSE IS A CORPUS FACT.
// `Include(w, w+1)` is `[w == 0]`; `Include(w, w+m)` is `[1-m <= w <= 0]`. They
// differ exactly on `1-m <= w <= -1`, which for `m = 2` is the single value
// `w = -1`. That is arithmetic and this file does not dispute it. What this
// file supplies is the input the clause says does not exist.
//
// AND THE ANSWER IS SPLIT, WHICH IS WHY THIS PARAGRAPH IS HERE RATHER THAN A
// HEADLINE. Measured with a held probe
// (`cru-claude-nowitness2-walk-probe.patch`) over the twelve arms below:
//
//   - THE REASON IS REFUTED. The walk reaches `w = -1` with `stackM = 2` on the
//     `stack.through` arms - FOUR times each, in ALL THREE orientations - and
//     zero times on every control. The combination is no longer absent from the
//     corpus, because this file commits it.
//   - THE CONCLUSION SURVIVES, AND NOT BY LUCK. At every one of those twelve
//     states `winding == atPoint`, and the retention test reads the DIFFERENCE
//     `inHere - inThere`. Two spellings that move both terms by the same amount
//     cannot move their difference, so the DECISION is identical: the probe
//     reads `termdiff=1` twelve times and `decisiondiff=0` every time. A
//     diagnostic that switches both retention tests to `+ stackM` publishes a
//     CHARACTER-IDENTICAL result on all twelve arms - and that zero is
//     explained rather than quoted, because the arm is provably inert here.
//
// So the parking's `+ 1` is still harmless on this shape, and the ground it was
// standing on is gone. Those are different statements and both are reported.
//
// WHAT THE SHAPE FOUND INSTEAD IS WORSE AND IS NOT THE `Include` QUESTION.
// All three `stack.through` arms leave `RemoveOverlaps3D` through an
// `std::out_of_range` from `Vec`'s debug bounds check - an OUT-OF-BOUNDS WRITE
// at `halfedgeR[backwardEdge] = e` inside `AppendNewEdges`'s `PairUp` callback,
// reached from `AssembleRetainedSurface`. It is not a failed assertion, it is
// not `resolved == false`, and `b3pose::RunCatchingAssertion` deliberately does
// not catch it. Only a DEBUG build has the check at all.
//
// AND `w < 0` DOES NOT NEED AN IMMERSED SHELL, WHICH IS THE PART THE COMMENT
// GETS WRONG. With the live seed, `w < 0` needs only
// `wMinus[startVert] < stackM` - a statement about a coincident STACK. The
// sentence 45 lines below the seed still describes the OLD seed, "derived at
// its seed as `wMinus - 1`", which `cru-claude-cuttile` replaced; the immersion
// requirement is inherited from that stale premise
// ([[a-comment-can-be-false-the-day-it-is-written]]).
//
// THE SHAPE, AND MEMBERSHIP IS A TRANSFORMATION RATHER THAN A LIST. Take the
// smallest immersed shell in the tree - `SixTriangleBicone`'s mesh, ONE closed
// six-triangle shell whose inner cone passes through its outer one - and ADD AN
// EXACT DUPLICATE OF ITS OUTER CONE, closed off by that cone's own base. That
// duplicate is `b3pose::Tet(b0, b1, b2, outerApex)`, whose three lateral faces
// have BIT-IDENTICAL corner positions to the shell's outer cone and the SAME
// facing, so the group multiplicity on those three faces is exactly 2.
//
// The transformation generates the family; the family is not enumerated. Its
// parameters are the inner apex depth (which decides whether the shell is
// immersed at all) and a PROPER ROTATION, because the blindness this campaign
// keeps finding is tilt rather than size.
//
// THE CONTROLS ARE WHAT MAKE IT A MEASUREMENT.
//   - `dent` moves the inner apex ABOVE the outer one. Same construction, same
//     stack, same truth solid, and NO region of negative winding. So the pair
//     `through`/`dent` varies exactly the field under test.
//   - `nostack` omits the duplicate. Same shell, `stackM` back to 1.
//   - Three orientations of each, one solid presented three ways.
//
// NOTHING HERE PROPOSES A REPAIR. Whether the walk should ask
// `Include(w, w + stackM)` is an owner decision; these tests are evidence that
// the question is reachable.

#include <algorithm>
#include <stdexcept>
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
using manifold::MeshGL64;
using manifold::vec3;
namespace la = linalg;

/// `R(p) = (p.z, p.x, p.y)` - the SAME proper rotation (determinant +1)
/// `b3pose::PokedShellCase` uses, so `turns` 0, 1 and 2 are ONE solid in three
/// presentations and a difference between their answers is an equivariance
/// observation rather than three different questions. Every coordinate here is
/// an integer or a dyadic fraction, and a coordinate permutation keeps it that
/// way, so the exact ray count stays exact in all three frames.
vec3 Turn(vec3 p, int turns) {
  for (int k = 0; k < turns % 3; ++k) p = vec3{p.z, p.x, p.y};
  return p;
}

/// `SixTriangleBicone`'s mesh: base loop `b0 -> b1 -> b2` with an inner cone to
/// `innerApex` and an outer cone to `outerApex` spliced into ONE closed shell.
/// The base triangle itself is absent - the two cones are glued along the base
/// LOOP - so the complex is closed and combinatorially manifold with six faces.
MeshGL64 BiconeMesh(vec3 b0, vec3 b1, vec3 b2, vec3 innerApex, vec3 outerApex) {
  MeshGL64 m;
  m.numProp = 3;
  for (const vec3& p : {b0, b1, b2, innerApex, outerApex})
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  const auto tri = [&m](uint64_t x, uint64_t y, uint64_t z) {
    m.triVerts.push_back(x);
    m.triVerts.push_back(y);
    m.triVerts.push_back(z);
  };
  tri(0, 1, 3);
  tri(1, 2, 3);
  tri(2, 0, 3);
  tri(1, 0, 4);
  tri(2, 1, 4);
  tri(0, 2, 4);
  return m;
}

/// Concatenate two meshes as SEPARATE components, exactly the way
/// `b3pose::PoseInput` does it - vertices appended with an index offset and no
/// welding, so two exactly coincident faces stay two faces.
MeshGL64 Concat(const MeshGL64& a, const MeshGL64& b) {
  MeshGL64 out = a;
  const uint64_t base = a.vertProperties.size() / 3;
  for (double d : b.vertProperties) out.vertProperties.push_back(d);
  for (uint64_t v : b.triVerts) out.triVerts.push_back(v + base);
  return out;
}

struct Arm {
  std::string name;
  Impl in;
  /// The `{w >= 1}` solid, derived from the winding rather than from
  /// `TruthSolid`'s union-minus-subtract formula, which is NOT exact here: two
  /// OVERLAPPING outward parts make the union differ from the sum, and this
  /// family deliberately has two.
  Manifold truth;
  bool stacked;
  bool through;
};

/// THE WINDING OF EACH ARM, WRITTEN OUT, because every claim below is read off
/// it. With `O` the outer tet and `I` the inner one:
///
///   nostack: `w = 1_O - 1_I`
///   stacked: `w = 2 * 1_O - 1_I`
///
/// `through` puts `I` STRICTLY AROUND `O` and `dent` puts it strictly inside.
/// So:
///
/// | arm | inside O | I minus O / O minus I | outside | `{w >= 1}` |
/// |---|---:|---:|---:|---|
/// | nostack.through | 0 | -1 | 0 | empty |
/// | nostack.dent | 0 (in I) | +1 | 0 | `O - I` |
/// | stacked.through | **+1** | **-1** | 0 | `O` |
/// | stacked.dent | +1 (in I) | +2 | 0 | `O` |
///
/// The two `stacked` arms have the SAME truth solid and differ only in whether
/// a negative-winding region exists. That is the separating pair.
Arm ImmersedStackArm(int turns, bool through, bool stacked) {
  const vec3 b0 = Turn(vec3(0.0, 0.0, 0.0), turns);
  const vec3 b1 = Turn(vec3(4.0, 0.0, 0.0), turns);
  const vec3 b2 = Turn(vec3(0.0, 4.0, 0.0), turns);
  const vec3 outerApex = Turn(vec3(0.0, 0.0, -4.0), turns);
  const vec3 innerApex = Turn(vec3(0.0, 0.0, through ? -6.0 : -2.0), turns);

  const MeshGL64 shell = BiconeMesh(b0, b1, b2, innerApex, outerApex);
  const Manifold outerTet = b3pose::Tet(b0, b1, b2, outerApex);
  const Manifold innerTet = b3pose::Tet(b0, b1, b2, innerApex);

  const MeshGL64 mesh = stacked ? Concat(shell, outerTet.GetMeshGL64()) : shell;

  const char* axis[3] = {"z", "x", "y"};
  Arm arm;
  arm.name = std::string("immersed.") + (stacked ? "stack." : "nostack.") +
             (through ? "through." : "dent.") + axis[turns % 3];
  arm.in = Impl(mesh);
  arm.truth = stacked ? outerTet : through ? Manifold() : outerTet - innerTet;
  arm.stacked = stacked;
  arm.through = through;
  return arm;
}

std::vector<Arm> AllArms() {
  std::vector<Arm> arms;
  for (const bool stacked : {true, false})
    for (const bool through : {true, false})
      for (int turns = 0; turns < 3; ++turns)
        arms.push_back(ImmersedStackArm(turns, through, stacked));
  return arms;
}

/// A point strictly inside `I \ O` in the `z` frame, carried into the other two
/// by the same rotation. Dyadic, and chosen off every face plane and every
/// projected edge so the exact ray count is well posed rather than refused.
vec3 NegativeRegionProbe(int turns) {
  return Turn(vec3(0.125, 0.125, -5.0), turns);
}

/// Do faces `t` and `u` occupy the same three points, and face the same way?
/// EXACT `==` on the stored source coordinates and a sign of a dot of two raw
/// crosses - a structural fact about the INPUT with no arithmetic that could
/// round to the wrong answer, and the shape
/// `certified-bounds-not-exact-oracles` names as the permitted use of exact.
bool SameThreePointsSameFacing(const Impl& in, size_t t, size_t u) {
  std::vector<vec3> a, b;
  for (const int c : {0, 1, 2}) {
    a.push_back(in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + c)]);
    b.push_back(in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(u) + c)]);
  }
  const auto less = [](const vec3& p, const vec3& q) {
    if (p.x != q.x) return p.x < q.x;
    if (p.y != q.y) return p.y < q.y;
    return p.z < q.z;
  };
  std::sort(a.begin(), a.end(), less);
  std::sort(b.begin(), b.end(), less);
  for (const int k : {0, 1, 2})
    if (!(a[k] == b[k])) return false;
  const vec3 na =
      la::cross(in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + 1)] -
                    in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t))],
                in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + 2)] -
                    in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t))]);
  const vec3 nb =
      la::cross(in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(u) + 1)] -
                    in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(u))],
                in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(u) + 2)] -
                    in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(u))]);
  return la::dot(na, nb) > 0.0;
}

int CoincidentSameFacingPairs(const Impl& in) {
  int n = 0;
  for (size_t t = 0; t < in.NumTri(); ++t)
    for (size_t u = t + 1; u < in.NumTri(); ++u)
      if (SameThreePointsSameFacing(in, t, u)) ++n;
  return n;
}

Manifold Wrap(const Impl& impl) {
  return Manifold::FromImpl(std::make_shared<Impl>(impl));
}

}  // namespace

// THE STACK IS EXACTLY COINCIDENT AND SAME-FACING, AND THE CONTROL HAS NONE.
//
// This is the half of the parking's premise that needs no operator at all: the
// input really does carry a coincident stack of depth two. It is decided by
// exact equality on the stored coordinates, so a rotation cannot move it - and
// all three frames are asserted, which is the check that would have caught a
// generator whose `stack` arm silently stopped stacking.
TEST(ImmersedStack, TheDuplicatedConeIsAnExactSameFacingStackInEveryFrame) {
  for (const Arm& arm : AllArms()) {
    const int pairs = CoincidentSameFacingPairs(arm.in);
    if (arm.stacked) {
      EXPECT_EQ(pairs, 3) << arm.name;
      EXPECT_EQ(arm.in.NumTri(), 10u) << arm.name;
    } else {
      EXPECT_EQ(pairs, 0) << arm.name;
      EXPECT_EQ(arm.in.NumTri(), 6u) << arm.name;
    }
  }
}

// THE OTHER HALF: THE SHELL REALLY IS IMMERSED, AND THE `dent` CONTROL IS NOT.
//
// Measured with the shared exact `+Z` ray count (`b3_ray_winding.h`), which
// calls none of the machinery under test. The probe point is strictly inside
// `I \ O` in the `z` frame and is carried into the other two by the same
// rotation, so the same physical point is asked in all three.
//
// THE `dent` ARM READS 0 AT THAT POINT because it is outside both tets, and
// that is the anti-vacuity: a build where the count always returned -1 would
// fail here.
TEST(ImmersedStack, TheThroughArmCarriesWindingMinusOneAndTheDentArmDoesNot) {
  for (const Arm& arm : AllArms()) {
    const b3ray::RayCount r =
        b3ray::PlusZWinding(arm.in, NegativeRegionProbe(0));
    if (arm.name.back() != 'z') continue;  // the probe is stated in `z`
    ASSERT_FALSE(r.degenerate) << arm.name << " ray count is ill posed";
    EXPECT_EQ(r.w, arm.through ? -1 : 0) << arm.name;
  }
  // And the same physical point in the rotated frames, which is the check that
  // the immersion is a property of the SOLID and not of the presentation.
  for (int turns = 1; turns < 3; ++turns) {
    const Arm arm = ImmersedStackArm(turns, true, true);
    const b3ray::RayCount r =
        b3ray::PlusZWinding(arm.in, NegativeRegionProbe(turns));
    if (!r.degenerate) EXPECT_EQ(r.w, -1) << arm.name;
  }
}

// THE OPERATOR ON THE COMBINATION THE COMMENT SAYS DOES NOT EXIST.
//
// Every arm has an exactly known `{w >= 1}` solid, so this asks the owner's own
// bar: an answer at all, the right volume, valid topology. It is written to
// PASS and it is expected to RED on the `stack.through` arms - that red is the
// finding, not a regression, and it must be closed by repairing the operator
// rather than by weakening anything here.
//
// The volume comparison is against the truth derived from the winding table at
// `ImmersedStackArm`, NOT from `b3pose::TruthSolid`, whose union-minus-subtract
// formula is not exact for two overlapping outward parts.
//
// WHAT IS EXPECTED TO RED HERE TODAY, SO A READER DOES NOT HAVE TO GUESS WHICH
// REDS ARE NEWS:
//   - `stack.through.{z,x,y}` - the out-of-bounds write named in the header.
//     THIS IS THE FINDING and it is what this file exists for.
//   - `nostack.dent.{z,x,y}` - `kFaceBagFillsExactly`. This is INHERITED, not
//     news: `nostack.dent.z` IS the committed `bicone.edge` rung of
//     `MinReproWitness.TheSixTriangleFloorRoutesAgree`, whose own comment
//     already says three of its six members raise in a DEBUG+ASSERT build. What
//     the two rotated arms add is that the raise is orientation-invariant.
//   - `stack.dent.{z,x,y}` and `nostack.through.{z,x,y}` PASS at their exact
//     truth, and they are the anti-vacuity: a build where nothing worked could
//     not produce them.
TEST(ImmersedStack, EveryArmMeetsTheBar) {
  for (const Arm& arm : AllArms()) {
    bool resolved = false;
    Impl out;
    std::string raised;
    // THE OUT-OF-RANGE CATCH IS SEPARATE AND DELIBERATE.
    // `b3pose::RunCatchingAssertion` takes the THREE assertion types and
    // nothing derived, which is pinned by
    // `TheAssertionCatchTakesTheThreeTypesAndNothingDerived` precisely so a
    // bounds check does not get filed as an assertion failure. An
    // `std::out_of_range` from `Vec`'s debug bounds check is a MEMORY-SAFETY
    // reading and is strictly worse than a failed assertion, so it is caught
    // here, named as itself, and reported separately - never folded into
    // `raised`. The catch is INSIDE the loop so one arm cannot stop the other
    // eleven being graded.
    std::string outOfRange;
    try {
      raised = b3pose::RunCatchingAssertion([&] {
        out = manifold::RemoveOverlaps3D(arm.in, nullptr, &resolved);
      });
    } catch (const std::out_of_range& e) {
      outOfRange = e.what();
    }
    const double truthVolume = arm.truth.Volume();
    printf(
        "%-30s oor=%-16s raised=%-30s res=%d tri=%zu vol=%.17g truth=%.17g\n",
        arm.name.c_str(), outOfRange.empty() ? "-" : outOfRange.c_str(),
        raised.empty() ? "-" : raised.c_str(), resolved ? 1 : 0, out.NumTri(),
        (outOfRange.empty() && raised.empty()) ? Wrap(out).Volume() : 0.0,
        truthVolume);
    EXPECT_TRUE(outOfRange.empty())
        << arm.name << " read out of range: " << outOfRange;
    if (!outOfRange.empty()) continue;
    EXPECT_TRUE(raised.empty()) << arm.name << " raised " << raised;
    if (!raised.empty()) continue;
    EXPECT_TRUE(resolved) << arm.name;
    const Manifold got = Wrap(out);
    EXPECT_NEAR(got.Volume(), truthVolume, 1e-9) << arm.name;
    const double sym = (got - arm.truth).Volume() + (arm.truth - got).Volume();
    EXPECT_NEAR(sym, 0.0, 1e-9) << arm.name;
    EXPECT_TRUE(out.IsManifold()) << arm.name;
    EXPECT_TRUE(out.Is2Manifold()) << arm.name;
  }
}
