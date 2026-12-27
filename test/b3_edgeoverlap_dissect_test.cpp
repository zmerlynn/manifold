// THE CREASE RIM WITNESS - one test, kept from `cru-claude-edgerec`'s file.
//
// The rest of this file graded the collinear source-edge record
// (`CollinearSourceEdgeOverlaps`) and its rank (`CollinearSourceEdgeOutranks`).
// `cru-claude-landmove` deleted both with the boundary substitution and
// the sheet rank that were their only consumers: under the per-part move the
// kernel decides two parts' collinear edges as it decides any tie. The file
// name is kept because the named gate `collinear-edge-overlap` runs this
// binary.
#include <algorithm>
#include <array>
#include <memory>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;

using manifold::Manifold;
using manifold::vec3;
namespace la = linalg;

/// The same `d = 257/256` and the same two `ExactGridCube(1)` cubes as
/// `b3_twocubes_dissect_test.cpp`, so the witness graded here is that witness
/// and not a lookalike.
constexpr int64_t kScale = 256;
constexpr int64_t kOffsetNumerator = 257;
double Offset() {
  return static_cast<double>(kOffsetNumerator) / static_cast<double>(kScale);
}

b3pose::Pose GridCubePairAt(const char* name, vec3 offset) {
  const Manifold cube = b3pose::ExactGridCube(1);
  return b3pose::Pose{name, {{cube, false}, {cube.Translate(offset), false}}};
}

}  // namespace

// THE SECOND PLANE OF A CREASE RIM RUN DELIVERS, GRADED THE SAME WAY.
//
// A source edge running exactly along a rim where the OTHER part's two faces
// meet at a CREASE. Before the one-mesh move took the ties this made TWO
// in-plane rows, one per face, and a hand-off in `WindingStepAlongSourceEdge`
// (`EdgeWindingSteps::seamOwnerRow`, step (5.15)) gave the second plane its
// chord end. `cru-claude-landmove` deleted that hand-off with the in-plane
// step, and this test is the outcome check that survived it.
//
// *** IT PASSES NOW, AND IT FAILED AT `a2b19a773`. *** There it raised at
// `kEdgeWalkArrives` before the parity count ran. With the whole lane landed
// (the per-part move through the walk-rank tie-break) the count runs, every
// face-pair key is even, and the pose resolves.
//
// STATED AS A PROPERTY, NOT AS A LIST OF KEYS. Without the arm the witness has
// FOUR odd face-pair keys whose two faces are EXACTLY COPLANAR AND SAME-FACING
// - each charged ONE end where its overlap region has two - and with it there
// are none. The assertion is "no odd key is such a pair", so it does not
// enumerate which four and does not have to move when the numbering does.
//
// *** IT GRADES NOTHING IN RELEASE (lane-preamble 8.817), like the test above
// it: `ParityTally` is `#ifdef MANIFOLD_DEBUG` and so is this body.
//
// IT IS NOT A PIN ON THE WITNESS PASSING. The witness does NOT pass yet - it
// fails at `kFaceBagsCloseIntoCycles`, four stretches of one part's own long
// rim edges going unemitted - so `EXPECT_FALSE(resolved)` is what says the pose
// is unrepaired. **The residue named in the paragraph this replaced - "odd keys
// naming a face the fuse dropped WHOLE" - IS GONE**, closed by
// `cru-claude-droppedpair` 2026-08-24, and the anti-vacuity arm that read the
// odd list as non-empty went with it. See the arm's own paragraph below.
TEST(CreaseRimSecondPlane, TheYieldingRowStillDeliversItsOwnPlane) {
#ifdef MANIFOLD_DEBUG
  const Impl in =
      b3pose::PoseInput(GridCubePairAt("one-axis", vec3(Offset(), 0.0, 0.0)));
  bool resolved = false;
  manifold::ParityTally tally;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally); });
  ASSERT_TRUE(tally.has_value()) << "the parity count did not run: " << raised;

  // The face's own source normal, from the input's own coordinates - the same
  // unnormalised cross product `SourceNormal` forms, spelled here because it is
  // file-local to `boolean_result.cpp`. Exact binary64, no tolerance.
  const auto normal = [&in](int tri) {
    const vec3& a = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3& b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
    const vec3& c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
    return la::cross(b - a, c - a);
  };
  // ONE PLANE AND ONE FACING: parallel-but-distinct faces never meet, so they
  // are a different producer question and not this one.
  const auto coplanarSameFacing = [&](const std::pair<int, int>& faces) {
    const vec3 na = normal(faces.first);
    const vec3 nb = normal(faces.second);
    if (na == vec3(0.0) || nb == vec3(0.0)) return false;
    if (la::cross(na, nb) != vec3(0.0)) return false;
    if (la::dot(na, nb) <= 0.0) return false;
    const vec3& pa = in.vertPos_[in.halfedge_.Start(3 * faces.first)];
    const vec3& pb = in.vertPos_[in.halfedge_.Start(3 * faces.second)];
    return la::dot(na, pb - pa) == 0.0;
  };

  int oddCoplanar = 0;
  for (const std::pair<int, int>& pair : tally->oddFacePairSegments)
    if (coplanarSameFacing(pair)) ++oddCoplanar;
  EXPECT_EQ(oddCoplanar, 0)
      << "a coincident same-facing wall pair is charged an odd number of "
         "ends - the second plane of a crease rim run delivered nothing";

  // ANTI-VACUITY FOR THE PREDICATE: it must be able to fire at all on this
  // input, so the input has to carry coplanar same-facing wall pairs.
  int coplanarPairsInInput = 0;
  for (size_t a = 0; a < in.NumTri(); ++a)
    for (size_t b = a + 1; b < in.NumTri(); ++b)
      if (coplanarSameFacing({static_cast<int>(a), static_cast<int>(b)}))
        ++coplanarPairsInInput;
  EXPECT_GT(coplanarPairsInInput, 0)
      << "the input carries no coplanar same-facing pair, so the assertion "
         "above cannot fail and grades nothing";
  // *** THE OLD ANTI-VACUITY ARM READ `EXPECT_FALSE(...empty())` AND ITS
  // PREMISE IS REFUTED. *** It stood for "the pose is not repaired, so the odd
  // list is not empty". `cru-claude-droppedpair` (2026-08-24) landed the arm
  // that gives a face pair naming a face the fuse dropped WHOLE no delivery,
  // which took the remaining eight keys out; **the pose is still unrepaired and
  // the list is now empty**, so the two statements had come apart.
  //
  // SAID PLAINLY, BECAUSE IT IS A COST: with the list empty, the
  // `oddCoplanar == 0` reading above is VACUOUSLY satisfied at this witness.
  // What still grades the yielder arm is this line - remove that arm and four
  // exactly coplanar same-facing keys come back odd, so emptiness reds. Remove
  // the dropped-face arm and eight different keys come back, so it reds for
  // that too. It is strictly stronger than the count above, not weaker, and it
  // is the only assertion in this file that can see either arm today.
  EXPECT_TRUE(tally->oddFacePairSegments.empty())
      << "an odd face-pair key is back on the one-axis witness - re-read this "
         "test before changing it";
  // *** AND THE WITNESS RESOLVES AS OF 2026-08-24 (`cru-claude-clipend`), SO
  // THIS LINE MOVED ON ITS OWN RED. *** It read `EXPECT_FALSE(resolved)`, which
  // was the statement that an empty odd list is not evidence of a repair here.
  // The pose IS repaired now - the whole of `b3_twocubes_dissect_test` is green
  // and `TheOneAxisOffsetPairMeetsTheBar` grades it against volume 12.015625,
  // symmetric difference 0, genus 0, one component and `IsManifold` on the raw
  // output - because an in-plane row now carries the end of its clip that is
  // not a SOURCE VERTEX of the mesh. Asserting the answer rather than its
  // absence is strictly stronger, and the emptiness arm above still grades the
  // two arms it names in both directions.
  EXPECT_TRUE(resolved) << raised;
#else
  GTEST_SKIP() << "ParityTally exists only under MANIFOLD_DEBUG";
#endif
}
