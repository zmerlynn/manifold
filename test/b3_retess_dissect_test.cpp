// LANE SCAFFOLDING AND PINS - cru-claude-retess, 2026-08-20.
//
// THE RETESSELLATION CONTROL PAIR, AND IT IS THE STRONGEST CONTROL IN THE
// CORPUS. `dyadic.112` is two `Cube(2)`s at the exact offset `(0.5, 1.0, 0.5)`
// - strictly interior on all three axes, so no coincident wall and no flush
// contact, which is 8.8577's `iii` class - and it RESOLVES. One midpoint
// subdivision of both parts (`retess.dyadic.112.s1`) is THE SAME SET OF POINTS
// at a finer tiling, and it USED TO fail `kFacePairSegmentParity`. The solid is
// identical; only the triangles differ. Both resolve as of 2026-08-20 - see the
// two-blocker note at the end of this comment.
//
// WHAT THE SUBDIVISION ACTUALLY CHANGES, because "a finer tiling of the same
// solid" is too weak a description to work from. A's top face plane `z = 2` and
// B's `-y` wall plane `y = 1` meet in the line `{y = 1, z = 2}`. At the base
// tiling that line crosses A's top face through its INTERIOR - two triangles,
// no source edge on the line. After one subdivision A's top face carries the
// vertices `(0,1,2)`, `(1,1,2)`, `(2,1,2)` and the two source edges joining
// them, so the SAME physical intersection is now the shared RIM of two coplanar
// A triangles instead of a chord through one triangle's interior.
//
// So what moved is not a value the operator computes about the solid - it is
// the INCIDENCE CLASS of the two meshes. The sweep agrees: no off-grid
// retessellation fails, only the ones whose offset is a whole multiple of the
// new mesh step, which is the generator's own structural control.
//
// THE DEFECT, AND IT IS REPAIRED AS OF `cru-claude-alongedge`. Each of the
// three pieces of that line is doubled by A's two coplanar triangles, and each
// piece's two ends USED TO land on DIFFERENT face-pair keys, so both keys read
// an odd number of points:
//
//     pair      A face  B face  segment at (y=1,z=2)  end it got   NOW
//     (17,21)     17      21        x in [0.5,1]         0.5       zero
//     (20,21)     20      21        x in [0.5,1]         1         both
//     (23,63)     63      23        x in [1,1.5]         1         both
//     (23,65)     65      23        x in [1,1.5]         1.5       zero
//     (63,64)     63      64        x in [1.5,2]         2         both
//     (64,65)     65      64        x in [1.5,2]         1.5       zero
//
// WHICH A FACE IS RIGHT, from the boxes' own coordinates. Around the piece
// `x` in `[0.5,1]` the four quadrants of `(y-1, z-2)` are: `(y<1,z<2)` inside A
// only, `(y>1,z<2)` inside both, `(y>1,z>2)` inside B only, and `(y<1,z>2)`
// OUTSIDE BOTH. An output edge bounds the outside, so its two half-sheets are
// A's `y<1` half - face 20 - and B's `z>2` half - face 21. `(20,21)` owes two
// points and `(17,21)` owes none, because face 17 is buried inside B. The
// operator gave the right pair one end and the wrong pair the other, six times
// out of six.
//
// THE RULE THAT REPAIRS IT, in `boolean_result.cpp`: when the intersection line
// of two transverse faces runs exactly ALONG a source edge, the face of that
// edge on the side the partner's OUTWARD normal points to owns the output edge
// and the other owes nothing. `EdgeFaceOutsideThePartner` is the one sign and
// `AppendRowDelivery` asks it at the two arms that can deliver such an end.
//
// *** THESE TESTS NO LONGER PIN A WRONG ANSWER, AND AS OF `cru-claude-bagclose`
// *** BOTH POSES RESOLVE. *** They pinned a wrong answer until 2026-08-20 and
// their old text said so; what they pin now is the repaired behaviour, in the
// same terms, so a regression reds them by name.
//
// TWO BLOCKERS, NOT ONE, AND THE SECOND WAS NOT WHAT IT LOOKED LIKE. After the
// delivery repair above, both poses failed one step later at
// `kFaceBagsCloseIntoCycles`. That was read as a RETENTION problem - a buried
// face being kept and asked to close - on the strength of the two open faces
// "65 and 69" having interiors strictly inside B. Those are OUTPUT face indices
// read as input ones. The real open bags belong to source faces 73 and 77,
// neither of which is buried, and every arc of both was present and correct.
//
// The actual defect was IDENTITY: one physical point at (2,2,0.5), where a
// source edge of A crosses a source edge of B, carried TWO output vertex
// indices, because the crossing list holds that meet as two reciprocal rows and
// only the piercing one was admitted to the output-vertex merge. See
// `OneEdgeEdgeMeetIsOneOutputVertex`, which replaced the retention pin.
#include <algorithm>
#include <array>
#include <cstdio>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
namespace la = linalg;
using Impl = manifold::Manifold::Impl;
using manifold::vec3;

const b3pose::Pose* Find(const std::string& name) {
  static std::vector<b3pose::Pose> all;
  if (all.empty()) {
    for (const b3pose::Pose& p : b3pose::DyadicPoses()) all.push_back(p);
    for (const b3pose::Pose& p : b3pose::RetessellatedPoses()) all.push_back(p);
  }
  for (const b3pose::Pose& p : all)
    if (p.name == name) return &p;
  return nullptr;
}

Impl InputOf(const std::string& name) {
  const b3pose::Pose* pose = Find(name);
  EXPECT_NE(pose, nullptr) << name;
  return pose == nullptr ? Impl() : b3pose::PoseInput(*pose);
}

vec3 Corner(const Impl& in, int face, int c) {
  return in.vertPos_[in.halfedge_.Start(3 * face + c)];
}

/// The UNNORMALISED height of `p` over `face`'s plane, as an exact source-
/// coordinate expression: `det[p - a, b - a, c - a]` over the face's own three
/// corners. Every coordinate in these poses is a dyadic multiple of 0.25 on a
/// `Cube(2)`, so the products are exact in binary64 and the zero is exact. No
/// band and no chosen epsilon; this is a STRUCTURAL fact about the input, which
/// is the one place the preamble admits an exact test.
double HeightOverFace(const Impl& in, int face, const vec3& p) {
  const vec3 a = Corner(in, face, 0);
  const vec3 b = Corner(in, face, 1);
  const vec3 c = Corner(in, face, 2);
  return la::dot(p - a, la::cross(b - a, c - a));
}

/// The halfedge of `face` whose two endpoints both lie exactly in `other`'s
/// plane, or `-1`.
int EdgeOfFaceInPlaneOf(const Impl& in, int face, int other) {
  for (const int c : {0, 1, 2}) {
    const int he = 3 * face + c;
    if (HeightOverFace(in, other, in.vertPos_[in.halfedge_.Start(he)]) == 0.0 &&
        HeightOverFace(in, other, in.vertPos_[in.halfedge_.End(he)]) == 0.0)
      return he;
  }
  return -1;
}

std::string PairsToString(const std::vector<std::pair<int, int>>& v) {
  std::string out;
  for (const auto& p : v)
    out += "(" + std::to_string(p.first) + "," + std::to_string(p.second) + ")";
  return out;
}

bool Has(const std::vector<std::pair<int, int>>& v, std::pair<int, int> want) {
  return std::find(v.begin(), v.end(), want) != v.end();
}

/// Do two DISTINCT vertices of `m` share a position exactly? That is the defect
/// this file's last entry closed, asked of the OUTPUT rather than of any
/// internal table: one physical point carrying two output vertex indices.
/// Exact equality and no band - the two indices held bit-identical coordinates,
/// which is what made the two faces meeting there disagree about which one they
/// were using.
bool TwoVerticesShareAPosition(const Impl& m) {
  std::vector<vec3> p(m.vertPos_.begin(), m.vertPos_.end());
  std::sort(p.begin(), p.end(), [](const vec3& a, const vec3& b) {
    return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
  });
  for (size_t i = 1; i < p.size(); ++i)
    if (p[i] == p[i - 1]) return true;
  return false;
}

}  // namespace

// THE CONTROL ITSELF, AND BOTH SIDES OF IT NOW RESOLVE. It asserted
// `EXPECT_FALSE(fineRec.resolved)` until 2026-08-20 and was named
// `TheBasePoseResolvesAndItsRetessellationDoesNot`; the retessellation reaches
// the same solid now, so what it grades is the EQUIVALENCE rather than the
// gap. Both volumes are the truth and the two inputs enclose one solid.
TEST(Retess, TheBasePoseAndItsRetessellationReachTheSameSolid) {
  const b3pose::Pose* base = Find("dyadic.112");
  const b3pose::Pose* fine = Find("retess.dyadic.112.s1");
  ASSERT_NE(base, nullptr);
  ASSERT_NE(fine, nullptr);
  const b3pose::PoseRecord baseRec = b3pose::RunPose(*base);
  const b3pose::PoseRecord fineRec = b3pose::RunPose(*fine);
  // The same truth solid, to the bit: `TruthSolid` reads `part.shape` and never
  // comes through `PoseInput`, so the subdivision cannot reach it.
  EXPECT_EQ(baseRec.truthVolume, fineRec.truthVolume);
  EXPECT_TRUE(baseRec.resolved);
  EXPECT_TRUE(fineRec.resolved) << "the subdivision stopped resolving again - "
                                   "a finer tiling of one solid "
                                   "must reach the same answer";
  // AND IT IS THE SAME ANSWER, not merely two successes. Both are graded
  // against the truth rather than against each other, so a shared drift reds.
  EXPECT_EQ(baseRec.volume, baseRec.truthVolume);
  EXPECT_EQ(fineRec.volume, fineRec.truthVolume);
  // 24 input triangles against 96 - the smallest pair in the target set.
  EXPECT_EQ(b3pose::PoseInput(*base).NumTri(), 24u);
  EXPECT_EQ(b3pose::PoseInput(*fine).NumTri(), 96u);
}

// THE STRUCTURAL FACT THE WHOLE DISSECTION RESTS ON, asked of the input's own
// coordinates rather than of the operator: after the subdivision A's top face
// carries a source edge lying EXACTLY in B's wall plane, and it did not before.
TEST(Retess, TheSubdivisionPutsASourceEdgeExactlyInThePartnerFacePlane) {
  const Impl fine = InputOf("retess.dyadic.112.s1");
  ASSERT_EQ(fine.NumTri(), 96u);
  // Faces 17 and 20 are coplanar (both A's top face, `z = 2`) and share the
  // halfedge `(0,1,2)-(1,1,2)`, which lies exactly in face 21's plane `y = 1`.
  for (const int t : {17, 20}) {
    const int he = EdgeOfFaceInPlaneOf(fine, t, 21);
    EXPECT_GE(he, 0) << "face " << t << " has no edge in face 21's plane";
    if (he < 0) continue;
    EXPECT_EQ(HeightOverFace(fine, 21, fine.vertPos_[fine.halfedge_.Start(he)]),
              0.0);
    EXPECT_EQ(HeightOverFace(fine, 21, fine.vertPos_[fine.halfedge_.End(he)]),
              0.0);
  }
  // The two faces are coplanar and the edge is shared, so it is one physical
  // edge with a face on each side.
  const int he17 = EdgeOfFaceInPlaneOf(fine, 17, 21);
  ASSERT_GE(he17, 0);
  EXPECT_EQ(fine.halfedge_.Pair(he17) / 3, 20);
  for (const int c : {0, 1, 2})
    EXPECT_EQ(HeightOverFace(fine, 17, Corner(fine, 20, c)), 0.0);

  // AND THE CONTROL: at the base tiling nothing of the input is on that line at
  // all, so no source edge can lie along it.
  const Impl base = InputOf("dyadic.112");
  ASSERT_EQ(base.NumTri(), 24u);
  for (size_t v = 0; v < base.NumVert(); ++v)
    EXPECT_FALSE(base.vertPos_[v].y == 1.0 && base.vertPos_[v].z == 2.0)
        << "base vertex " << v << " is on the intersection line";
}

// THE ODD LIST ITSELF, both poses, as a LIST and never as a count. Zero odd
// source edges either way, and after the repair zero odd face-pair segments
// too - the whole delivery failure is gone, including the SEVENTH pair
// `(73,77)`, which is the same configuration on A's `y=2` wall against B's
// `z=0.5` wall and was never separately dissected.
//
// IT GRADES IN ALL THREE BUILDS AND ASKS A DIFFERENT QUESTION IN EACH, which is
// preamble 8.817's rule rather than a convenience. `DEBUG_ASSERT` THROWS, so in
// a `MANIFOLD_ASSERT` build the operator never reaches the line that fills the
// tally - the readout is honest only where nothing throws. So: the ASSERT build
// grades the raise's NAME, the DEBUG/no-assert build grades the LIST, and
// Release grades the verdict. A helper that returned an empty list in two of
// three configurations while asserting nothing is exactly what 8.817 was
// written about.
//
// AN EMPTY LIST IS A WEAK ASSERTION ON ITS OWN, so it is not the only one here:
// a sibling that graded the two ends of one of these segments by name (since
// deleted with the boundary substitution it read) stood beside it. This test
// grades that NOTHING ELSE in the pose went odd.
//
// *** THE POSE STILL FAILS, AND THIS PINS WHAT IT FAILS ON NEXT. *** That is a
// DIFFERENT MECHANISM and it is stated at
// `TheNextFailureIsRetentionAndNotDelivery`.
TEST(Retess, TheOddFacePairSegmentsArePinnedByName) {
  const b3pose::Pose* basePose = Find("dyadic.112");
  const b3pose::Pose* finePose = Find("retess.dyadic.112.s1");
  ASSERT_NE(basePose, nullptr);
  ASSERT_NE(finePose, nullptr);
  const Impl base = b3pose::PoseInput(*basePose);
  const Impl fine = b3pose::PoseInput(*finePose);
  bool baseResolved = false, fineResolved = false;
#ifdef MANIFOLD_DEBUG
  manifold::ParityTally baseTally, fineTally;
  const std::string baseRaise = b3pose::RunCatchingAssertion([&] {
    manifold::RemoveOverlaps3D(base, nullptr, &baseResolved, &baseTally);
  });
  const std::string fineRaise = b3pose::RunCatchingAssertion([&] {
    manifold::RemoveOverlaps3D(fine, nullptr, &fineResolved, &fineTally);
  });
  EXPECT_TRUE(baseRaise.empty()) << baseRaise;
#ifdef MANIFOLD_ASSERT
  EXPECT_TRUE(fineRaise.empty())
      << "the subdivision raises again - it raised kFacePairSegmentParity "
         "until "
         "the delivery repair and kFaceBagsCloseIntoCycles until the "
         "output-vertex merge scope was fixed. Now: "
      << fineRaise;
#else
  EXPECT_TRUE(fineRaise.empty()) << fineRaise;
  ASSERT_TRUE(baseTally.has_value());
  EXPECT_TRUE(baseTally->oddSourceEdges.empty());
  EXPECT_TRUE(baseTally->oddFacePairSegments.empty())
      << PairsToString(baseTally->oddFacePairSegments);
  ASSERT_TRUE(fineTally.has_value());
  EXPECT_TRUE(fineTally->oddSourceEdges.empty())
      << "the repair added an odd SOURCE EDGE, which it must not";
  EXPECT_TRUE(fineTally->oddFacePairSegments.empty())
      << "THE REPAIR REGRESSED - these six were "
         "(17,21) (20,21) (23,63) (23,65) (63,64) (64,65) plus (73,77) before "
         "it, and are "
      << PairsToString(fineTally->oddFacePairSegments);
#endif
#else
  manifold::RemoveOverlaps3D(base, nullptr, &baseResolved);
  manifold::RemoveOverlaps3D(fine, nullptr, &fineResolved);
#endif
  EXPECT_TRUE(baseResolved);
  EXPECT_TRUE(fineResolved);
}

// *** THE SECOND BLOCKER, AND IT WAS NOT RETENTION. *** With the face-pair
// segments even, `retess.dyadic.112.s1` failed one step later at
// `kFaceBagsCloseIntoCycles`. This test used to be called
// `TheNextFailureIsRetentionAndNotDelivery` and asserted that the two open
// faces, "65 and 69", have interiors strictly inside B - a true statement about
// the WRONG FACES, because 65 and 69 are OUTPUT face indices and it read them
// as input ones. The open bags' SOURCE faces are 73 and 77, and NEITHER is
// buried:
//
//     face 73 = (2,2,1) (2,2,0) (1,2,0)   A's y=2 wall, centroid z = 1/3,
//                                         BELOW B's floor z = 0.5
//     face 77 = (2.5,2,0.5) (2.5,1,0.5) (1.5,2,0.5)
//                                         B's z=0.5 wall, centroid x = 2.167,
//                                         OUTSIDE A's x <= 2
//
// Both are exposed and both correctly owe a polygon, so retention was answering
// right. What is asserted here instead is what the dissection actually found.
//
// THE DEFECT WAS ONE POINT WITH TWO OUTPUT VERTEX IDENTITIES. A's source edge
// (2,2,0)-(2,2,1) and B's source edge (1.5,2,0.5)-(2.5,2,0.5) CROSS at
// (2,2,0.5). The crossing list holds that meet as its two reciprocal views -
// A's edge PIERCES B's face 75, and B's edge lies IN A's face 73's plane - and
// each view allocated its own output vertex. Every arc of both bags was present
// and correct; each closed into a 4-cycle if and only if the two indices were
// one. The output-vertex merge is scoped by `SegmentEndpoints::graze`, which
// `AppendRowDelivery`'s `coplanarCount != 1` arm returned false from while its
// `coplanarCount == 1` sibling returned true and stated the governing rule.
//
// WHAT MAKES THIS FAIL IF THE REPAIR REGRESSES: the operator emits two vertices
// at one position again, which `TwoVerticesShareAPosition` reads off the OUTPUT
// with exact equality and no band.
TEST(Retess, OneEdgeEdgeMeetIsOneOutputVertex) {
  const Impl fine = InputOf("retess.dyadic.112.s1");
  ASSERT_EQ(fine.NumTri(), 96u);

  // THE INPUT'S OWN STRUCTURE FIRST, so a generator change that moved the
  // incidence reds here rather than silently making the rest vacuous. The two
  // source edges are exactly coplanar and they meet at (2,2,0.5).
  // `he 219` is face 73's (2,2,1)-(2,2,0) and `he 225` is face 75's
  // (2.5,2,0.5)-(1.5,2,0.5); each is the lower index of its physical pair.
  const vec3 a0 = fine.vertPos_[fine.halfedge_.Start(219)];
  const vec3 a1 = fine.vertPos_[fine.halfedge_.End(219)];
  const vec3 b0 = fine.vertPos_[fine.halfedge_.Start(225)];
  const vec3 b1 = fine.vertPos_[fine.halfedge_.End(225)];
  EXPECT_EQ(a0, vec3(2, 2, 1));
  EXPECT_EQ(a1, vec3(2, 2, 0));
  EXPECT_EQ(b0, vec3(2.5, 2, 0.5));
  EXPECT_EQ(b1, vec3(1.5, 2, 0.5));
  // Coplanar, exactly: the two lines meet. All coordinates are dyadic on a
  // Cube(2), so this triple product is exact in binary64 and the zero is exact.
  EXPECT_EQ(la::dot(b0 - a0, la::cross(a1 - a0, b1 - b0)), 0.0);
  // The meet is strictly interior to BOTH edges, which is what makes it an
  // edge-edge event rather than a shared vertex.
  const vec3 meet{2, 2, 0.5};
  EXPECT_GT(la::dot(meet - a0, a1 - a0), 0.0);
  EXPECT_GT(la::dot(meet - a1, a0 - a1), 0.0);
  EXPECT_GT(la::dot(meet - b0, b1 - b0), 0.0);
  EXPECT_GT(la::dot(meet - b1, b0 - b1), 0.0);
  // ... and the two faces that own those edges really are the two whose bags
  // were open, so the test is about the same objects the dissection was.
  EXPECT_EQ(219 / 3, 73);
  EXPECT_EQ(fine.halfedge_.Pair(225) / 3, 77);

  // THE OUTPUT. Two distinct vertices at one position is the defect.
  bool resolved = false;
  const Impl out = manifold::RemoveOverlaps3D(fine, nullptr, &resolved);
  EXPECT_TRUE(resolved);
  EXPECT_FALSE(TwoVerticesShareAPosition(out))
      << "THE REPAIR REGRESSED - the operator emits two output vertices at one "
         "position, which is what left faces 73 and 77 with open halfedge bags";
  // AND THE CONTROL, so an empty or degenerate output cannot read as agreement:
  // the base tiling of the same solid has always been clean here.
  const Impl coarse = InputOf("dyadic.112");
  bool coarseResolved = false;
  const Impl coarseOut =
      manifold::RemoveOverlaps3D(coarse, nullptr, &coarseResolved);
  EXPECT_TRUE(coarseResolved);
  EXPECT_FALSE(TwoVerticesShareAPosition(coarseOut));
  EXPECT_GT(out.NumVert(), 0u);
  EXPECT_GT(coarseOut.NumVert(), 0u);
}

// THE SECOND DISSECTION, and it is a DIFFERENT construction reaching the same
// statement rather than the same assertion name. `dyadic.329` is the offset
// `(1.75, 0.5, 1.0)`, also `iii`, and its subdivision used to fail with the odd
// pairs `(36,75)` and `(49,52)`. Faces 34 and 36 are coplanar on A's `y = 2`
// wall and share the source edge `(1,2,1)-(2,2,1)`, which lies exactly in B's
// `z = 1` wall plane - the same configuration on a different axis.
//
// THE ARM IS THE OTHER ONE, WHICH IS WHY THIS IS EVIDENCE AND NOT A NAME MATCH.
// The row that charged both pairs is `he 104 x face 75`, and `he 104` IS the
// shared source edge, lying exactly in face 75's plane. So it is an IN-PLANE
// row: `grazed == kEdgeInFacePlane`, `mine >= 0`, and `coplanarCount == 0`
// because neither of the edge's faces lies in `z = 1` - they both lie in
// `y = 2`. That count sends the row to `AppendTwoFaceDelivery`, which pairs
// BOTH of the edge's faces with 75. Pose 112 reaches the same statement through
// the graze loop's undecided arm instead.
//
// AND `coplanarCount == 0` WITH THE EDGE IN THE PLANE IS EXACTLY WHAT
// `AppendRowDelivery`'s comment used to call impossible. This pose is the
// witness that corrected it.
//
// *** THE PIN WAS `(36,75)` OWED TWO POINTS AND THAT WAS WRONG. *** The
// previous lane predicted the repair would take it to TWO. It takes it to
// ZERO, and zero is the truth by the boxes' own coordinates. A is `[0,2]^3`,
// B is `[1.75,3.75] x [0.5,2.5] x [1,3]`, and near `{y=2, z=1}` at
// `x in [1.75,2]` the quadrants of `(y-2, z-1)` are A-only, A-and-B, B-only,
// and EMPTY at `(y>2, z<1)`. The output edge bounds the empty quadrant, so its
// half-sheets are A's `y=2` wall on the **z<1** side - face 34, which already
// had both its ends - and B's `z=1` wall. Face 36 is the z>1 side and every
// interior point of it over that stretch is strictly inside B, so it owes no
// point at all. Both readings clear the odd list; only one is the geometry.
TEST(Retess, TheSecondPoseIsTheSameStatementThroughADifferentArm) {
  const b3pose::Pose* base = Find("dyadic.329");
  ASSERT_NE(base, nullptr);
  EXPECT_TRUE(b3pose::RunPose(*base).resolved);

  const Impl fine = InputOf("retess.dyadic.329.s1");
  ASSERT_EQ(fine.NumTri(), 96u);
  bool resolved = false;
  // Same three-build split as the test above, and for the same reason.
#ifdef MANIFOLD_DEBUG
  manifold::ParityTally tally;
  const std::string raise = b3pose::RunCatchingAssertion(
      [&] { manifold::RemoveOverlaps3D(fine, nullptr, &resolved, &tally); });
#ifdef MANIFOLD_ASSERT
  EXPECT_TRUE(raise.empty())
      << "the second pose raises again - it raised kFacePairSegmentParity "
         "until "
         "the delivery repair and kFaceBagsCloseIntoCycles until the "
         "output-vertex merge scope was fixed. Now: "
      << raise;
#else
  EXPECT_TRUE(raise.empty()) << raise;
  ASSERT_TRUE(tally.has_value());
  EXPECT_TRUE(tally->oddSourceEdges.empty());
  EXPECT_TRUE(tally->oddFacePairSegments.empty())
      << "THE REPAIR REGRESSED - these were (36,75) and (49,52) before it, and "
         "are "
      << PairsToString(tally->oddFacePairSegments);
#endif
#else
  manifold::RemoveOverlaps3D(fine, nullptr, &resolved);
#endif
  EXPECT_TRUE(resolved);

  // The shared source edge, exact, from the input's own coordinates.
  const int he36 = EdgeOfFaceInPlaneOf(fine, 36, 75);
  ASSERT_GE(he36, 0);
  EXPECT_EQ(fine.halfedge_.Pair(he36) / 3, 34);
  for (const int c : {0, 1, 2})
    EXPECT_EQ(HeightOverFace(fine, 36, Corner(fine, 34, c)), 0.0);

  // THE IN-PLANE ROW, which is the one the repair moved. `he 104` is that
  // shared edge and it pierces nothing - it LIES IN face 75's plane - so the
  // delivery is the along-the-edge rule's, and it names the exposed face 34
  // alone. Both directions asserted, so an empty answer reds.
  const std::vector<std::pair<int, int>> alongEdge =
      manifold::SegmentEndpointFacePairs(fine, 104, 75);
  EXPECT_TRUE(Has(alongEdge, std::pair<int, int>{34, 75}))
      << "delivery along the shared edge was " << PairsToString(alongEdge);
  EXPECT_FALSE(Has(alongEdge, std::pair<int, int>{36, 75}))
      << "THE REPAIR REGRESSED - the in-plane row delivers to face 36 again, "
         "which is strictly inside B over that stretch. Delivery was "
      << PairsToString(alongEdge);

  // THE OTHER END, and it is UNMOVED by the along-the-edge repair and asserted
  // so. `he 107` is face 35's diagonal and it pierces face 75's INTERIOR at
  // `(2,2,1)`, so it is an ordinary pierce and the along-the-edge rule does not
  // apply. That is the control which says that repair is scoped to its stratum
  // rather than to this pose.
  //
  // IT NO LONGER NAMES 35 (`cru-claude-safepair`, 2026-10-10). `(2,2,1)` is
  // the diagonal's own ENDPOINT, and graded in exact rationals face 35 meets
  // face 75 in that ONE POINT and nowhere else, while face 34 meets it in a
  // segment. The two-face rule handed `{35,75}` a phantom end only a
  // zero-length piece could pair; the point-contact withholding at the
  // ordinary fall-through drops it. `{34,75}` is still named.
  const std::vector<std::pair<int, int>> atEnd =
      manifold::SegmentEndpointFacePairs(fine, 107, 75);
  EXPECT_TRUE(Has(atEnd, std::pair<int, int>{34, 75})) << PairsToString(atEnd);
  EXPECT_FALSE(Has(atEnd, std::pair<int, int>{35, 75})) << PairsToString(atEnd);
  EXPECT_FALSE(Has(atEnd, std::pair<int, int>{36, 75})) << PairsToString(atEnd);
}

// ENV-DRIVEN SCAFFOLDING for the next lane - `B3_RETESS_POSE=<name>` prints the
// pose's crossing rows, and `B3_RETESS_FACES=a,b,c` prints those faces' corners
// and unnormalised normals. Grades nothing.
TEST(Retess, ThePoseIsPrinted) {
  const char* want = getenv("B3_RETESS_POSE");
  if (want == nullptr) GTEST_SKIP();
  const b3pose::Pose* pose = Find(want);
  ASSERT_NE(pose, nullptr) << want;
  const Impl in = b3pose::PoseInput(*pose);
  printf("%s: %zu tris, %zu verts\n", want, in.NumTri(), in.NumVert());
  const char* faces = getenv("B3_RETESS_FACES");
  if (faces != nullptr) {
    std::string s(faces);
    size_t at = 0;
    while (at < s.size()) {
      const size_t next = s.find(',', at);
      const int t = std::stoi(s.substr(at, next - at));
      printf("  face %3d :", t);
      for (const int c : {0, 1, 2}) {
        const vec3 p = Corner(in, t, c);
        printf(" (%g %g %g)", p.x, p.y, p.z);
      }
      const vec3 n = la::cross(Corner(in, t, 1) - Corner(in, t, 0),
                               Corner(in, t, 2) - Corner(in, t, 0));
      printf("  n=(%g %g %g)\n", n.x, n.y, n.z);
      at = next == std::string::npos ? s.size() : next + 1;
    }
  }
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  printf("  %zu crossing rows\n", x.p1q2.size());
  for (size_t k = 0; k < x.p1q2.size(); ++k)
    printf("  row %4zu he=%4d (face %3d) x face %3d x12=%2d pos=(%g %g %g)\n",
           k, x.p1q2[k][0], x.p1q2[k][0] / 3, x.p1q2[k][1], x.x12[k],
           x.v12[k].x, x.v12[k].y, x.v12[k].z);
}
