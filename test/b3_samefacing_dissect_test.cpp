// LANE SCAFFOLDING - cru-samefacing-dissect.
//
// The SAME-FACING coplanar case, dissected on the sharpest control pair in the
// corpus: `ulpladder.cluster.e0.k3` (rung tops at EXACTLY one height, a doubled
// same-facing sheet) FAILED, and `ulpladder.chain.e0.k3` - the same shape with
// the tops ONE ULP apart - PASSED. This binary prints what the operator itself
// raises, and nothing else; it grades nothing.
//
// BOTH ARMS PASS SINCE 2026-08-11 (`cru-survivor-build`), so the pair is no
// longer a CONTROL PAIR - it is a pair that agrees, which is what it should
// always have done. The prints and the counts are kept as the announcement if
// they ever disagree again; see the re-pin note on the first test.
#include <array>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "b3_shared_position_poses.h"
#include "b3_twin_hunter.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;

const b3pose::UlpLadderCase* Ladder(const std::string& name) {
  static const std::vector<b3pose::UlpLadderCase> cases =
      b3pose::UlpLadderCases();
  for (const b3pose::UlpLadderCase& c : cases)
    if (c.name == name) return &c;
  return nullptr;
}

std::string RaiseOf(const Impl& in, bool* resolved) {
  Impl out;
  return b3pose::RunCatchingAssertion(
      [&] { out = manifold::RemoveOverlaps3D(in, nullptr, resolved); });
}
}  // namespace

// THE WHOLE LADDER FAMILY, WITH THE RAISE NAMED PER CASE. The ledger's
// `ulpladder ok=24 fail=0` is re-derived here rather than read, so the arm
// split is this binary's own measurement.
//
// RE-PINNED 2026-08-11 by `cru-survivor-build`, `16/8` -> `24/0`, AND THE ARM
// SPLIT THIS TEST WAS BUILT TO SHOW IS GONE BECAUSE IT WAS FIXED. The eight
// `cluster` cases - the ones whose rung tops are at EXACTLY one height - used
// to fail `kFacePairSegmentParity` while the one-ulp-apart `chain` and `apart`
// arms passed. They now resolve, at symmetric difference exactly 0, because the
// walk crosses a coincident stack outermost-first by burial depth instead of in
// list order (`SURVIVOR-CHOICE-DESIGN.md`, `CoincidentSheetOrder` in
// `boolean_result.cpp`).
//
// THE TEST IS KEPT RATHER THAN DELETED and the equalities are its whole value
// now: they were the announcement that the cluster arm was broken, and they are
// the announcement if it breaks again. The per-case print above them still
// names the raise, so a partial regression says WHICH case and WHAT it raised.
TEST(SameFacing, TheClusterArmRaiseVersusTheChainArm) {
  int ok = 0;
  int fail = 0;
  for (const b3pose::UlpLadderCase& c : b3pose::UlpLadderCases()) {
    const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(c));
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << c.name;
    bool resolved = false;
    const std::string raised = RaiseOf(in, &resolved);
    (resolved ? ok : fail)++;
    printf("%-26s resolved=%d raise=[%s]\n", c.name.c_str(), resolved ? 1 : 0,
           raised.c_str());
  }
  printf("ulpladder ok=%d fail=%d\n", ok, fail);
  EXPECT_EQ(ok, 24);
  EXPECT_EQ(fail, 0);
}

// IS THE VARIABLE "THREE OR MORE SHEETS"? Three probes, built from the ladder's
// own box so nothing else changes: the rungs WITHOUT the post, the post with
// TWO coincident rungs, and the post with ONE rung (no coincidence at all).
TEST(SameFacing, ThePostIsTheVariableNotTheSheetCount) {
  const double H = 1.0;
  const double d = 0.015625;  // 2^-6
  const double u = 0.25;      // 2^-2
  const auto rung = [&](int j) {
    const double w = 0.5 + (j + 1) * d;
    return b3pose::LadderBox(vec3(-w, -w, H - (j + 1) * d), vec3(w, w, H));
  };
  const auto post = [&] {
    return b3pose::LadderBox(vec3(0.0, 0.0, 0.5 * H), vec3(u, u, 2.0 * H));
  };
  struct Probe {
    const char* name;
    bool withPost;
    int rungs;
    /// Hand the rungs to the operator LARGEST FIRST. A reordering of the parts
    /// is the same solid, so an answer that moves under it is an answer taken
    /// off the list order.
    bool reversed = false;
  };
  for (const Probe& p :
       {Probe{"rungs.only.k3", false, 3}, Probe{"post.k1", true, 1},
        Probe{"post.k2", true, 2}, Probe{"post.k3", true, 3},
        Probe{"post.k2.rev", true, 2, true},
        Probe{"post.k3.rev", true, 3, true}}) {
    b3pose::Pose pose;
    pose.name = p.name;
    if (p.withPost) pose.parts.push_back({post(), false});
    for (int i = 0; i < p.rungs; ++i)
      pose.parts.push_back({rung(p.reversed ? p.rungs - 1 - i : i), false});
    const Impl in = b3pose::PoseInput(pose);
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << p.name;
    bool resolved = false;
    const std::string raised = RaiseOf(in, &resolved);
    printf("%-16s resolved=%d raise=[%s]\n", p.name, resolved ? 1 : 0,
           raised.c_str());
  }
}

// TWO TWINS OF THE MINIMAL FAILING SHAPE (post + two coincident same-facing
// tops). A z MIRROR is the same solid seen from the other side, and moving the
// post OFF the tops' triangulation diagonal removes the graze while leaving the
// pierce. Either one moving the answer says what the decision is taken off.
TEST(SameFacing, TheMinimalShapeUnderAMirrorAndOffTheDiagonal) {
  const double H = 1.0;
  const double d = 0.015625;
  const double u = 0.25;
  const auto rung = [&](int j) {
    const double w = 0.5 + (j + 1) * d;
    return b3pose::LadderBox(vec3(-w, -w, H - (j + 1) * d), vec3(w, w, H));
  };
  const auto onDiag = [&] {
    return b3pose::LadderBox(vec3(0.0, 0.0, 0.5 * H), vec3(u, u, 2.0 * H));
  };
  // Four vertical edges, none of them on `y = x`, and every coordinate dyadic.
  const auto offDiag = [&] {
    return b3pose::LadderBox(vec3(0.0625, 0.125, 0.5 * H),
                             vec3(0.3125, 0.375, 2.0 * H));
  };
  struct Probe {
    const char* name;
    bool offDiagonal;
    bool mirror;
  };
  for (const Probe& p :
       {Probe{"post.k2", false, false}, Probe{"post.k2.zmirror", false, true},
        Probe{"post.k2.offdiag", true, false},
        Probe{"post.k2.offdiag.zmirror", true, true}}) {
    b3pose::Pose pose;
    pose.name = p.name;
    const auto place = [&](const manifold::Manifold& m) {
      return p.mirror ? m.Mirror(vec3(0.0, 0.0, 1.0)) : m;
    };
    pose.parts.push_back({place(p.offDiagonal ? offDiag() : onDiag()), false});
    for (int j = 0; j < 2; ++j) pose.parts.push_back({place(rung(j)), false});
    const Impl in = b3pose::PoseInput(pose);
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << p.name;
    bool resolved = false;
    const std::string raised = RaiseOf(in, &resolved);
    printf("%-24s resolved=%d raise=[%s]\n", p.name, resolved ? 1 : 0,
           raised.c_str());
  }
}

// THE DELIVERY RULE, READ OUT DIRECTLY on the pierce that has to choose. Same
// point, same source edge, three coincident faces - `SegmentEndpointFacePairs`
// is the shipped per-crossing decision and it does not answer alike for them.
TEST(SameFacing, TheGrazeDeliveryAtTheCoincidentTops) {
  const b3pose::UlpLadderCase* c = Ladder("ulpladder.cluster.e0.k3");
  ASSERT_NE(c, nullptr);
  const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(*c));
  ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
  // The indices below name this pose's own elements and nothing else, so they
  // are checked against the geometry before they are used - a retessellation
  // must make this test say so rather than read a different pair of faces.
  ASSERT_EQ(in.NumTri(), 48u);
  ASSERT_EQ(in.NumVert(), 32u);
  for (const int face : {12, 13, 14})
    for (const int corner : {0, 1, 2})
      ASSERT_EQ(in.vertPos_[in.halfedge_.Start(3 * face + corner)].z, 1.0)
          << "face " << face << " is no longer a coincident top";
  for (const int edge : {97, 129}) {
    ASSERT_EQ(in.vertPos_[in.halfedge_.Start(edge)].x, 0.0) << edge;
    ASSERT_EQ(in.vertPos_[in.halfedge_.End(edge)].x, 0.0) << edge;
    for (const int face : {12, 13, 14}) {
      const std::vector<std::pair<int, int>> pairs =
          manifold::SegmentEndpointFacePairs(in, edge, face);
      printf("SegmentEndpointFacePairs(edge=%d, face=%d) ->", edge, face);
      for (const auto& q : pairs) printf(" (%d,%d)", q.first, q.second);
      printf("   inPlane=%d\n",
             b3pose::EdgeLiesInFacePlane(in, edge, face) ? 1 : 0);
    }
  }
}

TEST(SameFacing, TheCopFlipSameRaise) {
  for (const b3pose::Pose& p : b3pose::CoplanarAdversaryPoses()) {
    if (p.name.rfind("cop.flip.same", 0) != 0 &&
        p.name.rfind("cop.three.up", 0) != 0)
      continue;
    const Impl in = b3pose::PoseInput(p);
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
    bool resolved = false;
    const std::string raised = RaiseOf(in, &resolved);
    printf("%-26s resolved=%d raise=[%s]\n", p.name.c_str(), resolved ? 1 : 0,
           raised.c_str());
  }
}

// ---------------------------------------------------------------------------
// COLLINEAR SAME-FACING DIAGONALS - `cru-silent-hunt`, 2026-08-16.
//
// TWO `Cube(2)`s, 24 triangles, every coordinate on a quarter grid. The
// moving one is at `d = (-1.5, 0, 1.5)`, so the two solids overlap in a
// `0.5 x 2 x 0.5` corner block and their `y = 0` and `y = 2` faces are
// COPLANAR AND SAME-FACING with a partly shared footprint.
//
// THE VARIABLE IS THE TRIANGULATION DIAGONAL, not the coplanarity. The
// stationary cube's `y = 0` quad is split from `(0,0,2)` to `(2,0,0)`, the
// line `x + z = 2`. The moving one's is split from `(d.x, 0, d.z + 2)` to
// `(d.x + 2, 0, d.z)`, the line `x + z = d.x + d.z + 2`. **The two diagonals
// are COLLINEAR exactly when `d.x + d.z == 0`**, and that line then runs
// corner to corner across the shared footprint. `TheDiagonalsMustBeCollinear`
// below is the ladder that says so.
//
// FIXED BY `998e9592` (`overlap: qualify chart-zero rim delivery repair`),
// LANDED 2026-08-18 - AFTER this fixture and `cru-antidiag`'s isometry orbit
// were both committed. Before that repair the operator raised
// `kFacePairSegmentParity` with two odd pairs, both a coincident same-facing
// pair in `y = 0`: `{2,12}` and `{5,14}`, the two halves of each cube's
// `y = 0` quad against the two halves of the other's (measured with a
// `ParityTally` in `MANIFOLD_DEBUG` with assertions off, where both parity
// loops complete). `998e9592` qualifies the retained chart-zero row by
// `SegmentEndpoints::CutsItsEdge` and, where the edge lies in the partner
// face's plane, by `InPlaneSegment::AlongRim` (`InPlaneMeet`), which is
// exactly the same-facing rim configuration this pose exercises. Re-measured
// 2026-08-18 by `cru-claude-repin3`: all five on-line magnitudes now resolve
// at `vol == truth` exactly (`sym = 0`), so the ladder below is re-pinned to
// match rather than left failing.
//
// AND THE FIX CLOSES THE WHOLE ORBIT, NOT JUST THE MIRROR HALF. Before the
// repair this was also an EQUIVARIANCE DEFECT: `TheMirrorOfThisPoseResolves`
// ran the same pose through an exact mirror (a signed permutation, so every
// coordinate transforms exactly at every scale) and only the mirror resolved
// - five of the twelve isometries in the orbit (`mirror.x`, `mirror.z`,
// `half.x`, `half.z`, `quarter.y`) flipped the answer while the base and the
// other six did not. After `998e9592` all twelve isometries resolve, at
// `sym == 0` and the same truth volume - see
// `TheIsometryOrbitOfTheCollinearWitness`, re-pinned to the full orbit.
//
// THE PRODUCER'S OWN ROW PLACEMENT DID NOT CHANGE, AND THAT IS THE
// CORRECTION TO THE ORIGINAL PREDICTION. `SelfIntersect12` still redistributes
// the shared-diagonal rows asymmetrically between the base and its mirror
// (`TheProducerRedistributesRowsAlongTheSharedDiagonal`, still `EXPECT_NE`
// and still passing unmodified) - `998e9592` repaired the CONSUMER's
// handling of that asymmetry, not the producer's equivariance. The two pins
// were predicted to red together; they did not, and the correction is
// recorded at that test.
//
// WHY NO COMMITTED POSE CARRIED IT AT THE TIME THIS FIXTURE WAS BUILT.
// `DyadicPoses` builds its pairs at `d = 0.25 * (i, j, k)` with
// `i, j, k >= 0`, so a two-cube pose can never have `d.x + d.z == 0` with
// `d != 0`. `cru-antidiag` later widened the corpus with a second offset
// octant (`AntiDiagonalPoses`) that reaches most of this orientation of the
// class; the exact `d = (-1.5, 0, 1.5)` witness here still falls outside
// both grids (`k` up to 4 quarter-steps there, `t = 1.5` needs 6).
namespace {

b3pose::Pose CollinearDiagonalPose(manifold::vec3 d) {
  return b3pose::Pose{
      "samefacing.collinear",
      {{manifold::Manifold::Cube(vec3(2.0)), false},
       {manifold::Manifold::Cube(vec3(2.0)).Translate(d), false}}};
}

}  // namespace

// THE LADDER. Two distinct values of every field it distinguishes: before
// `998e9592` the failing arm was the whole line `d.x + d.z == 0` while the
// resolving arm moved off it in each of the three axes separately. Both arms
// resolve at the exact truth now, so the ladder is kept as a REGRESSION PIN
// on the whole line rather than deleted - see the class comment above.
TEST(SameFacing, TheDiagonalsMustBeCollinear) {
  // ON the line, so the two same-facing diagonals coincide. Resolves at the
  // exact truth since `998e9592` (measured 2026-08-18 by `cru-claude-repin3`,
  // sym == 0 at every magnitude).
  for (const double t : {0.5, 1.0, 1.25, 1.5, 1.75}) {
    const b3pose::PoseRecord rec =
        b3pose::RunPose(CollinearDiagonalPose(vec3(-t, 0.0, t)));
    ASSERT_FALSE(rec.Raised())
        << "d = (" << -t << ", 0, " << t << ") " << rec.raisedAt;
    EXPECT_TRUE(rec.resolved) << "d = (" << -t << ", 0, " << t << ")";
    EXPECT_FALSE(rec.wrong) << "d = (" << -t << ", 0, " << t
                            << ") sym = " << rec.symmetricDifference;
    EXPECT_EQ(rec.volume, rec.truthVolume)
        << "d = (" << -t << ", 0, " << t << ")";
    // The pose has to stay a REAL overlap or the arm grades nothing.
    EXPECT_LT(rec.truthVolume, 16.0);
    EXPECT_GT(rec.truthVolume, 8.0);
  }
  // OFF the line by one quarter-grid step, in each axis in turn. All resolve
  // at the exact truth, so the variable is the collinearity and not the
  // coplanarity, the overlap, or the corner.
  const manifold::vec3 off[] = {
      vec3(-1.5, 0.0, 1.25), vec3(-1.5, 0.0, 1.75), vec3(-1.25, 0.0, 1.5),
      vec3(-1.75, 0.0, 1.5), vec3(-1.5, 0.25, 1.5), vec3(-1.5, 0.5, 1.5),
  };
  for (const manifold::vec3& d : off) {
    const b3pose::PoseRecord rec = b3pose::RunPose(CollinearDiagonalPose(d));
    ASSERT_FALSE(rec.Raised())
        << "d = (" << d.x << ", " << d.y << ", " << d.z << ") " << rec.raisedAt;
    EXPECT_TRUE(rec.resolved)
        << "d = (" << d.x << ", " << d.y << ", " << d.z << ")";
    EXPECT_FALSE(rec.wrong) << "d = (" << d.x << ", " << d.y << ", " << d.z
                            << ") sym = " << rec.symmetricDifference;
  }
}

// THE EQUIVARIANCE ARM. Before `998e9592` an exact mirror of the failing pose
// resolved while the base did not, so no property of the geometry explained
// the failure. After the repair both the base and its mirror resolve, at the
// same truth volume and symmetric difference 0 - kept as a REGRESSION PIN in
// both directions: the base refusing again is the operator getting worse on
// an input it answers correctly today, and the mirror refusing while the
// base resolves is the same asymmetry reappearing with the sign flipped.
TEST(SameFacing, TheMirrorOfThisPoseResolves) {
  const b3pose::Pose base = CollinearDiagonalPose(vec3(-1.5, 0.0, 1.5));
  const b3twin::TwinTransform mirror =
      b3twin::Isometry("mirror.x", 0, 1, 2, -1, 1, 1);
  const b3pose::Pose twin = b3twin::Transformed(base, mirror);

  // THE TRANSFORM IS EXACT AS A MESH, asserted rather than assumed. Without
  // this the arm could pass on a re-triangulated input and prove nothing.
  const b3twin::InputCheck check = b3twin::CheckInput(base, mirror);
  EXPECT_TRUE(check.exact);
  EXPECT_TRUE(check.moved);
  const Impl a = b3pose::PoseInput(base);
  const Impl b = b3pose::PoseInput(twin);
  ASSERT_EQ(a.NumTri(), b.NumTri());
  ASSERT_EQ(a.NumVert(), b.NumVert());
  std::set<std::array<double, 3>> reflected, got;
  for (size_t i = 0; i < a.NumVert(); ++i)
    reflected.insert({-a.vertPos_[i].x, a.vertPos_[i].y, a.vertPos_[i].z});
  for (size_t i = 0; i < b.NumVert(); ++i)
    got.insert({b.vertPos_[i].x, b.vertPos_[i].y, b.vertPos_[i].z});
  EXPECT_EQ(reflected, got) << "the twin is not the exact mirror image";

  // AND THE PRECONDITION SURVIVES THE MIRROR. Both `y = 0` quads of the twin
  // are still split along ONE line, so the twin is the same configuration and
  // not an easier one. `x + z` is constant on the base's diagonal and `z - x`
  // on the twin's, which is the only thing the mirror changed.
  // The diagonal of a split quad is the triangle's HYPOTENUSE, the corner
  // pair furthest apart; the two halves of one quad share it, so both report
  // the same line. `x + z` is constant along the base's and `z - x` along the
  // mirror's, and that constant is the only thing the mirror changed.
  const auto diagonalLines = [](const Impl& m, bool mirrored) {
    std::set<double> lines;
    for (size_t t = 0; t < m.NumTri(); ++t) {
      vec3 v[3];
      bool flat = true;
      for (int c = 0; c < 3; ++c) {
        v[c] = m.vertPos_[m.halfedge_.Start(3 * t + c)];
        if (v[c].y != 0.0) flat = false;
      }
      if (!flat) continue;
      int best0 = 0, best1 = 1;
      double far = -1.0;
      for (int c = 0; c < 3; ++c) {
        const int e = (c + 1) % 3;
        const vec3 diff = v[e] - v[c];
        const double d2 = diff.x * diff.x + diff.y * diff.y + diff.z * diff.z;
        if (d2 > far) far = d2, best0 = c, best1 = e;
      }
      const auto line = [mirrored](const vec3& q) {
        return mirrored ? q.z - q.x : q.z + q.x;
      };
      EXPECT_EQ(line(v[best0]), line(v[best1]))
          << "face " << t << " is not a half of an axis-aligned quad";
      lines.insert(line(v[best0]));
    }
    return lines;
  };
  const std::set<double> baseLines = diagonalLines(a, false);
  const std::set<double> twinLines = diagonalLines(b, true);
  EXPECT_EQ(baseLines, std::set<double>{2.0})
      << "the base's two y = 0 quads are no longer split on one line";
  EXPECT_EQ(twinLines, std::set<double>{2.0})
      << "the mirror's two y = 0 quads are no longer split on one line";

  // THE CLAIM. Same solid, exact isometry, and (since `998e9592`) the same
  // answer.
  const b3pose::PoseRecord baseRec = b3pose::RunPose(base);
  const b3pose::PoseRecord twinRec = b3pose::RunPose(twin);
  ASSERT_FALSE(baseRec.Raised()) << baseRec.raisedAt;
  EXPECT_TRUE(baseRec.resolved)
      << "the base stopped resolving - the ladder should show the same "
         "regression";
  EXPECT_FALSE(baseRec.wrong) << "sym = " << baseRec.symmetricDifference;
  ASSERT_FALSE(twinRec.Raised()) << twinRec.raisedAt;
  EXPECT_TRUE(twinRec.resolved)
      << "the mirror stopped resolving - the base/mirror asymmetry this arm "
         "was built to catch is back, with the sign flipped from before "
         "998e9592";
  EXPECT_FALSE(twinRec.wrong) << "sym = " << twinRec.symmetricDifference;
  EXPECT_EQ(baseRec.truthVolume, twinRec.truthVolume);
}

// THE PRODUCER IS WHERE IT COMES APART, AND THIS NAMES THE ROW COUNT.
//
// `SelfIntersect12` emits 20 rows for this pose and 20 for its exact
// mirror, so the TOTAL is equivariant. What is not is WHERE they land. The
// shared footprint of the two `y = 0` quads is `x [0, 0.5] x z [1.5, 2]`, and
// the collinear diagonal runs corner to corner across it through the two
// corners that are VERTICES: `(0, 0, 2)`, the stationary cube's own corner
// lying inside the moving cube's quad, and `(0.5, 0, 1.5)`, the moving cube's
// corner lying inside the stationary one's.
//
// MIRROR THIS POSE'S CROSSING POINTS AND COMPARE THEM WITH THE MIRRORED
// POSE'S. Eight of the ten distinct points agree with the same multiplicity.
// The two on the diagonal do not: this pose puts THREE rows at the
// stationary cube's corner and TWO at the moving cube's, and the mirror puts
// ONE and FOUR. Five rows either way, redistributed between the two ends of
// the same segment by nothing but the sign of that segment's slope in the
// chart.
//
// SAMPLE SIZE: one pose and its mirror. This is a witness, not a law about
// the producer - see `one-instance-is-not-a-law`.
//
// PINNED AS UNEQUAL, AND STILL UNEQUAL AFTER `998e9592`. That repair fixed
// `TheDiagonalsMustBeCollinear` and `TheIsometryOrbitOfTheCollinearWitness`
// (both now resolve at the exact truth) WITHOUT touching this producer's row
// placement - measured 2026-08-18 by `cru-claude-repin3`, this test still
// passes unmodified at the same 3/2 vs 1/4 split. THE ORIGINAL PREDICTION
// BELOW WAS WRONG: the repair is in the CONSUMER (`SegmentEndpointDelivery`
// qualifying which chart-zero row it retains by `CutsItsEdge` and
// `InPlaneSegment::AlongRim`), which makes `RemoveOverlaps3D` robust to this
// asymmetric row placement rather than removing the asymmetry. The two pins
// were expected to red together; only one did. When the producer itself is
// eventually made equivariant here, the two multisets will agree and the
// `EXPECT_NE` below reds - make it an `EXPECT_EQ` then.
TEST(SameFacing, TheProducerRedistributesRowsAlongTheSharedDiagonal) {
  const b3pose::Pose base = CollinearDiagonalPose(vec3(-1.5, 0.0, 1.5));
  const b3pose::Pose twin = b3twin::Transformed(
      base, b3twin::Isometry("mirror.x", 0, 1, 2, -1, 1, 1));
  const auto points = [](const b3pose::Pose& p, bool reflect) {
    const Impl in = b3pose::PoseInput(p);
    const manifold::Intersections x = manifold::SelfIntersect12(in);
    std::multiset<std::array<double, 3>> out;
    for (size_t k = 0; k < x.v12.size(); ++k)
      out.insert({reflect ? -x.v12[k].x : x.v12[k].x, x.v12[k].y, x.v12[k].z});
    return out;
  };
  const std::multiset<std::array<double, 3>> reflected = points(base, true);
  const std::multiset<std::array<double, 3>> got = points(twin, false);

  // The totals ARE equivariant, so an unequal multiset is a redistribution
  // and not a lost or invented row. Stated first because it is what makes the
  // inequality below mean something narrower than "the lists differ".
  ASSERT_EQ(reflected.size(), 20u);
  ASSERT_EQ(got.size(), 20u);

  const std::array<double, 3> stationaryCorner = {0.0, 0.0, 2.0};
  const std::array<double, 3> movingCorner = {-0.5, 0.0, 1.5};
  EXPECT_EQ(reflected.count(stationaryCorner), 3u);
  EXPECT_EQ(reflected.count(movingCorner), 2u);
  EXPECT_EQ(got.count(stationaryCorner), 1u);
  EXPECT_EQ(got.count(movingCorner), 4u);
  EXPECT_EQ(reflected.count(stationaryCorner) + reflected.count(movingCorner),
            got.count(stationaryCorner) + got.count(movingCorner))
      << "the redistribution stopped being a redistribution - a row was lost "
         "or invented on the shared diagonal, which is a different defect";

  // And every OTHER point agrees, so the diagonal is the whole difference.
  std::multiset<std::array<double, 3>> restReflected, restGot;
  for (const auto& q : reflected)
    if (q != stationaryCorner && q != movingCorner) restReflected.insert(q);
  for (const auto& q : got)
    if (q != stationaryCorner && q != movingCorner) restGot.insert(q);
  EXPECT_EQ(restReflected, restGot)
      << "the mirror now disagrees somewhere OTHER than the shared diagonal";

  EXPECT_NE(reflected, got)
      << "the producer is equivariant on this pose now - if that is a fix, "
         "make this EXPECT_EQ and read cru-silent-hunt-notebook.md";
}

// THE WHOLE ISOMETRY ORBIT OF THE 24-TRIANGLE WITNESS - `cru-antidiag`,
// 2026-08-16, promoting `cru-silent-hunt`'s measurement out of its notebook.
//
// A READ-ONLY LANE'S PROOF DIES WITH ITS WORKTREE
// ([[a-fixture-that-proves-something-must-be-committed]]). That lane measured
// FIVE exact isometries of `d = (-1.5, 0, 1.5)` flipping the answer to
// `resolved` at the exact truth, two of them PROPER ROTATIONS, and committed
// only `mirror.x`. This is the whole orbit, so the equivariance claim is a
// gate rather than a sentence.
//
// WHAT MAKES IT AN EQUIVARIANCE CLAIM AND NOT A LUCKY TRANSFORM. Every entry
// of `b3twin::DefaultSweep()` with kind `kIsometry` is a SIGNED PERMUTATION -
// exact in binary64 at every scale, with no rounding available - and each is
// asserted `exact` and `moved` here rather than assumed. So all twelve twins
// are the SAME SOLID re-addressed, and each carries the same number of
// coincident planes whose two quads are split on ONE line: the transform maps
// collinear lines to collinear lines, so `CollinearPlanes` below must read the
// same integer on every twin as on the base. If it ever does not, the twin has
// stopped being the same configuration and the arm is grading something else.
//
// AND THE TRUTH VOLUME IS ASSERTED EQUAL ON EVERY TWIN, which is the second
// half of "same solid": a transform that changed the solid would make a
// resolving twin meaningless.
//
// THE LIST IS PINNED BY NAME, NEVER BY COUNT. A count moves with the sweep;
// the list says WHICH. Both directions red: an isometry joining the resolving
// set is the fix arriving (or a regression of a control), and one leaving it
// is the operator getting worse on an input it answers correctly today.
//
// UPDATE, 2026-08-18 - `998e9592` (`overlap: qualify chart-zero rim delivery
// repair`) IS THE FIX THIS COMMENT PREDICTED, AND IT CLOSES THE WHOLE ORBIT.
// Re-measured by `cru-claude-repin3`: all twelve isometries now resolve, each
// at `sym == 0` and the same truth volume as the base - not only the five
// this fixture originally pinned. The base itself also now resolves (see
// `TheDiagonalsMustBeCollinear`), so the list below moves from the five
// mirror/rotation names to the full twelve, base included. See the class
// comment above `CollinearDiagonalPose` for what `998e9592` changed and why
// it reaches the whole orbit rather than one reflection of it.
namespace {

/// The number of axis-aligned planes carrying at least four flat triangles
/// whose shared hypotenuses all lie on ONE line. On this pose that is the
/// degeneracy itself: two coincident same-facing quads split corner to corner
/// on the same line.
///
/// A STRUCTURAL COUNT, NOT A RE-DERIVATION OF THE OPERATOR'S ANSWER
/// ([[check-well-formedness-not-correctness]]). It reads `vertPos_` and
/// nothing else, so it cannot fail the same way the operator does.
int CollinearPlanes(const Impl& m) {
  // key: (axis, plane value) -> the lines its triangles' hypotenuses lie on,
  // each as (is the line `u + w = c` rather than `u - w = c`, c).
  std::map<std::pair<int, double>, std::set<std::pair<bool, double>>> planes;
  std::map<std::pair<int, double>, int> counts;
  for (size_t t = 0; t < m.NumTri(); ++t) {
    vec3 v[3];
    for (int c = 0; c < 3; ++c) v[c] = m.vertPos_[m.halfedge_.Start(3 * t + c)];
    int axis = -1;
    for (int a = 0; a < 3; ++a)
      if (v[0][a] == v[1][a] && v[1][a] == v[2][a]) axis = a;
    if (axis < 0) continue;  // not flat in any axis
    int b0 = 0, b1 = 1;
    double far = -1.0;
    for (int c = 0; c < 3; ++c) {
      const int e = (c + 1) % 3;
      const vec3 df = v[e] - v[c];
      const double d2 = df.x * df.x + df.y * df.y + df.z * df.z;
      if (d2 > far) far = d2, b0 = c, b1 = e;
    }
    const int u = (axis + 1) % 3, w = (axis + 2) % 3;
    const std::pair<int, double> key(axis, v[0][axis]);
    ++counts[key];
    if (v[b0][u] + v[b0][w] == v[b1][u] + v[b1][w])
      planes[key].insert({true, v[b0][u] + v[b0][w]});
    else if (v[b0][u] - v[b0][w] == v[b1][u] - v[b1][w])
      planes[key].insert({false, v[b0][u] - v[b0][w]});
  }
  int collinear = 0;
  for (const auto& p : planes)
    if (counts[p.first] >= 4 && p.second.size() == 1) ++collinear;
  return collinear;
}

}  // namespace

TEST(SameFacing, TheIsometryOrbitOfTheCollinearWitness) {
  const b3pose::Pose base = CollinearDiagonalPose(vec3(-1.5, 0.0, 1.5));
  const Impl baseIn = b3pose::PoseInput(base);
  ASSERT_EQ(baseIn.NumTri(), 24u) << "the witness is 24 triangles";
  const int baseCollinear = CollinearPlanes(baseIn);
  ASSERT_EQ(baseCollinear, 1)
      << "the witness has exactly ONE coincident plane whose two quads are "
         "split on one line - if this moved, the fixture stopped carrying the "
         "class";

  // THE ARM IS WRITTEN ON `resolved` AND NEVER ON `Raised()`, WHICH IS THE
  // DIFFERENCE BETWEEN THE THREE BUILDS. A pose that fails an assertion RAISES
  // in DEBUG+ASSERT and merely returns `resolved = false` in Release and in
  // DEBUG/no-assert, so an `ASSERT_FALSE(rec.Raised())` anywhere a pose is
  // expected to FAIL reds in exactly one of the three configurations. This
  // test carried that defect for one commit and the assert build found it
  // (preamble 8.842). `truthVolume` is safe either way - `RunPose` reads the
  // truth first and unconditionally, precisely so a fixture can keep its own
  // "the isometry did not change the solid" check in both configurations.
  const b3pose::PoseRecord baseRec = b3pose::RunPose(base);
  ASSERT_FALSE(baseRec.Raised()) << baseRec.raisedAt;
  EXPECT_TRUE(baseRec.resolved)
      << "the base stopped resolving - see TheDiagonalsMustBeCollinear";
  EXPECT_FALSE(baseRec.wrong) << "sym = " << baseRec.symmetricDifference;
  EXPECT_EQ(baseRec.truthVolume, 15.5);

  std::vector<std::string> resolving;
  int graded = 0;
  for (const b3twin::TwinTransform& t : b3twin::DefaultSweep()) {
    if (t.kind != b3twin::TwinKind::kIsometry) continue;
    ++graded;
    // EXACT AND NOT VACUOUS, asserted rather than assumed.
    const b3twin::InputCheck check = b3twin::CheckInput(base, t);
    EXPECT_TRUE(check.exact) << t.name << ": the isometry rounded a coordinate";
    EXPECT_TRUE(check.moved) << t.name;

    const b3pose::Pose twin = b3twin::Transformed(base, t);
    const Impl twinIn = b3pose::PoseInput(twin);
    EXPECT_EQ(twinIn.NumTri(), baseIn.NumTri()) << t.name;
    EXPECT_EQ(twinIn.NumVert(), baseIn.NumVert()) << t.name;
    // THE DEGENERACY SURVIVES. A signed permutation maps collinear lines to
    // collinear lines, so this MUST hold - and it is what would say a twin
    // had become an easier configuration if it ever did not.
    EXPECT_EQ(CollinearPlanes(twinIn), baseCollinear) << t.name;

    const b3pose::PoseRecord rec = b3pose::RunPose(twin);
    EXPECT_EQ(rec.truthVolume, baseRec.truthVolume)
        << t.name << ": the twin is not the same solid";
    if (rec.resolved) {
      EXPECT_FALSE(rec.wrong)
          << t.name
          << ": resolves and is WRONG, sym = " << rec.symmetricDifference;
      EXPECT_EQ(rec.symmetricDifference, 0.0) << t.name;
      resolving.push_back(t.name);
    }
  }
  EXPECT_EQ(graded, 12) << "DefaultSweep's isometry count moved";

  // THE LIST, BY NAME. Before `998e9592` only five of the twelve resolved
  // (`mirror.x`, `mirror.z`, `half.x`, `half.z`, `quarter.y`) while the base
  // and the other seven refused - see the class comment above
  // `CollinearDiagonalPose`. After the repair all twelve resolve, in
  // `b3twin::DefaultSweep()`'s own order, so this list is now the full orbit
  // rather than a proper subset of it.
  const std::vector<std::string> expected = {
      "mirror.x", "mirror.y",  "mirror.z",  "point",     "half.x", "half.y",
      "half.z",   "quarter.x", "quarter.y", "quarter.z", "cycle",  "swap.xy"};
  EXPECT_EQ(resolving, expected) << [&] {
    std::string s = "resolving isometries are now:";
    for (const std::string& n : resolving) s += " " + n;
    return s;
  }();
}

// ---------------------------------------------------------------------------
// THE TILTED COPLANAR CONTACT - `cru-claude-tilted`, 2026-08-20.
//
// WHY IT IS HERE. `cru-claude-multiproof` established the coincident-contact
// multiplicity `m = wMinus - wPlus = 1 + #same-facing - #opposite-facing` on
// 216,216 of 216,216 halfedges over 1,591 poses, and then stated the limit of
// its own instrument in its own words: **"every coincident contact I graded is
// AXIS-ALIGNED, because every graded part is an axis-aligned box. A tilted
// coplanar contact is measured nowhere."** Every contact plane in every
// committed family is perpendicular to an axis - `CoplanarAdversaryPoses`
// permutes its contact plane through x, y and z and that is the whole spread.
// These tests are that class, measured.
//
// THE CONSTRUCTION, AND WHY IT IS EXACT. The tilt is an INTEGER SHEAR of
// determinant +1:
//
//     M(x, y, z) = (x + z, y - x, -y)
//
// with columns `(1,-1,0)`, `(0,1,-1)`, `(1,0,0)` - the images of the three
// basis vectors. Two facts do all the work:
//
//   * EVERY COORDINATE STAYS AN INTEGER. Each output coordinate is a sum of
//     input coordinates with coefficients in `{-1, 0, +1}`, so on an
//     integer-cornered box it is an integer of magnitude at most 8 here.
//     Integers that small are exactly representable in binary64 and every
//     product and sum forming them is exact, so NOTHING IS ROUNDED INTO
//     COINCIDENCE. This is the lattice-plane route, not a rotation: a
//     Pythagorean-triple rotation like `(3/5, -4/5)` is NOT representable in
//     binary64 (its entries are not dyadic), so it would have to round and the
//     contact would be coplanar only to within that rounding, which is a
//     different experiment.
//   * `det M = +1`, so the map is unimodular. Volume is preserved EXACTLY, the
//     orientation does not flip, and the truth volume of a tilted pose is the
//     integer truth volume of the axis-aligned pose it is the image of. That
//     makes every tilted pose here the TWIN of an axis-aligned one, differing
//     by a transform that cannot change the answer.
//
// WHERE THE CONTACT PLANE GOES. `cross((1,-1,0), (0,1,-1)) = (1,1,1)`, so the
// image of the axis-aligned plane `z = c` is `x + y + z = c` - a plane with NO
// zero normal component, which is the definition of not axis-aligned here. All
// three base poses put their coincident contact in a plane `z = c`, so all
// three tilted contacts lie in `x + y + z = c`.
//
// WHAT THE ORACLE IS. The exact winding oracle is `cru-claude-multiproof`'s,
// generalised from "count the axis-aligned boxes containing the point" to
// "count the CONVEX components containing the point", read off the input's own
// integer corners. It is integer arithmetic throughout - no epsilon, no band,
// no tolerance - which is legitimate because it decides a STRUCTURAL FACT
// ABOUT THE INPUT ([[certified-bounds-not-exact-oracles]]). The query point is
// multiproof's three-infinitesimal in-face limit
//
//     q(s, t, r) = sv + s*u + t*w + r*(+/- n),   s >> t >> r > 0
//
// with `u` the halfedge, `w` the in-plane vector to the face's third corner
// and `n` the source normal. `(u, w, n)` is a basis, so every sign is decided
// by the first nonzero coefficient and the oracle is TOTAL: no ill-posed
// reading, no tie, nothing to break.
// ---------------------------------------------------------------------------
namespace tilted {

using manifold::Manifold;
using manifold::mat3x4;

/// The shear, by columns: the images of `x`, `y` and `z`, then no translation.
inline mat3x4 Shear() {
  return mat3x4(vec3(1, -1, 0), vec3(0, 1, -1), vec3(1, 0, 0), vec3(0, 0, 0));
}

/// The normal of the image of every plane `z = c`, as an integer vector.
inline vec3 ContactNormal() { return vec3(1, 1, 1); }

/// `M^{-1}`, which is integer because `det M = 1`:
///
///     M^{-1}(X, Y, Z) = (-Y - Z, -Z, X + Y + Z)
///
/// Sums of three small integers, so it is exact in binary64 like `M` itself.
/// It exists to ask whether the two members of a twin carry the same geometry
/// in the same ORDER, which is a different question from whether they carry the
/// same geometry.
inline vec3 Unshear(const vec3& p) {
  return vec3(-p.y - p.z, -p.z, p.x + p.y + p.z);
}

inline Manifold Block(vec3 lo, vec3 hi, bool tilt) {
  const Manifold box = Manifold::Cube(hi - lo).Translate(lo);
  return tilt ? box.Transform(Shear()) : box;
}

/// One two-part case, with its EXACT truth volume as an integer. The tilt does
/// not move it (`det M = 1`), so one number serves both members of the twin.
struct Case {
  const char* name;
  vec3 aLo, aHi, bLo, bHi;
  double truth;
  /// What the contact is, for the reader: `+1` the two coincident sheets face
  /// the same way, `-1` they oppose.
  int facing;
  /// *** A `flatResolves` FIELD STOOD HERE AND IS DELETED 2026-08-24
  /// (`cru-claude-grazeface`). *** It said which axis-aligned twin resolves,
  /// and `partial` was the one that did not - the frame dependence pinned by
  /// `TheAxisAlignedTwinOfThePartialContactAgreesWithTheTiltedOne`. All three
  /// axis-aligned members resolve now, so the field had ONE value across the
  /// whole table and a field with one value grades nothing
  /// ([[a-degenerate-fixture-cannot-see-its-defect-class]]). Both members of
  /// every twin are asserted to resolve at the exact truth instead, which is
  /// the stronger statement.
};

inline const std::vector<Case>& Cases() {
  // `same` is `cop.flip.same.z`'s own geometry - the two `z = 2` walls are
  // exactly coincident and SAME-facing, with the small footprint strictly
  // inside the large one, and the parts genuinely overlap in an 8-unit block.
  // `opp` is two cubes stacked on `z = 2`, the whole square shared with
  // OPPOSING normals. `partial` is the same stack slid diagonally so the
  // contact covers only part of either face - the configuration that refuted
  // multiproof's Proposition C, now tilted.
  static const std::vector<Case> cases = {
      {"same", {0, 0, 0}, {4, 4, 2}, {1, 1, -2}, {3, 3, 2}, 40.0, +1},
      {"opp", {0, 0, 0}, {2, 2, 2}, {0, 0, 2}, {2, 2, 4}, 16.0, -1},
      {"partial", {0, 0, 0}, {2, 2, 2}, {1, 1, 2}, {3, 3, 4}, 16.0, -1},
  };
  return cases;
}

inline b3pose::Pose MakePose(const Case& c, bool tilt) {
  return b3pose::Pose{
      std::string(tilt ? "tilted." : "flat.") + c.name,
      {{Block(c.aLo, c.aHi, tilt), false}, {Block(c.bLo, c.bHi, tilt), false}}};
}

// --- the exact integer oracle ---------------------------------------------

using I3 = std::array<int64_t, 3>;

inline I3 Sub(const I3& a, const I3& b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline int64_t Dot(const I3& a, const I3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline I3 Cross(const I3& a, const I3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}
inline bool IsZero(const I3& a) { return a[0] == 0 && a[1] == 0 && a[2] == 0; }

/// The sign of `c0 + s*c1 + t*c2 + r*c3` for `s >> t >> r > 0`: the sign of the
/// first nonzero coefficient. Zero only when every coefficient is zero, and
/// every caller below argues why that cannot happen.
inline int LexSign(int64_t c0, int64_t c1, int64_t c2, int64_t c3) {
  for (const int64_t v : {c0, c1, c2, c3})
    if (v != 0) return v > 0 ? 1 : -1;
  return 0;
}

/// A point written as `base + s*cs + t*ct + r*cr`, `s >> t >> r > 0`.
struct LexPoint {
  I3 base{}, cs{}, ct{}, cr{};
};

/// The input's own integer geometry. `ok` is false when any coordinate is not
/// an exact integer of small magnitude, which is what makes the integer
/// arithmetic below legitimate rather than assumed.
struct ExactMesh {
  bool ok = true;
  bool convex = true;
  int numComp = 0;
  std::vector<std::array<I3, 3>> corner;
  std::vector<I3> normal;
  std::vector<int> comp;
};

inline ExactMesh Read(const Impl& in) {
  ExactMesh m;
  const int numTri = static_cast<int>(in.NumTri());
  m.corner.resize(numTri);
  m.normal.resize(numTri);
  for (int t = 0; t < numTri; ++t) {
    for (const int i : {0, 1, 2}) {
      const vec3& p = in.vertPos_[in.halfedge_.Start(3 * t + i)];
      for (const int k : {0, 1, 2}) {
        // EXACT INTEGER OR NOTHING. A non-integer coordinate would make every
        // determinant below a rounding rather than a fact, so the oracle
        // refuses rather than approximating.
        if (p[k] != std::floor(p[k]) || std::abs(p[k]) > 1024.0) m.ok = false;
        m.corner[t][i][k] = static_cast<int64_t>(p[k]);
      }
    }
    m.normal[t] = Cross(Sub(m.corner[t][1], m.corner[t][0]),
                        Sub(m.corner[t][2], m.corner[t][0]));
  }
  // The shells, from the halfedge pairing rather than from the order the parts
  // were concatenated in - the ingest is free to reorder and this does not
  // care.
  m.comp.assign(numTri, -1);
  for (int t = 0; t < numTri; ++t) {
    if (m.comp[t] >= 0) continue;
    std::vector<int> stack{t};
    m.comp[t] = m.numComp;
    while (!stack.empty()) {
      const int f = stack.back();
      stack.pop_back();
      for (const int i : {0, 1, 2}) {
        const int pair = in.halfedge_.Pair(3 * f + i);
        if (pair < 0) continue;
        const int g = pair / 3;
        if (m.comp[g] < 0) {
          m.comp[g] = m.numComp;
          stack.push_back(g);
        }
      }
    }
    ++m.numComp;
  }
  // CONVEXITY IS THE ORACLE'S PRECONDITION, so it is checked and not assumed:
  // "inside" below is "on the inner side of every one of the component's face
  // planes", which is the point set only when the component is convex.
  for (int f = 0; f < numTri; ++f)
    for (int g = 0; g < numTri; ++g) {
      if (m.comp[f] != m.comp[g]) continue;
      for (const int i : {0, 1, 2})
        if (Dot(m.normal[f], Sub(m.corner[g][i], m.corner[f][0])) > 0)
          m.convex = false;
    }
  return m;
}

inline bool StrictlyInside(const ExactMesh& m, int comp, const LexPoint& q) {
  for (size_t f = 0; f < m.normal.size(); ++f) {
    if (m.comp[f] != comp) continue;
    const I3& n = m.normal[f];
    const I3 d = Sub(q.base, m.corner[f][0]);
    if (LexSign(Dot(n, d), Dot(n, q.cs), Dot(n, q.ct), Dot(n, q.cr)) >= 0)
      return false;
  }
  return true;
}

/// The winding of the whole input at the limit point: the number of outward
/// components containing it. `LexSign` is never zero here - it would need a
/// face normal orthogonal to `u`, `w` and `n` at once, and those three span.
inline int Winding(const ExactMesh& m, const LexPoint& q) {
  int w = 0;
  for (int c = 0; c < m.numComp; ++c)
    if (StrictlyInside(m, c, q)) ++w;
  return w;
}

/// Do face `f` and face `g` lie in ONE plane? Two exact integer conditions:
/// parallel normals, and one of `g`'s corners at zero height over `f`.
inline bool SamePlane(const ExactMesh& m, int f, int g) {
  return IsZero(Cross(m.normal[f], m.normal[g])) &&
         Dot(m.normal[f], Sub(m.corner[g][0], m.corner[f][0])) == 0;
}

/// Does `g`'s CLOSED footprint contain the in-face limit point? The `r` term is
/// deliberately dropped: this is a question about the point IN the plane, which
/// is the hypothesis of the multiplicity lemma.
inline bool FootprintContains(const ExactMesh& m, int g, const LexPoint& q) {
  const I3& n = m.normal[g];
  for (const int e : {0, 1, 2}) {
    const I3& a = m.corner[g][e];
    const I3 ab = Sub(m.corner[g][(e + 1) % 3], a);
    if (LexSign(Dot(n, Cross(ab, Sub(q.base, a))), Dot(n, Cross(ab, q.cs)),
                Dot(n, Cross(ab, q.ct)), 0) < 0)
      return false;
  }
  return true;
}

/// One halfedge's reading. `Jump` is what the geometry does; `Term` is what the
/// multiplicity says it should do.
struct Reading {
  int wMinus = 0, wPlus = 0, same = 0, opposite = 0;
  int Jump() const { return wMinus - wPlus; }
  int Term() const { return 1 + same - opposite; }
};

/// `atEnd` reads the SAME halfedge from its far endpoint, displacing back along
/// the edge and into the same face. `m` is a property of the POINT, so the two
/// ends of one edge need not agree - that is multiproof's Proposition C, which
/// the axis-aligned corpus refuted, and the two readings are what measures it.
inline Reading Grade(const ExactMesh& m, int he, bool atEnd = false) {
  const int f = he / 3, i = he % 3;
  const I3& sv = m.corner[f][i];
  const I3& ev = m.corner[f][(i + 1) % 3];
  LexPoint q;
  q.base = atEnd ? ev : sv;
  q.cs = atEnd ? Sub(sv, ev) : Sub(ev, sv);
  q.ct = Sub(m.corner[f][(i + 2) % 3], q.base);
  Reading r;
  q.cr = m.normal[f];
  r.wPlus = Winding(m, q);
  for (const int k : {0, 1, 2}) q.cr[k] = -q.cr[k];
  r.wMinus = Winding(m, q);
  for (size_t g = 0; g < m.normal.size(); ++g) {
    if (static_cast<int>(g) == f) continue;
    if (!SamePlane(m, f, static_cast<int>(g))) continue;
    if (!FootprintContains(m, static_cast<int>(g), q)) continue;
    (Dot(m.normal[f], m.normal[g]) > 0 ? r.same : r.opposite)++;
  }
  return r;
}

}  // namespace tilted

namespace {
using manifold::mat3x4;
namespace la = manifold::la;
}  // namespace

// THE CONSTRUCTION ITSELF, GRADED BEFORE ANYTHING IS ASKED OF THE OPERATOR.
// A contact that is coplanar only to within rounding is a DIFFERENT experiment
// and reporting it as this one would be worse than reporting nothing, so the
// exactness is a test and not a claim in a comment.
TEST(TiltedContact, TheContactPlaneIsTiltedAndExactlyCoplanarInBinary64) {
  // `det M = +1`, read off the matrix rather than asserted in prose. Every
  // entry is `0` or `+/-1`, so this determinant is itself exact.
  const mat3x4 M = tilted::Shear();
  const double det = la::determinant(manifold::mat3(M));
  EXPECT_EQ(det, 1.0);
  // NOT AXIS-ALIGNED: the image of every plane `z = c` has normal `(1,1,1)`,
  // which has no zero component. `cross` of two exact integer columns.
  const vec3 n = la::cross(vec3(M[0]), vec3(M[1]));
  EXPECT_EQ(n, tilted::ContactNormal());
  EXPECT_NE(n.x, 0.0);
  EXPECT_NE(n.y, 0.0);
  EXPECT_NE(n.z, 0.0);

  for (const tilted::Case& c : tilted::Cases()) {
    const b3pose::Pose pose = tilted::MakePose(c, true);
    const Impl in = b3pose::PoseInput(pose);
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << c.name;
    // EVERY COORDINATE IS AN INTEGER, so `dot(n, v)` below is a sum of three
    // integers of magnitude at most 8 - exact in binary64 with 45 bits to
    // spare. Nothing is rounded into coincidence.
    int onContact = 0;
    for (size_t v = 0; v < in.NumVert(); ++v) {
      const vec3& p = in.vertPos_[v];
      for (const int k : {0, 1, 2}) {
        EXPECT_EQ(p[k], std::floor(p[k])) << c.name << " vert " << v;
        EXPECT_LE(std::abs(p[k]), 8.0) << c.name << " vert " << v;
      }
      // The contact plane is `x + y + z = 2` for all three cases: every base
      // pose puts its coincident walls in `z = 2` and `M` sends `z = c` to
      // `x + y + z = c`.
      if (la::dot(n, p) == 2.0) ++onContact;
    }
    // Both parts have corners on it, and they are the parts' own corners.
    EXPECT_GE(onContact, 8) << c.name;

    // AND THE CONTACT IS REAL: some halfedge of some face has a coplanar
    // partner from the geometry's own integer arithmetic.
    const tilted::ExactMesh m = tilted::Read(in);
    ASSERT_TRUE(m.ok) << c.name << ": a coordinate is not an exact integer";
    ASSERT_TRUE(m.convex) << c.name << ": a component is not convex";
    ASSERT_EQ(m.numComp, 2) << c.name;
    int withPartner = 0;
    for (size_t he = 0; he < 3 * m.normal.size(); ++he) {
      const tilted::Reading r = tilted::Grade(m, static_cast<int>(he));
      if (r.same + r.opposite > 0) ++withPartner;
    }
    EXPECT_GT(withPartner, 0) << c.name << ": no coplanar contact at all";
    printf("EXACT %-14s verts=%zu tris=%zu onPlane=%d heWithPartner=%d\n",
           pose.name.c_str(), in.NumVert(), in.NumTri(), onContact,
           withPartner);
  }
}

// QUESTION ONE: DOES THE OPERATOR RESOLVE A TILTED COINCIDENT CONTACT, AND IS
// THE PUBLISHED VOLUME THE EXACT TRUTH? The truth is an integer known from the
// boxes' own coordinates and `det M = 1`, so it is not read off a boolean.
// `TruthSolid`'s own `BatchBoolean` answer is CHECKED against it rather than
// trusted - a truth oracle that fails on the tilt would confound every other
// reading here.
//
// AT BOTH NUMBERINGS. Each pose also runs at `RenumberedInPlace` of its input,
// the same solid under another vertex and halfedge numbering. `tilted.opp` is
// the member that grades `ChargeSharedVertexSegmentEnds` at a position two
// PARTS share: the two cubes' coincident corners are two points under the
// move, so a charge there is a second end and `kFacePairSegmentParity` raises,
// at either numbering.
TEST(TiltedContact, TheOperatorAnswersTheTiltedContactAgainstAnExactTruth) {
  for (const tilted::Case& c : tilted::Cases()) {
    for (const bool tilt : {false, true})
      for (const bool renumbered : {false, true}) {
        const b3pose::Pose pose = tilted::MakePose(c, tilt);
        const b3pose::PoseRecord rec =
            b3pose::RunPose(pose, nullptr, nullptr, renumbered);
        printf(
            "RUN   %-14s %s res=%d raise=[%s] genus=%d/%d comp=%d/%d vol=%.17g "
            "truth=%.17g exact=%g sym=%g\n",
            pose.name.c_str(), renumbered ? "renum" : "home ",
            rec.resolved ? 1 : 0, rec.raisedAt.c_str(), rec.genus,
            rec.truthGenus, rec.components, rec.truthComponents, rec.volume,
            rec.truthVolume, c.truth, rec.symmetricDifference);
        // THE TRUTH ORACLE SURVIVES THE TILT, or nothing below means anything.
        // `BatchBoolean` is shipped code meeting the same tilted coincident
        // faces, so its answer is CHECKED against the integer truth the
        // unimodular map guarantees rather than trusted.
        const std::string name = pose.name + (renumbered ? " renumbered" : "");
        EXPECT_EQ(rec.truthVolume, c.truth) << name;
        // EVERY POSE HERE RESOLVES AT THE EXACT TRUTH, TILTED OR NOT. It used
        // to read `tilt || c.flatResolves` because `flat.partial` declined; the
        // graze split now follows its arc rather than the recorded face
        // (`AppendRowDelivery`), and the last axis-aligned refusal is gone.
        EXPECT_TRUE(rec.resolved) << name << " raise=[" << rec.raisedAt << "]";
        EXPECT_FALSE(rec.wrong) << name;
        EXPECT_EQ(rec.volume, c.truth) << name;
        EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
      }
  }
}

// TWO PARTS THAT SHARE A CORNER POSITION, AND THE END THERE IS NOT OWED.
//
// THE SMALLEST INPUT: two tetrahedra, 8 triangles. `A` is the corner tet
// `(0,0,0) (2,0,0) (0,2,0) (0,0,2)` and `B` stands on `A`'s slanted face with
// its apex at `(0,0,4)`. They touch on that face with opposite normals and
// share its three corner POSITIONS under six distinct vertex indices, one per
// part. `B`'s `x = 0` and `y = 0` faces are coplanar and same-facing with
// `A`'s and meet them along the contact rim, so those face pairs reach
// `ChargeSharedVertexSegmentEnds` at the shared positions. Under the one-mesh
// move the two parts take different scales and shifts, so the two corners at
// each position are two points, and a charge there is an end no moved face
// pair has. That charge alone raised `kFacePairSegmentParity`, at both
// numberings.
//
// ITS TWIN, `bipyr`, is the same two tetrahedra glued on the base `z = 0`
// instead (apexes `(0,0,2)` and `(0,0,-2)`), unsheared and sheared by
// `tilted::Shear()`. It is the in-fixture control in both directions: the
// unsheared member never reached such a charge (every one was suppressed by a
// delivered receipt) and must keep resolving, and the sheared member reached
// one and must resolve too.
//
// THE TRUTH IS EXACT AND TEST-SIDE: every coordinate is a small integer (the
// shear is unimodular), the two tets lie in opposite closed half-spaces of the
// contact plane (checked below on their own apexes), so the union's volume is
// the sum of the two, and six times each is an integer determinant sum. The
// published surface is graded the same way: its six times volume, summed over
// its own integer corners, must equal that integer.
namespace sharedpos {

struct Case {
  const char* name;
  std::array<vec3, 4> a, b;
  bool shear;
};

inline const std::vector<Case>& Cases() {
  static const std::vector<Case> cases = {
      {"twotet",
       {vec3(0, 0, 0), vec3(2, 0, 0), vec3(0, 2, 0), vec3(0, 0, 2)},
       {vec3(2, 0, 0), vec3(0, 2, 0), vec3(0, 0, 2), vec3(0, 0, 4)},
       false},
      {"bipyr",
       {vec3(0, 0, 0), vec3(2, 0, 0), vec3(0, 2, 0), vec3(0, 0, 2)},
       {vec3(0, 0, 0), vec3(2, 0, 0), vec3(0, 2, 0), vec3(0, 0, -2)},
       false},
      {"bipyr.sheared",
       {vec3(0, 0, 0), vec3(2, 0, 0), vec3(0, 2, 0), vec3(0, 0, 2)},
       {vec3(0, 0, 0), vec3(2, 0, 0), vec3(0, 2, 0), vec3(0, 0, -2)},
       true},
  };
  return cases;
}

inline manifold::Manifold Part(const std::array<vec3, 4>& p, bool shear) {
  const manifold::Manifold tet = b3pose::Tet(p[0], p[1], p[2], p[3]);
  return shear ? tet.Transform(tilted::Shear()) : tet;
}

inline b3pose::Pose MakePose(const Case& c) {
  return b3pose::Pose{
      std::string("sharedpos.") + c.name,
      {{Part(c.a, c.shear), false}, {Part(c.b, c.shear), false}}};
}

/// Six times the signed volume of `m`'s faces of component `comp` (all faces
/// at `comp < 0`), in integers.
inline int64_t SixVolume(const tilted::ExactMesh& m, int comp) {
  int64_t v = 0;
  for (size_t f = 0; f < m.corner.size(); ++f) {
    if (comp >= 0 && m.comp[f] != comp) continue;
    v += tilted::Dot(m.corner[f][0],
                     tilted::Cross(m.corner[f][1], m.corner[f][2]));
  }
  return v;
}

}  // namespace sharedpos

TEST(SharedPosition, TwoPartsTouchingAtCornerPositionsAnswerTheExactUnion) {
  for (const sharedpos::Case& c : sharedpos::Cases()) {
    const b3pose::Pose pose = sharedpos::MakePose(c);
    for (const bool renumbered : {false, true}) {
      const std::string name = pose.name + (renumbered ? " renumbered" : "");
      const Impl in = b3pose::PoseInputAt(pose, renumbered);

      // THE CONFIGURATION, CHECKED RATHER THAN DESCRIBED: two parts as the
      // move takes them, and three positions each carried by one vertex of
      // EACH part and by no two vertices of one part.
      const manifold::SelfParts parts = manifold::SelfMoveParts(in);
      ASSERT_EQ(parts.count, 2) << name;
      int shared = 0;
      for (size_t u = 0; u < in.NumVert(); ++u)
        for (size_t v = u + 1; v < in.NumVert(); ++v)
          if (in.vertPos_[u] == in.vertPos_[v]) {
            EXPECT_NE(parts.rank[u], parts.rank[v]) << name;
            ++shared;
          }
      EXPECT_EQ(shared, 3) << name;

      // THE EXACT TRUTH. Integer corners, two convex components, each wound
      // outward, on opposite closed sides of the contact plane - so the
      // interiors are disjoint and the union is the sum.
      const tilted::ExactMesh m = tilted::Read(in);
      ASSERT_TRUE(m.ok) << name << ": a coordinate is not an exact integer";
      ASSERT_TRUE(m.convex) << name;
      ASSERT_EQ(m.numComp, 2) << name;
      const int64_t sixA = sharedpos::SixVolume(m, 0);
      const int64_t sixB = sharedpos::SixVolume(m, 1);
      EXPECT_GT(sixA, 0) << name;
      EXPECT_GT(sixB, 0) << name;
      // The contact plane is the face both components have on the same three
      // positions. Each component's fourth corner lies strictly on its own
      // side of it, and the two sides differ.
      int sideSum = 0, sides = 0;
      for (size_t f = 0; f < m.corner.size(); ++f)
        for (size_t g = 0; g < m.corner.size(); ++g) {
          if (m.comp[f] != 0 || m.comp[g] != 1) continue;
          if (!tilted::IsZero(tilted::Cross(m.normal[f], m.normal[g])) ||
              tilted::Dot(m.normal[f], m.normal[g]) >= 0)
            continue;
          if (!tilted::SamePlane(m, static_cast<int>(f), static_cast<int>(g)))
            continue;
          // `f` is component 0's contact face, its normal points away from
          // component 0, so every corner of component 1 is at height >= 0
          // over it and its apex is above it.
          for (size_t h = 0; h < m.corner.size(); ++h) {
            if (m.comp[h] != 1) continue;
            for (const int i : {0, 1, 2}) {
              const int64_t height = tilted::Dot(
                  m.normal[f], tilted::Sub(m.corner[h][i], m.corner[f][0]));
              EXPECT_GE(height, 0) << name;
              sideSum += height > 0 ? 1 : 0;
            }
          }
          ++sides;
        }
      EXPECT_EQ(sides, 1) << name << ": not one opposite-facing contact face";
      EXPECT_GT(sideSum, 0) << name;
      const int64_t sixTruth = sixA + sixB;
      EXPECT_EQ(sixTruth, 16) << name;

      Impl published;
      const b3pose::PoseRecord rec =
          b3pose::RunPose(pose, nullptr, &published, renumbered);
      printf(
          "SHAREDPOS %-24s res=%d raise=[%s] vol=%.17g sym=%g genus=%d "
          "comp=%d\n",
          name.c_str(), rec.resolved ? 1 : 0, rec.raisedAt.c_str(), rec.volume,
          rec.symmetricDifference, rec.genus, rec.components);
      EXPECT_TRUE(rec.raisedAt.empty())
          << name << " raise=[" << rec.raisedAt << "]";
      // Not `ASSERT`: one member's failure must not hide the others'.
      EXPECT_TRUE(rec.resolved) << name;
      if (!rec.resolved) continue;
      EXPECT_FALSE(rec.wrong) << name;
      EXPECT_EQ(rec.symmetricDifference, 0.0) << name;
      EXPECT_EQ(rec.genus, 0) << name;
      EXPECT_EQ(rec.components, 1) << name;
      EXPECT_TRUE(published.IsManifold()) << name;
      EXPECT_TRUE(published.Is2Manifold()) << name;
      // THE PUBLISHED SURFACE AGAINST THE EXACT TRUTH, in integers.
      const tilted::ExactMesh out = tilted::Read(published);
      EXPECT_TRUE(out.ok) << name << ": a published corner is not an integer";
      if (out.ok) EXPECT_EQ(sharedpos::SixVolume(out, -1), sixTruth) << name;
    }
  }
}

// ONE PART, TWO CORNERS AT ONE POSITION, AND THE END THERE IS OWED.
//
// THE NON-AVOIDANCE CONTROL for the rule above: it reds if
// `ChargeSharedVertexSegmentEnds` stops charging a position two corners of
// ONE part share.
//
// THE SHAPE. Square pyramid `A`, base `(+/-6, +/-6, 0)`, and diamond pyramid
// `B`, base `(+/-10, 0, -3)` `(0, +/-10, -3)`, both with apex `(0,0,12)` and
// one axis. `B` is turned 45 degrees and is 4/3 as wide at every height, so
// each of `A`'s four lateral faces crosses two of `B`'s along a segment from
// the apex down to `A`'s base ring: eight crossing face pairs, each ending at
// the apex. A bridge of boxes joins `A`'s base corner to `B`'s base from
// outside both, so the mesh is ONE part with two apex vertices at one
// position and no coplanar contact. It is built as a boolean union with `B`
// moved 13 down (clear of `A`) and then warped back, which moves only
// vertices.
//
// WHY THE END IS OWED HERE. Each apex has four face planes, so the move's
// displacement there is the vertex normal, and that is exactly `(0,0,1)` for
// both by the four-fold symmetry (asserted below). One part, one scale, one
// shift, one displacement: the two apexes are ONE point after the move, its
// ties are dead, and no record carries the apex (asserted below). The eight
// segments' apex ends exist only as this charge. Without it all eight face
// pairs read odd.
//
// WHAT IT GRADES AND WHAT IT DOES NOT. It grades the parity account, which
// is the account this term feeds: no odd face pair, at both numberings. It
// does NOT grade a resolve. With the charge the pose passes both parity
// assertions; it used to raise later (an over-filled output face bag), a
// different defect this control neither pins nor depends on, repaired by
// `cru-claude-pyramidbuild` and graded by
// `PreCleanupAudit.TheOnePartPyramidsMeetTheBarBeforeTheCleanup`.
// Without the charge it raises `kFacePairSegmentParity` on all eight pairs.
// The tally exists only under `MANIFOLD_DEBUG`, so this test skips in other
// builds.

TEST(SharedPosition, OnePartPyramidsOweTheirCommonApexAnEnd) {
#if defined(MANIFOLD_DEBUG)
  const b3pose::Pose pose = sharedpos::OnePartPyramids();
  ASSERT_EQ(pose.input.Status(), manifold::Manifold::Error::NoError);
  for (const bool renumbered : {false, true}) {
    const std::string name = pose.name + (renumbered ? " renumbered" : "");
    const Impl in = b3pose::PoseInputAt(pose, renumbered);
    const manifold::SelfParts parts = manifold::SelfMoveParts(in);
    ASSERT_EQ(parts.count, 1) << name;
    // Exactly one shared position, the apex, carried by two vertices with
    // bit-identical vertex normals `(0,0,1)`.
    std::vector<std::pair<size_t, size_t>> shared;
    for (size_t u = 0; u < in.NumVert(); ++u)
      for (size_t v = u + 1; v < in.NumVert(); ++v)
        if (in.vertPos_[u] == in.vertPos_[v]) shared.push_back({u, v});
    ASSERT_EQ(shared.size(), 1u) << name;
    const auto [u, v] = shared[0];
    EXPECT_EQ(in.vertPos_[u], vec3(0, 0, 12)) << name;
    EXPECT_EQ(in.vertNormal_[u], vec3(0, 0, 1)) << name;
    EXPECT_EQ(in.vertNormal_[v], vec3(0, 0, 1)) << name;
    // Four face planes at each apex (so the move's displacement is the
    // vertex normal): four faces, pairwise non-parallel.
    for (const size_t apexVert : {u, v}) {
      std::vector<vec3> normals;
      for (size_t t = 0; t < in.NumTri(); ++t)
        for (const int i : {0, 1, 2})
          if (in.halfedge_.Start(3 * t + i) == static_cast<int>(apexVert))
            normals.push_back(in.faceNormal_[t]);
      EXPECT_EQ(normals.size(), 4u) << name;
      for (size_t i = 0; i < normals.size(); ++i)
        for (size_t j = i + 1; j < normals.size(); ++j)
          EXPECT_NE(normals[i], normals[j]) << name;
    }
    // No record carries the apex.
    const manifold::Intersections x = manifold::SelfIntersect12(in);
    EXPECT_GT(x.p1q2.size(), 0u) << name;
    for (size_t k = 0; k < x.p1q2.size(); ++k)
      EXPECT_NE(x.v12[k], vec3(0, 0, 12)) << name << " record " << k;

    bool resolved = false;
    manifold::ParityTally tally;
    const std::string raised = b3pose::RunCatchingAssertion(
        [&] { manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally); });
    const size_t at = raised.find(": k");
    printf("SHAREDPOS %-36s raise=[%.60s]\n", name.c_str(),
           at == std::string::npos ? raised.c_str() : raised.c_str() + at + 2);
    ASSERT_TRUE(tally.has_value()) << name;
    EXPECT_TRUE(tally->oddFacePairSegments.empty()) << name;
    EXPECT_TRUE(tally->oddSourceEdges.empty()) << name;
    EXPECT_EQ(raised.find("kFacePairSegmentParity"), std::string::npos) << name;
    EXPECT_EQ(raised.find("kSourceEdgeParity"), std::string::npos) << name;
  }
#else
  GTEST_SKIP() << "the parity tally exists only under MANIFOLD_DEBUG";
#endif
}

// THE TWIN AGREES NOW, AND THAT IS WHAT THIS TEST BECAME.
//
// `M` is a bijection of the integer lattice, so `flat.partial` and
// `tilted.partial` have the SAME mesh topology, the SAME coincidences, the SAME
// coplanarities and the SAME incidence structure, all exactly - nothing
// combinatorial distinguishes them, and `det M = 1` gives them the same truth
// volume. **So a difference in the answer is a coordinate-frame dependence in a
// decision.** Measured 2026-08-20: the axis-aligned member DECLINED
// (`kSourceEdgeParity` in an assert build) while the tilted member resolved at
// `vol == truth`, `sym = 0`.
//
// *** THE DIVERGENCE IS CLOSED, 2026-08-24 (`cru-claude-grazeface`), IN THE
// *** DIRECTION THE OLD TEXT REQUIRED - the FLAT member resolves and the
// tilted one is untouched. That old text read "when the decline is repaired
// this test must RED, and the repair is to make the flat member resolve" and
// "if the tilted one also does, delete this test and pin both as resolving".
// It is re-pointed rather than deleted, because the two measurements below -
// what the ingest renumbers, and the sheared-in-place control - are what
// separate a coordinate dependence from an ordering one, and that separation
// is worth keeping now that both twins answer.
//
// THE CAUSE, at the live symbol: `AppendRowDelivery` filed a grazed-edge split
// only from a face pair built on the face the crossing list RECORDED, and at a
// graze that face is one of two equally incident ones. `flat.partial`'s single
// real arc left into the other one. The split now follows the arc.
//
// AND IT IS OUTSIDE 8.8577's CHARACTERISATION RATHER THAN A COUNTEREXAMPLE TO
// IT. `flat.partial` is two `Cube(2)`s at `d = (1,1,2)` - `i i F` in that
// section's letters, which it predicts PASSES - but `DyadicPoses` sweeps
// `k < 5`, so `dz` never reaches the flush value 2 and no committed two-cube
// pose has a flush z. The law was read off its own sweep parameter and this
// configuration is not in the sweep.
TEST(TiltedContact,
     TheAxisAlignedTwinOfThePartialContactAgreesWithTheTiltedOne) {
  const tilted::Case* partial = nullptr;
  for (const tilted::Case& c : tilted::Cases())
    if (std::string(c.name) == "partial") partial = &c;
  ASSERT_NE(partial, nullptr);

  const b3pose::PoseRecord flat =
      b3pose::RunPose(tilted::MakePose(*partial, false));
  const b3pose::PoseRecord tilt =
      b3pose::RunPose(tilted::MakePose(*partial, true));

  // The same solid, twice - so the two runs are comparable at all.
  EXPECT_EQ(flat.truthVolume, partial->truth);
  EXPECT_EQ(tilt.truthVolume, partial->truth);

  // *** THE AGREEMENT, ASSERTED AS A PROPERTY OF THE PAIR AND NOT AS TWO
  // *** SEPARATE ROWS: one solid in two frames, two answers, and they match on
  // every field the bar grades. A regression in EITHER member reds here.
  EXPECT_TRUE(flat.resolved) << "raise=[" << flat.raisedAt << "]";
  EXPECT_TRUE(tilt.resolved) << "raise=[" << tilt.raisedAt << "]";
  EXPECT_FALSE(flat.wrong);
  EXPECT_FALSE(tilt.wrong);
  EXPECT_EQ(flat.volume, partial->truth);
  EXPECT_EQ(tilt.volume, partial->truth);
  EXPECT_EQ(flat.symmetricDifference, 0.0);
  EXPECT_EQ(tilt.symmetricDifference, 0.0);
  EXPECT_EQ(flat.components, tilt.components);
  EXPECT_EQ(flat.genus, tilt.genus);

  // IS THE DIVERGENCE ABOUT COORDINATE VALUES, OR ABOUT THE ORDER THE INGEST
  // PRODUCES? Those are different accusations and the corpus has already been
  // burned by conflating them ([[one-input-two-placements-two-answers]], where
  // two placements of one solid differed only in triangle order after ingest).
  // `M` does not renumber anything by itself - `Manifold::Impl::Transform`
  // copies `halfedge_` and never calls `SortGeometry` - but `PoseInput` builds
  // a fresh mesh and constructs an `Impl`, so the ingest gets a say. This maps
  // every tilted vertex back through the exact integer `M^{-1}` and asks
  // whether the two index spaces agree element for element.
  const Impl flatIn = b3pose::PoseInput(tilted::MakePose(*partial, false));
  const Impl tiltIn = b3pose::PoseInput(tilted::MakePose(*partial, true));
  ASSERT_EQ(flatIn.NumVert(), tiltIn.NumVert());
  ASSERT_EQ(flatIn.NumTri(), tiltIn.NumTri());
  size_t sameVertIndex = 0, sameCorner = 0;
  for (size_t v = 0; v < tiltIn.NumVert(); ++v)
    if (tilted::Unshear(tiltIn.vertPos_[v]) == flatIn.vertPos_[v])
      ++sameVertIndex;
  for (size_t he = 0; he < 3 * tiltIn.NumTri(); ++he) {
    const int a = tiltIn.halfedge_.Start(static_cast<int>(he));
    const int b = flatIn.halfedge_.Start(static_cast<int>(he));
    if (tilted::Unshear(tiltIn.vertPos_[a]) == flatIn.vertPos_[b]) ++sameCorner;
  }
  printf(
      "TWIN  partial verts=%zu sameVertIndex=%zu corners=%zu sameCorner=%zu\n",
      tiltIn.NumVert(), sameVertIndex, 3 * tiltIn.NumTri(), sameCorner);
  // MEASURED: the ingest DOES renumber - 1 of 16 vertex indices and 16 of 72
  // corners survive - so the two poses differ in index order as well as in
  // coordinate values. When they DISAGREED that meant the divergence accused
  // both; now that they agree it means the agreement above survives a
  // renumbering as well as a change of frame. Pinned as an observation, not as
  // a requirement.
  EXPECT_LT(sameVertIndex, tiltIn.NumVert());
  EXPECT_LT(sameCorner, 3 * tiltIn.NumTri());

  // SO HERE IS THE CONTROL THAT SEPARATES THEM. `Manifold::Impl::Transform`
  // copies `halfedge_` and never calls `SortGeometry`, so shearing the ALREADY
  // INGESTED flat input gives the tilted geometry in the flat input's OWN index
  // order. Same numbering, same combinatorics, only the coordinate values move
  // - and every one of them moves exactly, because `M` is integer.
  const Impl tiltFromFlat = flatIn.Transform(tilted::Shear());
  size_t indexPreserved = 0;
  for (size_t v = 0; v < tiltFromFlat.NumVert(); ++v)
    if (tilted::Unshear(tiltFromFlat.vertPos_[v]) == flatIn.vertPos_[v])
      ++indexPreserved;
  EXPECT_EQ(indexPreserved, flatIn.NumVert())
      << "the control is not a control: shearing the ingested Impl renumbered "
         "it";

  bool controlResolved = false;
  Impl controlOut;
  const std::string controlRaise = b3pose::RunCatchingAssertion([&] {
    controlOut =
        manifold::RemoveOverlaps3D(tiltFromFlat, nullptr, &controlResolved);
  });
  const double controlVolume =
      controlResolved
          ? manifold::Manifold::FromImpl(std::make_shared<Impl>(controlOut))
                .Volume()
          : 0.0;
  printf(
      "TWIN  partial control(sheared in place) res=%d vol=%.17g raise=[%s]\n",
      controlResolved ? 1 : 0, controlVolume, controlRaise.c_str());
  // *** THE ISOLATED STATEMENT. Index order held FIXED, coordinates sheared
  // exactly. This used to be the thing that flipped the answer from decline to
  // resolve, which is how the old divergence was localised to the COORDINATE
  // VALUES a decision reads rather than to the ingest's order. It now agrees
  // with both members of the twin, and it stays because it is the control that
  // would localise the next such divergence. ***
  EXPECT_TRUE(controlResolved) << "raise=[" << controlRaise << "]";
  if (controlResolved) EXPECT_EQ(controlVolume, partial->truth);
}

// QUESTION TWO: IS THE TILTED CONTACT SEEN AS COINCIDENT AT ALL? A tilted
// contact that is simply not recognised would be a different and larger
// finding than the multiplicity failing, so it is asked separately and at the
// live symbols: the doubled-sheet detector, the per-(halfedge, face) contact
// predicate on the shipped path, and the coincident-stack class the walk gates
// on.
TEST(TiltedContact, TheCoincidentContactMachineryDetectsTheTiltedContact) {
  /// What the machinery says about one input.
  struct Detection {
    bool same = false, opposite = false, either = false, stack = false;
    size_t rows = 0, kept = 0;
    int contactHeFace = 0;
    bool operator==(const Detection& o) const {
      return same == o.same && opposite == o.opposite && either == o.either &&
             stack == o.stack && contactHeFace == o.contactHeFace;
    }
  };
  for (const tilted::Case& c : tilted::Cases()) {
    Detection reading[2];
    for (const bool tilt : {false, true}) {
      const b3pose::Pose pose = tilted::MakePose(c, tilt);
      const Impl in = b3pose::PoseInput(pose);
      ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << pose.name;
      Detection d;
      d.same = manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kSame);
      d.opposite =
          manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite);
      d.either =
          manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kEither);
      const manifold::Intersections raw = manifold::SelfIntersect12(in);
      std::vector<int> planeClass;
      const manifold::Intersections selfX =
          manifold::OnePointPerEdgeAndPlane(in, raw, &planeClass);
      d.rows = raw.p1q2.size();
      d.kept = selfX.p1q2.size();
      d.stack = std::any_of(planeClass.begin(), planeClass.end(),
                            [](int k) { return k >= 0; });
      // The shipped per-(halfedge, face) contact predicate, asked at every
      // halfedge of every face against every coplanar partner face in the
      // OTHER component.
      const tilted::ExactMesh m = tilted::Read(in);
      ASSERT_TRUE(m.ok) << pose.name;
      for (size_t f = 0; f < m.normal.size(); ++f)
        for (size_t g = 0; g < m.normal.size(); ++g) {
          if (f == g || m.comp[f] == m.comp[g]) continue;
          if (!tilted::SamePlane(m, static_cast<int>(f), static_cast<int>(g)))
            continue;
          for (const int i : {0, 1, 2})
            if (manifold::CoplanarContactFace(in, 3 * static_cast<int>(f) + i,
                                              static_cast<int>(g)))
              ++d.contactHeFace;
        }
      printf(
          "DETECT %-14s coplanarOverlap same=%d opp=%d either=%d | rows=%zu "
          "kept=%zu coincidentClass=%d | contactHeFace=%d\n",
          pose.name.c_str(), d.same ? 1 : 0, d.opposite ? 1 : 0,
          d.either ? 1 : 0, d.rows, d.kept, d.stack ? 1 : 0, d.contactHeFace);
      // THE TILTED CONTACT IS SEEN. `kEither` is the general doubled-sheet
      // question and it is the one the tenth assertion asks of the surface the
      // operator publishes.
      EXPECT_TRUE(d.either) << pose.name;
      EXPECT_EQ(d.same, c.facing > 0) << pose.name;
      EXPECT_EQ(d.opposite, c.facing < 0) << pose.name;
      // `CoplanarContactFace` IS SCOPED TO THE ANTI-PARALLEL FACING BY DESIGN
      // (`CoplanarContactAdmission`, `COPLANAR-REPRESENT-DESIGN.md` 2.7), so it
      // reads 0 on a same-facing contact - in BOTH frames. That is the
      // predicate's contract and not a tilt effect, which is exactly what the
      // twin equality below establishes.
      EXPECT_EQ(d.contactHeFace > 0, c.facing < 0) << pose.name;
      reading[tilt ? 1 : 0] = d;
    }
    // *** THE CLAIM: DETECTION IS NOT AXIS-DEPENDENT. *** Every predicate above
    // answers the tilted contact exactly as it answers its axis-aligned twin.
    EXPECT_TRUE(reading[0] == reading[1])
        << c.name << ": the tilt moved a detection reading";
    // The CROSSING PRODUCER is the one that does move, and it is reported
    // rather than pinned as correct: `SelfIntersect12` emits 12 rows on
    // `flat.partial` and 8 on `tilted.partial`, and that pose is the one whose
    // two frames answer differently at all (see the twin-divergence test).
    if (reading[0].rows != reading[1].rows)
      printf("PRODUCER %-10s rows flat=%zu tilted=%zu\n", c.name,
             reading[0].rows, reading[1].rows);
  }
}

// QUESTION THREE: DOES THE MULTIPLICITY HOLD ON A TILTED CONTACT? The term is
// derived from "winding is the sum of the shells' windings" and its derivation
// never mentions an axis, so this is the MEASUREMENT of an argument that was
// already made. Both the tilted pose and its axis-aligned twin are graded, so
// a disagreement can be attributed to the tilt rather than to the shape.
TEST(TiltedContact, TheMultiplicityTermHoldsOnTheTiltedContact) {
  for (const tilted::Case& c : tilted::Cases()) {
    for (const bool tilt : {false, true}) {
      const b3pose::Pose pose = tilted::MakePose(c, tilt);
      const Impl in = b3pose::PoseInput(pose);
      ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << pose.name;
      const tilted::ExactMesh m = tilted::Read(in);
      ASSERT_TRUE(m.ok) << pose.name;
      ASSERT_TRUE(m.convex) << pose.name;
      int agree = 0, disagree = 0, zero = 0, two = 0, other = 0;
      // THE INSTRUMENT MUST BE ABLE TO DISAGREE, or the zero below is a
      // construction rather than a result
      // ([[a-probe-built-to-test-a-hypothesis-will-find-ways-to-agree-with-
      // it]]). Two deliberate breaks, each disabling ONE ingredient of the
      // term, exactly as `cru-claude-multiproof` proved its own oracle.
      int brokenSwapFacing = 0, brokenNoLeadingOne = 0;
      // Proposition C, in the tilted frame: is `m` the same at both ends of one
      // source edge?
      int varies = 0;
      for (size_t he = 0; he < 3 * m.normal.size(); ++he) {
        // BOTH ENDS OF EVERY HALFEDGE, so the reading is not confined to one
        // corner of the contact.
        for (const bool atEnd : {false, true}) {
          const tilted::Reading r =
              tilted::Grade(m, static_cast<int>(he), atEnd);
          if (r.Jump() == r.Term())
            ++agree;
          else {
            ++disagree;
            if (disagree <= 4)
              printf(
                  "  DISAGREE %s he=%zu end=%d wMinus=%d wPlus=%d same=%d "
                  "opp=%d\n",
                  pose.name.c_str(), he, atEnd ? 1 : 0, r.wMinus, r.wPlus,
                  r.same, r.opposite);
          }
          if (r.Jump() != 1 + r.opposite - r.same) ++brokenSwapFacing;
          if (r.Jump() != r.same - r.opposite) ++brokenNoLeadingOne;
          if (r.Term() == 0)
            ++zero;
          else if (r.Term() == 2)
            ++two;
          else if (r.Term() != 1)
            ++other;
        }
        if (tilted::Grade(m, static_cast<int>(he)).Term() !=
            tilted::Grade(m, static_cast<int>(he), true).Term())
          ++varies;
      }
      printf(
          "TERM  %-14s agree=%d disagree=%d m0=%d m2=%d mOther=%d varies=%d | "
          "broken swapFacing=%d noLeadingOne=%d\n",
          pose.name.c_str(), agree, disagree, zero, two, other, varies,
          brokenSwapFacing, brokenNoLeadingOne);
      EXPECT_EQ(disagree, 0) << pose.name;
      EXPECT_EQ(agree, static_cast<int>(6 * m.normal.size())) << pose.name;
      // Both breaks DO disagree, on this pose, in this frame.
      EXPECT_GT(brokenSwapFacing, 0) << pose.name;
      EXPECT_GT(brokenNoLeadingOne, 0) << pose.name;
      // AND `m` IS NOT CONSTANT ALONG A SOURCE EDGE IN THE TILTED FRAME
      // EITHER. `partial`'s contact covers only part of the faces it meets, so
      // four of its edges read one `m` at one end and another at the other -
      // multiproof's Proposition C refutation, reproduced on a tilted contact
      // and identical in both frames. The two whole-face contacts read 0,
      // which is the control that says the count is about the partial contact
      // and not about the tilt.
      EXPECT_EQ(varies > 0, std::string(c.name) == "partial") << pose.name;
      // THE FIXTURE MUST BE ABLE TO EXPRESS BOTH HALVES OF THE CLASS: a
      // same-facing contact reads `m = 2` and an opposing one `m = 0`, and a
      // fixture uniformly `m = 1` would pass while the term was wrong
      // ([[a-degenerate-fixture-cannot-see-its-defect-class]]).
      if (c.facing > 0)
        EXPECT_GT(two, 0) << pose.name;
      else
        EXPECT_GT(zero, 0) << pose.name;
    }
  }
}

// AND THE KNOWN COINCIDENT-CONTACT DEFECT IS PRESENT IN THE TILTED FRAME TOO.
//
// 8.8579 and `DyadicFirst.TheStackedCubePairLabelsItsSharedWallWithTheWrong
// OutsideSide` establish that the derived outside number `wMinus - 1`
// is wrong by one at an exactly coincident contact - one too LOW where the
// contact opposes and one too HIGH where it faces the same way - and that no
// per-vertex integer can be right there. Both of those fixtures are
// axis-aligned. This asks the same question of the tilted contact, against the
// same exact oracle, so the coincident-label work has a witness that is not a
// box stack.
//
// IT PINS TODAY'S WRONG VALUE and must RED when the correction lands - the same
// contract as the fixture it extends.
TEST(TiltedContact, ThePerVertexPlusIsWrongAtTheTiltedContactToo) {
  for (const tilted::Case& c : tilted::Cases()) {
    for (const bool tilt : {false, true}) {
      const b3pose::Pose pose = tilted::MakePose(c, tilt);
      const Impl in = b3pose::PoseInput(pose);
      ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << pose.name;
      const manifold::Intersections selfX =
          manifold::OnePointPerEdgeAndPlane(in, manifold::SelfIntersect12(in));
      const manifold::EdgeWindingSteps steps =
          manifold::WindingStepAlongSourceEdge(in, selfX);
      const manifold::TwoSidedWinding sides =
          manifold::LabelSides(in, selfX, steps.net);
      const tilted::ExactMesh m = tilted::Read(in);
      ASSERT_TRUE(m.ok) << pose.name;

      int contactHe = 0, labelWrongAtContact = 0;
      int plusWrong = 0, minusWrong = 0, plusWrongElsewhere = 0;
      for (size_t he = 0; he < 3 * m.normal.size(); ++he) {
        const tilted::Reading r = tilted::Grade(m, static_cast<int>(he));
        const int v = in.halfedge_.Start(static_cast<int>(he));
        const bool badPlus = sides.wMinus[v] - 1 != r.wPlus;
        const bool badMinus = sides.wMinus[v] != r.wMinus;
        if (r.Term() != 1) {
          ++contactHe;
          if (badPlus) ++plusWrong;
          if (badMinus) ++minusWrong;
          if (badPlus || badMinus) ++labelWrongAtContact;
        } else if (badPlus) {
          ++plusWrongElsewhere;
        }
      }
      printf(
          "PLUS  %-14s contactHe=%d labelWrong=%d (plus=%d minus=%d) "
          "plusWrongElsewhere=%d\n",
          pose.name.c_str(), contactHe, labelWrongAtContact, plusWrong,
          minusWrong, plusWrongElsewhere);
      // The fixture can express the class: every case here HAS a coincident
      // contact.
      EXPECT_GT(contactHe, 0) << pose.name;
      // *** TODAY'S WRONG VALUE. At EVERY halfedge carrying a coincident
      // partner the per-vertex pair contradicts that halfedge's own two sides,
      // in the tilted frame exactly as in the axis-aligned one. ***
      //
      // WHICH HALF IS WRONG VARIES, and that is the finding rather than an
      // untidiness: on the two whole-face contacts it is `Plus` (6 of 6 and 12
      // of 12, which is 8.8579's reading), and on the PARTIAL contact it is the
      // per-vertex `wMinus` (2 of 2) while `Plus` happens to land right. That
      // is `cru-claude-multiproof`'s sharpest sentence, measured on a tilted
      // contact: the residual is the per-vertex `wMinus` disagreeing with the
      // halfedge's own minus side, so correcting one side of the pair and
      // leaving the other is a different wrong answer rather than a partial
      // fix.
      EXPECT_EQ(labelWrongAtContact, contactHe)
          << pose.name
          << " - if this is now 0 the coincident-sheet correction has landed; "
             "update this test";
    }
  }
}

// ===========================================================================
// cru-claude-flushz: THE FLUSH-Z TWIN, DISSECTED TO THE DECIDING VALUE.
//
// `cru-claude-tilted` found the divergence and isolated it to the COORDINATE
// VALUES with a control that holds the index order fixed
// (`TheAxisAlignedTwinOfThePartialContactAgreesWithTheTiltedOne` above). This
// family names WHAT VALUE, WHERE, and WHAT IT READS THAT IS NOT GEOMETRY.
//
// THE POSE. `tilted::Cases()`'s `partial`: A = `[0,2]^3` and
// B = `[1,3]x[1,3]x[2,4]`, meeting on the square `[1,2]^2` of the plane
// `z = 2`, OPPOSING. It is `i i F` in the preamble's 8.8577 letters and it is
// NOT IN THE CORPUS - `DyadicPoses` sweeps `k < 5`, so no committed two-cube
// pose has a flush `z`, and that law's own sweep parameter never reaches it.
//
// THE STRUCTURE THAT DOES THE WORK, and it is a lattice-exact incidence rather
// than a near miss. A's top face is triangulated across `x + y = 2` and B's
// bottom face across `x + y = 4`, so **B's corner `(1,1,2)` lies exactly on A's
// diagonal and A's corner `(2,2,2)` lies exactly on B's diagonal.** A source
// edge ending at such a corner pierces the coplanar sheet exactly ON the shared
// halfedge of two triangles, and WHICH of the two it is recorded against has no
// geometric answer - the two are one plane.
//
// THE DECIDING VALUE, at its symbol. `Kernel11::operator()` in
// `src/boolean3.cpp` ends with
//
//     if (!Shadows(xyzz11.z, xyzz11.w, Tie::Perturb(dirP) - dirQ)) s11 = 0;
//
// where `dirP` and `dirQ` are each the sum of `chart.Coord(faceNormal_, 2)` -
// the **Z COMPONENT of the two normalized adjacent face normals** - over the
// two faces of the halfedge. `Shadows(p, q, dir)` reads `dir` ONLY at `p == q`,
// and on this pair the two heights are EXACTLY EQUAL in both frames, because
// the two source edges genuinely meet in 3D. So the sole decider is the SIGN of
// `dirP - dirQ`, and that sign is a fact about how the four faces sit relative
// to the fixed `+z` chart axis - not a projection of anything belonging to the
// two edges. MEASURED on the halfedge pair (29, 48), which is A's `y = 2` wall
// diagonal against B's bottom-face diagonal, meeting at `(2,2,2)`:
//
//     frame    dirP      dirQ       dirP - dirQ   z == w   s11
//     flat      0.0000   -2.0000       +2.0000      yes      0  (row killed)
//     tilted   -2.0000   -1.1547       -0.8453      yes     -1  (row kept)
//
// One solid, one unimodular integer shear, opposite answers.
//
// WHAT THAT COSTS DOWNSTREAM, and it is why the count is odd rather than merely
// different. Two of A's source edges end at `(2,2,2)`: `e29` and `e41`. In the
// TILTED frame both are recorded against B's `f20`; in the FLAT frame `e29`
// goes to `f16` and `e41` to `f20` - **the two rows at ONE point SPLIT THEIR
// VOTE between the two triangles of one flat sheet.** `AppendRowDelivery`
// charged a `GrazedEdgeSplit` (since deleted) on the shared diagonal only when
// the pierced face is the one that is actually cut (`namedPushes == 1`), which
// is true of `f16` and false of `f20`, so the physical diagonal is charged
// EXACTLY ONCE and `kSourceEdgeParity` reads it odd. The same configuration
// mirrored at
// `(1,1,2)` charges A's diagonal TWICE - both rows there name the cut triangle
// `f7` - and passes. **Two, or zero, or one: all three are reachable, and which
// one happens is decided by the chart.**
//
// TWO REPAIRS WERE BUILT, MEASURED AND REFUTED, and both are held as patches
// with their row counts (`cru-claude-flushz-notebook.md`, 8.86). Both make this
// pose resolve at the exact truth. Neither is landable.
namespace {

/// `dirP`/`dirQ` as `Kernel11` forms them: the sum over the halfedge's two
/// faces of the Z COMPONENT of the stored normalized face normal.
///
/// THIS RE-DERIVES THE EXPRESSION, IT DOES NOT CALL THE SYMBOL - `Kernel11` is
/// file-local to `boolean3.cpp`. It is pinned anyway because it is the only
/// input to the decision that MOVES between the twins, and a test that watched
/// only the outcome could not say so.
double TieDirOfHalfedge(const Impl& in, int he) {
  const int other = in.halfedge_.Pair(he);
  return in.faceNormal_[he / 3].z + in.faceNormal_[other / 3].z;
}

/// One row of `SelfIntersect12`: its source halfedge, the face it pierces, and
/// the point the list carries for it.
struct ProducerRow {
  int edge;
  int face;
  vec3 pos;
};

std::vector<ProducerRow> ProducerRows(const Impl& in) {
  const manifold::Intersections raw = manifold::SelfIntersect12(in);
  std::vector<ProducerRow> out;
  for (size_t i = 0; i < raw.p1q2.size(); ++i)
    out.push_back({raw.p1q2[i][0], raw.p1q2[i][1], raw.v12[i]});
  std::sort(out.begin(), out.end(),
            [](const ProducerRow& a, const ProducerRow& b) {
              return a.edge < b.edge || (a.edge == b.edge && a.face < b.face);
            });
  return out;
}

/// The `partial` case, and the two inputs the dissection compares: the
/// AXIS-ALIGNED ingest, and that same `Impl` SHEARED IN PLACE.
/// `Manifold::Impl::Transform` copies `halfedge_` and never calls
/// `SortGeometry`, so the second has the first's index space exactly - which is
/// what lets the row lists be compared entry for entry.
const tilted::Case& PartialCase() {
  for (const tilted::Case& c : tilted::Cases())
    if (std::string(c.name) == "partial") return c;
  ADD_FAILURE() << "tilted::Cases() no longer carries `partial`";
  return tilted::Cases().front();
}
}  // namespace

// THE VALUE THAT FLIPS, PINNED WITH BOTH ITS READINGS AND WITH THE TIE THAT
// MAKES IT THE ONLY DECIDER.
//
// `Shadows(p, q, dir)` is `p == q ? dir < 0 : p < q`, so `dir` is read ONLY at
// an exact height tie. The tie ARM is what this pins: the two source edges meet
// exactly, so the heights agree in every frame, and the answer is therefore a
// pure function of a chart-axis component of four face normals.
//
// THIS ARM PINS THE CAUSE, NOT THE STATE, AND IT WILL NOT RED WHEN THE CLASS IS
// REPAIRED - measured under both held patches, where it stays green while the
// other two go red. That is correct rather than a hole: `faceNormal_.z` flips
// under the shear whatever the tie decides to read, so this is a permanent fact
// about the quantity and a ratchet on the pose's tessellation. The DETECTORS of
// today's wrong state are the two tests below it.
TEST(FlushZTwin,
     TheDecidingTieDirectionIsAChartComponentAndItFlipsUnderTheShear) {
  const tilted::Case& c = PartialCase();
  const Impl flatIn = b3pose::PoseInput(tilted::MakePose(c, false));
  const Impl tiltIn = flatIn.Transform(tilted::Shear());
  ASSERT_EQ(flatIn.status_, manifold::Manifold::Error::NoError);

  // A's `y = 2` wall diagonal and B's bottom-face diagonal. Named by their
  // ENDPOINTS rather than by an index, so the test survives a renumbering and
  // reds honestly if the pose's tessellation changes.
  const auto findHalfedge = [&](const vec3& a, const vec3& b) {
    for (size_t he = 0; he < flatIn.halfedge_.size(); ++he) {
      const vec3& s = flatIn.vertPos_[flatIn.halfedge_.Start(he)];
      const vec3& e = flatIn.vertPos_[flatIn.halfedge_.End(he)];
      if (s == a && e == b) return static_cast<int>(he);
    }
    return -1;
  };
  const int eA = findHalfedge(vec3(0, 2, 0), vec3(2, 2, 2));
  const int eB = findHalfedge(vec3(1, 3, 2), vec3(3, 1, 2));
  ASSERT_GE(eA, 0);
  ASSERT_GE(eB, 0);

  // THE TWO EDGES MEET EXACTLY, which is what puts `Shadows` on its `dir` arm
  // in EVERY frame. Stated in the input's own integer coordinates.
  EXPECT_EQ(flatIn.vertPos_[flatIn.halfedge_.End(eA)], vec3(2, 2, 2));
  const vec3 b0 = flatIn.vertPos_[flatIn.halfedge_.Start(eB)];
  const vec3 b1 = flatIn.vertPos_[flatIn.halfedge_.End(eB)];
  EXPECT_EQ((b0 + b1) * 0.5, vec3(2, 2, 2));

  const double flatDiff =
      TieDirOfHalfedge(flatIn, eA) - TieDirOfHalfedge(flatIn, eB);
  const double tiltDiff =
      TieDirOfHalfedge(tiltIn, eA) - TieDirOfHalfedge(tiltIn, eB);
  printf("FLUSHZ tie dirP-dirQ flat=%.17g tilted=%.17g\n", flatDiff, tiltDiff);
  // *** THE FINDING. Same solid, same index space, exactly volume-preserving
  // integer shear - and the deciding sign INVERTS. `Shadows` reads `dir < 0`,
  // so the flat frame kills the row and the tilted frame keeps it. ***
  EXPECT_GT(flatDiff, 0.0);
  EXPECT_LT(tiltDiff, 0.0);
  // Pinned by VALUE as well as by sign, because the sign alone would survive a
  // change that made the quantity meaningless.
  EXPECT_EQ(flatDiff, 2.0);
  EXPECT_NEAR(tiltDiff, -0.84529946162074832, 1e-15);
}

// THE ROW SETS, AND THE SPLIT VOTE INSIDE THEM.
//
// Both inputs have the SAME index space, so this is an entry-for-entry
// comparison of one producer on one solid in two frames.
TEST(FlushZTwin, TheTwoRowsAtOneCornerNameDifferentTrianglesOfOneFlatSheet) {
  const tilted::Case& c = PartialCase();
  const Impl flatIn = b3pose::PoseInput(tilted::MakePose(c, false));
  const Impl tiltIn = flatIn.Transform(tilted::Shear());
  const std::vector<ProducerRow> flatRows = ProducerRows(flatIn);
  const std::vector<ProducerRow> tiltRows = ProducerRows(tiltIn);
  printf("FLUSHZ producer rows flat=%zu tilted=%zu\n", flatRows.size(),
         tiltRows.size());
  // TODAY'S 12 AND 8. Pinned as an OBSERVATION of the PRODUCER's state, not as
  // a requirement - a repair OF THE PRODUCER is expected to move it, and it
  // must red here when it does. It did NOT move on 2026-08-24: that repair is
  // at the delivery, and these counts are what says so.
  EXPECT_EQ(flatRows.size(), 12u);
  EXPECT_EQ(tiltRows.size(), 8u);

  // WHICH FACE EACH ROW WHOSE CROSSING POINT IS `(2,2,2)` IS RECORDED AGAINST.
  // Selected by the row's own carried POSITION, so no index is written down and
  // a row whose source edge merely ENDS at the corner while crossing elsewhere
  // is not counted.
  const auto facesAt = [&](const std::vector<ProducerRow>& rows,
                           const vec3& corner) {
    std::set<int> faces;
    for (const ProducerRow& r : rows)
      if (r.pos == corner) faces.insert(r.face);
    return faces;
  };
  // The tilted rows are compared at the SHEARED corner, which is the exact
  // image of `(2,2,2)` under `M` - integer, so no rounding enters.
  const vec3 tiltCorner = manifold::mat3(tilted::Shear()) * vec3(2, 2, 2);
  const std::set<int> flatFaces = facesAt(flatRows, vec3(2, 2, 2));
  const std::set<int> tiltFaces = facesAt(tiltRows, tiltCorner);
  printf("FLUSHZ faces at the shared corner flat=%zu tilted=%zu\n",
         flatFaces.size(), tiltFaces.size());
  // *** THE INCOHERENCE, AND IT IS STILL HERE. In the flat frame the source
  // edges ending at one point are recorded against TWO different triangles of
  // ONE flat sheet; in the sheared frame they agree on one. Neither answer is
  // geometrically wrong - the point is on the triangles' shared halfedge. ***
  //
  // WHAT CHANGED 2026-08-24 (`cru-claude-grazeface`) IS THE CONSEQUENCE, NOT
  // THE READING. This used to end "but only the agreeing one gives an even
  // charge on the physical diagonal", and that is no longer true: a graze
  // split now follows the row's own ARC into whichever face of the grazed edge
  // it enters rather than the face the crossing list happened to record, so
  // the two disagreeing rows charge ONE physical edge with opposite senses and
  // the diagonal comes out even either way. The producer's choice between two
  // equally incident faces is still arbitrary - measured right here, 2 against
  // 1 - and it has stopped deciding the answer.
  // `TheOddSourceEdgeIsTheDiagonalTheCornerLandsOn` below is the measurement
  // of that consequence.
  EXPECT_EQ(flatFaces.size(), 2u);
  EXPECT_EQ(tiltFaces.size(), 1u);
  // The two flat faces really are one plane, said exactly in source
  // coordinates rather than through the rounded `faceNormal_`.
  ASSERT_EQ(flatFaces.size(), 2u);
  const int f0 = *flatFaces.begin(), f1 = *std::next(flatFaces.begin());
  const auto srcNormal = [&](int f) {
    const vec3& a = flatIn.vertPos_[flatIn.halfedge_.Start(3 * f)];
    const vec3& b = flatIn.vertPos_[flatIn.halfedge_.Start(3 * f + 1)];
    const vec3& d = flatIn.vertPos_[flatIn.halfedge_.Start(3 * f + 2)];
    return manifold::la::cross(b - a, d - a);
  };
  EXPECT_EQ(manifold::la::cross(srcNormal(f0), srcNormal(f1)), vec3(0.0));
  EXPECT_GT(manifold::la::dot(srcNormal(f0), srcNormal(f1)), 0.0);
}

#ifdef MANIFOLD_DEBUG
// THE ODD EDGE ITSELF, READ OFF THE ASSERTION'S OWN CONDITION.
//
// `ParityTally` is the object `kSourceEdgeParity` tests, so this cannot
// disagree with the raise. It exists only under `MANIFOLD_DEBUG`, which is why
// this arm is guarded - and why the two tests above are written to grade in ALL
// THREE builds rather than leaving the whole class invisible in Release
// (lane-preamble 8.817).
//
// RUN IT IN `MANIFOLD_DEBUG=ON MANIFOLD_ASSERT=OFF`: with assertions ON the
// raise throws before the readout is returned, so the flat arm catches instead
// of reading. Both are asserted, each in the build where it is the truth.
TEST(FlushZTwin, TheOddSourceEdgeIsTheDiagonalTheCornerLandsOn) {
  const tilted::Case& c = PartialCase();
  const Impl flatIn = b3pose::PoseInput(tilted::MakePose(c, false));
  const Impl tiltIn = flatIn.Transform(tilted::Shear());

  const auto oddEdgesOf = [](const Impl& in, std::vector<int>* odd) {
    manifold::ParityTally tally;
    bool resolved = false;
    const std::string raise = b3pose::RunCatchingAssertion([&] {
      manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally, nullptr);
    });
    if (tally.has_value()) *odd = tally->oddSourceEdges;
    return std::make_pair(resolved, raise);
  };
  std::vector<int> flatOdd, tiltOdd;
  const auto flatRun = oddEdgesOf(flatIn, &flatOdd);
  const auto tiltRun = oddEdgesOf(tiltIn, &tiltOdd);
  printf("FLUSHZ parity flat res=%d odd=%zu | sheared res=%d odd=%zu\n",
         flatRun.first ? 1 : 0, flatOdd.size(), tiltRun.first ? 1 : 0,
         tiltOdd.size());

  // *** RE-POINTED 2026-08-24 (`cru-claude-grazeface`) ON THIS ARM'S OWN
  // *** INSTRUCTION: "if this is now 0 the flush-z class has been repaired -
  // delete this arm and re-pin the two tests above". It is 0. The arm is kept
  // rather than deleted, because an EMPTY odd list on the member that used to
  // carry one is the sharpest statement this file can make, and it is the
  // thing a regression would break first.
  //
  // THE DIAGONAL IS STILL THE SHAPE THAT MATTERS, so it is worth restating
  // what stopped being odd: `(2,2,2)` is A's corner and it lies exactly at the
  // MIDPOINT of that flat sheet's triangulation diagonal, so the split it needs
  // divides the edge with BOTH sides retained - two piece-ends at one position.
  // The two rows that graze there supply one each, and they only land on ONE
  // `pointsOnEdge` key because the split now names the face its own arc enters
  // and `SegmentEndpointDelivery` canonicalises both spellings to the forward
  // halfedge with `isStart` flipped.
  //
  // BOTH MEMBERS, GRADED THE SAME WAY, WHICH IS THE POINT OF A TWIN: nothing
  // raises in any build, both resolve, and neither carries an odd source edge.
  EXPECT_TRUE(tiltRun.second.empty()) << tiltRun.second;
  EXPECT_TRUE(tiltRun.first) << tiltRun.second;
  EXPECT_TRUE(tiltOdd.empty());
  EXPECT_TRUE(flatRun.second.empty()) << flatRun.second;
  EXPECT_TRUE(flatRun.first) << flatRun.second;
  EXPECT_TRUE(flatOdd.empty());
}
#endif
