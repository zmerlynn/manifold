// THE COPLANAR FLOOD FILL HAS NO COMMITTED WITNESS - cru-claude-nowitness.
//
// THE PARKING. `SetNormalsAndCoplanar` (`src/impl.cpp`) does TWO separable
// things to `faceNormal_`: it NORMALIZES each face's own cross, and it then
// OVERWRITES every non-seed member of a coplanar group with the SEED's normal.
// The source comment at that loop states the consequence, measured by
// `cru-claude-normalshape` over 825,574 reads on the 2,676-pose ledger:
// 69,418 (8.4%) of the values read differ from the normalized cross of the
// face's own stored corners, 69,418 of 69,418 of those are FLOOD FILLED, and
// only 200 are even PARALLEL - so 99.7% of the substituted values point at a
// DIFFERENT PLANE. Six live consumer sites ask an EXACT question (`== 0.0`, or
// the sign of a determinant) of a value that answers about the GROUP.
//
// The repair was priced and parked: `boolean3.cpp`'s pin records "the repair
// belongs at the consumers", names the surviving alternative
// (`faceNormal_[coplanarID]`), and ends "Owner decision, not a lane's."
//
// WHAT HAD NO SHAPE. Every one of those numbers was taken with a PROBE PATCH
// over the ledger, and the poses carrying them are `sample`-family organic
// meshes that fail at base and at tip. THE COMMITTED CORPUS CANNOT EXPRESS THE
// MECHANISM AT ALL, for a reason that is algebra rather than sampling:
//
//   * `DyadicPoses` is `Manifold::Cube` on a quarter grid. A cube face IS a
//     two-triangle coplanar group, so the fill fires - but the face is
//     AXIS-ALIGNED, so both triangles' crosses are exactly `(0, 0, +/-k)` and
//     the substituted value is BIT-IDENTICAL to the member's own. The fill is
//     invisible there by construction, not by luck.
//   * `WideMantissaPoses` varies the significand width, which is the other
//     half of what is needed - but all three of its arms are TETRAHEDRA, and
//     no two faces of a tetrahedron are coplanar. It has no coplanar group of
//     size greater than one anywhere in it, at any width.
//
// So the two families that could each supply one ingredient supply them
// separately, and nothing in the tree supplies both. That is an instrument
// that structurally cannot see the thing it is being read as evidence about.
//
// THE FAMILY, stated as the transformation that generates it rather than as a
// list of cases ([[acceptance-must-be-invariant-not-enumerated]]). A pose is a
// member when it carries a FLAT FACET OF MORE THAN ONE TRIANGLE, IN GENERAL
// POSITION, AT SIGNIFICAND WIDTH `b`:
//
//   1. EXACT PLANARITY BY CONSTRUCTION. Every corner of the facet is
//      `o + a*u + b*v` for INTEGER `a`, `b` on the lattice, so the facet is
//      exactly planar as a fact about the input's combinatorics and needs no
//      arithmetic of ours to know. The two triangles of one such quad have the
//      same exact cross: `cross(u, u + v) == cross(u + v, v) == cross(u, v)`.
//   2. GENERAL POSITION. `u` and `v` are differences of JITTERED lattice
//      points, so no coordinate is zero and the plane's coefficients are not
//      small integers. This is what makes the two spellings of one exact cross
//      round DIFFERENTLY.
//   3. WIDTH. At `b` significant bits the products in those crosses are `2b`
//      bits wide and the difference does not cancel exactly.
//
// It REUSES `b3_pose_families.h`'s wide-mantissa generator unchanged -
// `WideDraws`, `WideJitterAt`, `WidePos` and `kWideWidths` - so the jitter is
// the same fixed draw, the coordinate is still an exact `int64` times `2^-b`,
// and `b = 12` is still the CONTROL. Nothing is added to `WideMantissaPoses()`
// itself, so no committed count in any other binary moves.
//
// WHY A CONTROL AT ONE WIDTH IS NOT ENOUGH AND FOUR ARE USED
// ([[run-a-control-at-more-than-one-point]]): the same construction on the
// same combinatorics at four lattice resolutions is the only spelling under
// which a difference between two members is attributable to WIDTH.
//
// THE SOLID is a PARALLELEPIPED `o + a*u + b*v + c*w`, `a, b, c` in `{0, 1}`,
// with `u`, `v`, `w` the three edge vectors of the wide-mantissa family's own
// fat tetrahedron template. Eight vertices, six exactly-planar quad faces,
// twelve triangles, and every face is a coplanar group of exactly two - the
// smallest closed solid in which the fill can fire on a tilted plane. Opposite
// faces are a full edge apart, far outside `tolerance_`, so no group spans two
// faces.
//
// NOTHING HERE IS AN EPSILON, A BAND OR A SNAP, and no coordinate is
// special-cased: the lattice is where the INPUT is built exactly, exactly as
// the wide-mantissa family builds its own.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "../src/shared.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {

using manifold::Manifold;
using manifold::MeshGL64;
using manifold::vec3;
using Impl = manifold::Manifold::Impl;
using b3pose::WideVert;

WideVert Scaled(const WideVert& v, int64_t k) {
  return {v.x * k, v.y * k, v.z * k};
}

/// The eight corners of the parallelepiped, in LATTICE units and exact
/// `int64`: corner `a + 2b + 4c` is `o + a*u + b*v + c*w`.
std::array<WideVert, 8> BoxCorners(const WideVert& o, const WideVert& u,
                                   const WideVert& v, const WideVert& w) {
  std::array<WideVert, 8> out;
  for (int c = 0; c < 2; ++c)
    for (int b = 0; b < 2; ++b)
      for (int a = 0; a < 2; ++a)
        out[a + 2 * b + 4 * c] = o + Scaled(u, a) + Scaled(v, b) + Scaled(w, c);
  return out;
}

/// The parallelepiped as a `Manifold`, at width `b`.
///
/// The six quads are listed by their corner INDICES, so the facet's planarity
/// is a fact about the lattice and survives any orientation flip below.
/// `tagQuads` sets `faceID` to the quad's index on both of its triangles, so a
/// reader can name a facet diagonal from the INPUT's own quads; it exists
/// because upstream #1790 deleted the `coplanarID` fill that used to name it.
Manifold WideBox(const std::array<WideVert, 8>& corner, int b,
                 bool tagQuads = false) {
  MeshGL64 m;
  m.numProp = 3;
  for (const WideVert& c : corner) {
    const vec3 p = b3pose::WidePos(c, b);
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  }
  // Six quads, each split by the diagonal from its first listed corner.
  const int quad[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4},
                          {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
  for (const auto& q : quad) {
    const uint64_t p0 = q[0], p1 = q[1], p2 = q[2], p3 = q[3];
    m.triVerts.push_back(p0);
    m.triVerts.push_back(p1);
    m.triVerts.push_back(p2);
    m.triVerts.push_back(p0);
    m.triVerts.push_back(p2);
    m.triVerts.push_back(p3);
    if (tagQuads) {
      const uint64_t id = static_cast<uint64_t>(&q - &quad[0]);
      m.faceID.push_back(id);
      m.faceID.push_back(id);
    }
  }
  if (Manifold(m).Volume() < 0.0)
    for (size_t t = 0; t + 2 < m.triVerts.size(); t += 3)
      std::swap(m.triVerts[t + 1], m.triVerts[t + 2]);
  return Manifold(m);
}

/// The width-`b` member's origin and three edge vectors, from the wide-mantissa
/// family's own fixed draw. `u`, `v`, `w` are the edge vectors of that family's
/// fat tetrahedron template, so no facet here is anywhere near degenerate.
struct WideFrame {
  WideVert o, u, v, w;
};

WideFrame FrameAt(int b) {
  const std::array<uint64_t, 15> draw = b3pose::WideDraws();
  const std::array<WideVert, 4> c = b3pose::WideCorners(draw, b);
  return {c[0], c[1] - c[0], c[2] - c[0], c[3] - c[0]};
}

/// The face's OWN cross, from its three stored corners - the spelling
/// `SegmentInTrianglePlane` and `SourceNormal` use, never `faceNormal_`.
vec3 OwnCross(const Impl& in, int tri) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
  return manifold::la::cross(p1 - p0, p2 - p0);
}

/// IS THE FACET'S CROSS EXACT AT WIDTH `b`? DERIVED, NOT FITTED.
///
/// A lattice coordinate is `T * 2^b + r` with `|T| <= 4` and `|r| < 2^(b-2)`,
/// so an edge vector component `u_i` is at most about `2^(b+3)` - at most
/// `b + 3` significant bits. The two spellings of one quad's cross are
/// `cross(u, u + v)` and `cross(u + v, v)`, whose largest intermediate is a
/// product of one component by a sum of two, needing at most
/// `(b + 3) + (b + 4) = 2b + 7` bits. While that fits in binary64's 53 every
/// product and every difference is EXACT, both spellings evaluate to exactly
/// `cross(u, v)`, `normalize` divides two bit-identical vectors by the same
/// length, and the fill substitutes a value equal to the member's own.
///
/// So the mechanism is a function of WIDTH ALONE and the boundary is
/// `2b + 7 <= 53`, i.e. `b <= 23`. `kWideWidths` puts TWO members below it
/// (12, 20) and TWO above (30, 40), which is why this test can separate "the
/// effect survives" from "the effect starts here"
/// ([[run-a-control-at-more-than-one-point]]). THE FIRST VERSION OF THIS TEST
/// ASSERTED `b != 12` AND WAS WRONG AT `b20`, which is how the bound was found.
bool FacetCrossIsExact(int b) { return 2 * b + 7 <= 53; }

/// IS A PLANE HEIGHT `dot(cross(u, v), q - p0)` EXACT AT WIDTH `b`? Also
/// derived. The cross needs `2b + 7` bits (above), `q - p0` needs `b + 4`,
/// their product `3b + 11`, and summing three of them `3b + 13`. Exact while
/// that is at most 53, i.e. `b <= 13`. **This is a STRICTLY SMALLER domain
/// than `FacetCrossIsExact`** - `b20`'s cross is exact and its heights are
/// not - and conflating the two is what made my first control assertion here
/// wrong.
bool FacetHeightIsExact(int b) { return 3 * b + 13 <= 53; }

}  // namespace

// `TheCoplanarFillSubstitutesADifferentPlaneOnlyAtWidth` STOOD HERE AND IS
// DELETED (2026-10-21, `cru-claude-replay`). It graded
// `SetNormalsAndCoplanar`'s coplanar flood fill, which upstream deleted in
// #1790: `faceNormal_` is now each triangle's own normalized cross, and
// `TriRef::coplanarID` no longer exists. Its subject is gone, so there is
// nothing for it to measure.

// ---------------------------------------------------------------------------
// THE OPERATOR-LEVEL ARM: `facet.fuse.bN`.
//
// Two parallelepipeds sharing a QUAD FACE exactly, on opposite sides of it -
// `box(o; u, v, w)` and `box(o + w; u, v, w)`. The shared face's four corners
// are computed IN INTEGERS, so the two copies are BIT-IDENTICAL rather than
// equal by rounding, and the union is the tall parallelepiped
// `box(o; u, v, 2w)`. An exactly coincident OPPOSITE-facing pair must fuse:
// the four triangles of the shared quad (two per part) belong to no boundary
// of the union and must not appear in the output.
//
// WHY THIS IS NOT `widemantissa.fuse` AGAIN. That arm's shared face is ONE
// TRIANGLE - a coplanar group of size one, so no fill happens on it. Here the
// shared face is a group of TWO on each side, which is the configuration the
// six live `faceNormal_` consumers were measured on and which nothing
// committed could express. The `b12` and `b20` members are the controls: same
// combinatorics, same incidences, a cross that is still exact.
//
// A VOLUME CHECK IS NOT A TOPOLOGY CHECK, so the topology is graded
// explicitly. Two parallelepipeds meeting on a common face intersect in a set
// of measure zero, so publishing BOTH of them whole gives the exactly right
// total volume by construction - which is how a doubled interior sheet hides.
//
// *** THIS TEST IS RED TODAY AND THAT IS DELIBERATE. *** It is a new failing
// pose family, added under the standing owner approval to widen the corpus
// with poses nothing can clear yet. NOTHING HERE HAS BEEN TUNED GREEN and no
// assertion has been weakened to let a shape pass. Measured at `d0e6f571`,
// DEBUG+ASSERT:
//
//   b12  RAISES kFaceBagsCloseIntoCycles
//   b20  RAISES kFaceBagsCloseIntoCycles
//   b30  RESOLVES WRONG - 24 -> 24 tri (a pass-through), 2 shells, genus -1,
//        IsManifold AND Is2Manifold BOTH TRUE, HasCoplanarOverlap FALSE, all
//        four shared-quad triangles still published, volume exactly the truth
//   b40  RAISES kFaceBagsCloseIntoCycles
//
// IT IS THE SAME CLASS AS `FuseArm.TheOppositeCoincidentPairMustFuse`, SAID
// PLAINLY RATHER THAN PRESENTED AS NEW: an exactly coincident opposite-facing
// pair that does not fuse, and that test is already a deliberate red. What
// this one ADDS is that the shared sheet is a COPLANAR GROUP OF TWO rather
// than a single triangle - the configuration `cru-claude-normalshape`'s six
// consumer sites were measured on, and the one nothing committed could pose.
//
// WIDTH IS NOT THE VARIABLE AT BASE. `b12` and `b20`, where every product in
// the facet's cross is exact, fail too. What separates on width is what
// happens under the ONE-SITE repair held at
// `.claude/lane-reports/cru-claude-fusearm-exact-inplane-gate.patch`: applied
// as a probe and reverted, `b12` and `b20` go to their EXACT TRUTH (24 -> 20
// tri, one shell, genus 0, zero shared-quad triangles) while `b30` and `b40`
// still fail, at the later `kFaceBagFillsExactly`. That is the
// `2b + 7 <= 53` boundary, two control points on each side.
// ---------------------------------------------------------------------------

namespace {

/// The `fuse` pose at width `b`, and the shared quad's four corner positions.
b3pose::Pose FusePose(int b, std::array<vec3, 4>* sharedQuad) {
  const WideFrame f = FrameAt(b);
  const std::array<WideVert, 8> lo = BoxCorners(f.o, f.u, f.v, f.w);
  const std::array<WideVert, 8> hi = BoxCorners(f.o + f.w, f.u, f.v, f.w);
  // The shared quad is `lo`'s `c = 1` face and `hi`'s `c = 0` face - corner
  // indices 4..7 of the first and 0..3 of the second, identical in integers.
  for (int i = 0; i < 4; ++i) {
    EXPECT_EQ(lo[4 + i].x, hi[i].x);
    EXPECT_EQ(lo[4 + i].y, hi[i].y);
    EXPECT_EQ(lo[4 + i].z, hi[i].z);
    (*sharedQuad)[i] = b3pose::WidePos(hi[i], b);
  }
  b3pose::Pose pose;
  pose.name = std::string("facet.fuse.b") + std::to_string(b);
  pose.parts.push_back({WideBox(lo, b), false});
  pose.parts.push_back({WideBox(hi, b), false});
  return pose;
}

struct FuseReading {
  std::string name;
  std::string raisedAt;
  bool resolved = false;
  int inTri = 0, outTri = 0, comps = 0, genus = 0;
  bool isManifold = false, is2Manifold = false, doubled = false;
  int sharedTrisInOutput = 0;
  int coincidentPairs = 0;
  double volume = 0.0, truth = 0.0;
  bool Raised() const { return !raisedAt.empty(); }
};

/// EXACTLY COINCIDENT TRIANGLE PAIRS IN THE OUTPUT, BY POSITION ALONE.
///
/// Two output triangles whose three corner POSITIONS are the same set. No
/// normal, no chart, no tolerance - three `vec3` equalities, which is a
/// structural fact about the emitted mesh and needs no oracle. This exists
/// because `HasCoplanarOverlap` is the shipped answer to the same question and
/// the two are compared against each other below.
int CoincidentTrianglePairs(const Impl& m) {
  std::vector<std::array<vec3, 3>> tri;
  for (size_t t = 0; t < m.NumTri(); ++t) {
    std::array<vec3, 3> c;
    for (const int k : {0, 1, 2})
      c[k] = m.vertPos_[m.halfedge_.Start(3 * t + k)];
    std::sort(c.begin(), c.end(), [](const vec3& x, const vec3& y) {
      if (x.x != y.x) return x.x < y.x;
      if (x.y != y.y) return x.y < y.y;
      return x.z < y.z;
    });
    tri.push_back(c);
  }
  int pairs = 0;
  for (size_t i = 0; i < tri.size(); ++i)
    for (size_t j = i + 1; j < tri.size(); ++j)
      if (tri[i] == tri[j]) ++pairs;
  return pairs;
}

/// How many output triangles have all three corners among the shared quad's
/// four positions. A fused answer leaves none.
int SharedQuadCensus(const Impl& m, const std::array<vec3, 4>& quad) {
  const auto isCorner = [&quad](const vec3& p) {
    for (const vec3& q : quad)
      if (p == q) return true;
    return false;
  };
  int n = 0;
  for (size_t t = 0; t < m.NumTri(); ++t) {
    int hits = 0;
    for (const int k : {0, 1, 2})
      if (isCorner(m.vertPos_[m.halfedge_.Start(3 * t + k)])) ++hits;
    if (hits == 3) ++n;
  }
  return n;
}

FuseReading ReadFuse(int b) {
  std::array<vec3, 4> quad;
  const b3pose::Pose pose = FusePose(b, &quad);
  FuseReading out;
  out.name = pose.name;
  const Impl in = b3pose::PoseInput(pose);
  out.inTri = static_cast<int>(in.NumTri());
  out.truth = b3pose::TruthSolid(pose).Volume();
  Impl emitted;
  out.raisedAt = b3pose::RunCatchingAssertion([&] {
    emitted = manifold::RemoveOverlaps3D(in, nullptr, &out.resolved);
  });
  if (out.Raised()) {
    out.resolved = false;
    return out;
  }
  out.outTri = static_cast<int>(emitted.NumTri());
  out.isManifold = emitted.IsManifold();
  out.is2Manifold = emitted.Is2Manifold();
  out.doubled =
      manifold::HasCoplanarOverlap(emitted, manifold::SheetFacing::kEither);
  out.sharedTrisInOutput = SharedQuadCensus(emitted, quad);
  out.coincidentPairs = CoincidentTrianglePairs(emitted);
  const Manifold man = Manifold::FromImpl(std::make_shared<Impl>(emitted));
  out.comps = static_cast<int>(man.Decompose().size());
  out.genus = man.Genus();
  out.volume = man.Volume();
  return out;
}

}  // namespace

// THE CONSTRUCTION ITSELF RESOLVES, WHICH IS WHAT MAKES THE ARM BELOW A
// FINDING RATHER THAN A BROKEN FIXTURE.
//
// ONE parallelepiped, at every width, with nothing to overlap. If the solid
// were inverted, degenerate, or welded by ingest, this would say so here
// instead of being read as a defect one test down. It is the anti-vacuity
// control this file owes ([[a-probe-built-to-test-a-hypothesis-will-find-ways-
// to-agree-with-it]]): a fixture that cannot pass on the easy case cannot
// accuse the operator on the hard one.
TEST(FacetNormal, TheSingleParallelepipedResolvesAtEveryWidth) {
  for (const int b : b3pose::kWideWidths) {
    const WideFrame f = FrameAt(b);
    const Manifold box = WideBox(BoxCorners(f.o, f.u, f.v, f.w), b);
    const Impl in(box.GetMeshGL64());
    bool resolved = false;
    Impl emitted;
    const std::string raised = b3pose::RunCatchingAssertion(
        [&] { emitted = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });
    std::printf("facet.single.b%-3d raised '%s' resolved %d tri %2d -> %2d\n",
                b, raised.c_str(), resolved, static_cast<int>(in.NumTri()),
                static_cast<int>(emitted.NumTri()));
    EXPECT_TRUE(raised.empty())
        << "facet.single.b" << b << " raised " << raised;
    if (!raised.empty()) continue;
    EXPECT_TRUE(resolved) << "facet.single.b" << b << " did not resolve";
    EXPECT_TRUE(emitted.IsManifold()) << "facet.single.b" << b;
    EXPECT_TRUE(emitted.Is2Manifold()) << "facet.single.b" << b;
    const Manifold man = Manifold::FromImpl(std::make_shared<Impl>(emitted));
    EXPECT_EQ(man.Decompose().size(), 1u) << "facet.single.b" << b;
    EXPECT_EQ(man.Genus(), 0) << "facet.single.b" << b;
    EXPECT_NEAR(man.Volume(), box.Volume(), 1e-12 * std::abs(box.Volume()))
        << "facet.single.b" << b;
  }
}

// AN EXACTLY COINCIDENT OPPOSITE-FACING QUAD FACET MUST FUSE.
//
// Stated as an invariant and not as an enumeration: one shell, genus 0, a
// manifold raw output with no coplanar overlap in it, no copy of the shared
// quad anywhere, and the union's volume. Nothing about triangle counts or
// which assertion happens to fire today.
TEST(FacetNormal, TheSharedQuadFacetMustFuse) {
  for (const int b : b3pose::kWideWidths) {
    const FuseReading r = ReadFuse(b);
    std::printf(
        "%-16s in %2d tri | raised '%s' resolved %d | out %2d tri comp %d "
        "genus %d man %d/%d doubled %d sharedQuadTris %d coincPairs %d | vol "
        "%.17g truth %.17g\n",
        r.name.c_str(), r.inTri, r.raisedAt.c_str(), r.resolved, r.outTri,
        r.comps, r.genus, r.isManifold, r.is2Manifold, r.doubled,
        r.sharedTrisInOutput, r.coincidentPairs, r.volume, r.truth);

    EXPECT_FALSE(r.Raised())
        << r.name << " raised instead of fusing: " << r.raisedAt;
    if (r.Raised()) continue;
    EXPECT_TRUE(r.resolved) << r.name << " did not resolve";
    EXPECT_EQ(r.comps, 1)
        << r.name << " emits " << r.comps
        << " shells; two parallelepipeds glued on a common face enclose ONE "
           "solid";
    EXPECT_EQ(r.genus, 0) << r.name << " is not a topological ball";
    EXPECT_TRUE(r.isManifold) << r.name << ": raw output is not a manifold";
    EXPECT_TRUE(r.is2Manifold) << r.name << ": raw output is not 2-manifold";
    EXPECT_FALSE(r.doubled)
        << r.name << ": the raw output still carries a coplanar overlap";
    // THE DETECTOR AND THE POSITIONS MUST AGREE. `HasCoplanarOverlap` is what
    // `kOutputDoubledSheet` consults, and this counts the same thing from the
    // emitted positions alone. A disagreement is a defect in the DETECTOR
    // whichever way the operator goes, so it is asserted separately from the
    // fusion claim above and reds even on a pose that never fuses.
    EXPECT_EQ(r.coincidentPairs > 0, r.doubled)
        << r.name << ": the output carries " << r.coincidentPairs
        << " exactly coincident triangle pair(s) by position while "
           "HasCoplanarOverlap says "
        << r.doubled
        << " - the shipped doubled-sheet answer disagrees with the emitted "
           "coordinates";
    EXPECT_EQ(r.sharedTrisInOutput, 0)
        << r.name << " still publishes " << r.sharedTrisInOutput
        << " triangle(s) of the shared quad; that facet is interior to the "
           "union and bounds nothing";
    // The volume is a RELATIVE band because the union's exact volume is
    // `2 * |det(u, v, w)| * 2^-3b`, an integer determinant up to 126 bits at
    // `b = 40` which binary64 cannot hold exactly. It is the weaker half of
    // this test and is stated as such.
    EXPECT_NEAR(r.volume, r.truth, 1e-12 * std::abs(r.truth))
        << r.name << ": published volume is not the union's";
  }
}

// ---------------------------------------------------------------------------
// THE DOUBLED-SHEET DETECTOR IS BLIND AT A SHARED CORNER, AND IT IS THE
// SEVENTH SITE OF AN ALREADY-DISSECTED CLASS.
//
// `kOutputDoubledSheet` - the operator's own publish-point check that the
// emitted surface carries no doubled sheet - is `DEBUG_ASSERT(!HasCoplanar
// Overlap(r, SheetFacing::kEither), ...)`. That function decides "the same
// plane" by asking, for each corner `q` of the second triangle,
// `la::dot(n0, q - p0) != 0.0`, OPEN-CODED.
//
// `cru-claude-sharedzero` dissected exactly that expression and repaired SIX
// copies of it with `PointInTrianglePlane` (`src/shared.h`), whose contract
// says why: at `q == p0` the difference is exactly the zero vector and the dot
// is exactly zero, but at `q == p1` or `q == p2` the true zero survives only a
// SIX-MONOMIAL CANCELLATION between products that were already rounded - so a
// CORNER OF A TRIANGLE READS AS NOT LYING IN ITS OWN PLANE. Measured there:
// 96,737 of 243,606 such calls over the ledger, both signs.
//
// THIS COPY WAS NOT AMONG THE SIX. It is compiled only into the
// debug-and-assert build, so no Release run could reach it and the sweep that
// found the other six is a Release-shaped instrument for this one.
//
// WHAT IS ASSERTED, and neither half needs an oracle: the two triangles of a
// coincident pair have THE SAME THREE POSITIONS, so each is in the other's
// plane by definition. `PointInTrianglePlane` must say so at all three
// corners; the open-coded height need not, and where it does not the detector
// returns before it ever projects.
// ---------------------------------------------------------------------------
TEST(FacetNormal, TheDoubledSheetDetectorIsBlindAtASharedCorner) {
  int examined = 0, openCodedMissed = 0, repairedMissed = 0;
  for (const int b : b3pose::kWideWidths) {
    std::array<vec3, 4> quad;
    const b3pose::Pose pose = FusePose(b, &quad);
    const Impl in = b3pose::PoseInput(pose);
    // Every exactly coincident pair OF THE INPUT, by position alone.
    for (size_t t0 = 0; t0 < in.NumTri(); ++t0) {
      for (size_t t1 = t0 + 1; t1 < in.NumTri(); ++t1) {
        std::array<vec3, 3> a, c;
        for (const int k : {0, 1, 2}) {
          a[k] = in.vertPos_[in.halfedge_.Start(3 * t0 + k)];
          c[k] = in.vertPos_[in.halfedge_.Start(3 * t1 + k)];
        }
        std::array<vec3, 3> as = a, cs = c;
        const auto less = [](const vec3& x, const vec3& y) {
          if (x.x != y.x) return x.x < y.x;
          if (x.y != y.y) return x.y < y.y;
          return x.z < y.z;
        };
        std::sort(as.begin(), as.end(), less);
        std::sort(cs.begin(), cs.end(), less);
        if (as != cs) continue;
        ++examined;
        const vec3 n0 = manifold::la::cross(a[1] - a[0], a[2] - a[0]);
        bool openCoded = true, repaired = true;
        for (const int k : {0, 1, 2}) {
          if (manifold::la::dot(n0, c[k] - a[0]) != 0.0) openCoded = false;
          if (!manifold::PointInTrianglePlane(c[k], n0, a[0], a[1], a[2]))
            repaired = false;
        }
        if (!openCoded) {
          ++openCodedMissed;
          std::printf(
              "facet.fuse.b%-3d coincident pair (%zu,%zu): open-coded heights "
              "%.17g %.17g %.17g -> MISSED; PointInTrianglePlane says %d\n",
              b, t0, t1, manifold::la::dot(n0, c[0] - a[0]),
              manifold::la::dot(n0, c[1] - a[0]),
              manifold::la::dot(n0, c[2] - a[0]), static_cast<int>(repaired));
        }
        if (!repaired) ++repairedMissed;
      }
    }
    // AND THE SHIPPED FUNCTION ITSELF, not a test-side re-spelling of it.
    // `HasCoplanarOverlap` is the authority behind `kOutputDoubledSheet`. This
    // input carries two EXACTLY COINCIDENT triangle pairs by construction, so
    // a detector that works must say so at every width. Added by
    // `cru-claude-quaddiag`; it REDS at b30/b40 against a `src/` in which
    // `HasCoplanarOverlap` still open-codes the plane height.
    const bool shipped =
        manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kEither);
    std::printf("facet.fuse.b%-3d shipped HasCoplanarOverlap(input) = %d\n", b,
                static_cast<int>(shipped));
    EXPECT_TRUE(shipped)
        << "b" << b
        << ": the input glues two boxes on a quad, so the doubled sheet is "
           "present in its own coordinates and the detector must see it";
  }
  std::printf(
      "coincident input pairs examined %d | open-coded MISSED %d | repaired "
      "spelling MISSED %d\n",
      examined, openCodedMissed, repairedMissed);

  // Anti-vacuity: the sweep found pairs at all. Without this a zero below
  // would mean the loop never ran.
  EXPECT_EQ(examined, 8)
      << "each of the four widths glues two boxes on a quad, so each carries "
         "two exactly coincident triangle pairs";
  // THE REPAIRED SPELLING IS RIGHT EVERYWHERE. This is the invariant, and it
  // is what the parking's own contract promises.
  EXPECT_EQ(repairedMissed, 0)
      << "PointInTrianglePlane must call a triangle's own corners in its own "
         "plane at every width";
  // THE OPEN-CODED ONE IS NOT, AND THIS RECORDS TODAY'S WRONG STATE. When the
  // seventh copy is repaired this EXPECT reds, AND THAT RED IS THE POINT -
  // flip it to 0 then.
  EXPECT_GT(openCodedMissed, 0)
      << "if this is zero the family has stopped posing the shared-corner "
         "plane question that HasCoplanarOverlap open-codes";
}

// ---------------------------------------------------------------------------
// THE SUBSTITUTED NORMAL REACHES A LIVE CONSUMER'S EXPRESSION.
//
// The test above establishes that the fill substitutes a different plane. This
// one asks the question a CONSUMER asks, on the same shape, with each
// spelling's own operands: `GrazedHalfedge`'s in-plane arm is
// `la::dot(in.faceNormal_[face], b - a) == 0.0`, and the exact answer to the
// same question is `SegmentInTrianglePlane(a, b, p0, p1, p2)` on `face`'s own
// stored corners.
//
// THE POPULATION NEEDS NO ORACLE. On an exactly coincident pair the two
// triangles ARE the same triangle, so every edge of one lies in the other's
// plane by definition - three edges, asked both ways, six per pair. This is
// the same statement `FuseArm.TheSourceCoordinateSpellingIsRightAtEveryWidth`
// makes about the wide-mantissa TETRAHEDRA; what is new here is that the two
// faces are members of a COPLANAR GROUP, so the value the gate reads has been
// flood-filled and is not the face's own.
// ---------------------------------------------------------------------------
TEST(FacetNormal, TheSubstitutedNormalReachesTheInPlaneGate) {
  for (const int b : b3pose::kWideWidths) {
    std::array<vec3, 4> quad;
    const b3pose::Pose pose = FusePose(b, &quad);
    const Impl in = b3pose::PoseInput(pose);
    int asked = 0, gate = 0, ownCross = 0, exact = 0;
    for (size_t t0 = 0; t0 < in.NumTri(); ++t0) {
      for (size_t t1 = 0; t1 < in.NumTri(); ++t1) {
        if (t0 == t1) continue;
        std::array<vec3, 3> a, c;
        for (const int k : {0, 1, 2}) {
          a[k] = in.vertPos_[in.halfedge_.Start(3 * t0 + k)];
          c[k] = in.vertPos_[in.halfedge_.Start(3 * t1 + k)];
        }
        std::array<vec3, 3> as = a, cs = c;
        const auto less = [](const vec3& x, const vec3& y) {
          if (x.x != y.x) return x.x < y.x;
          if (x.y != y.y) return x.y < y.y;
          return x.z < y.z;
        };
        std::sort(as.begin(), as.end(), less);
        std::sort(cs.begin(), cs.end(), less);
        if (as != cs) continue;
        // Every edge of `t0` against `t1`'s plane.
        for (const int k : {0, 1, 2}) {
          const vec3& ea = a[k];
          const vec3& eb = a[(k + 1) % 3];
          ++asked;
          if (manifold::la::dot(in.faceNormal_[t1], eb - ea) == 0.0) ++gate;
          // The THIRD spelling, which holds the QUESTION fixed and changes
          // only the normal: `t1`'s own RAW cross, unnormalized and
          // unsubstituted. Separating it from the gate is what tells the two
          // roundings apart.
          if (manifold::la::dot(manifold::la::cross(c[1] - c[0], c[2] - c[0]),
                                eb - ea) == 0.0)
            ++ownCross;
          if (manifold::SegmentInTrianglePlane(ea, eb, c[0], c[1], c[2]))
            ++exact;
        }
      }
    }
    std::printf(
        "facet.fuse.b%-3d in-plane of %2d:  faceNormal_ DIRECTION %2d  |  "
        "raw own-cross DIRECTION %2d  |  source ENDPOINTS %2d\n",
        b, asked, gate, ownCross, exact);
    EXPECT_EQ(asked, 12) << "b" << b
                         << ": two coincident pairs, three edges each, asked "
                            "both ways";
    // THE INVARIANT. The exact spelling must be right at every width - an edge
    // of one face of a coincident pair IS an edge of the other.
    EXPECT_EQ(exact, asked)
        << "b" << b
        << ": SegmentInTrianglePlane must call every edge of a coincident "
           "pair in the partner's plane";
    // THE RAW OWN-CROSS SPELLING IS THE SEPARATOR, AND IT IS ASSERTED AT THE
    // CONTROL WIDTHS. Where the facet's cross is exact, `dot(cross(u, v), d)`
    // is a difference of exactly representable products and must read exactly
    // zero for a direction that truly lies in the plane. So a disagreement
    // there would be a defect in this test, not in the code.
    if (FacetCrossIsExact(b))
      EXPECT_EQ(ownCross, asked)
          << "b" << b
          << " is a CONTROL: at this width every product in the face's own "
             "cross is exact, so the unnormalized spelling must call every "
             "edge of a coincident pair in the partner's plane";

    // *** THE GATE'S COUNT IS PRINTED AND NOT PINNED, and MY FIRST VERSION OF
    // THIS TEST ASSERTED `gate == asked` AT THE CONTROL WIDTHS AND WAS WRONG.
    // *** It reads 8 of 12 at `b12` and `b20`, where the fill substitutes
    // NOTHING. That is the SECOND rounding, separate from the fill and
    // measured here for the first time on one shape: `SetNormalsAndCoplanar`
    // stores `normalize(n)`, and dividing by an irrational length rounds the
    // components, so `dot(unit, d)` need not be zero even when `dot(n, d)` is
    // exactly zero. `cru-claude-normalshape` names both halves and calls
    // normalization the minor one; on THIS shape it costs 4 of 12 by itself.
    //
    // The two halves therefore compose, and the readings say so:
    //
    //     b12  gate  8 / 12   raw own-cross 12 / 12   (fill substitutes 0)
    //     b20  gate  8 / 12   raw own-cross 12 / 12   (fill substitutes 0)
    //     b30  gate  0 / 12                           (fill substitutes 4)
    //     b40  gate  4 / 12                           (fill substitutes 4)
    //
    // Pinning those four numbers would pin the wrong answer as the accepted
    // one, which is what `FuseArm.TheSourceCoordinateSpellingIsRightAtEvery
    // Width` declines to do for the same reason.
  }
}

// ---------------------------------------------------------------------------
// `EdgeFaceInFacePlane` IS THE SAME UNREPAIRED TERM ON THE SHIPPED PATH, AND
// ITS SHARED-CORNER CASE IS NOT A CORNER CASE - IT IS THE WHOLE QUESTION.
//
// GREPPING THE SHAPE RATHER THAN STOPPING AT THE INSTANCE
// ([[grep-the-shape-before-fixing-the-instance]]): `PointInTrianglePlane` has
// ZERO users in `src/boolean_result.cpp`. `cru-claude-sharedzero` repaired six
// copies of the shared-corner plane term and all six are in `src/shared.h` and
// `src/boolean3.cpp`. That file has TWO more, open-coded:
//
//   * `HasCoplanarOverlap`, graded by the test above - debug-and-assert only;
//   * `EdgeFaceInFacePlane`, which has NINE live call sites in that file,
//     including `HalfedgeIsFlat` - and `HalfedgeIsFlat` is the conjunct that
//     scopes four separate arms of the operator.
//
// *** I PREDICTED THE SHARED-CORNER TERM WAS THE CAUSE HERE AND THE
// MEASUREMENT REFUTED IT. THE PREDICTION IS KEPT BECAUSE THE NEGATIVE RESULT
// IS THE USEFUL PART. *** `EdgeFaceInFacePlane(in, he, face)` tests all three
// corners of the far triangle against `face`'s plane, and two of them ARE
// corners of `face` - so the fragile six-monomial term is reached on two of
// every three heights, exactly as predicted. But adding
// `PointInTrianglePlane`'s corner guard changes NOTHING here, at any width
// (12, 4, 0, 0 both ways below). **THE CORNER GUARD IS NOT THE REPAIR FOR THIS
// SITE**, and a lane arriving with that idea can stop.
//
// THE CORNER THAT FAILS IS THE ONE THAT IS NOT A CORNER. Across a quad's
// diagonal the far triangle's third vertex is the QUAD'S FOURTH CORNER - in
// the plane by integer construction, but not a corner of the triangle being
// tested, so no equality can certify it and its height must be decided by
// arithmetic. That height is `dot(cross(u, v), q - p0)`, a DEGREE-3 product
// needing about `3b + 13` bits, which leaves binary64 at `b = 14` - far below
// the `2b + 7` boundary at which the cross itself stops being exact. That is
// why `b20`, whose cross IS exact, already reads 4 of 12.
//
// THE QUESTION HAS A FREE TRUE ANSWER ON THIS SHAPE. Each quad face of the
// parallelepiped is exactly planar by integer construction, so the two
// triangles across its diagonal ARE one flat facet, and the true answer is
// fixed by the input's combinatorics with no oracle of ours.
//
// WHAT IS MEASURED, DEBUG+ASSERT, twelve diagonals per member (six quads, each
// asked from both sides):
//
//     b12   shipped 12 / 12    with the corner guard 12 / 12
//     b20   shipped  4 / 12    with the corner guard  4 / 12
//     b30   shipped  0 / 12    with the corner guard  0 / 12
//     b40   shipped  0 / 12    with the corner guard  0 / 12
//
// So above 14 significant bits the operator reads AN EXACTLY PLANAR QUAD'S OWN
// TRIANGULATION DIAGONAL AS A FOLD OF THE SURFACE. `HalfedgeIsFlat` is this
// function plus a facing sign and it has eight further call sites; four arms of
// the operator are scoped by it. A tilted flat face cut into triangles is not
// an adversarial input - it is what a CAD part is made of.
//
// The body below is `EdgeFaceInFacePlane` VERBATIM (the same reimplementation
// `test/b3_frame_falsifier_test.cpp` already keeps, for the same reason: the
// symbol is file-local to `boolean_result.cpp`).
// ---------------------------------------------------------------------------

namespace {

/// `SourceNormal(in, face)` - the face's own cross from its stored corners.
vec3 SourceNormalOf(const Impl& in, int face) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
  return manifold::la::cross(p1 - p0, p2 - p0);
}

/// `EdgeFaceInFacePlane`, verbatim.
bool EdgeFaceInFacePlaneAsShipped(const Impl& in, int he, int face) {
  const int tri = std::max(he / 3, face);
  face = std::min(he / 3, face);
  const vec3 nf = SourceNormalOf(in, face);
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  for (const int c : {0, 1, 2})
    if (manifold::la::dot(
            nf, in.vertPos_[in.halfedge_.Start(3 * tri + c)] - p0) != 0.0)
      return false;
  return true;
}

/// The same question with the corner guard the other six sites now carry.
bool EdgeFaceInFacePlaneGuarded(const Impl& in, int he, int face) {
  const int tri = std::max(he / 3, face);
  face = std::min(he / 3, face);
  const vec3 nf = SourceNormalOf(in, face);
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
  for (const int c : {0, 1, 2})
    if (!manifold::PointInTrianglePlane(
            in.vertPos_[in.halfedge_.Start(3 * tri + c)], nf, p0, p1, p2))
      return false;
  return true;
}

}  // namespace

TEST(FacetNormal, TheFlatFacetDiagonalIsReadAsAFold) {
  for (const int b : b3pose::kWideWidths) {
    const WideFrame f = FrameAt(b);
    const Impl in(WideBox(BoxCorners(f.o, f.u, f.v, f.w), b, /*tagQuads=*/true)
                      .GetMeshGL64());
    // Every halfedge whose two faces are ONE input quad is a facet diagonal -
    // the flat seam the question is about. The quad is named by the `faceID`
    // `WideBox` tags it with (upstream #1790 deleted `coplanarID`).
    int diagonals = 0, shipped = 0, guarded = 0;
    for (size_t h = 0; h < in.halfedge_.size(); ++h) {
      const int mine = static_cast<int>(h) / 3;
      const int other = in.halfedge_.Pair(static_cast<int>(h)) / 3;
      if (in.meshRelation_.triRef[mine].faceID !=
          in.meshRelation_.triRef[other].faceID)
        continue;
      ++diagonals;
      if (EdgeFaceInFacePlaneAsShipped(in, static_cast<int>(h), other))
        ++shipped;
      if (EdgeFaceInFacePlaneGuarded(in, static_cast<int>(h), other)) ++guarded;
    }
    std::printf(
        "facet.box.b%-3d facet diagonals %2d  |  EdgeFaceInFacePlane says flat "
        "%2d  |  with the corner guard %2d\n",
        b, diagonals, shipped, guarded);

    // Anti-vacuity: six quads, each diagonal seen from both sides.
    EXPECT_EQ(diagonals, 12)
        << "b" << b << ": six quad faces, each diagonal asked from both sides";
    // THE CONTROL. Where the whole height is exact the question has no room to
    // be wrong, and both spellings must call every diagonal flat. `b12` is the
    // only member below `3b + 13 <= 53`.
    if (FacetHeightIsExact(b)) {
      EXPECT_EQ(shipped, diagonals)
          << "b" << b
          << " is a CONTROL: every product in the height is exact here, so the "
             "shipped question must call an exactly-planar quad's own diagonal "
             "flat";
      EXPECT_EQ(guarded, diagonals) << "b" << b << " control, guarded spelling";
    }
    // THE CORNER GUARD BUYS NOTHING AT THIS SITE, AND THAT IS THE FINDING.
    // Asserted as an equality rather than left as a printed pair, so the day
    // someone makes the guard help here this reds and says so.
    EXPECT_EQ(shipped, guarded)
        << "b" << b
        << ": PointInTrianglePlane's corner guard changed this answer. It did "
           "not when this was written - the failing corner is the QUAD'S "
           "FOURTH VERTEX, which is not a corner of the triangle being tested, "
           "so no equality can certify it. If this reds, the guard has become "
           "the repair for this site and the note above needs rewriting";
    // TODAY'S WRONG STATE, RECORDED RATHER THAN ACCEPTED. Above the exact
    // width the shipped question is wrong on at least one diagonal. When this
    // reds the defect is fixed - flip it to `EXPECT_EQ(shipped, diagonals)`.
    if (!FacetHeightIsExact(b))
      EXPECT_LT(shipped, diagonals)
          << "b" << b
          << ": if this is no longer short, the flat-seam question has been "
             "repaired at width and this pin should become an equality";
  }
}
