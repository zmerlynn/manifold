// LANE SCAFFOLDING AND ONE SCREEN - cru-claude-fusearm.
//
// THE QUESTION. `widemantissa.fuse.b30` publishes `genus=-1 comp=2` at the
// EXACT truth volume, on a pair whose generator's header says MUST FUSE - two
// tetrahedra sharing a triangular face exactly, on opposite sides of it. The
// ledger scores that `ok`, because `ok` is `resolved && !wrong` and `wrong` is
// a band on the symmetric difference (preamble 8.8575: the ledger's pass rule
// is weaker than the finish line).
//
// A VOLUME ORACLE IS STRUCTURALLY UNABLE TO SEE THIS. Two tetrahedra meeting on
// a common face intersect in a set of measure zero, so publishing BOTH of them
// whole gives the right total volume BY CONSTRUCTION. The defect is entirely in
// the topology, and every reading below is structural.
//
// A THREE-ROW TABLE IS NOT A CONTROL EITHER. `stack` reads comp=1 and `shift`
// reads comp=2, but those are different constructions, so reading `fuse`'s 2
// against them is a correlate. What is used here instead is the ONE-PARAMETER
// control: the same construction with the jitter forced to zero, which is the
// only variable that separates them.
//
// WHAT THIS FILE ESTABLISHED, so a reader need not re-derive it: the output IS
// the input (8 vert / 8 tri in and out, both copies of the shared triangle
// still present, six vertices at three duplicated positions); the untilted
// control emits the fused bipyramid (5 vert / 6 tri, one shell, genus 0, the
// shared triangle gone); and the first divergence is `GrazedHalfedge`'s
// in-plane arm in `src/boolean_result.cpp`, which asks PARALLELISM against the
// rounded `faceNormal_` where the face's own SOURCE corners answer exactly.
//
// WHAT THIS FILE GRADES IN WHICH BUILD. All four tests build, run and pass in
// all three configurations - DEBUG+ASSERT, DEBUG/no-assert and Release/
// no-assert - and none of them is a `GTEST_SKIP`. Until
// `cru-claude-releasetree` this file did not COMPILE with `MANIFOLD_DEBUG=OFF`
// at all: it named `CoplanarHandoffStats` (since deleted), `ParityTally` and
// `OpenFaceBagCount`
// with no guard, and it was the ONLY such file in `test/`, so `make` failed and
// the whole Release test tree was one binary short. What the guards below cost
// in Release is the OPERATOR'S OWN READOUTS, which do not exist there by
// design; what is still graded is everything measured off the emitted complex,
// which is what the screen asserts. `Reading::Raised()` is ALWAYS false without
// `MANIFOLD_ASSERT` (`RunCatchingAssertion`'s `#else` arm just runs the body),
// so the `EXPECT_FALSE(got.Raised())` in the screen is vacuous in two of the
// three builds - it is the surrounding property assertions, not that line, that
// carry the screen outside DEBUG+ASSERT.
#include <algorithm>
#include <array>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "../src/shared.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::Manifold;
using manifold::vec3;

// ---------------------------------------------------------------------------
// THE TWO INPUTS. The tilted one is the committed pose, taken through
// `b3pose::PoseInput` so it is the SAME mesh the ledger grades and not a
// re-derivation of it. The untilted one is the same construction with the
// jitter draw replaced by zero, built here rather than by editing the family.
// ---------------------------------------------------------------------------

const b3pose::Pose* FusePose(int b) {
  static const std::vector<b3pose::Pose> poses = b3pose::WideMantissaPoses();
  const std::string want = "widemantissa.fuse.b" + std::to_string(b);
  for (const b3pose::Pose& p : poses)
    if (p.name == want) return &p;
  return nullptr;
}

/// The `fuse` arm at width `b` with the jitter FORCED TO ZERO. Every other step
/// is the family's own: the same template tetrahedron, the same
/// `e = a + b + c - d` apex computed in integers, the same `2^-b` scaling. It
/// is the same SOLID at every width, so the four untilted members are one
/// control point repeated rather than four.
b3pose::Pose UntiltedFuse(int b) {
  const int64_t unit = int64_t{1} << b;
  b3pose::WideVert v[4];
  for (int i = 0; i < 4; ++i)
    v[i] = {b3pose::kWideTet[i][0] * unit, b3pose::kWideTet[i][1] * unit,
            b3pose::kWideTet[i][2] * unit};
  const vec3 a = b3pose::WidePos(v[0], b), c1 = b3pose::WidePos(v[1], b),
             c2 = b3pose::WidePos(v[2], b), d = b3pose::WidePos(v[3], b);
  const b3pose::WideVert e = v[0] + v[1] + v[2] - v[3];
  b3pose::Pose p;
  p.name = "untilted.fuse.b" + std::to_string(b);
  p.parts = {{b3pose::Tet(a, c1, c2, d), false},
             {b3pose::Tet(a, c1, c2, b3pose::WidePos(e, b)), false}};
  return p;
}

/// The shared face's three corners at width `b`, from the GENERATOR'S OWN
/// integers.
///
/// IT IS NOT READ OFF `pose.parts[0].shape.GetMeshGL64()` SLOTS 0/1/2, AND THAT
/// WAS THIS PROBE'S FIRST BUG. `Manifold`'s ingest reorders vertices by Morton
/// code, so those slots are not the `a, c1, c2` the constructor was handed.
/// Reading them that way made the INPUT census report one shared triangle where
/// the construction guarantees two - it would have reported a defect in the
/// family rather than in the operator.
void SharedCorners(int b, bool tilted, vec3* p, vec3* q, vec3* r) {
  const int64_t unit = int64_t{1} << b;
  std::array<b3pose::WideVert, 4> v;
  if (tilted) {
    v = b3pose::WideCorners(b3pose::WideDraws(), b);
  } else {
    for (int i = 0; i < 4; ++i)
      v[i] = {b3pose::kWideTet[i][0] * unit, b3pose::kWideTet[i][1] * unit,
              b3pose::kWideTet[i][2] * unit};
  }
  *p = b3pose::WidePos(v[0], b);
  *q = b3pose::WidePos(v[1], b);
  *r = b3pose::WidePos(v[2], b);
}

// ---------------------------------------------------------------------------
// THE READINGS. Every one is a structural fact about a mesh, computed with
// integer bookkeeping and EXACT position equality - never a distance, never a
// band. The shared face's corners are bit-identical in both input parts by the
// generator's own integer construction, so exact comparison is a certified
// question here and not a tolerance.
// ---------------------------------------------------------------------------

struct Shell {
  std::vector<int> tris;
  int verts = 0;
  int edges = 0;
  int chi = 0;
};

/// Face-connected components of a halfedge complex, walked through `Pair`.
/// This recovers the same decomposition the ledger's `comp` reports, but PER
/// SHELL, so each one's Euler characteristic can be read on its own - which is
/// what turns `genus = -1` from a number into "two topological spheres".
std::vector<Shell> Shells(const Impl& m) {
  const int tris = static_cast<int>(m.NumTri());
  std::vector<int> comp(tris, -1);
  std::vector<Shell> out;
  for (int seed = 0; seed < tris; ++seed) {
    if (comp[seed] >= 0) continue;
    const int id = static_cast<int>(out.size());
    out.push_back({});
    std::vector<int> stack{seed};
    comp[seed] = id;
    while (!stack.empty()) {
      const int t = stack.back();
      stack.pop_back();
      out[id].tris.push_back(t);
      for (int k = 0; k < 3; ++k) {
        const int pair = m.halfedge_.Pair(3 * t + k);
        if (pair < 0) continue;
        const int n = pair / 3;
        if (comp[n] < 0) {
          comp[n] = id;
          stack.push_back(n);
        }
      }
    }
  }
  for (Shell& s : out) {
    std::set<int> verts;
    std::set<std::pair<int, int>> edges;
    for (const int t : s.tris)
      for (int k = 0; k < 3; ++k) {
        const int a = m.halfedge_.Start(3 * t + k);
        const int b = m.halfedge_.End(3 * t + k);
        verts.insert(a);
        verts.insert(b);
        edges.insert({std::min(a, b), std::max(a, b)});
      }
    s.verts = static_cast<int>(verts.size());
    s.edges = static_cast<int>(edges.size());
    s.chi = s.verts - s.edges + static_cast<int>(s.tris.size());
  }
  return out;
}

/// How many triangles of `m` have EXACTLY the three given positions as their
/// corner set, split by whether the winding agrees with `(p, q, r)` or opposes
/// it. On the input this reads 1 and 1 - that IS the opposite-facing coincident
/// pair. On a correctly fused output it must read 0 and 0: the shared face is
/// interior to the bipyramid and bounds nothing.
void SharedFaceCensus(const Impl& m, const vec3& p, const vec3& q,
                      const vec3& r, int* same, int* opposed) {
  *same = 0;
  *opposed = 0;
  const std::array<vec3, 3> want{p, q, r};
  for (int t = 0; t * 3 < static_cast<int>(m.halfedge_.size()); ++t) {
    std::array<vec3, 3> got;
    for (int k = 0; k < 3; ++k)
      got[k] = m.vertPos_[m.halfedge_.Start(3 * t + k)];
    for (int s = 0; s < 3; ++s) {
      if (got[0] == want[s] && got[1] == want[(s + 1) % 3] &&
          got[2] == want[(s + 2) % 3]) {
        ++*same;
      } else if (got[0] == want[s] && got[1] == want[(s + 2) % 3] &&
                 got[2] == want[(s + 1) % 3]) {
        ++*opposed;
      }
    }
  }
}

/// How many vertices share their exact position with another, and the largest
/// multiplicity. A fused answer leaves none; two shells each carrying their own
/// copy of the shared triangle leave six at multiplicity two.
void PositionDuplicates(const Impl& m, int* dupVerts, int* maxMult) {
  std::map<std::array<double, 3>, int> seen;
  for (const vec3& v : m.vertPos_) ++seen[{v.x, v.y, v.z}];
  *dupVerts = 0;
  *maxMult = 0;
  for (const auto& kv : seen) {
    if (kv.second > 1) *dupVerts += kv.second;
    *maxMult = std::max(*maxMult, kv.second);
  }
}

struct Reading {
  std::string name;
  bool resolved = false;
  std::string raisedAt;
  int inVert = 0, inTri = 0;
  int numVert = 0, numTri = 0;
  int comps = 0, genus = 0;
  bool isManifold = false, is2Manifold = false;
  double volume = 0.0, truthVolume = 0.0;
  int sharedSame = 0, sharedOpposed = 0;
  int dupVerts = 0, maxMult = 0;
  bool dblSame = false, dblOpposite = false, dblEither = false;
  bool tallyRan = false;
  int oddEdges = 0, oddPairs = 0;
  bool bagsRan = false;
  int openBags = 0;
  // `ParityTally` and `OpenFaceBagCount` are declared inside
  // `#ifdef MANIFOLD_DEBUG` in `src/remove_overlaps3.h`, and so are the two
  // `RemoveOverlaps3D` parameters that fill them - release trusts between
  // layers, so the readouts do not exist there at all. The two locals in
  // `Read` below are the only things in this file that need the guard. (A
  // third readout, the coplanar handoff census, is deleted with the handoff.)
  std::vector<Shell> shells;
  bool Raised() const { return !raisedAt.empty(); }
};

Reading Read(const b3pose::Pose& pose, const vec3& p, const vec3& q,
             const vec3& r) {
  Reading out;
  out.name = pose.name;
  const Impl in = b3pose::PoseInput(pose);
  const Manifold truth = b3pose::TruthSolid(pose);
  out.truthVolume = truth.Volume();
  out.inVert = static_cast<int>(in.NumVert());
  out.inTri = static_cast<int>(in.NumTri());
  Impl emitted;
#ifdef MANIFOLD_DEBUG
  manifold::ParityTally tally;
  manifold::OpenFaceBagCount bags;
  out.raisedAt = b3pose::RunCatchingAssertion([&] {
    emitted =
        manifold::RemoveOverlaps3D(in, nullptr, &out.resolved, &tally, &bags);
  });
  out.tallyRan = tally.has_value();
  if (out.tallyRan) {
    out.oddEdges = static_cast<int>(tally->oddSourceEdges.size());
    out.oddPairs = static_cast<int>(tally->oddFacePairSegments.size());
  }
  out.bagsRan = bags.has_value();
  if (out.bagsRan) out.openBags = *bags;
#else
  // Release: the three-argument form is the whole operator. `tallyRan` and
  // `bagsRan` stay FALSE, which is what `Print` reports, so a reader cannot
  // mistake "the count did not run" for "the count ran and found nothing" -
  // the same distinction `std::nullopt` carries in the Debug build.
  out.raisedAt = b3pose::RunCatchingAssertion([&] {
    emitted = manifold::RemoveOverlaps3D(in, nullptr, &out.resolved);
  });
#endif
  if (out.Raised()) {
    out.resolved = false;
    return out;
  }
  out.dblSame =
      manifold::HasCoplanarOverlap(emitted, manifold::SheetFacing::kSame);
  out.dblOpposite =
      manifold::HasCoplanarOverlap(emitted, manifold::SheetFacing::kOpposite);
  out.dblEither =
      manifold::HasCoplanarOverlap(emitted, manifold::SheetFacing::kEither);
  out.numVert = static_cast<int>(emitted.NumVert());
  out.numTri = static_cast<int>(emitted.NumTri());
  out.isManifold = emitted.IsManifold();
  out.is2Manifold = emitted.Is2Manifold();
  out.shells = Shells(emitted);
  SharedFaceCensus(emitted, p, q, r, &out.sharedSame, &out.sharedOpposed);
  PositionDuplicates(emitted, &out.dupVerts, &out.maxMult);
  const Manifold man = Manifold::FromImpl(std::make_shared<Impl>(emitted));
  out.comps = static_cast<int>(man.Decompose().size());
  out.genus = man.Genus();
  out.volume = man.Volume();
  return out;
}

void Print(const Reading& r) {
  std::printf("\n=== %s\n", r.name.c_str());
#ifdef MANIFOLD_DEBUG
  std::printf("    tally=%d oddEdges=%d oddPairs=%d | bags=%d open=%d\n",
              r.tallyRan, r.oddEdges, r.oddPairs, r.bagsRan, r.openBags);
#else
  std::printf(
      "    operator readouts (tally, bags) are DEBUG-ONLY and this is"
      " a MANIFOLD_DEBUG=OFF build - the surface below is measured, they are"
      " ABSENT rather than zero\n");
#endif
  if (r.Raised()) {
    std::printf("    RAISED %s\n", r.raisedAt.c_str());
    return;
  }
  std::printf("    in: vert=%d tri=%d   out: vert=%d tri=%d comp=%d genus=%d\n",
              r.inVert, r.inTri, r.numVert, r.numTri, r.comps, r.genus);
  std::printf("    resolved=%d IsManifold=%d Is2Manifold=%d\n", r.resolved,
              r.isManifold, r.is2Manifold);
  std::printf("    output HasCoplanarOverlap: same=%d opposite=%d either=%d\n",
              r.dblSame, r.dblOpposite, r.dblEither);
  std::printf("    volume=%.17g truth=%.17g\n", r.volume, r.truthVolume);
  std::printf("    shared face in output: same-winding=%d opposed=%d\n",
              r.sharedSame, r.sharedOpposed);
  std::printf("    position duplicates: %d verts, max multiplicity %d\n",
              r.dupVerts, r.maxMult);
  for (size_t i = 0; i < r.shells.size(); ++i)
    std::printf("    shell %zu: tri=%zu vert=%d edge=%d chi=%d\n", i,
                r.shells[i].tris.size(), r.shells[i].verts, r.shells[i].edges,
                r.shells[i].chi);
}

/// The two triangles of `in` whose corner set is exactly `{p, q, r}`.
std::vector<int> SharedFaces(const Impl& in, const vec3& p, const vec3& q,
                             const vec3& r) {
  std::vector<int> out;
  for (int t = 0; t * 3 < static_cast<int>(in.halfedge_.size()); ++t) {
    int hits = 0;
    for (int k = 0; k < 3; ++k) {
      const vec3& v = in.vertPos_[in.halfedge_.Start(3 * t + k)];
      if (v == p || v == q || v == r) ++hits;
    }
    if (hits == 3) out.push_back(t);
  }
  return out;
}

}  // namespace

// ===========================================================================
// THE SCREEN. IT IS RED, AND THE RED IS THE POINT.
// ===========================================================================
//
// AN EXACTLY COINCIDENT OPPOSITE-FACING PAIR MUST FUSE. That is the owner's
// recorded position ([[zero-measure-contact-is-not-an-overlap]]) and the
// generator's own header states it as this arm's purpose. Two tetrahedra glued
// on a shared triangular face, apexes on opposite sides, enclose ONE solid - a
// triangular bipyramid - whose boundary does not contain that triangle.
//
// WHY THIS EXISTS SEPARATELY FROM THE LEDGER, and it is the whole reason the
// row was not simply flipped. The ledger is a CHANGE DETECTOR, not an oracle:
// its `ok` means "resolved and produced this solid", and
// `widemantissa.fuse.b30` earns that word on VOLUME alone while publishing two
// shells where the truth is one. Editing the row to `fail` would make the
// operator and the committed answer disagree and would red the `dyadic-sweep`
// gate on a pinned string - breaking the detector to make a point. So the row
// keeps recording what the operator DOES (it already carries `genus=-1
// comp=2`), and the wrongness is graded HERE, where it can be stated as a
// property.
//
// IT IS AN INVARIANT AND NOT AN ENUMERATION
// ([[acceptance-must-be-invariant-not-enumerated]]): one shell, genus 0, and no
// copy of the shared triangle anywhere in the output. Nothing about widths,
// triangle counts, or which assertion happens to fire today.
//
// IT CARRIES ITS OWN ANTI-VACUITY CONTROL. The same statements are asserted of
// the UNTILTED member, which passes them all today. So this cannot be satisfied
// by an operator that stops emitting anything, and it cannot be made green by
// looking at less.
//
// STATUS AT THE TIP, measured by `cru-claude-fusearm` in DEBUG+ASSERT:
// `b12`, `b20` and `b40` RAISE `kFaceBagsCloseIntoCycles`; `b30` resolves and
// publishes both tetrahedra whole. The first divergence against the untilted
// control was `GrazedHalfedge`'s in-plane arm (since deleted), which asked
// `la::dot(in.faceNormal_[face], b - a) == 0.0` - PARALLELISM against the
// normalized, coplanar-flood-filled `faceNormal_` - where the face's own SOURCE
// corners answer exactly. A held patch replacing that one expression with this
// file's own `SegmentInTrianglePlane` spelling
// (`.claude/lane-reports/cru-claude-fusearm-exact-inplane-gate.patch`) takes
// `b12`, `b20` and `b40` to their exact truth with a FOUR-ROW whole-ledger diff
// and nothing else moved. **`b30` still fails with that patch**, at a SECOND
// and downstream defect (`kFaceBagFillsExactly`, face 0 under-filled), so this
// screen is expected to go three-quarters green before it goes green.
TEST(FuseArm, TheOppositeCoincidentPairMustFuse) {
  for (const int b : {12, 20, 30, 40}) {
    const b3pose::Pose* tilted = FusePose(b);
    ASSERT_NE(tilted, nullptr) << "widemantissa.fuse.b" << b << " is gone";
    vec3 p, q, r;
    SharedCorners(b, true, &p, &q, &r);
    const Reading got = Read(*tilted, p, q, r);
    EXPECT_FALSE(got.Raised())
        << got.name << " raised instead of fusing: " << got.raisedAt;
    if (!got.Raised()) {
      EXPECT_EQ(got.comps, 1)
          << got.name << " emits " << got.comps
          << " shells; an exactly coincident opposite-facing pair encloses ONE "
             "solid";
      EXPECT_EQ(got.genus, 0) << got.name << " emits genus " << got.genus;
      EXPECT_EQ(got.sharedSame + got.sharedOpposed, 0)
          << got.name << " still carries the shared triangle "
          << (got.sharedSame + got.sharedOpposed)
          << " times in its OUTPUT (same-winding " << got.sharedSame
          << ", opposed " << got.sharedOpposed
          << "); that face is interior to the fused solid and bounds nothing";
    }

    // THE CONTROL, IN THE SAME TEST so a green here is never vacuous.
    const b3pose::Pose flat = UntiltedFuse(b);
    vec3 fp, fq, fr;
    SharedCorners(b, false, &fp, &fq, &fr);
    const Reading control = Read(flat, fp, fq, fr);
    ASSERT_FALSE(control.Raised())
        << control.name
        << " RAISED - the untilted control no longer fuses either, so this "
           "test has stopped separating anything: "
        << control.raisedAt;
    EXPECT_EQ(control.comps, 1) << control.name;
    EXPECT_EQ(control.genus, 0) << control.name;
    EXPECT_EQ(control.sharedSame + control.sharedOpposed, 0) << control.name;
    EXPECT_DOUBLE_EQ(control.volume, control.truthVolume) << control.name;
  }
}

// THE FAMILY STILL POSES THE QUESTION - checked at the INPUT, with no operator
// in the loop, so a change in the operator can never make this pass by
// accident.
//
// Both parts must carry the shared triangle with OPPOSITE windings (that is
// what "opposite-facing coincident pair" means), and the two apexes must be on
// opposite sides of its plane by exact sign.
//
// THE APEX HEIGHTS ARE NOT EQUAL IN MAGNITUDE, and the generator's header says
// they are. `e = a + b + c - d` gives `h(e) = 2 * dot(n, a) - dot(n, d)`
// against
// `-h(d) = dot(n, a) - dot(n, d)`, so it is the reflection of `d` in that plane
// only when the origin lies IN the plane. The two tetrahedra genuinely differ
// in volume and the truth is NOT twice either one. The SIGN is what the arm
// needs and the sign is what is asserted.
TEST(FuseArm, TheInputIsAnOpposedCoincidentPairAtEveryWidth) {
  for (const int b : {12, 20, 30, 40}) {
    const b3pose::Pose* pose = FusePose(b);
    ASSERT_NE(pose, nullptr);
    vec3 p, q, r;
    SharedCorners(b, true, &p, &q, &r);
    const Impl in = b3pose::PoseInput(*pose);
    int same = 0, opposed = 0;
    SharedFaceCensus(in, p, q, r, &same, &opposed);
    std::printf(
        "%s input: vert=%d tri=%d shared face same-winding=%d opposed=%d\n",
        pose->name.c_str(), static_cast<int>(in.NumVert()),
        static_cast<int>(in.NumTri()), same, opposed);
    EXPECT_EQ(same, 1) << pose->name;
    EXPECT_EQ(opposed, 1) << pose->name;

    const vec3 n = manifold::la::cross(q - p, r - p);
    std::vector<double> heights;
    for (const vec3& v : in.vertPos_) {
      if (v == p || v == q || v == r) continue;
      heights.push_back(manifold::la::dot(n, v - p));
    }
    ASSERT_EQ(heights.size(), 2u) << pose->name << " is not two tetrahedra";
    std::printf("%s apex heights: %.17g and %.17g\n", pose->name.c_str(),
                heights[0], heights[1]);
    EXPECT_LT(heights[0] * heights[1], 0.0)
        << pose->name << " apexes are NOT on opposite sides of the shared face";
  }
}

// THE SOURCE-COORDINATE SPELLING IS RIGHT AT EVERY WIDTH. This is the
// mechanism, stated as the half that is an invariant.
//
// On a coincident pair the two faces are THE SAME TRIANGLE, so the true answer
// needs no oracle: an edge of one IS an edge of the other, bit for bit, so it
// lies in that plane and every height is exactly zero as a real number. Six
// such (halfedge, partner plane) pairs exist - three edges, asked both ways.
//
// WHAT IS ASSERTED is only the direction that must always hold:
// `SegmentInTrianglePlane` (`src/shared.h`, through `PointInTrianglePlane`'s
// corner guard) calls all six in-plane, at every width, tilted and untilted.
// **The `faceNormal_` gate's count is PRINTED AND NOT PINNED**, deliberately:
// it reads 0, 2, 2 and 4 of 6 on the tilted members today, and pinning those
// would be pinning the wrong answer as the accepted one - the thing this lane
// declined to do to the ledger row.
TEST(FuseArm, TheSourceCoordinateSpellingIsRightAtEveryWidth) {
  const auto scan = [](const b3pose::Pose& pose, int b, bool tilted) {
    vec3 p, q, r;
    SharedCorners(b, tilted, &p, &q, &r);
    const Impl in = b3pose::PoseInput(pose);
    const std::vector<int> shared = SharedFaces(in, p, q, r);
    ASSERT_EQ(shared.size(), 2u) << pose.name;
    int gate = 0, sourceCross = 0, endpoints = 0;
    for (const int which : {0, 1}) {
      const int me = shared[which], other = shared[1 - which];
      const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * other)];
      const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * other + 1)];
      const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * other + 2)];
      // `SourceNormal(in, other)`, whose body is file-local to
      // `boolean_result.cpp`: the face's OWN cross, not the flood-filled one.
      const vec3 srcN = manifold::la::cross(p1 - p0, p2 - p0);
      for (int k = 0; k < 3; ++k) {
        const int e = 3 * me + k;
        const vec3& ea = in.vertPos_[in.halfedge_.Start(e)];
        const vec3& eb = in.vertPos_[in.halfedge_.End(e)];
        if (manifold::la::dot(in.faceNormal_[other], eb - ea) == 0.0) ++gate;
        if (manifold::la::dot(srcN, eb - ea) == 0.0) ++sourceCross;
        if (manifold::SegmentInTrianglePlane(ea, eb, p0, p1, p2)) ++endpoints;
      }
    }
    const int source = endpoints;
    std::printf(
        "%-26s in-plane of 6:  faceNormal_ DIRECTION %d  |  sourceCross "
        "DIRECTION %d  |  source ENDPOINTS %d\n",
        pose.name.c_str(), gate, sourceCross, endpoints);
    EXPECT_EQ(source, 6)
        << pose.name
        << ": an edge of one face of an exactly coincident pair IS an edge of "
           "the other, so it lies in that plane by construction. "
           "SegmentInTrianglePlane must say so at every width";
  };
  for (const int b : {12, 20, 30, 40}) {
    const b3pose::Pose* pose = FusePose(b);
    ASSERT_NE(pose, nullptr);
    scan(*pose, b, true);
    scan(UntiltedFuse(b), b, false);
  }
}

// THE DISSECTION, WHICH GRADES NOTHING. Prints each tilted member beside its
// untilted control: the emitted surface, its shells, the shared face's census
// in the output, and the operator's own debug readouts from the SAME run. This
// is the evidence behind the screen above, kept so the next reader does not
// have to rebuild it.
TEST(FuseArm, TheEmittedSurfaceOfEachWidthBesideItsUntiltedControl) {
  for (const int b : {12, 20, 30, 40}) {
    const b3pose::Pose* tilted = FusePose(b);
    ASSERT_NE(tilted, nullptr);
    vec3 p, q, r;
    SharedCorners(b, true, &p, &q, &r);
    Print(Read(*tilted, p, q, r));
    const b3pose::Pose flat = UntiltedFuse(b);
    vec3 fp, fq, fr;
    SharedCorners(b, false, &fp, &fq, &fr);
    Print(Read(flat, fp, fq, fr));
  }
}
