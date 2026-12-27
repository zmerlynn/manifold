// LANE SCAFFOLDING - cru-ulpladder-dissect.
//
// DOES `BuildSheetIndex`'S DEGREE-3 EXACT-ZERO TEST MANUFACTURE A NONZERO ON
// THIS POSE? `SIGN-SURFACE-DESIGN.md` 4C names a shipped hole: half two of
// `BuildSheetIndex` (`src/boolean3.cpp`) decides "does this vertex lie in
// another component's face plane" with `la::dot(n, in.vertPos_[v] - p0) ==
// 0.0`, a degree-3 orientation value against exact zero, and 3.2 measures that
// form producing a FALSE NONZERO at an exact source-edge contact on a TILTED
// face. A vertex that truly lies on another component's sheet and reads nonzero
// stays an anchor candidate, and `LabelSides` then rays from a point lying
// exactly on another component's surface.
//
// This binary asks that question of `ulpladder.cluster.e0.k3` by RE-DERIVING
// half two's own loop from the exported crossing list, beside an EXACT judge.
// It calls the shipped expression rather than a copy of it in spirit: the same
// `p0`, the same `n`, the same `== 0.0`.
//
// THE EXACT JUDGE IS A COMPARISON, NOT AN ARITHMETIC. Every face of this pose
// is a box wall, so its three corners share one coordinate exactly and "v is in
// that plane" IS `v[axis] == p0[axis]` - no products, no rounding, nothing to
// certify. `EveryFaceOfThisPoseIsAxisAligned` pins the precondition, so a
// fixture that stops being boxes fails loudly here instead of grading itself
// with a judge that no longer applies.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <numeric>
#include <string>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using manifold::vec3;
namespace la = linalg;

const b3pose::UlpLadderCase* Ladder(const std::string& name) {
  static const std::vector<b3pose::UlpLadderCase> cases =
      b3pose::UlpLadderCases();
  for (const b3pose::UlpLadderCase& c : cases)
    if (c.name == name) return &c;
  return nullptr;
}

// The connected components, by the same union over forward halfedges that
// `BuildSheetIndex` runs. This is an INDEX, not a second answer to a question
// the operator answers: it names which shell a vertex is in, and the pose's own
// parts are the check on it (`kNumComponent` below).
std::vector<int> Components(const Impl& in, int* numComponent) {
  const size_t numVert = in.NumVert();
  std::vector<int> parent(numVert);
  std::iota(parent.begin(), parent.end(), 0);
  std::function<int(int)> find = [&](int a) {
    while (parent[a] != a) a = parent[a] = parent[parent[a]];
    return a;
  };
  for (size_t e = 0; e < in.halfedge_.size(); ++e)
    if (in.halfedge_.IsForward(e)) {
      const int a = find(in.halfedge_.Start(e));
      const int b = find(in.halfedge_.End(e));
      if (a != b) parent[a] = b;
    }
  std::vector<int> comp(numVert, -1);
  int next = 0;
  for (size_t v = 0; v < numVert; ++v) {
    const int r = find(static_cast<int>(v));
    if (comp[r] < 0) comp[r] = next++;
    comp[v] = comp[r];
  }
  *numComponent = next;
  return comp;
}

// Which axis is `face` normal to, or -1 if it is not axis aligned. Exact: three
// equalities, no arithmetic.
int PlaneAxis(const Impl& in, int face) {
  const vec3 a = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3 b = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
  const vec3 c = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
  for (const int k : {0, 1, 2})
    if (a[k] == b[k] && a[k] == c[k]) return k;
  return -1;
}

// Does `p` lie in the CLOSED triangle of an axis-aligned `face`, dropping
// `axis`? Ordinary binary64, and exact ON THIS POSE for the reason
// `TheClusterArmCarriesTheFewestMantissaBits` pins: six significant bits per
// coordinate, so every product below is a small integer multiple of `2^-12`.
// It is a DIAGNOSTIC, not a graded predicate.
bool InClosedFace(const Impl& in, int face, int axis, const vec3& p) {
  const int u = (axis + 1) % 3;
  const int w = (axis + 2) % 3;
  double sign = 0.0;
  for (const int i : {0, 1, 2}) {
    const vec3 a = in.vertPos_[in.halfedge_.Start(3 * face + i)];
    const vec3 b = in.vertPos_[in.halfedge_.Start(3 * face + (i + 1) % 3)];
    const double d =
        (b[u] - a[u]) * (p[w] - a[w]) - (b[w] - a[w]) * (p[u] - a[u]);
    if (d == 0.0) continue;
    if (sign == 0.0)
      sign = d;
    else if ((d > 0.0) != (sign > 0.0))
      return false;
  }
  return true;
}

// THE SHIPPED EXPRESSION, spelled exactly as `BuildSheetIndex` half two spells
// it. Returns the degree-3 value; the shipped test is `== 0.0` on it.
double SheetTestValue(const Impl& in, int face, int v) {
  const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
  const vec3 n = la::cross(in.vertPos_[in.halfedge_.Start(3 * face + 1)] - p0,
                           in.vertPos_[in.halfedge_.Start(3 * face + 2)] - p0);
  return la::dot(n, in.vertPos_[v] - p0);
}

struct SheetCensus {
  int asked = 0;         ///< (record, endpoint) questions, cross-component only
  int shippedZero = 0;   ///< the shipped expression answered exactly 0.0
  int trulyInPlane = 0;  ///< the exact judge says the vertex is in that plane
  int manufacturedNonzero = 0;  ///< truly in plane, shipped answer NOT zero
  int falseZero = 0;            ///< not in plane, shipped answer zero
  int unjudged = 0;             ///< the exact judge does not apply
};

// Half two of `BuildSheetIndex`, re-run beside the exact judge. `onOtherSheet`
// is filled BOTH ways so the anchor rule can be asked about either.
SheetCensus RunSheetHalfTwo(const Impl& in,
                            const manifold::Intersections& selfX,
                            const std::vector<int>& comp,
                            std::vector<char>* shipped,
                            std::vector<char>* exact) {
  SheetCensus out;
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    const int face = selfX.p1q2[k][1];
    const int c0 = in.halfedge_.Start(3 * face);
    for (const int v : {in.halfedge_.Start(edge), in.halfedge_.End(edge)}) {
      if (comp[v] == comp[c0]) continue;
      ++out.asked;
      const bool shippedSaysIn = SheetTestValue(in, face, v) == 0.0;
      if (shippedSaysIn) {
        ++out.shippedZero;
        (*shipped)[v] = 1;
      }
      const int axis = PlaneAxis(in, face);
      if (axis < 0) {
        ++out.unjudged;
        // An unjudged question is carried on the shipped answer, so the exact
        // set never silently loses a vertex the judge could not grade.
        if (shippedSaysIn) (*exact)[v] = 1;
        continue;
      }
      const bool trulyIn = in.vertPos_[v][axis] == in.vertPos_[c0][axis];
      if (trulyIn) {
        ++out.trulyInPlane;
        (*exact)[v] = 1;
        if (!shippedSaysIn) ++out.manufacturedNonzero;
      } else if (shippedSaysIn) {
        ++out.falseZero;
      }
    }
  }
  return out;
}

// Half ONE - another component has a vertex at exactly this position. Copied in
// shape from `BuildSheetIndex`; it is exact either way (equality of source
// coordinates) and is here so the anchor rule below sees the same input the
// operator's does.
void RunSheetHalfOne(const Impl& in, const std::vector<int>& comp,
                     std::vector<char>* onOtherSheet) {
  const size_t numVert = in.NumVert();
  std::vector<int> byPos(numVert);
  std::iota(byPos.begin(), byPos.end(), 0);
  std::sort(byPos.begin(), byPos.end(), [&](int a, int b) {
    const vec3& pa = in.vertPos_[a];
    const vec3& pb = in.vertPos_[b];
    if (pa.x != pb.x) return pa.x < pb.x;
    if (pa.y != pb.y) return pa.y < pb.y;
    return pa.z < pb.z;
  });
  size_t i = 0;
  while (i < numVert) {
    size_t j = i + 1;
    while (j < numVert && in.vertPos_[byPos[j]] == in.vertPos_[byPos[i]]) ++j;
    bool mixed = false;
    for (size_t a = i + 1; a < j; ++a)
      if (comp[byPos[a]] != comp[byPos[i]]) mixed = true;
    if (mixed)
      for (size_t a = i; a < j; ++a) (*onOtherSheet)[byPos[a]] = 1;
    i = j;
  }
}

bool SeedLess(const vec3& a, const vec3& b) {
  if (a.z != b.z) return a.z < b.z;
  if (a.y != b.y) return a.y < b.y;
  return a.x < b.x;
}

// `LabelSides` step 1, re-run over a given `onOtherSheet`. Returns the anchor
// per component (falling back to the seed, as the operator does).
std::vector<int> Anchors(const Impl& in, const std::vector<int>& comp,
                         int numComponent,
                         const std::vector<char>& onOtherSheet) {
  std::vector<int> seed(numComponent, -1);
  std::vector<int> anchor(numComponent, -1);
  for (size_t v = 0; v < in.NumVert(); ++v) {
    const int k = comp[v];
    int& s = seed[k];
    if (s < 0 || SeedLess(in.vertPos_[s], in.vertPos_[v]))
      s = static_cast<int>(v);
    if (onOtherSheet[v]) continue;
    int& a = anchor[k];
    if (a < 0 || SeedLess(in.vertPos_[a], in.vertPos_[v]))
      a = static_cast<int>(v);
  }
  for (int k = 0; k < numComponent; ++k)
    if (anchor[k] < 0) anchor[k] = seed[k];
  return anchor;
}

// How many significant bits `x` carries: the width of its odd mantissa. `1.0`
// is 1 bit, `0.546875 = 35 * 2^-6` is 6, a `nextafter` neighbour of a power of
// two is 53. Exact, and it is the quantity "full mantissas" names.
int SignificantBits(double x) {
  if (x == 0.0) return 0;
  int exp = 0;
  double m = std::frexp(std::fabs(x), &exp);
  uint64_t mant = static_cast<uint64_t>(std::ldexp(m, 53));
  while ((mant & 1u) == 0u) mant >>= 1;
  int bits = 0;
  while (mant != 0u) {
    ++bits;
    mant >>= 1;
  }
  return bits;
}

int WidestCoordinate(const Impl& in) {
  int bits = 0;
  for (size_t v = 0; v < in.NumVert(); ++v)
    for (const int k : {0, 1, 2})
      bits = std::max(bits, SignificantBits(in.vertPos_[v][k]));
  return bits;
}

const char* kCase = "ulpladder.cluster.e0.k3";
constexpr int kNumComponent = 4;  ///< the post plus three rungs
}  // namespace

// THE FAMILY'S OWN MANTISSA WIDTHS. `SIGN-SURFACE-DESIGN.md` 4C and 6 pick this
// family because "its rung tops are a `nextafter` chain" and therefore carry
// full mantissas. THE CLUSTER ARM IS `spacing == 0`, so `LadderHeights` never
// steps and every top is exactly `2^E`: the arm that FAILS is the arm with the
// FEWEST significant bits, and the full-mantissa arms are the ones that
// resolve. Pinned here because a premise that picks the lane's subject deserves
// a check that reds when it stops being true.
TEST(UlpLadderDissect, TheClusterArmCarriesTheFewestMantissaBits) {
  for (const b3pose::UlpLadderCase& c : b3pose::UlpLadderCases()) {
    if (c.exponent != 0 || c.rungs != 3) continue;
    const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(c));
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
    const int bits = WidestCoordinate(in);
    printf("%-24s widest coordinate = %d significant bits\n", c.name.c_str(),
           bits);
    if (c.spacing == 0) EXPECT_LE(bits, 8) << c.name;
    if (c.spacing == 1) EXPECT_GE(bits, 53) << c.name;
  }
}

// THE PRECONDITION THE EXACT JUDGE RESTS ON. Not decoration: if a later fixture
// tilts a face, the judge above stops applying and this says so first.
// It is also WHY the degree-3 form cannot manufacture a nonzero here, and that
// mechanism is measured rather than argued: on an axis-aligned face two of
// `n`'s three components are EXACTLY zero, so `dot(n, v - p0)` is the single
// product `n[axis] * fl(v[axis] - p0[axis])` however many mantissa bits the
// coordinates carry. `fl(a - b)` is zero exactly when `a == b`, so the test is
// the exact comparison it means to be.
TEST(UlpLadderDissect, EveryFaceOfThisPoseIsAxisAligned) {
  for (const b3pose::UlpLadderCase& c : b3pose::UlpLadderCases()) {
    const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(c));
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError) << c.name;
    int tilted = 0;
    int impureNormal = 0;
    for (size_t f = 0; f < in.NumTri(); ++f) {
      const int axis = PlaneAxis(in, static_cast<int>(f));
      if (axis < 0) {
        ++tilted;
        continue;
      }
      const vec3 p0 = in.vertPos_[in.halfedge_.Start(3 * f)];
      const vec3 n = la::cross(in.vertPos_[in.halfedge_.Start(3 * f + 1)] - p0,
                               in.vertPos_[in.halfedge_.Start(3 * f + 2)] - p0);
      for (const int k : {0, 1, 2})
        if (k != axis && n[k] != 0.0) ++impureNormal;
      if (n[axis] == 0.0) ++impureNormal;
    }
    if (c.name == kCase)
      printf("%s: %zu tris, %d NOT axis aligned, %d normals not pure\n",
             c.name.c_str(), in.NumTri(), tilted, impureNormal);
    EXPECT_EQ(tilted, 0) << c.name;
    EXPECT_EQ(impureNormal, 0) << c.name;
  }
  // THE CONTROL, because a judge that can only say "axis aligned" would pass
  // the loop above by construction (lane-preamble section 7).
  const Impl tiltedIn = b3pose::PoseInput(b3pose::Pose{
      "tilted",
      {{manifold::Manifold::Cube(vec3(1.0)).Rotate(10.0, 20.0, 30.0), false}}});
  ASSERT_EQ(tiltedIn.status_, manifold::Manifold::Error::NoError);
  int tilted = 0;
  for (size_t f = 0; f < tiltedIn.NumTri(); ++f)
    if (PlaneAxis(tiltedIn, static_cast<int>(f)) < 0) ++tilted;
  printf("control: a rotated cube has %d of %zu faces NOT axis aligned\n",
         tilted, tiltedIn.NumTri());
  EXPECT_EQ(tilted, static_cast<int>(tiltedIn.NumTri()));
}

// THE CASE AND ITS ONE-ULP CONTROL, run through the operator. `cluster` fails
// an assertion and `chain` - the same shape with the rung tops one ulp apart -
// does not; both are re-derived here rather than read off the ledger.
TEST(UlpLadderDissect, TheRaiseOnTheClusterArmAndItsOneUlpControl) {
  for (const char* name :
       {"ulpladder.cluster.e0.k3", "ulpladder.chain.e0.k3"}) {
    const b3pose::UlpLadderCase* c = Ladder(name);
    ASSERT_NE(c, nullptr);
    const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(*c));
    ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
    bool resolved = false;
    Impl out;
    const std::string raised = b3pose::RunCatchingAssertion(
        [&] { out = manifold::RemoveOverlaps3D(in, nullptr, &resolved); });
    printf("%-24s resolved=%d raise=[%s]\n", name, resolved ? 1 : 0,
           raised.c_str());
  }
}

// Q1 - DOES THE HOLE FIRE? The three numbers the design asks for: how many
// vertices half two is asked about, how many it answers zero for, and whether
// any vertex TRULY in another component's face plane reads nonzero.
TEST(UlpLadderDissect, TheDegreeThreeSheetTestOnTheClusterArm) {
  const b3pose::UlpLadderCase* c = Ladder(kCase);
  ASSERT_NE(c, nullptr);
  const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(*c));
  ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  int numComponent = 0;
  const std::vector<int> comp = Components(in, &numComponent);
  ASSERT_EQ(numComponent, kNumComponent);

  std::vector<char> shipped(in.NumVert(), 0);
  std::vector<char> exact(in.NumVert(), 0);
  const SheetCensus q = RunSheetHalfTwo(in, selfX, comp, &shipped, &exact);
  printf(
      "%s crossings=%zu  asked=%d shippedZero=%d trulyInPlane=%d "
      "manufacturedNonzero=%d falseZero=%d unjudged=%d\n",
      kCase, selfX.p1q2.size(), q.asked, q.shippedZero, q.trulyInPlane,
      q.manufacturedNonzero, q.falseZero, q.unjudged);
  int shippedVerts = 0;
  int exactVerts = 0;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    shippedVerts += shipped[v];
    exactVerts += exact[v];
  }
  printf("  vertices marked by half two: shipped=%d exact=%d\n", shippedVerts,
         exactVerts);

  // WHAT HALF TWO IS NEVER ASKED, printed beside it because the design's hole
  // and the code's own DECLARED GAP are two different things and the numbers
  // separate them: a vertex can lie in another component's face plane and
  // produce no crossing record at all, in which case no degree-3 test is run
  // about it however exact that test is.
  int inSomePlane = 0;
  int onSomeSheet = 0;
  int onSomeSheetUnmarked = 0;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    bool plane = false;
    bool sheet = false;
    for (size_t f = 0; f < in.NumTri(); ++f) {
      const int c0 = in.halfedge_.Start(3 * f);
      if (comp[c0] == comp[v]) continue;
      const int axis = PlaneAxis(in, static_cast<int>(f));
      if (axis < 0 || in.vertPos_[v][axis] != in.vertPos_[c0][axis]) continue;
      plane = true;
      if (InClosedFace(in, static_cast<int>(f), axis, in.vertPos_[v]))
        sheet = true;
    }
    inSomePlane += plane;
    if (!sheet) continue;
    ++onSomeSheet;
    if (!exact[v]) ++onSomeSheetUnmarked;
  }
  printf(
      "  vertices in SOME other component's face plane: %d; actually ON such a "
      "face: %d, of them %d unmarked\n",
      inSomePlane, onSomeSheet, onSomeSheetUnmarked);
  // THE ANSWER THIS LANE REPORTS. The hole does not fire here: the judge grades
  // every question and the two sets agree vertex for vertex.
  EXPECT_EQ(q.unjudged, 0);
  EXPECT_EQ(q.manufacturedNonzero, 0);
  EXPECT_EQ(q.falseZero, 0);
  EXPECT_EQ(shippedVerts, exactVerts);
}

// Q4, THE MASKING QUESTION - the mechanism half, pinned so it survives the
// instrumentation this lane reverted. Temporary dumping of `Kernel02` measured
// 200 height evaluations on this pose, 192 of them on a horizontal face and
// EVERY ONE of those returning the face's own `z` exactly (0 wrong, and 54 of
// them exact TIES against the query vertex). That is not luck: `Interpolate`
// (`src/shared.h`) returns `lambda * dLR.z + aL.z`, and on a face whose three
// corners share `z` the term `dLR.z` is EXACTLY zero at both stages of the
// chain, so no rounding can enter the height.
//
// This runs the same two stages over EVERY admissible edge pair rather than the
// one `Shadow01` selects, so it does not have to re-derive the selection - a
// second copy of `z02` is the defect class this whole line exists to avoid.
TEST(UlpLadderDissect, TheHeightChainIsExactOnEveryHorizontalFaceOfThisPose) {
  const b3pose::UlpLadderCase* c = Ladder(kCase);
  ASSERT_NE(c, nullptr);
  const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(*c));
  ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
  int stage1 = 0;
  int stage2 = 0;
  int wrong = 0;
  for (size_t f = 0; f < in.NumTri(); ++f) {
    if (PlaneAxis(in, static_cast<int>(f)) != 2) continue;
    const double z = in.vertPos_[in.halfedge_.Start(3 * f)].z;
    for (size_t v = 0; v < in.NumVert(); ++v) {
      const vec3 q = in.vertPos_[v];
      std::vector<manifold::vec2> yz;
      for (const int i : {0, 1, 2}) {
        const vec3 a = in.vertPos_[in.halfedge_.Start(3 * f + i)];
        const vec3 b = in.vertPos_[in.halfedge_.Start(3 * f + (i + 1) % 3)];
        if ((q.x - a.x) * (q.x - b.x) > 0.0 || a.x == b.x) continue;
        const manifold::vec2 h = manifold::Interpolate(a, b, q.x);
        ++stage1;
        if (h[1] != z) ++wrong;
        yz.push_back(h);
      }
      for (size_t i = 0; i < yz.size(); ++i)
        for (size_t j = i + 1; j < yz.size(); ++j) {
          const vec3 l(yz[i][0], yz[i][1], yz[i][1]);
          const vec3 r(yz[j][0], yz[j][1], yz[j][1]);
          if ((q.y - l.x) * (q.y - r.x) > 0.0 || l.x == r.x) continue;
          ++stage2;
          if (manifold::Interpolate(l, r, q.y)[1] != z) ++wrong;
        }
    }
  }
  printf("%s height chain: stage1=%d stage2=%d readings, %d not exact\n", kCase,
         stage1, stage2, wrong);
  EXPECT_GT(stage1, 0);
  EXPECT_GT(stage2, 0);
  EXPECT_EQ(wrong, 0);
}

// WHAT WOULD BE NEEDED TO REACH THE HOLE, as a MEASUREMENT rather than a
// claim. The ladder cannot supply it, so this asks the shipped expression
// itself, on the geometry `SIGN-SURFACE-DESIGN.md` 3.2 names: a TILTED face at
// 48-bit dyadic coordinates with the query exactly on one of its edges.
//
// THE EXACT TRUTH NEEDS NO EXACT ARITHMETIC HERE, and that is the point of
// choosing the midpoint: every coordinate below is an integral multiple of
// `2^-48` with magnitude under 1 (asserted), so `p1 + p2` is a multiple of
// `2^-48` under 2 and is EXACTLY representable, `q` is exactly the midpoint of
// the edge `p1 p2`, and a midpoint of an edge of a triangle is in that
// triangle's plane as real numbers. The true height is zero by construction.
//
// It is an EXPRESSION-level witness and nothing more: no operator input in this
// tree is known to reach it. That gap is this lane's answer to
// `SIGN-SURFACE-DESIGN.md` 4C, not a refutation of it.
TEST(UlpLadderDissect, TheSameExpressionDoesManufactureANonzeroOnATiltedFace) {
  const vec3 p0(0x1.ca9d4b9ad0e00p-2, -0x1.aecd961f2c900p-4,
                -0x1.ce8d65716ec00p-2);
  const vec3 p1(0x1.48fc4a2cbccc0p-2, -0x1.9f9ddb41bf540p-2,
                0x1.5315d9dc9f800p-4);
  const vec3 p2(0x1.a3883b6411d40p-2, -0x1.2425f862c42c0p-2,
                -0x1.a7ffd99abca00p-2);
  for (const vec3& p : {p0, p1, p2})
    for (const int k : {0, 1, 2}) {
      ASSERT_LT(std::fabs(p[k]), 1.0);
      ASSERT_EQ(std::ldexp(p[k], 48), std::trunc(std::ldexp(p[k], 48)));
    }
  const vec3 q = (p1 + p2) * 0.5;
  const vec3 n = la::cross(p1 - p0, p2 - p0);
  const double d = la::dot(n, q - p0);
  printf("tilted 48-bit edge-midpoint contact: dot(n, q - p0) = %a (truth 0)\n",
         d);
  EXPECT_NE(d, 0.0);
}

// THE LABEL ITSELF, AGAINST AN INDEPENDENT TRUTH - the consumer a wrong sheet
// test or a wrong height sign would corrupt. Every component of this pose is an
// axis-aligned box, so the winding just inside the sheet at a corner `v` of box
// `B` is `1` plus the number of OTHER boxes containing the point `v` pushed an
// infinitesimal step into `B`, and that limit is decided per axis by
// comparisons alone: strictly inside counts, and a coordinate ON another box's
// face counts exactly when the step moves off it inward. No arithmetic, no
// tolerance, and no part of the operator's own machinery.
//
// MEASURED THE SAME WAY INSIDE THE OPERATOR TOO, with temporary instrumentation
// at the end of `LabelSides` (reverted): all 32 vertices agree with this truth,
// with `other = 0/1/2/0` and `slide = 0/1/2/0` per component. This test runs
// the same three exported calls the operator runs, LESS the `GrazeRecordedOnce`
// suppression, which is file-local to `boolean_result.cpp` and cannot be called
// from here - so a future divergence between the two is a finding about that
// step rather than a flake.
TEST(UlpLadderDissect, TheLabelOnTheFailingPoseIsExactlyRight) {
  const b3pose::UlpLadderCase* c = Ladder(kCase);
  ASSERT_NE(c, nullptr);
  const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(*c));
  ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
  const manifold::Intersections selfX =
      manifold::OnePointPerEdgeAndPlane(in, manifold::SelfIntersect12(in));
  const manifold::EdgeWindingSteps steps =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  const manifold::TwoSidedWinding sides = LabelSides(in, selfX, steps.net);

  int numComponent = 0;
  const std::vector<int> comp = Components(in, &numComponent);
  ASSERT_EQ(numComponent, kNumComponent);
  std::vector<vec3> lo(numComponent, vec3(0.0));
  std::vector<vec3> hi(numComponent, vec3(0.0));
  std::vector<char> seen(numComponent, 0);
  for (size_t v = 0; v < in.NumVert(); ++v) {
    const int k = comp[v];
    const vec3 p = in.vertPos_[v];
    if (!seen[k]) {
      lo[k] = p;
      hi[k] = p;
      seen[k] = 1;
      continue;
    }
    lo[k] = la::min(lo[k], p);
    hi[k] = la::max(hi[k], p);
  }
  int wrong = 0;
  for (size_t v = 0; v < in.NumVert(); ++v) {
    const int k = comp[v];
    const vec3 p = in.vertPos_[v];
    int step[3] = {0, 0, 0};
    for (const int a : {0, 1, 2}) {
      ASSERT_TRUE(p[a] == lo[k][a] || p[a] == hi[k][a])
          << "v" << v << " is not a corner of its own box";
      step[a] = p[a] == lo[k][a] ? 1 : -1;
    }
    int truth = 1;
    for (int j = 0; j < numComponent; ++j) {
      if (j == k) continue;
      bool inside = true;
      for (const int a : {0, 1, 2}) {
        if (p[a] > lo[j][a] && p[a] < hi[j][a]) continue;
        if (p[a] == lo[j][a] && step[a] > 0) continue;
        if (p[a] == hi[j][a] && step[a] < 0) continue;
        inside = false;
        break;
      }
      truth += inside ? 1 : 0;
    }
    if (sides.wMinus[v] != truth) {
      ++wrong;
      printf("  v%zu (%g,%g,%g) wMinus=%d truth=%d\n", v, p.x, p.y, p.z,
             sides.wMinus[v], truth);
    }
  }
  printf("%s label: %zu vertices, %d wrong\n", kCase, in.NumVert(), wrong);
  EXPECT_EQ(wrong, 0);
}

// Q2 - AND IF IT DID, WOULD IT MOVE THE ANCHOR? Asked anyway, because the
// consequence the design names is about the ANCHOR and not about the test: the
// anchor rule is re-run over both `onOtherSheet` sets.
TEST(UlpLadderDissect, TheAnchorPerComponentUnderBothSheetSets) {
  const b3pose::UlpLadderCase* c = Ladder(kCase);
  ASSERT_NE(c, nullptr);
  const Impl in = b3pose::PoseInput(b3pose::UlpLadderPose(*c));
  ASSERT_EQ(in.status_, manifold::Manifold::Error::NoError);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  int numComponent = 0;
  const std::vector<int> comp = Components(in, &numComponent);
  std::vector<char> shipped(in.NumVert(), 0);
  std::vector<char> exact(in.NumVert(), 0);
  RunSheetHalfOne(in, comp, &shipped);
  RunSheetHalfOne(in, comp, &exact);
  RunSheetHalfTwo(in, selfX, comp, &shipped, &exact);
  const std::vector<int> aShipped = Anchors(in, comp, numComponent, shipped);
  const std::vector<int> aExact = Anchors(in, comp, numComponent, exact);
  for (int k = 0; k < numComponent; ++k) {
    const vec3 p = in.vertPos_[aShipped[k]];
    const vec3 e = in.vertPos_[aExact[k]];
    printf("component %d anchor shipped=v%d (%g,%g,%g)  exact=v%d (%g,%g,%g)\n",
           k, aShipped[k], p.x, p.y, p.z, aExact[k], e.x, e.y, e.z);
    EXPECT_EQ(aShipped[k], aExact[k]) << "component " << k;
  }
}
