// THE MINIMAL REPRODUCING INPUT, AND THE SEARCH THAT FOUND IT -
// `cru-claude-minrepro`, 2026-08-24, under the owner's dissection steer of the
// same day: *"As to what actually refuses, you SHOULD find minimal reproducing
// shapes while you're dissecting."* and *"the scale that is relevant to talk
// about is the self-intersection scale, not the raw scale."*
//
// THE WITNESS WAS PICKED BY ONE EXACT QUESTION - among the committed ledger's
// FAILING poses, which carries the FEWEST CROSSINGS. Ties by fewest faces, then
// by name. `MinRepro.TheFewestCrossingFailingPose` below is that search and it
// prints ONE row, the winner, because a tabulation of the failing set is a
// census. It answers:
//
//     MINREPRO WITNESS dyadic.0 faces=36 crossings=0
//
// **THE FEWEST-CROSSING FAILING POSE IN THE WHOLE LEDGER CARRIES ZERO
// CROSSINGS.** `dyadic.0` is THREE EXACTLY COINCIDENT `Cube(2)`s - by
// `DyadicPoses`' own arithmetic `at = 0` gives `i = j = k = 0`, so the offset
// is `(0,0,0)` and `at % 3 == 0` adds a third part translated by
// `(0.25*j, 0.25*k, 0.25*i)`, also `(0,0,0)`. Nothing in it pierces anything.
// The operator gives no answer and republishes its input, so the published
// volume is 24 against a truth of 8.
//
// THE REDUCTION, and every rung is measured by `MinRepro.TheReductionLadder`.
// The `resolved` column is AS THIS FILE WAS WRITTEN, before the repair below:
//
//     three.coincident.cubes   faces=36  crossings=0   resolved=0 vol=24
//     two.coincident.cubes     faces=24  crossings=0   resolved=0 vol=16
//     two.coincident.tets      faces=8   crossings=0   resolved=0 vol=5.333
//     one.cube                 faces=12  crossings=0   resolved=1 vol=8
//     one.tet                  faces=4   crossings=0   resolved=1 vol=2.667
//     two.nudged.tets          faces=8   crossings=4   resolved=1 sym=0
//     two.nudged.cubes         faces=24  crossings=40  resolved=1 sym=0
//
// TWO REMOVALS WERE KEPT: the third cube, and then the cube itself replaced by
// `Manifold::Tetrahedron()` - the smallest closed shell there is.
//
// *** MINIMAL: TWO EXACTLY COINCIDENT `Manifold::Tetrahedron()`s. 8 TRIANGLES,
// 0 CROSSINGS. *** Every further removal resolved, in all three directions:
// take away the second shell and `one.tet` resolves at truth; take away a
// triangle and it is not a closed shell, so not an admissible input at all (4
// triangles is the floor for one closed shell and the class needs two); take
// away the COINCIDENCE by translating one shell `2^-8` along x and
// `two.nudged.tets` resolves at symmetric difference exactly 0.
//
// THE LAST TWO ROWS NAMED THE VARIABLE. 24 faces carrying 40 crossings resolved
// exactly; 8 faces carrying 0 crossings did not. **The crossing count was never
// what is hard here. Exact coincidence was.**
//
// ***********************************************************************
// *** THE CLASS IS CLOSED - `cru-claude-coincident`, 2026-08-24. ALL THREE
// *** REFUSING RUNGS NOW RESOLVE AT THEIR EXACT TRUTH:
// ***
// ***     three.coincident.cubes  vol 8       = truth,  12 output faces
// ***     two.coincident.cubes    vol 8       = truth,  12 output faces
// ***     two.coincident.tets     vol 2.6667  = truth,   4 output faces
// ***
// *** and both nudged controls are character-identical. Whole-ledger sweep
// *** 2174 -> 2195 ok of 2676, **+21 / -0 unnetted**, both 8.82 counter-checks
// *** zero, and EXACTLY 21 of 2,676 rows changed in any field at all.
// ***********************************************************************
//
// WHAT THE REPAIR WAS, in one sentence, because the argument lives at the code
// (`ProtoFaceBitRetention`'s coincident-stack arm, `src/boolean_result.cpp`):
// the retention `keep = [w == 1]` is `Include(w - 1, w)`, and the substitution
// `wPlus = wMinus - 1` inside it assumes ONE sheet through the point. At a
// stack of `m` exactly coincident same-facing faces the true gap is `m` -
// `shared.h`'s own multiplicity identity, which that file calls THE DECLARED
// GAP - so the question is `Include(w - m, w)`, and the doubled tetrahedron's
// `Include(0, 2) == 1` retains the sheet that `[2 == 1]` dropped. Exactly one
// member of the stack is emitted. At `m == 1` the two spellings are the same
// expression, which is why nothing without an exact duplicate can move.
//
// THE IDENTITY WAS PRESERVED THROUGH THE REDUCTION, checked at each rung rather
// than assumed: all three refusing rungs raised the SAME assertion at the SAME
// line - `kCoincidentSheet`, then at `RemoveOverlaps3D` step (3.5). That
// assertion still exists, at step (5.7b), and its condition is now "a stack
// member was NOT adjudicated" rather than "a stack exists".
//
// AND THE STAND-DOWN WAS LOAD BEARING IN A STRONGER SENSE THAN ITS OWN COMMENT
// CLAIMED, WHICH IS WHY RETIRING IT COST A NEW ASSERTION. That comment said the
// alternative was "publishing a wrong solid as resolved". Measured on and off
// in the SAME BINARY through a scratch env gate: with step (3.5) neutralised
// the operator returned `resolved == true` with an **EMPTY MESH**, zero faces,
// on all three refusing rungs, and **not one of its twelve internal consistency
// sites fired.** It was not a wrong solid, it was total annihilation reported
// as success. The decline is gone now, so the thing it was incidentally
// standing in front of has its own name in `src/`: **`kOutputNotEmpty`**, the
// thirteenth consistency site, live in RELEASE rather than debug-only,
// comparing two triangle counts and re-deriving nothing.
//
// WHAT `TheDoubledShellReadsTwoWhereRetentionNeedsOne` STILL READS, since its
// own re-pin instruction guessed wrong: the label is UNCHANGED at 2 on all
// eight vertices and `[w == 1]` still retains none of them. The repair did not
// move `wMinus`; it stopped applying a reduction whose premise is false. That
// arm now pins both spellings side by side.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "b3_pose_ledger.h"
#include "b3_sample_poses.h"
#include "gtest/gtest.h"

namespace {
namespace la = linalg;

using manifold::Manifold;
using manifold::vec3;
using Impl = manifold::Manifold::Impl;

/// Every committed family, in the ledger's own order.
std::vector<std::pair<std::string, std::vector<b3pose::Pose>>> AllFamilies() {
  std::vector<std::pair<std::string, std::vector<b3pose::Pose>>> fams = {
      {"random", b3pose::RandomPoses()},
      {"dyadic", b3pose::DyadicPoses()},
      {"antidiag", b3pose::AntiDiagonalPoses()},
      {"negz", b3pose::NegatedZPoses()},
      {"cavity", b3pose::CavityPoses()},
      {"reflex", b3pose::ReflexPoses()},
      {"contact", b3pose::CoplanarContactPoses()},
      {"adversary", b3pose::CoplanarAdversaryPoses()},
      {"sample", b3pose::SamplePoses()},
      {"retess", b3pose::RetessellatedPoses()},
      {"creaseend", b3pose::EndpointCreaseWitnessPoses()},
      {"widemantissa", b3pose::WideMantissaPoses()},
  };
  std::vector<b3pose::Pose> ladder;
  for (const b3pose::UlpLadderCase& c : b3pose::UlpLadderCases())
    ladder.push_back(b3pose::UlpLadderPose(c));
  fams.push_back({"ulpladder", ladder});
  return fams;
}

/// `n` copies of one shell, each translated by `i * nudge`. At the default
/// nudge every copy is EXACTLY coincident with the first, which is the whole
/// configuration.
b3pose::Pose Copies(const std::string& name, const Manifold& shape, int n,
                    vec3 nudge = vec3(0.0)) {
  b3pose::Pose p;
  p.name = name;
  for (int i = 0; i < n; ++i)
    p.parts.push_back(
        {i == 0 ? shape : shape.Translate(nudge * double(i)), false});
  return p;
}

/// `n` copies of one shell, exactly coincident, BURIED inside a strictly larger
/// one - the configuration the two bare fixtures cannot express.
/// `two.coincident.cubes` and `two.coincident.tets` sit in EMPTY SPACE, so
/// nothing lies above a stack face's chart sample: the line profile's
/// strict-above suffix is zero at every one of them and a count that drops the
/// overhead events still reads the truth. Wrapping the stack makes that suffix
/// nonzero, so a wrong count and a right count DISAGREE there.
///
/// `outer` must strictly contain `shell` - no shared point and no shared plane
/// - so the only exact coincidence anywhere in the pose is the stack itself.
/// The ambient winding inside `outer` is 1, so just inside a stack of `n` the
/// truth is `n + 1` and the outer shell's own faces read 1.
b3pose::Pose BuriedCopies(const std::string& name, const Manifold& outer,
                          const Manifold& shell, int n) {
  b3pose::Pose p;
  p.name = name;
  p.parts.push_back({outer, false});
  for (int i = 0; i < n; ++i) p.parts.push_back({shell, false});
  return p;
}

/// Does any face of `in` carry two corners at ONE position? That is the
/// precondition of `CoincidentRepresentatives` below, and it is asserted by
/// every caller rather than assumed.
bool AnyFaceHasARepeatedCorner(const Impl& in) {
  for (size_t t = 0; t < in.NumTri(); ++t) {
    vec3 p[3];
    for (const int i : {0, 1, 2})
      p[i] = in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + i)];
    for (const int i : {0, 1, 2})
      if (p[i] == p[(i + 1) % 3]) return true;
  }
  return false;
}

/// One face's corner positions, in its own cyclic order, entered at the
/// lexicographically smallest corner (x, then y, then z).
std::vector<vec3> CanonicalCornerCycle(const Impl& in, int t) {
  vec3 p[3];
  for (const int i : {0, 1, 2})
    p[i] = in.vertPos_[in.halfedge_.Start(3 * t + i)];
  int best = 0;
  for (const int i : {1, 2}) {
    const bool less = p[i].x != p[best].x   ? p[i].x < p[best].x
                      : p[i].y != p[best].y ? p[i].y < p[best].y
                                            : p[i].z < p[best].z;
    if (less) best = i;
  }
  return {p[best], p[(best + 1) % 3], p[(best + 2) % 3]};
}

/// THE EXACT-COINCIDENCE PARTITION, as the operator builds it: two faces are in
/// one group exactly when they are in ONE PART (`SelfMoveParts`) and their
/// canonical corner cycles are EQUAL (same three positions, same cyclic order).
/// Representative = lowest index in the group.
///
/// PRECONDITION: no face has a repeated corner position, where the entry
/// corner is not unique. `AnyFaceHasARepeatedCorner` is the guard and callers
/// assert it.
std::vector<int> CoincidentRepresentatives(const Impl& in) {
  const int nT = static_cast<int>(in.NumTri());
  std::vector<std::vector<vec3>> key(nT);
  for (int t = 0; t < nT; ++t) key[t] = CanonicalCornerCycle(in, t);
  const manifold::SelfParts parts = manifold::SelfMoveParts(in);
  const auto partOf = [&](int t) {
    return parts.rank[in.halfedge_.Start(3 * t)];
  };
  std::vector<int> rep(nT);
  for (int t = 0; t < nT; ++t) {
    rep[t] = t;
    for (int u = 0; u < t; ++u)
      if (partOf(t) == partOf(u) && key[t] == key[u]) {
        rep[t] = rep[u];
        break;
      }
  }
  return rep;
}

/// How many faces share `rep[t]`, one entry per face.
std::vector<int> MultiplicityOf(const std::vector<int>& rep) {
  std::vector<int> m(rep.size(), 0);
  for (size_t t = 0; t < rep.size(); ++t) ++m[rep[t]];
  for (size_t t = 0; t < rep.size(); ++t) m[t] = m[rep[t]];
  return m;
}

/// The self-intersection scale of a pose: how many crossings its own edges make
/// with its own faces. This is the operator's OWN call, not a re-derivation.
size_t Crossings(const Impl& in) {
  return manifold::SelfIntersect12(in).p1q2.size();
}

/// THE PUBLISHED-ANSWER AND VOLUME ARM OF THE BAR (lane-preamble 8.858045).
/// `wrong` is a volume test; it is not a topology test. Tests that claim a
/// valid topology must compare the solid invariants separately, as the partial
/// same-facing controls below do. A different tiling remains acceptable.
bool MeetsTheBar(const b3pose::PoseRecord& rec) {
  return rec.resolved && !rec.wrong;
}

/// `2^-8`, exactly representable, the same magnitude
/// `b3_twocubes_dissect_test` moves its cubes by.
constexpr double kNudge = 0.00390625;

}  // namespace

// ---------------------------------------------------------------------------
// THE FIXTURE. These four run by default and are the thing that survives this
// lane's worktree.
// ---------------------------------------------------------------------------

// *** PINS THE CURRENT WRONG STATE, WITH ITS RE-PIN INSTRUCTION. *** The
// `MeetsTheBar` arm is EXPECTED to flip the day the coincident-sheet
// adjudication lands; when it does, change `EXPECT_FALSE` to `EXPECT_TRUE` and
// add the volume, and leave the two structural arms alone - they are properties
// of the input and do not move.
TEST(MinReproWitness, TheSmallestRefusingInputIsTwoCoincidentTetrahedra) {
  const b3pose::Pose pose =
      Copies("two.coincident.tets", Manifold::Tetrahedron(), 2);
  const Impl in = b3pose::PoseInput(pose);
  // THE SELF-INTERSECTION SCALE IS ZERO, and the raw scale is the floor for the
  // class: a closed triangulated shell needs four triangles and this needs two
  // shells. Both are properties of the input alone.
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_EQ(Crossings(in), 0u);
  // *** RE-PINNED 2026-08-24 by `cru-claude-coincident`: this arm asserted
  // `EXPECT_FALSE` and carried its own re-pin instruction. THE ADJUDICATION
  // LANDED. *** The eight triangles now answer at the tetrahedron's exact
  // volume with a symmetric difference of zero, and the two counts above -
  // the input's own - are untouched, because nothing about the INPUT moved.
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  // ONE COPY OF THE SHELL SURVIVES, not two and not none. The volume is the
  // single tetrahedron's, so the doubled input's `vol = 5.333` is gone in the
  // right direction rather than to zero.
  EXPECT_EQ(
      rec.volume,
      b3pose::RunPose(Copies("one.tet", Manifold::Tetrahedron(), 1)).volume);
}

// *** PINS THE CURRENT WRONG STATE, WITH ITS RE-PIN INSTRUCTION. *** The
// generator is written in `b3_pose_families.h`: a closed 8-triangle square
// pyramid whose y = 2 face is fanned at p = (0.5,2,1), plus a closed
// 4-triangle tetrahedron with a partner crease through p. It is 12 faces / 13
// crossings. This is a reduced endpoint-on-partner-crease event, not an open
// mesh made by deleting triangles.
TEST(MinReproWitness, APartnerCreaseEndpointHasNoOwnedTransition) {
  const std::vector<b3pose::Pose> poses = b3pose::EndpointCreaseWitnessPoses();
  ASSERT_EQ(poses.size(), 1u);
  const b3pose::Pose& pose = poses.front();
  ASSERT_EQ(pose.parts.size(), 2u);
  EXPECT_EQ(pose.parts[0].shape.Status(), manifold::Manifold::Error::NoError);
  EXPECT_EQ(pose.parts[1].shape.Status(), manifold::Manifold::Error::NoError);
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 12u);
  EXPECT_EQ(Crossings(in), 13u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  // **RE-PINNED 2026-09-08 (`cru-claude-narrowewa`) FROM `kEdgeWalkArrives`.**
  // The owner narrowed that assertion to endpoints `LabelSides` step 5 did not
  // overwrite; this witness's walk stopped on one it did, so the first raise is
  // the inclusion account underneath. The witness is unchanged in every other
  // reading - 12 faces, 13 crossings, both parts `NoError`, still short of the
  // bar - and the point of naming the raise is unchanged too: it says WHICH
  // claim this reduced endpoint-on-partner-crease event reaches, so a repair
  // that moves it reds this row rather than passing quietly.
  //
  // **RE-PINNED 2026-10-16 (`cru-claude-rimbit`) FROM `kWholeEdgeInclusion` TO
  // `Non-manifold edge!`, AND THE POSE STILL FAILS.** `ProtoFaceBitRetention`'s
  // per-corner vote now lets a face cut only at its rim keep its corner, and it
  // keeps `p = (0.5,2,1)` itself - the fan hub, which is a VERTEX of the truth
  // solid (graded exactly), lying on the partner's CREASE so no record pierces
  // it inside a flat facet and the scope does not withhold it. The source edge
  // from `p` to `(2,2,2)` then carries three points and `PairUp` cannot pair
  // it. `DyadicFirst.OddSets` reads both parity accounts EMPTY here before and
  // after, so a count cannot say whether this is a relocation or a trade; the
  // false claim is the same one the vote's comment names (a per-vertex bit
  // consumed per edge), reached through the crease door the scope leaves open.
  //
  // **RE-PINNED 2026-10-21 (`cru-claude-followmove`) BACK TO
  // `kWholeEdgeInclusion`, AND THE POSE STILL FAILS.** That lane deleted the
  // rim-cut vote the paragraph above names: under upstream's move a rim-only
  // cut can be a chord through the face, so a face's centroid no longer speaks
  // for its corners. Without it the first raise is the inclusion account again,
  // the one this pin read before 2026-10-16. Nothing here resolves (`res = 0`,
  // truth volume 3.3524305555555558).
  //
  // *** RE-PINNED TO THE RESOLVING STATE by `cru-claude-landmove`,
  // 2026-10-24 (owner-approved landing bookkeeping). *** Under the per-part
  // move this pose resolves at its exact truth, so the pin flips as its own
  // instruction says. The paragraphs above are the history of the failure.
  EXPECT_TRUE(rec.raisedAt.empty()) << rec.raisedAt;
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
}

// The controls are existing generated ledger poses, deliberately not copied
// into this family. They pass by work: the base has an ordinary interior row;
// the sibling has an in-plane row that supplies the needed step. Their nonzero
// crossing counts keep this from passing by avoidance.
TEST(MinReproWitness, TheDyadic119ControlsReachTheWalkByWork) {
  const auto find = [](const std::vector<b3pose::Pose>& poses,
                       const std::string& name) -> const b3pose::Pose* {
    for (const b3pose::Pose& pose : poses)
      if (pose.name == name) return &pose;
    return nullptr;
  };
  const std::vector<b3pose::Pose> dyadic = b3pose::DyadicPoses();
  const std::vector<b3pose::Pose> retess = b3pose::RetessellatedPoses();
  const b3pose::Pose* base = find(dyadic, "dyadic.119");
  const b3pose::Pose* sibling = find(retess, "retess.dyadic.119.s1");
  ASSERT_NE(base, nullptr);
  ASSERT_NE(sibling, nullptr);
  const Impl baseIn = b3pose::PoseInput(*base);
  const Impl siblingIn = b3pose::PoseInput(*sibling);
  EXPECT_EQ(baseIn.NumTri(), 24u);
  EXPECT_EQ(Crossings(baseIn), 14u);
  EXPECT_EQ(siblingIn.NumTri(), 96u);
  EXPECT_EQ(Crossings(siblingIn), 42u);
  const b3pose::PoseRecord baseRec = b3pose::RunPose(*base);
  const b3pose::PoseRecord siblingRec = b3pose::RunPose(*sibling);
  EXPECT_TRUE(MeetsTheBar(baseRec)) << baseRec.raisedAt;
  EXPECT_TRUE(MeetsTheBar(siblingRec)) << siblingRec.raisedAt;
  EXPECT_EQ(baseRec.symmetricDifference, 0.0);
  EXPECT_EQ(siblingRec.symmetricDifference, 0.0);
}

// ANTI-VACUITY, DIRECTION ONE: remove the second shell and it resolves. Without
// this the arm above would pass on a build where nothing resolves at all.
TEST(MinReproWitness, RemovingTheSecondShellResolvesAtTruth) {
  const b3pose::Pose pose = Copies("one.tet", Manifold::Tetrahedron(), 1);
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 4u);
  EXPECT_EQ(Crossings(in), 0u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// ANTI-VACUITY, DIRECTION TWO, AND THE ONE THAT NAMES THE VARIABLE: the same
// two shells, the same eight triangles, moved apart by `2^-8` so no face is
// exactly coincident with any other. It CROSSES now - four crossings where the
// refusing pose has none - and it resolves at symmetric difference exactly 0.
TEST(MinReproWitness, RemovingTheCoincidenceResolvesAndAddsCrossings) {
  const b3pose::Pose pose = Copies("two.nudged.tets", Manifold::Tetrahedron(),
                                   2, vec3(kNudge, 0.0, 0.0));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_GT(Crossings(in), 0u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE CROSSING COUNT IS NOT THE AXIS, stated as a comparison rather than left
// in a comment: a pose carrying MANY crossings resolves while the one carrying
// NONE does not. Both are two copies of one shell at the same nudge or at zero.
TEST(MinReproWitness, ManyCrossingsResolveWhereZeroCrossingsDoNot) {
  const Manifold cube = Manifold::Cube(vec3(2.0));
  const b3pose::Pose crossing =
      Copies("two.nudged.cubes", cube, 2, vec3(kNudge, 0.0, 0.0));
  const b3pose::Pose coincident = Copies("two.coincident.cubes", cube, 2);
  const size_t manyCrossings = Crossings(b3pose::PoseInput(crossing));
  const size_t noCrossings = Crossings(b3pose::PoseInput(coincident));
  EXPECT_GT(manyCrossings, noCrossings);
  EXPECT_EQ(noCrossings, 0u);
  // *** RE-PINNED 2026-08-24 by `cru-claude-coincident`. *** The comparison
  // this test exists to make is UNCHANGED and still the point: the two
  // CROSSING COUNTS above are properties of the inputs and still differ by 40
  // to 0. What moved is that the zero-crossing pose now ANSWERS as well, so
  // the sentence "many crossings resolve where zero crossings do not" is no
  // longer true of the operator - and it was never a statement about
  // difficulty, only about where the operator stood.
  EXPECT_TRUE(MeetsTheBar(b3pose::RunPose(crossing)));
  EXPECT_TRUE(MeetsTheBar(b3pose::RunPose(coincident)));
}

// ---------------------------------------------------------------------------
// THE DISSECTION READOUTS. Env-gated so they cost nothing by default.
// ---------------------------------------------------------------------------

// THE SELECTION. The question is EXACT and the answer is a WITNESS: the
// smallest self-intersection scale among the shapes that still get no answer.
TEST(MinRepro, TheFewestCrossingFailingPose) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  std::string error;
  const std::vector<b3pose::LedgerFamily> ledger = b3pose::ReadLedger(&error);
  ASSERT_TRUE(error.empty()) << error;

  std::string bestName;
  size_t bestCrossings = 0;
  size_t bestFaces = 0;
  bool have = false;
  for (const auto& fam : AllFamilies()) {
    const b3pose::LedgerFamily* lf = b3pose::FindFamily(ledger, fam.first);
    ASSERT_NE(lf, nullptr) << fam.first;
    for (const b3pose::Pose& pose : fam.second) {
      bool failing = false, found = false;
      for (const b3pose::LedgerRow& r : lf->rows)
        if (r.name == pose.name) {
          found = true;
          failing = !r.ok;
        }
      ASSERT_TRUE(found) << pose.name;
      if (!failing) continue;
      const Impl in = b3pose::PoseInput(pose);
      const size_t faces = in.NumTri();
      const size_t crossings = Crossings(in);
      const bool better =
          !have || crossings < bestCrossings ||
          (crossings == bestCrossings &&
           (faces < bestFaces || (faces == bestFaces && pose.name < bestName)));
      if (better) {
        have = true;
        bestName = pose.name;
        bestCrossings = crossings;
        bestFaces = faces;
      }
    }
  }
  ASSERT_TRUE(have);
  printf("MINREPRO WITNESS %s faces=%zu crossings=%zu\n", bestName.c_str(),
         bestFaces, bestCrossings);
}

// THE SAME SEARCH ON THE OTHER AXIS - `cru-fable-fewfaces`, 2026-08-25. Among
// the committed ledger's FAILING poses, which carries the FEWEST FACES. Ties by
// fewest crossings, then by name. It prints the winner AND its successor under
// the same order - two rows, not a table - because the picking brief carries
// two standing exclusions (a sibling lane's fewest-crossings pick, and the four
// configurations 8.858086 scoped out) that are decided by reading the winner,
// and the successor is the answer if the winner is excluded.
TEST(MinRepro, TheFewestFaceFailingPose) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  std::string error;
  const std::vector<b3pose::LedgerFamily> ledger = b3pose::ReadLedger(&error);
  ASSERT_TRUE(error.empty()) << error;

  struct Row {
    size_t faces;
    size_t crossings;
    std::string name;
    bool operator<(const Row& o) const {
      if (faces != o.faces) return faces < o.faces;
      if (crossings != o.crossings) return crossings < o.crossings;
      return name < o.name;
    }
  };
  // Track the two smallest incrementally; nothing else is retained.
  Row best[2];
  size_t haveCount = 0;
  for (const auto& fam : AllFamilies()) {
    const b3pose::LedgerFamily* lf = b3pose::FindFamily(ledger, fam.first);
    ASSERT_NE(lf, nullptr) << fam.first;
    for (const b3pose::Pose& pose : fam.second) {
      bool failing = false, found = false;
      for (const b3pose::LedgerRow& r : lf->rows)
        if (r.name == pose.name) {
          found = true;
          failing = !r.ok;
        }
      ASSERT_TRUE(found) << pose.name;
      if (!failing) continue;
      const Impl in = b3pose::PoseInput(pose);
      const Row row{in.NumTri(), Crossings(in), pose.name};
      if (haveCount == 0) {
        best[0] = row;
        haveCount = 1;
      } else if (row < best[0]) {
        best[1] = best[0];
        best[0] = row;
        haveCount = 2;
      } else if (haveCount == 1 || row < best[1]) {
        best[1] = row;
        haveCount = 2;
      }
    }
  }
  ASSERT_GE(haveCount, static_cast<size_t>(1));
  for (size_t i = 0; i < haveCount && i < 2; ++i)
    printf("MINREPRO FEWFACES %s %s faces=%zu crossings=%zu\n",
           i == 0 ? "WINNER   " : "SUCCESSOR", best[i].name.c_str(),
           best[i].faces, best[i].crossings);
}

// THE REDUCTION LADDER, as a readout. Each rung is a `Pose`, so it reaches the
// operator through the same `PoseInput`/`RunPose` route the ledger uses.
// `operatorResolved` is read separately from the record's `resolved` because
// `RunPose` DEMOTES the record when the published surface loses the input's
// material - which is the only thing that catches the empty publish described
// in the file header.
TEST(MinRepro, TheReductionLadder) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  const Manifold cube = Manifold::Cube(vec3(2.0));
  const Manifold tet = Manifold::Tetrahedron();
  const vec3 nudge(kNudge, 0.0, 0.0);
  const std::vector<b3pose::Pose> rungs = {
      Copies("three.coincident.cubes", cube, 3),
      Copies("two.coincident.cubes", cube, 2),
      Copies("two.coincident.tets", tet, 2),
      Copies("one.cube", cube, 1),
      Copies("one.tet", tet, 1),
      Copies("two.nudged.tets", tet, 2, nudge),
      Copies("two.nudged.cubes", cube, 2, nudge),
  };
  for (const b3pose::Pose& pose : rungs) {
    const Impl in = b3pose::PoseInput(pose);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    // THE RAW CALL CATCHES INSIDE THE LOOP, and it has to: this is a per-rung
    // loop, so an uncaught raise would abort every rung after the first
    // (lane-preamble 8, the `EXPECT_THROW`-around-a-sweep rule).
    //
    // *** IT NO LONGER RAISES, AND THE CATCH IS KEPT ANYWAY (corrected
    // 2026-08-25, `cru-claude-land-delivery`). *** This used to say "it raises
    // here in DEBUG+ASSERT by construction - `kCoincidentSheet` is the thing
    // being measured". Measured in DEBUG+ASSERT at base behaviour AND at tip,
    // all seven rungs read `at=''` and resolve at their exact truths, so the
    // sentence was already false before this lane and is not made false by it.
    // The catch stays because what it protects against is STRUCTURAL - a rung
    // that starts raising again must not take the six after it with it.
    bool rawResolved = false;
    Impl raw;
    const std::string rawRaise = b3pose::RunCatchingAssertion(
        [&] { raw = manifold::RemoveOverlaps3D(in, nullptr, &rawResolved); });
    if (!rawRaise.empty()) rawResolved = false;
    printf(
        "MINREPRO RUNG %-24s faces=%-3zu crossings=%-3zu bar=%d vol=%g "
        "truth=%g operatorResolved=%d outFaces=%-3zu at='%s'\n",
        pose.name.c_str(), in.NumTri(), Crossings(in), MeetsTheBar(rec) ? 1 : 0,
        rec.volume, rec.truthVolume, rawResolved ? 1 : 0, raw.NumTri(),
        rec.raisedAt.c_str());
  }
}

// WHY THE RETENTION EMPTIES A DOUBLED SHELL, MEASURED RATHER THAN INFERRED.
//
// `shared.h`'s `Include` paragraph says every call site applies the SAME
// derivation `wMinus = wPlus + 1` - one sheet through the point - which makes
// the retention `Include(w - 1, w) == [w == 1]`, a function of ONE integer. A
// doubled sheet is exactly where that derivation is wrong, and it is wrong by
// one: TWO sheets pass through the point, so the true `wPlus` is `wMinus - 2`.
//
// *** THE SENTENCE THAT USED TO SIT HERE WAS FALSE, AND IT IS CORRECTED RATHER
// THAN DELETED SO THE NEXT READER DOES NOT GO LOOKING -
// `cru-claude-labelsites`, 2026-09-07. *** It said this reads `wMinus`
// *"through the same call `RemoveOverlaps3D` makes, so the number is the
// operator's, not a re-derivation."* `LabelSides` takes SIX parameters
// (`src/boolean3.h`, a seventh, `sameFacingCover`, is since deleted), the
// production call in `RemoveOverlaps3D` passes all six, and **the call below
// passes FIVE** - `coincidentRep` is omitted. `CoincidentSheetGroups` is
// file-local, and `CoincidentRepresentatives` above rebuilds it test-side.
//
// WHAT IS TRUE, AND IT IS WHY THIS TEST IS CORRECT ANYWAY: on THESE TWO
// FIXTURES every number asserted below is spelling-INDEPENDENT, measured at
// four spellings in one binary - three arguments, four, five (what it uses) and
// six. `one.tet` reads `verts=4 minW=1 maxW=1 retained=4` at all four and
// `two.coincident.tets` reads `verts=8 minW=2 maxW=2 retained=0` at all four,
// and the three `Include` values below are functions of those.
//
// THE SIXTH ARGUMENT IS CLOSED BY THE CODE RATHER THAN BY A RUN.
// `coincidentRep` appears at exactly the three sites in `LabelSides` that mark
// a face blind, and at all three it only guards that write. **So it can only
// turn an abstention into a number, never change a number.** Both fixtures
// abstain on ZERO faces at five arguments, so there is nothing left for it to
// convert. (A seventh argument, `sameFacingCover`, had the same one-way effect
// and is since deleted.)
//
// *** THE SECOND HALF PINS THE CURRENT WRONG STATE. *** When the adjudication
// lands the doubled shell must retain FOUR of its eight vertices rather than
// none - re-pin it then, and leave the single-shell control alone.
TEST(MinReproWitness, TheDoubledShellReadsTwoWhereRetentionNeedsOne) {
  struct Reading {
    int verts, minW, maxW, retained;
  };
  const auto read = [](const b3pose::Pose& pose) {
    const Impl in = b3pose::PoseInput(pose);
    const manifold::Intersections selfX = manifold::SelfIntersect12(in);
    const manifold::EdgeWindingSteps edgeStep =
        manifold::WindingStepAlongSourceEdge(in, selfX);
    manifold::Vec<int> faceW;
    const manifold::TwoSidedWinding sides = manifold::LabelSides(
        in, selfX, edgeStep.net, &faceW, &edgeStep.edgePairNet);
    Reading r{static_cast<int>(sides.wMinus.size()), 1 << 30, -(1 << 30), 0};
    for (size_t v = 0; v < sides.wMinus.size(); ++v) {
      r.minW = std::min(r.minW, sides.wMinus[v]);
      r.maxW = std::max(r.maxW, sides.wMinus[v]);
      // `Include(w - 1, w) == [w == 1]`, the operator's own per-vertex rule.
      if (sides.wMinus[v] == 1) ++r.retained;
    }
    return r;
  };

  // THE CONTROL, and it is what makes the arm below mean anything: one shell
  // reads ONE everywhere and every vertex is retained.
  const Reading one = read(Copies("one.tet", Manifold::Tetrahedron(), 1));
  EXPECT_EQ(one.verts, 4);
  EXPECT_EQ(one.minW, 1);
  EXPECT_EQ(one.maxW, 1);
  EXPECT_EQ(one.retained, 4);

  // THE DOUBLED SHELL READS TWO AT EVERY VERTEX, so `[w == 1]` keeps NOTHING.
  // That is the whole mechanism: `shared.h`'s `Include` paragraph says every
  // call site applies `wMinus = wPlus + 1` - ONE sheet through the point - and
  // a doubled sheet is exactly where that derivation is wrong, by one.
  // (This used to add "the operator's own label read through the operator's own
  // call". It is not the operator's call - see the block above - and it does
  // not need to be, because the label is the same at every spelling here.)
  const Reading two =
      read(Copies("two.coincident.tets", Manifold::Tetrahedron(), 2));
  EXPECT_EQ(two.verts, 8);
  EXPECT_EQ(two.minW, 2);
  EXPECT_EQ(two.maxW, 2);
  // *** RE-PINNED 2026-08-24 by `cru-claude-coincident`, AND THE HEADER'S OWN
  // RE-PIN INSTRUCTION WAS WRONG ABOUT WHICH NUMBER MOVES. *** It said the
  // doubled shell "must retain FOUR of its eight vertices rather than none"
  // once the adjudication landed. It still retains ZERO BY THIS RULE, and that
  // is correct: `[wMinus == 1]` is the ONE-SHEET reduction of `Include`, this
  // arm evaluates exactly that reduction, and the repair did not change
  // `wMinus` - it stopped applying the reduction where its premise is false.
  // The label still reads 2 at all eight vertices and 2 is still not 1.
  //
  // SO THIS ARM KEEPS ITS ZERO AND GAINS THE GENERAL FORM BESIDE IT. At a
  // stack of `m` the question is `Include(w - m, w)`, and at `m == 2, w == 2`
  // that is `Include(0, 2) == 1` - the sheet IS retained, by the same function
  // the operator has always used, asked with the premise the input satisfies.
  // The single shell is the `m == 1` control and both spellings agree there,
  // which is what makes the pair evidence rather than a restatement.
  EXPECT_EQ(two.retained, 0);
  EXPECT_EQ(manifold::Include(two.minW - 2, two.minW), 1);
  EXPECT_EQ(manifold::Include(one.minW - 1, one.minW), 1);
  EXPECT_EQ(manifold::Include(two.minW - 1, two.minW), 0);
}

// THE PER-FACE HALF OF THE SAME READING, which the per-vertex arm above cannot
// show. `ProtoFaceBitRetention`'s uncut branch is `faceW[t] == 1`, so what
// decides an eight-triangle stack is the per-FACE label and not `wMinus[v]`.
// This prints, per face: the label, whether the producer abstained, the size of
// the face's EXACT coincidence group (same three positions, same cyclic order -
// `HasCoincidentSheet`'s own key, recomputed here from positions only), and
// the group's first other member.
TEST(MinRepro, ThePerFaceLabelAtTheStack) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  const auto report = [](const b3pose::Pose& pose) {
    const Impl in = b3pose::PoseInput(pose);
    const manifold::Intersections selfX = manifold::SelfIntersect12(in);
    const manifold::EdgeWindingSteps edgeStep =
        manifold::WindingStepAlongSourceEdge(in, selfX);
    manifold::Vec<int> faceW;
    // THE PARTITION IS PASSED SO THIS READOUT REPORTS WHAT THE OPERATOR SEES.
    // `RemoveOverlaps3D` hands `LabelSides` the exact-coincidence partition, so
    // a diagnostic that omitted it would print the label of a call nothing
    // makes - and at a stack that is a different number.
    const std::vector<int> rep = CoincidentRepresentatives(in);
    const manifold::TwoSidedWinding sides = manifold::LabelSides(
        in, selfX, edgeStep.net, &faceW, &edgeStep.edgePairNet, &rep);
    const size_t nT = in.NumTri();
    const auto key = [&in](size_t t) {
      return CanonicalCornerCycle(in, static_cast<int>(t));
    };
    for (size_t t = 0; t < nT; ++t) {
      int group = 0, firstOther = -1;
      for (size_t u = 0; u < nT; ++u)
        if (key(u) == key(t)) {
          ++group;
          if (u != t && firstOther < 0) firstOther = static_cast<int>(u);
        }
      const bool abstain = faceW[t] == manifold::kFaceLabelAbstain;
      printf(
          "MINREPRO FACE %-22s t=%2zu faceW=%s abstain=%d group=%d "
          "other=%d\n",
          pose.name.c_str(), t,
          abstain ? "ABSTAIN" : std::to_string(faceW[t]).c_str(),
          abstain ? 1 : 0, group, firstOther);
    }
    printf("MINREPRO VERTW %-22s", pose.name.c_str());
    for (size_t v = 0; v < sides.wMinus.size(); ++v)
      printf(" %d", sides.wMinus[v]);
    printf("\n");
  };
  report(Copies("one.tet", Manifold::Tetrahedron(), 1));
  report(Copies("two.coincident.tets", Manifold::Tetrahedron(), 2));
  report(Copies("two.coincident.cubes", Manifold::Cube(vec3(2.0)), 2));
}

// THE RESIDUE SEARCH: the first committed pose carrying an exactly coincident
// stack that the arrangement also CUTS. *** THE NAME IS KEPT AS AN ADDRESS AND
// IS NOW FALSE AS PROSE. *** It was written when a cut member was the thing
// `(5.7b)`'s `kCoincidentSheet` reported, on the ground that "a whole-face keep
// or drop is the wrong shape of answer" there. The COPY half of that answer is
// whole-face even on a cut face - it is a fact about two source triangles and
// the arrangement is not an input to it - so a cut member is adjudicated now
// and this search names an ADJUDICATED pose, not an unadjudicable one.
//
// AND THE SECOND HALF OF THAT SENTENCE WENT THE SAME WAY ON 2026-08-25
// (`cru-claude-land-delivery`). It said `kCoincidentSheet` still reports an
// UNCUT member whose three corners disagree. *** THE CORNER-AGREEMENT GATE IS
// DELETED. *** An uncut member reads its own per-face label, so what the
// assertion reports now is an uncut member whose label ABSTAINS - a genuinely
// different sheet blinding it, or a zero-area face. Measured in DEBUG+ASSERT
// over all 2,676 ledger poses, no pose reaches it first any more; it is on
// `noLiveWitness` in `b3_remove_overlaps3_test.cpp`.
//
// This remains a SEARCH and stops at the first hit - it prints one pose, never
// a tabulation of the set.
TEST(MinRepro, TheFirstUnadjudicableStack) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  for (const auto& fam : AllFamilies())
    for (const b3pose::Pose& pose : fam.second) {
      const Impl in = b3pose::PoseInput(pose);
      const size_t nT = in.NumTri();
      const auto key = [&in](size_t t) {
        std::vector<vec3> p;
        for (const int i : {0, 1, 2})
          p.push_back(
              in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + i)]);
        int best = 0;
        for (const int i : {1, 2}) {
          const bool less = p[i].x != p[best].x   ? p[i].x < p[best].x
                            : p[i].y != p[best].y ? p[i].y < p[best].y
                                                  : p[i].z < p[best].z;
          if (less) best = i;
        }
        std::vector<vec3> out;
        for (const int i : {0, 1, 2}) out.push_back(p[(best + i) % 3]);
        return out;
      };
      std::vector<std::vector<vec3>> keys;
      for (size_t t = 0; t < nT; ++t) keys.push_back(key(t));
      std::vector<char> dup(nT, 0);
      bool anyDup = false;
      for (size_t t = 0; t < nT; ++t)
        for (size_t u = t + 1; u < nT; ++u)
          if (keys[t] == keys[u]) {
            dup[t] = dup[u] = 1;
            anyDup = true;
          }
      if (!anyDup) continue;
      const manifold::Intersections selfX = manifold::SelfIntersect12(in);
      std::vector<char> cut(nT, 0);
      for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
        cut[selfX.p1q2[k][1]] = 1;
        cut[selfX.p1q2[k][0] / 3] = 1;
        cut[in.halfedge_.Pair(selfX.p1q2[k][0]) / 3] = 1;
      }
      for (size_t t = 0; t < nT; ++t)
        if (dup[t] && cut[t]) {
          printf("MINREPRO RESIDUE %s face=%zu faces=%zu crossings=%zu\n",
                 pose.name.c_str(), t, nT, selfX.p1q2.size());
          return;
        }
    }
  printf("MINREPRO RESIDUE none - no committed pose carries a cut stack\n");
}

// ONE NAMED LEDGER POSE, MEASURED through the same route as the selection.
TEST(MinRepro, TheNamedPoseIsMeasured) {
  const char* want = getenv("B3_MINREPRO_POSE");
  if (want == nullptr) GTEST_SKIP();
  for (const auto& fam : AllFamilies())
    for (const b3pose::Pose& pose : fam.second) {
      if (pose.name != want) continue;
      const Impl in = b3pose::PoseInput(pose);
      const b3pose::PoseRecord rec = b3pose::RunPose(pose);
      printf(
          "MINREPRO POSE %s faces=%zu crossings=%zu bar=%d vol=%.17g at='%s'\n",
          pose.name.c_str(), in.NumTri(), Crossings(in),
          MeetsTheBar(rec) ? 1 : 0, rec.volume, rec.raisedAt.c_str());
      return;
    }
  FAIL() << "no pose named " << want;
}

// ---------------------------------------------------------------------------
// THE RESIDUE THE CLOSED CLASS LEFT, AND ITS OWN MINIMAL SHAPE -
// `cru-claude-residue`, 2026-08-24.
// ---------------------------------------------------------------------------
//
// `MinRepro.TheFirstUnadjudicableStack` above names the first committed pose
// the adjudication cannot take:
//
//     MINREPRO RESIDUE dyadic.51 face=1 faces=36 crossings=32
//
// `dyadic.51` IS `i = j = k = 1` BY `DyadicPoses`' OWN ARITHMETIC, and that is
// the whole configuration: the offset is `(0.25, 0.25, 0.25)`, `at % 3 == 0`
// adds a third part translated by `(0.25*j, 0.25*k, 0.25*i)` - THE SAME
// VECTOR - so parts 1 and 2 are EXACTLY COINCIDENT and part 0 sits at the
// origin cutting them. Measured boxes: `[0,0,0]..[2,2,2]`,
// `[0.25,..]..[2.25,..]` twice.
//
// THE COINCIDENCE IS NOT A NEW SHAPE. Measured on the input itself: 24 of the
// 36 faces are in an exact-coincidence group, EVERY group has multiplicity
// exactly 2, and every one is SAME-FACING and face-for-face identical - the
// same shape the closure took. It is not opposite-facing, not partial as a
// coincidence, and not three-deep with unequal multiplicity.
//
// *** WHAT IS NEW IS THAT TWELVE OF THE TWENTY-FOUR STACK FACES ARE CUT. ***
// The arrangement puts a chord through them, and `ProtoFaceBitRetention`'s
// coincident-stack arm is scoped to UNCUT faces on purpose - its own comment
// says a cut stack member "is a partial coincidence, where a whole-face keep or
// drop is the wrong shape of answer". So the ADJUDICATION UNIT is wrong here,
// not the coincidence. That distinction is the finding.
//
// THE ASSERTION AND THE SITE, measured in DEBUG+ASSERT rather than inferred:
//
//     kCoincidentSheet, `'!fusion.coincidentStackNotAdjudicated' is false`
//     at `RemoveOverlaps3D` step (5.7b)
//
// and `kEdgeWalkArrives` does NOT fire first, so the (3.5) -> (5.7b) relocation
// the closure warned about (8.815) does not bite at this pose.
//
// THE CONTROL IS THE SAME POSE WITH THE DUPLICATE DROPPED, and it is the
// sharpest one available because the truth does not move: two `Cube(2)`s at
// `(0,0,0)` and `(0.25,0.25,0.25)` resolve at **10.640625, character for
// character `dyadic.51`'s own truth**, with 16 crossings and zero stacked
// faces. The duplicate contributes NOTHING to the answer and everything to the
// failure.
//
// A CONTROL THAT DOES NOT WORK, said rather than hidden: keeping all three
// cubes and nudging the duplicate by `2^-8` destroys the stack but does NOT
// resolve - it fails at `kFacePairSegmentParity` with 72 crossings. That is a
// DIFFERENT class, so three near-coincident cubes cannot separate this
// variable. The tetrahedron reduction below can, and does.
//
// THE REDUCTION. Same construction with `Manifold::Tetrahedron()`, the smallest
// closed shell there is, and the cutter translated `(1,0,0)`:
//
//     residue.cut.stack        faces=12  crossings=8   stacked=8 cut=4  REFUSES
//     rm.cutter                faces=8   crossings=0   stacked=8 cut=0
//     resolves 2.667 rm.stack.member          faces=8   crossings=4   stacked=0
//     cut=0  resolves 5 rm.coincidence (2^-8)    faces=12  crossings=12
//     stacked=0 cut=0  resolves truth
//
// *** MINIMAL: TWELVE TRIANGLES. *** Every removal resolves AT ITS EXACT TRUTH,
// in all four directions: take away the cutter and the closed class answers;
// take away either stack member and the ordinary overlap answers; take away the
// COINCIDENCE and it answers; take away a triangle and it is not a closed
// shell.
// **Twelve is the floor by counting rather than by search** - a closed
// triangulated shell needs four triangles, the class needs a stack of two, and
// a cut needs a third shell, so `4 + 4 + 4`.
//
// AND THE CHARACTER IS PRESERVED THROUGH THE REDUCTION, checked at each rung
// rather than assumed: the 12-triangle shape raises the SAME assertion at the
// SAME site as `dyadic.51`, and so does the same construction at every offset
// tried (`0.25`, `0.5`, `1.0`, `1.5` along x - four of four).

/// The residue's minimal shape: two exactly coincident `Tetrahedron()`s at the
/// origin plus one translated `(1,0,0)` that cuts them.
b3pose::Pose ResidueCutStack() {
  b3pose::Pose p;
  p.name = "residue.cut.stack";
  const Manifold t = Manifold::Tetrahedron();
  p.parts.push_back({t, false});
  p.parts.push_back({t, false});
  p.parts.push_back({t.Translate(vec3(1.0, 0.0, 0.0)), false});
  return p;
}

/// How many faces of `in` lie in an exact-coincidence group of size >= 2, and
/// how many of those the arrangement also CUTS. Recomputed from positions so
/// this calls none of the machinery it measures.
std::array<int, 2> StackedAndCut(const Impl& in) {
  const size_t nT = in.NumTri();
  const auto key = [&in](size_t t) {
    std::vector<vec3> p;
    for (const int i : {0, 1, 2})
      p.push_back(in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + i)]);
    int best = 0;
    for (const int i : {1, 2}) {
      const bool less = p[i].x != p[best].x   ? p[i].x < p[best].x
                        : p[i].y != p[best].y ? p[i].y < p[best].y
                                              : p[i].z < p[best].z;
      if (less) best = i;
    }
    std::vector<vec3> out;
    for (const int i : {0, 1, 2}) out.push_back(p[(best + i) % 3]);
    return out;
  };
  std::vector<std::vector<vec3>> keys;
  for (size_t t = 0; t < nT; ++t) keys.push_back(key(t));
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  std::vector<char> cut(nT, 0);
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    cut[selfX.p1q2[k][1]] = 1;
    cut[selfX.p1q2[k][0] / 3] = 1;
    cut[in.halfedge_.Pair(selfX.p1q2[k][0]) / 3] = 1;
  }
  std::array<int, 2> out = {0, 0};
  for (size_t t = 0; t < nT; ++t) {
    int m = 0;
    for (size_t u = 0; u < nT; ++u)
      if (keys[u] == keys[t]) ++m;
    if (m < 2) continue;
    ++out[0];
    if (cut[t]) ++out[1];
  }
  return out;
}

// *** RE-PINNED 2026-08-25 BY `cru-claude-cuttile`, EXACTLY AS THIS COMMENT
// INSTRUCTED. *** The `MeetsTheBar` arm was `EXPECT_FALSE` and pinned the
// refusing state; a CUT stack member is now adjudicated, so it is `EXPECT_TRUE`
// with the symmetric difference beside it. The four structural arms are
// UNTOUCHED - they are properties of the INPUT and did not move, which is what
// says the witness still carries the class it was built for.
//
// WHAT CLOSED IT, in one line, because the argument belongs at the arm: the
// per-source-edge walk seeded its outside winding at `wMinus[startVert] - 1`,
// the one-sheet substitution `shared.h` names as THE DECLARED GAP, and at this
// stack there are two sheets. See `boolean_result.cpp` at the seed.
// *** KNOWN FAILURE AT LANDING (`cru-claude-landmove`, 2026-10-24), in the
// owner-accepted cross-part tie and triple-point class. ***
// `residue.cut.stack` is two exactly coincident tetrahedra plus a third part,
// and raises `kFacePairSegmentParity`: a cross-part coincident tie. The
// assertions are the truth, so a fix of that class turns this green.
TEST(MinReproWitness, TheSmallestCutStackIsTwelveTriangles) {
  const b3pose::Pose pose = ResidueCutStack();
  const Impl in = b3pose::PoseInput(pose);
  // THE INPUT'S OWN NUMBERS. Twelve triangles is the counting floor for the
  // class and eight crossings is its self-intersection scale.
  EXPECT_EQ(in.NumTri(), 12u);
  EXPECT_EQ(Crossings(in), 8u);
  // EIGHT FACES ARE IN A STACK AND FOUR OF THEM ARE CUT. Both halves matter:
  // without the stack there is nothing to adjudicate, and without the cut the
  // closed class already answers it.
  const std::array<int, 2> sc = StackedAndCut(in);
  EXPECT_EQ(sc[0], 8);
  EXPECT_EQ(sc[1], 4);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// ANTI-VACUITY ONE: remove the CUTTER and the closed class answers. This is the
// rung `cru-claude-coincident` landed, reached from the other direction.
TEST(MinReproWitness, RemovingTheCutterFromTheCutStackResolves) {
  const b3pose::Pose pose =
      Copies("residue.rm.cutter", Manifold::Tetrahedron(), 2);
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_EQ(Crossings(in), 0u);
  EXPECT_EQ(StackedAndCut(in)[1], 0);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// ANTI-VACUITY TWO: remove one STACK MEMBER and the ordinary overlap answers,
// at the exact truth of 5. Nothing about the cutting geometry moved, so this is
// the arm that says the CUT is not what refuses.
TEST(MinReproWitness, RemovingOneStackMemberFromTheCutStackResolves) {
  b3pose::Pose pose;
  pose.name = "residue.rm.stack.member";
  const Manifold t = Manifold::Tetrahedron();
  pose.parts.push_back({t, false});
  pose.parts.push_back({t.Translate(vec3(1.0, 0.0, 0.0)), false});
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_GT(Crossings(in), 0u);
  EXPECT_EQ(StackedAndCut(in)[0], 0);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.volume, 5.0);
}

// ANTI-VACUITY THREE, AND THE ONE THAT NAMES THE VARIABLE: all three shells
// stay, the cut stays, and the COINCIDENCE goes - one stack member moves `2^-8`
// along x. It crosses MORE now, twelve against eight, and it resolves at
// symmetric difference exactly 0. Coincidence is the variable; crossings are
// not.
TEST(MinReproWitness, RemovingTheCoincidenceFromTheCutStackResolves) {
  b3pose::Pose pose;
  pose.name = "residue.rm.coincidence";
  const Manifold t = Manifold::Tetrahedron();
  pose.parts.push_back({t, false});
  pose.parts.push_back({t.Translate(vec3(kNudge, 0.0, 0.0)), false});
  pose.parts.push_back({t.Translate(vec3(1.0, 0.0, 0.0)), false});
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 12u);
  EXPECT_GT(Crossings(in), Crossings(b3pose::PoseInput(ResidueCutStack())));
  EXPECT_EQ(StackedAndCut(in)[0], 0);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE WHOLE LADDER PRINTED, including `dyadic.51` itself and the two-cube
// control whose truth is identical to it. Env-gated because it is a readout,
// not a claim.
//
// READ THE `vol` COLUMN WITH ITS BUILD (8.82). On a refusing row it is `0` in
// DEBUG+ASSERT, where the harness catches the raise and returns a default, and
// `24` in Release, where the operator republishes its input. Neither is a
// measurement of a solid. The `truth` column is a property of the input and is
// the same in every build.
TEST(MinRepro, TheCutStackLadder) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  const auto report = [](const b3pose::Pose& pose) {
    const Impl in = b3pose::PoseInput(pose);
    const std::array<int, 2> sc = StackedAndCut(in);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf(
        "MINREPRO CUTSTACK %-26s faces=%2zu crossings=%2zu stacked=%2d "
        "stackedCut=%2d bar=%d vol=%.10g truth=%.10g\n",
        pose.name.c_str(), in.NumTri(), Crossings(in), sc[0], sc[1],
        MeetsTheBar(rec) ? 1 : 0, rec.volume, rec.truthVolume);
  };
  for (const b3pose::Pose& p : b3pose::DyadicPoses())
    if (p.name == "dyadic.51") report(p);
  {
    b3pose::Pose p;
    p.name = "two.cubes.quarter.diag";
    const Manifold c = Manifold::Cube(vec3(2.0));
    p.parts.push_back({c, false});
    p.parts.push_back({c.Translate(vec3(0.25)), false});
    report(p);
  }
  report(ResidueCutStack());
  report(Copies("residue.rm.cutter", Manifold::Tetrahedron(), 2));
  {
    b3pose::Pose p;
    p.name = "residue.rm.stack.member";
    const Manifold t = Manifold::Tetrahedron();
    p.parts.push_back({t, false});
    p.parts.push_back({t.Translate(vec3(1.0, 0.0, 0.0)), false});
    report(p);
  }
  {
    b3pose::Pose p;
    p.name = "residue.rm.coincidence";
    const Manifold t = Manifold::Tetrahedron();
    p.parts.push_back({t, false});
    p.parts.push_back({t.Translate(vec3(kNudge, 0.0, 0.0)), false});
    p.parts.push_back({t.Translate(vec3(1.0, 0.0, 0.0)), false});
    report(p);
  }
}

// ---------------------------------------------------------------------------
// THE UNCUT RESIDUE, AND ITS OWN MINIMAL SHAPE - `cru-claude-uncut`,
// 2026-08-25.
// ---------------------------------------------------------------------------
//
// *** READ THE CORRECTION AT THE END OF THIS BLOCK FIRST (2026-08-25,
// `cru-claude-land-delivery`). THE MECHANISM DESCRIBED BELOW IS DELETED: the
// uncut arm no longer reads the three corners at all, and this witness now
// publishes its exact truth. *** The block is kept as it was measured, because
// it is what named the defect and its 30-position dissection is still the
// evidence about the WALK.
//
// WHAT WAS LEFT AFTER THE CUT-STACK CLOSURE. `kCoincidentSheet` at step (5.7b)
// reports an UNCUT stack member whose three corners do not carry one
// minus-side winding. `ProtoFaceBitRetention`'s uncut arm demands one number,
// and where the three corners disagree it sets
// `fusion.coincidentStackNotAdjudicated` and gives no answer.
//
// WHAT THAT `continue` COSTS, traced to the consequence rather than left at the
// flag. The face gets neither `stack[t]` nor `stackCut[t]`. The abstention loop
// immediately below reads `faceW[t] == kFaceLabelAbstain && !stack[t]` and sets
// `cut[t] = 1` (and `interiorCut[t]`, since deleted) - and at a coincident
// stack `faceW` IS
// abstain BY CONSTRUCTION, because the face's centroid lies in the partner's
// plane, which is exactly the condition `LabelSides` abstains on. So the
// disagreeing member is relabelled CUT, and the keep loop takes
// `if (cut[t]) keep[t] = 1` (a `buriedWhole` conjunct there is since deleted).
// **Every member of the group is kept, which is the doubled sheet the assertion
// names.**
//
// THE INSTRUMENT WAS THE GATE ITSELF, not a re-derivation from outside: a
// scratch `B3_UNCUT` printf inside that branch, reverted before this lane
// finished, so the numbers below are the operator's own at the moment it
// decides.
//
// *** THE SET IS EIGHTEEN POSES, NOT FIVE. *** The brief inherited five. Five
// is the count of poses whose REPORTED assertion name is `kCoincidentSheet`,
// which an assert build can only take as the FIRST raise (preamble 8.815).
// Measured AT THE GATE, where nothing masks it, the branch fires on EIGHTEEN
// committed poses, all `retess.*`. Both numbers are true of different
// questions and neither is a population characterisation - the brief bounds
// the set and this names it.
//
// THE WITNESS, PICKED BY SELF-INTERSECTION SCALE and not by face count, which
// is the axis the preamble requires:
//
//     retess.dyadic.14.s2   384 faces   0 crossings   28 gate firings
//
// **ZERO CROSSINGS.** Nothing in it pierces anything: `dyadic.14` is two
// `Cube(2)`s offset `(0, 0.5, 1)`, and at subdivision depth 2 every cell
// boundary lands on the same `0.5` grid, so the two `x = 0` walls overlap in
// a patch whose sub-triangles are EXACTLY coincident and nothing crosses.
//
// *** WHAT THE GATE'S OWN NUMBERS SAY, AND IT IS NOT WHAT THE BRIEF EXPECTED.
// *** The three corners of one face are not three samples of one honest
// quantity. Grouping the 28 firings' corner readings BY POSITION, at 15 of the
// 19 distinct positions the TWO EXACTLY COINCIDENT VERTICES - one per copy,
// same position to all 17 digits - carry DIFFERENT `wMinus`, one reading 1 and
// the other 2.
//
// *** SCOPE CORRECTION, `cru-claude-vertw` 2026-08-25: THAT 15 OF 19 IS THE
// COUNT OVER THE GATE FIRINGS' CORNERS, NOT OVER THE MESH. *** Taken over all
// 196 vertices of this pose there are 30 positions carrying two vertices, and
// the SPANNING-TREE WALK disagrees at ALL 30 - never 0 of 30 and never a
// subset. Step 5's per-face overwrite then repairs 10 and leaves 20. Both
// numbers are one witness dissected, not a population. Examples:
//
//     (0,1,1.5)    v26 = 2   v27 = 1
//     (0,1.5,1.5)  v57 = 2   v58 = 1
//     (2,1,1.5)    v132 = 2  v133 = 1
//     (2,1.5,1.5)  v172 = 2  v173 = 1
//
// **THOSE FOUR POSITIONS ARE STRICTLY INTERIOR TO BOTH WALLS' FOOTPRINTS**, so
// by the parts' own box coordinates the point just off the minus side is inside
// both cubes and the winding there is 2, in every direction. One of each pair
// is simply WRONG, and it is wrong by exactly the multiplicity. The winding is
// a property of the POINT; two coincident vertices cannot honestly disagree.
//
// SO THE THREE CORNERS DISAGREEING IS A SYMPTOM. The disease is that the
// per-vertex label disagrees between coincident copies of one point, which is
// a defect in the PRODUCER of `vertWMinus` and not in the consumer that reports
// it - preamble section 1's standing law, that a counterexample accuses the
// producing layer.
//
// THE REDUCTION. Two exactly coincident copies of ONE leaning tetrahedron.
//
// *** THE `REFUSES` IN THE FIRST ROW IS CLOSED AS OF 2026-08-25 - see the
// correction block below this table. The row is kept as it was measured. ***
//
//     uncut.stack            8 tri  0 cross  fires 6  REFUSES
//     uncut.rm.shell         4 tri  0 cross  fires 0  ok 10.66666667
//     uncut.rm.coinc dz=2^-8 8 tri  3 cross  fires 0  ok 10.69788616
//     uncut.rm.coinc dz=0.5  8 tri  3 cross  fires 0  ok 14.1875
//     uncut.rm.coinc dz=1.0  8 tri  3 cross  fires 0  ok 16.83333333
//
// *** MINIMAL: EIGHT TRIANGLES, ZERO CROSSINGS. *** Eight is the floor by
// counting rather than by search - a closed triangulated shell needs four
// triangles and the class needs a stack of two, so `4 + 4`. Every further
// removal resolves AT ITS EXACT TRUTH: take away the second shell and the lone
// tetrahedron answers; take away the COINCIDENCE and it answers, at three
// separate separations rather than one (preamble section 7 - one control point
// cannot separate "the effect survives" from "the effect starts here").
//
// *** AND THIS IS A HOLE IN A CLASS THE RECORD CALLS CLOSED. *** 8.858079
// closed the coincident-shell class with `Include(w - m, w)`. That repair is
// asked only AFTER the three corners agree, so it never runs here. Two
// coincident `Manifold::Tetrahedron()`s and two coincident `Cube(2)`s still
// resolve - they are the controls below, and they are what says this binary is
// sound rather than this shape being malformed - but they pass because their
// vertex labels happen to AGREE. **The class is closed for shells whose
// per-vertex `wMinus` agrees across each face, and not in general.**
//
// FOR THIS SHAPE THE TRUTH IS DECIDABLE WITHOUT ANY ORACLE, which is what makes
// it the right minimal witness: for two EXACTLY COINCIDENT copies of one shell,
// `w = w_A + w_B = 2 w_A`, so the winding off the surface is 0 or 2 and NEVER
// 1, in any direction. The gate reads 1 at two corners of every firing face.
// **A value the geometry cannot take is not a tie to break.**
//
// THE DEFECT IS NOT A CHART ARTEFACT, and that control is here because the base
// of this tetrahedron is deliberately perpendicular to the `+z` chart ray.
// `TheUncutStackStillRefusesUnderARotation` applies an arbitrary rotation to
// both copies and fires the SAME six times.
//
// ONE CONTROL THAT FAILS FOR A DIFFERENT REASON, NAMED RATHER THAN HIDDEN.
// `uncut.rm.coincidence.x` slides one copy `2^-8` along `x`, which keeps the
// bases COPLANAR - a partial same-facing overlap, a different
// class and not this one. It refuses with the gate firing ZERO times. That is
// why the coincidence-removing control nudges OFF the base plane.
//
// ============================================================================
// *** CORRECTION, `cru-claude-vertw`, 2026-08-25. THE EIGHT-TRIANGLE RUNG IS
// CLOSED, AND TWO CLAIMS ABOVE ARE WRONG ABOUT WHERE ITS DEFECT LIVED. ***
//
// (1) `uncut.stack` NOW RESOLVES AT ITS EXACT TRUTH, 32/3, with symmetric
// difference 0. The three separated controls are unmoved at 10.69788616,
// 14.1875 and 16.83333333, and both previously-closed rungs still pass.
//
// (2) THE PARAGRAPH ABOVE SAYS THIS SHAPE CARRIES THE COINCIDENT-VERTEX
// CONTRADICTION. IT DOES NOT, AND THAT WAS MEASURED RATHER THAN ARGUED.
// Reading `LabelSides` twice - once as shipped and once with `faceWMinus`
// null, which skips both the per-face producer and its step-5 overwrite - the
// eight vertices of `uncut.stack` group into four coincident PAIRS and the
// spanning-tree walk gives all eight the SAME value, 2, which is the truth.
// **Its two coincident vertices never disagreed.** What published 1 was step
// 5, from a per-face label of 1 at the two slanted faces, which corner six of
// the eight vertices.
//
// (3) THE CAUSE WAS TWO ROUNDED EVALUATIONS OF ONE DEPTH, one ulp apart, and
// it is written up at the fix site in `LabelSides`' per-face producer
// (`src/boolean3.cpp`): the member depth read `1.6666666666666667` and the
// face's own line-profile event read `1.6666666666666665`, so the face's own
// coincident stack sat just below its own sample and was counted zero times.
// The sibling faces of the same shape had the two chains agree to the bit and
// abstained. `NoMemberOfAnExactTwoStackPublishesAForbiddenLabel` below grades
// it as a property - `2 * w_A` is even, so 1 is unreachable - and reds against
// the base library on exactly that forbidden 1.
//
// (4) WHAT IS STILL OPEN, AND IT IS THE REST OF THIS BLOCK'S SUBJECT. The
// 384-face witness `retess.dyadic.14.s2` STILL publishes 16 against a truth of
// 13. Its contradiction is real and is in the WALK, not in step 5: measured at
// every one of its 30 shared positions, the two coincident vertices carry
// DIFFERENT walk labels, 2 against 1. The cause is that `LabelSides` computes a
// PER-COMPONENT constant - seed, own edge steps, and one ray count at one
// anchor - and reads no vertex outside the component it is labelling, so it
// cannot see the duplicate at all. Both of that pose's anchors were legitimate
// (the since-deleted `fellBack` and `anchorInFace` read 0) and both ray counts
// were correct for their own anchor; with zero crossings the walk then
// publishes one constant over a component whose true label is not constant.
// **That is a different defect from the one closed here and it is deliberately
// unrepaired.**
//
// (5) SO THE SENTENCE "the class is closed for shells whose per-vertex `wMinus`
// agrees across each face, and not in general" STILL STANDS - this correction
// closes the case where the agreement was destroyed by the per-face producer,
// not the case where the walk itself disagrees.
//
// ============================================================================
// *** (6) AND (4) AND (5) ARE BOTH CLOSED AS OF 2026-08-25
// (`cru-claude-land-delivery`), NOT BY REPAIRING THE WALK BUT BY NOT ASKING
// IT. *** `retess.dyadic.14.s2` publishes **13**, its exact truth, symmetric
// difference 0, genus 0, one component. So does every one of the four siblings
// that shared its shape - `retess.dyadic.182.s2`, `.210.s2`, `.280.s2`,
// `.294.s2` - and the whole-ledger sweep goes 2199 to 2204, +5 / -0.
//
// WHAT CHANGED, AND WHY (4) IS ROUTED AROUND RATHER THAN CONTRADICTED. The
// 30-position walk disagreement above is REAL and is NOT repaired; the record
// of it above stands as measured. What changed is that the uncut stack arm no
// longer consults per-vertex labels at all. It reads the face's OWN label,
// measured in the face's relative interior, where no other sheet reaches - and
// that label became available at an AXIS-ALIGNED stack for the first time
// because `LabelSides` now decides "is that face my own duplicate" from the
// exact coincidence partition rather than from a rounded dot product. This
// pose has zero crossings, so every face takes the uncut arm.
//
// SO (5)'s SENTENCE IS SUPERSEDED RATHER THAN SATISFIED: the class no longer
// needs per-vertex `wMinus` to agree across a face, because it does not read
// per-vertex `wMinus`. The CUT branch still votes corner by corner and this
// change does not touch it, so a cut stack member can still carry the walk
// defect (4) describes.
// ============================================================================

/// A tetrahedron on the FIXED base triangle `(0,0,0) (4,0,0) (0,4,0)` with the
/// given apex above it. The base is emitted as the triangle `(0,2,1)` in every
/// instance, so two of these carry it with the SAME three positions in the SAME
/// cyclic order - which is `CoincidentSheetGroups`' key - and both solids lie
/// on the `+z` side of it, which is what makes the shared face SAME-FACING
/// rather than the anti-parallel pair the fuse owns.
Manifold SharedBaseTet(vec3 apex) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const vec3 v[4] = {{0, 0, 0}, {4, 0, 0}, {0, 4, 0}, apex};
  for (const vec3& c : v) {
    m.vertProperties.push_back(c.x);
    m.vertProperties.push_back(c.y);
    m.vertProperties.push_back(c.z);
  }
  // Outward-wound: the base normal is `-z` and the apex is above it.
  const uint64_t tri[4][3] = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
  for (const auto& t : tri)
    for (const uint64_t i : t) m.triVerts.push_back(i);
  return Manifold(m);
}

/// The uncut residue's minimal shape: two exactly coincident leaning
/// tetrahedra.
b3pose::Pose UncutStack() {
  return Copies("uncut.stack", SharedBaseTet(vec3(1.0, 1.0, 4.0)), 2);
}

// THE WITNESS. *** RE-PINNED 2026-08-25 by `cru-claude-vertw`: IT RESOLVES AT
// ITS EXACT TRUTH. *** It was pinned as REFUSING and its own re-pin instruction
// fired, exactly as the cut-stack ladder's arm did before it closed. What
// closed it is named at `LabelSides`' per-face producer in `src/boolean3.cpp`:
// the sample's own chart depth was a SECOND rounded evaluation of the number
// the line profile had already computed, the two differed by one ulp on this
// shape's slanted face, and the face's own coincident stack was therefore
// counted zero times. The per-face label read 1 where two coincident copies
// make the winding `2 * w_A` - a value in `{0, 2}` that can never be 1 - and
// step 5 pushed that 1 onto six of these eight vertices, over a spanning-tree
// integral that already read the truth. The producer now reads 2 at both
// slanted faces and every vertex reads 2.
TEST(MinReproWitness, TheSmallestUncutStackIsEightTriangles) {
  const b3pose::Pose pose = UncutStack();
  const Impl in = b3pose::PoseInput(pose);
  // THE INPUT'S OWN NUMBERS. Eight triangles is the counting floor for the
  // class and ZERO is its self-intersection scale - nothing pierces anything.
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_EQ(Crossings(in), 0u);
  // BOTH SHELLS ARE ENTIRELY IN A STACK AND NONE OF IT IS CUT. Without the
  // stack there is nothing to adjudicate; without `cut == 0` this is the case
  // the cut-stack closure already answers.
  const std::array<int, 2> sc = StackedAndCut(in);
  EXPECT_EQ(sc[0], 8);
  EXPECT_EQ(sc[1], 0);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  // THE BAR, NOT A REFUSAL. Two exactly coincident copies of one shell enclose
  // that shell, so the truth is the lone tetrahedron's own volume - which
  // `RemovingOneShellFromTheUncutStackResolves` measures independently at 32/3
  // on the SAME shell, making this an equality between two arms rather than a
  // transcribed constant.
  EXPECT_TRUE(MeetsTheBar(rec))
      << "the uncut coincident stack stopped answering - this is a regression "
         "of the per-face producer's own-depth fix, not a fixture to re-pin";
  EXPECT_EQ(rec.volume, 32.0 / 3.0);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// ANTI-VACUITY ONE: remove the second shell and the lone tetrahedron answers at
// its exact truth. This is what says the SHELL is well formed and
// outward-wound, so a refusal above is about the coincidence and not about my
// mesh.
TEST(MinReproWitness, RemovingOneShellFromTheUncutStackResolves) {
  b3pose::Pose pose;
  pose.name = "uncut.rm.shell";
  pose.parts.push_back({SharedBaseTet(vec3(1.0, 1.0, 4.0)), false});
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 4u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.volume, 32.0 / 3.0);
}

// ANTI-VACUITY TWO, AND THE ONE THAT NAMES THE VARIABLE: both shells stay and
// the COINCIDENCE goes. Measured at THREE separations, not one, because a
// single control point cannot separate "the effect survives" from "the effect
// starts here". The nudge is OFF the base plane on purpose - see the
// `uncut.rm.coincidence.x` paragraph above.
TEST(MinReproWitness, RemovingTheCoincidenceFromTheUncutStackResolves) {
  for (const double dz : {kNudge, 0.5, 1.0}) {
    b3pose::Pose pose;
    pose.name = "uncut.rm.coincidence";
    const Manifold t = SharedBaseTet(vec3(1.0, 1.0, 4.0));
    pose.parts.push_back({t, false});
    pose.parts.push_back({t.Translate(vec3(0.0, 0.0, dz)), false});
    const Impl in = b3pose::PoseInput(pose);
    EXPECT_EQ(in.NumTri(), 8u) << dz;
    EXPECT_EQ(StackedAndCut(in)[0], 0) << dz;
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    EXPECT_TRUE(MeetsTheBar(rec)) << "dz=" << dz;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << "dz=" << dz;
  }
}

// THE CONTROLS THAT SAY THE BINARY IS SOUND. These two rungs are the ones
// `cru-claude-coincident` CLOSED. If they ever refuse here, the witness above
// is not evidence about the operator.
TEST(MinReproWitness, TheClosedCoincidentRungsStillResolve) {
  for (const b3pose::Pose& pose :
       {Copies("ctl.two.coincident.tets", Manifold::Tetrahedron(), 2),
        Copies("ctl.two.coincident.cubes", Manifold::Cube(vec3(2.0)), 2)}) {
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    EXPECT_TRUE(MeetsTheBar(rec)) << pose.name;
    EXPECT_EQ(rec.symmetricDifference, 0.0) << pose.name;
  }
}

// AND THE CLOSURE IS FRAME-INDEPENDENT, WHICH IS WHY THIS ARM IS KEPT RATHER
// THAN DELETED. The witness's base is deliberately perpendicular to the `+z`
// chart ray, and the defect it carried was a CHART-DEPTH rounding - exactly the
// shape that could have been an artefact of that alignment. Under an arbitrary
// rotation the two copies stay exactly coincident and the stack answers there
// too, so the repair is not a fact about one frame. *** RE-PINNED 2026-08-25 by
// `cru-claude-vertw`, whose own instruction line this arm carried. ***
TEST(MinReproWitness, TheUncutStackStillRefusesUnderARotation) {
  const Manifold t = SharedBaseTet(vec3(1.0, 1.0, 4.0)).Rotate(11, 13, 17);
  const b3pose::Pose pose = Copies("uncut.stack.rotated", t, 2);
  EXPECT_EQ(b3pose::PoseInput(pose).NumTri(), 8u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec))
      << "the rotated uncut stack stopped answering - the closure was frame "
         "dependent after all, which is a finding and not a re-pin";
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE WHOLE LADDER PRINTED. Env-gated because it is a readout, not a claim.
// Read the `vol` column with its build (8.82): on a refusing row it is `0` in
// DEBUG+ASSERT, where the harness catches the raise, and the republished input
// in Release. Neither is a measurement of a solid.
TEST(MinRepro, TheUncutLadder) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  const auto report = [](const b3pose::Pose& pose) {
    const Impl in = b3pose::PoseInput(pose);
    const std::array<int, 2> sc = StackedAndCut(in);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf(
        "MINREPRO UNCUT %-26s faces=%2zu crossings=%2zu stacked=%2d "
        "stackedCut=%2d bar=%d vol=%.10g truth=%.10g\n",
        pose.name.c_str(), in.NumTri(), Crossings(in), sc[0], sc[1],
        MeetsTheBar(rec) ? 1 : 0, rec.volume, rec.truthVolume);
  };
  for (const b3pose::Pose& p : b3pose::RetessellatedPoses())
    if (p.name == "retess.dyadic.14.s2") report(p);
  report(UncutStack());
  {
    b3pose::Pose p;
    p.name = "uncut.rm.shell";
    p.parts.push_back({SharedBaseTet(vec3(1.0, 1.0, 4.0)), false});
    report(p);
  }
  for (const double dz : {kNudge, 0.5, 1.0}) {
    b3pose::Pose p;
    p.name = "uncut.rm.coincidence." + std::to_string(dz);
    const Manifold t = SharedBaseTet(vec3(1.0, 1.0, 4.0));
    p.parts.push_back({t, false});
    p.parts.push_back({t.Translate(vec3(0.0, 0.0, dz)), false});
    report(p);
  }
  // THE ONE THAT FAILS FOR A DIFFERENT REASON, kept in the readout so the next
  // reader does not rediscover it: sliding along `x` leaves the two bases
  // COPLANAR, which is the partial same-facing overlap class.
  {
    b3pose::Pose p;
    p.name = "uncut.rm.coincidence.x";
    const Manifold t = SharedBaseTet(vec3(1.0, 1.0, 4.0));
    p.parts.push_back({t, false});
    p.parts.push_back({t.Translate(vec3(kNudge, 0.0, 0.0)), false});
    report(p);
  }
}

// *** THE PROPERTY THAT GRADES THE PER-FACE PRODUCER AT AN EXACT STACK -
// `cru-claude-vertw`, 2026-08-25. *** It is a PROPERTY and carries no
// transcribed constant: for `m` exactly coincident same-facing copies of one
// shell the winding on any face's minus side is `m * w_A`, so at `m == 2` it is
// in `{0, 2}` and **1 is a value the geometry cannot take**. This asserts that
// no member of an exact 2-stack publishes 1, which is decidable from the input
// alone with no oracle and no reference run.
//
// IT CAN DISAGREE, AND IT DID: before the own-depth fix in `LabelSides`' per
// face producer two faces of `uncut.stack` published exactly that forbidden 1,
// because their sample's chart depth was a second rounded evaluation of their
// own event's depth and landed one ulp above it.
//
// *** THE SENTENCE THAT FOLLOWED THAT ONE WAS AN ARTIFACT OF THIS TEST'S OWN
// CALL, AND IT IS CORRECTED RATHER THAN DELETED - `cru-claude-labelsites`,
// 2026-09-07. *** It read: *"The other six faces of the same shape abstained,
// so a test that only counted abstentions would have called this green."* That
// states an abstention count as a fact about the PRODUCER. **It is a fact about
// the ARGUMENT LIST below.** This test used to pass FIVE of `LabelSides`' seven
// parameters, omitting `coincidentRep` - and `src/boolean3.h`'s own paragraph
// for that parameter says passing null is *"TODAY-MINUS-THE-REPAIR, EXACTLY"*.
// Measured in one binary at four spellings: with the partition the shape's
// EIGHT faces all publish 2 and none abstains; without it, exactly two publish
// and six abstain. **The six abstentions were this call's, not the shape's.**
//
// AND THE SHORTFALL WAS FRAME-DEPENDENT, WHICH IS WHY IT SURVIVED. The same
// solid rotated by `(11,13,17)` reads 8 of 8 at BOTH spellings, and so does
// `ctl.two.coincident.tets`. One fixture of three, in one frame, graded a
// quarter of its faces - and nothing in the test said which frame it was in.
// The abstention is also per exact-coincidence GROUP rather than per face:
// `rep` is `[0 0 2 2 4 4 6 6]`, one group carried a number and three did not,
// with both members of every group agreeing.
//
// THE ANTI-VACUITY IS EXPLICIT AND IT IS THE PART THAT MATTERS, AND THE OLD
// ONE WAS TOO WEAK TO DO THE JOB. An abstaining face publishes no number and
// would satisfy the claim for free, so the arm has to require real labels. It
// used to require `labelled > 0` - **satisfied by two of eight**, so the test
// read green while grading a quarter of what the operator publishes. It now
// requires **every face of the pool** to carry a label, which is what the two
// sibling tests below already do (`EXPECT_EQ(stacked, 24)` /
// `EXPECT_EQ(lone, 12)`), and the pool itself is pinned as an exact 2-stack so
// a fixture that stopped being one cannot pass by asserting nothing.
//
// WHAT WOULD MAKE THIS FAIL, named because a check with no falsifier is
// decorative, and MEASURED rather than listed: putting the null back - the
// own-duplicate authority stopping short of one of the three blinding sites -
// reds this test on `uncut.stack` at six faces and at the labelled count, and
// on that fixture ALONE. The rotated fixture and the control pass either way,
// which is exactly why they cannot be the falsifier and the home frame must
// stay in the pool. Under the rotation both copies move together and stay
// exactly coincident, so the same statement must hold in a frame where the
// chart choice is different.
TEST(MinReproWitness, NoMemberOfAnExactTwoStackPublishesAForbiddenLabel) {
  const Manifold upright = SharedBaseTet(vec3(1.0, 1.0, 4.0));
  for (const auto& [name, shell] :
       std::vector<std::pair<std::string, Manifold>>{
           {"uncut.stack", upright},
           {"uncut.stack.rotated", upright.Rotate(11, 13, 17)},
           {"ctl.two.coincident.tets", Manifold::Tetrahedron()}}) {
    const b3pose::Pose pose = Copies(name, shell, 2);
    const Impl in = b3pose::PoseInput(pose);
    ASSERT_EQ(in.NumTri(), 8u) << name;
    // THE POOL, PINNED BEFORE ANY LABEL IS READ. `CoincidentRepresentatives`
    // needs no face with a repeated corner, so its callers assert that rather
    // than assume it, and `mult[t] == 2` per face is what makes "an exact
    // 2-stack" a checked property of the fixture instead of a claim in its
    // name. A fixture that stopped being a stack now reds here rather than
    // passing by asserting nothing.
    ASSERT_FALSE(AnyFaceHasARepeatedCorner(in)) << name;
    const std::vector<int> rep = CoincidentRepresentatives(in);
    const std::vector<int> mult = MultiplicityOf(rep);
    const manifold::Intersections selfX = manifold::SelfIntersect12(in);
    // ZERO CROSSINGS, so no face is cut and every one of the eight takes the
    // UNCUT arm. That is the range `faceWMinus` is contracted for
    // (`src/boolean3.h`: "THE RANGE THAT IS SOUND IS THE UNCUT FACES"), and it
    // is what makes reading the label on ALL eight sound rather than only on
    // the two that used to answer.
    ASSERT_EQ(selfX.p1q2.size(), 0u) << name;
    const manifold::EdgeWindingSteps edgeStep =
        manifold::WindingStepAlongSourceEdge(in, selfX);
    manifold::Vec<int> faceW;
    // SIX ARGUMENTS, WHICH IS THE CEILING FROM `test/` AND WHAT THE TWO
    // SIBLINGS BELOW ALREADY USE. With five - no `coincidentRep` - six of
    // these eight faces abstain on `uncut.stack` in its home frame and this
    // arm graded TWO. See the block above.
    const manifold::TwoSidedWinding sides = manifold::LabelSides(
        in, selfX, edgeStep.net, &faceW, &edgeStep.edgePairNet, &rep);

    int labelled = 0;
    for (size_t t = 0; t < in.NumTri(); ++t) {
      EXPECT_EQ(mult[t], 2) << name << " face " << t << " is not in a 2-stack";
      // NO MEMBER OF THE STACK MAY ABSTAIN. This is the anti-vacuity, and it
      // is asserted per FACE rather than as a total so the failure names the
      // face. It is what a broken producer fails.
      EXPECT_NE(faceW[t], manifold::kFaceLabelAbstain) << name << " face " << t;
      if (faceW[t] == manifold::kFaceLabelAbstain) continue;
      ++labelled;
      // `m * w_A` with `m == 2` is even. 1 is unreachable.
      EXPECT_EQ(faceW[t] % 2, 0)
          << name << " face " << t << " label " << faceW[t];
      EXPECT_EQ(faceW[t], 2) << name << " face " << t;
    }
    // AND THE COUNT, so the pool cannot shrink silently. `labelled > 0` stood
    // here and was satisfied by TWO of eight.
    EXPECT_EQ(labelled, static_cast<int>(in.NumTri()))
        << name
        << ": a member of an exact 2-stack abstained, so this arm graded only "
           "part of what the operator publishes - fix the producer or the "
           "spelling of the call, not this expectation";

    // AND THE SAME STATEMENT ONE LAYER DOWN, at the vertices the label reaches.
    // Two vertices at ONE position are one point and a winding is a property of
    // the point, so they must agree - and at a full 2-stack the value is 2.
    for (size_t v = 0; v < in.NumVert(); ++v) {
      EXPECT_EQ(sides.wMinus[v], 2) << name << " vert " << v;
      for (size_t u = v + 1; u < in.NumVert(); ++u)
        if (in.vertPos_[u] == in.vertPos_[v])
          EXPECT_EQ(sides.wMinus[u], sides.wMinus[v])
              << name << " coincident verts " << u << " and " << v;
    }
  }
}

// *** THE AXIS-ALIGNED HALF OF THE SAME CLASS, AT A SHAPE THAT IS ALL OF IT.
// *** On an AXIS-ALIGNED stack the blinding test's rounded dot cancels to the
// bit, so every member used to blind every other member and all twenty-four
// faces of the doubled cube published `kFaceLabelAbstain`. Where the dot misses
// zero a number comes out whichever way the own-duplicate question is decided.
// One class, two answers, chosen by alignment. This grades the half that moved,
// on twenty-four faces of it at once, and it also grades the published solid.
//
// *** THE HEADLINE USED TO SAY THE TEST DIRECTLY ABOVE "STRUCTURALLY CANNOT
// SEE" THIS HALF, AND THAT STOPPED BEING TRUE ON 2026-09-07
// (`cru-claude-labelsites`). *** It was true while that test passed FIVE of
// `LabelSides`' seven parameters: without `coincidentRep`, six of
// `uncut.stack`'s eight faces abstained - including its axis-aligned `z = 0`
// base pair - so it graded only the two that answered. At six parameters all
// eight answer and that test does now read a label on an axis-aligned pair.
// **This one is still not redundant**: two faces are not twenty-four, and it is
// the only member of the family whose whole pool is axis-aligned.
//
// THE TRUTH NEEDS NO ORACLE. Crossing `m` exactly coincident same-facing copies
// changes the winding by `m`, so just inside a doubled shell it is `2 * w_A`,
// which lies in `{0, 2}`. **1 is a value the geometry cannot take**, and that
// is asserted separately from the equality so the failure says which thing
// broke.
//
// WHAT WOULD MAKE THIS FAIL, named because a check with no falsifier is
// decorative: any face abstaining (the own-duplicate authority stopped reaching
// one of the three blinding sites, or stopped being asked ahead of the dot);
// any face reading 1 (a member's own doubled stack counted once rather than
// twice); the group count coming back other than 2 (the fixture stopped being
// a stack, in which case fix the fixture, not the expectation).
//
// *** RE-PINNED by `cru-claude-landmove`, 2026-10-24 (owner ruling) to what the
// per-part move decides: the inner copy's vertices read 2, the outer's 1, by
// rank, and the published solid is one cube of volume 8. The paragraphs above
// describe the label before the move; the body says what is asserted now. The
// name is an address. ***
TEST(MinReproWitness, TheDoubledCubeReadsTwoAtEveryFace) {
  const b3pose::Pose pose =
      Copies("two.coincident.cubes", Manifold::Cube(vec3(2.0)), 2);
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_EQ(in.NumTri(), 24u);
  ASSERT_FALSE(AnyFaceHasARepeatedCorner(in));

  const std::vector<int> rep = CoincidentRepresentatives(in);
  const std::vector<int> mult = MultiplicityOf(rep);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  // ZERO CROSSINGS. Every face takes the UNCUT arm, which is the arm the
  // per-face label is contracted for.
  ASSERT_EQ(selfX.p1q2.size(), 0u);
  const manifold::EdgeWindingSteps edgeStep =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  manifold::Vec<int> faceW;
  const manifold::TwoSidedWinding sides = manifold::LabelSides(
      in, selfX, edgeStep.net, &faceW, &edgeStep.edgePairNet, &rep);
  // WHAT THE MOVE DECIDES (re-pinned by `cru-claude-landmove`, 2026-10-24,
  // owner ruling). The two copies are two PARTS, so the one-part grouping
  // does not make them a stack (`mult` 1). Rank 1 moves outward further than
  // rank 0, so the rank-1 copy encloses the rank-0 one: the inner (rank-0)
  // copy's vertices read `wMinus` 2 and the outer's read 1. The per-face label
  // ABSTAINS on all 24 faces, because each face's sample lies on the other
  // part's coincident face and only a face of the SAME part is pardoned as a
  // duplicate. Which copy is rank 1 comes from `SelfMoveParts`' vertex-index
  // tie-break (both share their smallest position), queued for a
  // numbering-free fix.
  const manifold::SelfParts parts = manifold::SelfMoveParts(in);
  ASSERT_EQ(parts.count, 2);
  for (size_t v = 0; v < in.NumVert(); ++v)
    EXPECT_EQ(sides.wMinus[v], parts.rank[v] == 0 ? 2 : 1)
        << "vertex " << v << " rank " << parts.rank[v];
  for (size_t t = 0; t < in.NumTri(); ++t) {
    EXPECT_EQ(mult[t], 1) << "face " << t << ": two parts are not a stack";
    EXPECT_EQ(faceW[t], manifold::kFaceLabelAbstain) << "face " << t;
  }

  // AND THE SOLID THE OPERATOR ACTUALLY PUBLISHES, through its own partition
  // rather than this test's. Two coincident unit-2 cubes enclose one cube.
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.volume, 8.0);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.components, 1);
}

// *** THE BURIED CONTROL, AND IT IS THE READING THE TWO BARE FIXTURES CANNOT
// TAKE. *** Both of them sit in empty space, where nothing lies above a stack
// face's chart sample - so a count that dropped the overhead events entirely
// would still read 2 and look right. Buried under one more shell the overhead
// events are load bearing, and a wrong count and a right count come apart.
//
// THE ANSWER IS 3, NOT 2, and it is fixed by the input's own integer
// coordinates: `[0,2]^3` doubled, strictly inside `[-2,4]^3`, no shared point
// and no shared plane, so the only exact coincidence in the pose is the stack.
// Ambient 1 plus a doubled sheet is 3 just inside the stack, and 1 just inside
// the outer shell. Reading 2 on a stack face would be the empty-space answer
// surviving where it does not belong.
//
// THE OUTER SHELL IS THE UNSTACKED HALF OF THE SAME ASSERTION: twelve faces in
// no group at all, which cannot reach the new comparison, and they must read
// their own plain 1. That is the preservation check, in the same binary and the
// same pose as the thing being checked.
TEST(MinReproWitness, TheBuriedDoubledStackReadsItsAmbientThree) {
  const Manifold outer = Manifold::Cube(vec3(6.0)).Translate(vec3(-2.0));
  const b3pose::Pose pose = BuriedCopies("buried.two.coincident.cubes", outer,
                                         Manifold::Cube(vec3(2.0)), 2);
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_EQ(in.NumTri(), 36u);
  ASSERT_FALSE(AnyFaceHasARepeatedCorner(in));

  const std::vector<int> rep = CoincidentRepresentatives(in);
  const std::vector<int> mult = MultiplicityOf(rep);
  const manifold::Intersections selfX = manifold::SelfIntersect12(in);
  ASSERT_EQ(selfX.p1q2.size(), 0u);
  const manifold::EdgeWindingSteps edgeStep =
      manifold::WindingStepAlongSourceEdge(in, selfX);
  manifold::Vec<int> faceW;
  manifold::LabelSides(in, selfX, edgeStep.net, &faceW, &edgeStep.edgePairNet,
                       &rep);

  int stacked = 0, lone = 0;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    EXPECT_NE(faceW[t], manifold::kFaceLabelAbstain) << "face " << t;
    if (mult[t] == 2) {
      ++stacked;
      EXPECT_EQ(faceW[t], 3) << "stack face " << t;
    } else {
      ++lone;
      EXPECT_EQ(mult[t], 1) << "face " << t;
      EXPECT_EQ(faceW[t], 1) << "outer face " << t;
    }
  }
  // THE POOLS ARE PINNED SO NEITHER ARM CAN GO VACUOUS. A fixture that stopped
  // containing a stack would otherwise pass this test by asserting nothing.
  EXPECT_EQ(stacked, 24);
  EXPECT_EQ(lone, 12);

  // The published solid is just the outer cube: 6^3.
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.volume, 216.0);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.components, 1);
}

// ---------------------------------------------------------------------------
// THE SHARED FLAT-STAR VERTEX. `cru-claude-next-witness`, 2026-08-25.
//
// A SECOND CLASS, REACHED BY THE SAME EXACT QUESTION. At `181f955d` the
// fewest-crossing failing pose is `retess.pierce.r4.d40` - 384 faces, FOUR
// crossings - and it raises `kEdgeWalkArrives`, not `kCoincidentSheet`. Its
// nearest resolving neighbour is `retess.pierce.r4.d0`, the SAME 384 faces and
// the same solid with ZERO crossings, differing only in the tiling of one flat
// face.
//
// WHAT THE DISSECTION FOUND AT THAT WITNESS. `A = [0,2]^3` and `B = [1,3]^3`.
// A's top face is the plane `z = 2` at every rung of that arm - the generator
// moves its interior vertex in `y` only - and B's wall `y = 1` cuts that face
// along the line `{y = 1, z = 2}`, across which the winding just inside A goes
// 1 -> 2. A's star edge from the moved vertex to `(1.5, 1.5, 2)` is
// axis-parallel in `y` and meets that line at exactly `(1.5, 1, 2)`, which is
// a source VERTEX of B with a flat star - and NO CROSSING ROW NAMES THAT EDGE.
// The label then propagates across a real transition without stepping, and
// `wMinus` reads 2 at A's moved vertex where the parts' own box coordinates
// give 1. It is NOT a precision question: at `retess.pierce.r4.d5` the same
// vertex is 0.03125 outside B, macroscopically, and still reads 2.
//
// AND THE REDUCTION CHANGED CHARACTER, WHICH IS SAID RATHER THAN SMOOTHED
// OVER. Reducing that arm below `r = 4` is impossible by its own arithmetic -
// at `r = 2` with an offset that is a multiple of the step, the pierce point
// is never interior to the partner's wall - so the smaller shapes below are a
// REBUILD, not a subset. They fail the SAME assertion at the SAME site, and
// they fail at the rung the 384-face arm RESOLVES: two flat-star vertices
// COINCIDING exactly. The pierce rung of the rebuild resolves. So this pins a
// neighbouring configuration of one class, not the witness rung itself, and a
// repair graded only here has not been graded at `retess.pierce.*`.
//
// TWELVE TRIANGLES IS THE COUNTING FLOOR. A flat star needs three coplanar
// faces at the vertex; their union is one triangle, whose three boundary edges
// each need a partner, so a closed solid carrying one needs SIX. Two parts
// must each carry one - `TheUnfannedPartnerResolves` below is the arm that
// measures that second star is required - so twelve is the least this
// configuration can be expressed in.
// ---------------------------------------------------------------------------

namespace {

/// A tetrahedron `(p0,p1,p2,apex)` whose `(p0,p1,p2)` face is fanned from the
/// interior point `c`, so `c` carries a FLAT STAR of THREE coplanar triangles.
/// Six triangles. `apex` lies on the negative side of `(p0,p1,p2)`, whose
/// winding then faces outward - the same `(u,v,a)` right-handed convention
/// `ExactGridCube` states.
Manifold TetFannedFace(vec3 p0, vec3 p1, vec3 p2, vec3 apex, vec3 c) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const auto put = [&](vec3 p) {
    const uint64_t id = m.vertProperties.size() / 3;
    m.vertProperties.push_back(p.x);
    m.vertProperties.push_back(p.y);
    m.vertProperties.push_back(p.z);
    return id;
  };
  const uint64_t a = put(p0), b = put(p1), d = put(p2), q = put(apex),
                 f = put(c);
  m.triVerts.insert(m.triVerts.end(), {f, a, b});
  m.triVerts.insert(m.triVerts.end(), {f, b, d});
  m.triVerts.insert(m.triVerts.end(), {f, d, a});
  m.triVerts.insert(m.triVerts.end(), {a, q, b});
  m.triVerts.insert(m.triVerts.end(), {a, d, q});
  m.triVerts.insert(m.triVerts.end(), {b, q, d});
  return Manifold(m);
}

/// The plain tetrahedron on the same four points - no interior vertex on any
/// face. Four triangles.
Manifold TetPlain(vec3 p0, vec3 p1, vec3 p2, vec3 apex) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const auto put = [&](vec3 p) {
    const uint64_t id = m.vertProperties.size() / 3;
    m.vertProperties.push_back(p.x);
    m.vertProperties.push_back(p.y);
    m.vertProperties.push_back(p.z);
    return id;
  };
  const uint64_t a = put(p0), b = put(p1), d = put(p2), q = put(apex);
  m.triVerts.insert(m.triVerts.end(), {a, b, d});
  m.triVerts.insert(m.triVerts.end(), {a, q, b});
  m.triVerts.insert(m.triVerts.end(), {a, d, q});
  m.triVerts.insert(m.triVerts.end(), {b, q, d});
  return Manifold(m);
}

/// PART A, FIXED ACROSS EVERY ARM BELOW. Its `z = 0` face is the triangle
/// `(0,0,0) (4,0,0) (0,4,0)`, fanned from `(1,1,0)`, which is interior to it
/// (`x > 0`, `y > 0`, `x + y = 2 < 4`). The apex is below, so that face's
/// outward normal is `+z`. Every coordinate is a small integer.
Manifold SharedStarPartA() {
  return TetFannedFace(vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0),
                       vec3(0, 0, -4), vec3(1, 1, 0));
}

/// PART B, whose `y = 1` face is the triangle
/// `(0.5,1,-2) (4.5,1,-2) (0.5,1,2)` fanned from `c`. The plane `y = 1` is
/// PERPENDICULAR to A's `z = 0`, and the two meet along `{y = 1, z = 0}`,
/// which crosses A's face. B's apex `(1.5,5,0.5)` puts B on the `y > 1` side.
///
/// NO PLANE OF B COINCIDES WITH A PLANE OF A and no vertex of either lies on a
/// face of the other, by the parts' own integer and dyadic coordinates - A's
/// four planes are `z = 0`, `x = 0`, `y = 0` and `x + y - z = 4`, and B's four
/// vertices give `3.5`, `7.5`, `-0.5` and `6` on the last of those. So the
/// ONLY exact incidence anywhere in the pose is the one each arm sets up.
Manifold SharedStarPartB(vec3 c) {
  return TetFannedFace(vec3(0.5, 1, -2), vec3(4.5, 1, -2), vec3(0.5, 1, 2),
                       vec3(1.5, 5, 0.5), c);
}

b3pose::Pose SharedStarPose(const std::string& name, const Manifold& b) {
  return b3pose::Pose{name, {{SharedStarPartA(), false}, {b, false}}};
}

/// How many faces incident to the position `p` have their plane normal
/// PARALLEL to `n`? At a flat star of `k` coplanar faces this is `k`.
///
/// It is asked per DIRECTION rather than over the whole star deliberately: the
/// configuration below puts TWO flat stars at one position in PERPENDICULAR
/// planes, so "every face at `p` is coplanar" is false there by construction
/// and would have made the arm vacuous in the wrong direction. Exact cross
/// products on the input's own coordinates - no tolerance, no band.
int FlatFanCountAt(const Impl& in, vec3 p, vec3 n) {
  int count = 0;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    bool at = false;
    for (const int i : {0, 1, 2})
      if (in.vertPos_[in.halfedge_.Start(3 * t + i)] == p) at = true;
    if (!at) continue;
    const vec3 c0 = in.vertPos_[in.halfedge_.Start(3 * t)];
    const vec3 c = la::cross(in.vertPos_[in.halfedge_.Start(3 * t + 1)] - c0,
                             in.vertPos_[in.halfedge_.Start(3 * t + 2)] - c0);
    if (la::cross(c, n) == vec3(0.0)) ++count;
  }
  return count;
}

}  // namespace

// *** PINS THE CURRENT WRONG STATE, WITH ITS RE-PIN INSTRUCTION. *** The
// `MeetsTheBar` arm is EXPECTED to flip when the walk stops being handed a
// label that disagrees with its own steps at a shared flat-star vertex. When
// it does, change `EXPECT_FALSE` to `EXPECT_TRUE`, add the truth volume
// `19.295212...` beside it, and LEAVE THE STRUCTURAL ARMS ALONE - the face
// count, the crossing count and the two flat stars are properties of the
// input and do not move.
TEST(MinReproWitness, TheSmallestSharedFlatStarIsTwelveTriangles) {
  const b3pose::Pose pose =
      SharedStarPose("shared.flat.star", SharedStarPartB(vec3(1, 1, 0)));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 12u);
  // BOTH stars are asserted, and in their own planes: A's three faces lie in
  // `z = 0` and B's three lie in `y = 1`, at ONE position.
  EXPECT_EQ(FlatFanCountAt(in, vec3(1, 1, 0), vec3(0, 0, 1)), 3);
  EXPECT_EQ(FlatFanCountAt(in, vec3(1, 1, 0), vec3(0, 1, 0)), 3);
  // *** RE-PINNED TO THE RESOLVING STATE by `cru-claude-landmove`,
  // 2026-10-24 (owner-approved landing bookkeeping). *** Under the per-part
  // move this pose resolves at its exact truth, so the pin flips as its own
  // instruction says. The paragraphs above are the history of the failure.
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE CONTROL, AND IT IS A TWIN: the same two solids, B's fanned face fanned
// from a DIFFERENT interior point of the same triangle, so A's flat-star
// vertex still lies exactly on B's face and B's star no longer sits on it.
// One feature removed - the coincidence of the two stars - and it resolves at
// its exact truth. That is what makes the arm above a statement about the
// SHARED vertex rather than about a tetrahedron pair.
TEST(MinReproWitness, MovingTheSharedVertexOffTheOtherStarResolves) {
  const b3pose::Pose pose = SharedStarPose("shared.flat.star.slid",
                                           SharedStarPartB(vec3(1.5, 1, -0.5)));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 12u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE SECOND CONTROL, and it is what makes "two stars" the statement rather
// than "one star lying on a sheet". B is the PLAIN tetrahedron on the same
// four points, so its `y = 1` face has no interior vertex at all while A's
// flat-star vertex still lies exactly in that face. Ten triangles, and it
// resolves at its exact truth.
TEST(MinReproWitness, TheUnfannedPartnerResolves) {
  const b3pose::Pose pose =
      b3pose::Pose{"shared.flat.star.plain",
                   {{SharedStarPartA(), false},
                    {TetPlain(vec3(0.5, 1, -2), vec3(4.5, 1, -2),
                              vec3(0.5, 1, 2), vec3(1.5, 5, 0.5)),
                     false}}};
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 10u);
  // A's star is still there and still lies exactly in B's face; B has none.
  EXPECT_EQ(FlatFanCountAt(in, vec3(1, 1, 0), vec3(0, 0, 1)), 3);
  EXPECT_EQ(FlatFanCountAt(in, vec3(1, 1, 0), vec3(0, 1, 0)), 0);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE LADDER AS A READOUT, env-gated so it costs nothing by default.
TEST(MinRepro, TheSharedFlatStarLadder) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  const std::vector<b3pose::Pose> rungs = {
      SharedStarPose("shared.flat.star", SharedStarPartB(vec3(1, 1, 0))),
      SharedStarPose("shared.star.slid", SharedStarPartB(vec3(1.5, 1, -0.5))),
      b3pose::Pose{"shared.star.plain",
                   {{SharedStarPartA(), false},
                    {TetPlain(vec3(0.5, 1, -2), vec3(4.5, 1, -2),
                              vec3(0.5, 1, 2), vec3(1.5, 5, 0.5)),
                     false}}},
  };
  for (const b3pose::Pose& pose : rungs) {
    const Impl in = b3pose::PoseInput(pose);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf(
        "MINREPRO STAR %-20s faces=%-3zu crossings=%-3zu bar=%d vol=%g "
        "truth=%g sym=%g at='%s'\n",
        pose.name.c_str(), in.NumTri(), Crossings(in), MeetsTheBar(rec) ? 1 : 0,
        rec.volume, rec.truthVolume, rec.symmetricDifference,
        rec.raisedAt.c_str());
  }
}

// ---------------------------------------------------------------------------
// *** THE MIXED-FACING STACK - `cru-fable-signedstack`, 2026-08-25. A NEW
// CLASS, NOT THE SAME-FACING ONE THE CHAIN CLOSED. *** A coincident locus that
// holds BOTH facings: outward copies and reversed copies of one shell on
// exactly the same corners. The signed-stack design doc
// (`.claude/lane-reports/SIGNED-STACK-DESIGN.md`) carries the derivation;
// these rungs carry what the operator DOES, measured at `181f955d`.
//
// FOUR STRUCTURAL FACTS, each asserted below rather than narrated:
//
// (1) THE PARTITION CANNOT SEE IT. `CoincidentSheetGroups`' key is three
//     positions IN ONE CYCLIC ORDER, so a reversed copy lands in a DIFFERENT
//     group: the mixed pair partitions as eight singletons and the stack
//     machinery (`m < 2` gate, `ownDuplicate`, `Include(w - m, w)`) never
//     engages.
// (2) THE CROSSING KERNEL CAN. `CoplanarContactAdmission`'s facing scope
//     (2.7) ADMITS the anti-parallel contact - "the two sheets displace INTO
//     each other and both die" - so the mixed pair carries in-plane rows
//     (24 of them) where the same-facing pair carries ZERO. The mixed class
//     is not the zero-crossing class.
// (3) THE COPLANAR FUSE OWNS THE LOCUS TODAY, COMPLETELY. Every face with a
//     covered anti-parallel partner fuses and is dropped whole. On a 2+1
//     stack all THREE copies fuse - each outward copy is covered by the
//     reversed one, the reversed one by either outward. "Both die" is the
//     net-zero special case of the signed law `Include(w - net, w)`; the
//     drop-everything answer is right exactly when both sides of the locus
//     are in the solid or neither is, and wrong exactly when ONE side is -
//     which is when a survivor is owed.
// (4) THE PER-FACE PRODUCER IS ALIGNMENT-SPLIT AT A MIXED LOCUS, the same
//     defect shape the own-duplicate repair removed for same-facing, one
//     facing away: an AXIS-ALIGNED member ABSTAINS (the reversed partner is
//     not `ownDuplicate` and the rounded dot cancels exactly) while a TILTED
//     member PUBLISHES truth-plus-o (the depth-tie contract counts up-facing
//     events at the sample depth and never down-facing ones, so each
//     reversed sheet at the sample is miscounted by one). Measured: all 24
//     faces of the cube pair ABSTAIN, all 8 faces of the tet pair publish 1
//     where the truth is 0.
//
// WHAT THE OPERATOR DOES TODAY, in one table (Release and DEBUG+ASSERT
// agree; `raised` is the DEBUG+ASSERT first-raise):
//
//     mixed.pair.tets       8 tri  24 cross  EMPTY, correct, then FAILS
//                           kOutputNotEmpty - wrong vertex labels (1 at half
//                           the vertices, truth 0) make a correct empty read
//                           as annihilation
//     mixed.pair.cubes     24 tri  72 cross  same, via ABSTAIN instead
//     mixed.triple.tets    12 tri  48 cross  EMPTY, WRONG (truth = one tet),
//                           same site catches it for the right reason
//     mixed.triple.cubes   36 tri 144 cross  same
//     buried pair/triple   RESOLVES at exact ambient truth 216 - the fuse's
//                           drop-everything IS the signed law's answer there
//     mixed.pair.rot        8 tri  12 cross  fails kFacePairSegmentParity -
//                           the failure SITE moves under a rotation alone
//     mixed.pair.nudged     8 tri   4 cross  resolves, sym exactly 0
//
// THE TWO-TRIANGLE PANCAKE IS NOT AN ADMISSIBLE INPUT - two faces glued along
// all three edges are rejected at `Manifold` construction (status 2, empty) -
// so EIGHT triangles is the floor for the class by counting: a closed
// triangulated shell needs four triangles and a mixed locus needs two closed
// shells of opposite facing.
// ---------------------------------------------------------------------------

namespace {

/// `same` outward copies of one shell plus `reversed` inward copies, all
/// exactly coincident. The inward copies are the mixed half of the stack.
b3pose::Pose MixedStack(const std::string& name, const Manifold& shape,
                        int same, int reversed) {
  b3pose::Pose p;
  p.name = name;
  for (int i = 0; i < same; ++i) p.parts.push_back({shape, false});
  for (int i = 0; i < reversed; ++i) p.parts.push_back({shape, true});
  return p;
}

/// The same stack BURIED strictly inside `outer` - no shared point, no shared
/// plane. Ambient winding inside `outer` is 1, so just inside the stack the
/// truth is `1 + same - reversed`.
b3pose::Pose BuriedMixedStack(const std::string& name, const Manifold& outer,
                              const Manifold& shape, int same, int reversed) {
  b3pose::Pose p = MixedStack(name, shape, same, reversed);
  p.parts.insert(p.parts.begin(), {outer, false});
  return p;
}

}  // namespace

// *** PINS THE CURRENT WRONG STATE, WITH ITS RE-PIN INSTRUCTION. *** The
// cancelling mixed pair: one outward tetrahedron plus one reversed copy,
// exactly coincident. The winding is `1 - 1 = 0` everywhere, so the truth is
// EMPTY - and the parts oracle is honest here (`A - A` is the right formula
// for one outward and one inward shell), which is why `MeetsTheBar` may be
// read on this pose where the triple below must not.
//
// THE OPERATOR BUILDS THAT EMPTY ANSWER TODAY - the fuse drops both shells -
// AND THEN FAILS ITS OWN RECEIPT: `kOutputNotEmpty`'s scope test
// `anyVertexHasMaterialInside` reads the per-vertex labels, and at a mixed
// locus those labels are wrong (half the vertices read 1 where the truth is 0
// everywhere - the anchor ray count has the same at-depth facing blindness as
// the per-face producer). A correct solid, failed by its receipt.
//
// WHEN THE SIGNED-STACK LAW LANDS: flip `EXPECT_FALSE` to `EXPECT_TRUE`, and
// the volume arm is already written - an empty output has volume 0.
TEST(MinReproWitness, TheSmallestMixedFacingStackIsEightTriangles) {
  const b3pose::Pose pose =
      MixedStack("mixed.pair.tets", Manifold::Tetrahedron(), 1, 1);
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_FALSE(AnyFaceHasARepeatedCorner(in));
  // THE INPUT'S OWN NUMBERS. Eight triangles is the counting floor (the
  // two-triangle pancake is rejected at construction - see the section
  // comment). The class is VISIBLE to the crossing kernel - 24 in-plane rows
  // via the anti-parallel admission - where the same-facing pair carries 0.
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_GT(Crossings(in), 0u);
  // FACT (1): the facing-blind partition sees NOTHING here - every face is a
  // singleton, so nothing keyed on `multiplicity >= 2` can engage.
  const std::vector<int> mult = MultiplicityOf(CoincidentRepresentatives(in));
  for (size_t t = 0; t < in.NumTri(); ++t)
    EXPECT_EQ(mult[t], 1) << "face " << t;
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_FALSE(MeetsTheBar(rec))
      << "the cancelling mixed pair now meets the bar - the signed-stack law "
         "landed; flip this to EXPECT_TRUE and keep the volume arm";
  if (MeetsTheBar(rec)) EXPECT_EQ(rec.volume, 0.0);
}

// *** PINS THE CURRENT WRONG STATE, WITH ITS RE-PIN INSTRUCTION. *** The
// survivor-owing mixed stack: TWO outward copies plus one reversed, net one.
// The winding inside is `2 - 1 = 1`, so the truth is ONE TETRAHEDRON, volume
// 8/3 - one copy of the empty-side facing must survive.
//
// TWELVE TRIANGLES IS THE FLOOR FOR THIS SUB-CLASS BY COUNTING: a survivor is
// owed only where exactly one side of the locus is in the solid, which needs
// `|same - reversed| >= 1` with both facings present, so at least three faces
// on one locus - and a closed shell contributes one face per locus.
//
// WHAT HAPPENS TODAY: the fuse's "both die" fires three ways (each outward
// copy is covered by the reversed one, the reversed by either outward), every
// copy is dropped, and the output is EMPTY where the truth is one tetrahedron
// - a wrong empty, caught by `kOutputNotEmpty` because the (also wrong)
// vertex labels read 2. The whole pipeline runs clean to the publish point:
// in DEBUG+ASSERT the FIRST raise is `kOutputNotEmpty`, nothing earlier.
//
// THE PARTS ORACLE MUST NOT BE READ ON THIS POSE: `TruthSolid`'s
// outward-union-minus-inward-union formula collapses the doubled outward
// copy (union is idempotent), so it says empty where the true `{w >= 1}` is
// the tetrahedron. `rec.wrong` and `rec.symmetricDifference` grade against
// that wrong truth; only `rec.resolved` and `rec.volume` are read here.
//
// WHEN THE SIGNED-STACK LAW LANDS: flip to EXPECT_TRUE, and the volume arm
// pins the surviving copy at 8/3.
TEST(MinReproWitness, TheMixedTripleNeedsASurvivorAndGetsNone) {
  const b3pose::Pose pose =
      MixedStack("mixed.triple.tets", Manifold::Tetrahedron(), 2, 1);
  const Impl in = b3pose::PoseInput(pose);
  ASSERT_FALSE(AnyFaceHasARepeatedCorner(in));
  EXPECT_EQ(in.NumTri(), 12u);
  EXPECT_GT(Crossings(in), 0u);
  // The partition sees exactly the same-facing HALF of the locus: the two
  // outward copies group (multiplicity 2, eight faces), the reversed copy is
  // a singleton (four faces). A mixed locus is one locus and the partition
  // reports two.
  const std::vector<int> mult = MultiplicityOf(CoincidentRepresentatives(in));
  int paired = 0, lone = 0;
  for (size_t t = 0; t < in.NumTri(); ++t) (mult[t] == 2 ? paired : lone) += 1;
  EXPECT_EQ(paired, 8);
  EXPECT_EQ(lone, 4);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_FALSE(rec.resolved)
      << "the survivor-owing mixed triple now answers - the signed-stack law "
         "landed; flip this to EXPECT_TRUE and keep the volume arm";
  if (rec.resolved) EXPECT_EQ(rec.volume, 8.0 / 3.0);
}

// *** THE EXECUTED PAPER WITNESS, AND IT REFUTES ITS OWN PAPER PREDICTION.
// *** The record (top-down coincidence derivation, Gap 4) predicted that on a
// mixed stack nested strictly inside a larger solid "the unsigned count keeps
// a sheet strictly inside the solid". EXECUTED, BOTH burials RESOLVE AT THEIR
// EXACT AMBIENT TRUTH: the unsigned count never reaches the case, because the
// coplanar fuse - the mechanism the paper pricing skipped - drops the whole
// locus first, and dropping whole IS the signed law's answer wherever both
// sides of the locus are in material (buried pair: 1|1; buried triple: 2|1).
//
// THESE TWO POSES ARE THE GUARD ON ANY SIGNED-STACK BUILD: a law that makes
// the bare triple keep its survivor must NOT make the buried ones keep one -
// they must stay at 216 exactly. The parts oracle is wrong on both (the same
// union collapse as above, and the inward copy is not strictly inside the
// FIRST outward part, which is `TruthSolid`'s own stated precondition), so
// the grading is manual: resolved, exact volume, and manifoldness of the
// PUBLISHED surface.
TEST(MinReproWitness, TheBuriedMixedStackResolvesAtItsAmbientTruth) {
  const Manifold outer = Manifold::Cube(vec3(6.0)).Translate(vec3(-3.0));
  for (const auto& [name, same] :
       {std::pair<const char*, int>{"buried.mixed.pair.tets", 1},
        std::pair<const char*, int>{"buried.mixed.triple.tets", 2}}) {
    const b3pose::Pose pose =
        BuriedMixedStack(name, outer, Manifold::Tetrahedron(), same, 1);
    Impl published;
    const b3pose::PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
    EXPECT_TRUE(rec.resolved) << name;
    EXPECT_EQ(rec.volume, 216.0) << name;
    EXPECT_TRUE(published.IsManifold()) << name;
    EXPECT_TRUE(published.Is2Manifold()) << name;
  }
}

// ANTI-VACUITY, THE ONE THAT NAMES THE VARIABLE: the same mixed pair with the
// COINCIDENCE removed - the reversed copy nudged `2^-8` along `x` - resolves
// at symmetric difference exactly 0. The truth is the thin lens `A - B`, and
// the parts oracle computes exactly that, so the bar is honest here.
TEST(MinReproWitness, RemovingTheCoincidenceFromTheMixedPairResolves) {
  const Manifold tet = Manifold::Tetrahedron();
  b3pose::Pose pose = MixedStack("mixed.pair.nudged", tet, 1, 0);
  pose.parts.push_back({tet.Translate(vec3(kNudge, 0.0, 0.0)), true});
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_GT(Crossings(in), 0u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// *** PINS THE CURRENT WRONG STATE, WITH ITS RE-PIN INSTRUCTION. *** The
// SAME mixed pair under one arbitrary rotation of both copies - still exactly
// coincident, still truth-empty - and the operator fails at a DIFFERENT SITE:
// `kFacePairSegmentParity`, mid-pipeline, where the unrotated pair runs clean
// to the publish point and fails only `kOutputNotEmpty`. The in-plane row
// count is frame-dependent too (12 here, 24 unrotated), so the fuse's
// coverage does not complete and odd face-pair segments are left. The failure
// SITE moving under a rotation alone is the alignment split of fact (4)
// reaching the verdict.
//
// WHEN THE SIGNED-STACK LAW LANDS both frames must resolve empty; flip to
// EXPECT_TRUE with the volume arm at 0.
TEST(MinReproWitness, TheMixedPairFailsDifferentlyUnderARotation) {
  const Manifold t = Manifold::Tetrahedron().Rotate(11, 13, 17);
  const b3pose::Pose pose = MixedStack("mixed.pair.rot", t, 1, 1);
  EXPECT_EQ(b3pose::PoseInput(pose).NumTri(), 8u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_FALSE(MeetsTheBar(rec))
      << "the rotated mixed pair now meets the bar - the signed-stack law "
         "landed; flip this to EXPECT_TRUE and keep the volume arm";
  if (MeetsTheBar(rec)) EXPECT_EQ(rec.volume, 0.0);
}

// THE WHOLE MIXED LADDER PRINTED, per-face labels and per-vertex windings
// included. Env-gated because it is a readout, not a claim. Read `vol` with
// its build (8.82): on a failing row it is 0 in DEBUG+ASSERT, where the
// harness catches the raise. `statedTruth` is THIS FILE's derivation of the
// true `{w >= 1}` volume; `oracleTruth` is `TruthSolid`'s, which is WRONG on
// every pose here whose outward copies are doubled or whose inward copy
// leaves the first outward part - the union collapse named at the rungs.
TEST(MinRepro, TheMixedFacingStackReadout) {
  if (getenv("B3_MIXEDSTACK") == nullptr) GTEST_SKIP();
  const auto report = [](const b3pose::Pose& pose, double statedTruth) {
    const Impl in = b3pose::PoseInput(pose);
    const manifold::Intersections selfX = manifold::SelfIntersect12(in);
    const manifold::EdgeWindingSteps edgeStep =
        manifold::WindingStepAlongSourceEdge(in, selfX);
    manifold::Vec<int> faceW;
    const std::vector<int> rep = CoincidentRepresentatives(in);
    const manifold::TwoSidedWinding sides = manifold::LabelSides(
        in, selfX, edgeStep.net, &faceW, &edgeStep.edgePairNet, &rep);
    Impl published;
    const b3pose::PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
    printf(
        "MIXEDSTACK POSE %-24s tri=%zu cross=%zu res=%d raised=%s vol=%.10g "
        "statedTruth=%.10g oracleTruth=%.10g sym=%.6g outTri=%zu genus=%d "
        "comp=%d man=%d man2=%d\n",
        pose.name.c_str(), in.NumTri(), selfX.p1q2.size(), rec.resolved ? 1 : 0,
        rec.Raised() ? rec.raisedAt.c_str() : "-", rec.volume, statedTruth,
        rec.truthVolume, rec.symmetricDifference, published.NumTri(), rec.genus,
        rec.components, published.IsManifold() ? 1 : 0,
        published.Is2Manifold() ? 1 : 0);
    for (size_t t = 0; t < in.NumTri(); ++t) {
      const bool abstain = faceW[t] == manifold::kFaceLabelAbstain;
      printf("MIXEDSTACK FACE %-24s t=%2zu rep=%2d faceW=%s\n",
             pose.name.c_str(), t, rep[t],
             abstain ? "ABSTAIN" : std::to_string(faceW[t]).c_str());
    }
    printf("MIXEDSTACK VERTW %-24s", pose.name.c_str());
    for (size_t v = 0; v < sides.wMinus.size(); ++v)
      printf(" %d", sides.wMinus[v]);
    printf("\n");
  };
  const Manifold tet = Manifold::Tetrahedron();
  const Manifold cube = Manifold::Cube(vec3(2.0));
  const Manifold outerT = Manifold::Cube(vec3(6.0)).Translate(vec3(-3.0));
  const Manifold outerC = Manifold::Cube(vec3(6.0)).Translate(vec3(-2.0));
  report(MixedStack("mixed.pair.tets", tet, 1, 1), 0.0);
  report(MixedStack("mixed.pair.cubes", cube, 1, 1), 0.0);
  report(MixedStack("mixed.triple.tets", tet, 2, 1), 8.0 / 3.0);
  report(MixedStack("mixed.triple.cubes", cube, 2, 1), 8.0);
  report(BuriedMixedStack("buried.mixed.pair.tets", outerT, tet, 1, 1), 216.0);
  report(BuriedMixedStack("buried.mixed.triple.tets", outerT, tet, 2, 1),
         216.0);
  report(BuriedMixedStack("buried.mixed.pair.cubes", outerC, cube, 1, 1),
         216.0);
  report(BuriedMixedStack("buried.mixed.triple.cubes", outerC, cube, 2, 1),
         216.0);
  // The anti-vacuity control: the same mixed pair with the coincidence
  // removed, one part nudged 2^-8 along x.
  b3pose::Pose nudged = MixedStack("mixed.pair.nudged", tet, 1, 0);
  nudged.parts.push_back({tet.Translate(vec3(kNudge, 0.0, 0.0)), true});
  report(nudged, 0.0);
  // Frame independence of whatever the pair does.
  report(MixedStack("mixed.pair.rot", tet.Rotate(11, 13, 17), 1, 1), 0.0);
  // THE TWO-TRIANGLE PANCAKE: one closed complex carrying one mixed locus,
  // net 0. If this is an admissible input it is the true floor of the class.
  {
    manifold::MeshGL64 m;
    m.numProp = 3;
    for (const vec3& p : {vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0)})
      for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
    for (const uint64_t i : {0, 1, 2, 0, 2, 1}) m.triVerts.push_back(i);
    const Manifold pancake(m);
    printf("MIXEDSTACK PANCAKE status=%d empty=%d tri=%zu vol=%.10g\n",
           static_cast<int>(pancake.Status()), pancake.IsEmpty() ? 1 : 0,
           static_cast<size_t>(pancake.NumTri()), pancake.Volume());
    if (!pancake.IsEmpty()) {
      b3pose::Pose p;
      p.name = "mixed.pancake";
      p.input = pancake;
      report(p, 0.0);
    }
  }
}

// SCRATCH DISSECTION PROBE - `cru-fable-fewfaces`, 2026-08-25. Replays the
// driver's source-edge walk (the `kEdgeWalkArrives` reconciliation in
// `RemoveOverlaps3D`) OUTSIDE the operator so the failing edges can be printed
// with their items instead of dying at the first raise. Prints ONE block per
// NON-ARRIVING edge and nothing for edges that arrive.
//
// *** THE LIST OF SIMPLIFICATIONS BELOW USED TO SAY "TWO" AND IT WAS SIX.
// `cru-claude-stepfive`, 2026-09-07. *** The three missing ones were all in the
// `LabelSides` call itself, and the first of them changes the LABELS this
// probe prints - which is what a reader compares against the operator:
//
//   * `faceWMinus` was passed as `nullptr`, and `LabelSides` step 5 is gated on
//     `faceWMinus != nullptr && !faceWMinus->empty()`. So step 5 - which
//     OVERWRITES the step-3 spanning-tree integral at every source vertex
//     cornering an uncut face - DID NOT RUN AT ALL, and these were not the
//     operator's labels. It is passed now.
//
//     *** AND THE OLD SPELLING PRINTS A FAILING EDGE THE OPERATOR DOES NOT
//     HAVE. *** Measured in one binary with the pointer switched by an env
//     gate, DEBUG+ASSERT. On `dyadic.42` the shared corner `v2 = (0,2,0)`
//     reads `wMinus = 1` with step 5 and `0` without it, and the replay's own
//     verdict moves: `failing=6` with step 5, **`failing=7`** without, the
//     extra one being `he11 (0,2,0)->(2,2,0)`, which reports
//     `arrived=-1 expected=0` on labels the operator never built and ARRIVES on
//     the ones it did. On `cop.stair.zm` the count is 2 either way and two
//     edges still print different numbers - `v24 = (6,0,-2)` reads 1 against 0.
//     `retess.pierce.r4.d40`, the pose this probe was written for, is
//     character-identical under both spellings, so the pose that motivated the
//     fix is NOT the pose that demonstrates it.
//   * `coincidentRep` is passed as `nullptr`, so `ownDuplicate` is constantly
//     false at all three of `LabelSides`' blinding sites.
//   (A seventh parameter, `sameFacingCover`, is since deleted.)
//
// `CoincidentSheetGroups` is defined in an anonymous namespace in
// `boolean_result.cpp`, so the operator's own partition is not passed here.
//
// The two that were named are still true and are still exact for the poses this
// probe is for: `stackM` is taken as 1 (the pose has no exact-coincidence group
// at all) and `OrderCoincidentSheets` is skipped (gated on a stack existing).
std::vector<b3pose::Pose> FewFacesRungs();

TEST(MinRepro, FewFacesWalkReplay) {
  const char* want = getenv("B3_FEWFACES_POSE");
  if (want == nullptr) GTEST_SKIP();
  std::vector<std::pair<std::string, std::vector<b3pose::Pose>>> fams =
      AllFamilies();
  fams.push_back({"fewfaces", FewFacesRungs()});
  for (const auto& fam : fams)
    for (const b3pose::Pose& pose : fam.second) {
      if (pose.name != want) continue;
      const Impl in = b3pose::PoseInput(pose);
      const manifold::Intersections selfX = manifold::SelfIntersect12(in);
      const manifold::EdgeWindingSteps step =
          manifold::WindingStepAlongSourceEdge(in, selfX);
      // `faceWMinus` IS NOT OPTIONAL FOR A REPLAY OF THE DRIVER - see the
      // header. A null pointer here silently skips step 5 and prints labels the
      // operator never had.
      manifold::Vec<int> faceW;
      const manifold::TwoSidedWinding sides = manifold::LabelSides(
          in, selfX, step.net, &faceW, &step.edgePairNet, nullptr);
      const auto forward = [&](int h) {
        return in.halfedge_.IsForward(h) ? h : in.halfedge_.Pair(h);
      };
      std::vector<int> walkEdges;
      struct PV {
        int edge;
        size_t event;
        int view;
      };
      std::vector<PV> pairViews;
      for (const auto& row : selfX.p1q2) walkEdges.push_back(row[0]);
      for (size_t event = 0; event < selfX.edgePair.size(); ++event)
        for (const int view : {0, 1}) {
          const int edge = forward(selfX.edgePair[event].edges[view]);
          walkEdges.push_back(edge);
          pairViews.push_back({edge, event, view});
        }
      std::sort(walkEdges.begin(), walkEdges.end());
      walkEdges.erase(std::unique(walkEdges.begin(), walkEdges.end()),
                      walkEdges.end());
      int failing = 0;
      for (const int edge : walkEdges) {
        struct Item {
          double along;
          bool pair;
          size_t idx;
          int view;
        };
        std::vector<Item> walk;
        for (size_t k = 0; k < selfX.p1q2.size(); ++k)
          if (selfX.p1q2[k][0] == edge)
            walk.push_back({step.eventAlongEdge[k], false, k, -1});
        for (const PV& pv : pairViews)
          if (pv.edge == edge)
            walk.push_back({step.edgePairAlongEdge[pv.event][pv.view], true,
                            pv.event, pv.view});
        std::stable_sort(
            walk.begin(), walk.end(),
            [](const Item& a, const Item& b) { return a.along < b.along; });
        const int sv = in.halfedge_.Start(edge);
        const int ev = in.halfedge_.End(edge);
        int winding = sides.wMinus[sv] - 1;
        for (const Item& it : walk)
          winding -=
              it.pair ? step.edgePairNet[it.idx][it.view] : step.net[it.idx];
        const bool edgeArrived = winding == sides.wMinus[ev] - 1;
        if (edgeArrived && getenv("B3_FEWFACES_ALL") == nullptr) continue;
        if (!edgeArrived) ++failing;
        const vec3 a = in.vertPos_[sv];
        const vec3 b = in.vertPos_[ev];
        printf(
            "FEWFACES EDGE he%d v%d(%g,%g,%g)->v%d(%g,%g,%g) wMinus %d -> %d "
            "seed=%d arrived=%d expected=%d items=%zu\n",
            edge, sv, a[0], a[1], a[2], ev, b[0], b[1], b[2], sides.wMinus[sv],
            sides.wMinus[ev], sides.wMinus[sv] - 1, winding,
            sides.wMinus[ev] - 1, walk.size());
        for (const Item& it : walk) {
          if (it.pair) {
            const auto& e = selfX.edgePair[it.idx];
            printf(
                "  PAIR  event=%zu view=%d otherEdge=he%d pos=(%g,%g,%g) "
                "net=%d atPoint=%d along=%g\n",
                it.idx, it.view, e.edges[1 - it.view], e.pos[0], e.pos[1],
                e.pos[2], step.edgePairNet[it.idx][it.view],
                step.edgePairNet[it.idx][it.view], it.along);
          } else {
            const size_t k = it.idx;
            const vec3 p = selfX.v12[k];
            printf(
                "  ROW   k=%zu face=f%d v12=(%g,%g,%g) x12=%d net=%d "
                "atPoint=%d along=%g rowEdgePair=%d\n",
                k, selfX.p1q2[k][1], p[0], p[1], p[2], selfX.x12[k],
                step.net[k], step.net[k], it.along, step.rowEdgePair[k]);
          }
        }
      }
      printf("FEWFACES REPLAY %s edges=%zu failing=%d\n", pose.name.c_str(),
             walkEdges.size(), failing);
      return;
    }
  FAIL() << "no pose named " << want;
}

// SCRATCH REDUCTION RUNGS - `cru-fable-fewfaces`, 2026-08-25. See the ladder
// test below for what each shape is.
namespace fewfaces {

/// A square pyramid: base quad `[0,2]^2` in `z = 0` wound with normal `-z`
/// (material above), apex `(1,1,1)`. The base is two coplanar triangles
/// sharing the FLAT diagonal `(0,0,0)-(2,2,0)`.
inline Manifold SquarePyramid() {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const vec3 v[5] = {{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}, {1, 1, 1}};
  for (const vec3& c : v) {
    m.vertProperties.push_back(c.x);
    m.vertProperties.push_back(c.y);
    m.vertProperties.push_back(c.z);
  }
  const uint64_t tri[6][3] = {{0, 2, 1}, {0, 3, 2}, {0, 1, 4},
                              {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
  for (const auto& t : tri)
    for (const uint64_t i : t) m.triVerts.push_back(i);
  return Manifold(m);
}

/// The same pyramid reflected through `z = 0`: base normal `+z`, apex below.
inline Manifold FlippedPyramid() {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const vec3 v[5] = {{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}, {1, 1, -1}};
  for (const vec3& c : v) {
    m.vertProperties.push_back(c.x);
    m.vertProperties.push_back(c.y);
    m.vertProperties.push_back(c.z);
  }
  const uint64_t tri[6][3] = {{0, 1, 2}, {0, 2, 3}, {1, 0, 4},
                              {2, 1, 4}, {3, 2, 4}, {0, 3, 4}};
  for (const auto& t : tri)
    for (const uint64_t i : t) m.triVerts.push_back(i);
  return Manifold(m);
}

/// A tetrahedron below `z = 0` whose contact face `(1,-1,0) (-0.5,1,0)
/// (4.5,3,0)` is wound `+z`. Its rim edge `(-0.5,1,0)-(4.5,3,0)` contains the
/// pyramid's diagonal endpoint `(2,2,0)` in its RELATIVE INTERIOR, and none of
/// its rims is collinear with any pyramid rim.
inline Manifold LowerTet() {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const vec3 v[4] = {{1, -1, 0}, {-0.5, 1, 0}, {4.5, 3, 0}, {1.5, 1.5, -1}};
  for (const vec3& c : v) {
    m.vertProperties.push_back(c.x);
    m.vertProperties.push_back(c.y);
    m.vertProperties.push_back(c.z);
  }
  const uint64_t tri[4][3] = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
  for (const auto& t : tri)
    for (const uint64_t i : t) m.triVerts.push_back(i);
  return Manifold(m);
}

/// A tetrahedron above `z = 0` whose contact face `(2,2,0) (3,-1,0) (0,3,0)`
/// is wound `-z`. Its corner `(2,2,0)` lies in the RELATIVE INTERIOR of
/// `LowerTet`'s rim edge, and its edge toward `(3,-1,0)` leaves that corner
/// through the lower tet's contact-face interior - the CREASE-RIM variant of
/// the witness's flat diagonal.
inline Manifold UpperTet() {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const vec3 v[4] = {{2, 2, 0}, {3, -1, 0}, {0, 3, 0}, {1.5, 1, 1}};
  for (const vec3& c : v) {
    m.vertProperties.push_back(c.x);
    m.vertProperties.push_back(c.y);
    m.vertProperties.push_back(c.z);
  }
  const uint64_t tri[4][3] = {{0, 1, 2}, {1, 0, 3}, {2, 1, 3}, {0, 2, 3}};
  for (const auto& t : tri)
    for (const uint64_t i : t) m.triVerts.push_back(i);
  return Manifold(m);
}

inline b3pose::Pose TwoParts(const std::string& name, const Manifold& a,
                             const Manifold& b) {
  b3pose::Pose p;
  p.name = name;
  p.parts.push_back({a, false});
  p.parts.push_back({b, false});
  return p;
}

}  // namespace fewfaces

/// The reduction rungs and their controls, shared by the ladder readout and
/// the walk replay probe.
std::vector<b3pose::Pose> FewFacesRungs() {
  using fewfaces::FlippedPyramid;
  using fewfaces::LowerTet;
  using fewfaces::SquarePyramid;
  using fewfaces::TwoParts;
  using fewfaces::UpperTet;
  return {
      TwoParts("flush.pyramids", SquarePyramid(),
               FlippedPyramid().Translate(vec3(0, 0.25, 0))),
      TwoParts("flush.pyramid.tet", SquarePyramid(), LowerTet()),
      TwoParts("flush.tets", UpperTet(), LowerTet()),
      // Controls. `flush.tets.interior` moves the corner OFF the rim into the
      // partner face's relative interior; `flush.tets.nudged` removes the
      // contact entirely; the two pyramid controls mirror `antidiag.321` and
      // `antidiag.315` at pyramid scale.
      TwoParts("flush.tets.interior", UpperTet().Translate(vec3(0, -0.5, 0)),
               LowerTet()),
      TwoParts("flush.tets.nudged", UpperTet().Translate(vec3(0, 0, 1.0 / 256)),
               LowerTet()),
      TwoParts("flush.pyramids.both", SquarePyramid(),
               FlippedPyramid().Translate(vec3(0.25, 0.25, 0))),
      TwoParts("flush.pyramids.exact", SquarePyramid(), FlippedPyramid()),
  };
}

// THE REDUCTION LADDER for the flush-touch T-junction class, as a readout.
TEST(MinRepro, FewFacesReductionLadder) {
  if (getenv("B3_FEWFACES_LADDER") == nullptr) GTEST_SKIP();
  for (const b3pose::Pose& pose : FewFacesRungs()) {
    const Impl in = b3pose::PoseInput(pose);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf(
        "FEWFACES RUNG %-22s faces=%-3zu crossings=%-3zu bar=%d vol=%.17g "
        "truth=%.17g at='%s'\n",
        pose.name.c_str(), in.NumTri(), Crossings(in), MeetsTheBar(rec) ? 1 : 0,
        rec.volume, rec.truthVolume, rec.raisedAt.c_str());
  }
}

// ============================================================================
// THE FEWEST-FACES FAILING POSE, AND ITS OWN MINIMAL SHAPE -
// `cru-fable-fewfaces`, 2026-08-25, the second witness of the owner's
// dissection method, picked on the OTHER axis from the crossings-first search
// above. `MinRepro.TheFewestFaceFailingPose` is the search; it answers:
//
//     MINREPRO FEWFACES WINNER    antidiag.316 faces=24 crossings=20
//
// `antidiag.316` is `d = (-2, 0, 0.25)` by `AntiDiagonalPoses`' own
// arithmetic: two `Cube(2)`s butted FLUSH at `x = 0` - interiors DISJOINT, a
// zero-measure touch - with the contact patch shifted along ONE in-plane axis.
// Volume and symmetric difference of the republished input are EXACTLY the
// truth; the refusal is purely structural (two shells where the truth is one
// fused component). The one-grid-step neighbours separate the variable:
// `antidiag.315` (zero shift, contact quads exactly coincident) resolves,
// `antidiag.321` (shift in BOTH axes) resolves, and every one-axis shift
// (.316-.320) raises `kEdgeWalkArrives`.
//
// THE DISSECTION, replayed row for row by `MinRepro.FewFacesWalkReplay`
// below: the two failing walks are the two contact-quad DIAGONALS. Each lies
// IN the shared plane, is charged `-1` where it runs onto the flush patch
// (the in-plane entry through the partner's rim), and finds NO exit event -
// it leaves the patch exactly AT its own endpoint, which sits in the RELATIVE
// INTERIOR of the partner's rim edge (a T-junction). The walk arrives
// carrying 1 against an expected `wMinus[end] - 1 = 0`.
//
// THE ONE BIT THAT DIFFERS FROM THE CONTROL: `LabelSides` answers the flush
// convention BOTH WAYS depending on where on the partner the vertex lands. In
// `antidiag.321` the diagonal's far vertex lies in the partner's face
// INTERIOR and reads `wMinus = 2` - the flush partner COUNTED - so the walk's
// identical patch charge reconciles. In the witness the same vertex lies in
// the partner's rim EDGE interior and reads `wMinus = 1` - the partner NOT
// counted - while the walk still charges the patch. One producer, one
// convention question, two answers, and the reconciliation misses by exactly
// one on both diagonals.
//
// THE REDUCTION, measured by `MinRepro.FewFacesReductionLadder`
// (DEBUG+ASSERT column; every refusing rung raises `kEdgeWalkArrives` at the
// same reconciliation site, and every rung COMPLETES in Release):
//
//     flush.pyramids        faces=12 crossings=21  REFUSES  kEdgeWalkArrives
//     flush.pyramid.tet     faces=10 crossings=21  REFUSES  kEdgeWalkArrives
//     flush.tets            faces=8  crossings=12  REFUSES  kEdgeWalkArrives
//     flush.tets.interior   faces=8  crossings=14  resolves vol=truth=3
//     flush.tets.nudged     faces=8  crossings=0   resolves vol=truth=3
//     flush.pyramids.exact  faces=12 crossings=12  resolves vol=truth=8/3
//
// TWO INGREDIENTS DIED ON THE WAY DOWN, measured rather than argued: the
// COLLINEAR overlapping rim pair (gone at `flush.pyramid.tet`, whose tet has
// no rim collinear with anything, and it still refuses) and the FLAT diagonal
// (gone at `flush.tets`, where the arriving edge is a CREASE rim, and it
// still refuses - and `flush.pyramid.tet` fails BOTH kinds at once).
//
// *** MINIMAL: TWO TETRAHEDRA IN FLUSH ZERO-MEASURE CONTACT, 8 TRIANGLES, 12
// CROSSINGS - one corner of the upper tet in the RELATIVE INTERIOR of the
// lower's contact-face rim edge, with an edge of the upper arriving at that
// corner through the lower's face region. *** Every further removal resolves:
// move the corner off the rim into the face interior and it resolves at the
// exact truth; remove the contact and it resolves; remove a shell and a
// single tetrahedron resolves (the committed `one.tet` rung); remove a
// triangle and it is not a closed shell.
//
// KNOWN FAMILY, NEW SUB-CASE. The family - a source vertex lying exactly on
// another part's sheet makes the label and the walk disagree - is the
// recorded open area of 8.858005 (whose price note names exactly this
// population) and the `dyadic.1` edgestep header. What the record did not
// carry: at a ZERO-MEASURE flush touch the label's own convention is
// INTERNALLY split by face-interior against rim-edge-interior, the walk
// always counts the patch, and a transition landing exactly AT a source
// vertex has no row to carry it - so the class needs no material overlap, no
// coincident face pair, no collinear rims and no flat diagonal, and reaches
// the two-shell floor of 8 triangles. This is NOT the coincident-stack
// machinery: the pose has no corner-coincident face pair, so none of the four
// configurations scoped out by the coincidence delivery landing applies.
//
// THE OBSTRUCTION, HANDED BACK MEASURED AND DELIBERATELY UNREPAIRED (this
// lane owns no `src/`): which authority owns the flush-partner convention at
// a vertex in the relative interior of a partner's in-plane rim edge - the
// per-vertex label, or the walk's in-plane charge - is a design question with
// a standing warning attached ([[correcting-producers-keeps-making-it-worse]]
// - three locally-correct producer arms cost 198/464/327 rows). No probe
// patch is held because no repair was derived, only the disagreement.
// ============================================================================

// THE MINIMAL SHAPE PINNED AS REFUSING. If this starts meeting the bar, the
// flush-touch T-junction class closed - re-pin to the resolving state with
// its exact truth (3) and move the ladder's comment, as the cut-stack and
// uncut-stack arms above did before it.
TEST(MinReproWitness, TheFlushTouchTJunctionRefusesAtTheWalk) {
  const std::vector<b3pose::Pose> rungs = FewFacesRungs();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : rungs)
    if (p.name == "flush.tets") pose = &p;
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  // THE INPUT'S OWN NUMBERS. Eight triangles is the two-shell counting floor
  // and twelve crossings is the class's self-intersection scale.
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_EQ(Crossings(in), 12u);
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_FALSE(MeetsTheBar(rec))
      << "the flush-touch T-junction class closed - re-pin this arm to the "
         "resolving state per the comment above";
  // The identity, graded where the raise is readable (DEBUG+ASSERT). The bar
  // arm above grades the refusal in every build (8.817).
  //
  // *** RE-PINNED FROM `kEdgeWalkArrives` TO `kSourceEdgeParity` by
  // `cru-claude-armE`, 2026-08-25, AND THE BAR ARM ABOVE IS DELIBERATELY
  // UNCHANGED. *** The arrival law is now scoped away from a coincident
  // anti-facing contact in `RemoveOverlaps3D`, which is this pose's outer
  // failure, and the refusal that remains is the INNER one. The re-pin is not
  // this screen going vacuous - it is the screen getting sharper:
  //   - `EXPECT_FALSE(MeetsTheBar(rec))` above is untouched and still says the
  //     flush-touch T-junction class is OPEN. That is the pool, and it did not
  //     empty. The comment above still governs: if this pose starts meeting the
  //     bar, re-pin the whole arm to the resolving state at its exact truth 3.
  //   - the eight-triangle and twelve-crossing arms are untouched.
  //   - the anti-vacuity control `MovingTheCornerOffThePartnersRimResolves` is
  //     a separate test and still passes.
  //   - this arm still names ONE assertion, so it still reds if the refusal
  //     moves again.
  // What it records is the finding `cru-claude-fusionsignal` handed back and
  // this lane confirmed with a base-source library in the same tree: the class
  // is TWO independent failures, the outer one sat on top of the inner one, and
  // until now nothing in the tree pinned the inner one at the 8-triangle floor.
  // Under a base-source library, in this same binary, all 30 of these tests
  // pass and this arm reads `kEdgeWalkArrives`.
  if (!rec.raisedAt.empty())
    EXPECT_NE(rec.raisedAt.find("kSourceEdgeParity"), std::string::npos)
        << "the refusal moved to a different assertion: " << rec.raisedAt;
}

// ANTI-VACUITY ONE: the same eight triangles with the corner moved OFF the
// partner's rim into its face INTERIOR resolve at the exact truth. This is
// the one-bit control - the flush patch, the partial overlap and the
// in-plane arriving edge are all still there.
TEST(MinReproWitness, MovingTheCornerOffThePartnersRimResolves) {
  const std::vector<b3pose::Pose> rungs = FewFacesRungs();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : rungs)
    if (p.name == "flush.tets.interior") pose = &p;
  ASSERT_NE(pose, nullptr);
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// ANTI-VACUITY TWO: remove the flush contact (a `2^-8` lift) and the parts
// are disjoint - zero crossings, resolves at the exact truth.
TEST(MinReproWitness, RemovingTheFlushContactResolves) {
  const std::vector<b3pose::Pose> rungs = FewFacesRungs();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : rungs)
    if (p.name == "flush.tets.nudged") pose = &p;
  ASSERT_NE(pose, nullptr);
  const Impl in = b3pose::PoseInput(*pose);
  EXPECT_EQ(Crossings(in), 0u);
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
}

// THE FUSE'S OWN CLASS STILL ANSWERS AT PYRAMID SCALE: exactly coincident
// opposite-facing contact quads (the `antidiag.315` mirror) resolve.
TEST(MinReproWitness, TheExactFlushPyramidsResolve) {
  const std::vector<b3pose::Pose> rungs = FewFacesRungs();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : rungs)
    if (p.name == "flush.pyramids.exact") pose = &p;
  ASSERT_NE(pose, nullptr);
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
}

// A SECOND FINDING, PINNED AS OBSERVED AND DELIBERATELY UNDISSECTED BY THIS
// LANE: the BOTH-AXES shift - whose cube-scale analog `antidiag.321` RESOLVES
// - refuses at pyramid scale, and in DEBUG+ASSERT it raises at the halfedge
// assembly ("Non-manifold edge"), a DIFFERENT character from the walk class
// above. Release completes and republishes the input (measured, all rungs).
// Whoever dissects it: this arm is the liveness pin, not the dissection.
//
// *** THE ASSERTION NAME MOVED EARLIER, AND THE PUBLISHED SOLID DID NOT MOVE
// AT ALL *** (`cru-claude-halfslot`, 2026-08-30). It now raises
// `kFacePairSegmentParity`, which runs BEFORE the assembly, so this is 8.815
// read BACKWARDS and it needed decoding rather than re-pinning blind. What
// happened: `AppendRowDelivery`'s collinear-diagonal election used to let BOTH
// views of one stretch deliver, and TWO spurious ends on one face pair read
// EVEN. Parity was therefore blind here and the imbalance surfaced one stage
// later as a non-manifold edge. With the election antisymmetric the pair reads
// 1 and parity catches it at its own layer. Measured in DEBUG/no-assert, where
// nothing throws: this pose's odd face-pair keys go from NONE to `{3,8}` and
// `{4,7}`, and **all seven rungs of `FewFacesRungs()` publish
// character-identical solids** - same `res`, `vol`, `truth`, `sym`, `genus`
// and `comp`, base and tip. So the geometry did not change; the detector did.
// The pose still refuses and the first clause below is unmoved.
TEST(MinReproWitness, TheBothAxesFlushPyramidsRefuseAtAssembly) {
  const std::vector<b3pose::Pose> rungs = FewFacesRungs();
  const b3pose::Pose* pose = nullptr;
  for (const b3pose::Pose& p : rungs)
    if (p.name == "flush.pyramids.both") pose = &p;
  ASSERT_NE(pose, nullptr);
  const b3pose::PoseRecord rec = b3pose::RunPose(*pose);
  EXPECT_FALSE(MeetsTheBar(rec))
      << "the both-axes flush pyramid pair started answering - this recorded "
         "observation closed; re-pin to the resolving state";
  if (!rec.raisedAt.empty())
    EXPECT_NE(rec.raisedAt.find("kFacePairSegmentParity"), std::string::npos)
        << "the refusal moved to a different assertion: " << rec.raisedAt;
}

// ============================================================================
// THE SIX-TRIANGLE FLOOR - `cru-claude-sixtri`, 2026-08-26.
//
// THE COUNTING ARGUMENT, because it is what says there is nothing below this.
// A closed triangulated surface has `3F = 2E`, so `F` is even. At `F = 4`,
// genus 0 forces `V = 4`, which is combinatorially a tetrahedron - four points
// whose only non-degenerate realisation is convex, so it cannot meet itself.
// **`F = 6` is therefore the floor for a self-intersecting closed triangulated
// surface.** The eight-triangle floors already in this file
// (`TheSmallestUncutStackIsEightTriangles`,
// `TheSmallestMixedFacingStackIsEightTriangles`) are per-class floors for TWO
// separately closed shells and they stand as that; they are not the global
// statement, and this family is two triangles below them.
//
// THE FAMILY IS ONE SHELL, NOT TWO PARTS, WHICH IS WHY IT SETS `Pose::input`.
// Base `(0,0,0) (4,0,0) (0,4,0)`, outer apex fixed at `(0,0,-4)`, faces
// `(0,1,3) (1,2,3) (2,0,3)` (inner cone, apex 3) and `(1,0,4) (2,1,4) (0,2,4)`
// (outer cone, apex 4). The three base rim edges pair BETWEEN the two cones, so
// this is one closed shell: `V - E + F = 5 - 9 + 6 = 2`, genus 0. There is no
// base triangle in it. **Only the inner apex moves.**
//
// THE TRUTH IS COMPUTED, NOT GUESSED, and it is the pose's own parts. The inner
// cone is inward-wound and the outer outward-wound, so the shell's winding is
// `w_A - w_B` for the two CLOSED tetrahedra `A = base + outer laterals` and
// `B = base + inner laterals`: the two shared base triangles carry the same
// orientation in both and cancel exactly, and reversing `B`'s outward laterals
// `(0,3,1) (1,3,2) (2,3,0)` gives this shell's `(0,1,3) (1,2,3) (2,0,3)`
// character for character. Both tetrahedra are convex, so `w_A` and `w_B` are
// in `{0,1}` and `{w >= 1}` is exactly `A \ B`. That is `TruthSolid`'s own
// outward-minus-inward formula with one part each, so the harness computes it
// through the ordinary boolean and this file states no volume of its own.
// ============================================================================

/// The six-triangle bicone with its inner apex at `innerApex`.
///
/// `input` carries the self-intersecting shell because a shell that passes
/// through itself is NOT a concatenation of closed parts, which is the case
/// `Pose::input` documents itself as existing for. `parts` still state the
/// truth: outer tetrahedron outward, inner tetrahedron inward.
b3pose::Pose SixTriangleBicone(const std::string& name, const vec3& innerApex) {
  const vec3 b0(0.0, 0.0, 0.0), b1(4.0, 0.0, 0.0), b2(0.0, 4.0, 0.0);
  const vec3 outerApex(0.0, 0.0, -4.0);
  manifold::MeshGL64 m;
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
  b3pose::Pose p;
  p.name = name;
  p.input = Manifold(m);
  p.parts.push_back({b3pose::Tet(b0, b1, b2, outerApex), false});
  p.parts.push_back({b3pose::Tet(b0, b1, b2, innerApex), true});
  return p;
}

/// The raw six-triangle mesh, before any `Manifold` ingest. This is the mesh
/// the orchestrator's scratch probe handed straight to `Impl`, and it is NOT
/// what `PoseInput` runs - see `TheSixTriangleFloorRoutesAgree`, which measures
/// that the two routes reach the same answer on every member.
manifold::MeshGL64 SixTriangleMesh(const vec3& innerApex) {
  const vec3 b0(0.0, 0.0, 0.0), b1(4.0, 0.0, 0.0), b2(0.0, 4.0, 0.0);
  const vec3 outerApex(0.0, 0.0, -4.0);
  manifold::MeshGL64 m;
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

/// The six members, in the order the finding records them. The apex is carried
/// beside the name so both readouts below name the same six shapes from one
/// place rather than two.
const std::vector<std::pair<std::string, vec3>>& SixTriangleApexes() {
  static const std::vector<std::pair<std::string, vec3>> a = {
      {"bicone.edge", vec3(0.0, 0.0, -2.0)},
      {"bicone.interior", vec3(0.5, 0.5, -2.0)},
      {"bicone.transverse", vec3(0.5, 0.5, -6.0)},
      {"bicone.axis.through", vec3(0.0, 0.0, -6.0)},
      {"bicone.coincident", vec3(0.0, 0.0, -4.0)},
      {"bicone.flat", vec3(4.0, 4.0, 0.0)},
  };
  return a;
}

std::vector<b3pose::Pose> SixTriangleRungs() {
  std::vector<b3pose::Pose> rungs;
  for (const auto& [name, apex] : SixTriangleApexes())
    rungs.push_back(SixTriangleBicone(name, apex));
  return rungs;
}

const b3pose::Pose& SixTriangleRung(const std::vector<b3pose::Pose>& rungs,
                                    const std::string& name) {
  for (const b3pose::Pose& p : rungs)
    if (p.name == name) return p;
  ADD_FAILURE() << "no six-triangle rung named " << name;
  return rungs.front();
}

// ---------------------------------------------------------------------------
// THE SIX-TRIANGLE RUNGS. These run by default and are what survives this
// lane's worktree.
// ---------------------------------------------------------------------------

// THE FLOOR IS A PROPERTY OF THE INPUT AND NOTHING THE OPERATOR DOES MOVES IT.
// No operator call here on purpose: `3F = 2E` with `F = 6` gives `E = 9`, and
// genus 0 gives `V = 2 - F + E = 5`.
//
// AND THE PIGEONHOLE IS THE PART WORTH CARRYING. Two triangles that share NO
// vertex need six distinct vertices, and this shell has five - so **at the
// six-triangle floor EVERY pair of faces shares at least one vertex.** A
// self-intersection at the floor is therefore ALWAYS incident to a shared
// source vertex, and the floor cannot express a crossing between two
// vertex-disjoint faces at all. That is a fact about `F = 6`, not about this
// family, and it is why two of the three refusals below are incidences at a
// source vertex.
TEST(MinReproWitness, TheSixTriangleFloorIsTheCountingFloor) {
  for (const auto& [name, apex] : SixTriangleApexes()) {
    const Impl in = b3pose::PoseInput(SixTriangleBicone(name, apex));
    EXPECT_EQ(in.NumTri(), 6u) << name;
    EXPECT_EQ(in.NumVert(), 5u) << name;
    // Every pair of faces shares at least one vertex POSITION, checked rather
    // than argued.
    for (size_t a = 0; a < in.NumTri(); ++a)
      for (size_t b = a + 1; b < in.NumTri(); ++b) {
        bool shares = false;
        for (const int i : {0, 1, 2})
          for (const int j : {0, 1, 2})
            shares = shares || in.halfedge_.Start(3 * int(a) + i) ==
                                   in.halfedge_.Start(3 * int(b) + j);
        EXPECT_TRUE(shares) << name << " f" << a << " f" << b;
      }
  }
}

// *** RETIRED 2026-09-01 by `cru-sol-retire`. *** The historical name stays so
// the registry row and every ctest address after it remain stable. This test
// now grades the repaired one-coordinate member, `bicone.face`: the inner apex
// lies in one outer face, one inner face is fully covered and anti-parallel,
// and the input still overlaps itself - in a coplanar contact, not a crossing:
// the kernel makes no crossing record on this input (none at `5cdee5101`
// either, before the one-part partial fuse), and the overlap is read by the
// doubled-sheet test instead.
//
// THE OLD VOLUME-ONLY TRAP IS CLOSED HERE. This member's INPUT already has the
// truth volume, symmetric difference, genus and component count while still
// overlapping itself. Therefore the positive pin also reads the PUBLISHED raw
// surface, requires its self-crossing list to be empty and both manifoldness
// predicates to hold, and sends it through a second pass. A pass-through can no
// longer make this test green.
TEST(MinReproWitness, TheCoplanarContainedSixTriangleMemberRefuses) {
  const b3pose::Pose pose =
      SixTriangleBicone("bicone.face", vec3(0.5, 0.0, -2.0));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 6u);
  EXPECT_TRUE(
      manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite));
  Impl published;
  const b3pose::PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
  ASSERT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_FALSE(rec.Raised());
  EXPECT_TRUE(published.IsManifold());
  EXPECT_TRUE(published.Is2Manifold());
  EXPECT_EQ(Crossings(published), 0u);
  EXPECT_EQ(rec.truthVolume, 16.0 / 3.0);
  EXPECT_EQ(rec.volume, 16.0 / 3.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_EQ(rec.components, rec.truthComponents);
  const b3pose::SecondPassReading second = b3pose::SecondPass(published);
  EXPECT_EQ(second.interiorPierces, 0) << second.Say();
  EXPECT_TRUE(second.resolved) << second.Say();
  EXPECT_FALSE(second.Emptied()) << second.Say();
  EXPECT_TRUE(second.FoundNothingToDo()) << second.Say();
}

// *** RETIRED 2026-09-01 by `cru-terra-splitOC2`. *** The edge-contained member
// now emits only the lower source-edge remainders around the annihilated patch.
// The raw published surface has the four triangles of the independent truth
// mesh, so this pin checks topology as well as the exact truth volume.
TEST(MinReproWitness,
     TheEdgeContainedSixTriangleMemberStillRefusesAtOpenCycle) {
  const b3pose::Pose pose =
      SixTriangleBicone("bicone.edge", vec3(0.0, 0.0, -2.0));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 6u);
  EXPECT_GT(Crossings(in), 0u);
  Impl published;
  const b3pose::PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
  ASSERT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_FALSE(rec.Raised());
  EXPECT_TRUE(published.IsManifold());
  EXPECT_TRUE(published.Is2Manifold());
  EXPECT_EQ(published.NumTri(), 4u);
  EXPECT_EQ(Crossings(published), 0u);
  EXPECT_EQ(rec.truthVolume, 16.0 / 3.0);
  EXPECT_EQ(rec.volume, 16.0 / 3.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_EQ(rec.components, rec.truthComponents);
  const b3pose::SecondPassReading second = b3pose::SecondPass(published);
  EXPECT_EQ(second.interiorPierces, 0) << second.Say();
  EXPECT_TRUE(second.resolved) << second.Say();
  EXPECT_FALSE(second.Emptied()) << second.Say();
  EXPECT_TRUE(second.FoundNothingToDo()) << second.Say();
}

// THE ONE-COORDINATE CONTROL. The same six triangles with the inner apex moved
// to `(0.5,0.5,-2)`, strictly inside the outer cone.
//
// SAID PLAINLY, BECAUSE THE PAIR IS WEAKER THAN IT LOOKS: this member carries
// ZERO crossings. With the apex strictly inside, the inner cone lies strictly
// inside the outer one and the two sheets meet only along the base rim they
// already share as one closed surface - so it is not self-intersecting at all,
// it is an ordinary non-convex embedded shell with a conical dimple. The pair
// therefore controls for "the operator does not break this shape"; it does NOT
// isolate the coplanar containment inside the self-intersecting class, because
// the one coordinate that separates the two members also separates
// self-intersecting from embedded.
TEST(MinReproWitness, TheOneCoordinateSixTriangleControlResolves) {
  const b3pose::Pose pose =
      SixTriangleBicone("bicone.interior", vec3(0.5, 0.5, -2.0));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 6u);
  EXPECT_EQ(Crossings(in), 0u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// *** RE-PINNED 2026-08-26 by `cru-claude-wholeedge`: this arm asserted
// `EXPECT_FALSE` and carried its own re-pin instruction. IT ANSWERS NOW. ***
// A SECOND refusal at the floor, and a DIFFERENT mechanism from the coincident
// one: the inner cone pokes TRANSVERSALLY through the outer slanted face and
// there is no coplanar contact anywhere in the shape.
//
// THE NAME IS HISTORICAL AND IS DELIBERATELY NOT CHANGED - renaming a `TEST`
// moves every ctest index after it, and the two structural arms below are
// properties of the INPUT and did not move.
//
// IT CARRIES EXACTLY ONE CROSSING, which is the fewest of any self-intersecting
// member in this file. That one crossing is delivered to TWO face-pair
// segments - the two inner laterals sharing the crossed source edge, each
// against the outer slanted face - and each of those two chords ends at a base
// vertex that lies exactly ON the outer slanted face. Those two ends were
// RECORDED NOWHERE the assembly could read: `ChargeSharedVertexSegmentEnds`
// decided them and only step 6's parity COUNT ever saw the answer, so
// `edgesNew` stayed odd and `PairUp` met the same gap as `Non-manifold edge!`.
// Step (5.17) of `RemoveOverlaps3D` now hands that decision to the writer as
// well, and `kWholeEdgeInclusion` is narrowed to the over-fill direction its
// two consumers actually need.
//
// THE TRUTH IS `32/21` AND IT IS NOT COMPUTED HERE. `b3pose::RunPose` builds it
// through the ordinary boolean from the pose's own two parts, so this file
// states no volume of its own; the base answer was `-16/3`, the SIGNED volume
// of the republished six-triangle input.
TEST(MinReproWitness, TheTransverseSixTriangleMemberRefuses) {
  const b3pose::Pose pose =
      SixTriangleBicone("bicone.transverse", vec3(0.5, 0.5, -6.0));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 6u);
  EXPECT_EQ(Crossings(in), 1u);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
}

// THE RAW OUTPUT IS VALID AND A SECOND PASS FINDS NOTHING TO DO. The bar is
// valid output WITHOUT a cleanup pass, so this reads the surface the operator
// publishes - no `Simplify`, no decimation - and then runs the operator on it
// again. `interiorPierces` is the reading a repair that resolves at the right
// volume can still fail: a gain that leaves a generic self-pierce behind is a
// gain that has not removed the overlap.
TEST(MinReproWitness, TheTransverseSixTriangleMemberSurvivesASecondPass) {
  const b3pose::Pose pose =
      SixTriangleBicone("bicone.transverse", vec3(0.5, 0.5, -6.0));
  bool resolved = false;
  const Impl published =
      manifold::RemoveOverlaps3D(b3pose::PoseInput(pose), nullptr, &resolved);
  ASSERT_TRUE(resolved);
  EXPECT_TRUE(published.IsManifold());
  EXPECT_TRUE(published.Is2Manifold());
  const b3pose::SecondPassReading second = b3pose::SecondPass(published);
  EXPECT_EQ(second.interiorPierces, 0) << second.Say();
  EXPECT_TRUE(second.resolved) << second.Say();
  EXPECT_FALSE(second.Emptied()) << second.Say();
  EXPECT_TRUE(second.FoundNothingToDo()) << second.Say();
}

// *** RETIRED 2026-09-01 by `cru-sol-retire`. *** The historical name stays so
// the registry row and ctest addresses remain stable. The inner apex is IN the
// base plane, so the inner cone is FLAT - three zero-volume coplanar faces that
// partially overlap one another. The published truth is the outer tetrahedron
// alone. This positive pin grades the emitted raw surface, its exact volume and
// topology, removal of the self-overlap, and a clean second pass. The input's
// overlap is coplanar and the kernel records no crossing on it (none at
// `5cdee5101` either), so the input claim is the doubled-sheet test.
TEST(MinReproWitness, TheFlatConeSixTriangleMemberRefuses) {
  const b3pose::Pose pose =
      SixTriangleBicone("bicone.flat", vec3(4.0, 4.0, 0.0));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 6u);
  EXPECT_TRUE(
      manifold::HasCoplanarOverlap(in, manifold::SheetFacing::kOpposite));
  Impl published;
  const b3pose::PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
  ASSERT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_FALSE(rec.Raised());
  EXPECT_TRUE(published.IsManifold());
  EXPECT_TRUE(published.Is2Manifold());
  EXPECT_EQ(Crossings(published), 0u);
  EXPECT_EQ(rec.truthVolume, 32.0 / 3.0);
  EXPECT_EQ(rec.volume, 32.0 / 3.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.truthComponents, 1);
  EXPECT_EQ(rec.components, rec.truthComponents);
  const b3pose::SecondPassReading second = b3pose::SecondPass(published);
  EXPECT_EQ(second.interiorPierces, 0) << second.Say();
  EXPECT_TRUE(second.resolved) << second.Say();
  EXPECT_FALSE(second.Emptied()) << second.Say();
  EXPECT_TRUE(second.FoundNothingToDo()) << second.Say();
}

// ANTI-VACUITY FOR THE THREE REFUSALS ABOVE: two members of the SAME family
// answer, so the three arms are not passing on a build where nothing works.
// Both have an EMPTY truth - the inner cone contains the outer one, or equals
// it - and both emit an empty mesh, which is that truth.
//
// AND THE SIX-TRIANGLE FACT IS PINNED HERE RATHER THAN LEFT IN A REPORT.
// `bicone.coincident` puts both apexes at the same point. The ingest does NOT
// weld them (it removes an opposed pair only on the same three vertex
// INDICES, and the two apexes are two vertices), so the input arrives as all
// six triangles: three opposed pairs on one position triple each, which the
// one-part fuse removes. This line read four until `5cdee5101` and was false
// there too (six), by BOTH construction routes - see
// `TheSixTriangleFloorRoutesAgree`.
TEST(MinReproWitness, TheEmptyTruthSixTriangleMembersResolve) {
  for (const char* name : {"bicone.axis.through", "bicone.coincident"}) {
    const vec3 apex = std::string(name) == "bicone.axis.through"
                          ? vec3(0.0, 0.0, -6.0)
                          : vec3(0.0, 0.0, -4.0);
    const b3pose::Pose pose = SixTriangleBicone(name, apex);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    EXPECT_TRUE(MeetsTheBar(rec)) << name << " " << rec.raisedAt;
    EXPECT_EQ(rec.truthVolume, 0.0) << name;
    EXPECT_EQ(rec.numTri, 0) << name;
  }
  EXPECT_EQ(b3pose::PoseInput(
                SixTriangleBicone("bicone.coincident", vec3(0.0, 0.0, -4.0)))
                .NumTri(),
            6u);
}

// THE TWO CONSTRUCTION ROUTES AGREE, AND THAT IS A PROPERTY WORTH A RUNG.
// A `Manifold::Impl` built STRAIGHT from a `MeshGL64` and one built through the
// public `Manifold` constructor first reach the same triangle count and the
// same verdict on every member, `bicone.coincident` included (both keep its
// six triangles). This reds the day the two ingests diverge, which is
// the kind of drift a dissection built on one route would otherwise inherit
// silently.
TEST(MinReproWitness, TheSixTriangleFloorRoutesAgree) {
  for (const auto& [name, apex] : SixTriangleApexes()) {
    const manifold::MeshGL64 raw = SixTriangleMesh(apex);
    EXPECT_EQ(raw.triVerts.size() / 3, 6u) << name;
    const Manifold man(raw);
    EXPECT_EQ(man.Status(), Manifold::Error::NoError) << name;
    EXPECT_EQ(man.Genus(), 0) << name;
    const Impl direct(raw);
    const Impl viaManifold = b3pose::PoseInput(SixTriangleBicone(name, apex));
    EXPECT_EQ(direct.NumTri(), viaManifold.NumTri()) << name;
    // THE CATCH IS INSIDE THE LOOP AND IS THE HARNESS'S OWN, because three of
    // these six members RAISE in a DEBUG+ASSERT build. An `EXPECT_THROW` around
    // the loop would abort at the first one and stop grading the rest.
    bool directResolved = false, viaResolved = false;
    Impl directOut, viaOut;
    const std::string directRaise = b3pose::RunCatchingAssertion([&] {
      directOut = manifold::RemoveOverlaps3D(direct, nullptr, &directResolved);
    });
    const std::string viaRaise = b3pose::RunCatchingAssertion([&] {
      viaOut = manifold::RemoveOverlaps3D(viaManifold, nullptr, &viaResolved);
    });
    EXPECT_EQ(directResolved, viaResolved) << name;
    EXPECT_EQ(directOut.NumTri(), viaOut.NumTri()) << name;
    // Where they raise, they must raise the SAME assertion - a route that
    // reached a different site would be the difference this rung exists to
    // detect.
    EXPECT_EQ(directRaise, viaRaise) << name;
  }
}

/// THE TWO ROUTES, SIDE BY SIDE IN ONE BINARY. The brief that opened this lane
/// warned that its own probe built an `Impl` STRAIGHT FROM a `MeshGL64` while
/// `PoseInput` goes through `Manifold` first, and asked whether the difference
/// matters. It does, on exactly one member, and this readout is the evidence.
TEST(MinRepro, TheSixTriangleFloorTwoRoutes) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  for (const auto& [name, apex] : SixTriangleApexes()) {
    const b3pose::Pose pose = SixTriangleBicone(name, apex);
    const manifold::MeshGL64 raw = SixTriangleMesh(apex);
    // ROUTE A - straight to `Impl`, no `Manifold` ingest. The raw six
    // triangles.
    const Impl direct(raw);
    bool directResolved = false;
    const Impl directOut =
        manifold::RemoveOverlaps3D(direct, nullptr, &directResolved);
    // ROUTE B - through the public constructor, which is what `PoseInput` does.
    const Manifold man(raw);
    const Impl viaManifold = b3pose::PoseInput(pose);
    bool viaResolved = false;
    const Impl viaOut =
        manifold::RemoveOverlaps3D(viaManifold, nullptr, &viaResolved);
    printf(
        "SIXTRI-ROUTE %-20s | raw tri=%zu | direct inTri=%zu res=%d out=%zu | "
        "Manifold status=%d tri=%zu genus=%d | poseInput inTri=%zu res=%d "
        "out=%zu\n",
        name.c_str(), raw.triVerts.size() / 3, direct.NumTri(),
        directResolved ? 1 : 0, directOut.NumTri(),
        static_cast<int>(man.Status()), man.NumTri(), man.Genus(),
        viaManifold.NumTri(), viaResolved ? 1 : 0, viaOut.NumTri());
  }
}

// THE PARITY AND BAG READOUTS FOR THE THREE REFUSING MEMBERS, THROUGH THE
// OPERATOR'S OWN EXPORTED OUT-PARAMETERS rather than a second derivation.
// `ParityTally` and `OpenFaceBagCount` are the assertions' own loops told not
// to stop at the first failure, which is what their headers promise.
//
// RUN THIS IN `MANIFOLD_DEBUG=ON MANIFOLD_ASSERT=OFF` (rule 8.817). In an
// ASSERT build the operator throws at the FIRST raise and these readouts are
// filled by code AFTER it, so the honest configuration is the one where the
// diagnostics exist and nothing throws. Both counts are `std::nullopt` in
// Release because the parameters do not exist there.
TEST(MinRepro, TheSixTriangleFloorParity) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
#if defined(MANIFOLD_DEBUG)
  for (const auto& [name, apex] : SixTriangleApexes()) {
    const b3pose::Pose pose = SixTriangleBicone(name, apex);
    const Impl in = b3pose::PoseInput(pose);
    bool resolved = false;
    manifold::ParityTally tally;
    manifold::OpenFaceBagCount openBags;
    const Impl out =
        manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally, &openBags);
    printf("SIXTRI-PARITY %-20s res=%d out=%zu openBags=%s", name.c_str(),
           resolved ? 1 : 0, out.NumTri(),
           openBags.has_value() ? std::to_string(*openBags).c_str() : "none");
    if (tally.has_value()) {
      printf(" oddSourceEdges=[");
      for (const int e : tally->oddSourceEdges) printf("%d ", e);
      printf("] oddFacePairSegments=[");
      for (const auto& [a, b] : tally->oddFacePairSegments)
        printf("{%d,%d} ", a, b);
      printf("]");
    } else {
      printf(" tally=none");
    }
    printf("\n");
    // THE KEYS ABOVE ARE INDICES INTO THE INGESTED `Impl`, WHICH MORTON-SORTS
    // BY POSITION, so a pair like `{0,5}` says nothing until the faces are
    // named geometrically. This prints each face's three corner positions and
    // each halfedge's endpoints so a reader can turn a key into a triangle.
    if (!resolved) {
      for (size_t t = 0; t < in.NumTri(); ++t) {
        printf("  SIXTRI-FACE %-18s f%zu:", name.c_str(), t);
        for (const int i : {0, 1, 2}) {
          const vec3 p = in.vertPos_[in.halfedge_.Start(3 * int(t) + i)];
          printf(" v%d(%g,%g,%g)", in.halfedge_.Start(3 * int(t) + i), p.x, p.y,
                 p.z);
        }
        printf("\n");
      }
    }
  }
#else
  GTEST_SKIP() << "the tallies are Debug-only";
#endif
}

// THE READOUT. Env-gated so it costs nothing by default. It reproduces the
// whole family in one place, including the input's own triangle and crossing
// counts, so the next reader does not have to trust a table in a report.
TEST(MinRepro, TheSixTriangleFloorLadder) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  for (const b3pose::Pose& pose : SixTriangleRungs()) {
    const Impl in = b3pose::PoseInput(pose);
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    printf(
        "SIXTRI %-20s inTri=%zu crossings=%zu resolved=%d out=%d vol=%.10g "
        "truth=%.10g sym=%.10g genus=%d/%d comp=%d/%d raised=%s\n",
        pose.name.c_str(), in.NumTri(), Crossings(in), rec.resolved ? 1 : 0,
        rec.numTri, rec.volume, rec.truthVolume, rec.symmetricDifference,
        rec.genus, rec.truthGenus, rec.components, rec.truthComponents,
        rec.raisedAt.empty() ? "-" : rec.raisedAt.c_str());
  }
}

// ---------------------------------------------------------------------------
// THE CROSSING THAT LANDS ON A SOURCE VERTEX. `cru-claude-next2239`,
// 2026-08-26, at the 2239 tip.
//
// THE SAME EXACT QUESTION AS 8.858087 REACHES THE SAME WITNESS. At this tip
// `MinRepro.TheFewestCrossingFailingPose` still answers
// `retess.pierce.r4.d40` - 384 faces, FOUR crossings - and it still raises
// `kEdgeWalkArrives`. An independent search over the ledger's failing rows,
// with the five poses the split-count repair does not reach excluded, returns
// the same pose, so the exclusions do not reach the answer.
//
// WHAT IS NEW HERE, AND IT IS THE PREVIOUS LANE'S OWN CAVEAT ANSWERED.
// `shared.flat.star` above is a REBUILD that fails at the rung the 384-face
// arm RESOLVES - two flat-star vertices COINCIDING - and that lane said
// plainly that "a repair graded only here has not been graded at
// `retess.pierce.*`". The rungs below fail at the WITNESS'S OWN rung: a source
// EDGE of one part crossing the other part's surface exactly at a source
// VERTEX of it. Same assertion AND same site as the 384-face witness, which is
// what makes them a reduction of it rather than a neighbour.
//
// THE FLAT STAR IS NOT THE INGREDIENT, AND THAT REFINES THE RECORDED CLASS.
// 8.858087 describes the pierced point as "a source VERTEX of B with a flat
// star". Measured here: the SAME assertion at the SAME site fires when the
// pierced vertex is a plain tetrahedron CORNER, whose three faces are not
// coplanar. The flat star was a correlate of the witness's geometry. What is
// load bearing is only that the crossing lands exactly ON A SOURCE VERTEX.
//
// EIGHT TRIANGLES IS THE COUNTING FLOOR FOR THIS CLASS. It needs two closed
// shells - one supplying the pierced vertex, one supplying the piercing edge -
// and a closed triangulated shell needs four triangles, so 4 + 4 = 8. That is
// above the six-triangle floor, which needs ONE shell that passes through
// itself and is a different construction.
//
// THE MECHANISM IS MEASURED THROUGH THE OPERATOR'S OWN LIST, not inherited.
// `TheVertexPierceIsNamedByNoRow` below asks how many crossing rows name the
// piercing edge: it is ZERO at the pierced rungs and exactly ONE at each twin,
// and it is the twins that resolve.
// ---------------------------------------------------------------------------

namespace {

/// THE PIERCED PART, fanned - its `z = 0` face is `(0,0,0) (4,0,0) (0,4,0)`
/// fanned from `c`, apex below at `(0,0,-4)`, so `c` carries a flat star of
/// three coplanar faces and the solid is the tetrahedron under `z = 0`.
Manifold PiercedSheet(vec3 c) {
  return TetFannedFace(vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0),
                       vec3(0, 0, -4), c);
}

/// The same solid with NO interior vertex on that face. Four triangles, so its
/// only vertices are the tetrahedron's own corners.
Manifold PiercedSheetPlain() {
  return TetPlain(vec3(0, 0, 0), vec3(4, 0, 0), vec3(0, 4, 0), vec3(0, 0, -4));
}

/// THE PIERCING PART. A tetrahedron on `u`, `v` and two fixed far points. A
/// tetrahedron's four vertices are pairwise adjacent, so `u`-`v` is a source
/// edge by construction.
///
/// IT USES `b3pose::Tet`, WHICH ORIENTS BY THE SIGN OF ITS OWN VOLUME. A
/// hand-rolled spelling of this came out INVERTED during the dissection - the
/// fourth point sat on the positive side of the first face's normal - which
/// makes the part a NEGATIVE solid and silently changes what the truth oracle
/// means. Every control graded against it read a wrong truth and looked like a
/// failure. Do not replace this with a literal triangle list.
Manifold PiercingNeedle(vec3 u, vec3 v) {
  return b3pose::Tet(u, v, vec3(3.0, 0.5, 0.5), vec3(0.5, 3.0, 0.5));
}

b3pose::Pose PiercePose(const std::string& name, const Manifold& sheet,
                        const Manifold& needle) {
  return b3pose::Pose{name, {{sheet, false}, {needle, false}}};
}

/// How many crossing rows in the operator's OWN list name the source edge whose
/// endpoints are exactly `p` and `q`. Exact position equality on the input's
/// own coordinates - no tolerance, no band.
int RowsNamingEdge(const Impl& in, vec3 p, vec3 q) {
  const manifold::Intersections x = manifold::SelfIntersect12(in);
  int rows = 0;
  for (size_t k = 0; k < x.p1q2.size(); ++k) {
    const int he = x.p1q2[k][0];
    const vec3 a = in.vertPos_[in.halfedge_.Start(he)];
    const vec3 b = in.vertPos_[in.halfedge_.End(he)];
    if ((a == p && b == q) || (a == q && b == p)) ++rows;
  }
  return rows;
}

/// True when some halfedge of `in` runs exactly between `p` and `q`. The arms
/// below assert this so "no row names the edge" can never be satisfied by the
/// edge not existing.
bool HasEdge(const Impl& in, vec3 p, vec3 q) {
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const vec3 a = in.vertPos_[in.halfedge_.Start(h)];
    const vec3 b = in.vertPos_[in.halfedge_.End(h)];
    if ((a == p && b == q) || (a == q && b == p)) return true;
  }
  return false;
}

// The piercing edge of the ten-triangle rung. `u` is strictly inside the
// sheet's tetrahedron (`x>0, y>0, z<0, x+y-z<4` all hold at `(0.5,0.5,-1)`)
// and `v` is strictly outside it (`z = 1 > 0`), so the edge really does pass
// from one winding region into the other. `u + v = (2,2,0)` exactly, so their
// midpoint is the fan point `(1,1,0)` with no rounding anywhere.
constexpr vec3 kStarU(0.5, 0.5, -1.0);
constexpr vec3 kStarV(1.5, 1.5, 1.0);
// The twin's edge, slid `0.25` in x so it crosses the same face at an ordinary
// interior point. Same face count, same crossing count, same flat star.
constexpr vec3 kStarSlidU(0.75, 0.5, -1.0);
constexpr vec3 kStarSlidV(1.75, 1.5, 1.0);

// The eight-triangle rung's edge, through the plain sheet's CORNER `(0,0,0)`.
// The solid near that corner is the open cone `{x>0, y>0, z<0}`, and the
// direction `(1,1,-1)` lies in it, so the edge passes from outside to INSIDE
// rather than touching at measure zero. `(-1,-1,1) + (1,1,-1) = (0,0,0)`.
constexpr vec3 kCornerU(-1.0, -1.0, 1.0);
constexpr vec3 kCornerV(1.0, 1.0, -1.0);
constexpr vec3 kCornerSlidU(-0.75, -1.0, 1.0);
constexpr vec3 kCornerSlidV(1.25, 1.0, -1.0);

}  // namespace

// *** RE-PINNED 2026-08-27 by `cru-claude-landchunk`, LANDING THE VERTEX
// ADMISSION SEPARATOR. THE OLD RE-PIN INSTRUCTION WAS WRONG IN BOTH HALVES AND
// FOLLOWING IT BLIND WOULD HAVE COMMITTED A RED. ***
//
// It said: *"the `MeetsTheBar` arm is EXPECTED to flip when a crossing landing
// exactly on a source vertex starts being recorded. When it does, change
// `EXPECT_FALSE` to `EXPECT_TRUE`, add the truth volume `11.3148148...` beside
// it, and LEAVE THE STRUCTURAL ARMS ALONE - ... the row count [is a property]
// of the producer, not of the verdict."*
//
// MEASURED AT THIS LANDING, both halves are false:
//   - `RowsNamingEdge` moves **0 -> 1**. The row count is exactly what the
//     separator changes, so the arm the instruction said to leave alone is the
//     ONLY arm here that moves.
//   - `MeetsTheBar` **DOES NOT FLIP**. It is still `false`. Flipping it as
//     instructed would assert that `pierce.star.vertex` resolves, and it does
//     not - it publishes a 10-triangle pass-through at `vol=11.5` against a
//     truth of `11.31481481`, `sym=-0.185...`, genus -1/0, two components.
//
// THE TWO ARMS NOW SEPARATE RECORDED FROM RESOLVED, AND THAT IS THE POINT OF
// THE RE-PIN RATHER THAN A DETAIL. `RowsNamingEdge == 1` says the admission
// separator DOES produce the record at a crossing landing on a flat-star source
// vertex; `EXPECT_FALSE(MeetsTheBar)` says the DELIVERY still cannot close this
// rung. A re-pin that moved only the verdict would have left this screen unable
// to tell those two states apart while still looking like it tested both.
// `pierce.star.vertex` remains blocked by a separate, older defect, and this
// landing deliberately does not chase it. **WHICH ASSERTION REPORTS THAT BLOCK
// CHANGED 2026-09-08 (`cru-claude-narrowewa`), AND THE BLOCK DID NOT.** It was
// `kEdgeWalkArrives`; the owner narrowed that assertion to endpoints
// `LabelSides` step 5 did not overwrite, this pose's walk stopped on one it
// did, and the pose now reaches `kWholeEdgeInclusion`. It still does not
// resolve, `RowsNamingEdge` is still 1, and the delivery still cannot close
// this rung - so the older defect is neither repaired nor renamed, it is
// simply no longer reported by a check that was never owed here.
//
// THE `TEST` NAME IS NOW STALE AND IS DELIBERATELY NOT CHANGED. The crossing IS
// named by a row as of this commit, so "IsNamedByNoRow" describes the base and
// not the tip. Renaming a `TEST` breaks every gate list and report that cites
// it, so the name is an ADDRESS here and this paragraph is the correction.
//
// NEXT RE-PIN: when the delivery closes this rung, `MeetsTheBar` flips to
// `EXPECT_TRUE` and the truth volume `11.31481481...` is asserted beside it.
// The row count stays at 1.
TEST(MinReproWitness, ACrossingOnAFlatStarVertexIsNamedByNoRow) {
  const b3pose::Pose pose =
      PiercePose("pierce.star.vertex", PiercedSheet(vec3(1, 1, 0)),
                 PiercingNeedle(kStarU, kStarV));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 10u);
  // The pierced vertex carries a flat star of three coplanar faces in `z = 0`.
  EXPECT_EQ(FlatFanCountAt(in, vec3(1, 1, 0), vec3(0, 0, 1)), 3);
  // ANTI-VACUITY: the edge exists, so the row count is about the ROW.
  EXPECT_TRUE(HasEdge(in, kStarU, kStarV));
  // RECORDED, as of the vertex admission separator.
  EXPECT_EQ(RowsNamingEdge(in, kStarU, kStarV), 1);
  // AND STILL NOT RESOLVED. These two arms are the whole content of the re-pin.
  //
  // *** GUARDED 2026-08-28 (`cru-claude-repin16`). THE `sym` ARM WAS TRUE ONLY
  // WHERE THE ASSERTIONS ARE INERT, AND IT WAS ADDED BY A LANE MEASURING IN
  // EXACTLY SUCH A BUILD. *** The re-pin above records `sym=-0.185...`, which
  // is what a NON-RAISING build publishes. `pierce.star.vertex` RAISES in
  // DEBUG+ASSERT, `RunPose` catches it, and the record then carries no solid at
  // all - so `symmetricDifference` is the harness DEFAULT `0` and
  // `EXPECT_NE(rec.symmetricDifference, 0.0)` read a default as a measurement
  // and red. That is preamble 8.82's warning exactly ("`sym` on a raised pose
  // in an ASSERT build is a DEFAULT, not a measurement"), and it is true of
  // every field of a raised record rather than of that one field.
  //
  // THE SPLIT IS ITS OWN GREEN SIBLING'S,
  // `TheCoplanarContainedSixTriangleMemberRefuses` above, which has had this
  // shape all along - the difference between the two rows was never a
  // preprocessor guard, it was that one of them read a published field without
  // asking whether anything was published.
  //
  // NEITHER ARM IS WEAKER THAN WHAT IT REPLACES: the pass-through claim is
  // asserted wherever a solid exists, and where none does the row now grades
  // the RAISE, which the unguarded version could not see at all.
  //
  // WHAT MAKES THESE ARMS RED AGAIN: in a non-raising build, the pose
  // publishing `sym == 0` - it emits a 10-triangle pass-through at `vol=11.5`
  // against a truth of `11.31481481`, so `sym == 0` means the delivery closed
  // this rung and the whole row wants the re-pin its header describes. In an
  // assert build, the first raise moving off `kWholeEdgeInclusion` - the older
  // defect the header names as what still blocks this pose. **RE-PINNED
  // 2026-09-08 (`cru-claude-narrowewa`) FROM `kEdgeWalkArrives`**, and this
  // arm did its job: it went red the moment the reporter moved.
  //
  // *** RE-PINNED TO THE RESOLVING STATE by `cru-claude-landmove`,
  // 2026-10-24 (owner-approved landing bookkeeping). *** Under the per-part
  // move this pose resolves at its exact truth, so the pin flips as its own
  // instruction says. The paragraphs above are the history of the failure.
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(rec.raisedAt.empty()) << rec.raisedAt;
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE TWIN, AND IT IS THE STRONG CONTROL BECAUSE IT IS NOT ZERO-CROSSING. The
// same two solids with the piercing edge slid `0.25` in x, so it crosses the
// same face at an ordinary interior point. Same ten triangles, the same flat
// star still present, THE SAME SEVEN CROSSINGS - and it resolves at its exact
// truth. One feature removed: the crossing no longer lands on the vertex.
TEST(MinReproWitness, SlidingThatCrossingOffTheVertexResolves) {
  const b3pose::Pose pose =
      PiercePose("pierce.star.vertex.slid", PiercedSheet(vec3(1, 1, 0)),
                 PiercingNeedle(kStarSlidU, kStarSlidV));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 10u);
  EXPECT_EQ(FlatFanCountAt(in, vec3(1, 1, 0), vec3(0, 0, 1)), 3);
  EXPECT_EQ(RowsNamingEdge(in, kStarSlidU, kStarSlidV), 1);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// *** RE-PINNED 2026-08-27 by `cru-claude-landchunk`, LANDING THE VERTEX
// ADMISSION SEPARATOR. THIS RUNG NOW RESOLVES AT ITS EXACT TRUTH. ***
//
// The old instruction said to flip `EXPECT_FALSE(MeetsTheBar)` to `EXPECT_TRUE`
// with the truth volume `13.5833333...`, and to LEAVE THE ROW COUNT ALONE.
// **The first half is right and the second is wrong, measured:** two arms move
// here, not one - `RowsNamingEdge` goes **0 -> 1** as well, because the record
// is exactly what the separator produces. Re-pinning only the verdict would
// have left a red behind on the row arm.
//
// WHAT THIS RUNG READS NOW, all measured at this commit: `resolved`, **14
// triangles against 8 in** so it is not a pass-through, volume
// `13.583333333333332` equal to the truth, symmetric difference **exactly 0**,
// genus 0/0, one component, `IsManifold` and `Is2Manifold` on the RAW output,
// and `b3pose::SecondPass` reading `interiorPierces=0 degeneratePierces=0
// resolved=1` with the triangle count and the volume unmoved by the second
// pass. In DEBUG+ASSERT it raises NOTHING, where the base raised
// `kEdgeWalkArrives`.
//
// THE `TEST` NAME STAYS TRUE - the input really is the eight-triangle rung, and
// that is a property of the fixture rather than of the verdict.
//
// EIGHT TRIANGLES, AND IT IS WHAT SAYS THE FLAT STAR IS NOT THE INGREDIENT.
// The pierced vertex is a plain tetrahedron CORNER - three faces meeting at it,
// none coplanar with another - and it was the same assertion at the same site
// as the flat-star rung above. **It is now the DISCRIMINATOR between the two
// rungs**: same defect class, and the corner rung closes while the flat-star
// rung does not, which is what localises the remaining blocker to the delivery.
TEST(MinReproWitness, TheSmallestVertexPierceIsEightTriangles) {
  const b3pose::Pose pose =
      PiercePose("pierce.corner.vertex", PiercedSheetPlain(),
                 PiercingNeedle(kCornerU, kCornerV));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 8u);
  // NO FLAT STAR at the pierced point - this is the whole claim, and the value
  // is ONE rather than zero because the sheet's own `z = 0` face is of course
  // incident to its own corner. A flat star is THREE OR MORE coplanar faces at
  // the vertex, which is what makes their union a triangle the vertex is
  // interior to; one face is a corner of that face and nothing more. My first
  // spelling asserted 0 here and was simply wrong about the geometry.
  EXPECT_EQ(FlatFanCountAt(in, vec3(0, 0, 0), vec3(0, 0, 1)), 1);
  EXPECT_LT(FlatFanCountAt(in, vec3(0, 0, 0), vec3(0, 0, 1)), 3);
  EXPECT_TRUE(HasEdge(in, kCornerU, kCornerV));
  // RECORDED, as of the vertex admission separator - and then RESOLVED, which
  // the flat-star rung above is not. Both arms moved; the old instruction
  // predicted only the second.
  EXPECT_EQ(RowsNamingEdge(in, kCornerU, kCornerV), 1);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.volume, 13.583333333333332);
  // NOT A PASS-THROUGH: the input is eight triangles and the answer is more.
  EXPECT_GT(rec.numTri, static_cast<int>(in.NumTri()));
}

// THE EIGHT-TRIANGLE TWIN. The edge slid `0.25` in x, same five crossings, and
// it resolves at its exact truth.
// *** KNOWN FAILURE AT LANDING (`cru-claude-landmove`, 2026-10-24), in the
// owner-accepted cross-part tie and triple-point class. *** the needle edge
// passes exactly through a point on the sheet's crease edge, an exact edge-
// edge meet between two parts, and the pose raises
// `kTriplePointOnAllThreeSegments`: a cross-part triple point. The assertions
// are the truth, so a fix of that class turns this green.
TEST(MinReproWitness, SlidingTheCornerPierceOffTheVertexResolves) {
  const b3pose::Pose pose =
      PiercePose("pierce.corner.vertex.slid", PiercedSheetPlain(),
                 PiercingNeedle(kCornerSlidU, kCornerSlidV));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 8u);
  EXPECT_EQ(RowsNamingEdge(in, kCornerSlidU, kCornerSlidV), 1);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec));
  EXPECT_EQ(rec.symmetricDifference, 0.0);
}

// THE READOUT for the four rungs above, env-gated so it costs nothing.
TEST(MinRepro, TheVertexPierceLadder) {
  if (getenv("B3_MINREPRO") == nullptr) GTEST_SKIP();
  const std::vector<std::pair<b3pose::Pose, std::pair<vec3, vec3>>> rungs = {
      {PiercePose("pierce.star.vertex", PiercedSheet(vec3(1, 1, 0)),
                  PiercingNeedle(kStarU, kStarV)),
       {kStarU, kStarV}},
      {PiercePose("pierce.star.vertex.slid", PiercedSheet(vec3(1, 1, 0)),
                  PiercingNeedle(kStarSlidU, kStarSlidV)),
       {kStarSlidU, kStarSlidV}},
      {PiercePose("pierce.corner.vertex", PiercedSheetPlain(),
                  PiercingNeedle(kCornerU, kCornerV)),
       {kCornerU, kCornerV}},
      {PiercePose("pierce.corner.vertex.slid", PiercedSheetPlain(),
                  PiercingNeedle(kCornerSlidU, kCornerSlidV)),
       {kCornerSlidU, kCornerSlidV}},
  };
  for (const auto& r : rungs) {
    const Impl in = b3pose::PoseInput(r.first);
    const b3pose::PoseRecord rec = b3pose::RunPose(r.first);
    printf(
        "PIERCE %-26s faces=%-3zu crossings=%-3zu rowsNamingEdge=%d bar=%d "
        "vol=%.10g truth=%.10g sym=%.10g raised=%s\n",
        r.first.name.c_str(), in.NumTri(), Crossings(in),
        RowsNamingEdge(in, r.second.first, r.second.second),
        MeetsTheBar(rec) ? 1 : 0, rec.volume, rec.truthVolume,
        rec.symmetricDifference,
        rec.raisedAt.empty() ? "-" : rec.raisedAt.c_str());
  }
}

// THE BURIED WALL GRAZED ONLY ON ITS OWN RIM. Two exactly stacked boxes, 24
// triangles, 9 crossings - the minimal reproducing shape for the class
// `cru-claude-nextclass` dissected out of `reflex.ell.20`, which is the same
// configuration with an L-shaped outer part and 40 triangles.
//
// THE CONSTRUCTION. `A` is `[0,2] x [0,4] x [0,2]` and `B` is `[0,2] x [2,4] x
// [0,2]`, so **`B` is exactly the upper half of `A` and is entirely buried in
// it**. Five of `B`'s six walls are exactly coincident with `A`'s, each a
// same-facing PARTIAL overlap; the sixth, `y = 2`, is strictly interior to `A`
// and must not appear on the output at all. Every coordinate is a small
// integer.
//
// WHAT WAS WRONG. `B`'s `y = 2` wall is two triangles. `A`'s `x = 0` wall is
// also two triangles, split by a diagonal, and that diagonal meets `y = 2` at
// `(0,2,1)` - a point lying exactly ON the buried wall's own rim halfedge. The
// operator marked the buried wall's interior CUT off that single rim point, so
// the whole-face drop could not fire, the buried wall was kept, and its two
// face pairs each carried ONE retained point where a bounded piece owes two.
// `kFacePairSegmentParity` raised on `{2,7}` and `{4,7}`.
//
// WHY IT IS PINNED HERE RATHER THAN IN THE LEDGER. The pose FAILS either way -
// a second and different defect survives the repair, named in the lane's
// notebook as the partial same-facing coplanar overlap (8.858062, 8.858066) -
// and a failing pose republishes its input, so every ledger field is identical
// before and after. **The whole-ledger sweep is structurally blind here**
// (8.858023), and this test is the only thing that grades the change.
TEST(MinReproWitness, ABuriedWallGrazedOnlyOnItsOwnRimIsDroppedWhole) {
  const b3pose::Pose pose{
      "buried.wall.rim.graze",
      {{Manifold::Cube(vec3(2, 4, 2)), false},
       {Manifold::Cube(vec3(2)).Translate(vec3(0, 2, 0)), false}}};
  const Impl in = b3pose::PoseInput(pose);
  // THE SHAPE IS WHAT THE COMMENT SAYS, asserted rather than assumed.
  EXPECT_EQ(in.NumTri(), 24u);
  EXPECT_EQ(Crossings(in), 9u);
  // AND THE GRAZE EXISTS. `A`'s `x = 0` wall diagonal runs corner to corner of
  // that wall and meets `y = 2` at `(0,2,1)`; without it there is nothing to
  // mistake for an interior cut.
  EXPECT_TRUE(HasEdge(in, vec3(0, 0, 0), vec3(0, 4, 2)) ||
              HasEdge(in, vec3(0, 0, 2), vec3(0, 4, 0)));
  // ANTI-VACUITY IN THE OTHER DIRECTION, and it grades in EVERY build: the same
  // two parts pulled apart so nothing is buried and nothing is shared. This has
  // always resolved, so a change that makes the narrowing fire everywhere and
  // start dropping live faces reds here.
  const b3pose::Pose apart{
      "buried.wall.rim.graze.apart",
      {{Manifold::Cube(vec3(2, 4, 2)), false},
       {Manifold::Cube(vec3(2)).Translate(vec3(8, 8, 8)), false}}};
  EXPECT_TRUE(MeetsTheBar(b3pose::RunPose(apart)));
  // THE POSE NOW RESOLVES, AND THIS WAS THE NEGATIVE PIN THAT SAID SO. Until
  // 2026-09-03 the residue was a different class - `A`'s own `x = 0` wall
  // triangle exactly coplanar and same-facing with `B`'s, covering it only
  // partially - and this line read `EXPECT_FALSE`, with its own comment saying
  // "WHEN THAT CLASS CLOSES THIS EXPECTATION REDS, AND THAT RED IS THE POINT".
  // It reds, so the assertions below are that one turned over rather than a new
  // expectation invented to fit.
  //
  // WHAT CLOSED IT. A flat source edge running onto a coincident same-facing
  // sheet does not bound the output there. `A`'s `x = 0` diagonal grazes
  // halfedge 27, whose OTHER face lies in the source edge's own plane and faces
  // the same way; the walk's transverse arm read only the recorded transverse
  // wall and kept the crossing, so the source edge took three points where a
  // bounded piece owes an even number and `PairUp` raised "Non-manifold edge!".
  //
  // THE TRUTH IS DERIVABLE BY HAND, so these are not the operator's own output
  // read back: `B` is exactly the upper half of `A`, so the union IS `A`, whose
  // volume is `2 * 4 * 2`.
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_FALSE(rec.Raised()) << rec.raisedAt;
  EXPECT_TRUE(rec.resolved) << rec.raisedAt;
  EXPECT_FALSE(rec.wrong);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.volume, 16.0);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.genus, 0);
  EXPECT_EQ(rec.truthGenus, 0);
  EXPECT_EQ(rec.components, 1);
  EXPECT_EQ(rec.truthComponents, 1);
#if defined(MANIFOLD_DEBUG)
  // THE PROPERTY THIS COMMIT IS ABOUT, and it is the assertion's own readout
  // rather than a second derivation: no face-pair segment carries an odd number
  // of retained points. It REDS against a library without the
  // `PlaneStraddlesFace` narrowing (since deleted, with the narrowing), in the
  // same binary, where the list is
  // exactly the two pairs `{2,7}` and `{4,7}` - the buried `y = 2` wall
  // triangle against each half of `A`'s `x = 0` wall.
  //
  // THIS HALF IS DEBUG-ONLY AND THE TEST SAYS SO (lane-preamble 8.859): the
  // parity tally lives inside `MANIFOLD_DEBUG`, so a Release verification
  // cannot grade it and a Debug tree must be built to run it. The arms above
  // are deliberately outside the guard so this test is never a SKIP.
  manifold::ParityTally tally;
  bool resolved = false;
  b3pose::RunCatchingAssertion(
      [&] { manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally); });
  ASSERT_TRUE(tally.has_value())
      << "the parity count did not run, so this arm grades nothing";
  EXPECT_TRUE(tally->oddFacePairSegments.empty());
  EXPECT_TRUE(tally->oddSourceEdges.empty());
#endif
}

// A PARTIAL SAME-FACING COPLANAR OVERLAP IS TWENTY TRIANGLES, AND THE PARITY
// LAW SEES ONE END OF A TWO-ENDED BOUNDARY.
//
// THE CLASS. This is the residue `cru-claude-nextclass` named when it closed
// the rim-graze class one rung above, in
// `ABuriedWallGrazedOnlyOnItsOwnRimIsDroppedWhole`: a face exactly coplanar and
// SAME-FACING with the partner's, covering it only partially. It is the
// recorded open question about dropping a face WHOLE - a face can only be
// dropped whole, and no single face of the partner covers this one.
//
// THAT RUNG NO LONGER CARRIES THE RESIDUE, and this comment used to quote it as
// if it did. On 2026-09-03 the flat-edge-onto-a-coincident-same-facing-sheet
// repair made that pose resolve, its negative pin was turned over into its win
// fields, and the sentence quoted here stopped existing. The class below is
// still open on THIS witness; only the cross-reference was stale.
//
// THE WITNESS IT REDUCES. `reflex.ell.0` - `ReflexEllPart()` with `Cube(2)` at
// the origin, 40 triangles, 12 crossings - is the fewest-crossing failing pose
// in the ledger that is not already owned. It raises `kFacePairSegmentParity`
// with exactly two odd face pairs, `{3,6}` and `{10,14}`, and BOTH are exactly
// coplanar and SAME-FACING: `A`'s `z = 0` wall against `B`'s, and the mirror
// statement at `z = 2`.
//
// WHAT THE L WAS ACTUALLY CONTRIBUTING, which is why this rung is not an L.
// `ReflexEllPart()` is a UNION whose two cubes have coplanar `z = 0` faces, so
// the union re-triangulates that wall as a FAN around an interior vertex at
// `(4/3, 4/3)`. It is the FAN, not the reflex corner and not the off-grid
// coordinate, that makes the class: the fan's edges leave `B`'s footprint
// across its boundary, and the two triangles' boundaries cross TWICE. A square
// pyramid whose base carries a centre vertex has that feature in EIGHT
// triangles, on exact integer coordinates, with no union anywhere.
//
// WHY THE COUNT IS ODD, from the input's own coordinates. Two coplanar
// same-facing triangles that overlap in AREA have a boundary polygon whose
// sides alternate between the two triangles' edges, and the alternation points
// are the TWO places their boundaries cross. The parity law charges one point
// per retained crossing record, so the honest count for such a pair is TWO. At
// the witness one of the two is charged and the other is not: both producer
// records at the second crossing exist and are DROPPED, because the walk's
// inclusion does not change there (`atStep == 0`, so `Include(w, w+1)` reads
// the same on both sides) and a row that changes no inclusion never reaches the
// in-plane retention guard at all.
//
// THE HISTORICAL FLOOR IS REACHED AND IT IS SAID PLAINLY. Every smaller
// construction tried either RESOLVES (nested boxes at 24 triangles in four
// sizes; two tetrahedra with coplanar same-facing bases at 8; a tetrahedron
// inside this same pyramid at 12) or FAILS WITH A DIFFERENT CHARACTER (a
// six-triangle fanned tetrahedron against a four-triangle tetrahedron fails
// with ZERO odd face pairs; two tetrahedra slid within a shared face plane fail
// with ANTI-facing pairs). Twenty was the smallest shape with the old parity
// signature. That signature is closed; the current defect is below.
//
// *** SUPERSEDED 2026-09-03, AND IT IS NOT A SMALL DRIFT: THIS POSE RESOLVES
// TODAY, at volume 128/3 = its truth. The paragraph below describes a first
// divergence it no longer has, and "RE-DERIVED AT THIS TIP" was true of a tip
// from `cd1270d1`. Kept rather than deleted because the mechanism it names is
// still the right reading of the class - but the pose is now a PASSING
// counterexample, and five repair arms have been refused this week precisely
// because they take it back to no answer. Read the block above the pose for
// what it actually grades now. [[a-comment-can-be-false-the-day-it-is-written]]
//
// WHAT IT WAS TRUE OF. The retained fan-spoke rows
// on physical edges 12 and 51 both reach `AppendRowDelivery`'s collinear-rim
// election and both lose to the same cube-rim physical edge. The reciprocal
// cube-diagonal rows have `i12 == 0`, so they never call `AppendRowDelivery`:
// the election names a speaker that does not speak. Its first bad handoff is
// the field `InPlaneSecondEnd::rowDropped` (since deleted), consumed by
// `SegmentEndpoints::CutsItsEdge`; both required spoke cuts disappear and
// `kWholeEdgeInclusion` catches edge 12 with endpoint inclusion `(1,0)`.
//
// THE NARROW PROBE DOES NOT RETIRE THIS PIN. Electing a retained row when no
// reciprocal retained row exists removes `kWholeEdgeInclusion`, then this same
// witness raises at `kFaceBagsCloseIntoCycles`. The source-stated win is the
// whole published-solid bar: this witness answers within the volume band with
// genus and component count equal to its truth, while the one-change diagonal
// and lifted controls below keep doing the same. Moving the first raise is not
// the win.
/// Base `[0,4]^2` in `z = 0` FANNED around its centre `(2,2,0)`, apex
/// `(2,2,8)`. Every base normal is `(0,0,-8)`, so the base faces `-z` and the
/// four side normals point outward. Lifted to namespace scope from the witness
/// below so the self-isometry test uses THE SAME construction rather than a
/// second copy of it.
Manifold FanPyramid() {
  manifold::MeshGL64 m;
  m.numProp = 3;
  const vec3 v[6] = {{0, 0, 0}, {4, 0, 0}, {4, 4, 0},
                     {0, 4, 0}, {2, 2, 0}, {2, 2, 8}};
  for (const vec3& p : v)
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  const auto tri = [&m](uint64_t a, uint64_t b, uint64_t c) {
    m.triVerts.push_back(a);
    m.triVerts.push_back(b);
    m.triVerts.push_back(c);
  };
  tri(0, 4, 1);
  tri(1, 4, 2);
  tri(2, 4, 3);
  tri(3, 4, 0);
  tri(0, 1, 5);
  tri(1, 2, 5);
  tri(2, 3, 5);
  tri(3, 0, 5);
  return Manifold(m);
}

/// The SAME geometric pyramid with the base split by one DIAGONAL instead of a
/// centre fan. This changes only the base triangulation; the four side
/// triangles and every point of the solid are unchanged, and it carries no
/// vertex in the relative interior of the base facet.
Manifold DiagonalPyramid() {
  manifold::MeshGL64 md;
  md.numProp = 3;
  const vec3 v[5] = {{0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {0, 4, 0}, {2, 2, 8}};
  for (const vec3& p : v)
    for (const int k : {0, 1, 2}) md.vertProperties.push_back(p[k]);
  const auto dtri = [&md](uint64_t a, uint64_t b, uint64_t c) {
    md.triVerts.push_back(a);
    md.triVerts.push_back(b);
    md.triVerts.push_back(c);
  };
  dtri(0, 2, 1);
  dtri(0, 3, 2);
  dtri(0, 1, 4);
  dtri(1, 2, 4);
  dtri(2, 3, 4);
  dtri(3, 0, 4);
  return Manifold(md);
}

/// The 180-degree rotation about the `z` axis through `(2,2)`:
/// `(x,y,z) -> (4-x, 4-y, z)`. A PROPER rotation (determinant `+1`), exact in
/// binary64 on these coordinates, and a self-map of BOTH poses as point sets.
Manifold Rot180AboutTheFanCentre(const Manifold& m) {
  manifold::mat3x4 t(1.0);
  t[0] = vec3(-1, 0, 0);
  t[1] = vec3(0, -1, 0);
  t[2] = vec3(0, 0, 1);
  t[3] = vec3(4, 4, 0);
  return m.Transform(t);
}

/// The multiset of triangles named by their three corner POSITIONS, each
/// triangle entered at its smallest corner so a cyclic rotation of the corners
/// does not change the key. Orientation is preserved under a proper rotation,
/// so a cyclic key is the right one. Nothing here reads a vertex INDEX, which
/// is the whole point: two inputs with equal key multisets are the same solid
/// with the same tiling, however they are numbered.
std::multiset<std::string> TriangleKeysByPosition(const Impl& in) {
  std::multiset<std::string> out;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    std::array<vec3, 3> c;
    for (const int i : {0, 1, 2})
      c[i] = in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + i)];
    int lo = 0;
    for (const int i : {1, 2})
      if (std::make_tuple(c[i].x, c[i].y, c[i].z) <
          std::make_tuple(c[lo].x, c[lo].y, c[lo].z))
        lo = i;
    char buf[256];
    snprintf(buf, sizeof(buf), "%g,%g,%g|%g,%g,%g|%g,%g,%g", c[lo].x, c[lo].y,
             c[lo].z, c[(lo + 1) % 3].x, c[(lo + 1) % 3].y, c[(lo + 1) % 3].z,
             c[(lo + 2) % 3].x, c[(lo + 2) % 3].y, c[(lo + 2) % 3].z);
    out.insert(buf);
  }
  return out;
}

/// How many halfedges START at a DIFFERENT position in the two inputs under the
/// same index. Zero means the isometry renumbered nothing and any test built on
/// it grades nothing.
int HalfedgeStartPositionsThatMove(const Impl& a, const Impl& b) {
  int moved = 0;
  const size_t n = std::min(a.halfedge_.size(), b.halfedge_.size());
  for (size_t h = 0; h < n; ++h)
    if (a.vertPos_[a.halfedge_.Start(static_cast<int>(h))] !=
        b.vertPos_[b.halfedge_.Start(static_cast<int>(h))])
      ++moved;
  return moved;
}

TEST(MinReproWitness, APartialSameFacingCoplanarOverlapIsTwentyTriangles) {
  const Manifold pyramid = FanPyramid();
  const Manifold diagonalPyramid = DiagonalPyramid();

  // `B` is `[1,3]^2 x [0,2]`. Its `z = 0` wall is exactly coplanar and
  // same-facing with the pyramid's base, it contains the fan centre `(2,2)`
  // strictly, and the pyramid's cross-section at `z = 2` is `[0.5,3.5]^2`, so
  // `B` is entirely BURIED and the truth is the pyramid alone.
  //
  // *** THIS FIXTURE IS EASIER THAN ITS CLASS, AND IT HAS VETOED THREE REPAIRS.
  // Read this before treating a red here as a refutation.
  //
  // WHY IT SURVIVES, MEASURED RATHER THAN ARGUED. `B`'s bottom triangles read
  // FUSED and frag-dropped; the witness the class was reduced FROM -
  // `reflex.ell.0` (`ReflexPoses()` index 125, 40 faces / 12 RAW crossings / 12
  // walk-consumed) - reads NEITHER at the corresponding faces. The coplanar
  // fusion is what saves this pose, and this pose alone.
  //
  // AN EARLIER READING HERE WAS WRONG AND IS CORRECTED. `cru-claude-copdeliver`
  // measured both retained rows as along-rim and attributed that to a
  // triangulation diagonal through the fan centre `(2,2)`; I repeated it here.
  // `cru-claude-pairsub` then measured the fusion above AND found that this
  // pose's non-rim rows deliver THE SAME face pairs the witness does - so the
  // diagonal is not what separates them.
  // [[a-comment-can-be-false-the-day-it-is-written]]
  //
  // WHAT THE VETO COST. A label-side arm, a delivery-side arm, a retention-side
  // arm and a face-pair substitution were each refused because THIS pose went
  // to no answer - the owner's first failure condition, so the refusals were
  // right as far as they went. But a fixture easier than its class cannot
  // settle whether a rule is wrong or merely over-reaching, and that is the
  // question those refusals turned on.
  //
  // A HARDER VARIANT IS PROPOSED AND NOT BUILT - the same construction with `B`
  // at `Translate(1, 1.25, 0)`, still 20 triangles, still buried, truth
  // unchanged at `128/3` because moving a buried part inside the solid cannot
  // change the union. It reportedly raises `kFaceBagsCloseIntoCycles` at base,
  // and a new red is not a lane's to add. **NOTHING COMMITS IT AND NO TEST
  // EXISTS** - if you want it, build and measure it rather than citing this
  // paragraph. Its stated motivation was the diagonal reading corrected above,
  // so re-derive whether it is the right variant before spending on it.
  // See `cru-claude-copdeliver-notebook.md` and
  // `cru-claude-pairsub-notebook.md`.
  const b3pose::Pose pose{
      "pyr.fan.partial.coplanar",
      {{pyramid, false},
       {Manifold::Cube(vec3(2)).Translate(vec3(1, 1, 0)), false}}};
  const Impl in = b3pose::PoseInput(pose);

  // THE SHAPE IS WHAT THE COMMENT SAYS, asserted rather than assumed.
  EXPECT_EQ(in.NumTri(), 20u);
  EXPECT_EQ(Crossings(in), 14u);
  // THE FAN EXISTS. Without an interior vertex on the shared plane there is no
  // second boundary crossing and the class does not arise.
  EXPECT_TRUE(HasEdge(in, vec3(2, 2, 0), vec3(0, 0, 0)));
  EXPECT_TRUE(HasEdge(in, vec3(2, 2, 0), vec3(4, 4, 0)));
  // AND `B` IS BURIED, so the truth is the pyramid's own volume.
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_EQ(rec.truthVolume, 128.0 / 3.0);

  // ANTI-VACUITY, FOUR WAYS, and each grades in EVERY build.
  // (1) The pyramid ALONE resolves, so the fan is not itself a defect.
  const b3pose::Pose alone{"pyr.fan.alone", {{pyramid, false}}};
  const b3pose::PoseRecord aloneRec = b3pose::RunPose(alone);
  EXPECT_TRUE(MeetsTheBar(aloneRec));
  EXPECT_EQ(aloneRec.genus, aloneRec.truthGenus);
  EXPECT_EQ(aloneRec.components, aloneRec.truthComponents);
  // (2) Keep the same two solids, burial and same-facing coplanar contact, and
  // change only the base triangulation from a centre fan to one diagonal.
  const b3pose::Pose diagonal{
      "pyr.diag.partial.coplanar",
      {{diagonalPyramid, false},
       {Manifold::Cube(vec3(2)).Translate(vec3(1, 1, 0)), false}}};
  const Impl diagonalIn = b3pose::PoseInput(diagonal);
  EXPECT_EQ(Crossings(diagonalIn), 8u);
  const b3pose::PoseRecord diagonalRec = b3pose::RunPose(diagonal);
  EXPECT_EQ(diagonalRec.truthVolume, 128.0 / 3.0);
  EXPECT_TRUE(MeetsTheBar(diagonalRec));
  EXPECT_EQ(diagonalRec.genus, diagonalRec.truthGenus);
  EXPECT_EQ(diagonalRec.components, diagonalRec.truthComponents);
  // (3) Change exactly one coordinate: lift B from z = 0 to z = 1. Its top is
  // z = 3, where the pyramid section is [0.75,3.25]^2, so the same cube is
  // still entirely buried. Only the coplanar base contact is gone.
  const b3pose::Pose lifted{
      "pyr.fan.partial.coplanar.lifted",
      {{pyramid, false},
       {Manifold::Cube(vec3(2)).Translate(vec3(1, 1, 1)), false}}};
  const b3pose::PoseRecord liftedRec = b3pose::RunPose(lifted);
  EXPECT_EQ(Crossings(b3pose::PoseInput(lifted)), 0u);
  EXPECT_EQ(liftedRec.truthVolume, 128.0 / 3.0);
  EXPECT_TRUE(MeetsTheBar(liftedRec));
  EXPECT_EQ(liftedRec.genus, liftedRec.truthGenus);
  EXPECT_EQ(liftedRec.components, liftedRec.truthComponents);
  // (4) The same two parts pulled apart, so nothing is shared and nothing is
  // buried. A change that makes this class fire everywhere reds here.
  const b3pose::Pose apart{
      "pyr.fan.partial.coplanar.apart",
      {{pyramid, false},
       {Manifold::Cube(vec3(2)).Translate(vec3(20, 20, 20)), false}}};
  const b3pose::PoseRecord apartRec = b3pose::RunPose(apart);
  EXPECT_TRUE(MeetsTheBar(apartRec));
  EXPECT_EQ(apartRec.genus, apartRec.truthGenus);
  EXPECT_EQ(apartRec.components, apartRec.truthComponents);

  // THE POSE ITSELF RESOLVES. Its same-facing partial-overlap handoff closes
  // into the expected six-triangle solid at the exact truth volume.
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);

#if defined(MANIFOLD_DEBUG)
  // This assertion-build diagnostic remains empty after the repair. The tally
  // itself is debug-only; the correctness assertions above run in every build.
  manifold::ParityTally tally;
  bool resolved = false;
  b3pose::RunCatchingAssertion(
      [&] { manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally); });
  ASSERT_TRUE(tally.has_value());
  EXPECT_TRUE(tally->oddSourceEdges.empty());
  EXPECT_EQ(tally->oddFacePairSegments.size(), 0u);
  const auto crossOf = [&in](int t) {
    const vec3 a = in.vertPos_[in.halfedge_.Start(3 * t + 0)];
    const vec3 b = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
    const vec3 c = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
    return la::cross(b - a, c - a);
  };
  for (const std::pair<int, int>& pr : tally->oddFacePairSegments) {
    const vec3 n1 = crossOf(pr.first);
    const vec3 n2 = crossOf(pr.second);
    // Exact: the two faces lie in ONE plane and point the SAME way. No
    // tolerance, no band - these are integer coordinates and the cross products
    // are exact in binary64 at this magnitude.
    EXPECT_EQ(la::length(la::cross(n1, n2)), 0.0)
        << "pair {" << pr.first << "," << pr.second << "} is not coplanar";
    EXPECT_GT(la::dot(n1, n2), 0.0)
        << "pair {" << pr.first << "," << pr.second << "} is not same-facing";
  }
#endif
}

// THE SELF-INTERSECTING ONE-COORDINATE CONTROL FOR THE SIX-TRIANGLE FLOOR.
// Relative to `bicone.face`, only the inner apex y changes, from 0 to -1/16.
// Unlike the committed interior control, this one still has a crossing: the
// inner cone passes transversely through an outer face. Its success therefore
// separates self-intersection itself from the contained anti-parallel face
// contact at y = 0. It also records WHY this control passes: the one crossing
// is processed into a closed, topologically correct solid at the truth volume,
// rather than disappearing from the input.
TEST(MinReproWitness, TheOneCoordinateTransverseSixTriangleControlResolves) {
  const b3pose::Pose pose = SixTriangleBicone("bicone.y-minus-one-sixteenth",
                                              vec3(0.5, -0.0625, -2.0));
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 6u);
  EXPECT_EQ(in.NumVert(), 5u);
  EXPECT_EQ(Crossings(in), 1u);

  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.numTri, 6);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
}

// AN EXACT SELF-ISOMETRY IS A NUMBERING LEVER THAT COSTS NO FAR SOLID -
// `cru-claude-fancentre` built it, `cru-claude-namedend` re-derived it and
// priced committing it, and `cru-claude-evenblind` commits the two arms that
// are GREEN. The arm that is RED is deliberately absent and is named below.
//
// WHAT IT IS. `(x,y,z) -> (4-x, 4-y, z)` is a PROPER rotation - determinant
// `+1`, so it is not a mirror - about the `z` axis through `(2,2)`. On these
// coordinates it is exact in binary64. It maps BOTH parts of both poses onto
// themselves as point sets, so it is the SAME SOLID with the SAME TILING.
//
// WHY IT RENUMBERS ANYWAY, which is what makes it an instrument. `SortGeometry`
// Morton-sorts vertices by POSITION, the bounding box is invariant here, and
// Morton order is not rotation-equivariant - so the same triangles arrive under
// different indices. `cru-claude-cruxcheck` recorded that a part-order swap, a
// reversed triangle list and a whole-pose translation all give ZERO index
// differences and concluded the bounding box is the only numbering lever there
// is; that is true of RENUMBERINGS and false in general, because this map MOVES
// vertices onto other vertices of the same set.
//
// WHAT THIS TEST ASSERTS, AND WHAT IT DELIBERATELY DOES NOT.
//   * The map is a self-map of both tilings, keyed by corner POSITIONS only.
//   * It really does renumber, in both tilings. Without this the two arms below
//     would be the same run twice and would grade nothing.
//   * The DIAGONAL tiling resolves at its exact truth at BOTH numberings. That
//     is the control: the operator is not numbering-fragile on this solid, it
//     is numbering-fragile on the FAN tiling of it.
//   * `pyr.fan.partial.coplanar.rot180` is NOT asserted here. It fails today at
//     `kFaceBagsCloseIntoCycles`, exactly as
//     `APartialSameFacingCoplanarOverlapIsTwentyTriangles` above fails at the
//     home numbering - it is the SAME pose at a second numbering, not a second
//     defect - and a new standing red is an owner call under lane-preamble
//     8.855, not a lane's to add. It is also not pinned as EXPECTED-to-fail:
//     a test that asserts today's failure reads green while the defect is live
//     ([[a-gate-that-pins-a-failure-reads-green-while-the-defect-is-live]]).
//     The fan is graded by the fixture above and by the pose ledger.
TEST(MinReproWitness,
     AnExactSelfIsometryRenumbersBothTilingsAndTheDiagonalHolds) {
  const b3pose::Pose diagHome{
      "pyr.diag.partial.coplanar",
      {{DiagonalPyramid(), false},
       {Manifold::Cube(vec3(2)).Translate(vec3(1, 1, 0)), false}}};
  const b3pose::Pose diagRot{
      "pyr.diag.partial.coplanar.rot180",
      {{Rot180AboutTheFanCentre(DiagonalPyramid()), false},
       {Rot180AboutTheFanCentre(
            Manifold::Cube(vec3(2)).Translate(vec3(1, 1, 0))),
        false}}};
  const b3pose::Pose fanHome{
      "pyr.fan.partial.coplanar",
      {{FanPyramid(), false},
       {Manifold::Cube(vec3(2)).Translate(vec3(1, 1, 0)), false}}};
  const b3pose::Pose fanRot{
      "pyr.fan.partial.coplanar.rot180",
      {{Rot180AboutTheFanCentre(FanPyramid()), false},
       {Rot180AboutTheFanCentre(
            Manifold::Cube(vec3(2)).Translate(vec3(1, 1, 0))),
        false}}};

  const Impl fanIn = b3pose::PoseInput(fanHome);
  const Impl fanRotIn = b3pose::PoseInput(fanRot);
  const Impl diagIn = b3pose::PoseInput(diagHome);
  const Impl diagRotIn = b3pose::PoseInput(diagRot);

  // (1) IT IS A SELF-MAP OF BOTH TILINGS - same solid, same tiling, same size.
  EXPECT_EQ(fanIn.NumTri(), fanRotIn.NumTri());
  EXPECT_EQ(fanIn.NumVert(), fanRotIn.NumVert());
  EXPECT_EQ(TriangleKeysByPosition(fanIn), TriangleKeysByPosition(fanRotIn));
  EXPECT_EQ(diagIn.NumTri(), diagRotIn.NumTri());
  EXPECT_EQ(diagIn.NumVert(), diagRotIn.NumVert());
  EXPECT_EQ(TriangleKeysByPosition(diagIn), TriangleKeysByPosition(diagRotIn));
  // The bounding box is invariant, which is why this is not the lever
  // `cru-claude-cruxcheck` already had.
  EXPECT_EQ(fanIn.bBox_.min, fanRotIn.bBox_.min);
  EXPECT_EQ(fanIn.bBox_.max, fanRotIn.bBox_.max);

  // (2) ANTI-VACUITY: it renumbers. Measured 12 of 60 and 18 of 54 on
  // 2026-09-07; the assertion is `> 0` because the COUNT is a fact about
  // Morton order and the LEVER is the only thing this test needs.
  EXPECT_GT(HalfedgeStartPositionsThatMove(fanIn, fanRotIn), 0);
  EXPECT_GT(HalfedgeStartPositionsThatMove(diagIn, diagRotIn), 0);

  // (3) THE CONTROL: the DIAGONAL tiling of the same solid answers at its exact
  // truth under BOTH numberings.
  //
  // (4) AND THE FAN TILING NOW DOES TOO, WHICH IS THE ARM THIS TEST WAS LANDED
  // WITHOUT. `cru-claude-evenblind` left `pyr.fan.partial.coplanar.rot180` out
  // on 2026-09-07 because it FAILED - asserting it would have added a standing
  // red, and pinning today's failure instead reads green while the defect is
  // live. `cru-claude-breaker` closed it the same day: the fan hub is a
  // TESSELLATION vertex that only a symmetry-breaking rule can hand to exactly
  // one of the two source edges meeting there, and
  // `InPlaneClipEndIsAnOwnedFlatStarVertex` (since deleted) was that rule.
  // **This arm is the whole point of the isometry**: the two tilings are the
  // same solid and the fan's answer was numbering luck, so it is the fan under
  // the ROTATION that grades the repair rather than the fan at home.
  //
  // ANTI-VACUITY: with the ownership predicate forced to `false` both fan cells
  // red at `MeetsTheBar` and at `volume` (`0` against `42.666666666666664`),
  // and the diagonal control stays green - so this arm reads the rule and the
  // control reads something else.
  for (const b3pose::Pose& pose : {diagHome, diagRot, fanHome, fanRot}) {
    const b3pose::PoseRecord rec = b3pose::RunPose(pose);
    EXPECT_EQ(rec.truthVolume, 128.0 / 3.0) << pose.name;
    EXPECT_TRUE(MeetsTheBar(rec)) << pose.name << " " << rec.raisedAt;
    EXPECT_EQ(rec.volume, rec.truthVolume) << pose.name;
    EXPECT_EQ(rec.genus, rec.truthGenus) << pose.name;
    EXPECT_EQ(rec.components, rec.truthComponents) << pose.name;
  }
}

// ---------------------------------------------------------------------------
// A HARDER KILL FOR THE RECORD RULE THAN `cru-claude-touchideate`'s -
// `cru-claude-secondreader`, 2026-09-08.
//
// `SecondReaderKill.Ladder` below is env gated `B3_SR_KILL` and only PRINTS -
// it is the dissection tool. The two `TEST`s under it are NOT gated and are
// what grades: they pin the two witnesses this lane built and the refutation
// they carry, so the direction cannot be re-proposed without reding them.
// A dissection log of the record sets and the winding-oracle readings is at
// `.claude/lane-reports/cru-claude-secondreader-notebook.md` entry 4, and the
// probe that produced them is held at
// `.claude/lane-reports/cru-claude-secondreader-probe.patch`.
//
// THE RULE UNDER ATTACK: *at a source vertex carrying at least one endpoint
// record, an UNCUT incident source edge attaches a copy there iff it carries
// one itself* - where "an endpoint record" is a crossing record whose
// `SourceEndInFacePlane` (since deleted) names that vertex.
//
// THE PREMISE THAT SURVIVED THE FIRST KILL, stated so this one can attack it:
// a per-face SIGN test over-attaches at a reflex crease and the record does
// not, *because the producer intersects BOUNDED TRIANGLES rather than planes*,
// so the record is a fact about the partner's SOLID. That premise says nothing
// about (a) a partner element that is a triangulation DIAGONAL rather than a
// crease, (b) a partner VERTEX, where several partner faces meet, (c) an edge
// BOTH of whose ends touch the partner, or (d) an edge leaving ALONG a partner
// face. Each rung below is one of those.
//
// THE TRUTH INSTRUMENT IS NOT THE RULE'S OWN EVIDENCE. Every rung is graded
// against `cru-claude-wminusalong`'s `B3_WMA` oracle, which samples the shipped
// ray count `Impl::PointWinding` inside the open triangle hugging the halfedge
// near its start and reads `i03e[he] = [wMinusAlong(he) == 1]`. That oracle was
// validated three ways by its own lane (stable over three magnitudes at 90 of
// 90 halfedges; equal to `faceW` at every centroid and on every uncut face;
// equal to the walk at 20 of 20 arriving walked halfedges). It knows nothing
// about crossing records, so a rung where the record set and the oracle
// disagree is a KILL and not a tautology.
// ---------------------------------------------------------------------------
namespace secondreader {

using manifold::MeshGL64;

// A BOX BUILT BY HAND SO THE TILING OF ITS TOP FACE IS UNDER MY CONTROL.
// `Manifold::Cube` picks its own diagonals and this whole question is about
// WHICH partner element the touching vertex lands on, so the diagonal has to be
// named rather than inherited. The top face `y = hi.y` is split by the diagonal
// `(lo.x, hi.y, lo.z) - (hi.x, hi.y, hi.z)`, whose two faces are exactly
// coplanar and SAME-FACING - a triangulation diagonal, not a crease.
Manifold HandBox(vec3 lo, vec3 hi) {
  MeshGL64 mesh;
  mesh.numProp = 3;
  const vec3 v[8] = {{lo.x, lo.y, lo.z}, {hi.x, lo.y, lo.z}, {hi.x, lo.y, hi.z},
                     {lo.x, lo.y, hi.z}, {lo.x, hi.y, lo.z}, {hi.x, hi.y, lo.z},
                     {hi.x, hi.y, hi.z}, {lo.x, hi.y, hi.z}};
  for (const vec3& p : v)
    mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
  mesh.triVerts = {0, 1, 2, 0, 2, 3,   // y = lo, -y
                   4, 7, 6, 4, 6, 5,   // y = hi, +y, DIAGONAL 4-6
                   0, 4, 5, 0, 5, 1,   // z = lo, -z
                   1, 5, 6, 1, 6, 2,   // x = hi, +x
                   2, 6, 7, 2, 7, 3,   // z = hi, +z
                   3, 7, 4, 3, 4, 0};  // x = lo, -x
  return Manifold(mesh);
}

// A TETRAHEDRON ON FOUR NAMED POINTS, in the orientation `PartAStraddle` and
// `PartACorner` already use. Both of those record the trap: the triangle
// pattern `{0,1,2, 0,3,1, 0,2,3, 1,3,2}` is outward exactly when
// `det(v1-v0, v2-v0, v3-v0)` is NEGATIVE, and an inside-out shell publishes a
// negative truth volume whose `bar` grades nothing. Every call below states its
// determinant in a comment and the ladder prints each part alone, so a sign
// slip shows up as a negative `vol` on an `alone` rung rather than as a
// mysterious failure.
Manifold Tet(vec3 v0, vec3 v1, vec3 v2, vec3 v3) {
  MeshGL64 mesh;
  mesh.numProp = 3;
  for (const vec3& p : {v0, v1, v2, v3})
    mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
  mesh.triVerts = {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2};
  return Manifold(mesh);
}

// THE ONE CRITERION THE TWO PINS BELOW GRADE ON, and it is the ladder's own
// `bar` column rather than a second spelling: `MeetsTheBar` is
// `resolved && !wrong`, so a wrong solid already reads false and a pose that
// raises reads false too.
bool Resolves(const std::vector<Manifold>& parts) {
  b3pose::Pose pose;
  pose.name = "resolves";
  for (const Manifold& m : parts) pose.parts.push_back({m, false, 0});
  return MeetsTheBar(b3pose::RunPose(pose));
}

void KRow(const char* name, const std::vector<Manifold>& parts) {
  b3pose::Pose pose;
  pose.name = name;
  for (const Manifold& m : parts) pose.parts.push_back({m, false, 0});
  const Impl in = b3pose::PoseInput(pose);
  const b3pose::PoseRecord rec = b3pose::RunPose(pose);
  std::string at = rec.raisedAt;
  const size_t f = at.find("is false: ");
  if (f != std::string::npos) {
    const size_t b = f + 10;
    at = at.substr(b, at.find(':', b) - b);
  } else if (!at.empty()) {
    const size_t b = at.rfind("): ");
    at = b == std::string::npos ? at : at.substr(b + 3, 40);
  }
  printf(
      "SRKILL %-24s faces=%3zu crossings=%3zu bar=%d vol=%.10g truth=%.10g "
      "sym=%.3g at=%s\n",
      name, in.NumTri(), Crossings(in), MeetsTheBar(rec) ? 1 : 0, rec.volume,
      rec.truthVolume, rec.symmetricDifference, at.c_str());
}

}  // namespace secondreader

TEST(SecondReaderKill, Ladder) {
  if (getenv("B3_SR_KILL") == nullptr) GTEST_SKIP();
  using namespace secondreader;
  const double e = 0.00390625;  // 2^-8
  const Manifold box = HandBox(vec3(0, 0, 0), vec3(4, 2, 4));

  // ANTI-VACUITY FIRST, so no rung below is read in a build where nothing
  // works.
  KRow("box.alone", {box});

  // ------------------------------------------------------------------ K1
  // THE PARTNER ELEMENT IS A TRIANGULATION DIAGONAL, NOT A CREASE.
  // `p = (1,2,1)` is on the box's top diagonal `(0,2,0)-(4,2,4)` at parameter
  // 1/4, in its relative interior. `A` straddles: two edges out of `p` rise
  // above `y = 2` (out of the box) and one drops to `(1,1,1)` (inside it).
  // det((-1,1,1),(2,1,-1),(0,-1,0)) = -1 < 0.
  // TRUTH AT `p`: 1 for `p->(0,3,2)`, 1 for `p->(3,3,0)`, 0 for `p->(1,1,1)`.
  KRow("K1.flatdiag.straddle",
       {Tet(vec3(1, 2, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)), box});
  KRow("K1.flatdiag.straddle.off",
       {Tet(vec3(1, 2 + e, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)),
        box});
  KRow("K1.A.alone",
       {Tet(vec3(1, 2, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1))});

  // K1b - THE SAME PARTNER, A CONE THAT ONLY TOUCHES. Every edge out of `p`
  // rises, so the truth is 1,1,1 and the rule must change nothing.
  // det((2,1,-1),(-1,1,1),(0,2,0)) = -2 < 0.
  KRow("K1b.flatdiag.touch",
       {Tet(vec3(1, 2, 1), vec3(3, 3, 0), vec3(0, 3, 2), vec3(1, 4, 1)), box});
  KRow("K1b.A.alone",
       {Tet(vec3(1, 2, 1), vec3(3, 3, 0), vec3(0, 3, 2), vec3(1, 4, 1))});

  // K1c - THE INTERIOR OF A TOP TRIANGLE, neither a crease nor a diagonal.
  // `(1,2,2)` has `x < z`, so it is strictly inside the box's `(4,7,6)` half.
  // det((-1,1,0),(2,1,-2),(0,-1,0)) = +2, so the FIRST TWO ARGUMENTS ARE
  // SWAPPED: det((2,1,-2),(-1,1,0),(0,-1,0)) = -2 < 0. The first spelling
  // published `truth = -0.3333` on its own `alone` rung, which is exactly the
  // inside-out trap `PartACorner`'s header records, caught on the truth column
  // rather than by reading the determinant twice.
  KRow("K1c.faceinterior.straddle",
       {Tet(vec3(1, 2, 2), vec3(3, 3, 0), vec3(0, 3, 2), vec3(1, 1, 2)), box});
  KRow("K1c.faceinterior.straddle.off",
       {Tet(vec3(1, 2 + e, 2), vec3(3, 3, 0), vec3(0, 3, 2), vec3(1, 1, 2)),
        box});
  KRow("K1c.A.alone",
       {Tet(vec3(1, 2, 2), vec3(3, 3, 0), vec3(0, 3, 2), vec3(1, 1, 2))});

  // ------------------------------------------------------------------ K3
  // THE TOUCHING VERTEX IS A PARTNER VERTEX. `p = (4,2,4)` is the box's own
  // corner, where SIX of its faces meet, so "the record is a fact about the
  // partner's solid because the producer intersects bounded triangles" is at
  // its weakest - every incident triangle has `p` on its rim.
  // det((1,1,0),(-1,1,1),(-2,-1,-2)) = -5 < 0.
  // TRUTH AT `p`: 1 for `p->(5,3,4)`, 1 for `p->(3,3,5)`, 0 for `p->(2,1,2)`.
  KRow("K3.partnervertex",
       {Tet(vec3(4, 2, 4), vec3(5, 3, 4), vec3(3, 3, 5), vec3(2, 1, 2)), box});
  KRow("K3.partnervertex.off",
       {Tet(vec3(4, 2 + e, 4), vec3(5, 3, 4), vec3(3, 3, 5), vec3(2, 1, 2)),
        box});
  KRow("K3.A.alone",
       {Tet(vec3(4, 2, 4), vec3(5, 3, 4), vec3(3, 3, 5), vec3(2, 1, 2))});

  // ------------------------------------------------------------------ K4
  // AN UNCUT EDGE BOTH OF WHOSE ENDS TOUCH THE PARTNER, BURIED BETWEEN THEM.
  // `p1 = (1,2,2)` is strictly inside the box's top `(4,7,6)` triangle and
  // `p2 = (0,1,1)` is strictly inside its `x = 0` `(3,4,0)` triangle. The open
  // segment between them has `x in (0,1)`, `y in (1,2)`, `z in (1,2)` - every
  // coordinate strictly inside the box - so the edge carries NO crossing and
  // BOTH its ends are touching vertices. This is the shape
  // `cru-claude-touchideate`'s own P4 named and did not build.
  // det((-1,-1,-1),(1,2,0),(-3,-1,-1)) = -4 < 0.
  // TRUTH: `p1->p2` is 0 at BOTH ends. `p1->(2,4,2)` is 1 (it rises out of the
  // box); `p1->(-2,1,1)` is 0 (it drops into it); `p2->(-2,1,1)` is 1 (it
  // leaves through `x = 0`); `p2->(2,4,2)` is 0 (it runs into the box).
  KRow("K4.bothends.buried",
       {Tet(vec3(1, 2, 2), vec3(0, 1, 1), vec3(2, 4, 2), vec3(-2, 1, 1)), box});
  KRow("K4.bothends.buried.off", {Tet(vec3(1, 2 + e, 2), vec3(0 - e, 1, 1),
                                      vec3(2, 4, 2), vec3(-2, 1, 1)),
                                  box});
  KRow("K4.A.alone",
       {Tet(vec3(1, 2, 2), vec3(0, 1, 1), vec3(2, 4, 2), vec3(-2, 1, 1))});

  // ------------------------------------------------------------------ K5
  // THE EDGE OUT OF THE TOUCHING VERTEX RUNS ALONG THE PARTNER'S FACE. `p` and
  // `s` both lie in the box's top plane, so the edge `p-s` is IN it, and the
  // two faces of `A` sharing that edge lie on OPPOSITE sides of it - one above
  // the box, one inside it. `cru-claude-wminusalong`'s P6 said a `3 * NumTri`
  // per-halfedge value stores only one of the two faces' answers at each end
  // and that none of its three shapes exercised the case. This one does.
  // det((2,0,0),(1,2,0),(1,-2,0)) is ZERO - `p, s, q, r` would be coplanar in
  // `z`, so `q` and `r` are moved off it: `q = (2,4,3)`, `r = (2,0,1)`.
  // det((2,0,0),(1,2,1),(1,-2,-1)) = 2*(2*(-1) - 1*(-2)) = 0 as well, so
  // `r = (2,0,3)`: det((2,0,0),(1,2,1),(1,-2,1)) = 2*(2*1 - 1*(-2)) = 8 > 0,
  // and the first two arguments are swapped to make it negative.
  // TRUTH AT `p` ALONG `p->s`: it depends on WHICH of the two faces is asked -
  // above the plane the winding is 1 and below it is 2 - which is the point.
  KRow("K5.inplane.leave",
       {Tet(vec3(1, 2, 2), vec3(2, 4, 3), vec3(3, 2, 2), vec3(2, 0, 3)), box});
  KRow("K5.inplane.leave.off",
       {Tet(vec3(1, 2 + e, 2), vec3(2, 4, 3), vec3(3, 2 + e, 2), vec3(2, 0, 3)),
        box});
  KRow("K5.A.alone",
       {Tet(vec3(1, 2, 2), vec3(2, 4, 3), vec3(3, 2, 2), vec3(2, 0, 3))});

  // ------------------------------------------------------------------ K2
  // ONE TOUCHING VERTEX, TWO PARTNERS. `p = (1,2,1)` is on the lower box's top
  // diagonal AND on the `x = 1` wall of a second box occupying `x > 1` above
  // it. One partner's record must not authorise a direction the other buries.
  // The straddling tet is K1's, whose three edges out of `p` go to `(0,3,2)`
  // (above the lower box, and `x < 1` so outside the upper one - TRUTH 1),
  // `(3,3,0)` (above the lower box but `x > 1`, INSIDE the upper one - TRUTH
  // 0) and `(1,1,1)` (inside the lower box - TRUTH 0).
  KRow("K2.twopartners",
       {Tet(vec3(1, 2, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)), box,
        HandBox(vec3(1, 2, -1), vec3(5, 4, 3))});
  KRow("K2.upper.alone", {HandBox(vec3(1, 2, -1), vec3(5, 4, 3))});
  // K2's ANTI-VACUITY. `p` moved 2^-8 in `-x` and `-y` is strictly inside the
  // lower box and strictly outside the upper one, so the incidence is gone;
  // moved 2^-8 in `+x` and `+y` it is strictly inside the upper one. If the
  // pose still fails at both, the touching vertex is not the variable.
  KRow("K2.twopartners.off.in",
       {Tet(vec3(1 - e, 2 - e, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)),
        box, HandBox(vec3(1, 2, -1), vec3(5, 4, 3))});
  KRow("K2.twopartners.off.up",
       {Tet(vec3(1 + e, 2 + e, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)),
        box, HandBox(vec3(1, 2, -1), vec3(5, 4, 3))});
  // AND THE SAME THREE PARTS WITH THE UPPER BOX MOVED OFF `p` ALTOGETHER, so
  // only the lower partner touches: this is K1 with a bystander, and K1's own
  // record set is the prediction.
  KRow("K2.oneparter.plus.bystander",
       {Tet(vec3(1, 2, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)), box,
        HandBox(vec3(1 + e, 2 + e, -1), vec3(5, 4, 3))});

  // ------------------------------------------------------------------ K6
  // THE SAME KILL AS K2 WITH EVERY CONFOUND REMOVED, AND IT IS THE ONE TO
  // READ. K2's two boxes share the plane `y = 2` over a whole quadrilateral, so
  // its own displaced controls fail too and it cannot say what its failure is
  // about. Here the second partner is a box that STRICTLY CONTAINS `p` in its
  // interior and shares NO plane with either the box or `A`:
  // `(-1,1.5,-1)..(2.5,3.5,2.5)` against the box's `x,z in {0,4}`,
  // `y in {0,2}`. `p = (1,2,1)` is strictly inside it on all three axes.
  //
  // SO `p` IS BURIED AND EVERY EDGE OUT OF IT IS BURIED, `wMinus[p] = 2`,
  // `i03[p] = 0`, AND TODAY'S ANSWER AT `p` IS ALREADY RIGHT. The two edges
  // that rise out of the box still carry their endpoint records against it -
  // the record is a PAIR-LOCAL certificate about one partner and cannot know
  // about the other - so the rule fires and turns a correct 0 into a 1 on both.
  // That is the non-avoidance direction, which is the only kind of control that
  // catches an over-broad repair.
  const Manifold cover = HandBox(vec3(-1, 1.5, -1), vec3(2.5, 3.5, 2.5));
  KRow("K6.buried.p.covered",
       {Tet(vec3(1, 2, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)), box,
        cover});
  KRow("K6.cover.alone", {cover});
  KRow("K6.cover.and.box", {box, cover});
  // The incidence destroyed, the cover kept: `p` off the box's diagonal.
  KRow("K6.buried.p.covered.off",
       {Tet(vec3(1, 2 + e, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)),
        box, cover});

  // ------------------------------------------------------------- K7, K7b
  // K6 WITH THE TOUCHING ELEMENT MOVED FROM THE FLAT DIAGONAL TO A CREASE, so
  // the same kill reaches the `EdgeEndAtFaceIsNoTransition`-KEYED spelling on a
  // pose whose every control resolves. `p = (1,2,0)` is in the relative
  // interior of the box's top RIM edge `(0,2,0)-(4,2,0)`, the crease between
  // its `+y` top and its `-z` wall - not coplanar, so `HalfedgeIsFlat` is false
  // and the predicate's last line answers TRUE.
  // det((-1,1,1),(2,1,1),(0,-1,1)) = -6 < 0.
  // K7 IS THE SINGLE-PARTNER CONTROL and its truth at `p` is 1, 1, 0.
  const Manifold rimA =
      Tet(vec3(1, 2, 0), vec3(0, 3, 1), vec3(3, 3, 1), vec3(1, 1, 1));
  KRow("K7.crease.straddle", {rimA, box});
  KRow("K7.crease.straddle.off",
       {Tet(vec3(1, 2 + e, 0), vec3(0, 3, 1), vec3(3, 3, 1), vec3(1, 1, 1)),
        box});
  KRow("K7.A.alone", {rimA});
  // K7b - THE SAME THING BURIED. The cover `(0.25,1.5,-1.5)..(2.25,3.5,0.75)`
  // strictly contains `p` on all three axes and none of its six plane constants
  // is a coordinate of `A` or of the box, so it shares no plane with either.
  // TRUTH AT `p` BECOMES 0 ON ALL THREE EDGES while the two records against the
  // box are untouched - `EdgeEndAtFaceIsNoTransition` is a function of
  // `(in, he, face)` and the cover contributes no face whose plane contains
  // `p`.
  const Manifold rimCover =
      HandBox(vec3(0.25, 1.5, -1.5), vec3(2.25, 3.5, 0.75));
  KRow("K7b.crease.covered", {rimA, box, rimCover});
  KRow("K7b.cover.alone", {rimCover});
  KRow("K7b.cover.and.box", {box, rimCover});
  KRow("K7b.cover.and.A", {rimA, rimCover});
  KRow("K7b.crease.covered.off",
       {Tet(vec3(1, 2 + e, 0), vec3(0, 3, 1), vec3(3, 3, 1), vec3(1, 1, 1)),
        box, rimCover});
}

// THE REFUTATION, PINNED RATHER THAN ONLY PRINTED.
//
// THE RULE: *at a source vertex carrying at least one endpoint record, an
// UNCUT incident source edge attaches an output copy there iff it carries one
// itself* - `cru-claude-touchideate`'s D1, which survived a reflex-partner kill
// at five shapes.
//
// WHAT REFUTES IT: a THIRD solid that strictly contains the touching point.
// The point is then buried, `i03` is 0 and that is CORRECT, and the two edges
// that rise out of the FIRST partner still carry their endpoint records against
// it - a crossing record is a PAIR-LOCAL certificate about one face and cannot
// know about a partner it never crosses. A partner that buries the point has no
// face whose plane contains it, so `SourceEndInFacePlane` (since deleted)
// names nothing for any
// of its faces and no row against it can exist. The rule reads that absence as
// "no obstruction" and turns two right answers into wrong ones.
//
// *** THIS TEST PINS TODAY'S WRONG STATE ON THE TRIPLE AND THE RIGHT ONE ON
// *** EVERY PAIR. WHEN THE TRIPLE STARTS RESOLVING THIS TEST REDS, AND THAT RED
// *** IS THE POINT - IT MEANS THE CLASS HAS BEEN CLOSED, NOT THAT SOMETHING
// *** BROKE. Re-point it then; do not weaken it.
//
// THE ANTI-VACUITY IS IN BOTH DIRECTIONS AND IT IS WHAT MAKES THE PIN MEAN
// ANYTHING: all three PAIRS of the three parts resolve at their exact truth
// with a zero symmetric difference, and displacing the touching vertex by
// `2^-8` - one grid step of the family, keeping all three parts - resolves at
// exact truth too. So the failure is the incidence and nothing else.
TEST(TouchingVertexClass, ABuryingThirdPartRefutesTheEndpointRecordRule) {
  using namespace secondreader;
  const double e = 0.00390625;  // 2^-8
  const Manifold box = HandBox(vec3(0, 0, 0), vec3(4, 2, 4));
  // `p = (1,2,0)` is in the relative interior of the box's top RIM edge
  // `(0,2,0)-(4,2,0)`, the CREASE between its `+y` top and its `-z` wall - so
  // the two records at `p` read `EdgeEndAtFaceIsNoTransition` TRUE and the kill
  // reaches that spelling of the rule as well as the record-existence one.
  // det((-1,1,1),(2,1,1),(0,-1,1)) = -6 < 0, the sign `Tet`'s pattern needs.
  const Manifold a =
      Tet(vec3(1, 2, 0), vec3(0, 3, 1), vec3(3, 3, 1), vec3(1, 1, 1));
  const Manifold aOff =
      Tet(vec3(1, 2 + e, 0), vec3(0, 3, 1), vec3(3, 3, 1), vec3(1, 1, 1));
  // Strictly contains `p` on all three axes, and not one of its six plane
  // constants is a coordinate of `a` or of `box`, so it shares no plane with
  // either.
  const Manifold cover = HandBox(vec3(0.25, 1.5, -1.5), vec3(2.25, 3.5, 0.75));

  EXPECT_TRUE(Resolves({box}));
  EXPECT_TRUE(Resolves({a}));
  EXPECT_TRUE(Resolves({cover}));
  // EVERY PAIR RESOLVES AT ITS EXACT TRUTH. Without this the triple's failure
  // could be about any two of the three.
  EXPECT_TRUE(Resolves({a, cover}));
  EXPECT_TRUE(Resolves({box, cover}));
  // AND THE DISPLACED TRIPLE RESOLVES, so the incidence is the whole variable.
  EXPECT_TRUE(Resolves({aOff, box, cover}));
  // THE PIN. See the capitals above before changing this line.
  EXPECT_FALSE(Resolves({a, box, cover}));
}

// THE CLASS REACHES THREE PARTNER STRATA AND THE RECORD RULE REACHES ONLY ONE
// OF THEM, PINNED THE SAME WAY.
//
// A touching vertex can land on a partner CREASE (`creaseend.partner-crease`
// and `min8`, both already committed), on a partner's own triangulation
// DIAGONAL, on the INTERIOR of a partner triangle, or on a partner VERTEX. The
// first three carry endpoint records; the fourth carries NONE, measured - the
// whole pose emits three crossing records and not one of them names an
// endpoint - so a rule scoped to "this vertex carries a record" cannot reach it
// at all.
//
// *** SAME PIN DIRECTION AS ABOVE: the two failing rungs are today's wrong
// *** state and reding here means the class closed.
//
// AND THE FOUR RESOLVING RUNGS ARE THE NON-AVOIDANCE HALF. A repair that closes
// the two failures by attaching copies everywhere would break `K1b` (a cone
// that only touches), `K1c` (the touch in a triangle's interior), `K4` (one
// uncut edge with BOTH ends on the partner, buried between them) and `K5` (the
// edge leaving ALONG a partner face). All four are right today.
TEST(TouchingVertexClass, TheStratumOfThePartnerElementIsNotTheClass) {
  using namespace secondreader;
  const double e = 0.00390625;  // 2^-8
  const Manifold box = HandBox(vec3(0, 0, 0), vec3(4, 2, 4));

  // ON THE PARTNER'S TRIANGULATION DIAGONAL. 16 faces / 5 crossings - FEWER
  // CROSSINGS THAN `min8`'s eight, which is the axis the owner's dissection
  // rule names.
  EXPECT_FALSE(Resolves(
      {Tet(vec3(1, 2, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)), box}));
  EXPECT_TRUE(Resolves(
      {Tet(vec3(1, 2 + e, 1), vec3(0, 3, 2), vec3(3, 3, 0), vec3(1, 1, 1)),
       box}));
  // ON A PARTNER VERTEX - the box's own corner `(4,2,4)`.
  EXPECT_FALSE(Resolves(
      {Tet(vec3(4, 2, 4), vec3(5, 3, 4), vec3(3, 3, 5), vec3(2, 1, 2)), box}));
  EXPECT_TRUE(Resolves(
      {Tet(vec3(4, 2 + e, 4), vec3(5, 3, 4), vec3(3, 3, 5), vec3(2, 1, 2)),
       box}));
  // ON A CREASE RIM, single partner.
  EXPECT_FALSE(Resolves(
      {Tet(vec3(1, 2, 0), vec3(0, 3, 1), vec3(3, 3, 1), vec3(1, 1, 1)), box}));
  EXPECT_TRUE(Resolves(
      {Tet(vec3(1, 2 + e, 0), vec3(0, 3, 1), vec3(3, 3, 1), vec3(1, 1, 1)),
       box}));

  // THE NON-AVOIDANCE HALF - four members of the same geometry that are RIGHT
  // today and must stay right.
  EXPECT_TRUE(Resolves(
      {Tet(vec3(1, 2, 1), vec3(3, 3, 0), vec3(0, 3, 2), vec3(1, 4, 1)), box}));
  EXPECT_TRUE(Resolves(
      {Tet(vec3(1, 2, 2), vec3(3, 3, 0), vec3(0, 3, 2), vec3(1, 1, 2)), box}));
  EXPECT_TRUE(Resolves(
      {Tet(vec3(1, 2, 2), vec3(0, 1, 1), vec3(2, 4, 2), vec3(-2, 1, 1)), box}));
  EXPECT_TRUE(Resolves(
      {Tet(vec3(1, 2, 2), vec3(2, 4, 3), vec3(3, 2, 2), vec3(2, 0, 3)), box}));
}

// A CORNER ONE ULP OFF THE OTHER PART'S PLANE. 40 triangles, 20 crossings - the
// minimal reproducing shape for `sponge2.quarter`'s first failure.
//
// THE CONSTRUCTION. `A` is the unit block centred at the origin with an open
// channel `x in [-1/6, 1/6], y > -1/6` cut through it (28 triangles), and ONE
// corner of the channel floor, `(1/6, -1/6, -1/2)`, carries
// `nextafter(-1/6, 1)`: a single ulp above the floor's plane. `B` is the box
// `[0,1] x [-7/6, -1/6] x [-1,1]` (12 triangles) with its top exactly at
// `-1/6`. `A`'s smallest vertex is the smaller, so under the per-part move `A`
// is rank 0 and `B`'s top rises past the nudged corner: the kernels decide the
// corner is BELOW `B`'s top, while the input puts it one ulp above.
//
// WHAT WAS WRONG. The kernels record the two edges of `A` running from that
// corner into `B`'s top as crossings, and upstream's `Intersect` snaps both
// points onto the corner itself. The triple-point scan re-derived each crossing
// from the input heights instead, where both ends of each edge lie above the
// plane, so it took the side of a point beyond the corner, off the edge. It
// admitted `B`'s top with the two faces of `A` that meet only at that corner as
// a triple point lying in two segments' interiors, and since two faces of one
// part never carry a segment, `kTriplePointOnAllThreeSegments` raised. With the
// side of a snapped crossing read from the vertex it was snapped to, the
// candidate is an end, not an interior point, and the pose resolves.
//
// THE CORNER IS ASSERTED, rather than trusted to the nudge having landed: the
// input carries exactly one vertex at that `y`. The answer is graded on the
// SECOND PASS as well as the bar - the operator run again on it finds nothing
// to do - and again under `RenumberedInPlace`, where it must resolve the same
// way.
TEST(MinReproWitness, ACornerOneUlpAboveTheOtherPartsPlaneResolves) {
  const double c = -1.0 / 6.0;
  manifold::MeshGL64 mesh =
      (Manifold::Cube(vec3(1.0), true) -
       Manifold::Cube(vec3(1.0 / 3.0, 2.0, 2.0)).Translate(vec3(c, c, -1.0)))
          .GetMeshGL64();
  int nudged = 0;
  for (size_t v = 0; v < mesh.NumVert(); ++v) {
    double* p = &mesh.vertProperties[v * mesh.numProp];
    if (p[0] == 1.0 / 6.0 && p[1] == c && p[2] == -0.5) {
      p[1] = std::nextafter(c, 1.0);
      ++nudged;
    }
  }
  ASSERT_EQ(nudged, 1);
  manifold::MeshGL64 box = Manifold::Cube(vec3(1.0, 1.0, 2.0))
                               .Translate(vec3(0, -1, -1))
                               .GetMeshGL64();
  for (size_t v = 0; v < box.NumVert(); ++v) {
    double& y = box.vertProperties[v * box.numProp + 1];
    if (y == 0.0) y = c;
    if (y == -1.0) y = c - 1.0;
  }
  const b3pose::Pose pose{"corner.ulp.above.plane",
                          {{Manifold(mesh), false}, {Manifold(box), false}}};
  const Impl in = b3pose::PoseInput(pose);
  EXPECT_EQ(in.NumTri(), 40u);
  EXPECT_EQ(Crossings(in), 20u);
  int atNudge = 0;
  for (size_t v = 0; v < in.NumVert(); ++v)
    if (in.vertPos_[v].y == std::nextafter(c, 1.0)) ++atNudge;
  EXPECT_EQ(atNudge, 1);
  Impl published;
  const b3pose::PoseRecord rec = b3pose::RunPose(pose, nullptr, &published);
  EXPECT_TRUE(MeetsTheBar(rec)) << rec.raisedAt;
  EXPECT_EQ(rec.symmetricDifference, 0.0);
  EXPECT_EQ(rec.volume, rec.truthVolume);
  EXPECT_EQ(rec.genus, rec.truthGenus);
  EXPECT_EQ(rec.components, rec.truthComponents);
  const b3pose::SecondPassReading second = b3pose::SecondPass(published);
  EXPECT_EQ(second.interiorPierces, 0) << second.Say();
  EXPECT_TRUE(second.resolved) << second.Say();
  EXPECT_FALSE(second.Emptied()) << second.Say();
  EXPECT_TRUE(second.FoundNothingToDo()) << second.Say();
  // THE SAME INPUT UNDER ANOTHER NUMBERING.
  const Impl renumbered = b3pose::RenumberedInPlace(in);
  bool resolved = false;
  Impl out;
  const std::string raised = b3pose::RunCatchingAssertion([&] {
    out = manifold::RemoveOverlaps3D(renumbered, nullptr, &resolved);
  });
  EXPECT_EQ(raised, "");
  ASSERT_TRUE(resolved) << raised;
  EXPECT_EQ(Manifold::FromImpl(std::make_shared<Impl>(out)).Volume(),
            rec.truthVolume);
  const b3pose::SecondPassReading renumberedSecond = b3pose::SecondPass(out);
  EXPECT_TRUE(renumberedSecond.FoundNothingToDo()) << renumberedSecond.Say();
}
