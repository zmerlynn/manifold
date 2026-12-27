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

// WHY THE REFLEX TWIN ANSWERS TWO WAYS: **WHICH END OF THE IN-PLANE CLIP THE
// CROSSING LIST CARRIES** (`cru-graze-delivery`, 2026-08-14).
//
// `cru-antifacing-overhang` left `reflex.mirror.55` failing on exactly two odd
// face-pair segments, `{3,12}` and `{21,23}`, while its point reflection
// `reflex.notch.69` - THE SAME SOLID - resolves, and recorded that both frames
// decline the same four reflex-rim in-plane rows. So the declined rows are not
// the variable. THIS IS.
//
// AN IN-PLANE ROW DESCRIBES A SEGMENT WITH TWO ENDS AND THE CROSSING LIST
// NAMES ONE OF THEM. `AppendRowDelivery` runs its FOUR-FACE FAN - the
// `heEdge x heGrazed` enumeration that names the pairs a graze point bounds -
// on `seg.crossed[mine]`, the halfedge of the pierced face that the row's OWN
// point lies on. It never runs on `seg.crossed[1 - mine]`. `InPlaneSecondEnd`
// carries ONE `SegmentEndpoint` and no `GrazedEdgeSplit`, so the clip's other
// end can name one pair and cut nothing.
//
// AT THE TWIN THAT IS THE WHOLE DIFFERENCE, and it is combinatorial rather
// than geometric. `Kernel12` writes `seg.pos[0]` low in the STORED halfedge's
// direction, and which halfedge is stored is `Start(idx) < End(idx)` - two
// VERTEX INDICES. At `reflex.notch.69` the reflex rim is at the carried end
// (`crossed[0] = 81`, whose other face is `f26`), so the fan names `{26,32}`
// and that pair closes. At `reflex.mirror.55` the reflex rim is at the OTHER
// end (`crossed[1] = 23`, other face `f12`), the fan never sees it, and
// `{3,12}` is left with one point. `he=25` against `f7` is the same
// configuration rotated: `crossed[1] = 21`, other face `f23`, and `{21,23}`.
//
// THE CONTRADICTION THIS ROW PINS, and it is the cheapest statement of the
// gap: `SegmentEndpointFacePairs` - the exported structural hook, whose whole
// job is "which pairs can this segment bound" - ENUMERATES BOTH ENDS
// (`for (const int e : {0, 1})` in its body) and therefore ALREADY NAMES
// `{3,12}` and `{21,23}`. The operator, on the same input in the same build,
// leaves both odd. Two exported readouts, one input, opposite answers.
//
// MEASURED PROTOTYPE, NOT LANDED, held at
// `.claude/lane-reports/cru-graze-delivery-secondfan.patch`: giving the second
// end the same fan and the same graze split takes the whole ledger 1,375 ->
// 1,380 of 1,770 in all three builds with NOTHING lost, no shape's symmetric
// difference worse including fail to fail, and no shape newly resolved-and-
// wrong. It is NOT landable as it stands - it makes `cop.tee.through.z` newly
// frame-dependent under a proper rotation. Full measurements:
// `.claude/lane-reports/cru-graze-delivery-notebook.md`.

#include <string>
#include <utility>
#include <vector>

#include "../src/boolean3.h"
#include "../src/impl.h"
#include "../src/remove_overlaps3.h"
#include "b3_pose_families.h"
#include "gtest/gtest.h"

namespace {
using Impl = manifold::Manifold::Impl;
using Pair = std::pair<int, int>;

const b3pose::Pose* Find(const std::vector<b3pose::Pose>& poses,
                         const std::string& name) {
  for (const b3pose::Pose& p : poses)
    if (p.name == name) return &p;
  return nullptr;
}

bool Has(const std::vector<Pair>& v, Pair want) {
  for (const Pair& p : v)
    if (p == want) return true;
  return false;
}

/// The face across `crossed[end]` - the third sheet whose pair that clip end
/// bounds a piece of. Read off the halfedge structure, not off a row.
int FaceAcross(const Impl& in, int crossed) {
  return crossed < 0 ? -1 : in.halfedge_.Pair(crossed) / 3;
}
}  // namespace

// THE VARIABLE, ON THE INPUT. Both twins carry the anti-facing mutual overhang
// and both decline the same reflex-rim rows; what differs is which end of the
// in-plane clip is the one the crossing list carries.
//
// It reads the clip through `InPlaneMeet`, which is exported for exactly this
// (`boolean3.h`), and asks nothing about a trace.
//
// THE FIXTURE IS NOT DEGENERATE IN THE FIELD IT DISTINGUISHES: the index of
// the clip end whose `crossed` halfedge leads to the reflex wall takes BOTH
// values across the two poses, 1 at the witness and 0 at the control.
TEST(GrazeDelivery, TheTwinsDifferInWhichClipEndCarriesTheRow) {
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const b3pose::Pose* witness = Find(poses, "reflex.mirror.55");
  const b3pose::Pose* control = Find(poses, "reflex.notch.69");
  ASSERT_NE(witness, nullptr) << "reflex.mirror.55 left the family";
  ASSERT_NE(control, nullptr) << "reflex.notch.69 left the family";

  {
    const Impl in = b3pose::PoseInput(*witness);
    // B's `x = 1` wall rim `he = 9` clipped into A's bite floor `f7`. The clip
    // is `(1,1,2)..(1,2,2)`; `pos[0]` is the DIAGONAL end and `pos[1]` is the
    // reflex-rim end at `(1,2,2)`.
    const manifold::InPlaneSegment seg = manifold::InPlaneMeet(in, 9, 7);
    ASSERT_TRUE(seg.ok) << "he=9 no longer clips into f7";
    EXPECT_EQ(seg.pos[1], manifold::vec3(1, 2, 2));
    EXPECT_EQ(seg.crossed[0], 22) << "pos[0] should be on f7's own diagonal";
    EXPECT_EQ(seg.crossed[1], 23) << "pos[1] should be on f7's y=2 reflex rim";
    // The face across the reflex rim is A's `y = 2` bite wall, which is the
    // `12` in the odd pair `{3,12}`.
    EXPECT_EQ(FaceAcross(in, seg.crossed[1]), 12);
    // The SAME configuration rotated: B's top rim `he = 25` into `f7`, whose
    // second end is `(2,0.5,2)` on the `x = 2` reflex rim, across which lies
    // A's `x = 2` bite wall `f23` - the `23` in `{21,23}`.
    const manifold::InPlaneSegment other = manifold::InPlaneMeet(in, 25, 7);
    ASSERT_TRUE(other.ok);
    EXPECT_EQ(other.pos[1], manifold::vec3(2, 0.5, 2));
    EXPECT_EQ(other.crossed[1], 21);
    EXPECT_EQ(FaceAcross(in, other.crossed[1]), 23);
  }
  {
    const Impl in = b3pose::PoseInput(*control);
    // B's `x = 3` wall rim `he = 97` clipped into A's notch ceiling `f27`. The
    // clip is `(3,2,2)..(3,3,2)` and the reflex-rim end is `pos[0]` - THE END
    // THE CROSSING LIST CARRIES - which is the whole of the difference.
    const manifold::InPlaneSegment seg = manifold::InPlaneMeet(in, 97, 27);
    ASSERT_TRUE(seg.ok) << "he=97 no longer clips into f27";
    EXPECT_EQ(seg.pos[0], manifold::vec3(3, 2, 2));
    EXPECT_EQ(seg.crossed[0], 81) << "pos[0] should be on f27's y=2 reflex rim";
    EXPECT_EQ(seg.crossed[1], 82) << "pos[1] should be on f27's own diagonal";
    // The face across the reflex rim is A's `y = 2` notch wall, the `26` in
    // `{26,32}` - the pair that CLOSES in this frame.
    EXPECT_EQ(FaceAcross(in, seg.crossed[0]), 26);
  }
}

// THE CONTRADICTION. The structural hook names the pair; the operator leaves it
// odd. A LANE THAT CLOSES THIS CLASS REDS THE SECOND HALF OF THIS ROW - the
// odd list empties - and re-pins it beside
// `AntiFacing.TheWitnessKeepsOnlyItsAntiFacingSegments` and
// `ReflexStep.TheOperatorAnswersTheTwinTwoWays`.
TEST(GrazeDelivery, TheHookNamesAPairTheOperatorLeavesOdd) {
#if defined(MANIFOLD_DEBUG)
  const std::vector<b3pose::Pose> poses = b3pose::ReflexPoses();
  const b3pose::Pose* witness = Find(poses, "reflex.mirror.55");
  ASSERT_NE(witness, nullptr);
  const Impl in = b3pose::PoseInput(*witness);

  // `SegmentEndpointFacePairs` enumerates BOTH clip ends, so it already sees
  // the third face across the reflex rim. If this stops holding, the hook has
  // stopped answering the question this row is about and the second half below
  // grades nothing.
  const std::vector<Pair> a = manifold::SegmentEndpointFacePairs(in, 9, 7);
  const std::vector<Pair> b = manifold::SegmentEndpointFacePairs(in, 25, 7);
  ASSERT_TRUE(Has(a, Pair(3, 12)))
      << "the hook stopped naming {3,12} for (he=9, f7)";
  ASSERT_TRUE(Has(b, Pair(21, 23)))
      << "the hook stopped naming {21,23} for (he=25, f7)";

  manifold::ParityTally tally;
  bool resolved = false;
  const std::string raised = b3pose::RunCatchingAssertion(
      [&] { manifold::RemoveOverlaps3D(in, nullptr, &resolved, &tally); });
  // A `nullopt` tally is NOT an empty one - it means the pose never reached the
  // parity count, which would make the assertions below vacuous.
  ASSERT_TRUE(tally.has_value())
      << "reflex.mirror.55 no longer reaches the parity count";
  // RE-PINNED 2026-08-15 (`cru-bothends-land`) TO THE OUTCOME THIS ROW NAMED
  // AS ITS OWN WIN: "If the odd list is EMPTY that is the WIN - the second-end
  // fan landed." It landed. The operator now asks `AppendRowDelivery` about
  // the in-plane clip's OTHER end - the spelling the hook above has always
  // used - so the two pairs the hook could see and the operator could not are
  // delivered, both segments carry an even number of points, and the pose
  // RESOLVES at `vol=59 truth=59 sym=0`.
  //
  // THE ROW STILL EARNS ITS PLACE, because the two `ASSERT_TRUE`s above are
  // the half that says the HOOK still names those pairs. What this half now
  // pins is that the OPERATOR agrees with it - the gap this file was written
  // to measure is closed, and it reds if it re-opens in either direction.
  EXPECT_TRUE(resolved)
      << "reflex.mirror.55 stopped resolving; it resolved at its exact truth"
         " from 2026-08-15, so this is a LOSS.";
  EXPECT_FALSE(Has(tally->oddFacePairSegments, Pair(3, 12)))
      << "{3,12} is odd again - the second-end fan stopped reaching the far"
         " end of the in-plane clip on he=9.";
  EXPECT_FALSE(Has(tally->oddFacePairSegments, Pair(21, 23)))
      << "{21,23} is odd again - same reading, on he=25.";
  EXPECT_TRUE(tally->oddFacePairSegments.empty())
      << "reflex.mirror.55's odd face-pair list is not empty. It was emptied on"
         " 2026-08-15 and any entry is a regression.";
  EXPECT_TRUE(raised.empty()) << "reflex.mirror.55 raises again: " << raised;
#else
  GTEST_SKIP() << "ParityTally is a DEBUG-ONLY readout (release trusts between"
                  " layers). Build with -DMANIFOLD_DEBUG=ON.";
#endif
}
