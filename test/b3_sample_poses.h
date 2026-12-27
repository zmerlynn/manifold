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

#pragma once

// THE SAMPLES FAMILY - self-overlap built out of `samples/`, the library's own
// demonstration designs.
//
// WHY IT IS A SEPARATE HEADER AND NOT PART OF `b3_pose_families.h`. It is the
// only family that needs `samples.h`, and `b3_pose_families.h` is included by
// twenty b3 test binaries that would all have to link `samples` to get it. Two
// binaries read this one - `b3_remove_overlaps3_test` (grades it) and
// `b3_precleanup_audit_test` (writes the ledger) - which is the shape the
// crucible preamble asks for: a fixture used by two binaries goes in ONE shared
// header, never pasted.
//
// WHAT IT COVERS THAT THE SEVEN COMMITTED FAMILIES CANNOT, and it is two
// distinct things:
//
// 1. **MESH EDGES IN FACE INTERIORS, BY CONSTRUCTION.** Every part of every
//    committed pose is a PRIMITIVE at its coarsest triangulation - a cube, a
//    tetrahedron, a sphere, a cylinder, or a boolean of two boxes - so no
//    committed input has a mesh edge crossing the interior of a face, and the
//    intersection curve can therefore never lie ON one.
//    `RemoveOverlaps3.ARefinedInputDeletesOneOperandToday` is the class that
//    needs it and it had to build its own input with `Manifold::Refine`. These
//    samples are BOOLEAN OUTPUT (`MengerSponge` subtracts a `BatchBoolean`
//    union of fractal holes three times over), so they carry the property with
//    no refinement step and therefore no tessellator rounding
//    (`b3pose::ExactGridCube` documents why that distinction matters).
//
// 2. **ROUNDED COORDINATES.** `Fractal` divides by three
//    (`samples/src/menger_sponge.cpp`), so a sponge's coordinates are THIRDS
//    and are NOT exactly representable: at level 1, 2 of its 6 distinct
//    coordinate values are dyadic and the other 4 are not. THIS IS THE POINT
//    AND IT IS NOT TO BE "FIXED". The committed families are exact primitives
//    on a dyadic grid because [[exact-coordinates-are-the-workload]]; this arm
//    is the complementary half, and a number from one half is not evidence
//    about the other. Label which half any reading came from.
//
// AND A THIRD THING IT HAPPENS TO GIVE: A SCALE LADDER OVER ONE SOLID. Sponge
// levels 1, 2 and 3 are 96 / 1,296 / 21,494 triangles at genus 5 / 81 / 1,409 -
// the same fractal at three tessellations - which is the refinement family a
// scaling law needs and which two unrelated meshes cannot supply. Level 4 is
// 394,584 triangles and a self-overlap pose of it is 789,168, past the owner's
// standing 100,000-face cap on sized runs, so it is deliberately NOT here.
//
// REPORT CROSSINGS BESIDE FACES. Cost tracks crossings, not faces: sponge level
// 3 against itself is 42,988 input triangles and 82,442 crossings at a quarter
// shift but 9,118 at the exact 90-degree self-twin. A face count with no
// crossing count beside it is not a measurement here.
//
// THE ARM IS NOT UNIFORMLY DEGENERATE, which is the property a fixture owes
// ([[a-degenerate-fixture-cannot-see-its-defect-class]]). Measured at this tip
// and READ OFF `test/b3_pose_ledger.txt` rather than remembered: THIRTY-ONE
// of the thirty-two resolve with a symmetric difference at the arithmetic
// floor - the three sponge-against-sphere poses (`sponge1/2/3.sphere`), the
// three sponge-against-cube poses (`sponge1/2/3.cube`), the three `twin90`
// self-twins, `sponge1.half`, `.quarter`, `.third`, `.rot45`, `.rot90`,
// `sponge2.half`, `.third`, `.rot45`, `.quarter`, `.rot90`, `matter.self`,
// `scallop.self`, `frame.self`, `gyroid.self`, `tunnel.none.quarter`,
// `tunnel.x.quarter`, `tet.self`, `sponge3.quarter` and the four `cover.*`
// controls below - while one fails. `knot.self` fails the second pass: it
// resolves at its truth volume, and the operator run again on its answer still
// finds interior pierces. Both values of the pass/fail field are present, so a
// change that broke the resolving half would be visible rather than silently
// keeping a family that was all-red anyway.
//
// `tunnel.x.quarter` MOVED FROM THE FAILING HALF TO THE RESOLVING HALF on
// 2026-09-03 at `251bb555`, publishing at volume 10/9, symmetric difference 0,
// genus 1 and one component - its own retired pin's win condition in all four
// fields. This paragraph still called it a failure until 2026-09-04, so the
// count above read FOURTEEN when the ledger it claims to be read off said
// fifteen. **A comment that names a pose's status has to be swept when that
// status changes**, and a landing that moves a row owes exactly this edit.
// Found by `cru-claude-nocounter` while hunting something unrelated.
//
// THE THREE `*.cube` POSES ARRIVED 2026-08-15 with
// `OnePointPerCrossingEdgePair`
// (`src/boolean_result.cpp` step 4.15), and they are the reason this arm was
// worth landing: `sponge1.cube` is the input `cru-sponge-first` dissected to
// two crossing records naming ONE point one ulp apart in `z`, which is the F3
// commit-once crux for a relation that had no witness before. Their published
// genus now equals the truth's (0, 53, 796; it was 4, 80, 1408). The permanent
// test is `TwoSourceEdgesCrossingCommitOnePoint`.
//
// TWO OF THE SPHERE POSES ONCE ARRIVED BY A FIX RATHER THAN BY LUCK, and the
// earlier wording ("the sponge-against-sphere poses and four of the other
// samples") did not match the ledger even when it was written. `sponge1.sphere`
// and `sponge2.sphere` published their truth to the last bit from the day this
// family landed and were demoted by `OutputLosesInputMaterial` alone, until
// step 4 of `MaterialSamples` started measuring depth PERPENDICULAR to the
// bounding face (`PerpFraction`, `src/boolean3.cpp`). If this paragraph and the
// ledger ever disagree again, the ledger is right.
//
// THE EXACT 90-DEGREE ROTATIONS ARE DELIBERATE. `samples_test.cpp` calls the
// sponge "a fractal with many degenerate intersections, which also tests exact
// 90 degree rotations", and `menger_sponge.cpp` itself records that an
// alternative boolean ORDER produces degenerate triangles.
//
// *** THE PARAGRAPH THAT STOOD HERE ABOUT `twin90` WAS FALSE, AND MEASURED SO
// *** BY `cru-sol-selfsponge` ON 2026-09-01. *** It said the sponge's four-fold
// symmetry about z makes a 90-degree copy "the SAME SOLID exactly coincident".
// The two parts are NOT bit-identical at any level. Sorting the complete vertex
// position bit triples and cyclically normalising the oriented triangle bit
// triples, equality is FALSE for both at levels 1, 2 and 3; exact bit matches
// are 36/40, 476/488 and 7,362/7,931 vertices, leaving 4, 12 and 569 unmatched
// in each part. At level 1 one spelling holds `-0.16666666666666666` where the
// rotated spelling holds `-0.16666666666666663` for the same mathematical
// -1/6: the coordinate swap the nominal exact 90-degree matrix performs does
// not preserve the generated mesh's asymmetric binary64 spellings.
//
// WHAT IS TRUE: the two parts are the same MATHEMATICAL sponge - volumes are
// equal and measured symmetric-difference volumes are 0, 1.63e-19 and 5.15e-18
// at the three levels - but they are not exactly coincident shells. So the
// exactly-coincident-shell closure does not reach this input, because this
// input is not in its premise. Rotating exactly is not the same as landing on
// the same bits, and this arm is a witness for that distinction rather than
// for the coincident-shell class.

#include <string>
#include <vector>

#include "b3_pose_families.h"
#include "samples.h"

namespace b3pose {

/// One sample against a transformed copy of ITSELF, as two components of one
/// mesh - which is the only way to express a self-overlapping input to the
/// operator, exactly as `PoseInput` does for every other family.
inline Pose SelfPose(const std::string& name, const Manifold& a,
                     const Manifold& b) {
  return Pose{name, {{a, false}, {b, false}}};
}

// THE SINGLE-THROUGH-TUNNEL PAIR - the smallest closed boolean generator that
// retains the same-facing in-plane self-copy cycle dissected in the sponge.
//
// Let C = Cube(1) centred at the origin and
// T = Cube(1, 1/3, 1/3) centred at the origin. The witness is
//
//     (C - T) union ((C - T) + (1/4, 0, 0)).
//
// It has 64 input triangles / 88 crossings and first raises
// `kEdgeWalkArrives`: halfedge 24, v2 -> v18,
// `(-1/2,-1/6,-1/6) -> (1/2,-1/6,-1/6)`, has labels 1 -> 2 and
// needs net -1, while its two rows `{24,9}` and `{24,33}` both contribute 0.
// This is a declared open negative pin, not a test-side repair.
//
// The control is C union (C + (1/4,0,0)): 24 input triangles / 40 crossings,
// all in-plane and with `sameFacingCover=1`. It resolves at its truth volume
// 5/4, genus 0 and one component. It passes BY CORRECT
// ACCOUNTING, not avoidance or cancellation: every source edge whose endpoint
// labels differ has exactly one nonzero `EdgeWindingSteps::net` of the required
// sign, and every zero-step covered edge has equal endpoint labels. Removing
// T removes the non-exact cycle, not the producer exercise.
//
// This belongs here, not in the dyadic families: 1/3 and 1/6 are not exactly
// representable in binary64. The pair is a rounded-coordinate complement to
// the exact-coordinate CAD corpus, so neither half's result is evidence for
// the other.
inline Manifold XThroughTunnel() {
  const Manifold cube = Manifold::Cube(vec3(1.0), true);
  const Manifold zHole = cube.Scale(vec3(1.0 / 3.0, 1.0 / 3.0, 1.0));
  const Manifold xHole = zHole.Rotate(90).Rotate(0, 0, 90);
  return cube - xHole;
}

/// Four small controls that retain positive-area same-facing coplanar contact.
/// Each is built from closed solids or exact midpoint-free primitives; none is
/// an open mesh assembled by deleting triangles. Their focused test measures
/// the contact, the winding-step accounting, and the resolved output.
inline std::vector<Pose> SameFacingControlPoses() {
  std::vector<Pose> poses;

  // The small top sheet lies strictly in the large top face interior. Both
  // closed boxes overlap in volume as well as on the same-facing contact.
  const Manifold interiorLarge = Manifold::Cube(vec3(4.0, 4.0, 2.0));
  const Manifold interiorTall =
      Manifold::Cube(vec3(2.0, 2.0, 4.0)).Translate(vec3(1.0, 1.0, -2.0));
  poses.push_back(SelfPose("cover.interior.same", interiorLarge, interiorTall));

  // The shared footprint runs corner-to-corner on exactly collinear stored
  // diagonals, so the same-facing contact reaches a rim and diagonal delivery.
  const Manifold rimCube = Manifold::Cube(vec3(2.0));
  poses.push_back(SelfPose("cover.rim.collinear", rimCube,
                           rimCube.Translate(vec3(-1.5, 0.0, 1.5))));

  // Three nested rung tops are exactly coincident. The post plus three rungs
  // form a multi-face same-facing fan on one contact plane.
  const UlpLadderCase cluster = MakeUlpLadder(0, 3, 0);
  poses.push_back(Pose{"cover.fan.cluster", cluster.parts});

  // This is the rounded-coordinate half: y has binary64 thirds, while the
  // quarter x shift preserves a positive-area same-facing cover.
  const Manifold rounded =
      Manifold::Cube(vec3(1.0), true).Translate(vec3(0, 1.0 / 3.0, 0));
  poses.push_back(SelfPose("cover.rounded.origin", rounded,
                           rounded.Translate(vec3(0.25, 0, 0))));
  return poses;
}

/// THE SAMPLES FAMILY. Sizes and timings are in the header note; the selection
/// rule is that every arm carries a class no committed family has, and that the
/// heaviest single sample is left out rather than making a routine gate wait on
/// it.
inline std::vector<Pose> SamplePoses() {
  std::vector<Pose> poses;
  const Manifold sphere = Manifold::Sphere(0.5, {32});
  const Manifold unitCube = Manifold::Cube(vec3(1.0), true);

  for (const int n : {1, 2, 3}) {
    const Manifold s = manifold::MengerSponge(n);
    const std::string tag = "sponge" + std::to_string(n);
    // THE LADDER ARMS - the four that run at all three levels, so the family
    // carries one solid at three tessellations rather than three unrelated
    // meshes ([[one-instance-is-not-a-law]] applies to scaling laws too: only a
    // refinement family of ONE shape supports one).
    poses.push_back(
        SelfPose(tag + ".quarter", s, s.Translate(vec3(0.25, 0, 0))));
    // THE TWIN - four-fold symmetry about z, so the truth is one sponge. The
    // two parts are NOT bit-identical (see the header note on `twin90`).
    poses.push_back(SelfPose(tag + ".twin90", s, s.Rotate(0, 0, 90)));
    // THE TWO ARMS THAT ARE NOT SELF-OVERLAP OF ONE SAMPLE. The sphere is the
    // control that RESOLVES today; the cube asks the same question against a
    // part every committed family already contains, so a difference between the
    // two is about the SAMPLE and not about the pairing.
    poses.push_back(
        SelfPose(tag + ".sphere", s, sphere.Translate(vec3(0.25, 0, 0))));
    poses.push_back(
        SelfPose(tag + ".cube", s, unitCube.Translate(vec3(0.25, 0.25, 0.25))));
    // THE VARIATION ARMS, LEVELS 1 AND 2 ONLY. Each level-3 self-overlap costs
    // about 3 s (0.6 s in the operator, 2.5 s in the truth boolean), so the
    // four above are what level 3 pays for and these four are dropped there
    // rather than making a routine gate wait. They are the offset and rotation
    // variations, and the class each one carries is already present at two
    // tessellations.
    if (n == 3) continue;
    // A quarter is dyadic; a third is the sponge's OWN grid step, so one puts
    // the contact between the fractal's features and the other lines it up
    // with them.
    poses.push_back(
        SelfPose(tag + ".third", s, s.Translate(vec3(1.0 / 3.0, 0, 0))));
    poses.push_back(SelfPose(tag + ".half", s, s.Translate(vec3(0.5, 0, 0))));
    // 90 degrees is exact and 45 is not, which is the pair that separates
    // "a rotated copy is hard" from "an EXACTLY rotated copy is hard".
    poses.push_back(SelfPose(tag + ".rot90", s,
                             s.Rotate(0, 0, 90).Translate(vec3(0.25, 0, 0))));
    poses.push_back(SelfPose(tag + ".rot45", s,
                             s.Rotate(0, 0, 45).Translate(vec3(0.25, 0, 0))));
  }

  // THE ROUNDED-COORDINATE PAIR. The control is deliberately adjacent to the
  // negative witness: both exercise the same quarter-shifted in-plane sheet,
  // but only the one-tunnel generator carries the non-exact side cycle.
  const Manifold xTunnel = XThroughTunnel();
  poses.push_back(SelfPose("tunnel.x.quarter", xTunnel,
                           xTunnel.Translate(vec3(0.25, 0, 0))));
  const Manifold cube = Manifold::Cube(vec3(1.0), true);
  poses.push_back(
      SelfPose("tunnel.none.quarter", cube, cube.Translate(vec3(0.25, 0, 0))));

  const std::vector<Pose> controls = SameFacingControlPoses();
  poses.insert(poses.end(), controls.begin(), controls.end());

  // THE REST OF `samples/`, one self-overlap each. `StretchyBracelet` is
  // DELIBERATELY ABSENT: at 76,616 input triangles and 23,668 crossings its
  // truth boolean alone is 11 s, which is most of this family's cost for one
  // pose. It is the arm to add if this family ever gets its own slow target.
  poses.push_back(SelfPose(
      "frame.self", manifold::RoundedFrame(1.0, 0.2, 32),
      manifold::RoundedFrame(1.0, 0.2, 32).Translate(vec3(0.25, 0, 0))));
  poses.push_back(SelfPose(
      "knot.self", manifold::TorusKnot(1, 3, 4, 1, 0.5, 16, 16),
      manifold::TorusKnot(1, 3, 4, 1, 0.5, 16, 16).Translate(vec3(1, 0, 0))));
  poses.push_back(SelfPose("scallop.self", manifold::Scallop(),
                           manifold::Scallop().Translate(vec3(0.5, 0, 0))));
  poses.push_back(
      SelfPose("tet.self", manifold::TetPuzzle(50, 0.2, 50),
               manifold::TetPuzzle(50, 0.2, 50).Translate(vec3(10, 0, 0))));
  poses.push_back(
      SelfPose("gyroid.self", manifold::GyroidModule(20, 10),
               manifold::GyroidModule(20, 10).Translate(vec3(5, 0, 0))));
  poses.push_back(
      SelfPose("matter.self", manifold::CondensedMatter(8),
               manifold::CondensedMatter(8).Translate(vec3(1, 0, 0))));
  return poses;
}

}  // namespace b3pose
