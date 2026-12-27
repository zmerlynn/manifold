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

// THE ONE-PART PYRAMID POSE, in one header because two binaries read it:
// `b3_samefacing_dissect_test` (`SharedPosition.OnePartPyramidsOweTheirCommon
// ApexAnEnd`, the parity control) and `b3_precleanup_audit_test` (the
// pre-cleanup witness, which needs that binary's hook). The shape and why the
// apex end is owed are described at the parity control.

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

#include "b3_pose_families.h"

namespace sharedpos {

inline manifold::Manifold Pyramid(const std::vector<manifold::vec3>& base,
                                  manifold::vec3 apex) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  for (const manifold::vec3& p : base)
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  for (const int k : {0, 1, 2}) m.vertProperties.push_back(apex[k]);
  const uint64_t n = base.size();
  for (uint64_t i = 0; i < n; ++i)
    for (const uint64_t v : {i, (i + 1) % n, n}) m.triVerts.push_back(v);
  for (uint64_t i = 1; i + 1 < n; ++i)
    for (const uint64_t v : {uint64_t{0}, i + 1, i}) m.triVerts.push_back(v);
  return manifold::Manifold(m);
}

inline manifold::Manifold Box(manifold::vec3 lo, manifold::vec3 hi) {
  return manifold::Manifold::Cube(hi - lo).Translate(lo);
}

inline b3pose::Pose OnePartPyramids() {
  const manifold::vec3 apex(0, 0, 12);
  const manifold::Manifold a =
      Pyramid({manifold::vec3(-6, -6, 0), manifold::vec3(6, -6, 0),
               manifold::vec3(6, 6, 0), manifold::vec3(-6, 6, 0)},
              apex);
  const manifold::Manifold b =
      Pyramid({manifold::vec3(10, 0, -3), manifold::vec3(0, 10, -3),
               manifold::vec3(-10, 0, -3), manifold::vec3(0, -10, -3)},
              apex);
  const manifold::Manifold post1 =
      Box(manifold::vec3(5.25, 5.25, -22.5), manifold::vec3(5.75, 5.75, 0.25));
  const manifold::Manifold bar =
      Box(manifold::vec3(-0.5, -0.5, -23), manifold::vec3(5.75, 5.75, -22));
  const manifold::Manifold post2 =
      Box(manifold::vec3(-0.5, -0.5, -22.5), manifold::vec3(0.5, 0.5, -2.5));
  const double shift = 13;
  manifold::Manifold joined = manifold::Manifold::BatchBoolean(
      {a, post1, bar,
       Box(manifold::vec3(-0.5, -0.5, -22.5),
           manifold::vec3(0.5, 0.5, -2.5 - shift)),
       b.Translate(manifold::vec3(0, 0, -shift))},
      manifold::OpType::Add);
  joined = joined.Warp([shift](manifold::vec3& p) {
    const bool onPost1 = p.x > 5 && p.y > 5;
    if (!onPost1 && p.z >= -3.5 - shift && p.z <= 12.5 - shift) p.z += shift;
  });
  b3pose::Pose pose;
  pose.name = "sharedpos.pyramids.onepart";
  pose.input = joined;
  for (const manifold::Manifold& part : {a, b, post1, bar, post2})
    pose.parts.push_back({part, false});
  return pose;
}

/// THE EXACT TRUTH VOLUME of `OnePartPyramids`, from the parts' own
/// coordinates and no boolean. Every term is a dyadic rational, so the sum is
/// exact in binary64.
///   - `A u B`: `|B| = 200 * 15 / 3 = 1000`. At height `z` in `[0, 12]` A's
///     section is the square of half-width `h = (12 - z) / 2` and B's is the
///     diamond `|x| + |y| <= 4h/3`, so A's four corner triangles outside B
///     have legs `2h/3` and together `8h^2/9`, `2/9` of A's section. `|A| =
///     144 * 12 / 3 = 576`, so `|A \ B| = 128` and `|A u B| = 1128`.
///   - post 1 `[5.25,5.75]^2 x [-22.5,0.25]`: 5.6875, of which `[0,0.25]`
///     (0.0625) is inside A (A's half-width there is at least 5.875) and none
///     inside B (`x + y >= 10.5` against B's at most 10 below `z = 0.25`).
///   - the bar `[-0.5,5.75]^2 x [-23,-22]`: 39.0625, overlapping post 1 in
///     0.125 and post 2 in 0.5.
///   - post 2 `[-0.5,0.5]^2 x [-22.5,-2.5]`: 20, of which `[-3,-2.5]` (0.5)
///     is inside B.
/// `1128 + 5.6875 - 0.0625 + 39.0625 - 0.125 - 0.5 + 20 - 0.5 = 1191.5625`.
inline double OnePartPyramidsTruthVolume() {
  return 1128 + 5.6875 - 0.0625 + 39.0625 - 0.125 - 0.5 + 20 - 0.5;
}

/// A pyramid over a closed polygon given counter-clockwise from above, its
/// base triangulated by the caller (`baseTris`, indices into `base`, each
/// clockwise from above so the base faces down). `Pyramid` above fans the
/// base from its first vertex, which is only right for a convex base.
inline manifold::Manifold PyramidOver(
    const std::vector<manifold::vec3>& base,
    const std::vector<std::array<uint64_t, 3>>& baseTris, manifold::vec3 apex) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  for (const manifold::vec3& p : base)
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
  for (const int k : {0, 1, 2}) m.vertProperties.push_back(apex[k]);
  const uint64_t n = base.size();
  for (uint64_t i = 0; i < n; ++i)
    for (const uint64_t v : {i, (i + 1) % n, n}) m.triVerts.push_back(v);
  for (const std::array<uint64_t, 3>& t : baseTris)
    for (const uint64_t v : t) m.triVerts.push_back(v);
  return manifold::Manifold(m);
}

/// THE GAP SEARCH'S FIRST POSE (`cru-claude-pyramidbuild`): the partner is
/// NOT convex at the shared corner.
///
/// `A` is a pyramid over a four-pointed star, tips `(+/-8,0)` `(0,+/-8)` and
/// notches `(+/-2,+/-2)` at `z = 0`, apex `(0,0,12)`; its base is the inner
/// square plus four arm triangles, so no base edge lies on an axis. `B` is the
/// diamond pyramid with base half-diagonal 7.5 at `z = -3` and the same apex,
/// its four edges pointing at the four tips. At `z = 0` `B`'s section is the
/// diamond `|x| + |y| <= 6`, so each of `B`'s lateral faces, e.g. the one over
/// `(6,0)-(0,6)`, has BOTH of its edges inside one of `A`'s arms and its
/// middle `(5,1)-(1,5)` over the notch between them: near the apex both of
/// that face's source edges are buried in `A` and the retained part lies
/// between two segments ending at the apex. That is the `r = 0, k = 2` corner
/// the slot budget names as its gap.
///
/// The bridge is the one `OnePartPyramids` uses, moved to fit: post 1
/// `[7.625,7.75] x [-1/16,1/16] x [-22.5,1/16]` rises into `A`'s arm tip
/// outside `B` (`B` never reaches `x > 7.5`), the bar
/// `[-0.5,7.75] x [-0.5,0.5] x [-23,-22]`, and post 2
/// `[-0.5,0.5]^2 x [-22.5,-2.5]` into `B`'s base.
inline b3pose::Pose StarAndDiamond() {
  using manifold::vec3;
  const vec3 apex(0, 0, 12);
  // CCW from above: T0 N0 T1 N1 T2 N2 T3 N3.
  const std::vector<vec3> star = {
      vec3(8, 0, 0),  vec3(2, 2, 0),   vec3(0, 8, 0),  vec3(-2, 2, 0),
      vec3(-8, 0, 0), vec3(-2, -2, 0), vec3(0, -8, 0), vec3(2, -2, 0)};
  // Inner square N0 N1 N2 N3 = 1 3 5 7, and arm i is (N_i, T_i, N_{i-1}),
  // all clockwise from above.
  const std::vector<std::array<uint64_t, 3>> starBase = {
      {1, 5, 3}, {1, 7, 5}, {1, 0, 7}, {3, 2, 1}, {5, 4, 3}, {7, 6, 5}};
  const manifold::Manifold a = PyramidOver(star, starBase, apex);
  const manifold::Manifold b = Pyramid({vec3(7.5, 0, -3), vec3(0, 7.5, -3),
                                        vec3(-7.5, 0, -3), vec3(0, -7.5, -3)},
                                       apex);
  const manifold::Manifold post1 =
      Box(vec3(7.625, -0.0625, -22.5), vec3(7.75, 0.0625, 0.0625));
  const manifold::Manifold bar =
      Box(vec3(-0.5, -0.5, -23), vec3(7.75, 0.5, -22));
  const manifold::Manifold post2 =
      Box(vec3(-0.5, -0.5, -22.5), vec3(0.5, 0.5, -2.5));
  const double shift = 13;
  manifold::Manifold joined = manifold::Manifold::BatchBoolean(
      {a, post1, bar,
       Box(vec3(-0.5, -0.5, -22.5), vec3(0.5, 0.5, -2.5 - shift)),
       b.Translate(vec3(0, 0, -shift))},
      manifold::OpType::Add);
  joined = joined.Warp([shift](vec3& p) {
    const bool onPost1 = p.x > 7.5;
    if (!onPost1 && p.z >= -3.5 - shift && p.z <= 12.5 - shift) p.z += shift;
  });
  b3pose::Pose pose;
  pose.name = "sharedpos.stardiamond.onepart";
  pose.input = joined;
  for (const manifold::Manifold& part : {a, b, post1, bar, post2})
    pose.parts.push_back({part, false});
  return pose;
}

/// THE EXACT TRUTH VOLUME of `StarAndDiamond`, from the parts' coordinates.
///   - `|A| = 64 * 12 / 3 = 256`: the star is eight triangles of area 8
///     (`(0,0) (8,0) (2,2)` and its seven images).
///   - `|B| = 112.5 * 15 / 3 = 562.5`.
///   - `A n B`: both are cones on one apex, so at every height in `[0, 12]`
///     their sections are the `z = 0` sections scaled by `(12 - z) / 12`:
///     the star and the diamond `|x| + |y| <= 6`. Each of the star's eight
///     triangles loses only its tip corner `(6,0) (8,0) (5,1)`, area 1, so the
///     section is 56 and `|A n B| = 56 * 12 / 3 = 224`. `|A u B| = 594.5`.
///   - post 1: `1/8 * 1/8 * 22.5625 = 0.3525390625`, of which the top `1/16`
///     (`0.0009765625`) is inside `A` (the arm's half-width at `x = 7.75` is
///     at least `(8 * 191/192 - 7.75) / 3 > 1/16` up to `z = 1/16`), none
///     inside `B`, and `0.0078125` inside the bar.
///   - the bar: `8.25`. Post 2: `20`, of which `0.5` is inside the bar and
///     `0.5` (`z` in `[-3,-2.5]`) inside `B`.
inline double StarAndDiamondTruthVolume() {
  return 594.5 + 0.3525390625 - 0.0009765625 - 0.0078125 + 8.25 + 20 - 0.5 -
         0.5;
}

/// THE GAP SEARCH'S SECOND POSE: the same star `A`, and `B` a cone with THREE
/// faces at the apex, its section at `z = 0` the triangle `(6,0) (0,6)
/// (6,6)` (base `(7.5,0) (7.5,7.5) (0,7.5)` at `z = -3`). Its face over
/// `(6,0)-(0,6)` again has both edges in `A`'s arms and its middle over the
/// notch, and now `A`'s own edges at the apex all point OUTSIDE `B` (the
/// notch `(2,2)` is on the near side of `x + y = 6`), so only `B`'s edges
/// enter the partner there. Three planes make `B`'s apex displacement the
/// three-plane offset rather than the vertex normal, so the move separates
/// the two apex copies: this is the two-points regime where the first pose
/// was the one-point regime.
///
/// Bridge: post 1 as in `StarAndDiamond` (`B` never reaches `x > 7.5`), the
/// bar `[5,7.75] x [-0.5,6] x [-23,-22]`, post 2 `[5,6]^2 x [-22.5,-2.5]`
/// into `B`'s base.
inline b3pose::Pose StarAndTetra() {
  using manifold::vec3;
  const vec3 apex(0, 0, 12);
  const std::vector<vec3> star = {
      vec3(8, 0, 0),  vec3(2, 2, 0),   vec3(0, 8, 0),  vec3(-2, 2, 0),
      vec3(-8, 0, 0), vec3(-2, -2, 0), vec3(0, -8, 0), vec3(2, -2, 0)};
  const std::vector<std::array<uint64_t, 3>> starBase = {
      {1, 5, 3}, {1, 7, 5}, {1, 0, 7}, {3, 2, 1}, {5, 4, 3}, {7, 6, 5}};
  const manifold::Manifold a = PyramidOver(star, starBase, apex);
  const manifold::Manifold b =
      Pyramid({vec3(7.5, 0, -3), vec3(7.5, 7.5, -3), vec3(0, 7.5, -3)}, apex);
  const manifold::Manifold post1 =
      Box(vec3(7.625, -0.0625, -22.5), vec3(7.75, 0.0625, 0.0625));
  const manifold::Manifold bar = Box(vec3(5, -0.5, -23), vec3(7.75, 6, -22));
  const manifold::Manifold post2 = Box(vec3(5, 5, -22.5), vec3(6, 6, -2.5));
  const double shift = 13;
  manifold::Manifold joined = manifold::Manifold::BatchBoolean(
      {a, post1, bar, Box(vec3(5, 5, -22.5), vec3(6, 6, -2.5 - shift)),
       b.Translate(vec3(0, 0, -shift))},
      manifold::OpType::Add);
  joined = joined.Warp([shift](vec3& p) {
    const bool onPost1 = p.x > 7.5;
    if (!onPost1 && p.z >= -3.5 - shift && p.z <= 12.5 - shift) p.z += shift;
  });
  b3pose::Pose pose;
  pose.name = "sharedpos.startetra.onepart";
  pose.input = joined;
  for (const manifold::Manifold& part : {a, b, post1, bar, post2})
    pose.parts.push_back({part, false});
  return pose;
}

/// THE EXACT TRUTH VOLUME of `StarAndTetra`.
///   - `|A| = 256`, `|B| = 28.125 * 15 / 3 = 140.625`.
///   - `A n B`: at `z = 0` the star meets the triangle `x + y >= 6, x <= 6,
///     y <= 6` in two slivers, `(5,1) (6,0) (6,2/3)` and its mirror, `1/3`
///     each, so `|A n B| = (2/3) * 12 / 3 = 8/3` (the one non-dyadic term).
///   - post 1 `0.3525390625`, `0.0009765625` inside `A`, `0.0078125` inside
///     the bar. The bar `2.75 * 6.5 = 17.875`. Post 2 `20`, `0.5` inside the
///     bar and `0.5` inside `B`.
/// The closed surface `cone_top(P) + cone_bottom(P)` over a closed polygon
/// `P` (given in order) with apexes `top` and `bottom`: one vertex per entry
/// of `P` and the two apexes, `2 * |P|` triangles.
inline manifold::Manifold Suspension(const std::vector<manifold::vec3>& p,
                                     manifold::vec3 top,
                                     manifold::vec3 bottom) {
  manifold::MeshGL64 m;
  m.numProp = 3;
  for (const manifold::vec3& v : p)
    for (const int k : {0, 1, 2}) m.vertProperties.push_back(v[k]);
  for (const int k : {0, 1, 2}) m.vertProperties.push_back(top[k]);
  for (const int k : {0, 1, 2}) m.vertProperties.push_back(bottom[k]);
  const uint64_t n = p.size();
  for (uint64_t i = 0; i < n; ++i) {
    for (const uint64_t v : {i, (i + 1) % n, n}) m.triVerts.push_back(v);
    for (const uint64_t v : {(i + 1) % n, i, n + 1}) m.triVerts.push_back(v);
  }
  return manifold::Manifold(m);
}

/// THE GAP SEARCH'S THIRD POSE: one surface, and the shared corner is ONE
/// VERTEX. The first two poses shared a POSITION between two vertices, and
/// there the edges buried at the corner are recorded as pierces of the
/// partner at that position. `DistinctSourcePairs::Admit` rejects an edge
/// and a face that share a vertex by INDEX, so here no record can sit at the
/// corner and every segment end there is a shared-vertex charge.
///
/// `P` is a planar 12-gon at `z = 0` that winds TWICE around the axis: the
/// star `T0 N0 T1 N1 T2 N2 T3 N3` (tips 8, notches `(+/-2,+/-2)`), then the
/// diamond `D0 D1 D2 D3` of half-diagonal 6, angle strictly increasing
/// through 720 degrees. The surface is the suspension of `P` from
/// `c = (0,0,12)` and `q = (0,0,-6)`, 24 triangles, one part. Each vertical
/// half-plane cuts it in two triangles `(c, P_k, q)`, so the winding is their
/// sum and the solid `{w >= 1}` is the bipyramid over the envelope of the two
/// loops. At `c` the diamond faces over `D0 D1`, `D1 D2` and `D2 D3` have both
/// edges inside the star's arms (`D1 = (0,6)` against the tip at 8) and their
/// middles on the envelope (the diamond at 45 degrees is `(3,3)`, outside the
/// notch `(2,2)`): both source edges buried at the corner, two segment ends
/// there, `r = 0, k = 2`. `q` is the same corner seen from below.
///
/// The parts, for `b3pose::TruthSolid`: the two bipyramids over each loop's
/// own region, the star with its last side `N3 -> D0` and the diamond with its
/// last side `D3 -> T0` and the radial `T0 -> D0`.
inline b3pose::Pose SelfWindingBipyramid() {
  using manifold::vec3;
  const vec3 c(0, 0, 12), q(0, 0, -6);
  const vec3 t0(8, 0, 0), n0(2, 2, 0), t1(0, 8, 0), n1(-2, 2, 0), t2(-8, 0, 0),
      n2(-2, -2, 0), t3(0, -8, 0), n3(2, -2, 0), d0(6, 0, 0), d1(0, 6, 0),
      d2(-6, 0, 0), d3(0, -6, 0);
  b3pose::Pose pose;
  pose.name = "sharedvert.selfwinding.bipyramid";
  pose.input =
      Suspension({t0, n0, t1, n1, t2, n2, t3, n3, d0, d1, d2, d3}, c, q);
  pose.parts.push_back(
      {Suspension({t0, n0, t1, n1, t2, n2, t3, n3, d0}, c, q), false});
  pose.parts.push_back({Suspension({d0, d1, d2, d3, t0}, c, q), false});
  return pose;
}

/// THE EXACT TRUTH VOLUME of `SelfWindingBipyramid`: `area(R1) * 18 / 3`,
/// where `R1` is the envelope of the two loops at `z = 0`, the polygon
/// `(8,0) (5,1) (1,5) (0,8) (-1,5) (-5,1) (-8,0) (-5,-1) (-1,-5) (0,-8)
/// (8/9,-16/3)`: in each of the first three quadrants the star's tip
/// triangles and the diamond's middle, `4 + 12 + 4 = 20`, and in the fourth
/// the star side `T3 N3` meets `D3 T0` at `(8/9, -16/3)`, `32/9 + 64/3`. So
/// `area(R1) = 764/9` and the volume is `1528/3` (not dyadic; exact as a
/// rational, and checked against the parts' union in the band).
inline double SelfWindingBipyramidTruthVolume() { return 1528.0 / 3; }

inline double StarAndTetraTruthVolume() {
  return 256 + 140.625 - 8.0 / 3 + 0.3525390625 - 0.0009765625 - 0.0078125 +
         17.875 + 20 - 0.5 - 0.5;
}

using Tri3 = std::array<uint64_t, 3>;

// `parts` in one mesh, with the triangles `cut` taken out and `add` put in.
inline manifold::Manifold Rejoined(const std::vector<manifold::Manifold>& parts,
                                   const std::vector<Tri3>& cut,
                                   const std::vector<Tri3>& add) {
  const auto sorted = [](Tri3 t) {
    std::sort(t.begin(), t.end());
    return t;
  };
  manifold::MeshGL64 mesh;
  mesh.numProp = 3;
  for (const manifold::Manifold& part : parts) {
    const manifold::MeshGL64 one = part.GetMeshGL64();
    const uint64_t base = mesh.NumVert();
    for (size_t v = 0; v < one.NumVert(); ++v)
      for (const int k : {0, 1, 2})
        mesh.vertProperties.push_back(one.vertProperties[one.numProp * v + k]);
    for (const uint64_t v : one.triVerts) mesh.triVerts.push_back(base + v);
  }
  std::vector<uint64_t> kept;
  for (size_t i = 0; i < mesh.triVerts.size(); i += 3) {
    const Tri3 t = {mesh.triVerts[i], mesh.triVerts[i + 1],
                    mesh.triVerts[i + 2]};
    if (std::none_of(cut.begin(), cut.end(),
                     [&](const Tri3& c) { return sorted(c) == sorted(t); }))
      kept.insert(kept.end(), t.begin(), t.end());
  }
  for (const Tri3& t : add) kept.insert(kept.end(), t.begin(), t.end());
  mesh.triVerts = kept;
  return manifold::Manifold(mesh);
}

// TWO TILTED BOXES JOINED BY A TUBE, OVERLAPPING A THIRD BOX. The tube replaces
// one triangle of each joined box, so the joined part crosses itself, and some
// of its faces cross while sharing a vertex. Vertices 0-7 are the first box's
// and 8-15 the second's. `which` picks the two triangles.
inline b3pose::Pose BridgedBoxesPose(int which = 0) {
  const manifold::Manifold box =
      manifold::Manifold::Cube(manifold::vec3(2.0), true);
  const manifold::Manifold a = box;
  const manifold::Manifold b =
      box.Rotate(13, 27, 41).Translate(manifold::vec3(0.7, 0.6, 0.5));
  const manifold::Manifold d =
      box.Rotate(31, -17, 8).Translate(manifold::vec3(0.6, -0.5, 0.7));
  const Tri3 cuts[3][2] = {{{7, 5, 6}, {14, 12, 10}},
                           {{5, 1, 4}, {15, 14, 10}},
                           {{3, 2, 0}, {15, 13, 14}}};
  const Tri3& p = cuts[which][0];
  const Tri3& q = cuts[which][1];
  std::vector<Tri3> tube;
  for (const int i : {0, 1, 2}) {
    const int j = (i + 1) % 3;
    const uint64_t near = q[(3 - i) % 3], far = q[(3 - j) % 3];
    tube.push_back({p[i], p[j], far});
    tube.push_back({p[i], far, near});
  }
  return {"bridge.boxes",
          {{b, false}, {Rejoined({a, d}, {p, q}, tube), false}}};
}

}  // namespace sharedpos
