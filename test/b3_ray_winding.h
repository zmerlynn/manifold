// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// THE EXACT `+Z` RAY WINDING COUNT, SHARED.
//
// This is `cru-claude-prewinding`'s instrument, moved out of
// `b3_prewinding_dissect_test.cpp` unchanged so a second dissection can ask the
// same question with the same code rather than write a second spelling of it
// (`reuse-is-the-default-prove-otherwise`). Nothing about it changed in the
// move: the body is character-identical and that file now includes this header
// instead of carrying its own copy.
//
// IT IS A TEST-SIDE ORACLE AND IT CALLS NONE OF THE MACHINERY UNDER TEST, which
// is section 9's requirement: a validator that re-derives its subject's answer
// can fail the same way its subject does. `Impl::PointWinding` is deliberately
// NOT used - the contract at `LosesInputMaterial` in `src/boolean3.h` says it
// "is not reliable" on a self-overlapping mesh, which is the only kind of mesh
// either caller asks about.

#pragma once

#include "../src/impl.h"

namespace b3ray {

/// THE WINDING NUMBER AT `p`, BY COUNTING `+Z` RAY CROSSINGS.
///
/// Crossing an oriented sheet along its normal drops the winding by one, and
/// the winding at infinity is zero, so for a ray in `+z`
///
///     w(p) = SUM over faces strictly above p of sign(n_z)
///
/// Every term is a sign of a difference of products of the INPUT's own stored
/// coordinates. On dyadic fixtures - integers and halves at small magnitude -
/// each product is exact in binary64, so this is an EXACT count and not a
/// tolerance. It is `certified-bounds-not-exact-oracles` in its permitted
/// direction: a STRUCTURAL fact about the input decided by exact comparisons on
/// input coordinates.
///
/// IT REFUSES RATHER THAN GUESSES. If the ray meets a projected edge, a vertex,
/// a vertical face's projected segment, or a face's plane exactly, the count is
/// not well posed and `degenerate` is set. A caller that reads `w` without
/// checking that flag is reading noise.
struct RayCount {
  int w = 0;
  int crossings = 0;
  bool degenerate = false;
};

inline RayCount PlusZWinding(const manifold::Manifold::Impl& in,
                             manifold::vec3 p) {
  namespace la = linalg;
  using manifold::vec3;
  RayCount r;
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    const vec3 a = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3 b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
    const vec3 c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
    // A face lying STRICTLY below `p` cannot be met by an upward ray at all, so
    // it is neither a crossing nor a source of ill-posedness. Without this the
    // count reports "ill posed" for a query directly above a vertex it has
    // already left behind - which is exactly the query the seed argument is
    // about, and it cost this instrument its first run.
    if (a.z < p.z && b.z < p.z && c.z < p.z) continue;
    // Twice the signed area of each sub-triangle of the xy projection. Their
    // sum is twice the projected area of `abc`, which is also `n_z`.
    const double d0 = (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
    const double d1 = (c.x - b.x) * (p.y - b.y) - (c.y - b.y) * (p.x - b.x);
    const double d2 = (a.x - c.x) * (p.y - c.y) - (a.y - c.y) * (p.x - c.x);
    const double nz = d0 + d1 + d2;
    if (nz == 0.0) {
      // The face projects to a segment. A `+z` ray meets it only if `p` is on
      // that segment, which is exactly the ill-posed case.
      if (d0 == 0.0 && d1 == 0.0 && d2 == 0.0) r.degenerate = true;
      continue;
    }
    const bool inside = (d0 > 0.0) == (nz > 0.0) && (d1 > 0.0) == (nz > 0.0) &&
                        (d2 > 0.0) == (nz > 0.0);
    if (d0 == 0.0 || d1 == 0.0 || d2 == 0.0) {
      // On a projected edge or through a projected vertex. Only ill posed when
      // it is actually on this triangle's projection.
      const bool onEdge = (d0 == 0.0 || (d0 > 0.0) == (nz > 0.0)) &&
                          (d1 == 0.0 || (d1 > 0.0) == (nz > 0.0)) &&
                          (d2 == 0.0 || (d2 > 0.0) == (nz > 0.0));
      if (onEdge) r.degenerate = true;
      continue;
    }
    if (!inside) continue;
    const vec3 n = la::cross(b - a, c - a);
    const double h = la::dot(n, p - a);
    if (h == 0.0) {
      r.degenerate = true;  // `p` lies exactly in this face's plane.
      continue;
    }
    // The crossing is strictly above `p` when `p` is below the plane, which is
    // `h` and `n_z` carrying opposite signs.
    if ((h > 0.0) == (n.z > 0.0)) continue;
    ++r.crossings;
    r.w += n.z > 0.0 ? 1 : -1;
  }
  return r;
}

}  // namespace b3ray
