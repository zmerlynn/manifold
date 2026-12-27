// Copyright 2021 The Manifold Authors.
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

#pragma once

#include <utility>

#include "parallel.h"
#include "utils.h"
#include "vec.h"

namespace manifold {

inline vec3 SafeNormalize(vec3 v) {
  v = la::normalize(v);
  return std::isfinite(v.x) ? v : vec3(0.0);
}

inline int NextHalfedge(int current) {
  current += current % 3 == 2 ? -2 : 1;
  return current;
}

inline int PrevHalfedge(int current) {
  current += current % 3 == 0 ? 2 : -1;
  return current;
}

// Recover orientation when the determinant overflows or underflows.
// Keep the ordinary path unchanged; only retry an indeterminate
// result after exact, positive power-of-two scaling of each column.
inline bool IsTransformReflection(const mat3x4& transform) {
  const mat3 linear(transform);
  const double determinant = la::determinant(linear);
  if (std::isfinite(determinant) && determinant != 0.0) return determinant < 0;

  mat3 scaled;
  for (const int column : {0, 1, 2}) {
    const double scale = la::maxelem(la::abs(linear[column]));
    if (scale == 0.0) return false;
    int exponent;
    std::frexp(scale, &exponent);
    for (const int row : {0, 1, 2}) {
      scaled[column][row] = std::scalbn(linear[column][row], -exponent);
      // Do not discard a much smaller entry when scaling a column.
      if (std::scalbn(scaled[column][row], exponent) != linear[column][row])
        return determinant < 0;
    }
  }
  return la::determinant(scaled) < 0;
}

/**
When a transform is applied to the verts of an object, and different transform
is needed for the normals. Note that applying this transform will stretch their
length, so they should be renormalized after.
*/
inline mat3 NormalTransform(const mat3x4& transform) {
  const mat3 linear(transform);
  const mat3 normal = la::inverse(la::transpose(linear));
  if (la::all(la::isfinite(normal)) && normal != mat3(0.0)) return normal;

  const double scale = std::max({la::maxelem(la::abs(linear[0])),
                                 la::maxelem(la::abs(linear[1])),
                                 la::maxelem(la::abs(linear[2]))});
  if (!(scale > 0) || !std::isfinite(scale)) return normal;

  // A positive uniform factor changes normal lengths, not their directions.
  // Use a power of two to avoid introducing rounding into singular matrices.
  int exponent;
  std::frexp(scale, &exponent);
  const mat3 scaled = la::map(
      linear, [exponent](double x) { return std::scalbn(x, -exponent); });
  // Preserve the original result if a much smaller entry loses precision.
  if (la::map(scaled, [exponent](double x) {
        return std::scalbn(x, exponent);
      }) != linear)
    return normal;
  return la::inverse(la::transpose(scaled));
}

/**
 * Symbolic perturbation primitives shared by Boolean3 and Boolean2.
 * Carefully designed to minimize FP rounding error and eliminate it at edge
 * cases.
 */

inline double withSign(bool pos, double v) { return pos ? v : -v; }

/**
 * Interpolate the (y, z) of segment aL-aR at the given x. The choice of
 * (x - aL) vs (x - aR) is the smaller in magnitude, which keeps FP error
 * low near either endpoint. Positive tol allows clamping x to the segment
 * within that tolerance. Domain check via DEBUG_ASSERT.
 */
inline vec2 Interpolate(vec3 aL, vec3 aR, double x, double tol = 0) {
  const double clamped =
      la::clamp(x, std::min(aL.x, aR.x), std::max(aL.x, aR.x));
  DEBUG_ASSERT(std::abs(clamped - x) <= 2 * tol, logicErr,
               "Boolean manifold error: not in domain");
  x = clamped;

  const double dxL = x - aL.x;
  const double dxR = x - aR.x;
  DEBUG_ASSERT(dxL * dxR <= 0, logicErr,
               "Boolean manifold error: not in domain");
  const bool useL = fabs(dxL) < fabs(dxR);
  const vec3 dLR = aR - aL;
  const double lambda = (useL ? dxL : dxR) / dLR.x;
  if (!std::isfinite(lambda) || !std::isfinite(dLR.y) || !std::isfinite(dLR.z))
    return vec2(aL.y, aL.z);
  vec2 yz;
  yz[0] = lambda * dLR.y + (useL ? aL.y : aR.y);
  yz[1] = lambda * dLR.z + (useL ? aL.z : aR.z);
  return yz;
}

/**
 * Interpolate on the whole line through aL and aR: no clamping to the segment,
 * and always measured from aL. A tie decision compares a value with the same
 * value after its vertices are moved, so both must come from one formula, and
 * a moved point can lie a little outside its moved segment.
 */
inline vec2 InterpolateLine(vec3 aL, vec3 aR, double x) {
  const double dx = aR.x - aL.x;
  const double t = dx == 0 ? 0.5 : (x - aL.x) / dx;
  return vec2(aL.y + t * (aR.y - aL.y), aL.z + t * (aR.z - aL.z));
}

/**
 * Intersect two projected segments aL-aR and bL-bR. The segments are ordered
 * over the same x interval, and their y gaps must bracket zero. The returned
 * value is (x, y, a.z, b.z) at the crossing. Positive tol snaps b's endpoint
 * y coordinates to a's when they are within that tolerance.
 */
inline vec4 Intersect(const vec3& aL, const vec3& aR, vec3 bL, vec3 bR,
                      double tol = 0) {
  if (std::abs(bL.y - aL.y) <= tol) bL.y = aL.y;
  if (std::abs(bR.y - aR.y) <= tol) bR.y = aR.y;

  const double dyL = bL.y - aL.y;
  const double dyR = bR.y - aR.y;
  DEBUG_ASSERT(dyL * dyR <= 0 || std::min(fabs(dyL), fabs(dyR)) <= 2 * tol,
               logicErr, "Boolean manifold error: no intersection");
  const bool useL = fabs(dyL) < fabs(dyR);
  const double dx = aR.x - aL.x;
  double lambda = (useL ? dyL : dyR) / (dyL - dyR);
  if (!std::isfinite(lambda)) lambda = 0.0;
  lambda = useL ? la::clamp(lambda, 0.0, 1.0) : la::clamp(lambda, -1.0, 0.0);
  vec4 xyzz;
  xyzz.x = lambda * dx + (useL ? aL.x : aR.x);
  const double aDy = aR.y - aL.y;
  const double bDy = bR.y - bL.y;
  const bool useA = fabs(aDy) < fabs(bDy);
  xyzz.y = lambda * (useA ? aDy : bDy) +
           (useL ? (useA ? aL.y : bL.y) : (useA ? aR.y : bR.y));
  xyzz.z = lambda * (aR.z - aL.z) + (useL ? aL.z : aR.z);
  xyzz.w = lambda * (bR.z - bL.z) + (useL ? bL.z : bR.z);
  return xyzz;
}

/**
 * The (a.z, b.z) of Intersect, on the whole lines: no snapping of y within a
 * tolerance, and always measured from the left. For tie decisions, like
 * InterpolateLine.
 */
inline vec2 IntersectZ(const vec3& aL, const vec3& aR, const vec3& bL,
                       const vec3& bR) {
  const double dyL = bL.y - aL.y;
  const double dyR = bR.y - aR.y;
  const double t = dyL == dyR ? 0.5 : dyL / (dyL - dyR);
  return vec2(aL.z + t * (aR.z - aL.z), bL.z + t * (bR.z - bL.z));
}

/**
 * The long edge and short edge vectors start from the same point. Returns true
 * if they are colinear within epsilon.
 */
inline bool IsColinear(vec3 longEdge, vec3 shortEdge, double epsilon) {
  return length2(cross(longEdge, shortEdge)) <=
         length2(longEdge) * epsilon * epsilon;
}

/**
 * Does the point `q` lie EXACTLY in the plane of triangle `p0,p1,p2`, whose
 * unnormalized SOURCE cross product `n = cross(p1 - p0, p2 - p0)` the caller
 * already holds? One degree-3 orientation value in the input's own
 * coordinates, compared against exact zero - no tolerance, no band, no
 * snapping, and no integer or dyadic special case.
 *
 * PRECONDITION: `n` is that triangle's own cross product. Every caller either
 * forms it two lines up or reads it from a per-face table filled by the same
 * expression. It is a parameter rather than a local because two callers hold
 * it across many query points (`SegmentInTrianglePlane` across an edge's two
 * ends, `LabelSides`' depth sweep across a whole cohort) and recomputing it
 * per point would double the cross on a path measured at 7.6 million calls
 * over one sweep.
 *
 * THE CORNER CLAUSE, AND IT IS WHY THIS FUNCTION EXISTS.
 * `dot(n, q - p0)` is exactly zero for `q == p0`, because `q - p0` is exactly
 * `(0,0,0)` and no cancellation happens at all. **It is NOT exactly zero for
 * `q == p1` or `q == p2`**, where it becomes `dot(cross(u, v), u)` - a
 * SIX-MONOMIAL CANCELLATION that has to occur between products already formed
 * and rounded, rather than inside the operands. A corner of a triangle is in
 * that triangle's own plane by definition, so the true value is exactly zero
 * and any nonzero reading is simply wrong.
 *
 * MEASURED, and the two halves are separated rather than asserted
 * (`cru-claude-sharedzero`). At EXPRESSION level, 1,000,000 random triangles
 * per family with the library's own `-ffp-contract=off`: at full 53-bit
 * mantissas `q == p0` reads nonzero **0** times while `q == p1` reads nonzero
 * **659,868** times and `q == p2` **659,370**; on a quarter-grid dyadic or a
 * small-integer family all three read **0**. It is a MANTISSA-WIDTH question,
 * not a magnitude one: a width sweep puts the first failure at **18
 * significant bits** (23 of 200,000) and 0 at every width at or below 17,
 * because below that every monomial, both cross differences and all three
 * products are exactly representable and the cancellation is exact.
 * AT THE OPERATOR, whole 2,676-pose ledger: 22,952,392 endpoint evaluations,
 * **124,747 with `q == p0` of which 0 read nonzero**, and **243,606 with
 * `q == p1` or `q == p2` of which 96,737 read nonzero** - worst magnitude
 * 4.5e-13, both signs live, worst at coordinates of magnitude 17.68 (a
 * ROTATED pose). Witness, `sponge1.rot45`, `q` bit-identical to `p1`:
 * `p0 = (0.25, -0.70710678118654746, 0.5)`,
 * `p1 = (0.48570226039551584, -0.47140452079103162, 0.16666666666666666)`,
 * `p2 = (0.72140452079103157, -0.23570226039551584, 0.16666666666666666)`,
 * reading `-4.6259292692714861e-18` where the true value is exactly zero.
 *
 * WHY THE CLAUSE IS SPELLED AS AN EQUALITY AND NOT AS A RESPELLING, AND THIS
 * WAS MEASURED RATHER THAN PREFERRED. The obvious alternative is the
 * query-origin determinant `dot(cross(p0 - q, p1 - q), p2 - q)`, which is
 * exactly zero at ALL THREE corners by construction (one column is the zero
 * vector) with no test at all. It was built and swept: over the same ledger it
 * changes **79,349** answers where this clause changes **57,553** - and the
 * extra **21,796 are at points that share NO corner**, so they are a pure
 * change of rounding path with no certificate in either direction. Both give a
 * 0-line full-row ledger diff. The clause is preferred because every answer it
 * moves is provably right and it moves nothing else; the respelling is the
 * standard reconditioning move and here it buys nothing while moving 21,796
 * uncertified values.
 *
 * `q == p0` IS DELIBERATELY ABSENT from the test below and that is not an
 * oversight: it is unreachable, because `q == p0` makes the dot exactly zero
 * and the function has already returned. Adding it would be a dead disjunct.
 *
 * WHAT THIS DOES NOT FIX, said plainly. The rotation dependence recorded at
 * `SegmentInTrianglePlane` below is only PARTLY closed - all three rotations
 * now agree at a corner, and nothing about an in-plane point that is not a
 * corner has changed. A zero-area face still answers YES for every point,
 * exactly as before, and its callers exclude it themselves.
 */
inline bool PointInTrianglePlane(const vec3& q, const vec3& n, const vec3& p0,
                                 const vec3& p1, const vec3& p2) {
  if (la::dot(n, q - p0) == 0.0) return true;
  return q == p1 || q == p2;
}

/**
 * Do BOTH ends of segment `a`-`b` lie EXACTLY in the plane of triangle
 * `p0,p1,p2`? Two degree-3 orientation values in the input's own coordinates,
 * compared against exact zero - a structural fact about the input, decided by
 * sign evidence with no tolerance anywhere.
 *
 * THE QUESTION IS EXACT AND THIS EVALUATION OF IT IS NOT, and the two used to
 * be run together here by a comparison with `Shadows`. `Shadows` compares two
 * binary64 values that are already in hand, so it decides exactly what it is
 * asked. This ARITHMETIC first: `cross` rounds, then the height rounds, and it
 * takes `p0` - the triangle's FIRST STORED CORNER - as its origin, so ROTATING
 * the three corners moves the binary64 verdict while leaving the true value
 * alone. MEASURED at integer corners of magnitude 1e5, with the tested point
 * placed exactly in the plane by integer combination: 1,196 of 200,000 faces
 * flip, and 380 of 200,000 read NONZERO for a point that IS in the plane. Both
 * directions are live. `SourceNormal` in `src/boolean_result.cpp` carries the
 * witness by value and the SCOPE of the order-3 argument - what is shown there
 * is a measured limit on one family of spellings, not an impossibility.
 *
 * THE CORNER HALF OF THAT LIMIT IS NOW CLOSED ONE LEVEL DOWN, so read the
 * paragraph above as being about an in-plane point that is NOT a corner.
 * `PointInTrianglePlane` scores a query point bit-identical to `p1` or `p2` as
 * exactly in the plane, which it is by definition; measured over the whole
 * 2,676-pose ledger that is 96,737 wrong nonzero readings removed and 14,470
 * changes to THIS function's own answer.
 *
 * It lives here because TWO callers need the same answer and a second spelling
 * of it would be a second implementation of one decision: `boolean3.cpp`'s
 * one-operand tie policy asks it per (edge, face) candidate, and
 * `boolean_result.cpp`'s `EdgeInFacePlane` asks it of a halfedge. The normal is
 * the SOURCE cross product rather than `faceNormal_`, which
 * `SetFaceAndVertNormals` normalizes and which is therefore a rounded spelling
 * of the plane.
 */
inline bool SegmentInTrianglePlane(const vec3& a, const vec3& b, const vec3& p0,
                                   const vec3& p1, const vec3& p2) {
  const vec3 n = la::cross(p1 - p0, p2 - p0);
  return PointInTrianglePlane(a, n, p0, p1, p2) &&
         PointInTrianglePlane(b, n, p0, p1, p2);
}

/**
 * The dropped coordinate of an injective, axis-aligned plane chart. Equal
 * maxima use the fixed x, then y, then z priority, so every plane-chart
 * consumer shares one total convention.
 */
inline int GetAxisAlignedDropAxis(vec3 normal) {
  const vec3 absNormal = la::abs(normal);
  return (absNormal.z > absNormal.x && absNormal.z > absNormal.y) ? 2
         : (absNormal.y > absNormal.x)                            ? 1
                                                                  : 0;
}

/**
 * By using the closest axis-aligned projection to the normal instead of a
 * projection along the normal, we avoid introducing any rounding error.
 */
inline mat2x3 GetAxisAlignedProjection(vec3 normal) {
  const int drop = GetAxisAlignedDropAxis(normal);
  double xyzMax;
  mat3x2 projection;
  if (drop == 2) {
    projection = mat3x2({1.0, 0.0, 0.0},  //
                        {0.0, 1.0, 0.0});
    xyzMax = normal.z;
  } else if (drop == 1) {
    projection = mat3x2({0.0, 0.0, 1.0},  //
                        {1.0, 0.0, 0.0});
    xyzMax = normal.y;
  } else {
    projection = mat3x2({0.0, 1.0, 0.0},  //
                        {0.0, 0.0, 1.0});
    xyzMax = normal.x;
  }
  if (xyzMax < 0) projection[0] *= -1.0;
  return la::transpose(projection);
}

inline vec3 GetBarycentric(const vec3& v, const mat3& triPos,
                           double tolerance) {
  const mat3 edges(triPos[2] - triPos[1], triPos[0] - triPos[2],
                   triPos[1] - triPos[0]);
  const vec3 d2(la::dot(edges[0], edges[0]), la::dot(edges[1], edges[1]),
                la::dot(edges[2], edges[2]));
  const int longSide = d2[0] > d2[1] && d2[0] > d2[2] ? 0
                       : d2[1] > d2[2]                ? 1
                                                      : 2;
  const vec3 crossP = la::cross(edges[0], edges[1]);
  const double area2 = la::dot(crossP, crossP);
  const double tol2 = tolerance * tolerance;

  vec3 uvw(0.0);
  for (const int i : {0, 1, 2}) {
    const vec3 dv = v - triPos[i];
    if (la::dot(dv, dv) < tol2) {
      // Return exactly equal if within tolerance of vert.
      uvw[i] = 1;
      return uvw;
    }
  }

  int onEdge = longSide;
  if (d2[longSide] < tol2) {  // point
    return vec3(1, 0, 0);
  } else if (area2 > d2[longSide] * tol2) {  // triangle
    vec3 dist2;
    for (const int i : {0, 1, 2}) {
      const vec3 crossPv = la::cross(edges[i], v - triPos[Next3(i)]);
      dist2[i] = la::dot(crossPv, crossPv) / d2[i];
      uvw[i] = la::dot(crossPv, crossP);
    }
    // Near several edges of a thin triangle, only the nearest counts, as their
    // vert or the center can be far away.
    onEdge = la::argmin(dist2);
    const vec3 center = (triPos[0] + triPos[1] + triPos[2]) / 3.0;
    const bool isNearAll =
        la::maxelem(dist2) < tol2 && la::distance2(v, center) < tol2;
    if (isNearAll || dist2[onEdge] >= tol2) {
      const double sum = uvw[0] + uvw[1] + uvw[2];
      // If near all edges or all weights are zero, give each corner equal
      // weight.
      return isNearAll || sum == 0 ? vec3(1.0 / 3.0) : uvw / sum;
    }
  }
  // Return exactly equal if within tolerance of edge.
  const int nextV = Next3(onEdge);
  const double alpha = la::dot(v - triPos[nextV], edges[onEdge]) / d2[onEdge];
  uvw[onEdge] = 0;
  uvw[nextV] = 1 - alpha;
  uvw[Next3(nextV)] = alpha;
  return uvw;
}

/**
 * Temporary or value-style halfedge record. Persistent Manifold storage uses
 * Halfedges below, which derives endVert from the next halfedge in each face.
 */
struct Halfedge {
  int startVert, endVert;
  int pairedHalfedge;
  int propVert;
  bool IsForward() const { return startVert < endVert; }
  bool operator<(const Halfedge& other) const {
    return startVert == other.startVert ? endVert < other.endVert
                                        : startVert < other.startVert;
  }
};

class Halfedges {
 public:
  Halfedges() = default;
  explicit Halfedges(size_t size) { resize_nofill(size); }
  explicit Halfedges(const VecView<const Halfedge>& edges) { FromData(edges); }

  size_t size() const { return start_.size(); }
  bool empty() const { return start_.empty(); }

  bool Valid(int idx) const { return Pair(idx) >= 0; }
  int Tri(int idx) const { return idx / 3; }
  int Start(int idx) const { return start_[idx]; }
  int End(int idx) const { return start_[NextHalfedge(idx)]; }
  int Pair(int idx) const { return paired_[idx]; }
  int Prop(int idx) const { return propVert_[idx]; }
  int PropEnd(int idx) const { return propVert_[NextHalfedge(idx)]; }

  void MakeInvalid(int idx) {
    paired_[idx] = -1;
    start_[idx] = -1;
    start_[NextHalfedge(idx)] = -1;
    propVert_[idx] = -1;
  }
  void SetStart(int idx, int vert) { start_[idx] = vert; }
  void SetEnd(int idx, int vert) { start_[NextHalfedge(idx)] = vert; }
  void SetPair(int idx, int pair) { paired_[idx] = pair; }
  void SetProp(int idx, int prop) { propVert_[idx] = prop; }

  bool IsForward(int idx) const { return Start(idx) < End(idx); }

  Halfedge Get(int idx) const {
    return {Start(idx), End(idx), Pair(idx), Prop(idx)};
  }

  void Set(int idx, int startVert, int pairedHalfedge, int propVert) {
    SetStart(idx, startVert);
    SetPair(idx, pairedHalfedge);
    SetProp(idx, propVert);
  }

  void push_back(int startVert, int pairedHalfedge, int propVert) {
    start_.push_back(startVert);
    paired_.push_back(pairedHalfedge);
    propVert_.push_back(propVert);
  }

  void resize(size_t newSize) {
    start_.resize(newSize, -1);
    paired_.resize(newSize, -1);
    propVert_.resize(newSize, -1);
  }

  void resize_nofill(size_t newSize) {
    start_.resize_nofill(newSize);
    paired_.resize_nofill(newSize);
    propVert_.resize_nofill(newSize);
  }

  void clear(bool shrink = true) {
    start_.clear(shrink);
    paired_.clear(shrink);
    propVert_.clear(shrink);
  }

  void MakeUnique() {
    start_.MakeUnique();
    paired_.MakeUnique();
    propVert_.MakeUnique();
  }

  Vec<Halfedge> ToData() const {
    Vec<Halfedge> data(size());
    for_each_n(autoPolicy(size()), countAt(0), size(),
               [this, &data](int idx) { data[idx] = Get(idx); });
    return data;
  }

  void FromData(const VecView<const Halfedge>& data) {
    clear(true);
    resize_nofill(data.size());
    for_each_n(autoPolicy(data.size()), countAt(0), data.size(),
               [this, &data](int idx) {
                 start_[idx] = data[idx].startVert;
                 paired_[idx] = data[idx].pairedHalfedge;
                 propVert_[idx] = data[idx].propVert;
               });
#ifdef MANIFOLD_DEBUG
    DEBUG_ASSERT(data.size() % 3 == 0, topologyErr,
                 "Halfedges::FromData requires triangle faces!");
    for (size_t idx = 0; idx < data.size(); ++idx) {
      const int next = NextHalfedge(static_cast<int>(idx));
      if (data[idx].endVert >= 0 && data[next].startVert >= 0) {
        DEBUG_ASSERT(data[idx].endVert == data[next].startVert, topologyErr,
                     "Halfedges::FromData requires triangle-ordered edges!");
      }
    }
#endif
  }

  SharedVec<int> start_;
  SharedVec<int> paired_;
  SharedVec<int> propVert_;
};

struct Barycentric {
  int tri;
  vec4 uvw;
};

struct TriRef {
  /// The unique ID of the mesh instance of this triangle. If .meshID and .tri
  /// match for two triangles, then they are coplanar and came from the same
  /// face.
  int meshID;
  /// The OriginalID of the mesh this triangle came from. This ID is ideal for
  /// reapplying properties like UV coordinates to the output mesh.
  int originalID;
  /// If set as an input of MeshGL, it is passed along unchanged. This is how
  /// the user can tell us not to collapse certain edges: those that divide
  /// difference faceIDs. If not set, this is always -1.
  int faceID;
  /// Starts as a canonical
  /// triangle index, but after boolean operations it may refer to a triangle
  /// that is no longer present in this mesh.
  int triID;
};

/**
 * The name of one new-edge list, and whether naming it reversed the order the
 * caller discovered the two faces in. (This is the assembler's list name and
 * nothing else - not a construction key.)
 */
struct NewEdgeKey {
  std::pair<int, int> faces;
  /// True when .faces is the caller's (first, second) reversed. The caller
  /// XORs it into the halfedge direction, so the two ends of one segment stay
  /// a start and an end however the pair is named.
  bool swapped;
};

/**
 * How a new-edge list is named. When a face is cut by another face, the shared
 * segment goes into a list named by the two faces, and both ends of the segment
 * must reach the SAME list.
 *
 * CrossMeshKeyOrder is the shipped policy and the only one the boolean uses:
 * two operands are two index spaces, so "P's face first" names every pair, and
 * the caller's `forward` already says which operand it is walking.
 */
struct CrossMeshKeyOrder {
  static NewEdgeKey Key(int first, int second, bool forward) {
    return forward ? NewEdgeKey{{first, second}, false}
                   : NewEdgeKey{{second, first}, true};
  }
};

/**
 * The same naming for ONE operand, where there is no P and no Q: the two faces
 * are indices into one space, so the smaller one names the pair. This is what
 * lands both ends of a self-overlap segment - discovered once as (f, g) and
 * once as (g, f) - in one list instead of two mirrored ones, and it keeps them
 * a start and an end because the two orders disagree on .swapped.
 *
 * `forward` is ignored: with one operand there is no other operand to be
 * walking. first == second does not arise (a face's own edge does not cut it);
 * if it ever did, both ends would name one list with one direction, and
 * PairUp's even-count assertion is what would see it.
 */
struct SelfKeyOrder {
  static NewEdgeKey Key(int first, int second, bool /*forward*/) {
    return first <= second ? NewEdgeKey{{first, second}, false}
                           : NewEdgeKey{{second, first}, true};
  }
};

/**
 * The winding number on BOTH sides of the sheet a query point lies on.
 *
 * `Impl::PointWinding` answers one number, and for a point that is NOT on the
 * mesh that is the whole answer. For a point ON the mesh - which is every
 * source vertex of a one-operand run - one number is not an answer at all: the
 * winding differs across the sheet, and which side is solid is exactly the
 * question a self-overlap remover asks about that sheet.
 *
 * `wPlus` is the side the sheet's own face normals point TO; `wMinus` is the
 * other side. Crossing an oriented sheet along its normal decreases the winding
 * by one, so `wMinus == wPlus + 1` whenever exactly one sheet passes through
 * the point.
 *
 * **ONLY `wMinus` IS MEASURED, AND THIS STRUCT NOW PUBLISHES NOTHING ELSE.**
 * `LabelSides` sums a ray count per vertex; it never evaluates the other side
 * independently. It used to publish `wPlus` as a second `Vec<int>` filled by
 * one unconditional `wMinus[i] - 1` loop, then as a `Plus(vert)` ACCESSOR
 * spelling the same subtraction, and now as neither. Two stored fields with
 * one measurement behind them let an argument that is really about the
 * DEFINITION read as if it were about the geometry, which is what
 * `cru-driver-attack` surface 2 caught: `Include`'s `{0, 1}` range was
 * defended from "`wMinus == wPlus + 1` (one sheet through the point)" when the
 * code wrote that identity on every input, coincident stacks included.
 *
 * AND THE ACCESSOR HAD THE SAME DEFECT ONE LEVEL DOWN, WHICH IS WHY IT IS GONE
 * AND WHY ITS DELETION IS NOT A REPAIR. `wMinus - 1` asserts that exactly one
 * sheet lies between the two flanking cells. At an exactly coincident contact
 * that is FALSE and the true gap is the multiplicity
 *
 *     wMinus - wPlus = 1 + (same-facing coincident) - (opposite-facing)
 *
 * derived in two lines from "winding is the sum of the shells' windings" and
 * graded at 216,216 of 216,216 halfedges over 1,591 box-union poses
 * (`cru-claude-multiproof`). It reaches 3 and -1 on committed poses, so the
 * subtraction is wrong in both directions there.
 *
 * **THE SUBTRACTION IS STILL PERFORMED. IT IS NOW WRITTEN WHERE IT IS ASSUMED
 * INSTEAD OF WHERE IT LOOKS LIKE A DEFINITION** - three sites, all in the
 * driver's edge walk and its coincident-sheet order, each spelling
 * `wMinus[...] - 1` in view of the geometry it is asserting about. That is the
 * whole of what deleting the accessor buys, and this paragraph says so rather
 * than claiming a fix. **THE DECLARED GAP IS THE MULTIPLICITY** and it is not
 * closed here.
 *
 * WHAT WOULD CHANGE THIS - AND TWO CHUNKS THAT POINTED AT IT HAVE BEEN BUILT
 * AND REFUTED. Storing `wPlus` as a second field was built by
 * `cru-wplus-build`: measured, it gains 35 poses, COSTS 16
 * (`cop.tee.through.y`, `cop.tee.through.zm` and 14 dyadic, every one
 * `kEdgeWalkArrives`), and TWO of the 35 publish a WRONG SOLID (`dyadic.5` at
 * 8 against 9, `dyadic.10` at 8 against 10). Carrying the multiplicity as a
 * RUNNING integer in the walk, derived from the coplanar partners' clips, was
 * built by `cru-claude-dropplus`: `+0 / -176` on the whole ledger, and the
 * decode says why - the walk asks `Include` at an EDGE while a multiplicity is
 * a property of a SHEET, and at a CREASE those are not the same object
 * (`dyadic.11`, where the winding around one source edge takes three values).
 * Held at `.claude/lane-reports/cru-claude-dropplus-chunk23-mult.patch`.
 *
 * AND THE PER-VERTEX FAMILY IS RULED OUT FOR BOTH SIDES, MEASURED RATHER THAN
 * ARGUED. The winding OUTSIDE a vertex is not one number - it differs by
 * DIRECTION. `MirrorStep.TheWindingOutsideAVertexIsNotOneNumber` probes
 * `dyadic.91`'s `(0.5, 0, 0.25)`, one cube's corner lying in the INTERIOR of
 * the other's face, and reads 0 out through one of the three faces meeting
 * there and 1 out through the other two. `cru-claude-bothsides` re-read that
 * same witness with a complete octant enumeration: `wMinus` is CONSTANT 2 over
 * that star while `wPlus` reads 0,1,1,1, and the whole variation is the
 * multiplicity.
 *
 * THAT ONE WITNESS USED TO CARRY A GENERALIZATION HERE - "the direction
 * dependence belongs to `wPlus`, the KEY for `wMinus` is fine" - AND IT IS
 * REFUTED, at exactly the vertex the reflex line of work is stuck on.
 * `cru-claude-slotsunder` enumerated all eight octants at `reflex.notch.11`'s
 * `(2,2,2)`, complete rather than merely sound (every face plane through it is
 * axis-parallel) and with no UNKNOWN reading. Part A is `[0,4]^3 \ [2,4]^3`
 * and part B is `[0,2] x [1,3] x [0.5,2.5]`, so the winding around that corner
 * is 2 in the four `x < 2` octants, 1 in three more, and 0 in the notch void.
 * The four faces cornered there take their minus side from their own local
 * quadrant, giving `wMinus` = 1, 1, 2, 2 while `wPlus` is CONSTANT 0 - the
 * exact inverse of `dyadic.91`. **BOTH MEASUREMENTS STAND; NEITHER SIDE IS THE
 * ONE THAT VARIES.** Over that pose's 22 vertices `wPlus` varies at five and
 * `wMinus` at one, and never both at the same vertex.
 *
 * SO THIS STRUCT CARRIES ONE WINDING FOR THE REASON ABOVE AND NOT FOR THAT
 * ONE: storing the second side was BUILT TWICE and cost 16 poses with two
 * wrong solids, and the running multiplicity cost 176 rows. Direction
 * dependence is a property of the winding on both sides, not an argument for
 * the key. `fromMeasurement` below is NOT a second winding - it is provenance
 * for the one above, and the paragraph on it says what it is for.
 */
struct TwoSidedWinding {
  Vec<int> wMinus;
  // WHERE `wMinus[v]` CAME FROM, one char per vertex, `in.NumVert()` long by
  // construction exactly like `wMinus`. 1 where `LabelSides` step 5 overwrote
  // the step-3 spanning-tree integral with a per-face measurement, 0 where the
  // integral survived. All zero when the caller passes no `faceWMinus`,
  // because then step 5 never runs.
  //
  // WHO READS IT AND WHY. `RemoveOverlaps3D`'s edge walk
  // (`boolean_result.cpp`, `kEdgeWalkArrives`) asserts that `wMinus` is a
  // POTENTIAL for the walk's step cochain. Step 3 builds it as one; step 5
  // then overwrites part of it with a quantity that answers a different
  // question, so at a step-5 vertex that assertion is asking for a property
  // the design deliberately gave up. This column is how the consumer tells the
  // two assignments apart - it cannot be recovered from `wMinus` itself,
  // because the measurement and the integral produce values from the same
  // small set.
  //
  // IT IS NOT AN ERROR FLAG AND NOT A CONFIDENCE. A 1 does not mean the label
  // is wrong; step 5 exists because the measurement is the better answer where
  // one exists. It means only that this vertex's label is not the tree
  // integral, so the coboundary identity the walk checks does not follow.
  Vec<char> fromMeasurement;
  // PER HALFEDGE, WHAT ITS OWN LABEL ADDS TO ITS START'S (`CornerOffsets`,
  // boolean_result.cpp). Empty when no vertex needs it, and 0 everywhere but at
  // a vertex where two of the mesh's own faces cross.
  Vec<int> startOffset;

  /// The label just past the start of halfedge `h`, along it.
  int At(const Halfedges& halfedge, int h) const {
    return wMinus[halfedge.Start(h)] +
           (startOffset.empty() ? 0 : startOffset[h]);
  }
};

/**
 * The inclusion value of one source vertex, in `i03`'s own contract:
 * `|value|` output copies, and a NEGATIVE value means the halfedges leaving
 * that vertex are emitted reversed (`boolean_result.cpp` `DuplicateHalfedges`,
 * `AppendPartialEdges`). This is the one-operand replacement for upstream's
 * `i03 = c1 + c3*w03` (`boolean_result.cpp:827-830`), which is an OP-CODED
 * transform of a CROSS-mesh winding and has no meaning for one mesh.
 *
 * THE RULE. Keep the sheet exactly when it separates `{w >= 1}` from its
 * complement, and keep it with the orientation that puts its normals on the
 * side that is NOT in the solid:
 *
 *     Include = (wMinus >= 1) - (wPlus >= 1)
 *
 * THE FUNCTION'S RANGE IS `{-1, 0, 1}`. `Include(1, 0)` is `-1` and always
 * was; the sign is real and `i03`'s consumers read it (`DuplicateHalfedges`
 * swaps the halfedges when the inclusion is negative).
 *
 * WHAT THIS OPERATOR REACHES IS `{0, 1}`, AND THE REASON IS THE DEFINITION OF
 * ITS INPUT, NOT THE GEOMETRY. The two remaining call sites are the edge walk's
 * retention tests, both `Include(w, w + 1)` on the walk's running OUTSIDE
 * winding (`boolean_result.cpp`), so
 *
 *     Include(w, w + 1) == [w == 0]
 *
 * - a function of ONE integer, whatever the geometry is.
 *
 * THE ONE-SHEET SUBSTITUTION IS NO LONGER WHAT MAKES THAT SOUND, and this
 * paragraph used to say it was. `cru-claude-cuttile` (2026-08-25) moved the
 * walk's SEED off `wMinus[startVert] - 1` and onto `wMinus[startVert] - m`,
 * with `m` the exact-coincidence multiplicity of the walked edge's own two
 * faces, because the constant asserted exactly one sheet between the cells
 * flanking the edge and a coincident stack has `m`. What keeps the two TESTS
 * above at `+ 1` is an identity rather than an assertion: for `m >= 1` and
 * `w >= 0`,
 *
 *     Include(w, w + m) = 1 - [w >= 1] = [w == 0] = Include(w, w + 1)
 *
 * so the multiplicity cannot reach them on any input whose winding is
 * non-negative, which is every concatenation of closed outward parts. They
 * differ only at `w < 0`, which needs an IMMERSED shell, and an immersed shell
 * carrying an exactly coincident stack is UNGRADED - the corpus contains no
 * such input. This used to be
 * argued from "`wMinus == wPlus + 1` (one sheet through the point)", which
 * reads as a fact about sheets and is not one: the code writes that identity
 * unconditionally, on a coincident stack as readily as on a lone shell, so the
 * argument could not fail and neither could the test that asserted it
 * (`cru-driver-attack` surface 2). The conclusion survived; the reason did not.
 *
 * AND THE PER-VERTEX CALL SITE IS GONE, WHICH NARROWS THIS PARAGRAPH RATHER
 * THAN WEAKENING IT. `i03` used to be built as `Include(wMinus - 1, wMinus)`;
 * that is `[w == 1]` for every `int w`, so `boolean_result.cpp` now writes the
 * reduced form and does not call this function at a vertex at all. The
 * remaining callers are the edge walk's two retention tests, both of the form
 * above, so the reduction stated here is now the whole of what the operator
 * asks.
 *
 * THE FALSIFIER, therefore, is not a mesh - no mesh can produce `-1` here
 * while every caller writes `Include(w - 1, w)`. It is a walk that asks the
 * two sides with the MULTIPLICITY between them, which is what the coplanar
 * adjudication needs; `Include(w - m, w)` reaches `-1` at `m < 0`, and `m`
 * reaches `-1` on `cop.four.stack.z`.
 * `IncludeReturnsMinusOneOnAnIndependentPair` pins that the negative arm is
 * live in the function. `LabelSidesPublishesOnlyOneMeasurement` used to pin the
 * identity that keeps this operator out of it and is DELETED with the accessor
 * it asserted, exactly as its own comment pre-declared - so what enforces this
 * paragraph now is that every `Include(` call site in `src/` is in view. There
 * are SIX, and this count has now been wrong twice - it said four all writing
 * `w - 1` until the coincident-stack closure made that false, then five.
 * `ProtoFaceBitRetention` writes `Include(w - m, w)` at TWO of them, and they
 * ask the same question at different granularity: its UNCUT stack arm asks it
 * once for a whole face, and its `need` loop asks it PER CORNER of a CUT stack
 * member, where no whole-face `w` exists because the face straddles a cell
 * boundary. The walk's four retention calls write `Include(w, w + 1)` on a
 * running winding that is now SEEDED with the multiplicity. `m` is a group
 * size and is at least 1 at every one of them, so the negative arm is still
 * unreachable from this operator; the `m < 0` route the sentence above names
 * is the SIGNED gap `1 + same - opposite`, which nothing in `src/` passes to
 * this function.
 *
 * A self-overlap removal therefore NEVER REVERSES a source sheet. Upstream
 * needs the negative arm because `Subtract` inverts a whole operand; we have
 * no second operand to invert.
 *
 * THE LEVEL. `level` is the threshold of the solid being bounded: the sheet is
 * kept where it separates `{w >= level}` from its complement. Every caller
 * that does not pass it asks `{w >= 1}`, the operator's own answer, and the
 * expression is then the one above token for token. A one-part pass asked for
 * `{w >= k}` (`RemoveOverlaps3DAtLevel`) passes `k` here and at every other
 * site in its path that encodes the threshold. `{w >= k}` is `{w - (k - 1) >=
 * 1}`, so the range argument above carries over with `w` read as
 * `w - (k - 1)`.
 */
inline int Include(int wPlus, int wMinus, int level = 1) {
  return static_cast<int>(wMinus >= level) - static_cast<int>(wPlus >= level);
}

/**
 * How `AssembleHalfedgeLoops` (face_op.cpp) continues the boundary walk when
 * one face's halfedges leave the SAME vertex more than once. Which one it takes
 * decides the answer, so it is a policy, and this is the parameter that lets a
 * caller say which policy it wants.
 *
 * FirstStoredSuccessor is upstream's shipped behaviour, written down: take the
 * slot that was filled first. The two-operand boolean is entitled to it
 * because the situation cannot arise there - `expandP` perturbs coincident
 * points apart, so one face never meets a vertex twice - and that entitlement
 * is what the `DEBUG_ASSERT` in the walk states. `kResolvesRepeatedVertices`
 * is false, so under this policy the walk compiles to the same single
 * `multimap::find` it has always been.
 */
struct FirstStoredSuccessor {
  static constexpr bool kResolvesRepeatedVertices = false;
  FirstStoredSuccessor(mat2x3, VecView<const vec3>) {}
};

/**
 * The successor for a ONE-OPERAND run, where a vertex a face meets twice is
 * the normal case rather than an impossibility: two sheets of one mesh can
 * pass through one point, and nothing may perturb them apart.
 *
 * THE RULE. Project the face with its own axis-aligned projection, which the
 * boundary is CCW in. Arriving at vertex `v` along a halfedge, take the
 * outgoing halfedge reached FIRST by sweeping CLOCKWISE from the direction
 * back along the arrival. That is the edge bounding the wedge of face interior
 * at `v`, so the walk stays on the sheet it arrived on instead of splicing two
 * sheets into one loop. The sweep is half-open: a direction lying exactly back
 * along the arrival counts as a full turn and is taken LAST, so a slit is
 * traversed only when nothing else bounds the wedge.
 *
 * THE EVIDENCE IS SIGNS, NOT ANGLES. Nothing here computes or compares an
 * angle, a slope or a length. A candidate is placed in the sweep by the SIGN
 * of `cross(back, d)`, and where that is zero by the SIGN of `dot(back, d)`;
 * two candidates in the same quarter of the sweep are ordered by the SIGN of
 * `cross(a, b)`. The projection selects and negates coordinates and so is
 * exact (shared.h `GetAxisAlignedProjection`), which makes each direction an
 * exact difference of two input coordinates, and each sign one 2x2
 * determinant - the same evidence class as `CCW`. Ties are broken by the
 * earlier slot, a fixed symbolic rule, so the pick is total.
 */
struct RotationalSuccessor {
  static constexpr bool kResolvesRepeatedVertices = true;

  RotationalSuccessor(mat2x3 projection, VecView<const vec3> vertPos)
      : projection_(projection), vertPos_(vertPos) {}

  /**
   * True when the halfedge in slot `candidate` is reached before the one in
   * slot `incumbent`, sweeping from the halfedge in slot `arrived`. All three
   * are offsets into `faceStart`, this face's halfedges; `candidate` and
   * `incumbent` both start at `faceStart[arrived].endVert`.
   */
  bool Precedes(int candidate, int incumbent, int arrived,
                const Halfedge* faceStart) const {
    const vec2 v = Project(faceStart[arrived].endVert);
    const vec2 back = Project(faceStart[arrived].startVert) - v;
    const vec2 a = Project(faceStart[candidate].endVert) - v;
    const vec2 b = Project(faceStart[incumbent].endVert) - v;

    const int quarterA = SweepQuarter(back, a);
    const int quarterB = SweepQuarter(back, b);
    if (quarterA != quarterB) return quarterA < quarterB;
    // Inside one quarter every direction is within half a turn of every
    // other, so one determinant orders them: `a` is reached first exactly
    // when `b` lies clockwise of it.
    const double turn = Cross(a, b);
    if (turn != 0) return turn < 0;
    return candidate < incumbent;
  }

 private:
  vec2 Project(int vert) const { return projection_ * vertPos_[vert]; }

  static double Cross(vec2 a, vec2 b) { return a.x * b.y - a.y * b.x; }

  /// Which quarter of the clockwise sweep from `back` the direction `d` falls
  /// in: 0 = the open half turn clockwise of `back`, 1 = exactly half a turn,
  /// 2 = the open half turn after that, 3 = a full turn (straight back along
  /// the arrival), 4 = no direction at all (a zero-length halfedge).
  static int SweepQuarter(vec2 back, vec2 d) {
    const double side = Cross(back, d);
    if (side < 0) return 0;
    if (side > 0) return 2;
    const double along = back.x * d.x + back.y * d.y;
    if (along < 0) return 1;
    if (along > 0) return 3;
    return 4;
  }

  mat2x3 projection_;
  VecView<const vec3> vertPos_;
};

/**
 * This is a temporary edge structure which only stores edges forward and
 * references the halfedge it was created from.
 */
struct TmpEdge {
  int first, second, halfedgeIdx;

  TmpEdge() {}
  TmpEdge(int start, int end, int idx) {
    first = std::min(start, end);
    second = std::max(start, end);
    halfedgeIdx = idx;
  }

  bool operator<(const TmpEdge& other) const {
    return first == other.first ? second < other.second : first < other.first;
  }
};

Vec<TmpEdge> inline CreateTmpEdges(const Halfedges& halfedge) {
  Vec<TmpEdge> edges(halfedge.size());
  for_each_n(autoPolicy(edges.size()), countAt(0), edges.size(),
             [&edges, &halfedge](const int idx) {
               edges[idx] = TmpEdge(halfedge.Start(idx), halfedge.End(idx),
                                    halfedge.IsForward(idx) ? idx : -1);
             });

  size_t numEdge =
      remove_if(edges.begin(), edges.end(),
                [](const TmpEdge& edge) { return edge.halfedgeIdx < 0; }) -
      edges.begin();
  DEBUG_ASSERT(numEdge == halfedge.size() / 2, topologyErr, "Not oriented!");
  edges.resize(numEdge);
  return edges;
}

#ifdef MANIFOLD_DEBUG
inline std::ostream& operator<<(std::ostream& stream, const Halfedge& edge) {
  return stream << "startVert = " << edge.startVert
                << ", endVert = " << edge.endVert
                << ", pairedHalfedge = " << edge.pairedHalfedge
                << ", propVert = " << edge.propVert;
}

inline std::ostream& operator<<(std::ostream& stream, const Barycentric& bary) {
  return stream << "tri = " << bary.tri << ", uvw = " << bary.uvw;
}

inline std::ostream& operator<<(std::ostream& stream, const TriRef& ref) {
  return stream << "meshID: " << ref.meshID
                << ", originalID: " << ref.originalID
                << ", faceID: " << ref.faceID << ", triID: " << ref.triID;
}
#endif
}  // namespace manifold
