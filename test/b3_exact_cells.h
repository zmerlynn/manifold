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

// AN EXACT, BOOLEAN-FREE GRADE OF AN OUTPUT AGAINST ITS INPUT'S OWN WINDING.
// TEST-SIDE ONLY.
//
// WHAT IT ANSWERS. For an input mesh (self-overlapping, any winding) and an
// output mesh, both with every triangle in a coordinate plane: is the output
// the solid `{w_in >= level}`, cell for cell? The grid is every coordinate of
// both meshes on each axis, so on every cell both windings are constant and
// the grade is COMPLETE, not sampled. No upstream boolean and no winding query
// is called, so it cannot agree with the operator by sharing a route with it.
//
// HOW IT IS EXACT. Every coordinate is a dyadic rational. They are scaled by
// one power of two to integers (`__int128`), cell centres are sums of two
// neighbouring grid integers (the doubled midpoint), and every comparison is
// an integer sign. The winding at a cell centre is the signed count of
// z-facing triangles above it whose xy shadow contains it. A centre lying on a
// shadow's edge is decided by simulation of simplicity - the point is read as
// `(x + e, y + e^2)` for an infinitesimal `e` - which counts it in exactly one
// of two triangles sharing that edge. z-facing triangles of zero area count
// nothing, and x- and y-facing triangles are never crossed by a z ray.
//
// WHEN IT DOES NOT GRADE, and it says so rather than guessing: a non-finite
// coordinate; a coordinate set whose span from its lowest set bit to its top
// exceeds 61 bits (the integers would not fit); or a triangle that is not in a
// coordinate plane, where the grid would not be complete.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "manifold/manifold.h"

namespace b3exact {

using manifold::vec3;

struct CellMesh {
  std::vector<vec3> vert;
  std::vector<std::array<int, 3>> tri;
};

inline CellMesh FromMeshGL(const manifold::MeshGL64& m) {
  CellMesh out;
  const size_t np = m.numProp;
  for (size_t v = 0; v * np < m.vertProperties.size(); ++v)
    out.vert.push_back(vec3(m.vertProperties[np * v],
                            m.vertProperties[np * v + 1],
                            m.vertProperties[np * v + 2]));
  for (size_t t = 0; t + 2 < m.triVerts.size(); t += 3)
    out.tri.push_back({static_cast<int>(m.triVerts[t]),
                       static_cast<int>(m.triVerts[t + 1]),
                       static_cast<int>(m.triVerts[t + 2])});
  return out;
}

struct CellGrade {
  bool graded = false;
  std::string why;  // why it did not grade, when it did not
  long cells = 0;
  // cells whose output membership differs from `{w_in >= level}`
  long cellsWrong = 0;
  // cells where the output's own winding is not 0 or 1
  long cellsNotSolid = 0;
  // the symmetric difference volume, rounded only for the message
  double symDiff = 0;
  bool Exact() const { return graded && cellsWrong == 0 && cellsNotSolid == 0; }
  std::string Say() const {
    if (!graded) return "NOT GRADED: " + why;
    return std::string(Exact() ? "EXACT" : "DIFFERS") +
           " cells=" + std::to_string(cells) +
           " wrong=" + std::to_string(cellsWrong) +
           " notSolid=" + std::to_string(cellsNotSolid) +
           " sym=" + std::to_string(symDiff);
  }
};

namespace detail {
using Int = __int128;

inline int Sign(Int x) { return x > 0 ? 1 : x < 0 ? -1 : 0; }

// The exponent of the lowest set bit of a finite nonzero double.
inline int LowBit(double c) {
  int e = 0;
  const double m = std::frexp(std::fabs(c), &e);  // c = m 2^e, m in [0.5, 1)
  uint64_t mant = static_cast<uint64_t>(std::ldexp(m, 53));
  int low = e - 53;
  while ((mant & 1u) == 0) {
    mant >>= 1;
    ++low;
  }
  return low;
}

struct Scaled {
  std::vector<std::array<Int, 3>> vert;  // 2 * coordinate / 2^low, exact
};

struct ZFace {
  std::array<std::array<Int, 2>, 3> p;
  Int z;
  int area;  // sign of the shadow's orientation, +1 for a +z normal
};

// `orient(a, b, q)` with `q` read as `(x + e, y + e^2)`.
inline int OrientSoS(const std::array<Int, 2>& a, const std::array<Int, 2>& b,
                     Int qx, Int qy) {
  const Int o = (b[0] - a[0]) * (qy - a[1]) - (b[1] - a[1]) * (qx - a[0]);
  if (o != 0) return Sign(o);
  if (b[1] != a[1]) return -Sign(b[1] - a[1]);
  return Sign(b[0] - a[0]);
}

inline bool Contains(const ZFace& f, Int qx, Int qy) {
  for (int i = 0; i < 3; ++i)
    if (OrientSoS(f.p[i], f.p[(i + 1) % 3], qx, qy) != f.area) return false;
  return true;
}
}  // namespace detail

// Grade `out` against `{w_in >= level}`.
inline CellGrade GradeAgainstInputWinding(const CellMesh& in,
                                          const CellMesh& out, int level = 1) {
  using detail::Int;
  CellGrade g;
  int low = 0, high = 0;
  bool any = false;
  for (const CellMesh* m : {&in, &out})
    for (const vec3& p : m->vert)
      for (int c = 0; c < 3; ++c) {
        if (!std::isfinite(p[c])) {
          g.why = "a coordinate is not finite";
          return g;
        }
        if (p[c] == 0.0) continue;
        int e = 0;
        std::frexp(p[c], &e);
        const int lb = detail::LowBit(p[c]);
        low = any ? std::min(low, lb) : lb;
        high = any ? std::max(high, e) : e;
        any = true;
      }
  if (any && high - low > 61) {
    g.why = "the coordinates span more than 61 bits";
    return g;
  }
  const auto scale = [&](double c) -> Int {
    // exact: c / 2^low is an integer below 2^61
    return static_cast<Int>(std::ldexp(c, -low)) * 2;
  };
  std::array<std::vector<Int>, 3> grid;
  std::vector<detail::ZFace> zIn, zOut;
  for (int which = 0; which < 2; ++which) {
    const CellMesh& m = which == 0 ? in : out;
    std::vector<std::array<Int, 3>> sv;
    for (const vec3& p : m.vert) {
      sv.push_back({scale(p.x), scale(p.y), scale(p.z)});
      for (int c = 0; c < 3; ++c) grid[c].push_back(sv.back()[c]);
    }
    for (const auto& t : m.tri) {
      const auto& a = sv[t[0]];
      const auto& b = sv[t[1]];
      const auto& c = sv[t[2]];
      int axis = -1;
      for (int k = 0; k < 3; ++k)
        if (a[k] == b[k] && b[k] == c[k]) axis = k;
      if (axis < 0) {
        g.why = which == 0 ? "an input triangle is not in a coordinate plane"
                           : "an output triangle is not in a coordinate plane";
        return g;
      }
      if (axis != 2) continue;
      detail::ZFace f;
      f.p = {{{a[0], a[1]}, {b[0], b[1]}, {c[0], c[1]}}};
      f.z = a[2];
      const Int o =
          (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
      f.area = detail::Sign(o);
      if (f.area == 0) continue;
      (which == 0 ? zIn : zOut).push_back(f);
    }
  }
  for (auto& axis : grid) {
    std::sort(axis.begin(), axis.end());
    axis.erase(std::unique(axis.begin(), axis.end()), axis.end());
  }
  g.graded = true;
  const auto width = [&](int c, size_t i) {
    return std::ldexp(static_cast<double>(grid[c][i + 1] - grid[c][i]) / 2.0,
                      low);
  };
  std::vector<std::pair<Int, int>> hitsIn, hitsOut;
  for (size_t i = 0; i + 1 < grid[0].size(); ++i)
    for (size_t j = 0; j + 1 < grid[1].size(); ++j) {
      // doubled-unit centre of the column: the sum of its two grid values,
      // halved, which is exact because every grid value is even
      const Int qx = (grid[0][i] + grid[0][i + 1]) / 2;
      const Int qy = (grid[1][j] + grid[1][j + 1]) / 2;
      hitsIn.clear();
      hitsOut.clear();
      for (const auto& f : zIn)
        if (detail::Contains(f, qx, qy)) hitsIn.push_back({f.z, f.area});
      for (const auto& f : zOut)
        if (detail::Contains(f, qx, qy)) hitsOut.push_back({f.z, f.area});
      for (size_t k = 0; k + 1 < grid[2].size(); ++k) {
        const Int qz = (grid[2][k] + grid[2][k + 1]) / 2;
        int wIn = 0, wOut = 0;
        for (const auto& h : hitsIn)
          if (h.first > qz) wIn += h.second;
        for (const auto& h : hitsOut)
          if (h.first > qz) wOut += h.second;
        ++g.cells;
        const bool truth = wIn >= level;
        const bool emitted = wOut >= 1;
        if (wOut != 0 && wOut != 1) ++g.cellsNotSolid;
        if (truth != emitted) {
          ++g.cellsWrong;
          g.symDiff += width(0, i) * width(1, j) * width(2, k);
        }
      }
    }
  return g;
}

// THE CORNERS WHERE THREE SHEETS OF THE INPUT CROSS, read exactly from the
// input's own winding. For an input whose triangles all lie in coordinate
// planes, the winding is constant on every cell of the grid of its own
// coordinates, so the eight cells around a grid vertex are its eight octants.
// A vertex is a three-sheet crossing when those eight windings are
// `w0 + dx sx + dy sy + dz sz` (`s` in {0, 1}, 1 on the high side of each
// axis) with all three `d` nonzero: one sheet through it normal to each axis.
// `w` is indexed `sx + 2 sy + 4 sz`. `sourceVertex` says the position is also
// a vertex of the input mesh. Empty, with `why` set, where the grade above
// would not grade.
struct Corner {
  vec3 pos;
  std::array<int, 8> w;
  std::array<int, 3> d;
  bool sourceVertex = false;
  // the octant with every sheet's normal pointing at it, the lowest winding
  int Front() const {
    return w[(d[0] < 0 ? 1 : 0) + 2 * (d[1] < 0 ? 1 : 0) +
             4 * (d[2] < 0 ? 1 : 0)];
  }
  int OctantsIn(int level) const {
    int n = 0;
    for (const int x : w) n += x >= level ? 1 : 0;
    return n;
  }
};

struct CornerCensus {
  bool graded = false;
  std::string why;
  std::vector<Corner> corners;
};

inline CornerCensus ThreeSheetCorners(const CellMesh& in) {
  using detail::Int;
  CornerCensus out;
  int low = 0;
  bool any = false;
  int high = 0;
  for (const vec3& p : in.vert)
    for (int c = 0; c < 3; ++c) {
      if (!std::isfinite(p[c])) {
        out.why = "a coordinate is not finite";
        return out;
      }
      if (p[c] == 0.0) continue;
      int e = 0;
      std::frexp(p[c], &e);
      const int lb = detail::LowBit(p[c]);
      low = any ? std::min(low, lb) : lb;
      high = any ? std::max(high, e) : e;
      any = true;
    }
  if (any && high - low > 61) {
    out.why = "the coordinates span more than 61 bits";
    return out;
  }
  const auto scale = [&](double c) -> Int {
    return static_cast<Int>(std::ldexp(c, -low)) * 2;
  };
  std::array<std::vector<Int>, 3> grid;
  std::vector<std::array<Int, 3>> sv;
  for (const vec3& p : in.vert) {
    sv.push_back({scale(p.x), scale(p.y), scale(p.z)});
    for (int c = 0; c < 3; ++c) grid[c].push_back(sv.back()[c]);
  }
  std::vector<detail::ZFace> zf;
  for (const auto& t : in.tri) {
    const auto& a = sv[t[0]];
    const auto& b = sv[t[1]];
    const auto& c = sv[t[2]];
    int axis = -1;
    for (int k = 0; k < 3; ++k)
      if (a[k] == b[k] && b[k] == c[k]) axis = k;
    if (axis < 0) {
      out.why = "an input triangle is not in a coordinate plane";
      return out;
    }
    if (axis != 2) continue;
    detail::ZFace f;
    f.p = {{{a[0], a[1]}, {b[0], b[1]}, {c[0], c[1]}}};
    f.z = a[2];
    const Int o = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    f.area = detail::Sign(o);
    if (f.area != 0) zf.push_back(f);
  }
  for (auto& axis : grid) {
    std::sort(axis.begin(), axis.end());
    axis.erase(std::unique(axis.begin(), axis.end()), axis.end());
  }
  out.graded = true;
  const size_t nx = grid[0].size(), ny = grid[1].size(), nz = grid[2].size();
  if (nx < 3 || ny < 3 || nz < 3) return out;
  // the winding of cell (i, j, k), between grid values i and i + 1 on x, ...
  std::vector<int> cell((nx - 1) * (ny - 1) * (nz - 1), 0);
  const auto at = [&](size_t i, size_t j, size_t k) -> int& {
    return cell[(i * (ny - 1) + j) * (nz - 1) + k];
  };
  std::vector<std::pair<Int, int>> hits;
  for (size_t i = 0; i + 1 < nx; ++i)
    for (size_t j = 0; j + 1 < ny; ++j) {
      const Int qx = (grid[0][i] + grid[0][i + 1]) / 2;
      const Int qy = (grid[1][j] + grid[1][j + 1]) / 2;
      hits.clear();
      for (const auto& f : zf)
        if (detail::Contains(f, qx, qy)) hits.push_back({f.z, f.area});
      for (size_t k = 0; k + 1 < nz; ++k) {
        const Int qz = (grid[2][k] + grid[2][k + 1]) / 2;
        int w = 0;
        for (const auto& h : hits)
          if (h.first > qz) w += h.second;
        at(i, j, k) = w;
      }
    }
  const auto unscale = [&](Int v) {
    return std::ldexp(static_cast<double>(v / 2), low);
  };
  for (size_t i = 1; i + 1 < nx; ++i)
    for (size_t j = 1; j + 1 < ny; ++j)
      for (size_t k = 1; k + 1 < nz; ++k) {
        Corner c;
        for (int s = 0; s < 8; ++s)
          c.w[s] = at(i - 1 + (s & 1), j - 1 + ((s >> 1) & 1),
                      k - 1 + ((s >> 2) & 1));
        c.d = {c.w[1] - c.w[0], c.w[2] - c.w[0], c.w[4] - c.w[0]};
        if (c.d[0] == 0 || c.d[1] == 0 || c.d[2] == 0) continue;
        bool linear = true;
        for (int s = 0; s < 8; ++s)
          linear = linear && c.w[s] == c.w[0] + (s & 1) * c.d[0] +
                                           ((s >> 1) & 1) * c.d[1] +
                                           ((s >> 2) & 1) * c.d[2];
        if (!linear) continue;
        c.pos =
            vec3(unscale(grid[0][i]), unscale(grid[1][j]), unscale(grid[2][k]));
        for (const auto& p : sv)
          if (p[0] == grid[0][i] && p[1] == grid[1][j] && p[2] == grid[2][k])
            c.sourceVertex = true;
        out.corners.push_back(c);
      }
  return out;
}

}  // namespace b3exact
