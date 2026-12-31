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

// Fuzz targets for the exact 2D arrangement of src/boolean2_arrangement.cpp.
// Most inputs are on whole numbers, so that the oracle is exact in integers
// and the degenerate layouts are common: edges that overlap, a vertex on an
// edge, many edges through one point. A frame then moves the input far from
// the origin and scales it by a power of two, both without rounding.

#if defined(__has_feature)
#if !__has_feature(address_sanitizer)
#error \
    "arrangement_fuzz requires AddressSanitizer (-fsanitize=address). " \
        "Reconfigure with MANIFOLD_FUZZ=ON."
#endif
#else
#if !defined(__SANITIZE_ADDRESS__)
#error "arrangement_fuzz requires AddressSanitizer."
#endif
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "../src/boolean2.h"
#include "fuzztest/fuzztest.h"

#if defined(MANIFOLD_PAR) && MANIFOLD_PAR == 1
#include <tbb/global_control.h>
#endif
#include "gtest/gtest-spi.h"
#include "gtest/gtest.h"
#include "manifold/common.h"
#include "manifold/cross_section.h"

using namespace fuzztest;

namespace {

namespace la = manifold::la;
using manifold::EdgeM;
using manifold::OpType;
using manifold::OverlapResult;
using manifold::Polygons;
using manifold::vec2;
using manifold::WindRule;

struct IPt {
  int64_t x, y;
};
using Loops = std::vector<std::vector<IPt>>;
using Wide = __int128;

// A ring: its centre, and offsets from it times 2^spread.
using RawOffsets = std::vector<std::pair<int, int>>;
using RawRing = std::tuple<int, int, int, RawOffsets>;
using RawRings = std::vector<RawRing>;
// Where the rings go: the lattice step is 2^stride, the two codes give an
// offset of +-2^(|code| - 1) in x and y (0 for none), and all of it is times
// 2^global.
using RawFrame = std::tuple<int, int, int, int>;
// Sample points, in sixteenths of the lattice step.
using RawSamples = std::vector<std::pair<int, int>>;
// Copies of the rings: how many in x and y, and how far apart.
using RawTiling = std::tuple<int, int, int, int>;
// Thin triangles that share a corner: how many, the corner, and the first
// point, the step and the column of their far sides.
using RawFan = std::tuple<int, int, int, int, int, int>;

// The samples are on sixteenths of the whole numbers.
constexpr int64_t kFine = 16;

Loops RingsToLoops(const RawRings& rings) {
  Loops loops;
  for (const auto& [cx, cy, spread, offsets] : rings) {
    const int64_t step = int64_t{1} << spread;
    std::vector<IPt> loop;
    for (const auto& [dx, dy] : offsets)
      loop.push_back({cx + dx * step, cy + dy * step});
    loops.push_back(std::move(loop));
  }
  return loops;
}

// The loops, copied on a grid of nx by ny, px and py apart. A pitch of zero
// gives equal copies, of which there are at most four. Another pitch is at
// least half the size of the loops, so that a copy overlaps at most 24 others.
// Fewer copies if they would have more than maxEdges edges, or more than
// maxDense if the copies overlap, which makes many crossings.
Loops Tile(const Loops& base, const RawTiling& tiling, size_t maxEdges,
           size_t maxDense) {
  auto [nx, ny, px, py] = tiling;
  size_t numEdge = 0;
  IPt low = {0, 0}, high = {0, 0};
  for (const auto& loop : base) {
    for (const IPt p : loop) {
      low = numEdge == 0 ? p : IPt{std::min(low.x, p.x), std::min(low.y, p.y)};
      high =
          numEdge == 0 ? p : IPt{std::max(high.x, p.x), std::max(high.y, p.y)};
      ++numEdge;
    }
  }
  if (numEdge == 0) return base;
  if (px == 0) nx = std::min(nx, 4);
  if (py == 0) ny = std::min(ny, 4);
  if (px > 0) px = std::max(px, static_cast<int>((high.x - low.x + 1) / 2));
  if (py > 0) py = std::max(py, static_cast<int>((high.y - low.y + 1) / 2));
  const bool overlap = px <= high.x - low.x && py <= high.y - low.y;
  if (overlap) maxEdges = maxDense;
  while (nx * ny * numEdge > maxEdges && (nx > 1 || ny > 1)) {
    if (nx >= ny) {
      nx = (nx + 1) / 2;
    } else {
      ny = (ny + 1) / 2;
    }
  }
  Loops loops;
  for (int ix = 0; ix < nx; ++ix) {
    for (int iy = 0; iy < ny; ++iy) {
      for (const auto& loop : base) {
        std::vector<IPt> copy;
        for (const IPt p : loop) copy.push_back({p.x + ix * px, p.y + iy * py});
        loops.push_back(std::move(copy));
      }
    }
  }
  return loops;
}

// Every second triangle between the corner and a column of points, so that
// each has two edges at the corner that no other triangle cancels.
void AppendFan(Loops& loops, const RawFan& fan) {
  const auto [count, ax, ay, bx, by, step] = fan;
  for (int i = 0; i < count; ++i)
    loops.push_back(
        {{ax, ay}, {bx, by + step * 2 * i}, {bx, by + step * (2 * i + 1)}});
}

// Loops on whole numbers and what the core gets for them.
struct Lattice {
  // Local coordinates: whole numbers, before the offset and the global
  // factor. Only the loops of three vertices or more, which are the ones the
  // core gets.
  Loops loops;
  double offX = 0, offY = 0;
  int global = 0;
  Polygons polys;
  std::vector<vec2> verts;
  std::vector<EdgeM> edges;
  // The largest coordinate, before the global factor.
  double scale = 0;

  // Exact: the global factor is a power of two, and the difference of two
  // doubles that are near each other is a double.
  vec2 ToLocal(vec2 v) const {
    return {std::ldexp(v.x, -global) - offX, std::ldexp(v.y, -global) - offY};
  }
  std::vector<vec2> ToLocal(const std::vector<vec2>& in) const {
    std::vector<vec2> local;
    for (const vec2& v : in) local.push_back(ToLocal(v));
    return local;
  }
};

double OffsetOf(int code) {
  if (code == 0) return 0;
  const double size = std::ldexp(1.0, std::abs(code) - 1);
  return code < 0 ? -size : size;
}

// Every coordinate is a whole number below 2^53 times the global factor, so
// no double rounds it. Gives no loops if a coordinate would be larger.
Lattice Place(const Loops& raw, const RawFrame& frame) {
  const auto [stride, codeX, codeY, global] = frame;
  const int64_t step = int64_t{1} << stride;
  Lattice lattice;
  lattice.offX = OffsetOf(codeX);
  lattice.offY = OffsetOf(codeY);
  lattice.global = global;
  const int64_t most = ((int64_t{1} << 52) - 1) / step;
  for (const auto& loop : raw)
    for (const IPt p : loop)
      if (p.x < -most || p.x > most || p.y < -most || p.y > most)
        return lattice;
  for (const auto& rawLoop : raw) {
    if (rawLoop.size() < 3) continue;
    std::vector<IPt> loop;
    manifold::SimplePolygon poly;
    for (const IPt p : rawLoop) {
      const IPt q = {p.x * step, p.y * step};
      loop.push_back(q);
      const double x = lattice.offX + static_cast<double>(q.x);
      const double y = lattice.offY + static_cast<double>(q.y);
      lattice.scale = std::max({lattice.scale, std::fabs(x), std::fabs(y)});
      poly.push_back({std::ldexp(x, global), std::ldexp(y, global)});
    }
    lattice.loops.push_back(std::move(loop));
    lattice.polys.push_back(std::move(poly));
  }
  std::tie(lattice.verts, lattice.edges) =
      manifold::PolygonsToInput(lattice.polys);
  return lattice;
}

// The length of the cleanup in local units: the default if `lengthQ` is below
// zero, and otherwise that many sixteenths of the lattice step.
double LocalLength(const Lattice& in, const RawFrame& frame, int lengthQ) {
  if (lengthQ < 0) return manifold::CleanupLength(in.scale);
  return std::ldexp(lengthQ / 16.0, std::get<0>(frame));
}

// What to pass to ArrangeAndClean2D for it.
double LengthArg(const Lattice& in, double localLength, int lengthQ) {
  return lengthQ < 0 ? -1 : std::ldexp(localLength, in.global);
}

bool IsFilled(WindRule rule, int w) {
  switch (rule) {
    case WindRule::Add:
      return w > 0;
    case WindRule::Intersect:
      return w > 1;
    case WindRule::EvenOdd:
      return (w & 1) != 0;
    case WindRule::NonZero:
      return w != 0;
  }
  return false;
}

// The winding number of the loops around s / kFine, in integers. Sets onEdge
// if the point is on an edge.
int ExactWinding(const Loops& loops, IPt s, bool& onEdge) {
  int w = 0;
  for (const auto& loop : loops) {
    for (size_t i = 0; i < loop.size(); ++i) {
      const IPt p = loop[i], q = loop[(i + 1) % loop.size()];
      const IPt a = {p.x * kFine, p.y * kFine}, b = {q.x * kFine, q.y * kFine};
      const Wide cross =
          Wide(b.x - a.x) * (s.y - a.y) - Wide(b.y - a.y) * (s.x - a.x);
      if (cross == 0 && s.x >= std::min(a.x, b.x) &&
          s.x <= std::max(a.x, b.x) && s.y >= std::min(a.y, b.y) &&
          s.y <= std::max(a.y, b.y))
        onEdge = true;
      if (a.y <= s.y && s.y < b.y && cross > 0) ++w;
      if (b.y <= s.y && s.y < a.y && cross < 0) --w;
    }
  }
  return w;
}

double PointToSegment(vec2 s, vec2 a, vec2 b) {
  const vec2 u = b - a;
  const double len2 = la::dot(u, u);
  const double place =
      len2 > 0 ? std::min(1.0, std::max(0.0, la::dot(s - a, u) / len2)) : 0;
  return la::length(s - a - place * u);
}

double DistanceToLoops(const Loops& loops, vec2 s) {
  double least = std::numeric_limits<double>::infinity();
  for (const auto& loop : loops) {
    for (size_t i = 0; i < loop.size(); ++i) {
      const IPt p = loop[i], q = loop[(i + 1) % loop.size()];
      least = std::min(
          least, PointToSegment(
                     s, {static_cast<double>(p.x), static_cast<double>(p.y)},
                     {static_cast<double>(q.x), static_cast<double>(q.y)}));
    }
  }
  return least;
}

// How the winding at s changes across the edge from a to b, for a ray to the
// right. It rounds by a few ulps of the edge's size.
int RayCrossing(vec2 a, vec2 b, vec2 s) {
  if ((a.y <= s.y) == (b.y <= s.y)) return 0;
  const double x = a.x + (s.y - a.y) * (b.x - a.x) / (b.y - a.y);
  if (!(x > s.x)) return 0;
  return b.y > a.y ? 1 : -1;
}

int EdgeWinding(const std::vector<vec2>& verts, const std::vector<EdgeM>& edges,
                vec2 s) {
  int w = 0;
  for (const EdgeM& e : edges)
    w += e.mult * RayCrossing(verts[e.v0], verts[e.v1], s);
  return w;
}

int LoopWinding(const Polygons& polys, vec2 s) {
  int w = 0;
  for (const auto& loop : polys)
    for (size_t i = 0; i < loop.size(); ++i)
      w += RayCrossing(loop[i], loop[(i + 1) % loop.size()], s);
  return w;
}

// Whether as much goes into each vertex as leaves it.
bool IsBalanced(const OverlapResult& r) {
  std::vector<int> sum(r.verts.size(), 0);
  for (const EdgeM& e : r.edges) {
    if (e.v0 < 0 || e.v1 < 0 || e.v0 >= static_cast<int>(sum.size()) ||
        e.v1 >= static_cast<int>(sum.size()))
      return false;
    sum[e.v0] += e.mult;
    sum[e.v1] -= e.mult;
  }
  return std::all_of(sum.begin(), sum.end(), [](int s) { return s == 0; });
}

void ExpectSame(const OverlapResult& r, const OverlapResult& s,
                const char* name) {
  ASSERT_EQ(r.verts.size(), s.verts.size()) << name;
  ASSERT_EQ(r.edges.size(), s.edges.size()) << name;
  for (size_t i = 0; i < r.verts.size(); ++i) {
    ASSERT_EQ(r.verts[i].x, s.verts[i].x) << name << " vertex " << i;
    ASSERT_EQ(r.verts[i].y, s.verts[i].y) << name << " vertex " << i;
  }
  for (size_t i = 0; i < r.edges.size(); ++i) {
    ASSERT_EQ(r.edges[i].v0, s.edges[i].v0) << name << " edge " << i;
    ASSERT_EQ(r.edges[i].v1, s.edges[i].v1) << name << " edge " << i;
    ASSERT_EQ(r.edges[i].mult, s.edges[i].mult) << name << " edge " << i;
  }
}

// The given samples, and samples beside some of the edges at each of the
// distances `offsets`, on both sides, rounded away from the edge to the
// sixteenths. At most `maxEdges` edges get samples.
std::vector<IPt> Samples(const Loops& loops, const RawSamples& raw,
                         int64_t step, const std::vector<double>& offsets,
                         size_t maxEdges) {
  std::vector<IPt> samples;
  for (const auto& [x, y] : raw) samples.push_back({x * step, y * step});
  size_t numEdge = 0;
  for (const auto& loop : loops) numEdge += loop.size();
  const size_t every = numEdge / maxEdges + 1;
  size_t edge = 0;
  for (const auto& loop : loops) {
    for (size_t i = 0; i < loop.size(); ++i) {
      if (edge++ % every != 0) continue;
      const IPt a = loop[i], b = loop[(i + 1) % loop.size()];
      const IPt d = {b.x - a.x, b.y - a.y};
      const double len =
          std::hypot(static_cast<double>(d.x), static_cast<double>(d.y));
      if (!(len > 0)) continue;
      const vec2 normal(-static_cast<double>(d.y) / len,
                        static_cast<double>(d.x) / len);
      for (const IPt at : {IPt{a.x * kFine + d.x * (kFine / 2),
                               a.y * kFine + d.y * (kFine / 2)},
                           IPt{a.x * kFine + d.x, a.y * kFine + d.y}}) {
        for (const double offset : offsets) {
          for (const double side : {1.0, -1.0}) {
            const vec2 shift = side * offset * kFine * normal;
            if (!(std::fabs(shift.x) < 0x1p40 && std::fabs(shift.y) < 0x1p40))
              continue;
            const auto away = [](double v) {
              return static_cast<int64_t>(
                  std::copysign(std::ceil(std::fabs(v)), v));
            };
            samples.push_back({at.x + away(shift.x), at.y + away(shift.y)});
          }
        }
      }
    }
  }
  return samples;
}

// The arrangement against the winding number of the input, counted in
// integers, at sample points.
// - Arrange2D is exact but for the rounded positions of its crossings, which
//   are within 12 * 2^-53 of the exact ones, relative to them. So a sample
//   further than `margin` (2^-46 of the scale) from every input edge has the
//   winding 1 in the output if the rule fills the input's winding there, and
//   0 if not.
// - ArrangeAndClean2D: the same for a sample further than two cleanup lengths
//   from every input edge (docs/Boolean2.md, "The guarantee": the boundary of
//   the exact result is part of the input edges).
// - ArrangeAndClean2D of that output: the same at four lengths.
// - ArrangeAndClean2D with the length 0 gives the bits of Arrange2D. It runs
//   no cleanup, and it runs on the buffers that the calls before left, while
//   Arrange2D runs on new ones. A difference can come from either.
// With `given`, the first two are the results to check, and the last two
// checks are left out.
void ExpectFills(
    const Lattice& in, WindRule rule, const RawFrame& frame, int lengthQ,
    const RawSamples& rawSamples, size_t maxEdges,
    const std::pair<OverlapResult, OverlapResult>* given = nullptr) {
  if (in.verts.empty() || in.scale == 0) return;
  const double margin = in.scale * 0x1p-46;
  const double length = LocalLength(in, frame, lengthQ);
  const double lengthArg = LengthArg(in, length, lengthQ);
  const double band2 = 2 * length + 2 * margin;
  const double band4 = 4 * length * (1 + 1e-6) + 4 * margin;

  const OverlapResult exact =
      given ? given->first : manifold::Arrange2D(in.verts, in.edges, rule);
  const OverlapResult cleaned =
      given ? given->second
            : manifold::ArrangeAndClean2D(in.verts, in.edges, rule, lengthArg);
  OverlapResult again;
  if (!given) {
    again = manifold::ArrangeAndClean2D(cleaned.verts, cleaned.edges,
                                        WindRule::Add, lengthArg);
    const OverlapResult kept =
        manifold::ArrangeAndClean2D(in.verts, in.edges, rule, 0.0);
    ExpectSame(exact, kept, "Arrange2D and ArrangeAndClean2D with length 0");
  }
  ASSERT_TRUE(IsBalanced(exact)) << "Arrange2D output does not close";
  ASSERT_TRUE(IsBalanced(cleaned)) << "ArrangeAndClean2D output does not close";
  ASSERT_TRUE(IsBalanced(again)) << "the second cleanup's output is not closed";
  const std::vector<vec2> exactAt = in.ToLocal(exact.verts);
  const std::vector<vec2> cleanedAt = in.ToLocal(cleaned.verts);
  const std::vector<vec2> againAt = in.ToLocal(again.verts);

  const int64_t step = int64_t{1} << std::get<0>(frame);
  int wrongExact = 0, wrongCleaned = 0, wrongAgain = 0;
  vec2 firstExact(0, 0), firstCleaned(0, 0), firstAgain(0, 0);
  for (const IPt s :
       Samples(in.loops, rawSamples, step,
               {1.5 * margin, 1.02 * band2, 1.02 * band4}, maxEdges)) {
    bool onEdge = false;
    const int w = ExactWinding(in.loops, s, onEdge);
    if (onEdge) continue;
    const int expect = IsFilled(rule, w) ? 1 : 0;
    const vec2 p(static_cast<double>(s.x) / kFine,
                 static_cast<double>(s.y) / kFine);
    const double distance = DistanceToLoops(in.loops, p);
    if (distance > margin && EdgeWinding(exactAt, exact.edges, p) != expect) {
      if (wrongExact++ == 0) firstExact = p;
    }
    if (distance > band2 &&
        EdgeWinding(cleanedAt, cleaned.edges, p) != expect) {
      if (wrongCleaned++ == 0) firstCleaned = p;
    }
    if (!given && distance > band4 &&
        EdgeWinding(againAt, again.edges, p) != expect) {
      if (wrongAgain++ == 0) firstAgain = p;
    }
  }
  EXPECT_EQ(wrongExact, 0) << "Arrange2D fills wrongly at local ("
                           << firstExact.x << ", " << firstExact.y << "), rule "
                           << static_cast<int>(rule);
  EXPECT_EQ(wrongCleaned, 0)
      << "ArrangeAndClean2D fills wrongly further than two lengths (" << length
      << " local) from the input, at local (" << firstCleaned.x << ", "
      << firstCleaned.y << "), rule " << static_cast<int>(rule);
  EXPECT_EQ(wrongAgain, 0)
      << "the cleanup of the cleaned output fills wrongly further than four "
         "lengths ("
      << length << " local) from the input, at local (" << firstAgain.x << ", "
      << firstAgain.y << "), rule " << static_cast<int>(rule);
}

// The exact winding of lattice input against the arrangement, far from the
// origin, at any power of two, with the cleanup's length near the size of the
// features.
void LatticeFillsByExactWinding(const RawRings& rings, const RawFrame& frame,
                                WindRule rule, int lengthQ,
                                const RawSamples& samples) {
  ExpectFills(Place(RingsToLoops(rings), frame), rule, frame, lengthQ, samples,
              64);
}

// If ArrangeAndClean2D says that it joined nothing, then its output has no
// vertex within the length of another vertex, or of an edge that it is not an
// end of. The test looks at every two of them. It allows eight grid steps for
// the rounding of the crossings and of the cleanup's grid.
// If it joined something, the vertices that went into its second arrangement
// are vertices of the first one: the cleanup moves a vertex only onto another.
void CleanupLeavesNothingNear(const RawRings& rings, const RawFrame& frame,
                              WindRule rule, int lengthQ) {
  const Lattice in = Place(RingsToLoops(rings), frame);
  if (in.verts.empty() || in.scale == 0) return;
  const double length = LocalLength(in, frame, lengthQ);
  bool joined = false;
  const OverlapResult cleaned = manifold::ArrangeAndClean2D(
      in.verts, in.edges, rule, LengthArg(in, length, lengthQ), &joined);
  ASSERT_TRUE(IsBalanced(cleaned));
  if (joined) {
    // The first arrangement has the grid of Arrange2D only if the length is
    // not the largest number of the call.
    if (length > in.scale) return;
    const OverlapResult exact = manifold::Arrange2D(in.verts, in.edges, rule);
    std::set<std::pair<double, double>> first;
    for (const vec2& v : exact.verts) first.insert({v.x, v.y});
    int numGrid = 0;
    for (const int g : cleaned.inputVert2Grid)
      numGrid = std::max(numGrid, g + 1);
    int numNew = 0;
    for (int v = 0; v < numGrid; ++v)
      numNew += first.count({cleaned.verts[v].x, cleaned.verts[v].y}) == 0;
    EXPECT_EQ(numNew, 0)
        << "the cleanup made a vertex that the first arrangement did not have";
    return;
  }
  const double within = length - 8 * std::max(in.scale, length) * 0x1p-52;
  if (!(within > 0)) return;
  const std::vector<vec2> at = in.ToLocal(cleaned.verts);
  std::vector<char> isUsed(at.size(), 0);
  for (const EdgeM& e : cleaned.edges) isUsed[e.v0] = isUsed[e.v1] = 1;
  std::vector<int> used;
  for (size_t v = 0; v < at.size(); ++v)
    if (isUsed[v]) used.push_back(v);
  int nearVerts = 0, nearEdges = 0;
  for (size_t i = 0; i < used.size(); ++i) {
    for (size_t j = i + 1; j < used.size(); ++j)
      nearVerts += la::length(at[used[i]] - at[used[j]]) < within;
    for (const EdgeM& e : cleaned.edges) {
      if (e.v0 == used[i] || e.v1 == used[i]) continue;
      nearEdges += PointToSegment(at[used[i]], at[e.v0], at[e.v1]) < within;
    }
  }
  EXPECT_EQ(nearVerts, 0)
      << "ArrangeAndClean2D joined nothing, but two vertices are within the "
         "length ("
      << length << " local) of each other";
  EXPECT_EQ(nearEdges, 0)
      << "ArrangeAndClean2D joined nothing, but a vertex is within the length ("
      << length << " local) of an edge that it is not an end of";
}

// ArrangeAndClean2D keeps its buffers from call to call. A call must not
// depend on the call before it: after a primer call on other input, which
// can be much larger or smaller, the length 0 gives the bits of Arrange2D on
// new buffers, and a call with a cleanup gives the bits that it gave before
// the primer.
void KeptBuffersDoNotLeak(const RawRings& primerRings,
                          const RawTiling& primerTiling,
                          const RawFrame& primerFrame, WindRule primerRule,
                          int primerLengthQ, const RawRings& rings,
                          const RawFrame& frame, WindRule rule, int lengthQ) {
  // The primer is capped so that a cleanup length as large as the lattice
  // step, which makes most pairs of its edges near each other, stays well
  // under the fuzzer's time limit for one input.
  const Lattice primer = Place(
      Tile(RingsToLoops(primerRings), primerTiling, 2000, 500), primerFrame);
  const Lattice in = Place(RingsToLoops(rings), frame);
  if (in.verts.empty()) return;
  const auto prime = [&]() {
    if (primer.verts.empty()) return;
    const double length = LocalLength(primer, primerFrame, primerLengthQ);
    manifold::ArrangeAndClean2D(primer.verts, primer.edges, primerRule,
                                LengthArg(primer, length, primerLengthQ));
  };
  const double lengthArg =
      LengthArg(in, LocalLength(in, frame, lengthQ), lengthQ);
  const OverlapResult fresh = manifold::Arrange2D(in.verts, in.edges, rule);
  prime();
  ExpectSame(fresh, manifold::ArrangeAndClean2D(in.verts, in.edges, rule, 0.0),
             "new buffers and kept buffers, length 0");
  bool joinedBefore = false, joinedAfter = false;
  const OverlapResult before = manifold::ArrangeAndClean2D(
      in.verts, in.edges, rule, lengthArg, &joinedBefore);
  prime();
  const OverlapResult after = manifold::ArrangeAndClean2D(
      in.verts, in.edges, rule, lengthArg, &joinedAfter);
  EXPECT_EQ(joinedBefore, joinedAfter);
  ExpectSame(before, after, "before and after the primer call");
}

// Large input: copies of a lattice pattern, which overlap their neighbours or
// are apart from them, and a fan of triangles at one point. It has thousands
// of edges, many connected parts and deep strips, so it reaches the parallel
// paths, the walk that finds the winding of each part, and the search's step
// over edges that share an end. One thread and four must give the same bits,
// and the result must match the exact winding.
void TiledArrangementAcrossThreads(const RawRings& rings,
                                   const RawTiling& tiling, const RawFan& fan,
                                   const RawFrame& frame, WindRule rule,
                                   int lengthQ, const RawSamples& samples) {
  // Every edge of a copy may cross every edge of the fan, so a large fan gets
  // few copies.
  const size_t fanCount = std::max(1, std::get<0>(fan));
  Loops loops = Tile(RingsToLoops(rings), tiling,
                     std::min<size_t>(14000, 100000 / fanCount),
                     std::min<size_t>(2500, 100000 / fanCount));
  AppendFan(loops, fan);
  const Lattice in = Place(loops, frame);
  if (in.verts.empty() || in.scale == 0) return;
#if defined(MANIFOLD_PAR) && MANIFOLD_PAR == 1
  const double lengthArg =
      LengthArg(in, LocalLength(in, frame, lengthQ), lengthQ);
  OverlapResult exact1, cleaned1;
  std::pair<OverlapResult, OverlapResult> on4;
  OverlapResult &exact4 = on4.first, &cleaned4 = on4.second;
  {
    tbb::global_control gc(tbb::global_control::max_allowed_parallelism, 1);
    exact1 = manifold::Arrange2D(in.verts, in.edges, rule);
    cleaned1 = manifold::ArrangeAndClean2D(in.verts, in.edges, rule, lengthArg);
  }
  {
    tbb::global_control gc(tbb::global_control::max_allowed_parallelism, 4);
    exact4 = manifold::Arrange2D(in.verts, in.edges, rule);
    cleaned4 = manifold::ArrangeAndClean2D(in.verts, in.edges, rule, lengthArg);
  }
  ExpectSame(exact1, exact4, "Arrange2D on 1 and 4 threads");
  ExpectSame(cleaned1, cleaned4, "ArrangeAndClean2D on 1 and 4 threads");
  ExpectFills(in, rule, frame, lengthQ, samples, 8, &on4);
#else
  ExpectFills(in, rule, frame, lengthQ, samples, 8);
#endif
}

// A ring of doubles: each coordinate is times 2^exponent.
using RawDoubleRing = std::tuple<int, std::vector<std::pair<double, double>>>;

// The grid of the arrangement follows the largest coordinate, so input times
// a power of two gives the same grid points, and the same result times that
// power, in every bit. The rings have their own powers of two, so that some
// are far below the others or below the grid step. `quant` above zero rounds
// the coordinates to multiples of 2^(quant - 4) first, which makes equal and
// collinear points common. `lengthExp` gives the cleanup's length as the
// scale times 2^lengthExp, or the default at -61.
void PowerOfTwoScaleInvariance(const std::vector<RawDoubleRing>& rings,
                               int quant, WindRule rule, int lengthExp,
                               int global) {
  Polygons polys, scaledPolys;
  double scale = 0;
  // A number that the scaling would round or lose leaves the test's domain.
  const auto isKept = [](double v) {
    return v == 0 || (std::fabs(v) >= 0x1p-800 && std::fabs(v) <= 0x1p1000);
  };
  for (const auto& [exponent, points] : rings) {
    manifold::SimplePolygon loop, scaledLoop;
    for (const auto& [rawX, rawY] : points) {
      vec2 p(rawX, rawY);
      if (!std::isfinite(p.x) || !std::isfinite(p.y)) return;
      if (quant > 0) {
        p.x = std::ldexp(std::rint(std::ldexp(p.x, 4 - quant)), quant - 4);
        p.y = std::ldexp(std::rint(std::ldexp(p.y, 4 - quant)), quant - 4);
      }
      p = {std::ldexp(p.x, exponent), std::ldexp(p.y, exponent)};
      const vec2 q(std::ldexp(p.x, global), std::ldexp(p.y, global));
      if (!isKept(p.x) || !isKept(p.y) || !isKept(q.x) || !isKept(q.y)) return;
      scale = std::max({scale, std::fabs(p.x), std::fabs(p.y)});
      loop.push_back(p);
      scaledLoop.push_back(q);
    }
    polys.push_back(std::move(loop));
    scaledPolys.push_back(std::move(scaledLoop));
  }
  const auto [verts, edges] = manifold::PolygonsToInput(polys);
  const auto [scaledVerts, scaledEdges] =
      manifold::PolygonsToInput(scaledPolys);
  if (verts.empty() || scale == 0) return;
  // The positions of the crossings have parts of a grid step, which must not
  // go below the least double either.
  if (scale < 0x1p-830 || std::ldexp(scale, global) < 0x1p-830) return;
  const double length = lengthExp <= -61 ? -1 : std::ldexp(scale, lengthExp);
  const double scaledLength = length < 0 ? -1 : std::ldexp(length, global);

  const auto expectScaled = [&](const OverlapResult& base, OverlapResult scaled,
                                const char* name) {
    for (vec2& v : scaled.verts)
      v = {std::ldexp(v.x, -global), std::ldexp(v.y, -global)};
    ExpectSame(base, scaled, name);
  };
  expectScaled(manifold::Arrange2D(verts, edges, rule),
               manifold::Arrange2D(scaledVerts, scaledEdges, rule),
               "Arrange2D, input times a power of two");
  bool joined = false, scaledJoined = false;
  const OverlapResult cleaned =
      manifold::ArrangeAndClean2D(verts, edges, rule, length, &joined);
  const OverlapResult scaledCleaned = manifold::ArrangeAndClean2D(
      scaledVerts, scaledEdges, rule, scaledLength, &scaledJoined);
  EXPECT_EQ(joined, scaledJoined)
      << "the cleanup joins at one power of two and not at another";
  expectScaled(cleaned, scaledCleaned,
               "ArrangeAndClean2D, input times a power of two");
}

bool Combine(OpType op, bool a, bool b) {
  switch (op) {
    case OpType::Add:
      return a || b;
    case OpType::Subtract:
      return a && !b;
    case OpType::Intersect:
      return a && b;
  }
  return false;
}

// Two Booleans in a row through the public CrossSection, against the fill of
// the raw lattice rings counted in integers: a sample is in (A op B) op C if
// the positive windings of A, B and C say so. Each operation may differ from
// its exact result within two cleanup lengths of that result's boundary, and
// those boundaries stay within the bands of the operations before. So the
// construction and one Boolean are right further than four lengths from every
// input edge, and with the second Boolean further than six. The Boolean's
// fast path, which copies or drops contours that are apart from the other
// operand, gets the same check as the arrangement, and so does a Boolean2D
// that is told nothing about its operands and arranges them all.
void LatticeBooleanMatchesExactFill(const RawRings& ringsA,
                                    const RawRings& ringsB,
                                    const RawRings& ringsC,
                                    const RawFrame& frame, OpType opB,
                                    OpType opC, const RawSamples& rawSamples) {
  const Lattice a = Place(RingsToLoops(ringsA), frame);
  const Lattice b = Place(RingsToLoops(ringsB), frame);
  const Lattice c = Place(RingsToLoops(ringsC), frame);
  const double scale = std::max({a.scale, b.scale, c.scale});
  if (scale == 0) return;
  const double margin = scale * 0x1p-46;
  const double length = manifold::CleanupLength(scale) * (1 + 1e-6);
  const double band4 = 4 * length + 4 * margin;
  const double band6 = 6 * length + 6 * margin;

  const manifold::CrossSection csA(a.polys), csB(b.polys), csC(c.polys);
  const manifold::CrossSection csAB = csA.Boolean(csB, opB);
  const auto toLocal = [&](Polygons polys) {
    for (auto& loop : polys)
      for (vec2& v : loop) v = a.ToLocal(v);
    return polys;
  };
  const Polygons fast = toLocal(csAB.ToPolygons());
  const Polygons slow =
      toLocal(manifold::Boolean2D(csA.ToPolygons(), csB.ToPolygons(), opB));
  const Polygons both = toLocal(csAB.Boolean(csC, opC).ToPolygons());

  Loops all = a.loops;
  all.insert(all.end(), b.loops.begin(), b.loops.end());
  all.insert(all.end(), c.loops.begin(), c.loops.end());
  const int64_t step = int64_t{1} << std::get<0>(frame);
  int wrongFast = 0, wrongSlow = 0, wrongBoth = 0;
  vec2 firstFast(0, 0), firstSlow(0, 0), firstBoth(0, 0);
  for (const IPt s : Samples(all, rawSamples, step,
                             {1.5 * margin, 1.02 * band4, 1.02 * band6}, 64)) {
    bool onEdge = false;
    const bool inA = ExactWinding(a.loops, s, onEdge) > 0;
    const bool inB = ExactWinding(b.loops, s, onEdge) > 0;
    const bool inC = ExactWinding(c.loops, s, onEdge) > 0;
    if (onEdge) continue;
    const int expectAB = Combine(opB, inA, inB) ? 1 : 0;
    const int expectBoth = Combine(opC, expectAB == 1, inC) ? 1 : 0;
    const vec2 p(static_cast<double>(s.x) / kFine,
                 static_cast<double>(s.y) / kFine);
    const double distance = DistanceToLoops(all, p);
    if (distance > band4 && LoopWinding(fast, p) != expectAB) {
      if (wrongFast++ == 0) firstFast = p;
    }
    if (distance > band4 && LoopWinding(slow, p) != expectAB) {
      if (wrongSlow++ == 0) firstSlow = p;
    }
    if (distance > band6 && LoopWinding(both, p) != expectBoth) {
      if (wrongBoth++ == 0) firstBoth = p;
    }
  }
  EXPECT_EQ(wrongFast, 0) << "A op B through CrossSection fills wrongly at "
                             "local ("
                          << firstFast.x << ", " << firstFast.y << "), op "
                          << static_cast<int>(opB);
  EXPECT_EQ(wrongSlow, 0) << "A op B through Boolean2D with no fast path fills "
                             "wrongly at local ("
                          << firstSlow.x << ", " << firstSlow.y << "), op "
                          << static_cast<int>(opB);
  EXPECT_EQ(wrongBoth, 0) << "(A op B) op C fills wrongly at local ("
                          << firstBoth.x << ", " << firstBoth.y << "), ops "
                          << static_cast<int>(opB) << " and "
                          << static_cast<int>(opC);
}

template <typename Spread>
auto RingsOf(Spread spread, int maxRings, int maxPoints, int minRings) {
  return VectorOf(TupleOf(InRange(-32, 32), InRange(-32, 32), spread,
                          VectorOf(PairOf(InRange(-4, 4), InRange(-4, 4)))
                              .WithMinSize(3)
                              .WithMaxSize(maxPoints)))
      .WithMinSize(minRings)
      .WithMaxSize(maxRings);
}

auto RingsDomain(int maxRings, int maxPoints, int minRings = 1) {
  return RingsOf(InRange(0, 3), maxRings, maxPoints, minRings);
}

// Also rings with edges about as long as the grid is wide. Then the products
// of the predicates have more bits than a double, and the wide integers
// decide.
auto LongRingsDomain(int maxRings, int maxPoints, int minRings = 1) {
  return RingsOf(OneOf(InRange(0, 3), ElementOf({20, 40, 49})), maxRings,
                 maxPoints, minRings);
}

auto OffsetCodeDomain() { return OneOf(Just(0), InRange(-53, 53)); }

auto FrameDomain() {
  return TupleOf(InRange(0, 12), OffsetCodeDomain(), OffsetCodeDomain(),
                 OneOf(Just(0), InRange(-600, 900)));
}

auto WindRuleDomain() {
  return ElementOf({WindRule::Add, WindRule::Intersect, WindRule::EvenOdd,
                    WindRule::NonZero});
}

auto OpDomain() {
  return ElementOf({OpType::Add, OpType::Subtract, OpType::Intersect});
}

// The default length, or up to six lattice steps.
auto LengthDomain() { return OneOf(Just(-1), InRange(0, 96)); }

auto SamplesDomain() {
  return VectorOf(PairOf(InRange(-1100, 1100), InRange(-1100, 1100)))
      .WithMaxSize(24);
}

auto TilingDomain() {
  return TupleOf(InRange(1, 64), InRange(1, 64), InRange(0, 96),
                 InRange(0, 96));
}

auto FanDomain() {
  return TupleOf(InRange(0, 300), InRange(-32, 32), InRange(-32, 32),
                 InRange(-64, 64), InRange(-64, 64), InRange(1, 3));
}

// Two squares one lattice step apart, with a cleanup length of two steps and
// of half a step: the cleanup must join the first pair and not the second.
using NearSeed = std::tuple<RawRings, RawFrame, WindRule, int>;
std::vector<NearSeed> NearSeeds() {
  const RawOffsets square = {{-4, -4}, {4, -4}, {4, 4}, {-4, 4}};
  const RawRings squares = {RawRing(0, 0, 0, square), RawRing(9, 0, 0, square)};
  std::vector<NearSeed> seeds;
  seeds.emplace_back(squares, RawFrame(0, 0, 0, 0), WindRule::Add, 32);
  seeds.emplace_back(squares, RawFrame(0, 0, 0, 0), WindRule::Add, 8);
  return seeds;
}

// The fill check itself: it passes the union of two squares that overlap, and
// it fails when the result that it is given for the union is their
// intersection, once for each of the two results.
TEST(ArrangementFuzz, FillCheckSeesAWrongFill) {
  const RawOffsets square = {{-4, -4}, {4, -4}, {4, 4}, {-4, 4}};
  const RawRings squares = {RawRing(0, 0, 0, square), RawRing(3, 2, 0, square)};
  const RawFrame frame(0, 0, 0, 0);
  const RawSamples none;
  const Lattice in = Place(RingsToLoops(squares), frame);
  const auto arrange = [&](WindRule rule) {
    return std::make_pair(
        manifold::Arrange2D(in.verts, in.edges, rule),
        manifold::ArrangeAndClean2D(in.verts, in.edges, rule));
  };
  const std::pair<OverlapResult, OverlapResult> right = arrange(WindRule::Add);
  const std::pair<OverlapResult, OverlapResult> other =
      arrange(WindRule::Intersect);
  const std::pair<OverlapResult, OverlapResult> wrongExact = {other.first,
                                                              right.second};
  const std::pair<OverlapResult, OverlapResult> wrongCleaned = {right.first,
                                                                other.second};
  ExpectFills(in, WindRule::Add, frame, -1, none, 64, &right);
  EXPECT_NONFATAL_FAILURE(
      ExpectFills(in, WindRule::Add, frame, -1, none, 64, &wrongExact),
      "Arrange2D fills wrongly");
  EXPECT_NONFATAL_FAILURE(
      ExpectFills(in, WindRule::Add, frame, -1, none, 64, &wrongCleaned),
      "ArrangeAndClean2D fills wrongly");
}

// Starts the large target at sizes that a mutation from small input takes
// long to reach: thousands of edges that cross their neighbours, parts that
// are apart from each other with a fan through them, and equal copies.
using TiledSeed = std::tuple<RawRings, RawTiling, RawFan, RawFrame, WindRule,
                             int, RawSamples>;
std::vector<TiledSeed> TiledSeeds() {
  const RawOffsets starPoints = {{-4, -4}, {4, 0}, {-4, 4},
                                 {0, -4},  {3, 4}, {3, -3}};
  const RawOffsets square = {{-4, -4}, {4, -4}, {4, 4}, {-4, 4}};
  const RawOffsets hole = {{-4, -4}, {-4, 4}, {4, 4}, {4, -4}};
  const RawOffsets corner = {{-3, -3}, {3, -2}, {2, 3}};
  const RawRings star = {RawRing(0, 0, 1, starPoints)};
  const RawRings nested = {RawRing(0, 0, 2, square), RawRing(0, 0, 1, hole),
                           RawRing(1, 1, 0, corner)};
  std::vector<TiledSeed> seeds;
  seeds.emplace_back(star, RawTiling(20, 20, 6, 5), RawFan(0, 0, 0, 1, 0, 1),
                     RawFrame(0, 0, 0, 0), WindRule::Add, -1,
                     RawSamples{{3, 5}, {100, 90}});
  seeds.emplace_back(nested, RawTiling(32, 30, 40, 36),
                     RawFan(8, -20, -20, 64, -64, 1), RawFrame(0, 0, 0, 0),
                     WindRule::EvenOdd, -1, RawSamples{{640, 580}});
  seeds.emplace_back(star, RawTiling(4, 4, 0, 0), RawFan(150, 3, 1, 40, -30, 2),
                     RawFrame(2, 41, -41, 0), WindRule::NonZero, 8,
                     RawSamples{{7, 7}});
  return seeds;
}

}  // namespace

FUZZ_TEST(ArrangementFuzz, LatticeFillsByExactWinding)
    .WithDomains(LongRingsDomain(6, 12), FrameDomain(), WindRuleDomain(),
                 LengthDomain(), SamplesDomain());

FUZZ_TEST(ArrangementFuzz, CleanupLeavesNothingNear)
    .WithDomains(LongRingsDomain(5, 10), FrameDomain(), WindRuleDomain(),
                 LengthDomain())
    .WithSeeds(NearSeeds);

FUZZ_TEST(ArrangementFuzz, KeptBuffersDoNotLeak)
    .WithDomains(LongRingsDomain(4, 10, 0), TilingDomain(), FrameDomain(),
                 WindRuleDomain(), LengthDomain(), LongRingsDomain(6, 12),
                 FrameDomain(), WindRuleDomain(), LengthDomain());

FUZZ_TEST(ArrangementFuzz, TiledArrangementAcrossThreads)
    .WithDomains(RingsDomain(3, 8), TilingDomain(), FanDomain(), FrameDomain(),
                 WindRuleDomain(), LengthDomain(), SamplesDomain())
    .WithSeeds(TiledSeeds);

FUZZ_TEST(ArrangementFuzz, PowerOfTwoScaleInvariance)
    .WithDomains(VectorOf(TupleOf(InRange(-70, 0),
                                  VectorOf(PairOf(InRange(-1000.0, 1000.0),
                                                  InRange(-1000.0, 1000.0)))
                                      .WithMinSize(3)
                                      .WithMaxSize(24)))
                     .WithMinSize(1)
                     .WithMaxSize(4),
                 InRange(0, 8), WindRuleDomain(), InRange(-61, 2),
                 InRange(-700, 900));

FUZZ_TEST(ArrangementFuzz, LatticeBooleanMatchesExactFill)
    .WithDomains(LongRingsDomain(5, 8), LongRingsDomain(4, 8, 0),
                 LongRingsDomain(3, 8, 0), FrameDomain(), OpDomain(),
                 OpDomain(), SamplesDomain());
