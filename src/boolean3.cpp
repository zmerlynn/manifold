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

#include "boolean3.h"

#include <initializer_list>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <type_traits>
#include <unordered_set>

#include "disjoint_sets.h"
#include "parallel.h"
#include "shared.h"

#if (MANIFOLD_PAR == 1)
#include <tbb/combinable.h>
#endif

using namespace manifold;

namespace {

// Coordinates within the smaller mesh's epsilon are ties broken by the
// symbolic perturbation, so surfaces that are coincident up to rounding are
// treated as coincident.
inline double TieTol(const Manifold::Impl& a, const Manifold::Impl& b) {
  return std::min(a.epsilon_, b.epsilon_);
}

inline Box VerticalQueryBox(const vec3& point, double tol) {
  const double inf = std::numeric_limits<double>::infinity();
  return Box(vec3(point.x - tol, point.y - tol, -inf),
             vec3(point.x + tol, point.y + tol, inf));
}

constexpr double kPlaneTolerance = 1e-9;

// The direction each vertex moves to decide ties: where it touches at most
// three distinct face planes, the one that moves each of them outward by
// exactly the same distance, so that a face stays parallel to itself;
// elsewhere the vertex normal. At most twice the length of a normal, so that
// a sharp wedge doesn't move a vertex by more than the tolerance.
Vec<vec3> Displacements(const Manifold::Impl& m) {
  const int numVert = m.NumVert();
  Vec<vec3> disp(m.vertNormal_);
  std::vector<std::array<vec3, 3>> planes(numVert);
  std::vector<int> numPlanes(numVert, 0);
  for (size_t tri = 0; tri < m.NumTri(); ++tri) {
    const vec3 n = m.faceNormal_[tri];
    for (const int i : {0, 1, 2}) {
      const int v = m.halfedge_.Start(3 * tri + i);
      if (v < 0 || numPlanes[v] < 0) continue;
      bool seen = false;
      for (int k = 0; k < numPlanes[v]; ++k)
        if (la::dot(planes[v][k], n) > 1 - kPlaneTolerance) seen = true;
      if (seen) continue;
      if (numPlanes[v] == 3) {
        numPlanes[v] = -1;
        continue;
      }
      planes[v][numPlanes[v]++] = n;
    }
  }
  for (int v = 0; v < numVert; ++v) {
    const std::array<vec3, 3>& n = planes[v];
    if (numPlanes[v] == 1) {
      disp[v] = n[0];
    } else if (numPlanes[v] == 2) {
      disp[v] = (n[0] + n[1]) / (1 + la::dot(n[0], n[1]));
    } else if (numPlanes[v] == 3) {
      const double det = la::dot(n[0], la::cross(n[1], n[2]));
      // three planes through a common line have no common offset
      if (std::abs(det) > kPlaneTolerance)
        disp[v] = (la::cross(n[1], n[2]) + la::cross(n[2], n[0]) +
                   la::cross(n[0], n[1])) /
                  det;
    }
  }
  for (vec3& d : disp)
    if (la::length(d) > 2) d = 2.0 * la::normalize(d);
  return disp;
}

// The verts of a mesh as moved to decide ties: each position plus scale times
// its direction plus shift. At a tie (two values within TieTol) the two are
// taken as equal, and the comparison is decided by how much the moves change
// each. The moves are one real configuration, so all the ties are decided
// alike, and they are less than half the tolerance, far above the rounding
// that makes values which should be equal into ties.
class Moved {
 public:
  // The operands of a boolean, along their Displacements by a quarter of the
  // tolerance: the verts of Q outward, those of P outward when expanding and
  // inward otherwise and an eighth further, so that where faces of P and Q
  // coincide, P's is the outer one; and P shifted a little more, for the ties
  // the displacements leave exact: along an axis where neither vert's
  // displacement has a component, the moves are equal. The shift differs per
  // axis so that a slope of 1, common on grids, can't cancel it.
  static Moved P(const Manifold::Impl& m, double tol, bool expandP) {
    const double step = tol / 4;
    return Moved(m, Displacements(m), (expandP ? 1.125 : -1.125) * step,
                 step * vec3(1.0 / 61, 1.0 / 89, 1.0 / 113));
  }
  static Moved Q(const Manifold::Impl& m, double tol) {
    return Moved(m, Displacements(m), tol / 4, vec3(0.0));
  }
  // ONE MESH, MOVED ONCE, EACH CONNECTED PART AS ONE OPERAND. The kernels
  // decide a tie by the RELATIVE motion of the two values compared, and in a
  // boolean those are always one P value against one Q value, which `P` and
  // `Q` above make differ. One mesh against itself has no operands, so a
  // single `Q` leaves every tie between two parts whose displacements agree
  // dead. Here each part (`SelfMoveParts`) takes the pair's own arithmetic by
  // its rank `f = rank / (count - 1)`: scale `(1 + 0.125 f) step` and shift
  // `f step (1/61, 1/89, 1/113)`. At two parts that is exactly `Q` (rank 0)
  // and `P` expanding (rank 1), bit for bit; at one part it is `Q`. Each
  // vertex still moves once, along `disp`, so flat faces stay flat and the
  // moves are one real configuration. Which part plays which role is ours:
  // the rank, smallest first. Two faces of ONE part share one scale and one
  // shift, so the move decides a tie between them only where their vertices'
  // own displacements differ. Where those agree, the vertex order below does.
  //
  // THE VERTEX ORDER. Each vertex also carries its dense rank in (x, y, z)
  // position order (`SelfMoveParts`), and `Shadows` reads it only where the two
  // values it compares moved by EXACTLY the same amount. It names one further
  // configuration, never built: each vertex of rank `r` is nudged along each
  // world axis A (Z, Y, X in that order) by its own infinitesimal `e(3r + A)`,
  // every one infinitely smaller than the one before, and every first-order
  // nudge infinitely larger than any product of two. At an exact tie the
  // comparison is an incidence (a vertex on a vertex, on an edge's line, on a
  // face's plane, or two edges meeting), its first-order change under a
  // vertex's nudge is that vertex's affine weight at the incidence point times
  // one normal common to all of them, so the LOWEST-RANKED vertex whose weight
  // is nonzero decides, and its side of the comparison moves up. A weight is
  // zero only where the incidence point is at the vertex's partner, so the
  // vertex does not enter. Each kernel site reads that rule (`Shadow01`,
  // `Kernel11`, `Kernel02`), and where upstream's degenerate fallbacks fire at
  // an exact tie they read this configuration's limit instead. Vertices at one
  // position share a rank and are nudged alike, so a tie between them stays
  // dead, as it would under the move alone. No vertex or face index reaches the
  // order and no number is added to a position.
  //
  // `disp` is the mesh's displacements, and `frame` permutes the shift into a
  // chart (2 = identity, 0 = (y,z,x), 1 = (z,x,y)): `LabelSides`' rotated
  // charts pass `in`'s own displacements permuted the same way, so every frame
  // moves the same solid. Recomputing `Displacements` there would read normals
  // that `Impl::Transform` re-normalized, whose bits differ on tilted faces.
  // The rank is `in`'s in every frame, and the chart is kept, because the
  // nudge is along WORLD axes: a site whose sign depends on which world axis
  // leads reads it (`Shadow01`'s y test in frame 1).
  static Moved Self(const Manifold::Impl& m, double tol, Vec<vec3> disp,
                    const SelfParts& parts, int frame) {
    DEBUG_ASSERT(
        disp.size() == m.NumVert() && parts.rank.size() == m.NumVert() &&
            parts.positionRank.size() == m.NumVert(),
        logicErr, "one displacement, part and position rank per vertex");
    const double step = tol / 4;
    Moved out(m, std::move(disp), step, vec3(0.0));
    out.part_ = parts.rank;
    const vec3 s0(1.0 / 61, 1.0 / 89, 1.0 / 113);
    const vec3 sf = frame == 0   ? vec3(s0.y, s0.z, s0.x)
                    : frame == 1 ? vec3(s0.z, s0.x, s0.y)
                                 : s0;
    out.partScale_.resize(parts.count);
    out.partShift_.resize(parts.count);
    for (int r = 0; r < parts.count; ++r) {
      const double f =
          parts.count > 1 ? static_cast<double>(r) / (parts.count - 1) : 0.0;
      out.partScale_[r] = step * (1 + 0.125 * f);
      out.partShift_[r] = (step * f) * sf;
    }
    out.rank_ = parts.positionRank;
    out.frame_ = frame;
    return out;
  }
  static Moved Self(const Manifold::Impl& m, double tol) {
    return Self(m, tol, Displacements(m), SelfMoveParts(m), 2);
  }
  // A mesh queried by points or a ray, outward along its vertex normals.
  static Moved Queried(const Manifold::Impl& m, double tol) {
    return Moved(m, {}, tol / 4, vec3(0.0));
  }
  // The points or the ray of a query, which don't move.
  static Moved Still(const Manifold::Impl& m) {
    return Moved(m, {}, 0, vec3(0.0));
  }

  vec3 operator[](int vert) const {
    if (scale_ == 0) return mesh_.vertPos_[vert] + shift_;
    const vec3 dir = disp_.empty() ? mesh_.vertNormal_[vert] : disp_[vert];
    if (!part_.empty()) {
      const int p = part_[vert];
      return mesh_.vertPos_[vert] + partScale_[p] * dir + partShift_[p];
    }
    return mesh_.vertPos_[vert] + scale_ * dir + shift_;
  }

  // The vertex order (`Self` only). A vertex of a move without it, or a point
  // that does not move (`Still`), is never nudged: its rank is past every
  // vertex's.
  bool Keyed() const { return !rank_.empty(); }
  int Rank(int vert) const {
    return rank_.empty() ? std::numeric_limits<int>::max() : rank_[vert];
  }
  int Frame() const { return frame_; }
  bool Still() const { return scale_ == 0; }

 private:
  Moved(const Manifold::Impl& mesh, Vec<vec3> disp, double scale, vec3 shift)
      : mesh_(mesh), disp_(std::move(disp)), scale_(scale), shift_(shift) {}

  const Manifold::Impl& mesh_;
  Vec<vec3> disp_;  // empty: along the vertex normals
  double scale_;
  vec3 shift_;
  // `Self` only, empty otherwise: each vertex's part, and each part's scale and
  // shift, which replace `scale_` and `shift_`.
  std::vector<int> part_;
  std::vector<double> partScale_;
  std::vector<vec3> partShift_;
  // `Self` only, empty otherwise: each vertex's position rank, and the chart.
  std::vector<int> rank_;
  int frame_ = 2;
};

struct FaceEdge {
  int edge;
  int start;
  int end;
  bool isForward;
};

inline void LoadFaceEdges(const Halfedges& halfedges, int tri,
                          FaceEdge edge[3]) {
  for (const int i : {0, 1, 2}) {
    const int halfedge = 3 * tri + i;
    const int start = halfedges.Start(halfedge);
    const int end = halfedges.Start(3 * tri + Next3(i));
    if (start < end) {
      edge[i] = {halfedge, start, end, true};
    } else {
      edge[i] = {halfedges.Pair(halfedge), end, start, false};
    }
  }
}

// p < q, where p belongs to P and q to Q. At a tie the two are taken as
// equal, and the moves decide: by how much each changes. Not movedP < movedQ:
// the moves are a fraction of tol, so a real gap inside tol could outweigh
// them, and values within tol would no longer count as equal, which breaks
// Precision2 and PointWithinToleranceOfCoincidentEdge among others.
//
// Where the two moves are EXACTLY equal, the vertex order decides
// (`Moved::Self`): `tie()` gives the sign of `p - q` in the configuration that
// order names, and `p` shadows where it is negative. It is called only there.
// A move without the order gives 0, and then the answer is false both ways, as
// it always was for equal moves: every two-operand move is such a move.
template <typename Tie>
inline bool Shadows(double p, double q, double movedP, double movedQ,
                    double tol, const Tie& tie) {
  if (std::abs(p - q) > tol) return p < q;
  const double dP = movedP - p, dQ = movedQ - q;
  if (dP != dQ) return dP < dQ;
  return tie() < 0;
}

// Shadows for the x coordinates of vertex vp of P and vertex vq of Q,
// computing the moved coordinates only at a tie.
template <typename Tie>
inline bool ShadowsX(double p, double q, int vp, int vq, const Moved& mP,
                     const Moved& mQ, double tol, const Tie& tie) {
  return std::abs(p - q) > tol ? p < q
                               : Shadows(p, q, mP[vp].x, mQ[vq].x, tol, tie);
}

// THE VERTEX ORDER'S DECISIONS (see `Moved`). They are read only by `Shadows`'
// third rung and by the exact-tie branches of the kernels below, and only on a
// mesh whose move carries the order.

// `Shadows`' first two rungs as a sign of `p - q`: 0 where the two are tied at
// both, which is upstream's own definition of a tie.
inline int TieSide(double p, double q, double movedP, double movedQ,
                   double tol) {
  if (std::abs(p - q) > tol) return p < q ? -1 : 1;
  const double dP = movedP - p, dQ = movedQ - q;
  return dP < dQ ? -1 : dP > dQ ? 1 : 0;
}

// Two coordinates tied in the vertex order's configuration: the lower rank is
// nudged further, so its value is the larger. Equal ranks (one position, or
// two points that do not move) stay tied.
inline int RankSign(int rankP, int rankQ) {
  return rankP < rankQ ? 1 : rankP > rankQ ? -1 : 0;
}

// One vertex of an incidence: its rank and the side its nudge moves the
// comparison (+1 raises the first value, -1 the second, 0 where its weight is
// zero).
struct Voter {
  int rank;
  int side;
};

// THE RULE: the lowest-ranked vertex with a nonzero weight decides. Two
// vertices at one position on opposite sides are the incidence point itself,
// with weights +1 and -1, and every other weight is then zero: dead.
inline int LowestRankDecides(std::initializer_list<Voter> voters) {
  int best = std::numeric_limits<int>::max(), side = 0;
  for (const Voter& v : voters) {
    if (v.side == 0 || v.rank == std::numeric_limits<int>::max()) continue;
    if (v.rank < best) {
      best = v.rank;
      side = v.side;
    } else if (v.rank == best && v.side != side) {
      side = 0;
    }
  }
  return side;
}

// A tie the vertex order leaves DEAD (`sign == 0`: two vertices at one
// position decide it, or a degeneracy the order does not reach) is counted in
// `dead` when the caller asks, so the record it shapes can say the kernel
// abstained there (`Intersections::abstained`).
inline int Abstain(int sign, int* dead) {
  if (sign == 0 && dead != nullptr) ++*dead;
  return sign;
}

// An edge whose two ends have EXACTLY the same chart x before and after the
// move: upstream's `Interpolate` and `InterpolateLine` fall back on it (the
// lower-index end, the midpoint). In the vertex order's configuration it is
// steep, and a query between its ends in rank sees it at its HIGHER-ranked
// end, because the lower-ranked end is nudged furthest.
inline bool ExactlyVerticalInX(const Manifold::Impl& in, const Moved& m, int s,
                               int e) {
  return m.Keyed() && in.vertPos_[s].x == in.vertPos_[e].x && m[s].x == m[e].x;
}
inline int HigherRanked(const Moved& m, int s, int e) {
  return m.Rank(s) > m.Rank(e) ? s : e;
}

// An edge's (y, z) at chart x, before and after the move, by upstream's
// `InterpolateLine`, or by the higher-ranked end where the edge is exactly
// vertical in x.
struct EdgeYZ {
  vec2 at;
  vec2 movedAt;
};
inline EdgeYZ EdgeAt(const Manifold::Impl& in, const Moved& m, int s, int e,
                     double x, double movedX) {
  if (ExactlyVerticalInX(in, m, s, e)) {
    const int w = HigherRanked(m, s, e);
    return {vec2(in.vertPos_[w].y, in.vertPos_[w].z), vec2(m[w].y, m[w].z)};
  }
  return {InterpolateLine(in.vertPos_[s], in.vertPos_[e], x),
          InterpolateLine(m[s], m[e], movedX)};
}

// The moved half of `EdgeAt` alone.
inline vec2 EdgeMovedAt(const Moved& m, int s, int e, const Manifold::Impl& in,
                        double movedX) {
  if (ExactlyVerticalInX(in, m, s, e)) {
    const int w = HigherRanked(m, s, e);
    return vec2(m[w].y, m[w].z);
  }
  return InterpolateLine(m[s], m[e], movedX);
}

// The z of the line through `s` and `e` over the chart point `(x, y)`: along
// x, or along y where the two ends share x.
inline double LineZ(vec3 s, vec3 e, double x, double y) {
  if (s.x != e.x) return InterpolateLine(s, e, x)[1];
  return InterpolateLine(vec3(s.y, s.x, s.z), vec3(e.y, e.x, e.z), y)[1];
}

// Which side of the chart line through edge `s-e` the point `a` lies, at the
// first two rungs: `a.y` against the line's y at `a.x` (the formula of
// `Shadow01`'s tie branch), or `a.x` against the line's where it is exactly
// vertical in x. 0 means `a` is on the line in the configuration upstream's
// tie mechanism defines, which is what makes a weight zero.
inline int LineSide(vec3 a, vec3 ma, vec3 s, vec3 ms, vec3 e, vec3 me,
                    double tol) {
  if (s.x == e.x) {
    // Vertical in x before the move: `a.x` against the line's x, which the
    // move may tilt (its x at `a`'s moved y).
    const double mx = ms.x == me.x
                          ? ms.x
                          : InterpolateLine(vec3(ms.y, ms.x, ms.z),
                                            vec3(me.y, me.x, me.z), ma.y)[0];
    return TieSide(a.x, s.x, ma.x, mx, tol);
  }
  return TieSide(a.y, InterpolateLine(s, e, a.x)[0], ma.y,
                 InterpolateLine(ms, me, ma.x)[0], tol);
}

template <bool forward>
inline std::pair<int, vec2> Shadow01(const int a0, const int b1, const int b1s,
                                     const int b1e, const Manifold::Impl& inA,
                                     const Manifold::Impl& inB, const Moved& mA,
                                     const Moved& mB, int* dead = nullptr) {
  const double a0x = inA.vertPos_[a0].x;
  const double b1sx = inB.vertPos_[b1s].x;
  const double b1ex = inB.vertPos_[b1e].x;
  const double tol = TieTol(inA, inB);
  const bool keyed = mA.Keyed() || mB.Keyed();
  DEBUG_ASSERT(
      !keyed || ((mA.Keyed() || mA.Still()) && (mB.Keyed() || mB.Still())),
      logicErr,
      "a move with the vertex order is compared only with itself or "
      "with points that do not move");
  // The vertex order's sign of two tied x coordinates: by rank.
  const auto xTie = [keyed, dead](int a, const Moved& ma, int b,
                                  const Moved& mb) {
    return [keyed, dead, a, b, pa = &ma, pb = &mb] {
      return keyed ? Abstain(RankSign(pa->Rank(a), pb->Rank(b)), dead) : 0;
    };
  };
  int s01 =
      forward
          ? ShadowsX(a0x, b1ex, a0, b1e, mA, mB, tol, xTie(a0, mA, b1e, mB)) -
                ShadowsX(a0x, b1sx, a0, b1s, mA, mB, tol, xTie(a0, mA, b1s, mB))
          : ShadowsX(b1sx, a0x, b1s, a0, mB, mA, tol, xTie(b1s, mB, a0, mA)) -
                ShadowsX(b1ex, a0x, b1e, a0, mB, mA, tol,
                         xTie(b1e, mB, a0, mA));
  vec2 yz01(NAN);

  if (s01 != 0) {
    // AN EDGE EXACTLY VERTICAL IN X, before and after the move. Upstream's
    // `Interpolate` would return its lower-INDEX end's (y, z); the vertex
    // order's configuration has it at its higher-ranked end `w`, since `a`
    // lies between its two ends in rank (the x test above says so).
    const bool vertical = ExactlyVerticalInX(inB, mB, b1s, b1e);
    const int w = vertical ? HigherRanked(mB, b1s, b1e) : -1;
    yz01 = vertical
               ? vec2(inB.vertPos_[w].y, inB.vertPos_[w].z)
               : Interpolate(inB.vertPos_[b1s], inB.vertPos_[b1e], a0x, tol);
    const double ay = inA.vertPos_[a0].y;
    double y = yz01[0], may = ay, myz = yz01[0];
    if (std::abs(ay - yz01[0]) <= tol) {
      const vec3 ma0 = mA[a0];
      may = ma0.y;
      if (vertical) {
        myz = mB[w].y;
      } else {
        y = InterpolateLine(inB.vertPos_[b1s], inB.vertPos_[b1e], a0x)[0];
        myz = InterpolateLine(mB[b1s], mB[b1e], ma0.x)[0];
      }
    }
    // The vertex order's sign of `a.y - Y`, `Y` the edge's y at `a.x`.
    const auto ySign = [&]() {
      if (!keyed) return 0;
      const vec3 a = inA.vertPos_[a0], s = inB.vertPos_[b1s],
                 e = inB.vertPos_[b1e];
      const vec3 ma = mA[a0], ms = mB[b1s], me = mB[b1e];
      if (vertical) {
        // `a` is on the steep edge at `w`: the lower-ranked end `u` tilts it,
        // so `a` is above where `w.y > u.y`; where the edge is one point in
        // the chart too, the leading term is second order and `a` is above.
        // Derived for the identity chart, where a vertex query lives: a point
        // that does not move is never between two ends in rank.
        DEBUG_ASSERT(mA.Keyed() && mB.Frame() == 2, logicErr,
                     "an exactly vertical edge is compared with a vertex of "
                     "the mesh in its own chart");
        const int u = w == b1s ? b1e : b1s;
        const int up = TieSide(inB.vertPos_[w].y, inB.vertPos_[u].y, mB[w].y,
                               mB[u].y, tol);
        return up != 0 ? up : 1;
      }
      // `a` weighs +1, `s` -(1 - t) and `e` -t, `t` where `a.x` falls on the
      // edge, so `s` stays out where `a.x` ties `e.x` and `e` where it ties
      // `s.x`. The normal `(-k, 1, 0)` reads +1 under the order's leading
      // world axis in frames 2 and 0; in frame 1 chart x is world Z, which
      // leads, so its sign is `-sign(k)` unless the edge is level in y.
      int h = LowestRankDecides(
          {{mA.Rank(a0), 1},
           {mB.Rank(b1s), TieSide(a.x, e.x, ma.x, me.x, tol) != 0 ? -1 : 0},
           {mB.Rank(b1e), TieSide(a.x, s.x, ma.x, ms.x, tol) != 0 ? -1 : 0}});
      if ((mB.Keyed() ? mB.Frame() : mA.Frame()) == 1) {
        const int slope = TieSide(e.y, s.y, me.y, ms.y, tol) *
                          TieSide(e.x, s.x, me.x, ms.x, tol);
        if (slope != 0) h *= -slope;
      }
      return h;
    };
    if (forward ? !Shadows(ay, y, may, myz, tol,
                           [&] { return keyed ? Abstain(ySign(), dead) : 0; })
                : !Shadows(y, ay, myz, may, tol,
                           [&] { return keyed ? -Abstain(ySign(), dead) : 0; }))
      s01 = 0;
  }
  return std::make_pair(s01, yz01);
}

template <bool expandP>
struct Kernel11 {
  const Manifold::Impl& inP;
  const Manifold::Impl& inQ;
  const Moved& mP;
  const Moved& mQ;

  // `heights`, when given and the two edges cross in the chart, receives the
  // two heights the tie decision below compares, as they are and as moved:
  // `(z_P, z_Q, moved z_P, moved z_Q)`. Outside `tol` the moved pair is the
  // as-is pair (no move is evaluated there). `Kernel12` asks for it to place
  // a crossing whose two bracket gaps are both inside `tol`.
  //
  // sP holds Shadow01<true> of p1s and p1e against edge Q, and sQ holds
  // Shadow01<false> of q1s and q1e against edge P.
  std::pair<int, vec4> operator()(int p1s, int p1e, int q1s, int q1e,
                                  const std::pair<int, vec2> sP[2],
                                  const std::pair<int, vec2> sQ[2],
                                  int* dead = nullptr,
                                  vec4* heights = nullptr) {
    vec4 xyzz11 = vec4(NAN);
    int s11 = 0;

    // For pRL[k], qRL[k], k==0 is the left and k==1 is the right.
    int k = 0;
    vec3 pRL[2], qRL[2];
    // Either the left or right must shadow, but not both. This ensures the
    // intersection is between the left and right.
    bool shadows = false;
    s11 = 0;
    // which vertex each of pRL/qRL came from, P's (true) or Q's
    int vertRL[2];
    bool ofPRL[2];

    const int p0[2] = {p1s, p1e};
    for (int i : {0, 1}) {
      const auto [s01, yz01] = sP[i];
      // If the value is NaN, then these do not overlap.
      if (std::isfinite(yz01[0])) {
        s11 += s01 * (i == 0 ? -1 : 1);
        if (k < 2 && (k == 0 || (s01 != 0) != shadows)) {
          shadows = s01 != 0;
          pRL[k] = inP.vertPos_[p0[i]];
          qRL[k] = vec3(pRL[k].x, yz01.x, yz01.y);
          vertRL[k] = p0[i];
          ofPRL[k] = true;
          ++k;
        }
      }
    }

    const int q0[2] = {q1s, q1e};
    for (int i : {0, 1}) {
      const auto [s10, yz10] = sQ[i];
      // If the value is NaN, then these do not overlap.
      if (std::isfinite(yz10[0])) {
        s11 += s10 * (i == 0 ? -1 : 1);
        if (k < 2 && (k == 0 || (s10 != 0) != shadows)) {
          shadows = s10 != 0;
          qRL[k] = inQ.vertPos_[q0[i]];
          pRL[k] = vec3(qRL[k].x, yz10.x, yz10.y);
          vertRL[k] = q0[i];
          ofPRL[k] = false;
          ++k;
        }
      }
    }

    if (s11 == 0) {  // No intersection
      xyzz11 = vec4(NAN);
    } else {
      DEBUG_ASSERT(k == 2, logicErr, "Boolean manifold error: s11");
      const double tol = TieTol(inP, inQ);
      const bool keyed = mP.Keyed() || mQ.Keyed();
      const vec3 P0 = inP.vertPos_[p1s], P1 = inP.vertPos_[p1e];
      const vec3 Q0 = inQ.vertPos_[q1s], Q1 = inQ.vertPos_[q1e];
      const vec3 mP0 = mP[p1s], mP1 = mP[p1e], mQ0 = mQ[q1s], mQ1 = mQ[q1e];
      // THE CROSSING AT AN EXACT DEGENERACY. Where an edge is ONE POINT in
      // the chart, or the two edges are COLLINEAR in it, before and after the
      // move, upstream's `Intersect` reads an end chosen by the RL order
      // (non-finite lambda) and `IntersectZ` the midpoint. The vertex order's
      // configuration has a crossing there with a definite limit:
      //   * `Q` one point: at that point, at `Q`'s higher-ranked end's height
      //     (the lower-ranked end is nudged furthest, so a line through the
      //     point meets the tiny edge near the other end); `P` one point
      //     alike;
      //   * collinear: at the PARTNER of the lowest-ranked of the four ends,
      //     where that end's weight along the line is zero.
      // Both edges one point, and two ends at one position where the crossing
      // lands (the lead or its partner, a one-point edge's higher end), stay
      // upstream's and their tie dead.
      enum Kind { kOrdinary, kQPoint, kPPoint, kCollinear, kDead };
      Kind kind = kOrdinary;
      int lead = -1;  // the collinear case's lowest-ranked end
      bool leadOfP = false;
      if (keyed) {
        const bool pPt =
            P0.x == P1.x && P0.y == P1.y && mP0.x == mP1.x && mP0.y == mP1.y;
        const bool qPt =
            Q0.x == Q1.x && Q0.y == Q1.y && mQ0.x == mQ1.x && mQ0.y == mQ1.y;
        // Two ends at ONE position share a rank and are nudged alike, so
        // where the crossing lands on such a pair the two heights stay equal
        // at every order: the tie is dead, not decided.
        const auto sharesRank = [](int r, int a, int b) {
          return r == a || r == b;
        };
        if (pPt && qPt) {
          kind = kDead;
        } else if (qPt) {
          kind = sharesRank(mQ.Rank(HigherRanked(mQ, q1s, q1e)), mP.Rank(p1s),
                            mP.Rank(p1e))
                     ? kDead
                     : kQPoint;
        } else if (pPt) {
          kind = sharesRank(mP.Rank(HigherRanked(mP, p1s, p1e)), mQ.Rank(q1s),
                            mQ.Rank(q1e))
                     ? kDead
                     : kPPoint;
        } else {
          const bool bothVertical = ExactlyVerticalInX(inP, mP, p1s, p1e) &&
                                    ExactlyVerticalInX(inQ, mQ, q1s, q1e) &&
                                    TieSide(P0.x, Q0.x, mP0.x, mQ0.x, tol) == 0;
          const bool alongRL = std::abs(qRL[0].y - pRL[0].y) <= tol &&
                               std::abs(qRL[1].y - pRL[1].y) <= tol;
          // ALL FOUR ENDS ON THE OTHER EDGE'S LINE, asked of every edge whose
          // chart line exists before the move (an edge that is one point
          // there is a line only after it), so the answer does not depend on
          // which edge is P: the two directions are two rounded chains, and
          // asking one of them alone made the class role-dependent. Asked
          // only where both RL gaps are already within the tolerance.
          const auto onLine = [&] {
            const bool pLine = P0.x != P1.x || P0.y != P1.y;
            const bool qLine = Q0.x != Q1.x || Q0.y != Q1.y;
            return (!qLine ||
                    (LineSide(P0, mP0, Q0, mQ0, Q1, mQ1, tol) == 0 &&
                     LineSide(P1, mP1, Q0, mQ0, Q1, mQ1, tol) == 0)) &&
                   (!pLine || (LineSide(Q0, mQ0, P0, mP0, P1, mP1, tol) == 0 &&
                               LineSide(Q1, mQ1, P0, mP0, P1, mP1, tol) == 0));
          };
          if (bothVertical || (alongRL && onLine())) {
            const int ranks[4] = {mP.Rank(p1s), mP.Rank(p1e), mQ.Rank(q1s),
                                  mQ.Rank(q1e)};
            int i = 0;
            for (int j = 1; j < 4; ++j)
              if (ranks[j] < ranks[i]) i = j;
            // The lead, or its PARTNER (where the crossing lands), at one
            // position with an end of the other edge: dead, as above.
            const int partnerRank = ranks[i ^ 1];
            const bool shared =
                i < 2 ? sharesRank(ranks[i], ranks[2], ranks[3]) ||
                            sharesRank(partnerRank, ranks[2], ranks[3])
                      : sharesRank(ranks[i], ranks[0], ranks[1]) ||
                            sharesRank(partnerRank, ranks[0], ranks[1]);
            kind = shared ? kDead : kCollinear;
            leadOfP = i < 2;
            lead = i == 0 ? p1s : i == 1 ? p1e : i == 2 ? q1s : q1e;
          }
        }
      }
      double z, w, mz, mw;
      if (kind == kQPoint || kind == kPPoint || kind == kCollinear) {
        // The crossing's chart point, its two heights, as it is and as moved.
        vec3 at, mAt;
        bool atP;  // the point is an end of P (else of Q)
        if (kind == kQPoint || kind == kPPoint) {
          atP = kind == kPPoint;
          const int end =
              atP ? HigherRanked(mP, p1s, p1e) : HigherRanked(mQ, q1s, q1e);
          at = (atP ? inP : inQ).vertPos_[end];
          mAt = (atP ? mP : mQ)[end];
        } else {
          atP = leadOfP;
          const int partner =
              leadOfP ? (lead == p1s ? p1e : p1s) : (lead == q1s ? q1e : q1s);
          at = (atP ? inP : inQ).vertPos_[partner];
          mAt = (atP ? mP : mQ)[partner];
        }
        z = atP ? at.z : LineZ(P0, P1, at.x, at.y);
        w = atP ? LineZ(Q0, Q1, at.x, at.y) : at.z;
        mz = atP ? mAt.z : LineZ(mP0, mP1, mAt.x, mAt.y);
        mw = atP ? LineZ(mQ0, mQ1, mAt.x, mAt.y) : mAt.z;
        xyzz11 = vec4(at.x, at.y, z, w);
      } else {
        xyzz11 = Intersect(pRL[0], pRL[1], qRL[0], qRL[1], tol);
        z = xyzz11.z;
        w = xyzz11.w;
        mz = z;
        mw = w;
        if (std::abs(z - w) <= tol) {
          // the crossing as it is and as moved, by the same formula
          vec3 mpRL[2], mqRL[2];
          for (const int j : {0, 1}) {
            if (ofPRL[j]) {
              mpRL[j] = mP[vertRL[j]];
              const vec2 yz = EdgeMovedAt(mQ, q1s, q1e, inQ, mpRL[j].x);
              mqRL[j] = vec3(mpRL[j].x, yz.x, yz.y);
            } else {
              mqRL[j] = mQ[vertRL[j]];
              const vec2 yz = EdgeMovedAt(mP, p1s, p1e, inP, mqRL[j].x);
              mpRL[j] = vec3(mqRL[j].x, yz.x, yz.y);
            }
          }
          const vec2 zw = IntersectZ(pRL[0], pRL[1], qRL[0], qRL[1]);
          const vec2 mzw = IntersectZ(mpRL[0], mpRL[1], mqRL[0], mqRL[1]);
          z = zw[0];
          w = zw[1];
          mz = mzw[0];
          mw = mzw[1];
        }
      }
      // The vertex order's sign of `z_P - z_Q` at the crossing, in the
      // identity chart, where the order's leading axis is the chart's z.
      const auto zSign = [&]() {
        if (!keyed) return 0;
        DEBUG_ASSERT(mP.Frame() == 2 && mQ.Frame() == 2, logicErr,
                     "two edges are compared in the identity chart");
        switch (kind) {
          case kQPoint: {
            // `P` passes through `Q`'s higher-ranked end `w`: the crossing
            // sits on `Q` a little toward its other end `u`, so `P` is above
            // where `w` is above `u`.
            const int wq = HigherRanked(mQ, q1s, q1e);
            const int uq = wq == q1s ? q1e : q1s;
            return TieSide(inQ.vertPos_[wq].z, inQ.vertPos_[uq].z, mQ[wq].z,
                           mQ[uq].z, tol);
          }
          case kPPoint: {
            const int wp = HigherRanked(mP, p1s, p1e);
            const int up = wp == p1s ? p1e : p1s;
            return TieSide(inP.vertPos_[up].z, inP.vertPos_[wp].z, mP[up].z,
                           mP[wp].z, tol);
          }
          case kCollinear: {
            // The two edges meet at the partner: the crossing sits a little
            // toward the leading end, so its edge is above where the leading
            // end is above the other edge's line.
            const vec3 v = (leadOfP ? inP : inQ).vertPos_[lead];
            const vec3 mv = (leadOfP ? mP : mQ)[lead];
            return leadOfP ? TieSide(v.z, LineZ(Q0, Q1, v.x, v.y), mv.z,
                                     LineZ(mQ0, mQ1, mv.x, mv.y), tol)
                           : -TieSide(v.z, LineZ(P0, P1, v.x, v.y), mv.z,
                                      LineZ(mP0, mP1, mv.x, mv.y), tol);
          }
          case kDead:
            return 0;
          default:
            // `p0` weighs `1 - t_P` (zero where the crossing is at `p1`, i.e.
            // `p1` on `Q`'s line), `p1` weighs `t_P`, and `Q`'s ends the same
            // with the other sign.
            return LowestRankDecides(
                {{mP.Rank(p1s),
                  LineSide(P1, mP1, Q0, mQ0, Q1, mQ1, tol) != 0 ? 1 : 0},
                 {mP.Rank(p1e),
                  LineSide(P0, mP0, Q0, mQ0, Q1, mQ1, tol) != 0 ? 1 : 0},
                 {mQ.Rank(q1s),
                  LineSide(Q1, mQ1, P0, mP0, P1, mP1, tol) != 0 ? -1 : 0},
                 {mQ.Rank(q1e),
                  LineSide(Q0, mQ0, P0, mP0, P1, mP1, tol) != 0 ? -1 : 0}});
        }
      };
      if (heights != nullptr) *heights = vec4(z, w, mz, mw);
      if (!Shadows(z, w, mz, mw, tol,
                   [&] { return keyed ? Abstain(zSign(), dead) : 0; }))
        s11 = 0;
    }

    return std::make_pair(s11, xyzz11);
  }
};

template <bool expandP, bool forward>
struct Kernel02 {
  const Manifold::Impl& inA;
  const Manifold::Impl& inB;
  const Moved& mA;
  const Moved& mB;

  std::pair<int, double> operator()(int a0, int b2, int* dead = nullptr,
                                    vec2* depthUnder = nullptr) {
    FaceEdge edgeB[3];
    LoadFaceEdges(inB.halfedge_, b2, edgeB);
    std::pair<int, vec2> syz[3];
    for (const int i : {0, 1, 2}) {
      syz[i] = Shadow01<forward>(a0, edgeB[i].edge, edgeB[i].start,
                                 edgeB[i].end, inA, inB, mA, mB, dead);
    }
    return (*this)(a0, b2, edgeB, syz, dead, depthUnder);
  }

  // syz[i] is Shadow01 of a0 against edgeB[i].
  //
  // `depthUnder`, when given and the face is met, receives the face's z under
  // the vertex as it is and as moved - the two values the tie branch below
  // compares - whether or not the vertex is within `tol` of the face. A line
  // query (`Kernel02LineProfiles`) never enters that branch, since its `z` is
  // `-inf`, and asks for the pair to compare two faces met on one line.
  std::pair<int, double> operator()(int a0, int b2, const FaceEdge edgeB[3],
                                    const std::pair<int, vec2> syz[3],
                                    int* dead = nullptr,
                                    vec2* depthUnder = nullptr) {
    int s02 = 0;
    double z02 = 0.0;

    // For yzzLR[k], k==0 is the left and k==1 is the right.
    int k = 0;
    vec3 yzzRL[2];
    // Either the left or right must shadow, but not both. This ensures the
    // intersection is between the left and right.
    bool shadows = false;
    // which of the face's edges each of yzzRL came from
    int edgeRL[2];

    for (const int i : {0, 1, 2}) {
      const int s01 = syz[i].first;
      const vec2 yz01 = syz[i].second;
      // If the value is NaN, then these do not overlap.
      if (std::isfinite(yz01[0])) {
        s02 += s01 * (forward == edgeB[i].isForward ? -1 : 1);
        if (k < 2 && (k == 0 || (s01 != 0) != shadows)) {
          shadows = s01 != 0;
          edgeRL[k] = i;
          yzzRL[k++] = vec3(yz01[0], yz01[1], yz01[1]);
        }
      }
    }

    if (s02 == 0) {  // No intersection
      z02 = NAN;
    } else {
      DEBUG_ASSERT(k == 2, logicErr, "Boolean manifold error: s02");
      vec3 vertPosA = inA.vertPos_[a0];
      const double tol = TieTol(inA, inB);
      const bool keyed = mA.Keyed() || mB.Keyed();
      int corner[3];
      for (const int i : {0, 1, 2}) corner[i] = inB.halfedge_.Start(3 * b2 + i);
      const auto opposite = [&](int c) -> const FaceEdge& {
        for (const int i : {0, 1})
          if (edgeB[i].start != c && edgeB[i].end != c) return edgeB[i];
        return edgeB[2];
      };
      z02 = Interpolate(yzzRL[0], yzzRL[1], vertPosA.y, tol)[1];
      // the face's z under the vertex as it is and as moved, by the same
      // formula
      const auto zUnder = [&](const vec3& ma) {
        vec3 zRL[2], mzRL[2];
        for (const int j : {0, 1}) {
          const FaceEdge& e = edgeB[edgeRL[j]];
          const EdgeYZ yz = EdgeAt(inB, mB, e.start, e.end, vertPosA.x, ma.x);
          zRL[j] = vec3(yz.at[0], yz.at[1], yz.at[1]);
          mzRL[j] = vec3(yz.movedAt[0], yz.movedAt[1], yz.movedAt[1]);
        }
        return vec2(InterpolateLine(zRL[0], zRL[1], vertPosA.y)[1],
                    InterpolateLine(mzRL[0], mzRL[1], ma.y)[1]);
      };
      if (depthUnder != nullptr) *depthUnder = zUnder(mA[a0]);
      double z = z02, maz = vertPosA.z, mz02 = z02;
      if (std::abs(vertPosA.z - z02) <= tol) {
        const vec3 ma = mA[a0];
        maz = ma.z;
        const vec2 zm = zUnder(ma);
        z = zm[0];
        mz02 = zm[1];
      }
      // The vertex order's sign of `a.z - Z`, `Z` the face's z under `a`, in
      // the identity chart, where the order's leading axis is the chart's z.
      const auto zSign = [&]() {
        if (!keyed) return 0;
        DEBUG_ASSERT(mA.Frame() == 2 && mB.Frame() == 2, logicErr,
                     "a vertex is compared with a face's height in the "
                     "identity chart");
        // `a` weighs +1; a corner weighs `-lambda`, zero where `a` lies on the
        // line of the face edge opposite it.
        const vec3 ma = mA[a0];
        const auto cornerSide = [&](int c) {
          const FaceEdge& e = opposite(c);
          return LineSide(vertPosA, ma, inB.vertPos_[e.start], mB[e.start],
                          inB.vertPos_[e.end], mB[e.end], tol) != 0
                     ? -1
                     : 0;
        };
        return LowestRankDecides({{mA.Rank(a0), 1},
                                  {mB.Rank(corner[0]), cornerSide(corner[0])},
                                  {mB.Rank(corner[1]), cornerSide(corner[1])},
                                  {mB.Rank(corner[2]), cornerSide(corner[2])}});
      };
      if (forward ? !Shadows(vertPosA.z, z, maz, mz02, tol,
                             [&] { return keyed ? Abstain(zSign(), dead) : 0; })
                  : !Shadows(z, vertPosA.z, mz02, maz, tol, [&] {
                      return keyed ? -Abstain(zSign(), dead) : 0;
                    }))
        s02 = 0;
    }
    return std::make_pair(s02, z02);
  }
};

template <bool expandP, bool forward>
struct Kernel12 {
  const Manifold::Impl& inA;
  const Manifold::Impl& inB;
  Kernel02<expandP, forward> k02;
  Kernel11<expandP> k11;

  std::pair<int, vec3> operator()(int a1, int b2, int* dead = nullptr) {
    int x12 = 0;
    vec3 v12 = vec3(NAN);

    // For xzyLR-[k], k==0 is the left and k==1 is the right.
    int k = 0;
    vec3 xzyLR0[2];
    vec3 xzyLR1[2];
    // Either the left or right must shadow, but not both. This ensures the
    // intersection is between the left and right.
    bool shadows = false;
    x12 = 0;
    // What each of xzyLR- came from: an end of the edge (its vertex) or a face
    // edge crossing it (its index in `edgeB`, as `-1 - i`).
    int sourceRL[2] = {0, 0};
    // Each RL point's two heights, as they are and as moved, for the one-mesh
    // move only (see the placement below): `(z_A, z_B, moved z_A, moved
    // z_B)`, A the edge and B the face.
    const bool keyedMove = k02.mA.Keyed() || k02.mB.Keyed();
    vec4 heightRL[2] = {vec4(NAN), vec4(NAN)};

    const int edgeAStart = inA.halfedge_.Start(a1);
    const int edgeAEnd = inA.halfedge_.End(a1);
    FaceEdge edgeB[3];
    LoadFaceEdges(inB.halfedge_, b2, edgeB);

    const int endA[2] = {edgeAStart, edgeAEnd};
    auto shadowA = [&](int vert, const FaceEdge& edge) {
      return Shadow01<forward>(vert, edge.edge, edge.start, edge.end, inA, inB,
                               k02.mA, k02.mB, dead);
    };
    auto shadowB = [&](int vert) {
      return Shadow01<!forward>(vert, a1, edgeAStart, edgeAEnd, inB, inA,
                                k02.mB, k02.mA, dead);
    };

    // Kernel02 and Kernel11 share these: the ends of edge A against the edges
    // of face B, and the vertices of face B against edge A.
    std::pair<int, vec2> sA[2][3];
    for (const int j : {0, 1})
      for (const int i : {0, 1, 2}) sA[j][i] = shadowA(endA[j], edgeB[i]);
    std::pair<int, vec2> sB[3];
    for (const int i : {0, 1, 2})
      sB[i] = shadowB(inB.halfedge_.Start(3 * b2 + i));

    for (const int j : {0, 1}) {
      const int vertA = endA[j];
      vec2 under = vec2(NAN);
      const auto [s, z] =
          k02(vertA, b2, edgeB, sA[j], dead, keyedMove ? &under : nullptr);
      if (std::isfinite(z)) {
        x12 += s * ((j == 0) == forward ? 1 : -1);
        if (k < 2 && (k == 0 || (s != 0) != shadows)) {
          shadows = s != 0;
          xzyLR0[k] = inA.vertPos_[vertA];
          std::swap(xzyLR0[k].y, xzyLR0[k].z);
          xzyLR1[k] = xzyLR0[k];
          xzyLR1[k][1] = z;
          sourceRL[k] = vertA;
          if (keyedMove)
            heightRL[k] = vec4(inA.vertPos_[vertA].z, under[0], k02.mA[vertA].z,
                               under[1]);
          k++;
        }
      }
    }

    for (const int i : {0, 1, 2}) {
      vec4 h11 = vec4(NAN);
      vec4* const want = keyedMove ? &h11 : nullptr;
      const std::pair<int, vec2> sEdgeA[2] = {sA[0][i], sA[1][i]};
      // Face vertex i starts edgeB[i]; LoadFaceEdges orders each edge's ends
      // by vertex index.
      const int next = Next3(i);
      const std::pair<int, vec2> sEdgeB[2] = {
          edgeB[i].isForward ? sB[i] : sB[next],
          edgeB[i].isForward ? sB[next] : sB[i]};
      const auto [s, xyzz] = forward
                                 ? k11(edgeAStart, edgeAEnd, edgeB[i].start,
                                       edgeB[i].end, sEdgeA, sEdgeB, dead, want)
                                 : k11(edgeB[i].start, edgeB[i].end, edgeAStart,
                                       edgeAEnd, sEdgeB, sEdgeA, dead, want);
      if (std::isfinite(xyzz[0])) {
        x12 -= s * (edgeB[i].isForward ? 1 : -1);
        if (k < 2 && (k == 0 || (s != 0) != shadows)) {
          shadows = s != 0;
          xzyLR0[k][0] = xyzz.x;
          xzyLR0[k][1] = xyzz.z;
          xzyLR0[k][2] = xyzz.y;
          xzyLR1[k] = xzyLR0[k];
          xzyLR1[k][1] = xyzz.w;
          if (!forward) std::swap(xzyLR0[k][1], xzyLR1[k][1]);
          sourceRL[k] = -1 - i;
          // `Kernel11`'s P is the edge when forward, the face edge otherwise.
          if (keyedMove)
            heightRL[k] = forward ? h11 : vec4(h11[1], h11[0], h11[3], h11[2]);
          k++;
        }
      }
    }

    if (x12 == 0) {  // No intersection
      v12 = vec3(NAN);
    } else {
      DEBUG_ASSERT(k == 2, logicErr, "Boolean manifold error: v12");
      const double tol = TieTol(inA, inB);
      const vec4 xzyy =
          Intersect(xzyLR0[0], xzyLR0[1], xzyLR1[0], xzyLR1[1], tol);
      v12.x = xzyy[0];
      v12.y = xzyy[2];
      v12.z = xzyy[1];
      const int pick = InPlaneCrossing(a1, b2, edgeB, sourceRL);
      if (pick >= 0)
        v12 = vec3(xzyLR0[pick][0], xzyLR0[pick][2], xzyLR0[pick][1]);
      else if (keyedMove)
        PlaceByTheMove(xzyLR0, xzyLR1, heightRL, tol, &v12);
    }
    return std::make_pair(x12, v12);
  }

  // A CROSSING WHOSE TWO BRACKET GAPS ARE BOTH INSIDE `tol`, PLACED BY THE
  // MOVE (one-mesh move only, `Moved::Self`). A TRIAL by owner ruling
  // 2026-11-09, and it goes past "fallbacks at exact ties only": the tie here
  // is inside `TieTol`, not exact. `Intersect` snaps both gaps to zero, its
  // lambda is `0/0 -> 0`, and it returns the RIGHT RL point, the second one
  // found: an end chosen by the face's stored corner order or the halfedge's
  // direction, not by the crossing. MEASURED at `gyroid.self` (two parts'
  // coplanar cut facets ~1e-15 apart): edge `e` crosses sliver `G1` somewhere
  // in a 0.019-long bracket, `Intersect` put it at `e`'s crossing with `G1`'s
  // edge `g`, which is the bits of `e`'s real crossing with `G2` across `g`,
  // and the two faces either side of `e` each welded the zero-width slit
  // between those two coincident vertices, four halfedges on one edge.
  //
  // THE ZERO IT FINDS IS WHERE `Shadows`' ORDER FLIPS, NOT THE MOVED PIERCE.
  // Inside `tol` the two heights count as equal and `Shadows` orders them by
  // how much the move changes each: the sign of
  // `d = (moved z_A - z_A) - (moved z_B - z_B)`, which is zero where the moved
  // gap equals the as-is gap. The point where the moved gap itself is zero
  // need not lie between the RL points, since the as-is gap inside `tol` is
  // ignored by the decision. `d`'s zero does: each RL point's shadow state
  // was decided by `d`'s sign (the RL pair is chosen with differing states),
  // so where both are nonzero they have opposite signs. The heights are the
  // pairs the kernels already formed for that decision (`Kernel02`'s
  // `depthUnder`, `Kernel11`'s `heights`); no second moved geometry is
  // evaluated, and `tol` is upstream's `TieTol`, the one that snapped.
  //
  // THE ARITHMETIC MIRRORS `Intersect`'s, so the point does not depend on
  // which RL point was found first. It is based at the end with the smaller
  // `|d|`: `lambda = d_near / (d_L - d_R)`, clamped to `[0, 1]` measured from
  // L or `[-1, 0]` measured from R as upstream clamps, and each coordinate is
  // `lambda (R - L) + near`. Swapping L and R negates `d_L - d_R`, `R - L` and
  // `lambda` exactly, so the bits are the same both ways. At `|d_L| == |d_R|`
  // the base is R, which is the other physical end once they swap: lambda is
  // exactly `+-1/2` and the two spellings of the midpoint can differ in the
  // last bit. That tie is left as it is.
  //
  // INSIDE THE BRACKET. With `d_L`, `d_R` finite, nonzero and of opposite
  // signs, `|d_L - d_R|` is `|d_L| + |d_R|` and rounding is monotone, so
  // `|lambda| <= 1/2` before the clamp. The coordinate is then the near end
  // plus at most about half of `R - L`, which cannot round past the far end,
  // so no clamp per coordinate is needed and a `DEBUG_ASSERT` says so.
  //
  // WHERE THE MOVE DOES NOT LOCATE IT, `Intersect`'s point stands, and
  // nothing is declined (the record and its `x12` are unchanged): a gap
  // outside `tol` (upstream's own interpolation is right there), a `d` that
  // is not finite, a `d` of exactly zero at either RL point (the vertex order
  // decided that state, and its configuration's limit is not built here), or
  // two `d`s of one sign. That last needs a state decided by `Shadows`' first
  // rung, and its one route is the boundary of `tol`: the gap test here reads
  // `Intersect`'s heights, while that rung read `Kernel11`'s `IntersectZ`
  // heights or `Kernel02`'s `zUnder` ones, so near `|gap| == tol` the two can
  // disagree about which side of `tol` the gap is.
  //
  // `CrossingSideAgainst` (`boolean_result.cpp`) READS THIS POINT. Before this
  // placement a both-tied crossing sat on an end and was answered by that
  // end's height. Now it is interior, and where the whole edge is inside
  // `tol` of the pierced plane the side test's input-height formula would read
  // the edge's extension, so that test reads the kernel's record of the edge
  // against the queried face, or else this point's own height, there.
  static void PlaceByTheMove(const vec3 xzyLR0[2], const vec3 xzyLR1[2],
                             const vec4 heightRL[2], double tol, vec3* v12) {
    for (const int k : {0, 1})
      if (!(std::abs(xzyLR1[k][1] - xzyLR0[k][1]) <= tol)) return;
    const double dL =
        (heightRL[0][2] - heightRL[0][0]) - (heightRL[0][3] - heightRL[0][1]);
    const double dR =
        (heightRL[1][2] - heightRL[1][0]) - (heightRL[1][3] - heightRL[1][1]);
    if (!std::isfinite(dL) || !std::isfinite(dR)) return;
    if (!((dL < 0 && dR > 0) || (dL > 0 && dR < 0))) return;
    const bool useL = std::abs(dL) < std::abs(dR);
    double lambda = (useL ? dL : dR) / (dL - dR);
    DEBUG_ASSERT(std::abs(lambda) <= 0.5, logicErr,
                 "a crossing placed by the move is based at its nearer end");
    lambda = useL ? la::clamp(lambda, 0.0, 1.0) : la::clamp(lambda, -1.0, 0.0);
    const vec3& near = xzyLR0[useL ? 0 : 1];
    vec3 at;
    for (const int c : {0, 1, 2}) {
      at[c] = lambda * (xzyLR0[1][c] - xzyLR0[0][c]) + near[c];
      DEBUG_ASSERT(at[c] >= std::min(xzyLR0[0][c], xzyLR0[1][c]) &&
                       at[c] <= std::max(xzyLR0[0][c], xzyLR0[1][c]),
                   logicErr,
                   "a crossing placed by the move lies inside its bracket");
    }
    *v12 = vec3(at[0], at[2], at[1]);
  }

  // AN EDGE EXACTLY IN THE FACE'S PLANE, before and after the move: the two
  // RL points carry no height gap, so upstream's `Intersect` reads its non-
  // finite lambda as 0 and, since `|dyL| < |dyR|` is false at two zeros,
  // returns the RIGHT one (`aR`, the second RL point found). In the vertex
  // order's configuration the edge pierces the plane where the weight of the
  // lowest-ranked vertex that enters vanishes: at the edge's OTHER end where
  // that vertex is an end of the edge, and where the edge crosses the face
  // edge OPPOSITE it where it is a corner. Returns which RL point that is, or
  // -1 to keep upstream's.
  int InPlaneCrossing(int a1, int b2, const FaceEdge edgeB[3],
                      const int sourceRL[2]) const {
    const Moved& mA = k02.mA;
    const Moved& mB = k02.mB;
    if (!mA.Keyed() && !mB.Keyed()) return -1;
    const int s = inA.halfedge_.Start(a1), e = inA.halfedge_.End(a1);
    vec3 c[3], mc[3];
    int corner[3];
    for (const int i : {0, 1, 2}) {
      corner[i] = inB.halfedge_.Start(3 * b2 + i);
      c[i] = inB.vertPos_[corner[i]];
      mc[i] = mB[corner[i]];
    }
    if (!SegmentInTrianglePlane(inA.vertPos_[s], inA.vertPos_[e], c[0], c[1],
                                c[2]) ||
        !SegmentInTrianglePlane(mA[s], mA[e], mc[0], mc[1], mc[2]))
      return -1;
    DEBUG_ASSERT(mA.Frame() == 2 && mB.Frame() == 2, logicErr,
                 "an edge meets a face in the identity chart");
    const double tol = TieTol(inA, inB);
    // A corner enters unless the edge lies on the line of the face edge
    // opposite it, where its weight is zero all along the edge.
    int lead = -1, leadRank = std::numeric_limits<int>::max(), opposite = -1;
    bool tied = false;
    const auto consider = [&](int v, int rank, int edgeIndex) {
      if (rank < leadRank) {
        lead = v;
        leadRank = rank;
        opposite = edgeIndex;
        tied = false;
      } else if (rank == leadRank) {
        tied = true;
      }
    };
    consider(s, mA.Rank(s), -1);
    consider(e, mA.Rank(e), -1);
    for (const int i : {0, 1, 2}) {
      int op = 0;
      while (edgeB[op].start == corner[i] || edgeB[op].end == corner[i]) ++op;
      const FaceEdge& f = edgeB[op];
      const vec3 fs = inB.vertPos_[f.start], fe = inB.vertPos_[f.end];
      if (LineSide(inA.vertPos_[s], mA[s], fs, mB[f.start], fe, mB[f.end],
                   tol) == 0 &&
          LineSide(inA.vertPos_[e], mA[e], fs, mB[f.start], fe, mB[f.end],
                   tol) == 0)
        continue;
      consider(corner[i], mB.Rank(corner[i]), op);
    }
    if (tied || lead < 0) return -1;
    const int want = opposite < 0 ? (lead == s ? e : s) : -1 - opposite;
    for (const int j : {0, 1})
      if (sourceRL[j] == want) return j;
    return -1;
  }
};

/**
 * Which (edge, face) pairs the broadphase offers are worth deciding.
 *
 * Upstream's two operands are two index spaces, so every pair the collider
 * returns names an edge of one mesh and a face of the other and all of them are
 * real candidates - `AllPairs` says so and compiles away.
 *
 * `DistinctSourcePairs` is the ONE-OPERAND policy. A self traversal offers an
 * edge against faces of its own mesh, including the two faces it bounds and
 * every face sharing an endpoint with it. Those are not crossings to decide:
 * the edge and the face meet in shared SOURCE geometry, one point of one mesh,
 * and there is nothing to perturb apart ([[tie-policy-is-contract-specific]]).
 * Suppressing them STRUCTURALLY, by index, is what keeps the tie policy out of
 * a decision it cannot make. `DistinctSourcePairs::Admit` is the implementation
 * of that suppression in the current predicate path.
 *
 * A POLICY IS AN OBJECT, NOT A STATIC, because one of them precomputes. The
 * recorder holds one and `Intersect12_` builds it from the mesh. `AllPairs` is
 * empty, so its constructor and its `Admit` both compile away - the boolean3
 * byte-identity gate is what proves that.
 */
struct AllPairs {
  explicit AllPairs(const Manifold::Impl&) {}
  bool Admit(const Manifold::Impl&, int, int) const { return true; }
};

/// THE COPLANAR CONTACT ADMISSION ARM (`COPLANAR-REPRESENT-DESIGN.md` 2.6).
///
/// WHY IT EXISTS. The shared-INDEX arm below rejects any (edge, face) pair
/// whose face shares a vertex index with the edge. A FLUSH CONTACT whose two
/// sheets share vertex indices - the slit ring's pinch - would lose every
/// candidate pair along it. (It was written for a shared-POSITION arm, which
/// two boxes glued face to face reached through all four wall corners:
/// MEASURED at `39c10a13`, 0 crossings on `cop.flip.out.{x,y,z,zm}`.
/// `cru-claude-landmove` deleted that arm; the per-part move separates two
/// parts' coincident vertices and the kernel decides them.)
///
/// WHAT IT DECIDES. The positive-AREA overlap of two coplanar triangles is NOT
/// exactly decidable in binary64 - this tree says so at its own
/// coincident-sheet detector (`boolean_result.cpp`, `HasCoplanarOverlap` "is
/// wrong in BOTH directions on valid inputs"). So the contact is recognised by
/// a WEAKER, EXACT, PAIRWISE predicate instead: the two faces are NOT SEPARATED
/// by the source edge's own line.
///
///   * the edge lies entirely in the pierced face's plane, and
///   * the edge's incident face that is COPLANAR with the pierced face is not
///     strictly on the other side of the edge's line from it, and
///   * that face points the OPPOSITE way from the pierced face (design 2.7 -
///     the facing scope; see the comment at the test itself).
///
/// It is weaker than positive-area overlap on purpose: it may admit a pair
/// whose in-plane clip turns out empty, which costs one kernel call that
/// returns nothing. It must never REJECT a real contact, and the three cases
/// below are the falsifiers for that direction.
///
///   * two glued cubes, identical diagonals (`cop.flip.out.z`) - the edge is a
///     wall edge of `f` collinear with a wall edge of `g`, both third vertices
///     on the SAME side. Not separated - ADMIT.
///   * two glued cubes, different diagonals (`cop.flip.out.x`, and the slit
///     ring) - the edge is a diagonal through `g`'s interior, so `g` has
///     corners on BOTH sides. Not separated - ADMIT.
///   * a fan across one shared EDGE - `f` spans one side of the edge and `g`
///     the other. Separated - REJECT, as the index arm always did.
///
/// THE EVIDENCE IS SIGN EVIDENCE ON THE INPUT'S OWN COORDINATES. One degree-3
/// orientation value per incident face (is it in the pierced face's plane) and
/// at most four degree-2 in-chart cross products (which side of the edge's
/// line), each compared against exact zero. No area, no tolerance, no
/// constructed point - the same class as `SegmentInTrianglePlane`. The chart is
/// the drop axis of the pierced face's SOURCE normal, which is
/// `GetAxisAlignedProjection`'s rule and introduces no rounding of its own: it
/// selects two of the three stored coordinates.
///
/// COMPONENT-BLIND BY CONSTRUCTION, and that is the property the design was
/// approved for. It reads two planes, one edge line and three corner positions.
/// A slit ring that touches ITSELF and two glued cubes that touch each other
/// reach this the same way and get the same answer.
struct CoplanarContactAdmission {
  /// Which of the two faces bounding halfedge `h` is on the other side; the
  /// third corner of `h`'s own face is the corner that is neither of its ends.
  static int ThirdVert(const Manifold::Impl& in, int h) {
    return in.halfedge_.Start(3 * (h / 3) + Next3(Next3(h % 3)));
  }

  /// The signed area of the in-chart triangle `(0, d, r)`, whose SIGN says
  /// which side of the edge's line the point `s + r` is on. Zero means ON the
  /// line, which is neither side.
  static double SideOfEdge(const vec3& d, const vec3& r, int u, int v) {
    return d[u] * r[v] - d[v] * r[u];
  }

  /// A face's own unnormalized normal, from its SOURCE coordinates in its
  /// stored winding. Not `faceNormal_`, which is normalized and rounded - the
  /// facing scope below only needs this vector's SIGN against another one, and
  /// for two exactly coplanar faces that dot is `+/-|n_f||n_g|`, nowhere near
  /// zero.
  static vec3 FaceCross(const Manifold::Impl& in, int face) {
    const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * face)];
    const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * face + 1)];
    const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * face + 2)];
    return la::cross(p1 - p0, p2 - p0);
  }

  /// WHICH of `a1`'s two incident faces is in contact with `b2` - bit 0 for
  /// the face on `a1`'s side, bit 1 for the face on its pair's.
  ///
  /// IT IS A MASK RATHER THAN A BOOLEAN BECAUSE THE FUSE NEEDS THE FACE, not
  /// the pair. `Admit` below only asks whether EITHER incident face is in
  /// contact, which is what it needs; `CoplanarContactFace` at the bottom of
  /// this file asks about ONE of them, because a record's coplanar partner is
  /// a FACE and the wrong one of the two is a face that merely touches `b2`
  /// along the edge. MEASURED on the slit ring: the vertical edge at the slit
  /// tip is shared by a slit wall and by the HOLE's wall, both exactly in the
  /// contact plane, and the hole's wall is on the far side of that edge - so
  /// reading "this edge has a coplanar anti-parallel face" as "this FACE is in
  /// contact" made the ring's own hole wall a partner of its slit wall.
  static int ContactMask(
      const Manifold::Impl& in, int a1, int b2, const vec3& sPos,
      const vec3& ePos, const vec3 cPos[3],
      CoplanarContactFacing facing = CoplanarContactFacing::kAntiParallel) {
    if (!SegmentInTrianglePlane(sPos, ePos, cPos[0], cPos[1], cPos[2]))
      return 0;
    const vec3 n = la::cross(cPos[1] - cPos[0], cPos[2] - cPos[0]);
    const int drop = GetAxisAlignedDropAxis(n);
    if (n[drop] == 0.0) return 0;
    const int u = Next3(drop);
    const int v = Next3(u);
    const vec3 d = ePos - sPos;
    // WHICH SIDES `b2` OCCUPIES, once. A corner ON the line is on neither side
    // and is evidence for neither answer.
    bool gPlus = false, gMinus = false;
    for (const int i : {0, 1, 2}) {
      const double side = SideOfEdge(d, cPos[i] - sPos, u, v);
      if (side > 0.0) gPlus = true;
      if (side < 0.0) gMinus = true;
    }
    if (!gPlus && !gMinus) return 0;  // `b2` collapses onto the edge's line
    int mask = 0;
    int bit = 1;
    for (const int h : {a1, in.halfedge_.Pair(a1)}) {
      const int mine = bit;
      bit <<= 1;
      const vec3& w = in.vertPos_[ThirdVert(in, h)];
      // `PointInTrianglePlane` rather than the bare dot, because `w` can BE a
      // corner of `b2` - a flush joint where the two parts share a vertex is
      // the ordinary case here - and at `cPos[1]` or `cPos[2]` the bare dot
      // reads a wrong nonzero. Measured over the whole ledger: 29,782 such
      // shares at this site, 2,408 of them nonzero, and because this is a bare
      // `continue` all 2,408 changed the answer.
      if (!PointInTrianglePlane(w, n, cPos[0], cPos[1], cPos[2])) continue;
      const double facingDot = la::dot(FaceCross(in, h / 3), n);
      if (facing == CoplanarContactFacing::kAntiParallel ? facingDot >= 0.0
                                                         : facingDot <= 0.0)
        continue;
      const double side = SideOfEdge(d, w - sPos, u, v);
      // NOT SEPARATED when this face is on a side `b2` also occupies - or on
      // the line itself, where there is no side to be opposite to. Two coplanar
      // incident faces is a dihedral folded flat onto `b2`'s plane, and it is a
      // contact when EITHER of them fails to be separated.
      if (side == 0.0 || (side > 0.0 ? gPlus : gMinus)) mask |= mine;
    }
    // With NEITHER incident face coplanar and anti-parallel there is no contact
    // this slice represents, and with every such face strictly on the far side
    // the two really are separated. Both keep today's rejection.
    return mask;
  }

  static bool NotSeparated(
      const Manifold::Impl& in, int a1, int b2, const vec3& sPos,
      const vec3& ePos, const vec3 cPos[3],
      CoplanarContactFacing facing = CoplanarContactFacing::kAntiParallel) {
    return ContactMask(in, a1, b2, sPos, ePos, cPos, facing) != 0;
  }

  /// THE FACING BRANCH ABOVE, ASKED FIRST AND FROM A TABLE - a necessary
  /// condition for `ContactMask` to return anything at all.
  ///
  /// A mask bit is set only for an incident face `h / 3` whose source normal
  /// OPPOSES `b2`'s: `la::dot(FaceCross(in, h / 3), n) >= 0.0` is a `continue`
  /// up there, and `n` is `FaceCross(in, b2)` written out. So when NEITHER of
  /// `a1`'s two incident faces opposes `b2`, the mask is 0, `NotSeparated` is
  /// false, and a shared endpoint rejects unconditionally - the answer the
  /// index arm gave before 2026-08-12, reached without touching a coordinate.
  ///
  /// IT IS THE SAME COMPARISON, NOT A CHEAPER PROXY. `faceCross[f]` is
  /// `FaceCross(in, f)` evaluated once per face instead of once per candidate
  /// pair; both sides of the dot are bit-identical to what `ContactMask` would
  /// form, so the two agree by construction rather than by tolerance. A
  /// NORMALIZED normal would NOT do: `faceNormal_` is rounded (upstream's
  /// `SetFaceAndVertNormals` normalizes each face's cross product; the
  /// coplanar flood fill that used to overwrite it went with
  /// `SetNormalsAndCoplanar`, #1790).
  ///
  /// WHY IT PAYS. On a closed mesh nearly every broadphase nomination shares a
  /// vertex - measured 99.3% of 193,332 on a 12,800-face sphere and 99.75% at
  /// 100,352 faces, with NONE of them a real contact - so without this the
  /// whole nomination set pays a cross product and a dot to prove an edge is
  /// not in a face's plane. Measured there, Release, best of 13:
  /// 0.0212 s before the index arm was scoped, 0.0252 s after, 0.0225 s with
  /// this.
  static bool OpposesEitherIncidentFace(VecView<const vec3> faceCross,
                                        const Manifold::Impl& in, int a1,
                                        int b2) {
    const vec3& n = faceCross[b2];
    return la::dot(faceCross[a1 / 3], n) < 0.0 ||
           la::dot(faceCross[in.halfedge_.Pair(a1) / 3], n) < 0.0;
  }
};

struct DistinctSourcePairs {
  /// `a1` is a halfedge index and `b2` a face index of the same mesh. Reject
  /// when they share a source vertex BY INDEX: the face's own three halfedges
  /// (which share two) and every face in the same fan. That is upstream's own
  /// shape for a fan.
  ///
  /// TWO VERTICES AT ONE POSITION WITH TWO INDICES ARE NOT REJECTED. A
  /// position arm did reject them (two shells of one mesh meeting at a shared
  /// vertex or edge), on the ground that `Kernel12`'s tie policy would perturb
  /// one point into two. Under the per-part move (`Moved::Self`) the two
  /// vertices belong to two parts that the move separates, so the kernel
  /// decides the pair as it decides any tie between two operands.
  /// `cru-claude-landmove` deleted the arm.
  ///
  /// DECLARED GAP. An edge that shares a vertex index with a face and ALSO
  /// pierces its interior somewhere else is rejected here and its crossing is
  /// lost. The index arm has always had that gap.
  ///
  /// A FACE CORNER LYING IN THE EDGE'S INTERIOR IS NOT REJECTED. An arm that
  /// rejected an exactly collinear corner strictly inside the source edge
  /// (`cru-notch-twin`, 2026-08-09, later scoped by a winding-jump separator
  /// and a flat-seam conjunct) is deleted (`cru-claude-kernelonly`, link L1):
  /// it decided the pair from input coordinates before the kernel could, and
  /// under the per-part move `Kernel12` decides whether the moved edge pierces
  /// the moved face there, as upstream filters no geometric tie before its
  /// kernels.
  ///
  /// AND THE INDEX ARM IS SCOPED BY THE COPLANAR CONTACT
  /// (`COPLANAR-REPRESENT-DESIGN.md` sections 2.6 and 3.4). A flush contact
  /// whose two sheets share a vertex index (the pinch: a block with a dead-end
  /// slit, whose two anti-parallel walls meet along the tip edge) would
  /// otherwise lose every candidate pair along the contact.
  /// `CoplanarContactAdmission` above carries the scope and the cases it is
  /// graded on.
  ///
  /// The scope is what keeps a fan a fan: a face's own three halfedges and
  /// every face sharing a vertex with the edge are still rejected unless the
  /// edge lies IN that face's plane AND an incident face is coplanar with it,
  /// ANTI-PARALLEL to it, and not separated from it by the edge's own line.
  /// A face and its own halfedge are parallel, not anti-parallel, so the
  /// facing branch of `ContactMask` rejects them without reaching a side test.
  ///
  /// AND THAT LAST SENTENCE IS ASKED FIRST, FROM `faceCross`, BECAUSE THE SCOPE
  /// IS ON THE WHOLE NOMINATION SET. Every pair sharing a vertex used to reject
  /// on an int compare and now needs the coplanar-contact question answered;
  /// on a closed mesh that is not a tail but the population (99.3% of the
  /// nominations on a clean sphere), and answering it with geometry cost +18%
  /// of the operator's whole runtime there. `OpposesEitherIncidentFace` is the
  /// same facing comparison read from a per-face table, and it settles every
  /// one of those pairs without a coordinate. The scope is unchanged: what
  /// follows the guard is exactly what ran before it. MEASURED with a build
  /// that computes both answers per nomination: 0 disagreements in 9,459,164
  /// over `b3_remove_overlaps3_test` and 0 in 4,949,584 over all seven
  /// committed pose families; with the condition deliberately broken the same
  /// probe reports 24,036 and 4,304, so it can disagree.

  /// One entry per face of the mesh `Admit` reads, so `faceCross[b2]` and
  /// `in.halfedge_.Start(3 * b2 + i)` name the same mesh. This policy is
  /// ONE-OPERAND (`SelfIntersect12` is its only instantiation and passes one
  /// mesh twice), which is what makes that true; a two-operand instantiation
  /// would already be reading the wrong mesh's halfedges here, and would now
  /// also index this out of range, which `VecView::operator[]` catches under
  /// `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT`.
  Vec<vec3> faceCross;

  explicit DistinctSourcePairs(const Manifold::Impl& in)
      : faceCross(in.NumTri()) {
    for (size_t f = 0; f < faceCross.size(); ++f)
      faceCross[f] =
          CoplanarContactAdmission::FaceCross(in, static_cast<int>(f));
  }

  bool Admit(const Manifold::Impl& in, int a1, int b2) const {
    const int s = in.halfedge_.Start(a1);
    const int e = in.halfedge_.End(a1);
    const vec3 sPos = in.vertPos_[s];
    const vec3 ePos = in.vertPos_[e];
    const bool mayContact = CoplanarContactAdmission::OpposesEitherIncidentFace(
        faceCross, in, a1, b2);
    vec3 cPos[3];
    bool sharedEnd = false;
    for (const int i : {0, 1, 2}) {
      const int v = in.halfedge_.Start(3 * b2 + i);
      cPos[i] = in.vertPos_[v];
      if (v == s || v == e) {
        if (!mayContact) return false;
        sharedEnd = true;
      }
    }
    if (sharedEnd &&
        !CoplanarContactAdmission::NotSeparated(in, a1, b2, sPos, ePos, cPos))
      return false;
    return true;
  }
};

// Whether a plane separates edge a1 from face b2 by well over the tolerance, so
// that Kernel12 would find no intersection. Most pairs of an edge and a face
// whose boxes overlap are apart. Tries the plane of the face, then those
// parallel to both the edge and a side of the face.
inline bool Apart(const Manifold::Impl& inA, const Manifold::Impl& inB, int a1,
                  int b2) {
  const vec3 a = inA.vertPos_[inA.halfedge_.Start(a1)];
  const vec3 edge = inA.vertPos_[inA.halfedge_.End(a1)] - a;
  const vec3 b[3] = {inB.vertPos_[inB.halfedge_.Start(3 * b2)],
                     inB.vertPos_[inB.halfedge_.Start(3 * b2 + 1)],
                     inB.vertPos_[inB.halfedge_.Start(3 * b2 + 2)]};
  const vec3 side[3] = {b[1] - b[0], b[2] - b[1], b[0] - b[2]};
  const double tol = 4 * TieTol(inA, inB);
  // Bounds the rounding error of the products below: the normal of an edge and
  // a side that are parallel is nothing but that error.
  const double sizeSquared = la::dot(edge, edge) + la::dot(side[0], side[0]) +
                             la::dot(side[1], side[1]);
  const double error = 1e-14 * sizeSquared * std::sqrt(sizeSquared);
  // Along n, one of the two spans zero to d and the other d0 to d1.
  const auto separates = [tol, error](vec3 n, double d, double d0, double d1) {
    const double gap = std::max(std::min(d0, d1) - std::max(d, 0.0),
                                std::min(d, 0.0) - std::max(d0, d1)) -
                       error;
    return gap > 0 && gap * gap > tol * tol * la::dot(n, n);
  };
  const vec3 n = la::cross(side[0], side[1]);
  const double d = la::dot(n, a - b[0]);
  if (separates(n, 0, d, d + la::dot(n, edge))) return true;
  for (const int i : {0, 1, 2}) {
    const vec3 m = la::cross(edge, side[i]);
    const double e = la::dot(m, a - b[i]);
    if (separates(m, -la::dot(m, side[Prev3(i)]), e, e)) return true;
  }
  return false;
}

template <bool expandP, bool forward, class Pairs = AllPairs>
struct Kernel12Recorder {
  using Local = Intersections;
  Kernel12<expandP, forward>& k12;
  Pairs pairs;
  // The one-operand traversal is the one whose kernels carry the vertex order;
  // only it records which rows the order left a decision dead in.
  static constexpr bool kSelf = !std::is_same_v<Pairs, AllPairs>;

#if MANIFOLD_PAR == 1
  tbb::combinable<Intersections> store;
  Local& local() { return store.local(); }
#else
  Intersections localStore;
  Local& local() { return localStore; }
#endif

  void record(int queryIdx, int leafIdx, Local& tmp) {
    if (!pairs.Admit(k12.inA, forward ? queryIdx : leafIdx,
                     forward ? leafIdx : queryIdx))
      return;
    if (Apart(k12.inA, k12.inB, queryIdx, leafIdx)) return;
    int dead = 0;
    const auto [x12, v12] = k12(queryIdx, leafIdx, kSelf ? &dead : nullptr);
    if (std::isfinite(v12[0])) {
      if (forward)
        tmp.p1q2.push_back({queryIdx, leafIdx});
      else
        tmp.p1q2.push_back({leafIdx, queryIdx});
      tmp.x12.push_back(x12);
      tmp.v12.push_back(v12);
      if constexpr (kSelf) tmp.abstained.push_back(dead != 0 ? 1 : 0);
    }
  }

  Intersections get() {
#if MANIFOLD_PAR == 1
    Intersections result;
    std::vector<Intersections> tmps;
    store.combine_each(
        [&](Intersections& data) { tmps.emplace_back(std::move(data)); });
    std::vector<size_t> sizes;
    size_t total_size = 0;
    for (const auto& tmp : tmps) {
      sizes.push_back(total_size);
      total_size += tmp.x12.size();
    }
    result.p1q2.resize(total_size);
    result.x12.resize(total_size);
    result.v12.resize(total_size);
    if constexpr (kSelf) result.abstained.resize(total_size);
    for_each_n(ExecutionPolicy::Seq, countAt(0), tmps.size(), [&](size_t i) {
      std::copy(tmps[i].p1q2.begin(), tmps[i].p1q2.end(),
                result.p1q2.begin() + sizes[i]);
      std::copy(tmps[i].x12.begin(), tmps[i].x12.end(),
                result.x12.begin() + sizes[i]);
      std::copy(tmps[i].v12.begin(), tmps[i].v12.end(),
                result.v12.begin() + sizes[i]);
      if constexpr (kSelf)
        std::copy(tmps[i].abstained.begin(), tmps[i].abstained.end(),
                  result.abstained.begin() + sizes[i]);
    });
    return result;
#else
    return localStore;
#endif
  }
};

template <bool expandP, bool forward, class Pairs = AllPairs>
Intersections Intersect12_(const Manifold::Impl& inP, const Manifold::Impl& inQ,
                           const Moved& mP, const Moved& mQ,
                           ExecutionContext::Impl* ctx) {
  ZoneScoped;
  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  // a: 1 (edge), b: 2 (face)
  const Manifold::Impl& a = forward ? inP : inQ;
  const Manifold::Impl& b = forward ? inQ : inP;

  Kernel02<expandP, forward> k02{a, b, forward ? mP : mQ, forward ? mQ : mP};
  Kernel11<expandP> k11{inP, inQ, mP, mQ};

  Kernel12<expandP, forward> k12{a, b, k02, k11};
  // The policy is built from `a`, the mesh its `Admit` reads. `AllPairs` is
  // empty, so this is nothing at all for the two-operand boolean.
  Kernel12Recorder<expandP, forward, Pairs> recorder{k12, Pairs(a), {}};
  const double tol = TieTol(inP, inQ);
  // Ties shift comparisons by up to tol, so a pair can interact a little
  // beyond tol once rounding is counted. Twice tol strictly contains that.
  auto f = [&a, tol](int i) {
    const int start = a.halfedge_.Start(i);
    const int end = a.halfedge_.End(i);
    return start < end
               ? Box(la::min(a.vertPos_[start], a.vertPos_[end]) - 2 * tol,
                     la::max(a.vertPos_[start], a.vertPos_[end]) + 2 * tol)
               : Box();
  };
  b.collider_.Collisions<false>(recorder, f, a.halfedge_.size(), true, ctx);
  if (IsCancelled(ctx)) return Intersections{};

  Intersections result = recorder.get();
  auto& p1q2 = result.p1q2;
  // sort p1q2 according to edges
  Vec<size_t> i12(p1q2.size());
  sequence(i12.begin(), i12.end());

  int index = forward ? 0 : 1;
  stable_sort(i12.begin(), i12.end(), [&](auto a, auto b) {
    return p1q2[a][index] < p1q2[b][index] ||
           (p1q2[a][index] == p1q2[b][index] &&
            p1q2[a][1 - index] < p1q2[b][1 - index]);
  });
  Permute(p1q2, i12);
  Permute(result.x12, i12);
  Permute(result.v12, i12);
  if (!result.abstained.empty()) Permute(result.abstained, i12);
  return result;
};

template <bool forward>
Intersections Intersect12(const Manifold::Impl& inP, const Manifold::Impl& inQ,
                          const Moved& mP, const Moved& mQ, bool expandP,
                          ExecutionContext::Impl* ctx) {
  if (expandP)
    return Intersect12_<true, forward>(inP, inQ, mP, mQ, ctx);
  else
    return Intersect12_<false, forward>(inP, inQ, mP, mQ, ctx);
}

template <bool expandP, bool forward>
Vec<int> Winding03_(const Manifold::Impl& inP, const Manifold::Impl& inQ,
                    const Moved& mP, const Moved& mQ,
                    const VecView<std::array<int, 2>> p1q2,
                    ExecutionContext::Impl* ctx) {
  ZoneScoped;
  // a: 0 (vert), b: 2 (face)
  const Manifold::Impl& a = forward ? inP : inQ;
  const Manifold::Impl& b = forward ? inQ : inP;
  Vec<int> brokenHalfedges;
  int index = forward ? 0 : 1;

  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  DisjointSets uA(a.vertPos_.size());
  for_each(autoPolicy(a.halfedge_.size()), countAt(0),
           countAt(static_cast<int>(a.halfedge_.size())), ctx, [&](int edge) {
             const int start = a.halfedge_.Start(edge);
             const int end = a.halfedge_.End(edge);
             if (start >= end) return;
             // check if the edge is broken
             auto it = std::lower_bound(
                 p1q2.begin(), p1q2.end(), edge,
                 [index](const std::array<int, 2>& collisionPair, int e) {
                   return collisionPair[index] < e;
                 });
             if (it == p1q2.end() || (*it)[index] != edge) uA.unite(start, end);
           });
  if (IsCancelled(ctx)) return Vec<int>{};

  // find components, the hope is the number of components should be small
  std::unordered_set<size_t> components;
#if (MANIFOLD_PAR == 1)
  if (a.vertPos_.size() > 1e5) {
    tbb::combinable<std::unordered_set<size_t>> componentsShared;
    for_each(autoPolicy(a.vertPos_.size()), countAt(0_uz),
             countAt(a.vertPos_.size()), ctx,
             [&](size_t v) { componentsShared.local().insert(uA.find(v)); });
    componentsShared.combine_each([&](const std::unordered_set<size_t>& data) {
      components.insert(data.begin(), data.end());
    });
  } else
#endif
  {
    for (size_t v = 0; v < a.vertPos_.size(); v++)
      components.insert(uA.find(v));
  }
  if (IsCancelled(ctx)) return Vec<int>{};
  Vec<int> verts;
  verts.reserve(components.size());
  for (size_t c : components) verts.push_back(static_cast<int>(c));

  Vec<int> w03(a.NumVert(), 0);
  Kernel02<expandP, forward> k02{a, b, forward ? mP : mQ, forward ? mQ : mP};
  auto recorderf = [&](int i, int b) {
    const auto [s02, z02] = k02(verts[i], b);
    // note that i is distinct on each thread, and verts contains unique
    // elements, so this does not require atomics
    if (std::isfinite(z02)) w03[verts[i]] += s02 * (forward ? 1 : -1);
  };
  auto recorder = MakeSimpleRecorder(recorderf);
  const double tol = TieTol(inP, inQ);
  auto f = [&](int i) {
    return VerticalQueryBox(a.vertPos_[verts[i]], 2 * tol);
  };
  b.collider_.Collisions<false>(recorder, f, verts.size(), true, ctx);
  if (IsCancelled(ctx)) return Vec<int>{};
  // flood fill
  for_each(autoPolicy(w03.size()), countAt(0_uz), countAt(w03.size()), ctx,
           [&](size_t i) {
             size_t root = uA.find(i);
             if (root == i) return;
             w03[i] = w03[root];
           });
  if (IsCancelled(ctx)) return Vec<int>{};
  return w03;
}

template <bool forward>
Vec<int> Winding03(const Manifold::Impl& inP, const Manifold::Impl& inQ,
                   const Moved& mP, const Moved& mQ,
                   const VecView<std::array<int, 2>> p1q2, bool expandP,
                   ExecutionContext::Impl* ctx) {
  if (expandP)
    return Winding03_<true, forward>(inP, inQ, mP, mQ, p1q2, ctx);
  else
    return Winding03_<false, forward>(inP, inQ, mP, mQ, p1q2, ctx);
}
}  // namespace

namespace manifold {
Boolean3::Boolean3(const Manifold::Impl& inP, const Manifold::Impl& inQ,
                   OpType op, ExecutionContext::Impl* ctx)
    : inP_(inP), inQ_(inQ), expandP_(op == OpType::Add), ctx_(ctx) {
  ZoneScoped;
  // Symbolic perturbation:
  // Union -> expand inP, expand inQ
  // Difference, Intersection -> contract inP, expand inQ
  // Technically Intersection should contract inQ, but doing it this way makes
  // Split faster and any suboptimal cases seem pretty rare.

  constexpr size_t INT_MAX_SZ =
      static_cast<size_t>(std::numeric_limits<int>::max());

  const double tol = TieTol(inP, inQ);
  if (inP.IsEmpty() || inQ.IsEmpty() ||
      !Box(inP.bBox_.min - 2 * tol, inP.bBox_.max + 2 * tol)
           .DoesOverlap(inQ.bBox_)) {
    PRINT("No overlap, early out");
    w03_.resize(inP.NumVert(), 0);
    w30_.resize(inQ.NumVert(), 0);
    return;
  }

  // Phase-boundary fast-path: skip launching the next phase if cancel fired
  // between phases. The per-phase invariant is enforced inside the called
  // functions (Intersect12_, Winding03_).
#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  Timer intersections;
  intersections.Start();
  Timer intersect12P, intersect12Q, winding03P, winding03Q;
  intersect12P.Start();
#endif

  // the moved verts that decide ties
  const Moved mP = Moved::P(inP, tol, expandP_);
  const Moved mQ = Moved::Q(inQ, tol);

  // Level 3
  // Build up the intersection of the edges and triangles, keeping only those
  // that intersect, and record the direction the edge is passing through the
  // triangle.
  if (IsCancelled(ctx_)) return;
  xv12_ = Intersect12<true>(inP, inQ, mP, mQ, expandP_, ctx_);
#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  intersect12P.Stop();
  intersect12Q.Start();
#endif
  if (IsCancelled(ctx_)) return;
  xv21_ = Intersect12<false>(inP, inQ, mP, mQ, expandP_, ctx_);
#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  intersect12Q.Stop();
#endif

  if (xv12_.x12.size() > INT_MAX_SZ || xv21_.x12.size() > INT_MAX_SZ) {
    valid = false;
    return;
  }

  // Compute winding numbers of all vertices using flood fill
  // Vertices on the same connected component have the same winding number
#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  winding03P.Start();
#endif
  if (IsCancelled(ctx_)) return;
  w03_ = Winding03<true>(inP, inQ, mP, mQ, xv12_.p1q2, expandP_, ctx_);
#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  winding03P.Stop();
  winding03Q.Start();
#endif
  if (IsCancelled(ctx_)) return;
  w30_ = Winding03<false>(inP, inQ, mP, mQ, xv21_.p1q2, expandP_, ctx_);
  // No trailing check: Winding03_ already returns empty on cancel and
  // Boolean3::Result re-checks on entry.

#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  winding03Q.Stop();
  intersections.Stop();

  if (ManifoldParams().verbose >= 2) {
    intersect12P.Print("  Intersect12 P->Q");
    intersect12Q.Print("  Intersect12 Q->P");
    winding03P.Print("  Winding03 P");
    winding03Q.Print("  Winding03 Q");
    intersections.Print("Intersections (total)");
  }
#endif
}

Vec<int> Manifold::Impl::PointWinding(VecView<const vec3> points) const {
  ZoneScoped;
  Vec<int> winding(points.size(), 0);
  if (points.empty() || IsEmpty()) return winding;

  // Points outside the bounding box have winding 0 for any closed manifold.
  const Box tolBox(bBox_.min - epsilon_, bBox_.max + epsilon_);
  Vec<int> query2input;
  query2input.reserve(points.size());
  for (size_t i = 0; i < points.size(); ++i)
    if (tolBox.Contains(points[i])) query2input.push_back(static_cast<int>(i));
  if (query2input.empty()) return winding;

  // Build a minimal Impl for the query points. Kernel02 reads only vertPos_
  // from inA; Moved::Still does not need query normals.
  Impl pointImpl;
  pointImpl.epsilon_ = epsilon_;  // same tie tolerance as the booleans
  pointImpl.vertPos_.resize(query2input.size());
  for (size_t i = 0; i < query2input.size(); ++i)
    pointImpl.vertPos_[i] = points[query2input[i]];

  // expandP=false: Moved::Still leaves the query side unperturbed.
  // forward=true: project along +Z to count signed face crossings above each
  // point. The query includes the tolerance band below the point, where the
  // symbolic perturbation can still decide a crossing.
  const double tol = epsilon_;
  const Moved still = Moved::Still(pointImpl);
  const Moved moved = Moved::Queried(*this, tol);
  Kernel02<false, true> k02{pointImpl, *this, still, moved};
  auto recorderf = [&](int localIdx, int tri) {
    const auto [s02, z02] = k02(localIdx, tri);
    if (std::isfinite(z02)) winding[query2input[localIdx]] += s02;
  };
  auto recorder = MakeSimpleRecorder(recorderf);
  auto f = [&](int i) {
    const vec3 point = pointImpl.vertPos_[i];
    Box query = VerticalQueryBox(point, epsilon_);
    // Twice the tolerance keeps the whole vertex fan when rounding moves
    // a contributing face just beyond the exact tolerance-band boundary.
    query.min.z = std::nextafter(point.z - 2 * epsilon_,
                                 -std::numeric_limits<double>::infinity());
    return query;
  };
  // Each queryIdx is processed by at most one thread (for_each_n), so the
  // per-queryIdx accumulation into winding[] is race-free without atomics.
  collider_.Collisions<false>(recorder, f, static_cast<int>(query2input.size()),
                              true);
  return winding;
}

namespace {

/// ONE POINT PER FACE, STRICTLY INSIDE THE MATERIAL THAT FACE BOUNDS - the
/// sample set `LosesInputMaterial` asks the output about. See boolean3.h for
/// why the question exists at all.
///
/// THE POINT MAY NOT BE ON EITHER SURFACE, AND THAT IS THE WHOLE CONSTRUCTION.
/// The obvious sample - the face's own centroid - is ON the input's boundary,
/// and a winding query there is the ill-posed question `LabelSides` below
/// exists to stop asking. Worse, it is ill-posed in a way that would FIRE
/// FALSELY: the emitted surface retriangulates that face, so the interpolated
/// height its fragment reports at the centroid and the one the source face
/// reports differ by rounding, and the centroid's own z sits within an ulp of
/// both. The two meshes would then disagree about which side of one plane one
/// point is on, on an ordinary rotated cube, with nothing wrong at all.
///
/// So the sample is taken where the answer is not a rounding decision:
///
///   1. THE LINE. The +Z line through the face's centroid in xy. Faces whose xy
///      projection is degenerate are skipped - their centroid is exactly on the
///      mesh's own silhouette by construction, where the shadow ties decide the
///      crossing list.
///   2. THE PROFILE. Every crossing of that line with this mesh, from
///      `Kernel02` - the same evidence `PointWinding` above sums, read as a
///      list instead of a total. The query point's z is `-inf`, which is below
///      every face and therefore ties with none, so each crossing keeps the
///      sign the shadow cascade gave it. A line whose signs do not sum to ZERO
///      is inconsistent - a closed surface crosses any line as often each way -
///      and is DROPPED rather than sampled, which is what keeps a silhouette
///      tie from inventing material.
///   3. THE INTERVAL. Crossing this face downwards changes the winding by the
///      face's own sign, so the material it bounds is the interval immediately
///      BELOW it when that sign is positive and immediately ABOVE it when it is
///      negative. Coincident sheets make zero-length intervals; the walk steps
///      over them to the first strictly different height.
///   4. THE POINT. The interval's MIDPOINT, and only when the winding there is
///      at least 1 AND the midpoint is MORE THAN `tolerance` from the PLANE OF
///      EACH BOUNDING FACE, measured PERPENDICULAR to that plane. At
///      `tolerance == 0` that is the strict betweenness this step has always
///      tested, except on a face exactly parallel to the ray, where it now
///      drops rather than sampling from a height that is not a crossing.
///      Both heights are ROUNDED, so this test is not an outward certificate -
///      see the step 4 paragraph below and boolean3.h.
///
/// A face whose material side reads a winding below 1 contributes NO sample and
/// says nothing. That is what makes a lone inward shell - a cavity wall with
/// no solid around it - silent here rather than a false positive: the winding
/// on both sides of it is 0 or -1.
///
/// `tolerance` IS THE DEPTH A SAMPLE HAS TO REACH BEFORE IT IS TAKEN AT ALL,
/// and the caller owns it - see boolean3.h for what a caller is supposed to
/// pass and, since 2026-08-10, for what it does NOT certify. Here it is one
/// line, step 4's. A negative value reads as zero.
///
/// WHAT STEP 4 DOES **NOT** ESTABLISH, corrected 2026-08-10 because the
/// paragraph that stood here claimed more than the arithmetic supports and a
/// review graded it (`cru-anchor-exact-gate` section 1). It used to say half an
/// interval is a MACROSCOPIC distance from every crossing in BOTH meshes, and
/// that the output's crossings sit at the input's own crossing heights and
/// nowhere else. Neither is established:
///
///   * The only guarantee is the STRICT betweenness the code tests. On an
///     interval a few ulps wide the sample is one or two ulps from both
///     crossings. `ANarrowMaterialIntervalIsNotAFalsePositive` exercises that
///     boundary at 2, 4, 8 and 32 ulps; nothing did before.
///   * The emitted faces are fragments of source faces so they lie in the same
///     PLANES, but `Kernel02` interpolates each height over the FRAGMENT's own
///     vertices. Equal planes do not give equal binary64 heights, and no bound
///     on the difference is offered here.
///   * AND THE HALF-INTERVAL IS NOT AN OUTWARD BOUND ON THE SAMPLE'S DISTANCE
///     TO THE INPUT'S BOUNDARY (added 2026-08-10; `cru-material-regate` broke
///     the claim that it was). `hit[lo].z` and `hit[hi].z` are `Kernel02`'s
///     ordinary binary64 interpolations, so each carries up to half an ulp of
///     its own magnitude, and a narrow interval inherits that as a large
///     RELATIVE error - about 1e-5 on the prism the report measures. Both
///     computed halves can therefore come out BELOW the true distances, and a
///     caller passing a positive `tolerance` can silently drop a sample that is
///     genuinely deeper than the number it passed. The exact instance, with its
///     hex crossings and its exact-rational distances, is quoted at
///     `LosesInputMaterial` in boolean3.h.
///
/// AND THE CHECK HAS A CONSTRUCTED FALSE POSITIVE, so "no correct answer can
/// trip this" is DISPROVED and not merely unproved. A unit cube and the same
/// cube with its two `z` quad diagonals flipped enclose the same solid; the
/// centroid of a `z`-face triangle of the first has xy exactly `(1/3, 1/3)`,
/// which lies exactly on the second's new diagonal, and the winding query there
/// answers 0. The cause WAS `Shadow01`'s second tie under the retired exact
/// cascade, `Shadows(a0.y, yz01[0], -dir)` with `dir` the sum of the two
/// adjacent faces' normals' Y: both faces sharing that diagonal are halves of
/// one HORIZONTAL face, so `dir` was exactly 0, `Shadows(p, p, 0)` answered
/// false for BOTH of them, and the face contributed nothing at all. Since
/// 2026-10-21 that tie is upstream's moved comparison and this paragraph has
/// NOT been re-measured.
/// `TheMaterialCheckFiresFalselyUnderAProjectedCoplanarEdge` pins it as the
/// wrong answer so a fix has a red to turn.
///
/// SO READ THIS PREDICATE AS A DIAGNOSTIC, NOT A PROOF, IN BOTH DIRECTIONS:
/// `false` is not a proof of containment - the faces it does not sample and,
/// at a positive `tolerance`, the deeper-than-tolerance sample it can round
/// away - and `true` is not a proof of loss.
/// That is one of the two reasons it has no caller inside the operator. It is
/// still worth having - it found two real wrong solids.
///
/// AND A COMMITTED POSE HAS NOW REACHED A FALSE POSITIVE, so the sentence that
/// used to sit here - "no committed pose reaches the false positive, all seven
/// families being green in both configurations" - was wrong on both halves and
/// is deleted rather than softened. There are EIGHT ledger blocks, not seven,
/// since the `sample` family landed; and TWO of its poses, `sponge1.sphere` and
/// `sponge2.sphere`, were demoted by this predicate alone while publishing
/// their truth to the last bit. That was the PERPENDICULAR-vs-VERTICAL depth
/// defect, fixed at step 4 (`PerpFraction`, `cru-material-gap` /
/// `cru-perp-depth-land`), and it is a different mechanism from the
/// projected-coplanar-edge false positive described above - which no committed
/// pose is known to reach. "Known to reach" is the honest form: the sample
/// family is the first population anyone ran that reached ANY of them, so the
/// absence of a witness for the other one is not evidence of its absence.
///
/// AND IT ONLY LOOKS ONE WAY. Every sample comes from an INPUT face, so this
/// answers "was material lost" and never "was material gained". Filling a
/// cavity gains material and is invisible here; see
/// `ACavityWhoseVerticesTouchTheWallsIsFilled`.
///
/// THE GAIN QUESTION IS ASKED BY THE CALLER, NOT BY A SECOND SAMPLER. Swapping
/// the arguments - `LosesInputMaterial(out, in)` - asks it and CANNOT BE USED:
/// it fires on eighteen of the 150 committed random cylinders whose answers the
/// ledger records as passing, because its query mesh is the operator's
/// SELF-OVERLAPPING input rather than a clean surface. What works is the
/// COMPLEMENT: a box wound outward plus every shell reversed has winding
/// `1 - w`, so `LosesInputMaterial(C(in), C(out))` is the gain question with
/// the self-overlapping mesh back on the SAMPLING side. `b3pose::Complement`
/// builds it; `TheGainDirectionWorksInComplementSpace` and
/// `NoResolvedAnswerGainsMaterialTheInputDidNotHave` measure both roads. Every
/// limit above applies unchanged to that use - it is this same sampler on a
/// different pair of meshes.
/// HOW MUCH OF A VERTICAL DISTANCE TO FACE `tri`'s PLANE IS PERPENDICULAR TO
/// IT - `|n_z| / |n|`, so `1` for a horizontal face and `0` for one parallel to
/// the +Z sampling ray. Step 4 multiplies by this before comparing against a
/// tolerance that is a Euclidean length.
///
/// The normal is `CoplanarContactAdmission::FaceCross`, the file's existing
/// unnormalized-normal-from-source-coordinates primitive, rather than
/// `faceNormal_` - which is rounded, a normalized cross product from
/// `SetFaceAndVertNormals` - and rather than a second copy of the same three
/// lines.
///
/// A ZERO-AREA FACE GIVES `NaN`, AND THAT IS THE ANSWER WE WANT: every
/// comparison against it is false, so the sample is dropped. A face with no
/// area has no plane and can certify no depth.
double PerpFraction(const Manifold::Impl& in, int tri) {
  const vec3 n = CoplanarContactAdmission::FaceCross(in, tri);
  return std::abs(n.z) / la::length(n);
}

// The common unbounded-line producer for the two consumers below. Each query
// point is at negative infinity, so Kernel02 traces the whole positive ray and
// reports every finite crossing on that exact projected line. Capture uses one
// private bucket per query index, which remains race-free under MANIFOLD_PAR,
// then the result is flattened before either consumer sees it.
struct Kernel02LineProfiles {
  struct Event {
    double z;
    int s;
    int tri;
    /// The face's z on the line as it is and as moved (`Kernel02`'s
    /// `depthUnder`), filled only when the caller asks for it, NaN otherwise.
    vec2 under;
  };

  Kernel02LineProfiles(const Manifold::Impl& lineImpl,
                       const Manifold::Impl& target, bool includeZero,
                       const Moved* targetMove = nullptr,
                       bool withDepthUnder = false)
      : tol(TieTol(lineImpl, target)) {
    const size_t numLine = lineImpl.NumVert();
    std::vector<std::vector<Event>> captured(numLine);
    // UPSTREAM'S TIE MECHANISM, AS `PointWinding` USES IT: the query lines do
    // not move and the target does. The target takes the one move of one mesh
    // that `SelfIntersect12` gives it (see there), so a ray count and a
    // crossing record decide their ties against the same moved configuration.
    DEBUG_ASSERT(lineImpl.epsilon_ == target.epsilon_, logicErr,
                 "a line query takes its target's tie tolerance");
    const Moved still = Moved::Still(lineImpl);
    // `targetMove`, when given, is the target as the caller's one move of the
    // mesh moves it (`Moved::Self`, permuted into the caller's chart).
    std::optional<Moved> ownMove;
    if (targetMove == nullptr) ownMove.emplace(Moved::Q(target, tol));
    const Moved& moved = targetMove != nullptr ? *targetMove : *ownMove;
    Kernel02<true, true> k02{lineImpl, target, still, moved};
    auto recorderf = [&](int line, int tri) {
      vec2 under(NAN);
      const auto [s02, z02] =
          k02(line, tri, nullptr, withDepthUnder ? &under : nullptr);
      if (std::isfinite(z02) && (includeZero || s02 != 0))
        captured[line].push_back({z02, s02, tri, under});
    };
    auto recorder = MakeSimpleRecorder(recorderf);
    auto query = [&lineImpl, t = tol](int line) {
      return VerticalQueryBox(lineImpl.vertPos_[line], 2 * t);
    };
    target.collider_.Collisions<false>(recorder, query,
                                       static_cast<int>(numLine), true);

    lineBegin.resize(numLine + 1, 0);
    for (size_t line = 0; line < numLine; ++line) {
      std::vector<Event>& events = captured[line];
      manifold::stable_sort(events.begin(), events.end(),
                            [](const Event& p, const Event& q) {
                              if (p.z != q.z) return p.z < q.z;
                              return p.tri < q.tri;
                            });
      lineBegin[line + 1] = lineBegin[line] + events.size();
    }

    event.reserve(lineBegin.back());
    for (std::vector<Event>& events : captured)
      event.insert(event.end(), std::make_move_iterator(events.begin()),
                   std::make_move_iterator(events.end()));

    above.resize(event.size());
    for (size_t line = 0; line < numLine; ++line) {
      int suffix = 0;
      for (size_t e = lineBegin[line + 1]; e-- > lineBegin[line];) {
        suffix += event[e].s;
        above[e] = suffix;
      }
    }
  }

  size_t Begin(size_t line) const { return lineBegin[line]; }
  size_t End(size_t line) const { return lineBegin[line + 1]; }

  /// The tie tolerance every comparison on these lines uses, `Kernel02`'s
  /// own `TieTol(lineImpl, target)`.
  double tol;
  std::vector<Event> event;
  std::vector<int> above;
  std::vector<size_t> lineBegin;
};

Vec<vec3> MaterialSamples(const Manifold::Impl& in, double tolerance) {
  ZoneScoped;
  const double tol = std::max(tolerance, 0.0);
  const size_t numTri = in.NumTri();
  if (numTri == 0) return Vec<vec3>{};

  // Kernel02 reads only `vertPos_` and `vertNormal_` from the query side, as
  // `PointWinding` above records. Zero normals mean no perturbation from it.
  Manifold::Impl lineImpl;
  std::vector<int> lineFace;
  lineFace.reserve(numTri);
  for (size_t tri = 0; tri < numTri; ++tri) {
    const vec3& a = in.vertPos_[in.halfedge_.Start(3 * tri)];
    const vec3& b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
    const vec3& c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
    // A FILTER, NOT A CLAIM: two rounded products, and nothing downstream reads
    // this as "the face is vertical".
    //
    // AND THE COST OF A FALSE ANSWER IS NOT WHAT THIS COMMENT USED TO SAY. It
    // said "at most one unsampled face or one dropped line at step 2", and that
    // is wrong in the SURVIVING direction: a face that survives when it should
    // not still contributes a CROSSING to other faces' lines, so it can bound
    // an interval and decide a sample. MEASURED (`cru-material-gap`,
    // `cru-perp-depth-land`): `sponge1.sphere` carries a tunnel wall one ulp
    // off vertical - the products are `0` against `-9.25e-18`, so it survives -
    // and the sample it bounds demoted a pose whose published volume equalled
    // the truth to the last bit. That cost was not one unsampled face; it was a
    // ledger row.
    //
    // The false answer is not repaired here, because an inexact version of this
    // test needs a chosen band and this project does not choose bands. It is
    // repaired at STEP 4, which scales the depth it measures by the bounding
    // face's own `|n_z| / |n|` and so forgives exactly the near-parallel face
    // this test fails to skip. See `PerpFraction`.
    if ((b.x - a.x) * (c.y - a.y) == (b.y - a.y) * (c.x - a.x)) continue;
    lineFace.push_back(static_cast<int>(tri));
    lineImpl.vertPos_.push_back(vec3((a.x + b.x + c.x) / 3.0,
                                     (a.y + b.y + c.y) / 3.0,
                                     -std::numeric_limits<double>::infinity()));
  }
  const size_t numLine = lineFace.size();
  if (numLine == 0) return Vec<vec3>{};
  lineImpl.vertNormal_.resize(numLine, vec3(0.0));
  lineImpl.epsilon_ = in.epsilon_;

  const Kernel02LineProfiles profile(lineImpl, in, false);

  Vec<vec3> probe;
  probe.reserve(numLine);
  for (size_t i = 0; i < numLine; ++i) {
    const size_t begin = profile.Begin(i);
    const size_t end = profile.End(i);
    if (begin == end) continue;
    const int total = profile.above[begin];
    if (total != 0) continue;  // step 2: an inconsistent line is not sampled

    size_t own = end;
    for (size_t k = begin; k < end; ++k)
      if (profile.event[k].tri == lineFace[i]) {
        own = k;
        break;
      }
    // The line missed its own face: its centroid is on the silhouette after
    // all, or the shadow cascade dropped it. Nothing to say about that face.
    if (own == end) continue;

    // Step 3 - the interval on the material side, skipping coincident sheets.
    size_t lo = own, hi = own;
    if (profile.event[own].s > 0) {
      while (lo > begin && profile.event[lo - 1].z == profile.event[own].z)
        --lo;
      if (lo == begin) continue;
      hi = lo--;
    } else {
      while (hi + 1 < end && profile.event[hi + 1].z == profile.event[own].z)
        ++hi;
      if (hi + 1 == end) continue;
      lo = hi++;
    }
    if (profile.above[hi] < 1) continue;
    const double m = 0.5 * (profile.event[lo].z + profile.event[hi].z);
    // STEP 4's DEPTH TEST, AND IT IS PERPENDICULAR RATHER THAN VERTICAL.
    //
    // `m - hit[k].z` is the distance from the sample to face `hit[k].tri`'s
    // plane ALONG THE SAMPLING RAY. `tol` is a EUCLIDEAN length in model units
    // - `epsilon_`, what the decimation collapses - so comparing
    // the two is a mismatch, and on a face near PARALLEL to the ray it is not
    // a small one. `PerpFraction` below is `|n_z| / |n|`, which converts the
    // one into the other exactly: `1` for a horizontal face, `0` for a face
    // parallel to the ray.
    //
    // MEASURED, `cru-material-gap`: on `sponge1.sphere` the sample for input
    // face 149 - a wall of the Menger sponge's own tunnel, in the plane
    // `y = 1/6`, with `|n_z|/|n| = 8.3e-17` - clears a 7.5e-13 VERTICAL test
    // by eleven orders of magnitude at a PERPENDICULAR distance of
    // 4.6e-18 from that wall. Stepping the sample's `y` by one ulp puts it
    // back inside the output, so the "lost material" is a ONE-ULP notch in the
    // input's own wall, five orders of magnitude inside the band the caller
    // said it would forgive. Same shape on `sponge2.sphere` (face 607,
    // `|n_z|/|n| = 2.5e-16`, perpendicular distance 6.9e-18).
    //
    // WHY NOT FIX STEP 1's FILTER INSTEAD. That is where such a face is
    // supposed to be skipped, and it misses this one because its test is an
    // EXACT equality of two rounded products while the wall has one vertex a
    // single ulp off-plane (`lhs = 0`, `rhs = -9.25e-18`). Making that filter
    // inexact needs a chosen band, which this project does not do; this test
    // needs none, because it scales the caller's OWN tolerance. It also covers
    // the merely STEEP face, which no verticality filter would catch.
    //
    // IT IS STILL NOT AN OUTWARD CERTIFICATE. Both heights are rounded, the
    // distance is to the PLANE rather than to the triangle, and a third face
    // can be nearer than either of these two - so a dropped sample is not a
    // certified-shallow one and a surviving one is not certified deep. What
    // changed is that the number compared against `tol` is now the same KIND
    // of quantity `tol` is. See the step 4 paragraph above and boolean3.h.
    if (!(PerpFraction(in, profile.event[lo].tri) * (m - profile.event[lo].z) >
              tol &&
          PerpFraction(in, profile.event[hi].tri) * (profile.event[hi].z - m) >
              tol))
      continue;
    probe.push_back(vec3(lineImpl.vertPos_[i].x, lineImpl.vertPos_[i].y, m));
  }
  return probe;
}

}  // namespace

bool LosesInputMaterial(const Manifold::Impl& in, const Manifold::Impl& out,
                        double tolerance) {
  ZoneScoped;
  const Vec<vec3> probe = MaterialSamples(in, tolerance);
  if (probe.empty()) return false;
  const Vec<int> winding = out.PointWinding(probe.cview());
  for (size_t i = 0; i < winding.size(); ++i)
    if (winding[i] < 1) return true;
  return false;
}

// THE TWO-SIDED LABEL, for every vertex of THIS mesh.
//
// WHAT IT ANSWERS. For each source vertex `v`, the winding number of the whole
// mesh at a point infinitesimally inside the sheet `v` sits on. `Include`
// (shared.h) turns that into `v`'s entry in `i03`, and the driver's edge walk
// reads it at both ends of every crossed edge.
//
// STOP ASKING THE QUESTION ON THE SURFACE - THAT IS THE WHOLE MECHANISM.
//
// The obvious implementation, and what stood here until this commit, asks
// `Kernel02` once per vertex: shoot +Z from `v` and count the faces it crosses,
// with the vertex's own cone selected by index. That query is ILL-POSED and not
// by a little. `v` is ON the surface being counted, so the ray starts by
// grazing every face of its own star, and `Kernel02` decides those grazes with
// a symbolic perturbation that is COHERENT ONLY FOR A CROSS-MESH QUERY.
//
// Three facts, measured, that say the tie policy cannot fix it - because that
// is the first thing anyone reaches for. ALL THREE WERE MEASURED UNDER THE
// RETIRED EXACT `Shadows(p, q, dir)` CASCADE AND ITS `Tie` POLICY TYPES, which
// were replaced by upstream's moved-configuration tie on 2026-10-21 (owner
// ruling). They are kept as the record of why the label is not a per-vertex
// ray query; none has been re-measured under upstream's mechanism.
//
//   FIRST, the `Tie` parameter (deleted with the tie policies) reached only
//   ONE of the three tie sites the
//   query passes through. In the `forward` cascade the x-tie (`Shadow01`,
//   `Tie::Perturb(a0xp) - b1exp`) carries the policy while the y-tie
//   (`Shadow01`, `Shadows(a0.y, yz01[0], -dir)`, the sum of two FACE normals)
//   and the z-tie (`Kernel02`, `Shadows(vertPosA.z, z02, -faceNormal_[b2].z)`)
//   hard-code their direction and take no policy at all. Those are three
//   different displacement families. There is no vector `d` for which all three
//   answer "which side of this face is `v + d` on", so at a tangent corner they
//   do not agree - coherent only when the query point belongs to the OTHER
//   operand, which is what `expandP_` above is for.
//
//   SECOND, for a SELF query all three fire at every star face STRUCTURALLY and
//   not by luck: the query vertex IS an endpoint of every incident edge, so
//   `a0x == b1ex` by construction, and `Interpolate` at that x returns that
//   endpoint's y exactly, so `a0.y == yz01[0]` too. Where the +Z ray is TANGENT
//   to the surface - the vertex is on the mesh's own XY silhouette - the
//   collider returns ONLY the star, so those tie decisions are the entire sum
//   with no far field to correct them, and every star face can answer "the ray
//   misses me" at once. MEASURED before this commit, deterministic sweep of 40
//   random orientations per shape: cube 10, tetrahedron 7, sphere(16) 5,
//   cylinder(12) 23 orientations with at least one mislabelled vertex on a mesh
//   with NO OVERLAP AT ALL, and 42% of random self-overlapping poses declining
//   as a result.
//
//   THIRD, a SELF tie policy is the opposite of what a winding sum needs. It is
//   a decided zero on a coincident-source tie - suppress it, because one point
//   is not two points - and the own-cone term depends on those very ties
//   RESOLVING to a side. Measured, two self-shaped policies against the shipped
//   one, on the same sweep: `TieExpand` (a deleted policy, which cancels at
//   the x-tie) gives
//   40/40 bad on all four shapes and 0 of 750 poses resolved, and a decided
//   zero at the y-tie gives 40/40 and 2 of 750. Suppressing coincident-source
//   ties is right for a CROSSING LIST - it is why `SelfIntersect12` below does
//   it - and wrong for a WINDING SUM. Provenance: `cru-tie-wire`.
//
// AND THE DEEPER POINT: the winding number at a point ON a boundary is not
// "inside" or "outside". Upstream never faces it because its symbolic inflation
// DEFINES a side; here the three tie sites each invent a different one. A
// better guess is not available. A QUESTION THAT IS NOT ASKED ON THE SURFACE
// is.
//
// THE RULE, therefore, in four steps. It rests on ONE DECOMPOSITION, and the
// decomposition is the whole design: the winding number is a SUM OVER CLOSED
// COMPONENTS, so for a vertex `v` of component `K`
//
//     wMinus(v) = own_K(v) + O(v)
//
// where `own_K` is the contribution of `K`'s own faces and `O` is the sum of
// every other component's. THE TWO HALVES ARE ANSWERABLE BY DIFFERENT EVIDENCE
// AT DIFFERENT VERTICES, and that is why they are carried separately:
//
//   * `own_K` is answerable STRUCTURALLY - no ray, no tie - but only at `K`'s
//     lexicographically maximal vertex `v_K`, because the argument below is
//     about `v_K` being an EXTREMUM and about nothing else.
//   * `O` is answerable by a RAY QUERY UNDER THE MOVE, at any vertex:
//   `Kernel02`
//     counts the moved vertex against the other components' moved faces
//     (`Moved::Self`), ties decided by `Shadows`. Extremality is irrelevant to
//     it, so the seed serves. (A separate ANCHOR off the other components'
//     INPUT surfaces used to carry `O`; `cru-claude-landmove` deleted it.)
//
// So:
//
//   1. COMPONENT LABELS. `DisjointSets` over forward halfedges - the same four
//      lines `Decompose` uses (`constructors.cpp:461-468`), reused as-is.
//   2. ONE VERTEX PER COMPONENT. The SEED `v_K` is the lex-max vertex by
//      (z, then y, then x) and it carries both halves:
//
//          own_K(v_K)     = outward(K) ? 1 : 0     (structural, see below)
//          O(v_K)         = ray count of the MOVED seed against the moved
//                           faces of OTHER components
//
//      The ray count uses `Kernel02` UNCHANGED under the one-mesh move, the
//      question upstream's `Winding03_` asks of a vertex.
//   3. PROPAGATION along the mesh's own edges by the crossing signs, which the
//      driver already computes, PARTITIONED BY THE CROSSED FACE'S COMPONENT so
//      that `own_K` and `O` each step by their own half. See step 3 in the
//      code; the partition is exact because a crossing changes the winding of
//      exactly the component whose sheet was crossed.
//   4. THE SEED'S MEASUREMENT SLID ONTO THE WALK - one constant per
//      component. See step 4.
//
// WHY THE TWO HALVES CANNOT SHARE ONE VERTEX, which is what this file used to
// do. Forcing `O`'s question onto `v_K` puts the query point on another
// component's surface whenever the two touch there, and the repair that stood
// here until 2026-08-07 - `PassesThrough`, which dropped the WHOLE of any
// component with a vertex at the seed's position - answers a DIFFERENT
// QUESTION from the one asked. Its one bit says "another component has a
// vertex here"; the question is "does that component enclose me". Where two
// shells meet and separate those agree, and where one shell is INSIDE the
// other and touches it at a point they do not: a cube `[0,10]^3` with a
// tetrahedron buried in it whose apex sits on the cube's own `(10,10,10)`
// corner published 1026.333333 for a solid whose volume is 1000, AS RESOLVED,
// because the cube's +1 at the tet's seed was skipped and the buried tet was
// kept. Two vertices, two questions, and the bit is not needed.
//
// WHY THE OWN-COMPONENT TERM IS STRUCTURAL, BY DEFINITION OF A CLOSED SURFACE.
// Let `q` be the point infinitesimally ABOVE `v_K` in +Z. The +Z ray from `q`
// can only meet material of `K` at or above `z = v_K.z`, and `v_K` is `K`'s
// MAXIMUM in z, so there is none above. At exactly `z = v_K.z` there are two
// sub-cases and the tie-breaks kill both:
//
//   * A HORIZONTAL face of `K` at `z = v_K.z` whose projection contains `v_K`.
//     Every vertex of such a face is itself a maximum in z, and `v_K` is the
//     maximum in y among those, so no vertex of that face is above `v_K.y`.
//     Strict containment needs vertices on both sides in y, so there is none.
//     The y tie-break is doing real work here, and the x one settles the
//     remaining collinear case.
//   * A NON-HORIZONTAL sheet of `K` reaching `z = v_K.z`. It must pass through
//     `v_K` itself. If it shares the corner it is `K`'s own star, which is
//     exactly what the structural term accounts for; otherwise it is a sheet
//     through the point without sharing the corner, which is the
//     exact-coincidence class and a declared gap everywhere else in this file
//     too.
//
// So `K`'s own winding at `q` is 0, with no query. That holds for a
// SELF-INTERSECTING `K` as readily as for a simple one - the argument is about
// `v_K` being an extremum, not about `K` being embedded. It is also why the
// seed is per COMPONENT and not per star: a star is not closed, and its
// contribution is genuinely 1 or 0 depending on which way +Z leaves (measured
// on both arms of one cube), with the far field carrying the complement.
//
// AND THE STEP FROM `0 ABOVE` TO THE OWN TERM IS AN ORIENTATION QUESTION,
// WHICH IS THE PART THAT USED TO BE ASSUMED. Crossing an oriented sheet along
// its normal drops the winding by one, so `wMinus = wPlus + 1` at `v_K`. `q`
// is on ONE of those two sides and its winding is the 0 just established:
//
//   * `K` OUTWARD-oriented (positive signed volume). Its normals point away
//     from the material it encloses, so at its topmost vertex `q` is on the
//     PLUS side: `wPlus = 0`, `own(K) = wMinus = 1`.
//   * `K` a CAVITY - INWARD-oriented, negative signed volume. Its normals
//     point into the void, so at its topmost vertex `q` is on the MINUS side:
//     `own(K) = wMinus = 0` and `wPlus = -1`.
//
// The code wrote 1 unconditionally until 2026-08-07 and the cavity arm is what
// that cost: `Include(1, 2)` is 0, so the cavity's every vertex was DROPPED
// and the outer shell alone was published, AS RESOLVED.
// `test/models/Cray_left.obj` - a mesh in this tree's own corpus, an outer
// shell of `+6.588548e13` around a cavity of `-6.392861e13` - published
// `6.5885e13` for a solid whose volume is `1.9569e12`, 33.7x too large. A
// 24-triangle cube with a cavity published 1000 for 784.
//
// THE EVIDENCE IS THE SIGN OF THE COMPONENT'S SIGNED VOLUME, computed in
// `BuildSheetIndex` and read here as `sheets.outward[k]`. It is a SIGN, from a
// fixed number of binary64 operations per triangle, about a structural fact of
// the INPUT - not a metric claim and not a tolerance.
//
// TWO THINGS THIS DOES NOT DECIDE, and both are stated rather than hidden:
//
//   * A component whose signed volume is exactly ZERO encloses nothing. It is
//     treated as outward, which is what the code always did; the arm is
//     one-sided on purpose because `Havocglass8_left_degenerate.obj` carries
//     such a component and resolves correctly today.
//   * An IMMERSED component whose global orientation sign disagrees with the
//     local orientation at its own lex-max vertex. The sign of the signed
//     volume is the orientation of an EMBEDDED shell exactly; for a component
//     that crosses itself, `integral of w` can in principle have either sign
//     while the outermost sheet at the top faces one particular way (two lobes
//     of opposite winding joined by a tube is the shape). This input is known:
//     the committed `PokedShell` is one immersed component whose signed volume
//     is positive while the sheet at its lex-max vertex faces the other way.
//     `PreWinding.TheCommittedImmersedShellDisagreesWithItsOwnSeedSign` records
//     `outward = 1` and the local truth `wMinus = 0`; `ImmersedStack` exercises
//     the same premise in all three axis orientations. This is a DECLARED GAP,
//     not a defended claim. What would close it is a local orientation test at
//     the seed's own star, which needs the symbolic tie-break the seed order
//     already carries and is a chunk of its own.
//
// A SEED ON ANOTHER COMPONENT'S SURFACE IS DECIDED BY THE MOVE, since the count
// is one query and not zero. The seed is moved with its part, and the kernels'
// `Shadows` decide whatever tie remains between the moved seed and a moved
// face. For an opposite-facing contact the two parts' displacements point
// apart. For a same-facing one they agree and the side is the difference of
// the two parts' moves - the rank gap, queued for its own lane (step 1 says
// so at the code). Two exactly coincident shells of two parts are the shape
// where every vertex is on the other's surface: the outer-ranked shell
// encloses the inner one, and `dyadic.0` (three coincident `Cube(2)`s)
// resolves at its exact truth.
// `AnAnchorOnAnotherComponentsFaceKeepsTheRightAnswer` pins three seeds that
// lie on another component's face. (Before the move this paragraph described an
// anchor chosen off the other components' input surfaces and a tie read from
// the face normal's sign; both are deleted.)
//
// THE MEASUREMENT, one 40-orientation sweep per shape and one 750-pose family:
// lone clean shells go from 10/7/5/23 bad orientations to 0/0/0/0, and the pose
// family from 432 resolved to 632 with ZERO wrong solids. The driver's
// reconciliation arm - the one that compares this label against the crossing
// signs - fires 647 times before and 0 times after. It is also FASTER, because
// it makes `|components|` collider queries where the old code made `|V|`.
//
// TWO MORE CANDIDATES MEASURED AND REFUTED, recorded so they are not
// re-attempted (SILHOUETTE-TIE-DESIGN.md section 2):
//
//   * A local term from the VERTEX normal's sign, with the star excluded by
//     index. Measured worse - cube 40/40 bad - and refuted directly: at one
//     failing vertex the ray exits a star face with `nz = +0.149` while the
//     vertex normal reads `nz = -0.69`.
//   * A metric inward displacement, `v - delta * n` for a real `delta`. It
//     needs a length, so it is the physical-length-cap class, and a thin
//     feature can be thinner than any `delta` chosen in advance. The driver
//     already recorded the same shape as measured wrong for constructed points.
//
// WHAT USED TO STAND HERE BEFORE ANY OF THIS, kept because it is a live
// warning: the two arms used to be selected by `z02 == vertPos_[vert].z`, a
// rounded equality against an INTERPOLATED height, while the comment claimed
// the decision was "an index comparison with no arithmetic and no tolerance".
// That sentence was FALSE AS WRITTEN, and a rounded scalar deciding a
// structural question is the class the 2026-08-02 ruling exists to stop.
// Replacing it cost nothing measurable: A/B'd over 160 rotated shells plus 40
// rotated corner-touching pairs, the two selections disagreed on no face.
//
// And the measurement that killed the FIRST design, because it is the reason
// the own contribution cannot simply be dropped: bucketing by "the point lies
// on this face" alone, and reading the off-sheet sum as `wPlus`, gives
// `wPlus = 1` on four of a CLEAN CUBE's eight vertices. Removing a point's own
// cone from the sum does not leave the winding of anything - the rest is an
// open surface. The own term is not a refinement; it is what makes the sum a
// winding number. The seed does not drop it, it REPLACES A QUERY FOR IT WITH A
// STRUCTURAL FACT.

// WHICH COMPONENT EACH VERTEX BELONGS TO, WHICH WAY EACH COMPONENT FACES, and
// WHICH VERTICES LIE ON ANOTHER COMPONENT'S SURFACE. All three are structural
// facts about the input: the first is `Decompose`'s own four lines
// (`constructors.cpp:461-468`), the second is the sign of the component's
// signed volume, and the third is exact zeros on source coordinates.
namespace {

struct SheetIndex {
  std::vector<int> component;
  int numComponent = 0;
  // Per component: does its own contribution to `wMinus` at its own seed read
  // 1 or 0? See the ORIENTATION paragraph in `LabelSides`' argument above.
  std::vector<char> outward;
};

SheetIndex BuildSheetIndex(const Manifold::Impl& in,
                           const Intersections& selfX) {
  ZoneScoped;
  SheetIndex out;
  const size_t numVert = in.NumVert();
  DisjointSets uf(numVert);
  for (size_t edge = 0; edge < in.halfedge_.size(); ++edge)
    if (in.halfedge_.IsForward(edge))
      uf.unite(in.halfedge_.Start(edge), in.halfedge_.End(edge));
  out.numComponent = uf.connectedComponents(out.component);

  // WHICH WAY EACH COMPONENT FACES, from the sign of its own signed volume -
  // the same `det3` sum `GetProperty(Property::Volume)` (properties.cpp:265)
  // computes for the whole mesh, split by component. Each component's sum is
  // taken about ITS OWN first vertex: signed volume is translation-invariant
  // for a closed surface, so this changes no answer in exact arithmetic, and
  // it keeps the terms `O(size^3)` instead of `O(distance-from-origin^3)`.
  // `Cray_left.obj` sits ~4e4 from the origin and its cavity encloses 6.4e13,
  // so the untranslated form would be summing 1e14-scale terms to get a
  // 1e13-scale answer.
  //
  // A fixed number of standard binary64 operations per triangle: no
  // compensation, no expansion, no exact. It decides a SIGN, and the sign it
  // decides is a structural fact about the input, not a metric claim.
  std::vector<int> reference(out.numComponent, -1);
  for (size_t v = 0; v < numVert; ++v) {
    int& r = reference[out.component[v]];
    if (r < 0) r = static_cast<int>(v);
  }
  std::vector<double> volume(out.numComponent, 0.0);
  for (size_t tri = 0; tri < in.NumTri(); ++tri) {
    const int corner = in.halfedge_.Start(3 * tri);
    const int k = out.component[corner];
    const vec3 origin = in.vertPos_[reference[k]];
    const vec3 a = in.vertPos_[corner] - origin;
    const vec3 b = in.vertPos_[in.halfedge_.Start(3 * tri + 1)] - origin;
    const vec3 c = in.vertPos_[in.halfedge_.Start(3 * tri + 2)] - origin;
    volume[k] += la::dot(la::cross(b - a, c - a), a);
  }
  // ZERO IS OUTWARD, deliberately and one-sidedly: a component enclosing no
  // volume encloses nothing to be inside of, its own contribution to the
  // winding is the same on both sides, and 1 is what the code has always
  // written there. `test/models/Havocglass8_left_degenerate.obj` carries such
  // a component and resolves correctly today, so this arm is measured and not
  // assumed.
  //
  // BUT THE ARM ONLY EVER SEES A TRUE ZERO WHEN THE INPUT MAKES IT STRUCTURAL,
  // and that is narrower than "measured and not assumed" reads
  // (`cru-claude-sheetdegree`, 2026-08-30). Two facts, both measured:
  //
  //   * THE SIGN IS IN NO DANGER ON ANYTHING WE TAKE. Over the whole 2,676-pose
  //     ledger, 6,044 component evaluations, the smallest ratio of
  //     `|volume[k]|` to the forward-error floor of the very sum computing it -
  //     taken against each determinant's own PERMANENT, not against `|term|`,
  //     which underestimates a determinant that cancels internally -
  //     is 1.87e10, that is 2^34.1. Not one lands within 1e10 of the floor, and
  //     120 of the 6,044 take the cavity arm, so the population is not vacuous.
  //     The reason is structural rather than lucky: this is `6 * V` for a
  //     CLOSED component, so it is only near zero when the component encloses
  //     nearly nothing, and summing about the component's own first vertex
  //     makes every tetrahedron of a star-shaped component carry one sign
  //     (median cancellation exactly 1, worst 68.6, against the 4.18e12 that
  //     would be needed).
  //   * THE DEGENERATE COMPONENT WE SHIP IS EXACT FOR A REASON THAT DOES NOT
  //     GENERALISE. `Havocglass8_left_degenerate.obj`'s last four faces are the
  //     K4 over four points on ONE LINE at small integers, so every cross
  //     product is exactly `(0,0,0)`: its PERMANENT is exactly zero, not merely
  //     its sum, and no mantissa width can perturb it.
  //
  // SO THE ZERO ARM HAS A REACHABLE HOLE AND IT IS NAMED RATHER THAN LEFT
  // SILENT. A closed component whose vertices are exactly coplanar on a TILTED
  // plane at wide mantissas has a true signed volume of exactly zero and a
  // NONZERO permanent, so the sum is pure rounding noise and its sign is a coin
  // toss. Measured on a flat "frustum" - outer quad cap, inner quad cap,
  // joining band, all sixteen vertices exactly in `x + y - 2z = 0` at ~50
  // significant bits: all 35 jitter variants survive `Impl(MeshGL64)` ingest at
  // 24 tri / 16 vert and reach here, and SIX publish `outward = 0` - a CAVITY -
  // for a component that encloses nothing. The doubled-quad spelling of the
  // same class does NOT reach here; the ingest collapses it (16 tri / 12 vert
  // in, 12 out).
  //
  // IT IS NOT REPAIRED HERE, and the reason is that a better SIGN is not the
  // fix. For the non-degenerate class the sign already has 2^34 of headroom, so
  // respelling it buys nothing measurable; for the degenerate class NO
  // orientation exists to compute, and the consumer wants a third answer -
  // "encloses nothing" - where this publishes two. Telling that third state
  // apart is the same degree-3 question, so it is an owner decision about the
  // label's shape and not a lane's. The wrong sign is also currently MASKED:
  // on that witness `kOutputDoubledSheet` raises before anything consumes the
  // label, so there is no known input where it changes a published solid.
  // Probe held at `.claude/lane-reports/cru-claude-sheetdegree-probe.patch`.
  out.outward.resize(out.numComponent);
  for (int k = 0; k < out.numComponent; ++k)
    out.outward[k] = volume[k] >= 0.0 ? 1 : 0;

  return out;
}

// The seed order: lexicographically maximal by (z, then y, then x). Both
// tie-breaks are load-bearing in the argument at `LabelSides` below, so the
// order is written here once rather than inlined.
bool SeedLess(const vec3& a, const vec3& b) {
  if (a.z != b.z) return a.z < b.z;
  if (a.y != b.y) return a.y < b.y;
  return a.x < b.x;
}

// WHICH EDGE OF THE SEED SEES THE OUTSIDE. `v` is `SeedLess`-maximal in its
// component, so every edge `d` leaving it has `d.z <= 0`, `d.y <= 0` where
// `d.z == 0`, and `d.x < 0` where both are. Lay the plane `z = v.z` on the
// star and tilt it about the `y` axis until it meets an edge: that edge lies on
// the star's convex hull, so nothing separates it from the outside. Edges
// already in the plane are met first, and among those the same is asked one
// dimension down. Returns the halfedge out of `v`. It matters only where the
// edges of `v` have different labels (`CornerOffsets`).
//
// Binary64 products of coordinate differences, compared with each other: no
// tolerance. Two edges whose ratios round to one another keep the first.
template <typename Edges>
int OutermostEdge(const Manifold::Impl& in, int v, const Edges& edges) {
  int best = -1;
  vec3 b;
  for (const int h : edges) {
    const vec3 d = in.vertPos_[in.halfedge_.End(h)] - in.vertPos_[v];
    const auto before = [&] {
      if ((d.z == 0.0) != (b.z == 0.0)) return d.z == 0.0;
      if (d.z == 0.0) return d.x * b.y < b.x * d.y;
      const double p = d.x * b.z, q = b.x * d.z;
      return p != q ? p < q : d.y * b.z < b.y * d.z;
    };
    if (best < 0 || before()) {
      best = h;
      b = d;
    }
  }
  return best;
}

// ===========================================================================
// THE PER-FACE RETENTION PRODUCER - one retention label per source FACE. It
// replaces the box-only oracle `cru-fragment-cost` costed, which was
// structurally blind to a cavity whose vertices touch its walls.
//
// THE QUANTITY IS A PURE PER-FACE MEASUREMENT. For each source face `t`, this
// producer counts every other face from an interior sample with upstream's
// `Kernel02` cascade, then adds `t`'s own structural term.
// The result is written directly from `faceBlind[t]`. It reads neither
// `out.wMinus` nor `otherRun`, and no propagated or component-keyed term enters
// `faceWMinus`.
//
// That distinction is the repair. The per-vertex label's other-component term
// is constant over a component only when the component sits in one cell of the
// rest of the surface's arrangement. Two parts in exact contact along shared
// mesh edges break that with no crossing record to propagate on: on
// `cru-perp-contact`'s witness `SelfIntersect12` produces ZERO rows, so the
// walk steps nowhere and one shell's every vertex inherits a label that is
// right at the buried corner and wrong elsewhere. Measuring a distinct value
// at every face avoids importing that component constant. The deleted
// component-keyed form is described later in this block as history.
//
// THE SAMPLE POINT, AND WHAT MAKES IT INTERIOR. `sample(t)` is the face's
// centroid `(a + b + c) / 3`, computed componentwise in binary64.
//
//   * IT IS INTERIOR STRUCTURALLY, NOT METRICALLY. In exact arithmetic the
//     centroid has barycentric coordinates `(1/3, 1/3, 1/3)`, all STRICTLY
//     positive, so it is in the OPEN triangle for any non-degenerate face -
//     there is no tolerance and no chosen epsilon anywhere in the claim. Its
//     binary64 rounding moves it by a few ulps OF THE FACE'S OWN COORDINATES
//     (each partial sum lies between the smallest and largest of three
//     coordinates of the same face), never by an ulp of the model scale.
//   * IT DOES NOT HAVE TO BE OFF ITS OWN SURFACE, WHICH IS WHY THE CENTROID IS
//     ENOUGH. The recorder skips every face of the query face's OWN component
//     by index, exactly as the seed's query below does, so the only surfaces
//     being counted are ones the sample is generically off. A face INTERIOR
//     is off them far more easily than a source vertex: a vertex on a
//     contact is on the other sheet by construction, an interior point is not.
//   * IT NEEDS NO CHART CHOICE AND NO INTERVAL WALK. `MaterialSamples` above
//     needs both, because its sample must be off BOTH surfaces and it finds
//     one by walking its own face's crossing profile - which is why it SKIPS
//     every face whose xy projection is degenerate. Two thirds of an
//     axis-aligned cube's triangles are that shape, and four of six buried
//     triangles per shell on the witness, so a producer built on that route
//     would have to permute the chart per face. Excluding the own component by
//     index removes the need entirely.
//
// WHAT HAPPENS WHEN THE WHOLE FACE LIES IN THE OTHER SURFACE - the case that
// breaks a naive centroid, stated rather than avoided. Then the sample is
// EXACTLY ON a face being counted. Under the retired exact cascade the
// coincident face was counted iff its normal pointed up. Since 2026-10-21 the
// depth profile is built by upstream's `Kernel02` from a line at `-inf`, so no
// z-tie arises there. A face that CONTAINS the sample sets the face aside
// (blinding, below). Any other face within the line's `TieTol` of the sample's
// depth is counted above or not by the move (`TieSide` on the two faces'
// depths as they are and as moved, owner ruling 2026-11-08), so a face at
// exactly the sample's rounded depth CAN be counted. Outside `TieTol`, and
// where the two moves are exactly equal, the rounded depths decide, strictly
// above. That is still a DEFINED answer, so this producer is TOTAL -
// it never refuses and never returns an UNKNOWN. It is not a claim that the
// convention picks the right sheet: WHICH of several coincident sheets bounds
// the cell is the coplanar adjudication's decision, it is the DECLARED GAP at
// `LabelSides` below
// (`CoincidentShellsAreADeclaredGap`). Within one part the coincident-stack
// arm of `ProtoFaceBitRetention` takes it, and between two parts the per-part
// move separates the sheets.
//
// SCOPE, AND IT IS NOT A COMPONENT SCOPE - THAT PARAGRAPH USED TO SAY IT WAS
// AND WAS WRONG AFTER THE COMPONENT-BLIND FORM REPLACED THE KEYED ONE. The
// blind producer runs on EVERY input with a face, including a single-component
// one, because a shell that passes through ITSELF has a real `O` term and no
// component id can see it. Faces with exactly equal projected binary64
// centroids now share one unbounded `Kernel02LineProfiles` query and read their
// distinct depths from its sorted crossing profile. No ray is bounded or
// clipped. Measured on 99,972 faces and 127,742 crossings, this sharing takes
// the whole operator from 45.877 s to 1.096 s (`cru-codex-sortimpl`).
//
// WHAT MAKES IT AFFORDABLE IS THE CHART, NOT A SCOPE, and that was measured
// rather than argued. `Kernel02`'s collider query returns every face whose
// PROJECTED box contains the sample regardless of depth, so a face nearly
// perpendicular to the ray projects to a near-degenerate box and the broadphase
// nominates the whole wall. Choosing the axis where `|cross_t[a]|` is LARGEST
// maximises the projected area: forcing `+z` instead takes the same input from
// 397,488 nominations to 12,406,502 and the producer from 0.087 s to 0.69 s.
// A BOUNDING-BOX SCOPE CANNOT PAY HERE and this is settled - the collider tree
// walk is 41.5% of the producer and the kernel work 28.6%, so a scope that is
// itself a spatial query spends more than the most it could save.
// ===========================================================================

}  // namespace

TwoSidedWinding LabelSides(const Manifold::Impl& in, const Intersections& selfX,
                           VecView<const int> edgeStep, Vec<int>* faceWMinus,
                           const Vec<std::array<int, 2>>* edgePairStep,
                           const std::vector<int>* coincidentRep, int level,
                           const std::vector<int>* samePositionRep,
                           Vec<int> startOffset) {
  ZoneScoped;
  TwoSidedWinding out{Vec<int>(in.NumVert(), 0), Vec<char>(in.NumVert(), 0),
                      std::move(startOffset)};
  if (in.IsEmpty()) return out;

  const SheetIndex sheets = BuildSheetIndex(in, selfX);
  const int numComponent = sheets.numComponent;

  // 1. THE SEED - each component's lex-max vertex. It answers `own_K`, and it
  //    must be an EXTREMUM: the argument above is about nothing else. It also
  //    answers `O`, the other components' winding, by the count in step 2.
  //
  //    THE COUNT IS THE MOVE'S, SO THE SEED NEEDS NO CLEARANCE. Step 2 asks
  //    `Kernel02` for the moved seed against the other parts' moved faces
  //    (`Moved::Self`): the question upstream's `Winding03_` asks of a vertex,
  //    with ties decided by the kernels' own `Shadows`. A seed whose INPUT
  //    position lies on another part's surface is moved off it like every
  //    other vertex, so it is no worse a sample than any other.
  //    (`cru-claude-landmove` deleted an "anchor" that preferred a vertex off
  //    the other components' INPUT surfaces, by exact position equality and a
  //    plane test, and the edge-midpoint fallback behind it, step 2b.)
  //
  //    WHAT DECIDES A TIE THERE. Where the seed sits exactly on another part's
  //    face in the input, the count reads which side of that face the moved
  //    seed fell. For an OPPOSITE-facing contact (two flush walls) the two
  //    vertices' displacements point apart and the sides are far apart. For a
  //    SAME-facing contact the displacements agree and the side is decided by
  //    the difference of the two PARTS' moves, i.e. their rank fractions: the
  //    rank gap, queued for its own lane. Where two parts share their smallest
  //    vertex position the rank itself comes from the vertex-index tie-break
  //    (`SelfMoveParts`), queued for a numbering-free fix.
  std::vector<int> seed(numComponent, -1);
  for (size_t v = 0; v < in.NumVert(); ++v) {
    const int k = sheets.component[v];
    int& s = seed[k];
    if (s < 0 || SeedLess(in.vertPos_[s], in.vertPos_[v]))
      s = static_cast<int>(v);
  }

  // 2. THE OTHER COMPONENTS' RAY COUNT, AT THE SEED. `|components|` collider
  //    queries, not `|V|`.
  std::vector<int> other(numComponent, 0);
  // One mesh, one move: see `SelfIntersect12`.
  const double tol = TieTol(in, in);
  const Moved moved = Moved::Self(in, tol);
  Kernel02<true, true> k02{in, in, moved, moved};
  auto recorderf = [&](int k, int tri) {
    const int faceComponent = sheets.component[in.halfedge_.Start(3 * tri)];
    // The query vertex's OWN component contributes the structural term, with
    // no ray test. That is the whole point of the seed: this is the one term
    // the on-surface query could not answer.
    if (faceComponent == k) return;
    const auto [s02, z02] = k02(seed[k], tri);
    if (!std::isfinite(z02)) return;
    // One thread per query index, as in `PointWinding`, so no atomics.
    other[k] += s02;
  };
  auto recorder = MakeSimpleRecorder(recorderf);
  auto f = [&](int k) {
    return VerticalQueryBox(in.vertPos_[seed[k]], 2 * tol);
  };
  in.collider_.Collisions<false>(recorder, f, numComponent, true);

  // 2b. A WIDENED ANCHOR USED TO STAND HERE, AND IT IS DELETED
  //     (`cru-claude-landmove`, owner ruling 2026-10-24). Where a fallback
  //     seed's INPUT position lay inside another component's face
  //     (`PointInClosedFace`, deleted with it), it replaced the seed's count
  //     with one taken at an UNMOVED edge midpoint (`Moved::Still`) against the
  //     moved parts. It guarded the ill-posed count at a vertex lying on
  //     another part's surface, which the pre-move tie policy could not answer.
  //     Under the per-part move that count is the move's own answer (step 2),
  //     and the unmoved midpoint was the ill-posed sample: on a row of three
  //     flush unit cubes every candidate midpoint lies on a neighbour's wall,
  //     the one taken read "inside" where the moved edge is outside, and the
  //     middle cube's whole label came out one too high
  //     (`BrickWall.ARowOfThreeFlushCubesResolves`, `cru-claude-brickwall`).
  // 3. PROPAGATION, along the mesh's own edges, by the crossing signs THE
  //    DRIVER ALREADY COMPUTES. This adds no authority: `boolean_result.cpp`'s
  //    edge walk already steps the winding by `-x12[k]` at each crossing and
  //    reconciles at the far end, so the same rule run in the other direction
  //    is what turns one label per component into all of them. Nothing here
  //    recomputes a crossing or a sign.
  //
  //      wMinus(End(e)) = wMinus(Start(e)) - sum of edgeStep over e, for a
  //      FORWARD halfedge e, and + for its pair.
  //
  // THE STEP IS `edgeStep`, NOT `selfX.x12`, and on an IN-PLANE row those are
  // different numbers - see this function's declaration. Reading `x12` here
  // put a chord's orientation into the label: measured on `dyadic.170`, it
  // made `v1` (a corner of one cube lying exactly on the other's face) read
  // NOT buried and `v8` (a corner nowhere near the other cube) read buried.
  //
  // `Intersect12_`'s box function only builds a box when `start < end`, so
  // every crossing is recorded against the forward halfedge and this
  // accumulation needs no canonicalization.
  //
  // IT IS ACCUMULATED TWICE, PARTITIONED BY WHICH COMPONENT THE CROSSED FACE
  // BELONGS TO, and that partition is what lets the two halves of the label be
  // seeded at two different vertices. A crossing changes the winding of ONE
  // component - the one whose sheet was crossed - so the rule above splits
  // term for term into an own-component half and a rest half, and the two sum
  // back to it exactly. `component[Start(3 * face)]` names the face's
  // component: every vertex of a triangle is in one component, because
  // `BuildSheetIndex` unites across every forward halfedge.
  std::vector<int> edgeWeight(in.halfedge_.size(), 0);
  std::vector<int> edgeWeightOther(in.halfedge_.size(), 0);
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    edgeWeight[edge] += edgeStep[k];
    if (sheets.component[in.halfedge_.Start(3 * selfX.p1q2[k][1])] !=
        sheets.component[in.halfedge_.Start(edge)])
      edgeWeightOther[edge] += edgeStep[k];
  }
  if (edgePairStep != nullptr)
    for (size_t event = 0; event < selfX.edgePair.size(); ++event)
      for (const int view : {0, 1}) {
        const int physical = selfX.edgePair[event].edges[view];
        const int edge = in.halfedge_.IsForward(physical)
                             ? physical
                             : in.halfedge_.Pair(physical);
        const int other = selfX.edgePair[event].edges[1 - view];
        const int step = (*edgePairStep)[event][view];
        edgeWeight[edge] += step;
        if (sheets.component[in.halfedge_.Start(other)] !=
            sheets.component[in.halfedge_.Start(edge)])
          edgeWeightOther[edge] += step;
      }

  // The mesh's own adjacency as a CSR over halfedges, built once: outgoing
  // halfedge indices grouped by their start vertex. `halfedge_` is stored per
  // TRIANGLE, so there is no existing index from a vertex to what leaves it.
  const size_t numHalfedge = in.halfedge_.size();
  std::vector<int> outStart(in.NumVert() + 1, 0);
  for (size_t h = 0; h < numHalfedge; ++h)
    ++outStart[in.halfedge_.Start(h) + 1];
  for (size_t v = 0; v < in.NumVert(); ++v) outStart[v + 1] += outStart[v];
  std::vector<int> outEdge(numHalfedge);
  {
    std::vector<int> cursor(outStart.begin(), outStart.end() - 1);
    for (size_t h = 0; h < numHalfedge; ++h)
      outEdge[cursor[in.halfedge_.Start(h)]++] = static_cast<int>(h);
  }

  // Breadth-first from each seed. Every vertex of a component is reachable
  // from any other along that component's halfedges, by the definition of the
  // component. O(V + E), one pass, no allocation inside the loop.
  //
  // TWO ACCUMULATORS, ONE WALK. `out.wMinus` carries the whole label from the
  // seed's STRUCTURAL own term with the other components' half deliberately
  // left at zero; `otherRun` carries that other half alone, from an arbitrary
  // zero at the same seed. Step 4 slides the second one onto its measurement.
  //
  // At a vertex where two of the mesh's own sheets cross, the crossing is AT
  // the vertex and the edges leaving it lie on different sides of it, so each
  // edge leaves with its own label (`At`), and arriving at one takes that
  // edge's offset off to get the vertex's.
  std::vector<char> seen(in.NumVert(), 0);
  std::vector<int> otherRun(in.NumVert(), 0);
  std::vector<int> queue;
  queue.reserve(in.NumVert());
  for (int k = 0; k < numComponent; ++k) {
    const int start = seed[k];
    if (start < 0 || seen[start]) continue;
    out.wMinus[start] = sheets.outward[k] ? 1 : 0;
    // Where the seed's edges differ, that is the label of its outermost edge.
    if (!out.startOffset.empty())
      out.wMinus[start] -= out.startOffset[OutermostEdge(
          in, start,
          VecView<const int>(outEdge.data() + outStart[start],
                             outStart[start + 1] - outStart[start]))];
    otherRun[start] = 0;
    seen[start] = 1;
    queue.clear();
    queue.push_back(start);
    for (size_t q = 0; q < queue.size(); ++q) {
      const int v = queue[q];
      for (int i = outStart[v]; i < outStart[v + 1]; ++i) {
        const int h = outEdge[i];
        const int e = in.halfedge_.End(h);
        if (seen[e]) continue;
        const bool forward = in.halfedge_.IsForward(h);
        const int fwd = forward ? h : in.halfedge_.Pair(h);
        const int sign = forward ? 1 : -1;
        const int arrive =
            out.startOffset.empty() ? 0 : out.startOffset[in.halfedge_.Pair(h)];
        out.wMinus[e] =
            out.At(in.halfedge_, h) - sign * edgeWeight[fwd] - arrive;
        otherRun[e] = otherRun[v] - sign * edgeWeightOther[fwd];
        seen[e] = 1;
        queue.push_back(e);
      }
    }
  }

  // 4. THE SEED'S MEASUREMENT, SLID ONTO THE WALK. `otherRun` and the true
  //    other-component winding obey the same recurrence on a connected
  //    component, so they differ by ONE CONSTANT, and the ray count at the
  //    seed is what fixes it:
  //
  //      wMinus(v) = wMinus_run(v) + (other(K) - otherRun(v_K))
  //
  //    `otherRun` is 0 at the seed, so the constant is exactly the
  //    `label[k] - own(K)` this file used to add before the walk.
  //    ONE PASS OVER THE VERTICES, not one per component: a per-component loop
  //    over `|V|` would be quadratic on `Offset2.obj`'s 45 shells and worse at
  //    the 100k-face reference size.
  // THE PER-FACE PRODUCER is independent of the slide below. It reads only the
  // source geometry and writes a pure measurement. Argument, sample point and
  // tie convention: the block comment above.
  if (faceWMinus != nullptr) {
    const size_t numTri = in.NumTri();
    faceWMinus->resize(numTri);
    // IT IS COMPONENT-BLIND, AND THE COMPONENT-KEYED FORM IT REPLACED IS GONE
    // (`cru-stack-land`, 2026-08-15, landing the held stack un-gated). That
    // form's two exclusions were COMPONENT ID comparisons, so on a shell that
    // passes through ITSELF they excluded everything: its `faceOther` stayed
    // zero, `otherRun` was never incremented, and the assignment at the bottom
    // of this block collapsed to `out.wMinus[corner 0 of t]` - today's
    // per-vertex label read at ONE ARBITRARY CORNER, which is the defect this
    // producer exists to remove. MEASURED on the committed `PokedShellCase`
    // fixture: 48 of 48 faces equal to `wMinus[corner 0]` in all six arms, with
    // SIX faces per `through` arm whose three corners carry different labels.
    // The keyed arm is in git if a lane ever needs to read it; keeping an arm
    // no input reaches is how it is wrong on the day it fires.
    //
    // WHAT THE SAMPLE IS COUNTED AGAINST, stated as a property. The quantity is
    // the winding on the MINUS side of face `t`, at a point `m` in `t`'s
    // relative interior. Split the surface at `m`:
    //
    //   * `t` ITSELF. The `+z` line through `m` meets `t`'s plane at `m` alone
    //     when `cross_t.z != 0`, and `m` is interior, so `t`'s own crossing is
    //     STRUCTURAL and needs no query: a point just on `t`'s minus side is
    //     BELOW `t` exactly when `t` faces up, so the term is
    //     `cross_t.z > 0 ? 1 : 0`. Exact sign of a degree-3 orientation
    //     determinant of source coordinates - no tolerance, no chart choice.
    //   * EVERY OTHER FACE, with no exception and no id of any kind. `m` is off
    //     their planes, so their crossing is the ordinary well-posed one the
    //     shipped `Kernel02` already decides, and it is the SAME question
    //     whether the face belongs to another component, to a distant part of
    //     this one, or to the sheet this one passes through. THAT is why the
    //     rule is well defined on a shell that passes through itself: it never
    //     needs to name which material is "other", only which faces the sample
    //     is not ON.
    //
    // THE ONE THING THAT IS DETECTED RATHER THAN COUNTED: another SHEET
    // CONTAINING the sample. Then `m` lies on two sheets, its minus side is not
    // one cell, and no per-face scalar exists - so the producer abstains and
    // the consumer keeps today's answer. The test is geometric and exact:
    // `isfinite(z02)` says the sample's `+z` line meets that face inside its
    // shadow, and `dot(cross_g, m - p0_g) == 0` says the sample IS the meeting
    // point.
    //
    // *** AND MY OWN EXACT DUPLICATE IS NOT ANOTHER SHEET, WHICH IS WHY THAT
    // GEOMETRIC TEST IS NO LONGER THE AUTHORITY. *** Faces carrying the same
    // three corner positions in the same cyclic order are ONE sheet of
    // multiplicity `m`: one point set, one inside, one outside. The sample's
    // minus side is one cell and the count is well posed, and the winding just
    // inside is `m * w_A` - for `m == 2` that is 0 or 2 and never 1. The
    // geometric test cannot see that, because it asks about a PLANE and the
    // question is about a SHEET. `ownDuplicate` below is the exact answer and
    // it is asked FIRST at all three geometric sites; the dot decides alone
    // for every face the partition does not call my duplicate. The fourth
    // site, the same-positions set-aside, reads the same partition. See
    // `coincidentRep` in boolean3.h for the contract and for why this belongs
    // here rather than at the consumer.
    //
    // AND THAT DETECTION IS INCOMPLETE. THE PARAGRAPH ABOVE STATES THE
    // GEOMETRIC QUESTION; THE TWO CONJUNCTS ARE NARROWER THAN IT
    // (`cru-claude-darttee`, 2026-08-21, measured). The abstention loop walks
    // `Kernel02LineProfiles`' EVENTS - the faces the chart ray MEETS. A face
    // whose plane the ray lies IN is never an event: along the chart axis it
    // projects to zero area, so `z02` is not finite and it never enters the
    // profile. `blindOnSheet[t]` is then never set even though the sample lies
    // EXACTLY on that face, and this publishes a NUMBER where its own contract
    // says it must say nothing.
    //
    // MEASURED, not inferred. On `cop.tee.through.z` the sample of B's `x = 3`
    // wall is `(3, 0, 4/3)`, exactly on A's `y = 0` wall and inside it, with
    // that wall's normal PERPENDICULAR to the chart axis - so `faceWMinus`
    // publishes 2 while the minus-side neighbour is strictly inside B and
    // exactly ON A's wall, where the winding is 1 on one side and 2 on the
    // other. `BothEnds.TheTeePlacesTheDartBaseOnATransverseTrace` had already
    // pinned that input property in exact integers and nothing connected it to
    // this claim.
    //
    // IT IS NOT A COPLANAR-CONTACT CLASS, which is how it stayed hidden. Two
    // bars that merely CROSS, with no two faces coplanar anywhere in the pose,
    // reach it four times over
    // (`BothEnds.ATransversalCrossReachesTheSameHoleWithNoCoplanarContact`).
    // Any grid-aligned part whose wall triangle has its centroid on another
    // sheet reaches it.
    //
    // WHY IT IS NOT A WRONG ANSWER TODAY, AND THE CONSTRAINT THAT KEEPS IT SO.
    // The sample is INTERIOR to `t`, so a face containing it meets `t`'s
    // interior, so the arrangement records that crossing and `t` IS CUT. Both
    // consumers read this measurement only on UNCUT faces - the per-face rule
    // below opens `if (cut[t]) continue;`, and `ProtoFaceBitRetention` in
    // boolean_result.cpp reads it only in its own `!cut[t]` arm.
    // `BothEnds.EveryHoleFaceIsCutInBothTeeFrames` guards exactly that and reds
    // if it stops holding.
    //
    // SO THE RANGE IS NARROWER THAN THE SIGNATURE: `faceWMinus` is meaningful
    // on an UNCUT face. A consumer that reads it on a cut face is outside the
    // contract, and one did - the held per-dart transport in
    // `cru-codex-rimside-three-clause.patch`, refuted at 0 gains and 327
    // losses, whose dissected witness (`cru-codex-next327`) is this exact face.
    // Completing the detection would need a query for faces the chart ray is
    // PARALLEL to, which the line profile cannot answer, and it would change
    // nothing today: every face it would newly abstain on is already cut in
    // both consumers. Do not build it to fix this; widen the consumer's range
    // first, and then it is owed.
    //
    // AND THERE IS NO THIRD, CHART-SHAPED ABSTENTION - THIS PARAGRAPH USED TO
    // CLAIM ONE (corrected by `cru-wedge-side` off `cru-day-gate`'s finding,
    // 2026-08-16). It said, in the present tense, that `cross_t.z == 0` is "a
    // real and named hole" where the `+z` line lies IN `t`'s own plane and the
    // count comes back perturbed laterally. **The configuration it describes
    // cannot occur here, and no such abstention is in the code.**
    //
    //   * `chart[t]` is the ARGMAX of `abs(faceCross[t])` and the mesh is then
    //     rotated so that axis becomes `+z`, so `cross_t.z` IS
    //     `faceCross[t][chart[t]]` - the LARGEST component in magnitude. It is
    //     zero if and only if the whole vector is zero, which is the ZERO-AREA
    //     arm below, not a separate one. On any face with area the sample's
    //     ray is never in the plane.
    //   * `kFaceLabelAbstain` has exactly TWO producers, `blindOnSheet[t]` and
    //     `zeroAreaFace[t]` (grep it: the `||` at the assignment is the whole
    //     list), and `boolean3.h`'s own header for the constant says "THERE ARE
    //     TWO CAUSES" and names those two.
    //
    // The measurement it carried was real when it was written - the paragraph
    // predates `c395a369`'s chart, when this function had a second keyed arm
    // with no rotation, and `33f48f8d` deleted that arm and kept the
    // paragraph. It is recorded here as history so the next lane does not go
    // looking for a live hole that the chart closed.
    //
    // AND THE SECOND ABSTENTION, WHICH IS THE SAME FACTOR AT ITS OWN LIMIT: a
    // face whose cross product is EXACTLY the zero vector. Then no axis has a
    // nonzero factor at all, and `wMinus` is not merely hard to compute - IT
    // DOES NOT EXIST, because a zero-area face has no two sides. The selector
    // still returns an axis (every comparison is `0 >= 0`), the own-face term
    // reads `0.0 > 0.0` = false, and the label collapses to the ambient winding
    // at the centroid - a fact about the SURROUNDINGS rather than about the
    // face. `ProtoFaceBitRetention` keeps at 1, so the face was kept exactly
    // where a face with area would be dropped and dropped exactly where one
    // would be kept: MEASURED on the last four faces of
    // `test/models/Havocglass8_left_degenerate.obj`, the complete K4 over four
    // collinear integer points, which the operator deleted along with its whole
    // component while reporting success. The corpus volume check cannot see
    // that, because a zero-area component has zero volume;
    // `AZeroAreaFaceIsRetainedByItsSurroundings` can.
    //
    // REMOVING such a face is NOT this rule's job and is not lost by
    // abstaining. `Impl(MeshGL64)` runs `CleanupTopology` at ingest and the
    // operator's tail runs `RemoveDegenerates`; the decimation in that tail is
    // Simplify's job. What reaches here is exactly the narrow class the
    // decimator cannot remove - a component in which EVERY triangle is
    // degenerate - and for that class the correct answer is to say nothing.
    std::vector<int> faceBlind(numTri, 0);
    std::vector<char> blindOnSheet(numTri, 0);
    std::vector<char> zeroAreaFace(numTri, 0);
    // THE OWN-DUPLICATE AUTHORITY, OR NOTHING. `ownDuplicate(t, g)` answers
    // "is face `g` a member of face `t`'s own exact-coincidence group" by
    // integer equality on the partition's representatives, and it is asked
    // FIRST at each of the three geometric sites below, ahead of the rounded
    // dot; the fourth site, the same-positions set-aside, reads it too. The
    // paragraph above says why a duplicate is not a second sheet;
    // `coincidentRep` in boolean3.h states the contract and the null case.
    //
    // THE SIZE CHECK IS A CONTRACT CHECK, NOT A TOLERANCE. The partition is one
    // entry per SOURCE FACE, so a view of any other length is not this mesh's
    // partition and is refused outright rather than indexed. With no partition
    // `rep` is null, `ownDuplicate` is constantly false, and every site below
    // reduces to the expression it had before this parameter existed.
    const int* rep = (coincidentRep != nullptr &&
                      coincidentRep->size() == numTri && numTri > 0)
                         ? coincidentRep->data()
                         : nullptr;
    const auto ownDuplicate = [rep](int t, int g) {
      return rep != nullptr && rep[t] == rep[g];
    };
    if (numTri > 0) {
      std::vector<vec3> faceCross(numTri);
      std::vector<vec3> mid(numTri);
      // THE CHART, PER FACE - the canary's own `nF[a]`. `Kernel02` only ever
      // shoots `+z`, so it is DEGENERATE for a face whose normal has no `z`:
      // the sample's line then lies IN the face's own plane. `a` is the axis
      // where the face's own cross product is LARGEST, which is nonzero on any
      // face WITH AREA - and that qualifier is a PRECONDITION, now checked one
      // line below rather than assumed. On a face with area the line is never
      // parallel to the face's plane and meets it at the sample alone. A
      // magnitude comparison choosing a CHART
      // is not an ordering authority: no structural question is decided by it,
      // and every value below is the same in every frame because the frames
      // are proper rotations of the coordinates.
      std::vector<int> chart(numTri, 2);
      for (size_t t = 0; t < numTri; ++t) {
        const vec3& a = in.vertPos_[in.halfedge_.Start(3 * t)];
        const vec3& b = in.vertPos_[in.halfedge_.Start(3 * t + 1)];
        const vec3& c = in.vertPos_[in.halfedge_.Start(3 * t + 2)];
        faceCross[t] = la::cross(b - a, c - a);
        // THE CENTROID OF THREE EQUAL VALUES IS THAT VALUE. On an axis where
        // the three corners are bit-identical the sample takes that coordinate
        // exactly; elsewhere it is the rounded mean, unchanged. The blinding
        // test below asks whether the sample lies EXACTLY in another face's
        // plane, and for a face lying in a coincident sheet the true centroid
        // does. But `(z + z + z) / 3` need not round back to `z`: for
        // `z = fl(1/11)` or `fl(0.1)` it is one ulp off, so the plane value is
        // nonzero, the face is not blinded, and it publishes a number for a
        // minus side that is not one number. Witness: the strip moved up by
        // `1/11`, `MoveOrderFixture.TheShiftedStripResolvesAtBothNumberings`,
        // whose bottom triangle `(V6, V5, V4)` is overlapped in its own plane
        // by the cap's other half: it published 2, step 5 then wrote 2 onto
        // the cap corner V5, and the walk read that label from both ends
        // differently at the two numberings. Unshifted, and at `z = 0.3`, the
        // mean rounds back and the face abstains.
        //   WHAT IT CHANGES: only a coordinate where the three stored corner
        // values are equal AND their rounded mean is not that value - a
        // provably wrong value replaced by the exact one, certified by
        // bit-equality of source coordinates. No arithmetic, no tolerance, and
        // symmetric in the corners, so no numbering reaches it.
        //   WHAT IT LEAVES: every other coordinate, including a face lying in a
        // TILTED coincident sheet, whose rounded centroid can miss the plane
        // the same way with nothing to certify the exact value. Not repaired.
        const auto mean3 = [](double p, double q, double r) {
          return p == q && q == r ? p : (p + q + r) / 3.0;
        };
        mid[t] = vec3(mean3(a.x, b.x, c.x), mean3(a.y, b.y, c.y),
                      mean3(a.z, b.z, c.z));
        const vec3 q = la::abs(faceCross[t]);
        // This selects the `Kernel02` query frame, rather than an in-plane
        // projection. Its fixed z/y/x priority binds a tied face to one query
        // frame; do not substitute the plane-chart convention.
        chart[t] = (q.z >= q.x && q.z >= q.y) ? 2 : (q.y >= q.x) ? 1 : 0;
        // THE PRECONDITION ABOVE, CHECKED AT THE SITE THAT CONSUMES IT. When
        // the cross product is exactly the zero vector there is no axis with a
        // nonzero factor: `chart` still returns z (both comparisons are
        // `0 >= 0`) and the own-face term below reads `0.0 > 0.0` = false, so
        // the label silently becomes the ambient winding at the centroid. Three
        // exact binary64 comparisons against zero on a value already in hand -
        // no band, no epsilon. `faceCross[t][chart[t]] == 0.0` is the same
        // test, because `chart` is the largest magnitude.
        zeroAreaFace[t] = (q.x == 0.0 && q.y == 0.0 && q.z == 0.0) ? 1 : 0;
      }
      // THE THREE FRAMES. `k` names which ORIGINAL axis the ray runs along.
      // Both permutations are CYCLIC, so each is a proper rotation - the
      // winding number, the orientation of every face and the sign of every
      // crossing are unchanged, and `Impl::Transform` carries the collider
      // through by `Collider::Transform` rather than rebuilding it, because an
      // axis permutation is axis-aligned.
      const mat3x4 frameOf[3] = {
          // a == 0: (x,y,z) -> (y,z,x), so the new `z` is the old `x`.
          mat3x4{vec3(0.0, 0.0, 1.0), vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0),
                 vec3(0.0)},
          // a == 1: (x,y,z) -> (z,x,y), so the new `z` is the old `y`.
          mat3x4{vec3(0.0, 1.0, 0.0), vec3(0.0, 0.0, 1.0), vec3(1.0, 0.0, 0.0),
                 vec3(0.0)},
          mat3x4(la::identity)};
      struct FaceQuery {
        double x;
        double y;
        double z;
        int face;
      };
      struct DepthGroup {
        double z;
        int all;
        int suffix;
      };
      // ONE MOVE IN EVERY FRAME. `SelfIntersect12` and chart 2 move `in` along
      // `Displacements(in)`. A rotated chart is the same solid in another
      // frame, so it moves along THOSE displacements permuted into the frame -
      // exact, since a permutation only reorders components. It must not
      // recompute them from `rotated`: `Impl::Transform` re-normalizes face
      // and vertex normals (`TransformNormals`), whose bits then differ from
      // `in`'s on a tilted face, and the rotated chart would decide its ties
      // against a different move of the mesh.
      const Vec<vec3> dispIn = Displacements(in);
      const SelfParts parts = SelfMoveParts(in);
      const auto toFrame = [](int a, vec3 d) {
        // `frameOf[a]` as a permutation: a == 0 is (y,z,x), a == 1 is (z,x,y).
        return a == 0 ? vec3(d.y, d.z, d.x) : a == 1 ? vec3(d.z, d.x, d.y) : d;
      };
      for (int a = 0; a < 3; ++a) {
        // The identity chart must BIND rather than copy - a ternary here would
        // materialize a whole extra `Impl` for the frame that needs none, on
        // every input including one with nothing to remove.
        Manifold::Impl rotated;
        if (a != 2) rotated = in.Transform(frameOf[a]);
        const Manifold::Impl& rot = a == 2 ? in : rotated;
        Vec<vec3> dispRot(dispIn.size());
        for (size_t v = 0; v < dispIn.size(); ++v)
          dispRot[v] = toFrame(a, dispIn[v]);
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
        // The rotated chart's moved solid IS chart 2's moved solid, permuted:
        // same tolerance, same vertex order, and every moved position the
        // permutation of `in`'s. A failure here means the frames move
        // different solids.
        DEBUG_ASSERT(
            rot.epsilon_ == in.epsilon_ && rot.NumVert() == in.NumVert(),
            logicErr, "a rotated label chart keeps the mesh's tie tolerance");
        if (a != 2) {
          const double t = TieTol(in, in);
          const Moved mIn = Moved::Self(in, t, dispIn, parts, 2);
          const Moved mRot = Moved::Self(rot, t, dispRot, parts, a);
          for (size_t v = 0; v < in.NumVert(); ++v)
            DEBUG_ASSERT(
                mRot[v] == toFrame(a, mIn[v]) && mRot.Rank(v) == mIn.Rank(v),
                logicErr,
                "a rotated label chart moves and orders the same "
                "solid as the identity chart");
        }
#endif

        std::vector<FaceQuery> query;
        std::vector<int> nonfiniteFace;
        for (size_t t = 0; t < numTri; ++t) {
          if (chart[t] != a) continue;
          const vec3 p =
              a == 2 ? mid[t] : la::mul(frameOf[a], vec4(mid[t], 1.0));
          if (!std::isfinite(p.x) || !std::isfinite(p.y) ||
              !std::isfinite(p.z)) {
            nonfiniteFace.push_back(static_cast<int>(t));
            continue;
          }
          query.push_back({p.x, p.y, p.z, static_cast<int>(t)});
        }

        // A non-finite derived centroid cannot enter a strict weak ordering.
        // Preserve the old query evaluation for those faces one by one.
        if (!nonfiniteFace.empty()) {
          Manifold::Impl ptImpl;
          ptImpl.vertPos_.resize(nonfiniteFace.size());
          ptImpl.vertNormal_.resize(nonfiniteFace.size(), vec3(0.0));
          ptImpl.epsilon_ = rot.epsilon_;
          for (size_t q = 0; q < nonfiniteFace.size(); ++q)
            ptImpl.vertPos_[q] =
                a == 2 ? mid[nonfiniteFace[q]]
                       : la::mul(frameOf[a], vec4(mid[nonfiniteFace[q]], 1.0));
          const double rotTol = TieTol(ptImpl, rot);
          const Moved still = Moved::Still(ptImpl);
          const Moved movedRot = Moved::Self(rot, rotTol, dispRot, parts, a);
          Kernel02<true, true> fallbackK02{ptImpl, rot, still, movedRot};
          auto fallbackRecorderf = [&](int q, int tri) {
            const int t = nonfiniteFace[q];
            if (tri == t) return;
            const auto [s02, z02] = fallbackK02(q, tri);
            if (!std::isfinite(z02)) return;
            // BLINDING SITE 3 OF 4 - the non-finite transformed centre. Four
            // sites write `blindOnSheet[t] = 1` and the own-duplicate authority
            // has to reach ALL of them, or a stack face reached through this
            // arm keeps the rounded answer while its siblings get the exact
            // one - one class, two mechanisms, which is the defect being
            // removed. This arm is the one nobody has shown reachable on
            // in-domain input, and it is repaired anyway: an unreachable arm
            // that disagrees with its two siblings is wrong on the day it
            // fires, and finding out then is the expensive way.
            if (!ownDuplicate(t, tri) &&
                PointInTrianglePlane(
                    mid[t], faceCross[tri],
                    in.vertPos_[in.halfedge_.Start(3 * tri)],
                    in.vertPos_[in.halfedge_.Start(3 * tri + 1)],
                    in.vertPos_[in.halfedge_.Start(3 * tri + 2)]))
              blindOnSheet[t] = 1;
            faceBlind[t] += s02;
          };
          auto fallbackRecorder = MakeSimpleRecorder(fallbackRecorderf);
          auto fallbackQuery = [&ptImpl, rotTol](int q) {
            return VerticalQueryBox(ptImpl.vertPos_[q], 2 * rotTol);
          };
          rot.collider_.Collisions<false>(
              fallbackRecorder, fallbackQuery,
              static_cast<int>(nonfiniteFace.size()), true);
        }

        if (query.empty()) continue;
        manifold::stable_sort(query.begin(), query.end(),
                              [](const FaceQuery& p, const FaceQuery& q) {
                                if (p.x != q.x) return p.x < q.x;
                                if (p.y != q.y) return p.y < q.y;
                                if (p.z != q.z) return p.z < q.z;
                                return p.face < q.face;
                              });
        std::vector<size_t> cohortBegin(1, 0);
        for (size_t q = 1; q < query.size(); ++q)
          if (query[q].x != query[q - 1].x || query[q].y != query[q - 1].y)
            cohortBegin.push_back(q);
        cohortBegin.push_back(query.size());

        // One unbounded line per exact binary64 projected cohort. The ray is
        // still traced all the way to positive infinity.
        const size_t numCohort = cohortBegin.size() - 1;
        Manifold::Impl lineImpl;
        lineImpl.vertPos_.resize(numCohort);
        lineImpl.vertNormal_.resize(numCohort, vec3(0.0));
        lineImpl.epsilon_ = rot.epsilon_;
        for (size_t cohort = 0; cohort < numCohort; ++cohort) {
          const FaceQuery& first = query[cohortBegin[cohort]];
          lineImpl.vertPos_[cohort] =
              vec3(first.x, first.y, -std::numeric_limits<double>::infinity());
        }
        const Moved profileMove =
            Moved::Self(rot, TieTol(lineImpl, rot), dispRot, parts, a);
        const Kernel02LineProfiles profile(lineImpl, rot, true, &profileMove,
                                           /*withDepthUnder=*/true);
        std::vector<int> eventByTri(numTri, -1);
        for (size_t cohort = 0; cohort < numCohort; ++cohort) {
          const size_t begin = cohortBegin[cohort];
          const size_t end = cohortBegin[cohort + 1];
          const size_t eventBegin = profile.Begin(cohort);
          const size_t eventEnd = profile.End(cohort);

          std::vector<DepthGroup> group;
          for (size_t e = eventBegin; e < eventEnd;) {
            const Kernel02LineProfiles::Event& first = profile.event[e];
            size_t next = e + 1;
            int all = first.s;
            while (next < eventEnd && profile.event[next].z == first.z) {
              all += profile.event[next].s;
              ++next;
            }
            group.push_back({first.z, all, 0});
            e = next;
          }
          int suffix = 0;
          for (size_t g = group.size(); g-- > 0;) {
            suffix += group[g].all;
            group[g].suffix = suffix;
          }
          for (size_t e = eventBegin; e < eventEnd; ++e)
            eventByTri[profile.event[e].tri] = static_cast<int>(e);

          // First reconstruct the ray count, including strict-above and exact
          // depth ties, then subtract each member's own structural crossing.
          for (size_t q = begin; q < end; ++q) {
            const int t = query[q].face;
            const int self = eventByTri[t];
            // THE SAMPLE'S OWN DEPTH IS THE PROFILE'S, NOT A SECOND ROUNDING OF
            // IT. `query[q].z` is the chart transform of the centroid,
            // `la::mul(frameOf[a], vec4(mid[t], 1.0))`; `profile.event[].z` is
            // `Kernel02LineProfiles`' own computation of where this cohort's
            // line meets the same triangle. The sample lies ON `t` by
            // construction, so those are ONE quantity down TWO rounded chains,
            // and every comparison below is against the profile's chain. Where
            // they disagree the face lands on the wrong side of its own events.
            //
            // MEASURED,
            // `MinReproWitness.TheSmallestUncutStackIsEightTriangles`'
            // eight-triangle stack of two exactly coincident leaning
            // tetrahedra: the slanted face's member depth read
            // `1.6666666666666667` and its own event `1.6666666666666665`, ONE
            // ULP apart. `upper_bound` then found nothing strictly above,
            // `equal->z == query[q].z` was false so the depth tie never
            // applied, and the face's OWN COINCIDENT STACK - both sheets, at
            // exactly the sample - was counted ZERO times. The producer
            // published 1 where two coincident copies make the winding `2 *
            // w_A`, a value in `{0, 2}` that can never be 1. Its sibling face
            // in the same cohort had the two chains agree to the bit, took the
            // tie, and abstained: the difference between handled and silently
            // wrong was one rounding.
            //
            // IT DELETES AN EVALUATION RATHER THAN ADDING A RULE. No epsilon,
            // no band, no snapping, no nearest-event decode and no test for a
            // coordinate being integral or dyadic - the second chain simply
            // stops being consulted about a quantity the first one owns. With
            // the depth comparison strict, the face's own event is at exactly
            // `sampleZ` and so is never counted above itself.
            //
            // THE FALLBACK IS THE PRESERVATION CLAUSE AND IT IS STRUCTURAL: a
            // face with no event of its own on its own cohort's line keeps
            // today's transformed centroid, so nothing outside the premise
            // moves.
            const double sampleZ = self >= 0 && profile.event[self].tri == t
                                       ? profile.event[self].z
                                       : query[q].z;
            const auto strict = std::upper_bound(
                group.begin(), group.end(), sampleZ,
                [](double z, const DepthGroup& g) { return z < g.z; });
            // THE EVENTS ABOVE, BY ROUNDED DEPTH. Two reads of the retired
            // exact `Shadows` tie stood here (owner ruling 2026-10-21,
            // upstream's tie mechanism is the mechanism): an event at EXACTLY
            // the sample's depth counted as above iff its face's normal
            // pointed up, and the sample's own face was then subtracted by the
            // same rule. The two cancel on the own face, so what the deletion
            // changed is OTHER faces at exactly the sample's depth - a
            // coincident sheet - which no longer count by that rule. The
            // paragraph below replaces it for the faces it reaches, with
            // upstream's move instead of a normal-direction rule of ours.
            faceBlind[t] = strict == group.end() ? 0 : strict->suffix;

            // WITHIN `TieTol` THE MOVE ORDERS THE SAMPLE AND ANOTHER FACE, NOT
            // ROUNDING (owner ruling 2026-11-08). An event within the line's
            // `TieTol` of the sample's depth, on a face that does not contain
            // the sample (`PointInTrianglePlane`) and is not the face's own
            // duplicate (`ownDuplicate`), counts as above exactly when
            // `TieSide` - `Shadows`' first two rungs - puts the face's own
            // depth below it. Membership is `abs(ev.z - sampleZ) <= tol`,
            // `Kernel02`'s own test. The search window is wider, a superset.
            //
            // IT IS A FACE-AGAINST-FACE ANALOG BUILT FROM UPSTREAM'S PIECES,
            // NOT `Kernel02`'S POINT DECISION ITSELF. The pieces are
            // upstream's: each face's depth on the still line as it is and as
            // moved
            // (`Event::under`, `Kernel02`'s own formula, so nothing here
            // evaluates a moved plane), upstream's `TieTol`, and the first two
            // rungs of `Shadows`, where the larger move is the upper one. The
            // sample sits on its own face, so it moves with that face, and the
            // face's own event supplies its pair. `Kernel02`'s point decision
            // reads the face under the MOVED vertex and has the vertex order as
            // a third rung, and neither exists for a sample that is not a
            // vertex. For two parallel faces - the twin class - the two agree,
            // because a flat face moves parallel to itself.
            //
            // WHY IT IS NEEDED. Two faces of two parts can be the same
            // triangle with one corner an ulp apart. At the sample the other
            // face is then a fraction of an ulp away, its rounded depth may
            // equal the sample's or fall on either side, and the sample is not
            // in its plane, so the face is not set aside either. Rounding then
            // decided whether that sheet counted, differently on the two
            // triangles of one wall: `sponge1.twin90` published 1 on two
            // faces whose minus side is at winding 2 (exact, test-side), kept
            // one triangle of each part on one wall, and raised
            // `kWholeEdgeInclusion`. Witness:
            // `TwinFaceDepth.TwoTetrahedraOneCornerAnUlpApartResolve`.
            //
            // WHAT IT LEAVES: a face that contains the sample (that is
            // blinding, below), my own duplicate (one sheet), a pair whose two
            // moves are EXACTLY equal (`TieSide` 0: the vertex order would
            // decide there, and no face-against-face form of it exists, so
            // rounding decides as before), a face whose own event is missing
            // from its line (no moved depth for the sample), and every
            // comparison outside `TieTol`. The equal-moves case is REACHABLE:
            // two same-facing parallel faces of one part an ulp apart take
            // identical outward moves. As a corpus fact, not a theorem, the
            // whole sweep reaches it 0 times in 893 comparisons within `TieTol`
            // (measured 2026-11-08), so it is left to rounding and named here
            // rather than asserted. The deleted 2026-10-21 read does not
            // come back: that read was our own normal-direction rule at exact
            // rounded ties, and this is upstream's move, over upstream's
            // tolerance.
            if (self >= 0 && profile.event[self].tri == t) {
              const vec2 own = profile.event[self].under;
              const auto zBelow = [](const Kernel02LineProfiles::Event& ev,
                                     double z) { return ev.z < z; };
              const size_t first =
                  std::lower_bound(profile.event.begin() + eventBegin,
                                   profile.event.begin() + eventEnd,
                                   sampleZ - 2 * profile.tol, zBelow) -
                  profile.event.begin();
              for (size_t e = first;
                   e < eventEnd &&
                   profile.event[e].z <= sampleZ + 2 * profile.tol;
                   ++e) {
                const Kernel02LineProfiles::Event& ev = profile.event[e];
                if (!(std::abs(ev.z - sampleZ) <= profile.tol)) continue;
                if (ev.tri == t || ownDuplicate(t, ev.tri)) continue;
                if (PointInTrianglePlane(
                        mid[t], faceCross[ev.tri],
                        in.vertPos_[in.halfedge_.Start(3 * ev.tri)],
                        in.vertPos_[in.halfedge_.Start(3 * ev.tri + 1)],
                        in.vertPos_[in.halfedge_.Start(3 * ev.tri + 2)]))
                  continue;
                const int side = TieSide(own[0], ev.under[0], own[1],
                                         ev.under[1], profile.tol);
                if (side == 0) continue;
                const bool roundedAbove = ev.z > sampleZ;
                const bool movedAbove = side < 0;
                if (movedAbove && !roundedAbove) faceBlind[t] += ev.s;
                if (!movedAbove && roundedAbove) faceBlind[t] -= ev.s;
              }
            }
          }

          // Exact-dot abstention is a separate operation in original
          // coordinates. Along one projected cohort it is monotone in depth.
          // If any premise needed by that search fails, scan every member with
          // the exact expression instead.
          for (size_t e = eventBegin; e < eventEnd; ++e) {
            const int tri = profile.event[e].tri;
            const double depthCoefficient = faceCross[tri][a];
            // The plane VALUE, whose sign orders the cohort by depth. The
            // exact-zero question this feeds is asked through
            // `PointInTrianglePlane` at the two sites that decide blinding, so
            // a centroid that is bit-identical to a corner of `tri` is scored
            // in the plane there even where this rounded value is not zero.
            auto planeValue = [&](size_t q) {
              const int t = query[q].face;
              return la::dot(faceCross[tri],
                             mid[t] - in.vertPos_[in.halfedge_.Start(3 * tri)]);
            };
            auto directScan = [&]() {
              for (size_t q = begin; q < end; ++q) {
                const int t = query[q].face;
                if (tri == t) continue;
                // BLINDING SITE 2 OF 4 - the direct-scan fallback, taken when
                // the depth coefficient is zero or any plane value is
                // non-finite. `tri == t` above already excludes the face from
                // blinding ITSELF; this excludes the faces that ARE that same
                // sheet, which is the same statement at multiplicity `m`. It is
                // asked ahead of the dot so that the answer does not depend on
                // whether the products happen to cancel.
                if (ownDuplicate(t, tri)) continue;
                if (PointInTrianglePlane(
                        mid[t], faceCross[tri],
                        in.vertPos_[in.halfedge_.Start(3 * tri)],
                        in.vertPos_[in.halfedge_.Start(3 * tri + 1)],
                        in.vertPos_[in.halfedge_.Start(3 * tri + 2)]))
                  blindOnSheet[t] = 1;
              }
            };

            bool fallback = depthCoefficient == 0.0 ||
                            !std::isfinite(depthCoefficient) ||
                            !std::isfinite(planeValue(begin)) ||
                            !std::isfinite(planeValue(end - 1));
            if (fallback) {
              directScan();
              continue;
            }

            size_t lo = begin;
            size_t hi = end;
            while (lo < hi) {
              const size_t m = lo + (hi - lo) / 2;
              const double value = planeValue(m);
              if (!std::isfinite(value)) {
                fallback = true;
                break;
              }
              const bool before =
                  depthCoefficient > 0.0 ? value < 0.0 : value > 0.0;
              if (before)
                lo = m + 1;
              else
                hi = m;
            }
            if (fallback) {
              directScan();
              continue;
            }
            while (lo < end) {
              const double value = planeValue(lo);
              if (!std::isfinite(value)) {
                fallback = true;
                break;
              }
              if (value != 0.0) break;
              const int t = query[lo].face;
              if (tri == t) {
                ++lo;
                continue;
              }
              // BLINDING SITE 1 OF 4 - the binary-search arm, and the one an
              // axis-aligned stack actually takes. This walk runs over the
              // samples whose plane value is EXACTLY zero, which at a
              // coincident stack is every member of the group by construction,
              // so without this line the whole group blinds itself and the face
              // that had a number publishes `kFaceLabelAbstain`. It is `++lo;
              // continue;` rather than `break;` because the run of exact zeros
              // can hold both duplicates and genuinely different sheets, and
              // the second kind must still blind.
              if (ownDuplicate(t, tri)) {
                ++lo;
                continue;
              }
              blindOnSheet[t] = 1;
              ++lo;
            }
            if (fallback) directScan();
          }
          for (size_t e = eventBegin; e < eventEnd; ++e)
            eventByTri[profile.event[e].tri] = -1;
        }
      }
      for (size_t t = 0; t < numTri; ++t) {
        // The face's own structural term remains separate from the shared
        // line profile and from self subtraction above.
        faceBlind[t] += faceCross[t][chart[t]] > 0.0 ? 1 : 0;
      }
    }
    // `kFaceLabelAbstain` - the ONE value the consumer must not act on. It is
    // not a decline: the consumer falls back to today's per-vertex answer,
    // which is total, and the operator's route is unchanged.
    // BLINDING SITE 4 OF 4 - A FACE ON ANOTHER FACE'S THREE POSITIONS IS SET
    // ASIDE, EXACTLY.
    //
    // Cause 1 above is a fact about the input whenever two faces occupy the
    // same three corner positions and are not one sheet: every point of one
    // lies on the other, so this face's sample is on a second sheet and its
    // minus side is not one cell. The three geometric sites above DETECT that
    // with a rounded plane value at the rounded centroid, and that test cannot
    // be trusted here in either direction. On two tetrahedra of two parts
    // sharing one face at bit-identical corners (`widemantissa.stack`), the
    // binary64 plane value reads zero at 22 significant bits and nonzero at 32
    // (pinned by `SamePositionSetAside` in b3_dyadic_dissect_test.cpp), and
    // nonzero at 22 too under a renumbering. Evaluated exactly, test-side and
    // once (not pinned), the true centroid is on the partner's plane and the
    // rounded centroid is off it at both widths - so an exact plane test on the
    // sample would miss as well, and the structural fact is what answers at all
    // of them. Missed, the face publishes the doubled stack's count, step 5
    // below copies it onto the corners of the uncut face, and the edges that
    // end there need the other wedge: `kSourceEdgeParity`.
    //
    // WHAT THIS ADDS: a face whose three positions, in any order, are another
    // face's three, where the other face is not its own duplicate
    // (`coincidentRep`) - a face of another part, or an opposite-facing face.
    // WHAT IT LEAVES ALONE: my own exact duplicates, which never set me aside
    // (cause 1's scope above), and every face that lies in another face's plane
    // without sharing all three positions, which the rounded test still decides
    // alone.
    //
    // REACH, MEASURED ON THIS RULE over the whole sweep with a scratch counter
    // (not committed): such faces occur on 67 poses; on 63 the rounded test
    // already sets every one of them aside, and this adds the set-aside on four
    // - two that stop failing `kSourceEdgeParity` and two that publish the same
    // solid as before. IN THE COMMITTED FIXTURES the class that changed is TWO
    // EXACT COPIES IN TWO PARTS - two coincident tetrahedra, the uncut doubled
    // stack and its rotation, the closed coincident rungs, the cut stack with
    // its cutter removed: each now resolves to one copy at its truth, where
    // before it published nothing or raised `kFaceBagFillsExactly`.
    //
    // WHAT IT CAN COST, and why that is not a decline today. A face of a
    // WITHIN-PART exact stack whose positions another class also holds is set
    // aside too, its stack goes unadjudicated, and the operator raises
    // `kCoincidentSheet`. The operator answers no within-part stack today - the
    // stack alone raises the uniform-stack oracle above - so no input that
    // answered stops answering. The witness is
    // `SamePositionSetAside.AWithinPartStackResolvesAloneAndHeldByAnotherPart`
    // in b3_dyadic_dissect_test.cpp: red today because neither arm resolves,
    // with a guard that the held arm resolves wherever the stack alone does.
    //
    // OWNER RULING, 2026-11-08: this set-aside step reaches across parts, and
    // only this step; the coincidence partition (`coincidentRep`) stays within
    // one part. Exact equality of stored positions through `samePositionRep`,
    // no arithmetic, and the same answer under any numbering. Null leaves the
    // rounded test alone, as before.
    const int* samePos = (samePositionRep != nullptr &&
                          samePositionRep->size() == numTri && numTri > 0)
                             ? samePositionRep->data()
                             : nullptr;
    // Without the duplicate partition every face is its own class, and my own
    // duplicates would set me aside - the opposite of cause 1's scope.
    DEBUG_ASSERT(samePos == nullptr || rep != nullptr, logicErr,
                 "the same-positions set-aside needs the duplicate partition");
    if (samePos != nullptr) {
      // Per same-position group: the first duplicate class seen, and whether
      // a second one is present. A face is set aside exactly when its group
      // holds a face of another class.
      std::vector<int> firstClass(numTri, -1);
      std::vector<char> twoClasses(numTri, 0);
      for (size_t t = 0; t < numTri; ++t) {
        const int g = samePos[t];
        const int c = rep != nullptr ? rep[t] : static_cast<int>(t);
        if (firstClass[g] < 0)
          firstClass[g] = c;
        else if (firstClass[g] != c)
          twoClasses[g] = 1;
      }
      for (size_t t = 0; t < numTri; ++t)
        if (twoClasses[samePos[t]]) blindOnSheet[t] = 1;
    }
    for (size_t t = 0; t < numTri; ++t)
      (*faceWMinus)[t] = (blindOnSheet[t] || zeroAreaFace[t])
                             ? kFaceLabelAbstain
                             : faceBlind[t];
  }

  // The constant is pinned where the count was taken: at the seed.
  std::vector<int> slide(numComponent);
  for (int k = 0; k < numComponent; ++k)
    slide[k] = other[k] - otherRun[seed[k]];
  for (size_t v = 0; v < in.NumVert(); ++v)
    out.wMinus[v] += slide[sheets.component[v]];

  // 5. THE MEASUREMENT WINS WHERE ONE EXISTS. A source vertex cornering a face
  //    that carries NO crossing record takes that face's own measured label
  //    instead of the tree integral above.
  //
  //    WHY IT IS SOUND AND NOT AN AGGREGATION OF TWO OPINIONS. On a face with
  //    no record on it and none on either of its three source edges, no other
  //    sheet meets the face at all, so the winding on the face's minus side is
  //    ONE number over the whole closed triangle - the number the per-face
  //    producer above measured at its centroid. A corner of such a face is
  //    therefore not "near" the measurement, it IS at it.
  //
  //    THE PREDICATE IS `ProtoFaceBitRetention`'s OWN `cut[t]`
  //    (`boolean_result.cpp`, read at the symbol): the pierced face of every
  //    record, plus the two faces of every recorded source edge, plus every
  //    face the producer abstained on. Two spellings of one question would be
  //    two mechanisms; this is deliberately the same four writes.
  //
  //    THE COMBINATION IS `any`, NOT `min`, AND THE REASON IS THE CONSUMERS'
  //    RATHER THAN AN ORDER STATISTIC. Two uncut faces at one vertex can carry
  //    DIFFERENT correct labels - they describe different WEDGES of material at
  //    one point ([[the-winding-outside-a-vertex-is-not-one-number]]), measured
  //    at `retess.pierce.r4.d0`'s `v34 = (1,1,2)`, where two faces of the plane
  //    `z = 2` read 1 and 2 and an independent near-corner probe agrees with
  //    each. So this is a PROJECTION of a wedge SET onto the one slot `Include`
  //    has, not a tie to break:
  //      * `Include(Plus(v), wMinus[v])` is `[wMinus[v] == 1]` (`shared.h`), a
  //        MEMBERSHIP question - "is any wedge here at winding exactly 1" - so
  //        `min` is wrong on a wedge set `{0,1}` and `max` on `{1,2}`;
  //      * the edge walk seeds at `Plus(startVert)` and wants the wedge beside
  //        the edge it walks, which no single value answers, and `any` returns
  //        a MEMBER of the wedge set exactly as `min` does.
  //    It is commutative and associative (if any argument is 1 the answer is 1,
  //    else it is the minimum, which is then never 1), so the visiting order of
  //    the faces does not reach the result.
  //    AT `level` k THE SAME ARGUMENT READS `k` FOR 1: the consumers ask
  //    `[wMinus == k]`, so the projection prefers the wedge at exactly `k`.
  //    NOT AN `i03` REPAIR: `ProtoFaceBitRetention` overwrites `i03` and its
  //    own vote is already an OR over the star, so `min` and `any` publish the
  //    same `i03` by construction. Measured over the whole 2,676-pose ledger,
  //    the two give the same odd source-edge and odd face-pair sets on every
  //    pose
  //    (`cru-scope-161`).
  //
  //    WHAT IT DOES NOT ANSWER: a vertex every one of whose faces is cut. That
  //    keeps the tree integral, which is what this rule's own fallback path is
  //    for, and it is not a decline - the propagation is total.
  if (faceWMinus != nullptr && !faceWMinus->empty()) {
    const size_t numTri = in.NumTri();
    std::vector<char> cut(numTri, 0);
    for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
      cut[selfX.p1q2[k][1]] = 1;
      const int e = selfX.p1q2[k][0];
      cut[e / 3] = 1;
      cut[in.halfedge_.Pair(e) / 3] = 1;
    }
    for (const EdgePairEvent& event : selfX.edgePair)
      for (const int edge : event.edges) {
        cut[edge / 3] = 1;
        cut[in.halfedge_.Pair(edge) / 3] = 1;
      }
    std::vector<int> measured(in.NumVert(), kFaceLabelAbstain);
    for (size_t t = 0; t < numTri; ++t) {
      if (cut[t]) continue;
      const int lab = (*faceWMinus)[t];
      if (lab == kFaceLabelAbstain) continue;
      for (int c = 0; c < 3; ++c) {
        int& m = measured[in.halfedge_.Start(3 * static_cast<int>(t) + c)];
        m = m == kFaceLabelAbstain         ? lab
            : (m == level || lab == level) ? level
                                           : std::min(m, lab);
      }
    }
    //    AND THE OVERWRITE IS RECORDED, per vertex, on
    //    `TwoSidedWinding::fromMeasurement`. The value written here answers a
    //    different question from the tree integral it replaces, so a consumer
    //    that needs the integral's own property - the driver's edge walk
    //    asserting `wMinus` is a POTENTIAL for its step cochain - has to be
    //    able to tell the two apart. It cannot be recovered from `wMinus`:
    //    both assignments draw from the same small set of values. Nothing in
    //    `LabelSides` reads this column; the one reader is `kEdgeWalkArrives`
    //    in `boolean_result.cpp`.
    // One measured number is not every edge's label where the edges differ.
    if (!out.startOffset.empty())
      for (size_t h = 0; h < numHalfedge; ++h)
        if (out.startOffset[h] != 0)
          measured[in.halfedge_.Start(h)] = kFaceLabelAbstain;
    for (size_t v = 0; v < in.NumVert(); ++v)
      if (measured[v] != kFaceLabelAbstain) {
        out.wMinus[v] = measured[v];
        out.fromMeasurement[v] = 1;
      }
  }

  // WHAT CHECKS THE PROPAGATION. Nothing here does, deliberately - a walk that
  // re-derived its own answer would be an oracle. The driver's edge walk
  // (`boolean_result.cpp`) starts at one end's label, steps by the crossing
  // signs and arrives at the other's, so ON A CYCLE it is exactly a
  // consistency check of this spanning-tree assignment, and it declines when
  // the two disagree. That is a well-formedness property of the crossing set,
  // and it is the falsifier this mechanism is graded by: after this commit the
  // reconciliation fires 0 times on the 750-pose family, against 647 before.
  //
  // LEVEL 1 OF THE REUSE HIERARCHY, CONSIDERED AND NOT TAKEN HERE.
  // `Winding03_` above is literally this algorithm with every edge weight
  // zero: it unites vertices across UNCUT edges, queries `Kernel02` at one
  // representative per region and floods the answer. Parameterizing it with a
  // weight functor would serve both callers from one implementation, and would
  // additionally let the shipped boolean query once per CONNECTED COMPONENT
  // instead of once per uncut region, since `xv12_.x12` already holds the signs
  // it would need. That is a real win and a real risk - it changes how many
  // `Kernel02` calls the shipped boolean makes, which is exactly what the
  // 15-row byte-identity gate pins - so it belongs to a deliberate follow-up
  // with its own gate rather than inside the fix for a 42% failure rate.

  return out;
}

// The parts are the connected components of the halfedge graph, ranked by
// each one's smallest vertex in (x, y, z, index) order. No arithmetic: a
// union-find over `halfedge_` and comparisons of stored coordinates. A
// coordinate order may break this tie because none is computed at it (owner
// ruling 2026-09-07, preamble 8.858327). Where two parts share their smallest
// vertex position, the vertex index decides, so that one case is not
// renumbering-invariant (an open question for the owner, not changed here).
// The position rank (the move's vertex order) is the same (x, y, z) order
// without the index, so two vertices at one position share a rank.
SelfParts SelfMoveParts(const Manifold::Impl& in) {
  const int n = in.NumVert();
  std::vector<int> parent(n);
  std::iota(parent.begin(), parent.end(), 0);
  const auto find = [&](int x) {
    while (parent[x] != x) x = parent[x] = parent[parent[x]];
    return x;
  };
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const int a = in.halfedge_.Start(h), b = in.halfedge_.End(h);
    if (a >= 0 && b >= 0) parent[find(a)] = find(b);
  }
  const auto less = [&](int a, int b) {
    const vec3 p = in.vertPos_[a], q = in.vertPos_[b];
    if (p.x != q.x) return p.x < q.x;
    if (p.y != q.y) return p.y < q.y;
    if (p.z != q.z) return p.z < q.z;
    return a < b;
  };
  std::vector<int> smallest(n, -1);
  for (int v = 0; v < n; ++v) {
    int& s = smallest[find(v)];
    if (s < 0 || less(v, s)) s = v;
  }
  std::vector<int> roots;
  for (int v = 0; v < n; ++v)
    if (find(v) == v) roots.push_back(v);
  std::sort(roots.begin(), roots.end(),
            [&](int a, int b) { return less(smallest[a], smallest[b]); });
  std::vector<int> rankOfRoot(n, 0);
  for (size_t r = 0; r < roots.size(); ++r)
    rankOfRoot[roots[r]] = static_cast<int>(r);
  SelfParts out;
  out.count = static_cast<int>(roots.size());
  out.rank.resize(n);
  for (int v = 0; v < n; ++v) out.rank[v] = rankOfRoot[find(v)];
  // The vertex order: the dense rank of each position, by value alone.
  const auto positionLess = [&](int a, int b) {
    const vec3 p = in.vertPos_[a], q = in.vertPos_[b];
    if (p.x != q.x) return p.x < q.x;
    if (p.y != q.y) return p.y < q.y;
    return p.z < q.z;
  };
  std::vector<int> byPosition(n);
  std::iota(byPosition.begin(), byPosition.end(), 0);
  std::sort(byPosition.begin(), byPosition.end(), positionLess);
  out.positionRank.resize(n);
  int distinct = 0;
  for (int i = 0; i < n; ++i) {
    if (i > 0 && positionLess(byPosition[i - 1], byPosition[i])) ++distinct;
    out.positionRank[byPosition[i]] = distinct;
  }
  return out;
}

struct SelfPartWinding::State {
  const Manifold::Impl& in;
  const SelfParts& parts;
  double tol;
  Moved moved;
};

SelfPartWinding::SelfPartWinding(const Manifold::Impl& in,
                                 const SelfParts& parts) {
  const double tol = TieTol(in, in);
  state_ = std::make_unique<State>(
      State{in, parts, tol, Moved::Self(in, tol, Displacements(in), parts, 2)});
}

SelfPartWinding::~SelfPartWinding() = default;

int SelfPartWinding::operator()(int vert, int part) const {
  const State& st = *state_;
  Kernel02<true, true> k02{st.in, st.in, st.moved, st.moved};
  int w = 0;
  auto recorderf = [&](int, int tri) {
    if (st.parts.rank[st.in.halfedge_.Start(3 * tri)] != part) return;
    const auto [s02, z02] = k02(vert, tri);
    if (std::isfinite(z02)) w += s02;
  };
  auto recorder = MakeSimpleRecorder(recorderf);
  auto f = [&](int) {
    return VerticalQueryBox(st.in.vertPos_[vert], 2 * st.tol);
  };
  st.in.collider_.Collisions<false>(recorder, f, 1, false);
  return w;
}

// THE ONE-OPERAND CROSSING LIST. Where this mesh's own edges cut its own
// faces, in ONE index space - `Intersections`' `p1q2` holds (halfedge, face)
// pairs of the same mesh rather than one of each operand.
//
// It is `Intersect12_` with two template arguments changed and nothing else:
// the same collider traversal, the same `Kernel12` cascade, the same sort. The
// two arguments are the whole difference between a cross-mesh crossing list and
// a self one, which is why this is a parameterization rather than a second
// producer of the same fact.
//
//   * `DistinctSourcePairs` drops the pairs that only meet in shared source
//     geometry. A cross-mesh run never sees one; a self run sees one for every
//     face touching the edge, and no tie policy can decide them because there
//     is nothing to decide - see the policy's own comment.
//   * ONE MOVE, AND EACH PART TAKES ONE OPERAND'S. Upstream's `Boolean3`
//     gives its operands DIFFERENT moves - `Moved::P` and `Moved::Q`, P's an
//     eighth further and shifted - "so that where faces of P and Q coincide,
//     P's is the outer one". `Moved`'s own comment says what the moves are
//     for: "The moves are one real configuration, so all the ties are decided
//     alike." One mesh has one real configuration only if each of its vertices
//     moves ONCE, so both sides of every comparison take the SAME
//     `Moved::Self(in, tol)`; and within it each connected PART takes the
//     pair's arithmetic by its rank (see `Moved::Self`), so a tie between two
//     parts is decided by their relative motion exactly as a tie between P and
//     Q is. Two vertices of ONE part whose displacements agree still move
//     alike, and there `Shadows` reads the move's vertex order, each vertex's
//     position rank (see `Moved::Self`): every comparison the move leaves
//     exactly tied is decided by one configuration of the same solid, the
//     lowest-ranked vertex that enters deciding, so two kernel calls that
//     compare the same two values in opposite roles answer oppositely. Where
//     the two values share that vertex's rank on opposite sides (vertices at
//     one position, for one), `Shadows` answers false both ways, as
//     upstream's own comment says equal moves do. Owner rulings 2026-10-21
//     (upstream's mechanism is the mechanism), 2026-10-22 (the per-part pair,
//     our rank choosing roles, is that mechanism; the forward order) and
//     2026-10-29 (the vertex order, one corner at a time, consulted only at an
//     exact tie, and reaching upstream's degenerate fallbacks there).
//
// `forward` is `true` and means nothing here - there is no second operand to be
// walking - so every pair is stored (halfedge, face) in that order, which is
// what `SelfKeyOrder` (shared.h) and the driver's `AddNewEdgeVerts` call
// expect.
Intersections SelfIntersect12(const Manifold::Impl& in,
                              ExecutionContext::Impl* ctx) {
  const Moved moved = Moved::Self(in, TieTol(in, in));
  return Intersect12_<true, true, DistinctSourcePairs>(in, in, moved, moved,
                                                       ctx);
}

std::vector<RayHit> Manifold::Impl::RayCast(vec3 origin, vec3 endpoint) const {
  ZoneScoped;
  if (IsEmpty()) return {};
  if (!la::all(la::isfinite(origin)) || !la::all(la::isfinite(endpoint))) {
    return {};
  }
  const vec3 dir = endpoint - origin;
  if (la::dot(dir, dir) == 0.0) return {};

  // Build a minimal single-edge Impl representing the ray segment.
  // Kernel12 treats inA as an edge mesh. Halfedges derives endVert from the
  // next edge in a triangle, so this helper uses a padded degenerate face:
  // edge 0 is the forward ray, edge 1 is its reverse, and edge 2 only closes
  // the local storage loop. Moved::Still leaves the ray unperturbed, so no
  // query normals are needed; consistency at shared edges/vertices depends
  // entirely on the mesh's own normals.
  Impl rayImpl;
  rayImpl.epsilon_ = epsilon_;  // same tie tolerance as the booleans
  rayImpl.vertPos_.resize(2);
  rayImpl.vertPos_[0] = origin;
  rayImpl.vertPos_[1] = endpoint;
  rayImpl.halfedge_.resize(3);
  rayImpl.halfedge_.Set(0, 0, 1, 0);  // forward: vert 0 → 1
  rayImpl.halfedge_.Set(1, 1, 0, 0);  // backward: vert 1 → 0
  rayImpl.halfedge_.Set(2, -1, -1, 0);

  // expandP=false and Moved::Still keep the ray-side perturbation zero.
  // forward=true means we project along +Z for the lower-dimensional
  // kernel cascade (Shadow01 → Kernel02 → Kernel11 → Kernel12).
  const Moved still = Moved::Still(rayImpl);
  const Moved moved = Moved::Queried(*this, epsilon_);
  Kernel02<false, true> k02{rayImpl, *this, still, moved};
  Kernel11<false> k11{rayImpl, *this, still, moved};
  Kernel12<false, true> k12{rayImpl, *this, k02, k11};

  // Use the component with largest magnitude for stable t computation.
  const vec3 absDir = la::abs(dir);
  const int tAxis = absDir.x > absDir.y && absDir.x > absDir.z ? 0
                    : absDir.y > absDir.z                      ? 1
                                                               : 2;

  // Keep the internal triangle index alongside each hit to break distance
  // ties, then drop it, since it isn't the triangle order of GetMeshGL.
  std::vector<std::pair<int, RayHit>> triHits;
  // Query the BVH with the ray's AABB.
  const Box rayBox(la::min(origin, endpoint) - epsilon_,
                   la::max(origin, endpoint) + epsilon_);
  auto recorderf = [&](int /*queryIdx*/, int tri) {
    const auto [s, v] = k12(0, tri);  // halfedge 0 vs triangle tri
    if (s != 0 && std::isfinite(v.x)) {
      // v is the 3D intersection point computed by Kernel12.
      // Compute parametric t ∈ [0,1] along the ray segment.
      const double t = (v[tAxis] - origin[tAxis]) / dir[tAxis];
      if (t >= 0.0 && t <= 1.0) {
        // Kernel12's sign is negative where the ray enters the solid.
        const TriRef& ref = meshRelation_.triRef[tri];
        triHits.push_back({tri,
                           {static_cast<uint32_t>(ref.originalID),
                            static_cast<uint32_t>(std::max(ref.faceID, 0)), t,
                            v, faceNormal_[tri], -s}});
      }
    }
  };
  auto recorder = MakeSimpleRecorder(recorderf);
  // For an axis-aligned segment the box already gives an exact traversal.
  // Other finite directions use a segment test to prune the wide box of an
  // oblique ray. Kernel12 still determines every hit and its tie-breaking.
  const int movingAxes = (dir.x != 0.0) + (dir.y != 0.0) + (dir.z != 0.0);
  if (movingAxes <= 1 || !la::all(la::isfinite(dir))) {
    auto f = [&rayBox](int) { return rayBox; };
    collider_.Collisions<false>(recorder, f, 1, false);
  } else {
    const collider_internal::SegmentQuery query{rayBox, origin, dir, epsilon_};
    auto f = [&query](int) { return query; };
    collider_.Collisions<false>(recorder, f, 1, false);
  }

  // Break distance ties by triangle so the order doesn't depend on the
  // std::sort implementation, e.g. for canceling hits at a grazed vertex.
  std::sort(triHits.begin(), triHits.end(), [](const auto& a, const auto& b) {
    return a.second.distance != b.second.distance
               ? a.second.distance < b.second.distance
               : a.first < b.first;
  });
  std::vector<RayHit> hits;
  hits.reserve(triHits.size());
  for (const auto& triHit : triHits) hits.push_back(triHit.second);
  return hits;
}

// THE FUSE'S OWN QUESTION, ASKED THROUGH THE ADMISSION'S PREDICATE SO THERE IS
// ONE IMPLEMENTATION OF IT. `COPLANAR-REPRESENT-DESIGN.md` 2.6 states the
// contact as NOT SEPARATED, and 2.7 scopes it to the ANTI-PARALLEL facing;
// `CoplanarContactAdmission` already carries both and is what let the candidate
// pair reach the kernel in the first place. This asks it about ONE of the
// edge's two faces instead of about the pair.
//
// WHY THE DISTINCTION IS LOAD BEARING, measured on the slit ring: the vertical
// edge at the slit's tip is shared by a SLIT WALL and by the ring's own HOLE
// WALL, and both lie exactly in the contact plane. The hole wall is on the far
// side of that edge's line - it abuts the contact and does not overlap it - so
// reading the edge's coplanarity as the FACE's contact made the hole wall a
// partner of the slit wall, and the fuse then stood down on a witness it
// answers correctly.
bool CoplanarContactFace(const Manifold::Impl& in, int he, int face,
                         CoplanarContactFacing facing) {
  const vec3 sPos = in.vertPos_[in.halfedge_.Start(he)];
  const vec3 ePos = in.vertPos_[in.halfedge_.End(he)];
  vec3 cPos[3];
  for (const int i : {0, 1, 2})
    cPos[i] = in.vertPos_[in.halfedge_.Start(3 * face + i)];
  return (CoplanarContactAdmission::ContactMask(in, he, face, sPos, ePos, cPos,
                                                facing) &
          1) != 0;
}

}  // namespace manifold
