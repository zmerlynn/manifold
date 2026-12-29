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

#include <numeric>
#include <set>

#include "arrangement.h"
#include "boolean2.h"
#include "manifold/polygon.h"

// A loft is made of steps, each from one profile to the next. A step pairs up
// the outlines of both profiles from the outside in, so holes only go to holes
// of the same part. It connects the points of each pair with triangles, by the
// cheapest path around both. This path comes from dynamic programming, like in
// Fuchs, Kedem and Uselton, "Optimal surface reconstruction from planar
// contours" (1977). An outline that becomes several ones is connected to each
// of them, and one without a partner ends in a tip on the way.
//
// These surfaces are closed, but they can cross themselves and each other. The
// solid is where they wind around a point more than zero times, like in Sweep.

namespace {
using namespace manifold;
using namespace manifold::arrangement;

// An outline. Its center and mean distance from there are averages along its
// edges, so they don't depend on how finely it's divided.
struct Contour {
  SimplePolygon points;
  std::vector<int> verts;
  vec2 center = vec2(0.0);
  double radius = 0;
  bool isHole = false;
  // The smallest outline around it, or -1, and how many there are
  int parent = -1;
  int depth = 0;

  void Measure() {
    double length = 0, sumSq = 0;
    vec2 sum(0.0);
    const size_t n = points.size();
    for (size_t i = 0; i < n; ++i) {
      const vec2 a = points[i] - points[0];
      const vec2 b = points[(i + 1) % n] - points[0];
      const double l = la::length(b - a);
      length += l;
      sum += l * (a + b) / 2.0;
      sumSq += l * (la::dot(a, a) + la::dot(a, b) + la::dot(b, b)) / 3;
    }
    if (length > 0) {
      sum /= length;
      radius = std::sqrt(std::max(0.0, sumSq / length - la::length2(sum)));
    }
    center = points[0] + sum;
  }
};
using Profile = std::vector<Contour>;

// The solid where closed triangle meshes wind around a point more than zero
// times
class Winding : public WindingArrangement {
 public:
  Winding(const Impl& none, const std::vector<vec3>& pos,
          const std::vector<ivec3>& tris)
      : WindingArrangement(none, nullptr) {
    Box box;
    for (const vec3& p : pos) box.Union(p);
    SetGrid(box.Size() / 2.0);
    const auto round = [](double x) { return std::round(x); };
    offset_ = la::apply(round, box.Center() / grid_) * grid_;
    for (const vec3& p : pos)
      pos_.push_back(la::apply(round, (p - offset_) / grid_));
    // Opposite triangles cancel, like those in the profile between two steps.
    for (const ivec3& t : tris) {
      const int first = la::argmin(t);
      const int a = t[first], b = t[(first + 1) % 3], c = t[(first + 2) % 3];
      const auto opposite = tris_.find({a, c, b});
      if (opposite != tris_.end())
        tris_.erase(opposite);
      else
        tris_.insert({a, b, c});
    }
  }

 private:
  std::vector<vec3> pos_;
  std::multiset<std::array<int, 3>> tris_;

  void MakeFacets() override {
    std::vector<Outline> list;
    for (const auto& t : tris_) {
      Outline facet = {3};
      facet.source.tri = 0;
      for (const int i : {0, 1, 2}) {
        facet.corner[i] = pos_[t[i]];
        facet.verts[i] = {t[i], 0};
      }
      AddOutline(facet, list);
    }
    SetFacets(Vec<Outline>(list));
  }
};

class Lofter {
 public:
  Lofter(const std::vector<Polygons>& profiles,
         const std::vector<mat3x4>& poses)
      : poses_(poses) {
    for (size_t k = 0; k < profiles.size(); ++k) {
      const double area = TotalSignedArea(profiles[k]);
      Profile out;
      for (const SimplePolygon& c : profiles[k]) {
        if (c.empty()) continue;
        out.push_back({c});
        if (area < 0)
          std::reverse(out.back().points.begin(), out.back().points.end());
        out.back().isHole = SignedArea(out.back().points) < 0;
      }
      SetParents(out);
      for (Contour& contour : out) {
        // Points at the same place are one, also where a pose makes a tip.
        SimplePolygon& c = contour.points;
        const auto place = [&](vec2 p) { return poses[k] * vec4(p, 0.0, 1.0); };
        const auto isSame = [&](vec2 p, vec2 q) {
          return place(p) == place(q);
        };
        c.erase(std::unique(c.begin(), c.end(), isSame), c.end());
        while (c.size() > 1 && isSame(c[0], c.back())) c.pop_back();
        for (const vec2& p : c) {
          contour.verts.push_back(pos_.size());
          pos_.push_back(place(p));
          box_.Union(pos_.back());
        }
        contour.Measure();
      }
      profiles_.push_back(out);
    }
    epsilon_ = Impl().relPrecision_ * box_.Scale();
  }

  size_t NumVert() const { return pos_.size(); }

  bool IsFinite() const {
    return std::all_of(pos_.begin(), pos_.end(),
                       [](vec3 v) { return la::all(la::isfinite(v)); });
  }

  // Adds the solids that the loft is the union of. Returns false if the plane
  // of one profile cuts through the other.
  bool Run(std::vector<Manifold>& solids) {
    for (size_t k = 0; k + 1 < profiles_.size(); ++k)
      if (!profiles_[k].empty() && !profiles_[k + 1].empty() &&
          !AddStep(k, solids))
        return false;
    AddSolid(tris_, solids);
    return true;
  }

 private:
  const std::vector<mat3x4>& poses_;
  std::vector<Profile> profiles_;
  std::vector<vec3> pos_;
  std::vector<ivec3> tris_;  // of all steps between points that are close
  Box box_;
  double epsilon_;

  // A pair of outlines, one of which can be the tip where the other one ends
  struct Pair {
    Contour contour[2];
    bool isTip[2] = {false, false};
    int depth;
  };

  static void SetParents(Profile& profile) {
    const int n = profile.size();
    const auto part = [&](int i) {
      SimplePolygon c = profile[i].points;
      if (profile[i].isHole) std::reverse(c.begin(), c.end());
      return c;
    };
    std::vector<double> area;
    std::vector<Rect> box(n);
    for (int i = 0; i < n; ++i) {
      area.push_back(SignedArea(part(i)));
      for (const vec2& v : profile[i].points) box[i].Union(v);
    }
    for (int i = 0; i < n; ++i) {
      int& parent = profile[i].parent;
      for (int j = 0; j < n; ++j)
        if (area[j] > area[i] && profile[j].isHole != profile[i].isHole &&
            (parent < 0 || area[j] < area[parent]) &&
            box[j].DoesOverlap(box[i]) &&
            TotalSignedArea(Boolean2D({part(i)}, {part(j)},
                                      OpType::Intersect)) > area[i] / 2)
          parent = j;
    }
    for (Contour& c : profile)
      for (int i = c.parent; i >= 0; i = profile[i].parent) ++c.depth;
  }

  void AddSolid(const std::vector<ivec3>& tris,
                std::vector<Manifold>& solids) const {
    if (tris.empty()) return;
    const Impl none;
    Impl out;
    Winding(none, pos_, tris).Run(out);
    solids.push_back(Manifold::FromImpl(std::make_shared<Impl>(out)));
  }

  bool AddStep(size_t k, std::vector<Manifold>& solids) {
    Profile p[2] = {profiles_[k], profiles_[k + 1]};
    // The height of each profile over the plane of the other one
    const vec2 height[2] = {Heights(k + 1, p[0]), Heights(k, p[1])};
    const auto isCut = [&](vec2 h) {
      return h[0] < -epsilon_ && h[1] > epsilon_;
    };
    if (isCut(height[0]) && isCut(height[1])) return false;
    // A step within a plane adds nothing.
    if (la::maxelem(la::abs(height[0])) <= epsilon_ &&
        la::maxelem(la::abs(height[1])) <= epsilon_)
      return true;
    // More than zero if a profile is seen from the front
    const double facing[2] = {height[1][0] + height[1][1],
                              -height[0][0] - height[0][1]};
    mat3x4 pose[2] = {poses_[k], poses_[k + 1]};
    const bool isOpposite = facing[0] * facing[1] < 0;
    if (isOpposite) Mirror(pose[0], pose[1], p[1]);
    // Whether the triangles have to be turned to face outward
    const bool isBack = facing[0] < 0 || (facing[0] == 0 && facing[1] < 0);
    // A single point is the tip of all outlines.
    for (const int s : {0, 1}) {
      if (p[s].size() > 1 || p[s][0].points.size() > 1) continue;
      const Contour tip = p[s][0];
      p[s] = p[1 - s];
      for (Contour& c : p[s]) {
        c.points = tip.points;
        c.verts = tip.verts;
        c.Measure();
      }
    }
    std::vector<Pair> pairs;
    const bool isSimple = FindPairs(p, pose, {-1, -1}, 0, pairs);
    // Two parts can't be on different sides of the other profile.
    for (const Pair& pair : pairs) {
      const vec2 h[2] = {Heights(k + 1, {pair.contour[0]}),
                         Heights(k, {pair.contour[1]})};
      if (pair.depth == 0 && ((h[1][0] + h[1][1]) * facing[0] < 0 ||
                              (h[0][0] + h[0][1]) * facing[1] > 0))
        return false;
    }
    std::vector<ivec3> tris;
    if (isSimple) {
      for (const int s : {0, 1}) AddCap(p[s], s == 1, tris);
      bool isClose = true;
      for (const Pair& pair : pairs)
        isClose &= AddBand(pair.contour[0], pair.contour[1], tris);
      if (isBack) Flip(tris);
      // Only what is inside out could cancel a part of another step.
      if (isClose)
        tris_.insert(tris_.end(), tris.begin(), tris.end());
      else
        AddSolid(tris, solids);
      return true;
    }
    // Outlines of the same depth overlap where one becomes several.
    Manifold solid;
    for (int depth = 0;; ++depth) {
      tris.clear();
      for (const Pair& pair : pairs) {
        if (pair.depth != depth) continue;
        for (const int s : {0, 1})
          if (!pair.isTip[s]) AddCap({pair.contour[s]}, s == 1, tris);
        AddBand(pair.contour[0], pair.contour[1], tris);
      }
      if (tris.empty()) break;
      if (isBack != (depth % 2 == 1)) Flip(tris);
      std::vector<Manifold> layer;
      AddSolid(tris, layer);
      if (layer.empty()) continue;
      solid = depth % 2 == 0 ? solid + layer[0] : solid - layer[0];
    }
    solids.push_back(solid.AsOriginal());
    return true;
  }

  // Pairs up the outlines within two others that are a pair, or the outermost
  // ones for -1, and then what is within them. The closest ones are pairs, if
  // those around them had the same place and size. Those that are left over go
  // to the closest one, too. If one side has none, those of the other one end
  // in a tip. Returns whether no outline has more than one partner.
  bool FindPairs(const Profile (&p)[2], const mat3x4 (&pose)[2], ivec2 parent,
                 int depth, std::vector<Pair>& out) {
    std::vector<int> index[2];
    vec2 center[2] = {vec2(0.0), vec2(0.0)};
    double size[2] = {0, 0};
    for (const int s : {0, 1}) {
      Rect box;
      for (int i = 0; i < static_cast<int>(p[s].size()); ++i) {
        if (p[s][i].parent == parent[s]) index[s].push_back(i);
        if (parent[s] < 0 || i == parent[s])
          for (const vec2& v : p[s][i].points) box.Union(v);
      }
      center[s] = box.Center();
      size[s] = la::length(box.Size());
    }
    const int n = index[0].size(), m = index[1].size();
    if (n + m == 0) return true;
    if (n == 0 || m == 0) {
      const int s = n == 0 ? 1 : 0;
      for (const int i : index[s]) {
        const Contour& c = p[s][i];
        // The same place in the other outline, three quarters of the way
        const bool hasOther = parent[1 - s] > -2 && size[s] > 0;
        const vec2 other =
            hasOther ? (c.center - center[s]) * (size[1 - s] / size[s]) +
                           center[1 - s]
                     : c.center;
        const vec3 tip = la::lerp(pose[s] * vec4(c.center, 0.0, 1.0),
                                  pose[1 - s] * vec4(other, 0.0, 1.0), 0.75);
        Pair pair;
        pair.depth = depth;
        pair.contour[s] = c;
        pair.contour[1 - s] = {{c.center}, {static_cast<int>(pos_.size())}};
        pair.isTip[1 - s] = true;
        pos_.push_back(tip);
        out.push_back(pair);
        FindPairs(p, pose, s == 0 ? ivec2(i, -2) : ivec2(-2, i), depth + 1,
                  out);
      }
      return true;
    }
    const auto distance = [&](ivec2 x) {
      vec3 at[2];
      for (const int s : {0, 1}) {
        const Contour& c = p[s][index[s][x[s]]];
        at[s] =
            vec3(c.center - center[s], c.radius) / (size[s] > 0 ? size[s] : 1);
      }
      return la::length2(at[0] - at[1]);
    };
    std::vector<ivec2> all, pairs;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < m; ++j) all.push_back({i, j});
    std::stable_sort(all.begin(), all.end(), [&](ivec2 x, ivec2 y) {
      return distance(x) < distance(y);
    });
    std::vector<bool> isUsed[2] = {std::vector<bool>(n), std::vector<bool>(m)};
    for (const bool isLeft : {false, true})
      for (const ivec2& x : all) {
        const bool used0 = isUsed[0][x[0]], used1 = isUsed[1][x[1]];
        if (isLeft ? used0 && used1 : used0 || used1) continue;
        isUsed[0][x[0]] = isUsed[1][x[1]] = true;
        pairs.push_back(x);
      }
    bool isSimple = n == m;
    for (const ivec2& x : pairs) {
      const ivec2 i(index[0][x[0]], index[1][x[1]]);
      out.push_back({{p[0][i[0]], p[1][i[1]]}, {false, false}, depth});
      isSimple &= FindPairs(p, pose, i, depth + 1, out);
    }
    return isSimple;
  }

  static void Flip(std::vector<ivec3>& tris) {
    for (ivec3& t : tris) std::swap(t[1], t[2]);
  }

  vec3 Normal(size_t k) const {
    return SafeNormalize(la::cross(poses_[k][0], poses_[k][1]));
  }

  // The least and most height of a profile over the plane of pose k
  vec2 Heights(size_t k, const Profile& profile) const {
    vec2 out(std::numeric_limits<double>::infinity(),
             -std::numeric_limits<double>::infinity());
    for (const Contour& c : profile)
      for (const int v : c.verts) {
        const double height = la::dot(Normal(k), pos_[v] - poses_[k][3]);
        out = {std::min(out[0], height), std::max(out[1], height)};
      }
    return out;
  }

  // Turns a profile and its pose to what is seen from the back: mirrored along
  // the axis that leaves less of a turn from the other pose, and so that it
  // lies the same way in 2D as in space
  static void Mirror(const mat3x4& from, mat3x4& to, Profile& b) {
    const auto along = [&](int axis) {
      return la::dot(SafeNormalize(from[axis]), SafeNormalize(to[axis]));
    };
    const int axis = along(0) <= along(1) ? 0 : 1;
    const vec3 dir = to[axis];
    const double shift = la::dot(from[3] - to[3], dir) / la::dot(dir, dir);
    to[3] += shift * dir;
    to[axis] = -dir;
    for (Contour& c : b) {
      for (vec2& v : c.points) v[axis] = shift - v[axis];
      std::reverse(c.points.begin(), c.points.end());
      std::reverse(c.verts.begin(), c.verts.end());
      c.Measure();
    }
  }

  static void Add(int v0, int v1, int v2, std::vector<ivec3>& tris) {
    if (v0 != v1 && v1 != v2 && v2 != v0) tris.push_back({v0, v1, v2});
  }

  static void AddCap(const Profile& p, bool isEnd, std::vector<ivec3>& tris) {
    PolygonsIdx polys;
    for (const Contour& c : p) {
      if (c.points.size() < 3) continue;
      polys.push_back({});
      for (size_t i = 0; i < c.points.size(); ++i)
        polys.back().push_back({c.points[i], c.verts[i]});
      if (p.size() == 1 && c.isHole)
        std::reverse(polys.back().begin(), polys.back().end());
    }
    const bool isFlipped = isEnd == (p.size() == 1 && p[0].isHole);
    for (const ivec3& t : TriangulateIdx(polys))
      isFlipped ? Add(t[0], t[2], t[1], tris) : Add(t[0], t[1], t[2], tris);
  }

  // Closes the gap between two outlines, after moving them to the same place
  // and size. A step along one or both of them costs what they differ in
  // direction and length, and how far they are apart. If they hardly
  // differ, the same points are pairs.
  bool AddBand(const Contour& a, const Contour& b,
               std::vector<ivec3>& tris) const {
    const int n = a.points.size(), m = b.points.size();
    const auto normal = [](const Contour& c) {
      SimplePolygon out;
      for (const vec2& v : c.points)
        out.push_back(c.radius > 0 ? (v - c.center) / c.radius : vec2(0.0));
      return out;
    };
    const SimplePolygon p = normal(a), q = normal(b);
    constexpr double kInf = std::numeric_limits<double>::infinity();
    constexpr double kClose = 0.05;
    // The closest points are the first pair.
    ivec2 first(0, 0);
    double least = kInf;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < m; ++j)
        if (const double d = la::length2(p[i] - q[j]); d < least - 1e-12) {
          least = d;
          first = {i, j};
        }
    const auto u = [&](int i) { return p[(first[0] + i) % n]; };
    const auto v = [&](int j) { return q[(first[1] + j) % m]; };
    bool isClose = n == m;
    for (int i = 0; i < n && isClose; ++i)
      isClose = la::length(u(i) - v(i)) < kClose;
    // The cheapest way from the first pair to points i and j, and its last step
    constexpr ivec2 kSteps[] = {{1, 1}, {1, 0}, {0, 1}};
    const size_t width = m + 1;
    std::vector<double> sum(isClose ? 0 : 2 * width);
    std::vector<uint8_t> last(isClose ? 0 : (n + 1) * width);
    for (int i = 0; i <= n && !isClose; ++i)
      for (int j = 0; j <= m; ++j) {
        double& best = sum[i % 2 * width + j];
        best = i + j == 0 ? 0 : kInf;
        for (const int s : {0, 1, 2}) {
          const int i0 = i - kSteps[s][0], j0 = j - kSteps[s][1];
          if (i0 < 0 || j0 < 0) continue;
          const vec2 x = u(i) - u(i0), y = v(j) - v(j0);
          const double length = la::length(x) + la::length(y);
          const double apart =
              (la::length2(u(i0) - v(j0)) + la::length2(u(i) - v(j))) / 2;
          const double cost =
              length > 0 ? la::length2(x - y) / length + length * apart : 0;
          if (sum[i0 % 2 * width + j0] + cost >= best) continue;
          best = sum[i0 % 2 * width + j0] + cost;
          last[i * width + j] = s;
        }
      }
    const auto vertA = [&](int i) { return a.verts[(first[0] + i) % n]; };
    const auto vertB = [&](int j) { return b.verts[(first[1] + j) % m]; };
    for (int i = n, j = m; i + j > 0;) {
      const ivec2 step = kSteps[isClose ? 0 : last[i * width + j]];
      const int a1 = vertA(i), b1 = vertB(j);
      i -= step[0];
      j -= step[1];
      const int a0 = vertA(i), b0 = vertB(j);
      // the shorter diagonal, or else the one of Extrude
      if (la::length2(pos_[a0] - pos_[b1]) <
          la::length2(pos_[a1] - pos_[b0]) * (1 - kMinRelativePrecision)) {
        Add(a0, b1, b0, tris);
        Add(a0, a1, b1, tris);
      } else {
        Add(a0, a1, b0, tris);
        Add(a1, b1, b0, tris);
      }
    }
    return isClose;
  }
};
}  // namespace

namespace manifold {

/**
 * Constructs a manifold that passes through a series of 2D profiles in space,
 * like a wing through its sections.
 *
 * Each step from one profile to the next has straight sides, so a curve needs
 * enough profiles. The result is the union of all steps: a path can cross
 * itself, and is closed if it ends where it starts.
 *
 * The profiles can be of any shape. Each outline goes to the closest one of the
 * same kind in the other profile, with the points paired by their place in it.
 * One that becomes several goes to each of them. If there is none, it ends in a
 * tip on the way, like a hole that ends. Where sides cross, what is inside out
 * is left out, so between profiles that have little in common, the solid can
 * have gaps. All of this only looks at the 2D coordinates, so to twist the
 * solid, turn the poses, and by less than 90 degrees for each step. Of two
 * profiles that face opposite ways, one is seen from the back.
 *
 * If the planes of two profiles in a row cut through each other's profile, the
 * result is an empty Manifold with InvalidConstruction status.
 *
 * A contour of one or two points makes a tip or a ridge, and so does a pose
 * with a scale of zero. A step within a plane adds nothing, so it can be used
 * for a sudden change. If no step has a volume, the result is an empty Manifold
 * with no error.
 *
 * @param profiles Two or more sets of non-overlapping polygons.
 * @param poses The transform of each profile from the XY plane to its place.
 */
Manifold Manifold::Loft(const std::vector<Polygons>& profiles,
                        const std::vector<mat3x4>& poses) {
  ZoneScoped;
  if (profiles.size() != poses.size() || profiles.size() < 2) return Invalid();
  Lofter lofter(profiles, poses);
  if (!lofter.IsFinite()) return Invalid();
  // Each vert needs up to 12 halfedges.
  if (lofter.NumVert() > std::numeric_limits<int>::max() / 12)
    return PropagateStatus(Error::ResultTooLarge);
  std::vector<Manifold> solids;
  if (!lofter.Run(solids)) return Invalid();
  if (solids.size() == 1) return solids[0];
  return BatchBoolean(solids, OpType::Add).AsOriginal();
}
}  // namespace manifold
