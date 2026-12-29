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
// the outlines of both profiles, and connects the points of each pair with
// triangles, by the cheapest path around both. This path comes from dynamic
// programming, like in Fuchs, Kedem and Uselton, "Optimal surface
// reconstruction from planar contours" (1977). An outline that becomes several
// ones is connected to each of them, and one without a partner ends in a tip on
// the way.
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
  // How many outlines are around it: even for parts, and odd for holes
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
      for (SimplePolygon c : profiles[k]) {
        if (area < 0) std::reverse(c.begin(), c.end());
        // Points at the same place are one, also where a pose makes a tip.
        const auto isSame = [&](vec2 p, vec2 q) {
          return poses[k] * vec4(p, 0.0, 1.0) == poses[k] * vec4(q, 0.0, 1.0);
        };
        c.erase(std::unique(c.begin(), c.end(), isSame), c.end());
        while (c.size() > 1 && isSame(c[0], c.back())) c.pop_back();
        if (c.empty()) continue;
        out.push_back({c, {}});
        for (const vec2& p : c) {
          out.back().verts.push_back(pos_.size());
          pos_.push_back(poses[k] * vec4(p, 0.0, 1.0));
          box_.Union(pos_.back());
        }
        out.back().Measure();
      }
      SetDepth(out);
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
  std::vector<ivec3> tris_;  // of all steps that have only one partner for each
  Box box_;
  double epsilon_;

  static void SetDepth(Profile& profile) {
    for (Contour& c : profile) {
      const double area = std::abs(SignedArea(c.points));
      const bool isHole = IsHole(c);
      c.depth = isHole ? -1 : 0;
      SimplePolygon own = c.points;
      if (isHole) std::reverse(own.begin(), own.end());
      for (const Contour& part : profile)
        if (&part != &c && !IsHole(part) && SignedArea(part.points) > area &&
            area > 0 &&
            TotalSignedArea(
                Boolean2D({own}, {part.points}, OpType::Intersect)) > area / 2)
          c.depth += 2;
      c.depth = std::max(c.depth, isHole ? 1 : 0);
    }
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
    Profile a = profiles_[k];
    Profile b = profiles_[k + 1];
    const vec2 heightA = Heights(k + 1, a), heightB = Heights(k, b);
    const auto isCut = [&](vec2 h) {
      return h[0] < -epsilon_ && h[1] > epsilon_;
    };
    if (isCut(heightA) && isCut(heightB)) return false;
    // A step within a plane adds nothing.
    if (la::maxelem(la::abs(heightA)) <= epsilon_ &&
        la::maxelem(la::abs(heightB)) <= epsilon_)
      return true;
    mat3x4 to[2] = {poses_[k], poses_[k + 1]};
    double facing[2] = {Facing(k, k), Facing(k + 1, k)};
    if (facing[0] * facing[1] < 0) {
      Mirror(to[0], to[1], b);
      facing[1] = -facing[1];
    }
    // Whether the triangles have to be turned to face outward
    const bool isBack = facing[0] + facing[1] < 0;
    // A single point is the tip of all outlines.
    for (auto [x, y] : {std::pair(&a, &b), std::pair(&b, &a)}) {
      if (x->size() > 1 || (*x)[0].points.size() > 1) continue;
      x->resize(y->size(), (*x)[0]);
      for (size_t i = 0; i < y->size(); ++i) (*x)[i].depth = (*y)[i].depth;
    }
    int numDepth = 0;
    for (const Profile* p : {&a, &b})
      for (const Contour& c : *p) numDepth = std::max(numDepth, c.depth + 1);
    std::vector<std::vector<ivec2>> pairs(numDepth);
    bool isSimple = true;
    for (int depth = 0; depth < numDepth; ++depth)
      isSimple &= FindPairs(a, b, depth, pairs[depth]);
    const auto addPair = [&](ivec2 pair, std::vector<ivec3>& tris) {
      // Three quarters of the way
      const auto tip = [&](const Contour& c, double part) {
        const vec4 center(c.center, 0.0, 1.0);
        pos_.push_back(la::lerp(to[0] * center, to[1] * center, part));
        return Contour{{c.center}, {static_cast<int>(pos_.size()) - 1}};
      };
      AddBand(pair[0] < 0 ? tip(b[pair[1]], 0.25) : a[pair[0]],
              pair[1] < 0 ? tip(a[pair[0]], 0.75) : b[pair[1]], tris);
    };
    if (isSimple) {
      std::vector<ivec3> tris;
      AddCap(a, false, tris);
      AddCap(b, true, tris);
      for (const auto& list : pairs)
        for (const ivec2& pair : list) addPair(pair, tris);
      if (isBack) Flip(tris);
      tris_.insert(tris_.end(), tris.begin(), tris.end());
      return true;
    }
    // Outlines of the same depth overlap where one becomes several.
    Manifold solid;
    for (int depth = 0; depth < numDepth; ++depth) {
      std::vector<ivec3> tris;
      for (const ivec2& pair : pairs[depth]) {
        std::vector<ivec3> own;
        if (pair[0] >= 0) AddCap({a[pair[0]]}, false, own);
        if (pair[1] >= 0) AddCap({b[pair[1]]}, true, own);
        addPair(pair, own);
        if (isBack != (depth % 2 == 1)) Flip(own);
        tris.insert(tris.end(), own.begin(), own.end());
      }
      std::vector<Manifold> layer;
      AddSolid(tris, layer);
      if (layer.empty()) continue;
      solid = depth % 2 == 0 ? solid + layer[0] : solid - layer[0];
    }
    solids.push_back(solid.AsOriginal());
    return true;
  }

  // Pairs up the outlines of the same depth, or gives them -1 as a partner if
  // the other profile has none. The closest ones are pairs, and those that are
  // left over go to the closest one, too. Returns false if there are any.
  static bool FindPairs(const Profile& a, const Profile& b, int depth,
                        std::vector<ivec2>& pairs) {
    std::vector<ivec2> all;
    size_t num[2] = {0, 0};
    for (const Contour& c : a) num[0] += c.depth == depth;
    for (const Contour& c : b) num[1] += c.depth == depth;
    for (size_t i = 0; i < a.size(); ++i)
      if (a[i].depth == depth && num[1] == 0) pairs.push_back({i, -1});
    for (size_t j = 0; j < b.size(); ++j)
      if (b[j].depth == depth && num[0] == 0) pairs.push_back({-1, j});
    for (size_t i = 0; i < a.size(); ++i)
      for (size_t j = 0; j < b.size(); ++j)
        if (a[i].depth == depth && b[j].depth == depth) all.push_back({i, j});
    const auto distance = [&](ivec2 p) {
      return la::length2(a[p[0]].center - b[p[1]].center) +
             std::pow(a[p[0]].radius - b[p[1]].radius, 2);
    };
    std::stable_sort(all.begin(), all.end(), [&](ivec2 p, ivec2 q) {
      return distance(p) < distance(q);
    });
    std::vector<bool> isUsed[2] = {std::vector<bool>(a.size()),
                                   std::vector<bool>(b.size())};
    for (const bool isLeft : {false, true})
      for (const ivec2& p : all) {
        const bool x = isUsed[0][p[0]], y = isUsed[1][p[1]];
        if (isLeft ? x && y : x || y) continue;
        isUsed[0][p[0]] = isUsed[1][p[1]] = true;
        pairs.push_back(p);
      }
    return num[0] == num[1] || num[0] == 0 || num[1] == 0;
  }

  static void Flip(std::vector<ivec3>& tris) {
    for (ivec3& t : tris) std::swap(t[1], t[2]);
  }

  vec3 Normal(size_t k) const {
    return SafeNormalize(la::cross(poses_[k][0], poses_[k][1]));
  }

  // More than zero if a profile is seen from the front along step k.
  double Facing(size_t profile, size_t k) const {
    const auto center = [&](size_t i) {
      return poses_[i] * vec4(profiles_[i][0].center, 0.0, 1.0);
    };
    return la::dot(Normal(profile), center(k + 1) - center(k));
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

  static bool IsHole(const Contour& c) { return SignedArea(c.points) < 0; }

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
      if (p.size() == 1 && IsHole(c))
        std::reverse(polys.back().begin(), polys.back().end());
    }
    const bool isFlipped = isEnd == (p.size() == 1 && IsHole(p[0]));
    for (const ivec3& t : TriangulateIdx(polys))
      isFlipped ? Add(t[0], t[2], t[1], tris) : Add(t[0], t[1], t[2], tris);
  }

  // Closes the gap between two outlines, after moving them to the same place
  // and size. A step along one or both of them costs what they differ in
  // direction and length, and how far they are apart. If they hardly
  // differ, the same points are pairs.
  void AddBand(const Contour& a, const Contour& b,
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
    bool isClose = n == m;
    for (int i = 0; i < n && isClose; ++i)
      isClose = la::length(p[i] - q[i]) < kClose;
    // The closest points are the first pair.
    ivec2 first(0, 0);
    double least = kInf;
    for (int i = 0; i < n && !isClose; ++i)
      for (int j = 0; j < m; ++j)
        if (const double d = la::length2(p[i] - q[j]); d < least - 1e-12) {
          least = d;
          first = {i, j};
        }
    // The cheapest way from the first pair to points i and j, and its last step
    constexpr ivec2 kSteps[] = {{1, 1}, {1, 0}, {0, 1}};
    const size_t width = m + 1;
    std::vector<double> sum(isClose ? 0 : 2 * width);
    std::vector<uint8_t> last(isClose ? 0 : (n + 1) * width);
    const auto u = [&](int i) { return p[(first[0] + i) % n]; };
    const auto v = [&](int j) { return q[(first[1] + j) % m]; };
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
