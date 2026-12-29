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

// A loft is made of steps, each from one profile to the next:
//
// 1. FindPairs() pairs up the outlines of both profiles from the outside in, so
// holes only go to holes of the same part. An outline that becomes several ones
// goes to each of them. A hole without a partner opens to the outline around
// it, or ends in a tip on the way.
// 2. MakeBand() connects the points of each pair by the cheapest path around
// both outlines, and looks for another one as long as the sides cross. It comes
// from dynamic programming, like in Fuchs, Kedem and Uselton, "Optimal surface
// reconstruction from planar contours" (1977).
// 3. These surfaces are closed, but they can cross themselves and each other.
// The solid is where they wind around a point more than zero times, like in
// Sweep.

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
  int parent = -1;  // the smallest outline around it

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

// The sides between two outlines
struct Band {
  std::vector<ivec3> tris;
  std::vector<ivec2> ends[2];  // the edges in both profiles
  Manifold solid;              // with faces at both ends
};

constexpr double kInf = std::numeric_limits<double>::infinity();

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
          contour.verts.push_back(AddVert(place(p), p));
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
    if (!tris_.empty()) solids.push_back(Resolve(tris_));
    return true;
  }

 private:
  const std::vector<mat3x4>& poses_;
  std::vector<Profile> profiles_;
  std::vector<vec3> pos_;
  std::vector<vec2> flat_;   // the same verts in their profile
  std::vector<int> cut_;     // the first vert of the cut that each is on, or -1
  std::vector<ivec3> tris_;  // of all steps between points that are close
  Box box_;
  double epsilon_;

  // A pair of outlines, one of which can be the tip where the other one ends
  struct Pair {
    Contour contour[2];
    int depth;
    ivec2 index;  // in both profiles, or -1
  };

  // A vert on the edge from point i of an outline
  int AddVert(const Contour& c, int i, double part) {
    const int v = c.verts[i], w = c.verts[(i + 1) % c.verts.size()];
    if (part == 0) return v;
    return AddVert(la::lerp(pos_[v], pos_[w], part),
                   la::lerp(flat_[v], flat_[w], part),
                   cut_[v] == cut_[w] ? cut_[v] : -1);
  }

  int AddVert(vec3 pos, vec2 flat, int cut = -1) {
    pos_.push_back(pos);
    flat_.push_back(flat);
    cut_.push_back(cut);
    return pos_.size() - 1;
  }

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
  }

  Manifold Resolve(const std::vector<ivec3>& tris) const {
    if (tris.empty()) return Manifold();
    const Impl none;
    Impl out;
    Winding(none, pos_, tris).Run(out);
    return Manifold::FromImpl(std::make_shared<Impl>(out));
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
    // The next step can see the same verts from the other side.
    for (const Profile& profile : p)
      for (const Contour& c : profile)
        for (size_t i = 0; i < c.points.size(); ++i) {
          flat_[c.verts[i]] = c.points[i];
          cut_[c.verts[i]] = -1;
        }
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
    // Two parts can't be on different sides of the plane of the other profile.
    for (const int s : {0, 1}) {
      double side = 0;
      for (const Contour& c : p[s]) {
        const vec2 h = Heights(k + 1 - s, {c});
        if ((h[0] + h[1]) * side < 0) return false;
        side += h[0] + h[1];
      }
    }
    std::vector<Band> bands;
    std::vector<Pair> pairs;
    const bool isClose = JoinSame(p, bands);
    const bool isSimple = isClose || FindPairs(p, pose, {-1, -1}, 0, pairs);
    for (const Pair& pair : pairs)
      bands.push_back(MakeBand(pair.contour[0], pair.contour[1]));
    if (isSimple && (isClose || bands.size() > 1)) {
      std::vector<ivec3> tris;
      std::vector<ivec2> ends[2];
      for (const Band& band : bands) {
        tris.insert(tris.end(), band.tris.begin(), band.tris.end());
        for (const int s : {0, 1})
          ends[s].insert(ends[s].end(), band.ends[s].begin(),
                         band.ends[s].end());
      }
      for (const int s : {0, 1}) AddCap(ends[s], s, tris);
      if (isBack) Flip(tris);
      // Only what is inside out could cancel a part of another step.
      if (isClose)
        tris_.insert(tris_.end(), tris.begin(), tris.end());
      else
        solids.push_back(Resolve(tris));
      return true;
    }
    // Outlines of the same depth overlap where one becomes several.
    Manifold solid;
    for (int depth = 0;; ++depth) {
      std::vector<Manifold> layer;
      for (size_t i = 0; i < pairs.size(); ++i)
        if (pairs[i].depth == depth) layer.push_back(bands[i].solid);
      if (layer.empty()) break;
      const Manifold all = Manifold::BatchBoolean(layer, OpType::Add);
      solid = depth % 2 == 0 ? solid + all : solid - all;
    }
    solids.push_back(solid.AsOriginal());
    return true;
  }

  // Connects the same points, if the profiles hardly differ in more than size
  // and place. If they differ in nothing else, the outlines can start at other
  // points.
  bool JoinSame(const Profile (&p)[2], std::vector<Band>& out) {
    std::vector<Band> bands;
    constexpr double kClose = 0.03;  // as a part of the size
    if (p[0].size() != p[1].size()) return false;
    vec2 center[2];
    double size[2];
    for (const int s : {0, 1}) {
      Rect box;
      for (const Contour& c : p[s])
        for (const vec2& v : c.points) box.Union(v);
      center[s] = box.Center();
      size[s] = la::length(box.Size()) / 2;
    }
    for (size_t c = 0; c < p[0].size(); ++c) {
      const Contour &a = p[0][c], &b = p[1][c];
      const int n = a.points.size(), m = b.points.size();
      if (std::min(n, m) > 1 && n != m) return false;
      const auto isWithin = [&](double most, int start) {
        for (int i = 0; i < n && m > 1; ++i)
          if (la::length((a.points[i] - center[0]) / size[0] -
                         (b.points[(i + start) % m] - center[1]) / size[1]) >
              most)
            return false;
        return true;
      };
      int start = 0;
      while (start < n && !isWithin(1e-9, start)) ++start;
      if (start == n && !isWithin(kClose, start = 0)) return false;
      std::vector<ivec2> pairs;
      for (int i = 0; i < std::max(n, m); ++i)
        pairs.push_back({a.verts[i % n], b.verts[(i + start) % m]});
      bands.push_back(Connect(pairs));
    }
    out = bands;
    return true;
  }

  static bool IsInside(vec2 p, const SimplePolygon& c) {
    bool isInside = false;
    for (size_t i = 0; i < c.size(); ++i) {
      const vec2 a = c[i] - p, b = c[(i + 1) % c.size()] - p;
      if ((a.y > 0) != (b.y > 0) && (la::cross(a, b) > 0) == (b.y > a.y))
        isInside = !isInside;
    }
    return isInside;
  }

  // Lets an outline of profile s end in a tip, with all that is within it.
  // other: the same place in the other profile
  void AddTip(const Profile (&p)[2], const mat3x4 (&pose)[2], int s, int i,
              vec2 other, int depth, std::vector<Pair>& out) {
    const Contour& c = p[s][i];
    Pair pair;
    pair.depth = depth;
    pair.index = s == 0 ? ivec2(i, -1) : ivec2(-1, i);
    // Three quarters of the way
    const vec3 tip = la::lerp(pose[s] * vec4(c.center, 0.0, 1.0),
                              pose[1 - s] * vec4(other, 0.0, 1.0), 0.75);
    pair.contour[s] = c;
    pair.contour[1 - s] = {{c.center}, {AddVert(tip, c.center)}, c.center};
    out.push_back(pair);
    FindPairs(p, pose, s == 0 ? ivec2(i, -2) : ivec2(-2, i), depth + 1, out);
  }

  // Pairs up the outlines within two others that are a pair, or the outermost
  // ones for -1, and then what is within them. The closest ones are pairs, if
  // those around them had the same place and size. Those that are left over go
  // to the closest one, too. If one side has none, those of the other one end
  // in a tip, or holes open to the outline around them.
  // around: the number of the pair of parents, or -1
  // isShared: whether each parent has other partners, too. What is left over
  // within it then goes to those.
  // Returns whether no outline has more than one partner.
  bool FindPairs(const Profile (&p)[2], const mat3x4 (&pose)[2], ivec2 parent,
                 int depth, std::vector<Pair>& out, int around = -1,
                 std::array<bool, 2> isShared = {}) {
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
    // Several partners together are in the same place and size.
    if (isShared[0] || isShared[1]) {
      center[0] = center[1] = vec2(0.0);
      size[0] = size[1] = std::max(size[0], size[1]);
    }
    const int n = index[0].size(), m = index[1].size();
    if (n + m == 0) return true;
    if (n == 0 || m == 0) {
      const int s = n == 0 ? 1 : 0;
      if (isShared[s]) return true;
      for (const int i : index[s]) {
        const Contour& c = p[s][i];
        // The same place in the other outline
        const bool hasOther = parent[1 - s] > -2 && size[s] > 0;
        const vec2 other =
            hasOther ? (c.center - center[s]) * (size[1 - s] / size[s]) +
                           center[1 - s]
                     : c.center;
        // A hole opens to the side if there is nothing on the other side.
        const bool hasIsland =
            std::any_of(p[s].begin(), p[s].end(),
                        [i](const Contour& x) { return x.parent == i; });
        if (c.isHole && around >= 0 && !hasIsland &&
            !IsInside(other, out[around].contour[1 - s].points) &&
            Open(out[around].contour[s], c, out[around].contour[1 - s]))
          continue;
        AddTip(p, pose, s, i, other, depth, out);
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
        if (isLeft ? (used0 || isShared[0]) && (used1 || isShared[1])
                   : used0 || used1)
          continue;
        isUsed[0][x[0]] = isUsed[1][x[1]] = true;
        pairs.push_back(x);
      }
    bool isSimple = n == m;
    const bool canOpen = isSimple;
    // The closest pairs can leave others far apart. Swap while that is cheaper.
    for (bool isDone = !isSimple; !isDone;) {
      isDone = true;
      for (int i = 1; i < n; ++i)
        for (int j = 0; j < i; ++j) {
          ivec2 &x = pairs[i], &y = pairs[j];
          if (distance({x[0], y[1]}) + distance({y[0], x[1]}) >=
              (distance(x) + distance(y)) * (1 - 1e-9))
            continue;
          std::swap(x[1], y[1]);
          isDone = false;
        }
    }
    for (const ivec2& x : pairs) {
      const ivec2 i(index[0][x[0]], index[1][x[1]]);
      std::array<bool, 2> hasMore = {};
      for (const ivec2& y : pairs)
        for (const int s : {0, 1}) hasMore[s] |= y[s] == x[s] && y != x;
      out.push_back({{p[0][i[0]], p[1][i[1]]}, depth, i});
      isSimple &= FindPairs(p, pose, i, depth + 1, out,
                            canOpen ? out.size() - 1 : -1, hasMore);
    }
    // What none of several partners has taken ends in a tip, at the same place
    // in the closest one.
    const size_t num = out.size();
    for (size_t k = 0; k < num && n != m; ++k) {
      const Pair pair = out[k];
      if (pair.depth != depth) continue;
      for (const int s : {0, 1})
        for (int i = 0; i < static_cast<int>(p[s].size()); ++i) {
          if (pair.index[s] < 0 || p[s][i].parent != pair.index[s] ||
              std::any_of(
                  out.begin(), out.end(),
                  [&](const Pair& x) { return x.index[s] == i; }))
            continue;
          const Contour &own = pair.contour[s], &other = pair.contour[1 - s];
          const double scale = own.radius > 0 ? other.radius / own.radius : 0;
          AddTip(p, pose, s, i,
                 other.center + (p[s][i].center - own.center) * scale,
                 depth + 1, out);
        }
    }
    return isSimple;
  }

  static void Flip(std::vector<ivec3>& tris) {
    for (ivec3& t : tris) std::swap(t[1], t[2]);
  }

  vec3 Normal(size_t k) const {
    return SafeNormalize(
        la::cross(SafeNormalize(poses_[k][0]), SafeNormalize(poses_[k][1])));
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

  // Closes a band at one end, or several bands together.
  void AddCap(const std::vector<ivec2>& edges, int s,
              std::vector<ivec3>& tris) const {
    std::map<int, int> next;
    for (const ivec2& e : edges) {
      const int cut = cut_[e[0]];
      if (cut < 0 || cut != cut_[e[1]])
        next[e[0]] = e[1];
      else  // Both sides of a cut can have different points. This has no area.
        s == 0 ? Add(cut, e[1], e[0], tris) : Add(cut, e[0], e[1], tris);
    }
    PolygonsIdx polys;
    while (!next.empty()) {
      polys.push_back({});
      for (auto it = next.begin(); it != next.end();) {
        const int v = it->second;
        polys.back().push_back({flat_[v], v});
        next.erase(it);
        it = next.find(v);
      }
      if (polys.back().size() < 3) polys.pop_back();
    }
    if (polys.size() == 1 && Area(polys[0]) < 0) {
      std::reverse(polys[0].begin(), polys[0].end());
      s = 1 - s;
    }
    for (const ivec3& t : TriangulateIdx(polys))
      s == 0 ? Add(t[0], t[2], t[1], tris) : Add(t[0], t[1], t[2], tris);
  }

  static double Area(const SimplePolygonIdx& c) {
    SimplePolygon out;
    for (const PolyVert& v : c) out.push_back(v.pos);
    return SignedArea(out);
  }

  // An outline by the length along it, which goes on after each turn
  struct Outline1D {
    const Contour& contour;
    std::vector<double> at = {0.0};  // of each point, and the whole length

    explicit Outline1D(const Contour& c) : contour(c) {
      const SimplePolygon& p = c.points;
      for (size_t i = 0; i < p.size(); ++i)
        at.push_back(at.back() + la::length(p[(i + 1) % p.size()] - p[i]));
    }
    int NumPoint() const { return contour.points.size(); }
    double Length() const { return at.back(); }
    double At(int i) const {
      return at[i % NumPoint()] + i / NumPoint() * Length();
    }
    // The point before a place, and how far that is on the way to the next one
    std::pair<int, double> Find(double s) const {
      if (Length() == 0) return {0, 0};
      const double tiny = 1e-9 * Length();
      s -= std::floor((s + tiny) / Length()) * Length();
      const int i =
          std::upper_bound(at.begin(), at.end() - 1, s + tiny) - at.begin() - 1;
      const double part = (s - at[i]) / (at[i + 1] - at[i]);
      return {i, s - at[i] <= tiny ? 0 : part};
    }
    vec2 operator()(double s) const {
      const auto [i, part] = Find(s);
      return la::lerp(contour.points[i], contour.points[(i + 1) % NumPoint()],
                      part);
    }
    bool IsSharp(int i) const {
      const int n = NumPoint();
      const vec2 p = contour.points[i % n];
      const vec2 a = p - contour.points[(i + n - 1) % n];
      const vec2 b = contour.points[(i + 1) % n] - p;
      return la::dot(a, b) < 0.9 * la::length(a) * la::length(b);
    }
    // Places that are at most this far apart, with all sharp corners
    std::vector<double> Samples(double step) const {
      std::vector<double> out;
      for (int i = 0; i < NumPoint(); ++i) {
        const double last = out.empty() ? -kInf : out.back();
        if (at[i] - last >= (IsSharp(i) ? step / 4 : step / 2) ||
            at[i + 1] - last > step) {
          const int num = std::max(1.0, std::ceil((at[i + 1] - at[i]) / step));
          for (int k = 0; k < num; ++k)
            out.push_back(
                la::lerp(at[i], at[i + 1], static_cast<double>(k) / num));
        }
      }
      return out;
    }
  };

  // The cheapest path around both outlines from the first point of each. A step
  // along one or both of them costs what they differ in direction and length,
  // and how far they are apart.
  // avoid: places in both outlines that shouldn't be pairs
  static double FindPath(const SimplePolygon& p, const SimplePolygon& q,
                         const std::vector<vec4>& avoid,
                         std::vector<ivec2>& path) {
    constexpr ivec2 kSteps[] = {{1, 1}, {1, 0}, {0, 1}};
    const int n = p.size(), m = q.size();
    const int width = m + 1;
    std::vector<double> sum((n + 1) * width, kInf);
    std::vector<uint8_t> last(sum.size());
    std::vector<double> apart(n * m);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < m; ++j) {
        double& x = apart[i * m + j];
        x = kWeight * la::length2(p[i] - q[j]) / 4;
        for (const vec4& v : avoid) {
          const double off = 10 * std::max(la::length2(p[i] - vec2(v.x, v.y)),
                                           la::length2(q[j] - vec2(v.z, v.w)));
          if (off < 1) x += 0.75 * (1 - off) * (1 - off);
        }
      }
    sum[0] = 0;
    for (int i = 0; i <= n; ++i)
      for (int j = 0; j <= m; ++j)
        for (const int s : {0, 1, 2}) {
          const int i0 = i - kSteps[s][0], j0 = j - kSteps[s][1];
          if (i0 < 0 || j0 < 0) continue;
          const vec2 a = p[i % n] - p[i0 % n], b = q[j % m] - q[j0 % m];
          const double length = la::length(a) + la::length(b);
          const double cost = length > 0
                                  ? la::length2(a - b) / length +
                                        length * (apart[i0 % n * m + j0 % m] +
                                                  apart[i % n * m + j % m])
                                  : 0;
          const double all = sum[i0 * width + j0] + cost;
          if (all >= sum[i * width + j]) continue;
          sum[i * width + j] = all;
          last[i * width + j] = s;
        }
    path.clear();
    for (ivec2 at(n, m); at != ivec2(0);
         at -= kSteps[last[at[0] * width + at[1]]])
      path.push_back(at);
    path.push_back(ivec2(0));
    std::reverse(path.begin(), path.end());
    return sum.back();
  }

  // The best path that starts at these places, or anywhere, and its cost. It
  // goes on after each turn.
  // num: how many samples an outline has at least, on average
  // radius: the size that both are compared at
  static std::pair<double, std::vector<vec2>> FindPath(
      const Outline1D& a, const Outline1D& b, double radius, int num,
      const std::vector<vec4>& avoid = {}, const vec2* start = nullptr) {
    // One is moved if it's far away.
    vec2 offset = b.contour.center - a.contour.center;
    const double distance = la::length(offset);
    offset *= distance > radius ? 1 - radius / distance : 0;
    const Outline1D* side[2] = {&a, &b};
    std::vector<double> at[2];
    SimplePolygon pos[2];
    for (const int s : {0, 1}) {
      const double length = side[s]->Length();
      at[s] = side[s]->Samples((a.Length() + b.Length()) / 2 / num);
      if (start) {
        const auto first = std::lower_bound(at[s].begin(), at[s].end(),
                                            (*start)[s] - 1e-9 * length);
        std::rotate(at[s].begin(), first == at[s].end() ? at[s].begin() : first,
                    at[s].end());
      }
      for (const double x : at[s])
        pos[s].push_back(((*side[s])(x) - (s == 1 ? offset : vec2(0.0))) /
                         radius);
    }
    std::vector<vec4> local;
    for (const vec4& v : avoid)
      local.push_back(vec4(v.x, v.y, v.z - offset.x, v.w - offset.y) / radius);
    std::vector<ivec2> path, best;
    double least = kInf;
    int first = 0;
    const int n = pos[0].size(), m = pos[1].size();
    for (int j = 0; j < (start ? 1 : m); ++j) {
      const double cost = FindPath(pos[0], pos[1], local, path);
      if (cost < least) {
        least = cost;
        best = path;
        first = j;
      }
      std::rotate(pos[1].begin(), pos[1].begin() + 1, pos[1].end());
    }
    std::rotate(at[1].begin(), at[1].begin() + first, at[1].end());
    std::vector<vec2> out;
    for (const ivec2& x : best) {
      out.push_back({});
      for (const int s : {0, 1}) {
        const int size = s == 0 ? n : m;
        const double place = at[s][x[s] % size];
        out.back()[s] =
            place + (x[s] / size + (place < at[s][0])) * side[s]->Length();
      }
    }
    return {least, out};
  }

  // Joins a hole to the outline around it by the cheapest cut, so that it opens
  // to the side on the way to the other outline. Returns false if there is
  // none.
  bool Open(Contour& outer, const Contour& hole, const Contour& other) {
    const Outline1D a(outer), h(hole), b(other);
    double least = kInf;
    Contour best;
    vec2 cut;
    for (const double x : a.Samples(a.Length() / kRough)) {
      // Not on another cut
      const auto [i, part] = a.Find(x);
      const int cut0 = cut_[outer.verts[i]];
      if (cut0 >= 0 &&
          (part == 0 || cut0 == cut_[outer.verts[(i + 1) % a.NumPoint()]]))
        continue;
      double y = 0;
      for (const double z : h.Samples(h.Length() / kRough))
        if (la::length2(h(z) - a(x)) < la::length2(h(y) - a(x))) y = z;
      Contour c = {{}, {}, outer.center, outer.radius};
      for (const auto& [side, s] : {std::pair(&a, x), std::pair(&h, y)}) {
        c.points.push_back((*side)(s));
        const int first = side->Find(s).first + 1;
        for (int i = 0; i < side->NumPoint(); ++i)
          c.points.push_back(
              side->contour.points[(first + i) % side->NumPoint()]);
        if (side->Find(s).second > 0) c.points.push_back((*side)(s));
      }
      const double all =
          FindPath(Outline1D(c), b, (outer.radius + other.radius) / 2, kRough)
              .first;
      if (all < least) {
        least = all;
        best = c;
        cut = {x, y};
      }
    }
    if (best.points.empty()) return false;
    for (const auto& [side, s] :
         {std::pair(&a, cut[0]), std::pair(&h, cut[1])}) {
      const auto [i, part] = side->Find(s);
      const int v = AddVert(side->contour, i, part);
      best.verts.push_back(v);
      for (int k = 0; k < side->NumPoint(); ++k)
        best.verts.push_back(
            side->contour.verts[(i + 1 + k) % side->NumPoint()]);
      if (part > 0) best.verts.push_back(v);
      cut_[v] = best.verts[0];
    }
    outer = best;
    return true;
  }

  // How many samples an outline has at least, on average
  static constexpr int kRough = 30, kFine = 100;
  static constexpr double kWeight = 4;  // how much the distance counts

  // Makes a solid of a band with faces at its ends. Returns its volume with
  // what is inside out as less than zero.
  double Solidify(Band& band) const {
    std::vector<ivec3> tris = band.tris;
    for (const int s : {0, 1}) AddCap(band.ends[s], s, tris);
    if (Volume(tris) < 0) Flip(tris);
    band.solid = Resolve(tris);
    return Volume(tris);
  }

  // Adds the places in both outlines where sides cross, but only one of those
  // that are close to each other.
  void FindCrossings(const std::vector<ivec2>& pairs, double close,
                     std::vector<vec4>& out) const {
    // Not all pairs of a finely divided outline are needed for that.
    std::vector<ivec2> some;
    const size_t step = 1 + pairs.size() / 500;
    for (size_t k = 0; k < pairs.size(); k += step) some.push_back(pairs[k]);
    const int n = some.size();
    for (const double height : {0.25, 0.5, 0.75}) {
      SimplePolygon c;
      for (const ivec2& x : some)
        c.push_back(la::lerp(flat_[x[0]], flat_[x[1]], height));
      const auto side = [&](int i, int k) {
        return la::cross(c[(i + 1) % n] - c[i], c[k % n] - c[i]);
      };
      for (int i = 0; i < n; ++i)
        for (int j = i + 2; j < n; ++j) {
          if (side(i, j) * side(i, j + 1) >= 0 ||
              side(j, i) * side(j, i + 1) >= 0)
            continue;
          for (const int k : {i, j}) {
            const vec2 p = flat_[some[k][0]], q = flat_[some[k][1]];
            const vec4 place(p.x, p.y, q.x, q.y);
            if (std::none_of(out.begin(), out.end(), [&](const vec4& v) {
                  return la::length(v - place) < close;
                }))
              out.push_back(place);
          }
        }
    }
  }

  // Closes the gap between two outlines.
  Band MakeBand(const Contour& a, const Contour& b) {
    // always in the same order, so the way back is the same
    if (b.points < a.points) {
      Band band = MakeBand(b, a);
      std::swap(band.ends[0], band.ends[1]);
      Flip(band.tris);
      return band;
    }
    std::vector<Band> same;
    if (JoinSame({{a}, {b}}, same)) {
      Solidify(same[0]);
      return same[0];
    }
    const Outline1D along[2] = {Outline1D(a), Outline1D(b)};
    Band best;
    double least = kInf;
    const double radius =
        (a.radius + b.radius) / (std::min(a.radius, b.radius) > 0 ? 2 : 1);
    std::vector<vec4> avoid;
    for (int round = 0; round < 12; ++round) {
      // First roughly, and then through a pair in the middle of that
      vec2 start(0.0);
      const auto rough =
          FindPath(along[0], along[1], radius, kRough, avoid).second;
      for (const int s : {0, 1}) {
        start[s] = rough[rough.size() / 2][s];
        if (start[s] >= along[s].Length()) start[s] -= along[s].Length();
      }
      const std::vector<ivec2> pairs = MakePairs(
          along,
          FindPath(along[0], along[1], radius, kFine, avoid, &start).second);
      Band band = Connect(pairs);
      // Where sides cross, some of the volume is inside out. Then the next
      // round goes another way.
      const double volume = Solidify(band);
      const double off = std::abs(band.solid.Volume() / volume - 1);
      if (!(off >= least)) {
        least = off;
        best = band;
      }
      const size_t num = avoid.size();
      if (off > 1e-6) FindCrossings(pairs, 0.05 * radius, avoid);
      if (avoid.size() == num) break;
    }
    return best;
  }

  // All points of both outlines with a partner
  // path: places in both outlines
  std::vector<ivec2> MakePairs(const Outline1D (&along)[2],
                               std::vector<vec2> path) {
    std::vector<vec2> all;
    for (size_t k = 0; k + 1 < path.size(); ++k) {
      const vec2 from = path[k], to = path[k + 1];
      std::vector<double> stops = {0};
      for (const int s : {0, 1}) {
        const Outline1D& c = along[s];
        if (!(to[s] > from[s])) continue;
        const int turn = std::floor(from[s] / c.Length());
        for (int i = turn * c.NumPoint(); c.At(i) < to[s]; ++i)
          if (c.At(i) > from[s])
            stops.push_back((c.At(i) - from[s]) / (to[s] - from[s]));
      }
      std::stable_sort(stops.begin(), stops.end());
      for (const double x : stops) all.push_back(la::lerp(from, to, x));
    }
    std::vector<ivec2> pairs;
    int last[2] = {-1, -1};
    double at[2] = {-kInf, -kInf};
    for (const vec2& x : all) {
      ivec2 pair;
      for (const int s : {0, 1}) {
        const Contour& c = along[s].contour;
        const auto [i, part] = along[s].Find(x[s]);
        if (part == 0) {
          pair[s] = c.verts[i];
        } else if (x[s] - at[s] <= 1e-9 * along[s].Length()) {
          pair[s] = last[s];
        } else {
          pair[s] = AddVert(c, i, part);
        }
        last[s] = pair[s];
        at[s] = x[s];
      }
      if (pairs.empty() || pairs.back() != pair) pairs.push_back(pair);
    }
    return pairs;
  }

  double Volume(const std::vector<ivec3>& tris) const {
    double volume = 0;
    for (const ivec3& t : tris)
      volume +=
          la::dot(pos_[t[0]] - pos_[tris[0][0]],
                  la::cross(pos_[t[1]] - pos_[t[0]], pos_[t[2]] - pos_[t[0]])) /
          6;
    return volume;
  }

  // Makes the sides between pairs of verts. Twisted ones are divided in height,
  // one part for each 7 degrees.
  Band Connect(const std::vector<ivec2>& pairs) {
    const int n = pairs.size();
    const auto numRow = [&](int k) {
      vec3 dir[2];
      for (const int s : {0, 1})
        dir[s] =
            SafeNormalize(pos_[pairs[(k + 1) % n][s]] - pos_[pairs[k % n][s]]);
      const double twist = la::length(la::cross(dir[0], dir[1]));
      return std::min(6, 1 + static_cast<int>(8 * twist));
    };
    // The verts from one outline to the other, enough for the sides next to
    // them
    std::vector<std::vector<int>> rows(n);
    for (int k = 0; k < n; ++k) {
      const int num = std::max(numRow(k), numRow(k + n - 1));
      const vec3 from = pos_[pairs[k][0]], to = pos_[pairs[k][1]];
      rows[k].push_back(pairs[k][0]);
      for (int i = 1; i < num; ++i)
        rows[k].push_back(
            AddVert(la::lerp(from, to, static_cast<double>(i) / num), {}));
      rows[k].push_back(pairs[k][1]);
    }
    Band band;
    for (int k = 0; k < n; ++k) {
      const std::vector<int>&x = rows[k], &y = rows[(k + 1) % n];
      for (const int s : {0, 1})
        if (pairs[k][s] != pairs[(k + 1) % n][s])
          band.ends[s].push_back({pairs[k][s], pairs[(k + 1) % n][s]});
      // Always the shorter diagonal, or else the one of Extrude
      for (size_t i = 0, j = 0; i + 1 < x.size() || j + 1 < y.size();) {
        const bool isLast = i + 1 == x.size();
        if (isLast ||
            (j + 1 < y.size() && la::length2(pos_[x[i]] - pos_[y[j + 1]]) <
                                     la::length2(pos_[y[j]] - pos_[x[i + 1]]) *
                                         (1 - kMinRelativePrecision))) {
          Add(x[i], y[j], y[j + 1], band.tris);
          ++j;
        } else {
          Add(x[i], y[j], x[i + 1], band.tris);
          ++i;
        }
      }
    }
    return band;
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
 * One that becomes several goes to each of them. A hole without a partner opens
 * to the side, or ends in a tip on the way if there is something on the other
 * side. Where sides would cross, the points get other partners. If that doesn't
 * help, as between profiles that have little in common, the solid can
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
