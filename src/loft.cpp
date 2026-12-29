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

// A loft is made of steps, each from one profile to the next. There are two
// ways to make a step:
//
// AddPairs() connects each outline with one of the other profile, if both have
// as many parts. Holes that are left over end in a tip on the way. All points
// get a partner by dynamic programming, like in Fuchs, Kedem and Uselton,
// "Optimal surface reconstruction from planar contours" (1977).
//
// AddHulls() is for all others, and for sides that would cross. It splits both
// profiles into convex pieces, and makes the hull of each piece and the one
// that it shares the most area with in the other profile.
//
// Steps that cross each other are fine: the solid is where all of them together
// wind around a point more than zero times, like in Sweep.

namespace {
using namespace manifold;
using namespace manifold::arrangement;

// An outline, or a convex piece of a profile. Its center and mean distance from
// there are averages along its edges, so they don't depend on how finely it's
// divided.
struct Contour {
  SimplePolygon points;
  std::vector<int> verts;
  vec2 center = vec2(0.0);
  double radius = 0;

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
    if (tris_.empty()) return true;
    const Impl none;
    Impl out;
    Winding(none, pos_, tris_).Run(out);
    solids.push_back(Manifold::FromImpl(std::make_shared<Impl>(out)));
    return true;
  }

 private:
  // How much of the volume of a step can be where its sides cross
  static constexpr double kCrossing = 0.01;
  // The thickness of the layers that connect hulls, as a part of the step
  static constexpr double kLayer = 0.05;

  const std::vector<mat3x4>& poses_;
  std::vector<Profile> profiles_;
  std::vector<vec3> pos_;
  std::vector<ivec3> tris_;
  Box box_;
  double epsilon_;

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
    if (Facing(k, k) * Facing(k + 1, k) < 0) Mirror(to[0], to[1], b);
    // A single point is the tip of all outlines.
    bool canPair = NumPart(a) == NumPart(b);
    for (auto [x, y] : {std::pair(&a, &b), std::pair(&b, &a)}) {
      if (x->size() > 1 || (*x)[0].points.size() > 1) continue;
      x->resize(y->size(), (*x)[0]);
      canPair = true;
    }
    if (!canPair) {
      AddHulls(a, b, to, solids);
      return true;
    }
    const size_t first = tris_.size();
    const bool isClose = AddPairs(a, b, to);
    if (tris_.size() == first) return true;
    const double volume = Turn(first);
    if (isClose || tris_.size() == first) return true;
    // If the sides cross, that changes the volume.
    const Impl none;
    Impl out;
    Winding(none, pos_, {tris_.begin() + first, tris_.end()}).Run(out);
    if (std::abs(out.GetProperty(Impl::Property::Volume) - volume) >
        kCrossing * volume) {
      tris_.resize(first);
      AddHulls(a, b, to, solids);
    }
    return true;
  }

  // Makes the volume of the last triangles positive, or drops them if they
  // have none. Returns the volume.
  double Turn(size_t first) {
    double volume = 0, area = 0;
    const vec3 origin = pos_[tris_[first][0]];
    for (size_t t = first; t < tris_.size(); ++t) {
      const vec3 v = pos_[tris_[t][0]];
      const vec3 cross =
          la::cross(pos_[tris_[t][1]] - v, pos_[tris_[t][2]] - v);
      volume += la::dot(v - origin, cross) / 6;
      area += la::length(cross) / 2;
    }
    if (std::abs(volume) <= epsilon_ * area) tris_.resize(first);
    if (volume < 0)
      for (size_t t = first; t < tris_.size(); ++t)
        std::swap(tris_[t][1], tris_[t][2]);
    return std::abs(volume);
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

  static int NumPart(const Profile& p) {
    return std::count_if(p.begin(), p.end(),
                         [](const Contour& c) { return !IsHole(c); });
  }

  void Add(int v0, int v1, int v2) {
    if (v0 != v1 && v1 != v2 && v2 != v0) tris_.push_back({v0, v1, v2});
  }

  static std::vector<ivec3> Triangulated(const Profile& p) {
    PolygonsIdx polys;
    for (const Contour& c : p) {
      if (c.points.size() < 3) continue;
      polys.push_back({});
      for (size_t i = 0; i < c.points.size(); ++i)
        polys.back().push_back({c.points[i], c.verts[i]});
    }
    return TriangulateIdx(polys);
  }

  // Pairs up the outlines. Returns whether all of them hardly differ in more
  // than place and size.
  bool AddPairs(Profile a, Profile b, const mat3x4 (&pose)[2]) {
    for (const ivec3& t : Triangulated(a)) Add(t[0], t[2], t[1]);
    for (const ivec3& t : Triangulated(b)) Add(t[0], t[1], t[2]);
    // Parts first
    for (Profile* p : {&a, &b})
      std::stable_partition(p->begin(), p->end(),
                            [](const Contour& c) { return !IsHole(c); });
    // Each hole that is left over goes to a point at three quarters of the way.
    const auto addTip = [&](const Contour& hole, double part) {
      const vec4 center(hole.center, 0.0, 1.0);
      pos_.push_back(la::lerp(pose[0] * center, pose[1] * center, part));
      return Contour{{hole.center}, {static_cast<int>(pos_.size()) - 1}};
    };
    const size_t n = std::max(a.size(), b.size());
    const auto cost = [&](size_t i, size_t j) {
      // A tip has no cost, so the holes that are close to others go there.
      if (i >= a.size() || j >= b.size()) return 0.0;
      const bool isTip = a[i].points.size() == 1 || b[j].points.size() == 1;
      return isTip || IsHole(a[i]) == IsHole(b[j])
                 ? la::length2(a[i].center - b[j].center)
                 : std::numeric_limits<double>::infinity();
    };
    // Swap partners as long as that's cheaper.
    std::vector<size_t> to(n);
    std::iota(to.begin(), to.end(), 0);
    for (size_t i = 1; i < n; ++i)
      for (size_t j = 0; j < i; ++j) {
        const double now = cost(i, to[i]) + cost(j, to[j]);
        if (!(cost(i, to[j]) + cost(j, to[i]) < now * (1 - 1e-9))) continue;
        std::swap(to[i], to[j]);
        i = 0;
        break;
      }
    bool isClose = true;
    for (size_t i = 0; i < n; ++i) {
      const size_t j = to[i];
      if (i >= a.size())
        isClose &= AddBand(addTip(b[j], 0.25), b[j]);
      else if (j >= b.size())
        isClose &= AddBand(a[i], addTip(a[i], 0.75));
      else
        isClose &= AddBand(a[i], b[j]);
    }
    return isClose;
  }

  // Closes the gap between two outlines, after moving them to the same place
  // and size. A step along one or both of them costs what they differ in
  // direction and length, and how far they are apart. Returns whether they
  // hardly differ, so that the same points are pairs.
  bool AddBand(const Contour& a, const Contour& b) {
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
        Add(a0, b1, b0);
        Add(a0, a1, b1);
      } else {
        Add(a0, a1, b0);
        Add(a1, b1, b0);
      }
    }
    return isClose;
  }

  // The convex pieces of a profile
  static Polygons ConvexPieces(const Profile& profile) {
    Polygons polys, out;
    for (const Contour& c : profile)
      // A point or a line
      (c.points.size() < 3 ? out : polys).push_back(c.points);
    if (polys.empty()) return out;
    for (const Manifold& piece :
         Manifold::Extrude(polys, 1).ConvexDecomposition())
      for (const SimplePolygon& c : piece.Slice(0.5)) out.push_back(c);
    return out;
  }

  // The area that two convex pieces share, or minus the distance of their
  // centers if they share none
  static double Shared(const SimplePolygon& a, const SimplePolygon& b) {
    const double area = TotalSignedArea(Boolean2D({a}, {b}, OpType::Intersect));
    if (area > 0) return area;
    const auto center = [](const SimplePolygon& p) {
      return std::accumulate(p.begin(), p.end(), vec2(0.0)) /
             static_cast<double>(p.size());
    };
    return -la::length(center(a) - center(b));
  }

  // Each piece of both profiles goes to the one of the other profile that it
  // shares the most with.
  void AddHulls(const Profile& a, const Profile& b, const mat3x4 (&pose)[2],
                std::vector<Manifold>& solids) {
    // Hulls that only touch at the end of the step are connected by a thin
    // layer of the profile there.
    for (const int s : {0, 1}) {
      const size_t first = tris_.size();
      const Profile& near = s == 0 ? a : b;
      Profile far = near;
      for (Contour& c : far)
        for (size_t i = 0; i < c.points.size(); ++i) {
          const vec4 p(c.points[i], 0.0, 1.0);
          c.verts[i] = pos_.size();
          pos_.push_back(la::lerp(pose[s] * p, pose[1 - s] * p, kLayer));
        }
      for (const ivec3& t : Triangulated(near)) Add(t[0], t[2], t[1]);
      for (const ivec3& t : Triangulated(far)) Add(t[0], t[1], t[2]);
      for (size_t c = 0; c < near.size(); ++c) AddBand(near[c], far[c]);
      if (tris_.size() > first) Turn(first);
    }
    const Polygons p = ConvexPieces(a), q = ConvexPieces(b);
    std::vector<std::pair<size_t, size_t>> pairs;
    std::vector<double> shared;
    for (const SimplePolygon& x : p)
      for (const SimplePolygon& y : q) shared.push_back(Shared(x, y));
    const size_t n = p.size(), m = q.size();
    for (size_t i = 0; i < n; ++i) {
      const auto row = shared.begin() + i * m;
      pairs.push_back({i, std::max_element(row, row + m) - row});
    }
    for (size_t j = 0; j < m; ++j) {
      size_t best = 0;
      for (size_t i = 1; i < n; ++i)
        if (shared[i * m + j] > shared[best * m + j]) best = i;
      if (pairs[best].second != j) pairs.push_back({best, j});
    }
    for (const auto& [i, j] : pairs) {
      std::vector<vec3> points;
      for (const vec2& v : p[i]) points.push_back(pose[0] * vec4(v, 0.0, 1.0));
      for (const vec2& v : q[j]) points.push_back(pose[1] * vec4(v, 0.0, 1.0));
      solids.push_back(Manifold::Hull(points));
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
 * The profiles can be of any shape. If two of them have as many parts, each
 * outline goes to one of the other profile, with the points paired by their
 * place in it, and holes that are left over end in a tip on the way. If not, or
 * if the sides would cross, both profiles are split into convex pieces, and the
 * hull of each one and the piece that it overlaps most makes a part of the
 * solid. This can fill parts of holes and gaps, and leave small new gaps. All
 * of this only looks at the 2D coordinates, so to twist the solid, turn the
 * poses, and by less than 90 degrees for each step. Of two profiles that face
 * opposite ways, one is seen from the back.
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
