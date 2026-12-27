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
// Overlap removal by one 2D sweep per input plane.
//
// The solid is where the winding number is at least 1, and every face of it
// lies in the plane of some input face. Take one such plane. The cut of the
// whole mesh just above it is a closed 2D outline whose 2D winding is the 3D
// winding there. Just below it, the winding is that plus the faces lying in the
// plane. So the solid's boundary in the plane is one 2D fill problem, and
// RemoveOverlaps2D solves it.
//
// Every decision made within eps is made once, before any plane is solved, and
// written into the coordinates: verts within eps are merged, and faces within
// eps of a plane are moved onto it. A plane on its own only tests at the
// rounding floor.
//
// Each plane finds its vertices on its own. Names tell which vertices of
// different planes are one: an input vertex, an edge crossing a plane, or three
// planes meeting. Every name a vertex can carry is declared equal in one
// union-find, and each set gets one position.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>

#include "boolean2.h"
#include "impl.h"
#include "manifold/polygon.h"
#include "remove_overlaps3.h"
#include "utils.h"

namespace manifold {
namespace {

// Relative rounding of one coordinate of a constructed point, times 8.
constexpr double kRound = 8e-16;

// Relative to the largest coordinate, how far rounding can move a constructed
// point off a plane or a line it lies on.
constexpr double kTol = 64 * 1.1e-16;

// Measurement switches, all on in normal use.
struct Shared {
  bool bind = true;      // move the verts of a class onto its plane
  bool tol = true;       // a plane's own tests use the rounding floor, not eps
  bool straight = true;  // the cuts of one class are drawn on one line
};

double Length2(vec3 v) { return la::dot(v, v); }

// The order that settles ties. The numbering of the input must not, so that
// the same solid gives the same mesh however it is listed.
bool PositionLess(vec3 a, vec3 b) {
  if (a.x != b.x) return a.x < b.x;
  if (a.y != b.y) return a.y < b.y;
  return a.z < b.z;
}

// Within eps of the whole line ab.
bool NearLine(vec3 p, vec3 a, vec3 b, double eps2) {
  return Length2(la::cross(b - a, p - a)) <= eps2 * Length2(b - a);
}

// Within eps of ab and strictly between the planes across its two ends.
bool InsideSegment(vec3 p, vec3 a, vec3 b, double eps2) {
  const double t = la::dot(p - a, b - a);
  return 0 < t && t < Length2(b - a) && NearLine(p, a, b, eps2);
}

bool NearSegment(vec3 p, vec3 a, vec3 b, double eps2) {
  return Length2(p - a) <= eps2 || Length2(p - b) <= eps2 ||
         InsideSegment(p, a, b, eps2);
}

// For each point, the one with the smallest position among the points joined to
// it by steps of at most eps.
std::vector<int> WeldByPosition(const std::vector<vec3>& points, double eps) {
  const int n = static_cast<int>(points.size());
  std::vector<int> order(n);
  for (int i = 0; i < n; ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    return PositionLess(points[a], points[b]);
  });
  DisjointSets sets(n);
  for (int i = 0; i < n; ++i) {
    const vec3 p = points[order[i]];
    for (int j = i + 1; j < n && points[order[j]].x - p.x <= eps; ++j)
      if (Length2(points[order[j]] - p) <= eps * eps)
        sets.unite(order[i], order[j]);
  }
  std::vector<int> lowest(n, -1), out(n);
  for (const int i : order) {
    int& low = lowest[sets.find(i)];
    if (low < 0) low = i;
    out[i] = low;
  }
  return out;
}

// The kinds in order of preference for a vertex's position.
enum NameKind { kInput, kPierce, kTriple, kPrivate };

// {kInput, vert}, {kPierce, edge, class}, {kTriple, class, class, class} with
// the classes in order, or {kPrivate, count}.
using Name = std::array<int, 4>;

struct NameHash {
  size_t operator()(const Name& n) const {
    uint64_t h = 0;
    for (const int x : n) h = hash64bit(h ^ static_cast<uint32_t>(x));
    return static_cast<size_t>(h);
  }
};

struct PlaneClass {
  vec3 normal, origin;
  std::vector<int> faces;
  bool anyDown = false;  // a member faces against `normal`
};

class PerPlane {
 public:
  PerPlane(const Manifold::Impl& in, Shared shared);
  Manifold::Impl Run(ExecutionContext::Impl* ctx, bool* resolved);

 private:
  // A point of one plane's problem that comes from the mesh: an input vertex or
  // a mesh edge crossing the plane.
  struct PlanePoint {
    Name name;
    vec3 own;     // where it is on the mesh
    vec2 flat;    // `own` with the plane's steepest axis dropped
    vec3 lifted;  // `flat` put back in the plane
  };
  // A line of one plane's problem: cut from the faces of a class, or a mesh
  // edge lying in the plane. `id` is the class or the edge, -1 where a face
  // with no class was cut.
  struct Segment {
    int a, b;  // PlanePoints
    int64_t mult;
    bool isEdge;
    int id;
  };
  // What one plane keeps, as directed edges between names.
  struct Kept {
    int cls;
    bool down;
    std::vector<std::pair<int, int>> edges;
  };

  void FindClasses();
  bool PlaceOn(int c, int v, vec3* to) const;
  void SolvePlane(int c);
  void CollectCuts(int c);
  void SumCuts(int c, size_t first, size_t last);
  void ArrangePlane(int c);
  int NameVertex(int c, vec2 at, const std::vector<int>& merged);
  void ProposeNames(int c, vec3 at, std::vector<Name>& names);

  double Height(int c, int v) const {
    return la::dot(classes_[c].normal, pos_[v] - classes_[c].origin);
  }
  bool IsBound(int c, int v) const {
    return std::binary_search(vertClasses_[v].begin(), vertClasses_[v].end(),
                              c);
  }
  int Side(int c, int v) const;
  int PointAt(int v);
  int PointAt(int c, int edge);
  vec3 Lift(int c, vec2 p) const;
  bool Locate(const Name& name, vec3* at, double* condition) const;
  int AddName(const Name& name, vec3 at);
  int AcceptName(const Name& name, vec3 at);
  int FindSet(int id);
  void Join(int a, int b) { parent_[FindSet(a)] = FindSet(b); }

  const Shared shared_;
  const double eps_;
  const double relPrecision_;
  double size_ = 0;            // largest coordinate
  double floor_ = 0;           // the rounding of a height, at most eps
  double tol_ = 0, tol2_ = 0;  // the band of a plane's own tests

  // The mesh after the merge. A face starts at its smallest corner by position.
  // An edge is a pair of verts, smaller position first, and may have any number
  // of faces.
  std::vector<vec3> pos_;
  std::vector<bool> live_;
  std::vector<ivec3> tri_;
  std::vector<ivec3> triEdge_;
  std::vector<std::pair<int, int>> edges_;
  std::vector<std::vector<int>> vertEdges_;
  std::vector<PlaneClass> classes_;
  std::vector<int> faceClass_;                 // -1 for none
  std::vector<std::vector<int>> edgeClasses_;  // sorted
  // The planes each vert is on, sorted. A vert only moves within them.
  std::vector<std::vector<int>> vertClasses_;
  int refusedFaces_ = 0;

  std::unordered_map<Name, int, NameHash> nameId_;
  std::vector<Name> names_;
  std::vector<vec3> namePos_;
  std::vector<int> parent_;
  std::vector<Kept> kept_;

  // The problem being solved.
  struct Cut {
    int cls, a, b;
    bool below;
  };
  int drop_ = 0, u_ = 0, v_ = 0;  // axes
  std::vector<double> height_;
  std::vector<int8_t> side_;
  std::vector<int> on_;
  std::vector<PlanePoint> points_;
  std::vector<int> vertPoint_, edgePoint_;
  std::vector<Cut> cuts_;
  std::vector<Segment> segments_;
  std::map<std::pair<double, double>, int> named_;
};

PerPlane::PerPlane(const Manifold::Impl& in, Shared shared)
    : shared_(shared), eps_(in.epsilon_), relPrecision_(in.relPrecision_) {
  pos_.assign(in.vertPos_.begin(), in.vertPos_.end());
  const std::vector<int> to = WeldByPosition(pos_, eps_);
  live_.resize(pos_.size());
  for (size_t t = 0; t < in.NumTri(); ++t) {
    ivec3 tri;
    for (const int i : {0, 1, 2}) tri[i] = in.halfedge_.Start(3 * t + i);
    if (la::minelem(tri) < 0) continue;
    for (const int i : {0, 1, 2}) tri[i] = to[tri[i]];
    if (tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0]) continue;
    int first = 0;
    for (const int i : {1, 2})
      if (PositionLess(pos_[tri[i]], pos_[tri[first]])) first = i;
    tri = {tri[first], tri[Next3(first)], tri[Next3(Next3(first))]};
    tri_.push_back(tri);
    for (const int v : {tri[0], tri[1], tri[2]}) {
      live_[v] = true;
      size_ = std::max(size_, la::maxelem(la::abs(pos_[v])));
    }
  }
  floor_ = std::min(kTol * size_, eps_);
  tol_ = shared_.tol ? floor_ : eps_;
  tol2_ = tol_ * tol_;
  const auto ends = [&](size_t t, int i) {
    const int a = tri_[t][i], b = tri_[t][Next3(i)];
    return PositionLess(pos_[b], pos_[a]) ? std::pair<int, int>(b, a)
                                          : std::pair<int, int>(a, b);
  };
  for (size_t t = 0; t < tri_.size(); ++t)
    for (const int i : {0, 1, 2}) edges_.push_back(ends(t, i));
  std::sort(edges_.begin(), edges_.end());
  edges_.erase(std::unique(edges_.begin(), edges_.end()), edges_.end());
  triEdge_.resize(tri_.size());
  for (size_t t = 0; t < tri_.size(); ++t)
    for (const int i : {0, 1, 2})
      triEdge_[t][i] = static_cast<int>(
          std::lower_bound(edges_.begin(), edges_.end(), ends(t, i)) -
          edges_.begin());
  vertEdges_.resize(pos_.size());
  for (size_t e = 0; e < edges_.size(); ++e) {
    vertEdges_[edges_[e].first].push_back(e);
    vertEdges_[edges_[e].second].push_back(e);
  }
}

// Where vert v goes to be on the plane of class c without leaving the planes it
// is on. False where that takes a move over 2 eps, or v is on three already.
bool PerPlane::PlaceOn(int c, int v, vec3* to) const {
  *to = pos_[v];
  if (IsBound(c, v) || std::abs(Height(c, v)) <= floor_) return true;
  const vec3 n = classes_[c].normal;
  const std::vector<int>& on = vertClasses_[v];
  if (on.size() > 2) return false;
  vec3 dir = n;
  if (on.size() == 1) {
    const vec3 n1 = classes_[on[0]].normal;
    dir = n - la::dot(n, n1) * n1;
  } else if (on.size() == 2) {
    dir = la::cross(classes_[on[0]].normal, classes_[on[1]].normal);
  }
  if (la::length(dir) <= kRound) return false;
  const vec3 move = (-Height(c, v) / la::dot(dir, n)) * dir;
  *to += move;
  return la::length(move) <= 2 * eps_;
}

// The largest face with no class is the next seed, and every such face with its
// three verts within eps of the seed's plane joins it if they can all be moved
// onto that plane.
void PerPlane::FindClasses() {
  const int numTri = static_cast<int>(tri_.size());
  // The normal of a face, not of length 1, and whether the face is wider than
  // eps. One that is not has no plane of its own.
  const auto normalOf = [&](int t, bool* wide) {
    const vec3 a = pos_[tri_[t][0]], b = pos_[tri_[t][1]], c = pos_[tri_[t][2]];
    const vec3 n = la::cross(b - a, c - a);
    *wide = la::length(n) >
            eps_ * std::sqrt(std::max(
                       {Length2(b - a), Length2(c - b), Length2(a - c)}));
    return n;
  };
  std::vector<double> area(numTri);
  std::vector<int> order(numTri);
  bool wide;
  for (int t = 0; t < numTri; ++t) {
    const double length = la::length(normalOf(t, &wide));
    area[t] = wide ? length : 0;
    order[t] = t;
  }
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    if (area[a] != area[b]) return area[a] > area[b];
    for (const int i : {0, 1, 2}) {
      const vec3 p = pos_[tri_[a][i]], q = pos_[tri_[b][i]];
      if (p != q) return PositionLess(p, q);
    }
    return false;
  });
  faceClass_.assign(numTri, -1);
  edgeClasses_.resize(edges_.size());
  vertClasses_.resize(pos_.size());
  const auto add = [](std::vector<int>& list, int c) {
    if (list.empty() || list.back() != c) list.push_back(c);
  };
  for (const int seed : order) {
    if (faceClass_[seed] >= 0) continue;
    const vec3 normal = normalOf(seed, &wide);
    if (!wide) continue;
    const int c = static_cast<int>(classes_.size());
    classes_.push_back({la::normalize(normal), pos_[tri_[seed][0]], {}, false});
    PlaneClass& cls = classes_.back();
    const auto join = [&](int t) {
      cls.faces.push_back(t);
      faceClass_[t] = c;
      for (const int i : {0, 1, 2}) {
        add(edgeClasses_[triEdge_[t][i]], c);
        add(vertClasses_[tri_[t][i]], c);
      }
      if (la::dot(normalOf(t, &wide), cls.normal) < 0) cls.anyDown = true;
    };
    join(seed);
    for (const int t : order) {
      if (faceClass_[t] >= 0) continue;
      const ivec3 tri = tri_[t];
      if (std::abs(Height(c, tri[0])) > eps_ ||
          std::abs(Height(c, tri[1])) > eps_ ||
          std::abs(Height(c, tri[2])) > eps_)
        continue;
      if (shared_.bind) {
        vec3 to[3];
        if (!PlaceOn(c, tri[0], &to[0]) || !PlaceOn(c, tri[1], &to[1]) ||
            !PlaceOn(c, tri[2], &to[2])) {
          ++refusedFaces_;
          continue;
        }
        for (const int i : {0, 1, 2}) pos_[tri[i]] = to[i];
      }
      join(t);
    }
  }
}

// -1, 0 or 1: vert v below, on or above the plane of class c.
int PerPlane::Side(int c, int v) const {
  if (IsBound(c, v)) return 0;
  const double h = Height(c, v);
  return std::abs(h) <= tol_ ? 0 : h > 0 ? 1 : -1;
}

vec3 PerPlane::Lift(int c, vec2 p) const {
  const vec3 n = classes_[c].normal, o = classes_[c].origin;
  vec3 out;
  out[u_] = p.x;
  out[v_] = p.y;
  out[drop_] =
      o[drop_] - (n[u_] * (p.x - o[u_]) + n[v_] * (p.y - o[v_])) / n[drop_];
  return out;
}

// Where a name is, and how much rounding is magnified there. False where the
// name's planes do not meet in a point that rounding leaves inside the mesh.
bool PerPlane::Locate(const Name& name, vec3* at, double* condition) const {
  *condition = 0;
  if (name[0] == kInput) {
    *at = pos_[name[1]];
    return true;
  }
  if (name[0] == kPierce) {
    const vec3 a = pos_[edges_[name[1]].first],
               b = pos_[edges_[name[1]].second];
    const double ha = Height(name[2], edges_[name[1]].first);
    const double hb = Height(name[2], edges_[name[1]].second);
    *condition = la::length(b - a) / std::abs(ha - hb);
    *at = a + (ha / (ha - hb)) * (b - a);
  } else {
    const PlaneClass &A = classes_[name[1]], &B = classes_[name[2]],
                     &C = classes_[name[3]];
    const double det = la::dot(A.normal, la::cross(B.normal, C.normal));
    *condition = 1 / std::abs(det);
    const double hb = la::dot(B.normal, B.origin - A.origin);
    const double hc = la::dot(C.normal, C.origin - A.origin);
    *at = A.origin + (hb * la::cross(C.normal, A.normal) +
                      hc * la::cross(A.normal, B.normal)) /
                         det;
  }
  return kRound * *condition < 1;
}

int PerPlane::AddName(const Name& name, vec3 at) {
  const auto [it, isNew] =
      nameId_.try_emplace(name, static_cast<int>(names_.size()));
  if (isNew) {
    names_.push_back(name);
    namePos_.push_back(at);
    parent_.push_back(it->second);
  }
  return it->second;
}

// The id of a name for a vertex at `at`, or -1 where the name's own position is
// further from it than eps and rounding explain.
int PerPlane::AcceptName(const Name& name, vec3 at) {
  vec3 own;
  double condition;
  if (!Locate(name, &own, &condition)) return -1;
  const double guard = 4 * eps_ + kRound * size_ * condition;
  if (!(Length2(own - at) <= guard * guard)) return -1;
  return AddName(name, own);
}

int PerPlane::FindSet(int id) {
  while (parent_[id] != id) id = parent_[id] = parent_[parent_[id]];
  return id;
}

int PerPlane::PointAt(int v) {
  int& p = vertPoint_[v];
  if (p < 0) {
    p = static_cast<int>(points_.size());
    points_.push_back({{kInput, v, 0, 0}, pos_[v], {}, {}});
  }
  return p;
}

// Where an edge meets the plane being solved: an end that is on it, else the
// crossing.
int PerPlane::PointAt(int c, int edge) {
  const auto [a, b] = edges_[edge];
  if (side_[a] == 0) return PointAt(a);
  if (side_[b] == 0) return PointAt(b);
  int& p = edgePoint_[edge];
  if (p < 0) {
    p = static_cast<int>(points_.size());
    PlanePoint point;
    point.name = {kPierce, edge, c, 0};
    const double t = height_[a] / (height_[a] - height_[b]);
    point.own = pos_[a] + t * (pos_[b] - pos_[a]);
    points_.push_back(point);
  }
  return p;
}

// The cut of the mesh just above the plane (a vert on it counts as below) and
// just below it (counts as above), one directed segment per face.
void PerPlane::CollectCuts(int c) {
  for (size_t t = 0; t < tri_.size(); ++t) {
    const ivec3 tri = tri_[t];
    const int s0 = side_[tri[0]], s1 = side_[tri[1]], s2 = side_[tri[2]];
    if ((s0 == s1 && s1 == s2) || faceClass_[t] == c) continue;
    for (const bool below : {false, true}) {
      const int on = below ? 1 : -1;
      const int s[3] = {s0 == 0 ? on : s0, s1 == 0 ? on : s1,
                        s2 == 0 ? on : s2};
      if (s[0] == s[1] && s[1] == s[2]) continue;
      int start = -1, end = -1;
      for (const int i : {0, 1, 2}) {
        if (s[i] > s[Next3(i)]) start = PointAt(c, triEdge_[t][i]);
        if (s[i] < s[Next3(i)]) end = PointAt(c, triEdge_[t][i]);
      }
      if (start != end) cuts_.push_back({faceClass_[t], start, end, below});
    }
  }
}

// Cuts [first, last) come from one class, so they lie on one line. Sums them
// along it and keeps only the points where a count changes. The tag keeps the
// line in the problem where its faces only touch the plane. Each point is off
// the line by rounding over the angle between the planes, which can be far more
// than tol, so those between the two ends are drawn on the chord.
void PerPlane::SumCuts(int c, size_t first, size_t last) {
  const int cls = cuts_[first].cls;
  const int64_t tag =
      cls < 0 ? 0 : 1 + static_cast<int64_t>(hash64bit(cls) & 0xfffff);
  vec3 dir(0.0);
  if (cls >= 0) dir = la::cross(classes_[c].normal, classes_[cls].normal);
  const double sine = la::length(dir);
  if (sine <= kRound) {
    for (size_t i = first; i < last; ++i)
      segments_.push_back({cuts_[i].a, cuts_[i].b,
                           PackCounts(cuts_[i].below ? 0 : 1, 0, tag), false,
                           cls});
    return;
  }
  dir /= sine;
  struct Stop {
    double t;
    int point, group;
    int above = 0, below = 0;  // change of the two counts here
  };
  std::vector<Stop> stops;
  for (size_t i = first; i < last; ++i)
    for (const int p : {cuts_[i].a, cuts_[i].b})
      stops.push_back({la::dot(dir, points_[p].lifted), p, 0});
  std::sort(stops.begin(), stops.end(), [&](const Stop& x, const Stop& y) {
    return x.t != y.t ? x.t < y.t
                      : points_[x.point].name < points_[y.point].name;
  });
  stops.erase(std::unique(stops.begin(), stops.end(),
                          [](const Stop& x, const Stop& y) {
                            return x.point == y.point;
                          }),
              stops.end());
  // Points within tol of each other, and so within tol along the line, are
  // one.
  std::unordered_map<int, int> stopOf;
  for (size_t i = 0; i < stops.size(); ++i) {
    const int group = i == 0 ? 0 : stops[i - 1].group;
    const bool same = stops[i].t - stops[group].t <= tol_ &&
                      Length2(points_[stops[i].point].lifted -
                              points_[stops[group].point].lifted) <= tol2_;
    stops[i].group = same ? group : i;
    stopOf[stops[i].point] = stops[i].group;
  }
  for (size_t i = first; i < last; ++i) {
    int a = stopOf[cuts_[i].a], b = stopOf[cuts_[i].b], sign = 1;
    if (a == b) continue;
    if (a > b) {
      std::swap(a, b);
      sign = -1;
    }
    (cuts_[i].below ? stops[a].below : stops[a].above) += sign;
    (cuts_[i].below ? stops[b].below : stops[b].above) -= sign;
  }
  int above = 0, below = 0, prev = -1;
  const Stop *begin = nullptr, *end = nullptr;
  for (const Stop& stop : stops) {
    const Stop& head = stops[stop.group];
    if (head.above == 0 && head.below == 0) continue;
    if (&stop != &head) {
      const PlanePoint &p = points_[stop.point], &q = points_[head.point];
      if (Length2(p.lifted - q.lifted) <= tol2_)
        Join(AddName(p.name, p.own), AddName(q.name, q.own));
      continue;
    }
    if (prev >= 0 && (above != 0 || below != 0))
      segments_.push_back(
          {prev, stop.point, PackCounts(above, 0, tag), false, cls});
    above += stop.above;
    below += stop.below;
    prev = stop.point;
    if (begin == nullptr) begin = &stop;
    end = &stop;
  }
  if (!shared_.straight || begin == end) return;
  const vec2 from = points_[begin->point].flat;
  const vec2 chord = points_[end->point].flat - from;
  for (const Stop* stop = begin + 1; stop < end; ++stop) {
    PlanePoint& p = points_[stop->point];
    p.flat = from + (stop->t - begin->t) / (end->t - begin->t) * chord;
    p.lifted = Lift(c, p.flat);
  }
}

void PerPlane::SolvePlane(int c) {
  const PlaneClass& cls = classes_[c];
  drop_ = GetAxisAlignedDropAxis(cls.normal);
  u_ = Next3(drop_);
  v_ = Next3(u_);
  if (cls.normal[drop_] < 0) std::swap(u_, v_);

  const int numVert = static_cast<int>(pos_.size());
  for (int v = 0; v < numVert; ++v) {
    height_[v] = Height(c, v);
    side_[v] = Side(c, v);
  }
  on_.clear();
  for (int v = 0; v < numVert; ++v)
    if (side_[v] == 0 && live_[v]) on_.push_back(v);

  // An edge that leaves the plane at a vert on it crosses the plane there.
  for (const int v : on_)
    for (const int e : vertEdges_[v]) {
      if (side_[edges_[e].first] == 0 && side_[edges_[e].second] == 0) continue;
      const int id = AcceptName({kPierce, e, c, 0}, pos_[v]);
      if (id >= 0) Join(id, AddName({kInput, v, 0, 0}, pos_[v]));
    }

  points_.clear();
  cuts_.clear();
  segments_.clear();
  named_.clear();
  for (const int v : on_) PointAt(v);
  CollectCuts(c);
  for (PlanePoint& p : points_) {
    p.flat = {p.own[u_], p.own[v_]};
    p.lifted = Lift(c, p.flat);
  }
  std::stable_sort(cuts_.begin(), cuts_.end(),
                   [](const Cut& a, const Cut& b) { return a.cls < b.cls; });
  for (size_t i = 0, j; i < cuts_.size(); i = j) {
    for (j = i; j < cuts_.size() && cuts_[j].cls == cuts_[i].cls;) ++j;
    SumCuts(c, i, j);
  }
  for (const int t : cls.faces)
    for (const int i : {0, 1, 2})
      segments_.push_back({vertPoint_[tri_[t][i]],
                           vertPoint_[tri_[t][Next3(i)]], PackCounts(0, 1),
                           true, triEdge_[t][i]});
  ArrangePlane(c);
  for (const PlanePoint& p : points_)
    (p.name[0] == kInput ? vertPoint_ : edgePoint_)[p.name[1]] = -1;
}

// Splits the segments at every vert on the plane, runs the 2D engine and names
// the vertices of what it keeps.
void PerPlane::ArrangePlane(int c) {
  std::vector<vec2> verts;
  std::vector<int> pointVert(points_.size(), -1);
  std::vector<int> vertOf;  // the point of each entry of `verts`
  const auto vert = [&](int p) {
    if (pointVert[p] < 0) {
      pointVert[p] = static_cast<int>(verts.size());
      verts.push_back(points_[p].flat);
      vertOf.push_back(p);
    }
    return pointVert[p];
  };
  std::vector<EdgeM> edges;
  std::vector<std::pair<double, int>> hits;
  for (const Segment& s : segments_) {
    const vec3 a = points_[s.a].lifted, b = points_[s.b].lifted;
    hits.clear();
    for (const int v : on_) {
      const int p = vertPoint_[v];
      if (p != s.a && p != s.b && InsideSegment(points_[p].lifted, a, b, tol2_))
        hits.push_back({la::dot(points_[p].lifted - a, b - a), p});
    }
    std::sort(hits.begin(), hits.end());
    int prev = vert(s.a);
    for (const auto& [t, p] : hits) {
      edges.push_back({prev, vert(p), s.mult});
      prev = vert(p);
    }
    edges.push_back({prev, vert(s.b), s.mult});
  }

  for (const bool down : {false, true}) {
    if (down && !classes_[c].anyDown) break;
    const OverlapResult r =
        RemoveOverlaps2D(verts, edges, tol_, /*debug=*/false,
                         down ? WindRule::SliceDown : WindRule::SliceUp);
    if (r.edges.empty()) continue;
    // The points merged into each engine vertex.
    std::vector<std::vector<int>> merged(r.verts.size());
    for (size_t i = 0; i < r.inputVert2Merged.size(); ++i)
      merged[r.inputVert2Merged[i]].push_back(vertOf[i]);
    std::vector<int> id(r.verts.size(), -1);
    Kept kept = {c, down, {}};
    for (const OutEdge& e : r.edges) {
      for (const int v : {e.v0, e.v1})
        if (id[v] < 0) id[v] = NameVertex(c, r.verts[v], merged[v]);
      kept.edges.push_back({id[e.v0], id[e.v1]});
    }
    kept_.push_back(std::move(kept));
  }
}

int PerPlane::NameVertex(int c, vec2 flat, const std::vector<int>& merged) {
  const auto [it, isNew] = named_.try_emplace({flat.x, flat.y}, -1);
  if (!isNew) return it->second;
  const vec3 at = Lift(c, flat);
  int id = -1;
  std::vector<Name> names;
  for (const int p : merged) names.push_back(points_[p].name);
  ProposeNames(c, at, names);
  for (const Name& name : names) {
    const int accepted = AcceptName(name, at);
    if (accepted < 0) continue;
    if (id >= 0) Join(accepted, id);
    id = accepted;
  }
  if (id < 0)
    id = AddName({kPrivate, static_cast<int>(names_.size()), 0, 0}, at);
  return it->second = id;
}

// Every pair of lines through a vertex proposes names for it. A line cut from a
// class stands for that class, an edge in the plane for the classes of its own
// faces, and an edge also crosses each class of the other line.
void PerPlane::ProposeNames(int c, vec3 at, std::vector<Name>& names) {
  std::vector<const Segment*> near;
  for (const Segment& s : segments_)
    if (NearSegment(at, points_[s.a].lifted, points_[s.b].lifted, tol2_))
      near.push_back(&s);
  const auto collinear = [&](const Segment& s, const Segment& t) {
    const vec3 a = points_[s.a].lifted, b = points_[s.b].lifted,
               p = points_[t.a].lifted, q = points_[t.b].lifted;
    return NearLine(a, p, q, tol2_) && NearLine(b, p, q, tol2_) &&
           NearLine(p, a, b, tol2_) && NearLine(q, a, b, tol2_);
  };
  const auto sameLine = [](const Segment* a, const Segment* b) {
    return a->isEdge == b->isEdge && a->id == b->id;
  };
  std::stable_sort(near.begin(), near.end(),
                   [](const Segment* a, const Segment* b) {
                     return std::make_pair(a->isEdge, a->id) <
                            std::make_pair(b->isEdge, b->id);
                   });
  const auto classesOf = [&](const Segment& s) {
    std::vector<int> out;
    if (s.isEdge) {
      for (const int k : edgeClasses_[s.id])
        if (k != c) out.push_back(k);
    } else if (s.id >= 0) {
      out.push_back(s.id);
    }
    return out;
  };
  const auto pierce = [&](const Segment& s, const std::vector<int>& classes) {
    if (!s.isEdge) return;
    for (const int k : classes) {
      const int sa = Side(k, edges_[s.id].first);
      const int sb = Side(k, edges_[s.id].second);
      if (sa != sb) names.push_back({kPierce, s.id, k, 0});
    }
  };
  for (size_t i = 0, iEnd; i < near.size(); i = iEnd) {
    for (iEnd = i; iEnd < near.size() && sameLine(near[i], near[iEnd]);) ++iEnd;
    const std::vector<int> ci = classesOf(*near[i]);
    for (size_t j = iEnd, jEnd; j < near.size(); j = jEnd) {
      for (jEnd = j; jEnd < near.size() && sameLine(near[j], near[jEnd]);)
        ++jEnd;
      bool same = false;
      for (size_t k = i; k < iEnd && !same; ++k)
        for (size_t l = j; l < jEnd && !same; ++l)
          same = collinear(*near[k], *near[l]);
      if (same) continue;
      const std::vector<int> cj = classesOf(*near[j]);
      for (const int x : ci)
        for (const int y : cj) {
          if (x == y) continue;
          std::array<int, 3> k = {c, x, y};
          std::sort(k.begin(), k.end());
          names.push_back({kTriple, k[0], k[1], k[2]});
        }
      pierce(*near[i], cj);
      pierce(*near[j], ci);
    }
  }
}

Manifold::Impl PerPlane::Run(ExecutionContext::Impl* ctx, bool* resolved) {
  if (resolved) *resolved = false;
  Manifold::Impl out;
#ifdef MANIFOLD_DEBUG
  const std::vector<vec3> welded = pos_;
#endif
  FindClasses();
  height_.resize(pos_.size());
  side_.resize(pos_.size());
  vertPoint_.assign(pos_.size(), -1);
  edgePoint_.assign(edges_.size(), -1);
  for (size_t c = 0; c < classes_.size(); ++c) {
    if (IsCancelled(ctx)) {
      out.MakeEmpty(Manifold::Error::Cancelled);
      return out;
    }
    SolvePlane(static_cast<int>(c));
  }

  // One vertex per set of names, at the position of its best one.
  const int numName = static_cast<int>(names_.size());
  std::vector<int> root(numName), best(numName, -1);
  for (int i = 0; i < numName; ++i) {
    int& b = best[FindSet(i)];
    if (b < 0 || names_[i] < names_[b]) b = i;
  }
  for (int i = 0; i < numName; ++i) root[i] = best[FindSet(i)];

  std::vector<ivec3> tris;
  for (const Kept& kept : kept_) {
    const PlaneClass& cls = classes_[kept.cls];
    const mat2x3 projection = GetAxisAlignedProjection(cls.normal);
    std::unordered_map<int, int> flatOf;
    std::vector<vec2> flat;
    std::vector<int> vertOf;
    const auto vert = [&](int id) {
      const auto [it, isNew] =
          flatOf.try_emplace(root[id], static_cast<int>(flat.size()));
      if (isNew) {
        flat.push_back(projection * namePos_[root[id]]);
        vertOf.push_back(root[id]);
      }
      return it->second;
    };
    std::vector<OutEdge> edges;
    for (const auto& [a, b] : kept.edges)
      if (root[a] != root[b]) edges.push_back({vert(a), vert(b)});
    PolygonsIdx polys;
    for (const std::vector<int>& loop : OutEdgesToLoops(flat, edges)) {
      SimplePolygonIdx& poly = polys.emplace_back();
      for (const int v : loop) poly.push_back({flat[v], vertOf[v]});
    }
    if (polys.empty()) continue;
    for (ivec3 tri : TriangulateIdx(polys, eps_)) {
      if (kept.down) std::swap(tri[1], tri[2]);
      tris.push_back(tri);
    }
  }

  // Closed means that every edge is used as often one way as the other.
  std::map<std::pair<int, int>, int> uses;
  for (const ivec3 tri : tris)
    for (const int i : {0, 1, 2}) {
      const int a = tri[i], b = tri[Next3(i)];
      uses[std::minmax(a, b)] += a < b ? 1 : -1;
    }
  int open = 0;
  for (const auto& [edge, count] : uses) open += count != 0;
#ifdef MANIFOLD_DEBUG
  if (ManifoldParams().verbose > 0) {
    int numPrivate = 0;
    for (const Name& name : names_) numPrivate += name[0] == kPrivate;
    std::cout << "per plane: eps " << eps_ << ", " << classes_.size()
              << " planes, " << names_.size() << " names, " << numPrivate
              << " private, " << tris.size() << " triangles, " << open
              << " open edges" << std::endl;
    int numMoved = 0;
    double longest = 0;
    for (size_t v = 0; v < pos_.size(); ++v) {
      const double moved = la::length(pos_[v] - welded[v]);
      numMoved += moved > 0;
      longest = std::max(longest, moved);
    }
    std::cout << "  shared: tol " << tol_ << ", " << numMoved
              << " verts moved, longest " << longest / eps_ << " eps, "
              << refusedFaces_ << " faces refused" << std::endl;
    int shown = 0;
    for (const auto& [edge, count] : uses) {
      if (count == 0 || ++shown > 12) continue;
      std::cout << "  open x" << count;
      for (const int v : {edge.first, edge.second}) {
        const vec3 p = namePos_[v];
        std::cout << " {" << names_[v][0] << " " << names_[v][1] << " "
                  << names_[v][2] << " " << names_[v][3] << "}("
                  << std::setprecision(17) << p.x << ", " << p.y << ", " << p.z
                  << ")";
      }
      std::cout << std::endl;
    }
  }
#endif

  MeshGL64 mesh;
  mesh.numProp = 3;
  std::vector<int> compact(numName, -1);
  for (const ivec3 tri : tris)
    for (const int i : {0, 1, 2}) {
      int& v = compact[tri[i]];
      if (v < 0) {
        v = static_cast<int>(mesh.NumVert());
        const vec3 p = namePos_[tri[i]];
        mesh.vertProperties.insert(mesh.vertProperties.end(), {p.x, p.y, p.z});
      }
      mesh.triVerts.push_back(v);
    }
  // An open mesh has no halfedge form. The constructor turns it into an empty
  // mesh whose status is NotManifold.
  out = Manifold::Impl(mesh);
  if (out.status_ != Manifold::Error::NoError) return out;
  out.relPrecision_ = relPrecision_;
  out.CalculateBBox();
  if (resolved) *resolved = open == 0;
  return out;
}

}  // namespace

Manifold::Impl RemoveOverlapsPerPlane(const Manifold::Impl& in,
                                      ExecutionContext::Impl* ctx,
                                      bool* resolved) {
  static const Shared shared = [] {
    const auto off = [](const char* name) {
      return std::getenv(name) != nullptr;
    };
    const bool alone = off("MANIFOLD_PER_PLANE_ALONE");
    return Shared{!alone && !off("MANIFOLD_PER_PLANE_NO_BIND"),
                  !alone && !off("MANIFOLD_PER_PLANE_NO_TOL"),
                  !alone && !off("MANIFOLD_PER_PLANE_NO_STRAIGHT")};
  }();
  if (in.status_ != Manifold::Error::NoError || in.IsEmpty()) {
    if (resolved) *resolved = in.status_ == Manifold::Error::NoError;
    return in;
  }
  return PerPlane(in, shared).Run(ctx, resolved);
}

}  // namespace manifold
