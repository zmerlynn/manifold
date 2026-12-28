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

// A standalone fuzzer for Manifold::RemoveOverlaps(). It uses the public API
// only. Each case runs in a forked child, so a crash, a hang or a memory
// blowup is one result line and not the end of the run.
//
//   overlap_fuzz run <gen> <begin> <end>     one result line per seed
//   overlap_fuzz dump <gen> <seed>           the input as a witness file
//   overlap_fuzz cpp <gen> <seed>            the input as a C++ test body
//   overlap_fuzz file <witness>              check a witness file
//   overlap_fuzz cppfile <witness>           a witness file as a C++ test body
//   overlap_fuzz shrink <gen> <seed> <FLAG> <out>   shrink, keep FLAG failing
//   overlap_fuzz shrinkfile <witness> <FLAG> <out>
//   overlap_fuzz show <witness>              input, result, second result, and
//                                            the verts that another order moves
//   overlap_fuzz xshow <witness>             the deepest self crossing
//   overlap_fuzz wind <witness> x y z        the winding at a point
//   overlap_fuzz parts <witness>             the volume of each connected part
//   overlap_fuzz probe <gen> <seed>          the worst wrong point of a case
//   overlap_fuzz propshow <gen> <seed>       the verts with wrong properties
//
// Generators: lattice, near, scale, winding, selfshell, props, mutate, pprops,
// fprops. Witnesses are in test/overlap_fuzz_witnesses, each with its input as
// a C++ test body beside it.
//
// Environment: FUZZ_ORACLES=FLAG,FLAG runs only those optional checks.
// FUZZ_DEEP=n makes DEEP mean deeper than n times the precision.
// FUZZ_CONTROL=1 gives the operator the input without its last part, to show
// that the winding check can fail.

#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

#include <quadmath.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "manifold/manifold.h"

using namespace manifold;

namespace {

// ---------------------------------------------------------------- random

struct Rng {
  uint64_t s;
  explicit Rng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ull + 12345) {
    next();
    next();
  }
  uint64_t next() {
    uint64_t z = (s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
  }
  int u(int n) { return int(next() % uint64_t(n)); }
  double d() { return double(next() >> 11) * 0x1p-53; }
  double range(double a, double b) { return a + (b - a) * d(); }
  double logu(double a, double b) { return a * std::pow(b / a, d()); }
  bool p(double q) { return d() < q; }
  vec3 dir() {
    for (;;) {
      const vec3 v(range(-1, 1), range(-1, 1), range(-1, 1));
      const double l = la::length(v);
      if (l > 0.1 && l <= 1) return v / l;
    }
  }
};

// ---------------------------------------------------------------- meshes

vec3 Pos(const MeshGL64& m, size_t v) {
  return vec3(m.vertProperties[m.numProp * v], m.vertProperties[m.numProp * v + 1],
              m.vertProperties[m.numProp * v + 2]);
}

void SetPos(MeshGL64& m, size_t v, vec3 p) {
  for (int k : {0, 1, 2}) m.vertProperties[m.numProp * v + k] = p[k];
}

MeshGL64 Plain() {
  MeshGL64 m;
  m.numProp = 3;
  return m;
}

MeshGL64 FromManifold(const Manifold& in) {
  const MeshGL64 g = in.GetMeshGL64();
  MeshGL64 m = Plain();
  for (size_t v = 0; v < g.NumVert(); ++v)
    for (int k : {0, 1, 2}) m.vertProperties.push_back(g.vertProperties[g.numProp * v + k]);
  m.triVerts = g.triVerts;
  return m;
}

MeshGL64 Tet(const vec3 p[4]) {
  MeshGL64 m = Plain();
  for (int i = 0; i < 4; ++i)
    for (int k : {0, 1, 2}) m.vertProperties.push_back(p[i][k]);
  const bool pos = la::dot(p[1] - p[0], la::cross(p[2] - p[0], p[3] - p[0])) > 0;
  const int t[4][3] = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
  for (const auto& f : t)
    for (int i : {0, pos ? 1 : 2, pos ? 2 : 1}) m.triVerts.push_back(f[i]);
  return m;
}

void Flip(MeshGL64& m) {
  for (size_t t = 0; t < m.NumTri(); ++t) std::swap(m.triVerts[3 * t + 1], m.triVerts[3 * t + 2]);
}

void Map(MeshGL64& m, const std::function<vec3(vec3)>& f) {
  for (size_t v = 0; v < m.NumVert(); ++v) SetPos(m, v, f(Pos(m, v)));
}

void Append(MeshGL64& dst, const MeshGL64& src) {
  const size_t first = dst.NumVert();
  dst.vertProperties.insert(dst.vertProperties.end(), src.vertProperties.begin(),
                            src.vertProperties.end());
  for (auto v : src.triVerts) dst.triVerts.push_back(first + v);
}

using Parts = std::vector<MeshGL64>;

MeshGL64 Assemble(const Parts& parts) {
  MeshGL64 m = Plain();
  for (const MeshGL64& p : parts) Append(m, p);
  return m;
}

// The connected parts of a mesh, as a part number for each triangle.
std::vector<int> PartOfTri(const MeshGL64& m, int& numPart) {
  std::vector<int> parent(m.NumVert());
  std::iota(parent.begin(), parent.end(), 0);
  std::function<int(int)> find = [&](int v) {
    while (parent[v] != v) v = parent[v] = parent[parent[v]];
    return v;
  };
  for (size_t t = 0; t < m.NumTri(); ++t)
    for (int i : {1, 2}) parent[find(m.triVerts[3 * t + i])] = find(m.triVerts[3 * t]);
  std::map<int, int> name;
  std::vector<int> out(m.NumTri());
  for (size_t t = 0; t < m.NumTri(); ++t) {
    const int r = find(m.triVerts[3 * t]);
    if (!name.count(r)) {
      const int n = name.size();
      name[r] = n;
    }
    out[t] = name[r];
  }
  numPart = name.size();
  return out;
}

MeshGL64 Compact(const MeshGL64& m) {
  std::vector<int> map(m.NumVert(), -1);
  MeshGL64 out = Plain();
  for (auto v : m.triVerts) {
    if (map[v] < 0) {
      map[v] = out.NumVert();
      for (int k : {0, 1, 2}) out.vertProperties.push_back(m.vertProperties[m.numProp * v + k]);
    }
    out.triVerts.push_back(map[v]);
  }
  return out;
}

double MaxAbs(const MeshGL64& m) {
  double s = 0;
  for (size_t v = 0; v < m.NumVert(); ++v)
    for (int k : {0, 1, 2}) s = std::max(s, std::abs(m.vertProperties[m.numProp * v + k]));
  return s;
}

// ---------------------------------------------------------------- cases

struct Case {
  MeshGL64 mesh;
  double prec = 0;       // for WithPrecision, 0 leaves the default
  bool asFloat = false;  // goes in as a MeshGL
  // For the property oracle.
  std::vector<std::array<double, 4>> affine;  // channel 3 + i = a . pos + b
  int constChannel = -1;
  // 1: each vert carries its position as a property. 2: each triangle carries
  // a constant, on verts of its own.
  int autoProps = 0;
  std::string note;
};

// Gives each triangle three verts of its own, with one more property that is
// the same at its three corners: 1 + (the number of the triangle modulo 7).
MeshGL64 FaceConst(const MeshGL64& in) {
  MeshGL64 m;
  m.numProp = 4;
  std::vector<int64_t> first(in.NumVert(), -1);
  for (size_t t = 0; t < in.NumTri(); ++t)
    for (int i : {0, 1, 2}) {
      const uint64_t v = in.triVerts[3 * t + i];
      const uint64_t now = m.NumVert();
      for (int k : {0, 1, 2}) m.vertProperties.push_back(in.vertProperties[in.numProp * v + k]);
      m.vertProperties.push_back(1 + t % 7);
      m.triVerts.push_back(now);
      if (first[v] < 0) {
        first[v] = now;
      } else {
        m.mergeFromVert.push_back(now);
        m.mergeToVert.push_back(first[v]);
      }
    }
  return m;
}

Manifold Build(const Case& c) {
  if (c.autoProps == 2) {
    Case s = c;
    s.mesh = FaceConst(c.mesh);
    s.autoProps = 0;
    return Build(s);
  }
  Manifold m;
  if (c.asFloat) {
    MeshGL f;
    f.numProp = c.mesh.numProp;
    for (double x : c.mesh.vertProperties) f.vertProperties.push_back(float(x));
    for (auto v : c.mesh.triVerts) f.triVerts.push_back(uint32_t(v));
    for (auto v : c.mesh.mergeFromVert) f.mergeFromVert.push_back(uint32_t(v));
    for (auto v : c.mesh.mergeToVert) f.mergeToVert.push_back(uint32_t(v));
    for (auto v : c.mesh.runIndex) f.runIndex.push_back(uint32_t(v));
    f.runOriginalID = c.mesh.runOriginalID;
    m = Manifold(f);
  } else {
    m = Manifold(c.mesh);
  }
  if (c.prec > 0) m = m.WithPrecision(c.prec);
  if (c.autoProps == 1)
    m = m.SetProperties(3, [](double* prop, vec3 pos, const double*) {
      for (int i : {0, 1, 2}) prop[i] = pos[i];
    });
  return m;
}

const double kPrecs[] = {0, 0, 0, 1e-11, 1e-10, 1e-9, 1e-8, -1, -1, 1e-6, 1e-5};

void PickPrec(Rng& r, Case& c) {
  const double p = kPrecs[r.u(sizeof(kPrecs) / sizeof(kPrecs[0]))];
  if (p < 0)
    c.asFloat = true;
  else
    c.prec = p;
}

double RelPrec(const Case& c) {
  if (c.prec > 0) return std::max(c.prec, 1e-12);
  return c.asFloat ? kDefaultRelativePrecision : kMinRelativePrecision;
}

// ---------------------------------------------------------------- shapes

vec3 LatticePoint(Rng& r, int L) { return vec3(r.u(L + 1), r.u(L + 1), r.u(L + 1)); }

MeshGL64 LatticeShape(Rng& r, int L) {
  for (;;) {
    const int type = r.u(9);
    if (type < 4) {
      vec3 p[4];
      for (auto& q : p) q = LatticePoint(r, L);
      if (la::dot(p[1] - p[0], la::cross(p[2] - p[0], p[3] - p[0])) == 0) continue;
      return Tet(p);
    }
    if (type < 7) {
      vec3 lo, hi;
      for (int k : {0, 1, 2}) {
        lo[k] = r.u(L);
        hi[k] = lo[k] + 1 + r.u(L - int(lo[k]));
      }
      return FromManifold(Manifold::Cube(hi - lo).Translate(lo));
    }
    std::vector<vec3> pts;
    const int n = 5 + r.u(4);
    for (int i = 0; i < n; ++i) pts.push_back(LatticePoint(r, L));
    const Manifold hull = Manifold::Hull(pts);
    if (hull.IsEmpty() || hull.Status() != Manifold::Error::NoError) continue;
    return FromManifold(hull);
  }
}

Parts LatticeParts(Rng& r, int minPart = 1) {
  const int Ls[] = {2, 3, 4, 6};
  const int L = Ls[r.u(4)];
  const int n = minPart + r.u(8);
  Parts parts;
  for (int i = 0; i < n; ++i) {
    MeshGL64 m;
    if (i > 0 && r.p(0.15)) {
      m = parts[r.u(i)];
      if (r.p(0.4)) {
        const vec3 t(r.u(3) - 1, r.u(3) - 1, r.u(3) - 1);
        Map(m, [&](vec3 v) { return v + t; });
      }
      if (r.p(0.3)) Flip(m);
    } else {
      m = LatticeShape(r, L);
      if (r.p(0.25)) Flip(m);
    }
    parts.push_back(m);
  }
  return parts;
}

mat3 RandomRotation(Rng& r) {
  const vec3 a = r.dir();
  vec3 b = la::cross(a, r.dir());
  b = la::normalize(b);
  const vec3 c = la::cross(a, b);
  return mat3(a, b, c);
}

Parts GeneralParts(Rng& r) {
  const int n = 1 + r.u(5);
  Parts parts;
  for (int i = 0; i < n; ++i) {
    MeshGL64 m = r.p(0.5) ? FromManifold(Manifold::Sphere(1, {4 * (1 + r.u(4))}))
                          : FromManifold(Manifold::Cube(vec3(1.5), true));
    const mat3 rot = RandomRotation(r);
    const vec3 t(r.range(-1, 1), r.range(-1, 1), r.range(-1, 1));
    const double s = r.range(0.5, 1.5);
    Map(m, [&](vec3 v) { return s * (rot * v) + t; });
    if (r.p(0.25)) Flip(m);
    parts.push_back(m);
  }
  return parts;
}

double PartsScale(const Parts& parts) {
  double s = 0;
  for (const auto& p : parts) s = std::max(s, MaxAbs(p));
  return s;
}

// Moves parts or verts by about the precision.
void Perturb(Rng& r, Parts& parts, double tol) {
  const int mode = r.u(6);
  const double scale = PartsScale(parts);
  if (mode == 3 || mode == 4) {
    const mat3 rot = RandomRotation(r);
    const vec3 t = r.p(0.5) ? vec3(0.0) : vec3(r.range(-9, 9), r.range(-9, 9), r.range(-9, 9));
    for (auto& p : parts) Map(p, [&](vec3 v) { return rot * v + t; });
    if (mode == 3) return;
  }
  for (auto& p : parts) {
    if (r.p(0.3)) continue;
    const double m = r.logu(0.01, 100);
    if (mode == 0 || mode == 4) {
      const vec3 t = m * tol * r.dir();
      Map(p, [&](vec3 v) { return v + t; });
    } else if (mode == 1) {
      Map(p, [&](vec3 v) { return v + m * tol * r.dir(); });
    } else if (mode == 2) {
      const double ulp = std::nextafter(scale, 2 * scale) - scale;
      const int axis = r.u(3);
      const double t = (1 + r.u(100)) * ulp * (r.p(0.5) ? 1.0 : -1.0);
      Map(p, [&](vec3 v) {
        v[axis] += t;
        return v;
      });
    } else {
      const double f = 1 + m * tol / std::max(scale, 1e-300) * (r.p(0.5) ? 1.0 : -1.0);
      Map(p, [&](vec3 v) { return v * f; });
    }
  }
}

// Joins two triangles of a mesh by a band, so that their parts become one
// shell. The two triangles go.
void Bridge(MeshGL64& m, size_t ta, size_t tb) {
  uint64_t a[3], c[3];
  for (int i : {0, 1, 2}) a[i] = m.triVerts[3 * ta + i];
  c[0] = m.triVerts[3 * tb];
  c[1] = m.triVerts[3 * tb + 2];
  c[2] = m.triVerts[3 * tb + 1];
  std::vector<uint64_t> tris;
  for (size_t t = 0; t < m.NumTri(); ++t)
    if (t != ta && t != tb)
      for (int i : {0, 1, 2}) tris.push_back(m.triVerts[3 * t + i]);
  for (int i : {0, 1, 2}) {
    const int j = (i + 1) % 3;
    for (uint64_t v : {a[i], a[j], c[j], a[i], c[j], c[i]}) tris.push_back(v);
  }
  m.triVerts = tris;
}

std::vector<vec3> VertNormals(const MeshGL64& m) {
  std::vector<vec3> n(m.NumVert(), vec3(0.0));
  for (size_t t = 0; t < m.NumTri(); ++t) {
    vec3 v[3];
    for (int i : {0, 1, 2}) v[i] = Pos(m, m.triVerts[3 * t + i]);
    const vec3 c = la::cross(v[1] - v[0], v[2] - v[0]);
    for (int i : {0, 1, 2}) n[m.triVerts[3 * t + i]] += c;
  }
  for (auto& x : n) {
    const double l = la::length(x);
    if (l > 0) x /= l;
  }
  return n;
}

MeshGL64 Tube(const std::vector<vec3>& path, double radius, int numSide) {
  const int numRing = path.size();
  MeshGL64 mesh = Plain();
  for (int i = 0; i < numRing; ++i) {
    const vec3 along =
        la::normalize(path[(i + 1) % numRing] - path[(i + numRing - 1) % numRing]);
    vec3 ref(0, 0, 1);
    if (std::abs(along.z) > 0.9) ref = vec3(1, 0, 0);
    const vec3 x = la::normalize(la::cross(along, ref));
    const vec3 y = la::cross(along, x);
    for (int j = 0; j < numSide; ++j) {
      const double a = kTwoPi * j / numSide;
      const vec3 p = path[i] + radius * (std::cos(a) * x + std::sin(a) * y);
      for (int k : {0, 1, 2}) mesh.vertProperties.push_back(p[k]);
      const uint64_t right = (j + 1) % numSide, next = (i + 1) % numRing;
      const uint64_t v[] = {uint64_t(i * numSide + j), uint64_t(i * numSide + right),
                            uint64_t(next * numSide + j), uint64_t(next * numSide + right)};
      for (int k : {0, 1, 2, 1, 3, 2}) mesh.triVerts.push_back(v[k]);
    }
  }
  return mesh;
}

// ---------------------------------------------------------------- generators

Case Make(const std::string& gen, uint64_t seed);

Case GenLattice(Rng& r) {
  Case c;
  Parts parts = LatticeParts(r);
  if (r.p(0.3)) {
    const double s = std::ldexp(1.0, -r.u(12));
    const vec3 t(r.u(9) - 4, r.u(9) - 4, r.u(9) - 4);
    for (auto& p : parts) Map(p, [&](vec3 v) { return v * s + t; });
  }
  c.mesh = Assemble(parts);
  if (r.p(0.3)) PickPrec(r, c);
  return c;
}

Case GenNear(Rng& r) {
  Case c;
  PickPrec(r, c);
  Parts parts = LatticeParts(r, 2);
  const double tol = RelPrec(c) * PartsScale(parts);
  Perturb(r, parts, tol);
  c.mesh = Assemble(parts);
  return c;
}

Case GenScale(Rng& r) {
  Case c;
  PickPrec(r, c);
  Parts parts = LatticeParts(r);
  if (r.p(0.3)) Perturb(r, parts, RelPrec(c) * PartsScale(parts));
  const int mode = r.u(6);
  c.note = "mode" + std::to_string(mode);
  if (mode == 0) {
    const double s = std::ldexp(1.0, r.u(201) - 100);
    for (auto& p : parts) Map(p, [&](vec3 v) { return v * s; });
  } else if (mode == 1) {
    const double s = std::ldexp(1.0, 30 + r.u(71));
    const double off = s * std::ldexp(1.0, r.u(56));
    const vec3 t = off * vec3(r.u(7) - 3, r.u(7) - 3, r.u(7) - 3);
    for (auto& p : parts) Map(p, [&](vec3 v) { return v * s + t; });
  } else if (mode == 2) {
    const int num = 1 + r.u(3);
    for (int i = 0; i < num; ++i) {
      MeshGL64 m = LatticeShape(r, 2);
      const double s = std::ldexp(1.0, -(8 + r.u(53)));
      const vec3 at = r.p(0.5) ? LatticePoint(r, 3)
                               : vec3(r.range(0, 3), r.range(0, 3), r.range(0, 3));
      Map(m, [&](vec3 v) { return (v - vec3(1.0)) * s + at; });
      if (r.p(0.25)) Flip(m);
      parts.push_back(m);
    }
  } else if (mode == 3) {
    const int axis = r.u(3);
    const double s = std::ldexp(1.0, -(10 + r.u(51)));
    const bool all = r.p(0.5);
    const size_t which = r.u(parts.size());
    for (size_t i = 0; i < parts.size(); ++i)
      if (all || i == which)
        Map(parts[i], [&](vec3 v) {
          v[axis] *= s;
          return v;
        });
  } else if (mode == 4) {
    const int axis = r.u(3);
    const size_t which = r.u(parts.size());
    const double at = r.u(4);
    Map(parts[which], [&](vec3 v) {
      v[axis] = at;
      return v;
    });
  } else {
    const int sub = r.u(4);
    if (sub == 0) parts.clear();
    if (sub <= 1) {
      MeshGL64 m = Plain();
      for (int i = 0; i < 3; ++i) {
        const vec3 p = LatticePoint(r, 3);
        for (int k : {0, 1, 2}) m.vertProperties.push_back(p[k]);
      }
      m.triVerts = {0, 1, 2, 0, 2, 1};
      parts.push_back(m);
    } else if (sub == 2) {
      parts.resize(1);
    } else {
      parts.clear();
    }
  }
  c.mesh = Assemble(parts);
  return c;
}

Case GenWinding(Rng& r) {
  Case c;
  if (r.p(0.4)) PickPrec(r, c);
  const bool lattice = r.p(0.7);
  const Parts base = lattice ? LatticeParts(r) : GeneralParts(r);
  const int mode = r.u(3);
  c.note = "mode" + std::to_string(mode);
  Parts parts;
  if (mode == 1) {
    const vec3 center = lattice ? vec3(2 * r.u(2), 2 * r.u(2), 2 * r.u(2)) : vec3(0.0);
    const double factors[] = {1, 0.5, 0.25, 0.75, 1, 0.5};
    const int n = 2 + r.u(4);
    for (int i = 0; i < n; ++i) {
      const double f = factors[r.u(6)];
      for (MeshGL64 p : base) {
        Map(p, [&](vec3 v) { return (v - center) * f + center; });
        if (r.p(0.3)) Flip(p);
        parts.push_back(p);
      }
    }
  } else {
    const int k = 2 + r.u(5);
    for (int i = 0; i < k; ++i) {
      Parts copy = base;
      const bool flip = r.p(0.3);
      for (auto& p : copy)
        if (flip) Flip(p);
      if (mode == 2 && i > 0) {
        const vec3 t = r.logu(0.01, 100) * RelPrec(c) * PartsScale(base) * r.dir();
        for (auto& p : copy) Map(p, [&](vec3 v) { return v + t; });
      }
      parts.insert(parts.end(), copy.begin(), copy.end());
    }
  }
  c.mesh = Assemble(parts);
  return c;
}

Case GenSelfShell(Rng& r) {
  Case c;
  if (r.p(0.3)) PickPrec(r, c);
  const int mode = r.u(7);
  c.note = "mode" + std::to_string(mode);
  MeshGL64 m;
  if (mode == 0) {
    m = r.p(0.5) ? FromManifold(Manifold::Sphere(1, {4 * (2 + r.u(5))}))
                 : FromManifold(Manifold::Cube(vec3(2.0), true).Refine(2 + r.u(4)));
    const double A = r.logu(0.3, 2);
    vec3 f[3];
    double ph[3];
    for (int i : {0, 1, 2}) {
      f[i] = r.range(1, 4) * r.dir();
      ph[i] = r.range(0, 6);
    }
    Map(m, [&](vec3 v) {
      return v + A * vec3(std::sin(la::dot(f[0], v) + ph[0]), std::sin(la::dot(f[1], v) + ph[1]),
                          std::sin(la::dot(f[2], v) + ph[2]));
    });
  } else if (mode == 1) {
    // Verts on a dyadic lattice. Pushes and folds keep them there, so walls
    // land exactly on each other.
    const int n = 2 + r.u(5);
    m = FromManifold(Manifold::Cube(vec3(double(n))).Refine(n));
    Map(m, [](vec3 v) { return vec3(std::round(v.x), std::round(v.y), std::round(v.z)); });
    const int numOp = 1 + r.u(3);
    for (int op = 0; op < numOp; ++op) {
      const int axis = r.u(3), other = (axis + 1 + r.u(2)) % 3;
      const double cut = r.u(n + 1), gate = r.u(n + 1);
      const double d = 1 + r.u(n);
      const int kind = r.u(4);
      const bool partial = r.p(0.5);
      Map(m, [&](vec3 v) {
        if (partial && v[other] < gate) return v;
        if (kind == 0 && v[axis] > cut) v[axis] -= d;
        if (kind == 1 && v[axis] > cut) v[axis] = 2 * cut - v[axis];
        if (kind == 2 && v[axis] == cut) v[other] -= d;
        if (kind == 3 && v[axis] > cut) v[other] += d * (v[axis] - cut);
        return v;
      });
    }
  } else if (mode == 2) {
    m = FromManifold(Manifold::Sphere(1, {4 * (2 + r.u(5))}));
    const vec3 s(r.range(0.5, 1.5), r.range(0.5, 1.5), r.range(0.1, 0.5));
    Map(m, [&](vec3 v) { return v * s; });
    if (r.p(0.5)) {
      const double A = r.range(0.05, 0.3);
      const vec3 f = r.range(2, 6) * r.dir();
      Map(m, [&](vec3 v) { return v + A * vec3(0, 0, std::sin(la::dot(f, v))); });
    }
    const std::vector<vec3> n = VertNormals(m);
    const double d = r.range(0.1, 1) * (r.p(0.8) ? -1 : 1);
    for (size_t v = 0; v < m.NumVert(); ++v) SetPos(m, v, Pos(m, v) + d * n[v]);
  } else if (mode == 3) {
    const int n = 2 + r.u(3);
    m = FromManifold(Manifold::Cube(vec3(1, 1, 4), true).Refine(2 * n));
    const double k = r.range(0, 3), bend = r.range(0.5, 2.5), R = r.range(0.6, 2);
    const bool doBend = r.p(0.6);
    Map(m, [&](vec3 v) {
      const double a = k * v.z * std::abs(v.z);
      v = vec3(v.x * std::cos(a) - v.y * std::sin(a), v.x * std::sin(a) + v.y * std::cos(a), v.z);
      if (doBend) {
        const double t = bend * v.z;
        v = vec3((R + v.x) * std::cos(t), v.y, (R + v.x) * std::sin(t));
      }
      return v;
    });
  } else if (mode == 4) {
    const int numRing = 16 + r.u(49), numSide = 3 + r.u(6);
    const int a = 1 + r.u(3), b = 1 + r.u(3), cc = 1 + r.u(3);
    const double p1 = r.range(0, 6), p2 = r.range(0, 6);
    std::vector<vec3> path;
    for (int i = 0; i < numRing; ++i) {
      const double t = kTwoPi * i / numRing;
      path.push_back(2.0 * vec3(std::sin(a * t + p1), std::sin(b * t), std::sin(cc * t + p2)));
    }
    m = Tube(path, r.range(0.2, 1.2), numSide);
  } else {
    Parts parts;
    const int kind = r.u(3);
    if (kind == 0) {
      parts = LatticeParts(r, 2);
    } else if (kind == 1) {
      parts = LatticeParts(r, 2);
      Perturb(r, parts, RelPrec(c) * PartsScale(parts));
    } else {
      parts = GeneralParts(r);
      parts.push_back(GeneralParts(r)[0]);
    }
    m = Assemble(parts);
    // Join each part to the next one.
    size_t firstTri = 0;
    std::vector<std::pair<size_t, size_t>> range;
    for (const auto& p : parts) {
      range.push_back({firstTri, firstTri + p.NumTri()});
      firstTri += p.NumTri();
    }
    // Bridge from the last pair to the first, so that earlier indices hold.
    // Each bridge takes one triangle of each part. A part with at least four
    // triangles can give two.
    std::vector<std::pair<size_t, size_t>> pairs;
    std::set<size_t> used;
    for (size_t i = 0; i + 1 < parts.size(); ++i) {
      size_t ta, tb;
      int tries = 0;
      do ta = range[i].first + r.u(parts[i].NumTri());
      while (used.count(ta) && ++tries < 50);
      tries = 0;
      do tb = range[i + 1].first + r.u(parts[i + 1].NumTri());
      while (used.count(tb) && ++tries < 50);
      used.insert(ta);
      used.insert(tb);
      pairs.push_back({ta, tb});
    }
    // Do all bridges at once.
    std::vector<uint64_t> tris;
    for (size_t t = 0; t < m.NumTri(); ++t)
      if (!used.count(t))
        for (int i : {0, 1, 2}) tris.push_back(m.triVerts[3 * t + i]);
    for (const auto& pr : pairs) {
      uint64_t a[3], cv[3];
      for (int i : {0, 1, 2}) a[i] = m.triVerts[3 * pr.first + i];
      cv[0] = m.triVerts[3 * pr.second];
      cv[1] = m.triVerts[3 * pr.second + 2];
      cv[2] = m.triVerts[3 * pr.second + 1];
      for (int i : {0, 1, 2}) {
        const int j = (i + 1) % 3;
        for (uint64_t v : {a[i], a[j], cv[j], a[i], cv[j], cv[i]}) tris.push_back(v);
      }
    }
    m.triVerts = tris;
    c.note += "k" + std::to_string(kind);
  }
  if (mode != 1 && mode < 5 && r.p(0.3)) {
    const double q = std::ldexp(1.0, -r.u(4));
    Map(m, [&](vec3 v) {
      return q * vec3(std::round(v.x / q), std::round(v.y / q), std::round(v.z / q));
    });
    c.note += "q";
  }
  c.mesh = m;
  return c;
}

const char* const kBaseGens[] = {"lattice", "near", "winding", "selfshell"};

Case GenProps(Rng& r) {
  Case c = Make(kBaseGens[r.u(4)], r.next() % 1000000);
  const MeshGL64 in = c.mesh;
  const int numAffine = 1 + r.u(3);
  const bool split = r.p(0.5);
  MeshGL64 m;
  m.numProp = 3 + numAffine + 1;
  c.constChannel = 3 + numAffine;
  for (int i = 0; i < numAffine; ++i)
    c.affine.push_back({r.range(-2, 2), r.range(-2, 2), r.range(-2, 2), r.range(-5, 5)});
  const auto addVert = [&](vec3 p, double k) {
    for (int j : {0, 1, 2}) m.vertProperties.push_back(p[j]);
    for (const auto& a : c.affine)
      m.vertProperties.push_back(a[0] * p.x + a[1] * p.y + a[2] * p.z + a[3]);
    m.vertProperties.push_back(k);
    return m.NumVert() - 1;
  };
  for (size_t v = 0; v < in.NumVert(); ++v) addVert(Pos(in, v), 0);
  std::vector<char> seen(in.NumVert(), 0);
  for (size_t t = 0; t < in.NumTri(); ++t) {
    const double k = split ? 1 + r.u(5) : 0;
    for (int i : {0, 1, 2}) {
      const uint64_t v = in.triVerts[3 * t + i];
      if (!split) {
        m.triVerts.push_back(v);
      } else if (!seen[v]) {
        seen[v] = 1;
        m.vertProperties[m.numProp * v + c.constChannel] = k;
        m.triVerts.push_back(v);
      } else {
        const uint64_t dup = addVert(Pos(in, v), k);
        m.mergeFromVert.push_back(dup);
        m.mergeToVert.push_back(v);
        m.triVerts.push_back(dup);
      }
    }
  }
  const int numRun = 1 + r.u(3);
  if (numRun > 1 || r.p(0.5)) {
    const uint32_t id = Manifold::ReserveIDs(numRun);
    m.runIndex.push_back(0);
    for (int i = 1; i < numRun; ++i) m.runIndex.push_back(3 * (in.NumTri() * i / numRun));
    m.runIndex.push_back(3 * in.NumTri());
    for (int i = 0; i < numRun; ++i) m.runOriginalID.push_back(id + i);
  }
  c.mesh = m;
  c.note += split ? "+split" : "+shared";
  return c;
}

Case GenMutate(Rng& r) {
  const char* base = kBaseGens[r.u(4)];
  Case c = Make(base, r.next() % 1000000);
  MeshGL64& m = c.mesh;
  if (m.NumTri() == 0) return c;
  const double scale = std::max(MaxAbs(m), 1e-300);
  const double tol = RelPrec(c) * scale;
  int numPart;
  const std::vector<int> part = PartOfTri(m, numPart);
  const int which = r.u(numPart);
  const int kind = r.u(5);
  c.note += std::string("<") + base + ">mut" + std::to_string(kind);
  if (kind == 0) {
    const size_t v = r.u(m.NumVert());
    const int sub = r.u(3);
    if (sub == 0)
      SetPos(m, v, Pos(m, v) + r.logu(0.01, 1000) * tol * r.dir());
    else if (sub == 1)
      SetPos(m, v, Pos(m, v) + r.logu(1e-3, 0.5) * scale * r.dir());
    else
      SetPos(m, v, Pos(m, r.u(m.NumVert())));
  } else if (kind == 1) {
    for (size_t t = 0; t < m.NumTri(); ++t)
      if (part[t] == which) std::swap(m.triVerts[3 * t + 1], m.triVerts[3 * t + 2]);
  } else if (kind == 2 || kind == 3) {
    MeshGL64 copy = Plain();
    copy.vertProperties = m.vertProperties;
    for (size_t t = 0; t < m.NumTri(); ++t)
      if (part[t] == which)
        for (int i : {0, kind == 3 ? 2 : 1, kind == 3 ? 1 : 2})
          copy.triVerts.push_back(m.triVerts[3 * t + i]);
    copy = Compact(copy);
    const int sub = r.u(3);
    if (sub == 1) {
      const vec3 t = r.logu(0.01, 100) * tol * r.dir();
      Map(copy, [&](vec3 v) { return v + t; });
    } else if (sub == 2) {
      const vec3 t = r.logu(1e-3, 0.5) * scale * r.dir();
      Map(copy, [&](vec3 v) { return v + t; });
    }
    Append(m, copy);
  } else {
    std::vector<size_t> order(m.NumTri());
    std::iota(order.begin(), order.end(), 0);
    for (size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[r.u(i)]);
    std::vector<uint64_t> tris;
    for (size_t t : order)
      for (int i : {0, 1, 2}) tris.push_back(m.triVerts[3 * t + i]);
    m.triVerts = tris;
  }
  return c;
}

Case Make(const std::string& gen, uint64_t seed) {
  uint64_t salt = 0;
  for (char ch : gen) salt = salt * 131 + ch;
  Rng r(seed * 1000003 + salt);
  if (gen == "lattice") return GenLattice(r);
  if (gen == "near") return GenNear(r);
  if (gen == "scale") return GenScale(r);
  if (gen == "winding") return GenWinding(r);
  if (gen == "selfshell") return GenSelfShell(r);
  if (gen == "props") return GenProps(r);
  if (gen == "mutate") return GenMutate(r);
  if (gen == "pprops" || gen == "fprops") {
    Case c = Make(kBaseGens[r.u(4)], r.next() % 1000000);
    c.autoProps = gen == "pprops" ? 1 : 2;
    c.note += gen == "pprops" ? "+pos" : "+face";
    return c;
  }
  std::fprintf(stderr, "unknown generator %s\n", gen.c_str());
  std::exit(2);
}

// ---------------------------------------------------------------- oracles



// The solid angle of one triangle as seen from the origin, in quad precision.
double SolidAngleQuad(const vec3 d[3]) {
  using Q = __float128;
  Q v[3][3], l[3];
  for (const int i : {0, 1, 2}) {
    for (const int k : {0, 1, 2}) v[i][k] = d[i][k];
    l[i] = sqrtq(v[i][0] * v[i][0] + v[i][1] * v[i][1] + v[i][2] * v[i][2]);
  }
  const auto dot = [&](int a, int b) {
    return v[a][0] * v[b][0] + v[a][1] * v[b][1] + v[a][2] * v[b][2];
  };
  const Q det = v[0][0] * (v[1][1] * v[2][2] - v[1][2] * v[2][1]) +
                v[0][1] * (v[1][2] * v[2][0] - v[1][0] * v[2][2]) +
                v[0][2] * (v[1][0] * v[2][1] - v[1][1] * v[2][0]);
  const Q den = l[0] * l[1] * l[2] + dot(0, 1) * l[2] + dot(1, 2) * l[0] + dot(2, 0) * l[1];
  return double(atan2q(det, den));
}

// How often the surface winds around a point: the sum of the solid angles of
// the triangles (Van Oosterom and Strackee). In doubles, a sliver or a
// triangle without an area, seen from close to its line, gives noise of up to
// half a turn, and two of them can add up to a whole number. So a triangle for
// which both arguments of atan2 are small goes through quad precision. The
// differences to the point are the same for a vert in each of its triangles,
// so the sum is a whole number for a closed mesh.
double Winding(const MeshGL64& mesh, vec3 p) {
  double sum = 0;
  for (size_t tri = 0; tri < mesh.NumTri(); ++tri) {
    vec3 v[3];
    double l[3];
    for (const int i : {0, 1, 2}) {
      v[i] = Pos(mesh, mesh.triVerts[3 * tri + i]) - p;
      l[i] = la::length(v[i]);
    }
    const double det = la::dot(v[0], la::cross(v[1], v[2]));
    const double den = l[0] * l[1] * l[2] + la::dot(v[0], v[1]) * l[2] +
                       la::dot(v[1], v[2]) * l[0] + la::dot(v[2], v[0]) * l[1];
    if (std::abs(det) + std::abs(den) < 1e-6 * l[0] * l[1] * l[2])
      sum += SolidAngleQuad(v);
    else
      sum += std::atan2(det, den);
  }
  return sum / kTwoPi;
}

double PointTriDistance(vec3 p, vec3 a, vec3 b, vec3 c) {
  const vec3 ab = b - a, ac = c - a, ap = p - a;
  const double d1 = la::dot(ab, ap), d2 = la::dot(ac, ap);
  if (d1 <= 0 && d2 <= 0) return la::length(ap);
  const vec3 bp = p - b;
  const double d3 = la::dot(ab, bp), d4 = la::dot(ac, bp);
  if (d3 >= 0 && d4 <= d3) return la::length(bp);
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0 && d1 >= 0 && d3 <= 0) return la::length(ap - ab * (d1 / (d1 - d3)));
  const vec3 cp = p - c;
  const double d5 = la::dot(ab, cp), d6 = la::dot(ac, cp);
  if (d6 >= 0 && d5 <= d6) return la::length(cp);
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0 && d2 >= 0 && d6 <= 0) return la::length(ap - ac * (d2 / (d2 - d6)));
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
    return la::length(bp - (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6))));
  const double denom = va + vb + vc;
  if (!(denom > 0)) return std::min({la::length(ap), la::length(bp), la::length(cp)});
  const double v = vb / denom, w = vc / denom;
  return la::length(ap - ab * v - ac * w);
}

double SurfaceDistance(const MeshGL64& m, vec3 p) {
  double best = std::numeric_limits<double>::infinity();
  for (size_t t = 0; t < m.NumTri(); ++t)
    best = std::min(best, PointTriDistance(p, Pos(m, m.triVerts[3 * t]), Pos(m, m.triVerts[3 * t + 1]),
                                           Pos(m, m.triVerts[3 * t + 2])));
  return best;
}

// How deep the edge a-b goes through the triangle. 0 if it does not.
double PierceDepth(vec3 a, vec3 b, const vec3 t[3]) {
  vec3 n = la::cross(t[1] - t[0], t[2] - t[0]);
  const double l = la::length(n);
  if (!(l > 0)) return 0;
  n /= l;
  const double da = la::dot(a - t[0], n), db = la::dot(b - t[0], n);
  if (!(da * db < 0)) return 0;
  const vec3 x = a + (b - a) * (da / (da - db));
  double depth = std::min(std::abs(da), std::abs(db));
  for (int i : {0, 1, 2}) {
    const vec3 e = t[(i + 1) % 3] - t[i];
    const double el = la::length(e);
    if (!(el > 0)) return 0;
    const double h = la::dot(x - t[i], la::cross(n, e)) / el;
    if (!(h > 0)) return 0;
    depth = std::min(depth, h);
  }
  return depth;
}

struct Crossings {
  int deep = 0, shallow = 0;
  double maxDepth = 0;
  bool skipped = false;
  size_t worstF = 0, worstG = 0;  // the pair with the deepest crossing
};

Crossings SelfCrossings(const MeshGL64& m, double tol) {
  Crossings out;
  const size_t n = m.NumTri();
  if (n > 6000) {
    out.skipped = true;
    return out;
  }
  std::vector<std::array<vec3, 3>> tri(n);
  std::vector<vec3> lo(n), hi(n);
  for (size_t t = 0; t < n; ++t) {
    for (int i : {0, 1, 2}) tri[t][i] = Pos(m, m.triVerts[3 * t + i]);
    lo[t] = la::min(tri[t][0], la::min(tri[t][1], tri[t][2]));
    hi[t] = la::max(tri[t][0], la::max(tri[t][1], tri[t][2]));
  }
  for (size_t f = 0; f < n; ++f)
    for (size_t g = f + 1; g < n; ++g) {
      if (lo[f].x > hi[g].x || lo[g].x > hi[f].x || lo[f].y > hi[g].y || lo[g].y > hi[f].y ||
          lo[f].z > hi[g].z || lo[g].z > hi[f].z)
        continue;
      double depth = 0;
      for (int i : {0, 1, 2}) {
        depth = std::max(depth, PierceDepth(tri[f][i], tri[f][(i + 1) % 3], tri[g].data()));
        depth = std::max(depth, PierceDepth(tri[g][i], tri[g][(i + 1) % 3], tri[f].data()));
      }
      if (depth > tol)
        ++out.deep;
      else if (depth > 0)
        ++out.shallow;
      if (depth > out.maxDepth) {
        out.maxDepth = depth;
        out.worstF = f;
        out.worstG = g;
      }
    }
  return out;
}

// Whether each directed edge has exactly one opposite, after the merges.
bool IsClosedManifold(const MeshGL64& m) {
  std::vector<uint64_t> to(m.NumVert());
  std::iota(to.begin(), to.end(), 0);
  for (size_t i = 0; i < m.mergeFromVert.size(); ++i) to[m.mergeFromVert[i]] = m.mergeToVert[i];
  std::map<std::pair<uint64_t, uint64_t>, int> count;
  for (size_t t = 0; t < m.NumTri(); ++t)
    for (int i : {0, 1, 2}) {
      const uint64_t a = to[m.triVerts[3 * t + i]], b = to[m.triVerts[3 * t + (i + 1) % 3]];
      if (a == b) return false;
      ++count[{a, b}];
    }
  for (const auto& e : count)
    if (e.second != 1 || count.find({e.first.second, e.first.first}) == count.end()) return false;
  return true;
}

uint64_t Hash(const MeshGL64& m) {
  uint64_t h = 1469598103934665603ull;
  const auto mix = [&h](uint64_t x) {
    h ^= x;
    h *= 1099511628211ull;
  };
  mix(m.numProp);
  for (double x : m.vertProperties) {
    uint64_t b;
    std::memcpy(&b, &x, 8);
    mix(b);
  }
  for (auto v : m.triVerts) mix(v);
  return h;
}

bool SameBits(const MeshGL64& a, const MeshGL64& b) {
  return a.numProp == b.numProp && a.triVerts == b.triVerts &&
         a.vertProperties.size() == b.vertProperties.size() &&
         (a.vertProperties.empty() ||
          std::memcmp(a.vertProperties.data(), b.vertProperties.data(),
                      8 * a.vertProperties.size()) == 0);
}

// Whether two meshes have the same verts in the same order, and the same
// triangles up to which corner comes first and the order of the triangles.
bool SameUpToRotation(const MeshGL64& a, const MeshGL64& b) {
  if (a.numProp != b.numProp || a.vertProperties.size() != b.vertProperties.size() ||
      a.triVerts.size() != b.triVerts.size())
    return false;
  if (!a.vertProperties.empty() &&
      std::memcmp(a.vertProperties.data(), b.vertProperties.data(),
                  8 * a.vertProperties.size()) != 0)
    return false;
  const auto canon = [](const MeshGL64& m) {
    std::vector<std::array<uint64_t, 3>> tris(m.NumTri());
    for (size_t t = 0; t < m.NumTri(); ++t) {
      const uint64_t* v = &m.triVerts[3 * t];
      const int k = v[0] <= v[1] && v[0] <= v[2] ? 0 : v[1] <= v[2] ? 1 : 2;
      tris[t] = {v[k], v[(k + 1) % 3], v[(k + 2) % 3]};
    }
    std::sort(tris.begin(), tris.end());
    return tris;
  };
  return canon(a) == canon(b);
}

std::vector<std::array<double, 3>> SortedPositions(const MeshGL64& m) {
  std::vector<std::array<double, 3>> out(m.NumVert());
  for (size_t v = 0; v < m.NumVert(); ++v) {
    const vec3 p = Pos(m, v);
    out[v] = {p.x, p.y, p.z};
  }
  std::sort(out.begin(), out.end());
  return out;
}

// The largest distance from a vert of a to the surface of b.
double PositionMove(const MeshGL64& a, const MeshGL64& b) {
  if (a.NumVert() * b.NumTri() > 4000000 || b.NumTri() == 0) return -1;
  double worst = 0;
  for (size_t v = 0; v < a.NumVert(); ++v) {
    const double best = SurfaceDistance(b, Pos(a, v));
    worst = std::max(worst, best);
  }
  return worst;
}

enum Flag : uint32_t {
  kExc = 1 << 0,       // an exception came out
  kStatus = 1 << 1,    // the status of the result is an error
  kOpen = 1 << 2,      // the result is not a closed manifold
  kWrong = 1 << 3,     // the winding of the result is wrong at a point
  kDeep = 1 << 4,      // the result crosses itself deeper than the precision
  kNotIdem = 1 << 5,   // a second call changes the result
  kNonDet = 1 << 6,    // the same call again gives other bits
  kOrdWrong = 1 << 7,  // another input order gives a wrong solid
  kProp = 1 << 8,      // a property or an ID did not survive
  kSlow = 1 << 9,      // took more than 20 s
  kCrash = 1 << 10,    // the child died of a signal
  kHang = 1 << 11,     // the child ran out of time
  kOom = 1 << 12,      // bad_alloc
  // Not failures:
  kShallow = 1 << 16,  // crosses itself, at most the precision deep
  kOrdPos = 1 << 17,   // another input order moves verts
  kOrdNum = 1 << 18,   // another input order only renumbers
  kCtor = 1 << 19,     // the input was not a valid manifold, skipped
  kEmpty = 1 << 20,    // the result is empty
  kNormals = 1 << 21,  // MatchesTriNormals is false
  kIdemSolid = 1 << 22,  // a second call changes the solid, by the samples
  kIdemRot = 1 << 13,  // a second call only rotates corners or reorders triangles
  kSheet = 1 << 14,    // a second call changes the area or the volume by over 1e-6 of it
  kOrdMove = 1 << 15,  // another input order changes the area or the volume by over 1e-6
};

const std::pair<uint32_t, const char*> kFlagNames[] = {
    {kExc, "EXC"},         {kStatus, "STATUS"},   {kOpen, "OPEN"},       {kWrong, "WRONG"},
    {kDeep, "DEEP"},       {kNotIdem, "NOTIDEM"}, {kNonDet, "NONDET"},   {kOrdWrong, "ORDWRONG"},
    {kProp, "PROP"},       {kSlow, "SLOW"},       {kCrash, "CRASH"},     {kHang, "HANG"},
    {kOom, "OOM"},         {kShallow, "shallow"}, {kOrdPos, "ordpos"},   {kOrdNum, "ordnum"},
    {kCtor, "ctor"},       {kEmpty, "empty"},     {kNormals, "NORMALS"}, {kIdemSolid, "IDEMSOLID"}, {kIdemRot, "IDEMROT"}, {kSheet, "SHEET"}, {kOrdMove, "ORDMOVE"}};

std::string FlagString(uint32_t flags) {
  std::string s;
  for (const auto& f : kFlagNames)
    if (flags & f.first) s += std::string(s.empty() ? "" : ",") + f.second;
  return s.empty() ? "ok" : s;
}

uint32_t FlagByName(const std::string& name) {
  for (const auto& f : kFlagNames)
    if (name == f.second) return f.first;
  std::fprintf(stderr, "unknown flag %s\n", name.c_str());
  std::exit(2);
}

struct Result {
  uint32_t flags = 0;
  size_t triIn = 0, triOut = 0;
  double tol = 0, scale = 0;
  double wrongDist = 0;  // of the worst wrong point from the input surface, in tol
  vec3 wrongAt = vec3(0.0);
  double wrongIn = 0, wrongOut = 0;
  int numWrong = 0, numTested = 0;
  double depth = 0;    // deepest self crossing, in tol
  double posMove = 0;  // largest move of a vert under another order, in tol
  double idemMove = 0;
  double idemArea = 0;  // change of the area by a second call, relative
  double ordArea = 0;   // largest change of the area by another order, relative
  std::string ordWhich;
  std::string detail;
  uint64_t hashIn = 0, hashOut = 0;
};

MeshGL64 Reorder(const MeshGL64& in, int kind, Rng& r) {
  MeshGL64 m = in;
  const size_t n = in.NumTri();
  if (kind == 0) {  // shuffled triangles
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    for (size_t i = n; i > 1; --i) std::swap(order[i - 1], order[r.u(i)]);
    for (size_t t = 0; t < n; ++t)
      for (int i : {0, 1, 2}) m.triVerts[3 * t + i] = in.triVerts[3 * order[t] + i];
  } else if (kind == 1) {  // rotated corners
    for (size_t t = 0; t < n; ++t) {
      const int k = r.u(3);
      for (int i : {0, 1, 2}) m.triVerts[3 * t + i] = in.triVerts[3 * t + (i + k) % 3];
    }
  } else {  // renumbered verts
    const size_t nv = in.NumVert();
    std::vector<size_t> to(nv);
    std::iota(to.begin(), to.end(), 0);
    for (size_t i = nv; i > 1; --i) std::swap(to[i - 1], to[r.u(i)]);
    for (size_t v = 0; v < nv; ++v)
      for (int k : {0, 1, 2}) m.vertProperties[3 * to[v] + k] = in.vertProperties[3 * v + k];
    for (auto& v : m.triVerts) v = to[v];
  }
  return m;
}

struct Sample {
  vec3 p;
  int expected;
  double dist;
  double windIn;
};

// The larger of the relative changes of area and volume between two results.
double RelChange(const Manifold& a, const Manifold& b) {
  const double area = std::max(a.SurfaceArea(), b.SurfaceArea());
  if (!(area > 0)) return 0;
  const double dArea = std::abs(a.SurfaceArea() - b.SurfaceArea()) / area;
  const double dVolume = std::abs(a.Volume() - b.Volume()) / std::pow(area, 1.5);
  return std::max(dArea, dVolume);
}

// For a case with automatic properties: the position that a vert carries must
// be where it is, and the constant of a triangle must be one of the input.
void AutoPropsCheck(const Case& c, const MeshGL64& after, double tol, Result& res) {
  if (c.autoProps == 0 || after.NumTri() == 0) return;
  const int want = c.autoProps == 1 ? 6 : 4;
  if (int(after.numProp) != want) {
    res.flags |= kProp;
    res.detail += " numProp=" + std::to_string(after.numProp);
    return;
  }
  double worst = 0;
  for (size_t v = 0; v < after.NumVert(); ++v) {
    const double* prop = &after.vertProperties[after.numProp * v];
    if (c.autoProps == 1) {
      for (int k : {0, 1, 2}) worst = std::max(worst, std::abs(prop[3 + k] - prop[k]) / tol);
    } else {
      worst = std::max(worst, std::abs(prop[3] - std::round(prop[3])));
      if (prop[3] < 0.5 || prop[3] > 7.5) worst = std::max(worst, 1.0);
    }
  }
  char buf[64];
  if (c.autoProps == 1 && worst > 100) {
    res.flags |= kProp;
    std::snprintf(buf, sizeof(buf), " posPropErr=%.3gtol", worst);
    res.detail += buf;
  }
  if (c.autoProps == 2 && worst > 1e-9) {
    res.flags |= kProp;
    std::snprintf(buf, sizeof(buf), " faceConstErr=%.3g", worst);
    res.detail += buf;
  }
}

uint32_t gOracles = ~0u;

// The call under test. With FUZZ_CONTROL=1 it is given the input without its
// last connected part, as a check that the winding oracle can fail: the result
// is then right for another input.
Manifold Operate(const Case& c, const Manifold& in) {
  if (!std::getenv("FUZZ_CONTROL")) return in.RemoveOverlaps();
  int numPart;
  const std::vector<int> part = PartOfTri(c.mesh, numPart);
  if (numPart < 2 || c.mesh.numProp != 3) return in.RemoveOverlaps();
  Case less = c;
  less.mesh.triVerts.clear();
  for (size_t t = 0; t < c.mesh.NumTri(); ++t)
    if (part[t] != numPart - 1)
      for (int i : {0, 1, 2}) less.mesh.triVerts.push_back(c.mesh.triVerts[3 * t + i]);
  less.mesh = Compact(less.mesh);
  return Build(less).RemoveOverlaps();
}

Result Check(const Case& c, int numPoint = 240) {
  Result res;
  const auto t0 = std::chrono::steady_clock::now();
  try {
    const Manifold in = Build(c);
    if (in.Status() != Manifold::Error::NoError) {
      res.flags |= kCtor;
      return res;
    }
    const MeshGL64 before = in.GetMeshGL64();
    res.triIn = before.NumTri();
    res.hashIn = Hash(before);
    const Manifold out = Operate(c, in);
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (seconds > 20) res.flags |= kSlow;
    if (out.Status() != Manifold::Error::NoError) {
      res.flags |= kStatus;
      res.detail += " status=" + std::to_string(int(out.Status()));
      return res;
    }
    const MeshGL64 after = out.GetMeshGL64();
    res.triOut = after.NumTri();
    res.hashOut = Hash(after);
    if (out.IsEmpty()) res.flags |= kEmpty;
    if (!IsClosedManifold(after)) res.flags |= kOpen;
    if (!out.IsEmpty() && Manifold(after).Status() != Manifold::Error::NoError) {
      res.flags |= kOpen;
      res.detail += " reimport";
    }
    if (!out.MatchesTriNormals()) res.flags |= kNormals;

    const Box box = in.BoundingBox();
    res.scale = box.Scale();
    const double size = la::length(box.Size());
    res.tol = std::max({in.GetEpsilon(), out.GetEpsilon(), in.GetPrecision() * res.scale});
    const double tol = res.tol;

    // Sampled winding.
    std::vector<Sample> samples;
    if (res.triIn > 0 && res.triIn <= 30000) {
      Rng r(res.triIn * 7919 + 17);
      const double hMax = std::max(0.2 * size, 8 * tol);
      for (int i = 0; i < numPoint; ++i) {
        vec3 p;
        const int kind = i % 4;
        if (kind == 3 && after.NumVert() > 0) {
          p = Pos(after, r.u(after.NumVert())) + r.logu(4 * tol, hMax) * r.dir();
        } else if (kind == 0 || kind == 3) {
          for (int k : {0, 1, 2}) {
            const double w = box.max[k] - box.min[k];
            p[k] = box.min[k] - 0.05 * w + r.d() * 1.1 * w;
          }
        } else {
          const size_t tri = r.u(before.NumTri());
          vec3 v[3];
          for (int k : {0, 1, 2}) v[k] = Pos(before, before.triVerts[3 * tri + k]);
          double a = r.d(), b = r.d();
          if (a + b > 1) {
            a = 1 - a;
            b = 1 - b;
          }
          vec3 n = la::cross(v[1] - v[0], v[2] - v[0]);
          const double l = la::length(n);
          n = l > 0 ? n / l : r.dir();
          p = v[0] + a * (v[1] - v[0]) + b * (v[2] - v[0]) +
              n * r.logu(4 * tol, hMax) * (r.p(0.5) ? 1.0 : -1.0);
        }
        const double dist = SurfaceDistance(before, p);
        if (!(dist > 3 * tol)) continue;
        const double w = Winding(before, p);
        if (!(std::abs(w - std::round(w)) < 1e-3)) continue;
        samples.push_back({p, std::round(w) > 0 ? 1 : 0, dist, w});
      }
    }
    res.numTested = samples.size();
    const auto wrongIn = [&](const MeshGL64& mesh, Result* into) {
      int num = 0;
      for (const Sample& s : samples) {
        const double w = Winding(mesh, s.p);
        if (std::abs(w - s.expected) > 1e-3) {
          ++num;
          if (into && s.dist / tol > into->wrongDist) {
            into->wrongDist = s.dist / tol;
            into->wrongAt = s.p;
            into->wrongIn = s.windIn;
            into->wrongOut = w;
          }
        }
      }
      return num;
    };
    res.numWrong = wrongIn(after, &res);
    if (res.numWrong > 0) res.flags |= kWrong;

    // Self crossings of the result.
    if (gOracles & (kDeep | kShallow)) {
      const Crossings x = SelfCrossings(after, tol);
      const char* deepMin = std::getenv("FUZZ_DEEP");
      if (x.deep > 0 && x.maxDepth > (deepMin ? std::atof(deepMin) : 1.0) * tol) res.flags |= kDeep;
      if (x.shallow > 0) res.flags |= kShallow;
      res.depth = x.maxDepth / tol;
      if (x.skipped) res.detail += " xskip";
    }

    // The same call again.
    if (gOracles & kNonDet) {
      const MeshGL64 again = in.RemoveOverlaps().GetMeshGL64();
      if (!SameBits(after, again)) res.flags |= kNonDet;
    }

    // A second call on the result.
    if (gOracles & (kNotIdem | kIdemSolid | kIdemRot)) {
      const Manifold twice = out.RemoveOverlaps();
      if (twice.Status() != Manifold::Error::NoError) {
        res.flags |= kNotIdem | kStatus;
        res.detail += " status2=" + std::to_string(int(twice.Status()));
      } else {
        const MeshGL64 second = twice.GetMeshGL64();
        if (!SameBits(after, second)) {
          res.flags |= SameUpToRotation(after, second) ? kIdemRot : kNotIdem;
          res.idemMove = std::max(PositionMove(after, second), PositionMove(second, after)) / tol;
          res.idemArea = RelChange(out, twice);
          if (res.idemArea > 1e-6) res.flags |= kSheet;
          res.detail += " tri2=" + std::to_string(second.NumTri());
          if (wrongIn(second, nullptr) > res.numWrong) res.flags |= kIdemSolid;
        }
      }
    }

    // Other orders of the same input.
    if ((gOracles & (kOrdWrong | kOrdPos | kOrdNum)) && c.mesh.numProp == 3 &&
        c.mesh.mergeFromVert.empty() && c.mesh.runIndex.empty() && c.mesh.NumTri() > 0) {
      Rng r(res.triIn + 99);
      const char* const names[] = {"shuffle", "rotate", "renumber"};
      const auto sorted = SortedPositions(after);
      for (int kind : {0, 1, 2}) {
        Case v = c;
        v.mesh = Reorder(c.mesh, kind, r);
        const Manifold vin = Build(v);
        if (vin.Status() != Manifold::Error::NoError) {
          res.detail += std::string(" ordctor=") + names[kind];
          continue;
        }
        const Manifold vout = vin.RemoveOverlaps();
        if (vout.Status() != Manifold::Error::NoError) {
          res.flags |= kOrdWrong;
          res.ordWhich += std::string(names[kind]) + "!status ";
          continue;
        }
        const MeshGL64 vafter = vout.GetMeshGL64();
        res.ordArea = std::max(res.ordArea, RelChange(out, vout));
        if (res.ordArea > 1e-6) res.flags |= kOrdMove;
        if (SameBits(after, vafter)) continue;
        if (wrongIn(vafter, nullptr) > 0 && res.numWrong == 0) {
          res.flags |= kOrdWrong;
          res.ordWhich += std::string(names[kind]) + "!wrong ";
        }
        if (SortedPositions(vafter) == sorted) {
          res.flags |= kOrdNum;
        } else {
          res.flags |= kOrdPos;
          res.ordWhich += std::string(names[kind]) + " ";
          res.posMove = std::max(
              res.posMove,
              std::max(PositionMove(after, vafter), PositionMove(vafter, after)) / tol);
        }
      }
    }

    AutoPropsCheck(c, after, tol, res);
    // Properties and IDs.
    if (c.constChannel >= 0 && !out.IsEmpty()) {
      if (after.numProp != c.mesh.numProp) {
        res.flags |= kProp;
        res.detail += " numProp";
      } else {
        std::set<double> consts;
        for (size_t v = 0; v < before.NumVert(); ++v)
          consts.insert(before.vertProperties[before.numProp * v + c.constChannel]);
        double worstAffine = 0;
        bool badConst = false;
        for (size_t v = 0; v < after.NumVert(); ++v) {
          const vec3 p = Pos(after, v);
          for (size_t i = 0; i < c.affine.size(); ++i) {
            const auto& a = c.affine[i];
            const double want = a[0] * p.x + a[1] * p.y + a[2] * p.z + a[3];
            const double mag = (std::abs(a[0]) + std::abs(a[1]) + std::abs(a[2]));
            const double err = std::abs(after.vertProperties[after.numProp * v + 3 + i] - want);
            worstAffine = std::max(worstAffine, err / (mag * tol + 1e-300));
          }
          const double k = after.vertProperties[after.numProp * v + c.constChannel];
          bool found = false;
          for (double x : consts) found |= std::abs(x - k) < 1e-9;
          badConst |= !found;
        }
        if (worstAffine > 100) {
          res.flags |= kProp;
          res.detail += " affineErr=" + std::to_string(worstAffine) + "tol";
        }
        if (badConst) {
          res.flags |= kProp;
          res.detail += " const";
        }
        std::set<uint32_t> ids(before.runOriginalID.begin(), before.runOriginalID.end());
        for (uint32_t id : after.runOriginalID)
          if (!ids.count(id)) {
            res.flags |= kProp;
            res.detail += " id";
            break;
          }
      }
    }
    const double total =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    res.detail += " t=" + std::to_string(total);
  } catch (const std::bad_alloc&) {
    res.flags |= kOom;
  } catch (const std::exception& e) {
    res.flags |= kExc;
    res.detail += std::string(" what=") + e.what();
  }
  return res;
}

void PrintResult(const std::string& label, const Case& c, const Result& r) {
  std::printf("R %s flags=%s tin=%zu tout=%zu prec=%g%s tol=%.3g scale=%.3g tested=%d wrong=%d",
              label.c_str(), FlagString(r.flags).c_str(), r.triIn, r.triOut, RelPrec(c),
              c.asFloat ? "f" : "", r.tol, r.scale, r.numTested, r.numWrong);
  if (r.numWrong > 0)
    std::printf(" wrongDist=%.3gtol at=(%.17g,%.17g,%.17g) win=%.4f wout=%.4f", r.wrongDist,
                r.wrongAt.x, r.wrongAt.y, r.wrongAt.z, r.wrongIn, r.wrongOut);
  if (r.depth > 0) std::printf(" depth=%.3gtol", r.depth);
  if (r.posMove != 0) std::printf(" posMove=%.3gtol", r.posMove);
  if (r.idemMove != 0) std::printf(" idemMove=%.3gtol", r.idemMove);
  if (r.idemArea > 1e-12) std::printf(" idemArea=%.3g", r.idemArea);
  if (r.ordArea > 1e-12) std::printf(" ordArea=%.3g", r.ordArea);
  if (!r.ordWhich.empty()) std::printf(" ord=[%s]", r.ordWhich.c_str());
  {
    // How many connected parts there are, and how many are inside out.
    int numPart = 0, numNeg = 0;
    const std::vector<int> part = PartOfTri(c.mesh, numPart);
    std::vector<double> volume(numPart, 0.0);
    for (size_t t = 0; t < c.mesh.NumTri(); ++t) {
      vec3 v[3];
      for (int i : {0, 1, 2}) v[i] = Pos(c.mesh, c.mesh.triVerts[3 * t + i]);
      volume[part[t]] += la::dot(v[0], la::cross(v[1], v[2]));
    }
    for (double x : volume) numNeg += x < 0;
    std::printf(" parts=%d neg=%d", numPart, numNeg);
  }
  std::printf(" note=%s%s hin=%016llx hout=%016llx\n", c.note.c_str(), r.detail.c_str(),
              (unsigned long long)r.hashIn, (unsigned long long)r.hashOut);
  std::fflush(stdout);
}

// Runs the check in a child. Returns its flags. Prints its line if a label is
// given.
uint32_t CheckInChild(const Case& c, const std::string& label, int seconds = 120) {
  std::fflush(stdout);
  int fd[2];
  if (pipe(fd) != 0) std::exit(3);
  const pid_t pid = fork();
  if (pid == 0) {
    close(fd[0]);
    rlimit lim;
    lim.rlim_cur = lim.rlim_max = rlim_t(3) << 30;
    setrlimit(RLIMIT_AS, &lim);
    alarm(seconds);
    const Result r = Check(c);
    if (!label.empty()) PrintResult(label, c, r);
    const uint32_t flags = r.flags;
    if (write(fd[1], &flags, sizeof(flags)) != sizeof(flags)) _exit(4);
    _exit(0);
  }
  close(fd[1]);
  uint32_t flags = 0;
  const bool got = read(fd[0], &flags, sizeof(flags)) == sizeof(flags);
  close(fd[0]);
  int status = 0;
  waitpid(pid, &status, 0);
  if (!got) {
    flags = WIFSIGNALED(status) && WTERMSIG(status) == SIGALRM ? kHang : kCrash;
    if (!label.empty()) {
      std::printf("R %s flags=%s signal=%d exit=%d note=%s\n", label.c_str(),
                  FlagString(flags).c_str(), WIFSIGNALED(status) ? WTERMSIG(status) : 0,
                  WIFEXITED(status) ? WEXITSTATUS(status) : -1, c.note.c_str());
      std::fflush(stdout);
    }
  }
  return flags;
}

// ---------------------------------------------------------------- witness io

void WriteWitness(const Case& c, std::ostream& out) {
  char buf[128];
  std::snprintf(buf, sizeof(buf), "prec %.17g float %d props %d\n", c.prec, int(c.asFloat),
                c.autoProps);
  out << buf << c.mesh.NumVert() << " " << c.mesh.NumTri() << "\n";
  for (size_t v = 0; v < c.mesh.NumVert(); ++v) {
    const vec3 p = Pos(c.mesh, v);
    std::snprintf(buf, sizeof(buf), "%.17g %.17g %.17g\n", p.x, p.y, p.z);
    out << buf;
  }
  for (size_t t = 0; t < c.mesh.NumTri(); ++t)
    out << c.mesh.triVerts[3 * t] << " " << c.mesh.triVerts[3 * t + 1] << " "
        << c.mesh.triVerts[3 * t + 2] << "\n";
}

Case ReadWitness(const std::string& path) {
  std::ifstream in(path);
  if (!in) {
    std::fprintf(stderr, "cannot read %s\n", path.c_str());
    std::exit(2);
  }
  Case c;
  std::string word;
  int isFloat;
  size_t nv, nt;
  in >> word >> c.prec >> word >> isFloat >> word;
  if (word == "props") {
    in >> c.autoProps >> nv;
  } else {
    nv = std::strtoull(word.c_str(), nullptr, 10);
  }
  in >> nt;
  c.asFloat = isFloat;
  c.mesh = Plain();
  c.mesh.vertProperties.resize(3 * nv);
  for (auto& x : c.mesh.vertProperties) {
    std::string s;
    in >> s;
    x = std::strtod(s.c_str(), nullptr);
  }
  c.mesh.triVerts.resize(3 * nt);
  for (auto& v : c.mesh.triVerts) in >> v;
  c.note = "file";
  return c;
}

void WriteCpp(const Case& c) {
  Case plain = c;
  if (c.mesh.numProp != 3) {
    plain.mesh = Plain();
    for (size_t v = 0; v < c.mesh.NumVert(); ++v)
      for (int k : {0, 1, 2}) plain.mesh.vertProperties.push_back(Pos(c.mesh, v)[k]);
    plain.mesh.triVerts = c.mesh.triVerts;
    std::printf("  // Properties left out.\n");
  }
  std::printf("  %s mesh;\n  mesh.numProp = 3;\n  mesh.vertProperties = {\n",
              c.asFloat ? "MeshGL" : "MeshGL64");
  for (size_t v = 0; v < plain.mesh.NumVert(); ++v) {
    const vec3 p = Pos(plain.mesh, v);
    std::printf("      %.17g, %.17g, %.17g,\n", p.x, p.y, p.z);
  }
  std::printf("  };\n  mesh.triVerts = {\n");
  for (size_t t = 0; t < plain.mesh.NumTri(); ++t)
    std::printf("      %d, %d, %d,\n", int(plain.mesh.triVerts[3 * t]),
                int(plain.mesh.triVerts[3 * t + 1]), int(plain.mesh.triVerts[3 * t + 2]));
  std::printf("  };\n  const Manifold in = Manifold(mesh)");
  if (c.prec > 0) std::printf(".WithPrecision(%g)", c.prec);
  if (c.autoProps == 1)
    std::printf("\n      .SetProperties(3, [](double* prop, vec3 pos, const double*) {\n"
                "        for (const int i : {0, 1, 2}) prop[i] = pos[i];\n      })");
  std::printf(";\n  ASSERT_EQ(in.Status(), Manifold::Error::NoError);\n");
  std::printf("  const Manifold out = in.RemoveOverlaps();\n");
  if (c.autoProps == 1)
    std::printf("  // As in Overlap.KeepsProperties: each vert carries its position.\n"
                "  const MeshGL64 result = out.GetMeshGL64();\n"
                "  ASSERT_EQ(result.numProp, 6);\n"
                "  for (size_t v = 0; v < result.NumVert(); ++v)\n"
                "    for (const int i : {0, 1, 2})\n"
                "      EXPECT_NEAR(result.vertProperties[6 * v + i],\n"
                "                  result.vertProperties[6 * v + 3 + i], 1e-9);\n");
  if (c.autoProps == 2)
    std::printf("  // Before Manifold(mesh), give each triangle three verts of its own and one\n"
                "  // more property, the same at its three corners, as FaceConst() in\n"
                "  // overlap_fuzz.cpp does. Each vert of the result must carry one of them.\n");
}

// ---------------------------------------------------------------- shrinking

Case Shrink(Case c, uint32_t mask) {
  if (c.mesh.numProp != 3 || !c.mesh.mergeFromVert.empty() || !c.mesh.runIndex.empty()) {
    std::fprintf(stderr, "shrink handles position-only inputs\n");
    return c;
  }
  const auto fails = [&](const Case& t) { return (CheckInChild(t, "", 60) & mask) != 0; };
  if (!fails(c)) {
    std::fprintf(stderr, "the input does not fail on this flag\n");
    return c;
  }
  bool progress = true;
  while (progress) {
    progress = false;
    // Drop whole parts.
    for (bool again = true; again;) {
      again = false;
      int numPart;
      const std::vector<int> part = PartOfTri(c.mesh, numPart);
      for (int drop = 0; drop < numPart && numPart > 1; ++drop) {
        Case t = c;
        t.mesh.triVerts.clear();
        for (size_t tri = 0; tri < c.mesh.NumTri(); ++tri)
          if (part[tri] != drop)
            for (int i : {0, 1, 2}) t.mesh.triVerts.push_back(c.mesh.triVerts[3 * tri + i]);
        t.mesh = Compact(t.mesh);
        if (fails(t)) {
          c = t;
          again = progress = true;
          break;
        }
      }
    }
    std::fprintf(stderr, "after parts: %zu tris\n", c.mesh.NumTri());
    // Collapse edges.
    for (bool again = true; again;) {
      again = false;
      for (size_t e = 0; e < c.mesh.triVerts.size(); ++e) {
        const uint64_t from = c.mesh.triVerts[e];
        const uint64_t to = c.mesh.triVerts[3 * (e / 3) + (e % 3 + 1) % 3];
        Case t = c;
        t.mesh.triVerts.clear();
        for (size_t tri = 0; tri < c.mesh.NumTri(); ++tri) {
          uint64_t v[3];
          for (int i : {0, 1, 2}) {
            v[i] = c.mesh.triVerts[3 * tri + i];
            if (v[i] == from) v[i] = to;
          }
          if (v[0] == v[1] || v[1] == v[2] || v[2] == v[0]) continue;
          for (int i : {0, 1, 2}) t.mesh.triVerts.push_back(v[i]);
        }
        if (t.mesh.NumTri() == 0) continue;
        t.mesh = Compact(t.mesh);
        if (!IsClosedManifold(t.mesh)) continue;
        if (fails(t)) {
          c = t;
          again = progress = true;
          break;
        }
      }
    }
    std::fprintf(stderr, "after collapses: %zu tris\n", c.mesh.NumTri());
  }
  // Simpler coordinates: fewer bits, all verts at once.
  const double scale = MaxAbs(c.mesh);
  if (scale > 0) {
    int e;
    std::frexp(scale, &e);
    for (int bits = 2; bits <= 40; bits += 2) {
      const double q = std::ldexp(1.0, e - bits);
      Case t = c;
      for (auto& x : t.mesh.vertProperties) x = std::round(x / q) * q;
      if (fails(t)) {
        c = t;
        std::fprintf(stderr, "rounded to %d bits\n", bits);
        break;
      }
    }
  }
  if (c.asFloat) {
    Case t = c;
    t.asFloat = false;
    t.prec = 0;
    if (fails(t)) c = t;
  } else if (c.prec > 0) {
    Case t = c;
    t.prec = 0;
    if (fails(t)) c = t;
  }
  return c;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "";
  if (const char* o = std::getenv("FUZZ_ORACLES")) {
    gOracles = 0;
    std::stringstream ss(o);
    std::string name;
    while (std::getline(ss, name, ',')) gOracles |= FlagByName(name);
  }
  if (mode == "run" && argc >= 5) {
    const std::string gen = argv[2];
    const uint64_t begin = std::strtoull(argv[3], nullptr, 10);
    const uint64_t end = std::strtoull(argv[4], nullptr, 10);
    for (uint64_t seed = begin; seed < end; ++seed)
      CheckInChild(Make(gen, seed), gen + " " + std::to_string(seed));
    return 0;
  }
  if (mode == "dump" && argc >= 4) {
    WriteWitness(Make(argv[2], std::strtoull(argv[3], nullptr, 10)), std::cout);
    return 0;
  }
  if (mode == "cpp" && argc >= 4) {
    WriteCpp(Make(argv[2], std::strtoull(argv[3], nullptr, 10)));
    return 0;
  }
  if (mode == "file" && argc >= 3) {
    const Case c = ReadWitness(argv[2]);
    const uint32_t flags = CheckInChild(c, std::string("file ") + argv[2]);
    return (flags & 0xffff) ? 1 : 0;
  }
  if (mode == "probe" && argc >= 4) {
    // For the worst wrong point of a case: what the result looks like there.
    const Case c = Make(argv[2], std::strtoull(argv[3], nullptr, 10));
    const Result r = Check(c);
    PrintResult("probe", c, r);
    const Manifold in = Build(c);
    const MeshGL64 before = in.GetMeshGL64();
    const MeshGL64 after = in.RemoveOverlaps().GetMeshGL64();
    const vec3 p = r.wrongAt;
    std::printf("dist to input %.6g, to result %.6g, winding in %.6f out %.6f\n",
                SurfaceDistance(before, p), SurfaceDistance(after, p), Winding(before, p),
                Winding(after, p));
    for (const MeshGL64* m : {&before, &after}) {
      std::printf("%s triangles with a solid angle over 0.01 of the sphere:\n",
                  m == &before ? "input" : "result");
      for (size_t t = 0; t < m->NumTri(); ++t) {
        MeshGL64 one = Plain();
        for (int i : {0, 1, 2})
          for (int k : {0, 1, 2}) one.vertProperties.push_back(Pos(*m, m->triVerts[3 * t + i])[k]);
        one.triVerts = {0, 1, 2};
        const double w = Winding(one, p);
        if (std::abs(w) < 0.01) continue;
        std::printf("  t%zu w=%.6f dist=%.4g", t, w,
                    PointTriDistance(p, Pos(one, 0), Pos(one, 1), Pos(one, 2)));
        for (int i : {0, 1, 2})
          std::printf(" (%.15g,%.15g,%.15g)", Pos(one, i).x, Pos(one, i).y, Pos(one, i).z);
        std::printf("\n");
      }
    }
    return 0;
  }
  if (mode == "wind" && argc >= 6) {
    // The winding of the input and of the result at one point of a witness.
    const Case c = ReadWitness(argv[2]);
    const Manifold in = Build(c);
    const MeshGL64 before = in.GetMeshGL64();
    const MeshGL64 after = in.RemoveOverlaps().GetMeshGL64();
    const vec3 p(std::atof(argv[3]), std::atof(argv[4]), std::atof(argv[5]));
    std::printf("(%g,%g,%g): input winding %.6f at distance %.3g, result winding %.6f at distance %.3g\n",
                p.x, p.y, p.z, Winding(before, p), SurfaceDistance(before, p), Winding(after, p),
                SurfaceDistance(after, p));
    return 0;
  }
  if (mode == "parts" && argc >= 3) {
    // The signed volume of each connected part of a witness.
    const Case c = ReadWitness(argv[2]);
    int numPart;
    const std::vector<int> part = PartOfTri(c.mesh, numPart);
    std::vector<double> volume(numPart, 0.0);
    std::vector<int> count(numPart, 0);
    for (size_t t = 0; t < c.mesh.NumTri(); ++t) {
      vec3 v[3];
      for (int i : {0, 1, 2}) v[i] = Pos(c.mesh, c.mesh.triVerts[3 * t + i]);
      volume[part[t]] += la::dot(v[0], la::cross(v[1], v[2])) / 6;
      ++count[part[t]];
    }
    for (int i = 0; i < numPart; ++i)
      std::printf("part %d: %d triangles, volume %.17g\n", i, count[i], volume[i]);
    return 0;
  }
  if (mode == "xshow" && argc >= 3) {
    // The deepest self crossing of the result of a witness, and of a second
    // call on it.
    const Case c = ReadWitness(argv[2]);
    const Manifold in = Build(c);
    Manifold m = in.RemoveOverlaps();
    for (const char* name : {"first", "second"}) {
      const MeshGL64 g = m.GetMeshGL64();
      const double tol = std::max(in.GetEpsilon(), m.GetEpsilon());
      const Crossings x = SelfCrossings(g, tol);
      std::printf("%s: tris=%zu volume=%.17g area=%.17g deep=%d shallow=%d maxDepth=%.6g (%.3g tol)\n",
                  name, g.NumTri(), m.Volume(), m.SurfaceArea(), x.deep, x.shallow, x.maxDepth,
                  x.maxDepth / tol);
      if (x.maxDepth > 0)
        for (size_t t : {x.worstF, x.worstG}) {
          std::printf("  t%zu", t);
          for (int i : {0, 1, 2}) {
            const vec3 p = Pos(g, g.triVerts[3 * t + i]);
            std::printf(" v%d(%.15g,%.15g,%.15g)", int(g.triVerts[3 * t + i]), p.x, p.y, p.z);
          }
          std::printf("\n");
        }
      m = m.RemoveOverlaps();
    }
    return 0;
  }
  if (mode == "propshow" && argc >= 4) {
    // The verts of the result whose properties do not fit, for a props case.
    const Case c = Make(argv[2], std::strtoull(argv[3], nullptr, 10));
    const Manifold in = Build(c);
    const MeshGL64 before = in.GetMeshGL64();
    const Manifold out = in.RemoveOverlaps();
    const MeshGL64 after = out.GetMeshGL64();
    const double tol = std::max(in.GetEpsilon(), out.GetEpsilon());
    std::printf("numProp in %d out %d, tol %g, verts in %zu out %zu\n", int(before.numProp),
                int(after.numProp), tol, before.NumVert(), after.NumVert());
    std::set<double> consts;
    for (size_t v = 0; v < before.NumVert(); ++v)
      consts.insert(before.vertProperties[before.numProp * v + c.constChannel]);
    for (size_t v = 0; v < after.NumVert() && after.numProp == before.numProp; ++v) {
      const vec3 p = Pos(after, v);
      double worst = 0;
      for (size_t i = 0; i < c.affine.size(); ++i) {
        const auto& a = c.affine[i];
        const double want = a[0] * p.x + a[1] * p.y + a[2] * p.z + a[3];
        worst = std::max(worst, std::abs(after.vertProperties[after.numProp * v + 3 + i] - want));
      }
      const double k = after.vertProperties[after.numProp * v + c.constChannel];
      bool found = false;
      for (double x : consts) found |= std::abs(x - k) < 1e-9;
      if (worst < 100 * tol && found) continue;
      // Where the properties say the vert is, from the first affine channels,
      // is not solved here. The nearest vert of the input is enough to see.
      double best = 1e300;
      size_t bestV = 0;
      for (size_t w = 0; w < before.NumVert(); ++w)
        if (la::length(Pos(before, w) - p) < best) {
          best = la::length(Pos(before, w) - p);
          bestV = w;
        }
      std::printf("  v%zu (%.15g,%.15g,%.15g) affineErr=%.3g const=%.6g%s nearest input vert %zu at %.3g, "
                  "dist to input surface %.3g\n",
                  v, p.x, p.y, p.z, worst, k, found ? "" : " NOT IN INPUT", bestV, best,
                  SurfaceDistance(before, p));
      // The triangles of the input that the vert is on, with the constant
      // channel at each corner.
      for (size_t t = 0; t < before.NumTri(); ++t) {
        vec3 q[3];
        for (int i : {0, 1, 2}) q[i] = Pos(before, before.triVerts[3 * t + i]);
        if (PointTriDistance(p, q[0], q[1], q[2]) > 1e3 * tol) continue;
        std::printf("    on input t%zu:", t);
        for (int i : {0, 1, 2})
          std::printf(" v%d(%.6g,%.6g,%.6g) const=%g", int(before.triVerts[3 * t + i]), q[i].x,
                      q[i].y, q[i].z,
                      before.vertProperties[before.numProp * before.triVerts[3 * t + i] +
                                            c.constChannel]);
        std::printf("\n");
      }
      for (size_t t = 0; t < after.NumTri(); ++t)
        for (int i : {0, 1, 2})
          if (after.triVerts[3 * t + i] == v) {
            std::printf("    in result t%zu:", t);
            for (int j : {0, 1, 2}) {
              const size_t w = after.triVerts[3 * t + j];
              std::printf(" v%zu(%.6g,%.6g,%.6g) const=%g", w, Pos(after, w).x, Pos(after, w).y,
                          Pos(after, w).z, after.vertProperties[after.numProp * w + c.constChannel]);
            }
            std::printf("\n");
          }
    }
    return 0;
  }
  if (mode == "show" && argc >= 3) {
    // Prints the input as built, the result, and the result of a second call.
    const Case c = ReadWitness(argv[2]);
    const Manifold in = Build(c);
    const Manifold out = in.RemoveOverlaps();
    const Manifold twice = out.RemoveOverlaps();
    const char* const names[] = {"input", "first", "second"};
    int i = 0;
    for (const Manifold* m : {&in, &out, &twice}) {
      const MeshGL64 g = m->GetMeshGL64();
      std::printf("%s: status=%d verts=%zu tris=%zu volume=%.17g area=%.17g eps=%g\n", names[i++],
                  int(m->Status()), g.NumVert(), g.NumTri(), m->Volume(), m->SurfaceArea(),
                  m->GetEpsilon());
      for (size_t v = 0; v < g.NumVert(); ++v) {
        const vec3 p = Pos(g, v);
        std::printf("  v%zu %.17g %.17g %.17g", v, p.x, p.y, p.z);
        for (size_t k = 3; k < g.numProp; ++k) std::printf(" | %.17g", g.vertProperties[g.numProp * v + k]);
        std::printf("\n");
      }
      for (size_t t = 0; t < g.NumTri(); ++t)
        std::printf("  t%zu %d %d %d\n", t, int(g.triVerts[3 * t]), int(g.triVerts[3 * t + 1]),
                    int(g.triVerts[3 * t + 2]));
    }
    // The verts that another order of the input puts elsewhere. The orders are
    // the ones that Check uses.
    const MeshGL64 after = out.GetMeshGL64();
    const auto sorted = SortedPositions(after);
    Rng r(in.GetMeshGL64().NumTri() + 99);
    const char* const orders[] = {"shuffle", "rotate", "renumber"};
    for (int kind : {0, 1, 2}) {
      Case v = c;
      v.mesh = Reorder(c.mesh, kind, r);
      const auto other = SortedPositions(Build(v).RemoveOverlaps().GetMeshGL64());
      std::printf("%s: %zu verts, first has %zu\n", orders[kind], other.size(), sorted.size());
      for (const auto& p : other)
        if (!std::binary_search(sorted.begin(), sorted.end(), p))
          std::printf("  only here  %.17g %.17g %.17g\n", p[0], p[1], p[2]);
      for (const auto& p : sorted)
        if (!std::binary_search(other.begin(), other.end(), p))
          std::printf("  only first %.17g %.17g %.17g\n", p[0], p[1], p[2]);
    }
    return 0;
  }
  if (mode == "cppfile" && argc >= 3) {
    WriteCpp(ReadWitness(argv[2]));
    return 0;
  }
  if ((mode == "shrink" && argc >= 6) || (mode == "shrinkfile" && argc >= 5)) {
    const bool file = mode == "shrinkfile";
    const Case c = file ? ReadWitness(argv[2]) : Make(argv[2], std::strtoull(argv[3], nullptr, 10));
    const uint32_t mask = FlagByName(argv[file ? 3 : 4]);
    const Case s = Shrink(c, mask);
    std::ofstream out(argv[file ? 4 : 5]);
    WriteWitness(s, out);
    std::fprintf(stderr, "shrunk %zu to %zu triangles\n", c.mesh.NumTri(), s.mesh.NumTri());
    return 0;
  }
  std::fprintf(stderr, "usage: see the top of test/overlap_fuzz.cpp\n");
  return 2;
}
