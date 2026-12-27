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

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <functional>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <unordered_map>

#include "boolean3.h"
#include "collider.h"
#include "csg_tree.h"
#include "disjoint_sets.h"
#include "mesh_fixes.h"
#include "parallel.h"
#include "remove_overlaps3.h"
#include "utils.h"

#if (MANIFOLD_PAR == 1) && __has_include(<tbb/concurrent_map.h>)
#define TBB_PREVIEW_CONCURRENT_ORDERED_CONTAINERS 1
#include <tbb/concurrent_map.h>
#include <tbb/parallel_for.h>

template <typename K, typename V>
using concurrent_map = tbb::concurrent_map<K, V>;
#else
template <typename K, typename V>
// not really concurrent when tbb is disabled
using concurrent_map = std::map<K, V>;
#endif

using namespace manifold;

template <>
struct std::hash<std::pair<int, int>> {
  size_t operator()(const std::pair<int, int>& p) const {
    return std::hash<int>()(p.first) ^ std::hash<int>()(p.second);
  }
};

namespace {

/// One shared-source-vertex end of one retained face-pair segment: WHICH pair
/// owes the end, and WHICH source vertex supplies its position.
///
/// It exists because that end has TWO consumers and used to reach only one.
/// `ChargeSharedVertexSegmentEnds` decides it, step 6's parity count reads it
/// as a number, and `AssembleRetainedSurface` reads it as a point to write into
/// the face-pair list `AppendNewEdges` pairs up. Carrying it as an ARGUMENT is
/// what keeps those two answers the same decision rather than two derivations
/// ([[dataflow-as-arguments-not-side-tables]]).
///
/// `vert` is the FIRST face's corner there and `other` the SECOND face's. They
/// are one vertex where the two faces share the index, and two vertices of one
/// part at one position otherwise (`OnePartPyramids`). The assembly needs both:
/// it funds each face's visit at its OWN corner, and where the two differ it
/// makes them one output vertex, because `AppendNewEdges` gives both faces one
/// edge with one endpoint.
///
/// `isStart` is which end of its piece it is, read off the face-pair list it is
/// written into (`StartsLessEnds`) when the assembly decides which ends are
/// written. A piece runs start to end in the first face and end to start in the
/// second, so it also says which way each face's edge leaves the corner.
struct SharedVertexSegmentEnd {
  std::pair<int, int> faces;
  int vert;
  int other;
  bool isStart = false;
};

// FRAGMENT RETENTION, ASSEMBLY HALF. Landed UN-GATED 2026-08-15
// (`cru-stack-land`); it spent four lanes behind an env gate `B3_FRAG` and the
// two behaviours that gate carried are now simply the behaviour. The per-face
// producer in `boolean3.cpp` (`LabelSides`' `faceWMinus`) is the other half.
//
//   * `SizeOutput`'s fuse arm no longer takes a whole edge out of a surviving
//     face's budget at a FRAGMENT drop, whose shared edge is a real output
//     boundary rather than a redirected one (the chord supplies that slot). A
//     COINCIDENT fuse still subtracts.
//   * a CHORD is produced along every source edge with one retained and one
//     dropped face, keyed on the two shells' surviving faces, so
//     `AppendNewEdges` sews them.
//
// THE TWO ASSERTION SUSPENSIONS THAT USED TO RIDE HERE ARE GONE and were
// REPAIRED rather than retired (`cru-stack-unblock`, landed by
// `cru-stack-land`): `kFacePolygonSlots` counted a quantity that was not the
// allocator's, and `kWholeEdgeInclusion` asserted a hazard on source edges
// neither of the two writers it names can reach. Both are fixed at their own
// sites in step 6, each with its own paragraph. Nothing is suspended and no
// obligation is declared open.
//
// `cru-perp-contact`'s `B3_PERP_CONTACT` gate went with them. It was an EXACT
// axis-aligned-box retention oracle, stated only for two box shells, which
// existed to hand the assembly a per-face answer before a producer existed -
// `cru-face-bit` then built the producer and measured the oracle STRUCTURALLY
// incapable of a committed fixture it closes
// (`ACavityWhoseVerticesTouchTheWallsIsFilled`: a cube with a tetrahedral
// cavity is invisible to a box oracle). Its ten site-tracer printfs went with
// it; they were a held patch's own addition and the shipped operator never had
// them, so nothing that existed before is now unreported.

constexpr int kParallelThreshold = 128;

struct AbsSum {
  int operator()(int a, int b) const { return abs(a) + abs(b); }
};

struct DuplicateVerts {
  VecView<vec3> vertPosR;
  VecView<const int> inclusion;
  VecView<const int> vertR;
  VecView<const vec3> vertPosP;

  void operator()(const int vert) {
    const int n = std::abs(inclusion[vert]);
    for (int i = 0; i < n; ++i) {
      vertPosR[vertR[vert] + i] = vertPosP[vert];
    }
  }
};

/// One delivery: the `edgesNew` key a crossing's point joins, and whether it
/// STARTS the retained piece of that segment.
struct SegmentEndpoint {
  std::pair<int, int> faces;
  bool isStart;
};

/// Per crossing row, which face pairs its point bounds. Compressed rows:
/// row `k`'s deliveries are `pairs[rowStart[k] .. rowStart[k + 1])`, and a row
/// with no retained point has an empty range.
///
/// It travels as an ARGUMENT - to the parity count, to `slotsPerFace` and to
/// `AddNewEdgeVerts` - and is never published (owner, 2026-08-06). `Empty()`
/// is the CROSS-MESH caller's answer and the pass-through's: every consumer
/// then falls back to the unconditional two-face rule below.
///
/// It is BUILT by `SegmentEndpointDelivery` further down this file, which is
/// where the decision and its authority live.
struct SegmentEndpoints {
  std::vector<SegmentEndpoint> pairs;
  std::vector<int> rowStart;
  /// Per row, whether the FLAT-FLAT JUNCTION decided its delivery (see
  /// `AppendRowDelivery`). The OUTPUT-VERTEX MERGE is scoped to these rows,
  /// so the flag travels with the deliveries rather than being recomputed at
  /// each consumer.
  std::vector<char> junction;
  bool Empty() const { return rowStart.size() < 2; }
  int Begin(size_t k) const { return rowStart[k]; }
  int End(size_t k) const { return rowStart[k + 1]; }
};

/// Downstream state for the separate edge-pair event domain. One event has two
/// source-edge walk views, one output identity, and a compressed list of the
/// face-pair arcs it delivers. It never materializes an ordinary crossing row.
struct EdgePairEvents {
  Vec<std::array<int, 2>> windingOutside;
  Vec<std::array<int, 2>> sense;
  Vec<std::array<char, 2>> cut;
  Vec<std::array<char, 2>> cutIsStart;
  Vec<char> active;
  std::vector<SegmentEndpoint> pairs;
  std::vector<int> pairStart;

  EdgePairEvents() = default;
  explicit EdgePairEvents(size_t n)
      : windingOutside(n),
        sense(n),
        cut(n),
        cutIsStart(n),
        active(n, 0),
        pairStart(n + 1, 0) {
    for (size_t i = 0; i < n; ++i) {
      windingOutside[i] = {0, 0};
      sense[i] = {0, 0};
      cut[i] = {0, 0};
      cutIsStart[i] = {0, 0};
    }
  }
  bool Empty() const {
    return std::none_of(active.begin(), active.end(),
                        [](char a) { return a != 0; });
  }
  int Begin(size_t event) const { return pairStart[event]; }
  int End(size_t event) const { return pairStart[event + 1]; }
};

int ForwardEdge(const Manifold::Impl& in, int physical) {
  return in.halfedge_.IsForward(physical) ? physical
                                          : in.halfedge_.Pair(physical);
}

/// WHICH SOURCE FACES THE PER-FACE RETENTION DROPPED WHOLE, carried to every
/// consumer as an ARGUMENT. The type is here because `SizeOutput` is the first
/// consumer in file order. `ProtoFaceBitRetention` is the one producer: the
/// coplanar fuse and its boundary substitution, a second producer, are deleted
/// (`cru-claude-landmove`). Every reader means "this face is not on the
/// output".
struct CoplanarFusion {
  /// SOME EXACTLY COINCIDENT SAME-FACING STACK WAS NOT ADJUDICATED, so the
  /// output may still carry a doubled sheet. Set by `ProtoFaceBitRetention`'s
  /// coincident-stack arm for a group member the arm declined to take. That is
  /// now ONE configuration and this sentence used to name two: an UNCUT member
  /// whose three corners do not agree on the minus-side winding. A member the
  /// arrangement CUTS is no longer among them - the copy question is whole-face
  /// on a cut face and needs no winding, so it is asked above the corner gate.
  /// It is what step (5.7b)'s `kCoincidentSheet` reports, and it replaces the
  /// old step-(3.5) test that reported the mere EXISTENCE of a stack whether or
  /// not anything could be done about it.
  bool coincidentStackNotAdjudicated = false;
  /// Per source face: THIS FACE IS NOT ON THE OUTPUT - the per-face
  /// retention dropped it whole, by either of its two arms (the coincident
  /// stack arm and the per-face label arm). Empty when nothing is dropped. The
  /// coplanar fuse that used to be a second producer is deleted, so this is
  /// the only one. The name is an address.
  std::vector<char> fragDrop;
  bool FragDropped(int face) const {
    return !fragDrop.empty() && fragDrop[face] != 0;
  }
  bool Any() const { return !fragDrop.empty(); }
};

// The existing fused-face withdrawal has one exact population: a partial-edge
// list survives when BOTH incident source faces survive, and its source-edge
// half-slot charge remains; it is erased when EITHER face is fused, and the
// charge for a split list that only that writer could append is withdrawn too.
// Delivery-pair charges are a separate `edgesNew` writer to a kept face range,
// so a removed split list does not withdraw them.
bool FusedFaceWithdrawsPartialEdge(const Manifold::Impl& in,
                                   const CoplanarFusion& fusion, int he) {
  return fusion.FragDropped(he / 3) ||
         fusion.FragDropped(in.halfedge_.Pair(he) / 3);
}

// `WholeEdgeSlots` STOOD HERE AND IS DELETED, with its obligation moved rather
// than dropped. It answered "how many slots does a WHOLE source edge take in
// each of its two faces", `|i03|` of the smaller-indexed endpoint, and it was
// the boundary handoff's debit. That question turned out to be one level too
// coarse: a handoff replaces ENDPOINTS, not always whole rims, and taking a
// whole edge back where one endpoint went cost `reflex.ell.46` two real slots
// and corrupted the heap. The arithmetic now lives beside the crossing terms in
// `SizeOutput`, in half-slots, one endpoint at a time - which reproduces this
// function exactly when both endpoints go, since an uncut edge's two endpoints
// carry the same `|i03|`. `cru-fuse-partial`'s measurement (a fused face with
// buried corners handed its neighbours one slot too few) is recorded there.

struct CountVerts {
  const Halfedges& halfedges;
  VecView<int> count;
  VecView<const int> inclusion;

  void operator()(size_t i) {
    for (size_t j : {0, 1, 2})
      count[i] += std::abs(inclusion[halfedges.Start(3 * i + j)]);
  }
};

template <const bool inverted, const bool atomic>
struct CountNewVerts {
  VecView<int> countP;
  VecView<int> countQ;
  VecView<const int> i12;
  const Vec<std::array<int, 2>>& pq;
  const Halfedges& halfedges;

  void operator()(const int idx) {
    int edgeP = pq[idx][inverted ? 1 : 0];
    int faceQ = pq[idx][inverted ? 0 : 1];
    int inclusion = std::abs(i12[idx]);

    if (atomic) {
      AtomicAdd(countQ[faceQ], inclusion);
      AtomicAdd(countP[edgeP / 3], inclusion);
      AtomicAdd(countP[halfedges.Pair(edgeP) / 3], inclusion);
    } else {
      countQ[faceQ] += inclusion;
      countP[edgeP / 3] += inclusion;
      countP[halfedges.Pair(edgeP) / 3] += inclusion;
    }
  }
};

// THE CROSSING SLOT BUDGET, IN HALF-SLOTS, once - because two consumers need
// the same number and the shipped one is a BUFFER SIZE. They are the same
// number for crossings. The buffer also carries what `SizeOutput` adds after
// it, `extraHalfSlots`: per face corner the visits the face makes, `(r + k) /
// 2`, less the one the corner term paid - a further visit where shared-vertex
// ends are written, or a visit taken back where the face never reaches the
// corner (`CornerVisitExtraHalfSlots`). Step 6 adds the same correction to its
// `kFacePolygonSlots` count through the same functions, and in DEBUG+ASSERT
// the assembly checks the two agree face by face (`slotsPerFaceIsTheBudget`).
//
// A retained point is an end of one piece on each curve through it in a given
// face, and each piece contributes one halfedge to each of its two faces, so a
// point charges HALF a slot per (curve, face) incidence - the bookkeeping
// `SizeOutput` already states in prose. In half-slots that is exactly:
//
//   * ONE to each face of the cut source edge, for the split of that edge;
//   * ONE to each face of every face pair the point is DELIVERED to;
//   * TWO to each of a triple point's three faces (two segments in each),
//     or FOUR to a face at a saddle, where each of its two segments gets the
//     point twice (`TriplePoints::mask`).
//
// With the two-face delivery this reproduces `CountNewVerts` term for term -
// the cut edge's faces get 1 + 1 and the cut face gets 1 + 1, so every face
// gets one full slot.
//
// THE TOTAL PER FACE IS EVEN, and it has to be for the halving to be exact:
// summed over a face, the edge-split terms are the `pointsOnEdge` counts the
// parity arm forces even against `|i03|`, and a triple point charges two keys
// per face. The delivery terms are the `pointsOnSegment` counts LESS the
// shared-vertex ends `ChargeSharedVertexSegmentEnds` adds to those counts:
// such an end is a source vertex, so it is charged nowhere here. Its first
// visit is the corner term's (`CountVerts`, `|i03|` per corner), and a FURTHER
// visit of one face to that corner, or a visit the corner term paid that the
// face never makes, is the extra half-slots `AssembleRetainedSurface` hands
// `SizeOutput` (`CornerVisitExtraHalfSlots`; `OnePartPyramids`: two ends at
// one corner, both of the face's own edges there kept, two visits). The
// consistency count runs FIRST, and an odd total fails its assertion there.
// ONE HALF-SLOT TO EACH FACE OF EACH PAIR A TRIPLE POINT DELIVERS, two where
// the pair gets it twice (bit `slot + 3` of `tripleMask`, a saddle). An empty
// mask is "all three, once each", which is `+2` per face.
void AddTripleHalfSlots(const Vec<std::array<int, 3>>& faceTriples,
                        const Vec<char>& tripleMask, VecView<int> half) {
  for (size_t t = 0; t < faceTriples.size(); ++t) {
    const std::array<int, 3>& triple = faceTriples[t];
    for (int slot = 0; slot < 3; ++slot) {
      if (!tripleMask.empty() && ((tripleMask[t] >> slot) & 1) == 0) continue;
      const int n =
          !tripleMask.empty() && ((tripleMask[t] >> (slot + 3)) & 1) != 0 ? 2
                                                                          : 1;
      half[triple[slot == 2 ? 1 : 0]] += n;
      half[triple[slot == 0 ? 1 : 2]] += n;
    }
  }
}

void AddCrossingHalfSlots(const Manifold::Impl& in,
                          const Vec<std::array<int, 2>>& p1q2,
                          const Vec<int>& i12,
                          const Vec<std::array<int, 3>>& faceTriples,
                          const Vec<char>& tripleMask,
                          const SegmentEndpoints& delivery, VecView<int> half,
                          const Intersections* selfX = nullptr,
                          const EdgePairEvents* edgePair = nullptr) {
  for (size_t k = 0; k < i12.size(); ++k) {
    const int n = std::abs(i12[k]);
    if (n == 0) continue;
    const int edge = p1q2[k][0];
    half[edge / 3] += n;
    half[in.halfedge_.Pair(edge) / 3] += n;
    for (int o = delivery.Begin(k); o < delivery.End(k); ++o) {
      half[delivery.pairs[o].faces.first] += n;
      half[delivery.pairs[o].faces.second] += n;
    }
  }
  if (selfX != nullptr && edgePair != nullptr)
    for (size_t event = 0; event < selfX->edgePair.size(); ++event) {
      if (!edgePair->active[event]) continue;
      for (const int view : {0, 1}) {
        if (!edgePair->cut[event][view]) continue;
        const int edge = ForwardEdge(in, selfX->edgePair[event].edges[view]);
        half[edge / 3] += 1;
        half[in.halfedge_.Pair(edge) / 3] += 1;
      }
      for (int o = edgePair->Begin(event); o < edgePair->End(event); ++o) {
        half[edgePair->pairs[o].faces.first] += 1;
        half[edgePair->pairs[o].faces.second] += 1;
      }
    }
  AddTripleHalfSlots(faceTriples, tripleMask, half);
}

// `oneOperand` routes the crossing counts. A crossing charges slots to the
// FACE it cuts and to the two faces of the EDGE it cuts, and with two operands
// those live in two arrays because they are two index spaces. With one operand
// they are the same array, and passing the P view for both is the whole of the
// difference - `CountNewVerts` is untouched, and every two-operand call keeps
// the two views it always had.
//
// `faceTriples` charges the TRIPLE POINTS, through `AddTripleHalfSlots` and
// `tripleMask`: half a slot to each face of each pair the point is delivered
// to, per delivery. The bookkeeping behind that: a retained point is an end
// of one piece on each curve through it in a given face, and each piece
// contributes one halfedge to each of its two faces, so a point charges half a
// slot per (curve, face, piece) incidence. A crossing has two curves in the
// cut edge's faces (the edge and the segment) and one in the cut face plus the
// segment, giving 1/1/1. A triple point delivered once to all three pairs has
// two segments in each of its three faces, giving 1/1/1 as well; at a saddle
// each segment is delivered twice, giving 2/2/2, and a point delivered to
// fewer pairs charges only the faces of those. An empty list is the
// two-operand case, which has none:
// `Boolean3` takes two valid closed manifolds, so no three of ITS sheets meet
// at a point that is not already a source vertex or edge.
//
// `extraHalfSlots` is one-operand only, one entry per face, each even: what
// the face's corners need beyond the corner term `CountVerts` pays, which is
// one visit per included corner (`CornerVisitExtraHalfSlots` says how it is
// counted). IT MAY BE NEGATIVE, where a face visits an included corner fewer
// times than once (neither of its own edges written there and no segment end
// written there, so it never reaches the corner at all). THE CONTRACT: it
// takes back at most the corner term, so a face never goes below its own
// other terms (the crossing half-slots); asserted per face below. The
// two-operand caller passes nothing and nothing here changes for it.
std::tuple<Vec<int>, Vec<int>> SizeOutput(
    Manifold::Impl& outR, const Manifold::Impl& inP, const Manifold::Impl& inQ,
    const Vec<int>& i03, const Vec<int>& i30, const Vec<int>& i12,
    const Vec<int>& i21, const Vec<std::array<int, 2>>& p1q2,
    const Vec<std::array<int, 2>>& p2q1,
    const Vec<std::array<int, 3>>& faceTriples, const Vec<char>& tripleMask,
    bool invertQ, ExecutionContext::Impl* ctx,
    const SegmentEndpoints* delivery = nullptr, bool oneOperand = false,
    const CoplanarFusion* fusion = nullptr,
    const Intersections* selfX = nullptr,
    const EdgePairEvents* edgePair = nullptr,
    Vec<char>* sourceFaceKept = nullptr,
    const Vec<int>* extraHalfSlots = nullptr) {
  ZoneScoped;
  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  Vec<int> sidesPerFacePQ(inP.NumTri() + inQ.NumTri(), 0);
  // note: numFaceR <= facePQ2R.size() = sidesPerFacePQ.size() + 1

  auto sidesPerFaceP = sidesPerFacePQ.view(0, inP.NumTri());
  auto sidesPerFaceQ = sidesPerFacePQ.view(inP.NumTri(), inQ.NumTri());
  auto crossingFaceSides = oneOperand ? sidesPerFaceP : sidesPerFaceQ;

  auto policy = autoPolicy(inP.halfedge_.size());
  for_each(policy, countAt(0_uz), countAt(inP.halfedge_.size() / 3), ctx,
           CountVerts{inP.halfedge_, sidesPerFaceP, i03});
  for_each(policy, countAt(0_uz), countAt(inQ.halfedge_.size() / 3), ctx,
           CountVerts{inQ.halfedge_, sidesPerFaceQ, i30});

  if (delivery != nullptr) {
    // THE ONE-OPERAND PATH WITH A DELIVERY. `CountNewVerts` charges the cut
    // face and the two faces of the cut edge, which is the same two-face
    // ASSERTION `AddNewEdgeVerts` used to make - and it is a BUFFER SIZE, so
    // where the delivery differs a face is handed fewer slots than the
    // appenders write into it. Measured before this existed: an emitted
    // complex reading `IsManifold() == 0` on `dyadic.82` with no duplicated
    // position at all.
    Vec<int> half(inP.NumTri(), 0);
    AddCrossingHalfSlots(inP, p1q2, i12, faceTriples, tripleMask, *delivery,
                         half, selfX, edgePair);
    for (size_t f = 0; f < half.size(); ++f)
      sidesPerFaceP[f] = std::max(0, sidesPerFaceP[f] + half[f] / 2);
  } else {
    if (i12.size() >= 1e5) {
      for_each_n(ExecutionPolicy::Par, countAt(0), i12.size(), ctx,
                 CountNewVerts<false, true>{sidesPerFaceP, crossingFaceSides,
                                            i12, p1q2, inP.halfedge_});
      for_each_n(ExecutionPolicy::Par, countAt(0), i21.size(), ctx,
                 CountNewVerts<true, true>{sidesPerFaceQ, sidesPerFaceP, i21,
                                           p2q1, inQ.halfedge_});
    } else {
      for_each_n(ExecutionPolicy::Seq, countAt(0), i12.size(), ctx,
                 CountNewVerts<false, false>{sidesPerFaceP, crossingFaceSides,
                                             i12, p1q2, inP.halfedge_});
      for_each_n(ExecutionPolicy::Seq, countAt(0), i21.size(), ctx,
                 CountNewVerts<true, false>{sidesPerFaceQ, sidesPerFaceP, i21,
                                            p2q1, inQ.halfedge_});
    }
    // THE TRIPLE POINTS WITH NO DELIVERY TO SIZE AGAINST. `delivery` is null
    // here only when there is no crossing record at all (or the two-operand
    // path, which has no triple points), so a one-operand triple here has
    // edge-pair events and other triple points for neighbours and nothing
    // else: every kept segment piece through a face ends at triple points at
    // both ends, and the face's half-slots from them are even. They are
    // counted with the mask, so a saddle's second delivery is sized for.
    if (!faceTriples.empty()) {
      Vec<int> half(inP.NumTri(), 0);
      AddTripleHalfSlots(faceTriples, tripleMask, half);
      for (size_t f = 0; f < half.size(); ++f) {
        DEBUG_ASSERT(half[f] % 2 == 0, logicErr,
                     "with no crossing record every segment piece on a face "
                     "ends at triple points, so its half-slots pair up");
        sidesPerFaceP[f] += half[f] / 2;
      }
    }
  }
  if (extraHalfSlots != nullptr) {
    DEBUG_ASSERT(oneOperand && extraHalfSlots->size() == inP.NumTri(), logicErr,
                 "SizeOutput: extra half-slots are one-operand, one per face");
    for (size_t f = 0; f < inP.NumTri(); ++f) {
      DEBUG_ASSERT((*extraHalfSlots)[f] % 2 == 0, logicErr,
                   "SizeOutput: a further visit to a corner is a whole slot");
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
      int cornerTerm = 0;
      for (const int j : {0, 1, 2})
        cornerTerm += std::abs(i03[inP.halfedge_.Start(3 * f + j)]);
      DEBUG_ASSERT((*extraHalfSlots)[f] / 2 >= -cornerTerm, logicErr,
                   "SizeOutput: a corner visit taken back is one the corner "
                   "term paid, so a face never goes below its other terms");
#endif
      sidesPerFaceP[f] += (*extraHalfSlots)[f] / 2;
    }
  }
  // THE FUSE, APPLIED WHERE RETENTION ALREADY DECIDES WHAT SURVIVES. A face is
  // dropped below exactly when its side count is zero, so a face that bounds
  // nothing is spelled in the units this stage already works in.
  if (fusion != nullptr) {
    for (size_t t = 0; t < inP.NumTri(); ++t) {
      if (fusion->FragDropped(static_cast<int>(t))) {
        sidesPerFaceP[t] = 0;
      }
    }
  }

  if (IsCancelled(ctx)) return std::make_tuple(Vec<int>{}, Vec<int>{});

  if (sourceFaceKept != nullptr) {
    sourceFaceKept->resize(inP.NumTri());
    for (size_t face = 0; face < inP.NumTri(); ++face)
      (*sourceFaceKept)[face] = sidesPerFaceP[face] > 0;
  }

  Vec<int> facePQ2R(inP.NumTri() + inQ.NumTri() + 1, 0);
  auto keepFace = TransformIterator(sidesPerFacePQ.begin(),
                                    [](int x) { return x > 0 ? 1 : 0; });

  inclusive_scan(keepFace, keepFace + sidesPerFacePQ.size(),
                 facePQ2R.begin() + 1);
  int numFaceR = facePQ2R.back();
  facePQ2R.resize(inP.NumTri() + inQ.NumTri());

  outR.faceNormal_.resize_nofill(numFaceR);

  Vec<size_t> tmpBuffer(outR.faceNormal_.size());
  auto faceIdsP = TransformIterator(countAt(0_uz), [&sidesPerFacePQ](size_t i) {
    if (sidesPerFacePQ[i] > 0) return i;
    return std::numeric_limits<size_t>::max();
  });

  auto next =
      copy_if(faceIdsP, faceIdsP + inP.faceNormal_.size(), tmpBuffer.begin(),
              [](size_t v) { return v != std::numeric_limits<size_t>::max(); });

  gather(tmpBuffer.begin(), next, inP.faceNormal_.begin(),
         outR.faceNormal_.begin());

  auto faceIdsQ =
      TransformIterator(countAt(0_uz), [&sidesPerFacePQ, &inP](size_t i) {
        if (sidesPerFacePQ[i + inP.faceNormal_.size()] > 0) return i;
        return std::numeric_limits<size_t>::max();
      });
  auto end =
      copy_if(faceIdsQ, faceIdsQ + inQ.faceNormal_.size(), next,
              [](size_t v) { return v != std::numeric_limits<size_t>::max(); });

  if (invertQ) {
    gather(next, end,
           TransformIterator(inQ.faceNormal_.begin(), Negate<vec3>()),
           outR.faceNormal_.begin() + std::distance(tmpBuffer.begin(), next));
  } else {
    gather(next, end, inQ.faceNormal_.begin(),
           outR.faceNormal_.begin() + std::distance(tmpBuffer.begin(), next));
  }

  auto newEnd = remove(sidesPerFacePQ.begin(), sidesPerFacePQ.end(), 0);
  Vec<int> faceEdge(newEnd - sidesPerFacePQ.begin() + 1, 0);
  inclusive_scan(sidesPerFacePQ.begin(), newEnd, faceEdge.begin() + 1);

  return std::make_tuple(std::move(faceEdge), std::move(facePQ2R));
}

struct EdgePos {
  double edgePos;
  int vert;
  int collisionId;
  bool isStart;

  bool operator<(const EdgePos& other) const {
    return edgePos < other.edgePos ||
           // we also sort by collisionId to make things deterministic
           (edgePos == other.edgePos && collisionId < other.collisionId);
  }
};

// KeyOrder names the new-edge list a crossing belongs to (shared.h). Upstream
// passes CrossMeshKeyOrder, which is the (P face, Q face) literal this function
// used to spell inline; a one-operand caller passes SelfKeyOrder.
//
// `delivery` OVERRIDES the two-face rule below when it is non-empty. That rule
// ASSERTS one row's point bounds the retained piece of both of its faces'
// segments, which is true for two operands - `expandP` keeps a crossing off the
// pierced face's boundary - and false at a one-operand GRAZE. The override is
// the one-operand caller's POLICY, computed once by `SegmentEndpointDelivery`;
// the cross-mesh callers hand an empty one and get byte-identical behaviour.
template <class KeyOrder>
void AddNewEdgeVerts(
    // we need concurrent_map because we will be adding things concurrently
    concurrent_map<int, std::vector<EdgePos>>& edgesP,
    concurrent_map<std::pair<int, int>, std::vector<EdgePos>>& edgesNew,
    const Vec<std::array<int, 2>>& p1q2, const Vec<int>& i12,
    const Vec<int>& v12R, const Halfedges& halfedgeP, bool forward,
    size_t offset, const SegmentEndpoints& delivery,
    ExecutionContext::Impl* ctx, const std::vector<int>* walkRank = nullptr) {
  ZoneScoped;
  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  // For each edge of P that intersects a face of Q (p1q2), add this vertex to
  // P's corresponding edge vector and to the two new edges, which are
  // intersections between the face of Q and the two faces of P attached to the
  // edge. The direction and duplicity are given by i12, while v12R remaps to
  // the output vert index. When forward is false, all is reversed.
  auto process = [&](std::function<void(size_t)> lock,
                     std::function<void(size_t)> unlock, size_t i) {
    const int edgeP = p1q2[i][forward ? 0 : 1];
    const int faceQ = p1q2[i][forward ? 1 : 0];
    const int vert = v12R[i];
    const int inclusion = i12[i];

    // A ROW THAT CONTRIBUTES NO POINT FILES NO LIST. Every write below goes
    // through `push`, which writes `|inclusion|` points, so this returns
    // exactly where all of them would write NOTHING - and the difference is
    // that `&edgesP[edgeP]` and `&edgesNew[...]` are evaluated at the CALL
    // SITE, so reaching a `push` at all default-constructs an EMPTY list under
    // that key. No guard inside `push` can prevent that.
    //
    // AN EMPTY `edgesP` ENTRY IS NOT NOTHING: `AppendPartialEdges` clears
    // `wholeHalfedgeP` for both halves of that source edge - which stops
    // `DuplicateHalfedges` - and then adds the edge's own two endpoints out of
    // `i03`, so the WHOLE edge comes back out as a one-piece "partial". On the
    // ordinary path that is invisible, and it is invisible for a reason worth
    // stating: it emits the same halfedges into the same two faces that the
    // whole-edge writer would have, `CreateProperties` rebuilds the `propVert`
    // that `PairUp` drops, and the slot arithmetic balances because
    // `AddCrossingHalfSlots` skips an `i12 == 0` row while `CountVerts` has
    // already paid for the whole edge. It is FATAL as soon as a face is
    // DROPPED - the coplanar fuse subtracts that whole edge's slot from the
    // neighbours and the empty entry re-emits it anyway. MEASURED at two glued
    // cubes: both wall diagonals resurrected into faces that no longer exist,
    // the complex four halfedges over its own budget,
    // `FaceBagsCloseIntoCycles` red under assertions and Release HANGING in
    // the tail's cleanup (then `SimplifyTopology`, since replaced upstream by
    // `RemoveDegenerates`).
    //
    // ONLY THE ONE-OPERAND PATH CAN REACH IT. `Boolean3::Result` builds `i12`
    // as `c3 * x12` with `c3` never zero, a row enters `p1q2` only when its
    // point is finite (`boolean3.cpp`, `Intersect12`'s `record`), and `k12`
    // sets that point to NaN whenever `x12 == 0`. Since the replay onto
    // upstream (2026-10-21) that holds on the one-operand path too: `Kernel12`
    // is upstream's text and its in-plane block, which used to keep a row at
    // `x12 == 0`, is deleted. So a row with `inclusion == 0` here comes from
    // the walk's own retention (`i12`), not from the kernel. On the two-operand
    // path this is a no-op by construction, and
    // `boolean3_byte_identity_test` is the measurement of it.
    if (inclusion == 0) return;

    const bool direction = inclusion < 0;
    std::hash<std::pair<int, int>> pairHasher;
    // The SOURCE-EDGE half. The point is on the edge whichever segments it
    // bounds, so the row's own edge is cut.
    const auto push = [&](size_t hash, std::vector<EdgePos>* list, bool isStart,
                          int id) {
      lock(hash);
      for (int j = 0; j < std::abs(inclusion); ++j)
        list->push_back({0.0, vert + j, id, isStart});
      unlock(hash);
    };
    const int rowId = static_cast<int>(i + offset);
    // ON THE SOURCE EDGE, A TIE TAKES THE WALK'S ORDER. `walkRank[i]` is the
    // row's place in its edge's walk (`RemoveOverlaps3D`), which is the order
    // the walk decided its tied records in - so two cuts at one position pair
    // up as the walk crossed them. Two operands pass nothing and keep the row
    // index, upstream's literal.
    const int edgeId =
        walkRank != nullptr && i < walkRank->size() && (*walkRank)[i] >= 0
            ? (*walkRank)[i]
            : rowId;
    push(std::hash<int>{}(edgeP), &edgesP[edgeP], direction, edgeId);

    if (delivery.Empty()) {
      const NewEdgeKey right =
          KeyOrder::Key(halfedgeP.Pair(edgeP) / 3, faceQ, forward);
      const NewEdgeKey left = KeyOrder::Key(edgeP / 3, faceQ, forward);
      push(pairHasher(right.faces), &edgesNew[right.faces],
           direction ^ right.swapped, rowId);  // revert if the key reversed
      push(pairHasher(left.faces), &edgesNew[left.faces],
           direction ^ !left.swapped, rowId);  // the other way round
      return;
    }
    for (int o = delivery.Begin(i); o < delivery.End(i); ++o) {
      const SegmentEndpoint& end = delivery.pairs[o];
      push(pairHasher(end.faces), &edgesNew[end.faces], end.isStart, rowId);
    }
  };
#if (MANIFOLD_PAR == 1) && __has_include(<tbb/concurrent_map.h>)
  // parallelize operations, requires concurrent_map so we can only enable this
  // with tbb
  if (p1q2.size() > kParallelThreshold) {
    // ideally we should have 1 mutex per key, but kParallelThreshold is enough
    // to avoid contention for most of the cases
    std::array<std::mutex, kParallelThreshold> mutexes;
    // thread_local: affinity_partitioner isn't safe for concurrent use
    // (internal state mutated by parallel_for without synchronization).
    thread_local tbb::affinity_partitioner ap;
    auto processFun = std::bind(
        process, [&](size_t hash) { mutexes[hash % mutexes.size()].lock(); },
        [&](size_t hash) { mutexes[hash % mutexes.size()].unlock(); },
        std::placeholders::_1);
    tbb::parallel_for(
        tbb::blocked_range<size_t>(0_uz, p1q2.size(), 32),
        [&](const tbb::blocked_range<size_t>& range) {
          if (IsCancelled(ctx)) return;
          for (size_t i = range.begin(); i != range.end(); i++) processFun(i);
        },
        ap);
    return;
  }
#endif
  if (IsCancelled(ctx)) return;
  auto processFun =
      std::bind(process, [](size_t) {}, [](size_t) {}, std::placeholders::_1);
  // Per-iter cancel check; the caller's post-call IsCancelled discards the
  // partial edgesP/edgesNew.
  for (size_t i = 0; i < p1q2.size(); ++i) {
    if (IsCancelled(ctx)) return;
    processFun(i);
  }
}

// THE KEYED EVENT WRITER. `AddNewEdgeVerts` remains the ordinary-row policy.
// This sibling writes one already allocated vertex onto each source edge and
// face-pair list the event state names, so the two source-edge views share one
// output identity rather than becoming four row-shaped copies.
void AddEdgePairVerts(
    concurrent_map<int, std::vector<EdgePos>>& edgesP,
    concurrent_map<std::pair<int, int>, std::vector<EdgePos>>& edgesNew,
    const Manifold::Impl& in, const Intersections& selfX,
    const EdgePairEvents& events, const Vec<int>& eventVert,
    int collisionOffset) {
  for (size_t event = 0; event < selfX.edgePair.size(); ++event) {
    if (!events.active[event]) continue;
    const int vert = eventVert[event];
    const int collisionId = collisionOffset + static_cast<int>(event);
    for (const int view : {0, 1}) {
      if (!events.cut[event][view]) continue;
      const int edge = ForwardEdge(in, selfX.edgePair[event].edges[view]);
      edgesP[edge].push_back(
          {0.0, vert, collisionId, events.cutIsStart[event][view] != 0});
    }
    for (int o = events.Begin(event); o < events.End(event); ++o) {
      const SegmentEndpoint& end = events.pairs[o];
      edgesNew[end.faces].push_back({0.0, vert, collisionId, end.isStart});
    }
  }
}

template <typename F>
void PairUp(std::vector<EdgePos>& edgePos, F f) {
  // Pair start vertices with end vertices to form edges. The choice of pairing
  // is arbitrary for the manifoldness guarantee, but must be ordered to be
  // geometrically valid. If the order does not go start-end-start-end... then
  // the input and output are not geometrically valid and this algorithm becomes
  // a heuristic.
  DEBUG_ASSERT(edgePos.size() % 2 == 0, topologyErr,
               "Non-manifold edge! Not an even number of points.");
  size_t nEdges = edgePos.size() / 2;
  auto middle = std::partition(edgePos.begin(), edgePos.end(),
                               [](EdgePos x) { return x.isStart; });
  DEBUG_ASSERT(static_cast<size_t>(middle - edgePos.begin()) == nEdges,
               topologyErr, "Non-manifold edge!");
  std::stable_sort(edgePos.begin(), middle);
  std::stable_sort(middle, edgePos.end());
  for (size_t i = 0; i < nEdges; ++i)
    f(Halfedge{edgePos[i].vert, edgePos[i + nEdges].vert, -1});
}

// WHERE ALONG A CUT SOURCE EDGE EACH POINT OF ITS SPLIT LIST LIES: the list
// in its collision order, then each point's projection onto the edge's own
// direction, `EdgePos::edgePos`, which the list is ordered by from here on.
// Returns that direction.
vec3 PlaceAlongEdge(const Manifold::Impl& outR, const Manifold::Impl& inP,
                    int edgeP, std::vector<EdgePos>& list) {
  std::stable_sort(list.begin(), list.end());
  const vec3 edgeVec = inP.vertPos_[inP.halfedge_.End(edgeP)] -
                       inP.vertPos_[inP.halfedge_.Start(edgeP)];
  for (EdgePos& edge : list)
    edge.edgePos = la::dot(outR.vertPos_[edge.vert], edgeVec);
  return edgeVec;
}

// WHICH OF A CUT SOURCE EDGE'S TWO ENDPOINT COPIES `AppendPartialEdges`
// WRITES, read off its PLACED split list (`PlaceAlongEdge`). Two operands
// write both, upstream's literal. One operand writes an endpoint where a
// retained piece reaches it: a first cut that STARTS a piece leaves nothing
// retained below it, and a last cut that ENDS one leaves nothing above it.
// One spelling for the writer and for the fan grouping at a vertex where
// sheets cross (`CornerRecordsPerFan`), so the two cannot disagree.
struct EndpointCopies {
  bool start = true;
  bool end = true;
};
EndpointCopies EndpointCopiesWritten(const std::vector<EdgePos>& placed,
                                     bool oneOperand) {
  EndpointCopies copies;
  if (oneOperand && !placed.empty()) {
    const auto [first, last] =
        std::minmax_element(placed.begin(), placed.end());
    copies.start = !first->isStart;
    copies.end = last->isStart;
  }
  return copies;
}

void AppendPartialEdges(Manifold::Impl& outR, Vec<Halfedge>& halfedgeR,
                        Vec<char>& wholeHalfedgeP, Vec<int>& facePtrR,
                        concurrent_map<int, std::vector<EdgePos>>& edgesP,
                        Vec<TriRef>& halfedgeRef, const Manifold::Impl& inP,
                        const Vec<int>& i03, const Vec<int>& vP2R,
                        const Vec<int>::IterC faceP2R, bool forward,
                        ExecutionContext::Impl* ctx,
                        const std::vector<int>* walkRank = nullptr,
                        const Vec<int>* cornerRecord = nullptr) {
  ZoneScoped;
  // Each edge in the map is partially retained; for each of these, look up
  // their original verts and include them based on their winding number (i03),
  // while remapping them to the output using vP2R. Use the verts position
  // projected along the edge vector to pair them up, then distribute these
  // edges to their faces.
  const Halfedges& halfedgeP = inP.halfedge_;
  // The corner records were grouped with the walk's endpoint rule, so they
  // come only with the walk's order (`CutEndsAt`'s `walkOrdered`).
  DEBUG_ASSERT(
      cornerRecord == nullptr || cornerRecord->empty() || walkRank != nullptr,
      logicErr,
      "per-fan corner records are grouped with the walk's endpoint "
      "rule, so they arrive with the walk's order");

  // Per-iter cancel check; the caller's post-call IsCancelled discards the
  // partial outR.
  for (auto& value : edgesP) {
    if (IsCancelled(ctx)) return;
    const int edgeP = value.first;
    std::vector<EdgePos> edgePosP = value.second;

    const int pairP = halfedgeP.Pair(edgeP);
    wholeHalfedgeP[edgeP] = false;
    wholeHalfedgeP[pairP] = false;

    const int vStart = halfedgeP.Start(edgeP);
    const int vEnd = halfedgeP.End(edgeP);
    // Fill in the edge positions of the old points.
    const vec3 edgeVec = PlaceAlongEdge(outR, inP, edgeP, edgePosP);

    // A DROPPED ENDPOINT OWNS NO SLOT, SO IT HAS NO POSITION TO READ. Both
    // callers build `vP2R` as an exclusive scan over `|i03|`, so a source
    // vertex owns the `|i03[v]|` output vertices starting at `vP2R[v]` - an
    // EMPTY range when its inclusion is 0, and an empty range is allowed to
    // start at the end. That is a legitimate value of the scan, not a broken
    // precondition, so the read is what has to change: it now happens only
    // when a copy is actually emitted.
    const auto endpoint = [&](int vert, bool isStart, bool atStart) {
      const int inclusion = i03[vert];
      // The record of this edge's corner at `vert`: the vertex's own unless
      // two fans meet there (`CornerRecordsPerFan`). Both faces of the edge
      // are in the same fan, so either face's corner names it.
      const int r = cornerRecord == nullptr || cornerRecord->empty()
                        ? vP2R[vert]
                        : (*cornerRecord)[2 * edgeP + (atStart ? 0 : 1)];
      // THE SLOT RANGE, STATED WHERE IT IS USED, because `i03` and `vP2R`
      // arrive as separate arguments and nothing inside this function ties
      // them - a pass that mutates `i03` between the scan and this append is
      // the shape that would break it, and `AssembleRetainedSurface` does
      // clear `i03` and `i12` as passes finish. Read off the scan and the
      // `resize_nofill` in each of the two callers, so it is a pin of TODAY'S
      // CONSTRUCTION rather than an inherited contract. `MANIFOLD_ASSERT` is
      // OFF by default (`CMakeLists.txt:41`), so this is INERT unless a build
      // turns it on and the enforcing net is ASan over the test binaries.
      DEBUG_ASSERT(
          r >= 0 &&
              static_cast<size_t>(r) + std::abs(inclusion) <= outR.NumVert(),
          topologyErr,
          "AppendPartialEdges: a source vertex's output slots do not exist");
      // The `la::dot` used to sit in the aggregate initializer below and ran
      // even when the loop that consumes it did not, discarding the value - an
      // out-of-bounds read of one `vec3` past `outR.vertPos_` whenever `vP2R`
      // named the end. The WHOLE-edge twin `DuplicateHalfedges` already orders
      // it this way, testing inclusion before it remaps through `vP2R`. This
      // is the CUT-edge half of the same hazard.
      if (inclusion == 0) return;
      // AT A TIE THE EDGE'S OWN ENDPOINT SORTS OUTSIDE THE CUTS. Two operands
      // never put a cut at an endpoint, and their endpoints both take
      // `INT_MAX`, upstream's literal. On the one-operand path (`walkRank`
      // given) the START endpoint takes `INT_MIN`, so it is first at its
      // position, as it is first along the edge.
      EdgePos edgePos = {la::dot(outR.vertPos_[r], edgeVec), r,
                         walkRank != nullptr && atStart
                             ? std::numeric_limits<int>::min()
                             : std::numeric_limits<int>::max(),
                         isStart};
      for (int j = 0; j < std::abs(inclusion); ++j) {
        edgePosP.push_back(edgePos);
        ++edgePos.vert;
      }
    };
    // AN ENDPOINT IS WRITTEN WHERE A RETAINED PIECE OF THIS EDGE REACHES IT,
    // which on the one-operand path is read off the SENSE of the nearest cut
    // (`EndpointCopiesWritten`, which the fan grouping at a vertex where
    // sheets cross also reads): a first cut that STARTS a piece leaves nothing
    // retained below it, and a last cut that ENDS one leaves nothing above it.
    // This is step 6's `edgeEndpointTerm`, which counts the ends this way for
    // the parity law, now the writer's too - so the count and the list
    // `PairUp` pairs are one decision. The order is the same: position along
    // the edge, then the walk's rank (`EdgePos::operator<` here, `edgeEnds`
    // there).
    //
    // REACHED WHERE THE WALK IS SEEDED FROM THE FAR END (a start at which two
    // sheets cross, `VerticesWhereSheetsCross`): the start's own label says it
    // is included while the edge leaving it is buried. Seeded from its own
    // label, an included start always opens a retained piece, so the first cut
    // ends one and the copy is written exactly as before. MEASURED at the
    // 34-triangle witness: without this the corner edge's list is two starts
    // and one end, and `PairUp` raises `Non-manifold edge!`.
    const EndpointCopies copies =
        EndpointCopiesWritten(edgePosP, walkRank != nullptr);
    if (copies.start) endpoint(vStart, i03[vStart] > 0, /*atStart=*/true);
    if (copies.end) endpoint(vEnd, i03[vEnd] < 0, /*atStart=*/false);

    // add halfedges to result
    const int faceLeftP = edgeP / 3;
    const int faceLeft = faceP2R[faceLeftP];
    const int faceRightP = pairP / 3;
    const int faceRight = faceP2R[faceRightP];
    // Negative inclusion means the halfedges are reversed, which means our
    // reference is now to the endVert instead of the startVert, which is one
    // position advanced CCW. This is only valid if this is a retained vert; it
    // will be ignored later if the vert is new.
    const TriRef forwardRef = {forward ? 0 : 1, -1, faceLeftP, -1};
    const TriRef backwardRef = {forward ? 0 : 1, -1, faceRightP, -1};

    PairUp(edgePosP, [&](Halfedge e) {
      const int forwardEdge = facePtrR[faceLeft]++;
      const int backwardEdge = facePtrR[faceRight]++;

      e.pairedHalfedge = backwardEdge;
      halfedgeR[forwardEdge] = e;
      halfedgeRef[forwardEdge] = forwardRef;

      std::swap(e.startVert, e.endVert);
      e.pairedHalfedge = forwardEdge;
      halfedgeR[backwardEdge] = e;
      halfedgeRef[backwardEdge] = backwardRef;
    });
  }
}

void AppendNewEdges(
    Manifold::Impl& outR, Vec<Halfedge>& halfedgeR, Vec<int>& facePtrR,
    concurrent_map<std::pair<int, int>, std::vector<EdgePos>>& edgesNew,
    Vec<TriRef>& halfedgeRef, const Vec<int>& facePQ2R, const int numFaceP,
    ExecutionContext::Impl* ctx, const int backwardMeshID = 1) {
  ZoneScoped;
  // Pair up each edge's verts and distribute to faces based on indices in key.
  Vec<vec3>& vertPosR = outR.vertPos_;

  // Per-iter cancel check; the caller's post-call IsCancelled discards the
  // partial outR.
  for (auto& value : edgesNew) {
    if (IsCancelled(ctx)) return;
    const int faceP = value.first.first;
    const int faceQ = value.first.second;
    std::vector<EdgePos>& edgePos = value.second;
    std::stable_sort(edgePos.begin(), edgePos.end());

    Box bbox;
    for (auto edge : edgePos) {
      bbox.Union(vertPosR[edge.vert]);
    }
    const vec3 size = bbox.Size();
    // Order the points along their longest dimension.
    const int i = (size.x > size.y && size.x > size.z) ? 0
                  : size.y > size.z                    ? 1
                                                       : 2;
    for (auto& edge : edgePos) {
      edge.edgePos = vertPosR[edge.vert][i];
    }

    // add halfedges to result
    const int faceLeft = facePQ2R[faceP];
    const int faceRight = facePQ2R[numFaceP + faceQ];
    const TriRef forwardRef = {0, -1, faceP, -1};
    // With one operand there is no second mesh for the backward side to name;
    // the caller says so, and the default is upstream's literal.
    const TriRef backwardRef = {backwardMeshID, -1, faceQ, -1};
    PairUp(edgePos, [&](Halfedge e) {
      const int forwardEdge = facePtrR[faceLeft]++;
      const int backwardEdge = facePtrR[faceRight]++;

      e.pairedHalfedge = backwardEdge;
      halfedgeR[forwardEdge] = e;
      halfedgeRef[forwardEdge] = forwardRef;

      std::swap(e.startVert, e.endVert);
      e.pairedHalfedge = forwardEdge;
      halfedgeR[backwardEdge] = e;
      halfedgeRef[backwardEdge] = backwardRef;
    });
  }
}

// UPSTREAM'S TWO-OPERAND ASSEMBLY, verbatim. It reads crossings from sorted
// arrays. The overloads above read maps, because a one-operand run edits its
// lists between collecting and writing them.
struct NewEdgeVert {
  int faceP;
  int faceQ;
  EdgePos pos;
};

void CollectNewEdgeVerts(Vec<NewEdgeVert>& edgesNew,
                         const Vec<std::array<int, 2>>& p1q2,
                         const Vec<int>& i12, const Vec<int>& v12R,
                         const Halfedges& halfedgeP, bool forward,
                         size_t offset, ExecutionContext::Impl* ctx) {
  ZoneScoped;
  // For each edge of P that intersects a face of Q (p1q2), add this vertex to
  // the two new edges where the face of Q meets the two faces of P that share
  // the edge. i12 gives the direction and duplicity, and v12R maps to the
  // output vert index. When forward is false, P and Q swap roles.
  // Per-iter cancel check; the caller's post-call IsCancelled discards the
  // partial edgesNew.
  for (size_t i = 0; i < p1q2.size(); ++i) {
    if (IsCancelled(ctx)) return;
    const int edgeP = p1q2[i][forward ? 0 : 1];
    const int faceQ = p1q2[i][forward ? 1 : 0];
    const int vert = v12R[i];
    const int inclusion = i12[i];
    const bool direction = inclusion < 0;

    std::pair<int, int> keyRight = {halfedgeP.Pair(edgeP) / 3, faceQ};
    if (!forward) std::swap(keyRight.first, keyRight.second);

    std::pair<int, int> keyLeft = {edgeP / 3, faceQ};
    if (!forward) std::swap(keyLeft.first, keyLeft.second);

    const int collisionId = static_cast<int>(i + offset);
    for (int j = 0; j < std::abs(inclusion); ++j) {
      edgesNew.push_back({keyRight.first,
                          keyRight.second,
                          {0.0, vert + j, collisionId, direction == forward}});
    }
    for (int j = 0; j < std::abs(inclusion); ++j) {
      edgesNew.push_back({keyLeft.first,
                          keyLeft.second,
                          {0.0, vert + j, collisionId, direction != forward}});
    }
  }
}

void AppendPartialEdges(Manifold::Impl& outR, Vec<Halfedge>& halfedgeR,
                        Vec<char>& wholeHalfedgeP, Vec<int>& facePtrR,
                        const Vec<std::array<int, 2>>& p1q2,
                        const Vec<int>& i12, const Vec<int>& v12R,
                        Vec<TriRef>& halfedgeRef, const Manifold::Impl& inP,
                        const Vec<int>& i03, const Vec<int>& vP2R,
                        const Vec<int>::IterC faceP2R, bool forward,
                        ExecutionContext::Impl* ctx) {
  ZoneScoped;
  // Each edge of P in p1q2 is partially retained. Intersect12 sorts p1q2 by
  // the edge of P, so each edge's intersections form a contiguous run. For
  // each edge, look up its original verts and include them based on their
  // winding number (i03), while remapping them to the output using vP2R. Use
  // the verts' positions projected along the edge vector to pair them up, then
  // distribute these edges to their faces.
  const Vec<vec3>& vertPosP = inP.vertPos_;
  const Halfedges& halfedgeP = inP.halfedge_;
  const int col = forward ? 0 : 1;
  std::vector<EdgePos> edgePosP;

  // Per-iter cancel check; the caller's post-call IsCancelled discards the
  // partial outR.
  size_t idx = 0;
  while (idx < p1q2.size()) {
    if (IsCancelled(ctx)) return;
    const int edgeP = p1q2[idx][col];
    edgePosP.clear();
    while (idx < p1q2.size() && p1q2[idx][col] == edgeP) {
      const int vert = v12R[idx];
      const int inclusion = i12[idx];
      const int count = std::abs(inclusion);
      const bool isStart = inclusion < 0;
      for (int j = 0; j < count; ++j) {
        edgePosP.push_back({0.0, vert + j, static_cast<int>(idx), isStart});
      }
      ++idx;
    }

    const int pairP = halfedgeP.Pair(edgeP);
    wholeHalfedgeP[edgeP] = false;
    wholeHalfedgeP[pairP] = false;

    const int vStart = halfedgeP.Start(edgeP);
    const int vEnd = halfedgeP.End(edgeP);
    const vec3 edgeVec = vertPosP[vEnd] - vertPosP[vStart];
    // Fill in the edge positions of the old points.
    for (EdgePos& edge : edgePosP) {
      edge.edgePos = la::dot(outR.vertPos_[edge.vert], edgeVec);
    }

    int inclusion = i03[vStart];
    EdgePos edgePos = {la::dot(outR.vertPos_[vP2R[vStart]], edgeVec),
                       vP2R[vStart], std::numeric_limits<int>::max(),
                       inclusion > 0};
    for (int j = 0; j < std::abs(inclusion); ++j) {
      edgePosP.push_back(edgePos);
      ++edgePos.vert;
    }

    inclusion = i03[vEnd];
    edgePos = {la::dot(outR.vertPos_[vP2R[vEnd]], edgeVec), vP2R[vEnd],
               std::numeric_limits<int>::max(), inclusion < 0};
    for (int j = 0; j < std::abs(inclusion); ++j) {
      edgePosP.push_back(edgePos);
      ++edgePos.vert;
    }

    // add halfedges to result
    const int faceLeftP = edgeP / 3;
    const int faceLeft = faceP2R[faceLeftP];
    const int faceRightP = pairP / 3;
    const int faceRight = faceP2R[faceRightP];
    // Negative inclusion means the halfedges are reversed, which means our
    // reference is now to the endVert instead of the startVert, which is one
    // position advanced CCW. This is only valid if this is a retained vert; it
    // will be ignored later if the vert is new.
    const TriRef forwardRef = {forward ? 0 : 1, -1, faceLeftP, -1};
    const TriRef backwardRef = {forward ? 0 : 1, -1, faceRightP, -1};

    PairUp(edgePosP, [&](Halfedge e) {
      const int forwardEdge = facePtrR[faceLeft]++;
      const int backwardEdge = facePtrR[faceRight]++;

      e.pairedHalfedge = backwardEdge;
      halfedgeR[forwardEdge] = e;
      halfedgeRef[forwardEdge] = forwardRef;

      std::swap(e.startVert, e.endVert);
      e.pairedHalfedge = forwardEdge;
      halfedgeR[backwardEdge] = e;
      halfedgeRef[backwardEdge] = backwardRef;
    });
  }
}

void AppendNewEdges(Manifold::Impl& outR, Vec<Halfedge>& halfedgeR,
                    Vec<int>& facePtrR, Vec<NewEdgeVert>& edgesNew,
                    Vec<TriRef>& halfedgeRef, const Vec<int>& facePQ2R,
                    const int numFaceP, ExecutionContext::Impl* ctx) {
  ZoneScoped;
  // Pair up each edge's verts and distribute to faces based on (faceP, faceQ).
  Vec<vec3>& vertPosR = outR.vertPos_;
  std::vector<EdgePos> edgePos;

  // Per-iter cancel check; the caller's post-call IsCancelled discards the
  // partial outR.
  size_t idx = 0;
  while (idx < edgesNew.size()) {
    if (IsCancelled(ctx)) return;
    const int faceP = edgesNew[idx].faceP;
    const int faceQ = edgesNew[idx].faceQ;
    edgePos.clear();
    while (idx < edgesNew.size() && edgesNew[idx].faceP == faceP &&
           edgesNew[idx].faceQ == faceQ) {
      edgePos.push_back(edgesNew[idx].pos);
      ++idx;
    }

    Box bbox;
    for (auto edge : edgePos) {
      bbox.Union(vertPosR[edge.vert]);
    }
    const vec3 size = bbox.Size();
    // Order the points along their longest dimension.
    const int i = (size.x > size.y && size.x > size.z) ? 0
                  : size.y > size.z                    ? 1
                                                       : 2;
    for (auto& edge : edgePos) {
      edge.edgePos = vertPosR[edge.vert][i];
    }

    // add halfedges to result
    const int faceLeft = facePQ2R[faceP];
    const int faceRight = facePQ2R[numFaceP + faceQ];
    const TriRef forwardRef = {0, -1, faceP, -1};
    const TriRef backwardRef = {1, -1, faceQ, -1};
    PairUp(edgePos, [&](Halfedge e) {
      const int forwardEdge = facePtrR[faceLeft]++;
      const int backwardEdge = facePtrR[faceRight]++;

      e.pairedHalfedge = backwardEdge;
      halfedgeR[forwardEdge] = e;
      halfedgeRef[forwardEdge] = forwardRef;

      std::swap(e.startVert, e.endVert);
      e.pairedHalfedge = forwardEdge;
      halfedgeR[backwardEdge] = e;
      halfedgeRef[backwardEdge] = backwardRef;
    });
  }
}

/// THE WHOLE-EDGE WRITER, AND ITS PRECONDITION IS TWO-SIDED. `wholeHalfedgeP`
/// must already be false for any edge with a DROPPED face on EITHER side. The
/// loop below bumps `facePtr[faceP2R[idx / 3]]` AND `facePtr[faceP2R[Pair(idx)
/// / 3]]` off a single `i03[startVert]` and writes both, and `facePQ2R` is an
/// inclusive scan over KEPT faces, so a dropped face's entry is the index of
/// the NEXT KEPT face. One dead face is therefore enough to spoil the write -
/// the copy meant for it lands in a live neighbour's range and over-fills it.
///
/// WHO ESTABLISHES IT, at all three call sites, because two of them do it
/// without a line of code and that is why it is written here rather than only
/// at the one that does.
///   * `AssembleRetainedSurface` clears `wholeHalfedge[he]` for every edge with
///     a zero-slot face on either side, keyed on `SizeOutput`'s own
///     `sourceFaceKept`. That key and the `facePQ2R` aliasing scan read THE
///     SAME array with THE SAME `> 0` predicate, four lines apart, after every
///     producer has spoken - so a face that aliases is a face whose edges are
///     suppressed BY CONSTRUCTION, not by two derivations agreeing.
///   * `Boolean3::Result` passes an all-true array for both operands and needs
///     no such loop. There a face is dropped only at `sidesPerFacePQ == 0`,
///     which sums `CountVerts`' `|i03|` over the face's three corners and
///     `CountNewVerts`' crossings, so a dropped face has EVERY corner at
///     `i03 == 0` and every one of its edges returns at the `inclusion == 0`
///     line below before a counter is touched.
/// The one-operand path needs the explicit loop precisely because `SizeOutput`
/// zeroes a FUSED face whose corners are perfectly well included, clamps
/// another to zero through its `std::max(0, ...)`, and can take back every
/// corner visit of a face buried at all of its included corners
/// (`CornerVisitExtraHalfSlots`) - drops the early return cannot see.
///
/// MEASURED, NOT ASSUMED (`cru-claude-onesided`, DEBUG+ASSERT). Forcing one
/// face of `reflex.mirror.74` to zero slots after every producer has spoken -
/// a one-sided drop owing nothing to any coplanar decision - reds
/// `kFaceBagFillsExactly` on each of that pose's 25 droppable faces and writes
/// nothing out of range. Weakening the suppression to `&&`, the connective this
/// tree carried from 2026-08-18 to 2026-08-19, throws `Vec out of range` out of
/// this loop on the same pose and the same drop. So the guard is load bearing
/// and the hazard is this loop's, which is why the precondition is stated here.
///
/// AND WHAT THAT THROW MEANS WHEN YOU SEE IT: the TOTAL written exceeded the
/// TOTAL allocated, not "this face overflowed". `AppendWholeEdges` is the LAST
/// of the three appenders, so a global over-subscription from any cause
/// surfaces here. A per-face shortfall on its own does NOT reach it - the
/// exclusive scan simply displaces every later face's window and one slot is
/// written twice - and only `kFaceBagFillsExactly` sees that.
// HOW MANY COPIES OF AN UNCUT SOURCE EDGE THE WHOLE-EDGE WRITER EMITS, from
// `start`, its smaller-index endpoint, to `end`. ONE SPELLING for the writer
// (`DuplicateHalfedges`) and for the check that guards it (step 6's
// `kWholeEdgeInclusion`), so the two cannot read different counts.
//
// TODAY'S ANSWER IS `|i03[start]|`, and it stands everywhere but one place:
// where EXACTLY ONE endpoint is a vertex at which two of the mesh's own sheets
// cross (`VerticesWhereSheetsCross`, empty for the two-operand boolean). That
// vertex's inclusion is a fact about its slab of the star, not about the edge,
// and the step between them is at the vertex, where no record exists. With
// no crossing in between, the edge's inclusion is the OTHER end's. MEASURED at
// the 34-triangle witness: the column's corner edge from the shared vertex
// (`i03 = 1`) to the other column's top corner (`i03 = 0`, buried under the
// move) carried one copy with nowhere to attach at the far end; it now
// carries none, and the half-slot it frees at the shared vertex is spent by
// the intersection segment that ends there (`ChargeSharedVertexSegmentEnds`).
//
// THIS IS NOT `min`, which was refused at `kWholeEdgeCopiesHaveBothEnds` for
// absorbing a disagreement. Where the well-posed end is INCLUDED and the
// shared vertex is not, the count is that end's and the assertion still
// raises: the edge would need an output vertex the shared vertex does not
// have, which is a construction, not a count.
//
// WHERE BOTH ENDS ARE SUCH VERTICES neither end's inclusion is the edge's, and
// the edge's own label answers (`edgeKept`, per halfedge, empty when no vertex
// has edges with different labels). MEASURED at `bridge.boxes`, edge v8-v14.
int WholeEdgeCopies(VecView<const int> i03, VecView<const char> sheetsCross,
                    VecView<const char> edgeKept, int h, int start, int end) {
  if (!sheetsCross.empty() && !edgeKept.empty() && sheetsCross[start] &&
      sheetsCross[end])
    return edgeKept[h];
  if (!sheetsCross.empty() && sheetsCross[start] != sheetsCross[end])
    return i03[sheetsCross[start] ? end : start];
  return i03[start];
}

// HOW MANY ENDS THE TWO SOURCE-EDGE WRITERS PUT AT ONE ENDPOINT `c` OF ONE
// SOURCE EDGE (`other` is its far end). THE ONE STATEMENT OF THEIR EMISSION
// RULE OUTSIDE THE WRITERS: the slot budget (`CornerVisitHalfSlots`, both the
// allocator's and step 6's) and the fan grouping at a vertex where sheets
// cross (`CornerRecordsPerFan`) read it here and nowhere else.
//   * A CUT edge is written by `AppendPartialEdges`, `|i03[c]|` copies of the
//     endpoint where a retained piece reaches it (`EndpointCopiesWritten`).
//     Whether it does is the caller's reading of the cut's sense, `cut`, taken
//     from the writer's own placed list in the assembly and from the parity
//     law's same reading in step 6 (`edgeEndpointTerm`).
//   * An UNCUT edge is written by `DuplicateHalfedges`, `WholeEdgeCopies`
//     copies, each spending one end at each endpoint, when the whole-edge
//     writer is handed it at all: `wholeWritable`, both faces kept.
// A WRITER CHANGE THIS DOES NOT FOLLOW MAKES THE BUDGET WRONG BY THAT CHANGE:
// counting one end too few under-funds the face, which then OVER-fills into
// the next face's range, silent in release; `kFaceBagFillsExactly` in
// DEBUG+ASSERT is the detector.
enum class CutEnd : char { kUncut, kWritten, kNotWritten };
int EdgeEndsWrittenAt(VecView<const int> i03, VecView<const char> sheetsCross,
                      VecView<const char> edgeKept, int h, int c, int other,
                      CutEnd cut, bool wholeWritable) {
  if (cut != CutEnd::kUncut)
    return cut == CutEnd::kWritten ? std::abs(i03[c]) : 0;
  if (!wholeWritable) return 0;
  return std::abs(WholeEdgeCopies(i03, sheetsCross, edgeKept, h,
                                  std::min(c, other), std::max(c, other)));
}

// THE HALF-SLOTS ONE FACE CORNER NEEDS BEYOND THE CORNER TERM. A face visits
// a corner `c` once per two halfedges of its bag ending there. With `r` ends
// of its own two source edges written at `c` (`EdgeEndsWrittenAt`, summed over
// the two) and `k` shared-vertex segment ends written at `c` on pairs
// containing the face, that is `(r + k) / 2` visits, and `CountVerts` has
// already paid `|i03[c]|` of them (`inclusion`). So the corner adds
// `2 * ((r + k) / 2 - inclusion)` half-slots, which is NEGATIVE where `r = 0`
// and `k = 0` at an included corner: the face is buried at its own corner
// while other faces there are kept, so it never reaches it
// (`PreCleanupAudit.ATubeIntoTwoOverlappingBoxesMeetsTheBarBeforeTheCleanup`).
// ONE-OPERAND `i03` IS 0 OR 1, so `r <= 2`, and for `r >= 1` this is today's
// `floor(k / 2)` further visits exactly; it differs only at `r = 0`, by one.
// At an excluded corner `inclusion = 0` and no writer puts anything, so it is
// `k`, the visits the segment ends make.
//
// AN ODD `r + k` KEEPS THE OLD FUNDING, ONE VISIT PLUS `floor(k / 2)`. An odd
// number of halfedges ending at a corner is an open bag whatever is funded,
// and funding it at least the old way keeps that bag reaching
// `FaceBagsCloseIntoCycles`, which reports it in both builds, rather than
// turning it into an over-fill into the next face's range, which is silent in
// release.
int CornerVisitExtraHalfSlots(int r, int k, int inclusion) {
  if ((r + k) % 2 != 0) return 2 * (k / 2);
  return 2 * ((r + k) / 2 - inclusion);
}

// PER FACE, THE HALF-SLOTS ITS CORNERS NEED BEYOND THE CORNER TERM, summed
// over its three corners (`CornerVisitExtraHalfSlots`). `endsAt(h)` is the
// number of ends written at `Start(h)` for the source edge of `h`
// (`EdgeEndsWrittenAt` with the caller's reading of the cut). `ends` are the
// shared-vertex segment ends to be written, keyed by each face's own corner -
// `vert` for the first face, `other` for the second - because a face can be
// first in one pair and second in another, and two names of one position
// would split its `k`. A face the fuse drops gets nothing: `SizeOutput` zeroes
// it. Empty when no face needs anything, which is every two-operand-shaped
// input and the pass-through.
template <typename EndsAt>
Vec<int> CornerVisitHalfSlots(const Manifold::Impl& in, VecView<const int> i03,
                              const std::vector<SharedVertexSegmentEnd>& ends,
                              const CoplanarFusion& fusion, EndsAt endsAt) {
  std::map<std::pair<int, int>, int> endsAtCorner;
  for (const SharedVertexSegmentEnd& end : ends) {
    ++endsAtCorner[{end.faces.first, end.vert}];
    ++endsAtCorner[{end.faces.second, end.other}];
  }
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  for (const auto& entry : endsAtCorner) {
    const int face = entry.first.first;
    const int vert = entry.first.second;
    DEBUG_ASSERT(
        in.halfedge_.Start(3 * face) == vert ||
            in.halfedge_.Start(3 * face + 1) == vert ||
            in.halfedge_.Start(3 * face + 2) == vert,
        logicErr,
        "a shared-vertex segment end is keyed by a corner of its face");
  }
#endif
  Vec<int> extra(in.NumTri(), 0);
  bool any = false;
  for (size_t f = 0; f < in.NumTri(); ++f) {
    const int face = static_cast<int>(f);
    if (fusion.FragDropped(face)) continue;
    for (const int j : {0, 1, 2}) {
      const int out = 3 * face + j;
      const int c = in.halfedge_.Start(out);
      const auto it = endsAtCorner.find({face, c});
      const int k = it == endsAtCorner.end() ? 0 : it->second;
      if (i03[c] == 0 && k == 0) continue;
      const int into = in.halfedge_.Pair(3 * face + (j + 2) % 3);
      const int r = endsAt(out) + endsAt(into);
      const int half = CornerVisitExtraHalfSlots(r, k, std::abs(i03[c]));
      extra[f] += half;
      any |= half != 0;
    }
  }
  return any ? extra : Vec<int>();
}

struct DuplicateHalfedges {
  VecView<Halfedge> halfedgesR;
  VecView<TriRef> halfedgeRef;
  VecView<int> facePtr;
  VecView<const char> wholeHalfedgeP;
  const Halfedges& halfedgesP;
  VecView<const int> i03;
  VecView<const int> vP2R;
  VecView<const int> faceP2R;
  const bool forward;
  // Empty for the two-operand boolean; see `WholeEdgeCopies`.
  VecView<const char> sheetsCross;
  VecView<const char> edgeKept;
  // Per source halfedge, the output record of its face's corner at its start
  // (`CornerRecordsPerFan`). Empty when no source vertex has two fans, and
  // then `vP2R` names every corner.
  VecView<const int> cornerRecord;

  void operator()(const int idx) {
    if (!wholeHalfedgeP[idx]) return;

    int startVert = halfedgesP.Start(idx);
    int endVert = halfedgesP.Start(NextHalfedge(idx));
    if (startVert >= endVert) return;
    const int inclusion =
        WholeEdgeCopies(i03, sheetsCross, edgeKept, idx, startVert, endVert);
    if (inclusion == 0) return;
    // THE COPY COUNT READS ONE ENDPOINT AND THE LOOP NEEDS BOTH, SO SAY SO.
    // `startVert >= endVert` returns above, so this body runs on exactly one of
    // the edge's two orientations and takes its count from whichever endpoint
    // the vertex numbering made smaller - or, where one end is a vertex at
    // which two sheets cross, from the other end (`WholeEdgeCopies`). **Copy
    // `i` joins copy `i` of `start` to copy `i` of `end`**, so a copy index
    // past EITHER end's inclusion has no vertex copy to attach to there.
    //
    // `cru-claude-creaseend2` found this while dissecting
    // `retess.reflex.mirror.65.s2` (576 faces / 36 raw crossings /
    // `ReflexPoses` mirror arm `d=(1,1.5,0)`, `s=2`), whose
    // `kWholeEdgeInclusion` raise reads source edge 83 from `(2,1.5,1.5)`
    // `i03=1` to `(2,1.5,2)` `i03=0`, and offered
    // `min(|i03[start]|, |i03[end]|)` as a symmetric repair.
    //
    // *** THAT REPAIR IS DEAD ON THE COMMITTED CORPUS AND THIS IS AN ASSERT
    // INSTEAD. *** Measured by the orchestrator with an instrumented build over
    // ALL 2,695 ledger poses: the `min` differs from `|i03[start]|` **zero
    // times**. It was free because nothing reaches it, not because it fixes
    // something quietly - see the memory
    // `in-a-debug-assert-build-an-assertion-is-a-consumer`.
    // The owner's standing rule covers exactly this case - *"if you truly think
    // they can't happen, they're called ASSERTS - make them so"* - so the
    // condition is stated where a future input can raise it rather than being
    // silently absorbed by a `min` that would hide the disagreement.
    //
    // The raise at `retess.reflex.mirror.65.s2` is NOT this: that pose's two
    // faults are the per-vertex winding label at the crease corner and the
    // numbering-dependent consumer, both still open.
    DEBUG_ASSERT(std::abs(inclusion) <= std::abs(i03[startVert]) &&
                     std::abs(inclusion) <= std::abs(i03[endVert]),
                 topologyErr,
                 "kWholeEdgeCopiesHaveBothEnds: a whole source edge is "
                 "copied WholeEdgeCopies times, and copy i joins copy i of one "
                 "end to copy i of the other, so both ends must have at least "
                 "as many copies to attach to");
    // The edge's two faces are in one fan at each end, so this face's two
    // corners name the records both faces use.
    if (cornerRecord.empty()) {
      startVert = vP2R[startVert];
      endVert = vP2R[endVert];
    } else {
      startVert = cornerRecord[2 * idx];
      endVert = cornerRecord[2 * idx + 1];
    }
    if (inclusion < 0) {  // reverse
      std::swap(startVert, endVert);
    }
    const int propVert = halfedgesP.Prop(idx);
    const int pair = halfedgesP.Pair(idx);
    const int pairPropVert = halfedgesP.Prop(pair);
    const int faceLeftP = idx / 3;
    const int newFace = faceP2R[faceLeftP];
    const int faceRightP = pair / 3;
    const int faceRight = faceP2R[faceRightP];
    // Negative inclusion means the halfedges are reversed, which means our
    // reference is now to the endVert instead of the startVert, which is one
    // position advanced CCW.
    const TriRef forwardRef = {forward ? 0 : 1, -1, faceLeftP, -1};
    const TriRef backwardRef = {forward ? 0 : 1, -1, faceRightP, -1};

    for (int i = 0; i < std::abs(inclusion); ++i) {
      int forwardEdge = AtomicAdd(facePtr[newFace], 1);
      int backwardEdge = AtomicAdd(facePtr[faceRight], 1);

      halfedgesR[forwardEdge] = {startVert, endVert, backwardEdge, propVert};
      halfedgesR[backwardEdge] = {endVert, startVert, forwardEdge,
                                  pairPropVert};
      halfedgeRef[forwardEdge] = forwardRef;
      halfedgeRef[backwardEdge] = backwardRef;

      ++startVert;
      ++endVert;
    }
  }
};

void AppendWholeEdges(Manifold::Impl& outR, Vec<int>& facePtrR,
                      Vec<Halfedge>& halfedgesR, Vec<TriRef>& halfedgeRef,
                      const Manifold::Impl& inP, const Vec<char> wholeHalfedgeP,
                      const Vec<int>& i03, const Vec<int>& vP2R,
                      VecView<const int> faceP2R, bool forward,
                      ExecutionContext::Impl* ctx,
                      const Vec<char>* sheetsCross = nullptr,
                      const Vec<char>* edgeKept = nullptr,
                      const Vec<int>* cornerRecord = nullptr) {
  ZoneScoped;
  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  for_each_n(
      autoPolicy(inP.halfedge_.size()), countAt(0), inP.halfedge_.size(), ctx,
      DuplicateHalfedges{
          halfedgesR, halfedgeRef, facePtrR, wholeHalfedgeP, inP.halfedge_, i03,
          vP2R, faceP2R, forward,
          sheetsCross != nullptr ? sheetsCross->cview() : VecView<const char>(),
          edgeKept != nullptr ? edgeKept->cview() : VecView<const char>(),
          cornerRecord != nullptr ? cornerRecord->cview()
                                  : VecView<const int>()});
}

void UpdateReference(Manifold::Impl& outR, const Manifold::Impl& inP,
                     const Manifold::Impl& inQ, bool invertQ,
                     ExecutionContext::Impl* ctx) {
  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  const int offsetQ = Manifold::Impl::meshIDCounter_;
  // Both inputs may use meshID 0 with different relations (e.g. only one has
  // normals); Q's must then get its own ID so it isn't overwritten by P's.
  const auto& relP = inP.meshRelation_.meshIDtransform;
  const auto& relQ = inQ.meshRelation_.meshIDtransform;
  const auto p0 = relP.find(0);
  const auto q0 = relQ.find(0);
  const bool splitQ0 = p0 != relP.end() && q0 != relQ.end() &&
                       p0->second.hasNormals != q0->second.hasNormals;
  for_each_n(autoPolicy(outR.NumTri(), 1e5), outR.meshRelation_.triRef.begin(),
             outR.NumTri(), ctx,
             [&inP, &inQ, offsetQ, splitQ0](TriRef& triRef) {
               const int tri = triRef.faceID;
               const bool PQ = triRef.meshID == 0;
               triRef = PQ ? inP.meshRelation_.triRef[tri]
                           : inQ.meshRelation_.triRef[tri];
               if (!PQ && (triRef.meshID != 0 || splitQ0))
                 triRef.meshID += offsetQ;
             });
  if (IsCancelled(ctx)) return;

  for (const auto& pair : inP.meshRelation_.meshIDtransform) {
    outR.meshRelation_.meshIDtransform[pair.first] = pair.second;
  }
  for (const auto& pair : inQ.meshRelation_.meshIDtransform) {
    if (pair.first != 0 || splitQ0) {
      outR.meshRelation_.meshIDtransform[pair.first + offsetQ] = pair.second;
      outR.meshRelation_.meshIDtransform[pair.first + offsetQ].backSide ^=
          invertQ;
    }
  }
}

struct Barycentric {
  VecView<vec3> uvw;
  VecView<const TriRef> ref;
  VecView<const vec3> vertPosP;
  VecView<const vec3> vertPosQ;
  VecView<const vec3> vertPosR;
  const Halfedges& halfedgeP;
  const Halfedges& halfedgeQ;
  const Halfedges& halfedgeR;
  const double epsilon;

  void operator()(const int tri) {
    const TriRef refPQ = ref[tri];
    if (halfedgeR.Start(3 * tri) < 0) return;

    const int triPQ = refPQ.faceID;
    const bool PQ = refPQ.meshID == 0;
    const auto& vertPos = PQ ? vertPosP : vertPosQ;
    const auto& halfedge = PQ ? halfedgeP : halfedgeQ;

    mat3 triPos;
    for (const int j : {0, 1, 2})
      triPos[j] = vertPos[halfedge.Start(3 * triPQ + j)];

    for (const int i : {0, 1, 2}) {
      const int vert = halfedgeR.Start(3 * tri + i);
      uvw[3 * tri + i] = GetBarycentric(vertPosR[vert], triPos, epsilon);
    }
  }
};

void CreateProperties(Manifold::Impl& outR, const Manifold::Impl& inP,
                      const Manifold::Impl& inQ, bool invertQ,
                      ExecutionContext::Impl* ctx) {
  ZoneScoped;
  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  const int numPropP = inP.NumProp();
  const int numPropQ = inQ.NumProp();
  const int numProp = std::max(numPropP, numPropQ);
  outR.numProp_ = numProp;
  if (numProp == 0) return;

  const int numTri = outR.NumTri();
  Vec<vec3> bary(outR.halfedge_.size());
  for_each_n(autoPolicy(numTri, 1e4), countAt(0), numTri, ctx,
             Barycentric{bary, outR.meshRelation_.triRef, inP.vertPos_,
                         inQ.vertPos_, outR.vertPos_, inP.halfedge_,
                         inQ.halfedge_, outR.halfedge_, outR.epsilon_});
  if (IsCancelled(ctx)) return;

  using Entry = std::pair<ivec3, int>;
  int idMissProp = outR.NumVert();
  std::vector<std::vector<Entry>> propIdx(outR.NumVert() + 1);
  std::vector<int> propMissIdx[2];
  propMissIdx[0].resize(inQ.NumPropVert(), -1);
  propMissIdx[1].resize(inP.NumPropVert(), -1);

  outR.properties_.reserve(outR.NumVert() * numProp);
  int idx = 0;

  for (int tri = 0; tri < numTri; ++tri) {
    if (IsCancelled(ctx)) return;
    // Skip collapsed triangles
    if (outR.halfedge_.Start(3 * tri) < 0) continue;

    const TriRef ref = outR.meshRelation_.triRef[tri];
    const bool PQ = ref.meshID == 0;
    const int oldNumProp = PQ ? numPropP : numPropQ;
    const auto& properties = PQ ? inP.properties_ : inQ.properties_;
    const auto& halfedge = PQ ? inP.halfedge_ : inQ.halfedge_;

    // For Subtract, Q's triangles are flipped in the result, so Q's
    // world-frame vertex normals (slot 0..2 when hasNormals) need a sign
    // flip to point outward from the result's solid (into the cavity).
    // Check is per-source-triangle, not whole input - inQ may be a mixed
    // Boolean result.
    const bool negateNormals =
        !PQ && invertQ && oldNumProp >= 3 &&
        Manifold::Impl::TriHasNormals(inQ.meshRelation_, ref.faceID);

    for (const int i : {0, 1, 2}) {
      const int vert = outR.halfedge_.Start(3 * tri + i);
      const vec3& uvw = bary[3 * tri + i];

      ivec4 key(PQ, idMissProp, -1, -1);
      if (oldNumProp > 0) {
        int edge = -2;
        for (const int j : {0, 1, 2}) {
          if (uvw[j] == 1) {
            // On a retained vert, the propVert must also match
            key[2] = halfedge.Prop(3 * ref.faceID + j);
            edge = -1;
            break;
          }
          if (uvw[j] == 0) edge = j;
        }
        if (edge >= 0) {
          // On an edge, both propVerts must match
          const int p0 = halfedge.Prop(3 * ref.faceID + Next3(edge));
          const int p1 = halfedge.Prop(3 * ref.faceID + Prev3(edge));
          key[1] = vert;
          key[2] = std::min(p0, p1);
          key[3] = std::max(p0, p1);
        } else if (edge == -2) {
          key[1] = vert;
        }
      }

      if (key.y == idMissProp && key.z >= 0) {
        // only key.x/key.z matters
        auto& entry = propMissIdx[key.x][key.z];
        if (entry >= 0) {
          outR.halfedge_.SetProp(3 * tri + i, entry);
          continue;
        }
        entry = idx;
      } else {
        auto& bin = propIdx[key.y];
        bool bFound = false;
        for (const auto& b : bin) {
          if (b.first == ivec3(key.x, key.z, key.w)) {
            bFound = true;
            outR.halfedge_.SetProp(3 * tri + i, b.second);
            break;
          }
        }
        if (bFound) continue;
        bin.push_back(std::make_pair(ivec3(key.x, key.z, key.w), idx));
      }

      outR.halfedge_.SetProp(3 * tri + i, idx++);
      for (int p = 0; p < numProp; ++p) {
        if (p < oldNumProp) {
          vec3 oldProps;
          for (const int j : {0, 1, 2})
            oldProps[j] =
                properties[oldNumProp * halfedge.Prop(3 * ref.faceID + j) + p];
          double val = la::dot(uvw, oldProps);
          if (negateNormals && p < 3) val = -val;
          outR.properties_.push_back(val);
        } else {
          outR.properties_.push_back(0);
        }
      }
    }
  }
}

// THE DECLARED INPUT DOMAIN. Every input vertex coordinate must satisfy
// `|x| <= 2^100`. NaN and infinity fail the same comparison, so this one
// predicate is the whole entry gate - the negation is `!(|x| <= K)`, which is
// true for NaN, rather than a separate finiteness pass.
//
// It is `all(lequal(...))` and NOT `maxelem(abs(v)) <= K`, which was written
// first and is WRONG on NaN. `maxelem` folds `detail::max`, `a > b ? a : b`
// (linalg.h:1272), and that fold does not propagate a NaN: on `{0, NaN, 0}`
// the first step yields NaN and the second discards it, so the whole vector
// reports 0 and a NaN mesh is ADMITTED. `RejectsNonFiniteAtTheSameGate` caught
// it, on the NaN arm only - both infinity arms passed either way.
//
// It is a deliberate contract narrowing, not a limitation we would rather not
// have: a 2^600 cube is valid geometry this operator declines, because the
// surrounding library already mangles it. `Impl::Transform` scales `epsilon_`
// by a SQUARED spectral norm, which overflows around 2^515; `MaxEpsilon` then
// returns its -1 sentinel and the boolean runs with it and silently emits a
// wrong solid. Certifying our own arithmetic past that point would protect
// inputs nothing else in the library protects.
constexpr double kMaxInputCoordinate = 0x1p100;

bool InDeclaredInputDomain(const Manifold::Impl& in) {
  return all_of(in.vertPos_.begin(), in.vertPos_.end(), [](const vec3& v) {
    return la::all(la::lequal(la::abs(v), vec3(kMaxInputCoordinate)));
  });
}

// ---------------------------------------------------------------------------
// THE COINCIDENT-SHEET DETECTOR.
//
// WHAT IT IS FOR. `LabelSides` (boolean3.cpp) decides that a sheet passing
// exactly through a query point encloses NEITHER side of it, so it contributes
// nothing. That convention is RIGHT where two sheets merely touch and WRONG
// where a second sheet lies ON this one: a coincident sheet does enclose one
// side, and the label reads one layer short for every vertex under it. Nothing
// else in this driver looks at coincidence, so without this check that
// short-reading label is published as a resolved solid.
//
// MEASURED, at `7d2cc93f`, on two exactly coincident cubes: the label reads
// `wMinus` 2 at the eight bottom vertices and 1 at the eight top ones - the
// top ones are exactly where the other cube's coincident faces are suppressed
// by the convention above. That MIXTURE is what today's decline comes from: it
// makes `i03` differ across a whole edge and the whole-edge invariant trips.
// The decline is therefore an ARTIFACT of a labelling defect, not a detection
// - and a labelling fix removes it. With the label made consistent the driver
// resolves and publishes volume 16 for a solid whose volume is 8 (measured by
// stub, see the lane notebook).
//
// WHAT IT DECIDES, AND WITH WHAT EVIDENCE. Two DISTINCT faces occupy the same
// three points, BIT-IDENTICALLY, with the SAME orientation. Exact equality of
// source coordinates is a structural fact about the input and is the same
// evidence `DistinctSourcePairs` and `LabelSides`' second sheet arm already
// admit in `boolean3.cpp`. No arithmetic, no
// tolerance, no constructed point.
//
// WHY ORIENTATION IS IN THE TEST, AND THE REASON WRITTEN HERE WAS FALSE.
// The text said opposite orientation "is the case the existing convention gets
// RIGHT ... a detector that ignored it would decline inputs this operator
// resolves correctly", because the point just inside either wall face is
// outside the other solid. THE FIRST CLAUSE IS TRUE AND THE CONCLUSION DOES NOT
// FOLLOW, measured 2026-08-09 on `cop.flip.out.{z,x,y,zm}` - two boxes glued
// face to face. The per-vertex label IS right there (`wPlus 0 / wMinus 1` at
// every vertex, `i03 = 1`), and the operator is still wrong: it emits BOTH wall
// faces, publishes two components against a truth of one, and reports
// `resolved == true`. Face retention is a function of corner inclusion and
// crossings, and an anti-parallel coincident sheet produces NEITHER a zero
// label NOR a crossing, so a right label buys nothing.
//
// WHAT THE GENERAL CONDITION ACTUALLY IS - this test is a special case of it.
// Two faces are a DOUBLED SHEET when they lie in the same UNORIENTED plane and
// their interiors overlap in positive area. Facing is not part of that
// question; it is part of the answer, and so is the count of survivors:
//
//   * the winding jump across a doubled region is the SIGNED SUM of every face
//     of that plane covering it, so it takes THREE OR MORE faces at once to
//     know it (`cop.four.stack` puts four in one plane, two up and two down);
//   * a fragment is on the boundary of `{w >= 1}` when
//     `(w_below >= 1) != (w_above >= 1)`, which needs an ABSOLUTE winding on
//     one side and not just the jump;
//   * and re-sewing after a drop needs a decision about which equal-position
//     source vertices are ONE output point. THAT THIRD ONE IS A SCOPE
//     BOUNDARY AND NOT AN IMPOSSIBILITY PROOF, said precisely because the
//     other two are proofs: the pairwise layer owns no output vertex, no
//     subdivision and no cross-record identity, so the decision is not its to
//     make. `cop.point` (two blocks corner to corner) is the falsifier for the
//     obvious rule - ALWAYS merge equal positions - and it does not by itself
//     refute every possible pair-conditioned merge rule.
//
// So the doubled-sheet QUESTION is pairwise and its RESOLUTION is not.
// Resolution is the coplanar adjudication, SILHOUETTE-TIE-DESIGN.md 6.1, and
// it is multiway.
//
// AND "PAIRWISE" DOES NOT MEAN "EXACTLY DECIDABLE IN BINARY64". The question
// is structural and exact - the same unoriented plane, an overlap of positive
// area, over the input's own coordinates - and the code that ANSWERS the
// general form of it (`HasCoplanarOverlap`, a test oracle in
// `test/b3_remove_overlaps3_test.cpp`) evaluates it with a binary64 cross
// product and binary64 signs, which is wrong in BOTH directions on valid
// inputs. The witnesses are quoted at that function. THIS one - two faces on
// the same three positions, compared bit for bit - IS exact, because it does
// no arithmetic at all, and that is why it is the arm on the shipped path.
//
// AND A WIDER GATE HERE IS NOT THE REPAIR, MEASURED: `reflex.notch.69`, `.89`,
// `.94` and `reflex.ell.97` carry an anti-parallel coplanar overlap in their
// INPUT and are resolved correctly today, emitted surfaces clean. Declining on
// the pairwise fact would convert four right answers into refusals.
// `AnAntiParallelInputRegionDoesNotDeclineACorrectAnswer` pins them.
//
// WHAT IT DOES NOT SEE, stated because it is a real limit and not a rounding
// question: sheets that overlap in a coplanar REGION without sharing all three
// corner positions (one face lying inside a larger coplanar face), sheets that
// share all three positions with OPPOSING normals, and sheets a few ulps apart.
// All three are the coplanar adjudication's, named in SILHOUETTE-TIE-DESIGN.md
// sections 6.1 and 6.2. A degenerate face - two corners at one position - has
// no orientation to compare and is skipped.
//
// Enforcement tier: TYPE SYSTEM is not available for a geometric fact, so this
// is a real branch on the shipped path, pinned by tests.

// Lexicographic order on a position BY VALUE, which makes `-0.0` and `0.0` one
// point - the same equality the sheet arm above uses. A strict weak ordering:
// the input domain excludes NaN at entry.
bool PositionLess(const vec3& a, const vec3& b) {
  if (a.x != b.x) return a.x < b.x;
  if (a.y != b.y) return a.y < b.y;
  return a.z < b.z;
}

// Which of a face's three corners starts its CANONICAL cycle - the one whose
// position is smallest. Rotating a cycle does not change it, so two faces get
// the same canonical corner sequence exactly when they occupy the same three
// points in the same rotational order, which is the same orientation. Returns
// -1 for a face with a repeated position.
int CanonicalFirstCorner(const Manifold::Impl& in, size_t tri) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
  if (p0 == p1 || p1 == p2 || p2 == p0) return -1;
  if (PositionLess(p1, p0)) return PositionLess(p2, p1) ? 2 : 1;
  return PositionLess(p2, p0) ? 2 : 0;
}

// THE EXACT-COINCIDENCE PARTITION OF THE FACES. This is the whole of what the
// deleted `HasCoincidentSheet` computed - it built exactly this partition and
// then threw it away down to one bit, "does any group have two members", which
// was all step (3.5) needed to decline on.
//
// A GROUP is a maximal set of faces occupying the SAME THREE POSITIONS IN THE
// SAME CYCLIC ORDER - so same plane, same points, same facing. It is an exact
// structural fact about the input: `PositionLess` and `!=` on stored binary64
// coordinates, NO ARITHMETIC, no epsilon, no band, no snapping, and no test
// for a coordinate being integral or dyadic. `multiplicity` is the group's
// size and `representative` its lowest-indexed member.
//
// WITHIN ONE PART ONLY. Two faces at one position in two DIFFERENT parts are
// two sheets that the per-part move (`Moved::Self`) separates, and
// `SheetSortKey` orders them by the move's part rank - so they are not a group.
// Two coincident faces of ONE part share the part's scale and shift, so the
// move separates them only where their vertices' own displacements differ,
// and nothing here proves they do; its vertex order is a function of
// position, so it separates them nowhere. The partition names them either way.
// Owner ruling
// (`cru-claude-manyparts`): grouping kept within one part, dropped between
// parts.
//
// WHY THE LOWEST INDEX. Two exactly coincident same-facing faces of one part
// are equal in every geometric argument a predicate could take, so no function
// of their positions can separate them. What is left is a numbering, and a
// numbering is ADMISSIBLE because whichever member survives, the surviving
// point set is identical, so only the triangulation can differ and 8.858045
// admits that.
struct CoincidentSheets {
  std::vector<int> multiplicity;
  std::vector<int> representative;
  bool any = false;
};

// WHAT A GROUP IS. `kSameSheet` is the partition described above: the same
// three positions in the same cyclic order, within one part. `kSamePositions`
// drops both conditions - the same three positions in ANY order, in ANY part -
// and has exactly one consumer, `LabelSides`' set-aside step, which asks
// whether a face's sample lies on another face (see `samePositionRep` there).
// `kSamePositionsOnePart` drops only the order condition - the same three
// positions in any order, within one part - and has exactly one consumer,
// `FuseExactOpposedSheets`, which fuses a group whose members face both ways
// equally often. One implementation, three questions: the sort and the run
// scan are shared and only the corner order and the part condition differ.
enum class FaceGrouping { kSameSheet, kSamePositions, kSamePositionsOnePart };

CoincidentSheets CoincidentSheetGroups(
    const Manifold::Impl& in, const SelfParts& parts,
    FaceGrouping grouping = FaceGrouping::kSameSheet) {
  ZoneScoped;
  const size_t numTri = in.NumTri();
  CoincidentSheets out;
  out.multiplicity.assign(numTri, 1);
  out.representative.resize(numTri);
  for (size_t t = 0; t < numTri; ++t)
    out.representative[t] = static_cast<int>(t);
  if (numTri < 2) return out;
  const bool byPositions = grouping != FaceGrouping::kSameSheet;
  const bool anyPart = grouping == FaceGrouping::kSamePositions;
  // Each face's three corner slots in the order the key reads them: the
  // canonical cycle for `kSameSheet`, position order for the other two.
  std::vector<std::array<unsigned char, 3>> slot(numTri);
  std::vector<int> order;
  order.reserve(numTri);
  for (size_t t = 0; t < numTri; ++t) {
    const int first = CanonicalFirstCorner(in, t);
    if (first < 0) continue;
    for (const int i : {0, 1, 2})
      slot[t][i] = static_cast<unsigned char>((first + i) % 3);
    if (byPositions) {
      // A sort of three: the canonical cycle starts at the smallest corner,
      // so only the last two can be out of order.
      if (PositionLess(in.vertPos_[in.halfedge_.Start(3 * t + slot[t][2])],
                       in.vertPos_[in.halfedge_.Start(3 * t + slot[t][1])]))
        std::swap(slot[t][1], slot[t][2]);
    }
    order.push_back(static_cast<int>(t));
  }
  const auto corner = [&](int t, int i) -> const vec3& {
    return in.vertPos_[in.halfedge_.Start(3 * t + slot[t][i])];
  };
  // An index sort, so the peak cost is one int and three bytes per face rather
  // than one 72-byte key per face - this runs on every call and the scale
  // target is 100k-1M faces.
  const auto partOf = [&](int t) {
    return anyPart ? 0 : parts.rank[in.halfedge_.Start(3 * t)];
  };
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    if (partOf(a) != partOf(b)) return partOf(a) < partOf(b);
    for (const int i : {0, 1, 2}) {
      const vec3& pa = corner(a, i);
      const vec3& pb = corner(b, i);
      if (pa != pb) return PositionLess(pa, pb);
    }
    return false;
  });
  // The sort puts a group in one contiguous run, so the runs are read off in
  // one pass. A degenerate face (two corners at one position) is not in
  // `order` at all, and keeps multiplicity 1 - the no-widening answer,
  // unchanged.
  for (size_t i = 0; i < order.size();) {
    size_t j = i + 1;
    while (j < order.size()) {
      bool same = partOf(order[i]) == partOf(order[j]);
      for (const int k : {0, 1, 2})
        if (corner(order[i], k) != corner(order[j], k)) same = false;
      if (!same) break;
      ++j;
    }
    if (j - i > 1) {
      out.any = true;
      int rep = order[i];
      for (size_t k = i; k < j; ++k) rep = std::min(rep, order[k]);
      for (size_t k = i; k < j; ++k) {
        out.multiplicity[order[k]] = static_cast<int>(j - i);
        out.representative[order[k]] = rep;
      }
    }
    i = j;
  }
  return out;
}

// Unnormalized, from the SOURCE corners. It is preferred over `faceNormal_`
// because normalizing rounds AGAIN and throws away the exactness the integer
// corners still had; IT IS NOT ITSELF EXACT. Three binary64 products and three
// binary64 differences, each of which rounds once the corners are large enough
// - at `N = 2^27` the product `(N-1)(N+1) = 2^54-1` is a tie that rounds to
// `2^54`, and this returns `(N-1,-N,0)` for a face whose exact normal is
// `(N-1,-N,1)`. Do not read "from the source corners" as "exact".
//
// AND THE ANSWER DEPENDS ON WHICH CORNER IS `p0` - A MEASURED LIMIT, AND READ
// THE SCOPE PARAGRAPH BELOW BEFORE CONCLUDING IT CANNOT BE FIXED. Every
// plane-height test in this file is
// `dot(SourceNormal(face), v - p0)`, the degree-3 four-point determinant of
// `(p0, p1, p2, v)`, and `p0` is whichever corner the producer stored first.
// ROTATING those three corners is an EVEN permutation, so the true value does
// not move at all - and the binary64 zero verdict does. MEASURED over 200,000
// integer-corner faces with `v` placed EXACTLY in the plane by integer
// combination, so the true height is exactly zero:
//
//   corner magnitude        1e3      1e5       1e7        1e8
//   rotation flips the zero    0    1,196   115,414    118,458
//   `p0` spelling reads
//     NONZERO for a point
//     that IS in the plane     0      380    90,542    103,854
//
// At 1e3 the products fit in 53 bits and the whole thing is exact. Witness at
// 1e5, well inside the declared domain `|coord| <= 2^100`:
//
//   p0 = (-42862, 65577, -95742)   p1 = (-3241, 93279, 79403)
//   p2 = (59280, -85408, 20381)    v  = (524190, -427555, 1069330)
//
// - `v` is `p0 + 4 (p1 - p0) + 4 (p2 - p0)`, exactly in the plane, and the
// three corner rotations read `0x0p+0`, `-0x1p+0`, `0x0p+0`.
//
// WHAT IS ACTUALLY SHOWN, AND WHAT IS NOT. SCOPE MATTERS HERE BECAUSE AN
// OVERSTATED IMPOSSIBILITY STOPS WORK THAT WOULD HAVE SUCCEEDED, and this
// campaign has now had three of them: a binary64 sign claim refuted by a
// six-term expansion, a tie's class-level generalisation refuted by a witness
// with different arguments, and the first draft of THIS paragraph, which said
// the dependence was "not repairable" for binary64 generally.
//
//   * SHOWN, and it is the reason the limit is stated at all: the table above,
//     an order-3 origin dependence of the SHIPPED spelling with the witness
//     below.
//   * SHOWN, for ONE FAMILY OF SPELLINGS: no re-bracketing of a FIXED ROOTED
//     BINARY ARITHMETIC EXPRESSION TREE - the family `LinesCoplanar`'s own
//     repair lives in, whose usable automorphisms are generated by child swaps
//     and by negating a subtree - can absorb a 3-cycle. Those generators have
//     order 2, they generate a 2-group, and a 2-group has no element of order
//     3, so an even 3-cycle cannot be realised as one of its symmetries. That
//     is why the ORDER-2 trick below works and does not transfer.
//   * NOT SHOWN: that no fixed-operation binary64 algorithm decides this
//     invariantly. The argument above quantifies over one expression family,
//     not over all evaluation orders, and it says nothing about an algorithm
//     that COMPARES first and then evaluates.
//   * NOT SHOWN, AND THE FIRST DRAFT'S KEY-EXHAUSTION SENTENCE WAS FALSE. It
//     said every available canonical key moves under the transform being
//     graded. A face's MINIMUM VERTEX INDEX canonicalises the stored cycle,
//     and vertex indices do NOT move under `Manifold::Impl::Transform`, which
//     copies `halfedge_` and never calls `SortGeometry` (`src/impl.cpp:601`).
//     That is a canonical CHOICE - an arm, not a spelling - so it is outside
//     what a spelling repair may do, and it would have to be argued against
//     `CanonicalFirstCorner`, which already exists in this file and orders a
//     face's corners by POSITION. Neither is invariant under everything: an
//     index key moves when the mesh is renumbered, a position key flips under
//     a mirror. But "no key is available" is not what the measurement shows.
//
// So: MEASURED ORIGIN DEPENDENCE, with a repair route that is open and
// unargued rather than closed. `TheHeightZeroMovesWithTheFaceCornerOrder`
// carries the witness by value, and if a later change makes the three
// rotations agree, that test should be rewritten to demand it.
//
// Sites that inherit it: `EdgeFaceInFacePlane`, `OnePointPerEdgeAndPlane`,
// `InPlaneMeet` (through `nf`), `HasCoplanarOverlap` (added at `15ef396d`,
// after the survey that produced this list), `SegmentInTrianglePlane` in
// `src/shared.h`, `BuildSheetIndex`'s `onOtherSheet` test in
// `src/boolean3.cpp` - which is BYTE-PINNED, so the limit is recorded here
// rather than there - and `InSamePlane` test-side. THREE of them still spell
// the height inline instead of calling this (`SegmentInTrianglePlane`,
// `BuildSheetIndex`, `InSamePlane`). (Two more, an end-in-plane test and the
// zeroing it fed, were deleted by `cru-claude-landmove`.) A repair, if one is
// ever found, still has to reach every one - the `PlaneTripleDet` work below
// consolidates the OTHER expression.
vec3 SourceNormal(const Manifold::Impl& in, int tri) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * tri)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * tri + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * tri + 2)];
  return la::cross(p1 - p0, p2 - p0);
}

// Do two CONVEX polygons overlap in a set of positive area? The 2D separating
// axis test, on CLOSED half-planes so that sharing an edge or a corner counts
// as separated - which is what makes the ordinary triangulation of a flat
// region invisible to `HasCoplanarOverlap`.
//
// BOTH TRIANGLES MUST ARRIVE CCW and the caller makes them so, rather than this
// relying on the drop-axis chart to deliver it. Reason, measured: with the
// orientation left to the chart, a pair of OPPOSITELY facing coplanar triangles
// projects to one CCW and one CW polygon, the CW one's edge normals point the
// wrong way, and this returns "separated" - the right answer for the wrong
// reason. The facing test above it then guards nothing, and a mutation deleting
// it reds no test. An accidental agreement between two mechanisms is not
// enforcement.
bool InteriorsOverlap(const std::array<vec2, 3>& a,
                      const std::array<vec2, 3>& b) {
  for (const int side : {0, 1}) {
    const std::array<vec2, 3>& p = side == 0 ? a : b;
    const std::array<vec2, 3>& q = side == 0 ? b : a;
    for (const int i : {0, 1, 2}) {
      const vec2 e = p[(i + 1) % 3] - p[i];
      // `p` is CCW, so its interior is on the LEFT of every edge. If all of
      // `q` is weakly on the RIGHT, this edge's line separates them.
      bool separated = true;
      for (const int j : {0, 1, 2})
        if (e.x * (q[j].y - p[i].y) - e.y * (q[j].x - p[i].x) > 0.0)
          separated = false;
      if (separated) return false;
    }
  }
  return true;
}

// ---------------------------------------------------------------------------
// THE TRIPLE POINT. `ZERO-DECLINE-DESIGN.md` section 2.3, five steps, on this
// driver's own path.
//
// The three sheets meeting at one point belong to no PAIR of faces, so the
// point is sought - and cannot be found - in `selfX`, whose key is
// `{halfedge, face}` and therefore names only points on a source EDGE. It IS
// found in the owner face's own plane, where two of that face's
// intersection-segments cross each other. Everything the question needs is
// already in hand here: the crossings and their positions, the winding walk
// that decides retention, and the ordering authority along a carrier.
//
// WHAT THIS DOES NOT DO, said here because the arm it turns is shared. The
// odd-segment parity count below is a GENERIC structural guard reached by at
// least four classes (`TRACE-ARM.md` section 2), three of which are
// vertex-on-face incidences and not triple points. This supplies the missing
// POINT for one of those classes. It does not relax, widen or reorder the
// check, and the check must still fire for the other three.
// ---------------------------------------------------------------------------

int SignOf(double x) { return x > 0.0 ? 1 : x < 0.0 ? -1 : 0; }

// The signed height of `v` over face `f`'s plane - one orientation value.
//
// TWO ROUNDED THINGS. `faceNormal_` is normalized (`SetFaceAndVertNormals`),
// so it is already a rounded spelling of the plane -
// no re-spelling recovers a value that was rounded before this function saw
// it. And the origin is the face's FIRST STORED CORNER, so this inherits the
// corner-rotation limit `SourceNormal` states, INCLUDING that limit's scope
// paragraph: what is shown there is a measurement, not an impossibility.
//
// Its consumer `CrossingSideAgainst` compares a 2x2 determinant of four of
// these against exact zero, and BOTH answers matter: a nonzero sign admits or
// rejects a triple-point candidate in the scan, and a zero (`OnPlane`) says the
// point is at a segment's end, which the scan admits and `touchesEnd` reads.
//
// A POINT BIT-IDENTICAL TO ONE OF THE FACE'S OWN CORNERS IS ANSWERED EXACTLY.
// Its true height is zero, known from the input with no arithmetic. At corner
// 0 the rounded dot is exactly zero already (`v - corner0` is the zero
// vector). At corners 1 and 2 it is not: `faceNormal_` is a rounded vector and
// the dot is a cancellation, so it reads a few ulps of either sign. MEASURED at
// `widemantissa.stack.b20` (two tetrahedra sharing a face at bit-identical
// corners): `PlaneHeight(6, c2)` read `-0x1p-55` where `c2` is a corner of face
// 6, `touchesEnd` called the point off the plane, and three planes meeting
// in one line raised `kTriplePointOnAllThreeSegments`; with the exact zero the
// pose resolves at its truth. This is the corner clause of
// `PointInTrianglePlane` (`shared.h`) for a signed value, which that function
// cannot return.
//
// The two populations. Intended: a point equal, bit for bit, to corner 1 or 2
// of `f` - a shared corner of two parts, or the edge endpoint that is a
// corner of a neighbouring face. Every other point keeps the rounded dot
// unchanged, including a point that lies in the plane without being a corner,
// which this does not repair. The separating property is the bit-equality
// itself, read at both sides on one pose: at `widemantissa.stack.b20` it holds
// at `(6, c2)`, which changes from `-0x1p-55` to 0, and fails at `(6, d)`, the
// outer apex, whose height `0x1.879b17fce43d4p+0` is unchanged.
//
// The unrepaired population can get a different wrong sign, not just keep
// its old one. When `CrossingSideAgainst` pairs this exact zero with the
// rounded height of an in-plane point that is not a corner, the sign is that
// height's noise. MEASURED on the sweep at the review of this change: 52 side
// decisions went from one nonzero sign to the opposite one (for example
// `sponge2.rot45`, where a whole edge lies in the plane and the truth is 0),
// and none of them moved a ledger row.
double PlaneHeight(const Manifold::Impl& in, int f, const vec3& v) {
  if (v == in.vertPos_[in.halfedge_.Start(3 * f + 1)] ||
      v == in.vertPos_[in.halfedge_.Start(3 * f + 2)])
    return 0.0;
  return la::dot(in.faceNormal_[f], v - in.vertPos_[in.halfedge_.Start(3 * f)]);
}

// STEP 3's side test. Which side of plane `h` does crossing `k` lie on?
//
// A segment endpoint on this path is ALWAYS an edge-face crossing - `p1q2`
// holds only `{halfedge, face}` rows - so all four probes of a candidate have
// one form. For source edge `(a,b)` crossing plane `x` at `p`,
//
//     p = a + t (b - a),      t = h_x(a) / (h_x(a) - h_x(b))
//     h_h(p) = ( h_x(a) h_h(b) - h_h(a) h_x(b) ) / ( h_x(a) - h_x(b) )
//
// so the SIGN is a 2x2 determinant of four orientation values times the sign of
// the crossing's own bracket. Fixed binary64 op count, orientation-sign
// evidence, and it reads the SOURCE edge rather than the rounded constructed
// point.
//
// The design writes the second factor as `sign(h_x(a))`, which is equal
// wherever the crossing is proper (`h_x(a)` and `h_x(b)` then have opposite
// signs). `sign(h_x(a) - h_x(b))` is the factor the algebra actually produces
// and it is still correct when a source vertex lies exactly on the plane, so
// that is what is written here - a spelling difference, not a decision one.
//
// A ZERO USED TO MEAN TWO DIFFERENT THINGS AND THE CALLER NOW GETS THEM APART.
// While every zero was a rejection the conflation cost nothing; it stopped
// being free the moment a zero became an ADMISSION (the candidate scan below).
//
//   * `sign == 0` WITH `decided` - the numerator vanishes and the bracket does
//     not, so the crossing point lies EXACTLY on plane `h`. That is a triple
//     point sitting at a segment's end, and it is what the scan admits.
//   * `decided == false` - the SECOND factor vanished, `h_x(a) == h_x(b)`, the
//     source edge PARALLEL to the pierced face's plane. That is an edge in the
//     face's plane, the numerator is then zero by algebra, and
//     the product says nothing about any side. It is NOT a touch.
//
// MEASURED at `dyadic.91`, which is two cubes and therefore has no triple
// point at all: crossing `k0` is cube B's vertical edge at `(0.5, 0)`, which
// lies IN cube A's `y = 0` wall, so `h_x` is zero at both of its ends. Reading
// that zero as "on the plane" admitted `{0,3,12}` at `(2,0,0.25)` - a point
// OUTSIDE segment `{0,3}`, which stops at `x = 1.75` on face 0's own diagonal
// - and the pose failed `kTriplePointOnAllThreeSegments`. Fifteen poses moved
// that way before this split existed.
//
// AN UNDECIDED END IS A REJECTION, which is what this code did before, and the
// declared gap is stated rather than papered over: a genuine triple point at
// the end of an IN-PLANE row is not produced. Deciding it needs the side of a
// constructed point, which this function deliberately never reads. A record
// whose point the kernel put at an END of its edge is not in that gap: the
// point is a source vertex, and the function answers by that vertex's height
// over `h` before the formula runs (see the function body).
struct CrossingSide {
  /// `-1`, `0` or `+1`, and `0` means exactly on the plane. Meaningless when
  /// `decided` is false.
  int sign = 0;
  /// Whether `sign` says anything at all.
  bool decided = false;
  /// The crossing point lies on plane `h`, established rather than assumed.
  bool OnPlane() const { return decided && sign == 0; }
};

struct SegmentPoint {
  int edge = -1;
  int face = -1;
  int row = -1;
  int edgePair = -1;
  int windingOutside = 0;
  vec3 pos = vec3(NAN);
  /// A corner two faces share, not a crossing: `windingOutside` is unset.
  bool IsCorner() const { return row < 0 && edgePair < 0; }
};

// WHETHER `p` LIES BEFORE `q` ALONG HALFEDGE `e` (`+1`), AFTER IT (`-1`), OR
// NEITHER IS DECIDED (`0`), for two points the kernels put on `e` (both inside
// the edge's own bracket). Exact comparisons of stored coordinates, on the
// edge's axes in order of its extent, each read in the edge's direction there:
// the first axis on which the two points differ decides, and an axis along
// which the edge does not move is skipped. No arithmetic on the points, so no
// third rounded spelling of an order the pipeline already owns
// (`PlaceAlongEdge` reads `dot(pos, edgeVec)`, a rounded projection). Two
// points that differ only on axes the edge does not move along are left
// undecided (`0`), never called equal.
int BeforeAlongEdge(const Manifold::Impl& in, int e, const vec3& p,
                    const vec3& q) {
  const vec3 s = in.vertPos_[in.halfedge_.Start(e)];
  const vec3 t = in.vertPos_[in.halfedge_.End(e)];
  std::array<int, 3> axes = {0, 1, 2};
  std::sort(axes.begin(), axes.end(), [&](int i, int j) {
    const double di = std::abs(t[i] - s[i]), dj = std::abs(t[j] - s[j]);
    return di != dj ? di > dj : i < j;
  });
  for (const int c : axes) {
    if (t[c] == s[c] || p[c] == q[c]) continue;
    const bool forward = t[c] > s[c];
    return (p[c] < q[c]) == forward ? 1 : -1;
  }
  return 0;
}

CrossingSide CrossingSideAgainst(const Manifold::Impl& in,
                                 const Intersections& selfX,
                                 const SegmentPoint& point, int h) {
  const int edge = point.edge;
  const int x = point.face;
  const vec3& a = in.vertPos_[in.halfedge_.Start(edge)];
  const vec3& b = in.vertPos_[in.halfedge_.End(edge)];
  // A CROSSING THE KERNEL PUT AT AN END OF ITS EDGE IS THAT VERTEX, so its
  // side of plane `h` is that vertex's own height over `h`.
  //
  // The records are the kernels' decisions, made under the per-part move, and
  // `point.pos` is the kernel's own point for this one. Where the move decided
  // a tie at an end of the edge (that end within the tolerance of plane `x`),
  // upstream's `Intersect` (`shared.h`) snaps the gap to zero and clamps
  // lambda to the edge, so the point is the end's bits exactly. The formula
  // below does not snap: it re-derives the crossing from the INPUT heights,
  // and where the input leaves that end a hair on the far side of plane `x`
  // both ends read the same sign, `t = h_x(a) / (h_x(a) - h_x(b))` falls
  // outside `[0, 1]`, and the point it takes the side of is on the edge's
  // extension, not on the edge. MEASURED at `sponge2.quarter`: v536 sits one
  // ulp above face 1414's plane at input (`+2.08e-17`; `-1/6` spelled two ways
  // by the generator) and the move puts it below (the other part's plane
  // rises further); record `{edge 536->540, face 1414}` carries v536's bits;
  // the formula read the crossing on the `+` side of plane 1418, where the
  // crossing at v536 is on it (v536 is a corner of 1418), and the scan admitted
  // `{1413,1414,1418}`, which `kTriplePointOnAllThreeSegments` then raised on.
  //
  // The two populations. Intended: a record whose point is bit-identical to
  // `a` or `b`. Excluded: every record whose point the kernel constructed.
  // The separating property is that bit equality, read at both sides on one
  // pose: at `sponge2.quarter` it holds for `{536->540, 1414}` (point = v536)
  // and fails for `{500->540, 1414}`, the other end of the same segment
  // (point `(0x1.1c71c71c71c72p-2, -0x1.5555555555554p-3, -0.5)`). Where the
  // end is EXACTLY on plane `x` (`h_x(a) == 0`) this is the formula's own
  // answer, `sign(-h_h(a) h_x(b)) * sign(-h_x(b)) = sign(h_h(a))`.
  //
  // A record whose ends read one sign over plane `x` while its point is NOT an
  // end of the edge (first hit `gyroid.self`, edge `3636->3642` against face
  // 7258) is read below, by the kernel's decision or the point's own height,
  // not by the formula.
  //
  // WHERE BOTH ENDS ARE WITHIN THE TOLERANCE OF PLANE `x`, `Intersect` used to
  // snap both gaps to zero and return its RIGHT RL point (`0/0 -> 0`), an end
  // chosen by index, so the vertex read here followed the numbering (MEASURED
  // at `gyroid.self` before the move placed such points: three side queries
  // answered differently at `RenumberedInPlace`). `Kernel12` now places such a
  // crossing by the move where it can (`PlaceByTheMove`), so the point is
  // usually interior and is read below. Choosing an end by `|h_x|` was
  // measured to disagree with the kernel's own point where the kernel's
  // crossing is interior to the edge (8 of 95 answers at `gyroid.self`), so
  // this reads the kernel's point.
  if (point.pos == a || point.pos == b)
    return {SignOf(PlaneHeight(in, h, point.pos)), true};
  const double hxa = PlaneHeight(in, x, a);
  const double hxb = PlaneHeight(in, x, b);
  const double hha = PlaneHeight(in, h, a);
  const double hhb = PlaneHeight(in, h, b);
  // THE FORMULA EXTENDS THE EDGE WHERE BOTH ENDS READ ONE SIGN OVER PLANE
  // `x`: `t` is then outside `[0, 1]` and the point it takes the side of is
  // on the edge's extension, not the kernel's point. That happens wherever
  // the whole edge is inside `TieTol` of plane `x` and the kernel's point is
  // not an end: the move decided the crossing, not the input heights. Since
  // `Kernel12` places a both-tied crossing by the move (`PlaceByTheMove`,
  // owner TRIAL ruling 2026-11-09) such points are no longer snapped onto an
  // end, and the formula misread them. MEASURED on the 10-triangle
  // `gyroid.site` and on `gyroid.self` (record `v4212 -> v4213` against
  // `F2`, side of `G2`): `+1` where the point is below `G2`. The base had the
  // same misread on points that were never at an end (`gyroid.site` with its
  // apex 0.5 above the base).
  //
  // THERE, THE ANSWER IS READ IN THIS ORDER, and only there (the formula is
  // unchanged wherever `t` is inside `[0, 1]`, so this is the narrowest scope
  // that reaches both the moved points and the base's own misread):
  //   1. THE KERNEL'S DECISION, where it made one: a record of this edge
  //      (either halfedge) against face `h` says where the kernel put the
  //      edge's crossing with `h` and which way the edge crosses. `x12` is the
  //      winding step along the halfedge: `Kernel12` sums `s_start - s_end`
  //      and the face edges' terms, where `Kernel02` gives a vertex under the
  //      face's shadow `s02 = sign(n_z)` when it is below the face in `z` and
  //      0 otherwise. Below in `z` is the oriented plane's negative side when
  //      `n_z > 0` and its positive side when `n_z < 0`, so in both
  //      orientations `x12 > 0` exactly when the halfedge's start is on the
  //      negative side and its end on the positive side, and the other
  //      halfedge of the edge carries the opposite sign with start and end
  //      swapped. This is the configuration the kernel decided: inside
  //      `TieTol` the move decides which side an end is on, so the input's
  //      exact side can differ there. CHECKED against exact rational heights
  //      of the input ends, test-side: of 10,140 records whose ends strictly
  //      straddle the plane (`gyroid.self`, `sponge2.rot45`, `gyroid.site` at
  //      three apex heights, both numberings each), 26 disagree, and every one
  //      has an end within `1.8e-13` of the plane, inside `TieTol`. The point
  //      is then on the start's side if it lies before that crossing along the
  //      halfedge (`BeforeAlongEdge`, exact on stored coordinates), on the
  //      end's side if after, and on the plane only if it IS that crossing's
  //      point, bit for bit. Undecided along the edge, it falls to 2.
  //   2. Otherwise the point's own height over plane `h`, `PlaneHeight` on the
  //      kernel's point. This is not the nearest-end `|h_x|` form refuted
  //      earlier (that one replaced the kernel's point by an end of the edge).
  // THE ANSWER IS ALWAYS DECIDED IN THIS BRANCH, including `h_x(a) == h_x(b)
  // != 0`, where the formula's bracket is zero and it used to return
  // undecided, so the scan rejected the candidate. That case is in this
  // branch's scope (both ends strictly one sign) and is now answered.
  // MEASURED, whole sweep: 41 such queries, all on `gyroid.self`. Against
  // an exact-rational side of the kernel's point (test-side) the formula was
  // right 24 times; the point's own height 41; the kernel's record, present
  // 7 times, agreed with the exact side all 7.
  //
  // WHAT IS STILL MISREAD, named rather than hidden: where the ends straddle
  // plane `x` at input but the kernel's crossing is decided by the move
  // inside `TieTol`, `t` is inside `[0, 1]` and the formula reads the INPUT
  // crossing, which can be far from the kernel's point. MEASURED on the
  // 10-triangle `gyroid.site`: `e` (`v4206 - v4248`) against `G1` reads `+1`
  // against the tetrahedron's faces `v4211 v4202 v4212` and `v4211 v4212
  // v4213` where the kernel's point is exactly on the `-1` side, before the
  // move placed that point and after. Not repaired here: the scope above is
  // the one that reaches both measured misreads, and this third one moves no
  // ledger row.
  if ((hxa > 0 && hxb > 0) || (hxa < 0 && hxb < 0)) {
    for (const int e : {edge, in.halfedge_.Pair(edge)}) {
      const std::array<int, 2> key{e, h};
      const auto it =
          std::lower_bound(selfX.p1q2.begin(), selfX.p1q2.end(), key);
      if (it == selfX.p1q2.end() || *it != key) continue;
      const size_t k = static_cast<size_t>(it - selfX.p1q2.begin());
      const int crossing = SignOf(selfX.x12[k]);
      if (crossing == 0) continue;
      const vec3& q = selfX.v12[k];
      if (point.pos == q) return {0, true};
      const int before = BeforeAlongEdge(in, e, point.pos, q);
      if (before != 0) return {before > 0 ? -crossing : crossing, true};
    }
    return {SignOf(PlaneHeight(in, h, point.pos)), true};
  }
  const int bracket = SignOf(hxa - hxb);
  return {SignOf(hxa * hhb - hha * hxb) * bracket, bracket != 0};
}

// One face-pair segment, as this producer needs it: which two faces, which
// axis orders points along it, its two extreme raw crossings, and the range of
// `rows` its raw crossings occupy.
struct FacePairSegment {
  std::array<int, 2> faces;
  int axis;
  int lo, hi;
  size_t first, last;
};

// Do two segments have a raw crossing IN COMMON? Then they meet at that point,
// which is an END of both, so they cannot cross in their open interiors.
//
// THIS IS A STRUCTURAL TEST AND IT HAS TO BE. The configuration it excludes is
// the ordinary one, not a rare degeneracy: where the intersection curve on
// face F passes from face G to its edge-neighbour H, the segments (F,G) and
// (F,H) share the point where F cuts the edge G and H have in common - and
// that point is a row of both. The four side signs cannot see it, because the
// quantity they take the sign of is EXACTLY ZERO there and a binary64
// evaluation of it is noise. MEASURED before this test existed: the 750-pose
// family fell from 667 resolved to 432, with every loss a two-shell pose that
// has no triple point at all. Comparing crossing INDICES decides it with no
// arithmetic.
//
// `rows` is sorted by (face pair, crossing index), so each segment's range is
// ascending and this is a linear merge over two lists of two to four entries.
bool ShareARawCrossing(
    const std::vector<std::pair<std::pair<int, int>, int>>& rows,
    const std::vector<SegmentPoint>& points, const FacePairSegment& a,
    const FacePairSegment& b) {
  for (size_t i = a.first; i < a.last; ++i)
    for (size_t j = b.first; j < b.last; ++j) {
      const SegmentPoint& p = points[rows[i].second];
      const SegmentPoint& q = points[rows[j].second];
      if ((p.row >= 0 && p.row == q.row) ||
          (p.edgePair >= 0 && p.edgePair == q.edgePair))
        return true;
    }
  // Nor can two segments that end at one shared corner cross inside. The third
  // plane's height there is exactly zero, so the signs would admit it.
  for (const int p : {a.lo, a.hi})
    for (const int q : {b.lo, b.hi})
      if (points[p].IsCorner() && points[q].IsCorner() &&
          points[p].pos == points[q].pos)
        return true;
  return false;
}

// THE ONE SPELLING OF THE TWO-FACE RULE, declared here because the segment
// index below takes it and it is defined with its other callers further down.
void AppendTwoFaceDelivery(const Manifold::Impl& in, int edge, int face,
                           bool direction, std::vector<SegmentEndpoint>* out);

// THE CORNERS TWO FACES SHARE, one spelling for the segment index and for
// `ChargeSharedVertexSegmentEnds`, whose comment argues the rule: one position,
// exactly, and one part under the one-mesh move. Calls
// `fn(firstCorner, secondCorner)` with the two corners' halfedges.
template <typename Fn>
void ForEachSharedCorner(const Manifold::Impl& in, const SelfParts& parts,
                         const std::pair<int, int>& faces, Fn&& fn) {
  for (const int i : {0, 1, 2}) {
    const int first = 3 * faces.first + i;
    const int u = in.halfedge_.Start(first);
    for (const int j : {0, 1, 2}) {
      const int second = 3 * faces.second + j;
      const int v = in.halfedge_.Start(second);
      if (in.vertPos_[u] != in.vertPos_[v]) continue;
      if (parts.rank[u] == parts.rank[v]) fn(first, second);
      break;
    }
  }
}

// STEP 1 - THE SEGMENT INDEX. Every crossing's point bounds a piece of the
// segment of the pierced face with each of the source edge's two faces: the
// two-face rule (`AppendTwoFaceDelivery`). Under the per-part move every record
// is a pierce of the moved face's interior, so that is the whole answer, the
// same one `SegmentEndpointFacePairs` reads out. (A graze delivery and an
// in-plane exclusion used to sit here. `cru-claude-landmove` deleted both.)
//
// A raw crossing is always an ENDPOINT and never interior: the point lies on a
// source edge of one of the two faces, hence on that triangle's boundary, and
// the intersection of two triangles is convex. So `lo`/`hi` are the segment.
//
// EXCEPT WHERE THE TWO FACES SHARE A CORNER. Their segment ends at it, and no
// record names that end (`DistinctSourcePairs::Admit` emits none). A pair with
// one recorded position and a shared corner elsewhere gets the corner as its
// other end: `row == -1` and `edgePair == -1`, at the vertex's own bits. It
// carries no winding (`IsCorner`). MEASURED at `bridge.boxes`: faces 26 and 28
// share v14 and cross once, the pair was dropped here, and the triple point
// `{26,27,28}` on it raised `kTriplePointOnAllThreeSegments`.
std::vector<FacePairSegment> BuildSegmentIndex(
    const Manifold::Impl& in, const SelfParts& parts,
    const Intersections& selfX, const Vec<int>& windingOutside,
    const EdgePairEvents& edgePairState, std::vector<SegmentPoint>& points,
    std::vector<std::pair<std::pair<int, int>, int>>& rows) {
  points.clear();
  rows.clear();
  points.reserve(selfX.p1q2.size() + 4 * selfX.edgePair.size());
  rows.reserve(2 * selfX.p1q2.size() + 4 * selfX.edgePair.size());
  // ONE BUFFER FOR THE WHOLE LOOP. The vector-returning entry point allocates
  // twice per crossing and this runs over EVERY crossing, which measured
  // +2.8% of the operator at 102,432 faces and 872,722 crossings.
  std::vector<SegmentEndpoint> ends;
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    const int face = selfX.p1q2[k][1];
    ends.clear();
    // `direction` decides `isStart`, which this index does not carry.
    AppendTwoFaceDelivery(in, edge, face, /*direction=*/false, &ends);
    const int point = static_cast<int>(points.size());
    points.push_back(
        {edge, face, static_cast<int>(k), -1, windingOutside[k], selfX.v12[k]});
    for (const SegmentEndpoint& end : ends) rows.push_back({end.faces, point});
  }
  // FOUR FACE-PAIR VIEWS, ONE EVENT IDENTITY. For pair `(aFace,bFace)` the
  // lower physical edge supplies the exact source-edge side formula and its
  // own walk supplies the seed. No ordinary row is created.
  //
  // THE DIAGONAL IS GUARDED AND THE TRANSPOSITION IS NOT, AND THAT ASYMMETRY IS
  // DELIBERATE RATHER THAN AN OVERSIGHT. `SegmentEndpointDelivery` runs this
  // same 2x2 over the same two physical edges of the same receipt and carries
  // TWO mechanisms - this guard and a per-event `delivered` set. Both loops
  // were written in ONE commit (`653ce2c3`) and this one had neither. What it
  // does have is the `std::unique` below, which collapses rows agreeing on the
  // key AND the event, so the transposition is already covered there; a
  // `{f, f}` diagonal is a SINGLE row and no dedup can see it. Adding a second
  // dedup here would be a third spelling of one decision.
  //
  // MEASURED by `cru-claude-fourview`, DEBUG+ASSERT, over 1,912 events in the
  // operator test binary and 425 on the whole 2,688-pose ledger: the two source
  // edges of a surviving `EdgePairEvent` share a face 0 times and share a
  // vertex 0 times, so the four keys are always four DISTINCT pairs and the
  // dedup below fired 0 times in 836,901 predicate calls. That zero is a fact
  // about the corpus and NOT about the dedup, which is capable: forging the
  // transposition's exact shape - a second row with the same key and event
  // pointing at a different `points` entry - makes it collapse all 7,648.
  //
  // SO THIS GUARD IS FOR A CASE NOTHING CONSTRUCTS TODAY, AND IT IS STILL OWED,
  // because what excludes that case is not written anywhere near here. It is
  // the conjunction of the receipt block's `!edgeInFacePlane` and
  // `DistinctSourcePairs::Admit`'s shared-vertex arm, both in `boolean3.cpp`,
  // which between them make a shared FACE imply a shared vertex imply no
  // receipt at all. Neither of them says the word "face". Meanwhile
  // `SelfKeyOrder`'s own contract in `shared.h` states that `first == second`
  // does not arise and gives a reason - "a face's own edge does not cut it" -
  // that is about a different caller's question. This restores that contract at
  // this call site, where it was the one caller neither enforcing it nor
  // covered by the reason it cites.
  for (size_t event = 0; event < selfX.edgePair.size(); ++event) {
    const EdgePairEvent& receipt = selfX.edgePair[event];
    const int edge = ForwardEdge(in, receipt.edges[0]);
    const int other = ForwardEdge(in, receipt.edges[1]);
    const int otherPair = in.halfedge_.Pair(other);
    for (const int heA : {edge, in.halfedge_.Pair(edge)})
      for (const int heB : {other, otherPair}) {
        const int faceA = heA / 3;
        const int faceB = heB / 3;
        if (faceA == faceB) continue;
        const int point = static_cast<int>(points.size());
        points.push_back({edge, faceB, -1, static_cast<int>(event),
                          edgePairState.windingOutside[event][0], receipt.pos});
        const NewEdgeKey key =
            SelfKeyOrder::Key(faceA, faceB, /*forward=*/true);
        rows.push_back({key.faces, point});
      }
  }
  std::sort(rows.begin(), rows.end(), [&](const auto& x, const auto& y) {
    if (x.first != y.first) return x.first < y.first;
    const SegmentPoint& a = points[x.second];
    const SegmentPoint& b = points[y.second];
    if (a.edgePair != b.edgePair) return a.edgePair < b.edgePair;
    return a.row < b.row;
  });
  rows.erase(std::unique(rows.begin(), rows.end(),
                         [&](const auto& x, const auto& y) {
                           if (x.first != y.first) return false;
                           const SegmentPoint& a = points[x.second];
                           const SegmentPoint& b = points[y.second];
                           return a.edgePair >= 0 && a.edgePair == b.edgePair;
                         }),
             rows.end());

  std::vector<FacePairSegment> segments;
  size_t i = 0;
  while (i < rows.size()) {
    size_t j = i;
    while (j < rows.size() && rows[j].first == rows[i].first) ++j;
    // The ordering authority along a carrier, REUSED rather than re-invented:
    // the longest-bbox-axis coordinate chosen by `AppendNewEdges`. It is
    // a rounded scalar and it is TARGET-SHAPE decision 3's to replace; this
    // reads the one already there and adds no second one.
    //
    // THE BBOX IS TAKEN OVER THE RAW CROSSINGS ALONE, AND THE ARGUMENT FOR
    // THAT IS WEAKER THAN IT USED TO BE STATED. It said "a triple point lies
    // strictly between them and so cannot move it", and STRICTLY IS FALSE - a
    // source edge of one of the three faces can run exactly through the
    // three-plane meet, and then the triple point IS one of the raw crossings'
    // positions (`dyadic.99`, `(2,1,1)` on cube A's `x = 2` diagonal; see the
    // candidate scan in `SelfTriplePoints`). WEAKLY between is what survives
    // and it is all this needs: `SelfTriplePoints` admits a candidate only
    // when the two extreme crossings' signed heights over the third plane are
    // not EQUAL, and the height is monotone along the carrier, so the meet
    // lies in the CLOSED range `[lo, hi]`. A point at an end cannot enlarge
    // the box and cannot change which axis is longest.
    Box bbox;
    for (size_t r = i; r < j; ++r) bbox.Union(points[rows[r].second].pos);
    int corner = -1;
    if (bbox.min == bbox.max)
      ForEachSharedCorner(in, parts, rows[i].first, [&](int first, int) {
        const vec3& at = in.vertPos_[in.halfedge_.Start(first)];
        if (corner >= 0 || at == bbox.min) return;
        corner = static_cast<int>(points.size());
        points.push_back({first, rows[i].first.second, -1, -1, 0, at});
      });
    if (corner >= 0) bbox.Union(points[corner].pos);
    const vec3 size = bbox.Size();
    const int axis = (size.x > size.y && size.x > size.z) ? 0
                     : size.y > size.z                    ? 1
                                                          : 2;
    int lo = rows[i].second, hi = rows[i].second;
    for (size_t r = i; r < j + (corner >= 0 ? 1 : 0); ++r) {
      const int k = r < j ? rows[r].second : corner;
      if (points[k].pos[axis] < points[lo].pos[axis] ||
          (points[k].pos[axis] == points[lo].pos[axis] && points[lo].row < 0 &&
           points[k].row >= 0))
        lo = k;
      if (points[k].pos[axis] > points[hi].pos[axis] ||
          (points[k].pos[axis] == points[hi].pos[axis] && points[hi].row < 0 &&
           points[k].row >= 0))
        hi = k;
    }
    // THE DROP IS SILENT, AND THERE IS NO ASSERTION TO PUT HERE. A group whose
    // crossings all sit at ONE position holds a point rather than a segment, so
    // the pair leaves the index and `findSegment` reads -1 for it. That is what
    // the two-face rule produced at a graze, and it is exactly why the defect
    // above was invisible on a pose with no triple point - `SelfTriplePoints`
    // is this index's only reader and it returns early with no candidates.
    //
    // "EVERY PAIR WITH A ROW HAS TWO DISTINCT ENDS" IS THE OBVIOUS CHECK AND IT
    // IS FALSE, MEASURED IN BOTH DIRECTIONS on 2026-08-10 rather than argued.
    // Asserted here it reds 24 of this file's own tests and 29 of the operator
    // suite in a DEBUG+ASSERT build while Release publishes correct solids for
    // all of them. The named falsifier is `AFlushContactResolvesOnEveryAxis`:
    // the pair `{4,10}` held ONE row, a graze crossing at `(2,1,5)` (the
    // graze stratum is since deleted), and the pose resolves to its exact
    // truth. The same pose has 18 such groups under the two-face rule and 5
    // under this one, so the check is falsified BEFORE the change as well - it
    // was never available.
    //
    // AND THE FALSIFIER IS NOT AN UNFINISHED CASE - IT IS A CASE THAT IS
    // FINISHED, corrected 2026-08-10 after the first statement of this
    // obligation got it backwards. `{4,10}` on `flush.x` is a legitimate
    // ZERO-LENGTH CONTACT and WILL NEVER GAIN A SECOND END. Measured at the
    // geometry rather than argued: face 4 is `(-1,5,5) (-1,1,5) (2,1,5)` in the
    // plane `z = 5`, face 10 is `(2,0,6) (2,0,0) (2,6,0)` in the plane `x = 2`.
    // The two planes meet on the line `x = 2, z = 5`, and face 4 reaches `x =
    // 2` at its corner `(2,1,5)` ALONE - its other two corners are at `x = -1`.
    // So the two TRIANGLES intersect in exactly one point. One record, no
    // segment, no second end, forever. A note promising a check that can never
    // come true is worse than no note, because the next lane tries to satisfy
    // it.
    //
    // SO WHAT IS ACTUALLY OWED IS A DISTINCTION, NOT A UNIVERSAL. A one-ended
    // group is CORRECT when the two triangles meet in a set of zero length, and
    // it is a DEFECT when they meet in a segment of positive length whose other
    // end has no producer - which is the class a `{halfedge, face}` list cannot
    // name, supplied by the VERTEX-ON-FACE incidence step (6) enumerates and by
    // a triple point. The check that belongs here is therefore conditioned on
    // the pair having a positive-length meet, and nothing in this file decides
    // that today. Whoever closes the second class owes the condition first.
    if (points[lo].pos[axis] < points[hi].pos[axis])
      segments.push_back(
          {{rows[i].first.first, rows[i].first.second}, axis, lo, hi, i, j});
    i = j;
  }
  return segments;
}

// The retained points where THREE of this mesh's sheets meet, with the
// orientation the assembler needs for each of the three segments through each
// one.
//
// `faces` IS the identity. Sorting the three source face indices is the whole
// content of the record's `K3` rule (`HYBRID-COMMIT-ONCE-DESIGN.md:330`,
// `:419-423`): the same point is discovered once per owner face, and sorting
// collapses the three spellings into one construction and one position. This
// is that rule REUSED, not a second identity mechanism. The b3 chain spelled it
// as `ProperSegmentCrossingKey`, which additionally carried the owner face
// because it named a RELATION request rather than a point - so TWO SPELLINGS
// OF ONE RULE lived in the tree. The b3 chain was deleted on 2026-08-07 and
// THIS IS NOW THE ONLY SPELLING, which is the convergence that comment
// anticipated.
//
// `isStart` is indexed by the three face PAIRS in sorted order -
// `{f[0],f[1]}`, `{f[0],f[2]}`, `{f[1],f[2]}` - which is the order
// `SelfKeyOrder::Key` puts them in, so index `i` names the segment whose
// `edgesNew` key is that pair.
//
// Every field is PROMISED: a row exists only for a point this producer
// retained, and all three are written together.
struct TriplePoints {
  /// The sorted source face triple. K3.
  Vec<std::array<int, 3>> faces;
  /// The three planes' meet. One position per sorted triple, by construction.
  Vec<vec3> pos;
  /// Whether this point starts the retained piece of each of its three
  /// segments, in the sorted-pair order above - or, where it is owed twice
  /// (`mask` below), both pieces, which share the flag. `char` rather than
  /// `bool` because `Vec<bool>` is not a container of addressable elements.
  Vec<std::array<char, 3>> isStart;
  /// WHICH of the three sorted pairs this record delivers, as a 3-bit mask.
  /// A point where more than one of its three planes is split by a source edge
  /// through it has arcs on FIVE faces rather than three, so no one triple can
  /// carry them all and each spelling delivers the pairs IT retains. Empty is
  /// "all three" and is what the two-operand path (which has no triple points
  /// at all) and any caller that leaves it unset mean.
  ///
  /// Bit `slot + 3` says the pair gets the point TWICE, both times with
  /// `isStart[slot]`: at a SADDLE (four octants of eight in the answer) the
  /// segment is kept on both sides of the point, convex on one and concave on
  /// the other, so the point starts both pieces or ends both. It is set only
  /// with bit `slot`, and only at a level above 1 or on a negative winding.
  Vec<char> mask;
  bool Delivers(size_t t, int slot) const {
    return mask.empty() || ((mask[t] >> slot) & 1) != 0;
  }
  /// How many times pair `slot` gets the point: 0, 1, or 2 at a saddle.
  int Deliveries(size_t t, int slot) const {
    if (!Delivers(t, slot)) return 0;
    return !mask.empty() && ((mask[t] >> (slot + 3)) & 1) != 0 ? 2 : 1;
  }
  /// Pairs whose segment ends at a corner the two faces share, where a triple
  /// point splits it and the piece at the corner is NOT kept. The corner owes
  /// such a pair no end (`ChargeSharedVertexSegmentEnds`).
  std::set<std::pair<int, int>> cornerPieceDropped;
  /// False when one of this producer's THREE named assertions failed -
  /// `kTriplePointOnAllThreeSegments`, `kTriplePointRetentionAgrees` or
  /// `kSegmentWalkArrives`, each asserted at its own site below. The driver
  /// folds this into its own flag rather than publishing a solid built from a
  /// crossing set it cannot reconcile. It is a bare bool because the identity
  /// of which one failed is carried by the assertion, not by this field.
  bool consistent = true;
};

// Find them. `selfX` must be `SelfIntersect12(in)` for the SAME mesh, and
// `windingOutside[k]` must be, for crossing `k`, the winding of everything
// EXCEPT the two sheets meeting at it - which is what the driver's edge walk
// already brackets, `min(winding, next)` at the step that decides `i12[k]`.
// Enforcement tier: DOCUMENTED LIFECYCLE CONTRACT + REVIEW that the three
// arguments belong to one mesh; TESTS for everything the function decides.
TriplePoints SelfTriplePoints(const Manifold::Impl& in, const SelfParts& parts,
                              const Intersections& selfX,
                              const Vec<int>& windingOutside,
                              const EdgePairEvents& edgePairState,
                              const CoplanarFusion& fusion, int level) {
  ZoneScoped;
  TriplePoints out;
  // THE OUTSIDE WINDING OF A RETAINED PIECE. A piece of a face-pair segment
  // bounds `{w >= level}` where the winding outside both of its sheets is
  // `level - 1` (a concave crease) or `level - 2` (a convex one; the walk's
  // `kept` below). At level 1 on a non-negative winding only the first
  // occurs, and it is 0.
  const int outsideWinding = level - 1;
  if (selfX.p1q2.size() + selfX.edgePair.size() < 2) return out;

  std::vector<std::pair<std::pair<int, int>, int>> rows;
  std::vector<SegmentPoint> points;
  const std::vector<FacePairSegment> segments = BuildSegmentIndex(
      in, parts, selfX, windingOutside, edgePairState, points, rows);
  if (segments.size() < 2) return out;

  // The per-owner-face index: each segment is listed under both its faces.
  // MEASURED, and this is the whole reason the scan is affordable: the pair
  // count is `sum over F of C(deg F, 2)`, which follows the LENGTH OF THE
  // INTERSECTION CURVE rather than the mesh - 1,298 on two spheres at 65,536
  // triangles, against 393,828 for an ungrouped scan of the same segments.
  std::vector<std::pair<int, int>> byFace;
  byFace.reserve(2 * segments.size());
  for (size_t s = 0; s < segments.size(); ++s) {
    byFace.push_back({segments[s].faces[0], static_cast<int>(s)});
    byFace.push_back({segments[s].faces[1], static_cast<int>(s)});
  }
  std::sort(byFace.begin(), byFace.end());

  // STEP 2 and STEP 3 - the candidate scan, per owner face, decided by four
  // side signs. The crossing is proper when each segment's two ends are
  // STRICTLY on opposite sides of the other's plane, which was
  // `IsProperOpenCrossing`'s rule in the b3 chain - that decision SHAPE is what
  // this reused from it. The b3 chain was deleted on 2026-08-07, so this is now
  // the rule's only implementation; the shape is in git if the derivation is
  // wanted.
  std::vector<std::array<int, 3>> candidates;
  {
    size_t i = 0;
    while (i < byFace.size()) {
      size_t j = i;
      while (j < byFace.size() && byFace[j].first == byFace[i].first) ++j;
      const int owner = byFace[i].first;
      for (size_t p = i; p < j; ++p)
        for (size_t q = p + 1; q < j; ++q) {
          const FacePairSegment& sg = segments[byFace[p].second];
          const FacePairSegment& sh = segments[byFace[q].second];
          const int g = sg.faces[0] == owner ? sg.faces[1] : sg.faces[0];
          const int h = sh.faces[0] == owner ? sh.faces[1] : sh.faces[0];
          if (g == h) continue;
          if (ShareARawCrossing(rows, points, sg, sh)) continue;
          // `W == 0` - the three planes share a line, or two of them are
          // parallel - is a DECIDED CONVENTION (no point), not a refusal. It
          // is the SoS slot, and it is the same degree-6 plane-triple sign the
          // record already names as the deciding quantity.
          //
          // THROUGH `PlaneTripleDet` SO THAT "THE SAME W" IS TRUE. This test
          // and the divide below used to be two spellings of one number, and
          // the pair that this one accepts is the pair that one divides by.
          const double w = PlaneTripleDet(in.faceNormal_[owner],
                                          in.faceNormal_[g], in.faceNormal_[h]);
          if (w == 0.0) continue;
          // A ZERO IS THE POINT LANDING ON THE SEGMENT'S OWN END, AND IT IS
          // ADMITTED. It used to be a rejection alongside `a0 == a1`, on the
          // belief that a triple point lies in the OPEN interior of each of
          // its three face-pair segments. IT DOES NOT HAVE TO. When a SOURCE
          // EDGE of one of the three faces runs exactly through the
          // three-plane meet, that face's triangle ENDS at the point: its two
          // segments are both clipped there and they meet in a V rather than
          // crossing in an X. MEASURED at `dyadic.99` - cube A's `x = 2` quad
          // is triangulated by the diagonal `y + z = 2`, the other two planes
          // are `y = 1` and `z = 1`, and `1 + 1 = 2` exactly, so the diagonal
          // runs through `(2,1,1)`; the scan read `a1 = 0` in all three owner
          // spellings and the point got no producer, leaving three odd lists
          // at `kFacePairSegmentParity`. `dyadic.111` is the same identity on
          // the `z = 2` quad.
          //
          // `a0 == a1` STILL REJECTS, and it now also rejects `a0 == a1 == 0`
          // - a segment lying IN the third plane, which `w != 0` above has
          // already excluded, so this is belt and braces rather than a second
          // decision.
          //
          // THE TWO-SHEET V IS STILL REJECTED, BY THE TEST THAT ALREADY DOES
          // IT. `ShareARawCrossing` runs BEFORE these four signs and is
          // structural. Where the intersection curve on `owner` passes from
          // `g` to its edge-neighbour `h`, the shared point is where `owner`
          // cuts the source edge `g` and `h` have in common - ONE crossing
          // record, which the two-face rule delivers to BOTH pairs, so it is a
          // raw crossing of both segments and the indices match. In the
          // three-sheet case the shared POSITION carries TWO DIFFERENT
          // crossing indices, one source edge of `owner` against each of the
          // other two planes (`dyadic.99`: halfedge 64 against face 24 and
          // against face 27), so no index is shared and the signs decide.
          // FALSIFIER, and it is named rather than constructed: a two-sheet V
          // whose shared point is named by two different crossing indices.
          // That needs the record on `g`/`h`'s shared edge NOT to be delivered
          // to both pairs, which happens only when the point also lands on a
          // halfedge of `owner` - a GRAZE, where `AppendRowDelivery` names a
          // different pair of pairs. Such a candidate meets the SECOND line of
          // defence below: it needs `findSegment(g, h)` to exist, and two
          // faces sharing a source edge get a `{g,h}` key from no crossing at
          // all, so it stops at `kTriplePointOnAllThreeSegments`.
          const CrossingSide a0 =
              CrossingSideAgainst(in, selfX, points[sg.lo], h);
          const CrossingSide a1 =
              CrossingSideAgainst(in, selfX, points[sg.hi], h);
          if (!a0.decided || !a1.decided || a0.sign == a1.sign) continue;
          const CrossingSide b0 =
              CrossingSideAgainst(in, selfX, points[sh.lo], g);
          const CrossingSide b1 =
              CrossingSideAgainst(in, selfX, points[sh.hi], g);
          if (!b0.decided || !b1.decided || b0.sign == b1.sign) continue;
          std::array<int, 3> key = {owner, g, h};
          std::sort(key.begin(), key.end());
          candidates.push_back(key);
        }
      i = j;
    }
  }
  // K3 - sorting the three source face indices IS the rule's whole content, so
  // the three owner spellings of one point collapse to one construction and
  // one position here. This is that rule reused, not a second identity.
  std::sort(candidates.begin(), candidates.end());
  candidates.erase(std::unique(candidates.begin(), candidates.end()),
                   candidates.end());
  if (candidates.empty()) return out;

  // STEP 4 - one point per sorted triple, from the three planes. Symmetric in
  // the three faces up to sign, so the sorted triple gives one position.
  std::vector<vec3> pos(candidates.size());
  for (size_t c = 0; c < candidates.size(); ++c) {
    const int f = candidates[c][0], g = candidates[c][1], h = candidates[c][2];
    const vec3 nF = in.faceNormal_[f], nG = in.faceNormal_[g],
               nH = in.faceNormal_[h];
    const double dF = la::dot(nF, in.vertPos_[in.halfedge_.Start(3 * f)]);
    const double dG = la::dot(nG, in.vertPos_[in.halfedge_.Start(3 * g)]);
    const double dH = la::dot(nH, in.vertPos_[in.halfedge_.Start(3 * h)]);
    // THE SAME `w` THE SCAN TESTED, not a second spelling of it - the scan is
    // what certifies this divisor nonzero, and it could only do that when both
    // sites evaluate one expression. See `PlaneTripleDet`.
    const double w = PlaneTripleDet(nF, nG, nH);
    pos[c] = (dF * la::cross(nG, nH) + dG * la::cross(nH, nF) +
              dH * la::cross(nF, nG)) /
             w;
  }

  // Which triple points sit on which segment. A point lies on all THREE of its
  // face pairs, which is why supplying it keeps every parity count even.
  auto findSegment = [&](int a, int b) -> int {
    const std::array<int, 2> key = {a, b};
    size_t lo = 0, hi = segments.size();
    while (lo < hi) {
      const size_t mid = (lo + hi) / 2;
      if (segments[mid].faces < key)
        lo = mid + 1;
      else
        hi = mid;
    }
    return lo < segments.size() && segments[lo].faces == key
               ? static_cast<int>(lo)
               : -1;
  };
  std::vector<std::pair<int, int>> onSegment;  // (segment, candidate)
  onSegment.reserve(3 * candidates.size());
  std::vector<char> unplaceable(candidates.size(), 0);
  for (size_t c = 0; c < candidates.size(); ++c) {
    const int s01 = findSegment(candidates[c][0], candidates[c][1]);
    const int s02 = findSegment(candidates[c][0], candidates[c][2]);
    const int s12 = findSegment(candidates[c][1], candidates[c][2]);
    // A triple point whose third segment is not in the index - it has no raw
    // crossing at all, or all of its crossings are at one position - cannot be
    // placed on all three of its lists, and emitting it on two would break the
    // very parity it exists to restore. That segment's own ends are already
    // missing for a DIFFERENT reason (a vertex-on-face incidence, TRACE-ARM.md
    // section 2), which is not this producer's to supply, so the honest answer
    // is the failed assertion the parity arm was going to reach anyway.
    const bool onAllThree = s01 >= 0 && s02 >= 0 && s12 >= 0;
    if (!onAllThree) {
      // IS THE MISSING SEGMENT A DEFECT, OR IS THIS NOT A TRIPLE POINT AT ALL?
      // It depends on which kind of candidate this is, and the candidate scan
      // cannot tell them apart because the difference is about the THIRD pair,
      // which it never looks at.
      //
      //   * A point in the OPEN INTERIOR of two of its segments is a place
      //     where three SHEETS genuinely cross, so the third pair must carry an
      //     arc and a missing segment is the DEFECT this claim names.
      //   * A point at an END is only a candidate. Three PLANES meet there and
      //     two of the three segments reach it, but the third pair can be two
      //     faces of ONE shell meeting at a shared vertex or edge - two sheets,
      //     not three, and no arc on that pair at all. MEASURED at
      //     `cop.flip.same.x`, which is two boxes: `{8,11,15}` at `(2,1,1)`,
      //     where 11 and 15 are the inner box's `y = 1` and `z = 1` walls
      //     meeting at its corner and 8 is the outer box's `x = 2` wall.
      //     `findSegment(11, 15)` is `-1` because no crossing can name a pair
      //     of faces that share source geometry, and that `-1` IS the answer.
      //
      // `ShareARawCrossing` catches this configuration only when the shared
      // point is interior to a shared EDGE - then one record names both pairs.
      // At a shared VERTEX the two segments end at two DIFFERENT crossings, so
      // it does not, and `findSegment` is what separates them.
      //
      // NOTHING GOES SILENT BY REJECTING: if a real triple point at an end
      // ever loses its third segment, its three arcs still need three ends and
      // the parity arm reports the shortfall.
      const auto touchesEnd = [&](int s, int third) {
        return s >= 0 &&
               (CrossingSideAgainst(in, selfX, points[segments[s].lo], third)
                    .OnPlane() ||
                CrossingSideAgainst(in, selfX, points[segments[s].hi], third)
                    .OnPlane());
      };
      const bool atAnEnd = touchesEnd(s01, candidates[c][2]) ||
                           touchesEnd(s02, candidates[c][1]) ||
                           touchesEnd(s12, candidates[c][0]);
      unplaceable[c] = 1;
      // NO RECORD NAMES THE THIRD PAIR: THE KERNEL DECIDED THOSE TWO FACES DO
      // NOT CROSS, and the four side signs that made this a candidate were read
      // inside its tie tolerance. The signs are of INPUT heights; the records
      // are the kernels' decisions under the move, and the records are the
      // authority. MEASURED on the three poses this raised on: `gyroid.self`
      // (faces 2893 and 10323 coplanar to 1e-13, their two segments on face
      // 3032 apart along one line), `tet.self` (545 and 562, coplanar to 1e-13
      // and sharing v280) and `sponge3.quarter` (3647 and 3652, sharing v1299,
      // whose segments end at one position named by two records of edge 10971).
      //
      // WHAT STILL FAILS. A pair with a record but no segment has lost an end
      // (`bridge.boxes`: the other end is a vertex the two faces share, which
      // no record names). And with no record, a triple whose segment ends all
      // clear the third plane by more than the tolerance is a crossing the
      // kernel missed, not a tie.
      const auto pairHasRecord = [&](int a, int b) {
        const std::pair<int, int> key(a, b);
        const auto it = std::lower_bound(
            rows.begin(), rows.end(), key,
            [](const auto& row, const auto& k) { return row.first < k; });
        return it != rows.end() && it->first == key;
      };
      const auto tiedAtAnEnd = [&](int s, int third) {
        if (s < 0) return false;
        for (const int p : {segments[s].lo, segments[s].hi})
          if (std::abs(PlaneHeight(in, third, points[p].pos)) <= in.epsilon_)
            return true;
        return false;
      };
      const bool kernelSaysApart =
          (s01 >= 0 || !pairHasRecord(candidates[c][0], candidates[c][1])) &&
          (s02 >= 0 || !pairHasRecord(candidates[c][0], candidates[c][2])) &&
          (s12 >= 0 || !pairHasRecord(candidates[c][1], candidates[c][2])) &&
          (tiedAtAnEnd(s01, candidates[c][2]) ||
           tiedAtAnEnd(s02, candidates[c][1]) ||
           tiedAtAnEnd(s12, candidates[c][0]));
      const bool notATriple = atAnEnd || kernelSaysApart;
      DEBUG_ASSERT(notATriple, topologyErr,
                   "kTriplePointOnAllThreeSegments: a triple point INTERIOR to "
                   "two of its face-pair segments lies on all three of them, "
                   "so all three are in the segment index");
      if (!notATriple) out.consistent = false;
      continue;
    }
    onSegment.push_back({s01, static_cast<int>(c)});
    onSegment.push_back({s02, static_cast<int>(c)});
    onSegment.push_back({s12, static_cast<int>(c)});
  }
  std::sort(onSegment.begin(), onSegment.end());

  // STEP 5 - RETENTION, by the walk this driver already runs, one segment at a
  // time.
  //
  // Along a face-pair segment the only quantity that changes is the winding of
  // everything EXCEPT the two faces meeting on it, and it changes only where a
  // THIRD sheet crosses - which is a triple point. So the walk is the edge
  // walk's, with three substitutions:
  //
  //   * THE SEED is `windingOutside` at the segment's extreme crossing. That
  //     is the same quantity: at a segment endpoint the sheets through the
  //     point are the cut edge's wedge and the cut face, and the winding
  //     outside all of them is what the point just inside the segment sees
  //     (approaching the endpoint the companion point stays on the segment's
  //     own side of the wedge, so the limit is the outside region).
  //   * THE STEP is `-sign(dot(t, nH))` for traversal direction `t`, the same
  //     `W` sign already computed above - crossing an oriented sheet along its
  //     normal decreases the winding by one.
  //   * ARRIVING at the other extreme's recorded value is a RECONCILIATION,
  //     not a second derivation: the two ends come from the edge walk and the
  //     steps from face normals.
  //
  // AND THE SEED'S ARGUMENT HAS A SCOPE ITS OWN SENTENCE NAMES: "the sheets
  // through the point are the cut edge's wedge and the cut face". WHERE THE
  // END IS A TRIPLE POINT A THIRD SHEET PASSES THROUGH IT, and
  // `windingOutside[k]` counts that third sheet - it is `min(before, after)`
  // taken along the SOURCE EDGE, so it records the third sheet's contribution
  // on whichever side of the edge the smaller value fell, which is not a fact
  // about this carrier at all. MEASURED at `dyadic.99`, crossing `k21` at
  // `(2,1,1)`: `windingOutside == 1`, while the piece of `{20,24}` running up
  // to it has winding 0 and the piece of `{21,24}` running away from it has 1.
  // ONE NUMBER, TWO SEGMENTS, AND IT IS RIGHT FOR ONE OF THEM. So a
  // triple-point end CANNOT ANCHOR THE WALK, and the walk is anchored at the
  // other end instead.
  //
  // A TRIPLE POINT THAT IS AN END IS ALSO NOT A STEP. It BOUNDS the segment;
  // the segment has only one side of it, so nothing inside the segment
  // changes there. What it still owes its pair is whether the piece it bounds
  // is RETAINED, and which end of that piece it is.
  //
  // WHICH END, IF EITHER, A TRIPLE POINT IS, IS DECIDED BY THE SAME SIGN THE
  // CANDIDATE SCAN TOOK. `CrossingSideAgainst(k, third)` is zero exactly when
  // raw crossing `k` lies on the third face's plane, and a crossing on this
  // carrier that lies on the third plane IS the triple point. No two
  // constructed positions are compared, so nothing here depends on a
  // three-plane meet and an edge-plane crossing rounding to the same bits.
  //
  // `isStart` is ABSOLUTE, not relative to the traversal: at a CONCAVE crease
  // the halfedge of segment `{A,B}` inside face A runs along `nB x nA`,
  // because face A's retained side is the one `nB` points to and a CCW
  // boundary keeps the interior on the left; at a CONVEX crease A keeps the
  // other side and the halfedge runs the other way (`runsForward` in the
  // walk). So a point starts a piece exactly when the retained
  // run extends from it along that direction. PairUp then sorts by its own
  // axis, which works for either sign of the traversal. At an END the retained
  // run is the segment's own side, so the point starts it exactly when the
  // halfedge direction points INTO the segment.
  //
  // RETENTION IS PER PAIR ONCE AN END IS INVOLVED, AND THAT IS THE MECHANISM
  // THAT PICKS BETWEEN TWO COPLANAR TWINS. Where the source edge through the
  // point separates two coplanar triangles of ONE sheet, BOTH spellings of the
  // triple form - `dyadic.99` produces `{20,24,27}` and `{21,24,27}` at the
  // same position - and only one of them carries the retained arcs. Exactly
  // one of `{20,24}`/`{21,24}` can be retained, because the third sheet
  // crosses the carrier at the point and only one side of it is outside; same
  // for `{20,27}`/`{21,27}`. So requiring ALL THREE pairs to be retained emits
  // at most one of the two, never both.
  //
  // DECLARED GAP, with its input: when the two carriers pick DIFFERENT
  // triangles of the split sheet, the three keys are not the three pairs of
  // any face triple and `TriplePoints` cannot express the point. Neither
  // spelling is emitted, the point has no producer, and the pose fails
  // `kFacePairSegmentParity` exactly as it does today. The input is three
  // boxes in `dyadic.99`'s configuration with B below `z = 1` instead of
  // above: the retained arcs would be `{21,24}` and `{20,27}`.
  // How many times each point is an end of a kept piece of each of its three
  // segments: 0, 1, or 2 at a saddle (see the walk below).
  std::vector<std::array<char, 3>> owed(candidates.size(), {0, 0, 0});
  std::vector<std::array<char, 3>> starts(candidates.size(), {0, 0, 0});
  // The bracket each INTERIOR placement read, and which slots were interior.
  // Only the all-interior candidates owe `kTriplePointRetentionAgrees` - that
  // claim is about a point in the relative interior of all three segments,
  // which is the configuration it was written for.
  std::vector<std::array<int, 3>> bracket(candidates.size(), {0, 0, 0});
  std::vector<char> interiorSlots(candidates.size(), 0);
  // A bitmask of the three pair slots this point has been walked on. It is
  // the structural check that a retained point reaches all three of its lists
  // - the two-state partition this code needs, with no silent third state.
  std::vector<char> placed(candidates.size(), 0);
  std::vector<std::pair<double, int>> along;
  std::vector<int> atLo, atHi;
  size_t i = 0;
  while (i < onSegment.size()) {
    size_t j = i;
    while (j < onSegment.size() && onSegment[j].first == onSegment[i].first)
      ++j;
    const FacePairSegment& seg = segments[onSegment[i].first];
    const int axis = seg.axis;
    // Which of this point's three faces is NOT one of this segment's two, and
    // which of its three pair slots this segment is.
    const auto thirdOf = [&](int c) {
      const std::array<int, 3>& tri = candidates[c];
      return (tri[0] != seg.faces[0] && tri[0] != seg.faces[1])   ? tri[0]
             : (tri[1] != seg.faces[0] && tri[1] != seg.faces[1]) ? tri[1]
                                                                  : tri[2];
    };
    const auto slotOf = [&](int c) {
      const std::array<int, 3>& tri = candidates[c];
      return seg.faces[0] == tri[0] ? (seg.faces[1] == tri[1] ? 0 : 1) : 2;
    };
    atLo.clear();
    atHi.clear();
    along.clear();
    for (size_t r = i; r < j; ++r) {
      const int c = onSegment[r].second;
      const int third = thirdOf(c);
      if (CrossingSideAgainst(in, selfX, points[seg.lo], third).OnPlane())
        atLo.push_back(c);
      else if (CrossingSideAgainst(in, selfX, points[seg.hi], third).OnPlane())
        atHi.push_back(c);
      else
        along.push_back({pos[c][axis], c});
    }
    std::sort(along.begin(), along.end());

    const vec3 dir =
        la::cross(in.faceNormal_[seg.faces[0]], in.faceNormal_[seg.faces[1]]);
    // `dir` is parallel to the carrier and the axis is the carrier's longest
    // extent, so `forward` is zero only for a segment with no extent - which
    // `BuildSegmentIndex` has already dropped. That argument is about the
    // GEOMETRY and `dir[axis]` is a rounded binary64 difference of products,
    // so it is a claim about the exact value standing in for a claim about the
    // evaluation; `dir` comes from two tolerance-propagated `faceNormal_`, and
    // no spelling repairs that. It is the same class the
    // named limit at `SourceNormal` belongs to, at a site where the code's
    // own reasoning already says the answer cannot be zero.
    // The traversal direction is
    // `dir * forward`, and the halfedge inside `faces[0]` runs along
    // `n1 x n0 == -dir`, so the retained run extends AFTER a point in
    // traversal order exactly when `forward` is negative.
    const int forward = SignOf(dir[axis]);
    const bool startIsAfter = forward < 0;

    // A PIECE IS AN EDGE OF THE ANSWER AT A CONCAVE CREASE AND AT A CONVEX
    // ONE, AND THE TWO RUN OPPOSITE WAYS. The four quadrants around a piece
    // whose outside winding is `o` read `o, o+1, o+1, o+2`. At `o == level-1`
    // three are in `{w >= level}`, a CONCAVE crease; at `o == level-2` one
    // is, a CONVEX crease; any other `o` has zero, two (one flat sheet) or
    // four in, and no edge. Face A keeps the half where its own outside
    // winding is `level - 1`: in FRONT of B at a concave crease (the side
    // `nB` points to, which is where the `nB x nA` above comes from) and
    // BEHIND it at a convex one, so there the halfedge runs along `nA x nB`
    // instead. At level 1 on a non-negative winding `o >= 0`, so every crease
    // is concave and these two lambdas are the old `== outsideWinding` and
    // `startIsAfter`.
    //
    // THE CONVEX READING NEEDS AN ANCHORED WALK. The integers are the true
    // outside windings only when the walk is seeded at a clean end (an end
    // with no triple point on it); a triple-point end's `windingOutside` can
    // be off by one for this carrier (see the seed paragraph below). With
    // neither end clean the walk runs on that seed, and a value one too low
    // would read as a convex crease - kept and flipped - on an input that has
    // none. So an unanchored walk keeps the concave crease alone.
    bool anchored = true;
    const auto kept = [&](int o) {
      return o == outsideWinding || (anchored && o == outsideWinding - 1);
    };
    // Whether a kept piece's halfedge runs along the traversal. A zero
    // `forward` runs nowhere, at either kind of crease.
    const auto runsForward = [&](int o) {
      return o == outsideWinding ? forward < 0 : forward > 0;
    };

    // ZERO-CROSS CONVENTION. If all three components of the rounded direction
    // cross are zero, `forward` is zero, `startIsAfter` is false, and every
    // triple step below is zero. The walk then reaches the existing arrival
    // reconciliation, which either accepts the zero-step profile or marks the
    // crossing set inconsistent for pass-through. This is deliberate inherited
    // total behaviour. No frame, tolerance, epsilon, snap, or recentering is
    // introduced to manufacture a direction the binary64 evaluation did not
    // produce.

    // Crossing an oriented sheet along its normal decreases the winding by
    // one. This is the same plane-triple determinant `W` the candidate scan
    // already found nonzero, so this step is never zero - and that sentence
    // is only TRUE because both sites now evaluate `PlaneTripleDet`. Spelled
    // as `dot(dir, n[third])` it was a DIFFERENT expression for the same
    // number, zero on a measured witness where the scan's was not
    // (`PlaneTripleDet`'s own comment carries it), and a zero step leaves
    // the winding unmoved and the walk short of its arrival.
    const auto stepAt = [&](int c) {
      return -forward * SignOf(PlaneTripleDet(in.faceNormal_[seg.faces[0]],
                                              in.faceNormal_[seg.faces[1]],
                                              in.faceNormal_[thirdOf(c)]));
    };
    // TWO PLACEMENTS THAT ARE ONE CROSSING OF THIS CARRIER. The winding along
    // a carrier changes once per SHEET it passes through, and where the
    // source edge through a triple point separates two COPLANAR triangles of
    // one sheet, both spellings of the triple land on the third pair's segment
    // at the same place. Stepping twice counts one sheet twice - measured on
    // `dyadic.99`'s `{24,27}`, where the walk ran `1 -> 0 -> -1` against a
    // recorded arrival of 0.
    //
    // THE TEST IS EXACT AND ITS TWO FAILURE DIRECTIONS ARE BOTH THE OLD
    // BEHAVIOUR. Bit-identical constructed positions plus a bit-identical
    // third-face normal say the carrier meets the SAME PLANE at the SAME
    // POINT, which is one crossing by definition - no rounded coincidence is
    // being read as an identity. A genuine four-fold point, where two
    // DIFFERENT sheets cross this carrier at one place, has different normals
    // and is never collapsed. Two coplanar twins whose stored normals differ
    // in a bit are not collapsed either, and that pose steps twice and fails
    // `kSegmentWalkArrives` exactly as it does today. MEASURED at `dyadic.99`:
    // faces 20 and 21 both carry `(0x1p+0, 0, 0)` and both spellings
    // construct `(0x1p+1, 0x1p+0, 0x1p+0)`.
    const auto sameEvent = [&](int a, int b) {
      return pos[a] == pos[b] &&
             in.faceNormal_[thirdOf(a)] == in.faceNormal_[thirdOf(b)];
    };

    // THE ANCHOR. An end carrying a triple point cannot supply one (see
    // above).
    // Nor can a shared corner, which records no winding.
    const bool loIsCorner = points[seg.lo].IsCorner();
    const bool hiIsCorner = points[seg.hi].IsCorner();
    const bool loCanAnchor = atLo.empty() && !loIsCorner;
    const bool hiCanAnchor = atHi.empty() && !hiIsCorner;
    anchored = loCanAnchor || hiCanAnchor;

    // Seed at the clean end. Seeding at `hi` means running the interior steps
    // backwards, which is the one subtraction below rather than a second loop.
    int total = 0;
    for (size_t e = 0; e < along.size(); ++e)
      if (e == 0 || !sameEvent(along[e - 1].second, along[e].second))
        total += stepAt(along[e].second);
    int winding = loIsCorner || (!loCanAnchor && hiCanAnchor)
                      ? points[seg.hi].windingOutside - total
                      : points[seg.lo].windingOutside;

    const auto dropCorner = [&](bool isCorner) {
      if (isCorner && !kept(winding))
        out.cornerPieceDropped.insert({seg.faces[0], seg.faces[1]});
    };
    dropCorner(loIsCorner);

    // The points AT `lo`. The segment lies entirely on their `after` side, so
    // the piece they bound is the first one and they start it exactly when the
    // halfedge direction runs that way.
    for (const int c : atLo) {
      const int slot = slotOf(c);
      owed[c][slot] = static_cast<char>(kept(winding) ? 1 : 0);
      starts[c][slot] = static_cast<char>(runsForward(winding));
      placed[c] |= static_cast<char>(1 << slot);
    }

    size_t e = 0;
    while (e < along.size()) {
      size_t f = e + 1;
      while (f < along.size() &&
             sameEvent(along[f - 1].second, along[f].second))
        ++f;
      const int next = winding + stepAt(along[e].second);
      const int low = std::min(winding, next);
      // HOW MANY KEPT PIECES THE POINT BOUNDS, AND WHETHER IT STARTS THEM. The
      // piece before it reads `winding` and the piece after it `next`. At a
      // CORNER one of the two is kept and the point is owed once. At a SADDLE
      // (`low == level - 2`, four octants of eight in) BOTH are kept, one
      // convex and one concave, so they run opposite ways and the point starts
      // both or ends both: it is owed TWICE with ONE flag, and `PairUp` pairs
      // `[p, p]` against the two far ends in either axis direction.
      //
      // A STRETCH OF ZERO LENGTH IS NOT A PIECE. Where two DIFFERENT third
      // sheets cross the carrier at one position (a point of four or more
      // sheets, `sameEvent` false between them), the stretch between their
      // events has no length, so only the piece before the first event at
      // that position and the piece after the last one can be kept - the
      // same rule `cancelZeroLengthPieces` applies to an edge's records.
      // MEASURED: the three-box shell with a box whose bottom lies in A's top
      // plane through the corner reaches this (two events at one position on
      // one carrier), and fails `kTriplePointRetentionAgrees` before any
      // delivery is counted, at every level; no committed pose reaches it.
      //
      // A ZERO STEP (only at a zero `forward`, the convention above, where
      // `next == winding`) is not a winding event, so nothing about two
      // pieces can be read from it: the point is owed once where the walk's
      // value is the concave crease's, and carries the concave flag.
      const bool firstHere =
          e == 0 || !(pos[along[e - 1].second] == pos[along[e].second]);
      const bool lastHere = f == along.size() ||
                            !(pos[along[f - 1].second] == pos[along[f].second]);
      const bool before = firstHere && kept(winding);
      const bool after = lastHere && kept(next);
      const bool step = next != winding;
      const char nOwed =
          step ? static_cast<char>((before ? 1 : 0) + (after ? 1 : 0))
               : static_cast<char>(low == outsideWinding);
      const bool isStart = !step   ? (startIsAfter ? next == outsideWinding
                                                   : winding == outsideWinding)
                           : after ? runsForward(next)
                                   : !runsForward(winding);
      // Two kept pieces either side of a nonzero step differ by one in `o`, so
      // one is concave and one convex and `runsForward` reads `forward < 0`
      // for one and `forward > 0` for the other, with `forward != 0`. So the
      // two flags agree by arithmetic, and nothing reaches this assertion.
      DEBUG_ASSERT(nOwed < 2 || runsForward(next) == !runsForward(winding),
                   logicErr,
                   "a saddle's two kept pieces either side of it run opposite "
                   "ways, so the point it is owed twice carries one flag");
      for (size_t x = e; x < f; ++x) {
        const int c = along[x].second;
        const int slot = slotOf(c);
        owed[c][slot] = nOwed;
        bracket[c][slot] = low;
        interiorSlots[c] |= static_cast<char>(1 << slot);
        starts[c][slot] = static_cast<char>(isStart);
        placed[c] |= static_cast<char>(1 << slot);
      }
      winding = next;
      e = f;
    }

    dropCorner(hiIsCorner);

    // The points AT `hi`, the mirror of the `lo` block: the piece they bound
    // is the last one.
    for (const int c : atHi) {
      const int slot = slotOf(c);
      owed[c][slot] = static_cast<char>(kept(winding) ? 1 : 0);
      starts[c][slot] = static_cast<char>(!runsForward(winding));
      placed[c] |= static_cast<char>(1 << slot);
    }

    // THE RECONCILIATION EXISTS WHEN THE TWO ENDS ARE TWO INDEPENDENT ANCHORS.
    // With ONE clean end there is one anchor and nothing to reconcile: seeded
    // at `lo` the target is unavailable, seeded at `hi` the arrival is true by
    // construction. With NEITHER clean there is no anchor at all, and the
    // check runs on the old seed and target so the failure still surfaces. A
    // shared corner records nothing to compare.
    if (loCanAnchor == hiCanAnchor && !loIsCorner && !hiIsCorner) {
      const bool arrived = winding == points[seg.hi].windingOutside;
      DEBUG_ASSERT(arrived, logicErr,
                   "kSegmentWalkArrives: a walk along a face-pair segment, "
                   "seeded at one end's windingOutside and stepped by each "
                   "triple point, arrives at the value the other end recorded");
      if (!arrived) out.consistent = false;
    }
    i = j;
  }

  // The three segments through one point must agree about whether it is
  // retained, because retention is a property of the POINT: the winding of
  // everything except its own three sheets. Disagreement means the crossing
  // set cannot be reconciled.
  //
  // SCOPED TO THE POINTS THAT ARE INTERIOR TO ALL THREE SEGMENTS, which is
  // the configuration the claim is true of. Where the point is an END of one
  // of its segments the answer is a property of the PAIR - the segment has
  // only one side of the point, and the two coplanar twins differ in exactly
  // that answer - so disagreement is the mechanism above and not a defect.
  for (size_t c = 0; c < candidates.size(); ++c) {
    if (interiorSlots[c] != 7) continue;
    const bool agrees =
        bracket[c][0] == bracket[c][1] && bracket[c][1] == bracket[c][2];
    DEBUG_ASSERT(agrees, logicErr,
                 "kTriplePointRetentionAgrees: the three segment walks "
                 "through one triple point bracket the same winding, "
                 "because retention is a property of the point");
    if (!agrees) out.consistent = false;
  }

  // WHICH PAIRS THE POINT DELIVERS TO - THE RETAINED ONES, AND NOT ONLY WHEN
  // ALL THREE BELONG TO ONE FACE TRIPLE.
  //
  // The rule here used to be "emit `c` when all three of its pairs are
  // retained, otherwise nothing", and the paragraph above the retention walk
  // named its gap: where the retained arcs pick DIFFERENT triangles of a split
  // sheet the three keys are not the three pairs of any face triple, so
  // neither spelling was emitted and the point had no producer at all.
  //
  // MEASURED at `dyadic.144` - three `Cube(2)`s at `[0,2]^3`, `+(0.75,0.25,1)`
  // and `+(0.25,1,0.75)`, with no two faces of the pose coincident anywhere.
  // The three planes `x = 2`, `z = 1` and `y = 1` meet at `(2,1,1)`, and each
  // of those three squares is triangulated by a diagonal running exactly
  // through it (`y + z = 2`, `x + y = 3`, `x + z = 3`, the quarter-grid
  // identities). SIX faces meet at the point, the outside is ONE octant, and
  // its corner's three arcs are `{6,18}`, `{18,19}` and `{22,28}` - FIVE
  // faces. The scan finds `{6,18,19}` retaining two of them and `{20,22,28}`
  // retaining the third, so the all-three rule emitted neither and the pose
  // failed `kSourceEdgeParity`. `dyadic.156` and `dyadic.234` are the same
  // configuration.
  //
  // THE MASK IS WHAT THE RECORD WAS MISSING, and the identity is unchanged: K3
  // still names the record and the pairs are still its three sorted pairs.
  // What changes is that the DEDUPLICATION is by (position, pair) rather than
  // by triple, because two coplanar-twin spellings of one point can both
  // retain the SAME pair - `dyadic.99` emits `{20,24,27}` with all three and
  // `{21,24,27}` retaining `{24,27}`, which is one arc named twice. The first
  // spelling wins, and the candidates are sorted, so where the all-three rule
  // emitted anything at all this emits the same record: the committed answer
  // for every pose that already resolved is unchanged.
  std::set<std::tuple<double, double, double, int, int>> claimed;
  for (size_t c = 0; c < candidates.size(); ++c) {
    if (unplaceable[c] || placed[c] != 7) continue;
    char m = 0;
    for (int slot = 0; slot < 3; ++slot) {
      if (owed[c][slot] == 0) continue;
      const int a = candidates[c][slot == 2 ? 1 : 0];
      const int b = candidates[c][slot == 0 ? 1 : 2];
      if (!claimed.insert({pos[c].x, pos[c].y, pos[c].z, a, b}).second)
        continue;
      m |= static_cast<char>(1 << slot);
      if (owed[c][slot] == 2) m |= static_cast<char>(1 << (slot + 3));
    }
    if (m == 0) continue;
    out.faces.push_back(candidates[c]);
    out.pos.push_back(pos[c]);
    out.isStart.push_back(starts[c]);
    out.mask.push_back(m);
  }
  return out;
}

// ---------------------------------------------------------------------------
// THE GRAZE - WHICH FACE PAIRS A CROSSING'S POINT BOUNDS.
//
// `AddNewEdgeVerts` hands every crossing row's point to BOTH faces
// of its source edge, unconditionally. That is an ASSERTION - "this point
// bounds the retained piece of {tri(e), f} AND of {tri(Pair(e)), f}" - and
// nothing tested it. It is right for two operands, where `Intersect12`'s
// moves (`Moved::P` with its per-axis shift against `Moved::Q`) decide every
// tie so a crossing is never on the pierced face's boundary. With ONE operand
// the moves can be equal (a same-facing coincidence), and the point a row
// carries is the UNMOVED one, so a crossing can land exactly on an edge of the
// face it pierces - a GRAZE - and there the assertion is wrong in
// two directions at once: one of the two faces gets a point whose pair meets
// only AT that point, and one of the four pairs that does need it is named by
// no row at all.
//
// The answer is a per-row DELIVERY DECISION. Nothing here merges a key or
// moves a position; the point already exists and this changes only which
// `edgesNew` lists it joins. That is what makes every error here
// PARITY-VISIBLE (`kFacePairSegmentParity` counts the same lists) rather than
// silent, which is the opposite of the rewrite rule
// `HYBRID-COMMIT-ONCE-DESIGN.md` 2.3(d4) ruled out on 2026-08-05.
//
// Authority: `GRAZE-DESIGN.md` sections 1.2, 4.1 and 9.
// ---------------------------------------------------------------------------

// ONE ORDERING of the four-point coplanarity value: the signed volume
// `det[b-a, d-c, c-a]`, a degree-3 SIGN in the INPUT's own coordinates - the
// same class as the plane-triple `w` this file already takes in
// `PlaneTripleDet`,
// and the narrow use `[[certified-bounds-not-exact-oracles]]` admits
// ("structural facts about the INPUT"). It is never evaluated at a constructed
// point, which is the hazard `SelfTriplePoints`' construction block warns
// about.
//
// **THIS EXPRESSION IS NOT A FUNCTION OF THE FOUR POINTS AND MUST NOT BE
// CALLED ON ITS OWN.** It takes `a` as its origin and `c` as the second, and
// in binary64 the four orderings of one question are four different
// expressions that round differently. `LinesCoplanar` below is the one to
// call.
double LinesCoplanarOrdered(const vec3& a, const vec3& b, const vec3& c,
                            const vec3& d) {
  return la::dot(la::cross(b - a, d - c), c - a);
}

// Is the four-point set (a, b, c, d) coplanar? Four times the signed volume
// above, spelled so that the answer does not depend on WHICH endpoint of
// either line is the expression's origin.
//
// THE DEFECT THIS EXISTS TO KILL. `a` is whichever endpoint of the source edge
// comes first in halfedge order, and a mirror's Morton re-sort swaps it. On the
// four points of `reflex.ell.31` - `a = (0,0,2)`, `b = (0x1.5555555555556p+0,
// 0x1.5555555555555p+0, 2)`, `c = (0.5,0.5,2.5)`, `d = (0.5,0.5,0.5)` - the
// ordered form above reads `2.2204460492503131e-16` one way round and EXACTLY
// `0` the other. The exact value over the stored coordinates is `2^-52`: the
// part comes out of a boolean and carries `4/3`, so `b` misses `x == y` by one
// ulp and there is no incidence at all. The run that read `0` INVENTED a
// contact, which is the fourth recorded instance of one class - a rounded
// value treated as an exact structural fact.
//
// WHY THIS SPELLING IS INVARIANT, AND IT IS A PROPERTY OF IEEE-754 RATHER THAN
// OF THE GEOMETRY. Round-to-nearest-even is exactly sign-symmetric
// (`fl(x - y) == -fl(y - x)`), and multiplication and addition are exactly
// commutative; what is NOT exact is re-associating a sum. That gives a
// SUFFICIENT construction rule: an expression is origin-invariant IF swapping
// the origin maps its computation graph onto its own negation WITHOUT
// RE-ORDERING ANY SUM. It is stated as sufficient on purpose. It is NOT a
// characterisation, so do not read it as "exactly when" - exactly
// representable operands, redundant operations that cancel, and branched
// spellings are all invariant without satisfying it. Only the sufficient
// direction is needed to justify what is below.
//
// THIS SPELLING SATISFIES IT. Write the four ordered results as `X, Y, Z, W`;
// the function evaluates `(X - Y) - (Z - W)`. The `a/b` swap presents
// `(Y - X) - (W - Z)`, and the `c/d` swap presents `(Z - W) - (X - Y)`. Each
// ordered call is completed as a unit and the three outer subtractions are not
// re-ordered, so each swap returns the round-to-nearest negation at every step.
// FMA contraction INSIDE an ordered call is harmless for the same reason: it
// changes what `X, Y, Z, W` are, but each swap still permutes the SAME FOUR
// COMPLETED VALUES.
//
// THE CLAIM IS THE SAME ZERO VERDICT, NOT BITWISE NEGATION, and the difference
// falls exactly on the set this function exists to classify. When the two
// operands of a subtraction are equal, round-to-nearest gives `+0` BOTH WAYS
// round, so a zero output is `+0` under either swap: it compares equal to its
// own negation, and its sign bit is NOT the complement. Measured over 200,000
// quadruples, bit-negation fails on EVERY zero output - 14118/14118 at `-O0`
// and at `-ffp-contract=off` and 12411/12411 with contraction in the review's
// probe, 1931/1931 in an independently generated one - while the value
// negation and the `== 0.0` verdict agree 200000/200000. So the `!= 0.0` test
// below is a fact about the four points; a `memcmp` of the two results is not.
//
// ALL OF THIS ASSUMES THE COMPILER DOES NOT RE-ASSOCIATE THE THREE OUTER
// SUBTRACTIONS. That is a PRECONDITION ON THE BUILD, not a property of this
// source text, and it is DECLARED ONCE for the whole operator under "DECLARED
// ARITHMETIC" in `src/remove_overlaps3.h` - do not restate it per expression.
// Measured: Clang 18 at `-O2 -ffast-math -ffp-contract=off` flips this
// function's zero verdict on 5971 of 200,000 quadruples, while GCC 13.3 at the
// same flags flips none of them.
//
// WHY NOT ONE SYMMETRIC EXPRESSION - it was tried three ways and each one COSTS
// poses. A single evaluation `det[b-a, d-c, w]` is invariant only if `w` is,
// and the admissible `w` are `(c-a) + s(b-a) + t(d-c)`; invariance forces
// `s = -1/2, t = +1/2`, i.e. `midpoint(c,d) - midpoint(a,b)`. That cannot be
// built bitwise-stably without ADDING TWO POINTS, and the addition is what
// costs the low bits. Measured on the six committed families, `ok` poses gained
// against lost: `(c+d)-(a+b)` +4/-2, centroid-reduced Plucker +3/-2,
// `(c-a)+(d-a)` +2/-3. This spelling is +4/-0.
//
// **IT DOES NOT MAKE THE ANSWER RIGHT, ONLY WELL DEFINED.** When all four
// orderings are exact - the CAD class, where the products fit in 53 bits - the
// result is EXACTLY `4 * det`, so doubling twice adds no rounding and the zero
// set is the true one. Outside it this is still binary64: the degree-3 product
// needs about three times the coordinate precision, and the recorded witness at
// integer coordinates near `2.6e5` (`dot(cross(A,B),R) = 0x1p+2` where the
// exact value is zero) is still answered wrongly, in the other direction. What
// changes is that both frames of a mirror now answer it the SAME way.
//
// COST: four evaluations of the ordered form, all in registers, called at most
// three times per crossing.
double LinesCoplanar(const vec3& a, const vec3& b, const vec3& c,
                     const vec3& d) {
  return (LinesCoplanarOrdered(a, b, c, d) - LinesCoplanarOrdered(b, a, c, d)) -
         (LinesCoplanarOrdered(a, b, d, c) - LinesCoplanarOrdered(b, a, d, c));
}

// ---------------------------------------------------------------------------
// THE IN-PLANE ROW'S SEGMENT.
// ---------------------------------------------------------------------------

/// `InPlaneSegment` IS DECLARED IN `boolean3.h`, beside `SelfIntersect12`,
/// because the PRODUCER reads this clip too - `Kernel12`'s in-plane existence
/// criterion is `InPlaneMeet(...).ok` rather than its crossing count. The
/// definition below stays here, with the machinery that consumes it.

/// Clip `edge` to `triangle(face)` inside their shared plane.
///
/// SOURCE COORDINATES ONLY, and a fixed number of binary64 operations: the
/// face's own normal `cross(p1 - p0, p2 - p0)` (NOT `faceNormal_`, which
/// `SetFaceAndVertNormals` normalizes and which therefore cannot decide an
/// exact incidence), one degree-4 orientation value per (face
/// halfedge, edge endpoint), and one division per clipped end. No angle, no
/// slope, no exact.
///
/// IT IS THE SAME PRODUCER `Kernel12` ALREADY IS, not a second one, and that is
/// MEASURED rather than argued - but the measurement HAS AN EXCEPTION NOW and
/// the exception is the interesting half. Over the five committed families'
/// 1,651 retained in-plane rows, every clip is non-empty and the point the
/// crossing list carries is BIT-EQUAL to one of the two ends below on 1,594 of
/// them - 818 low, 776 high. That is what lets the OTHER end be constructed
/// here and still land on the same output vertex as a coincident crossing.
///
/// **SOME ROWS ARE NEITHER, AND THE OLD "0 neither" WAS MEASURED BEFORE THE
/// REFLEX FAMILY EXISTED** (`cru-stale-scope-sweep`, 2026-08-08). Two distinct
/// causes, and **ONLY ONE OF THEM IS STILL A GAP**. `cru-clipend-gate`
/// subsequently measured all three call sites at ancestor `fd9652f7`: 5,627
/// real-clip decisions, 121 that no bit-equality could place, separated
/// cleanly into 65 genuine non-end points and 56 rendering misses:
///
///   * `reflex.notch.107`, `he 65 x face 22`: the carried point is `(4,1.5,3)`
///     and the clip is `(4,1,3)..(4,2,3)` - exact dyadic, and the point is
///     INTERIOR to the segment. `Kernel12` did not carry an end at all. **65
///     decisions: 52 exact midpoints and 13 other exact interior fractions,
///     all at or above 1e-2 of the clip's length from the nearer end.** STILL
///     A GAP: FA-2 in `VERTEX-PIERCE-DESIGN.md` 1.2, a PRODUCER defect.
///   * `reflex.ell.0`, `he 15 x face 6`: the clip's low end is
///     `(1,0.99999999999999978,0)` against a carried `(1,1,0)`. The ell part's
///     own vertices come out of a boolean, so they are constructed rather than
///     exact, and the two spellings are 1 ulp apart. **56 decisions: 19 at
///     projected relative zero and 37 at nonzero distances below 1e-14.**
///     **NO LONGER A GAP** - `InPlaneClipEnd` below decoded them, because the
///     point IS the end and only the rendering differed.
///
///   BOTH ARE NOW CLOSED AT THE PRODUCER: `Kernel12` writes an in-plane row's
///   point as a COPY of one of `InPlaneMeet`'s two ends (`cru-claude-fa2`), so
///   neither population can arise, and `InPlaneClipEnd` reads which end by that
///   copy and asserts it is one (`cru-claude-bitclose`).
///
/// AND THE OLD "IT COSTS DECLINES, NOT WRONG SOLIDS" WAS TRUE AND NOT
/// REASSURING. A decline is a TOTALITY failure and totality is the founding
/// gate ([[failure-is-a-counterexample]]); the decline it cost was
/// `cop.tee.through.zm` refusing after a PURE INTEGER TRANSLATION while the
/// same solid at its home address resolved correctly.
///
/// `ha`/`hb` ARE ORIGIN-DEPENDENT. THE FLAG WAS RETIRED ON A MEASUREMENT AND
/// UN-RETIRED ON A WITNESS, and the sequence is recorded because a WRONGLY
/// retired flag is worse than an unexamined one - the next reader trusts it.
///
/// `nf` is `SourceNormal(face)`, so this inherits that function's corner-order
/// dependence whole. `cru-rounded-sweep` measured 200,000 integer-corner faces
/// per magnitude from 1e2 to 1e9, with the source-edge endpoint placed EXACTLY
/// in the plane (this function's own precondition), found zero verdict flips
/// and zero sign flips under a corner rotation, and retired the flag with a
/// mechanism: `cross(v - u, a - u)` and `nf` are parallel to the same plane
/// normal, so the dot's three terms carry one sign and cannot cancel to a
/// false zero. THAT MECHANISM IS TRUE OF THE LAST OPERATION AND DOES NOT SAVE
/// THE VALUE, because `SourceNormal` rounds a component to zero FIRST.
/// `cru-sweep-gate`'s counter-witness, at `N = 2^27`:
///
///     face   p0 = (0, 0, 0)   p1 = (0, N, N-1)   p2 = (0, N+1, N)
///     source-edge endpoint  a = (0, 1, 0)     (every x is 0, so `a` is
///                                              EXACTLY in the plane)
///     cross(p1 - p0, a - p0) = (-0x1.ffffffcp+26, 0, 0)
///     nf, corners stored (p0,p1,p2) = (0, 0, 0)   <- THE ZERO VECTOR
///     nf, corners stored (p1,p2,p0) = (1, 0, -0)
///     ha for the SAME geometric halfedge p0->p1:  0x0p+0   then
///                                                 -0x1.ffffffcp+26
///
/// The exact value is `-(N-1) = -0x1.ffffffcp+26`, so the stored order that
/// reads zero is the WRONG one. `N*N` is `0x1p+54` and `(N-1)*(N+1) = 2^54-1`
/// is a tie that rounds to `0x1p+54` - the same tie `SourceNormal`'s comment
/// already carried, three lines above where the retirement was written.
///
/// AND IT IS NOT ONLY A ZERO FLIP. With `(p0,p1,p2)` stored, `nf` is the zero
/// vector, so all six `ha`/`hb` are zero, every halfedge takes the
/// `ha >= 0 && hb >= 0` continue, and this returns the WHOLE source edge as
/// the clipped segment; under either rotation the first halfedge reads
/// `ha < 0` and it clips or reports no segment. The dependence reaches the
/// returned SEGMENT.
///
/// WHAT THE ORIGINAL MEASUREMENT MISSED: it varied MAGNITUDE and held the
/// face's CONDITIONING fixed at generic, so it was degenerate in the field
/// that distinguishes the class
/// ([[a-degenerate-fixture-cannot-see-its-defect-class]]). The witness needs a
/// NEAR-COLLINEAR face, where `SourceNormal` itself cancels.
/// `TheInPlaneClipMovesWithTheFaceCornerOrder` carries it by value. What
/// remains ON TOP of the origin dependence is PLAIN INEXACTNESS - degree 4 in
/// the coordinates, and the products round.
///
/// IT LEAVES THE ANONYMOUS NAMESPACE FOR ONE CALLER AND ONE REASON: `Kernel12`
/// (boolean3.cpp) asks it whether an in-plane pair is recorded at all. The
/// alternative was a second implementation of this clip inside the producer,
/// which is the defect class this tree has paid for repeatedly.
}  // namespace

namespace manifold {
InPlaneSegment InPlaneMeet(const Manifold::Impl& in, int edge, int face) {
  InPlaneSegment out;
  const vec3& a = in.vertPos_[in.halfedge_.Start(edge)];
  const vec3& b = in.vertPos_[in.halfedge_.End(edge)];
  const vec3 nf = SourceNormal(in, face);
  double t[2] = {0.0, 1.0};
  out.vert[0] = in.halfedge_.Start(edge);
  out.vert[1] = in.halfedge_.End(edge);
  for (const int c : {0, 1, 2}) {
    const int g = 3 * face + c;
    // THE HEIGHTS ARE EVALUATED ON THE PHYSICAL EDGE, NOT ON THIS FACE'S
    // SPELLING OF IT.
    //
    // `ha` and `hb` are `det(v - u, a - u, nf)` over the face's OWN DIRECTED
    // halfedge `g`, and the two faces sharing one physical edge hand this loop
    // the two OPPOSITE spellings of it. As reals `cross(u - v, a - v)` is
    // identically `-cross(v - u, a - u)`, so both heights negate and the clip
    // parameter `s = ha / (ha - hb)` is THE SAME REAL NUMBER either way. In
    // binary64 the two spellings are two different rounding chains: the
    // numerators can land an ulp apart, and then `s` does too. ONE crossing
    // becomes TWO positions, which defeats the position-keyed output-vertex
    // weld in `AssembleRetainedSurface`. (It also defeated a split-candidate
    // election and a rim coverage merge, both since deleted.)
    //
    // MEASURED at `reflex.ell.104` (40 faces / 14 RAW crossings / 14
    // walk-consumed, `ReflexPoses()` index 229, truth 32), source halfedge 71
    // against the two faces of the grazed edge `{63, 80}`, both faces carrying
    // a BIT-IDENTICAL `nf`: face 21 spells it `63` and reads `s = 0x1p-1`;
    // face 26 spells it `80` and reads `s = 0x1.0000000000001p-1`. The exact
    // answer is the shared value `1/2`.
    //
    // WHAT THIS DOES: it evaluates the pair on ONE spelling of the physical
    // edge and restores the sign by NEGATION, which is exact in binary64. Both
    // faces then form the same two rounded values up to an exact sign, and `s`
    // comes out BIT-IDENTICAL - `(-p) - (-q)` is exactly `-(p - q)` under
    // round-to-nearest, and `(-p) / (-d)` is exactly `p / d`.
    //
    // BINARY64 RECONDITIONING, NOT A NEW AUTHORITY. No arithmetic is added: the
    // same cross, the same dot, plus one sign flip. No epsilon, no band, no
    // tolerance, no snapping, no length threshold on a chord, no recentering,
    // no voting, no decline, no integer or dyadic special case. The selector is
    // INTEGER identity on `halfedge_` and never a coordinate order - 8.858043
    // permits a coordinate order to resolve an exact tie but NOT to select the
    // arguments of a rounded computation, and this is exactly such a selection.
    //
    // *** WHICH SPELLING IS ARBITRARY, AND THE COST OF THAT IS PAID BELOW
    // RATHER THAN ARGUED AWAY. *** Canonicalising makes the two faces AGREE; it
    // cannot make them agree on the EXACTLY ROUNDED value, because no binary64
    // certificate says which of two roundings is nearer. Where the discarded
    // spelling was the exact one AND its answer coincides with a STORED SOURCE
    // VERTEX, that vertex stopped being recognised and was filed as a
    // constructed crossing instead - and that cost a pose.
    //
    // MEASURED BOTH WAYS ON THE WHOLE 2,695-POSE LEDGER, and the two picks lose
    // DIFFERENT poses for DIFFERENT reasons, which is why the pick below is not
    // a coin flip any more:
    //
    //   * THIS PICK (the LOWER halfedge index) gains `reflex.ell.104` and, on
    //     its own, loses `tunnel.x.quarter` - four clip ends there stop
    //     landing on their stored vertex `x = -0x1p-2` and instead read
    //     `-0x1.0000000000001p-2`, one ulp low.
    //     **That loss IS the stored-vertex case, and the corner naming at the
    //     end of this function pays it in full: with both, the ledger is
    //     `+1 / -0` at 2286 of 2695.**
    //   * THE OTHER PICK (the higher index) gains `reflex.ell.104` and loses
    //     `reflex.ell.44`, and that loss is NOT the stored-vertex case - the
    //     certificate reads `named = -1` on both rows it moves. There two
    //     DIFFERENT rows name one physical point (`he52` leaving face 16, and
    //     `he22` crossing halfedge 52 in face 17); at base both read
    //     `(1.5000000000000002, 1.5, 2)` and that pick makes one of them read
    //     the exactly correct `(1.5, 1.5, 2)`, so they stop agreeing. Nothing
    //     here can pay for that, and it stays `+1 / -1`.
    //
    // See `cru-claude-meetorder-notebook.md` for the two-spellings dissection
    // and `cru-claude-clipcorner-notebook.md` for the per-row read of both
    // losses and for the two selector controls (2218 and 1793 ledger rows).
    //
    // SCOPING TO A FLAT SEAM IS VACUOUS AND WAS MEASURED, NOT ASSUMED:
    // `HalfedgeIsFlat(in, g)` as an extra conjunct gives a 0-LINE full-row
    // ledger diff against the unscoped form, so every seam this touches on the
    // committed corpus is already coplanar.
    //
    // `alongHalfedge` and `crossed[]` keep naming `g`, the ASKING face's own
    // halfedge, because that is what every consumer reads them as. A SIGNED
    // ZERO CHANGES NOTHING: `-0.0` satisfies `== 0.0`, `>= 0.0` and `<= 0.0`
    // exactly as `0.0` does, so every branch below is unmoved.
    const int gp = in.halfedge_.Pair(g);
    const bool flip = gp >= 0 && gp < g;
    const int gc = flip ? gp : g;
    const vec3& u = in.vertPos_[in.halfedge_.Start(gc)];
    const vec3& v = in.vertPos_[in.halfedge_.End(gc)];
    const double h0 = la::dot(la::cross(v - u, a - u), nf);
    const double h1 = la::dot(la::cross(v - u, b - u), nf);
    const double ha = flip ? -h0 : h0;
    const double hb = flip ? -h1 : h1;
    // BOTH ENDPOINTS ON THIS HALFEDGE'S LINE IS A RUN ALONG THE RIM. The edge
    // already lies in the plane, so two zeros say `line(edge)` IS `line(g)`;
    // the triangle is on one side of it and the clip meets the open triangle
    // nowhere. No extra arithmetic - these are the same two values the clip
    // below branches on, read against exact zero.
    if (ha == 0.0 && hb == 0.0) out.alongHalfedge = g;
    // The triangle's interior is where every one of the three is positive.
    if (ha >= 0.0 && hb >= 0.0) continue;
    if (ha <= 0.0 && hb <= 0.0) return out;
    const double s = ha / (ha - hb);
    const int end = ha > 0.0 ? 1 : 0;
    if (end == 1 ? s < t[1] : s > t[0]) {
      t[end] = s;
      out.crossed[end] = g;
      out.vert[end] = -1;
    }
  }
  // BOTH ENDS CUT AT ONE CORNER IS A SINGLE-POINT TOUCH, AND `t[0] < t[1]`
  // CANNOT SEE IT. The two parameters come from two DIFFERENT halfedges - two
  // `ha / (ha - hb)` quotients over different operands - so where the edge's
  // line meets the triangle at exactly one corner they are one true value down
  // two rounded chains and can land an ulp apart in either order. An ulp apart
  // in the wrong order admits a clip of positive length where the geometry has
  // a point, and `WindingStepAlongSourceEdge` then charges the walk a winding
  // transition at a place where nothing crosses.
  //
  // THE STRUCTURAL ARGUMENT, which is what makes this a certificate and not a
  // guess. Let `C` be the corner the two crossed halfedges share and `L` the
  // source edge's line. `C` is on `line(crossed[0])` by construction. If `C` is
  // also on `L` and the cut end on that halfedge were some other point `P`,
  // then `L` and `line(crossed[0])` would share two distinct points and be the
  // same line - and then `ha` and `hb` for that halfedge would both be zero,
  // the loop above would have taken its `alongHalfedge` branch and CONTINUED,
  // and the halfedge could never have become `crossed`. So the cut end IS `C`,
  // at both ends, and the clip is the single point `C`.
  //
  // WHAT IT REJECTS: an in-plane clip whose two ends were both CUT, at two
  // halfedges of `face` sharing a source corner that lies on the source edge's
  // own line. WHAT IT MUST LEAVE ALONE: every clip with a source-vertex end
  // (`vert >= 0`); every clip whose two crossed halfedges share no corner; and
  // every clip that enters and leaves through two halfedges of one corner's fan
  // while that corner is OFF the edge's line - a real crossing of the triangle.
  //
  // THE SEPARATING PROPERTY IS MEASURED AND IT IS NOT THE CLIP'S LENGTH.
  // `sponge1.half` (192 faces / 301 crossings / 297 walk-consumed) has 41 of
  // its 231 in-plane clipped rows with both ends cut: 39 share a corner with a
  // NONZERO determinant and 2 read exactly zero. `sponge1.third` (192 / 286 /
  // 284) has 49 of 278: 42 nonzero, 7 zero. **A LENGTH TEST WOULD BE WRONG IN
  // BOTH DIRECTIONS** - the shortest ADMITTED clip is 3.93e-17 on
  // `sponge1.half` and 2.78e-17 on `sponge1.third`, both SHORTER than a
  // rejected one there (5.55e-17 and 1.11e-16). So there is no threshold to
  // pick and none is picked.
  //
  // BINARY64, and it is the file's own evidence class: ONE degree-3
  // determinant on STORED SOURCE positions against exact zero - the same
  // expression `InPlaneClipEndIsSourceVertex` evaluates twenty lines below,
  // with the shared corner in place of "either corner" - plus integer identity
  // on `halfedge_`. No epsilon, no band, no tolerance, no snapping, no chart,
  // no length and no integer or dyadic special case.
  //
  // THE MARGIN IS THIN AND IS SAID RATHER THAN IMPLIED: the smallest nonzero
  // determinant among the EXCLUDED rows is 9.25e-18 on `sponge1.third`. This is
  // a binary64 decision about rounded evidence, not a proof about the exact
  // input. A true zero that rounds nonzero leaves the row admitted - today's
  // answer - so that direction is free; a false zero would drop a real row and
  // that is the direction to watch.
  //
  // A ZERO-AREA FACE CANNOT REACH THIS. At `nf == 0` every `ha` and `hb` is
  // zero, so all three halfedges take the `continue` above, `t` stays `{0, 1}`
  // and both ends are the edge's own vertices - `crossed` is `-1` on both and
  // the guard below is false before any determinant is formed.
  if (out.vert[0] < 0 && out.vert[1] < 0 && out.crossed[0] >= 0 &&
      out.crossed[1] >= 0) {
    int shared = -1;
    for (const int c0 :
         {in.halfedge_.Start(out.crossed[0]), in.halfedge_.End(out.crossed[0])})
      for (const int c1 : {in.halfedge_.Start(out.crossed[1]),
                           in.halfedge_.End(out.crossed[1])})
        if (c0 == c1) shared = c0;
    if (shared >= 0 &&
        la::dot(la::cross(b - a, in.vertPos_[shared] - a), nf) == 0.0)
      return out;
  }
  // A single-point touch has no second end to supply and takes today's answer.
  if (!(t[0] < t[1])) return out;
  out.pos[0] = out.vert[0] >= 0 ? a : a + t[0] * (b - a);
  out.pos[1] = out.vert[1] >= 0 ? b : a + t[1] * (b - a);
  // A CUT CLIP END WHOSE EXACT ANSWER IS A CORNER OF THE HALFEDGE IT WAS CUT
  // AT IS COPIED OUT OF `vertPos_`, NOT REBUILT FROM `t`.
  //
  // The two lines above publish `a + t * (b - a)` for EVERY cut end - a rounded
  // quotient followed by a rounded interpolation - even where the end provably
  // IS a stored source vertex sitting in `vertPos_`. This struct's own contract
  // already promises the copy for the other kind of end ("its position is
  // COPIED from the source, never constructed"); this extends it to the kind
  // that can be certified.
  //
  // THE CERTIFICATE IS `InPlaneClipEndIsSourceVertex`'s, DIRECTLY BELOW, AND NO
  // NEW ARITHMETIC IS ADDED. For each corner `C` of `crossed[end]`, one exact
  // degree-3 determinant on STORED SOURCE coordinates,
  // `det(b - a, C - a, nf) == 0.0`. Both arguments already lie in `face`'s
  // plane on an in-plane row, so a zero says `C` is on the source edge's line.
  // The same expression is evaluated twice more in this file already - by the
  // single-point-touch guard above, on the shared corner, and by that function,
  // on either corner.
  //
  // WHY A ZERO PROVES THE MEET IS `C`, which is what makes this a NAME and not
  // a SNAP. `C` is on `line(crossed[end])` by construction. The two lines are
  // DISTINCT, because a halfedge collinear with the source edge has
  // `ha == hb == 0`, takes the `alongHalfedge` branch above and CONTINUES, so
  // it can never become `crossed`. Two distinct lines meet in at most one
  // point, `C` is on both, and the clip end is on both. So the clip end IS `C`,
  // and copying it is reading the answer rather than adjusting it. NOTHING IS
  // COMPARED FOR NEARNESS: there is no band, no tolerance, no epsilon, no
  // snapping, no length threshold, no nearest-end decode, and the reconstructed
  // value is never an operand of the decision.
  //
  // BOTH POPULATIONS, AND A MEASURED PROPERTY THAT SEPARATES THEM.
  //   * INTENDED: a CUT end (`vert < 0`, `crossed >= 0`) one of whose crossed
  //     halfedge's corners reads the determinant EXACTLY 0.0.
  //   * EXCLUDED: every cut end with no certified corner - it is reconstructed
  //     exactly as before.
  //   * SEPARATED AT BOTH SIDES ON ONE POSE: at `tunnel.x.quarter` 128 cut ends
  //     reach this site, 48 certify and 80 do not, and the four rows that carry
  //     the loss described at the canonicalisation above are certified. At
  //     `reflex.ell.44` 8 certify and the two rows the OTHER canonical pick
  //     moves do NOT, which is why nothing here can pay for that pick.
  //
  // WHAT IT MOVES, AND THE LEDGER IS BLIND TO ALMOST ALL OF IT. Over the whole
  // 2,695-pose sweep this copy changes 12,731 published positions, and ALONE it
  // gives a 0-LINE full-row ledger diff at 2285 of 2695. Composed with the
  // canonicalisation above it is `+1 / -0` at 2286. The site is proved live by
  // two controls that CONSULT the certificate rather than switching the arm
  // off: copying the corner the certificate did NOT name reads 2218, and
  // copying a corner whenever one exists - ignoring the certificate - reads
  // 1793. So WHICH corner and WHETHER to copy are both load bearing.
  //
  // A ZERO-AREA FACE CANNOT REACH THIS, by the same argument as the guard
  // above: at `nf == 0` every `ha`/`hb` is zero, all three halfedges
  // `continue`, and `crossed` is `-1` on both ends.
  //
  // `vert[]` AND `crossed[]` ARE DELIBERATELY UNTOUCHED. `vert[end] >= 0` means
  // "an endpoint of THIS ROW'S OWN source edge" to about fifteen consumers, and
  // a corner of the pierced face is not that. The end stays a CUT end that now
  // publishes the exact position of the vertex it landed on;
  // `InPlaneClipEndIsSourceVertex` remains the way to ask the other question.
  for (const int end : {0, 1}) {
    if (out.vert[end] >= 0 || out.crossed[end] < 0) continue;
    int named = -1;
    for (const int corner : {in.halfedge_.Start(out.crossed[end]),
                             in.halfedge_.End(out.crossed[end])}) {
      if (la::dot(la::cross(b - a, in.vertPos_[corner] - a), nf) != 0.0)
        continue;
      // Both corners on the source edge's line would make `line(crossed[end])`
      // and `line(edge)` the same line, which the paragraph above shows cannot
      // reach a `crossed` halfedge. Asserted rather than described.
      DEBUG_ASSERT(named < 0, logicErr,
                   "both corners of a CROSSED halfedge cannot lie on the "
                   "source edge's line");
      named = corner;
    }
    if (named >= 0) out.pos[end] = in.vertPos_[named];
    // KEPT, NOT DISCARDED (`cru-claude-bitcheck`): `corner[end]` is this same
    // certificate, read by every consumer that used to recover "which corner"
    // by comparing `pos[end]`'s bits with `vertPos_` - see the struct's doc.
    out.corner[end] = named;
  }
  out.ok = true;
  return out;
}

/// IS END `end` OF `seg` A SOURCE VERTEX OF THE MESH, rather than a point this
/// crossing row is the only producer of?
///
/// `InPlaneMeet` already answers HALF of it structurally: `vert[end] >= 0` is
/// an endpoint of the ROW'S OWN source edge. The other half is the case that
/// half misses - the clip end that `InPlaneMeet` had to CUT, at a halfedge of
/// the pierced face, landing exactly on a CORNER of that halfedge. That is a
/// source vertex too, of another face, with its own `i03` slot and its own
/// `vP2R` output index.
///
/// IT IS THE SAME DETERMINANT `InPlaneMeet` ALREADY EVALUATES, WITH THE TWO
/// SEGMENTS EXCHANGED. That function's `ha` is `det(v - u, a - u, nf)`, the
/// in-plane orientation of an EDGE ENDPOINT about a face halfedge's line; this
/// is the in-plane orientation of a FACE CORNER about the edge's line. Both
/// arguments already lie in the face's plane on an in-plane row, so a zero
/// means the corner is ON the edge's line - and the corner is on `crossed`'s
/// line by construction, while the two lines are distinct because the clip
/// CROSSED that halfedge. So the meet IS that corner.
///
/// NO CONSTRUCTED VALUE IS COMPARED. `seg.pos[end]` at a cut end is
/// `a + t * (b - a)`, and asking whether that equals a stored corner asks
/// whether two evaluation graphs rounded alike, which 8.858051 measured
/// flipping under an exact integer translation. This reads SOURCE positions
/// only, one degree-3 binary64 determinant per corner against exact zero. No
/// tolerance, no band, no chart.
///
/// A degenerate face has `SourceNormal` exactly zero, every determinant is
/// zero, and this answers TRUE for both corners - which leaves the caller on
/// its previous arm, the safe direction.
bool InPlaneClipEndIsSourceVertex(const Manifold::Impl& in, int edge,
                                  const InPlaneSegment& seg, int end) {
  if (seg.vert[end] >= 0) return true;
  if (seg.crossed[end] < 0) return false;
  const vec3& a = in.vertPos_[in.halfedge_.Start(edge)];
  const vec3 d = in.vertPos_[in.halfedge_.End(edge)] - a;
  const vec3 nf = SourceNormal(in, seg.crossed[end] / 3);
  for (const int corner : {in.halfedge_.Start(seg.crossed[end]),
                           in.halfedge_.End(seg.crossed[end])})
    if (la::dot(la::cross(d, in.vertPos_[corner] - a), nf) == 0.0) return true;
  return false;
}

}  // namespace manifold

namespace {

/// Is the face on `he`'s side EXACTLY in `face`'s plane?
///
/// ALL THREE CORNERS, not just the third one. On a produced in-plane row the
/// edge already lies in the plane and the third corner alone would decide it,
/// but a caller can ask about an edge PARALLEL to the plane and OFFSET from it,
/// and there the one-corner form reads coplanar for a face that is not -
/// measured on the standard graze pose at `{halfedge 0, face 8}`. Three
/// degree-3 signs in the input's own coordinates against exact zero, evaluated
/// only at SOURCE vertices. `faceNormal_` is not consulted:
/// `SetFaceAndVertNormals` normalizes it, so it is a rounded spelling of the
/// plane.
///
/// THE LOWER-INDEXED FACE OWNS THE PLANE, so the answer does not depend on
/// which of the two is asked. "Are these two triangles coplanar" is SYMMETRIC
/// and this expression is not - it takes one face's normal and one face's
/// `p0`, and in binary64 the two directions of one question are two graphs.
/// MEASURED on integer corners at 1e5, well inside the declared domain
/// `|coord| <= 2^100`, over 200,000 pairs built exactly coplanar by integer
/// combination: the two directions disagree 14,180 times. One witness -
///     P = (-31266,34850,-75901) (3548,84635,-65270) (-22217,26230,85398)
///     Q = (82225,175585,117291) (-82796,-81960,225435) (55078,201445,-366606)
/// where Q's three corners read EXACTLY in P's plane and P's do not read in
/// Q's. `OnePointPerEdgeAndPlane` already chose this convention at its own
/// call site and said why; it belongs here, where all seven call sites get it.
/// It costs nothing on the six committed families - the ledger is
/// byte-identical through it - so this is a well-definedness repair, not a
/// shape gain.
///
/// WHY A FACE INDEX IS A SAFE KEY HERE, VERIFIED AT THE CODE AND SCOPED. The
/// objection is that an index-keyed choice could flip under a transform,
/// because a mesh's faces are Morton-sorted. `Manifold::Impl::Transform`
/// (`src/impl.cpp:601-678`) does NOT sort: it copies `halfedge_` wholesale, so
/// triangle `t` stays triangle `t`, and for an odd transform it only reverses
/// the three halfedges WITHIN each triangle (`FlipTris`,
/// `src/mesh_fixes.h:51`). `SortGeometry` is never called on that path. So
/// `min(he / 3, face)` names the same two faces before and after any
/// `Manifold::Transform`, which is the transform the equivariance gates apply.
///
/// WHAT DOES MOVE IT, stated so the scope is not read as a guarantee: anything
/// that REBUILDS the mesh renumbers the faces - a fresh `MeshGL` import,
/// `Simplify`, a boolean's own output - and every one of those
/// calls `SortGeometry`. No key available here survives everything: a position
/// key is stable under a renumber and flips under a mirror, an index key the
/// other way round. What is claimed is therefore WELL-DEFINEDNESS within one
/// mesh plus stability under `Manifold::Transform`, and NOT
/// numbering-independence. Enforcement tier: TESTS -
/// `ATransformKeepsEveryFaceAtItsOwnIndex` reds if `Impl::Transform` ever
/// starts re-sorting, which is the convention this key rests on.
///
/// THE KEYLESS ALTERNATIVE, named because it is the honest answer to "key it
/// on something that cannot flip": ask BOTH directions and combine them, which
/// removes the choice entirely. It is a behaviour change with no measured gain
/// on any committed family, it doubles the arithmetic at a per-pair site, and
/// choosing AND over OR is a decision this repair has no evidence for. It is
/// available; it is not a spelling.
///
/// IT DOES NOT MAKE THE ANSWER RIGHT. The height below is still a binary64
/// degree-3 determinant taking the face's FIRST STORED CORNER as its origin,
/// and a ROTATION of those three corners - an even permutation, so the true
/// value does not move at all - flips this verdict on measured input. See
/// `PlaneTripleDet` for why no re-spelling removes an order-3 relabeling, and
/// `TheHeightZeroMovesWithTheFaceCornerOrder` for the witness by value.
/// Are all three corners of `tri` EXACTLY in `owner`'s plane? `n` is `owner`'s
/// own `SourceNormal`, taken as an argument because both callers already hold
/// it and one of them uses it again afterwards.
///
/// ONE SPELLING OF A QUESTION THIS FILE ASKED TWICE. `EdgeFaceInFacePlane`
/// below and `HasCoplanarOverlap`'s per-pair test both walked `tri`'s three
/// corners writing `la::dot(n, q - p0) != 0.0` inline. That is the SEVENTH and
/// EIGHTH copies of the term `cru-claude-sharedzero` repaired at six sites in
/// `shared.h` and `boolean3.cpp`; that sweep scoped itself to those two files
/// and never reached this one, so both copies kept the defect the repair
/// names. They are now one call.
///
/// WHY IT GOES THROUGH `PointInTrianglePlane` AND NOT THROUGH A BARE DOT.
/// A corner of `tri` that is AT one of `owner`'s own corners is in that plane
/// by definition, and the bare dot decides it by arithmetic instead: at
/// `q == p0` the difference is the exact zero vector and the answer is right
/// for free, but at `q == p1` or `q == p2` the true zero survives only a
/// SIX-MONOMIAL CANCELLATION between products that have already been rounded,
/// so a corner of a triangle reads as NOT in that triangle's own plane.
/// `PointInTrianglePlane` (`src/shared.h`) settles those two by EXACT POSITION
/// EQUALITY of stored source coordinates - no arithmetic at all, and the one
/// comparison the inexact contract admits as certified. Every answer this
/// moves from `false` to `true` is therefore PROVABLY right: `q == p1` means
/// `q` IS one of the three points defining the plane. It cannot manufacture a
/// false positive.
///
/// THIS IS A SHARED-CORNER REPAIR AND NOT A CONDITIONING ONE, said plainly.
/// The remaining corner - the one `tri` does not share with `owner` - is still
/// a binary64 degree-3 determinant and is still wrong where the products do
/// not fit in 53 bits. `EdgeFaceInFacePlane`'s own note below says no
/// re-spelling removes that, and this does not claim to.
bool TriangleInFacePlane(const Manifold::Impl& in, int tri, int owner,
                         const vec3& n) {
  const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * owner)];
  const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * owner + 1)];
  const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * owner + 2)];
  for (const int c : {0, 1, 2})
    if (!PointInTrianglePlane(in.vertPos_[in.halfedge_.Start(3 * tri + c)], n,
                              p0, p1, p2))
      return false;
  return true;
}

bool EdgeFaceInFacePlane(const Manifold::Impl& in, int he, int face) {
  const int tri = std::max(he / 3, face);
  face = std::min(he / 3, face);
  return TriangleInFacePlane(in, tri, face, SourceNormal(in, face));
}

/// HOW A PAIR OF SOURCE FACES SITS IN ONE PLANE. Three states, and the third
/// is what separates the two consumers of `CoplanarFacePairRelation` below.
enum class CoplanarPairRelation { kNotCoplanar, kSeparated, kInteriorsOverlap };

/// HOW TWO SOURCE FACES SIT IN ONE PLANE: NOT COPLANAR, SEPARATED, OR
/// OVERLAPPING IN POSITIVE AREA. `HasCoplanarOverlap`'s OWN PER-PAIR TEST,
/// EXTRACTED SO THERE IS ONE SPELLING AND TWO CALLERS.
///
/// IT IS AN EXTRACTION AND NOT A SECOND IMPLEMENTATION. Everything below was
/// the body of the `test` lambda inside `HasCoplanarOverlap` (this file); that
/// function now calls this and asks whether the answer is
/// `kInteriorsOverlap`. The second consumer arrived and a copy would have been
/// the ninth copy of a term this file has already paid to de-duplicate twice.
///
/// THE THREE STATES ARE THREE, NOT TWO, AND COLLAPSING THEM IS A REAL RISK.
/// `kNotCoplanar` and `kSeparated` both mean "these two do not doubly cover
/// anything", which is all `HasCoplanarOverlap` needs - but the second consumer
/// asks the OPPOSITE question, *does their shared line bound retained
/// material*, and there `kNotCoplanar` means the pair is none of its business
/// while `kSeparated` is exactly its case. A `bool` would have merged them.
///
/// WHAT EACH CONDITION BUYS, unchanged from the paragraph above
/// `HasCoplanarOverlap`, because they are the same three conditions:
///
///   * THE SAME PLANE, DECIDED IN BINARY64, through `TriangleInFacePlane` and
///     so through `PointInTrianglePlane`'s exact-position corner settlement.
///     Read `HasCoplanarOverlap`'s header before reading that as "exactly
///     coplanar" - it is not, and it is wrong in both directions with a fixture
///     each.
///   * THE FACING THE CALLER ASKED FOR. Under `kEither` no facing test runs.
///   * INTERIORS OVERLAPPING, STRICTLY. `InteriorsOverlap` uses CLOSED
///     half-planes, so two coplanar faces of one shell sharing an edge or a
///     corner read as `kSeparated`.
///
/// BINARY64, and no arithmetic is added at all - every operation here was
/// already performed at the one call site this was lifted from.
CoplanarPairRelation CoplanarFacePairRelation(const Manifold::Impl& in, int t0,
                                              int t1, SheetFacing facing) {
  const vec3 n0 = SourceNormal(in, t0);
  const vec3 n1 = SourceNormal(in, t1);
  // A degenerate face has no plane and no interior; it is another arm's.
  if (n0 == vec3(0.0) || n1 == vec3(0.0))
    return CoplanarPairRelation::kNotCoplanar;
  const double side = la::dot(n0, n1);
  if (facing == SheetFacing::kSame && side <= 0.0)
    return CoplanarPairRelation::kNotCoplanar;
  if (facing == SheetFacing::kOpposite && side >= 0.0)
    return CoplanarPairRelation::kNotCoplanar;
  // THROUGH THE ONE SPELLING, not a second open-coded copy of it. This was
  // the EIGHTH copy of `cru-claude-sharedzero`'s term and it is the one that
  // matters most, because `HasCoplanarOverlap` is the authority behind
  // `kOutputDoubledSheet` - the operator's own publish-point check that the
  // emitted surface carries no doubled sheet. Open-coded, it read a corner
  // of a triangle as NOT in that triangle's own plane and MISSED a doubled
  // sheet that is present in the emitted coordinates.
  if (!TriangleInFacePlane(in, t1, t0, n0))
    return CoplanarPairRelation::kNotCoplanar;
  // Drop the axis `n0` is largest along - the projection is then injective
  // on the plane and it preserves orientation up to that axis's sign.
  const int drop = GetAxisAlignedDropAxis(n0);
  const int u = (drop + 1) % 3, v = (drop + 2) % 3;
  const bool flip = n0[drop] < 0.0;
  const auto project = [&](int tri) {
    std::array<vec2, 3> out;
    for (const int i : {0, 1, 2}) {
      const vec3& p = in.vertPos_[in.halfedge_.Start(3 * tri + i)];
      out[i] = flip ? vec2(p[v], p[u]) : vec2(p[u], p[v]);
    }
    // CCW by the polygon's OWN signed area, so `InteriorsOverlap` is a real
    // geometric test rather than one that happens to agree with the chart -
    // and so an anti-parallel pair arrives CCW like any other, which is what
    // makes `kOpposite` reachable at all.
    if ((out[1].x - out[0].x) * (out[2].y - out[0].y) -
            (out[1].y - out[0].y) * (out[2].x - out[0].x) <
        0.0)
      std::swap(out[1], out[2]);
    return out;
  };
  return InteriorsOverlap(project(t0), project(t1))
             ? CoplanarPairRelation::kInteriorsOverlap
             : CoplanarPairRelation::kSeparated;
}

/// WHICH OF A SOURCE EDGE'S TWO INCIDENT FACES LIE IN `face`'s PLANE: the
/// count, and the halfedges in `(edge, Pair(edge))` order. Its one asker,
/// `HasSameFacingInPlaneSourceFace`, reads `he[]` as a SET: at `count == 2`
/// the two triangles are two coplanar triangles of one flat sheet, which share
/// a normal direction but are different rounded cross products, so one can
/// read an exact zero where the other reads nonzero.
///
/// No new numeric authority - `EdgeFaceInFacePlane`'s three degree-3 signs
/// against exact zero, asked at most twice, exactly as before.
struct InPlaneIncidence {
  int count = 0;
  int he[2] = {-1, -1};
};

InPlaneIncidence EdgeFacesInFacePlane(const Manifold::Impl& in, int edge,
                                      int face) {
  InPlaneIncidence out;
  for (const int heX : {edge, in.halfedge_.Pair(edge)})
    if (EdgeFaceInFacePlane(in, heX, face)) out.he[out.count++] = heX;
  return out;
}

/// IS THIS SOURCE EDGE IN THE SAME-FACING COPLANAR-COVER POPULATION OF
/// `face`?
///
/// The sign is the settled geometry: same-facing coincident faces cover, while
/// opposite-facing coincident faces fuse and their wall goes. This predicate is
/// deliberately only the former.
///
/// At two coplanar source faces this asks both as a SET. They share a normal
/// direction, but their separately rounded normals can make one exact dot zero;
/// a positive dot from either is the same sign fact, with no tolerance or
/// magnitude threshold. Its consumer is `InPlaneChordBoundsTheOutput`.
bool HasSameFacingInPlaneSourceFace(const Manifold::Impl& in, int edge,
                                    int face) {
  const InPlaneIncidence own = EdgeFacesInFacePlane(in, edge, face);
  const vec3 nf = SourceNormal(in, face);
  for (int c = 0; c < own.count; ++c)
    if (la::dot(SourceNormal(in, own.he[c] / 3), nf) > 0.0) return true;
  return false;
}

bool EdgeInFacePlane(const Manifold::Impl& in, int he, int face);

// THE WEDGE'S ANSWER. Two states and no third one: either the signs decide,
// or they do not.
struct WedgeAnswer {
  /// False when either side's sign vanishes - the carrier is parallel to a
  /// source edge (that edge lies in the other face's plane), or the two faces
  /// are COPLANAR so there is no carrier at all.
  bool decided = false;
  /// Only meaningful when `decided`. ZERO means the two faces meet at this
  /// point and nowhere near it - an ISOLATED contact, which bounds no piece
  /// and needs no point. Otherwise it is the sign `s` for which the meet
  /// leaves the point along `s * (nX x nY)`.
  int direction = 0;
};

// Does a positive-length piece of X's and Y's meet leave this point INTO BOTH?
//
// `heX` and `heY` are X's and Y's own halfedges on the two source edges
// through the point. `cross(n, dir(he))` points INTO the triangle - a CCW
// boundary keeps the interior on the left, which is the convention
// `SelfTriplePoints` already states - so each sign says
// whether `+d` heads into that face. One common direction into both is a real
// segment end; opposite signs are an isolated contact.
//
// THE CRITERION IT DECIDES, stated once so the arms below can be checked
// against it rather than against each other (`CONE-TEST-DESIGN.md` 2.1). The
// directions leaving the point `P` into a triangle `T` are
//
//     cone_T(P) = { u in plane(T) : dot(u, intoFace(h)) >= 0
//                                   for every halfedge h of T touching P }
//
// - TWO constraints when `P` is a CORNER of `T`, ONE when `P` is inside a
// halfedge, and for a triangle never a third. The two planes are transverse, so
// the meet is `P + t * d`, and the delivery is real exactly when some `s` in
// `{+1, -1}` has `s * d` in BOTH cones. `sx` and `sy` are the one constraint
// per face and `sx == sy` is "one `s` satisfies both", so this function has
// always been the criterion evaluated over ONE of the cone's two bounds.
//
// `at` IS THE SOURCE VERTEX THE POINT IS AT, OR -1, AND THAT IS THE OTHER
// BOUND. The half-plane bounded by `heX`'s LINE equals the triangle's local
// admissible set only where the point is in the RELATIVE INTERIOR of `heX`; at
// an ENDPOINT the admissible set is the wedge bounded by BOTH of that
// triangle's halfedges there, and the half-plane is strictly LARGER. So the
// one-bound form OVER-ADMITS at a corner and never under-admits - the defect is
// soundness, and the repair is the second constraint rather than a new test.
// MEASURED on `TwoBoxesFaceToFaceWithAnOverhang`'s on-diagonal position, where
// the block's bottom corner `(1,3,2)` lands on the plate's top-face
// triangulation diagonal: the local cone and the GLOBAL "these two triangles
// meet in at most a point" agree on all 16 deliveries at the two corners, and
// four of the eight the graze rows make bound no arc
// (`b3_cone_criterion_test`).
//
// BIT-INERT WHERE `at < 0`, STRUCTURALLY AND NOT STATISTICALLY: `Start(he)` and
// `End(he)` are never negative, so `other` is -1 on both sides, the loop is two
// integer compares, and the value returned is the one this function returned
// before the arm existed.
//
// THE CONE IS CLOSED AND THAT IS LOAD BEARING - I would have got it wrong by
// intuition. Under a STRICT cone, rejecting a direction that runs exactly ALONG
// the other bound, NOTHING survives on that pose - 0 of 16 - because at a
// corner the surviving arc IS the other bound (the block's own bottom edge) and
// its dot is exactly zero. `b3_cone_criterion_test` runs that variant on
// purpose and pins the 0.
//
// AND REJECTING IS NOT FREE, WHICH IS DECLARED RATHER THAN DISCOVERED LATER. On
// the rejected side of that witness the direction leaves the wall triangle
// across the wall's OWN triangulation diagonal, so the arc continues on the
// NEIGHBOURING pair `{X', Y}` - and the four-face enumeration at the call site
// cannot name `X'`. The pair `{X, Y}` was wrong either way (its meet is the
// point, and `edgesNew` is keyed by a TRIANGLE pair), so consulting
// `HalfedgeIsFlat` here would preserve the defect rather than repair it. The
// under-fill half is `CONE-TEST-DESIGN.md` 4.2's declared gap.
//
// Two binary64 signs plus at most FOUR more - two where a first bound reads
// zero and the corner's other bound supplies the sign, two in the veto loop -
// a fixed op count either way, ORIENTATION-SIGN evidence throughout, never an
// angle or a slope value ([[exact-vs-inexact-contract]]). Every added
// constraint is the SAME expression as the two beside it applied to another
// halfedge, so no existing decision changes its arithmetic and no reuse verdict
// on file is carried past a change of form.
//
// PLAINLY INEXACT, AND `decided = false` IS WHERE THAT LANDS. Every sign is
// degree-3 in `faceNormal_`, which is normalized and tolerance-propagated, so
// a rounded zero can report "the signs do not decide" for a wedge that does. It
// is NOT origin-dependent: the two halfedges' directions are fixed by their
// faces' cycles, and swapping `heX` with `heY` negates `d` exactly and swaps
// the two signs, which leaves `sx == sy` alone. Only the plain inexactness is
// left, and no spelling repairs that. THE ERROR DIRECTIONS, NAMED PER ARM: a
// wrong strict negative in the veto loop deletes a real arc end; a wrong zero
// on a face's FIRST bound now costs nothing where that face has a second bound
// (the second one is asked, and it is the one that decides), and keeps today's
// answer where it does not; a wrong zero on BOTH bounds of one face keeps
// today's answer.
WedgeAnswer MeetLeavesBothFaces(const Manifold::Impl& in, int heX, int heY,
                                int at) {
  const vec3 d = la::cross(in.faceNormal_[heX / 3], in.faceNormal_[heY / 3]);
  const auto intoFace = [&in](int he) {
    const vec3 t =
        in.vertPos_[in.halfedge_.End(he)] - in.vertPos_[in.halfedge_.Start(he)];
    return la::cross(in.faceNormal_[he / 3], t);
  };
  // THE CORNER'S SECOND BOUND - the OTHER halfedge of that face at `at`.
  // Asking `Start`/`End` per side is what makes the rule symmetric and total:
  // each side answers -1 wherever the point is not that face's corner, so the
  // reachability argument does not have to be re-encoded as a condition here.
  const auto secondBound = [&in, at](int he) {
    return in.halfedge_.Start(he) == at ? PrevHalfedge(he)
           : in.halfedge_.End(he) == at ? NextHalfedge(he)
                                        : -1;
  };
  const int otherX = secondBound(heX);
  const int otherY = secondBound(heY);
  // A CORNER'S TWO BOUNDS ARE SYMMETRIC AND EITHER OF THEM MAY BE THE ONE THAT
  // DECIDES. Which of the two this function is handed as `heX` is decided by
  // the caller's enumeration - the source edge's own halfedge - and is not a
  // property of the geometry, so a rule that signs ONLY that one and gives up
  // on a zero answers a question about the enumeration rather than about the
  // cone. `cone_T(P)` is the intersection of the CLOSED half-planes of every
  // halfedge of `T` touching `P` (the criterion at the head of this comment),
  // so constraints `{0, +2}` are the half-plane of the second bound and they
  // DECIDE; only `{0, 0}` is a cone with no preferred side.
  //
  // MEASURED, two witnesses that could each have disagreed - the shipped
  // answer for both is `decided = false`, which for a newly enumerated pair
  // means no delivery, and a wrong claim here would have shown up as a cone
  // with no admitted direction rather than as the one it names:
  //   * `dyadic.1` at `(0, 0, 0.25)`, pair `(f0, f3)`: `d = (1,0,0)`, f0's one
  //     bound `+2`, f3's two bounds `0` and `+2`. The closed cone admits `+1`
  //     and only `+1`, and this is a REAL arc end (the pair gets no point at
  //     that position from any row).
  //   * `reflex.notch.0` at `(0, 0, 2)`, pair `(f4, f8)`: `d = (-1,0,0)`, f4's
  //     one bound `-4`, f8's two bounds `0` and `-2`; the cone admits `-1`
  //     alone. Note f8's zero bound IS the row's own source edge.
  // Where the zero falls on a face with only ONE bound - P strictly inside one
  // of its halfedges, so the meet runs exactly ALONG that source edge - there
  // is nothing further to ask and `decided = false` stands. `dyadic.1`'s
  // `(f0, f5)` and `reflex.notch.0`'s `(f2, f4)` are that case and this arm
  // deliberately leaves them on today's answer.
  const auto boundSign = [&](int he, int other) {
    const int s = SignOf(la::dot(intoFace(he), d));
    if (s != 0 || other < 0) return s;
    return SignOf(la::dot(intoFace(other), d));
  };
  const int sx = boundSign(heX, otherX);
  const int sy = boundSign(heY, otherY);
  if (sx == 0 || sy == 0) return WedgeAnswer{false, 0};
  if (sx != sy) return WedgeAnswer{true, 0};
  for (const int he : {otherX, otherY}) {
    if (he >= 0 && la::dot(intoFace(he), static_cast<double>(sx) * d) <
                       0.0)  // an ISOLATED contact after all
      return WedgeAnswer{true, 0};
  }
  return WedgeAnswer{true, sx};
}

// TODAY'S ANSWER, in one place because three sites need it: the two faces of
// the source edge, each paired with the pierced face. This is
// `AddNewEdgeVerts`' own literal with `SelfKeyOrder` selected, and
// keeping it as the one spelling is what makes a non-graze row byte-identical.
//
// THE POINT-CONTACT WITHHOLDING IS DELETED (2026-10-21). It dropped a pair
// whose two source triangles meet in at most a point
// (`SourceFacesMeetInAtMostAPoint`, deleted with it), and it acted only where
// the retired one-operand kernel's exact `Shadows` tie had put the row at
// exactly one endpoint of its own edge (`Intersections::tie12`). Owner ruling:
// upstream's tie mechanism is the mechanism, and upstream's kernel records no
// such tie. Nothing replaces it, so every caller gets both pairs. Its other
// half, the weld's source-vertex admission (`SourceVertexOccurrence`'s route
// 1), read the same tie and is deleted with it.
void AppendTwoFaceDelivery(const Manifold::Impl& in, int edge, int face,
                           bool direction, std::vector<SegmentEndpoint>* out) {
  const NewEdgeKey right =
      SelfKeyOrder::Key(in.halfedge_.Pair(edge) / 3, face, true);
  const NewEdgeKey left = SelfKeyOrder::Key(edge / 3, face, true);
  out->push_back({right.faces, static_cast<bool>(direction ^ right.swapped)});
  out->push_back({left.faces, static_cast<bool>(direction ^ !left.swapped)});
}

// Does `he`'s whole edge lie in `face`'s plane? One height per endpoint,
// degree 3 in the input's own coordinates against exact zero.
bool EdgeInFacePlane(const Manifold::Impl& in, int he, int face) {
  return SegmentInTrianglePlane(in.vertPos_[in.halfedge_.Start(he)],
                                in.vertPos_[in.halfedge_.End(he)],
                                in.vertPos_[in.halfedge_.Start(3 * face)],
                                in.vertPos_[in.halfedge_.Start(3 * face + 1)],
                                in.vertPos_[in.halfedge_.Start(3 * face + 2)]);
}

// Do the two faces sharing halfedge `he` lie in ONE PLANE and face the SAME
// WAY - so that `he` is a triangulation diagonal across a flat region rather
// than a crease in the surface?
//
// TWO SIGNS, both already spelled elsewhere in this file: the dot of the two
// SOURCE normals (the same same-facing test `HasCoplanarOverlap` takes on its
// `side`) and `EdgeFaceInFacePlane`'s three exact heights. Neither is a
// tolerance and neither is a band. The dot is symmetric in the two faces by
// construction, and `EdgeFaceInFacePlane` canonicalises which of them owns the
// plane, so both sides of the halfedge get the same verdict - which matters,
// because one crossing can be recorded against BOTH faces.
//
// WHY SAME-FACING AND NOT JUST COPLANAR. Two faces sharing a halfedge with
// OPPOSITE normals are a fold - a zero-thickness fin - and their shared
// halfedge is a real crease, the knife edge of the fin. Only the same-facing
// pair is one sheet.
//
// A DEGENERATE FACE HAS NO PLANE: `SourceNormal` is exactly zero there, the dot
// is zero, and this answers false, which leaves the caller on today's arm.
//
// THE FALSE DIRECTION IS THE SAFE ONE, and it is inherited rather than new.
// `EdgeFaceInFacePlane`'s height is a binary64 degree-3 determinant taking the
// owner face's FIRST STORED CORNER as its origin (see `SourceNormal`'s own
// limit), so on coordinates whose products do not fit in 53 bits it can read
// nonzero for a face that IS in the plane. That answers false here, which is
// exactly what this site did before the arm existed.
// DECLARED IN `boolean3.h` because `Kernel12` is now a caller - the same route
// `InPlaneMeet`, `SourceLinesCoplanar` and `CoplanarContactFace` already
// take, and for the same reason: the
// definition belongs beside the in-plane machinery that reads it and the
// producer one file over must ask THIS question rather than write a second
// spelling of it. The namespace is reopened around this one function so its two
// dependencies stay where they are.
}  // namespace
namespace manifold {
bool HalfedgeIsFlat(const Manifold::Impl& in, int he) {
  const int pair = in.halfedge_.Pair(he);
  if (la::dot(SourceNormal(in, he / 3), SourceNormal(in, pair / 3)) <= 0.0)
    return false;
  return EdgeFaceInFacePlane(in, pair, he / 3);
}
}  // namespace manifold
namespace {

// HOW THE SURFACE BENDS AT SOURCE EDGE `he`: +1 where it is convex, -1 where
// it is concave, 0 where the edge's two faces lie in one plane. One reader,
// the edge walk's order inside a tied run through a wedge
// (`RemoveOverlapsPass`, `A TIED RUN THROUGH A WEDGE OF ONE PART`).
//
// THE SIGN OF THE FAR CORNER OF ONE FACE AGAINST THE OTHER FACE'S PLANE, from
// the four source positions: the plane height every test in this file writes
// as `dot(SourceNormal(face), v - p0)`, a binary64 degree-3 determinant
// compared with exact zero, with `PositionLess` choosing its arguments instead
// of the storage order. The edge is read from its `PositionLess`-smaller end
// `s` to the other end `e`; `near` is the third corner of the face that runs
// `s -> e` and `far` that of the face across. That face's outward normal is
// `cross(e - s, near - s)`, so `far` below it (a negative height) is a convex
// edge. Which halfedge the caller holds, how the faces are numbered and which
// corner each stores first do not reach the expression: both halfedges of one
// edge, under any numbering, evaluate it on the same bits. (`SourceNormal`'s
// comment measures how the stored-first-corner spelling moves with a corner
// rotation; this is the position-ordered choice that comment names.)
//
// NOT `faceNormal_`, which upstream's `Manifold::Impl::IsConvex` reads for the
// same question (`dot(edgeVec, cross(n0, n1)) > 0`, `src/properties.cpp`).
// Those normals are normalized, so they round again, and
// `SetNormalsAndCoplanar`'s flood fill overwrites a face's normal with its
// coplanar group's seed's, which is the plane of ANOTHER face within the
// tolerance: two faces at an edge bent less than that can carry one normal,
// read flat, and fall through to the numbering. The position reading has one
// rounding chain and no fill. On every tied run the battery reaches the two
// readings give the same sign (`cru-claude-wedgeorder` notebook, entry 2), so
// the choice changes no answer measured today; it is the better posed of the
// two, and it is not a second spelling of `IsConvex`'s test but a different
// reading.
//
// WRONG BY ROUNDING, AND SAID SO. Where the four positions' products do not
// fit in 53 bits the determinant can read the wrong sign at an edge bent by
// about its rounding, as every plane height in this file can. Exact on the
// short-dyadic pose families. NOT exact on the bent bar
// (`RemoveOverlaps3.TheBentBarResolvesAtBothNumberings`), whose corners are
// `cos`/`sin` values: there the height is rounded, and what is measured is that
// on all 52 of its runs, at both numberings, it and the `faceNormal_` reading
// give the same sign, convex, and none reads flat.
//
// AND WRONG BY THE MOVE, A SECOND WAY. This reads the INPUT's bend, while the
// kernel's records describe the MOVED configuration: `Displacements` moves each
// vertex along its own direction by `step`, which can tilt a face, and so the
// wedge, by about `step * theta / L` (`theta` the angle between the
// displacements of an edge of length `L`). Where that tilt reaches the wedge's
// own opening the moved edge can meet the two faces in the other order. That is
// the mechanism behind the 19 runs where this rule and the multi-part rule
// disagree (`TwinHunter`, an inherited tolerance of 0.14 to 2.2 on edges 0.5 to
// 2.8 long).
int SourceEdgeBend(const Manifold::Impl& in, int he) {
  if (PositionLess(in.vertPos_[in.halfedge_.End(he)],
                   in.vertPos_[in.halfedge_.Start(he)]))
    he = in.halfedge_.Pair(he);
  const vec3& s = in.vertPos_[in.halfedge_.Start(he)];
  const vec3& e = in.vertPos_[in.halfedge_.End(he)];
  const vec3& near = in.vertPos_[in.halfedge_.End(NextHalfedge(he))];
  const vec3& far =
      in.vertPos_[in.halfedge_.End(NextHalfedge(in.halfedge_.Pair(he)))];
  const double height = la::dot(la::cross(e - s, near - s), far - s);
  return height < 0 ? 1 : height > 0 ? -1 : 0;
}

// WHICH SHEET OF A COINCIDENT STACK IS THE OUTSIDE OF THE PART.
// `SURVIVOR-CHOICE-DESIGN.md` 2.2, and the element is the FLAT PATCH.
//
// THE RULE. Every source face is displaced outward along its own normal by an
// infinitesimal whose magnitude DECREASES with burial depth, so the outermost
// sheet is displaced furthest, and the walk crosses a tied stack in the order
// the displaced sheets meet the source edge. `depth` is that magnitude's
// order and it is a WINDING:
//
//     depth(f) = min over every corner of every face of f's flat patch
//                of `sides.wMinus[v] - 1`
//
// Depth 0 means the sheet has an exposed rim somewhere; depth `d > 0` means
// the whole sheet is buried under `d` other pieces of material.
//
// THE SUBTRACTION IS WRITTEN HERE BECAUSE `TwoSidedWinding` NO LONGER SPELLS
// IT. This used to read `sides.Plus(v)`, an accessor for the same expression;
// `shared.h` says why an accessor for a one-sheet assertion was the wrong
// shape and why deleting it repairs nothing on its own. The value is
// unchanged, token for token.
//
// IT IS AN AGGREGATION OF `LabelSides`, NOT A SECOND OPINION - the same
// authority the walk is SEEDED from and the same `wMinus` `i03` reads per
// vertex. The in-plane half of the ladder already keeps the outer rung because
// of that seed; this is the transverse half reading the same numbers per
// sheet. Two spellings of one decision is the defect class this file has paid
// for repeatedly, so there is one.
//
// THE ELEMENT IS THE PATCH AND THAT IS THE WHOLE REASON AN EARLIER ATTEMPT
// FAILED. One sheet is at least two triangles, and on the ULP ladder the two
// halves of one rung STRADDLE the other rungs' indices - outer 12/26, middle
// 13/25, inner 14/24 - so no per-FACE index key can separate the rungs, which
// is why a descending-index probe closed two odd face pairs and opened two
// others. `patchMin` is the last-resort key for two sheets at EQUAL depth and
// it is per patch for the same reason; section 5.2 of the design is why a
// geometric key cannot exist there (two coincident same-facing sheets admit an
// automorphism swapping them, so any relabeling-invariant key is constant on
// the pair).
//
// THE PATCH IS `HalfedgeIsFlat`'S CONNECTED COMPONENT - the two faces sharing
// the halfedge lie in one plane and face the same way, the predicate this
// file's flat-flat junction also reads. It has that predicate's limits: it is
// a pairwise
// binary64 test, so the relation it generates is not transitive and a fan of
// pairwise-flat faces can drift off one plane at coordinates whose degree-3
// products do not fit in 53 bits. Then the min is taken over a face of a
// slightly different plane and the depth can be too small. INHERITED, not
// introduced - the same exposure `OnePointPerEdgeAndPlane` names.
//
// COST: one pass over halfedges evaluating `HalfedgeIsFlat`, a union-find over
// faces, then two passes over faces. `O(F alpha(F))`, two int arrays of size
// F, no allocation per pair. It is built ONLY when the crossing list carries a
// coincident class at all (the caller's gate), so an input with no coincident
// stack pierced by an edge does not pay it and its walk is byte-for-byte the
// one before this rule.
struct SheetOrder {
  /// Per FACE, the burial depth of the flat patch it belongs to.
  std::vector<int> depth;
  /// Per FACE, the smallest face index in that patch.
  std::vector<int> patchMin;
  /// Per FACE, minus the move's rank of its part (`SelfMoveParts`): the move
  /// displaces a higher-ranked part further outward, so it reads shallower.
  std::vector<int> moveRank;

  /// Was it built? The caller gates on the crossing list, so an empty order
  /// means "no coincident class exists" and the walk keeps today's order.
  bool Any() const { return !depth.empty(); }
};

SheetOrder CoincidentSheetOrder(const Manifold::Impl& in,
                                const TwoSidedWinding& sides,
                                const SelfParts& parts) {
  const int numTri = static_cast<int>(in.NumTri());
  std::vector<int> up(numTri);
  std::iota(up.begin(), up.end(), 0);
  const auto root = [&up](int x) {
    while (up[x] != x) x = up[x] = up[up[x]];
    return x;
  };
  // Components of a fixed edge set do not depend on the order the edges are
  // visited, so the patches are canonical. `pair <= he` visits each edge once
  // and skips an unpaired halfedge (`Pair` is -1 there).
  for (int he = 0; he < 3 * numTri; ++he) {
    const int pair = in.halfedge_.Pair(he);
    if (pair <= he) continue;
    if (!HalfedgeIsFlat(in, he)) continue;
    up[root(he / 3)] = root(pair / 3);
  }
  SheetOrder out;
  out.depth.assign(numTri, std::numeric_limits<int>::max());
  out.patchMin.assign(numTri, numTri);
  out.moveRank.resize(numTri);
  for (int tri = 0; tri < numTri; ++tri)
    out.moveRank[tri] = -parts.rank[in.halfedge_.Start(3 * tri)];
  for (int tri = 0; tri < numTri; ++tri) {
    const int r = root(tri);
    out.patchMin[r] = std::min(out.patchMin[r], tri);
    for (int c = 0; c < 3; ++c)
      out.depth[r] = std::min(
          out.depth[r], sides.wMinus[in.halfedge_.Start(3 * tri + c)] - 1);
  }
  for (int tri = 0; tri < numTri; ++tri) {
    const int r = root(tri);
    out.depth[tri] = out.depth[r];
    out.patchMin[tri] = out.patchMin[r];
  }
  return out;
}

// THE ORDER ONE RECORD OF A COINCIDENT STACK TAKES ALONG THE SOURCE EDGE.
//
// The displaced sheet meets the edge at
//
//     t_f = dot(p + delta_f * n_f, edgeVec)
//         = dot(p, edgeVec) + delta_f * dot(n_f, edgeVec)
//
// and every record of one class shares `dot(p, edgeVec)` exactly
// (`OnePointPerEdgeAndPlane` gave them one position, by theorem and not by
// tolerance). So ascending `t` is: the sheets whose displacement runs BACKWARDS
// along the edge first, outermost of those first because its displacement is
// the largest; then the sheets displaced FORWARDS, deepest first for the same
// reason. That is a comparison of two integers, never of a magnitude.
//
// `s == 0` is the sheet whose displacement is perpendicular to the edge, which
// meets it AT the point: it sorts between the two groups. The class's own
// admission test asks transversality of the LOWEST-INDEXED face of a pair, so a
// member face whose own `SourceNormal` cancels differently can read zero here
// while the class is real. Ordering those by depth is a convention, not a
// reading of the displaced arrangement, and it is stated rather than hidden.
//
// THE MOVE'S PART RANK COMES BEFORE THE DEPTH. Two sheets of DIFFERENT parts
// are displaced by the move itself, and the higher-ranked part's displacement
// is the larger (`Moved::Self`), so that is the order they really meet the
// edge in. Depth then orders sheets of one part, as before.
//
// The final key is the record's own index, which makes the order TOTAL - so the
// caller may use `std::sort` and gets today's list order for a full tie, which
// is what two faces of ONE sheet must get.
std::array<int, 5> SheetSortKey(const Manifold::Impl& in,
                                const Intersections& selfX,
                                const SheetOrder& sheets, vec3 edgeVec,
                                size_t row) {
  const int face = selfX.p1q2[row][1];
  const int s = SignOf(la::dot(SourceNormal(in, face), edgeVec));
  const int side = s < 0 ? 0 : (s == 0 ? 1 : 2);
  const int dir = s > 0 ? -1 : 1;
  return {side, dir * sheets.moveRank[face], dir * sheets.depth[face],
          dir * sheets.patchMin[face], static_cast<int>(row)};
}

// REORDER THE MEMBERS OF EACH COINCIDENT CLASS AMONG THEIR OWN SLOTS, and
// nothing else.
//
// WHY THIS IS NOT AN ARM OF THE WALK'S COMPARATOR, which is where the design
// states it. A comparator that answers "equal" for two tied records of
// DIFFERENT classes and orders two of the SAME class is not a strict weak
// ordering - incomparability is not transitive across three records at one
// position in two classes - and `std::sort`/`std::stable_sort` are UNDEFINED
// BEHAVIOUR on such a comparator, not merely wrong. Permuting each class
// within the slots its own members already occupy produces exactly the order
// the design specifies, keeps every other record where the primary key put it,
// and is a plain permutation rather than a sort of the whole run. The scope is
// then structural instead of a promise: a record whose class is `-1`, or whose
// class has one member in this tied block, cannot move.
//
// `scratch` is the caller's, reused across edges, so this allocates nothing
// after the first stack it sees.
void OrderCoincidentSheets(const Manifold::Impl& in, const Intersections& selfX,
                           const std::vector<int>& planeClass,
                           const SheetOrder& sheets, vec3 edgeVec,
                           const Vec<double>& eventAlongEdge,
                           std::vector<size_t>* order,
                           std::vector<size_t>* scratch) {
  size_t a = 0;
  while (a < order->size()) {
    // One block of records tied on the primary key - and the primary key is
    // the caller's, passed in, rather than a second spelling of it here.
    // `OnePointPerEdgeAndPlane` has already made a class's positions
    // bit-identical, so its members are all in one block.
    const double t = eventAlongEdge[(*order)[a]];
    size_t b = a + 1;
    while (b < order->size() && eventAlongEdge[(*order)[b]] == t) ++b;
    for (size_t p = a; p < b; ++p) {
      const int cls = planeClass[(*order)[p]];
      if (cls < 0) continue;
      bool done = false;
      for (size_t q = a; q < p && !done; ++q)
        done = planeClass[(*order)[q]] == cls;
      if (done) continue;
      scratch->clear();
      for (size_t q = p; q < b; ++q)
        if (planeClass[(*order)[q]] == cls) scratch->push_back((*order)[q]);
      if (scratch->size() < 2) continue;
      std::sort(scratch->begin(), scratch->end(), [&](size_t x, size_t y) {
        return SheetSortKey(in, selfX, sheets, edgeVec, x) <
               SheetSortKey(in, selfX, sheets, edgeVec, y);
      });
      size_t next = 0;
      for (size_t q = p; q < b; ++q)
        if (planeClass[(*order)[q]] == cls) (*order)[q] = (*scratch)[next++];
    }
    a = b;
  }
}

// WHICH END OF `he` LIES IN `face`'S PLANE - the corner stratum, named once for
// the two callers that need it.
//
// TWO EXACT DEGREE-3 HEIGHTS on the input's own coordinates against zero, the
// same pair `EdgeInFacePlane` compares. Neither is a tolerance and neither is a
// band. `vert` is the source VERTEX INDEX, not a position, so a caller can ask
// a face whether that vertex is one of its own corners by index.
//
// THREE ANSWERS COLLAPSE TO `vert < 0`, and only one of the three is this
// question's own: BOTH ends at zero is the in-plane row (`EdgeInFacePlane`'s
// question, deliberately not this), NEITHER at zero is an ordinary crossing
// strictly inside the edge, and both mean the crossing is not AT a source
// vertex. Exactly one at zero is the stratum this exists for.
//
// IT INHERITS `SourceNormal`'S NAMED CORNER-ORDER LIMIT because it calls it:
// `p0` is the face's FIRST STORED CORNER, so the binary64 zero verdict moves
// when the face's three corners are rotated while the true value does not. BOTH
// error directions are named by the callers rather than left implicit - a FALSE
// ZERO names a vertex the crossing is not at, and a FALSE NONZERO returns -1
// and leaves the caller on today's answer.
struct EndInPlane {
  /// The source vertex of `he` lying in `face`'s plane, or -1.
  int vert = -1;
  /// `SignOf` the OTHER endpoint's height over that plane; 0 when `vert < 0`.
  int farSide = 0;
};

// THE PER-FACE RETENTION CONSUMER, AND THE ONE PRODUCER OF THE FACE
// DISPOSITION (`CoplanarFusion::fragDrop`). It consumes `LabelSides`' per-face
// `wMinus`. A face cut by the arrangement remains a fragment decision. Every
// other face is kept exactly when its final face label is one. (A coplanar
// fuse that used to decide first, `FindCoplanarFusion`, is deleted with the
// in-plane rows it read.)
//
// AND THE CUT TEST IS LOAD BEARING FOR CORRECTNESS, NOT ONLY FOR OWNERSHIP
// (`cru-claude-darttee`, 2026-08-21). `faceW` is only a measurement on an UNCUT
// face. `LabelSides`' abstention is supposed to say nothing when the sample
// lies on another sheet, but it detects that through faces the sample's chart
// ray MEETS, and a ray lying IN a face's plane meets nothing - so on a cut face
// `faceW` can be a number where no number exists. Measured on
// `cop.tee.through.z` and on a transversal cross with no coplanar contact.
// `BothEnds.EveryHoleFaceIsCutInBothTeeFrames` guards the property they depend
// on. The held per-dart transport read `faceW` on cut faces with no such care
// at all and was refuted at 0 gains and 327 ledger rows.
//
// The whole-face DROP reads `faceW` only on an uncut face, and `cut` is the
// kernel's own reading: every face a record names. (It used to be narrowed to
// faces whose INTERIOR an input-geometry straddle test said was crossed;
// `cru-claude-landmove` deleted that narrowing, since under the per-part move
// a rim record can be a chord through the face.)
//
// `level` is the threshold of the solid bounded, `{w >= level}`: an uncut face
// is kept when its label is exactly `level`, and the stack arms ask `Include`
// at that level (`shared.h`). The operator's own call passes 1.
void ProtoFaceBitRetention(const Manifold::Impl& in, const Intersections& selfX,
                           const Vec<int>& faceW, const Vec<int>& i12,
                           Vec<int>& i03, CoplanarFusion& fusion,
                           const CoincidentSheets& stacks,
                           const Vec<int>& vertWMinus, int level) {
  if (faceW.empty()) return;
  const size_t nT = in.NumTri(), nV = in.NumVert();
  if (nT == 0 || faceW.size() != nT) return;

  // THE CUT SET: every face a record names - the pierced face and the source
  // edge's two faces. The two-face delivery names exactly those faces, so it
  // adds none.
  std::vector<char> cut(nT, 0);
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int e = selfX.p1q2[k][0];
    cut[selfX.p1q2[k][1]] = 1;
    cut[e / 3] = 1;
    cut[in.halfedge_.Pair(e) / 3] = 1;
  }
  (void)i12;

  // *** THE COINCIDENT-STACK ARM. IT IS THE ONE-SHEET SUBSTITUTION UNDONE, AND
  // AT MULTIPLICITY ONE IT IS THIS FUNCTION'S OWN OLD LINE, CHARACTER FOR
  // CHARACTER. ***
  //
  // `keep[t] = faceW[t] == 1` is not a rule about solids. `shared.h` states the
  // rule - keep the sheet exactly when it separates `{w >= 1}` from its
  // complement, `Include = (wMinus >= 1) - (wPlus >= 1)` - and then states the
  // substitution that reduces it here: "Crossing an oriented sheet along its
  // normal decreases the winding by one, so `wMinus == wPlus + 1` WHENEVER
  // EXACTLY ONE SHEET PASSES THROUGH THE POINT", giving
  // `Include(w - 1, w) == [w == 1]`. So today's predicate is `Include` composed
  // with a premise, and the premise is FALSE at an exactly coincident stack -
  // `shared.h` says so in the same paragraph and calls the multiplicity THE
  // DECLARED GAP:
  //
  //     wMinus - wPlus = 1 + (same-facing coincident) - (opposite-facing)
  //
  // graded at 216,216 of 216,216 halfedges over 1,591 poses. At a face whose
  // exact-coincidence group has `m` members that reads `wPlus = w - m`, and the
  // retention question is `Include(w - m, w) == 1` - the SAME function, asked
  // with the premise the input actually satisfies. At `m == 1` it is
  // `[w == 1]` for every `int w`, so this arm cannot move a face that has no
  // exact duplicate, and that is a preservation clause by CONSTRUCTION rather
  // than by measurement.
  //
  // AND THE SECOND CONJUNCT IS NOT THE SAME QUESTION. `Include` answers "does
  // this SHEET bound the solid", and all `m` members of a stack are one sheet
  // on one point set, so `Include` alone retains every copy - the doubled sheet
  // `kOutputDoubledSheet` names. Exactly one member is emitted, and which one
  // is `stacks.representative`; the argument that no rank can choose it, and
  // why a numbering is admissible where a rank is not, is at
  // `CoincidentSheetGroups`.
  //
  // WHY THE WINDING IS READ FROM `faceW` AND NOT AT THE CORNERS. *** THIS
  // PARAGRAPH USED TO SAY THE OPPOSITE, AND IT WAS FALSE TWICE OVER. *** It
  // said `LabelSides`' abstention at a coincident stack was "the honest answer"
  // and "the correct behaviour", that all twenty-four faces of
  // `two.coincident.cubes` abstaining was right, and that the plain `2` all
  // eight faces of `two.coincident.tets` publish was "a rounding accident".
  // Both halves of that are wrong, and the second is wrong about the geometry
  // rather than about the code.
  //
  // 2 IS THE TRUTH AT A DOUBLED SHEET, NOT LUCK. The abstention's premise is
  // that the sample lies on TWO sheets so its minus side is not one cell. Two
  // exactly coincident same-facing copies are not two sheets - they are ONE
  // sheet of multiplicity two, on one point set, with one inside and one
  // outside. The minus side IS one cell, and crossing `m` coincident copies
  // moves the winding by `m`, so just inside a doubled shell the winding is
  // `2 * w_A`, which is in `{0, 2}` and can never be 1. The tetrahedron read
  // its own truth. What was unreliable was the ROUTE, not the value.
  //
  // AND THE ROUTE WAS A ROUNDED PROXY FOR AN EXACTLY DECIDABLE FACT, WRONG IN
  // BOTH DIRECTIONS. `LabelSides` decided "is that face a sheet I am lying on"
  // with `dot(faceCross, mid - p0) == 0.0` - three rounded products compared
  // exactly to zero. On an AXIS-ALIGNED stack the terms cancel to the bit, the
  // test fires, and a number that exists is withheld; on a TILTED stack the sum
  // misses zero, the test never fires, and the same configuration is answered
  // by a different mechanism. One class, two answers, decided by alignment.
  //
  // SO THE PRODUCER WAS REPAIRED RATHER THAN THIS CONSUMER NARROWED, and the
  // scope is at `LabelSides`' three blinding sites in boolean3.cpp: the exact
  // coincidence partition - `stacks.representative`, already computed once at
  // step (3.5) above - is the AUTHORITY on "is that face my own duplicate", and
  // a member of my own group never blinds me whatever the rounded dot says. A
  // narrowing HERE could not have worked: the tilted half never abstains, so
  // there is no abstention there to narrow. Integer equality on a partition
  // keyed by stored coordinates - no arithmetic, no epsilon, no band.
  //
  // WITH THAT DONE `faceW[t]` ON AN UNCUT STACK MEMBER IS A MEASUREMENT ABOUT
  // THE WHOLE FACE, which is exactly what `Include(w - m, w)` wants, and the
  // corners are the worse instrument for it. `wMinus` at a corner is a fact
  // about a POINT, and a corner on a stack's rim also corners faces OUTSIDE the
  // stack, which write their own answer onto it - so the three-corner agreement
  // gate turned away precisely the shapes this arm exists for. `faceW` is asked
  // in the face's relative INTERIOR, where no other sheet of the stack's
  // surroundings reaches. Abstain still means "no number" and this arm still
  // says nothing there, which is what the corner disagreement used to do.
  // MEASURED: 2199 -> 2204 on the 2,676-pose ledger, +5 / -0 unnetted, every
  // gain at its exact truth (`retess.dyadic.14/.182/.210/.280/.294`, all
  // `.s2`).
  //
  // A CUT STACK MEMBER IS ADJUDICATED TOO, AND IT IS A SEPARATE BRANCH.
  //
  // THIS PARAGRAPH USED TO SAY THE ARM WAS "SCOPED TO UNCUT FACES", on the
  // ground that a face the arrangement also cuts is a partial coincidence
  // "where a whole-face keep or drop is the wrong shape of answer". The second
  // half of that sentence is still true and it is exactly why there are two
  // branches. What was wrong was the conclusion: bailing does not avoid the
  // whole-face answer, it just declines to give any, and `dyadic.51` and the
  // committed 12-triangle witness were the cost.
  //
  // THE TWO QUESTIONS COME APART AT A CUT FACE. `Include(w - m, w)` asks
  // whether the SHEET bounds the solid, and `stacks.representative` asks which
  // of `m` identical copies carries it. On an uncut face one answer settles the
  // whole face. On a cut face the COPY question is still whole-face - all `m`
  // members occupy the same points, so whatever tiling survives survives on
  // exactly one of them - while the SHEET question is per-tile wherever the
  // face straddles a cell boundary.
  //
  // *** SO THE CUT BRANCH IS ASKED ABOVE THE ONE-NUMBER GATE, AND THIS
  // PARAGRAPH USED TO SAY THE OPPOSITE. *** It said the branch answers "the
  // sheet question only where the face's three corners AGREE on a winding,
  // which is where one whole-face `w` exists", and named the disagreeing case
  // as still open. But requiring the three corners to carry one `w` IS a
  // whole-face test, and a cut face cannot pass one by construction - so the
  // gate turned away exactly the faces the branch was built for, and the
  // branch could only ever answer cut faces that happened not to look cut.
  // The full argument, including why the copy question cannot vary tile by
  // tile, is at the branch itself below.
  //
  // WHAT IT MEASURED WHILE IT WAS OPEN, kept because it is what named the
  // defect. On `dyadic.51` (three `Cube(2)`s, one at the origin spanning
  // `[0,2]^3` and two exactly coincident spanning `[0.25,2.25]^3`): of its
  // twelve stack groups, six are cut, and in four of those six - EIGHT faces -
  // the three corners read `2,2,3`. Every disagreeing face is a cut face, and
  // the corner reading 3 is always the same POSITION, `(0.25,0.25,0.25)`, held
  // by two distinct vertex indices, one per copy. That is the one corner of
  // the coincident pair strictly inside the origin cube, where the winding
  // really IS three. Two of the six cut groups agree at `2,2,2`, so the
  // disagreement was a strict subset of the cut faces and not a relabelling.
  // `dyadic.51` and its three siblings `.102`, `.153` and `.204` now resolve at
  // their exact truths.
  std::vector<char> stack(nT, 0), stackKeep(nT, 0), stackCut(nT, 0);
  for (size_t t = 0; t < nT; ++t) {
    const int m = stacks.multiplicity[t];
    if (m < 2) continue;
    if (vertWMinus.size() != in.NumVert()) {
      fusion.coincidentStackNotAdjudicated = true;
      continue;
    }
    const bool isRep = stacks.representative[t] == static_cast<int>(t);
    // *** THE COPY QUESTION IS WHOLE-FACE EVEN ON A CUT FACE, AND IT NEEDS NO
    // `w`, SO IT IS ASKED ABOVE THE ONE-NUMBER GATE. ***
    //
    // The gate below requires the face's three corners to carry ONE winding.
    // That is a second WHOLE-FACE test, and a cut face cannot pass a
    // whole-face test by construction - straddling a cell boundary is the
    // entire reason it is cut. Standing behind it, the cut arm could only ever
    // answer the cut faces that happen not to look cut.
    //
    // WHY THE COPY QUESTION IS SOUND HERE, and this is a fact about the
    // predicate's DOMAIN rather than a measurement. `CoincidentSheetGroups`
    // takes `const Manifold::Impl&` and NOTHING ELSE - the crossing list is
    // not an argument to it - and its key is three positions in one cyclic
    // order. So the arrangement cannot reach its answer: cutting a face
    // changes which TILES of it are retained, never whether the face is a
    // duplicate of another face, because duplication is defined on the source
    // triangles.
    //
    // AND THE CONFIGURATION THAT WOULD FALSIFY THAT IS EXCLUDED BY THE SAME
    // DEFINITION, not assumed away. Copy status could only vary tile by tile
    // if two faces were duplicates over part of their area and not the rest -
    // a PARTIAL same-facing coplanar overlap. Those faces have different
    // corners, so they are not in a group at all.
    //
    // THE TILES THEMSELVES ARE COINCIDENT TOO, so the question does not even
    // change shape when asked per tile: every member of the group has the same
    // point set, so every member is subdivided by the same lines into
    // congruent tiles, and at each tile position the `m` copies are again
    // exactly coincident, same points, same facing.
    //
    // SO A CUT MEMBER TAKES THE ORDINARY CUT-FACE ANSWER, RESTRICTED TO THE
    // REPRESENTATIVE: a cut face is never dropped whole, and `isRep` is the
    // copy question. The face's TILES are then decided
    // downstream exactly as any cut face's are, and the corners vote one at a
    // time at the `need` loop at the bottom of this function.
    if (cut[t]) {
      stackCut[t] = 1;
      stackKeep[t] = isRep;
      continue;
    }
    // FROM HERE DOWN THE FACE IS UNCUT, so ONE `w` over the whole face is a
    // real thing to want and `faceW[t]` is exactly it - measured in the face's
    // relative interior, on a face nothing crosses. The paragraph above says
    // why this is the right instrument and why the three corners were not.
    //
    // ABSTAIN IS STILL "NO NUMBER" AND STILL MEANS SAY NOTHING. It has two
    // producers (`boolean3.h` at `kFaceLabelAbstain`) and only one of them is
    // narrowed by the partition: a face blinded by a sheet that is genuinely
    // NOT its own duplicate still abstains, and a zero-area face has no two
    // sides to have a `wMinus` at all. Reaching for the corners here instead
    // would be re-deriving a quantity the producer just refused to give.
    if (faceW[t] == kFaceLabelAbstain) {
      fusion.coincidentStackNotAdjudicated = true;
      continue;
    }
    const int w = faceW[t];
    const bool sheetKept = Include(w - m, w, level) == 1;
    stack[t] = 1;
    stackKeep[t] = isRep && sheetKept;
  }

  // A STACK FACE IS NOT FORCED CUT BY THE ABSTENTION, because the arm above
  // does not read the label it abstained from giving.
  for (size_t t = 0; t < nT; ++t)
    if (faceW[t] == kFaceLabelAbstain && !stack[t]) cut[t] = 1;

  int dropped = 0;
  std::vector<char> keep(nT, 0);
  for (size_t t = 0; t < nT; ++t) {
    if (stack[t]) {
      keep[t] = stackKeep[t] && !fusion.FragDropped(static_cast<int>(t));
      if (!keep[t] && !fusion.FragDropped(static_cast<int>(t))) ++dropped;
      continue;
    }
    if (stackCut[t]) {
      keep[t] = stackKeep[t] && !fusion.FragDropped(static_cast<int>(t));
      if (!keep[t] && !fusion.FragDropped(static_cast<int>(t))) ++dropped;
      continue;
    }
    if (cut[t]) {
      keep[t] = 1;
      continue;
    }
    keep[t] = faceW[t] == level && !fusion.FragDropped(static_cast<int>(t));
    if (!keep[t] && !fusion.FragDropped(static_cast<int>(t))) ++dropped;
  }
  if (dropped > 0) fusion.fragDrop.assign(nT, 0);
  for (size_t t = 0; t < nT; ++t) {
    const bool drop = (stack[t] || stackCut[t])
                          ? !stackKeep[t]
                          : (!cut[t] && faceW[t] != level);
    if (drop && !fusion.FragDropped(static_cast<int>(t)))
      fusion.fragDrop[t] = 1;
  }

  // A CUT STACK MEMBER VOTES PER CORNER, NOT ONCE FOR THE WHOLE FACE.
  //
  // This used to read one `stackCutVote[t]`, filled with the face's own
  // `Include(w - m, w)` and applied to all three corners. That is a WHOLE-FACE
  // test, and on a cut face there is no whole-face `w` to take it with - the
  // face straddles a cell boundary, which is the entire reason it is cut. The
  // per-corner form is THE SAME FUNCTION WITH THE SAME `m`, asked at a point
  // where `wMinus` is a measurement rather than a summary.
  //
  // IT PRESERVES TODAY'S ANSWER BY CONSTRUCTION WHEREVER TODAY'S ANSWER
  // EXISTED. The old form was only ever reached behind a gate requiring all
  // three corners to carry one `w`, and there `Include(w_c - m, w_c)` is
  // `Include(w - m, w)` at every corner. So this cannot move a face the gate
  // admitted; what it can do is answer one the gate turned away.
  //
  // `m` IS THE FACE'S GROUP SIZE AND NOT A SHEET COUNT AT THE CORNER, and
  // where a corner also sits on a DIFFERENT stack its true `wPlus` is below
  // `w_c - m`. The whole-face form it replaces carried the identical
  // limitation with the identical `m`; it is written down here because this is
  // now asked at a point where the two could come apart.
  std::vector<char> need(nV, 0);
  for (size_t t = 0; t < nT; ++t)
    for (const int c : {0, 1, 2}) {
      const int v = in.halfedge_.Start(3 * static_cast<int>(t) + c);
      // A DROPPED FACE SUPPLIES NO SLOT, AND THE `cut` BRANCH USED TO LET ONE.
      //
      // The three branches all answer "does THIS face want an output vertex at
      // `v`", and two of them already account for the fuse: `keep[t]` carries
      // `!fusion.FragDropped(t)` in every arm that computes it, and
      // `stackCut`'s `Include` is a fresh reading of the winding. **The `cut`
      // branch alone answered `i03[v] != 0`, which is the array this loop is
      // about to overwrite** - so a face the fuse had already dropped could
      // re-assert a slot from the value's own previous self, with nothing left
      // in the star to carry it ([[a-predicate-about-the-passs-own-output]]).
      //
      // THAT MATTERS BECAUSE OF WHAT THE ARRAY IS FOR. Step 6's
      // `edgeEndpointTerm` states the contract in its own words - *"`i03[v] !=
      // 0` says `v` owns an output slot SOMEWHERE in its star"* - and
      // `SizeOutput` funds `|i03[v]|` slots at `v` in every face it corners
      // that reaches it (`CornerVisitExtraHalfSlots` takes the slot back from
      // a face that does not) while `DuplicateHalfedges` emits
      // `WholeEdgeCopies` copies of an uncut
      // edge, which read `|i03|` at its ends. A vertex whose whole star is
      // dropped is not entitled to any of that.
      //
      // BOTH POPULATIONS, AND THE PROPERTY THAT SEPARATES THEM, READ FROM A RUN
      // over the whole 2,695-pose ledger (`cru-claude-perface`):
      //   INTENDED: a vertex EVERY one of whose incident faces the fuse has
      //     dropped, AND whose label bit says it is nonetheless on the emitted
      //     boundary. **76 vertices over 8 poses**, on 40 distinct positions -
      //     `retess.dyadic.42.s2`, `retess.reflex.notch.119.s2`,
      //     `retess.dyadic.364.s2`, `retess.reflex.mirror.30.s2`,
      //     `reflex.notch.124`, `reflex.mirror.0`, `retess.dyadic.224.s2`,
      //     `retess.reflex.mirror.51.s2`. Every one of the 76 got its bit from
      //     THIS branch and from no other (a per-branch readout: 76 of 76).
      //   EXCLUDED: a vertex with any incident face still on the output.
      //   SEPARATED: computing both answers at every vote, the repair moves
      //     **76 vertices and 0 of them has a live face in its star** - a total
      //     separation rather than a correlation.
      //
      // THE SECOND CONJUNCT ABOVE WAS MISSING AND THE SENTENCE WAS FALSE AS
      // WRITTEN (`cru-claude-sharedpoint`, the commit after the one that wrote
      // it). It named the INTENDED population as "a vertex every one of whose
      // incident faces the fuse has dropped" and gave 76 for it. **That
      // configuration is 8,499 vertices on 8,311 distinct positions and 25,290
      // faces, over 332 poses of the 2,695-pose ledger, and 285 of those poses
      // PUBLISH AT THEIR EXACT TRUTH.** A fully dropped vertex star is the
      // ORDINARY outcome of the coplanar fuse at any zero-measure contact, not
      // a rarity. 76 is what the repair MOVES - the 0.9% where the label ALSO
      // reads `i03 != 0` - and reading it as the configuration invites the next
      // reader to treat a common, correct state as the defect
      // ([[a-comment-can-be-false-the-day-it-is-written]]).
      //
      // AND THE DROP ITSELF IS CORRECT - DISSECTED, NOT ASSUMED. At
      // `reflex.mirror.0` the two parts are exact complements in `[0,4]^3`
      // (`Cube(4) - Cube(2)` against `Cube(2)`), so their whole contact is zero
      // measure: three 2x2 squares in `x = 2`, `y = 2`, `z = 2`. `(2,2,2)` is
      // the common corner of all three, held by TWO source-vertex indices - the
      // mirror part's reflex vertex and the cube's max corner - and **EIGHT
      // triangles corner it, in FOUR exactly coincident ANTI-FACING pairs**
      // (`t10`/`t11` on `z = 2`, `t15`/`t16` and `t17`/`t18` on `y = 2`,
      // `t26`/`t27` on `x = 2`; each pair is the same three points with
      // opposite orientation). All eight read `fused = 1, frag = 0`, so
      // producer 1 - the coplanar fuse - drops every one, on `cov = 111,
      // blocked = 0`.
      //
      // **THE POINT IS STRICTLY INTERIOR TO THE UNION**: by the two parts' own
      // box coordinates the winding is 1 in all eight octants around it, so
      // `{w >= 1}` is the whole neighbourhood and a correct output carries no
      // surface there at all. Checked at the published surface rather than
      // inferred - the pose publishes 14 vertices and 24 triangles at volume 64
      // = truth, genus 0, one component, and **NOT ONE of the 14 is
      // `(2,2,2)`**. So the answer to "where does the output get that point's
      // neighbourhood" is NOWHERE, AND IT MUST NOT: two exactly coincident
      // anti-facing sheets bound nothing between them
      // ([[zero-measure-contact-is-not-an-overlap]]).
      //
      // FORCING CONTROL, LIVE BOTH WAYS on the whole ledger in DEBUG+ASSERT.
      // Un-fusing every face that corners such a vertex reads **2285, `+0 /
      // -5`**, and the five are EXACTLY the five publishing poses of the eight
      // above, name for name, each going to NO ANSWER at
      // `kFacePairSegmentParity` or `kFaceBagsCloseIntoCycles`. The complement
      // - fuse ONLY that population - reads **2273, `+0 / -17`**. Its effective
      // reach is **324 faces**, not the 25,290 it nominates (31,415 finally
      // fused against 31,091), because the per-face retention below re-drops
      // almost all of them under its own guard. (That fuse is deleted.)
      //
      // WHAT REMAINS WRONG AND IS NOT REPAIRED HERE. `i03[v] =
      // Include(wMinus[v] - 1, wMinus[v])` reduces to `wMinus == 1`, and that
      // reduction assumes the PLUS side is `wMinus - 1`. At these points
      // `wMinus = 1` is HONEST at both indices - the two minus sides are
      // OPPOSITE half-spaces and both read 1 - so the plus side is 1 as well
      // and the reduction is what fails (8.8579: no single per-vertex plus side
      // exists at a coincident surface). The surviving pre-retention bit is
      // MEASURED INERT at both of `decide()`'s consumers over the whole ledger:
      // **0 of 91** non-buried partner-sheet stops would have been buried but
      // for such a bit, and the whole-fuse guard's `hasCut` is true **7** times
      // corpus-wide with **0 of its 4** remainders coming from such a corner
      // alone. All 8 poses carrying the bit read `stops = 0` and
      // `guardCut = 0`, so it is never even evaluated consequentially there.
      // **That is a corpus fact, not a theorem** - `decide()`'s buried-stop
      // rule glosses `i03 == 0` as "strictly inside the solid", and the
      // converse is false at all 8,311 of these positions.
      //
      // NO ARITHMETIC. One integer read of the face's own fuse disposition,
      // added to an integer read of `i03`. No epsilon, band, tolerance,
      // snapping, recentering, length threshold, voting, or integer/dyadic
      // special case, and no position is touched.
      //
      // A FACE CUT ONLY AT ITS RIM VOTES FROM ITS CORNER'S OWN LABEL, like any
      // cut face. It used to vote from `faceW[t]` (its centroid) instead, on
      // the premise that a rim-only cut leaves `faceW` one number over the
      // whole open face. That held while a coplanar contact was a zero-width
      // seam. Under the one-mesh move (`Moved::Self`) a contact can become a
      // slab whose edge is a chord from one rim record to another, cutting a
      // corner off the face: the corner is buried and `wMinus` says so, while
      // the centroid reads 1. Witnesses: `cop.butt.diag.x` (corner `(2,4,4)`)
      // and `dyadic.401` (corners `(2,2,2)` and `(2,2,0.25)`).
      const bool vote =
          stackCut[t] ? Include(vertWMinus[v] - stacks.multiplicity[t],
                                vertWMinus[v], level) == 1
          : cut[t] ? (i03[v] != 0 && !fusion.FragDropped(static_cast<int>(t)))
                   : keep[t];
      if (vote) need[v] = 1;
    }
  for (size_t v = 0; v < nV; ++v) i03[v] = need[v] ? 1 : 0;
}

struct FlatFlatJunction {
  int other = -1;
  bool owns = false;
};

// THE PER-ROW DECISION. `direction` is the row's `i12 < 0`, which is what the
// two-face rule turns into `isStart`.
//
// EVERY RECORD IS A PIERCE OF THE MOVED FACE'S INTERIOR, so its point bounds
// the two pairs the two-face rule names - upstream's `AddNewEdgeVerts` reading
// of a `Kernel12` record (`cru-claude-kernelonly`, link L2). Under the per-part
// move (`Moved::Self`, boolean3.cpp) a record exists only where `Kernel12`
// finds the moved edge piercing the moved face, and there the crossing is
// strictly inside the moved face. The graze, face-vertex and in-plane strata
// this used to decide from the input's coordinates (`GrazedHalfedge`) are
// deleted with every arm that read them.
//
// THE ONE OTHER ARM IS THE FLAT-FLAT JUNCTION `SegmentEndpointDelivery`
// builds: two records that are the reciprocal views of two flat diagonals at
// one committed point route the four incident triangles once, by their local
// cones (`MeetLeavesBothFaces`), and only the owning view delivers. Returns
// true when the junction decided the row.
bool AppendRowDelivery(const Manifold::Impl& in, int edge, int face,
                       bool direction, std::vector<SegmentEndpoint>* out,
                       const FlatFlatJunction* junction = nullptr) {
  if (junction != nullptr && junction->other >= 0) {
    if (!junction->owns) return true;
    const int heEdge[2] = {edge, in.halfedge_.Pair(edge)};
    const int heOther[2] = {junction->other,
                            in.halfedge_.Pair(junction->other)};
    for (const int heX : heEdge)
      for (const int heY : heOther) {
        const WedgeAnswer wedge = MeetLeavesBothFaces(in, heX, heY, -1);
        if (!wedge.decided || wedge.direction == 0) continue;
        const int x = heX / 3;
        const int y = heY / 3;
        const NewEdgeKey key = SelfKeyOrder::Key(x, y, true);
        out->push_back(
            {key.faces, x < y ? wedge.direction < 0 : wedge.direction > 0});
      }
    return true;
  }
  AppendTwoFaceDelivery(in, edge, face, direction, out);
  return false;
}

// The three coordinates' BITS, with `-0` folded onto `+0`. Sameness of
// committed points is exact equality of committed coordinates and point
// grouping is a SORT - `HYBRID-COMMIT-ONCE-DESIGN.md` 1.2 (L2), reused rather
// than re-derived.
//
// *** THE NEAR BAND IS NO LONGER EMPTY, AND THAT WAS THIS RULE'S WHOLE
// JUSTIFICATION. *** "MEASURED over the 1,088 committed poses: every
// coincidence is exact in bits and the near-but-not-bit-equal band is EMPTY,
// which is what makes this need no trigger and no rounded-zero decision" stood
// here. 1,088 is RANDOM plus DYADIC - two families - and re-measured over all
// five at this tip (`cru-stale-scope-sweep`, 2026-08-08) the band holds **23
// pairs of committed points in 19 REFLEX poses**, against 2,182 pairs that are
// bit-equal:
//
//     reflex.ell.12  epsilon 4e-12  separation 2.22e-16
//                    (1.0000000000000002, 1, 2) vs (1, 1, 2)
//     reflex.ell.31  epsilon 4e-12  separation 1.11e-16
//                    (0.5, 0.5, 2) vs (0.50000000000000011, 0.5, 2)
//
// One to two ulp apart, which is 2.8e-5 of ONE EPSILON - so the consumers of
// this grouping (REPAIR 4's one-edge-one-position-one-cut dedup and the
// delivery dedup, plus a graze survivor sort since deleted) see two points
// where the geometry has one. Those pairs come from the
// ell arm, whose part is built by a boolean and therefore carries CONSTRUCTED
// vertices; the exactly-dyadic families are still 0 of 19,818.
//
// **17 OF THE 23 ARE IN POSES THAT RESOLVE** (`reflex.ell.31 32 33 36 42 61 63
// 66 82 87 88 91 92 93`), and every one of those answers has symmetric
// difference 0 today - so this is not a wrong solid, it is a stated
// precondition that has stopped being true underneath a published answer
// ([[conservative-keep-is-not-automatically-safe]]). The rule is UNCHANGED
// here on purpose: adding a trigger or a rounded-zero decision is the
// commit-once identity question `HYBRID-COMMIT-ONCE-DESIGN.md` owns and the
// owner ratified, not a comment fix.
std::array<uint64_t, 3> PositionBits(const vec3& v) {
  std::array<uint64_t, 3> out{};
  for (const int c : {0, 1, 2}) {
    const double x = v[c] == 0.0 ? 0.0 : v[c];
    uint64_t bits = 0;
    std::memcpy(&bits, &x, sizeof(bits));
    out[c] = bits;
  }
  return out;
}

// WHERE THE TRIPLE POINTS ARE, AND WHICH SHEETS MEET AT EACH - one entry per
// (triple point, one of its three source faces), sorted.
//
// IT USED TO BE THE POSITION ALONE and that was refuted by review: the
// delivery stand-down below is a statement about the sheets that meet at a
// point, and a bare position cannot say which those are. The face half is what
// scopes it.
using TripleFaceAt = std::vector<std::pair<std::array<uint64_t, 3>, int>>;

// Is ANY triple point committed at these bits?
bool ATriplePointIsAt(const TripleFaceAt& tripleAt,
                      const std::array<uint64_t, 3>& bits) {
  const auto it = std::lower_bound(
      tripleAt.begin(), tripleAt.end(), bits,
      [](const std::pair<std::array<uint64_t, 3>, int>& entry,
         const std::array<uint64_t, 3>& want) { return entry.first < want; });
  return it != tripleAt.end() && it->first == bits;
}

// Is `face` one of the sheets that meet at a triple point committed at these
// bits?
bool TheSheetMeetsAt(const TripleFaceAt& tripleAt,
                     const std::array<uint64_t, 3>& bits, int face) {
  return std::binary_search(tripleAt.begin(), tripleAt.end(),
                            std::make_pair(bits, face));
}

bool ATripleDeliversPairAt(const TriplePoints& triples,
                           const std::array<uint64_t, 3>& bits,
                           const std::pair<int, int>& faces) {
  constexpr int pairFace[3][2] = {{0, 1}, {0, 2}, {1, 2}};
  for (size_t t = 0; t < triples.faces.size(); ++t) {
    if (PositionBits(triples.pos[t]) != bits) continue;
    for (const int slot : {0, 1, 2}) {
      if (!triples.Delivers(t, slot)) continue;
      const std::array<int, 3>& f = triples.faces[t];
      if (SelfKeyOrder::Key(f[pairFace[slot][0]], f[pairFace[slot][1]], true)
              .faces == faces)
        return true;
    }
  }
  return false;
}

// ---------------------------------------------------------------------------
// ONE PRODUCER-CERTIFIED PHYSICAL EDGE PAIR, ONE ORDINARY POSITION.
//
// `Intersect12_` publishes a key only when BOTH named source edges produced a
// transverse ordinary spelling. It also keeps every raw `Kernel12::v12` so
// the producer remains observable and so distinct raw points are not merged
// early. This adapter runs after `OnePointPerEdgeAndPlane`: each ordinary
// edge-plane class has now selected its existing construction, and the lowest
// row in the reciprocal physical-edge class supplies that already-constructed
// position to the rest. No receipt position and no geometric predicate is
// read here. The key is the structural provenance supplied by the producer.
//
// UNION IS GLOBAL. One ordinary row can participate in more than one certified
// key, so all keys are joined before any representative is chosen. This keeps
// the transitive commit-once behavior of the deleted downstream discovery pass
// without rediscovering edge pairs or re-running its coplanarity decision.
Intersections ReuseOrdinaryEdgePairPositions(const Manifold::Impl& in,
                                             Intersections selfX) {
  ZoneScoped;
  if (selfX.ordinaryEdgePair.empty()) return selfX;

  const size_t n = selfX.p1q2.size();
  std::vector<size_t> up(n);
  for (size_t k = 0; k < n; ++k) up[k] = k;
  const auto root = [&up](size_t x) {
    while (up[x] != x) x = up[x] = up[up[x]];
    return x;
  };

  // AN IN-PLANE ROW IS NEVER A MEMBER, by the predicate that makes it one
  // (`EdgeInFacePlane` is `SegmentInTrianglePlane` on the face's own corners,
  // `cru-claude-bitclose`). Its
  // point is a COPY of one of its own clip's ends, which `InPlaneClipEnd` reads
  // back to learn WHICH end the producer chose, so overwriting it with another
  // row's crossing breaks that read; and an edge lying in the face's plane has
  // no single point there to share anyway. The direction test alone does not
  // say so: `dot(n, b - a)` and the two endpoint heights are different rounding
  // chains, and `OnePointPerEdgeAndPlane`, which had the same shape, joined
  // eight in-plane rows on `frame.self`. Here it is reached 0 times on the
  // 2,695-pose ledger; it is the same guarantee.
  const auto rows = [&](int edge, int face, std::vector<size_t>& out) {
    const vec3 direction = in.vertPos_[in.halfedge_.End(edge)] -
                           in.vertPos_[in.halfedge_.Start(edge)];
    if (la::dot(SourceNormal(in, face), direction) == 0.0) return;
    if (EdgeInFacePlane(in, edge, face)) return;
    const std::array<int, 2> key{edge, face};
    auto it = std::lower_bound(selfX.p1q2.begin(), selfX.p1q2.end(), key);
    while (it != selfX.p1q2.end() && *it == key) {
      out.push_back(static_cast<size_t>(it - selfX.p1q2.begin()));
      ++it;
    }
  };

  bool any = false;
  for (const std::array<int, 2>& edges : selfX.ordinaryEdgePair) {
    DEBUG_ASSERT(edges[0] < edges[1], logicErr,
                 "ordinary edge-pair key must be sorted and distinct");
    const int a = edges[0];
    const int b = edges[1];
    const int ap = in.halfedge_.Pair(a);
    const int bp = in.halfedge_.Pair(b);
    DEBUG_ASSERT(ap >= 0 && bp >= 0, topologyErr,
                 "ordinary edge-pair key must name two physical edges");

    std::vector<size_t> sideA;
    std::vector<size_t> sideB;
    for (const int edge : {a, ap}) {
      rows(edge, b / 3, sideA);
      rows(edge, bp / 3, sideA);
    }
    for (const int edge : {b, bp}) {
      rows(edge, a / 3, sideB);
      rows(edge, ap / 3, sideB);
    }
    std::sort(sideA.begin(), sideA.end());
    sideA.erase(std::unique(sideA.begin(), sideA.end()), sideA.end());
    std::sort(sideB.begin(), sideB.end());
    sideB.erase(std::unique(sideB.begin(), sideB.end()), sideB.end());
    DEBUG_ASSERT(!sideA.empty() && !sideB.empty(), logicErr,
                 "producer-certified ordinary pair lost a reciprocal row");
    if (sideA.empty() || sideB.empty()) continue;

    const size_t anchor = sideA.front();
    for (const size_t k : sideA) up[root(k)] = root(anchor);
    for (const size_t k : sideB) up[root(k)] = root(anchor);
    any = true;
  }
  selfX.ordinaryEdgePair.clear();
  if (!any) return selfX;

  std::vector<size_t> first(n, n);
  for (size_t k = 0; k < n; ++k) {
    const size_t r = root(k);
    if (first[r] == n) first[r] = k;
  }
  for (size_t k = 0; k < n; ++k) selfX.v12[k] = selfX.v12[first[root(k)]];
  return selfX;
}

// WHICH FACE PAIRS EACH RETAINED CROSSING'S POINT BOUNDS, for the whole list.
//
// The dedup is the ONE merge this makes: two deliveries at the SAME committed
// position bits to the SAME face pair become one. It is (L2) applied to a
// `(point, pair)` tag, and its failure mode is parity-visible - if two DISTINCT
// true points ever commit to identical bits, the pair loses a point and the arm
// at `kFacePairSegmentParity` says so.
SegmentEndpoints SegmentEndpointDelivery(
    const Manifold::Impl& in, const Intersections& selfX, const Vec<int>& i12,
    const Vec<int>& i03, const CoplanarFusion& fusion,
    const TriplePoints& triples, const TripleFaceAt& tripleAt,
    EdgePairEvents* edgePairState) {
  SegmentEndpoints out;
  out.rowStart.assign(i12.size() + 1, 0);
  out.junction.assign(i12.size(), 0);
  // Two ordinary records can be the reciprocal views of two flat diagonals at
  // one committed point. Route their four incident triangles once, by their
  // local cones, instead of treating either recorded face as the owner.
  std::vector<FlatFlatJunction> junction(i12.size());
  std::vector<std::pair<std::array<uint64_t, 3>, size_t>> flatRows;
  for (size_t k = 0; k < i12.size(); ++k) {
    if (i12[k] == 0) continue;
    const int edge = selfX.p1q2[k][0];
    const int face = selfX.p1q2[k][1];
    if (HalfedgeIsFlat(in, edge))
      flatRows.push_back({PositionBits(selfX.v12[k]), k});
  }
  std::sort(flatRows.begin(), flatRows.end());
  for (size_t a = 0; a < flatRows.size();) {
    size_t b = a + 1;
    while (b < flatRows.size() && flatRows[b].first == flatRows[a].first) ++b;
    if (b - a == 2) {
      const size_t k0 = flatRows[a].second;
      const size_t k1 = flatRows[a + 1].second;
      const int e0 = selfX.p1q2[k0][0];
      const int e1 = selfX.p1q2[k1][0];
      const int p0 = in.halfedge_.Pair(e0);
      const int p1 = in.halfedge_.Pair(e1);
      const auto incident = [](int face, int edge, int pair) {
        return face == edge / 3 || face == pair / 3;
      };
      if (std::max(e0, p0) != std::max(e1, p1) &&
          incident(selfX.p1q2[k0][1], e1, p1) &&
          incident(selfX.p1q2[k1][1], e0, p0)) {
        const bool first = e0 < e1;
        junction[k0] = {e1, first};
        junction[k1] = {e0, !first};
      }
    }
    a = b;
  }
  for (size_t k = 0; k < i12.size(); ++k) {
    if (i12[k] != 0) {
      const size_t before = out.pairs.size();
      out.junction[k] =
          AppendRowDelivery(in, selfX.p1q2[k][0], selfX.p1q2[k][1], i12[k] < 0,
                            &out.pairs, &junction[k]);
      // THE TRIPLE RECORD OWNS EVERY DELIVERY AT ITS POSITION.
      // The row's own CUT of its own source edge is NOT owned - the edge can be
      // exposed on one side of the meet, and then it owes that cut.
      //
      // The GRAZE reason, which is why this started as a graze-only rule: the
      // pierced face's halfedge and the source edge's wedge meet along one line
      // that the point cuts into two rays, and `AppendRowDelivery` hands the
      // point to BOTH - correct only while nothing else passes through the
      // point, because then the winding is the same on both sides. A third
      // sheet crossing there retains exactly one.
      //
      // THE ORDINARY ROW NEEDS IT FOR A DIFFERENT REASON AND THE SCOPE WAS
      // FOLLOWING THE REASON RATHER THAN THE CONCLUSION. A crossing whose point
      // is a triple point delivers `{edgeFace0, pierced}` and
      // `{edgeFace1, pierced}` by the two-face rule, and at a three-plane meet
      // those are two of the three pairs the TRIPLE record already delivers by
      // its arc mask - so one arc is delivered twice and the other, whose
      // retained ray is on the far side of the third sheet, is delivered where
      // it has no retained piece at all. MEASURED on `dyadic.279`: A's `y = 2`
      // diagonal pierces B's `x = 1.5` sheet exactly at `(1.5,2,1.5)` where C's
      // `z = 1.5` sheet passes, the pierced sheet is NOT split there so the row
      // is not a graze, and `{12,14}` carried three points against `{11,14}`'s
      // one. It is not a graze in ANY pose of the class - the graze needs the
      // pierced square split through the point as well, which is the FIVE- and
      // SIX-face meet `cru-dyadic-second` and `cru-dyadic-third` closed.
      if (!tripleAt.empty()) {
        const std::array<uint64_t, 3> bits = PositionBits(selfX.v12[k]);
        // AND IT IS THE ROW'S OWN PAIR-SEGMENT THAT HAS TO PASS THROUGH THE
        // CORNER, WHICH THE POSITION ALONE DOES NOT SAY. ADDED BY REVIEW
        // (`cru-codex-gate1`, a different model): the guard used to be the
        // position and nothing else, so a crossing of two sheets that have
        // nothing to do with this corner - a meet of four or more sheets, or
        // two distinct events committing to the same bits - was erased under
        // the same key. The pierced sheet must be one of the sheets that meet
        // here and the source edge must run on at least one of the others;
        // then the row's segment is one of the segments through the corner and
        // the corner's records own it.
        //
        // THE OBVIOUS TIGHTER FORM - ALL THREE OF THE ROW'S FACES - IS WRONG,
        // AND IT IS WRONG ON COMMITTED INPUT. `dyadic.258` and `dyadic.264`
        // both put a CREASE through the corner: the source edge is the fold
        // between a sheet that meets here and one that does not, and no
        // recorded triple names the far face. Requiring it takes both poses
        // back (1,316 -> 1,314 of 1,770), so the far face is deliberately not
        // asked about. This form is byte-identical per shape to the position-
        // only guard over the whole ledger - it closes a hole nothing committed
        // reaches, which is why it costs nothing and gains nothing.
        if (ATriplePointIsAt(tripleAt, bits)) {
          const int he = selfX.p1q2[k][0];
          const bool sourceMeets =
              TheSheetMeetsAt(tripleAt, bits, he / 3) ||
              TheSheetMeetsAt(tripleAt, bits, in.halfedge_.Pair(he) / 3);
          if (sourceMeets &&
              TheSheetMeetsAt(tripleAt, bits, selfX.p1q2[k][1])) {
            const int pierced = selfX.p1q2[k][1];
            bool tripleDeliversInternalPair = false;
            for (const int source : {he / 3, in.halfedge_.Pair(he) / 3}) {
              if (!TheSheetMeetsAt(tripleAt, bits, source)) continue;
              const std::pair<int, int> internal =
                  SelfKeyOrder::Key(pierced, source, true).faces;
              tripleDeliversInternalPair =
                  tripleDeliversInternalPair ||
                  ATripleDeliversPairAt(triples, bits, internal);
            }
            size_t keep = before;
            for (size_t o = before; o < out.pairs.size(); ++o) {
              const std::pair<int, int>& pair = out.pairs[o].faces;
              const bool whollyInTriple =
                  TheSheetMeetsAt(tripleAt, bits, pair.first) &&
                  TheSheetMeetsAt(tripleAt, bits, pair.second);
              if (!whollyInTriple && !tripleDeliversInternalPair)
                out.pairs[keep++] = out.pairs[o];
            }
            out.pairs.resize(keep);
          }
        }
      }
      // AND A FACE DROPPED WHOLE BOUNDS NOTHING, SO A PAIR NAMING IT HAS NO
      // RETAINED SEGMENT AND NO END, IN THE SAME SHAPE AS THE ONE ABOVE.
      //
      // `FragDropped` is exactly the set `ProtoFaceBitRetention` drops.
      if (fusion.Any()) {
        const auto dead = [&fusion](const SegmentEndpoint& e) {
          return fusion.FragDropped(e.faces.first) ||
                 fusion.FragDropped(e.faces.second);
        };
        size_t keep = before;
        for (size_t o = before; o < out.pairs.size(); ++o)
          if (!dead(out.pairs[o])) out.pairs[keep++] = out.pairs[o];
        out.pairs.resize(keep);
      }
    }
    out.rowStart[k + 1] = static_cast<int>(out.pairs.size());
  }

  // The dedup, as a sort over (position bits, face pair, SENSE, delivery
  // index). The FIRST delivery of each group survives, which keeps the choice a
  // function of the crossing list's own order and of nothing else.
  //
  // THE SENSE IS IN THE KEY AND IT IS WHAT MAKES THE RULE A PROPERTY RATHER
  // THAN A SCOPE. Two arc-ends at ONE position on ONE face pair are the two
  // ends of ONE arc, so they carry OPPOSITE `isStart`; two records naming the
  // SAME end carry the SAME sense and are the duplicate. That is the same
  // sentence the source-edge split dedup above states about itself - "THE SENSE
  // QUALIFIER IS NOT CAUTION, IT IS THE TANGENCY" - asked of the second dedup
  // in this function.
  //
  // IT USED TO BE SCOPED TO GRAZE ROWS INSTEAD, and the scope was doing real
  // work: dropping it WITHOUT the sense costs 87 poses of the 1,992 (87 lost,
  // 0 gained, in all three builds). With the sense in the key the scope is
  // worth exactly nothing - a 0-LINE full-row sweep diff over all 1,992 in
  // no-assert Release, DEBUG+ASSERT and DEBUG/ASSERT=OFF alike - so a list of
  // protected shapes is replaced by a statement about arcs.
  //
  // THE FALSIFIER IS COMMITTED AND IT IS THE SIBLING'S OWN CONTROL. Remove
  // `isStart` from the key below and `cop.butt.nest.x/.y/.z/.zm`,
  // `cop.four.stack.*` and `cop.three.face.*` stop resolving - the same
  // `cop.butt.nest.z` the split dedup names as the pose where its diagonal
  // CROSSES the dead region instead of touching it.
  //
  // WHAT THE OLD PARAGRAPH CLAIMED, AND IT WAS STALE. It said a globally
  // applied version "breaks the same four poses the undecided arm exists to
  // protect - dyadic.229 / 274 / 317 / 319". MEASURED at this tip: the
  // unscoped, unsensed form leaves all four `ok`, character-identical rows,
  // `sym = 0`, and their odd sets read `edges=[] pairs=[]` in the build where
  // both parity loops complete. `AnExactCoplanarOverlapKeepsItsAnswerBeside
  // AGraze` carries the same stale sentence and it is corrected there too.
  // The four poses are still protected by the UNDECIDED ARM, which is a
  // different mechanism and is not touched here.
  //
  // AN EIGHTH COMPONENT NAMING THE KIND OF ARC A COPLANAR PAIR'S CHORD IS -
  // `inPlaneArcKind`, a candidate chord against a truncation arc - WAS HERE AND
  // IS DELETED. It was measured at its own landing as a 0-line ledger diff, and
  // re-measured at 2,676 poses by `cru-claude-jointdel` as a 0-line FULL-ROW
  // sweep diff in all three builds, with the joint deletion of it and the sense
  // below measured too. Its two removed odd face-pair keys came back with it,
  // on two poses that fail either way.
  //
  // WHAT IT CARRIED, so the obligation is placed rather than dropped: a
  // truncation arc is a positive-area side that is a rim of BOTH tiles, real
  // whichever tile survives, while a candidate chord is a side on ONE tile's
  // rim of which only one at a corner is real. Two of those meeting at one
  // position on one pair with the SAME sense are two different arcs, and this
  // key cannot tell them apart. NOTHING IN THE CORPUS REACHES THAT COLLISION
  // TODAY. It becomes reachable when a second end is TRANSPORTED to a fallback
  // position - the held `cru-occurrence-key-plus-second-end.patch`, which costs
  // 176 ledger rows and has never landed. Restore this component with that
  // transport, not before, and the mechanism is recoverable verbatim from
  // `cru-occurrence-key-truncation-vs-candidate.patch`.
  std::vector<std::pair<std::array<uint64_t, 6>, int>> tags;
  tags.reserve(out.pairs.size());
  for (size_t k = 0; k < i12.size(); ++k) {
    const std::array<uint64_t, 3> bits = PositionBits(selfX.v12[k]);
    for (int o = out.Begin(k); o < out.End(k); ++o)
      tags.push_back({{bits[0], bits[1], bits[2],
                       static_cast<uint64_t>(out.pairs[o].faces.first),
                       static_cast<uint64_t>(out.pairs[o].faces.second),
                       out.pairs[o].isStart ? 1u : 0u},
                      o});
  }
  std::sort(tags.begin(), tags.end());
  std::vector<char> drop(out.pairs.size(), 0);
  for (size_t t = 1; t < tags.size(); ++t)
    if (tags[t].first == tags[t - 1].first) drop[tags[t].second] = 1;
  if (std::find(drop.begin(), drop.end(), 1) != drop.end()) {
    std::vector<SegmentEndpoint> kept;
    kept.reserve(out.pairs.size());
    std::vector<int> starts(out.rowStart.size(), 0);
    for (size_t k = 0; k < i12.size(); ++k) {
      for (int o = out.Begin(k); o < out.End(k); ++o)
        if (!drop[o]) kept.push_back(out.pairs[o]);
      starts[k + 1] = static_cast<int>(kept.size());
    }
    out.pairs = std::move(kept);
    out.rowStart = std::move(starts);
  }

  if (edgePairState != nullptr) {
    edgePairState->pairs.clear();
    std::fill(edgePairState->pairStart.begin(), edgePairState->pairStart.end(),
              0);
    for (size_t event = 0; event < selfX.edgePair.size(); ++event) {
      const EdgePairEvent& receipt = selfX.edgePair[event];
      bool active = false;
      for (const int view : {0, 1}) {
        const int s = edgePairState->sense[event][view];
        edgePairState->cut[event][view] = static_cast<char>(s != 0);
        edgePairState->cutIsStart[event][view] = static_cast<char>(s < 0);
        active = active || s != 0;
      }
      std::set<std::pair<int, int>> delivered;
      if (active) {
        const int a = ForwardEdge(in, receipt.edges[0]);
        const int b = ForwardEdge(in, receipt.edges[1]);
        for (const int heA : {a, in.halfedge_.Pair(a)})
          for (const int heB : {b, in.halfedge_.Pair(b)}) {
            const int faceA = heA / 3;
            const int faceB = heB / 3;
            if (faceA == faceB) continue;
            const WedgeAnswer wedge = MeetLeavesBothFaces(in, heA, heB, -1);
            if (!wedge.decided || wedge.direction == 0) continue;
            const NewEdgeKey key =
                SelfKeyOrder::Key(faceA, faceB, /*forward=*/true);
            if (!delivered.insert(key.faces).second) continue;
            const std::array<uint64_t, 3> bits = PositionBits(receipt.pos);
            if (TheSheetMeetsAt(tripleAt, bits, key.faces.first) &&
                TheSheetMeetsAt(tripleAt, bits, key.faces.second))
              continue;
            edgePairState->pairs.push_back(
                {key.faces,
                 faceA < faceB ? wedge.direction < 0 : wedge.direction > 0});
          }
      }
      edgePairState->active[event] =
          static_cast<char>(active && (!edgePairState->pairs.empty() ||
                                       edgePairState->cut[event][0] ||
                                       edgePairState->cut[event][1]));
      edgePairState->pairStart[event + 1] =
          static_cast<int>(edgePairState->pairs.size());
    }
  }
  return out;
}

/// THE OUTPUT CHECK: per FACE, every vertex's IN-degree equals its OUT-degree,
/// AND NO PIECE HAS ZERO LENGTH.
///
/// WHAT THE INVARIANT IS. A face's halfedge bag must close into cycles. Read as
/// a directed multigraph on the face's vertices, a disjoint union of closed
/// walks is exactly a bag where every vertex is left as many times as it is
/// arrived at, so `{startVert}` and `{endVert}` over the face's slot range are
/// the SAME MULTISET. This is the precondition `AssembleHalfedges` states in
/// prose and has never checked - "each vert must be referenced the same number
/// of times as a startVert and endVert" (`face_op.cpp:105-107`).
///
/// THE DEGREE BALANCE IS NOT THE WHOLE PRECONDITION, and the second half was
/// added 2026-08-14 (`cru-cut-term`) because the balance is STRUCTURALLY UNABLE
/// to see the defect that was live behind it. A halfedge `v -> v` - a retained
/// piece of ZERO LENGTH - contributes `v` to BOTH multisets, so it can never
/// unbalance them, and a bag consisting of one real loop plus a self-loop reads
/// perfectly closed. `AssembleHalfedges` then walks the self-loop as a
/// one-point contour: MEASURED on `dyadic.86` (two `Cube(2)`s butted at
/// `y = 2` and offset by a quarter in `x` and `z`), whose bags for two faces of
/// the upper cube come out `3->6, 3->3, 6->3` and `3->3, 10->21, 21->3, 3->10`,
/// both balanced, with vertex 3 at `(0.25, 4, 0.25)`. That raises
/// `pairTri >= 0` at `face_op.cpp`'s "boundary edge did not triangulate with
/// its pair" in an assert build and SEGFAULTS a release one - the whole-ledger
/// Release sweep dies after 836 rows, `dyadic.86` being row 837.
///
/// It is the same KIND of statement as the balance - a cheap structural
/// well-formedness fact about the bag, not a re-derivation of the answer
/// ([[check-well-formedness-not-correctness]]) - which is why it is one
/// condition inside this predicate rather than a second predicate beside it. A
/// zero-length piece is never legitimate: a retained piece bounds a region, and
/// a piece from an output point to itself bounds nothing.
///
/// WHAT IT DOES NOT DO, said plainly: it does not FIX `dyadic.86`, whose
/// assembly is wrong well beyond the self-loop (the upper cube's `z = 0.25`
/// side face comes out cut along a new edge, on a face the lower cube only
/// touches along a line). The pose fails either way. What changes is that it
/// fails through the pass-through route the other ten consistency sites
/// already use, as a `resolved == false` the ledger can carry, instead of
/// taking the process down.
///
/// NO COMMITTED POSE REACHES IT AT THIS COMMIT and the enforcement is honest
/// about that: with `src/` otherwise clean the whole-ledger sweep is
/// byte-identical on all 1,770 rows with and without it. Enforcement tier: the
/// operator's own `resolved` receipt, live in every build, plus a
/// `DEBUG_ASSERT` that is inert by default.
///
/// *** WHAT THE FALSIFIER WAS, AND WHY IT NO LONGER IS (2026-08-14,
/// *** `cru-dyadic-sixth`). This paragraph used to say "narrow the receipt's
/// grazed scope in `FindCoplanarFusion` to its piercer half and `dyadic.86`
/// raises HERE, measured", and that WAS true: the self-loop above is `f5`'s
/// and `f6`'s bag on that pose. The PRODUCER defect it was reporting is fixed
/// - the `rowVert` redirect in `AssembleRetainedSurface` was reading `vP2R` at
/// a BURIED source vertex, where the exclusive scan hands back the next
/// included vertex's slot - so with the grazed scope now deleted `dyadic.86`
/// assembles to `vol = 16 = truth` and does not reach this check at all. To
/// reproduce the self-loop, put that guard back.
///
/// WHY THIS SITE, and DO NOT MOVE IT DOWNSTREAM. Both of the natural-looking
/// alternatives were built and MEASURED against the real defect
/// (`TAIL-NECESSITY.md` section 6), and both fail:
///
///   * `IsManifold()` after `ReorderHalfedges` is NEVER REACHED in a build
///     where an assert is compiled in - `Face2Tri` hands the triangulator a
///     one-point contour and `HalfedgeTriangulation::Finalize` throws first,
///     "triangulation has unpaired halfedges". That is the same trap that keeps
///     `CleanupTopology`'s own `DEBUG_ASSERT(IsManifold())` (`edge_op.cpp:110`)
///     from ever firing. In Release it would fire, and in Release it is
///     compiled out. A check that only runs where it does not exist is not a
///     check.
///   * A `pairedHalfedge`-involution test over this same bag DOES NOT FIRE. The
///     `Pair` non-permutation the hang walks on (`Pair(0) == Pair(6) == 2`
///     while `Pair(2) == 6`) is MANUFACTURED by `Face2Tri` plus
///     `ReorderHalfedges` out of the open chain; in the bag itself the
///     involution is intact. It is the CONSEQUENCE, not the defect.
///
/// So the site is BEFORE the triangulator and the predicate is the degree
/// balance. Anything "simpler" is one of the two refuted forms above.
///
/// WHY A CHECK RATHER THAN A PRODUCER FIX. Both: `51725832` fixed the producer
/// defect this catches. What has no mechanism is the BOUNDARY - our output is
/// meant to be valid input to `Face2Tri` and then to `SimplifyTopology`, and
/// nothing said so. `SimplifyTopology` "detected" the last violation by
/// spinning forever on it.
///
/// WHY PARITY COUNTS DO NOT SUBSUME IT. `RemoveOverlaps3D`'s consistency count
/// is three parity sums keyed by source edge, by face PAIR and by face, and all
/// three read EVEN on the witness. Parity per key is necessary for closure and
/// not sufficient - closure is per-face per-VERTEX, and no arm looks at a
/// vertex inside a face.
///
/// ENFORCEMENT TIER: TWO TIERS, AND THE PARAGRAPH HERE SAID ONLY THE FIRST.
/// It claimed this "compiles out of a release build entirely", which stopped
/// being true at `9bc61532` (found by `cru-codex-gate1`, a different model,
/// and repaired by `cru-gate-repair`). What is true:
///
///   * the LOUD form is TESTS/SANITIZERS and is INERT BY DEFAULT -
///     `DEBUG_ASSERT` needs `MANIFOLD_DEBUG` AND `MANIFOLD_ASSERT`, and both
///     default OFF (`CMakeLists.txt:40-41`);
///   * the QUIET form runs in EVERY build. The caller evaluates this predicate
///     unconditionally into `bagsClose` and its release arm sets `openBag` and
///     falls back to the pass-through, which is the operator's own `resolved`
///     receipt rather than a new release-build invariant check - the ninth
///     consistency site brought level with the other eight. Read that caller
///     before changing this one.
///
/// It is deliberately NOT behind `ManifoldParams().intermediateChecks`, which
/// defaults false (`common.h:696`) and is why the two asserts below it do not
/// run even in the loudest build.
///
/// `openFaces` IS THE COUNT BEHIND THE BOOL, AND IT IS ONE LOOP RATHER THAN
/// TWO (`OpenFaceBagCount`, `remove_overlaps3.h`). A null pointer - every
/// shipped caller - leaves the two early returns exactly as they are, so
/// release pays nothing and stops at the first open face. A non-null one asks
/// the SAME two tests about every face and records how many failed; the
/// returned bool is then `*openFaces == 0`, so the assertion and the readout
/// cannot disagree. Note a face is counted ONCE however many ways its bag is
/// open, and the zero-length piece counts its face like any other failure -
/// both are stated in the header rather than left to be inferred.
[[maybe_unused]] bool FaceBagsCloseIntoCycles(
    const Vec<int>& faceEdge, const VecView<const Halfedge>& faceHalfedge,
    int* openFaces = nullptr) {
  std::vector<int> starts;
  std::vector<int> ends;
  if (openFaces != nullptr) *openFaces = 0;
  for (size_t face = 0; face + 1 < faceEdge.size(); ++face) {
    starts.clear();
    ends.clear();
    bool open = false;
    for (int edge = faceEdge[face]; edge < faceEdge[face + 1]; ++edge) {
      // The zero-length piece, which the multiset comparison below cannot see.
      if (faceHalfedge[edge].startVert == faceHalfedge[edge].endVert) {
        if (openFaces == nullptr) return false;
        open = true;
        break;
      }
      starts.push_back(faceHalfedge[edge].startVert);
      ends.push_back(faceHalfedge[edge].endVert);
    }
    if (!open) {
      std::sort(starts.begin(), starts.end());
      std::sort(ends.begin(), ends.end());
      if (starts != ends) {
        if (openFaces == nullptr) return false;
        open = true;
      }
    }
    if (open) ++*openFaces;
  }
  return openFaces == nullptr || *openFaces == 0;
}

// HOW THE PARTIAL-EDGE WRITER TREATS EACH SOURCE EDGE'S ENDPOINTS, per source
// halfedge `h`, for the end at `Start(h)`: `kUncut` when the edge has no split
// list (the whole-edge writer's), else whether `AppendPartialEdges` writes that
// endpoint (`EndpointCopiesWritten`). Each list is copied and placed exactly as
// the writer places it (`PlaceAlongEdge`), so this is the writer's decision
// read early rather than a second derivation of it, and it is read ONCE per
// list for every consumer: the slot budget and the fan grouping. `edgesP` must
// be the map the writer will be handed: after the fuse's withdrawal, and with
// nothing added after. `walkOrdered` is the writer's own switch for the
// endpoint rule (`AppendPartialEdges` keys it on `walkRank != nullptr`).
Vec<CutEnd> CutEndsAt(const Manifold::Impl& outR, const Manifold::Impl& in,
                      const concurrent_map<int, std::vector<EdgePos>>& edgesP,
                      bool walkOrdered) {
  Vec<CutEnd> cut(in.halfedge_.size(), CutEnd::kUncut);
  for (const auto& value : edgesP) {
    const int h = value.first;
    std::vector<EdgePos> list = value.second;
    PlaceAlongEdge(outR, in, h, list);
    const EndpointCopies copies = EndpointCopiesWritten(list, walkOrdered);
    cut[h] = copies.start ? CutEnd::kWritten : CutEnd::kNotWritten;
    cut[in.halfedge_.Pair(h)] =
        copies.end ? CutEnd::kWritten : CutEnd::kNotWritten;
  }
  return cut;
}

// How many more starts than ends a face-pair list holds. Zero for a list whose
// retained pieces are all complete.
int StartsLessEnds(const std::vector<EdgePos>& list) {
  int n = 0;
  for (const EdgePos& e : list) n += e.isStart ? 1 : -1;
  return n;
}

// ONE OUTPUT RECORD PER FAN AT A VERTEX WHERE TWO OF THE MESH'S OWN SHEETS
// CROSS (`VerticesWhereSheetsCross`). Returns, per source halfedge `h`, the
// output record at its start (`2 * h`) and at its end (`2 * h + 1`) - or EMPTY
// when no such vertex has more than one fan, and then `vP2R` names every corner
// as it always has.
//
// WHY. At such a vertex the pass can join each sheet's faces to the other
// sheet's across the crossing - an edge contact joins across - and the faces
// around the vertex then form two cycles, not one. One record for both is a
// PINCHED vertex, which is not a publishable output: the producer emits one
// record per fan, at the same position, and leaves nothing for the cleanup to
// split. MEASURED at
// the 34-triangle witnesses (`EdgeTouch.*`): the foot's eight faces form two
// 4-cycles, one cone around each empty quadrant between the columns.
//
// THE GROUPING IS DECIDED BEFORE ANYTHING IS WRITTEN, from what each writer is
// about to write at the vertex. Every halfedge there is one of three things,
// and each joins the two faces it lies between:
//   1. an UNCUT source edge, written `WholeEdgeCopies` times when it has no
//      split list and both its faces are kept (`wholeHalfedge`);
//   2. a CUT source edge whose endpoint copy there is written
//      (`EndpointCopiesWritten` on its split list, the writer's own rule);
//   3. a segment end the shared-vertex writer will write there (`ends`).
// 1 and 2 are read through `EdgeEndsWrittenAt` with `CutEndsAt`, the same
// reading the slot budget takes, so the two cannot disagree about an edge.
// The faces joined this way are the fans. Read: indices, `i03`, the split
// lists the walk built and the segment ends already decided. No position is
// compared here; the one piece of arithmetic is the writer's own placement of
// a split list along its edge (`PlaceAlongEdge`), called so that 2 reads the
// decision the writer makes rather than a second derivation of it. Nothing is
// constructed - each extra record is a copy of the source vertex, as the
// vertex's own record is.
//
// THE TWO POPULATIONS. MEANT: a vertex where sheets cross whose star the
// writers split into two or more cycles - the edge-touch feet. LEFT ALONE:
// every other vertex, including such a vertex whose star stays one cycle; and
// every vertex of an input whose parts are disjoint shells, since none is
// marked there. The fan holding the smallest outgoing halfedge whose corner
// has a written edge keeps the vertex's own record (a corner with none is in
// no fan), so a vertex with one fan is written exactly as before.
//
// A FACE IS KEPT NEAR ITS CORNER IN NO WEDGE, ONE OR TWO. Two where two other
// faces of the vertex cross it and the part between them is buried: both its
// own edges are written there and two segments end there. The two wedges can
// belong to different fans, so they are grouped apart. Which edge bounds which
// is direction alone: a wedge's boundary arrives at the corner by one edge and
// leaves by the other, so the face's outgoing edge goes with the segment that
// arrives and its incoming edge with the one that leaves. Asserted: as many
// written edges leave the corner as arrive, and at most one segment each way.
// More segments than that would be three wedges or more, which direction does
// not tell apart. In a no-assert build those wedges share a record, a pinched
// vertex the cleanup splits. An unequal count leaves the face's bag open,
// which `kFaceBagsCloseIntoCycles` reports.
//
// `cutEnds` is `CutEndsAt` of the split lists the writer is handed, read with
// the writer's own switch for the endpoint rule, so the grouping and the writer
// read one input.
Vec<int> CornerRecordsPerFan(Manifold::Impl& outR, const Manifold::Impl& in,
                             const Vec<char>& sheetsCross,
                             VecView<const char> edgeKept, const Vec<int>& i03,
                             const Vec<int>& vP2R,
                             const Vec<char>& wholeHalfedge,
                             const Vec<CutEnd>& cutEnds,
                             const std::vector<SharedVertexSegmentEnd>& ends) {
  Vec<int> cornerRecord;
  std::map<int, std::vector<int>> star;
  for (size_t h = 0; h < in.halfedge_.size(); ++h) {
    const int v = in.halfedge_.Start(static_cast<int>(h));
    if (sheetsCross[v] && i03[v] != 0) star[v].push_back(static_cast<int>(h));
  }
  for (const auto& [v, out] : star) {
    // Two nodes per face corner at `v`, which is named by its outgoing
    // halfedge `out[i]`: `2 * i` is the wedge that edge bounds and `2 * i + 1`
    // the one the incoming edge bounds. Each physical edge at `v` is exactly
    // one outgoing halfedge, and its pair ends at `v` in the next face.
    const int n = static_cast<int>(out.size());
    const auto nodeOf = [&](int face) {
      for (int i = 0; i < n; ++i)
        if (out[i] / 3 == face) return i;
      return -1;
    };
    std::vector<int> parent(2 * n);
    std::iota(parent.begin(), parent.end(), 0);
    const std::function<int(int)> find = [&](int i) {
      return parent[i] == i ? i : parent[i] = find(parent[i]);
    };
    std::vector<int> degree(2 * n, 0);
    std::vector<int> segments(2 * n, 0);
    const auto join = [&](int a, int b) {
      ++degree[a];
      ++degree[b];
      parent[find(a)] = find(b);
    };
    for (int i = 0; i < n; ++i) {
      const int h = out[i];
      const int pair = in.halfedge_.Pair(h);
      const int end = in.halfedge_.End(h);
      const bool written =
          EdgeEndsWrittenAt(i03.cview(), sheetsCross.cview(), edgeKept, h, v,
                            end, cutEnds[h],
                            wholeHalfedge[v < end ? h : pair]) != 0;
      if (written) join(2 * i, 2 * nodeOf(pair / 3) + 1);
    }
    // `ChargeSharedVertexSegmentEnds` names the end by the first face's corner
    // and finds the second face's by POSITION, so the two corners are one
    // vertex unless two vertices share that position.
    //
    // A NAMED GAP, NOT REACHED: where they are two (`end.other != v`), the
    // second face corners `other`, not `v`, so it is not in `v`'s star and
    // `nodeOf` returns -1. The assert below is its detector in debug; release
    // skips the join, so the first face's node can read one written edge short
    // and the grouping can split its fan wrongly - an open bag goes to the
    // pass-through through `FaceBagsCloseIntoCycles`, one that closes on two
    // copies is not caught. Reading `other` here would need the two vertices'
    // stars grouped as ONE star, which is the weld's question asked before the
    // fan grouping rather than after it, so it is not patched in here without
    // an input that reaches it (`cru-claude-pyramidbuild` measured none: the
    // sweep at both numberings and the shared-position fixtures write no such
    // end at a vertex where sheets cross).
    for (const SharedVertexSegmentEnd& end : ends) {
      if (end.vert != v) continue;
      const int a = nodeOf(end.faces.first);
      const int b = nodeOf(end.faces.second);
      DEBUG_ASSERT(a >= 0 && b >= 0, topologyErr,
                   "a segment end at a vertex where sheets cross joins two "
                   "faces that both corner that vertex");
      if (a < 0 || b < 0) continue;
      const int inFirst = 2 * a + (end.isStart ? 1 : 0);
      const int inSecond = 2 * b + (end.isStart ? 0 : 1);
      ++segments[inFirst];
      ++segments[inSecond];
      join(inFirst, inSecond);
    }

    for (int i = 0; i < n; ++i) {
      const int o = 2 * i, c = 2 * i + 1;
      // The outgoing edge and the leaving segment, against the incoming edge
      // and the arriving one.
      DEBUG_ASSERT(segments[o] <= 1 && segments[c] <= 1 &&
                       degree[o] - segments[o] + segments[c] ==
                           degree[c] - segments[c] + segments[o],
                   topologyErr,
                   "a face corner at a vertex where sheets "
                   "cross is kept in at most two wedges, each with one "
                   "written edge in and one out");
      // One edge on each side: they bound one wedge.
      if (degree[o] == 1 && degree[c] == 1) parent[find(o)] = find(c);
    }
    std::vector<int> roots;
    for (int i = 0; i < 2 * n; ++i)
      if (degree[i] > 0 && find(i) == i) roots.push_back(i);
    // The fan holding the smallest outgoing halfedge whose corner has a
    // written edge keeps `vP2R[v]`; each other fan gets `|i03[v]|` fresh
    // copies of the vertex, as `DuplicateVerts` gives the first. With one fan
    // nothing moves. THREE OR MORE FANS ARE NOT REACHED: the one input found
    // with three (three columns in alternate sectors around one foot, 40
    // triangles) raises `kFacePairSegmentParity` in step 6, before assembly,
    // at every height order tried.
    int lowest = -1;
    for (int i = 0; i < 2 * n && lowest < 0; ++i)
      if (degree[i] > 0) lowest = find(i);
    for (const int root : roots) {
      if (root == lowest) continue;
      if (cornerRecord.empty()) {
        cornerRecord.resize(2 * in.halfedge_.size());
        for (size_t h = 0; h < in.halfedge_.size(); ++h) {
          cornerRecord[2 * h] = vP2R[in.halfedge_.Start(static_cast<int>(h))];
          cornerRecord[2 * h + 1] = vP2R[in.halfedge_.End(static_cast<int>(h))];
        }
      }
      const int block = static_cast<int>(outR.vertPos_.size());
      for (int j = 0; j < std::abs(i03[v]); ++j)
        outR.vertPos_.push_back(in.vertPos_[v]);
      for (int i = 0; i < n; ++i) {
        const int incoming = NextHalfedge(NextHalfedge(out[i]));
        if (find(2 * i) == root) cornerRecord[2 * out[i]] = block;
        if (find(2 * i + 1) == root) cornerRecord[2 * incoming + 1] = block;
      }
    }
  }
  return cornerRecord;
}

// THE ASSEMBLY, lifted out of `RemoveOverlaps3D` so it can be run TWICE.
//
// It was inline in the driver until the output-side coplanar check landed, and
// that check needs a fallback: when the emitted surface turns out to carry a
// doubled coplanar sheet, the driver has to throw it away and emit the
// pass-through instead. Two callers of one body, so the body is a function -
// the alternative was a second spelling of 120 lines of assembly.
//
// It CONSUMES its inputs: `i03` and `i12` are cleared as the passes that need
// them finish, which is a deliberate memory measure at the 100k-1M scale
// target. A second call must therefore be handed fresh arguments, which the one
// second caller does (it re-supplies the pass-through's own all-ones `i03` and
// empty everything else). Enforcement tier: DOCUMENTED LIFECYCLE CONTRACT +
// REVIEW.
//
// `openFaces` IS A DEBUG-ONLY READOUT and nothing else changes with it: it is
// handed straight to `FaceBagsCloseIntoCycles`, whose null-pointer behaviour is
// the shipped one. `openBag` stays the decision the driver acts on.
Manifold::Impl AssembleRetainedSurface(
    const Manifold::Impl& in, ExecutionContext::Impl* ctx, Vec<int>& i03,
    Vec<int>& i12, const Intersections& selfX, const TriplePoints& triples,
    const SegmentEndpoints& delivery, const EdgePairEvents& edgePairState,
    const CoplanarFusion& fusion, const TripleFaceAt& tripleAt,
    const std::vector<SharedVertexSegmentEnd>& sharedVertexEnds,
    bool* wasCancelled, bool* openBag, int* openFaces = nullptr,
    const std::vector<int>* walkRank = nullptr,
    const Vec<char>* sheetsCross = nullptr, const Vec<char>* edgeKept = nullptr,
    const Vec<int>* stepSixSlots = nullptr) {
  ZoneScoped;
  Vec<int> vP2R(in.NumVert());
  exclusive_scan(i03.begin(), i03.end(), vP2R.begin(), 0, AbsSum());
  int numVertR = AbsSum()(vP2R.back(), i03.back());
  // Every output vertex below this index came from a source vertex. It is
  // passed to `RemoveDegenerates` as `firstNewVert`, the argument
  // `Boolean3::Result` passes there too. At `d056b8fb7` upstream's
  // `RemoveDegenerates` does not read it: every edge is collapsed against the
  // one `epsilon_` (#1836 removed `tolerance_`).
  const int nSourceVert = numVertR;

  Vec<int> v12R(selfX.v12.size());
  if (selfX.v12.size() > 0) {
    exclusive_scan(i12.begin(), i12.end(), v12R.begin(), numVertR, AbsSum());
    numVertR = AbsSum()(v12R.back(), i12.back());
  }

  // ONE OUTPUT IDENTITY PER ACTIVE KEYED EVENT, independent of its two source
  // edge views and up to four face-pair deliveries.
  Vec<int> edgePairVert(selfX.edgePair.size(), -1);
  for (size_t event = 0; event < selfX.edgePair.size(); ++event)
    if (edgePairState.active[event]) edgePairVert[event] = numVertR++;

  // A THIRD BLOCK OF OUTPUT VERTICES, after the source verts and the crossings.
  // Every retained triple point is exactly one output vertex - the sorted face
  // triple is its identity, so the three owner faces that discovered it share
  // one index and one position by construction rather than by a later merge.
  const int tripleVertR = numVertR;
  numVertR += static_cast<int>(triples.pos.size());

  Manifold::Impl outR;
  // The output keeps the input's relative precision, as `Boolean3::Result`'s
  // keeps its operands' (upstream #2075). `CalculateBBox` below multiplies it
  // by the bounding box's scale to get `epsilon_`.
  outR.relPrecision_ = in.relPrecision_;
  if (numVertR == 0) return outR;

  outR.vertPos_.resize_nofill(numVertR);
  for_each_n(autoPolicy(in.NumVert(), 1e4), countAt(0), in.NumVert(), ctx,
             DuplicateVerts({outR.vertPos_, i03, vP2R, in.vertPos_}));
  for_each_n(autoPolicy(i12.size(), 1e4), countAt(0), i12.size(), ctx,
             DuplicateVerts({outR.vertPos_, i12, v12R, selfX.v12}));
  for (size_t event = 0; event < selfX.edgePair.size(); ++event)
    if (edgePairVert[event] >= 0)
      outR.vertPos_[edgePairVert[event]] = selfX.edgePair[event].pos;
  for (size_t t = 0; t < triples.pos.size(); ++t)
    outR.vertPos_[tripleVertR + t] = triples.pos[t];
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }

  // The key is the forward halfedge index of the one operand.
  concurrent_map<int, std::vector<EdgePos>> edgesP;
  // The key is a pair of face indices in ONE index space, which is what
  // `SelfKeyOrder` exists to name - this is its first
  // production selection. `forward` is meaningless with one operand and the
  // policy ignores it; the offset into the crossing list is 0 because there is
  // only one list.
  concurrent_map<std::pair<int, int>, std::vector<EdgePos>> edgesNew;
  // COINCIDENT RETAINED CROSSINGS ARE ONE OUTPUT VERTEX, and this is what makes
  // the delivery assemblable rather than merely even.
  //
  // MEASURED, at the `f1.4` witness. Three retained rows sit at bit-identical
  // positions there - `edge22 x face10`, `edge22 x face14` and `edge32 x face7`
  // - and become three output vertices. Face 7's retained region is PINCHED at
  // the point, so its two loops need the two that source edge 22 supplies,
  // while the two faces of source edge 32 need the one IT supplies.
  // `AppendNewEdges` puts ONE halfedge pair into BOTH faces of an
  // `edgesNew` key, so a new edge there would have to be one index from one
  // face's side and a different index from the other's. NO DELIVERY OF ANY
  // COUNT CAN SATISFY BOTH: without this merge the emitted complex reads
  // `IsManifold() == 0` and `SimplifyTopology` did not terminate on it
  // (measured before upstream replaced it with `RemoveDegenerates`).
  //
  // WHAT IT IS AND IS NOT. It is (L2) - "sameness of committed points is exact
  // equality of committed coordinates ... point grouping is a SORT"
  // (`HYBRID-COMMIT-ONCE-DESIGN.md` 1.2) - applied to the OUTPUT VERTEX. It
  // rewrites no construction key, so rule N1 and its 2.3(d4) refutation are not
  // reached, and it moves no position: the merged rows already carry identical
  // bits, so the distortion is 0 rather than bounded. The vertices it frees go
  // unreferenced and `RemoveUnreferencedVerts` drops them; `DuplicateVerts`
  // above still writes every slot, so none is left uninitialized.
  //
  // ITS FAILURE MODE IS NOT PARITY-VISIBLE, which is why it is graded by
  // SYMMETRIC-DIFFERENCE VOLUME and by a direct distinctness probe rather than
  // by the arm: two DISTINCT true points committing to identical bits would be
  // silently joined ([[identity-collapse-is-the-silent-direction]]). THE OTHER
  // DIRECTION IS NOW LIVE AND `PositionBits` CARRIES THE MEASUREMENT: two
  // points 1 ulp apart get two keys, 23 such pairs in 19 REFLEX poses, 17 of
  // them in poses that resolve. The "near band is empty" sentence that stood
  // here was taken over RANDOM plus DYADIC only.
  //
  // THE SECOND ENDS JOIN THE SAME GROUPING, and they have to: an in-plane
  // row's other end is routinely the CARRIED point of another row - on
  // `random.tet.33` row 4's other end is row 2's own point - and the two tiles
  // that meet there need one vertex. A second end that is a SOURCE VERTEX
  // sorts FIRST inside its group, so it is the representative and a coincident
  // crossing joins IT rather than the other way round.
  Vec<int> v12Merged = v12R;
  Vec<int> edgePairMerged = edgePairVert;
  // A TRIPLE POINT AT A RETAINED CROSSING'S POSITION IS ONE OUTPUT VERTEX.
  // Where the three planes' meet lies on a source edge, that edge is cut there
  // and the cut's own point is already an output vertex; a second index at the
  // same position leaves the tiles around the corner naming two vertices and
  // the face bags do not close. MEASURED at `dyadic.144`, where five tiles meet
  // at `(2,1,1)` and two source edges are cut there.
  //
  // IT IS EVERY RETAINED CROSSING AT SUCH A POSITION, NOT ONLY A GRAZING ONE,
  // and the sentence above always said so while the loop below asked
  // `delivery.graze[k]`. The crossing that carries the cut need not graze: it
  // grazes only when the pierced sheet is ALSO split by a source edge through
  // the point. `dyadic.279` is the case where it is not - one square split, an
  // ordinary pierce at the meet - and the corner named two vertices there.
  //
  // THE `tripleAt` SCOPE IS LOAD BEARING AND IT WAS MEASURED, NOT ASSUMED.
  // Admitting EVERY retained crossing to this grouping instead - one position,
  // one output vertex, with no triple-point test - cost 20 poses of the seven
  // committed families when `79a628eb` measured it (twelve `reflex.ell`, four
  // `cop.three.face`, four `cop.four.stack`, on the 1,657-pose corpus of that
  // day) and costs 194 of the 2,695-pose ledger as re-measured by
  // `cru-claude-chainunit`. Two distinct CONSTRUCTED crossings at one position
  // are two points; sharing bits certifies nothing
  // ([[identity-collapse-is-the-silent-direction]]). `reflex.ell.86` is the
  // measured case: two different true points 8.3e-17 apart round to one
  // binary64 point, and joining them loses the pose.
  //
  // A SOURCE-VERTEX ADMISSION used to join a row the input put AT a source
  // vertex, keyed by that vertex. It is deleted (`cru-claude-landmove`): under
  // the per-part move a record is a pierce strictly inside the moved edge, so
  // no row is at its own edge's endpoint and none names a source vertex.
  Vec<int> tripleVert(triples.pos.size(), 0);
  for (size_t t = 0; t < triples.pos.size(); ++t)
    tripleVert[t] = tripleVertR + static_cast<int>(t);
  if (!delivery.Empty() || !edgePairState.Empty()) {
    struct PosKey {
      std::array<uint64_t, 3> bits;
      int kind;
      int index;
      bool operator<(const PosKey& o) const {
        return std::tie(bits, kind, index) < std::tie(o.bits, o.kind, o.index);
      }
    };
    std::vector<PosKey> byPos;
    byPos.reserve(i12.size() + selfX.edgePair.size());
    for (size_t k = 0; k < i12.size(); ++k) {
      if (i12[k] == 0) continue;
      // A crossing joins the grouping where the flat-flat junction decided
      // its delivery or a triple point sits at its bits. It is keyed by its
      // own constructed bits.
      // `ATriplePointIsAt` is a bit test against the row's point: the triple
      // list is keyed by position and names no row.
      if (delivery.junction[k] ||
          ATriplePointIsAt(tripleAt, PositionBits(selfX.v12[k]))) {
        byPos.push_back({PositionBits(selfX.v12[k]), 0, static_cast<int>(k)});
      }
    }
    for (size_t t = 0; t < triples.pos.size(); ++t)
      byPos.push_back({PositionBits(triples.pos[t]), 2, static_cast<int>(t)});
    for (size_t event = 0; event < selfX.edgePair.size(); ++event)
      if (edgePairState.active[event])
        byPos.push_back({PositionBits(selfX.edgePair[event].pos), 3,
                         static_cast<int>(event)});
    std::sort(byPos.begin(), byPos.end());
    for (size_t t = 1; t < byPos.size(); ++t) {
      if (byPos[t].bits != byPos[t - 1].bits) continue;
      const int keep = byPos[t - 1].kind == 0 ? v12Merged[byPos[t - 1].index]
                       : byPos[t - 1].kind == 2
                           ? tripleVert[byPos[t - 1].index]
                           : edgePairMerged[byPos[t - 1].index];
      if (byPos[t].kind == 0)
        v12Merged[byPos[t].index] = keep;
      else if (byPos[t].kind == 2)
        tripleVert[byPos[t].index] = keep;
      else
        edgePairMerged[byPos[t].index] = keep;
    }
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
    // POSITION IDENTITY AND SLOT IDENTITY ARE A BIJECTION HERE, checked in
    // both directions at the authority that performs the weld: equal positions
    // use one slot, and one slot does not stand for unequal positions. The
    // first check says each slot sits at its key's position.
    const auto slotOf = [&](const PosKey& entry) {
      return entry.kind == 0   ? v12Merged[entry.index]
             : entry.kind == 2 ? tripleVert[entry.index]
                               : edgePairMerged[entry.index];
    };
    std::vector<std::pair<int, std::array<uint64_t, 3>>> bySlot;
    bySlot.reserve(byPos.size());
    for (const PosKey& entry : byPos) {
      const int slot = slotOf(entry);
      DEBUG_ASSERT(PositionBits(outR.vertPos_[slot]) == entry.bits, topologyErr,
                   "a delivery position key must name its output slot");
      bySlot.push_back({slot, entry.bits});
    }
    for (size_t t = 1; t < byPos.size(); ++t)
      if (byPos[t - 1].bits == byPos[t].bits)
        DEBUG_ASSERT(slotOf(byPos[t - 1]) == slotOf(byPos[t]), topologyErr,
                     "one delivery position must not split into two slots");
    std::sort(bySlot.begin(), bySlot.end());
    for (size_t t = 1; t < bySlot.size(); ++t)
      if (bySlot[t - 1].first == bySlot[t].first)
        DEBUG_ASSERT(bySlot[t - 1].second == bySlot[t].second, topologyErr,
                     "different delivery positions must not share one slot");
#endif
  }
  AddNewEdgeVerts<SelfKeyOrder>(edgesP, edgesNew, selfX.p1q2, i12, v12Merged,
                                in.halfedge_, /*forward=*/true, /*offset=*/0,
                                delivery, ctx, walkRank);
  AddEdgePairVerts(edgesP, edgesNew, in, selfX, edgePairState, edgePairMerged,
                   static_cast<int>(selfX.p1q2.size()));
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }

  // THE TRIPLE POINTS JOIN THE SAME LISTS. Each one is an end of a retained
  // piece of each segment its mask names, of two pieces where the mask says
  // twice (a saddle, both with the one flag), and its `isStart` was
  // decided by the segment walk against the halfedge direction `AppendNewEdges`
  // will pair along, so nothing here re-derives an orientation. The
  // `collisionId` continues past the crossing list so `EdgePos`'s tie-break
  // stays a total order over one numbering.
  for (size_t t = 0; t < triples.pos.size(); ++t) {
    const std::array<int, 3>& f = triples.faces[t];
    const int vert = tripleVert[t];
    const int collisionId =
        static_cast<int>(selfX.p1q2.size() + selfX.edgePair.size() + t);
    const std::array<char, 3>& isStart = triples.isStart[t];
    const std::pair<int, int> key[3] = {
        {f[0], f[1]}, {f[0], f[2]}, {f[1], f[2]}};
    for (int slot = 0; slot < 3; ++slot)
      for (int n = 0; n < triples.Deliveries(t, slot); ++n)
        edgesNew[key[slot]].push_back(
            {0.0, vert, collisionId, isStart[slot] != 0});
  }

  v12R.clear();

  // (5.15c) A SOURCE EDGE WITH A DROPPED FACE IS NOT EMITTED IN PIECES EITHER.
  //
  // `AppendPartialEdges` writes one halfedge of every piece into
  // `faceP2R[edgeP / 3]` and the other into `faceP2R[Pair(edgeP) / 3]`, and
  // `facePQ2R` is an inclusive scan over KEPT faces - so a DROPPED face's entry
  // is the index of the NEXT KEPT face and the piece lands in a live
  // neighbour's slot range. That is the same aliasing the `wholeHalfedge`
  // suppression below stops for the WHOLE-edge writer, at the same `||`, and
  // nothing stopped it here.
  //
  // THE LOOP WAS RESTORED, NOT INVENTED (`c5b6ecd6`): a fragment drop of
  // `ProtoFaceBitRetention` can have a cut halfedge of its own. MEASURED at
  // `retess.reflex.notch.42.s1`: source face 23 is a fragment drop whose own
  // edge carries two retained crossings, one piece of it was written into
  // output face 12, and face 24's three whole-edge halfedges then needed slots
  // 37, 38 and 39 against a range ending at 39. The last landed in output face
  // 13's first slot and destroyed the halfedge already there - inside the
  // array and inside the allocation, so neither `Vec`'s bounds check nor a
  // sanitizer can see it, and it happens in release too. The handoff
  // assertion below states the same fact.
  //
  // NO SEW FOLLOWS IT. A fragment-boundary sew used to pair a kept face's
  // rim against a dropped neighbour with the other part's rim at bit-identical
  // positions; `cru-claude-landmove` deleted it with its position weld, since
  // under the per-part move the kernel's records bound what the retention
  // drops, as in upstream's reader. A kept face left a halfedge short is not
  // silent: `kFaceBagFillsExactly` and `FaceBagsCloseIntoCycles` report it.
  if (fusion.Any()) {
    std::vector<int> withdrawn;
    for (const auto& value : edgesP) {
      const int he = value.first;
      if (FusedFaceWithdrawsPartialEdge(in, fusion, he))
        withdrawn.push_back(he);
    }
    for (const int he : withdrawn) edgesP.erase(he);
  }

  // ONE OPERAND, SPELLED AS "THIS MESH AND NOTHING". The helpers below are
  // reused AS-IS by handing them an empty second operand: every per-Q loop
  // runs zero times, the Q half of `sidesPerFacePQ` is a zero-length view, and
  // the Q face-normal gather copies nothing. That is not a trick - with no
  // crossings, one operand plus the empty mesh IS one operand - but it is only
  // valid while the crossing list is empty (see the header comment).
  const Manifold::Impl noSecondOperand;
  const Vec<int> noInclusion;
  const Vec<std::array<int, 2>> noPairs;

  // WHICH SHARED-VERTEX SEGMENT ENDS THE (5.17) WRITER BELOW WRITES. A face
  // pair gets one such end, and only where its list is one end short;
  // the reasons are at (5.17). It is asked TWICE, by one spelling: here, to
  // fund the faces before `SizeOutput` sizes them, and again after the
  // zero-slot erase below, to write. Between the two only that erase touches
  // `edgesNew`, and it cannot reach a funded key. Such a list holds a
  // delivered point, which charges a half-slot to both faces of its pair, and
  // step 6's `kFacePolygonSlots` has already required every face carrying any
  // half-slot to carry at least six (and even) - in release too, where a
  // failure routes the crossing set to the pass-through and no end reaches
  // here. So both faces are funded unless `FragDropped`, which the decision
  // already skips. The two answers are asserted equal where the second is
  // taken.
  const auto decideWrittenEnds = [&] {
    std::vector<SharedVertexSegmentEnd> ends;
    std::set<std::pair<int, int>> given;
    for (const SharedVertexSegmentEnd& end : sharedVertexEnds) {
      if (fusion.FragDropped(end.faces.first) ||
          fusion.FragDropped(end.faces.second))
        continue;
      if (i03[end.vert] == 0) continue;
      const auto it = edgesNew.find(end.faces);
      if (it == edgesNew.end()) continue;
      if (std::abs(StartsLessEnds(it->second)) != 1 ||
          given.count(end.faces) != 0)
        continue;
      // No point in the list is the end's own vertex: every entry is a
      // crossing, a triple point or an edge-pair event, numbered at or past
      // `nSourceVert`, and `vP2R` of a source vertex is below it. This was a
      // filter; it could not fire, so it is an assert.
      DEBUG_ASSERT(
          std::all_of(it->second.begin(), it->second.end(),
                      [&](const EdgePos& e) { return e.vert >= nSourceVert; }),
          logicErr, "a face-pair list names no source-vertex output");
      given.insert(end.faces);
      ends.push_back(end);
      ends.back().isStart = StartsLessEnds(it->second) < 0;
    }
    return ends;
  };
  const std::vector<SharedVertexSegmentEnd> fundedEnds = decideWrittenEnds();

  // A FACE VISITS A CORNER ONCE PER TWO HALFEDGES ENDING THERE, AND IT IS
  // FUNDED FOR EXACTLY THE VISITS IT MAKES. `CountVerts` pays corner `c` of
  // face `f` one visit, `|i03[c]|` slots, and a written end is a source vertex,
  // so `AddCrossingHalfSlots` charges it nowhere. With `r` of `f`'s two source
  // edges at `c` written there and `k` written ends at `c` on pairs containing
  // `f`, `r + k` halfedges of `f`'s bag end at `c` and `f` visits `c`
  // `(r + k) / 2` times; `writtenEndHalfSlots` is the difference, per face
  // (`CornerVisitHalfSlots`, `CornerVisitExtraHalfSlots`). Two cases make it
  // nonzero:
  //   * MORE THAN ONE VISIT. MEASURED at `OnePartPyramids` (`cru-claude-
  //     pyramidfill`): all eight apex faces have `r = 2, k = 2`, keep two
  //     wedges joined at the apex, and were one halfedge short. Every
  //     resolving written end in the tree is `r = 1, k = 1`, one visit.
  //   * NO VISIT AT AN INCLUDED CORNER, `r = 0, k = 0`: the face is buried at
  //     its own corner while other faces there are kept, which one operand
  //     can do and two cannot (no sheet of the other mesh passes through a
  //     source vertex). MEASURED at
  //     `PreCleanupAudit.ATubeIntoTwoOverlappingBoxesMeetsTheBarBeforeTheCleanup`
  //     (`cru-claude-shellfill`): four corners on three faces, each funded one
  //     visit it never makes, read UNDER-filled at `kFaceBagFillsExactly`.
  // `r` IS READ THROUGH `EdgeEndsWrittenAt`, the one statement of the two edge
  // writers' emission rule, with the partial writer's own reading of the cut
  // (`CutEndsAt`, on the `edgesP` it is about to be handed) and "both faces
  // kept" for the whole-edge writer read here, before `SizeOutput` decides
  // it, as "neither face fused away". Asserted against `sourceFaceKept` once
  // `SizeOutput` has spoken.
  //
  // THE `r = 0, k >= 2` CORNER (`cru-claude-pyramidbuild`'s named gap: both of
  // `f`'s edges buried at `c`, the retained part between two segments, one
  // visit where `floor(k / 2)` further visits plus the corner term paid two) IS
  // CLOSED BY THE SAME ARITHMETIC, `k / 2` visits, AND IS UNREACHED. The three
  // poses that build that corner (`PreCleanupAudit.TheStarAndDiamond...`,
  // `...StarAndTetra...`, `...SelfWindingBipyramid...`) all raise before the
  // assembly runs, so nothing grades it.
  //
  // THE FAILURE DIRECTION OF A FUTURE MISMATCH IS NOW OVER-FILL. A writer
  // change that `EdgeEndsWrittenAt` does not follow, counting an end the
  // writer no longer writes, under-funds the face it was counted for, and the
  // halfedge lands in the next face's range: silent in release, invisible to a
  // sanitizer (`kWholeEdgeInclusion`'s paragraph measures that), and reported
  // in DEBUG+ASSERT by `kFaceBagFillsExactly` as OVER-filled.
  const Vec<char> noSheetsCross;
  const VecView<const char> sheetsCrossView =
      sheetsCross != nullptr ? sheetsCross->cview() : noSheetsCross.cview();
  const VecView<const char> edgeKeptView =
      edgeKept != nullptr ? edgeKept->cview() : noSheetsCross.cview();
  const auto wholeWritableBeforeSizing = [&](int h) {
    return !fusion.FragDropped(h / 3) &&
           !fusion.FragDropped(in.halfedge_.Pair(h) / 3);
  };
  const Vec<CutEnd> cutEnds =
      CutEndsAt(outR, in, edgesP, /*walkOrdered=*/walkRank != nullptr);
  const auto endsWrittenAt = [&](int h) {
    return EdgeEndsWrittenAt(i03.cview(), sheetsCrossView, edgeKeptView, h,
                             in.halfedge_.Start(h), in.halfedge_.End(h),
                             cutEnds[h], wholeWritableBeforeSizing(h));
  };
  const Vec<int> writtenEndHalfSlots =
      CornerVisitHalfSlots(in, i03.cview(), fundedEnds, fusion, endsWrittenAt);

  Vec<int> faceEdge;
  Vec<int> faceP2R;
  Vec<char> sourceFaceKept;
  std::tie(faceEdge, faceP2R) = SizeOutput(
      outR, in, noSecondOperand, i03, noInclusion, i12, noInclusion, selfX.p1q2,
      noPairs, triples.faces, triples.mask, /*invertQ=*/false, ctx,
      delivery.Empty() && edgePairState.Empty() ? nullptr : &delivery,
      /*oneOperand=*/true, &fusion, &selfX, &edgePairState, &sourceFaceKept,
      writtenEndHalfSlots.empty() ? nullptr : &writtenEndHalfSlots);
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // THE BUDGET READ "BOTH FACES KEPT" BEFORE `SizeOutput` DECIDED IT. Where
  // that reading counted whole-edge copies, both faces must be kept now, or
  // the budget funded ends the whole-edge writer (`wholeHalfedge`, below)
  // never writes.
  for (size_t he = 0; he < in.halfedge_.size(); ++he) {
    const int h = static_cast<int>(he);
    if (!in.halfedge_.IsForward(h) || !wholeWritableBeforeSizing(h)) continue;
    if (cutEnds[h] != CutEnd::kUncut) continue;
    if (WholeEdgeCopies(i03.cview(), sheetsCrossView, edgeKeptView, h,
                        in.halfedge_.Start(h), in.halfedge_.End(h)) == 0)
      continue;
    DEBUG_ASSERT(
        sourceFaceKept[h / 3] && sourceFaceKept[in.halfedge_.Pair(h) / 3],
        logicErr,
        "the slot budget read a whole edge as written before "
        "SizeOutput, so both of its faces are kept after it");
  }
#endif
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // A FACE THE RETENTION KEPT REACHES THE OUTPUT SOMEWHERE
  // (`keptFaceReachesACorner`). The take-back above funds a face zero visits at
  // a corner where nothing of it is written, so a face with no crossing
  // half-slots and nothing written at ANY corner gets zero slots and
  // `SizeOutput` drops it without a word. Before the take-back the same face
  // was funded its corner term and `kFaceBagFillsExactly` read it UNDER-filled,
  // which was the only report that the retention kept a face (not fused away,
  // an included corner) of which no writer emits anything. This restores that
  // report where it now belongs: such a face has at least one written edge or
  // written shared-vertex end at one of its corners. A face with crossing
  // half-slots is left to the bag checks below, which see it; a face with no
  // included corner and no end is the ordinary dropped face. The crossing
  // half-slots are recomputed here exactly as `SizeOutput` takes them.
  {
    Vec<int> half(in.NumTri(), 0);
    if (!(delivery.Empty() && edgePairState.Empty()))
      AddCrossingHalfSlots(in, selfX.p1q2, i12, triples.faces, triples.mask,
                           delivery, half, &selfX, &edgePairState);
    else
      AddTripleHalfSlots(triples.faces, triples.mask, half);
    std::set<std::pair<int, int>> endCorner;
    for (const SharedVertexSegmentEnd& end : fundedEnds) {
      endCorner.insert({end.faces.first, end.vert});
      endCorner.insert({end.faces.second, end.other});
    }
    for (size_t f = 0; f < in.NumTri(); ++f) {
      const int face = static_cast<int>(f);
      if (fusion.FragDropped(face) || half[f] != 0) continue;
      bool included = false, written = false;
      for (const int j : {0, 1, 2}) {
        const int c = in.halfedge_.Start(3 * face + j);
        // Where sheets cross at `c`, another face's edge can be what puts it
        // in the output, so this face's own two edges there answer.
        const int out = 3 * face + j;
        const int into = in.halfedge_.Pair(3 * face + (j + 2) % 3);
        included =
            included || (!edgeKeptView.empty() && sheetsCrossView[c]
                             ? edgeKeptView[out] != 0 || edgeKeptView[into] != 0
                             : i03[c] != 0);
        written = written || endCorner.count({face, c}) != 0 ||
                  endsWrittenAt(3 * face + j) != 0 ||
                  endsWrittenAt(in.halfedge_.Pair(3 * face + (j + 2) % 3)) != 0;
      }
      DEBUG_ASSERT(
          !included || written, logicErr,
          std::string("keptFaceReachesACorner: a face the retention "
                      "kept with no crossing half-slots has a written "
                      "edge or end at one of its corners - source face ") +
              std::to_string(face) + " has none");
    }
  }
#endif

  i12.clear();

  Vec<int> facePtrR = faceEdge;
  Vec<char> wholeHalfedge(in.halfedge_.size(), true);
  // AN EDGE WITH A ZERO-SLOT FACE ON EITHER SIDE IS NEVER HANDED TO THE
  // WHOLE-EDGE WRITER. This is a direct allocator receipt, not a second
  // coplanar decision, and it prevents a zero-slot face from aliasing the next
  // face's output range through the prefix map.
  //
  // EITHER, NOT BOTH, AND THE REASON IS `DuplicateHalfedges`' OWN SHAPE: it
  // writes one halfedge into `faceP2R[idx / 3]` AND one into
  // `faceP2R[Pair(idx) / 3]` off a single `i03[startVert]`, so ONE dead face is
  // enough to spoil the write. `facePQ2R` is an inclusive scan over kept faces,
  // so a dropped face's entry is the index of the NEXT KEPT face - the write
  // lands in a live neighbour's range and over-fills it.
  //
  // THIS LOOP READ `&&` FROM 2026-08-18 TO 2026-08-19 AND THE PARAGRAPH ABOVE
  // ALREADY DESCRIBED `||`. It replaced a rule keyed on the fuse's receipt
  // (since deleted) that suppressed when EITHER face was fused, and the
  // allocator receipt is the better key - but the connective came across
  // wrong. Measured on `retess.pierce.r4.d0` (two
  // exactly gridded `[0,2]^3` cubes one unit apart on the diagonal, whose 48
  // dropped faces are ALL fragment drops, so no occurrence-keyed suppression
  // can reach them): 30 output faces over-filled
  // by 1 to 3 halfedges each, and the per-face over-fill equalled the count of
  // halfedges this loop stopped suppressing, face for face.
  //
  // THE KEPT NEIGHBOUR'S BOUNDARY THERE COMES FROM THE KERNEL'S RECORDS on
  // that rim. A dead face with all three corners excluded needs none, because
  // `DuplicateHalfedges` returns early on `inclusion == 0` for every one of
  // its edges.
  for (size_t he = 0; he < in.halfedge_.size(); ++he)
    if (!sourceFaceKept[he / 3] ||
        !sourceFaceKept[in.halfedge_.Pair(static_cast<int>(he)) / 3])
      wholeHalfedge[he] = false;
  Vec<TriRef> halfedgeRef(faceEdge.back());
  Vec<Halfedge> faceHalfedges(faceEdge.back());

  // A FACE-PAIR SEGMENT NAMING A ZERO-SLOT FACE IS NEVER HANDED TO THE
  // NEW-EDGE WRITER, AND THIS IS THE SAME STATEMENT THE WHOLE-EDGE WRITER
  // ALREADY GETS directly above, keyed on the same allocator receipt. It runs
  // before the shared-vertex ends are decided below, so no end is decided for
  // a key it erases, and the fan grouping reads only ends that are written.
  //
  // WHY IT IS OWED. `AppendNewEdges` writes a segment's two halfedges into
  // `facePQ2R[faceP]` and `facePQ2R[numFaceP + faceQ]`. **`facePQ2R` is an
  // inclusive scan over KEPT faces, so it is only meaningful for a face that is
  // kept** - for a dropped face it returns the index of the NEXT KEPT FACE.
  // That is the identical aliasing the `wholeHalfedge` zero-slot loop exists to
  // stop, and this writer had no guard at all: of the three appenders,
  // `AppendPartialEdges` gets the withdrawal loop plus a three-clause
  // handoff assertion, `AppendWholeEdges` gets the zero-slot loop, and
  // `edgesNew` got nothing. The guard reads `sourceFaceKept`, the allocator's
  // own receipt, as the whole-edge loop does.
  //
  // WHAT THIS IS NOT: it is not a clamp of the index. The index is not
  // repaired, the WRITE IS NOT PERFORMED, and the consequence stays visible -
  // a kept face that loses a segment end comes up short and
  // `kFaceBagFillsExactly` names it UNDER-filled with the face number. A
  // detected failure replaces undefined behaviour; nothing is published
  // quietly.
  //
  // MEASURED SCOPE, NOT CHOSEN. Over the whole 2,688-pose ledger in
  // DEBUG+ASSERT this loop examines 35,905 keys and erases ZERO
  // (`cru-claude-oobwrite`), so it is inert on every committed pose by
  // measurement rather than by argument. It fires only where the precondition
  // is already violated, which today is `ImmersedStack`'s three
  // `stack.through` arms - an immersed shell carrying an exactly coincident
  // stack, where the write ran one element past the END of the output halfedge
  // array and ASan reported a 16-byte heap-buffer-overflow WRITE at both
  // `halfedgeR` and `halfedgeRef`, followed by three bad-frees.
  for (auto it = edgesNew.begin(); it != edgesNew.end();) {
    if (sourceFaceKept[it->first.first] && sourceFaceKept[it->first.second])
      ++it;
    else
      it = edgesNew.erase(it);
  }

  // WHICH SHARED-VERTEX SEGMENT ENDS THE (5.17) WRITER BELOW WRITES, asked
  // again here because the fan grouping reads the same answer and nothing
  // writes `edgesNew` between here and there. It must be the answer the
  // faces were funded for above.
  const std::vector<SharedVertexSegmentEnd> writtenEnds = decideWrittenEnds();
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  {
    bool same = writtenEnds.size() == fundedEnds.size();
    for (size_t e = 0; same && e < writtenEnds.size(); ++e)
      same = writtenEnds[e].faces == fundedEnds[e].faces &&
             writtenEnds[e].vert == fundedEnds[e].vert &&
             writtenEnds[e].isStart == fundedEnds[e].isStart;
    DEBUG_ASSERT(same, logicErr,
                 "the shared-vertex segment ends funded before SizeOutput are "
                 "the ends the (5.17) writer writes");
  }
#endif

  // ONE POINT, ONE OUTPUT VERTEX. A written end is one point of its face-pair
  // segment and `AppendNewEdges` gives both faces ONE edge to it, while each
  // face writes its own source edges at that corner through `vP2R` of its
  // own corner. Where the two faces corner the position through two vertices
  // of one part (`vert != other`, `OnePartPyramids`), those two must be one
  // output vertex or each of the second face's polygons names two vertices at
  // one point, bridged by a zero-length edge (MEASURED: four such edges at the
  // pyramids' apex, one pinched output vertex, `kFaceBagFillsExactly` silent).
  //
  // EXACT, NOT A PROXIMITY MERGE. Two vertices are united only where a written
  // end already joins them, and the charge put them there by `vec3 ==` on the
  // input positions (`ChargeSharedVertexSegmentEnds`), asserted again below.
  // Nothing within a distance of anything is joined, and no position moves.
  //
  // AFTER THE OUTPUT VERTICES ARE ALLOCATED, AND THAT IS PRICED. `vP2R` is the
  // scan of `|i03|` at the top and the decision needs `edgesNew`, which is
  // keyed on output indices, so welding before allocation means deciding the
  // ends from source indices and re-deriving every list. The cost of welding
  // here is one unreferenced output slot per weld, which `RemoveUnreferenced
  // Verts` drops in the tail; it is not the cleanup the pre-cleanup bar
  // skips, and the raw surface's checks read referenced vertices only.
  //
  // The list entries need no remap: every `edgesNew` and `edgesP` entry is a
  // crossing, a triple point or an edge-pair event, all numbered at or past
  // `nSourceVert` (asserted on each one-point list the decision reads; the
  // other lists have the same producers), and a weld unites two source-vertex
  // outputs below it.
  {
    std::map<int, int> weldTo;  // welded-away output index -> kept one
    const std::function<int(int)> rootOf = [&](int r) {
      const auto it = weldTo.find(r);
      return it == weldTo.end() ? r : rootOf(it->second);
    };
    // ONE-OPERAND `i03` IS 0 OR 1 (its three producers write `need ? 1 : 0`,
    // `wMinus == level` and the pass-through's all-ones), and a written end
    // has `i03[vert] == 1`. So the one case not welded is `i03[other] == 0`.
    // Nothing excludes it - labels are per vertex, and two copies the move
    // separates can read different labels - and nothing reaches it either
    // (`cru-claude-pyramidbuild`: every weld candidate on the sweep at both
    // numberings and in the shared-position binaries reads `i03[other] ==
    // 1`). It is not an assert because it is not wrong: SKIPPING IT IS EXACT,
    // not a gap. `other`
    // owns no output slot, so no writer emits anything at it - the second
    // face's own edges there contribute no endpoint copy (`r = 0` at that
    // corner) and its corner term is 0 - and every halfedge of that face ending
    // at the position is a written end at `vert`'s output vertex. There is
    // nothing to unite, and the budget is exact too: with corner cost 0 the
    // face visits the position `k / 2` times, which is what
    // `CornerVisitExtraHalfSlots` funds there (`r = 0`, `inclusion = 0`).
    for (const SharedVertexSegmentEnd& end : writtenEnds) {
      if (end.other == end.vert || i03[end.other] == 0) continue;
      DEBUG_ASSERT(in.vertPos_[end.vert] == in.vertPos_[end.other], logicErr,
                   "a weld unites two corners at one input position");
      const int a = rootOf(vP2R[end.vert]);
      const int b = rootOf(vP2R[end.other]);
      if (a != b) weldTo[std::max(a, b)] = std::min(a, b);
    }
    if (!weldTo.empty()) {
      for (size_t v = 0; v < in.NumVert(); ++v)
        if (i03[v] != 0) vP2R[v] = rootOf(vP2R[v]);
    }
  }
  // ONE RECORD PER FAN at a vertex where sheets cross; empty when none has
  // two (`CornerRecordsPerFan`). Its extra records are appended to
  // `outR.vertPos_` here, after every other output vertex.
  const Vec<int> cornerRecord =
      sheetsCross == nullptr
          ? Vec<int>()
          : CornerRecordsPerFan(outR, in, *sheetsCross, edgeKeptView, i03, vP2R,
                                wholeHalfedge, cutEnds, writtenEnds);
  // The record a written end takes: that of its first face's wedge there,
  // which the incoming edge bounds where the piece leaves the corner and the
  // outgoing edge where it arrives.
  const auto recordAt = [&](int face, int vert, bool isStart) {
    if (cornerRecord.empty()) return vP2R[vert];
    int c = 0;
    while (c < 2 && in.halfedge_.Start(3 * face + c) != vert) ++c;
    DEBUG_ASSERT(in.halfedge_.Start(3 * face + c) == vert, logicErr,
                 "a shared-vertex segment end is named by its first face's "
                 "own corner");
    return isStart ? cornerRecord[2 * (3 * face + (c + 2) % 3) + 1]
                   : cornerRecord[2 * (3 * face + c)];
  };

#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // WHAT `AppendPartialEdges` IS BEING HANDED, CHECKED AT THE HANDOFF. An
  // entry under key `he` is the statement "this source edge is CUT, and here
  // are the points it is cut at" - that function then stops the whole-edge
  // writer for both halves of `he` and emits the pieces itself. Two facts make
  // that statement well formed, and neither is a re-derivation of the answer:
  // both are read off the keys.
  //
  //   1. NO ENTRY IS EMPTY. An empty list says "cut at nothing", and what
  //      comes out is the edge's own two endpoints out of `i03` - the WHOLE
  //      edge, emitted by the partial writer. This is where the whole-edge
  //      arithmetic and the piece arithmetic disagree without anyone
  //      noticing, so it is checked where the two meet.
  //   2. ONE PHYSICAL EDGE HAS ONE KEY. `he` and `Pair(he)` are two spellings
  //      of one source edge, and `AppendPartialEdges` iterates KEYS - so with
  //      both present it runs twice for one edge and appends that edge's own
  //      endpoints out of `i03` to BOTH lists. The surplus copy is what took
  //      five tests red as `Non-manifold edge! Not an even number of points.`
  //      until the collinear-stretch producer (since deleted) was normalised
  //      through `ForwardEdge` (2026-08-28). Nothing enforced the invariant
  //      then; the six producers each held it independently and one of them
  //      silently did not. This is that invariant, checked where the producers
  //      meet.
  //
  //      IT IS THE PAIR THAT IS ILL FORMED, NOT A DIRECTION. A LONE backward
  //      key is harmless - the writer runs once and every term is consistent
  //      in that direction - so this deliberately does NOT assert
  //      `IsForward(he)`, which would be a stronger claim than the defect
  //      supports and than any producer promises. Measured: forcing the
  //      backward key across the whole corpus costs ZERO ledger rows on its
  //      own; the failure needs the SIBLING to be present too.
  //   3. NO ENTRY BELONGS TO A DROPPED FACE. A dropped face has no slots for
  //      a piece to be written into. The withdrawal loop one page up erases
  //      every `edgesP` key with a `FragDropped` face, so this clause is that
  //      loop's ABSENCE DETECTOR. Proved able to fire: with the withdrawal
  //      loop gated off in one binary, it raises on
  //      `retess.reflex.notch.42.s1` (`cru-fable-handoffnecessity`).
  //
  // IT IS NOT ONE OF THE ELEVEN CONSISTENCY ASSERTIONS and it does not touch
  // `consistent` - hence no `k`-prefixed name, which is that registry's. It is
  // a structural check on this driver's own handoff, in the style of
  // `AppendPartialEdges`' own slot-range assertion.
  //
  // ENFORCEMENT TIER: TESTS/SANITIZERS, and INERT BY DEFAULT - `DEBUG_ASSERT`
  // needs `MANIFOLD_DEBUG` AND `MANIFOLD_ASSERT` and both are OFF
  // (`CMakeLists.txt:40-41`). The loop itself is compiled out with them, which
  // is why it is inside the `#if` rather than relying on the macro alone.
  for (const auto& value : edgesP) {
    const int he = value.first;
    DEBUG_ASSERT(!value.second.empty(), logicErr,
                 "AppendPartialEdges: a source edge's split list exists only "
                 "where the edge is cut, so it is never empty");
    DEBUG_ASSERT(edgesP.find(in.halfedge_.Pair(he)) == edgesP.end(), logicErr,
                 "AppendPartialEdges: a physical source edge has ONE key, so "
                 "its two halfedges are never both present - the writer "
                 "iterates keys and would emit that edge's endpoints twice");
    DEBUG_ASSERT(
        !fusion.FragDropped(he / 3) &&
            !fusion.FragDropped(in.halfedge_.Pair(he) / 3),
        logicErr,
        "AppendPartialEdges: a fused face is dropped, so no source edge of "
        "one is split into pieces that would need slots in it");
  }
#endif

  AppendPartialEdges(outR, faceHalfedges, wholeHalfedge, facePtrR, edgesP,
                     halfedgeRef, in, i03, vP2R, faceP2R.begin(),
                     /*forward=*/true, ctx, walkRank, &cornerRecord);
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }
  edgesP.clear();

  // (5.17) A FACE-PAIR SEGMENT ENDING AT A SHARED SOURCE VERTEX RECEIVES THAT
  // END. The decision is NOT made here - `ChargeSharedVertexSegmentEnds` made
  // it at step 6 and the driver handed it over, so the number the parity check
  // counted and the point this writes are one answer rather than two
  // derivations. The whole class of defect this repairs is the two coming
  // apart: the count said "even" while `edgesNew` stayed odd, and `PairUp`
  // reported the same end missing as `Non-manifold edge!` one stage later.
  //
  // NO POINT OF THE ARRANGEMENT IS CREATED. `vert` is a SOURCE vertex with
  // `i03 != 0`, so `vP2R[vert]` is an output vertex the allocator has already
  // made. The SLOTS are another matter: the corner term pays for one visit of
  // each face to that corner, and `writtenEndHalfSlots` corrects that before
  // `SizeOutput` to the visits the face makes - `(r + k) / 2`, with `k` the
  // ends from the same decision this loop writes - so a face that visits it
  // again (two ends there with both of its own edges kept) is funded the
  // second visit.
  //
  // SCOPED TO A LIST ONE END SHORT. `AppendNewEdges` partitions the list by
  // `isStart` and pairs the halves, so a written end owes an `isStart`, and the
  // decider above counts ends without forming one. Every retained piece has one
  // start and one end, so where the starts and the ends in the list differ by
  // one, the missing end is the kind there is one less of. That is one point in
  // the list, or three or more where triple points split the segment (MEASURED
  // at `RemoveOverlaps3.ATriplePointOnAPieceEndingAtASharedVertexResolves`,
  // three). Any other difference is more than one missing end, and the writer
  // declines. That leaves the list unbalanced, which `FaceBagsCloseIntoCycles`
  // reports in both builds through `openBag`.
  //
  // WHICH ENDS IS DECIDED ABOVE (`writtenEnds`), because the slot budget and
  // the fan grouping at a vertex where sheets cross both read it; the point
  // written is the record of the first face's corner there, which is the
  // vertex's own unless two fans meet at it. Where `other != vert` and
  // `i03[other] == 1` the weld above has made it the second face's corner
  // too; where `i03[other] == 0` the second face has no corner output of its
  // own there (see the weld). Where `vert` is a vertex where sheets cross and
  // `other != vert`, the fan grouping does not see the second face at all -
  // named at `CornerRecordsPerFan`.
  for (const SharedVertexSegmentEnd& end : writtenEnds) {
    std::vector<EdgePos>& list = edgesNew[end.faces];
    list.push_back({0.0, recordAt(end.faces.first, end.vert, end.isStart),
                    std::numeric_limits<int>::max() - 1, end.isStart});
  }

  // `numFaceP` is 0: with one operand there is no second face-index space to
  // offset into. TARGET-SHAPE 2.4's "we pass our one mesh twice and `0` where
  // the offset goes".
  AppendNewEdges(outR, faceHalfedges, facePtrR, edgesNew, halfedgeRef, faceP2R,
                 /*numFaceP=*/0, ctx, /*backwardMeshID=*/0);
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }
  edgesNew.clear();

  AppendWholeEdges(outR, facePtrR, faceHalfedges, halfedgeRef, in,
                   wholeHalfedge, i03, vP2R, faceP2R.cview(0, in.NumTri()),
                   /*forward=*/true, ctx, sheetsCross, edgeKept, &cornerRecord);
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }

  // THE BAG MUST FILL EXACTLY, AND THIS IS WHERE THAT IS CHECKED.
  // `SizeOutput` hands each face a slot range and the three appenders write
  // into it through `facePtrR`, which starts at `faceEdge[face]` and is
  // advanced once per halfedge written. When every face's pointer has reached
  // its own end, every slot holds a halfedge that was written; short of it,
  // `Face2Tri` reads UNINITIALISED halfedges out of `faceEdge[face] ..
  // faceEdge[face + 1]` - not a smaller face - and past it a face has written
  // into its NEIGHBOUR's range, which is how a mis-sized bag shows up as
  // another face's boundary being wrong rather than its own.
  //
  // WHAT WOULD MAKE IT FAIL, because an assertion nothing can red is
  // decorative: a face whose slot budget and whose written halfedges are
  // computed from two different statements about the same source edge. It has
  // NO such input today - the shipped fuse is whole-or-nothing and its
  // accounting closes at three in and three out - and it named four
  // over-filled faces in one 115 ms run under the experiment that widened the
  // fuse to a partial contact (`cru-fuse-partial`), where the release build
  // instead HUNG and an ASan-shaped `Vec out of range` came out of a
  // neighbouring test. Enforcement tier: TESTS/SANITIZERS, and INERT BY
  // DEFAULT - `MANIFOLD_ASSERT` is OFF (`CMakeLists.txt:41`), which is why the
  // loop is inside the `#if` rather than relying on the macro alone.
  //
  // IT SAYS WHICH DIRECTION AND WHICH FACE, AND THAT IS NOT DECORATION. The two
  // directions have OPPOSITE consequences - the paragraph above already says so
  // - and the only two faces in the whole 2,676-pose ledger that fail this test
  // fail it in opposite directions, while both used to print the same sentence.
  // OVER means a halfedge landed in the next face's range and overwrote what
  // was there, which is silent in release and invisible to both `Vec`'s bounds
  // check and a sanitizer; UNDER means a slot is left for `Face2Tri` to read
  // uninitialised. The text after the FIRST COLON is free - the ledger's
  // `RaisedAssertion` cuts there - so `at=` still reads `kFaceBagFillsExactly`
  // and no pinned string moves.
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  {
    int badFace = -1;
    for (size_t face = 0; face + 1 < faceEdge.size() && badFace < 0; ++face)
      if (facePtrR[face] != faceEdge[face + 1]) badFace = face;
    DEBUG_ASSERT(
        badFace < 0, logicErr,
        std::string("kFaceBagFillsExactly: a face's halfedge bag did not fill "
                    "exactly - output face ") +
            std::to_string(badFace) +
            (badFace >= 0 && facePtrR[badFace] > faceEdge[badFace + 1]
                 ? " OVER-filled, so a halfedge landed in the next face's "
                   "range and overwrote it, ptr="
                 : " UNDER-filled, so a slot is read uninitialised, ptr=") +
            std::to_string(badFace >= 0 ? facePtrR[badFace] : 0) +
            " end=" + std::to_string(badFace >= 0 ? faceEdge[badFace + 1] : 0));
  }
  // STEP 6 GRADED THE ALLOCATOR'S OWN NUMBER (`slotsPerFaceIsTheBudget`).
  // `kFacePolygonSlots` reads step 6's `slotsPerFace`, which adds the corner
  // visits through the same functions this assembly funds them with, but from
  // its own readings: the cut's sense off the parity law's `edgeEnds`, and `k`
  // from every end charged rather than the ends written (a one-point list).
  // So per kept face, the half-slots step 6 counted are the ones `SizeOutput`
  // allocated. Checked only HERE, after `kFaceBagFillsExactly` has passed, so a
  // pose that fails an earlier assertion raises what it raised before; the
  // caller passes the count only when step 6 graded this crossing set.
  if (stepSixSlots != nullptr) {
    DEBUG_ASSERT(stepSixSlots->size() == in.NumTri(), logicErr,
                 "slotsPerFaceIsTheBudget: one step-6 count per face");
    for (size_t f = 0; f < in.NumTri(); ++f) {
      if (!sourceFaceKept[f]) continue;
      const int o = faceP2R[f];
      const int allocated = 2 * (faceEdge[o + 1] - faceEdge[o]);
      DEBUG_ASSERT((*stepSixSlots)[f] == allocated, logicErr,
                   std::string("slotsPerFaceIsTheBudget: step 6 counted ") +
                       std::to_string((*stepSixSlots)[f]) +
                       " half-slots for source face " + std::to_string(f) +
                       " and SizeOutput allocated " +
                       std::to_string(allocated));
    }
  }
#endif

  wholeHalfedge.clear();
  facePtrR.clear();
  faceP2R.clear();
  i03.clear();
  vP2R.clear();

  // OUR OUTPUT MUST BE VALID INPUT TO THE NEXT LAYER, AND THIS IS THAT CHECK.
  // Read `FaceBagsCloseIntoCycles` above before touching this line - it says
  // what the invariant is, why the site is HERE rather than after `Face2Tri`
  // or after `ReorderHalfedges`, and which two simpler-looking predicates were
  // measured and refuted.
  //
  // THE PREDICATE IS EVALUATED IN BOTH BUILDS, AND THAT CHANGED 2026-08-13.
  // It used to be a BARE `DEBUG_ASSERT`, which made it the ONE consistency
  // site in this operator with no release arm: every other one - `kCoincident
  // Sheet`, `kEdgeWalkArrives`, `kSourceEdgeParity`, `kFacePairSegmentParity`,
  // `kWholeEdgeInclusion`, `kFacePolygonSlots` and the triple-point flag -
  // computes its predicate unconditionally and writes `consistent = false`
  // beside the assert, which is WHY the committed ledger is the same artifact
  // in Release and in DEBUG+ASSERT. Here the assert compiled out and the
  // malformed bag went straight on into `Face2Tri`.
  //
  // IT IS NOT A NEW RELEASE-BUILD INVARIANT CHECK and it is not proposed as
  // one - the owner's standing ruling is that release trusts between layers.
  // It is this operator's OWN receipt, the mechanism the other eight sites
  // already run in release, brought to the ninth. The half that was missing
  // was not a diagnostic: `dyadic.360` - three `Cube(2)`s at `[0,2]^3`,
  // `+(2,0,0)` and `+(0,0,2)`, three blocks butted face to face with nothing
  // to remove - RAISED here in an assert build and SEGFAULTED in release
  // inside `Face2Tri`, on an input a machinist would call Tuesday.
  // Enforcement tier: TESTS/SANITIZERS for the loud form, and for the quiet
  // one the operator's own `resolved` receipt, which is live in every build.
  //
  // `cru-claude-dyadicsmall` repaired that witness with the fragment-boundary
  // sew. It fails again at `a2b19a773` (`kOutputDoubledSheet`) and, after
  // `cru-claude-landmove` deleted the sew, at `kFacePairSegmentParity` - not
  // here. The check kept its whole argument: it is still the only thing that
  // reports an open bag.
  //
  // WHAT THE CALLER DOES WITH IT: exactly what it does with any other failed
  // assertion - drops the crossing set whole and re-assembles the input's own
  // solid. The second call is why this body was lifted out of the driver in
  // the first place.
  const bool bagsClose =
      FaceBagsCloseIntoCycles(faceEdge, faceHalfedges, openFaces);
  DEBUG_ASSERT(bagsClose, logicErr,
               "kFaceBagsCloseIntoCycles: a face's halfedge bag is an open "
               "chain, not closed loops");
  if (!bagsClose) {
    *openBag = true;
    return Manifold::Impl();
  }

  // THE SUCCESSOR ORDER IS PART OF THIS CALL'S CONTRACT, and it is explicit
  // here because upstream's is implicit and that is what let it surprise us.
  // `Face2Tri`'s boundary walk continues at a vertex by taking the halfedge
  // stored first there, which decides the answer whenever a face's boundary
  // meets one vertex twice. The two-operand boolean never meets that vertex -
  // measured, 0 across the whole library suite, because `expandP` perturbs
  // coincident points apart. A one-operand run meets it as soon as two of this
  // mesh's sheets pass through one point, and it may not perturb them apart,
  // so it selects a successor decided by the geometry instead
  // (`RotationalSuccessor`, shared.h). MEASURED at this tip, with a non-empty
  // crossing list AND with triple points landed: still 0 faces with a repeated
  // start vertex, and the population is now the whole ruler rather than four
  // hand-picked witnesses - **0 of 64,686 faces with a non-empty bag over all
  // five committed families** (`cru-stale-scope-sweep`, 2026-08-08), which
  // includes the REFLEX family's pockets and the CONTACT family's touching
  // footprints. The four witnesses this line used to name (three piled cubes,
  // three chained shells, two overlapping cubes, the bent bar) were all convex
  // parts, so they could not have seen a reflex pinch; the five families can
  // and there is still none. A triple point does NOT produce one - on the owner
  // face the traces of the other two cut the point's neighbourhood into four
  // quadrants and the retained region is the ONE where neither covers it, so
  // the boundary enters once and leaves once. What would produce one is a
  // retained region pinched to two OPPOSITE quadrants, or the coplanar
  // adjudication committing several coincident sheets to one vertex. The
  // selection therefore still changes no output and is still stated here,
  // because the chunk that reaches it must not have to discover the
  // requirement. See `RotationalSuccessorIsUnreachedBecauseNoSlotIsShared`.
  outR.CalculateBBox();
  outR.Face2Tri<RotationalSuccessor>(faceEdge, faceHalfedges, halfedgeRef,
                                     /*allowConvex=*/false, ctx);
  halfedgeRef.clear();
  faceHalfedges.clear();
  faceEdge.clear();

  outR.ReorderHalfedges(ctx);
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }

  if (ManifoldParams().intermediateChecks)
    DEBUG_ASSERT(outR.IsManifold(), logicErr,
                 "triangulated mesh is not manifold!");

  CreateProperties(outR, in, noSecondOperand, /*invertQ=*/false, ctx);
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }

  UpdateReference(outR, in, noSecondOperand, /*invertQ=*/false, ctx);
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }

  // UPSTREAM'S CLEANUP TAIL (#1790 deleted `SimplifyTopology`): the call
  // `Boolean3::Result` makes, `CleanupTopology` (the repair) then the
  // decimation, ending in `CalculateVertNormals`.
  outR.RemoveDegenerates(nSourceVert);
  outR.RemoveUnreferencedVerts();

  if (ManifoldParams().intermediateChecks)
    DEBUG_ASSERT(outR.Is2Manifold(), logicErr,
                 "simplified mesh is not 2-manifold!");

  outR.CalculateBBox();
  outR.SortGeometry(ctx);
  outR.IncrementMeshIDs();
  if (IsCancelled(ctx)) {
    *wasCancelled = true;
    return Manifold::Impl();
  }

  return outR;
}

}  // namespace

namespace manifold {

double SourceLinesCoplanar(const vec3& a, const vec3& b, const vec3& c,
                           const vec3& d) {
  return LinesCoplanar(a, b, c, d);
}

// THE PLANE-TRIPLE DETERMINANT `W`, IN ONE SPELLING. Declared in
// `remove_overlaps3.h`; the reason it is not file-local is there.
//
// THE DEFECT THIS EXISTS TO KILL. Three places in `SelfTriplePoints` asked for
// `det(nF,nG,nH)` and each wrote it differently - the candidate scan as
// `dot(n[owner], cross(n[g], n[h]))` with the OWNER FACE first, the position as
// the same form on the INDEX-SORTED triple, and the winding step as
// `dot(cross(n0, n1), nThird)`. In the reals those are one number. In binary64
// they are three expressions, and they DISAGREE ABOUT ZERO, which is the only
// thing any of them asks. Two consequences were live:
//
//   * THE SCAN ACCEPTS A CANDIDATE AND THE POSITION THEN DIVIDES BY ZERO.
//     `w != 0` is tested in the owner's spelling at the scan and the position
//     divides by the index-sorted one. Witness, three unit normals of
//     integer-corner triangles:
//       nA = (-0x1.9f0482c6079d2p-4, 0x1.781c168376e66p-2,
//             0x1.d9612529e0af4p-1)
//       nB = (0x1.c4f1128cec2edp-2, -0x1.2df60c5df2c9ep-3,
//             0x1.c4f1128cec2edp-1)
//       nC = (0x1.78a74301f8f28p-3, 0x1.e5aca26b95582p-4,
//             0x1.f3976b38b6becp-1)
//     `dot(nB, cross(nC, nA))` is `0x1p-56` - accepted - while
//     `dot(nA, cross(nB, nC))` is EXACTLY `0x0p+0`, and that is the divisor.
//   * THE STEP'S "NEVER ZERO" CLAIM WAS FALSE AS WRITTEN. The walk asserted
//     that `dot(dir, nThird)` is "the same plane-triple determinant W the
//     candidate scan already found nonzero". Witness:
//       n0 = (-0x1.7931fbc54cf0bp-3, -0x1.ea5a941a1738ep-1,
//             -0x1.c4a261532920dp-3)
//       n1 = (-0x1.cc83241bba15p-1, 0x1.7fc29e171b118p-2,
//             -0x1.cc83241bba15p-3)
//       nT = (-0x1.a7eb8178669c4p-1, -0x1.c81d8f68c9022p-2,
//             -0x1.5cdbc1d6eafbbp-2)
//     scan `0x1p-54`, step `0x0p+0`. A zero step leaves the winding unmoved and
//     the walk then misses its arrival.
//
// THE TWO WITNESSES CLOSE BY DIFFERENT ROUTES, and both routes are lawful.
// Through this function the first reads `0x0p+0`, so the SCAN REJECTS the
// candidate and no division happens at all; the second reads `-0x1p-55`, so
// the scan accepts and the divisor and the step are that same nonzero number.
// What is removed is the disagreement, not the zero.
//
// WHY A CANONICAL ORDER AND NOT AN ANTISYMMETRISED SUM. `LinesCoplanar` kills
// its own origin dependence by re-spelling, because the freedom it faces is an
// ORDER-2 relabeling (swap the two ends of a line) and round-to-nearest is
// exactly sign-symmetric, so a bracket maps the graph onto its own negation.
// The freedom HERE is which of three faces goes first - an ORDER-3 relabeling.
// WHAT IS SHOWN AND WHAT IS NOT, because an overstated impossibility stops
// work that would have succeeded:
// re-bracketing a FIXED ROOTED BINARY ARITHMETIC EXPRESSION TREE cannot absorb
// a 3-cycle, because the usable automorphisms of that family (child swap,
// subtree negation) have order 2 and generate a 2-group, which has no element
// of order 3. That covers ONE FAMILY OF SPELLINGS - it does NOT show that no
// fixed-operation binary64 algorithm decides this invariantly, and this
// function is itself the counterexample to the stronger claim: it COMPARES
// first and then evaluates, which is outside that family and which is exactly
// how it wins. Summing the three cyclic spellings would RE-ASSOCIATE under the
// cycle and buy nothing. So: pick ONE spelling by a rule that is a function of
// the three normals AS A SET - sort them - and reach any caller's own sign by
// the permutation's parity, which is an exact multiply by +/-1.
//
// SORTED BY POSITION, NOT BY FACE INDEX, and the difference matters: a face
// index is a fact about the mesh's numbering, which a Morton re-sort permutes,
// while `PositionLess` over the three normals makes the value a function of
// the geometry the three faces present. It is the same total order
// `CanonicalFirstCorner` already uses. It buys WELL-DEFINEDNESS - one answer
// per question however it is asked - and not equivariance: negating all three
// normals reverses `PositionLess`, so a mirror can still move the value.
//
// WHAT IT DOES NOT FIX, AND THE WITNESS IS HERE SO NOBODY READS IT AS EXACT.
// Two EXACTLY COINCIDENT faces make this determinant zero BY ALGEBRA, and this
// still does not always return zero for them - sorting puts the equal pair
// adjacent, so it lands inside the `cross` (exactly zero, correct) or outside
// it (not). With
//   n = (0x1.0f000e95c849ep-3, -0x1.0f000e95c849ep-1, -0x1.ad156c6d27ca4p-1)
//   m = (0x1.6dd67457b1309p-1, 0x1.4c9469c41571fp-1, -0x1.0a10549cddf4cp-2)
// the triple `(n, n, m)` reads `0x1p-54` under this function and under the
// shipped one. The coincident-sheet comment at `FindCoincidentCuts` already
// owns that case and routes it elsewhere; this function makes the answer WELL
// DEFINED, not right. A spelling is what is available - wider arithmetic is
// banned in every shipped path.
//
// Enforcement tier: TESTS - `ThePlaneTripleZeroDoesNotMoveWithTheAnchorFace`
// calls THIS function on the witnesses above; what that catches and what it
// cannot is written out at the test.
double PlaneTripleDet(const vec3& a, const vec3& b, const vec3& c) {
  // Equal stored normals make the determinant algebraically zero, including
  // parallel planes at different offsets.  Return that certified answer
  // before a rounded dot/cross spelling can manufacture a residue.
  if (a == b || a == c || b == c) return 0.0;
  const vec3* p[3] = {&a, &b, &c};
  int parity = 1;
  const auto order = [&p, &parity](int i, int j) {
    if (PositionLess(*p[j], *p[i])) {
      std::swap(p[i], p[j]);
      parity = -parity;
    }
  };
  order(0, 1);
  order(1, 2);
  order(0, 1);
  return parity * la::dot(*p[0], la::cross(*p[1], *p[2]));
}

// THE WINDING STEP EACH ROW CONTRIBUTES ALONG ITS SOURCE EDGE, one entry per
// row, stated in `x12`'s OWN SIGN CONVENTION so both consumers of the step -
// `LabelSides`' propagation (boolean3.cpp) and the walk below - take it in
// place of `x12` with no other change.
//
// IT IS THE KERNEL'S OWN STEP AT THE KERNEL'S OWN POINT. Under the one-mesh
// move (`Moved::Self`, boolean3.cpp) a record exists exactly where `Kernel12`
// finds the moved edge piercing the moved face, `x12` is that crossing's sign
// and `v12` its point - upstream's `i12 = c3 * x12` and `AppendPartialEdges`'
// `dot(v12, edgeVec)` read the same two values. The in-plane override that
// used to rewrite a row whose source edge lies in the pierced face's INPUT
// plane (its step from `InPlaneMeet`'s clip, its event at a clip end, and the
// claimed-event zeroing of other rows) is deleted: under the move such a pair
// carries a record only where the MOVED edge really crosses the MOVED face,
// and then its `x12` is that crossing (`cru-claude-kernelonly`, link L3b:
// 0 records reached the override on 2,731 poses).
EdgeWindingSteps WindingStepAlongSourceEdge(const Manifold::Impl& in,
                                            const Intersections& selfX) {
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // The walk indexes all three crossing columns together and aggregates one
  // contiguous source-halfedge run at a time. `SelfIntersect12` establishes
  // both facts; a producer/filter change that breaks either would otherwise
  // turn one edge's winding walk into multiple unrelated runs.
  DEBUG_ASSERT(selfX.p1q2.size() == selfX.x12.size() &&
                   selfX.p1q2.size() == selfX.v12.size() &&
                   (selfX.abstained.empty() ||
                    selfX.p1q2.size() == selfX.abstained.size()),
               logicErr, "SelfIntersect12 crossing columns are not aligned");
  DEBUG_ASSERT(std::is_sorted(selfX.p1q2.begin(), selfX.p1q2.end()), logicErr,
               "SelfIntersect12 crossings are not sorted by source halfedge");
  DEBUG_ASSERT(
      std::is_sorted(selfX.edgePair.begin(), selfX.edgePair.end(),
                     [](const EdgePairEvent& a, const EdgePairEvent& b) {
                       return a.edges < b.edges;
                     }),
      logicErr, "SelfIntersect12 edge-pair events are not sorted");
#endif
  EdgeWindingSteps out;
  out.net = Vec<int>(selfX.x12.size());
  out.eventAlongEdge = Vec<double>(selfX.x12.size());
  out.edgePairNet = Vec<std::array<int, 2>>(selfX.edgePair.size());
  out.edgePairAlongEdge = Vec<std::array<double, 2>>(selfX.edgePair.size());
  out.rowEdgePair = Vec<int>(selfX.x12.size(), -1);
  for (size_t k = 0; k < selfX.x12.size(); ++k) out.net[k] = selfX.x12[k];
  for (size_t event = 0; event < selfX.edgePair.size(); ++event) {
    const EdgePairEvent& receipt = selfX.edgePair[event];
    for (const int view : {0, 1}) {
      const int edge = ForwardEdge(in, receipt.edges[view]);
      const int other = ForwardEdge(in, receipt.edges[1 - view]);
      const vec3 d = in.vertPos_[in.halfedge_.End(edge)] -
                     in.vertPos_[in.halfedge_.Start(edge)];
      const int otherPair = in.halfedge_.Pair(other);
      const int s0 = SignOf(la::dot(in.faceNormal_[other / 3], d));
      const int s1 = SignOf(la::dot(in.faceNormal_[otherPair / 3], d));
      // A line through a two-face wedge changes winding only when its two rays
      // lie on opposite material sides. The two adjacent oriented planes then
      // have the same nonzero sign along the walk. Opposite signs are a touch
      // with zero net transition, and a rounded zero keeps that zero answer.
      const int step = s0 != 0 && s0 == s1 ? s0 : 0;
      out.edgePairNet[event][view] = step;
      out.edgePairAlongEdge[event][view] = la::dot(receipt.pos, d);
    }
  }
  // `SelfIntersect12` returns the list sorted by source halfedge, so each
  // edge's rows are one contiguous run - the same fact the walk below relies
  // on, stated in that function's own comment.
  size_t i = 0;
  while (i < selfX.p1q2.size()) {
    const int edge = selfX.p1q2[i][0];
    size_t j = i;
    while (j < selfX.p1q2.size() && selfX.p1q2[j][0] == edge) ++j;
    // THE EVENT POSITION IS THE ROW'S CARRIED POINT, in the STORED halfedge's
    // own direction - the same `edgeVec` the walk builds, from the same two
    // `vertPos_` reads, so the two agree bit for bit rather than by tolerance.
    const vec3 edgeVec = in.vertPos_[in.halfedge_.End(edge)] -
                         in.vertPos_[in.halfedge_.Start(edge)];
    for (size_t k = i; k < j; ++k)
      out.eventAlongEdge[k] = la::dot(selfX.v12[k], edgeVec);
    i = j;
  }
  // ORDINARY SPELLINGS YIELD THEIR TRANSITION TO THE KEYED EVENT. The lookup
  // is structural: one boundary edge of the pierced face is the other member
  // of the keyed pair, and both stored positions are the event's committed
  // bits. In-plane rows remain owned by their clip policy.
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    const int face = selfX.p1q2[k][1];
    if (EdgeInFacePlane(in, edge, face)) continue;
    const int physical = std::min(edge, in.halfedge_.Pair(edge));
    for (const int c : {0, 1, 2}) {
      const int h = 3 * face + c;
      const int boundary = std::min(h, in.halfedge_.Pair(h));
      std::array<int, 2> key{physical, boundary};
      if (key[1] < key[0]) std::swap(key[0], key[1]);
      auto it = std::lower_bound(
          selfX.edgePair.begin(), selfX.edgePair.end(), key,
          [](const EdgePairEvent& event, const std::array<int, 2>& want) {
            return event.edges < want;
          });
      if (it == selfX.edgePair.end() || it->edges != key ||
          it->pos != selfX.v12[k])
        continue;
      out.rowEdgePair[k] =
          static_cast<int>(std::distance(selfX.edgePair.begin(), it));
      out.net[k] = 0;
      break;
    }
  }
  return out;
}

Manifold::Impl Boolean3::Result(OpType op) const {
  ZoneScoped;
#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  // Per-Result local timing baseline, kept off the shared ctx so concurrent
  // booleans in a CSG tree don't clobber it; the uid tags each printed phase
  // line so interleaved parallel output can be split apart. Replaces the old
  // per-stage Timers.
  LocalPhaseTiming phaseTiming = BeginLocalPhaseTiming();
#endif

  DEBUG_ASSERT(expandP_ == (op == OpType::Add), logicErr,
               "Result op type not compatible with constructor op type.");
  const int c1 = op == OpType::Intersect ? 0 : 1;
  const int c2 = op == OpType::Add ? 1 : 0;
  const int c3 = op == OpType::Intersect ? 1 : -1;

  // Sub-Boolean progress accounting. `phase()` advances `donePhases` by 1
  // and checks cancel; `balance` (declared just below) tops up `donePhases`
  // to `kPhasesPerBoolean` on any non-cancelled return so `Progress()`
  // reaches 1.0 even after early-exit paths (status errors, empty/degenerate
  // inputs) that skip most or all of the phase sites.
  struct PhaseBalance {
    ExecutionContext::Impl* ctx;
    int published = 0;
    bool fullPath = false;
    ~PhaseBalance() {
      if (!ctx) return;
      if (IsCancelled(ctx)) return;  // partial publication is intentional
      if (fullPath) {
        DEBUG_ASSERT(published == kPhasesPerBoolean, logicErr,
                     "Boolean3::Result phase count drift; "
                     "update kPhasesPerBoolean to match phase() site count");
        return;
      }
      if (published < kPhasesPerBoolean) {
        ctx->donePhases.fetch_add(kPhasesPerBoolean - published,
                                  std::memory_order_relaxed);
      }
    }
  };
  PhaseBalance balance{ctx_};

  // The output Manifold, including an empty one, has the smaller precision of
  // the two inputs.
  Manifold::Impl outR;
  outR.relPrecision_ = std::min(inP_.relPrecision_, inQ_.relPrecision_);

  if (inP_.status_ != Manifold::Error::NoError) {
    outR.status_ = inP_.status_;
    return outR;
  }
  if (inQ_.status_ != Manifold::Error::NoError) {
    outR.status_ = inQ_.status_;
    return outR;
  }

  if (inP_.IsEmpty()) {
    if (!inQ_.IsEmpty() && op == OpType::Add) {
      return inQ_;
    }
    return outR;
  } else if (inQ_.IsEmpty()) {
    if (op == OpType::Intersect) {
      return outR;
    }
    return inP_;
  }

  auto phase = [&](int line) -> std::optional<Manifold::Impl> {
    if (ctx_) ctx_->donePhases.fetch_add(1, std::memory_order_relaxed);
    ++balance.published;
    if (IsCancelled(ctx_)) {
      auto impl = Manifold::Impl();
      impl.status_ = Manifold::Error::Cancelled;
      return impl;
    }
#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
    // Record this boundary against the per-Result baseline; `line` is the call
    // site so each phase reports its own location (the lambda body has one).
    if (ctx_) RecordPhase(phaseTiming, balance.published, __FILE__, line);
#endif
    return std::nullopt;
  };

  // Invariant: every ctx-passing parallel op is followed by IsCancelled to
  // keep partial output from feeding unconditional downstream consumers.
  if (auto c = phase(__LINE__)) return *c;

  if (!valid) {
    auto impl = Manifold::Impl();
    impl.status_ = Manifold::Error::ResultTooLarge;
    return impl;
  }

  const bool invertQ = op == OpType::Subtract;

  // Convert winding numbers to inclusion values based on operation type.
  Vec<int> i12(xv12_.x12.size());
  Vec<int> i21(xv21_.x12.size());
  Vec<int> i03(w03_.size());
  Vec<int> i30(w30_.size());

  transform(xv12_.x12.begin(), xv12_.x12.end(), i12.begin(),
            [c3](int v) { return c3 * v; });
  transform(xv21_.x12.begin(), xv21_.x12.end(), i21.begin(),
            [c3](int v) { return c3 * v; });
  transform(w03_.begin(), w03_.end(), i03.begin(),
            [c1, c3](int v) { return c1 + c3 * v; });
  transform(w30_.begin(), w30_.end(), i30.begin(),
            [c2, c3](int v) { return c2 + c3 * v; });

  Vec<int> vP2R(inP_.NumVert());
  exclusive_scan(i03.begin(), i03.end(), vP2R.begin(), 0, AbsSum());
  int numVertR = AbsSum()(vP2R.back(), i03.back());
  const int nPv = numVertR;

  Vec<int> vQ2R(inQ_.NumVert());
  exclusive_scan(i30.begin(), i30.end(), vQ2R.begin(), numVertR, AbsSum());
  numVertR = AbsSum()(vQ2R.back(), i30.back());
  const int nQv = numVertR - nPv;

  Vec<int> v12R(xv12_.v12.size());
  if (xv12_.v12.size() > 0) {
    exclusive_scan(i12.begin(), i12.end(), v12R.begin(), numVertR, AbsSum());
    numVertR = AbsSum()(v12R.back(), i12.back());
  }
  const int n12 = numVertR - nPv - nQv;

  Vec<int> v21R(xv21_.v12.size());
  if (xv21_.v12.size() > 0) {
    exclusive_scan(i21.begin(), i21.end(), v21R.begin(), numVertR, AbsSum());
    numVertR = AbsSum()(v21R.back(), i21.back());
  }
  const int n21 = numVertR - nPv - nQv - n12;

  if (numVertR == 0) {
    return outR;
  }

  outR.vertPos_.resize_nofill(numVertR);
  // Add vertices, duplicating for inclusion numbers not in [-1, 1].
  // Retained vertices from P and Q:
  for_each_n(autoPolicy(inP_.NumVert(), 1e4), countAt(0), inP_.NumVert(), ctx_,
             DuplicateVerts({outR.vertPos_, i03, vP2R, inP_.vertPos_}));
  for_each_n(autoPolicy(inQ_.NumVert(), 1e4), countAt(0), inQ_.NumVert(), ctx_,
             DuplicateVerts({outR.vertPos_, i30, vQ2R, inQ_.vertPos_}));
  // New vertices created from intersections:
  for_each_n(autoPolicy(i12.size(), 1e4), countAt(0), i12.size(), ctx_,
             DuplicateVerts({outR.vertPos_, i12, v12R, xv12_.v12}));
  for_each_n(autoPolicy(i21.size(), 1e4), countAt(0), i21.size(), ctx_,
             DuplicateVerts({outR.vertPos_, i21, v21R, xv21_.v12}));
  if (auto c = phase(__LINE__)) return *c;

  PRINT(nPv << " verts from inP");
  PRINT(nQv << " verts from inQ");
  PRINT(n12 << " new verts from edgesP -> facesQ");
  PRINT(n21 << " new verts from facesP -> edgesQ");

  // Build up new polygonal faces from triangle intersections. At this point the
  // calculation switches from parallel to serial.

  // Level 3

  // TWO OPERANDS NEED NO DELIVERY OVERRIDE, and that is a fact about upstream's
  // moves rather than a convenience: `Moved::P` and `Moved::Q` (with P's
  // per-axis shift) decide every tie between the operands, so a cross-mesh
  // crossing is never on the pierced face's boundary and the two-face rule's
  // assertion always holds.
  Vec<NewEdgeVert> edgesNew;
  edgesNew.reserve(2 * static_cast<size_t>(n12 + n21));
  CollectNewEdgeVerts(edgesNew, xv12_.p1q2, i12, v12R, inP_.halfedge_, true, 0,
                      ctx_);
  CollectNewEdgeVerts(edgesNew, xv21_.p1q2, i21, v21R, inQ_.halfedge_, false,
                      xv12_.p1q2.size(), ctx_);
  if (auto c = phase(__LINE__)) return *c;

  // PairUp's output depends on the order of each edge's verts, so keep this
  // sort stable.
  stable_sort(edgesNew.begin(), edgesNew.end(),
              [](const NewEdgeVert& a, const NewEdgeVert& b) {
                if (a.faceP != b.faceP) return a.faceP < b.faceP;
                if (a.faceQ != b.faceQ) return a.faceQ < b.faceQ;
                return a.pos.collisionId < b.pos.collisionId;
              });

  // Level 4
  Vec<int> faceEdge;
  Vec<int> facePQ2R;
  // Two valid closed manifolds cannot put three of their sheets through one
  // interior point, so this path has no triple points - see `SizeOutput`.
  const Vec<std::array<int, 3>> noFaceTriples;
  const Vec<char> noTripleMask;
  std::tie(faceEdge, facePQ2R) =
      SizeOutput(outR, inP_, inQ_, i03, i30, i12, i21, xv12_.p1q2, xv21_.p1q2,
                 noFaceTriples, noTripleMask, invertQ, ctx_);
  if (auto c = phase(__LINE__)) return *c;

  // This gets incremented for each halfedge that's added to a face so that the
  // next one knows where to slot in.
  Vec<int> facePtrR = faceEdge;
  // Intersected halfedges are marked false.
  Vec<char> wholeHalfedgeP(inP_.halfedge_.size(), true);
  Vec<char> wholeHalfedgeQ(inQ_.halfedge_.size(), true);
  // The halfedgeRef contains the data that will become triRef once the faces
  // are triangulated.
  Vec<TriRef> halfedgeRef(faceEdge.back());
  // Note that we are working with Vec<Halfedge> instead of Halfedges here,
  // since the faces can be arbitrary polygons before feeding into the
  // triangulator.
  Vec<Halfedge> faceHalfedges(faceEdge.back());

  AppendPartialEdges(outR, faceHalfedges, wholeHalfedgeP, facePtrR, xv12_.p1q2,
                     i12, v12R, halfedgeRef, inP_, i03, vP2R, facePQ2R.begin(),
                     true, ctx_);
  AppendPartialEdges(outR, faceHalfedges, wholeHalfedgeQ, facePtrR, xv21_.p1q2,
                     i21, v21R, halfedgeRef, inQ_, i30, vQ2R,
                     facePQ2R.begin() + inP_.NumTri(), false, ctx_);
  if (auto c = phase(__LINE__)) return *c;

  i12.clear();
  i21.clear();
  v12R.clear();
  v21R.clear();

  AppendNewEdges(outR, faceHalfedges, facePtrR, edgesNew, halfedgeRef, facePQ2R,
                 inP_.NumTri(), ctx_);
  if (auto c = phase(__LINE__)) return *c;

  edgesNew.clear();

  AppendWholeEdges(outR, facePtrR, faceHalfedges, halfedgeRef, inP_,
                   wholeHalfedgeP, i03, vP2R, facePQ2R.cview(0, inP_.NumTri()),
                   true, ctx_);
  AppendWholeEdges(outR, facePtrR, faceHalfedges, halfedgeRef, inQ_,
                   wholeHalfedgeQ, i30, vQ2R,
                   facePQ2R.cview(inP_.NumTri(), inQ_.NumTri()), false, ctx_);
  if (auto c = phase(__LINE__)) return *c;

  wholeHalfedgeP.clear();
  wholeHalfedgeQ.clear();
  facePtrR.clear();
  facePQ2R.clear();
  i03.clear();
  i30.clear();
  vP2R.clear();
  vQ2R.clear();

  outR.CalculateBBox();

  // Level 6
  outR.Face2Tri(faceEdge, faceHalfedges, halfedgeRef, /*allowConvex=*/false,
                ctx_);
  halfedgeRef.clear();
  faceHalfedges.clear();
  faceEdge.clear();

  outR.ReorderHalfedges(ctx_);
  if (auto c = phase(__LINE__)) return *c;

  if (ManifoldParams().intermediateChecks)
    DEBUG_ASSERT(outR.IsManifold(), logicErr,
                 "triangulated mesh is not manifold!");

  CreateProperties(outR, inP_, inQ_, invertQ, ctx_);
  if (auto c = phase(__LINE__)) return *c;

  UpdateReference(outR, inP_, inQ_, invertQ, ctx_);
  if (auto c = phase(__LINE__)) return *c;

  outR.RemoveDegenerates(nPv + nQv);
  outR.RemoveUnreferencedVerts();

  if (ManifoldParams().intermediateChecks) {
    DEBUG_ASSERT(outR.Is2Manifold(), logicErr,
                 "simplified mesh is not 2-manifold!");
    // Ties are decided in the operands' tolerance, which can be much larger
    // than the result's epsilon. They can also leave zero-area triangles far
    // from their input planes, so this checks orientation only.
    if (!ManifoldParams().processOverlaps) {
      DEBUG_ASSERT(
          outR.MatchesTriNormals(
              std::max(outR.epsilon_, std::min(inP_.epsilon_, inQ_.epsilon_)),
              /*checkFlat=*/false),
          geometryErr, "triangles do not match their input normals!");
    }
  }
  if (ManifoldParams().verifyNoDegenerates) {
    DEBUG_ASSERT(outR.NumDegenerateTris() == 0, logicErr,
                 "simplified mesh has degenerate triangles!");
  }

  outR.SortGeometry(ctx_);
  outR.IncrementMeshIDs();
  if (auto c = phase(__LINE__)) return *c;

#if defined(MANIFOLD_DEBUG) || defined(MANIFOLD_TIMING)
  // Per-stage timing now comes from the phase() boundaries above (verbose >= 2,
  // ctx attached); this keeps the result-size summary, tagged with the same uid
  // so it groups with this boolean's phase lines.
  if (ManifoldParams().verbose >= 2) {
    std::cout << "  [op" << phaseTiming.uid << "] " << outR.NumVert()
              << " verts and " << outR.NumTri() << " tris" << std::endl;
  }
#endif

  balance.fullPath = true;
  return outR;
}

// THE DOUBLED-SHEET DETECTOR, and the output assertion is what brought it back
// into `src/`. It was here, was moved to `test/b3_remove_overlaps3_test.cpp` on
// 2026-08-09 (`6577ebd8`) because deleting the step (7) arm had left it with no
// shipped caller, and returns WITH the caller the owner's ruling created the
// same day: "add a debug-only check at the end that it's not self intersecting
// (run the check again), assert if not." The header carries the contract, the
// named limit and the consumer; what is written here is how the three
// conditions are decided, because each one is load bearing:
//
//   * THE SAME PLANE, DECIDED IN BINARY64. All three of one face's corners have
//     a signed height that EVALUATES to exactly 0.0 over the other's plane.
//     READ THE HEADER BEFORE READING THAT AS "EXACTLY COPLANAR" - it is not,
//     and it is wrong in both directions with a fixture each. What the
//     condition does buy is that a pair which is near-coplanar in the large is
//     NOT a coincidence under the inexact contract and must not be merged: it
//     routes through the ordinary transversal path.
//   * THE FACING THE CALLER ASKED FOR. Under `kEither` no facing test runs at
//     all - two faces of one plane have parallel normals, so the exact-zero
//     height test is what establishes the shared plane on its own.
//   * INTERIORS OVERLAPPING, STRICTLY. Two coplanar faces of ONE shell share an
//     edge or a corner and overlap in nothing; `InteriorsOverlap` uses CLOSED
//     half-planes so that reads as separated.
//
// COST, MEASURED, and it is why the one shipped call is behind a
// `DEBUG_ASSERT`: Release, `MANIFOLD_PAR=OFF`, on a sphere refinement family of
// ONE shape, 8.4 ms at 12,800 faces, 32.9 at 49,928, 68.3 at 100,352 and 142.4
// at 200,704 - LINEAR in faces, and one call of it was a quarter to a third of
// the operator's whole run there. Precomputing the face normals instead of
// taking two cross products per nominated pair changed nothing measurable on
// that sphere. ON DENSER INPUT THE PER-PAIR TEST IS A REAL SHARE: on
// `block.10` (1,000 flush unit cubes, 12,000 faces) the one-part partial fuse's
// call took about 45 ms asking it of every nominated pair and about 28 ms
// asking it only of one-part pairs (`onePart` below).
bool HasCoplanarOverlap(const Manifold::Impl& in, SheetFacing facing) {
  ZoneScoped;
  return !CoplanarOverlapPairs(in, facing, nullptr, /*firstOnly=*/true).empty();
}

std::vector<std::pair<int, int>> CoplanarOverlapPairs(const Manifold::Impl& in,
                                                      SheetFacing facing,
                                                      const SelfParts* onePart,
                                                      bool firstOnly) {
  ZoneScoped;
  std::vector<std::pair<int, int>> pairs;
  const size_t numTri = in.NumTri();
  if (numTri < 2) return pairs;

  // The face boxes `GetFaceBoxMorton` computes, without its Morton codes, which
  // `SelfCollisions` does not read (the collider is already built): an empty
  // box for a removed face, else the union of its three corners.
  Vec<Box> faceBox(numTri, Box());
  for (size_t t = 0; t < numTri; ++t) {
    if (in.halfedge_.Pair(3 * static_cast<int>(t)) < 0) continue;
    for (const int i : {0, 1, 2})
      faceBox[t].Union(
          in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + i)]);
  }

  std::atomic<bool> found(false);
  std::mutex lock;
  auto test = [&](int t0, int t1) {
    // `SelfCollisions` emits each overlapping pair once as `(i, j)` with
    // `i <= j` and RETAINS THE DIAGONAL, so a face against itself arrives here
    // and would report every flat triangle in the mesh.
    if (t0 == t1) return;
    if (firstOnly && found.load(std::memory_order_relaxed)) return;
    // An integer compare ahead of the per-pair test: on 1,000 flush unit
    // cubes, one part each, nearly every pair the traversal nominates spans
    // two parts.
    if (onePart != nullptr && onePart->rank[in.halfedge_.Start(3 * t0)] !=
                                  onePart->rank[in.halfedge_.Start(3 * t1)])
      return;
    // THE THREE CONDITIONS ARE `CoplanarFacePairRelation`'s, and this lambda
    // used to spell them out. They moved rather than being copied - see that
    // function's header, which carries the paragraph that used to sit here.
    if (CoplanarFacePairRelation(in, t0, t1, facing) !=
        CoplanarPairRelation::kInteriorsOverlap)
      return;
    found.store(true, std::memory_order_relaxed);
    // The traversal may run in parallel, and a pair is found rarely.
    std::lock_guard<std::mutex> guard(lock);
    pairs.push_back({std::min(t0, t1), std::max(t0, t1)});
  };

  auto recorder = MakeSimpleRecorder(test);
  in.collider_.SelfCollisions(recorder, faceBox.cview());
  std::sort(pairs.begin(), pairs.end());
  return pairs;
}

// THE ONE-OPERAND SIBLING OF `Boolean3::Result`. Route A of TARGET-SHAPE.md
// chunk 4: it lives in this file so it can call every helper in the unnamed
// namespace above, and it leaves `Result()` untouched - nothing above this
// line changed, which is why `boolean3_byte_identity_test` cannot move.
//
// WHAT IS AND IS NOT HERE (chunk 4a - the walking skeleton). The assembler
// needs exactly two things from us, and both are DELIBERATELY EMPTY:
//
//   * the CROSSING list - where this mesh's own faces cut its own edges.
//     Empty here. Its producer is chunk 4b.
//   * `i03`, how many output vertices each source vertex becomes and with
//     which orientation. All ONES here. The real rule is a SIGNED COUNT
//     derived from a two-sided winding label, and it is chunk 4c.
//
// So this emits the INPUT back, retriangulated: correct on a mesh that does
// not overlap itself, and WRONG on every mesh that does. That is the point of
// a skeleton - every station of the pipeline runs end to end and can be
// graded, and 4b/4c fill the two holes rather than building the plumbing.
//
// WHAT EACH CALL BELOW OWES 4b, stated at the call site rather than in a
// report, because these are the places a non-empty crossing list changes the
// answer: `SizeOutput`'s `CountNewVerts` writes the face side into
// `sidesPerFaceQ` and the two edge sides into `sidesPerFaceP`, which
// for ONE operand must be the SAME array; and `AppendNewEdges` defaults the
// backward `TriRef`'s meshID through `backwardMeshID`, which for
// one operand must be 0.
// Neither is reachable while the list is empty, and both fail loudly rather
// than silently when it is not - an empty `VecView` subscript and an empty
// `triRefQ` gather respectively.
// ONE SPELLING OF "THIS ARM HAS DECIDED THE ROW BOUNDS THE OUTPUT".
//
// FOUR SITES DECIDE THAT A ROW BOUNDS THE OUTPUT - the per-source-edge walk
// itself (5.2), the coincident cut (5.4) and the fused chord (5.7), which
// override the walk on structural evidence of their own. Each is a DECISION,
// and `i12` is where the decision is RECORDED: a signed multiplicity whose only
// spelling of "not retained" is ZERO. So an arm that records zero has silently
// thrown away the decision it just made, and nothing downstream can tell that
// row from one no arm ever looked at.
//
// THIS IS THE OTHER HALF OF THE DEFECT `cru-chord-sense` FIXED AT THE WALK. The
// walk DECIDES on `edgeStep.net`, and it used to RECORD a value derived
// from `selfX.x12`; when those two are merely unequal the row is kept with the
// wrong sense (the fixed defect), and when the count is zero the row is dropped
// outright. Both halves are invisible at runtime, because a sign and a zero are
// equally legal values of `i12` - which is why the sign half needs a
// SOURCE-level gate (`.claude/scripts/sense-shape.py`) and only this half can
// be checked here.
//
// THE WALK NOW GUARDS BEFORE IT CALLS, WHICH IS WHY IT CAN CALL AT ALL. Its
// condition is `inHere != inThere`, so `senseOfBound` is nonzero there by
// construction; what the count still decides is EXISTENCE on the TRANSVERSE
// stratum, where `x12` really is a crossing count. On the in-plane stratum it
// is not, and the walk asks `InPlaneChordBoundsTheOutput` instead - dropping
// the guard altogether costs 64 poses (1,402 -> 1,338), which is the unscoped
// same-facing arm reached from the other side. An override arm has no such
// guard: it has already decided the row exists.
//
// ENFORCEMENT TIER: TESTS/SANITIZERS, and INERT unless the build sets
// `MANIFOLD_ASSERT` (OFF by default, `CMakeLists.txt:41`). It is NOT one of the
// eleven consistency assertions and it does not touch `consistent` - it is a
// check on this file's own bookkeeping, which is the ONLY respect in which it
// resembles `kCoincidentSurvivorIsExposed`.
//
// AND `kCoincidentSurvivorIsExposed` IS NOT A TRIPWIRE - IT FIRES ON EIGHT
// COMMITTED POSES: `dyadic.132`, `dyadic.366`, `dyadic.372`, `dyadic.378`,
// `retess.dyadic.63.s1`, `retess.dyadic.63.s2`, `retess.dyadic.147.s1` and
// `retess.dyadic.231.s2`, re-derived from the whole-ledger `at=` column by
// `cru-claude-survivorarm` on 2026-09-08 at 2,695 poses. **THE LIST WAS SIX
// AND THE CORPUS HAS GROWN AGAIN**: the first six were named by
// `cru-silent-hunt` on 2026-08-16, re-measured the same day by `cru-antidiag`
// over 2,352 poses and a third time by `cru-ring-red` at `38d440b5`, and the
// two `.s2` retessellations arrived with the corpus after that. The poses are
// named rather than counted for exactly this reason - a count decays and a
// name does not. This paragraph used to put both assertions in one class and
// then call the class "a TRIPWIRE for a state no input reaches today", which
// was false of half of it.
//
// WHAT IS TRUE OF THIS ONE. `kRetainedRowHasASense` DOES NOT FIRE ON ANY
// COMMITTED INPUT - it is absent from the whole-corpus `at=` set in a
// DEBUG+ASSERT build - because the coincident-cut arm's whole population is ONE
// row (with `x12 == net == 1`, measured over the 1,770-pose corpus of
// 2026-08-14), the fused chord records the constant `1`, and the walk passes
// the value its own branch condition just proved nonzero. So THIS assert
// is a tripwire for a state no input reaches today, not a guard with measured
// teeth, and no test can catch its removal for the same reason. What makes the
// state reachable rather than impossible is named at the call site in (5.4).
/// THE OTHER SPELLING: "THIS ARM HAS DECIDED THE ROW DOES NOT BOUND THE
/// OUTPUT". `RetainRow` above asserts a nonzero sense, so a deliberate
/// WITHDRAWAL cannot go through it, and a bare `i12[k] = 0` is
/// indistinguishable from the defect that assert exists to catch - an arm
/// recording zero after deciding the row is retained. Naming the value
/// separates the two: `.claude/scripts/ sense-shape.py` allows THIS spelling
/// and still reds on a bare zero.
constexpr int kRowNotRetained = 0;

void RetainRow(Vec<int>& i12, size_t k, int sense) {
  DEBUG_ASSERT(sense != 0, logicErr,
               "kRetainedRowHasASense: an arm that decided a row bounds the "
               "output recorded a sense of zero, which says it does not");
  i12[k] = sense;
}

/// DOES AN IN-PLANE ROW'S CLIP BOUND THE OUTPUT? The caller has already
/// established that the row's own point crosses the `Include` threshold along
/// its source edge; this answers the other half - whether the chord the row
/// names is a piece of the result's boundary at all.
///
/// IT IS ONE QUESTION THAT USED TO BE ASKED TWICE, and the two answers could
/// disagree. The walk's guard read `selfX.x12[k] != 0`, and for THIS stratum
/// `x12` is not a crossing count: an edge lying in a face's plane crosses it
/// nowhere, so the number is a chord orientation manufactured by a `Kernel02`
/// tie in the `+z` chart (`Kernel12`'s in-plane block and
/// `WindingStepAlongSourceEdge` both say so at their own symbols). The
/// same-facing chord arm below the walk asked the SAME question from the clip
/// and the two sheets - and because that arm only looks at rows the walk left
/// at `i12 == 0`, the walk's copy could OVERRIDE its refusal. Now there is one
/// implementation and one site.
///
/// THE THREE TERMS, each with the witness that keeps it:
///
///   * BOTH SOURCE-EDGE ENDPOINTS INCLUDED MEANS THERE IS NO CHORD.
///     `TwoSidedWinding` derives the outside as `wMinus - 1`, so running onto a
///     coincident SAME-FACING partner raises the DERIVED outside by one where
///     the true outside never moves, and the walk's threshold test fires on
///     that derived step whether or not a chord exists. `i03[v] != 0` is
///     `Plus(v) == 0` (`shared.h`'s `Include` paragraph), so both endpoints
///     included says the walk starts and finishes at derived-outside 0: every
///     excursion is entered AND left, the edge dips through the partner's
///     footprint and comes back out with both its own endpoints still on the
///     plain boundary, and nothing there is an output vertex. Where an endpoint
///     is EXCLUDED the edge RUNS INTO the overlap and STOPS, so the chord has a
///     real end at that vertex. Deleting this term is invisible to the whole
///     ledger and reds `MirrorStep.TheVariableIsTwoMeetingContactsNotOne`.
///   * SAME-FACING. Two sheets coincident and facing the same way never fuse,
///     so their overlap's boundary is a chord. (An ANTI-PARALLEL contact was
///     the coplanar fuse's, which is deleted.) The dot is `SourceNormal`
///     against `SourceNormal` - not a new numeric authority - and it SUBSUMES
///     `CoplanarContactFace`, which needs an
///     anti-parallel contact and so cannot be true where this dot is positive.
///     `dyadic.86`'s seven guard-reaching in-plane rows all read `-16` here and
///     are all correctly dropped; `random.pile.28`'s six read `+16` and are all
///     correctly retained.
///   * THE CLIP MUST NOT RUN ALONG A HALFEDGE OF THE PIERCED FACE. Where it
///     does, the tile boundary is that face's own rim rather than a chord
///     through it.
///
/// *** IT ASKS THE FACE THAT LIES IN THE PLANE, NOT THE FACE THAT OWNS THE
/// HALFEDGE, AND IT ASKS BOTH OF THEM RATHER THAN THE LAST ONE. *** A
/// same-facing contact's chord can run along a RIM edge whose OWNING face is
/// the perpendicular wall, where a dot about `he / 3` is exactly ZERO and
/// `<= 0.0` throws the row out of the class it belongs to (`cru-reflex-step`
/// found that, `cru-step-authority` measured it on `dyadic.11`). So the
/// candidates are `EdgeFacesInFacePlane`'s own halfedges.
///
/// THE `any` IS WHAT MAKES IT NUMBERING-INVARIANT, and it is a correction of
/// the arm this replaces. That arm read `InPlaneIncidence::Last()`, which is
/// `he[count - 1]` over the ordered pair `(edge, Pair(edge))` - so a
/// renumbering that puts the row on the OTHER halfedge of one physical edge
/// asks the dot about the OTHER triangle. At count two both faces are in the
/// plane, and two coplanar triangles sharing a halfedge in a consistently
/// oriented complex have the SAME normal,
/// so they cannot disagree about the sign - but they are DIFFERENT rounded
/// cross products of DIFFERENT corners, so one of them can read an exact zero
/// where the other reads positive. `any` is commutative, hence a function of
/// the unordered pair rather than of the spelling, and it takes the informative
/// reading where the other is `SourceNormal`'s rounded zero.
///
/// COUNT ZERO ANSWERS FALSE, and that is a scope correction rather than a
/// spelling one. The arm this replaces fell back to `he`'s OWN face there - but
/// count zero means the carrier lies in the pierced plane while NEITHER of the
/// edge's faces does, so there is no coplanar sheet for "same-facing" to be
/// about, and the two faces of a crease are not coplanar with each other, so
/// `he` and `Pair(he)` name genuinely different normals. Asking either is
/// asking the numbering. It is the same class
/// `WindingStepAlongSourceEdge` already calls a DECLARED GAP at
/// `coplanarFaces == 0` (`ACreaseInThePiercedPlaneIsADeclaredGap`), and a
/// declared gap answering "no chord" keeps the gap where it is.
///
/// BINARY64, a fixed number of operations, no band and no chosen epsilon: two
/// integer reads of `i03`, `EdgeFacesInFacePlane`'s three exact heights per
/// candidate face, `InPlaneSegment::alongHalfedge` (which the caller's clip
/// already carries), and at most two `SourceNormal` dots against exact zero. It
/// inherits `SourceNormal`'s named corner-order limit, and every `<= 0` /
/// `false` direction is the one that keeps the row out of the class.
bool InPlaneChordBoundsTheOutput(const Manifold::Impl& in, int he, int face,
                                 const InPlaneSegment& seg,
                                 const Vec<int>& i03) {
  if (i03[in.halfedge_.Start(he)] != 0 && i03[in.halfedge_.End(he)] != 0)
    return false;
  if (seg.AlongRim()) return false;
  return HasSameFacingInPlaneSourceFace(in, he, face);
}

using SegmentEndReceipt =
    std::pair<std::pair<int, int>, std::array<uint64_t, 3>>;

void ChargeSharedVertexSegmentEnds(
    const Manifold::Impl& in, const SelfParts& parts,
    std::map<std::pair<int, int>, int>& pointsOnSegment,
    const std::set<SegmentEndReceipt>& deliveredSegmentEnds,
    const CoplanarFusion& fusion,
    const std::set<std::pair<int, int>>& cornerPieceDropped,
    std::vector<SharedVertexSegmentEnd>* charged);

namespace {
// WHERE TWO OF THE MESH'S OWN SHEETS CROSS AT ONE OF ITS VERTICES, read off
// the crossing list and the connectivity and nothing else.
//
// THE STATEMENT. A transverse record names a source edge, its two faces, and
// a pierced face. When the pierced face and one of the edge's faces CORNER ONE
// VERTEX (by index), their two planes meet in a line through that vertex, and
// the vertex is an END of that face pair's intersection segment: a
// nondegenerate triangle's vertex cone cannot contain both directions of the
// line (the argument `ChargeSharedVertexSegmentEnds` states). The record says
// the segment exists, so the two sheets cross AT the vertex.
//
// WHY THE VERTEX NEEDS SAYING. The move cannot separate a vertex from itself -
// one index, one moved position - so `DistinctSourcePairs::Admit` gives no
// pair through it a record and the crossings at it are recorded nowhere. Its
// one label (`LabelSides`' `wMinus`) is then one number for a star whose
// sectors lie on different sides of the other sheet, and for some of its edges
// it is not the winding just past the vertex. MEASURED at the 34-triangle
// witness (`EdgeTouch.*`, a slab under two columns that touch along an edge,
// one vertex at the foot of both corner edges): the vertex reads 1, right for
// the slab's edges, while both corner edges leave it INSIDE the other column,
// where the winding is 2.
//
// THE TWO POPULATIONS. MEANT: that vertex, and `TruthSolid(nest.plus.cross)`'s
// `(3,3,2)` - the foot of two collinear corner edges of one solid touching
// itself along an edge. LEFT ALONE: every vertex no record's two faces share,
// which is every vertex of every input whose parts are disjoint shells, since
// `Admit` rejects a pair sharing an index and a record's faces then share
// nothing. IN-PLANE records are left out: the cone argument is about two
// faces whose planes differ, and an edge lying in the pierced face's plane is
// not that.
Vec<char> VerticesWhereSheetsCross(const Manifold::Impl& in,
                                   const Intersections& selfX) {
  Vec<char> out(in.NumVert(), 0);
  for (const std::array<int, 2>& row : selfX.p1q2) {
    const int he = row[0];
    const int face = row[1];
    if (EdgeInFacePlane(in, he, face)) continue;
    for (const int own : {he / 3, in.halfedge_.Pair(he) / 3})
      for (const int c : {0, 1, 2})
        for (const int d : {0, 1, 2})
          if (in.halfedge_.Start(3 * face + c) ==
              in.halfedge_.Start(3 * own + d))
            out[in.halfedge_.Start(3 * face + c)] = 1;
  }
  return out;
}

// WHAT EACH EDGE'S LABEL ADDS TO ITS VERTEX'S, at a vertex where two of the
// mesh's own faces cross (`VerticesWhereSheetsCross`). Empty when no vertex
// needs one.
//
// THE RULE. Two edges next to each other around `v` bound one face `f`. The
// winding just past `v` changes between them only where another face `g` of
// `v` crosses `f` there, along a ray from `v`. That ray leaves one of the two
// faces first, through the edge opposite `v`, and the kernels record that
// crossing. If it is `f`'s edge `p -> q`, going from edge `v-p` to `v-q` is
// going from `p` to `q`: the same side change across `g`, so the record's own
// step. If it is `g`'s, the two sheets swap roles and the step changes sign,
// as `det(a, d, b) = -det(b, d, a)` for the ray `d` and the two faces'
// directions `a` and `b` across it. So this reads the steps the edge walk
// already has, and connectivity. No position, no arithmetic, no tolerance.
//
// A record of an edge lying in the pierced face's plane counts like any other:
// the edge walk counts it, so a corner that skipped it would disagree with the
// walk (MEASURED: `PartialOpposedFuse.TheTiltedReadingIsRecorded`).
//
// Each record adds a step to one face and takes it from another. Where both
// are in one fan the steps around it sum to zero whatever they are, so the
// assert says only that no crossing joins two fans of one vertex. The check on
// the steps themselves is a loop around each face, edges and corners, and that
// is not asserted because of the first case below.
//
// NOT COVERED. A record of an edge that itself ends at `v`, on a face that
// also corners there (`CoplanarContactAdmission` admits it at a flush contact):
// the walk counts its step on the edge and no corner answers it. MEASURED at
// the renumbered tilted pinch, which fails, and at
// `EdgeTouch.ATopSplitAtItsMidpointBesideTwoContactsResolvesExactly`, which
// resolves. A ray that leaves both faces through one point (an edge-pair
// event) has no ordinary record. A second fan at one vertex keeps the vertex's
// own label, as nothing recorded says how the two fans differ.
//
// CHECKED test-side against solid angles at all 184 face corners of such
// vertices on eight inputs (`.claude/lane-reports/sharedcorner/corner.py`).
Vec<int> CornerOffsets(const Manifold::Impl& in, const Intersections& selfX,
                       const Vec<int>& net, const Vec<char>& sheetsCross) {
  Vec<int> offset;
  // Per halfedge `v -> p` of face `(v, p, q)`: the change from `v-p` to `v-q`.
  std::map<int, int> step;
  const auto cornerAt = [&in](int face, int v) {
    for (const int c : {0, 1, 2})
      if (in.halfedge_.Start(3 * face + c) == v) return 3 * face + c;
    return -1;
  };
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int edge = selfX.p1q2[k][0];
    const int pierced = selfX.p1q2[k][1];
    for (const int h : {edge, in.halfedge_.Pair(edge)}) {
      const int opposite = NextHalfedge(NextHalfedge(h));
      if (!sheetsCross[in.halfedge_.Start(opposite)]) continue;
      const int across = cornerAt(pierced, in.halfedge_.Start(opposite));
      if (across < 0) continue;
      const int along = h == edge ? -net[k] : net[k];
      step[opposite] += along;
      step[across] -= along;
    }
  }
  std::vector<char> seen(in.NumVert(), 0);
  for (const auto& entry : step) {
    const int first = entry.first;
    const int v = in.halfedge_.Start(first);
    if (seen[v]) continue;
    seen[v] = 1;
    int sum = 0;
    int h = first;
    do {
      if (sum != 0) {
        if (offset.empty()) offset.resize(in.halfedge_.size(), 0);
        offset[h] = sum;
      }
      const auto found = step.find(h);
      if (found != step.end()) sum += found->second;
      h = in.halfedge_.Pair(NextHalfedge(NextHalfedge(h)));
    } while (h != first);
    DEBUG_ASSERT(sum == 0, logicErr,
                 "two faces that cross at a vertex are in one fan of it");
  }
  return offset;
}

// THE ONE-PASS OPERATOR, asked for `{w >= level}`. `RemoveOverlaps3D` below
// is this at `level == 1` for an input of one or two parts, and the join of
// per-part answers of this for three or more. Every site in this pass that
// encodes the threshold reads `level`. The list is at `Include` in
// `shared.h`, and the pass at `level == 1` is the operator as it was, token
// for token at every site.
Manifold::Impl RemoveOverlapsPass(const Manifold::Impl& in, int level,
                                  ExecutionContext::Impl* ctx, bool* resolved
#ifdef MANIFOLD_DEBUG
                                  ,
                                  ParityTally* tally, OpenFaceBagCount* openBags
#endif
) {
  ZoneScoped;
  DEBUG_ASSERT(level >= 1, logicErr,
               "the one-pass operator bounds `{w >= level}` for a level of at "
               "least 1");
  // THE RECEIPT. `NoError` cannot separate the two successful outcomes - both
  // return a valid closed complex - so the caller is told which one it got.
  // Left FALSE on every path that does not reach a resolved result, including
  // cancellation and the rejected domain, and written only at the returns that
  // actually publish one. See remove_overlaps3.h for the contract.
  //
  // WHAT THIS FLAG IS: THE AND OF ELEVEN NAMED ASSERTIONS, and they are the
  // COMPLETE LIST of ways this flag can be false. Nothing else can clear it -
  // the status, domain and cancellation routes return without publishing at
  // all, and they are errors rather than failed assertions; the DOUBLED-SHEET
  // assertion is debug-only and is described where it lives. In evaluation
  // order, with the site that decides each:
  //
  //   kEdgeWalkArrives                (5.2, below)  logicErr
  //   kTriplePointOnAllThreeSegments  SelfTriplePoints  topologyErr
  //   kTriplePointRetentionAgrees     SelfTriplePoints  logicErr
  //   kSegmentWalkArrives             SelfTriplePoints  logicErr
  //   kCoincidentSheet                (5.7b, below) geometryErr
  //   kSourceEdgeParity               (6, below)    topologyErr
  //   kFacePairSegmentParity          (6, below)    topologyErr
  //   kWholeEdgeInclusion             (6, below)    topologyErr
  //   kFacePolygonSlots               (6, below)    topologyErr
  //   kFaceBagsCloseIntoCycles        (assembly)    logicErr
  //   kOutputNotEmpty                 (13, publish) geometryErr
  //   ---- and the doubled-sheet one, which is NOT part of this flag ----
  //   kOutputDoubledSheet             (12, publish) geometryErr
  //
  // TWO CHANGED ON 2026-08-24 (`cru-claude-coincident`). `kCoincidentSheet`
  // MOVED from step (3.5) to (5.7b) and its condition NARROWED from "the input
  // contains an exactly coincident same-facing stack" to "a stack member was
  // not adjudicated", because the ones that can be adjudicated now are.
  // `kOutputNotEmpty` is NEW and it is the thing the old (3.5) decline was
  // incidentally standing in front of.
  //
  // A TWELFTH, `kCoincidentContactRemoved`, asked the doubled-sheet question
  // of the coplanar fuse's stood-down contacts. It was deleted with the fuse
  // (`cru-claude-landmove`). `kOutputDoubledSheet` is debug-only, so a release
  // caller has no branch on a published doubled sheet.
  //
  // Each of the ELEVEN is a `DEBUG_ASSERT` at its own site as well as a branch,
  // so a `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` build THROWS at the FIRST one
  // that fails and names it, while release runs every branch and publishes the
  // input's own solid. That is NOT the `zero raw throw` ban: `DEBUG_ASSERT` is
  // the library's own mechanism and expands to NOTHING outside that build
  // (`include/manifold/optional_assert.h:66`), so nothing shipped throws and
  // release behaviour is unchanged by any of them. Assertions are INERT BY
  // DEFAULT - `MANIFOLD_ASSERT` is OFF (`CMakeLists.txt:41`) - so the
  // ENFORCEMENT here is the branch; the assertion is what makes the failure
  // NAMED and STOPPED AT ITS FIRST SITE for anyone debugging.
  //
  // In Release the last five are reached only when the first five all held.
  // A debug caller requesting `ParityTally` can continue through the two parity
  // checks after an earlier failure for diagnosis; the final three remain
  // gated by `wasConsistent`.
  //
  // THESE NAMES ARE FOR DISSECTING ONE INPUT. THEY ARE NOT A QUEUE AND THEY DO
  // NOT RANK ANYTHING (owner, 2026-08-09). Counting how many inputs fail a
  // given assertion measures CASCADE, not severity: one bug can make one
  // assertion fail on many inputs or make many assertions fail on one, and the
  // number reads the same either way. The only honest measure is per-input
  // PASS OR FAIL, which is `test/b3_pose_ledger.txt`, one bit per input.
  // A target gets picked by dissecting a single failing input that has a twin
  // or another witness to narrow the explanation space; these names then say
  // WHERE to look once you are already inside it.
  // AND `kOutputDoubledSheet` IS NOT ONE OF THEM, DELIBERATELY. At `publish`
  // below it asks a question of the OUTPUT rather than of the working state, it
  // is a `DEBUG_ASSERT` and NOTHING ELSE - it does not touch `consistent` and
  // it does not touch this receipt. So the flag stays the AND of the ELEVEN
  // above in every build, which is what keeps release behaviour byte-for-byte
  // what it was; see the assertion's own comment for why the shipped path
  // cannot afford to run it.
  //
  // AND FOUR FURTHER NAMED ASSERTIONS IN THIS FILE ARE NOT ON THE LIST EITHER,
  // said here because the list above reads as complete and is complete only
  // about the RECEIPT. `kWholeEdgeCopiesHaveBothEnds`, `kFaceBagFillsExactly`,
  // `kRetainedRowHasASense` and `kCoincidentSurvivorIsExposed` are internal
  // `DEBUG_ASSERT`s about this pass's own bookkeeping; none writes
  // `consistent = false`, so none can make a caller's receipt read false.
  // **`kCoincidentSurvivorIsExposed` IS REACHED** - it is the first raise on
  // eight poses of the committed ledger: `dyadic.132`, `.366`, `.372`, `.378`,
  // `retess.dyadic.63.s1`, `.63.s2`, `.147.s1` and `.231.s2`.
  //
  // AND IT IS NOT THE `kFaceBagsCloseIntoCycles` DEFECT A SECOND TIME. This
  // paragraph said it was, for one day, and the claim is corrected at the
  // MECHANISM rather than deleted (`cru-claude-survivorarm`, 2026-09-08). The
  // defect that block records is a predicate the shipped path ALREADY COMPUTES
  // with only the branch missing beside the assert, and its cost was a Release
  // SEGFAULT inside `Face2Tri` on `dyadic.360`. **This one computes nothing
  // outside `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT`** - the class vector, the
  // sort, the `exposed` lambda and the assert are all inside the `#if` - so
  // there is no live value for a release arm to write. That is
  // `kFaceBagFillsExactly`'s shape, and THAT block states the criterion this
  // file separates the two classes by: a diagnostic loop that costs work goes
  // inside the `#if` rather than relying on the macro alone, because
  // `MANIFOLD_ASSERT` is OFF by default and the loop would otherwise be dead
  // cost on the shipped path.
  //
  // WHAT THE RECEIPT DOES AT THOSE EIGHT, MEASURED RATHER THAN INFERRED.
  // Suppressing only the raise, in one binary, relocates all eight to
  // **`kSourceEdgeParity`**, which is on the list above and live in every
  // build. `DyadicFirst.OddSets` in a `MANIFOLD_DEBUG` build with assertions
  // OFF - where both parity accounts are visible instead of the first hiding
  // the second - shows every one of the eight carrying a non-empty odd
  // source-edge list AND a non-empty odd face-pair list, so TWO of the eleven
  // fail at each. In Release all eight publish the input republished, at the
  // same triangle and vertex count and the input's own volume, `IsManifold`
  // and `Is2Manifold`, with `resolved == false`; and the whole-ledger sweep is
  // byte-identical between Release and `MANIFOLD_DEBUG`/no-assert.
  // **THAT IS STILL A CORPUS FACT AND NOT A THEOREM**: a pose that raised this
  // and satisfied every one of the eleven would read `fail` under assertions
  // and `ok` in release, and nothing here forbids one. It is the same open gap
  // the other three internal assertions carry, and the reason it stays open is
  // the owner's standing ruling that release trusts between layers - whose
  // carve-out is our OUTPUT being valid input to the next layer, which an open
  // face bag violates and a mis-filed survivor does not.
  // The seventeen names are enumerated against the test tree's own inventory by
  // `.claude/scripts/assertion-inventory-drift.sh`.
  bool consistent = true;
  if (resolved) *resolved = false;
#ifdef MANIFOLD_DEBUG
  // NOT COMPUTED IS THE STARTING STATE, AND IT IS SET HERE RATHER THAN AT THE
  // COUNT so that EVERY early return leaves it. `ParityTally` is a
  // `std::optional` precisely because an empty list and an absent count used to
  // read the same, and a `reset()` beside the count would have left the four
  // routes that never reach the count - a non-`NoError` status, the rejected
  // domain, cancellation, the empty mesh - reporting a REUSED object's previous
  // answer. That is the same defect `ec23feb5` fixed on the other route, and
  // the clear has to be at the entry to close both.
  if (tally != nullptr) tally->reset();
  // NO ASSEMBLY RAN is this readout's starting state, for exactly the reason
  // written above `tally->reset()`: every route that returns before the
  // assembly has to leave "not measured" rather than a previous call's number
  // or a zero that reads like a clean bag.
  if (openBags != nullptr) openBags->reset();
#endif
  // FOR (13) BELOW, and it must be declared before `publish` captures it. Set
  // once the winding label exists: does ANY source vertex have material on the
  // minus side of its own sheet. It is the label's own integer, not a second
  // derivation of anything.
  bool anyVertexHasMaterialInside = false;
  const auto publish = [&](Manifold::Impl&& r) -> Manifold::Impl {
    // (12) THE TWELFTH ASSERTION - WE ASK OUR OWN QUESTION OF OUR OWN OUTPUT.
    // Owner ruling, 2026-08-09: "Add a debug-only check at the end that it's
    // not self intersecting (run the check again), assert if not. Treat as
    // failure."
    //
    // WHERE THE CONTRACT COMES FROM, and this one is a CONTRACT rather than a
    // pin of today's behaviour: `remove_overlaps3.h` promises that
    // `*resolved == true` means "the operator DID THE WORK - the result
    // encloses the input's `{w >= 1}` solid with the overlap removed". Two
    // faces of the emitted surface lying in one plane and overlapping in
    // positive area ARE an overlap that was not removed, so the promise is
    // false whenever this fires. It is derived from the header's own words and
    // from nothing the code happens to do today.
    //
    // THE PROMISE WAS FALSE AND NOTHING COULD SEE IT. On
    // `cop.flip.out.{x,y,z,zm}` - two boxes glued face to face - the operator
    // publishes `resolved == true` with both wall faces emitted, TWO
    // components where the truth is ONE. Volume, symmetric difference,
    // `IsManifold` and `Is2Manifold` are all exactly right there because an
    // anti-parallel pair encloses zero volume, and
    // `Manifold::IsSelfIntersecting()` reads FALSE on two exactly coincident
    // cubes (the header records that), so no existing predicate is looking at
    // this class. The receipt was the caller's only signal and it was lying.
    //
    // IT IS DEBUG-ONLY AND THAT IS THE DESIGN, not a hole - release trusts
    // between layers and checks invariants in debug (owner, 2026-08-07). The
    // cost is why it matters here rather than being a stance: this is a whole
    // face-face self traversal of the OUTPUT, the same shape as the deleted
    // step (7) arm at 67.47 ms of a 243.93 ms operator at 99,856 faces. A
    // `DEBUG_ASSERT` does not evaluate its condition at all outside a
    // `MANIFOLD_DEBUG` + `MANIFOLD_ASSERT` build (`optional_assert.h:66`), so
    // the call is not merely unused there - it is not compiled.
    //
    // IT CANNOT FIRE ON A FAILED RECEIPT, so it needs no `consistent` guard:
    // in the only builds where it is live the eleven receipt checks THROW at
    // their own sites, so reaching this line means all eleven held. Where they
    // are inert this line is not compiled either. The guard would be dead code
    // in both configurations.
    //
    // AN ASSERTION THAT CAN FIRE ON A CORRECT INPUT IS A HAZARD, and this
    // predicate has a MEASURED false positive on two valid tetrahedra with
    // coordinates below `2^28`
    // (`ADoubledSheetIsDetectedOnAPairThatIsNotCoplanar`). Three things bound
    // it and none of them is a narrower predicate. The question is asked of OUR
    // OWN OUTPUT, and over every resolved answer of all seven committed
    // families - 1,192 of them - the false-positive count is ZERO
    // (`NoResolvedAnswerCarriesADoubledCoplanarSheet` grades exactly this call
    // on exactly this surface). The tier is TESTS/SANITIZERS and the assertion
    // is inert by default, so a false positive costs a debug red that a lane
    // reads, never a shipped answer. And the honest limit is NAMED, at the
    // header, with its witness - if one is ever measured on a correct output,
    // THAT witness decides whether the assertion narrows, not a precaution
    // taken now.
    DEBUG_ASSERT(!HasCoplanarOverlap(r, SheetFacing::kEither), geometryErr,
                 "kOutputDoubledSheet: the surface being published carries no "
                 "two faces lying in one plane whose interiors overlap in "
                 "positive area - the overlap this operator promises to have "
                 "removed");
    // THE MATERIAL QUESTION IS DELIBERATELY NOT ONE OF THEM - "does the
    // published surface still enclose the input's own material" IS NOT ASKED
    // HERE. (The count in this paragraph used to be "twelve, and deliberately
    // no thirteenth"; `kOutputNotEmpty` below is a thirteenth and this sentence
    // was never about the count, it is about WHICH question is excluded.)
    //
    // OWNER RULING, 2026-08-10: "`LosesInputMaterial` doesn't sound like a
    // possible assertion to write. We jockey vertices too much for it to always
    // hold true. I would consider just removing it from the operator but then
    // adding it as a test we check, but with a tolerance that may be per test."
    // It was a `DEBUG_ASSERT` for one day, a `verbose` diagnostic for an hour,
    // and it is now GONE from this function in every configuration.
    //
    // THE REASON IS IN THE TAIL. `outR.RemoveDegenerates` (upstream's
    // replacement for `SimplifyTopology`, #1790) collapses every edge shorter
    // than the emitted mesh's own `epsilon_` (#1836 removed `tolerance_`), so
    // an output that drops material thinner than that band is this library
    // working as designed, not a defect. An unconditional containment claim was
    // therefore never an invariant of this operator, and no narrowing rescues
    // it as an assertion: the question only becomes answerable once a CALLER
    // states the band it will accept, which a shipped assertion cannot do.
    //
    // WHERE THE OBLIGATION LIVES NOW, because deleting a check must not retire
    // it ([[deleting-a-token-does-not-retire-its-obligation]]).
    // `manifold::LosesInputMaterial(in, out, tolerance)` (boolean3.h) is still
    // a public predicate and it now takes that band as an argument.
    // `NoResolvedAnswerLosesTheInputsMaterial` walks every resolved answer of
    // the seven committed families through it, and
    // `b3pose::OutputLosesInputMaterial` makes a losing answer a failing ledger
    // row at both ledger writers. Neither ever went through this line, so what
    // was deleted is a cost and a false raise, not the enforcement.
    //
    // AND IT IS NOT CHEAP, which is the second reason a `verbose`-guarded
    // survivor was not good enough. Release, `MANIFOLD_PAR=OFF`, sphere
    // refinement family of ONE shape: 22.25 ms at 12,800 faces, 98.72 at
    // 49,928, 219.10 at 100,352 - 2.6x to 3.2x `kOutputDoubledSheet` at the
    // same sizes, and slightly super-linear, because it is two collider
    // traversals plus a sort per line. At 100k faces that is comparable to a
    // whole clean-sphere operator run.
    //
    // WHAT THE RECEIPT CHECKS CANNOT SEE IS STILL TRUE AND IS STILL THE
    // POINT. Most of them test a DIFFERENCE, so a defect that is CONSTANT over
    // a component is invisible to all of them at once -
    // `test/b3_ring_dissect_test.cpp` is
    // four bars in a flush ring, two of them dropped whole, volume 48 against a
    // truth of 64, `resolved == true` and every assertion silent. That is a
    // structural gap in this list, and it is closed in TESTS.
    // (13) THE THIRTEENTH ASSERTION, AND UNLIKE THE TWELFTH IT IS PART OF
    // `consistent` AND THEREFORE LIVE IN RELEASE. A non-empty input must not
    // leave here as a surface with no faces at all.
    //
    // WHY IT EXISTS, measured rather than supposed. `cru-claude-minrepro`
    // neutralised step (3.5)'s decline in ONE Release binary and got
    // `resolved == true` with an EMPTY MESH on two coincident tetrahedra, with
    // NOT ONE of the then-twelve sites firing - the only thing that noticed was
    // a TEST-SIDE material check with no caller in `src/`. That decline is now
    // gone, replaced by an answer, so the thing it was incidentally standing in
    // front of needs its own name. **A pass that comes from removing the guard
    // that was doing the catching is not a pass.**
    //
    // IT IS A WELL-FORMEDNESS TEST AND NOT AN ORACLE (owner, 2026-08-01:
    // "verify minimal obvious things"). It re-derives nothing, calls none of
    // the machinery under test, and cannot fail the same way any of it fails -
    // it compares two triangle counts. That is why it belongs in `consistent`
    // where the expensive geometric twelfth does not: a `DEBUG_ASSERT` alone
    // would be INERT in the default build, which is exactly the configuration
    // the empty answer was measured in.
    //
    // *** THE FALSIFIER WAS PREDICTED AND THEN MEASURED IN THE SAME HOUR, SO
    // THE CONDITION IS NARROWER THAN "EMPTY OUT OF NON-EMPTY". *** The first
    // spelling of this check was exactly that, with a comment guessing that an
    // input whose `{w >= 1}` is genuinely empty - every shell inverted - would
    // be the witness that decides whether it narrows. It is, and it was already
    // COMMITTED: `RemoveOverlaps3.ALoneInvertedShellEnclosesNothing` runs a
    // reversed `Cube(2)`, whose every point has winding 0 or -1, and pins
    // `resolved == true` with an EMPTY output as the RIGHT answer. The wide
    // spelling turned that correct answer into a failed assertion.
    //
    // SO THE QUESTION IS NOT "IS THE OUTPUT EMPTY", IT IS "WAS THERE ANYTHING
    // TO BOUND". `anyVertexHasMaterialInside` is `wMinus >= 1` at some source
    // vertex - the label saying material lies on the minus side of some sheet.
    // The inverted cube reads 0 at every vertex and does not fire; two
    // coincident tetrahedra read 2 at all eight and would. It re-derives
    // nothing: it is a comparison against 1 on the integer `LabelSides` already
    // published and `i03` is already built from.
    const bool annihilated = !in.IsEmpty() && in.NumTri() > 0 &&
                             r.NumTri() == 0 && anyVertexHasMaterialInside;
    DEBUG_ASSERT(!annihilated, geometryErr,
                 "kOutputNotEmpty: a non-empty input does not leave the "
                 "operator as a surface with no faces");
    if (annihilated) consistent = false;
    if (resolved) *resolved = consistent;
    return std::move(r);
  };
  // Invariant, inherited from this file: every ctx-passing parallel op is
  // followed by IsCancelled so partial output never feeds an unconditional
  // downstream consumer. Unlike `Result` these are plain checks - this entry
  // point publishes no progress phases (see remove_overlaps3.h).
  const auto cancelled = []() {
    auto impl = Manifold::Impl();
    impl.status_ = Manifold::Error::Cancelled;
    return impl;
  };

  if (in.status_ != Manifold::Error::NoError) {
    auto impl = Manifold::Impl();
    impl.status_ = in.status_;
    return impl;
  }
  // ENTRY GUARD - the declared input domain. Rejected AT ENTRY, beside the
  // status check, so the operator is total on everything it admits. No entry
  // point existed to hold this contract before this one.
  if (!InDeclaredInputDomain(in)) {
    auto impl = Manifold::Impl();
    impl.status_ = Manifold::Error::InvalidConstruction;
    return impl;
  }
  if (in.IsEmpty()) {
    Manifold::Impl none;
    none.relPrecision_ = in.relPrecision_;
    return publish(std::move(none));
  }
  if (IsCancelled(ctx)) return cancelled();

  // (3.5) COINCIDENT SHEETS - THE EXACT-COINCIDENCE PARTITION OF THE FACES.
  // Two faces on the same three points with the same orientation are one sheet
  // of the output counted twice, and the winding label alone cannot describe
  // them. The partition is computed HERE, before anything else, because a
  // coincident stack produces NO CROSSINGS AT ALL, so nothing downstream that
  // keys off the arrangement is looking at it.
  //
  // THIS USED TO DECLINE HERE AND IT NO LONGER DOES. The old branch cleared
  // `consistent` on the mere EXISTENCE of a stack, and its own paragraph said
  // plainly that this was "the strictly-better of two bad outcomes" rather than
  // a solution - `cru-claude-minrepro` measured the other outcome as an EMPTY
  // MESH reported as `resolved == true`, with none of the then-twelve
  // consistency sites firing. What replaces it is an ANSWER:
  // `ProtoFaceBitRetention`'s coincident-stack arm keeps exactly one member of
  // each stack, and `kCoincidentSheet` has moved to step (5.7b) where it
  // reports only the members that arm could not take.
  //
  // WHAT THE ANSWER IS, IN ONE LINE, because the argument belongs at the arm:
  // `keep = [w == 1]` is `Include(w - 1, w)`, and the substitution `wPlus =
  // wMinus - 1` inside it assumes ONE sheet through the point. At a stack of
  // `m` the true gap is `m` (`shared.h`'s multiplicity identity, THE DECLARED
  // GAP there), so the question is `Include(w - m, w)` and the doubled tet's
  // `Include(0, 2) == 1` retains the sheet that `[2 == 1]` dropped. Exactly one
  // member is emitted; `CoincidentSheetGroups` says why a numbering picks it.
  //
  // THE MINIMAL REPRODUCING INPUT IS EIGHT TRIANGLES - two exactly coincident
  // `Manifold::Tetrahedron()`s, ZERO crossings, committed with its controls and
  // its reduction as `test/b3_minrepro_dissect_test.cpp`. It is also the
  // FEWEST-CROSSING failing pose of the whole committed ledger, which is the
  // reading to carry: this class owns the smallest self-intersection scale
  // there is, and 24 faces carrying 40 crossings resolve exactly where these 8
  // carrying none do not.
  //
  // The parts the move takes, and their ranks - the same call `SelfIntersect12`
  // makes. The partition and the tie readers below take them from here.
  const SelfParts moveParts = SelfMoveParts(in);
  const CoincidentSheets coincidentStacks =
      CoincidentSheetGroups(in, moveParts);
  // The same partition asked a second question: which faces occupy the same
  // three positions as another face, in any order and in any part. Its one
  // reader is `LabelSides`' set-aside step (`samePositionRep` there).
  const CoincidentSheets samePositionFaces =
      CoincidentSheetGroups(in, moveParts, FaceGrouping::kSamePositions);

  // (4) CROSS. `SelfIntersect12` (boolean3.cpp) is `Intersect12_` under the
  // one-operand pair policy: this mesh's own edges against its own faces, both
  // indices in one space. `Intersections` is upstream's own type
  // (boolean3.h) - TARGET-SHAPE 2.1 asks for something "shaped like" it, and a
  // shape identical to an existing type should be that type.
  // `selfX` is cleared, with `i03` and `i12`, if the crossing set turns out
  // not to be self-consistent - see the consistency count below.
  Intersections selfX = SelfIntersect12(in, ctx);
  if (IsCancelled(ctx)) return cancelled();
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // INTERMEDIATE ORACLE - AN IN-PLANE ROW IS ONE PIERCE OF THE MOVED FACE
  // (`cru-fable-oracles-r1`, RESTATED for the move by `cru-claude-landmove`,
  // owner ruling 2026-10-24). This grades the PRODUCER'S HANDOFF, so it runs
  // here, before `OnePointPerEdgeAndPlane` rewrites `v12`.
  //
  // WHAT THE MOVE GUARANTEES. A row whose edge lies in the face's INPUT plane
  // (`SegmentInTrianglePlane` on source coordinates) exists only because
  // `Kernel12` found the MOVED edge piercing the MOVED face: the one-mesh move
  // (`Moved::Self`) displaces every vertex, and the kernels decide every tie by
  // the moved configuration, so in that configuration the edge's two ends are
  // strictly on opposite sides of the face and the crossing is one transversal
  // pierce. That is exactly `|x12| == 1` with a finite point, which is what is
  // asserted. Nothing is guaranteed about the UNMOVED clip: the move turns a
  // zero-length touch along the plane into a pierce, so the input-plane clip
  // can be empty, and the kernel builds the point from shadow events, not from
  // the clip's ends.
  //
  // WHAT IT REPLACES, and why each part was false under the move. It asserted
  // (1) a positive-length clip, (2) a carried point equal to a clip end, and
  // (3) on a flat edge the constructed clip end. All three were rules of the
  // one-operand kernel's in-plane block, which is deleted; upstream's
  // `Kernel12` has no such rule. MEASURED on the corpus: (1) raised on
  // `gyroid.self` and on 18 `antidiag` answers' second pass; with it gone, (2)
  // would fire on three `gyroid.self` rows and (3) on one.
  //
  // TIER: `DEBUG_ASSERT` inside a `MANIFOLD_DEBUG && MANIFOLD_ASSERT` block.
  // Release and DEBUG/no-assert compile this to nothing.
  for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
    const int oEdge = selfX.p1q2[k][0];
    const int oFace = selfX.p1q2[k][1];
    if (!SegmentInTrianglePlane(in.vertPos_[in.halfedge_.Start(oEdge)],
                                in.vertPos_[in.halfedge_.End(oEdge)],
                                in.vertPos_[in.halfedge_.Start(3 * oFace)],
                                in.vertPos_[in.halfedge_.Start(3 * oFace + 1)],
                                in.vertPos_[in.halfedge_.Start(3 * oFace + 2)]))
      continue;
    DEBUG_ASSERT(
        std::abs(selfX.x12[k]) == 1 && std::isfinite(selfX.v12[k].x) &&
            std::isfinite(selfX.v12[k].y) && std::isfinite(selfX.v12[k].z),
        logicErr,
        "intermediate oracle: an in-plane row is not one pierce of the "
        "moved face");
  }
#endif
  // (4.1) ONE TRANSVERSE EDGE, ONE PLANE, ONE POINT. `Kernel12` builds a
  // crossing point from the PIERCED FACE'S OWN boundary events, so two faces
  // of ONE plane pierced by ONE transverse edge - which is one point by
  // theorem - can commit different bits. This is the ratified design's F3
  // crux and it runs FIRST, before anything reads a position: `PositionBits`
  // groups by raw bits and every consumer of that grouping below needs the
  // canonical value. See `OnePointPerEdgeAndPlane`.
  // Its classes are PUBLISHED through three downstream uses. The
  // `anyCoincidentClass` read gates `CoincidentSheetOrder`,
  // `OrderCoincidentSheets` orders each stack, and the debug aggregation check
  // groups by the same labels. That relation is this pass's own
  // (`SURVIVOR-CHOICE-DESIGN.md` 3.1), so none of those sites recomputes it.
  std::vector<int> planeClass;
  selfX = OnePointPerEdgeAndPlane(in, std::move(selfX), &planeClass);
  // (4.15) TWO RECIPROCAL ORDINARY SPELLINGS, ONE POINT. The producer has
  // already certified the two physical source edges and published only their
  // integer key. Reuse one EXISTING ordinary construction here, after (4.1)
  // reconciles edge-plane classes and before any position-bit consumer. See
  // `ReuseOrdinaryEdgePairPositions`.
  selfX = ReuseOrdinaryEdgePairPositions(in, std::move(selfX));
  // (4.2) NO GRAZE DEDUP. Every record is the kernel's pierce of the moved
  // face's interior, so no record grazes a moved halfedge and none is a second
  // view of another (`GrazeRecordedOnce`, which kept one of two such views, is
  // deleted with the input-coordinate stratum it read).

  // (5) LABEL. `LabelSides` answers the winding on BOTH sides of the sheet each
  // source vertex sits on (boolean3.cpp, beside `PointWinding`), and `Include`
  // turns that pair into this vertex's entry in `i03` - the same contract
  // upstream's `i03 = c1 + c3*w03` produces for the cross-mesh case, and read
  // by exactly the same consumers below.
  // (4.5) THE WINDING STEP EACH ROW CONTRIBUTES. Computed ONCE and handed to
  // both consumers as an argument - the label's propagation here and the walk
  // below - because they ask ONE question and used to answer it twice off
  // `selfX.x12`, which is a different number on an in-plane row. See
  // `WindingStepAlongSourceEdge`.
  const EdgeWindingSteps edgeStep = WindingStepAlongSourceEdge(in, selfX);
  // `faceW` is the per-face retention label `LabelSides` now also produces; it
  // is empty only when the caller passes no out-parameter.
  Vec<int> faceW;
  // THE PARTITION'S SECOND CONSUMER, AND IT COSTS NO NEW WORK.
  // `coincidentStacks` is built once at step (3.5) above, unconditionally, and
  // is also handed to `ProtoFaceBitRetention`.
  // Nothing is sorted twice and no pass is added; what changes is that
  // `LabelSides` stops guessing at the own-duplicate question with a rounded
  // dot product when the exact answer is already in hand fifty-seven lines up.
  // See the block comment at `LabelSides` in boolean3.cpp for the three sites
  // it reaches.
  // The vertices whose one label is not every edge's own, read once from the
  // crossing list. Read by `CornerOffsets`, which gives each edge there its
  // own label, by the copy count of an uncut edge (`DuplicateHalfedges` and
  // step 6's `kWholeEdgeInclusion`), and by the fan grouping.
  const Vec<char> sheetsCross = VerticesWhereSheetsCross(in, selfX);
  const TwoSidedWinding sides =
      LabelSides(in, selfX, edgeStep.net, &faceW, &edgeStep.edgePairNet,
                 &coincidentStacks.representative, level,
                 &samePositionFaces.representative,
                 CornerOffsets(in, selfX, edgeStep.net, sheetsCross));
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // THE LABEL'S ADMISSIBLE RANGE, AND IT IS A FUNCTION OF THE INPUT RATHER
  // THAN A CONSTANT. `wMinus[v]` is the winding number of the whole mesh at a
  // point just inside the sheet `v` sits on (`shared.h`), and a winding number
  // is the SIGNED COUNT of crossings of a generic ray from that point to
  // infinity. A ray meets each source triangle at most once, so
  //
  //     -NumTri() <= wMinus[v] <= NumTri()
  //
  // on every input this operator accepts. The same argument bounds the
  // per-face label, which is literally that ray count taken at a face's own
  // interior sample rather than at a source vertex.
  //
  // THE DECLARED INPUT DOMAIN GIVES NO TIGHTER BOUND, AND THAT IS WHY THIS IS
  // `NumTri()` AND NOT A NUMBER. D(E=100) bounds COORDINATES - every vertex
  // finite with `|x| <= 2^100`, rejected at entry beside the NaN gate. It does
  // not bound NESTING: `k` concentric cubes fit inside `|x| <= 2^100` for
  // every `k`, and the winding at the innermost point is exactly `k`. So the
  // admissible range depends on the input's own combinatorics - on how many
  // sheets one ray can cross - and the cheapest sound bound on that is the
  // triangle count. Anything smaller would be a description of the corpus.
  //
  // AND IT IS TWO-SIDED ON PURPOSE. `wMinus >= 0` is NOT a law here. An
  // inward-facing component seeds at 0 (`sheets.outward[k] ? 1 : 0`) and an
  // IMMERSED shell reaches `w < 0` - the case `shared.h`'s `Include`
  // paragraph names as the one where the multiplicity substitution stops being
  // an identity, and the case `ImmersedStack` is built from. A one-sided
  // assert here would pin what today's poses happen to do, not what the input
  // admits.
  //
  // WHAT IT CATCHES, named before it was measured: a label that is not a
  // winding at all. The live route to one is `kFaceLabelAbstain` - `INT_MIN` -
  // which the per-face label carries LEGITIMATELY and the per-vertex label
  // must never carry. `LabelSides` step 5 writes `measured[v]` into
  // `wMinus[v]` behind exactly ONE `!= kFaceLabelAbstain` guard, and past that
  // guard the sentinel is SILENT in `i03` (`wMinus == 1` is merely false) and
  // is SIGNED OVERFLOW at both sites that subtract from the label - the edge
  // walk's seed `sides.wMinus[startVert] - stackM` below, and
  // `CoincidentSheetOrder`'s `sides.wMinus[...] - 1`. So this is a bounds
  // check standing in front of undefined behaviour, not only a tidiness one.
  // The comparison is written as two `<=` rather than `std::abs(...) <=`
  // precisely because `std::abs(INT_MIN)` is itself undefined.
  //
  // WHAT IT MUST LEAVE ALONE: the per-face abstention itself. `faceW[t] ==
  // kFaceLabelAbstain` is the producer saying it has no number, is the one
  // value its consumer must not act on, and is exempted BY NAME rather than by
  // widening the bound until it fits inside.
  //
  // NOT ON THE RECEIPT, DELIBERATELY. This is `kFaceBagFillsExactly`'s class -
  // an internal check on this pass's own bookkeeping - and not one of the
  // eleven named claims the `bool consistent` comment above enumerates. A
  // label outside the range the input admits is OUR defect, not a fact about
  // the caller's mesh, so it must never clear a caller's receipt. It raises
  // UNNAMED for the same reason the uniform-stack oracle directly below does:
  // the named inventory (`.claude/scripts/assertion-inventory-drift.sh`) is
  // the roster of claims a pose can be pinned against, and this is not one.
  DEBUG_ASSERT(sides.wMinus.size() == in.NumVert() &&
                   sides.fromMeasurement.size() == in.NumVert(),
               logicErr,
               "the two-sided winding label is not one entry per source vert");
  DEBUG_ASSERT(faceW.empty() || faceW.size() == in.NumTri(), logicErr,
               "the per-face winding label is not one entry per source face");
  {
    const int labelBound = static_cast<int>(in.NumTri());
    for (size_t v = 0; v < sides.wMinus.size(); ++v)
      DEBUG_ASSERT(
          sides.wMinus[v] >= -labelBound && sides.wMinus[v] <= labelBound,
          logicErr,
          "a source vertex carries a winding label outside the range "
          "the input admits");
    for (size_t t = 0; t < faceW.size(); ++t)
      DEBUG_ASSERT(faceW[t] == kFaceLabelAbstain ||
                       (faceW[t] >= -labelBound && faceW[t] <= labelBound),
                   logicErr,
                   "a source face carries a winding label outside the range "
                   "the input admits");
  }
  // INTERMEDIATE ORACLE - AN EXACT UNIFORM STACK PUBLISHES A MULTIPLE OF ITS
  // MULTIPLICITY. `CoincidentSheetGroups` has already established the premise
  // from stored source positions alone: every oriented source face occurs in
  // one exact same-facing group of the same size `m`. The whole oriented input
  // is therefore `m` copies of one face chain, and winding is linear in that
  // chain. Wherever the per-face producer publishes a number rather than
  // abstaining, that number must be divisible by `m`.
  //
  // This is an exact test of a structural fact of the input. It uses the
  // existing integer coincidence partition and integer label only. It adds no
  // floating-point arithmetic, tolerance, band, snapping, or coordinate-class
  // special case. The global premise is load bearing: a doubled stack inside
  // an unrelated shell can legitimately publish an odd total after that
  // shell's contribution is added.
  if (coincidentStacks.any && !coincidentStacks.multiplicity.empty()) {
    const int m = coincidentStacks.multiplicity[0];
    const bool uniformStack =
        m > 1 && std::all_of(coincidentStacks.multiplicity.begin(),
                             coincidentStacks.multiplicity.end(),
                             [m](int n) { return n == m; });
    if (uniformStack)
      for (size_t t = 0; t < faceW.size(); ++t) {
        const bool uniformStackLabelIsMultiple =
            faceW[t] == kFaceLabelAbstain || faceW[t] % m == 0;
        DEBUG_ASSERT(
            uniformStackLabelIsMultiple, logicErr,
            "intermediate oracle: a uniform exact stack published a face "
            "label not divisible by its structural multiplicity");
      }
  }
#endif
  Vec<int> i03(in.NumVert());
  // `Include(w - 1, w)` IS `[w == 1]`, FOR EVERY `int w`, so this reads
  // `wMinus` alone and the per-vertex consumer depends on no derived value.
  // `(w >= 1) - (w >= 2)` is 1 at `w == 1` and 0 everywhere else, including at
  // `w <= 0` where both terms are 0 - it is an identity on the integers and not
  // an approximation, and `shared.h`'s `Include` paragraph states the same
  // reduction from the other side. Written this way because `Plus(v)` is a
  // PER-VERTEX derivation `wMinus[v] - 1` that asserts exactly one sheet lies
  // between the two flanking cells, which is false at an exactly coincident
  // contact (preamble 8.8579); this call site never needed it.
  transform(countAt(0_uz), countAt(i03.size()), i03.begin(),
            [&sides, level](size_t v) {
              return static_cast<int>(sides.wMinus[v] == level);
            });
  // A vertex whose edges differ is in the output when any of them is. Each
  // edge's own answer is `edgeKept`, read where the vertex's cannot stand for
  // it (`WholeEdgeCopies`).
  Vec<char> edgeKept;
  if (!sides.startOffset.empty()) {
    edgeKept.resize(in.halfedge_.size(), 0);
    for (size_t h = 0; h < in.halfedge_.size(); ++h) {
      edgeKept[h] = sides.At(in.halfedge_, static_cast<int>(h)) == level;
      if (edgeKept[h]) i03[in.halfedge_.Start(h)] = 1;
    }
  }
  // FOR (13): the label's own statement that material exists at all. See the
  // assertion in `publish`, which is the only reader.
  for (size_t v = 0; v < sides.wMinus.size(); ++v)
    if (sides.wMinus[v] >= level) {
      anyVertexHasMaterialInside = true;
      break;
    }
  // WHICH CROSSINGS ARE ON THE BOUNDARY. `Boolean3::Result` includes EVERY
  // crossing with `i12 = c3 * x12`, and it is entitled to: between two simple
  // solids the winding at a crossing goes 0 <-> 1, so every crossing is on the
  // result's boundary. ONE MESH CAN CROSS ITSELF WHERE THE WINDING GOES 2
  // <-> 3. That crossing is BURIED: it must produce no output vertex, no new
  // edge and no slot, and including it leaves an odd number of points on the
  // source edge (measured: three overlapping cubes, 16 of 46 crossings buried,
  // 4 source edges left odd, and `PairUp`'s even-count assertion is what
  // catches it).
  //
  // THE TEST IS ABSOLUTE WINDING ALONG THE SOURCE EDGE, INTEGRATED FROM ITS
  // ENDS. `wPlus` at a vertex is the winding of everything except that vertex's
  // own cone, which is exactly the quantity that steps by one at each crossing
  // of the edge leaving it. So walk the edge: start at `wPlus[startVert]`, step
  // by the crossing's own sign at each crossing in order, and keep a crossing
  // exactly when the step takes the winding across the `{w >= 1}` threshold.
  // Arriving at `wPlus[endVert]` is then a RECONCILIATION the walk owes, not a
  // second derivation of it - it calls none of the machinery it checks.
  //
  // WHY NOT QUERY THE WINDING AT THE CROSSING POINT. That was written first and
  // MEASURED WRONG. `PointWinding(selfX.v12)` should read 2 at every crossing
  // of two sheets, and on two overlapping spheres it reads 2 at 39 of 52, 1 at
  // 10 and 0 at 3 - the crossing point is CONSTRUCTED, so it lands off one or
  // both of the sheets it is supposed to be on, and a winding query at a
  // rounded point on a surface is the rounded-equality hazard in its purest
  // form
  // ([[certified-bounds-not-exact-oracles]]). The walk above never queries a
  // constructed point: every number in it comes from a SOURCE vertex label or a
  // crossing SIGN.
  //
  // THE ONE ROUNDED THING IT DOES USE is the order of the crossings along the
  // edge, `la::dot(position, edgeVec)` - which is `EdgePos::operator<`, the
  // authority `AppendPartialEdges` already orders the same points by, three
  // calls further down. This does not add an ordering authority; it
  // reads the one already there. Replacing it with sign evidence is
  // TARGET-SHAPE decision 2 and belongs to the chunk that owns all four order
  // decisions at once.
  Vec<int> i12(selfX.x12.size(), 0);
  // THE WINDING OF EVERYTHING EXCEPT THE TWO SHEETS MEETING AT EACH CROSSING.
  // The walk below already brackets it - `winding` and `next` are that number
  // and that number plus one, which is why the retention test reads "is it
  // zero" - so recording the low end costs one line and nothing else. It is
  // the SEED the face-pair segment walk needs at a segment's end, and it is
  // the SAME quantity, so no second authority is created.
  Vec<int> windingOutside(selfX.x12.size(), 0);
  EdgePairEvents edgePairState(selfX.edgePair.size());
  // (5.1) WHICH SHEET OF A COINCIDENT STACK IS THE OUTSIDE OF THE PART.
  // Several exactly coincident faces pierced by one source edge are ONE point
  // and several records, and the walk keeps whichever the order puts at the
  // threshold - so with no rule it keeps whatever the list happened to hold.
  // The rule is `CoincidentSheetOrder`: displace every face outward by an
  // infinitesimal ordered by BURIAL DEPTH and cross them in the order the
  // displaced sheets meet the edge. The outermost sheet survives, which is the
  // answer the in-plane records already carry, because both halves now read
  // ONE authority - `LabelSides`' two-sided winding, as the walk's seed on one
  // side and as `depth` on the other.
  //
  // GATED ON THE CROSSING LIST. `planeClass` is `-1` everywhere unless
  // `OnePointPerEdgeAndPlane` found a stack, and then this is not built and
  // the walk below is byte-for-byte the one before the rule.
  const bool anyCoincidentClass = std::any_of(
      planeClass.begin(), planeClass.end(), [](int c) { return c >= 0; });
  const SheetOrder sheets = anyCoincidentClass
                                ? CoincidentSheetOrder(in, sides, moveParts)
                                : SheetOrder{};
  // Each record's place in its source edge's walk, ties included: the order
  // the walk decided. The assembly and the parity count break an exact tie on
  // a source edge by it. -1 for a record no walk reaches.
  std::vector<int> walkRank(selfX.p1q2.size(), -1);
  // The rows `cancelZeroLengthPieces` withdrew, with the sense each had, for
  // the debug check after the delivery below.
  std::vector<std::pair<size_t, int>> cancelledRows;
  {
    struct WalkItem {
      double along;
      bool edgePair;
      size_t index;
      int view;
    };
    std::vector<size_t> order;
    std::vector<size_t> sheetScratch;
    // THE PER-PART COUNT, for the tied runs whose records all pierce ONE other
    // part. Which parts carry a record among their own faces is read once from
    // the crossing list; `partWinding` is built on the first run that asks.
    std::vector<char> partHasOwnRecord(moveParts.count, 0);
    for (const auto& row : selfX.p1q2) {
      const int p = moveParts.rank[in.halfedge_.Start(3 * row[1])];
      if (moveParts.rank[in.halfedge_.Start(row[0])] == p)
        partHasOwnRecord[p] = 1;
    }
    std::optional<SelfPartWinding> partWinding;
    std::vector<WalkItem> partEntries, partExits;
    std::vector<WalkItem> walk;
    // Every change of the inclusion inside the current run, in walk order:
    // `sense` is `inHere - inThere`, so -1 STARTS a kept piece of the edge and
    // +1 ENDS one, and `retained` says the walk wrote it. See
    // `cancelZeroLengthPieces` below.
    struct RunChange {
      bool edgePair;
      size_t index;
      int view;
      int sense;
      bool retained;
    };
    std::vector<RunChange> runChanges;
    std::vector<int> walkEdges;
    walkEdges.reserve(selfX.p1q2.size() + 2 * selfX.edgePair.size());
    for (const auto& row : selfX.p1q2) walkEdges.push_back(row[0]);
    std::vector<std::tuple<int, size_t, int>> pairViews;
    pairViews.reserve(2 * selfX.edgePair.size());
    for (size_t event = 0; event < selfX.edgePair.size(); ++event)
      for (const int view : {0, 1}) {
        const int edge = ForwardEdge(in, selfX.edgePair[event].edges[view]);
        walkEdges.push_back(edge);
        pairViews.push_back({edge, event, view});
      }
    std::sort(walkEdges.begin(), walkEdges.end());
    walkEdges.erase(std::unique(walkEdges.begin(), walkEdges.end()),
                    walkEdges.end());
    std::sort(pairViews.begin(), pairViews.end());
    // WHICH SOURCE EDGES LIE ON A PATCH OF TWO EXACTLY COINCIDENT ANTI-FACING
    // SHEETS. This is the one configuration where the arrival law at the bottom
    // of this loop does not hold, and the WHY is written at that assertion.
    // This is only the mask.
    //
    // THE QUESTION IS ASKED THROUGH THE ADMISSION'S OWN PREDICATE so there is
    // ONE implementation of it. `CoplanarContactFace` certifies that two faces
    // are exactly coincident, face OPPOSITE ways, and are not separated by the
    // source edge's line - so they overlap in positive area. A second spelling
    // here would be a second authority for one decision. `EdgeInFacePlane` is
    // a PREFILTER and nothing more: it is the same exact-height spelling the
    // retention arm below uses for `inPlaneRow`, and it is implied by the
    // certification it guards, because an edge of a face coincident with
    // `face` lies in that face's plane.
    //
    // BOTH HALFEDGE SPELLINGS ARE MARKED because `walkEdges` above is filled
    // from `p1q2[k][0]` for rows and from `ForwardEdge` for edge-pair views, so
    // one physical edge can reach the walk under either spelling. The defect is
    // a fact about the edge, not about which way it is written.
    std::vector<char> onAntiFacingContact(in.halfedge_.size(), 0);
    for (size_t k = 0; k < selfX.p1q2.size(); ++k) {
      const int edge = selfX.p1q2[k][0];
      const int face = selfX.p1q2[k][1];
      if (!EdgeInFacePlane(in, edge, face)) continue;
      for (const int he : {edge, in.halfedge_.Pair(edge)})
        if (CoplanarContactFace(in, he, face)) {
          onAntiFacingContact[edge] = 1;
          onAntiFacingContact[in.halfedge_.Pair(edge)] = 1;
        }
    }
    for (const int edge : walkEdges) {
      const auto first = std::lower_bound(
          selfX.p1q2.begin(), selfX.p1q2.end(),
          std::array<int, 2>{edge, std::numeric_limits<int>::min()});
      const auto last = std::upper_bound(
          selfX.p1q2.begin(), selfX.p1q2.end(),
          std::array<int, 2>{edge, std::numeric_limits<int>::max()});
      const size_t i = static_cast<size_t>(first - selfX.p1q2.begin());
      const size_t j = static_cast<size_t>(last - selfX.p1q2.begin());

      const int startVert = in.halfedge_.Start(edge);
      const int endVert = in.halfedge_.End(edge);
      const vec3 edgeVec = in.vertPos_[endVert] - in.vertPos_[startVert];
      order.resize(j - i);
      std::iota(order.begin(), order.end(), i);
      // ORDERED BY WHERE EACH ROW'S WINDING EVENT IS, which is the row's own
      // carried point for every row but an in-plane clip whose single stepping
      // end is the one the crossing list did not name. The walk below is a
      // PREFIX SUM along the edge, so a step applied anywhere but at its own
      // event makes the running winding wrong on the stretch in between -
      // `EdgeWindingSteps::eventAlongEdge` carries the argument and the
      // witness. The key is computed there, from this same `edgeVec`
      // expression, so the two cannot disagree.
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return edgeStep.eventAlongEdge[a] < edgeStep.eventAlongEdge[b];
      });
      // The tied records of one coincident stack, in the order the displaced
      // sheets meet this edge. Every other record stays where the primary key
      // put it. It takes THE SAME KEY this sort used - a function that blocks
      // records "tied on the primary key" and reads a different key than the
      // sort would see a class split across two blocks.
      if (sheets.Any())
        OrderCoincidentSheets(in, selfX, planeClass, sheets, edgeVec,
                              edgeStep.eventAlongEdge, &order, &sheetScratch);

      // ORDINARY BEFORE KEYED WHEN THE ORDER KEY TIES. Ordinary entries are
      // appended first and this is a stable sort. A row structurally claimed
      // by the keyed event has a zero step, then the one event owns the actual
      // transition and records its outside winding.
      walk.clear();
      for (const size_t k : order)
        walk.push_back({edgeStep.eventAlongEdge[k], false, k, -1});
      auto pv = std::lower_bound(pairViews.begin(), pairViews.end(),
                                 std::make_tuple(edge, 0_uz, 0));
      for (; pv != pairViews.end() && std::get<0>(*pv) == edge; ++pv) {
        const size_t event = std::get<1>(*pv);
        const int view = std::get<2>(*pv);
        walk.push_back(
            {edgeStep.edgePairAlongEdge[event][view], true, event, view});
      }
      std::stable_sort(walk.begin(), walk.end(),
                       [](const WalkItem& a, const WalkItem& b) {
                         return a.along < b.along;
                       });
      const bool edgeHasPairView =
          std::any_of(walk.begin(), walk.end(),
                      [](const WalkItem& w) { return w.edgePair; });

      // *** THE OUTSIDE WINDING, SEEDED AS `wMinus - m` AT THIS EDGE'S FIRST
      // VERTEX, WHERE `m` IS THE EDGE'S OWN EXACT-COINCIDENCE MULTIPLICITY.
      // *** The subtraction used to be an accessor, `sides.Plus(startVert)`,
      // and then the constant `- 1`, and both assert that exactly ONE sheet
      // lies between the two cells flanking this edge. At an exactly coincident
      // contact that is false - the true gap is the multiplicity
      // `1 + same-facing - opposite-facing`, which reaches 3 and -1 on
      // committed poses (`cru-claude-multiproof`). See `shared.h`.
      //
      // THIS IS THE THIRD SITE OF ONE RULE AND THE LAST ONE STILL WRITING
      // `w - 1`. `cru-claude-coincident` established that `keep = [w == 1]` is
      // `Include(w - 1, w)` with the one-sheet substitution inside it, and that
      // the general rule is `Include(w - m, w)`; it changed the FACE predicate
      // (`ProtoFaceBitRetention`'s stack arm) and the VERTEX one. The walk's
      // seed is the same substitution written a third time, and it was left
      // behind.
      //
      // MEASURED AT THE COMMITTED 12-TRIANGLE WITNESS
      // (`MinReproWitness.TheSmallestCutStackIsTwelveTriangles`): source edge
      // `(1,-1,-1)-(1,1,1)` of two coincident `Tetrahedron()`s, cut by a third
      // at `(1,0,0)`. `wMinus` is 2 at both ends and the true outside winding
      // is 0, so the seed read 1, `Include(w, w+1)` is `[w == 0]`, and BOTH of
      // that edge's crossings answered `inHere == inThere` and were dropped.
      // With the seed at 0 the untouched expressions retain them at senses `+1`
      // and `-1`
      // - the four odd face-pair segments `{2,8} {2,11} {4,8} {4,11}` were
      // exactly those two rows' four missing charges, and they go to zero.
      //
      // ONLY THE SEED MOVES, AND THAT IS WHY THE TWO RETENTION TESTS BELOW ARE
      // UNTOUCHED. For `m >= 1` and `w >= 0`,
      // `Include(w, w + m) = 1 - [w >= 1] = [w == 0] = Include(w, w + 1)`, so
      // the multiplicity cannot reach either test on any input whose winding is
      // non-negative - which is every concatenation of closed outward parts.
      // They differ only at `w < 0`, which needs an immersed shell
      // (`b3pose::PokedShellPose`), and an immersed shell carrying an exactly
      // coincident stack is not something the corpus contains. Said plainly:
      // that combination is UNGRADED here.
      //
      // AND THIS IS NOT THE REFUTED RUNNING-MULTIPLICITY ARM. Carrying a
      // running multiplicity ALONG the edge was built and measured at
      // `+0 / -176` on the whole 2,676-pose ledger, decoded on `dyadic.11`,
      // where the source edge is a CREASE and the winding around it takes THREE
      // values - so there is no pair of sides for a multiplicity to be the gap
      // between. Held at
      // `.claude/lane-reports/cru-claude-dropplus-chunk23-mult.patch`. THE
      // CREASE OBJECTION IS ABOUT A QUANTITY THAT VARIES ALONG AN EDGE. This
      // one does not vary at all: it is one number read from the edge's own two
      // faces, taken once, and it is `1` - today's expression token for token -
      // whenever either face has no exact duplicate. Do not rebuild the running
      // form without answering the crease.
      //
      // THE TWO FACES MUST AGREE ON `m`, AND A DISAGREEMENT FALLS BACK TO 1.
      // The gap the seed needs is how many sheets separate the two cells
      // flanking THIS edge, which is a property of the edge and not of one
      // face. Two faces of one edge in stacks of different depth do not have
      // one such number, so the edge is left at today's answer rather than
      // given a made-up one.
      const int edgeFace = edge / 3;
      const int pairFace = in.halfedge_.Pair(edge) / 3;
      const int stackM = coincidentStacks.multiplicity[edgeFace] ==
                                 coincidentStacks.multiplicity[pairFace]
                             ? coincidentStacks.multiplicity[edgeFace]
                             : 1;
      int winding = sides.At(in.halfedge_, edge) - stackM;
      // Where the mesh's own sheets cross at the start, `At` is this edge's
      // own label and not its neighbour's (`CornerOffsets`). An edge there used
      // to be seeded from its other end instead, which had no answer when both
      // ends were such vertices.
      // THE RUN OF WALK ITEMS AT ONE POINT, AND ITS WINDING PROFILE'S LOWEST
      // VALUE. This is the SIBLING walk's own rule: `SelfTriplePoints` blocks
      // its `along` list with `sameEvent` and hands every member of a block
      // `low = std::min(winding, next)`. Same quantity, same spelling, and on
      // a run of one it is that expression character for character - on a
      // longer run it is the same bracket taken over every step in the run.
      // Only ONE kind of record reads it here; see the `windingOutside` write
      // below for which, and for why the rest must not.
      //
      // THIS IS NOT A COLLAPSE INTO ONE EVENT, and that distinction is the
      // whole result. The records at one point are still crossed IN SEQUENCE
      // and each still contributes its own step, because that sequence is what
      // makes exactly ONE of them bound the output. Making them one event was
      // tried and measured: 33 ledger rows lost and none gained, still 21 lost
      // when it is scoped away from coincident-sheet classes and keyed events,
      // every one raising `kSourceEdgeParity`
      // (`.claude/lane-reports/cru-claude-disjoint-walkgroup.patch`).
      //
      // The windings are integers and `along` is compared for EXACT equality
      // against the key the sort above ordered by, so a run is what that sort
      // tied and nothing else. No tolerance, no band, no epsilon.
      size_t runEnd = 0;
      int low = 0;
      // *** A KEPT STRETCH OF ZERO LENGTH IS NOT A PIECE OF THE EDGE. *** The
      // records of one run sit at ONE point, so the stretches between them
      // have no length, and each record's step still changes the inclusion
      // one stretch at a time. A stretch is kept at one winding only, so two
      // stretches either side of a nonzero step are never both kept, the
      // changes inside a run alternate, and a START (-1) followed by the next
      // END (+1) brackets a kept stretch of zero length: retained as recorded,
      // the edge gets a start and an end at one
      // point and `AppendPartialEdges` writes a piece from the point to itself
      // into both of the edge's faces (`kFaceBagsCloseIntoCycles`). Both are
      // cancelled. An END followed by a START is the other order - kept
      // stretches of positive length on both sides of a touch, and the point
      // is a real vertex of the edge - and stays.
      //
      // THE TWO POPULATIONS, read at the witness. CANCELLED: the diagonal of
      // the three-box shell's top face when B is moved to `y = 3.25`
      // (`JoinLevel.AThreeSheetPointOnASourceEdgeIsExactAtEveryLevel`): the
      // edge meets B's and C's planes at one point, `0 -> 1 -> 2`, and at
      // level 2 the middle stretch is the kept one. KEPT: the same run at
      // levels 1 and 3, where the kept stretch is the one before or after
      // the run and only one change is recorded. At level 1 on a
      // non-negative winding a run that only rises or only falls meets the
      // kept value `0` at its start or not at all, so this can reach such a
      // winding only through a run that turns, `1 -> 0 -> 1`.
      const auto cancelZeroLengthPieces = [&]() {
        for (size_t c = 0; c + 1 < runChanges.size();) {
          if (runChanges[c].sense == -1 && runChanges[c + 1].sense == 1) {
            for (const size_t x : {c, c + 1}) {
              const RunChange& r = runChanges[x];
              if (!r.retained) continue;
              if (r.edgePair)
                edgePairState.sense[r.index][r.view] = 0;
              else {
                cancelledRows.push_back({r.index, i12[r.index]});
                i12[r.index] = 0;
              }
            }
            c += 2;
          } else {
            ++c;
          }
        }
        runChanges.clear();
      };
      for (size_t walkAt = 0; walkAt < walk.size(); ++walkAt) {
        const WalkItem& item = walk[walkAt];
        if (walkAt == runEnd) {
          cancelZeroLengthPieces();
          runEnd = walkAt + 1;
          while (runEnd < walk.size() &&
                 walk[runEnd].along == walk[walkAt].along)
            ++runEnd;
          // *** A TIED RUN INTO ONE OTHER PART CROSSES THAT PART'S SURFACE. ***
          // Records tie here when they carry one point of the edge, and the
          // move decides which faces the edge crosses, not where on it the
          // crossings sit. If every record of the run pierces faces
          // of one part `p` - not the edge's own part, and not a part with a
          // record among its own faces - then the run is a sequence of entries
          // and exits of one closed surface, so `p`'s winding stays in {0, 1}
          // along it. `p`'s winding just before the run is upstream's
          // `Winding03_` count at the edge's start against `p`
          // (`SelfPartWinding`, one collider query), less the steps of `p`'s
          // records already walked on this edge. The run's records then
          // alternate, entries (`net < 0`) first when that winding is 0, in the
          // slots they already hold. Reads only `x12`'s steps, connectivity and
          // the kernel's count: no position, no arithmetic. When the count is
          // not 0 or 1 the premise fails and this rule leaves the run as it is;
          // the wedge rule below may still order it.
          bool partOrdered = false;
          if (runEnd - walkAt > 1 && !edgeHasPairView) {
            const auto partOf = [&](const WalkItem& w) {
              return moveParts
                  .rank[in.halfedge_.Start(3 * selfX.p1q2[w.index][1])];
            };
            const int ownPart = moveParts.rank[startVert];
            const int part = partOf(walk[walkAt]);
            bool onePart = part != ownPart && !partHasOwnRecord[part];
            for (size_t x = walkAt + 1; x < runEnd && onePart; ++x)
              onePart = partOf(walk[x]) == part;
            if (onePart) {
              if (!partWinding) partWinding.emplace(in, moveParts);
              int w = (*partWinding)(startVert, part);
              for (size_t x = 0; x < walkAt; ++x)
                if (partOf(walk[x]) == part) w -= edgeStep.net[walk[x].index];
              if (w == 0 || w == 1) {
                partOrdered = true;
                partEntries.clear();
                partExits.clear();
                for (size_t x = walkAt; x < runEnd; ++x)
                  (edgeStep.net[walk[x].index] < 0 ? partEntries : partExits)
                      .push_back(walk[x]);
                bool wantEntry = w == 0;
                size_t e = 0, xx = 0;
                for (size_t x = walkAt; x < runEnd; ++x) {
                  if ((wantEntry && e < partEntries.size()) ||
                      xx == partExits.size())
                    walk[x] = partEntries[e++];
                  else
                    walk[x] = partExits[xx++];
                  wantEntry = !wantEntry;
                }
              }
            }
          }
          // *** A TIED RUN THROUGH A WEDGE OF ONE PART IS ORDERED BY HOW THE
          // SURFACE BENDS THERE. *** Where the rule above does not order a run
          // (its records pierce the edge's own part, or several parts, or a
          // part with a record among its own faces, or the count is not 0 or
          // 1), the run's order is the stable sort's
          // fall-through: row order, which is FACE INDEX, walked in the
          // direction the numbering gives the forward halfedge. So which of
          // two tied crossings is an entry and which an exit depended on the
          // numbering, a renumbering could run the winding through a value no
          // union of outward parts takes (`0 -> -1 -> 0`, or `1 -> 2 -> 1`
          // beside one block), and the two crossings' face-pair ends came out
          // with the senses of the other edge's ends at the same point, which
          // the delivery dedup then correctly merges (`cru-claude-dedupbits`,
          // witness `PreCleanupAudit.ARidgeThroughAnEdgeOfOnePart...`).
          //
          // THE RULE. Two records whose pierced faces share a halfedge `h` and
          // whose steps cancel are the moved edge passing through the wedge at
          // `h`, in through one face and out through the other. The stretch
          // between the two crossings lies in the wedge's CONVEX side: a line
          // that meets both half-planes of a wedge meets them on either side of
          // the convex region between them, never inside the reflex one. That
          // region is the solid where the surface is convex at `h` and the
          // outside where it is concave. So the entry (`net < 0`) is met first
          // at a convex `h` and the exit first at a concave one, and the run
          // takes that order in the two slots it already holds. Reads the two
          // records' steps, connectivity and `SourceEdgeBend` (its comment says
          // why positions and not `faceNormal_`); no point is built.
          //
          // A ZERO BEND KEEPS TODAY'S ORDER, AND IT IS TWO CASES. A FLAT `h`:
          // the two faces lie in one plane facing the same way, there is no
          // wedge, and nothing here says which crossing is first. A FOLD: the
          // two faces lie in one plane facing opposite ways, a wedge of zero
          // angle that the move opens, so a first crossing does exist there,
          // but the height reads 0 and this rule cannot see which. The fold
          // keeps the fall-through: a named gap, not a decision.
          //
          // MEASURED, DEBUG+ASSERT, at both numberings and a third vertex
          // order: the convex witness above meets the bar at every order; the
          // concave witness (`PreCleanupAudit.ARidgeThroughANotchOfOnePart...`)
          // walks the same profile at every order and then raises the
          // cancelled-row check after the delivery, as the same two solids as
          // two parts do under the rule above. On the whole sweep no run
          // reaches this rule; of the sweep's runs the rule above orders, every
          // one of wedge shape (594 home, 586 renumbered, all convex) is
          // ordered as this rule would order it. The bent bar
          // (`RemoveOverlaps3.TheBentBarResolves...`) resolves at both
          // numberings. THE TWO RULES DO DISAGREE where the tolerance is not
          // small against the part: 19 part-ordered runs in `TwinHunter`'s
          // octave-shift fixtures, every one at an inherited tolerance of 0.14
          // to 2.2 on edges 0.5 to 2.8 long, where the move is not a local
          // nudge and the wedge's picture of it does not hold. This rule does
          // not act there (the rule above orders those runs); it would answer
          // a one-part run of that kind by the same local picture.
          //
          // WHAT KEEPS THE FALL-THROUGH, A NAMED GAP AND NOT A DECISION: a run
          // of three or more records; two records whose pierced faces share
          // only a vertex (a vertex star - the tetra-at-12 run at a position
          // two of the part's vertices share, `cru-claude-dedupbits` entry 5);
          // two records whose steps do not cancel; an edge carrying an
          // edge-pair view. Each still takes row order.
          if (!partOrdered && runEnd - walkAt == 2 && !edgeHasPairView) {
            const size_t k0 = walk[walkAt].index;
            const size_t k1 = walk[walkAt + 1].index;
            const int f0 = selfX.p1q2[k0][1];
            const int f1 = selfX.p1q2[k1][1];
            int shared = -1;
            for (const int c : {0, 1, 2})
              if (in.halfedge_.Pair(3 * f0 + c) / 3 == f1) shared = 3 * f0 + c;
            const int n0 = edgeStep.net[k0];
            if (shared >= 0 && n0 != 0 && n0 == -edgeStep.net[k1]) {
              const int bend = SourceEdgeBend(in, shared);
              if (bend != 0 && (bend > 0) != (n0 < 0))
                std::swap(walk[walkAt], walk[walkAt + 1]);
            }
          }
          // THE RUN'S LOWEST WINDING, read by the `windingOutside` write below.
          // (A partition that moved records whose event was not at their own
          // point to the buried side of the run is deleted: since the in-plane
          // override went, every record's event IS its own point.)
          low = winding;
          int ahead = winding;
          for (size_t x = walkAt; x < runEnd; ++x) {
            ahead -= walk[x].edgePair
                         ? edgeStep.edgePairNet[walk[x].index][walk[x].view]
                         : edgeStep.net[walk[x].index];
            low = std::min(low, ahead);
          }
        }
        if (item.edgePair) {
          const int step = edgeStep.edgePairNet[item.index][item.view];
          const int next = winding - step;
          const int inHere = Include(winding, winding + 1, level);
          const int inThere = Include(next, next + 1, level);
          edgePairState.sense[item.index][item.view] = inHere - inThere;
          if (inHere != inThere)
            runChanges.push_back(
                {true, item.index, item.view, inHere - inThere, true});
          edgePairState.windingOutside[item.index][item.view] =
              std::min(winding, next);
          winding = next;
          continue;
        }
        const size_t k = item.index;
        walkRank[k] = static_cast<int>(walkAt);
        // The row is on the result's boundary when its step, at its own point,
        // changes the INCLUSION of the stretch of edge either side of it.
        const int next = winding - edgeStep.net[k];
        // *** THE WALK ASKS `Include`, NOT A `>= 1` THRESHOLD. *** `Include`
        // (`src/shared.h`) is the authority `i03` already uses at a VERTEX, and
        // the walk must ask the SAME function of the winding on the two sides
        // of the crossing - `Include(w, w + 1)`, because the outside number
        // this walk carries is derived at its seed as `wMinus - 1`, which
        // asserts `wMinus = wPlus + 1`. In this operator that reduces to
        // `[w == 0]`, while the old spelling here asked `[w >= 1]`. The
        // assertion is FALSE at an exactly coincident contact and it is named
        // where the seed is written, a few screens up.
        //
        // THOSE ARE THE SAME PARTITION ONLY WHERE THE WINDING IS NON-NEGATIVE,
        // and the falsifier needs no mesh at all: the profiles `(0, +2)` and
        // `(0, -1)` have the SAME `Include` profile `(1, 0)` and the old test
        // answered RETAIN for one and DROP for the other. Every concatenation
        // of closed OUTWARD parts keeps `w >= 0`, which is every pose in
        // `b3pose::PoseInput`; ONE IMMERSED SHELL breaks it - `b3pose::
        // PokedShellPose`'s winding runs `0 -> -1` along each cone edge, and
        // there the old test retained nothing and left a whole source edge with
        // unequal endpoint inclusion (`kWholeEdgeInclusion`).
        //
        // BOTH HALVES MOVE OR NEITHER DOES. The SENSE was `-edgeStep.net[k]`
        // - the change in the WINDING - which comes out REVERSED on a `0 -> -1`
        // step. Measured over the whole corpus: of 4,680 crossings where the
        // two spellings disagree, every one has `oldSense == -newSense`, and
        // the new retention test WITH the old sense fixes nothing at all (all
        // three frames of the immersed fixture read exactly the pre-fix
        // answer).
        const int inHere = Include(winding, winding + 1, level);
        const int inThere = Include(next, next + 1, level);
        const int senseOfBound = inHere - inThere;
        if (inHere != inThere) {
          // *** THE VALUE COMES FROM THE SAME AUTHORITY AS THE TEST. *** This
          // line used to write `-selfX.x12[k]` while the test one line up read
          // a separate at-point step (since deleted), and those were two
          // different quantities. The
          // case that was named at the time was the count being ZERO, where the
          // write is a silent no-op; THE CASE THAT WAS NOT NAMED IS THE COUNT
          // NONZERO AND OPPOSITE IN SIGN TO THE STEP, and there the row IS
          // retained - with the wrong sense.
          //
          // The step is `x12` on every row now, so the two agree by
          // construction.
          //
          // MEASURED on `dyadic.11` - `Cube(2)` at `[0,2]^3` and the same cube
          // at `+(0, 0.5, 0.25)`, whose two `x = 0` walls are exactly
          // coincident and face the SAME way. Its crossing set is ONE CLOSED
          // LOOP of ten rows and ten face-pair keys, and row `{he29, f8}` - B's
          // own `x = 0` diagonal against A's lower `x = 0` triangle, so the
          // source edge LIES IN the pierced face's plane - reads `x12 = -1`
          // against an at-point step of `+1`, since deleted. It is the one row
          // of the ten whose two deliveries are BOTH the wrong way round, it
          // breaks the start/end balance of both keys it touches plus its own
          // edge list, and flipping it by hand fixes all three at once while
          // flipping either neighbour makes the pose worse.
          //
          // AND THE COUNT DECIDES EXISTENCE ONLY WHERE IT IS A COUNT, WHICH IS
          // THE TRANSVERSE STRATUM. On a transversal pierce `x12` is the
          // crossing count in the `+z` chart and `x12 == 0` means the edge does
          // not cross the face - a row is never even pushed for it
          // (`Kernel12` writes `v12 = NAN` there and `Kernel12Recorder` pushes
          // on `isfinite`), so this reads nonzero on every transverse row that
          // reaches it and the guard is the ROW'S OWN EXISTENCE restated.
          //
          // *** AN IN-PLANE ROW IS READ AS THE KERNEL WROTE IT, LIKE EVERY
          // OTHER ROW, WHERE THE MOVE'S VERTEX ORDER DECIDED IT. *** An edge
          // lying in a face's plane is decided by the vertex order
          // (`Moved::Self`, boolean3.cpp) as one configuration with every
          // transverse row: its `x12` is that configuration's crossing count,
          // a function of the solid's positions and not of its numbering, and
          // a second answer here would be a tie rule of this consumer's own.
          //
          // WHERE THE KERNEL ABSTAINED, THE CLIP AND CHORD RULE DECIDES.
          // `Intersections::abstained` marks a row one of whose deciding ties
          // the order left dead - two vertices at one position decide it, or a
          // degeneracy the order does not reach - and there the row's `x12` is
          // what a dead tie (false both ways) left, so existence is the CLIP
          // (`InPlaneMeet`) and the chord question is
          // `InPlaneChordBoundsTheOutput`. The rim arm is that rule's other
          // half: a clip running along a halfedge of the pierced face bounds a
          // TILE by that face's own rim rather than by a chord through it.
          //
          // THE FIXTURE THE CHORD RULE WAS WRITTEN FOR,
          // `OrbitNumbering.AnInPlaneChordCountDecidesWhetherTheTeeEdgeAnswers
          // AtAll` (`contact.tee.edge` under the proper rotation
          // `(x,y,z) -> (y,-x,z)`), read an in-plane `x12` that a renumbering
          // flipped under the move's earlier tie rule; it stays in the gates.
          const bool inPlaneRow = !selfX.abstained.empty() &&
                                  selfX.abstained[k] != 0 &&
                                  EdgeInFacePlane(in, edge, selfX.p1q2[k][1]);
          const InPlaneSegment seg =
              inPlaneRow ? InPlaneMeet(in, edge, selfX.p1q2[k][1])
                         : InPlaneSegment{};
          const bool bounds =
              inPlaneRow
                  ? (seg.ok && (seg.AlongRim() ||
                                InPlaneChordBoundsTheOutput(
                                    in, edge, selfX.p1q2[k][1], seg, i03)))
                  // A TRANSVERSE row is the kernel's pierce of the moved
                  // face's interior, so `x12 != 0` - the row's own existence -
                  // is the whole answer. (A graze exception read from input
                  // coordinates, `GrazeRunsOntoACoincidentSameFacingSheet`, is
                  // deleted with the stratum it read.)
                  : selfX.x12[k] != 0;
          // THE VALUE AND THE TEST COME FROM ONE AUTHORITY, AND SO DOES THE
          // EXISTENCE NOW. `senseOfBound` is the change in the INCLUSION that
          // this branch's own condition just measured, so it is nonzero here by
          // construction and `RetainRow`'s assertion cannot fire from this
          // site. There used to be a `boundsTheOutput` byte recorded beside it
          // so that the same-facing chord arm after the fuse could re-open the
          // rows the count lost; that arm is gone, because its rule is the
          // `InPlaneChordBoundsTheOutput` call one line up and there is nothing
          // left for it to re-open.
          if (bounds) RetainRow(i12, k, senseOfBound);
          runChanges.push_back({false, k, 0, senseOfBound, bounds});
        }
        // *** A RECORD CARRYING NO WINDING STEP OF ITS OWN READS THE MINIMUM
        // WINDING ACROSS ITS RUN, NOT THE VALUE THE SEQUENCE HANDED IT. ***
        // For such a row `next == winding`, so the
        // bracket degenerates to "whatever the running winding was when the
        // loop reached me" - and mid-run that is decided by the ORDER of
        // records the sort could not separate, which is the fall-through of a
        // `std::stable_sort`, which is `(source halfedge, pierced face)`,
        // which is `Manifold::Impl::SortFaces`' Morton order over THE WHOLE
        // MESH'S BOUNDING BOX. A solid a thousand units away renumbers faces
        // it does not touch, and this number changes.
        //
        // THE RUN'S MINIMUM IS WHAT THE FIELD'S OWN CONTRACT ASKS FOR.
        // `SelfTriplePoints` requires "the winding of everything EXCEPT the
        // two sheets meeting at it - `min(winding, next)` at the step that
        // decides `i12[k]`". Where several events share one point several
        // sheets meet there, and the value with all of them excluded is the
        // lowest point of the run's profile. A record that DOES step keeps its
        // own two-sided bracket: its event is a real transition with real
        // stretches of edge either side of it, and widening that to the run
        // would throw away the transition the sequence exists to express.
        //
        // WHAT CANNOT MOVE UNDER THIS. A row with `net == 0`
        // has `inHere == inThere`, so the branch above is not taken and THIS
        // WALK never retains it. `windingOutside` is the only thing it
        // publishes here.
        //
        // MEASURED on `random.pile.28` plus one four-triangle tetrahedron at
        // twelve placements, and on the same pose twinned along each axis. Its
        // two tied records are a GRAZE carrying no step and an IN-PLANE row
        // carrying one; they share only WHERE they are, which is the one thing
        // `eventAlongEdge` asks about. Before this the answer depended on the
        // tetrahedron's distance and axis. After it, all fifteen resolve with
        // exact volumes and the answer is invariant under deliberately
        // reversing the tied run, flipping the graze survivor and swapping the
        // edge-pair view order - 64 of 64 cells
        // (`.claude/lane-reports/cru-claude-tieorder-notebook.md`). Taking the
        // MAXIMUM instead fails every placement, so what is load bearing is
        // the minimum and not merely "some local rule".
        windingOutside[k] =
            edgeStep.net[k] == 0 ? low : std::min(winding, next);
        winding = next;
      }
      cancelZeroLengthPieces();
      // RECONCILIATION. The walk started from one end's label and must arrive
      // at the other's. It calls none of the machinery it checks - the two ends
      // come from `LabelSides` and the steps from crossing signs - so this is a
      // structural check and not a second derivation.
      //
      // `stackM` IS THE SAME NUMBER AT BOTH ENDS, so it is a change of ORIGIN
      // on both sides of one `==` and not a weakening of the check. It is read
      // from the edge's own two faces, which bound the whole edge, so it cannot
      // differ between the seed and the target. Not asserted: the check FIRED
      // at the 12-triangle witness when only the seed had moved, which is how
      // the second half was found rather than reasoned into place.
      // *** AND THE LAW IS SCOPED AWAY FROM A COINCIDENT ANTI-FACING CONTACT,
      // WHERE IT IS FALSE RATHER THAN UNMET. ***
      //
      // NO ARITHMETIC MOVES. Every step, every retention test and every
      // published value is exactly what it was. What changes is only whether a
      // failure of THIS ONE reconciliation clears `consistent` and so throws
      // the whole crossing set away through `dropTheCrossings`.
      //
      // THE LAW THIS NARROWS. The reconciliation asserts that the walk's step
      // cochain is the COBOUNDARY of the per-vertex label: sum the steps along
      // a source edge and you land on the difference of the two endpoints'
      // `wMinus`. That is a claim that the label is a POTENTIAL for the steps,
      // and the comment on the deleted end-in-plane zeroing named where it
      // breaks - "NO VERTEX LABELLING SATISFIES THAT".
      //
      // WHY IT IS FALSE HERE AND NOT MERELY UNSATISFIED, measured at both poses
      // this scope moves. Each has EXACTLY ONE non-arriving edge:
      // `reflex.ell.48`'s `he58` from `(0.5,2,3.5)` to `(2.5,2,1.5)`, and
      // `reflex.ell.96`'s `he100` from `(1.5,2,2.5)` to `(3.5,2,0.5)`. In both
      // the edge lies IN the contact plane `y = 2`, it carries exactly TWO
      // rows, and BOTH rows read `net == 0` while the two
      // endpoint labels read 1 and 2. So the cochain is IDENTICALLY ZERO on an
      // edge whose endpoint potentials differ by one. It is not exact there,
      // and adding a coboundary cannot make a non-exact cochain exact
      // (`cru-edgestep-question`'s theorem, reaching a new locus). No
      // per-vertex label repairs this and none of them is wrong - the walk is
      // asking a question this pair of quantities cannot answer at this locus.
      //
      // WHAT THE GEOMETRY IS, and it is why the rows are right to carry
      // nothing. `he58` is a DIAGONAL of the coincident anti-facing patch: it
      // enters the patch at `(2,2,2)`, which is exactly where both of its rows
      // sit, and terminates at the patch corner `(2.5,2,1.5)`. One endpoint is
      // on the patch and the other is not, so the two labels legitimately
      // differ. But running onto a patch of two exactly coincident sheets
      // facing OPPOSITE ways is not a crossing. The edge does not pass from one
      // winding region into another - it arrives at a place where two sheets
      // occupy the same points - so there is no one-sided winding step for
      // those rows to carry, and they correctly carry none.
      //
      // WHAT THE WHOLE-LEDGER SWEEP CAN AND CANNOT SEE HERE, said rather than
      // quoted (8.858023), and RE-MEASURED 2026-08-30
      // (`cru-claude-edgewalk-revise`) because the paragraph that stood here
      // carried two numbers that are no longer true and one that never was.
      //
      // THE SWEEP DOES GRADE THE SCOPE'S EXISTENCE. Forcing this mask to zero
      // is the state before it and reads **2218 of 2676 against 2253**. It read
      // 2204 against 2206 when this was written; both figures moved with the
      // ledger and the gap did not close, so the statement survived its
      // numbers.
      //
      // *** IT DOES NOT GRADE THE SCOPE'S WIDTH, BUT NOT FOR THE REASON GIVEN
      // HERE BEFORE. *** This paragraph claimed that deleting the arrival check
      // outright gives a 0-LINE full-row sweep diff. MEASURED, suppressing it
      // for every edge moves **210 ROWS** - and every one of those 210 differs
      // ONLY in the `at=` field, with `res`, `wrong`, `raised`, `genus`,
      // `comp`, `vol`, `truth` and `sym` unmoved on all 2,676 and the total
      // unchanged at 2253. Normalising `at=` away, the diff really is 0 lines,
      // which is the reading the old sentence had and mislabelled as a
      // FULL-ROW one. (The old sentence made the same claim for widening the
      // certification to any exactly coincident partner regardless of facing.
      // That arm is DELETED rather than re-measured: an unverified number is
      // not worth republishing.)
      //
      // THE HONEST FORM IS STRONGER THAN THE ONE IT REPLACES: on this ledger
      // THE CHECK'S ENTIRE MEASURED PRODUCT IS A FIRST-RAISE LABEL. The corpus
      // scores the label and not the solid, so a sweep diff cannot settle this
      // scope's boundary in either direction - and by the same measurement the
      // blast radius of getting that boundary wrong is bounded to diagnosis.
      // The narrowing rests on the argument above and on `CoplanarContactFace`
      // being the fuse's own certification, NOT on a ledger score, and the
      // DEBUG+ASSERT raise counts are what separate this from deleting the
      // check.
      //
      // THERE IS NO SAME-FACING ARM HERE. One was tried 2026-08-30 on a
      // same-facing coverage mark that has since been deleted, and it lost
      // `cop.split.x` and `reflex.ell.30`.
      //
      // WHAT THIS DOES NOT CLAIM. It does not repair the class - a pose whose
      // only failure was this one now resolves, and one carrying a second,
      // independent failure underneath still fails at that one. It is a
      // statement about where the law applies, not a replacement for the
      // distinction the law cannot draw.
      // *** SECOND NARROWING, 2026-09-08, OWNER DECISION. AN ENDPOINT WHOSE
      // LABEL CAME FROM `LabelSides` STEP 5 IS EXCUSED, BECAUSE AT THAT VERTEX
      // THE LABEL IS NOT THE QUANTITY THIS CHECK IS ABOUT. ***
      //
      // THE LAW, RESTATED. The reconciliation asserts that the walk's step
      // cochain is the COBOUNDARY of the per-vertex label - that `wMinus` is a
      // POTENTIAL for the steps. `LabelSides` step 3 builds it as exactly
      // that, by integrating the steps over a spanning tree. **Step 5 then
      // overwrites part of it**, at every source vertex cornering an uncut
      // face, with that face's own measured label. The measurement is the
      // better answer where one exists - that is why step 5 is there - but it
      // is a DIFFERENT quantity, and nothing makes an overwritten value the
      // integral of anything. At such a vertex this check is asking for a
      // property the design deliberately gave up.
      //
      // THE TWO POPULATIONS, written here before the measurement.
      //   * WHAT IT MUST STILL CATCH: a non-arrival on an edge BOTH of whose
      //     endpoint labels are still step 3's tree integral. There the law is
      //     the design's own claim and a failure is a real inconsistency of
      //     the crossing set. This is not a residue - it is the majority of
      //     the non-arrivals and the whole reason the check is narrowed rather
      //     than deleted.
      //   * WHAT IT MUST LEAVE ALONE: a non-arrival on an edge EITHER of whose
      //     endpoints was written by step 5.
      //   * THE SEPARATING PROPERTY, READ FROM A RUN AT BOTH SIDES, in one
      //     binary. `sides.fromMeasurement` reads **1 at both endpoints** of
      //     the excused `he741` (`v109 -> v113`) at `retess.pierce.r4.d40`,
      //     which relocates to `kWholeEdgeInclusion`; and **0 at both
      //     endpoints** of the still-raising `he16` (`v1 -> v11`) at
      //     `reflex.ell.25` and of `he28` (`v5 -> v7`) at
      //     `reflex.notch.109`, both of which still raise here. The column is
      //     written by step 5 and by nothing else, so the property is the
      //     mechanism rather than a correlate of it.
      //
      // WHY NARROWED AND NOT DELETED, and the numbers are the owner's grounds.
      // Suppressing this site for EVERY edge and narrowing it to non-step-5
      // endpoints are INDISTINGUISHABLE on the whole-ledger sweep - both hold
      // it at 2297 of 2695 with a 0-line `at=`-normalised diff, and in the
      // DEBUG no-assert build both give a 0-LINE FULL-ROW diff on all 2,695
      // rows (`cru-claude-stepfive`, which also took the Release column
      // through `cru-claude-releasegap`: 0 lines there too, and a
      // digest-identical published solid at the one fixture nobody could
      // grade). What separates them is which complaints survive: of 17,595
      // non-arriving edges 9,860 have a step-5-written endpoint and **7,735
      // have neither**, and of the 208 poses whose first raise is this one,
      // 157 are at a step-5 endpoint and **51 are not**. Deletion drops all
      // 208; this keeps the 51.
      //
      // AND THE ZERO IS NOT VACUOUS, MEASURED AGAINST THE NARROWED SITE
      // ITSELF. A break arm forcing every walked edge not to arrive, on top of
      // this scope, takes the DEBUG no-assert sweep **2297 -> 1843 with a
      // 910-row diff** - so after narrowing, this site still clears
      // `consistent` on 454 poses.
      //
      // THIS IS A DIAGNOSTIC SCOPE, NOT A REPAIR. No pose becomes resolved,
      // no published solid moves, and no `|sym|` improves or worsens - the
      // check's entire measured product on this ledger is a first-raise label
      // (the paragraph above says so and re-measured it). What changes is that
      // 157 poses now report the assertion that is actually unmet instead of
      // one that was never owed at their vertices.
      const bool startMeasured = sides.fromMeasurement[startVert] != 0;
      const bool endMeasured = sides.fromMeasurement[endVert] != 0;
      const bool excused =
          onAntiFacingContact[edge] || startMeasured || endMeasured;
      const bool arrived =
          winding == sides.At(in.halfedge_, in.halfedge_.Pair(edge)) - stackM;
      DEBUG_ASSERT(arrived || excused, logicErr,
                   "kEdgeWalkArrives: a walk along a source edge, seeded at "
                   "one endpoint's label and stepped by each crossing, "
                   "arrives at the other endpoint's label");
      if (!arrived && !excused) consistent = false;
    }
  }

#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // (5.2) THE TWO HALVES OF THE COINCIDENT ANSWER AGREE. The in-plane half
  // keeps the OUTERMOST sheet because the walk is seeded at
  // `sides.wMinus[startVert] - 1`, so the buried rungs' own diagonals retain
  // nothing;
  // the transverse half now reads the same authority as `depth`. What that
  // agreement MEANS is checkable in one line: if any face of a coincident stack
  // still has an included corner, the crossing the walk kept at that stack is
  // filed under one of those faces - not under a sheet the label buried, whose
  // face `SizeOutput` is about to drop for having no slots at all.
  //
  // IT IS NOT ONE OF THE ELEVEN CONSISTENCY ASSERTIONS and it does not touch
  // `consistent`: it is a check on this file's own aggregation of `wMinus`,
  // reading `i03`, which is derived from the same `wMinus`. Enforcement tier:
  // TESTS/SANITIZERS, and INERT unless the build sets `MANIFOLD_ASSERT`
  // (OFF by default, CMakeLists.txt:41).
  //
  // AND THE WHOLE BLOCK IS INSIDE THE `#if`, NOT JUST THE ASSERT, WHICH IS THE
  // SAME CHOICE `kFaceBagFillsExactly` MAKES AND FOR THE SAME REASON: the
  // class vector, the sort and the scan are work, `MANIFOLD_ASSERT` is OFF by
  // default, and a diagnostic loop left to the macro alone is dead cost on the
  // shipped path. So this is NOT an assertion missing a release arm - there is
  // no live predicate here for an arm to report. The `bool consistent` comment
  // in `RemoveOverlaps3D` carries the measurement: suppressing only this raise
  // relocates all eight of its poses to `kSourceEdgeParity`, and both parity
  // accounts are dirty at every one.
  if (anyCoincidentClass) {
    std::vector<std::pair<int, size_t>> byClass;
    for (size_t k = 0; k < planeClass.size(); ++k)
      if (planeClass[k] >= 0) byClass.push_back({planeClass[k], k});
    std::sort(byClass.begin(), byClass.end());
    const auto exposed = [&](size_t k) {
      const int face = selfX.p1q2[k][1];
      for (int c = 0; c < 3; ++c)
        if (i03[in.halfedge_.Start(3 * face + c)] != 0) return true;
      return false;
    };
    size_t a = 0;
    while (a < byClass.size()) {
      size_t b = a;
      bool anyExposed = false;
      while (b < byClass.size() && byClass[b].first == byClass[a].first) {
        anyExposed = anyExposed || exposed(byClass[b].second);
        ++b;
      }
      bool buriedSurvivor = false;
      for (size_t q = a; q < b; ++q)
        buriedSurvivor = buriedSurvivor || (i12[byClass[q].second] != 0 &&
                                            !exposed(byClass[q].second));
      DEBUG_ASSERT(!anyExposed || !buriedSurvivor, logicErr,
                   "kCoincidentSurvivorIsExposed: where a stack of coincident "
                   "faces still has an included corner, the crossing the walk "
                   "keeps there is filed under a face that has one");
      a = b;
    }
  }
#endif

  // (5.5) FACE DISPOSITION BEFORE THE TRIPLE WALK: the faces the per-face
  // retention drops whole. The producer and every downstream consumer receive
  // the same single result.
  CoplanarFusion fusion;
  ProtoFaceBitRetention(in, selfX, faceW, i12, i03, fusion, coincidentStacks,
                        sides.wMinus, level);

  // (5.6) THE TRIPLE POINTS. The multiway half of the arrangement, and the
  // only stage here that is not pairwise: a point where three sheets meet
  // belongs to no pair of faces, so it is found in an owner face's own plane
  // where two of that face's intersection-segments cross, and its position
  // comes from the three planes. It is a SECOND SMALL PASS over what the
  // pairwise stage already produced, not a re-search of it.
  TriplePoints triples = SelfTriplePoints(in, moveParts, selfX, windingOutside,
                                          edgePairState, fusion, level);
  // THE FOLD OF THREE RECEIPT SITES, WITH NO ASSERTION OF ITS OWN. These are
  // the three inside `SelfTriplePoints` - `kTriplePointOnAllThreeSegments`,
  // `kTriplePointRetentionAgrees` and `kSegmentWalkArrives` - and nothing
  // else can make that flag false. A `DEBUG_ASSERT` here would be UNREACHABLE
  // whenever it is enabled, because each of those three throws at its own site
  // first, and an assertion that is always preempted is not a check
  // (`CleanupTopology`'s `IsManifold` assert is the recorded instance of that
  // shape). So the claim is asserted three times, where it is decided, and
  // this line stays a plain fold for the release build.
  if (!triples.consistent) consistent = false;

  // (5.7) WHICH FACE PAIRS EACH RETAINED CROSSING BOUNDS. Computed ONCE here
  // and handed to the three consumers that used to spell the two-face rule
  // themselves: the parity count and `slotsPerFace` below, and
  // `AddNewEdgeVerts` inside the assembly. See `SegmentEndpointDelivery`.
  // (5.7b) THE COINCIDENT-STACK RESIDUE. `kCoincidentSheet` MOVED HERE FROM
  // STEP (3.5) AND ITS CONDITION NARROWED, which is the whole of what this
  // assertion's relocation means: it used to fire on the mere EXISTENCE of two
  // faces occupying the same three points with the same orientation, because
  // nothing could then adjudicate them. `ProtoFaceBitRetention`'s
  // coincident-stack arm now adjudicates the ones it can, and this reports
  // exactly the ones it could not. THAT SET IS SMALLER THAN THIS PARAGRAPH USED
  // TO SAY: it named "a stack member the arrangement also cuts, or one whose
  // three corners do not agree on the minus-side winding", and the first of the
  // two is gone. A cut member is adjudicated by the copy question, which is
  // whole-face on a cut face and needs no winding at all. What is left is an
  // UNCUT member whose three corners disagree - a crease - and for it the
  // operator still republishes its input rather than emitting a doubled sheet.
  DEBUG_ASSERT(!fusion.coincidentStackNotAdjudicated, geometryErr,
               "kCoincidentSheet: every exactly coincident same-facing stack "
               "in the input was adjudicated to a single surviving sheet");
  if (fusion.coincidentStackNotAdjudicated) consistent = false;
  // (5.7c) A DUPLICATE SPELLING OF ONE PHYSICAL EDGE CARRIES NO CUT.
  //
  // WHY THIS EXISTS AT ALL, AND IT IS THE SEED'S OWN SECOND HALF. `m` exactly
  // coincident copies of a shell spell each of its edges `m` times, and the
  // walk above now seeds every one of those spellings from the same true
  // outside winding - correctly, they are the same physical edge and the
  // stretch either side of a crossing really is on the boundary. But the stack
  // arm keeps ONE member of each face group, so `m - 1` of those spellings sit
  // between two faces that are both DROPPED. A crossing retained on such a
  // spelling asks for a piece of an edge that is not on the output at all.
  //
  // MEASURED rather than argued: at the 12-triangle witness the seed change
  // alone left the dropped copy's two rows retained, and
  // `AppendPartialEdges`' own handoff check caught it by name - *"a fused face
  // is dropped, so no source edge of one is split into pieces that would need
  // slots in it"*. The coincident-stack drop writes `fusion.fragDrop`
  // directly, so the state is reachable, and this is what makes the
  // assertion's premise true.
  //
  // IT IS A NECESSITY ARGUMENT AND NOT A RANK. Nothing here chooses between
  // two admissible answers - which copy survives was already decided by
  // `CoincidentSheetGroups`' representative, and a face that is neither its
  // group's representative nor kept is not on the output by that decision.
  // The three conjuncts are the three halves of that sentence and each is
  // separately checkable: a group of at least two, not the representative, and
  // actually dropped.
  //
  // BOTH FACES, NOT EITHER. A source edge with one dropped face and one kept
  // face is a RIM of the kept region and its crossings are real; only an edge
  // whose two faces are BOTH dropped duplicates bounds nothing at all. That is
  // narrower than `AppendPartialEdges`' precondition and deliberately so - the
  // wider form would reach the anti-parallel fuse's boundary substitutions,
  // whose whole business is a dropped face beside a kept partner.
  for (size_t k = 0; k < i12.size(); ++k) {
    if (i12[k] == 0) continue;
    const int he = selfX.p1q2[k][0];
    const auto duplicate = [&](int face) {
      return coincidentStacks.multiplicity[face] >= 2 &&
             coincidentStacks.representative[face] != face &&
             fusion.FragDropped(face);
    };
    if (duplicate(he / 3) && duplicate(in.halfedge_.Pair(he) / 3))
      i12[k] = kRowNotRetained;
  }
  // AND THE SAME-FACING COINCIDENCE'S OWN CHORD IS NOT RETAINED HERE ANY MORE,
  // BECAUSE THE WALK NOW ASKS THE SAME QUESTION AT THE ROW ITSELF. The arm that
  // stood here (`cru-dyadic-seventh` found the case, `cru-step-authority`
  // scoped and landed it, 2026-08-14) ran over exactly the rows the walk had
  // left at `i12 == 0` with `boundsTheOutput != 0` and applied
  // `InPlaneChordBoundsTheOutput`'s three terms to them. Its cause statement is
  // unchanged and still right - two sheets coincident and facing the SAME way
  // never fuse, so the arm above cannot reach their chords, and those records
  // arrive with `x12 == 0` because a coincident contact in a plane containing
  // `z` casts no shadow in the chart the count is taken in.
  //
  // WHAT WAS WRONG WAS THE PLACE, NOT THE RULE. Standing AFTER the walk, it
  // could only ADD to the walk's verdict - so on a row the walk had already
  // retained from that same `x12`, its refusal was unreachable. `tee.edge`
  // under `(x,y,z) -> (y,-x,z)` is the witness: two rows whose source edge has
  // BOTH endpoints included, which this rule refuses by name, were retained by
  // the count in one numbering of the solid and not in the other, and the
  // second numbering stopped answering. The rule now runs INSIDE the guard, so
  // there is one decision instead of two that could disagree.
  //
  // VACUOUS BY CONSTRUCTION AND MEASURED VACUOUS BEFORE IT WAS DELETED.
  // `boundsTheOutput` was written only inside that guard's own branch, so every
  // row it could have reached had already been asked the same question by the
  // same function: an in-plane row is retained there when the chord test or the
  // rim arm says so, and a transverse row always has `x12 != 0` (`Kernel12`
  // writes `v12 = NAN` at a zero count and `Kernel12Recorder` pushes on
  // `isfinite`). Instrumented at this line, it fired 0 times over all 2,676
  // ledger poses and 0 times in each of `b3_remove_overlaps3_test`,
  // `b3_side_winding_test`, `b3_ring_dissect_test`, the three notch dissects,
  // `b3_twin_hunter_test` and `b3_stackstrip_dissect_test`.
  //
  // ITS THREE MEASURED SCOPES MOVED WITH IT AND ARE RECORDED AT THE FUNCTION,
  // including the ledger costs of deleting each alone and all three jointly
  // (preamble 8.8), the `dyadic.11` witness for asking the face that lies in
  // the plane rather than the face that owns the halfedge, and the
  // `MirrorStep.TheVariableIsTwoMeetingContactsNotOne` witness for the endpoint
  // term. `boundsTheOutput` went with the loop - it had exactly one writer and
  // exactly one reader, and the reader is gone.
  // WHERE A TRIPLE POINT IS, ITS RECORD OWNS THE DELIVERIES AND THE OUTPUT
  // VERTEX - see the stand-down block in `SegmentEndpointDelivery` and the
  // `byPos` grouping in `AssembleRetainedSurface`, which both take this list.
  TripleFaceAt tripleAt;
  tripleAt.reserve(triples.pos.size() * 3);
  for (size_t t = 0; t < triples.pos.size(); ++t)
    for (const int f : triples.faces[t])
      tripleAt.push_back({PositionBits(triples.pos[t]), f});
  std::sort(tripleAt.begin(), tripleAt.end());
  SegmentEndpoints delivery = SegmentEndpointDelivery(
      in, selfX, i12, i03, fusion, triples, tripleAt, &edgePairState);
#ifdef MANIFOLD_DEBUG
  // A CANCELLED ROW OWES NO FACE-PAIR END. Zeroing `i12` withdraws the row's
  // face-pair deliveries as well as its cut of the edge, and only the cut is
  // what the cancellation is about. Every cancellation measured sits at a
  // point a triple record owns, whose deliveries withhold the row's pairs
  // (`SegmentEndpointDelivery`), so withdrawing them changes nothing. A row
  // that would still deliver a pair - a source edge that is a fold between a
  // sheet meeting at the point and one that does not keeps its far-face pair
  // on the row alone - is the input that would make this fire. One is known,
  // committed red: `PreCleanupAudit.ARidgeThroughANotchOfOnePart...`, a ridge
  // through the CONCAVE notch edge of a block of its own part. The moved ridge
  // passes through the notch, so it crosses the notch's two faces at one point
  // (`x12` -1 and +1, no triple record there), the walk cancels the two as a
  // zero-length piece, and each still owes the face pairs of the ridge's faces
  // with the notch faces, which meet only at that point, one end. The same two
  // solids as two parts fire it too. (This paragraph used to name the bent bar,
  // `RemoveOverlaps3.TheBentBarResolvesAtBothNumberings`, which now resolves
  // and does not reach it.)
  if (!cancelledRows.empty()) {
    Vec<int> restored = i12;
    for (const auto& row : cancelledRows) restored[row.first] = row.second;
    EdgePairEvents scratch = edgePairState;
    const SegmentEndpoints withRows = SegmentEndpointDelivery(
        in, selfX, restored, i03, fusion, triples, tripleAt, &scratch);
    for (const auto& row : cancelledRows)
      DEBUG_ASSERT(withRows.End(row.first) == withRows.Begin(row.first),
                   logicErr,
                   "a row the edge walk cancels as one end of a zero-length "
                   "piece delivers no face-pair end of its own");
  }
#endif
  // IS THE CROSSING SET SELF-CONSISTENT? A cheap STRUCTURAL count, not a second
  // opinion about the geometry: every list the assembler pairs up must hold an
  // even number of points, because a retained piece of an edge or of a
  // face-face segment has two ends. `PairUp` states the same invariant
  // as a `DEBUG_ASSERT`, which is INERT by default (`MANIFOLD_ASSERT` is OFF,
  // CMakeLists.txt:41) - so on a Release build an inconsistent set is not
  // caught there at all, it is assembled into garbage. Counting first is what
  // makes the entry point total on inputs it cannot yet resolve.
  //
  // WHAT MAKES IT INCONSISTENT - AND IT IS AT LEAST FOUR THINGS, MEASURED.
  // Every one of them is a point the retained boundary needs that a PAIRWISE
  // `{halfedge, face}` list cannot name, so a segment arrives with one end.
  //
  //   * A TRIPLE POINT, where three of the mesh's sheets meet. It lies in the
  //     relative interior of all three triangles, so it is on no source edge.
  //     `SelfTriplePoints` above SUPPLIES IT (`remove_overlaps3.h`), which is
  //     why three PILED shells now resolve where they used to fall through.
  //   * A VERTEX-ON-FACE incidence: a source vertex of one sheet lying exactly
  //     on another's face. Measured on nothing but two axis-aligned boxes in
  //     three separate guises - exactly coplanar faces, an edge through
  //     another shell's vertex column, and two triangulation diagonals
  //     crossing - each of which lands on this same count
  //     (`TRACE-ARM.md` section 2). NO producer exists for it and this arm is
  //     what stops it: suppressing the arm on that input does not publish a
  //     wrong volume, it SEGFAULTS in `Face2Tri`, which is exactly the Release
  //     consequence stated above.
  //
  // So this arm is a GENERIC well-formedness guard with several tenants, not a
  // triple-point detector. Do not narrow it to the class you happen to be
  // closing.
  //
  // THE FALLBACK IS THE PASS-THROUGH, NOT A REFUSAL, AND IT IS REPORTED. An
  // input this cannot resolve comes back unchanged: a valid closed complex
  // enclosing the input's own solid, which is WRONG for a self-overlapping mesh
  // and is graded wrong by the output battery on exactly the assertions that
  // say so. It is not an error status, not an empty result and not a rejection
  // - the operator stays total. What it is NOT any more is SILENT: `consistent`
  // is what `resolved` publishes, so a caller can tell the two successful
  // outcomes apart. Before that, `NoError` + manifold + 2-manifold came back
  // either way, and on two coincident cubes `IsSelfIntersecting()` read false
  // while the volume was double the truth.
  // *** THE PARITY COUNT RUNS PAST A FAILED EARLIER ASSERTION WHEN A CALLER
  // ASKED FOR IT, AND THAT IS THE 2026-08-14 REPAIR (`cru-tally-blind`). ***
  //
  // WHAT WAS WRONG. Everything below sat under `if (consistent)`, so a pose
  // that already failed one of the five earlier assertions came back with an
  // EMPTY `ParityTally` - the same value a clean pose gives. It covered 192 of
  // the 1,770 committed poses and 23 of the 47 where the second-end cut term is
  // load bearing, so two lanes graded that term as monotone over half the
  // population it touches. `ParityTally` is now a `std::optional` and this
  // block is what puts a value in it.
  //
  // WHY THE COUNT IS STILL MEANINGFUL THERE, which is the question that decides
  // whether to compute it or to report NOT COMPUTED. `pointsOnEdge` and
  // `pointsOnSegment` are functions of `i12`, `i03`, `delivery`, `triples` and
  // `selfX`, and all five are FULLY BUILT above this line whatever any
  // assertion said - none of them is left half-written by a failure. So the
  // count is a well-posed structural fact about data that exists. What it is
  // NOT past a failed assertion is a VERDICT: `consistent` is already false, so
  // the crossing set is dropped whole below and these lists change nothing. It
  // is a diagnostic, and the header says so.
  //
  // AND THE COUNT IS EXACTLY WHERE AN UPSTREAM SHORTFALL SURFACES - that is
  // this arm's own design intent, written at `kTriplePointOnAllThreeSegments`
  // ("its three arcs still need three ends and the parity arm reports the
  // shortfall"). Reporting the shortfall only when nothing upstream failed
  // reads the intent backwards.
  //
  // RELEASE PAYS NOTHING AND THAT IS SHOWN, NOT ASSERTED: `tally` does not
  // exist there, so `countTheCrossingSet` is `consistent` and `wasConsistent`
  // is a `constexpr true` the front end folds away - the Release
  // `libmanifold.so` is BYTE-IDENTICAL across this commit. A DEBUG caller that
  // passes no tally pays nothing either.
  //
  // `wasConsistent` IS READ BEFORE THE PARITY LOOPS CLEAR `consistent`, so the
  // three assertions at the END of this block keep exactly the reachability
  // they have today: they run when the earlier five held, INCLUDING after a
  // parity failure, and they do not run otherwise.
#ifdef MANIFOLD_DEBUG
  const bool wasConsistent = consistent;
  const bool countTheCrossingSet = consistent || tally != nullptr;
#else
  constexpr bool wasConsistent = true;
  const bool countTheCrossingSet = consistent;
#endif
  // DECLARED OUTSIDE THE BLOCK BECAUSE THE ASSEMBLY IS THE SECOND CONSUMER.
  // `pointsOnSegment` and its receipts are step 6's own and die with it; these
  // ends are the same decision travelling on to `AssembleRetainedSurface`,
  // which writes them into the face-pair lists `AppendNewEdges` pairs up. When
  // the block does not run there are no ends and the assembly is exactly what
  // it is today.
  std::vector<SharedVertexSegmentEnd> sharedVertexEnds;
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
  // Step 6's per-face slot count, carried to the assembly for
  // `slotsPerFaceIsTheBudget`. Empty unless step 6 counted it.
  Vec<int> stepSixSlots;
#endif
  if (countTheCrossingSet) {
    std::unordered_map<int, int> pointsOnEdge;
    // THE END A SOURCE EDGE'S OWN RETAINED SET ACTUALLY REACHES.
    //
    // `i03[v] != 0` says `v` owns an output slot SOMEWHERE in its star. **That
    // sentence was FALSE at 76 vertices until 2026-09-04** - the retention's
    // `cut` branch re-asserted the bit from its own previous value for a face
    // the fuse had dropped, so a vertex whose whole star was gone still owned a
    // slot (`cru-claude-perface`; the repair and both populations are at the
    // `need` loop in `ProtoFaceBitRetention`). It does
    // NOT say the piece of THIS source edge adjacent to `v` is retained, and
    // the law below counts ends of retained pieces of THIS edge. The separating
    // evidence is the cut's own SENSE, which every writer already carries: a
    // cut with `isStart` begins a piece running UP the edge, so nothing below
    // it is retained and the low endpoint ends no piece here.
    //
    // THE ASSEMBLY AGREES BY CONSTRUCTION: `AppendPartialEdges` pairs the
    // sorted ends of `edgesP[he]` start to end, so an endpoint below a
    // starting cut ends no piece there either.
    struct EdgeEndSense {
      double along = 0.0;
      int collisionId = 0;
      bool isStart = false;
      bool set = false;
    };
    std::unordered_map<int, std::array<EdgeEndSense, 2>> edgeEnds;
    // The SAME ordering `AssembleRetainedSurface` uses: position along the
    // edge's own vector, `collisionId` breaking an exact tie, so two writers at
    // one position resolve the same way in both places.
    const auto chargeEdge = [&](int he, int n, const vec3& pos, bool isStart,
                                int collisionId) {
      pointsOnEdge[he] += n;
      const vec3 edgeVec = in.vertPos_[in.halfedge_.End(he)] -
                           in.vertPos_[in.halfedge_.Start(he)];
      const EdgeEndSense here{la::dot(pos, edgeVec), collisionId, isStart,
                              true};
      std::array<EdgeEndSense, 2>& seen = edgeEnds[he];
      const auto below = [](const EdgeEndSense& a, const EdgeEndSense& b) {
        return a.along < b.along ||
               (a.along == b.along && a.collisionId < b.collisionId);
      };
      if (!seen[0].set || below(here, seen[0])) seen[0] = here;
      if (!seen[1].set || below(seen[1], here)) seen[1] = here;
    };
    const auto edgeEndpointTerm = [&](int he) {
      const int lo = std::abs(i03[in.halfedge_.Start(he)]);
      const int hi = std::abs(i03[in.halfedge_.End(he)]);
      const auto found = edgeEnds.find(he);
      // An edge with no charge keeps today's answer by construction: it has no
      // sense to read, and `kWholeEdgeInclusion` below owns the uncut case.
      if (found == edgeEnds.end()) return lo + hi;
      return (found->second[0].isStart ? 0 : lo) +
             (found->second[1].isStart ? hi : 0);
    };
    std::map<std::pair<int, int>, int> pointsOnSegment;
    std::set<SegmentEndReceipt> deliveredSegmentEnds;
    // THE RECEIPT IS KEYED BY THE END'S POSITION BITS. A transverse row, a
    // triple point (`faces[3]` only) and an edge-pair event all name no source
    // vertex, so the key is the constructed position, declared.
    const auto chargeSegmentEnd = [&](const std::pair<int, int>& faces, int n,
                                      const vec3& pos) {
      pointsOnSegment[faces] += n;
      deliveredSegmentEnds.insert({faces, PositionBits(pos)});
    };
    // HALF-SLOTS, the same arithmetic `SizeOutput` sizes its buffers with,
    // because a check that counts a face's halfedges differently from the
    // allocator that reserves them checks nothing.
    //
    // *** THIS PARAGRAPH USED TO SAY "deliberately the SAME FUNCTION" AND THAT
    // WAS FALSE, which is what let `kFacePolygonSlots` report a face the
    // allocator gives nothing. The whole-face zero is mirrored below and the
    // difference it repairs is measured there. The corner visits
    // `AssembleRetainedSurface` hands `SizeOutput` (`extraHalfSlots`) are
    // added to it just before `kFacePolygonSlots` reads it, through the same
    // two functions (`CornerVisitHalfSlots`, `EdgeEndsWrittenAt`), once the
    // shared-vertex ends are charged; they are even, so they cannot change the
    // parity this reads. What this step cannot see is which of those ends the
    // assembly writes, which it decides from its own face-pair lists (a list of
    // one point); this counts every end charged. (A sentence here used to say
    // `SizeOutput` also consumes returned boundary substitutions; that
    // producer is deleted, see `CoplanarFusion`.)
    Vec<int> slotsPerFace(in.NumTri(), 0);
    if (wasConsistent) {
      for (size_t t = 0; t < in.NumTri(); ++t)
        for (const int c : {0, 1, 2})
          slotsPerFace[t] += 2 * std::abs(i03[in.halfedge_.Start(3 * t + c)]);
      AddCrossingHalfSlots(in, selfX.p1q2, i12, triples.faces, triples.mask,
                           delivery, slotsPerFace, &selfX, &edgePairState);
      // AND A DROPPED FACE IS ALLOCATED NOTHING, WHICH THIS COUNT HAS TO SAY.
      // `SizeOutput`'s fuse arm sets `sidesPerFaceP[t] = 0` at a fused face and
      // nothing above does - the corner term charges two half-slots per
      // INCLUDED corner, and a dropped face's corners are legitimately included
      // whenever another face still needs them. So the two numbers came apart
      // exactly where the paragraph above promises they do not, and
      // `kFacePolygonSlots` read a face the allocator gives NOTHING as a
      // four-half-slot polygon. MEASURED on `Cube({2,2,2}).Refine(2)` against
      // itself translated by `(1,1,1)`: eight faces report `n = 4` under a
      // per-face drop, every one of them a dropped face with two included
      // corners and one buried one, and every one of them allocated zero.
      //
      // THE ASSERTION ITSELF IS UNCHANGED AND IS RIGHT - a face is either
      // dropped entirely or bounded by a real polygon. It is the QUANTITY that
      // was not the allocator's.
      if (fusion.Any())
        for (size_t t = 0; t < in.NumTri(); ++t)
          if (fusion.FragDropped(static_cast<int>(t))) slotsPerFace[t] = 0;
    }
    for (size_t k = 0; k < i12.size(); ++k) {
      const int n = std::abs(i12[k]);
      if (n == 0) continue;
      const vec3& ownPosition = selfX.v12[k];
      chargeEdge(selfX.p1q2[k][0], n, ownPosition, i12[k] < 0,
                 walkRank[k] >= 0 ? walkRank[k] : static_cast<int>(k));
      for (int o = delivery.Begin(k); o < delivery.End(k); ++o)
        chargeSegmentEnd(delivery.pairs[o].faces, n, ownPosition);
    }
    for (size_t event = 0; event < selfX.edgePair.size(); ++event) {
      if (!edgePairState.active[event]) continue;
      for (const int view : {0, 1})
        if (edgePairState.cut[event][view])
          chargeEdge(ForwardEdge(in, selfX.edgePair[event].edges[view]), 1,
                     selfX.edgePair[event].pos,
                     edgePairState.cutIsStart[event][view] != 0,
                     static_cast<int>(selfX.p1q2.size() + event));
      for (int o = edgePairState.Begin(event); o < edgePairState.End(event);
           ++o)
        chargeSegmentEnd(edgePairState.pairs[o].faces, 1,
                         selfX.edgePair[event].pos);
    }
    // A triple point is a point on each of its three face-pair segments and a
    // slot on each of its three faces. Counting it HERE, in the same terms as
    // a crossing, is what makes the parity arm see an even list instead of an
    // odd one - the arm itself is untouched. (`AddCrossingHalfSlots` above
    // already charged its slots.)
    for (size_t t = 0; t < triples.faces.size(); ++t) {
      const std::array<int, 3>& triple = triples.faces[t];
      if (triples.Delivers(t, 0))
        chargeSegmentEnd({triple[0], triple[1]}, triples.Deliveries(t, 0),
                         triples.pos[t]);
      if (triples.Delivers(t, 1))
        chargeSegmentEnd({triple[0], triple[2]}, triples.Deliveries(t, 1),
                         triples.pos[t]);
      if (triples.Delivers(t, 2))
        chargeSegmentEnd({triple[1], triple[2]}, triples.Deliveries(t, 2),
                         triples.pos[t]);
    }
    ChargeSharedVertexSegmentEnds(
        in, moveParts, pointsOnSegment, deliveredSegmentEnds, fusion,
        triples.cornerPieceDropped, &sharedVertexEnds);
    // THE TWO PARITY ASSERTIONS, AND THE READOUT IS THEIR OWN CONDITION.
    //
    // WHY THE RAISE IS AFTER THE LOOP AND NOT INSIDE IT, WHICH IS WHERE IT
    // USED TO BE. `DEBUG_ASSERT` THROWS, so an assertion inside the loop ends
    // the run at the FIRST odd entry and NOTHING AFTER IT IS EVER EVALUATED -
    // not the rest of that map, and not the second map at all. On a change
    // that clears one odd list the `raisedAt` column then moves to the next
    // assertion and reads as RELOCATION, which is indistinguishable in that
    // build from trading one defect for another (lane-preamble 8.815). The
    // honest counts only existed in a RELEASE run, where `DEBUG_ASSERT`
    // compiles out and both loops complete - i.e. in the one build where
    // nothing could read them. Counting first and raising second makes the
    // two builds agree on WHAT WAS FOUND and disagree only on what happens
    // next, which is the whole intent of an assertion.
    //
    // RELEASE IS UNTOUCHED BY THIS. `DEBUG_ASSERT` expands to nothing there
    // (`optional_assert.h`), so release already ran both loops to completion
    // and already set `consistent` from every entry; the enforcement is the
    // branch and the branch has not moved. MEASURED, not argued: the Release
    // `libmanifold.so` is BYTE-IDENTICAL across this commit.
    //
    // `odd` IS THE `ParityTally` THE CALLER ASKED FOR when it asked for one,
    // and a scratch one otherwise, so the assertion's condition and the
    // published readout are THE SAME OBJECT. A readout that disagreed with the
    // assertion is not expressible here - that is the point of it, and it is
    // why this is not a predicate a test could call for itself
    // (`remove_overlaps3.h`, `ParityTally`).
#ifdef MANIFOLD_DEBUG
    // THE COUNT RAN, SO THE OPTIONAL GETS A VALUE - this line is what separates
    // COMPUTED-AND-EMPTY from NEVER-COMPUTED, and `emplace` on an already
    // engaged optional destroys the old value, so it is ALSO the clear.
    //
    // Without a clear, a caller who reuses one `ParityTally` across two calls
    // carries the first call's odd edges into the second - and because the
    // assertions read `empty()` off this same object, a stale entry does not
    // merely publish a wrong list, it RAISES on a clean mesh. Found by
    // `cru-codex-gate2` (verdict 10) hours after this was landed; the tests all
    // happened to use a fresh object, which is exactly the shape of fixture
    // that cannot see its own defect class. The `reset()` at the top of this
    // function closes the other half of that: the routes that never get here.
    ParityCounts scratch;
    if (tally != nullptr) tally->emplace();
    ParityCounts& odd = tally != nullptr ? **tally : scratch;
#endif
    for (const auto& entry : pointsOnEdge) {
      const int edge = entry.first;
      const int total = entry.second + edgeEndpointTerm(edge);
      if (total % 2 == 0) continue;
      consistent = false;
#ifdef MANIFOLD_DEBUG
      odd.oddSourceEdges.push_back(edge);
#endif
    }
    for (const auto& entry : pointsOnSegment) {
      if (entry.second % 2 == 0) continue;
      consistent = false;
#ifdef MANIFOLD_DEBUG
      odd.oddFacePairSegments.push_back(entry.first);
#endif
    }
#ifdef MANIFOLD_DEBUG
    // SORTED, so a caller diffing two runs compares SETS however it does it.
    // `pointsOnEdge` is an `unordered_map` and its bucket order MOVES when the
    // key set changes; `pointsOnSegment` is ordered already and is sorted here
    // anyway, because one contract with one spelling is what a reader can rely
    // on.
    std::sort(odd.oddSourceEdges.begin(), odd.oddSourceEdges.end());
    std::sort(odd.oddFacePairSegments.begin(), odd.oddFacePairSegments.end());
    DEBUG_ASSERT(odd.oddSourceEdges.empty(), topologyErr,
                 "kSourceEdgeParity: a source edge carries an even number "
                 "of retained points, counting its endpoints' inclusion, "
                 "because every retained piece of it has two ends");
    DEBUG_ASSERT(odd.oddFacePairSegments.empty(), topologyErr,
                 "kFacePairSegmentParity: a face-pair segment carries an "
                 "even number of retained points, because every retained "
                 "piece of it has two ends");
#endif
    // *** THE REMAINING THREE ARMS OF STEP 6 STAY BEHIND THE EARLIER FIVE, AND
    // THAT IS DELIBERATE. *** `wasConsistent` is the value `consistent` had at
    // the top of this block, so these three run in exactly the cases they ran
    // in before the parity count was let through: when the earlier five held,
    // including after a parity failure has just cleared `consistent`. Only the
    // parity count above was widened, because only the parity count has a
    // readout for a caller to read. `slotsPerFace` is theirs and is filled
    // under the same guard - an unfilled one would make `kFacePolygonSlots`
    // report every face as dropped.
    //
    // THEIR BLINDNESS IS THE SAME SHAPE AND IS NOT FIXED HERE. Widening them
    // costs a whole-mesh loop and a `SizeOutput`-shaped count on inputs that
    // already failed, and buys nothing until something reads the answer. Named
    // in `ParityTally`'s header so it is a declared gap rather than a silence.
    if (wasConsistent) {
      // THE WHOLE-EDGE INVARIANT, STATED WHERE IT IS ENFORCED: A SOURCE EDGE
      // WITH NO RETAINED CROSSING HAS EQUAL INCLUSION AT ITS TWO ENDPOINTS.
      //
      // Nothing stated it before and it is what the producers depend on.
      // `DuplicateHalfedges` reads `i03[startVert]` ONCE -
      // at the endpoint with the smaller INDEX, which is the representative it
      // and `Intersect12_`'s box function both use - and charges `|inclusion|`
      // slots to BOTH faces of the edge. `CountVerts` charges each
      // face the sum over ITS OWN three corners. Those two counts agree on an
      // uncut edge only under this invariant, and when they disagree the
      // shortfall is exactly `|i03[b]| - |i03[a]|`: an UNDER-fill leaves a face
      // with an unwritten halfedge, and an OVER-fill writes past the face's
      // slot range - past the end of the whole buffer when the face is the last
      // one, which is an ASan-confirmed heap-buffer-overflow WRITE on an
      // 8-triangle input in the SHIPPING build
      // (`AWholeEdgeWithUnequalEndpointInclusionDoesNotOverrun`).
      //
      // Upstream holds it for free and so never had to say it: an edge whose
      // endpoints differ in inclusion is necessarily CUT by the other operand,
      // so it is never whole. One operand breaks that, because a source vertex
      // whose label is wrong changes `i03` without producing any crossing.
      //
      // SCOPED TO EDGES WITH NO RETAINED CROSSING, and the wider version would
      // be WRONG. A CUT edge legitimately has unequal endpoints - the buried
      // corner of two overlapping cubes reads `i03 = 0` beside neighbours
      // reading 1 - and its face polygon is still well formed, because the
      // crossing point and the intersection-segment piece supply the slot.
      // Requiring equality everywhere would decline the very input this
      // operator exists to resolve. Enforcement tier: TESTS/SANITIZERS is not
      // enough here (the existing `PairUp` DEBUG_ASSERT is inert by default),
      // so this is a real branch on the shipped path.
      //
      // *** AND SCOPED TO THE EDGES ITS OWN TWO CONSUMERS ACTUALLY READ, WHICH
      // IS A NARROWING OF THE ASSERTION AND NOT OF THE CODE UNDER IT. *** The
      // sentence above names `DuplicateHalfedges` and `CountVerts` as the
      // things that assume this, and on a source edge with BOTH FACES DROPPED
      // neither of them ever looks:
      //
      //   * `DuplicateHalfedges` returns at `wholeHalfedgeP[idx]`, and the
      //     assembly clears that flag for BOTH halves of any source edge with a
      //     dropped face (`THE WELD'S HALFEDGE HALF`, first clause). So the
      //     writer this invariant protects cannot reach the edge.
      //   * `SizeOutput` zeroes a dropped face's slots, so with both faces
      //     dropped there is no surviving face to charge. (A handoff debit that
      //     read `i03` at a replaced source-edge endpoint here is deleted.)
      //
      // AN EDGE WITH EXACTLY ONE FACE DROPPED IS STILL ASSERTED, because the
      // second consumer does read it there. That is the half that keeps this
      // check load bearing, and it is why the scope is `both` rather than
      // `either`.
      //
      // *** THE PARAGRAPH THAT USED TO STAND HERE WAS REFUTED AT THE CODE, AND
      // THE ASSERTION IS NARROWED TO THE HALF ITS CONSUMERS ACTUALLY NEED. ***
      // It argued the narrowing above is not a hole "as the structure rather
      // than as a measurement": `i03[v]` is "does `v` corner any RETAINED
      // face", so an unequal-ends uncut edge has an endpoint cornering no
      // retained face, hence every face of that endpoint's star is dropped,
      // hence it is always a both-dropped edge.
      //
      // THE PREMISE IS FALSE, and `ProtoFaceBitRetention` is where it fails.
      // Its per-corner vote is
      //     stackCut[t] ? Include(...) : cut[t] ? i03[v] != 0 : keep[t]
      // (plus, since `cru-claude-rimbit`, `|| faceW[t] == 1` on a face cut only
      // at its rim, at a vertex no record pierces inside a flat facet - which
      // does not change the argument below for an interior-cut face)
      // so on a CUT face the corner inherits the PRE-EXISTING winding
      // inclusion instead of the face's keep bit. A retained cut face therefore
      // votes NO for a corner lying outside the solid, and that corner reads
      // `i03 = 0` while cornering a retained face. `i03[v] = "corners a
      // retained face"` holds only for a vertex whose star contains no cut
      // face. MEASURED at
      // `MinReproWitness.TheTransverseSixTriangleMemberRefuses` (six triangles,
      // one crossing): the inner apex `(0.5,0.5,-6)` reads `i03 = 0` -
      // correctly, it is outside the outer tetrahedron - while two of its three
      // faces are retained and cut, so both of its uncut edges to the base rim
      // report here and NEITHER is a both-dropped edge.
      //
      // WHAT SURVIVES IS THE OVER-FILL DIRECTION, AND IT IS A NECESSITY
      // ARGUMENT FROM THE TWO CONSUMERS' OWN ARITHMETIC RATHER THAN A CHOICE.
      // `DuplicateHalfedges` writes `WholeEdgeCopies` copies of the edge into
      // each of its two faces - `|i03[start]|`, where `start` is the
      // SMALLER-INDEX endpoint (it returns early on `startVert >= endVert`),
      // except where exactly one end is a vertex at which two sheets cross.
      // Each written copy spends one halfedge end at `start` and one at `end`.
      // The corner term funds `|i03[c]|` ends at each corner `c` of the face.
      // So the write fits exactly when the count is at most `|i03|` at BOTH
      // ends, and more than that is the OVER-fill - the ASan-confirmed
      // heap-buffer-overflow WRITE named above, which happens BEFORE any later
      // check can run and so has no other detector. That inequality is what
      // is asserted now.
      //
      // AND A SANITIZER IS NOT THAT DETECTOR, MEASURED 2026-10-16
      // (`cru-claude-rimbit`). With this branch and `kFacePolygonSlots`' both
      // removed, the whole ledger under the UNSCOPED rim-cut vote (the held
      // arm, without `pierced`) over-fills 55 faces on 15 poses and an ASan
      // build reports NONE of them: an over-fill lands in the NEXT face's
      // window, inside one allocation, and only the last face of the buffer can
      // run off its end. The branch below is the guard; with it in, the same
      // sweep over-fills 0 faces (that sanitizer build, DEBUG/no-assert, read
      // through `kFaceBagFillsExactly`'s own receipt).
      //
      // THE OTHER DIRECTION IS NOT A DEFECT BY ITSELF AND IS DECIDED WHERE IT
      // IS DECIDABLE. `|i03[start]| < |i03[end]|` writes FEWER copies than the
      // corner term pays at `end`, which cannot overrun anything; whether that
      // is a real shortfall depends on whether some OTHER writer ends a
      // halfedge there, and no local test of one edge can know that. At the
      // witness above one does, the face-pair chord (5.17) delivers: the pose
      // assembles a bag that fills EXACTLY and publishes the exact truth
      // `32/21` with `IsManifold` and `Is2Manifold` on the raw output. The
      // assembly's corner budget (`CornerVisitHalfSlots`) reads this edge's
      // copies at `end` as zero through `EdgeEndsWrittenAt`, so where nothing
      // else ends there either it takes the corner's visit back and the bag
      // fills; where an odd number of halfedges ends there the bag is open,
      // which `kFaceBagFillsExactly` reports in DEBUG+ASSERT and
      // `FaceBagsCloseIntoCycles` reports in BOTH builds through `openBag`.
      // (This paragraph used to cite `bicone.edge` raising
      // `kFaceBagFillsExactly`; it resolves at its exact truth `16/3` since
      // 2026-09-01, pinned by
      // `MinReproWitness.TheEdgeContainedSixTriangleMemberStillRefusesAtOpenCycle`.)
      //
      // Enforcement tier: this stays a real branch on the shipped path, for the
      // same reason the paragraph above gives - `PairUp`'s own `DEBUG_ASSERT`
      // is inert by default.
      for (size_t idx = 0; idx < in.halfedge_.size(); ++idx) {
        const int start = in.halfedge_.Start(idx);
        const int end = in.halfedge_.End(idx);
        if (start >= end) continue;
        if (pointsOnEdge.count(static_cast<int>(idx)) != 0) continue;
        if (fusion.FragDropped(static_cast<int>(idx) / 3) &&
            fusion.FragDropped(in.halfedge_.Pair(static_cast<int>(idx)) / 3))
          continue;
        const int copies = std::abs(
            WholeEdgeCopies(i03, sheetsCross, edgeKept, static_cast<int>(idx),
                            static_cast<int>(start), end));
        const bool writeFits =
            copies <= std::abs(i03[start]) && copies <= std::abs(i03[end]);
        DEBUG_ASSERT(writeFits, topologyErr,
                     "kWholeEdgeInclusion: a source edge with no retained "
                     "crossing is written into its two faces WholeEdgeCopies "
                     "times, so it must not exceed the ends either corner is "
                     "funded for");
        if (!writeFits) consistent = false;
      }
      // THE CORNER VISITS, THE ALLOCATOR'S OWN COUNT. `SizeOutput` funds
      // `|i03|` per included corner, half the crossing half-slots, and the
      // `extraHalfSlots` the assembly hands it: per corner the visits the face
      // actually makes, `(r + k) / 2`, less the one the corner term paid
      // (`CornerVisitHalfSlots`). That correction is added here with the same
      // two functions, so this grades the allocator's number and not a
      // neighbour of it; it is even, so it moves no parity this reads. The
      // two readings it takes are this step's own: the cut's sense from the
      // parity law's `edgeEnds` (the writer's rule, `edgeEndpointTerm`), an
      // edge the fuse withdraws read as uncut as the assembly withdraws it
      // (`FusedFaceWithdrawsPartialEdge`), and `k` from the ends charged here
      // (`sharedVertexEnds`), of which the assembly writes the ones whose
      // face-pair list holds one point. Where it subtracts, a face the
      // correction leaves under six half-slots is reported below as not a
      // polygon rather than handed to the writers.
      //
      // NO DEBIT FOR AN ENDPOINT THE WRITER LEAVES OUT, BECAUSE THE ALLOCATOR
      // HAS NONE: the corner visits above count halfedges that END at a corner,
      // not endpoint copies. An endpoint copy the writer leaves out
      // frees one half-slot at that corner. Where an intersection segment ends
      // at that vertex (`ChargeSharedVertexSegmentEnds`) the segment spends it
      // and the face's total is even; where none does the total is odd and this
      // arm reports it. A face is either dropped entirely or bounded by a real
      // polygon. `AssembleHalfedgeLoops` states the same thing
      // (`face_op.cpp:115-120`) and states it as an assertion, which is inert
      // by default. The count is in HALF-SLOTS, so the polygon floor of three
      // halfedges is six of them - and an ODD total is itself a defect, because
      // every piece and every new edge has two ends.
      {
        const auto cutEndAt = [&](int h) {
          int key = h;
          auto found = edgeEnds.find(key);
          if (found == edgeEnds.end()) {
            key = in.halfedge_.Pair(h);
            found = edgeEnds.find(key);
          }
          if (found == edgeEnds.end() ||
              FusedFaceWithdrawsPartialEdge(in, fusion, key))
            return CutEnd::kUncut;
          const bool written =
              key == h ? !found->second[0].isStart : found->second[1].isStart;
          return written ? CutEnd::kWritten : CutEnd::kNotWritten;
        };
        const Vec<int> visits = CornerVisitHalfSlots(
            in, i03.cview(), sharedVertexEnds, fusion, [&](int h) {
              return EdgeEndsWrittenAt(
                  i03.cview(), sheetsCross.cview(), edgeKept.cview(), h,
                  in.halfedge_.Start(h), in.halfedge_.End(h), cutEndAt(h),
                  !fusion.FragDropped(h / 3) &&
                      !fusion.FragDropped(in.halfedge_.Pair(h) / 3));
            });
        for (size_t t = 0; t < visits.size(); ++t) slotsPerFace[t] += visits[t];
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
        stepSixSlots = slotsPerFace;
#endif
      }
      for (const int n : slotsPerFace) {
        const bool boundedOrDropped = n == 0 || (n >= 6 && n % 2 == 0);
        DEBUG_ASSERT(boundedOrDropped, topologyErr,
                     "kFacePolygonSlots: a face is either dropped entirely or "
                     "bounded by a polygon - at least six half-slots, and an "
                     "even number of them");
        if (!boundedOrDropped) consistent = false;
      }
    }
  }

  // THE PASS-THROUGH - a crossing set that did not come out self-consistent is
  // dropped whole and the input's own solid is retriangulated instead. It is a
  // lambda again as of 2026-08-13, and for the reason it originally was: there
  // are TWO callers. The second is the open-bag arm below.
  const auto dropTheCrossings = [&] {
    selfX = Intersections{};
    i12 = Vec<int>();
    triples = TriplePoints{};
    delivery = SegmentEndpoints{};
    edgePairState = EdgePairEvents{};
    fusion = CoplanarFusion{};
    i03 = Vec<int>(in.NumVert(), 1);
    // The ends name face pairs of the crossing set that is being thrown away,
    // so they go with it. The pass-through assembles the input's own triangles
    // and has no face-pair segment for them to end.
    sharedVertexEnds.clear();
  };
  if (!consistent) dropTheCrossings();

  bool wasCancelled = false;
  bool openBag = false;
  // THE COUNT IS TAKEN FROM THIS CALL AND NOT FROM THE FALLBACK ONE, because
  // this is the assembly that graded the surface the operator wanted to
  // publish; the fallback assembles the input's own triangles and its bags
  // close by construction. A null pointer here - every release caller, since
  // the parameter does not exist there - leaves the predicate's own early
  // return at the first open face.
  int* openFacesArg = nullptr;
#ifdef MANIFOLD_DEBUG
  int openFaces = 0;
  if (openBags != nullptr) openFacesArg = &openFaces;
#endif
  Manifold::Impl outR = AssembleRetainedSurface(
      in, ctx, i03, i12, selfX, triples, delivery, edgePairState, fusion,
      tripleAt, sharedVertexEnds, &wasCancelled, &openBag, openFacesArg,
      &walkRank, &sheetsCross, &edgeKept,
#if defined(MANIFOLD_DEBUG) && defined(MANIFOLD_ASSERT)
      consistent && !stepSixSlots.empty() ? &stepSixSlots : nullptr
#else
      nullptr
#endif
  );
  if (wasCancelled) return cancelled();
#ifdef MANIFOLD_DEBUG
  if (openBags != nullptr) openBags->emplace(openFaces);
#endif

  // THE ELEVENTH CONSISTENCY SITE, AND THE ONLY ONE THAT CANNOT BE ASKED BEFORE
  // THE ASSEMBLY RUNS. `FaceBagsCloseIntoCycles` is a statement about the bag
  // the assembly FILLS, so unlike the ten above it there is nothing to test
  // until the fill has happened - which is why it reports back through an
  // out-parameter instead of joining the block above. When it fires, the
  // crossing set is dropped exactly as an inconsistent one is and the input's
  // own solid is assembled instead: same route, same `resolved == false`, same
  // published surface an assert build would have raised on.
  //
  // WHY A SECOND ASSEMBLY RATHER THAN A REPAIR: an open bag means the retained
  // region is not a closed set of loops, and nothing downstream can mend that
  // - `Face2Tri` SEGFAULTS on it in release and the triangulator throws in an
  // assert build. There is no partial answer to keep.
  if (openBag) {
    consistent = false;
    dropTheCrossings();
    openBag = false;
    outR = AssembleRetainedSurface(in, ctx, i03, i12, selfX, triples, delivery,
                                   edgePairState, fusion, tripleAt,
                                   sharedVertexEnds, &wasCancelled, &openBag);
    if (wasCancelled) return cancelled();
    // The pass-through's own bag is the INPUT's, whose faces are its source
    // triangles, so this cannot fire twice. Asserted rather than assumed, and
    // the line after it is TOTALITY rather than defence in depth: the operator
    // must hand back a mesh, and the empty solid the assembly returns on this
    // path is not one. The input is the answer a pass-through was computing
    // anyway.
    DEBUG_ASSERT(!openBag, logicErr,
                 "the pass-through's own face bags do not close into cycles");
    if (openBag) outR = in;
  }

  // (7) IS DELETED, AND THIS IS WHERE IT WAS. It asked
  // `HasCoplanarOverlap(outR)` on the emitted surface and, if the answer was
  // yes, threw that surface away and published the pass-through with
  // `resolved == false`.
  //
  // WHY IT IS GONE, MEASURED (`cru-cleanup-dependency`, 2026-08-08, all five
  // committed families plus a 154-pose sweep built to trigger it):
  //
  //   * OVER 1,712 INPUTS IT FIRED SIX TIMES AND WAS WRONG ALL SIX. Every one
  //     of those six surfaces is `IsManifold`, `Is2Manifold` and encloses the
  //     truth volume to the last digit printed. Its true-positive count is
  //     ZERO. `random.cylinder.51/.60/.111/.114` and `reflex.ell.87/.88`
  //     resolved ONLY because `SimplifyTopology` (since replaced upstream by
  //     `RemoveDegenerates`) erased the evidence before
  //     this line looked - the operator refusing an answer it had already
  //     computed correctly, which is the dependency the owner's finish line
  //     names ("a repair pass is evidence a previous layer didn't do its job").
  //   * IT WAS THE WRONG KIND OF CLAIM. `HasCoplanarOverlap` decides "these two
  //     faces overlap in a set of POSITIVE AREA" with exact-zero sign tests on
  //     CONSTRUCTED, ROUNDED coordinates. Under the inexact contract exactness
  //     belongs to structural facts about the INPUT; a metric claim about our
  //     own output needs a certified bound, not a sign. What it actually found
  //     in all six was a rounding artifact: a face of doubled area 1.7e-17 that
  //     is not exactly `vec3(0.0)` (four poses), and two triangles OF ONE
  //     SOURCE FACE crossing in a wedge because a shared vertex got split by
  //     one ulp (two poses). An independent clip measures those overlaps at
  //     `0.0` to `6.9e-18`.
  //   * WIDENING THE DEGENERACY GUARD WOULD NOT HAVE FIXED IT. Two of the six
  //     carry no degenerate face at all - both triangles have area 2.0 and 0.5.
  //
  // WHERE THE OBLIGATION LIVES NOW - it is NOT retired, and since the owner's
  // 2026-08-09 ruling it is held in TWO places rather than one. "A resolved
  // answer never carries two coincident sheets" is asserted at the publish
  // point below as `kOutputDoubledSheet`, and graded pose by pose by
  // `NoResolvedAnswerCarriesADoubledCoplanarSheet`, which asks
  // `HasCoplanarOverlap` of every resolved answer of every committed family -
  // ALL SEVEN, enumerated by name there rather than assumed. The literal
  // coincident stack the deleted comment feared is adjudicated earlier and by a
  // different mechanism - `CoincidentSheetGroups(in)` at (3.5), whose partition
  // reaches `ProtoFaceBitRetention` and `LabelSides` - which this deletion does
  // not touch. (It named `HasCoincidentSheet` until 2026-08-25; that function
  // was deleted when the partition replaced the bare bit, and the sentence was
  // not swept with it. `comment-symbol-drift.sh` misses this paragraph because
  // it contains the word "deleted" about a DIFFERENT comment and the script
  // exempts such paragraphs as historical.)
  //
  // WHAT IS DELETED IS THIS ARM, NOT THE PREDICATE, AND THE DIFFERENCE IS THE
  // WHOLE POINT. The arm THREW THE SURFACE AWAY and published the pass-through
  // on the strength of a rounded metric claim, on every shipped call. The
  // assertion below publishes exactly the same surface release always
  // published and says so out loud in a debug build. `HasCoplanarOverlap`
  // itself moved out to `test/b3_remove_overlaps3_test.cpp` on 2026-08-09
  // (`6577ebd8`) for want of a shipped caller and came back the same day WITH
  // the caller the ruling created; the round trip is explained at its
  // definition and in `remove_overlaps3.h`.
  //
  // AND THE "SECOND NET" THIS PARAGRAPH USED TO NAME IS NOT ONE, corrected
  // 2026-08-09. It said the enclosed-solid gate also sees a doubled sheet,
  // because two SAME-FACING coincident sheets double-count their region in the
  // divergence-theorem volume and the symmetric difference each family grades
  // against its exact truth therefore catches them. True of that half, and
  // exactly backwards for the other: an ANTI-PARALLEL pair contributes zero to
  // the enclosed volume BY DEFINITION, so the symmetric difference reads 0 on
  // `cop.flip.out.{z,x,y,zm}` while the doubled wall is still in the emitted
  // surface. The class that gate cannot see is not a narrow corner of this
  // obligation; it is half of it, and the test above is the only thing looking
  // at it.
  //
  // WHAT IT COST WHILE IT RAN: a whole face-face self traversal of the OUTPUT
  // on every call that got this far, the same shape as the (3.6) nomination
  // deleted before it (67.47 ms of a 243.93 ms operator at 99,856 faces).

  return publish(std::move(outR));
}
// THE JOIN OF PER-PART ANSWERS, for an input of `kJoinParts` or more parts.
//
// WHAT IT COMPUTES. With `w_i` the winding of part `i` (`SelfMoveParts`) and
// `w = sum_i w_i`, the operator's answer is `{w >= 1}`. Write `#pos(x) =
// sum_i max(w_i(x), 0)` and `#neg(x) = sum_i max(-w_i(x), 0)`, so that
// `w = #pos - #neg`. Then
//
//     {w >= 1} = union over k >= 1 of (O_k - I_k),
//     O_k = {#pos >= k},  I_k = {#neg >= k},
//
// because `#pos - #neg >= 1` exactly when some `k >= 1` has `#pos >= k >
// #neg`. Each part contributes its OUTWARD levels `{w_i >= k}` (the one-pass
// operator at that level) and its INWARD levels `{-w_i >= k}` (the same pass
// on the part reversed, which winds `-w_i`). A part's own levels are nested,
// so for one part `{max(w_i, 0) >= k}` IS `{w_i >= k}`. Levels of a sum of
// parts come by halves (`CountLevels`). Only `k <= |I| + 1` is needed, with
// `|I|` the number of inward levels: past the last one every inward level is
// empty and each outward level lies inside outward level `|I| + 1`. With no
// inward region anywhere this is the plain union of the parts' answers
// `{w_i >= 1}`.
//
// WHAT DECIDES A THREE-PART CORNER. Each part is resolved alone, so no pass
// sees two parts meeting. Parts meet only inside upstream's booleans, each of
// which takes its own move of its own two operands - so a corner where three
// parts meet is decided pair by pair, in the order the booleans run, and not
// as one configuration of the whole input. Upstream's batch union picks that
// order: it composes leaves whose boxes are disjoint, then unions the
// smallest leaves by vertex count first, breaking a tie by the order the
// leaves were handed over. The join hands them over in rank order
// (`SelfMoveParts`, by smallest vertex position) and splits its levels by
// rank, so the numbering of the input reaches the order only through a tie of
// vertex counts among parts that share their smallest vertex position.
//
// WHAT IS PUBLISHED. The surface upstream's booleans build. Every face of it
// comes from a face of a part's answer, so its relation reads back to `in`
// through the part (`GatherComponent` keeps `in`'s relation and properties)
// and the pass (`CreateProperties`, `UpdateReference`): each output triangle
// names the input mesh's `originalID` and the input triangle's `faceID`, and
// its properties are interpolated from the input's.
//
// THE RECEIPT. Resolved exactly when every pass resolved and every boolean
// returned `NoError`. Nothing here catches: in a build with assertions on, a
// pass's failed assertion raises out of the operator. Without them the pass
// republishes its part's own input mesh, that part's levels end there, and
// the join composes that mesh with the rest. The surface published is then
// upstream's boolean of it - not the answer - and the receipt is false.
//
// THE DEBUG READOUTS (`ParityTally`, `OpenFaceBagCount`) are about one pass's
// crossing set. The join runs many passes over meshes that are not `in`, so it
// leaves both NOT COMPUTED.
//
// PROGRESS. Like the pass, the join uses `ctx` for cancellation only. The
// booleans are given no context, so they publish no phases against a
// denominator that does not count them. Cancellation is checked between them.
constexpr int kJoinParts = 3;

using JoinLeaf = std::shared_ptr<CsgLeafNode>;

JoinLeaf JoinLeafOf(Manifold::Impl&& impl) {
  return std::make_shared<CsgLeafNode>(
      std::make_shared<const Manifold::Impl>(std::move(impl)));
}

bool JoinEmpty(const JoinLeaf& leaf) { return leaf->GetImpl()->IsEmpty(); }

// One upstream boolean over leaves, with the receipt's status check.
JoinLeaf JoinBoolean(const std::vector<JoinLeaf>& operands, OpType op,
                     bool* all) {
  if (operands.size() == 1) return operands.front();
  std::vector<std::shared_ptr<CsgNode>> children(operands.begin(),
                                                 operands.end());
  JoinLeaf out = std::make_shared<CsgOpNode>(children, op)->ToLeafNode();
  const bool ok = out->GetImpl()->status_ == Manifold::Error::NoError;
  DEBUG_ASSERT(ok, logicErr,
               "an upstream boolean of two valid solids returns NoError");
  if (!ok) *all = false;
  return out;
}

// The part of rank `rank`, alone, or reversed: every face of it flipped by
// upstream's `FlipTris` and every normal negated, so it winds `-w_i`.
Manifold::Impl JoinPart(const Manifold::Impl& in, const Vec<int>& rank, int r,
                        bool reversed) {
  Manifold::Impl part;
  const bool any = part.GatherComponent(in, rank, r);
  DEBUG_ASSERT(any, logicErr,
               "every part `SelfMoveParts` ranks carries at least one face");
  if (!reversed) return part;
  Manifold::Impl flipped = part;
  flipped.halfedge_.MakeUnique();
  for_each_n(autoPolicy(flipped.NumTri(), 1e5), countAt(0), flipped.NumTri(),
             FlipTris({flipped.halfedge_}));
  if (part.halfedgeTangent_.size() > 0)
    for_each_n(autoPolicy(part.halfedgeTangent_.size(), 1e5), countAt(0),
               part.halfedgeTangent_.size(),
               TransformTangents({flipped.halfedgeTangent_, 0, la::identity,
                                  /*invert=*/true, part.halfedgeTangent_,
                                  part.halfedge_}));
  for (vec3& n : flipped.faceNormal_) n = -n;
  for (vec3& n : flipped.vertNormal_) n = -n;
  // Every face now shows its original's other side, which is what `backSide`
  // records, as `Boolean3::Result` does for a subtracted operand.
  for (auto& entry : flipped.meshRelation_.meshIDtransform)
    entry.second.backSide = !entry.second.backSide;
  return flipped;
}

// `{sum over lists in [lo, hi) of count >= k}` for `k = 1 .. cap`, from
// lists that are each a part's own nested levels. By halves:
// `{a + b >= k} = A_k + B_k + union over i = 1..k-1 of (A_i ^ B_{k-i})`.
// Levels are nested, so the first empty one ends the list.
std::vector<JoinLeaf> CountLevels(
    const std::vector<std::vector<JoinLeaf>>& lists, size_t lo, size_t hi,
    size_t cap, bool* all, ExecutionContext::Impl* ctx) {
  if (hi <= lo) return {};
  if (hi - lo == 1) {
    std::vector<JoinLeaf> own = lists[lo];
    if (own.size() > cap) own.resize(cap);
    return own;
  }
  const size_t mid = lo + (hi - lo) / 2;
  const std::vector<JoinLeaf> a = CountLevels(lists, lo, mid, cap, all, ctx);
  const std::vector<JoinLeaf> b = CountLevels(lists, mid, hi, cap, all, ctx);
  if (a.empty()) return b;
  if (b.empty()) return a;
  std::vector<JoinLeaf> out;
  for (size_t k = 1; k <= std::min(cap, a.size() + b.size()); ++k) {
    if (IsCancelled(ctx)) return out;
    std::vector<JoinLeaf> terms;
    if (k <= a.size()) terms.push_back(a[k - 1]);
    if (k <= b.size()) terms.push_back(b[k - 1]);
    for (size_t i = 1; i < k; ++i)
      if (i <= a.size() && k - i <= b.size()) {
        const JoinLeaf both =
            JoinBoolean({a[i - 1], b[k - i - 1]}, OpType::Intersect, all);
        if (!JoinEmpty(both)) terms.push_back(both);
      }
    if (terms.empty()) break;
    const JoinLeaf level = JoinBoolean(terms, OpType::Add, all);
    if (JoinEmpty(level)) break;
    out.push_back(level);
  }
  return out;
}

Manifold::Impl JoinParts(const Manifold::Impl& in, const SelfParts& parts,
                         ExecutionContext::Impl* ctx, bool* resolved) {
  ZoneScoped;
  const auto cancelled = []() {
    auto impl = Manifold::Impl();
    impl.status_ = Manifold::Error::Cancelled;
    return impl;
  };
  bool all = true;
  // A level of a part is bounded by the part's triangle count, since a
  // winding number is a signed count of crossings of one ray.
  // Two bounds end the loop on every input in every build. A winding is a
  // signed count of crossings of one ray, so a part's winding never exceeds
  // its triangle count and every level above it is empty: stopping there
  // drops nothing. And a pass that fails an assertion publishes the part's own
  // solid, which is not a level of it, so the part's levels end there with the
  // receipt already false.
  const auto levels = [&](const Manifold::Impl& part, size_t cap,
                          std::vector<JoinLeaf>* out) {
    const size_t top = std::min(cap, part.NumTri());
    for (size_t k = out->size() + 1; k <= top; ++k) {
      bool res = false;
      Manifold::Impl answer =
          RemoveOverlapsPass(part, static_cast<int>(k), ctx, &res
#ifdef MANIFOLD_DEBUG
                             ,
                             nullptr, nullptr
#endif
          );
      if (IsCancelled(ctx)) return false;
      all = all && res;
      if (answer.IsEmpty()) break;
      out->push_back(JoinLeafOf(std::move(answer)));
      if (!res) break;
    }
    return true;
  };

  const Vec<int> rank(parts.rank);
  std::vector<Manifold::Impl> outward, inward;
  std::vector<std::vector<JoinLeaf>> pos(parts.count), neg(parts.count);
  bool anyInward = false;
  for (int r = 0; r < parts.count; ++r) {
    outward.push_back(JoinPart(in, rank, r, /*reversed=*/false));
    inward.push_back(JoinPart(in, rank, r, /*reversed=*/true));
    if (!levels(outward.back(), 1, &pos[r])) return cancelled();
    if (!levels(inward.back(), 1, &neg[r])) return cancelled();
    anyInward = anyInward || !neg[r].empty();
  }

  std::vector<JoinLeaf> terms;
  if (!anyInward) {
    for (const std::vector<JoinLeaf>& p : pos)
      if (!p.empty()) terms.push_back(p.front());
  } else {
    for (int r = 0; r < parts.count; ++r)
      if (!neg[r].empty() &&
          !levels(inward[r], std::numeric_limits<size_t>::max(), &neg[r]))
        return cancelled();
    const std::vector<JoinLeaf> I = CountLevels(
        neg, 0, neg.size(), std::numeric_limits<size_t>::max(), &all, ctx);
    if (IsCancelled(ctx)) return cancelled();
    const size_t cap = I.size() + 1;
    for (int r = 0; r < parts.count; ++r)
      if (!pos[r].empty() && !levels(outward[r], cap, &pos[r]))
        return cancelled();
    const std::vector<JoinLeaf> O =
        CountLevels(pos, 0, pos.size(), cap, &all, ctx);
    if (IsCancelled(ctx)) return cancelled();
    for (size_t k = 1; k <= O.size(); ++k) {
      const JoinLeaf term = k <= I.size() ? JoinBoolean({O[k - 1], I[k - 1]},
                                                        OpType::Subtract, &all)
                                          : O[k - 1];
      if (!JoinEmpty(term)) terms.push_back(term);
    }
  }
  if (IsCancelled(ctx)) return cancelled();
  Manifold::Impl out;
  out.relPrecision_ = in.relPrecision_;
  if (!terms.empty()) out = *JoinBoolean(terms, OpType::Add, &all)->GetImpl();
  if (IsCancelled(ctx)) return cancelled();
  if (resolved) *resolved = all;
  return out;
}

// Whether every face of `in` is cancelled by a face on the same three
// positions running the other way, counted with multiplicity: each oriented
// position triple occurs exactly as often as its reverse. Then the winding
// number is zero off the faces and `{w >= 1}` is empty. Position equality and
// `PositionLess` only. It ignores parts, which is what makes it a check of the
// one-part fuse's empty answer rather than a second copy of it.
bool OpposedCopiesCancel(const Manifold::Impl& in) {
  using Triple = std::array<vec3, 3>;
  const auto less = [](const Triple& a, const Triple& b) {
    for (const int i : {0, 1, 2})
      if (a[i] != b[i]) return PositionLess(a[i], b[i]);
    return false;
  };
  // Each face as its smaller spelling of the two orientations, rotated to
  // start at its smallest corner, with +1 or -1 for which one it is.
  std::vector<std::pair<Triple, int>> faces;
  for (size_t t = 0; t < in.NumTri(); ++t) {
    Triple f, r;
    for (const int i : {0, 1, 2})
      f[i] = in.vertPos_[in.halfedge_.Start(3 * static_cast<int>(t) + i)];
    r = {f[0], f[2], f[1]};
    for (Triple* x : {&f, &r}) {
      int first = 0;
      for (const int i : {1, 2})
        if (PositionLess((*x)[i], (*x)[first])) first = i;
      std::rotate(x->begin(), x->begin() + first, x->end());
    }
    if (less(r, f))
      faces.push_back({r, -1});
    else
      faces.push_back({f, 1});
  }
  std::sort(faces.begin(), faces.end(), [&](const auto& a, const auto& b) {
    return less(a.first, b.first);
  });
  for (size_t i = 0; i < faces.size();) {
    int net = 0;
    size_t j = i;
    for (; j < faces.size() && !less(faces[i].first, faces[j].first); ++j)
      net += faces[j].second;
    if (net != 0) return false;
    i = j;
  }
  return true;
}

// A total order on vectors by value, (x, y, z), a sign bit deciding equal
// values (`-0.0` before `0.0`). Selection only, no arithmetic: the one-part
// fuses use it to pick one of several stored normals, so the pick is a fact
// about the set of candidates and not about which index came first.
bool NormalLess(const vec3& a, const vec3& b) {
  for (const int k : {0, 1, 2}) {
    if (a[k] != b[k]) return a[k] < b[k];
    if (std::signbit(a[k]) != std::signbit(b[k])) return std::signbit(a[k]);
  }
  return false;
}

// ONE ORDERING of a chart orientation: the cross of `q - p` and `r - p` in the
// chart `(u, v)`, with `p` as its origin. Not to be called on its own - which
// endpoint of `p, q` is the origin is a numbering, and the two orderings round
// differently. `ChartCross` below is the one to call.
double ChartCrossOrdered(int u, int v, const vec3& p, const vec3& q,
                         const vec3& r) {
  return (q[u] - p[u]) * (r[v] - p[v]) - (q[v] - p[v]) * (r[u] - p[u]);
}

// Twice the signed area of `p, q, r` in the chart `(u, v)`, spelled so that
// it is EXACTLY ANTISYMMETRIC in `p` and `q`: both orderings are evaluated and
// subtracted, and swapping `p` and `q` presents the same two completed values
// the other way round, which round-to-nearest returns as the exact negation.
// The construction rule is `LinesCoplanar`'s (this file), and so is its
// precondition: no re-association and no contraction of the outer subtraction
// (DECLARED ARITHMETIC, `src/remove_overlaps3.h`, and the build passes
// `-ffp-contract=off`). So its sign, and its magnitude, are facts about the
// unordered segment `{p, q}` and the point `r`, not about which end was named
// first.
double ChartCross(int u, int v, const vec3& p, const vec3& q, const vec3& r) {
  return ChartCrossOrdered(u, v, p, q, r) - ChartCrossOrdered(u, v, q, p, r);
}

// A FACE'S CHART, chosen from the face's positions alone. The drop axis is the
// one along which the face's normal is largest, taken over the three cross
// products the three rotations of its corners give (`max` per component, so a
// rotation of the corners does not move it), with the fixed axis priority of
// `GetAxisAlignedDropAxis` on equal values. `sign` is the face's orientation
// in that chart: +1 or -1 when all three rotations agree on the sign of their
// component along the drop axis, 0 when they do not (a face too thin for its
// orientation to be read, which the caller treats as unreadable).
struct FaceChart {
  int u = 0, v = 1;
  double sign = 0.0;
};

FaceChart FaceChartOf(const Manifold::Impl& in, int tri) {
  vec3 n[3];
  vec3 largest(0.0);
  for (const int r : {0, 1, 2}) {
    const vec3& p0 = in.vertPos_[in.halfedge_.Start(3 * tri + r)];
    const vec3& p1 = in.vertPos_[in.halfedge_.Start(3 * tri + (r + 1) % 3)];
    const vec3& p2 = in.vertPos_[in.halfedge_.Start(3 * tri + (r + 2) % 3)];
    n[r] = la::cross(p1 - p0, p2 - p0);
    largest = la::max(largest, la::abs(n[r]));
  }
  const int drop = GetAxisAlignedDropAxis(largest);
  FaceChart chart;
  chart.u = (drop + 1) % 3;
  chart.v = (drop + 2) % 3;
  if (n[0][drop] > 0.0 && n[1][drop] > 0.0 && n[2][drop] > 0.0)
    chart.sign = 1.0;
  if (n[0][drop] < 0.0 && n[1][drop] < 0.0 && n[2][drop] < 0.0)
    chart.sign = -1.0;
  return chart;
}

// THE CROSSING OF TWO SEGMENTS IN ONE PLANE, AS A FUNCTION OF THE TWO SETS OF
// POSITIONS. `proper` when the open segments `{a, b}` and `{c, d}` cross at one
// point interior to both, and `pos` is then that point.
//
// WHY NOT `a + t (b - a)`, WHICH `InPlaneMeet` BUILDS. Four numberings reach
// that point's bits: which end of the edge is `a`, which spelling of the other
// edge the heights are taken on, which corner of the face its normal takes as
// origin, and which of the two edges is interpolated. A renumbering of the same
// solid then lands the same crossing on other bits, and where the crossing
// survives as a vertex of the output the solid differs between numberings.
// Picking the edge or the end by a coordinate order is no repair: a
// coordinate order may resolve an exact tie but may not select the arguments
// of a rounded computation (8.858043).
//
// THE SPELLING. In the chart that drops the axis `n = cross(b - a, d - c)` is
// largest along, the four weights are `wa = |O(c, d, a)|`,
// `wb = |O(c, d, b)|`, `wc = |O(a, b, c)|`, `wd = |O(a, b, d)|`, with `O` the
// exactly antisymmetric `ChartCross`, and
//
//     pos = ((wb a + wa b) + (wd c + wc d)) / ((wa + wb) + (wc + wd)).
//
// In reals `wb a + wa b = (wa + wb) X` and `wd c + wc d = (wc + wd) X` for the
// crossing `X`, so this is `X`.
//
// THE SAME BITS FOR ALL EIGHT SPELLINGS OF ONE CROSSING, AS A PROOF. Under
// round-to-nearest, `fl(x - y) == -fl(y - x)`, `fl(-x * y) == -fl(x * y)`, and
// `+` and `*` commute exactly. Swapping `a, b` presents `n` and `O(a, b, .)` as
// their exact negations and swaps `O(c, d, a)` with `O(c, d, b)`. Swapping
// `c, d` is the same with the roles exchanged. Swapping the two segments
// presents `cross(d - c, b - a)`, the exact negation of `n`. So under each swap
// `|n|` and the drop axis do not move, each weight is the same value (an
// absolute value forgets the sign), and the point's expression presents the
// same products with the operands of one `+` exchanged. The carry rule below
// reads a set of equal values, with a zero normalized. PRECONDITIONS, each of
// which the argument needs: round-to-nearest-even in the default environment;
// NO CONTRACTION of a product into an add (an FMA rounds `wb * a[k] + wa *
// b[k]` once at one operand order and so breaks the commutation), which
// `CMakeLists.txt` provides as `-ffp-contract=off` in `MANIFOLD_FLAGS` on every
// non-MSVC compiler that accepts it (`check_cxx_compiler_flag(-ffp-contract=off
// HAS_FP_CONTRACT)`), the flags this file is compiled with; and NO
// RE-ASSOCIATION of a sum (DECLARED ARITHMETIC, `src/remove_overlaps3.h`:
// `-ffast-math` and `/fp:fast` are out of contract). MSVC gets `/fp:precise`
// only. Microsoft documents that from Visual Studio 2022 version 17.0
// `/fp:precise` does not contract unless `/fp:contract` is also given, and
// that earlier versions could, so an older MSVC, and a compiler that does not
// accept `-ffp-contract=off`, is OUT OF CONTRACT here. That is read from the
// documentation, not built: no MSVC build was run.
// CHECKED, not proved, by a run: 0 bit differences over 200,000 random
// crossings on tilted planes with full mantissas in all eight spellings,
// against 172,251 for `a + t (b - a)`, and 97,456 with FMA contraction turned
// on, which shows the run can see a broken precondition.
// The weights are positive, so the combination does not cancel. Its error
// against the exact rational crossing of the same stored points measured at
// most 3.1 ulps of the largest coordinate (mean 0.55), against 2.1 (0.27) for
// `a + t (b - a)`. Same order: a reconditioned spelling, not a more accurate
// one.
//
// A COORDINATE BOTH ENDS OF A SEGMENT SHARE IS CARRIED EXACTLY. The point is on
// both segments, so where `a[k] == b[k]` its `k` coordinate is `a[k]` - which
// `a + t (b - a)` gives for free and the weighted form does not (a crossing in
// the plane `x = 1` would read `x = 1` plus an ulp). Where both segments share
// a value in one coordinate the two must be one value for the segments to
// cross. Where they are not (the readings above disagree) the weighted form
// stands. Exact equality of stored coordinates only, and the same rule from
// either segment, so it adds no numbering. A CARRIED ZERO IS `+0.0`: the two
// ends of a segment can store `-0.0` and `0.0`, which compare equal, and the
// carried bits would otherwise be whichever end was named first (a rule on an
// exact tie, with no arithmetic,
// `PartialOpposedFuse.ACarriedZeroHasOneSign`).
//
// BINARY64, a fixed number of operations. No epsilon, band, snap or test of a
// coordinate for being integral or dyadic. Zero `n` (parallel segments) or a
// weight of exactly zero (an end on the other segment's line) is not a proper
// crossing: an end on the other segment is a corner, inserted as itself.
struct CoplanarCrossing {
  bool proper = false;
  vec3 pos;
};

CoplanarCrossing CoplanarSegmentCrossing(const vec3& a, const vec3& b,
                                         const vec3& c, const vec3& d) {
  CoplanarCrossing out;
  const vec3 n = la::cross(b - a, d - c);
  if (n == vec3(0.0)) return out;
  const int drop = GetAxisAlignedDropAxis(n);
  const int u = (drop + 1) % 3, v = (drop + 2) % 3;
  const double oa = ChartCross(u, v, c, d, a), ob = ChartCross(u, v, c, d, b);
  const double oc = ChartCross(u, v, a, b, c), od = ChartCross(u, v, a, b, d);
  const auto opposite = [](double x, double y) {
    return (x < 0.0 && y > 0.0) || (x > 0.0 && y < 0.0);
  };
  if (!opposite(oa, ob) || !opposite(oc, od)) return out;
  const double wa = std::abs(oa), wb = std::abs(ob);
  const double wc = std::abs(oc), wd = std::abs(od);
  const double den = (wa + wb) + (wc + wd);
  // A carried zero is `0.0`: `-0.0 == 0.0`, so two ends can share the value
  // zero with different sign bits, and carrying one end's bits would make the
  // sign a fact about which end was named. Any other carried value has one
  // spelling.
  const auto carry = [](double x) { return x == 0.0 ? 0.0 : x; };
  for (const int k : {0, 1, 2}) {
    const bool ab = a[k] == b[k], cd = c[k] == d[k];
    if (ab && cd && a[k] == c[k])
      out.pos[k] = carry(a[k]);
    else if (ab && !cd)
      out.pos[k] = carry(a[k]);
    else if (cd && !ab)
      out.pos[k] = carry(c[k]);
    else
      out.pos[k] = ((wb * a[k] + wa * b[k]) + (wd * c[k] + wc * d[k])) / den;
  }
  out.proper = true;
  return out;
}
}  // namespace

// THE ONE-PART FUSE OF EXACTLY COINCIDENT OPPOSED SHEETS. It runs at the start
// of `RemoveOverlaps3D`, before the routing by parts and before the move. It
// returns `std::nullopt` - the caller then hands on `in` itself, the same
// object, so nothing about it changes - wherever it leaves the input as it
// is: where there is nothing to fuse, and in every case listed under WHERE IT
// DOES NOT FUSE below. Otherwise it returns the fused mesh.
//
// WHAT IT FUSES. A GROUP is a maximal set of faces of ONE part occupying the
// same three positions (`CoincidentSheetGroups`, `kSamePositionsOnePart`). A
// member FACES like the group's representative when its corners run in the
// same cyclic order, and the other way otherwise. A group with as many members
// facing one way as the other is ZERO-NET: its members cancel exactly in the
// winding number of every point off their common triangle, so removing all of
// them leaves `{w >= level}` unchanged at every level. Owner ruling
// 2026-08-10: exactly coincident opposite-facing faces fuse and the wall goes.
// A group that does not net to zero (two same-facing copies, say) is left
// alone.
//
// WHY ONE PART. Two coincident faces of two different parts are separated by
// the per-part move (`Moved::Self`), which already fuses that contact. A
// group within one part shares the part's one scale and shift, so the move
// cannot separate its members, and before this step nothing else did. Owner
// ruling 2026-11-08: the coincidence grouping stays within one part.
//
// HOW, IN PLACE ON A COPY OF `in`. The members' corners at each position are
// WELDED into one vertex (a `DisjointSets` union per member corner). Every
// member's halfedges are flagged removed the way upstream's `CreateHalfedges`
// flags an opposed pair (start and pair -1), every kept halfedge starts at
// its corner's welded vertex, and a kept halfedge whose pair was a member is
// paired with the kept halfedge running the other way on the same welded
// vertex pair: where a member's edge was paired with a face outside the
// group, the weld puts that face's halfedge on the same vertex pair as the
// matching face across the other member, so the two pair up and the hole
// closes. Upstream's own `RemoveUnreferencedVerts` and `SortGeometry` then
// drop what is no longer referenced and renumber, exactly as at ingest.
//
// WHY IN PLACE AND NOT A RE-INGEST. The move (`Displacements`,
// `boolean3.cpp`) reads `vertNormal_` and `faceNormal_`. A re-ingest runs
// `SetFaceAndVertNormals` over the whole mesh, and an input that came through
// `Impl::Transform` carries normals from `TransformNormals` with other bits on
// tilted faces, so every kept vertex would move by different bits than with
// nothing to fuse (`ExactOpposedFuse.TheStepKeepsTheInputsNormals`, red on the
// re-ingest). Here nothing is recomputed: `SortGeometry` permutes the input's
// own `faceNormal_`, `vertNormal_`, `meshRelation_.triRef`, properties and
// tangents. `epsilon_` is the
// input's, bit for bit (nothing here recomputes it), while `bBox_` is
// recomputed by `SortGeometry` from the kept faces and can only shrink.
//
// A WELDED VERTEX'S NORMAL is one of its copies' input normals, picked by the
// smallest in (x, y, z) order by value, a sign bit deciding equal values
// (`-0.0` before `0.0`). It is not the union-find root's, because the root is
// a numbering (rank, then the lower index): a renumbering of the same solid
// would pick another copy and move the vertex by other bits
// (`ExactOpposedFuse.AWeldedVertexNormalIsNotANumbering`, red on the root
// copy's normal). The set of copies is a fact about the solid, and this is a
// selection, with no arithmetic. Recomputing the normal over the joined fan
// was the other candidate and is not taken: a binary64 sum over a fan depends
// on where the walk starts, which is a numbering again. Like every kept
// vertex's normal, the chosen one was computed over the input's fan, which
// can include faces this step removes.
//
// A WELD CAN PINCH A VERTEX (two cones meeting at one point, a point contact
// of the fused solid). Upstream's `SplitPinchedVerts` splits it into two
// vertices at one position, which is a vertex contact the operator takes as
// input, and each new vertex is given its source's normal and, without
// properties, its own index as property vertex.
//
// NO ARITHMETIC. Position equality and `PositionLess` on stored coordinates,
// integer unions and integer sorts. No epsilon, no band, no snapping, no
// recentering and no test of a coordinate for being integral or dyadic, so a
// tilted or wide-mantissa input is decided exactly as a grid one is.
//
// WHERE IT DOES NOT FUSE, and the operator answers on `in` as it did before
// this step existed:
//   (a) a face outside every zero-net group with two corners the weld would
//       join - a face with two corners at one position, whose two copies
//       are both corners of a member. It would become a face with a repeated
//       vertex, and what pairs across it is not decided here.
//   (b) a directed vertex pair the weld gives to two or more halfedges of
//       faces outside the zero-net groups. Which of them pairs with which is
//       then a choice, and a numbering is not a fact about the solid.
//       Reachable: a doubled slit (a square contour run around twice, each
//       run with a slit at the same place) gives four slit walls at one
//       position, two each way, and four open wall edges at its mouth.
//   (c) two faces outside the zero-net groups that the weld puts on one
//       vertex triple. Facing opposite ways, they would be an opposed pair on
//       one vertex triple, which every later ingest removes on sight, and
//       they are not a group this step fuses (a group of three, two facing
//       one way, say). Facing the same way is (b).
// None of the three is a failed assertion: the step leaves the input as it
// is, and the rest of the operator is total on its own.
std::optional<Manifold::Impl> FuseExactOpposedSheets(const Manifold::Impl& in,
                                                     const SelfParts& parts) {
  ZoneScoped;
  const CoincidentSheets groups =
      CoincidentSheetGroups(in, parts, FaceGrouping::kSamePositionsOnePart);
  if (!groups.any) return std::nullopt;
  const int numTri = static_cast<int>(in.NumTri());
  const auto corner = [&](int t, int i) -> const vec3& {
    return in.vertPos_[in.halfedge_.Start(3 * t + i)];
  };
  // The face's cyclic order, read from its canonical first corner: two
  // members of one group face alike exactly when these agree. A group member
  // has three distinct positions, so the canonical corner exists.
  const auto cycle = [&](int t) {
    const int c = CanonicalFirstCorner(in, t);
    return PositionLess(corner(t, (c + 1) % 3), corner(t, (c + 2) % 3));
  };
  std::vector<int> net(numTri, 0);
  for (int t = 0; t < numTri; ++t) {
    if (groups.multiplicity[t] < 2) continue;
    const int g = groups.representative[t];
    net[g] += cycle(t) == cycle(g) ? 1 : -1;
  }
  std::vector<char> fused(numTri, 0);
  int numFused = 0;
  for (int t = 0; t < numTri; ++t)
    if (groups.multiplicity[t] > 1 && net[groups.representative[t]] == 0) {
      fused[t] = 1;
      ++numFused;
    }
  if (numFused == 0) return std::nullopt;
  // THE EMPTY ANSWER. Every face is a member of a zero-net group, so the
  // input's winding is zero off its faces and its `{w >= 1}` is empty. The
  // pass then receives an EMPTY input, so its own `kOutputNotEmpty` cannot see
  // the non-empty original here, and this assertion stands in for it: it
  // re-reads the cancellation from positions alone, ignoring parts and
  // groups, so a grouping that called a face zero-net when it is not reds
  // here instead of publishing an empty solid.
  if (numFused == numTri) {
    DEBUG_ASSERT(OpposedCopiesCancel(in), logicErr,
                 "kOutputNotEmpty, at the one-part fuse: an input fused to "
                 "nothing has every face cancelled by an opposite copy");
    Manifold::Impl none;
    none.relPrecision_ = in.relPrecision_;
    return none;
  }

  // THE WELD: each member's corner joins the representative's corner at the
  // same position, one union per member corner. The representative's three
  // positions are distinct, so exactly one of its corners matches.
  DisjointSets weld(in.NumVert());
  for (int t = 0; t < numTri; ++t) {
    if (!fused[t]) continue;
    const int g = groups.representative[t];
    if (g == t) continue;
    for (const int i : {0, 1, 2})
      for (const int j : {0, 1, 2})
        if (corner(t, i) == corner(g, j))
          weld.unite(in.halfedge_.Start(3 * t + i),
                     in.halfedge_.Start(3 * g + j));
  }
  const auto root = [&](int h) {
    return static_cast<int>(weld.find(in.halfedge_.Start(h)));
  };
  // (a), (b) and (c) above, over the faces the step keeps. `kept` holds each
  // kept halfedge as {welded start, welded end, halfedge}.
  std::vector<std::array<int, 3>> kept;
  std::vector<std::array<int, 3>> keptTriple;
  kept.reserve(3 * (numTri - numFused));
  keptTriple.reserve(numTri - numFused);
  for (int t = 0; t < numTri; ++t) {
    if (fused[t]) continue;
    std::array<int, 3> r = {root(3 * t), root(3 * t + 1), root(3 * t + 2)};
    if (r[0] == r[1] || r[1] == r[2] || r[2] == r[0]) return std::nullopt;
    kept.push_back({r[0], r[1], 3 * t});
    kept.push_back({r[1], r[2], 3 * t + 1});
    kept.push_back({r[2], r[0], 3 * t + 2});
    std::sort(r.begin(), r.end());
    keptTriple.push_back(r);
  }
  std::sort(kept.begin(), kept.end());
  const auto onePair = [](const std::array<int, 3>& a,
                          const std::array<int, 3>& b) {
    return a[0] == b[0] && a[1] == b[1];
  };
  if (std::adjacent_find(kept.begin(), kept.end(), onePair) != kept.end())
    return std::nullopt;
  std::sort(keptTriple.begin(), keptTriple.end());
  if (std::adjacent_find(keptTriple.begin(), keptTriple.end()) !=
      keptTriple.end())
    return std::nullopt;

  // THE REMOVAL. The kept halfedge running the other way on a welded vertex
  // pair, or -1: by (b) there is at most one.
  const auto partner = [&](int start, int end) {
    const auto it = std::lower_bound(kept.begin(), kept.end(),
                                     std::array<int, 3>{end, start, -1});
    return it != kept.end() && (*it)[0] == end && (*it)[1] == start ? (*it)[2]
                                                                    : -1;
  };
  Manifold::Impl out = in;
  out.halfedge_.MakeUnique();
  const bool hasProp = in.NumProp() > 0;
  for (int t = 0; t < numTri; ++t)
    for (const int i : {0, 1, 2}) {
      const int h = 3 * t + i;
      if (fused[t]) {
        out.halfedge_.Set(h, -1, -1, 0);
        continue;
      }
      const int start = root(h);
      out.halfedge_.SetStart(h, start);
      if (!hasProp) out.halfedge_.SetProp(h, start);
      if (!fused[in.halfedge_.Pair(h) / 3]) continue;
      const int p = partner(start, root(NextHalfedge(h)));
      // EVERY KEPT HALFEDGE WHOSE PAIR WAS A MEMBER HAS ONE. On a welded
      // vertex pair the kept halfedges run as often one way as the other: the
      // input's halfedges do (each is paired with one running the other way)
      // and the members' do (a zero-net group is as many copies of one welded
      // triple each way). By (b) there is one each way.
      DEBUG_ASSERT(p >= 0, logicErr,
                   "the one-part fuse finds a partner for every kept halfedge "
                   "whose pair it removed");
      if (p < 0) return std::nullopt;
      out.halfedge_.SetPair(h, p);
    }
  // The welded vertices' normals, see A WELDED VERTEX'S NORMAL above.
  if (in.vertNormal_.size() == in.NumVert()) {
    for (int t = 0; t < numTri; ++t) {
      if (!fused[t]) continue;
      for (const int i : {0, 1, 2}) {
        const int v = in.halfedge_.Start(3 * t + i);
        const int r = static_cast<int>(weld.find(v));
        if (NormalLess(in.vertNormal_[v], out.vertNormal_[r]))
          out.vertNormal_[r] = in.vertNormal_[v];
      }
    }
  }
  // THE PAIRING IS AN INVOLUTION AND THE COMPLEX IS VALID, checked here in
  // every build because `SplitPinchedVerts` walks fans with `ForVert`, which
  // never ends on a pairing that is not one (upstream checks before its own
  // call, `CleanupTopology`). The proof that it holds: a kept halfedge whose
  // pair was kept keeps it, and one whose pair was a member takes the only
  // kept halfedge running the other way on its welded vertex pair, which by
  // (b) is unique each way, so each such pair is chosen from both ends. Where
  // it does not hold, the input is left as it is.
  const bool valid = out.IsManifold();
  DEBUG_ASSERT(valid, logicErr,
               "the one-part fuse pairs its kept halfedges as an involution");
  if (!valid) return std::nullopt;
  out.RemoveUnreferencedVerts();
  const int numVertBefore = static_cast<int>(out.NumVert());
  std::vector<int> startBefore(out.halfedge_.size());
  for (size_t h = 0; h < startBefore.size(); ++h)
    startBefore[h] = out.halfedge_.Start(static_cast<int>(h));
  out.SplitPinchedVerts();
  if (static_cast<int>(out.NumVert()) > numVertBefore) {
    out.vertNormal_.resize(out.NumVert());
    for (size_t h = 0; h < startBefore.size(); ++h) {
      const int v = out.halfedge_.Start(static_cast<int>(h));
      if (v < numVertBefore) continue;
      out.vertNormal_[v] = out.vertNormal_[startBefore[h]];
      if (!hasProp) out.halfedge_.SetProp(static_cast<int>(h), v);
    }
  }
  out.SortGeometry();
  // A kept face is not removed and nothing else is: not a kept face with a
  // member, because a vertex the weld joins is a member's corner, so a kept
  // face on a member's three welded vertices would have its positions and its
  // part and be a member, and not two kept faces, by (c). And by (b) no vertex
  // pair carries two edges.
  DEBUG_ASSERT(out.IsManifold() && out.Is2Manifold(), logicErr,
               "the one-part fuse leaves a valid complex");
  DEBUG_ASSERT(static_cast<int>(out.NumTri()) == numTri - numFused, logicErr,
               "the one-part fuse removes exactly the zero-net groups");
  return out;
}

// THE ONE-PART FUSE OF PARTLY COINCIDENT OPPOSED SHEETS. It runs at the start
// of `RemoveOverlaps3D`, in front of `FuseExactOpposedSheets`. Two faces of one
// part that lie in one plane, face opposite ways and overlap in part of each
// (the slit ring's two walls, triangulated on different diagonals, or a
// bicone's inner face lying inside an outer one) are cut so that the overlap
// becomes faces on the same three positions, and the exact fuse then removes
// them. It returns `std::nullopt` - the caller then hands on `in` itself, the
// same object - wherever it leaves the input as it is: where there is nothing
// to cut, and in every case listed under WHERE IT DOES NOT FUSE below.
// Otherwise it returns the cut and fused mesh.
//
// (a) WHICH PAIRS. `CoplanarOverlapPairs(in, kOpposite, &parts)`, the traversal
// and the per-pair test behind `HasCoplanarOverlap` (the publish check of a
// doubled sheet), kept where both faces are in one part (`parts`). A two-part
// pair is the move's, as for the exact fuse (owner ruling 2026-11-08). THE
// READING IS BINARY64 (owner ruling 2026-11-10, rounded is fine for now): three
// corners' heights over the other face's plane compared with exact zero, and
// the 2D overlap test in a chart. A near-coplanar pair can read coplanar and an
// exactly coplanar pair off-plane on wide tilted input. The step then cuts
// or leaves accordingly, and `CoplanarFacePairRelation`'s header carries a
// fixture for each direction.
//
// TWO KNOWN NUMBERING DEPENDENCES OF THAT ROUNDED READING, recorded and not
// repaired (owner ruling 2026-11-11, queued). (1) THE FIRST-CORNER ORIGIN:
// `SourceNormal(t0)` and the heights take a face's first stored corner as
// origin, so rotating a face's corners can move the verdict on tilted input
// (`PartialOpposedFuse.TheTiltedReadingIsRecorded`: the tilted `bicone.face`
// reads coplanar at one numbering and not at the other). (2) THE REFERENCE
// FACE: `CoplanarFacePairRelation` tests `t1`'s corners against `t0`'s plane,
// and `SelfCollisions` hands each pair as `t0 <= t1` by face INDEX, so which
// face is the plane is a numbering of the faces
// (`PartialOpposedFuse.TheReferenceFaceIsRecorded`, under a renumbering that
// reverses the faces, which `RenumberedInPlace` does not). Whether the step
// fires can depend on either, on input where the reading rounds. Everything
// after the nomination is free of the numbering.
//
// (b) WHERE TO CUT. For a pair `F`, `G` and each way round, three kinds of
// point, each read with the exactly antisymmetric `ChartCross`, the first two
// in `F`'s chart (`FaceChartOf`), the third in the two segments' own chart
// (`CoplanarSegmentCrossing`, so one crossing is read alike from every pair
// it is found from):
//   * a corner of `G` strictly inside `F`: inserted into `F` (a vertex of `G`,
//     no construction).
//   * a corner of `G` on an edge of `F` (one of the three readings exactly
//     zero): inserted into that physical edge, which cuts both its faces.
//   * a proper crossing of an edge of `F` with an edge of `G`: a CONSTRUCTED
//     point (`CoplanarSegmentCrossing`, a function of the two segments'
//     positions alone), one new vertex per pair of physical edges, inserted
//     into both edges.
// A corner of `G` at a corner of `F`'s position needs nothing.
//
// THE CUTTING. Edge points first, physical edge by physical edge in position
// order of their two ends, each edge's points in order along it, each split
// joining the point to the opposite corner of both faces of that edge. Then
// the inside points, face by face, each in position order, located among the
// pieces its face has become (the original face's chart again) and joined to
// that piece's three corners, or to the two pieces of a piece edge it lies on.
// Every order here is a position order, so the cut faces are a function of the
// solid, not of its numbering. A piece keeps its face's input normal and
// `TriRef`, bit for bit. A constructed vertex takes the smallest (`NormalLess`)
// of the input normals of the up to four faces around its two edges: a
// selection, no arithmetic, and the set is a fact about the solid. Normals of
// faces it does not cut are not touched. The cutting adds no arithmetic but
// the chart readings and the constructed points named above.
//
// (b2) THE TILING. Point insertion puts every corner of the overlap into both
// faces of a pair, but the joins it makes are each face's own, so the two can
// tile the overlap differently: an edge of one face's outline lying across
// the other face's pieces (`PreCleanupAudit.AWallFoldedOntoItsOwnBoxMeets
// TheBarBeforeTheCleanup`: a wall's bottom edge inside its box's face), or one
// region of the overlap split on two different diagonals (the U with one
// short arm). The overlap is then triangulated once and shared, on the cut
// mesh, by edge flips inside one input face at a time (upstream's
// `Impl::SwapEdge`), in two passes:
//   * PASS A, THE OUTLINE. For each pair and each way round, every piece edge
//     on a SOURCE edge of one face whose two ends are, by position, corners of
//     the other face's pieces is made an edge of the other face. These are the
//     overlap's boundary inside each face. No choice exists here.
//   * PASS B, THE INSIDE. For each pair one face is the TEMPLATE, chosen by
//     POSITION: the face whose three corner positions, each face's sorted by
//     `PositionLess`, come first in that order. Every inner piece edge of the
//     template whose ends are corners of the other face's pieces is made an
//     edge of the other face, so the other face carries the template's tiling
//     of the overlap. Two faces on the same three positions have no template
//     and this pass does nothing for them.
// Inserting one edge `a - b` into a face is Sloan's queue: the face's piece
// edges that cross `a - b` (strict `ChartCross` signs in the face's chart,
// `FaceChartOf`, the reading the cut already uses), in position order; the
// front one is flipped where its quad is strictly convex, and its new
// diagonal queued again while it still crosses, else it goes to the back.
// With exact readings this ends with `a - b` an edge (Sloan 1993).
//
// WHEN THE READINGS ARE EXACT, AND WHEN NOT. `ChartCross` is binary64: two
// coordinate differences, two products and a difference per ordering, then
// the difference of the two orderings. It is exactly antisymmetric always,
// and EXACT only where every one of those operations is representable: the
// points' chart coordinates are multiples of one power of two `2^-m` and
// each product, counted in units of `2^-2m`, stays under `2^53` (dyadic
// grid input of modest extent, every committed fixture of this step). On
// anything else - a tilted or decimal input, and every constructed crossing
// point, which `CoplanarSegmentCrossing` rounds - a reading near zero can
// take the wrong sign. What a wrong sign does here: a crossing missed or
// imagined only changes which flips are asked for, and the fuse's own check
// leaves the input alone if the two faces do not end alike; a reflex quad
// read convex would make two overlapping pieces, one inverted, and is caught
// after the flip (both new pieces must read the face's orientation in all
// three rotations of their corners, else the input is left as it is); a
// queue that never ends stops at its bound. None publishes a fold. Every
// request list is run in position order of the segment's ends, each queue
// starts in position order, and a vertex is looked up by position (none
// where a face has two at one position), so the tiling is a function of the
// solid and not of its numbering. After pass A no piece of either face
// crosses the overlap's outline; inside it both faces are triangulations of
// one region on one set of corners, so once the other face carries every
// template edge it IS the template's tiling. Pass B's flips are of edges
// across a template edge, inside the overlap; pass A can retile a face
// beyond it (the far side of an inserted outline edge). An input where no
// piece edge crosses any requested edge is not changed by this at all.
//
// (c) THE FUSE, by `FuseExactOpposedSheets` on the cut mesh, repeated until it
// fuses nothing.
//
// WHERE IT DOES NOT FUSE, and the operator answers on `in` as it did before
// this step existed:
//   * an input with properties beyond position or with halfedge tangents (a
//     constructed vertex would need values interpolated along one edge, a
//     numbering again), or without one face normal per face.
//   * a reading that does not decide (a corner reading zero against two edges
//     of `F` without being at a corner of it, a face whose orientation in its
//     chart is not one sign, two points at one place along an edge, a point no
//     piece of its face contains).
//   * a point at the position of the corner a cut would join it to, which
//     would make a face with two corners at one position (`Extrude` leaves a
//     zero-area cap face along a zero-width slit, with the far end of the slit
//     on its long edge).
//   * an input without one `triRef` per face (checked up front, beside the
//     properties: every piece takes its face's).
//   * an edge (b2) cannot make by flips inside the face, every path:
//       - one of the face's own source edges lies across it (with exact
//         readings this does not happen between two faces of two sheets,
//         both convex; a rounded reading can do it);
//       - an edge an earlier insertion made lies across it. REACHED by a
//         third sheet in the plane: two faces facing one way, no pair of
//         each other, both overlap one face facing the other way, and their
//         edges cross inside it at a point nothing inserts
//         (`PartialOpposedFuse.AThirdSheetInThePlaneIsLeftAlone`);
//       - a flip whose two new pieces do not both read the face's
//         orientation (a reflex quad read convex, a rounded reading);
//       - the queue outruns its bound, or empties with the edge still not
//         made (a corner of the face's pieces on the open segment). Both are
//         `DEBUG_ASSERT`s, because between two sheets with exact readings
//         neither happens; without assertions they leave the input alone.
//       - a queued edge that is no longer an edge of the face, also asserted:
//         only the edge popped is ever flipped.
//     A requested edge that nothing crosses and that is not an edge (a
//     corner of the face's pieces on the open segment, before any flip) is
//     not one of these: nothing is flipped for it, and the fuse's own check
//     below decides. So is a requested end at a position where the face has
//     two corners: it is not requested.
//   * a cut mesh `FuseExactOpposedSheets` leaves as it is (its own (a)-(c)).
//   * ANY one-part opposite-facing coplanar overlap left after the fuse. The
//     step is all or nothing: one pair the tiling did not make alike leaves
//     the whole input on today's path, and so do any others in the same
//     input. NO COMMITTED INPUT REACHES THIS CHECK NOW: the one that did, the
//     two-box shell of `b3_join_dissect_test`, is fused whole since the
//     tiling (`JoinRoute.ThePartialFuseFinishesTheTwoBoxShell`). It stays,
//     because without it a partly fused input would be published.
// None of these is a failed assertion except the three (b2) paths marked as
// asserted above, which are claims that they do not happen. The rest of the
// operator is total.
std::optional<Manifold::Impl> FusePartialOpposedSheets(
    const Manifold::Impl& in, const SelfParts& parts,
    ExecutionContext::Impl* ctx) {
  ZoneScoped;
  // Cheap checks first, ahead of the traversal: these inputs are left as
  // they are whatever it finds. Every piece takes its face's `faceNormal_`
  // and `triRef`, so a mesh without one of each per face is left too: the
  // step leaves an input alone for want of metadata, as for properties,
  // rather than make up a piece's normal or relation. Every `Impl` the
  // library builds carries both, one per face.
  if (in.NumProp() > 0 || !in.halfedgeTangent_.empty() ||
      in.faceNormal_.size() != in.NumTri() ||
      in.meshRelation_.triRef.size() != in.NumTri())
    return std::nullopt;
  const std::vector<std::pair<int, int>> pairs =
      CoplanarOverlapPairs(in, SheetFacing::kOpposite, &parts);
  if (pairs.empty()) return std::nullopt;

  const int numVert = static_cast<int>(in.NumVert());
  const int numTri = static_cast<int>(in.NumTri());
  const auto corner = [&](int t, int i) {
    return in.halfedge_.Start(3 * t + i);
  };
  const auto edgeOf = [&](int h) { return std::min(h, in.halfedge_.Pair(h)); };

  // (b) THE POINTS. `onEdge` holds {physical edge, vertex} and `inFace`
  // {face, vertex}. A constructed vertex is `numVert + i`.
  std::vector<vec3> pos(in.vertPos_.begin(), in.vertPos_.end());
  std::vector<vec3> normal(in.vertNormal_.begin(), in.vertNormal_.end());
  const bool hasNormals = normal.size() == pos.size();
  std::map<std::pair<int, int>, int> crossingAt;
  std::vector<std::pair<int, int>> onEdge, inFace;
  for (const auto& [f0, f1] : pairs) {
    for (const auto& [f, g] : {std::pair<int, int>{f0, f1}, {f1, f0}}) {
      const FaceChart chart = FaceChartOf(in, f);
      if (chart.sign == 0.0) return std::nullopt;
      for (const int i : {0, 1, 2}) {
        const int q = corner(g, i);
        if (pos[q] == pos[corner(f, 0)] || pos[q] == pos[corner(f, 1)] ||
            pos[q] == pos[corner(f, 2)])
          continue;
        int zeros = 0, zeroAt = -1;
        bool outside = false;
        for (const int k : {0, 1, 2}) {
          const double s =
              chart.sign * ChartCross(chart.u, chart.v, pos[corner(f, k)],
                                      pos[corner(f, (k + 1) % 3)], pos[q]);
          if (s < 0.0) outside = true;
          if (s == 0.0) {
            ++zeros;
            zeroAt = k;
          }
        }
        if (outside) continue;
        if (zeros == 0)
          inFace.push_back({f, q});
        else if (zeros == 1)
          onEdge.push_back({edgeOf(3 * f + zeroAt), q});
        else
          return std::nullopt;
      }
    }
    for (const int i : {0, 1, 2})
      for (const int j : {0, 1, 2}) {
        const int g = 3 * f0 + i, h = 3 * f1 + j;
        const CoplanarCrossing x = CoplanarSegmentCrossing(
            pos[in.halfedge_.Start(g)], pos[in.halfedge_.End(g)],
            pos[in.halfedge_.Start(h)], pos[in.halfedge_.End(h)]);
        if (!x.proper) continue;
        const std::pair<int, int> key = std::minmax(edgeOf(g), edgeOf(h));
        if (crossingAt.count(key) > 0) continue;
        const int v = static_cast<int>(pos.size());
        crossingAt[key] = v;
        pos.push_back(x.pos);
        if (hasNormals) {
          vec3 n = in.faceNormal_[g / 3];
          for (const int e : {g, in.halfedge_.Pair(g), h, in.halfedge_.Pair(h)})
            if (NormalLess(in.faceNormal_[e / 3], n)) n = in.faceNormal_[e / 3];
          normal.push_back(n);
        }
        onEdge.push_back({key.first, v});
        onEdge.push_back({key.second, v});
      }
  }
  if (onEdge.empty() && inFace.empty()) return std::nullopt;
  std::sort(onEdge.begin(), onEdge.end());
  onEdge.erase(std::unique(onEdge.begin(), onEdge.end()), onEdge.end());
  std::sort(inFace.begin(), inFace.end());
  inFace.erase(std::unique(inFace.begin(), inFace.end()), inFace.end());

  // THE WORKING COMPLEX: per halfedge its start and pair, per face the input
  // face it is a piece of, per input face its pieces in the order made.
  std::vector<int> start(3 * numTri), pairOf(3 * numTri), parent(numTri);
  std::vector<std::vector<int>> pieces(numTri);
  for (int h = 0; h < 3 * numTri; ++h) {
    start[h] = in.halfedge_.Start(h);
    pairOf[h] = in.halfedge_.Pair(h);
  }
  for (int t = 0; t < numTri; ++t) {
    parent[t] = t;
    pieces[t] = {t};
  }
  const auto nextOf = [](int h) { return 3 * (h / 3) + (h % 3 + 1) % 3; };
  const auto endOf = [&](int h) { return start[nextOf(h)]; };
  const auto link = [&](int a, int b) {
    pairOf[a] = b;
    pairOf[b] = a;
  };
  const auto newFace = [&](int of, int a, int b, int c) {
    const int t = static_cast<int>(parent.size());
    parent.push_back(of);
    pieces[of].push_back(t);
    for (const int s : {a, b, c}) {
      start.push_back(s);
      pairOf.push_back(-1);
    }
    return t;
  };
  // Cut the edge of halfedge `h` (u -> v) at vertex `x`, joining `x` to the
  // opposite corner of both faces. Returns the halfedge x -> v, or -1 where
  // `x` is at the position of either opposite corner: the cut would make a
  // face with two corners at one position (a zero-area face beside the edge,
  // as `Extrude` leaves along a zero-width slit), and that is left alone.
  const auto splitEdge = [&](int h, int x) {
    const int hp = pairOf[h];
    const int u = start[h], v = endOf(h), w = start[nextOf(nextOf(h))];
    const int z = start[nextOf(nextOf(hp))];
    if (pos[x] == pos[w] || pos[x] == pos[z]) return -1;
    const int h1 = nextOf(h), hp1 = nextOf(hp);
    const int outVW = pairOf[h1], outUZ = pairOf[hp1];
    const int t1 = newFace(parent[h / 3], x, v, w);
    const int t2 = newFace(parent[hp / 3], x, u, z);
    start[h1] = x;   // h / 3 is now u -> x -> w
    start[hp1] = x;  // hp / 3 is now v -> x -> z
    link(h1, 3 * t1 + 2);
    link(3 * t1 + 1, outVW);
    link(hp1, 3 * t2 + 2);
    link(3 * t2 + 1, outUZ);
    link(h, 3 * t2);
    link(hp, 3 * t1);
    return 3 * t1;
  };
  // Cut face `t` (a, b, c) at an inside vertex `x` into (a, b, x), (b, c, x),
  // (c, a, x).
  const auto splitFace = [&](int t, int x) {
    const int h0 = 3 * t, h1 = h0 + 1, h2 = h0 + 2;
    const int a = start[h0], b = start[h1], c = start[h2];
    const int outBC = pairOf[h1], outCA = pairOf[h2];
    const int t1 = newFace(parent[t], b, c, x);
    const int t2 = newFace(parent[t], c, a, x);
    start[h2] = x;  // t is now a -> b -> x
    link(h1, 3 * t1 + 2);
    link(3 * t1, outBC);
    link(3 * t1 + 1, 3 * t2 + 2);
    link(3 * t2, outCA);
    link(3 * t2 + 1, h2);
  };

  // THE EDGE POINTS, edge by edge in position order of the edge's ends.
  struct EdgeRun {
    int edge;    // the input's halfedge of the edge, the lower of the two
    int lo, hi;  // the edge's ends, `PositionLess` order
    std::vector<int> points;
  };
  std::vector<EdgeRun> runs;
  for (size_t i = 0; i < onEdge.size();) {
    const int e = onEdge[i].first;
    EdgeRun run;
    run.edge = e;
    run.lo = in.halfedge_.Start(e);
    run.hi = in.halfedge_.End(e);
    if (PositionLess(pos[run.hi], pos[run.lo])) std::swap(run.lo, run.hi);
    for (; i < onEdge.size() && onEdge[i].first == e; ++i)
      run.points.push_back(onEdge[i].second);
    runs.push_back(run);
  }
  const auto runLess = [&](const EdgeRun& a, const EdgeRun& b) {
    if (pos[a.lo] != pos[b.lo]) return PositionLess(pos[a.lo], pos[b.lo]);
    return PositionLess(pos[a.hi], pos[b.hi]);
  };
  std::sort(runs.begin(), runs.end(), runLess);
  for (size_t i = 1; i < runs.size(); ++i)
    if (!runLess(runs[i - 1], runs[i])) return std::nullopt;
  for (EdgeRun& run : runs) {
    // Along the edge by its longest axis, from `lo` to `hi`: a point not
    // strictly between the ends, or two at one place, is a reading that does
    // not decide.
    const vec3 span = pos[run.hi] - pos[run.lo];
    const int k = GetAxisAlignedDropAxis(span);
    const double dir = span[k] > 0.0 ? 1.0 : -1.0;
    std::sort(run.points.begin(), run.points.end(),
              [&](int a, int b) { return dir * pos[a][k] < dir * pos[b][k]; });
    double last = dir * pos[run.lo][k];
    for (const int x : run.points) {
      if (!(dir * pos[x][k] > last)) return std::nullopt;
      last = dir * pos[x][k];
    }
    if (!(dir * pos[run.hi][k] > last)) return std::nullopt;
    // The edge's current halfedge lo -> hi, in a piece of one of its two
    // faces. No earlier run cut it (one run per edge), so it is there once.
    int h = -1;
    for (const int face : {run.edge / 3, in.halfedge_.Pair(run.edge) / 3})
      for (const int t : pieces[face])
        for (const int c : {0, 1, 2})
          if (start[3 * t + c] == run.lo && endOf(3 * t + c) == run.hi)
            h = 3 * t + c;
    if (h < 0) return std::nullopt;
    for (const int x : run.points) {
      h = splitEdge(h, x);
      if (h < 0) return std::nullopt;
    }
  }

  // THE INSIDE POINTS, face by face, each face's in position order.
  for (size_t i = 0; i < inFace.size();) {
    const int f = inFace[i].first;
    std::vector<int> points;
    for (; i < inFace.size() && inFace[i].first == f; ++i)
      points.push_back(inFace[i].second);
    std::sort(points.begin(), points.end(),
              [&](int a, int b) { return PositionLess(pos[a], pos[b]); });
    const FaceChart chart = FaceChartOf(in, f);
    for (const int x : points) {
      bool placed = false;
      for (size_t p = 0; p < pieces[f].size() && !placed; ++p) {
        const int t = pieces[f][p];
        int zeros = 0, zeroAt = -1;
        bool outside = false;
        for (const int k : {0, 1, 2}) {
          if (pos[start[3 * t + k]] == pos[x]) outside = true;
          const double s =
              chart.sign * ChartCross(chart.u, chart.v, pos[start[3 * t + k]],
                                      pos[endOf(3 * t + k)], pos[x]);
          if (s < 0.0) outside = true;
          if (s == 0.0) {
            ++zeros;
            zeroAt = k;
          }
        }
        if (outside) continue;
        if (zeros > 1) return std::nullopt;
        if (zeros == 1) {
          if (splitEdge(3 * t + zeroAt, x) < 0) return std::nullopt;
        } else {
          splitFace(t, x);
        }
        placed = true;
      }
      if (!placed) return std::nullopt;
    }
  }

  // THE CUT MESH: the input with its faces replaced by their pieces. Each
  // piece carries its face's input normal and `TriRef`. The input's vertices
  // keep theirs, and a constructed vertex has the one chosen above.
  const int numPiece = static_cast<int>(parent.size());
  Manifold::Impl cut = in;
  cut.vertPos_ = Vec<vec3>(pos.size());
  for (size_t v = 0; v < pos.size(); ++v) cut.vertPos_[v] = pos[v];
  if (hasNormals) {
    cut.vertNormal_ = Vec<vec3>(normal.size());
    for (size_t v = 0; v < normal.size(); ++v) cut.vertNormal_[v] = normal[v];
  }
  cut.halfedge_ = Halfedges(3 * numPiece);
  for (int h = 0; h < 3 * numPiece; ++h)
    cut.halfedge_.Set(h, start[h], pairOf[h], start[h]);
  cut.faceNormal_ = Vec<vec3>(numPiece);
  for (int t = 0; t < numPiece; ++t)
    cut.faceNormal_[t] = in.faceNormal_[parent[t]];
  cut.meshRelation_.triRef = Vec<TriRef>(numPiece);
  for (int t = 0; t < numPiece; ++t)
    cut.meshRelation_.triRef[t] = in.meshRelation_.triRef[parent[t]];
  // THE PAIRING IS AN INVOLUTION, checked in every build before anything
  // walks a fan of the cut mesh. Each cut re-links exactly the halfedges it
  // touched, both ways, so it holds by construction. Where it does not, the
  // input is left as it is.
  const bool valid = cut.IsManifold();
  DEBUG_ASSERT(valid, logicErr,
               "the one-part partial fuse cuts into a valid pairing");
  if (!valid) return std::nullopt;

  // (b2) THE TILING, made alike on both faces of every pair, by flips inside
  // one input face at a time. See (b2) in the header above for what is
  // inserted and why each order is a position order.
  int numFlip = 0;
  {
    const auto startAt = [&](int h) { return cut.halfedge_.Start(h); };
    const auto endAt = [&](int h) { return cut.halfedge_.End(h); };
    const auto faceOf = [&](int h) { return parent[h / 3]; };
    // The vertex of `face`'s pieces at `p`, or -1 where there is none or
    // there are two (a choice between them would be a numbering).
    const auto vertexAt = [&](int face, const vec3& p) {
      int found = -1;
      for (const int t : pieces[face])
        for (const int c : {0, 1, 2}) {
          const int v = startAt(3 * t + c);
          if (v == found || pos[v] != p) continue;
          if (found >= 0) return -1;
          found = v;
        }
      return found;
    };
    const auto halfedgeOf = [&](int face, int a, int b) {
      for (const int t : pieces[face])
        for (const int c : {0, 1, 2})
          if (startAt(3 * t + c) == a && endAt(3 * t + c) == b)
            return 3 * t + c;
      return -1;
    };
    const auto hasEdge = [&](int face, int a, int b) {
      return halfedgeOf(face, a, b) >= 0 || halfedgeOf(face, b, a) >= 0;
    };
    // An edge as its two ends in `PositionLess` order, and edges in the
    // order of their ends' positions. Positions are distinct within one
    // face's pieces (the cut leaves a face alone where two would meet).
    const auto ordered = [&](int u, int v) {
      return PositionLess(pos[v], pos[u]) ? std::make_pair(v, u)
                                          : std::make_pair(u, v);
    };
    const auto edgeLess = [&](const std::pair<int, int>& x,
                              const std::pair<int, int>& y) {
      if (pos[x.first] != pos[y.first])
        return PositionLess(pos[x.first], pos[y.first]);
      return PositionLess(pos[x.second], pos[y.second]);
    };
    const auto opposite = [](double x, double y) {
      return (x < 0.0 && y > 0.0) || (x > 0.0 && y < 0.0);
    };
    // The edges an insertion made or found, per face: none of them is
    // flipped afterwards.
    std::set<std::array<int, 3>> made;
    // MAKE `a - b` AN EDGE OF `face`'s PIECES. 1 where it is one now, 0 where
    // no piece edge crosses it and it is not one (nothing to do here: the
    // fuse's own check decides), -1 where it cannot be made one by flips
    // inside the face, and the step then leaves the input as it is.
    const auto insert = [&](int face, int a, int b) -> int {
      const FaceChart chart = FaceChartOf(in, face);
      const auto side = [&](int p, int q, int r) {
        return ChartCross(chart.u, chart.v, pos[p], pos[q], pos[r]);
      };
      const auto crosses = [&](int u, int v) {
        return opposite(side(u, v, a), side(u, v, b)) &&
               opposite(side(a, b, u), side(a, b, v));
      };
      const auto mark = [&] {
        const std::pair<int, int> e = ordered(a, b);
        made.insert({face, e.first, e.second});
      };
      std::vector<std::pair<int, int>> first;
      for (const int t : pieces[face])
        for (const int c : {0, 1, 2}) {
          const int h = 3 * t + c;
          const int u = startAt(h), v = endAt(h);
          const bool inner = faceOf(cut.halfedge_.Pair(h)) == face;
          if (inner && !PositionLess(pos[u], pos[v])) continue;
          if (!crosses(u, v)) continue;
          const std::pair<int, int> e = ordered(u, v);
          // A SOURCE EDGE of the face, or an edge an earlier insertion made,
          // across `a - b`: no flip inside the face removes it.
          if (!inner || made.count({face, e.first, e.second}) > 0) return -1;
          first.push_back(e);
        }
      if (first.empty()) {
        if (!hasEdge(face, a, b)) return 0;
        mark();
        return 1;
      }
      std::sort(first.begin(), first.end(), edgeLess);
      std::deque<std::pair<int, int>> queue(first.begin(), first.end());
      const size_t k = first.size();
      const size_t bound = (k + 1) * (k + 1) * (k + 1) + 16;
      for (size_t pops = 0; !queue.empty(); ++pops) {
        // With exact readings Sloan's queue ends with `a - b` an edge well
        // inside this bound; a rounded reading that keeps it going is the
        // only way here, and it is asserted so that one is seen.
        const bool inBound = pops <= bound;
        DEBUG_ASSERT(inBound, logicErr,
                     "the partial fuse's flip queue ends within its bound");
        if (!inBound) return -1;
        const std::pair<int, int> e = queue.front();
        queue.pop_front();
        int h = halfedgeOf(face, e.first, e.second);
        if (h < 0) h = halfedgeOf(face, e.second, e.first);
        // Only the edge popped is ever flipped, so every queued edge is
        // still an edge of the face.
        DEBUG_ASSERT(h >= 0, logicErr,
                     "the partial fuse's flip queue holds edges of its face");
        if (h < 0) return -1;
        const int hp = cut.halfedge_.Pair(h);
        const int u = startAt(h), v = endAt(h);
        const int w = startAt(NextHalfedge(NextHalfedge(h)));
        const int z = startAt(NextHalfedge(NextHalfedge(hp)));
        if (!opposite(side(w, z, u), side(w, z, v)) ||
            !opposite(side(u, v, w), side(u, v, z))) {
          queue.push_back(e);
          continue;
        }
        // The new edge's two vertices can already carry an edge of the other
        // sheet (the wall's bottom edge, where the witness's flip makes the
        // same edge in the box's face): that is the coincident pair the
        // exact fuse removes next, so the flip leaves it as a second edge on
        // them instead of splitting the mesh there.
        cut.SwapEdge(h, 0.0, /*splitIfEdgeExists=*/false);
        ++numFlip;
        // THE TWO NEW PIECES MUST READ THE FACE'S ORIENTATION. The convexity
        // test above is a rounded reading: on constructed points or large
        // products it can call a reflex quad convex, and the flip then makes
        // two overlapping pieces, one of them inverted, which `IsManifold`
        // cannot see and which would be published wherever the fuse does not
        // remove them (pass A retiles outside the overlap). So each new piece
        // is read in all three rotations of its corners (the rotation it
        // starts at is a numbering) and must have the face's sign in each;
        // else the input is left as it is.
        for (const int t : {h / 3, hp / 3})
          for (const int r : {0, 1, 2}) {
            const double o = chart.sign * side(startAt(3 * t + r),
                                               startAt(3 * t + (r + 1) % 3),
                                               startAt(3 * t + (r + 2) % 3));
            if (!(o > 0.0)) return -1;
          }
        if (crosses(w, z)) queue.push_back(ordered(w, z));
      }
      // The queue empties only when no piece edge crosses `a - b`, and with
      // `a`, `b` corners of the face's pieces that makes it an edge unless a
      // corner of the pieces lies on the open segment. Between two sheets
      // with exact readings none does: every corner inside the overlap is a
      // corner of both faces (the cut inserts each into both), and `a - b`
      // is an edge of one of them. A third sheet's corner, or a rounded
      // reading, can put one there.
      const bool madeIt = hasEdge(face, a, b);
      DEBUG_ASSERT(madeIt, logicErr,
                   "the partial fuse's flip queue ends with its edge made");
      if (!madeIt) return -1;
      mark();
      return 1;
    };
    // The requests of one pass, {face, end, end}, run in order of face (only
    // to group them: faces are flipped independently) and then of the ends'
    // positions.
    std::vector<std::array<int, 3>> want;
    const auto request = [&](int face, int u, int v) {
      const int a = vertexAt(face, pos[u]), b = vertexAt(face, pos[v]);
      if (a < 0 || b < 0) return;
      const std::pair<int, int> e = ordered(a, b);
      want.push_back({face, e.first, e.second});
    };
    const auto runPass = [&]() {
      std::sort(want.begin(), want.end(),
                [&](const std::array<int, 3>& x, const std::array<int, 3>& y) {
                  if (x[0] != y[0]) return x[0] < y[0];
                  return edgeLess({x[1], x[2]}, {y[1], y[2]});
                });
      want.erase(std::unique(want.begin(), want.end()), want.end());
      for (const std::array<int, 3>& r : want)
        if (insert(r[0], r[1], r[2]) < 0) return false;
      want.clear();
      return true;
    };
    // PASS A, THE OVERLAP'S OUTLINE: each face's source-edge pieces whose
    // ends are corners of the other face's pieces.
    for (const auto& [f0, f1] : pairs)
      for (const auto& [s, d] : {std::pair<int, int>{f0, f1}, {f1, f0}})
        for (const int t : pieces[s])
          for (const int c : {0, 1, 2}) {
            const int h = 3 * t + c;
            if (faceOf(cut.halfedge_.Pair(h)) == s) continue;
            request(d, startAt(h), endAt(h));
          }
    if (!runPass()) return std::nullopt;
    // PASS B, THE OVERLAP'S INSIDE: the template's inner piece edges whose
    // ends are corners of the other face's pieces. The template is the face
    // whose corner positions, each face's sorted by `PositionLess`, come
    // first; two faces on the same three positions have none.
    const auto sortedCorners = [&](int f) {
      std::array<vec3, 3> p = {in.vertPos_[corner(f, 0)],
                               in.vertPos_[corner(f, 1)],
                               in.vertPos_[corner(f, 2)]};
      std::sort(p.begin(), p.end(), PositionLess);
      return p;
    };
    for (const auto& [f0, f1] : pairs) {
      const std::array<vec3, 3> p0 = sortedCorners(f0), p1 = sortedCorners(f1);
      int lead = -1;
      for (int i = 0; i < 3 && lead < 0; ++i) {
        if (PositionLess(p0[i], p1[i])) lead = f0;
        if (PositionLess(p1[i], p0[i])) lead = f1;
      }
      if (lead < 0) continue;
      const int other = lead == f0 ? f1 : f0;
      for (const int t : pieces[lead])
        for (const int c : {0, 1, 2}) {
          const int h = 3 * t + c;
          if (faceOf(cut.halfedge_.Pair(h)) != lead) continue;
          if (!PositionLess(pos[startAt(h)], pos[endAt(h)])) continue;
          request(other, startAt(h), endAt(h));
        }
    }
    if (!runPass()) return std::nullopt;
  }
  if (numFlip > 0) {
    // `SwapEdge` moves starts and leaves property indices where they were;
    // the cut mesh has none beyond position, so each is its start again.
    for (int h = 0; h < 3 * numPiece; ++h)
      cut.halfedge_.SetProp(h, cut.halfedge_.Start(h));
    const bool flipped = cut.IsManifold();
    DEBUG_ASSERT(flipped, logicErr,
                 "the one-part partial fuse's flips keep a valid pairing");
    if (!flipped) return std::nullopt;
  }

  // (c) THE FUSE, repeated as at the start of `RemoveOverlaps3D`.
  std::optional<Manifold::Impl> fused;
  SelfParts cutParts = SelfMoveParts(cut);
  while (std::optional<Manifold::Impl> again =
             FuseExactOpposedSheets(fused ? *fused : cut, cutParts)) {
    fused = std::move(again);
    cutParts = SelfMoveParts(*fused);
    if (IsCancelled(ctx)) return std::nullopt;
  }
  if (!fused) return std::nullopt;
  if (!CoplanarOverlapPairs(*fused, SheetFacing::kOpposite, &cutParts,
                            /*firstOnly=*/true)
           .empty())
    return std::nullopt;
  return fused;
}

Manifold::Impl RemoveOverlaps3D(const Manifold::Impl& in,
                                ExecutionContext::Impl* ctx, bool* resolved
#ifdef MANIFOLD_DEBUG
                                ,
                                ParityTally* tally, OpenFaceBagCount* openBags
#endif
) {
  if (in.status_ == Manifold::Error::NoError && InDeclaredInputDomain(in) &&
      !in.IsEmpty()) {
    SelfParts parts = SelfMoveParts(in);
    // THE ONE-PART PARTIAL FUSE first: opposed coplanar overlaps of one part
    // cut until they are faces on one position triple each, and fused.
    std::optional<Manifold::Impl> fused =
        FusePartialOpposedSheets(in, parts, ctx);
    if (fused) parts = SelfMoveParts(*fused);
    if (IsCancelled(ctx)) {
      if (resolved) *resolved = false;
#ifdef MANIFOLD_DEBUG
      if (tally != nullptr) tally->reset();
      if (openBags != nullptr) openBags->reset();
#endif
      auto impl = Manifold::Impl();
      impl.status_ = Manifold::Error::Cancelled;
      return impl;
    }
    // THE ONE-PART FUSE, repeated until it fuses nothing. Removing a group can
    // split a part, and a group of the result is then a subset of a group of
    // the input that may net to zero on its own. Each round removes at least
    // two faces, so the loop ends.
    while (std::optional<Manifold::Impl> next =
               FuseExactOpposedSheets(fused ? *fused : in, parts)) {
      fused = std::move(next);
      parts = SelfMoveParts(*fused);
      if (IsCancelled(ctx)) {
        if (resolved) *resolved = false;
#ifdef MANIFOLD_DEBUG
        if (tally != nullptr) tally->reset();
        if (openBags != nullptr) openBags->reset();
#endif
        auto impl = Manifold::Impl();
        impl.status_ = Manifold::Error::Cancelled;
        return impl;
      }
    }
    const Manifold::Impl& source = fused ? *fused : in;
    if (parts.count >= kJoinParts) {
      if (resolved) *resolved = false;
#ifdef MANIFOLD_DEBUG
      if (tally != nullptr) tally->reset();
      if (openBags != nullptr) openBags->reset();
#endif
      if (IsCancelled(ctx)) {
        auto impl = Manifold::Impl();
        impl.status_ = Manifold::Error::Cancelled;
        return impl;
      }
      return JoinParts(source, parts, ctx, resolved);
    }
    return RemoveOverlapsPass(source, 1, ctx, resolved
#ifdef MANIFOLD_DEBUG
                              ,
                              tally, openBags
#endif
    );
  }
  return RemoveOverlapsPass(in, 1, ctx, resolved
#ifdef MANIFOLD_DEBUG
                            ,
                            tally, openBags
#endif
  );
}

Manifold::Impl RemoveOverlaps3DAtLevel(const Manifold::Impl& in, int level,
                                       ExecutionContext::Impl* ctx,
                                       bool* resolved) {
  return RemoveOverlapsPass(in, level, ctx, resolved
#ifdef MANIFOLD_DEBUG
                            ,
                            nullptr, nullptr
#endif
  );
}

int SelfCrossingSide(const Manifold::Impl& in, const Intersections& selfX,
                     size_t record, int h, bool* decided) {
  SegmentPoint point;
  point.edge = selfX.p1q2[record][0];
  point.face = selfX.p1q2[record][1];
  point.row = static_cast<int>(record);
  point.pos = selfX.v12[record];
  const CrossingSide side = CrossingSideAgainst(in, selfX, point, h);
  if (decided != nullptr) *decided = side.decided;
  return side.sign;
}

std::vector<std::pair<int, int>> SegmentEndpointFacePairs(
    const Manifold::Impl& in, int edge, int face) {
  std::vector<SegmentEndpoint> row;
  // `direction` only decides `isStart`, which this answer does not carry.
  AppendTwoFaceDelivery(in, edge, face, /*direction=*/false, &row);
  std::vector<std::pair<int, int>> out;
  out.reserve(row.size());
  for (const SegmentEndpoint& end : row) out.push_back(end.faces);
  return out;
}

// ONE TRANSVERSE EDGE, ONE PLANE, ONE POINT - the F3 crux, enforced by
// CONSTRUCTION rather than by hoping two computations agree.
//
// THE RATIFICATION'S OWN CRUX ([[commit-once-identity-ratified]]): "two face
// pairs independently discovering the same geometric point must reach the SAME
// committed bits (one canonical construction path per point), or the design
// must say what merges them." `PositionBits` below is that rule in the
// operator, and WITHOUT THIS PASS IT IS FALSE ON A COMMITTED POSE.
//
// WHY IT IS FALSE. `Kernel12` (boolean3.cpp) builds the crossing point from
// TWO of the pierced face's own five candidate shadow events - the first two
// that alternate its `shadows` flag - so the committed value is a function of
// THAT FACE'S TRIANGULATION, not of the (edge, plane) incidence. MEASURED on
// `cop.three.cross.y`, source edge `he15 = v8(0,3,2)->v13(6,1,2)`, which is
// transverse to the plane `y = 2` and meets it at exactly `(3,2,2)`:
//
//     face 19  v19(6,2,6) v15(6,2,0) v2(0,2,0)   ->  (3,                 2, 2)
//     face 6   v7(1,2,5)  v3(1,2,1)  v14(5,2,1)  ->  (2.9999999999999996, 2, 2)
//
// Both faces lie in `y = 2`. Face 19's boundary spans `x` in `[0,6]` and face
// 6's spans `[1,5]`, so `Kernel11` interpolates the source edge at different x
// and `fl(8/3)` / `fl(4/3)` round in opposite directions about `y = 2`;
// `lambda` comes out `0.49999999999999994` instead of `0.5`. Neither answer is
// wrong by more than an ulp and ONE OF THEM IS EXACT, which is the point: the
// two paths disagree.
//
// WHAT MAKES THIS A THEOREM AND NOT A MERGE. A line meets a plane in EXACTLY
// ONE POINT unless it is parallel to it. So for one source edge TRANSVERSE to
// a plane, every face of the mesh lying in that plane is pierced at the SAME
// point - not nearly, exactly, for any input whatever. There is no distance
// here to threshold and no band to be non-transitive: the grouping is the
// connected components of an EXACT structural predicate on the input
// (`EdgeFaceInFacePlane`, three degree-3 signs against exact zero), and
// components of a graph are an equivalence relation by construction.
// TOLERANCE AND ULP BANDS ARE BOTH REJECTED and neither is used here.
//
// THE CANONICAL PATH IS THE LOWEST CROSSING INDEX in each class - the same
// convention the graze-split and delivery dedups below already use ("which
// makes the choice a function of the crossing list's own order and of nothing
// else"). Its honest cost: the canonical value can be the 1-ulp-off one rather
// than the exact one, as it is on `cop.three.cross.y`. Ranking two roundings
// by accuracy needs an authority we do not have and the contract does not ask
// for - the committed point stays within one ulp of the exact incidence either
// way, which is inside promises 1+2 ([[exact-vs-inexact-contract]]).
//
// SCOPE, and it is deliberately narrow. This closes the class where one
// canonical path is REACHABLE. It does NOT close the other shape the same
// census found: two DIFFERENT source edges that genuinely cross in 3D, each
// piercing a face bounded by the other, which reach one point by two
// unrelated construction keys (3 pairs, `cop.three.cross.x/y`). Nothing
// structural names those - `edge_j bounds face_i and edge_i bounds face_j`
// holds on 21,429 pairs over the six families of which 17,805 are genuinely
// different points - so a canonical path there needs the edge-edge incidence
// itself as a construction, which is the multiway question and a chunk.
//
// COST SHAPE: pairwise inside ONE source edge's contiguous run, so
// `O(m^2)` in the crossings on that edge and nothing in the mesh size.
// MEASURED max `m` over all six committed families: 6 (`cop.stair.z`).
// A mesh whose single edge pierces thousands of coplanar faces would pay;
// state it rather than pre-optimise it.
//
// THE INPUT THAT WOULD MAKE THIS WRONG, NAMED. The only way this joins two
// points that are NOT one point is for `EdgeFaceInFacePlane` to read coplanar
// for two faces that are not: `dot(cross(p1-p0, p2-p0), q - p0)` rounding to
// exactly 0.0 while its exact value is nonzero. That is catastrophic
// cancellation and it is SCALE-DEPENDENT - at the declared domain edge
// (`|coord| <= 2^100`) the products reach ~2^300 and a rounded zero covers an
// absolute gap of ~2^248, so two faces that far apart could be read as one
// plane ([[enclosures-must-be-tested-at-scale-extremes]]). This is INHERITED,
// not introduced: the same kind of predicate decides the tie policy at
// `SegmentInTrianglePlane`, with the same exposure. What is NEW here is that a
// false positive now MERGES rather than mis-routes, which is the silent
// direction
// ([[identity-collapse-is-the-silent-direction]]) - so
// `DistinctPointsOneUlpApartKeepDistinctPositions` grades the converse over
// the whole reflex family, where 24 pairs sit one to two ulp apart and none
// may be joined. A scale-extreme fixture for the predicate itself is owed and
// is not this pass's to build; it belongs to the predicate.
//
// MEASURED POPULATION over the six committed families: 363 pairs are one
// transverse edge against two faces of one plane (0 random / 201 dyadic /
// 0 cavity / 23 reflex / 0 contact / 139 coplanar), and 4 of them commit
// different bits - `cop.three.cross.y` and `.zm`. The other 359 already agree
// and this pass leaves them alone.
//
// Enforcement tier: TESTS - `OneTransverseEdgeAndOnePlaneCommitOnePoint` and
// its distinctness converse `DistinctPointsOneUlpApartKeepDistinctPositions`.
Intersections OnePointPerEdgeAndPlane(const Manifold::Impl& in,
                                      Intersections selfX,
                                      std::vector<int>* planeClass) {
  if (planeClass) planeClass->assign(selfX.p1q2.size(), -1);
  size_t i = 0;
  while (i < selfX.p1q2.size()) {
    const int edge = selfX.p1q2[i][0];
    size_t j = i;
    while (j < selfX.p1q2.size() && selfX.p1q2[j][0] == edge) ++j;
    const size_t n = j - i;
    if (n < 2) {
      i = j;
      continue;
    }
    const vec3 dir = in.vertPos_[in.halfedge_.End(edge)] -
                     in.vertPos_[in.halfedge_.Start(edge)];
    // Union-find over the run. Components of a fixed pair set do not depend on
    // the order the pairs are visited, so the classes are canonical.
    std::vector<size_t> up(n);
    for (size_t p = 0; p < n; ++p) up[p] = p;
    const auto root = [&up](size_t x) {
      while (up[x] != x) x = up[x] = up[up[x]];
      return x;
    };
    for (size_t p = 0; p < n; ++p)
      for (size_t q = p + 1; q < n; ++q) {
        const int fp = selfX.p1q2[i + p][1];
        const int fq = selfX.p1q2[i + q][1];
        if (fp == fq) continue;
        // The LOWER-INDEXED face owns the plane, so the answer does not depend
        // on which of the two is asked.
        const int owner = std::min(fp, fq);
        const int other = std::max(fp, fq);
        // AND `SourceNormal` ITSELF STILL DEPENDS ON WHICH CORNER IS `p0`, so
        // canonicalising the FACE does not make this a function of the
        // geometry - it makes it a function of the geometry and of the
        // producer's corner order. That half is a NAMED LIMIT and the witness
        // is at `SourceNormal`.
        if (la::dot(SourceNormal(in, owner), dir) == 0.0) continue;
        if (!EdgeFaceInFacePlane(in, 3 * other, owner)) continue;
        // NOR WHEN EITHER ROW IS IN-PLANE (`cru-claude-bitclose`): the edge
        // then lies in that face's plane in the input, so there is no one
        // point of "this edge and that plane" to share, and the row's point
        // is the one pierce of the MOVED face the kernels decided. The
        // direction test above is a different rounding chain from the
        // endpoint heights that make a row in-plane and does not exclude it:
        // MEASURED on the 2,695-pose ledger, 8 joins on `frame.self` put an
        // in-plane row in a class with a transverse one, and 4 of its in-plane
        // rows then carried a point that was neither end of their clip.
        // That measurement predates the one-mesh move. At the tip of
        // `cru-claude-landmove`, `frame.self` produces no in-plane row, and on
        // `gyroid.self`, the pose `BitCheck` now reads, this pass rewrites no
        // point, so no pose measured there exercises this scope.
        if (EdgeInFacePlane(in, edge, fp) || EdgeInFacePlane(in, edge, fq))
          continue;
        up[root(p)] = root(q);
      }
    std::vector<size_t> first(n, n);
    std::vector<int> members(n, 0);
    for (size_t p = 0; p < n; ++p) {
      const size_t r = root(p);
      if (first[r] == n) first[r] = p;
      ++members[r];
    }
    for (size_t p = 0; p < n; ++p)
      selfX.v12[i + p] = selfX.v12[i + first[root(p)]];
    // THE CLASS, PUBLISHED. A class of ONE is not a stack, so it gets no
    // label: the consumer's scope is "these records are the same stack", and
    // a singleton can never satisfy it.
    if (planeClass)
      for (size_t p = 0; p < n; ++p) {
        const size_t r = root(p);
        if (members[r] >= 2)
          (*planeClass)[i + p] = static_cast<int>(i + first[r]);
      }
    i = j;
  }
  return selfX;
}

// A RETAINED FACE-PAIR SEGMENT OWNS EACH SHARED SOURCE-VERTEX END ONCE. The
// four crossing-end paths below can charge only records their own producers
// emit: an ordinary end, an in-plane second end, that end's extra fan pairs,
// or a three-sheet point. `DistinctSourcePairs::Admit` deliberately emits no
// ordinary row where the edge and the face share a source vertex, and two
// sheets at such a position are not a triple point. The reciprocal
// `EdgePairEvents` domain has the same limitation: without a reciprocal
// source-edge event it has no record to parameterize.
//
// Retention is the authority here. Iterating the composed map can add to a
// face-pair segment that some retained delivery already established, but it
// cannot invent a key. That distinction is measured by `cop.flip.same.x`:
// charging every face pair whose faces merely share `(2,1,1)` would invent
// `(8,11)` and `(8,15)` and turn its empty odd set into two false odd pairs.
// This function reaches neither absent pair. `FragDropped` is the full-face
// retention receipt: a pair with either face dropped is not a retained
// face-pair segment even if an earlier delivery put its key in this diagnostic
// map. `SegmentEndpointDelivery` also takes such a pair out of the fan before
// it is charged, on the same receipt (`cru-claude-droppedpair`, 2026-08-24).
//
// AND THE CITATION BELOW HAS GONE STALE, said rather than quietly dropped: the
// old text read "That is measured by `retess.pierce.r4.d5` pair `(93,95)`,
// whose face 95 is fragment-dropped and whose odd count must remain."
// Re-measured 2026-08-24 through `DyadicFirst.OddSets` at `23e4181d`,
// `retess.pierce.r4.d5` carries **no odd face-pair key at all**, with or
// without the delivery arm, so that pose no longer exhibits the thing it was
// cited for. The SKIP is still load bearing - it is what keeps this term from
// inventing a key on a dead pair - but its committed witness needs finding
// again. `deliveredSegmentEnds` is the final half: an
// existing path that already charged this pair at the shared position owns the
// end, so this term contributes once rather than twice.
//
// POSITIONS ARE COMPARED with exact binary64 `vec3 ==`, the same spelling
// `BuildSheetIndex` uses. The two corners are stored positions; a RECEIPT is
// keyed by the stored vertex its end is where an input fact names one, and by
// the end's own bits only where none does (`chargeSegmentEnd`,
// `cru-claude-bitclose`). (This sentence used to open "COMPONENTS ARE
// TOPOLOGICAL and"; the component gate it described is deleted below and the
// paragraph beside the loop says why.) There is no
// coordinate-class test, tolerance, snap, or triple-point route. For two
// non-coplanar triangles, a common vertex on their one-dimensional
// intersection is an end of that intersection: a nondegenerate triangle's
// vertex cone cannot contain both directions of the line. The input that
// would make this term wrong is therefore an existing retained key that does
// not denote that face pair's segment, or a degenerate/coplanar pair admitted
// to this map as though it did. Those are producer-contract violations rather
// than cases this consumer can adjudicate from an endpoint count.
//
// THE WITNESSES THIS TERM WAS BUILT ON ARE NOT WITNESSES OF IT NOW.
// `retess.pierce.r4.d5` `(247,249)` and `retess.pierce.r8.d5` `(983,985)` each
// shared one source position across two components with no receipt there,
// before the one-mesh move. A position two PARTS share is not charged below,
// and on the whole 2,731-pose sweep at both numberings no such pair is left
// without a receipt (7,363 reached at home, 7,199 renumbered, 0 of either
// unreceipted), so the sweep cannot grade that half of the rule. The fixtures
// that do are `TiltedContact.*` and `SharedPosition.*`.
void ChargeSharedVertexSegmentEnds(
    const Manifold::Impl& in, const SelfParts& parts,
    std::map<std::pair<int, int>, int>& pointsOnSegment,
    const std::set<SegmentEndReceipt>& deliveredSegmentEnds,
    const CoplanarFusion& fusion,
    const std::set<std::pair<int, int>>& cornerPieceDropped,
    std::vector<SharedVertexSegmentEnd>* charged) {
  if (pointsOnSegment.empty()) return;
  DEBUG_ASSERT(parts.rank.size() == in.NumVert(), logicErr,
               "one move part per vertex");

  // THE DIFFERENT-COMPONENT GATE IS DELETED, AND THE REASON IS THAT IT SCOPED
  // BY WHERE THE CLASS WAS FIRST SEEN RATHER THAN BY THE ARGUMENT.
  // (`cru-claude-pierceend` measured the deletion at `+0 / -0` on the whole
  // ledger; `cru-claude-wholeedge` re-measured it and is landing it.) Every
  // witness this term was built on was two separate parts touching, so the two
  // faces of a shared-vertex end were always in different components and the
  // gate never cost anything. It is not what the paragraph above needs: that
  // argument is about two NON-COPLANAR TRIANGLES sharing a vertex, and it says
  // nothing about whether one closed shell or two supply them. A single shell
  // that passes through ITSELF supplies them from one component -
  // `MinReproWitness.TheTransverseSixTriangleMemberRefuses`, six triangles, one
  // crossing, whose two chords each end at a base vertex that is a corner of
  // the pierced face.
  //
  // NOTHING ELSE GUARDS LESS. The loop still walks only keys ALREADY IN
  // `pointsOnSegment`, so it cannot invent a face-pair segment; it still skips
  // a fused face; and it still defers to `deliveredSegmentEnds`, so a pair some
  // other path already charged at that position is not charged twice. The
  // position it names is a SOURCE VERTEX, which already has an `i03` slot and
  // is already an output vertex, so no point of the arrangement is created.
  // There is no coordinate test, tolerance, snap or band here and this adds
  // none.
  //
  // *** AND THE END IS NOW HANDED TO THE WRITER AS WELL AS TO THE COUNT. ***
  // Until this commit the charge reached the parity number and NOTHING ELSE:
  // `pointsOnSegment` is local to step 6 and dies with it, while the list
  // `AppendNewEdges` actually pairs up is `edgesNew`, built later. So the
  // diagnostic said "even" about a list that was still odd, and `PairUp`
  // reported the same missing end as a non-manifold edge one stage further on.
  // `charged` is that same decision delivered to the assembly, which is the
  // only reason widening the gate above is a repair rather than a silencing.
  //
  // THE `break` LEAVES THE OUTER LOOP RUNNING ON PURPOSE, AND A SECOND CHARGE
  // WOULD BE THE RIGHT ANSWER RATHER THAN A DOUBLE ONE. Two faces can share TWO
  // vertex positions, and then the face-pair segment has two shared-vertex
  // ends; the parity law wants an EVEN count, so charging both is what makes it
  // even. The `break` is only "one second corner per first corner". MEASURED by
  // `cru-claude-fourview`, DEBUG+ASSERT: the second match is richly presented -
  // 1,340 entries of 136,948 in the operator test binary and 177 of 39,338 on
  // the whole 2,688-pose ledger reach it, never a third - and it is suppressed
  // EVERY time by `deliveredSegmentEnds`, so 71 charges fired and not one entry
  // charged twice.
  //
  // WHAT WOULD BE A TRUE DOUBLE CHARGE IS NARROWER AND IS NAMED RATHER THAN
  // GUARDED: `deliveredSegmentEnds` is not updated inside this loop, so two
  // corners of `faces.first` at ONE position would charge one receipt twice.
  // That needs a triangle with two coincident corners, which
  // `RemoveDegenerates` removes at ingest; measured 0. Note a second charge is
  // parity-NEUTRAL either way - it moves the count by two - so it can neither
  // create nor repair an odd list. What it can do is diverge from the writer,
  // which declines its second push on `list.size() != 1` in
  // `AssembleRetainedSurface`; that divergence is already stated there.
  //
  // A SHARED POSITION IS CHARGED ONLY WHERE THE TWO CORNERS ARE IN ONE PART
  // (`parts`, the move's own parts from `SelfMoveParts`). One vertex is one
  // part, so a shared INDEX is always charged. The argument above is about two
  // faces that share a CORNER, and the faces it must hold for are the ones the
  // records describe: the input under the one-mesh move (`Moved::Self`), where
  // vertex `v` of part `p` sits at `vertPos_[v] + s_p disp[v] + t_p`, with
  // `s_p` and `t_p` the part's scale and shift and `disp[v]` read from `v`'s
  // own incident face planes. The vertex order (`Shadows`' third rung) gives
  // two vertices at one position one rank, so it never separates them.
  //
  // "ONE POINT" AND "TWO POINTS" ARE DECIDED IN BINARY64, AT `Shadows`. For two
  // corners at one input position the kernels compare the rounded deltas
  // `movedP - p` and `movedQ - q` on the axis in hand, and the corners are tied
  // exactly where those are equal. `RemoveOverlaps3D` sends three or more parts
  // to `JoinParts`, so here there are at most two, `f` is 0 or 1, and the two
  // parts' shifts differ by `step (1/61, 1/89, 1/113)`, at least
  // `step / 113 = epsilon_ / 452` on every axis. `epsilon_` is at least
  // `kPrecision * bBox_.Scale()`, so that is at least 9.96 ulp of the largest
  // coordinate: far above the rounding of the moved values. The displacement
  // terms add to it or cancel it, and only an exact cancellation leaves the
  // two corners tied.
  //
  // - TWO PARTS: the two corners are two points and the two moved faces do
  //   not share a corner there. Where their intersection segment ends near the
  //   position it ends at a pierce of the moved configuration, which is a
  //   record and is delivered by the record. A charge here is an end that does
  //   not exist: `tilted.opp` (two sheared cubes stacked) and two of the three
  //   two-part `SharedPosition.*` members (`twotet`, `bipyr.sheared`) raised
  //   `kFacePairSegmentParity` on exactly such charges, at both numberings.
  //   The third, `bipyr`, leaves every such pair receipted.
  //   The cancellation is the exact equation `(1 + fa/8) disp[a] - (1 + fb/8)
  //   disp[b] = (fb - fa)(1/61, 1/89, 1/113)`, held in the rounded deltas.
  //   Equal displacements cannot meet it (every displacement is the zero
  //   vector or at least unit length, and it would need length
  //   8 |(1/61, 1/89, 1/113)| = 0.175). Unequal ones can in the reals, and the
  //   displacements are file-local to the move, so this term does not ask. On
  //   such an input this term would miss an end and `kFacePairSegmentParity`
  //   would raise.
  //   THE BEHAVIOUR THIS CHANGES, named: a cross-part pair whose segment had
  //   one delivered end and no receipt at the shared position used to count 2
  //   here and have that end written. It now counts 1 and
  //   `kFacePairSegmentParity` raises. MEASURED: on the whole sweep at both
  //   numberings and in every committed `b3_*` test binary except
  //   `b3_star_winding_test` (not run), the only cross-part pairs
  //   left without a receipt are the eight of `tilted.opp`, where the charge
  //   was a third end, not a second.
  // - ONE PART, TWO VERTICES: one scale and one shift, so the corners are one
  //   point exactly where `disp` agrees. This term charges every such pair,
  //   which is WIDER than that statement. Both cases are in the tree:
  //   - `SharedPosition.OnePartPyramidsOweTheirCommonApexAnEnd`: two apexes of
  //     one part, both displaced by the vertex normal `(0,0,1)`, so one point
  //     after the move. No record carries the apex, and without this charge
  //     the eight segments ending there read odd.
  //   - The slit ring, the pinched block and the bicone with two apex copies
  //     (all three fail today with or without the charge): the two copies'
  //     displacements differ and the move separates them, yet at the slit
  //     ring and the pinched block no record carries the end either, and
  //     without the charge each gains an odd face pair. That group is open,
  //     and this term keeps charging it.
  // A TRIPLE POINT ON THE PAIR'S SEGMENT CAN LEAVE THE CORNER'S PIECE OUT, and
  // then the corner is no end (`TriplePoints::cornerPieceDropped`).
  for (auto& [faces, count] : pointsOnSegment) {
    if (fusion.FragDropped(faces.first) || fusion.FragDropped(faces.second))
      continue;
    if (cornerPieceDropped.count(faces) != 0) continue;

    int& points = count;
    ForEachSharedCorner(in, parts, faces, [&](int first, int second) {
      const int vert = in.halfedge_.Start(first);
      if (deliveredSegmentEnds.count({faces, PositionBits(in.vertPos_[vert])}))
        return;
      ++points;
      if (charged != nullptr)
        charged->push_back({faces, vert, in.halfedge_.Start(second)});
    });
  }
}

}  // namespace manifold
