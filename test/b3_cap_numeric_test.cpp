// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include <gtest/gtest.h>

#include <array>
#include <atomic>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <optional>
#include <type_traits>
#include <utility>

#include "../src/b3_cap.h"

#if defined(__SSE2__)
#include <xmmintrin.h>

#endif

namespace {

std::atomic<bool> gCountAllocations{false};
std::atomic<size_t> gAllocationCount{0};

}  // namespace

// ---------------------------------------------------------------------------
// -Wmismatched-new-delete: gcc inlines the malloc inside the replacement
// `operator new` and the free inside the replacement `operator delete`, then
// reports every pairing as a mismatched allocation family. It is a false
// positive of the legal global-replacement idiom and a hard error under
// MANIFOLD_STRICT. The two macros bracket ONLY the replacement operator
// definitions, so the suppression does not leak. Honest limit (R7 attack,
// measured): gcc mostly cannot see a genuine user-level new/free mismatch
// through malloc-backed replacement operators anyway, so this warning family
// was already lossy here before the pragma - it removes false positives, not
// real detection.
//
// These two macros lived in `test/b3_test_support.h` until 2026-08-07, when
// that header went with the b3 subsystem. THIS FILE WAS ITS LAST CONSUMER, and
// a shared header with one includer is not shared - so they moved here rather
// than leaving a 40-line header behind. If a second test binary ever needs
// them, take them back out to a header then, not before.
// ---------------------------------------------------------------------------
#if defined(__GNUC__) && !defined(__clang__)
#define B3_TEST_BEGIN_REPLACEMENT_OPERATORS() \
  _Pragma("GCC diagnostic push")              \
      _Pragma("GCC diagnostic ignored \"-Wmismatched-new-delete\"")
#define B3_TEST_END_REPLACEMENT_OPERATORS() _Pragma("GCC diagnostic pop")
#else
#define B3_TEST_BEGIN_REPLACEMENT_OPERATORS()
#define B3_TEST_END_REPLACEMENT_OPERATORS()
#endif

B3_TEST_BEGIN_REPLACEMENT_OPERATORS()
void* operator new(std::size_t size) {
  void* allocation = std::malloc(size == 0 ? 1 : size);
  if (allocation == nullptr) throw std::bad_alloc();
  if (gCountAllocations.load(std::memory_order_relaxed))
    gAllocationCount.fetch_add(1, std::memory_order_relaxed);
  return allocation;
}

void* operator new[](std::size_t size) {
  void* allocation = std::malloc(size == 0 ? 1 : size);
  if (allocation == nullptr) throw std::bad_alloc();
  if (gCountAllocations.load(std::memory_order_relaxed))
    gAllocationCount.fetch_add(1, std::memory_order_relaxed);
  return allocation;
}

// THE NOTHROW COUNTING CONTRACT. The nothrow overloads MUST increment this
// TU's counter; the `allocation != nullptr` guard is their only difference
// from the throwing form and is correct, because a failed nothrow allocation
// allocated nothing. Before the R1 sweep they returned a bare malloc and never
// incremented, so a `std::nothrow` allocation inside an `AllocationScope` was
// INVISIBLE and every zero-allocation assertion in the binary was blind to it
// (cru-capcore-c8-close-REPORT.md adjudication C(i); 16 sites in 8 files).
// `NothrowAllocationIsCounted` below is the SELF-PROVING gate: on that older
// body it counts 0 instead of 2 and FAILS. Enforcement tier: TESTS/SANITIZERS.
// Stated here because test/b3_test_support.h, which used to state it once for
// every b3 TU, went with the b3 subsystem and this is now the only such TU.
void* operator new(std::size_t size, const std::nothrow_t&) noexcept {
  void* allocation = std::malloc(size == 0 ? 1 : size);
  if (allocation != nullptr &&
      gCountAllocations.load(std::memory_order_relaxed))
    gAllocationCount.fetch_add(1, std::memory_order_relaxed);
  return allocation;
}

void* operator new[](std::size_t size, const std::nothrow_t&) noexcept {
  void* allocation = std::malloc(size == 0 ? 1 : size);
  if (allocation != nullptr &&
      gCountAllocations.load(std::memory_order_relaxed))
    gAllocationCount.fetch_add(1, std::memory_order_relaxed);
  return allocation;
}

void operator delete(void* allocation) noexcept { std::free(allocation); }

void operator delete[](void* allocation) noexcept { std::free(allocation); }

void operator delete(void* allocation, std::size_t) noexcept {
  std::free(allocation);
}

void operator delete[](void* allocation, std::size_t) noexcept {
  std::free(allocation);
}
B3_TEST_END_REPLACEMENT_OPERATORS()

void operator delete(void* allocation, const std::nothrow_t&) noexcept {
  std::free(allocation);
}

void operator delete[](void* allocation, const std::nothrow_t&) noexcept {
  std::free(allocation);
}

namespace {

using manifold::b3cap::AddOutward;
using manifold::b3cap::HullIntervals;
using manifold::b3cap::Interval;
using manifold::b3cap::IntervalVector;
using manifold::b3cap::IsMagnitude;
using manifold::b3cap::L1Upper;
using manifold::b3cap::RoundDownOutward;
using manifold::b3cap::RoundUpOutward;

// An interval is not a bare double in either direction: the only constructor
// taking endpoints is private, so every interval comes from a named factory.
static_assert(!std::is_convertible_v<Interval, double>);
static_assert(!std::is_convertible_v<double, Interval>);

class AllocationScope {
 public:
  AllocationScope() {
    gAllocationCount.store(0, std::memory_order_relaxed);
    gCountAllocations.store(true, std::memory_order_relaxed);
  }

  ~AllocationScope() {
    gCountAllocations.store(false, std::memory_order_relaxed);
  }

  size_t count() const {
    return gAllocationCount.load(std::memory_order_relaxed);
  }
};

// THE DECLARED DOMAIN EDGE. Every family that used to sit at 2^700 / 2^-400
// sits here instead: the enclosures-at-extremes law binds AT THE EDGE OF
// THE DECLARED DOMAIN, and D(E=100) is what the entry gate admits
// (CAPCORE-IMPL-PLAN.md REVISION 5 items 1-3 and 6).
constexpr double kDomainEdge = 0x1p100;
constexpr double kDomainEdgeReciprocal = 0x1p-100;
const double kMinSubnormal = std::numeric_limits<double>::denorm_min();
const double kMaxFinite = std::numeric_limits<double>::max();
const double kInfinity = std::numeric_limits<double>::infinity();

// Interval::isFinite was deleted with zero production consumers. Finiteness
// of an interval is a TEST-side question here - production asks IsMagnitude
// of a scalar instead - so it lives as this local predicate rather than as
// core surface. The exact-zero counterpart needs no helper at all: the
// exact zero interval IS the default-constructed Interval, so `==
// Interval()` says it.
bool IsFiniteInterval(const Interval& interval) {
  return std::isfinite(interval.lower()) && std::isfinite(interval.upper());
}

double DoubleFromBits(uint64_t bits) {
  double value = 0.0;
  static_assert(sizeof(value) == sizeof(bits));
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

// STRICTLY outward on both sides. Every use of this is an inward-endpoint
// mutation detector: an implementation that returned the round-to-nearest
// endpoint, or stepped the wrong way, fails it.
void ExpectStrictlyEncloses(const Interval& interval, double value) {
  EXPECT_LT(interval.lower(), value);
  EXPECT_GT(interval.upper(), value);
}

TEST(B3CapNumeric, OutwardStepsMoveEveryEndpointOneRepresentableStep) {
  EXPECT_EQ(RoundDownOutward(1.0), std::nextafter(1.0, -kInfinity));
  EXPECT_EQ(RoundUpOutward(1.0), std::nextafter(1.0, kInfinity));
  EXPECT_LT(RoundDownOutward(1.0), 1.0);
  EXPECT_GT(RoundUpOutward(1.0), 1.0);
  EXPECT_LT(RoundDownOutward(-1.0), -1.0);
  EXPECT_GT(RoundUpOutward(-1.0), -1.0);

  // A rounded zero surrounds to the two min subnormals - the binary64 form
  // of the tiny endpoint the deleted working frame used to build by hand.
  EXPECT_EQ(RoundDownOutward(0.0), -kMinSubnormal);
  EXPECT_EQ(RoundUpOutward(0.0), kMinSubnormal);

  // At the declared domain edge, and at both ends of the finite range.
  EXPECT_LT(RoundDownOutward(kDomainEdge), kDomainEdge);
  EXPECT_GT(RoundUpOutward(kDomainEdge), kDomainEdge);
  EXPECT_LT(RoundDownOutward(kDomainEdgeReciprocal), kDomainEdgeReciprocal);
  EXPECT_GT(RoundUpOutward(kDomainEdgeReciprocal), kDomainEdgeReciprocal);
  EXPECT_GT(RoundUpOutward(kMaxFinite), kMaxFinite);
  EXPECT_LT(RoundDownOutward(kMinSubnormal), kMinSubnormal);

  // TOTALITY. The step is idempotent at the infinite endpoints, and a NaN -
  // which can only come from an unbounded operand combination - becomes the
  // infinite endpoint in the step's own direction rather than a NaN
  // endpoint.
  EXPECT_EQ(RoundUpOutward(kInfinity), kInfinity);
  EXPECT_EQ(RoundDownOutward(-kInfinity), -kInfinity);
  EXPECT_EQ(RoundDownOutward(kInfinity - kInfinity), -kInfinity);
  EXPECT_EQ(RoundUpOutward(kInfinity - kInfinity), kInfinity);
}

TEST(B3CapNumeric, IntervalConstructionKeepsItsInvariantAndItsPredicates) {
  const Interval zero;
  EXPECT_EQ(zero, Interval());
  EXPECT_TRUE(IsFiniteInterval(zero));
  EXPECT_FALSE(zero.excludesZero());
  EXPECT_TRUE(zero.contains(0.0));
  EXPECT_EQ(zero.absoluteUpper(), 0.0);
  EXPECT_EQ(zero, Interval::Exact(0.0));
  EXPECT_EQ(Interval::Exact(-0.0), Interval::Exact(0.0));

  const Interval two = Interval::Exact(2.0);
  EXPECT_EQ(two.lower(), 2.0);
  EXPECT_EQ(two.upper(), 2.0);
  EXPECT_TRUE(two.excludesZero());
  EXPECT_EQ(two.absoluteUpper(), 2.0);

  const Interval straddling = Interval::Endpoints(-4.0, 2.0);
  EXPECT_FALSE(straddling.excludesZero());
  EXPECT_EQ(straddling.absoluteUpper(), 4.0);
  EXPECT_TRUE(straddling.contains(-4.0));
  EXPECT_TRUE(straddling.contains(2.0));
  EXPECT_FALSE(straddling.contains(2.5));
  EXPECT_TRUE(Interval::Endpoints(-4.0, 0.0).excludesZero() == false);
  EXPECT_TRUE(Interval::Endpoints(kMinSubnormal, 2.0).excludesZero());

  // THE CONSTRUCTOR GATE. An endpoint pair that cannot name a set of reals
  // yields the unbounded interval, so no Interval anywhere holds a NaN
  // endpoint or a crossed pair.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  EXPECT_EQ(Interval::Endpoints(nan, 1.0), Interval::Unbounded());
  EXPECT_EQ(Interval::Endpoints(1.0, nan), Interval::Unbounded());
  EXPECT_EQ(Interval::Endpoints(1.0, -1.0), Interval::Unbounded());
  EXPECT_EQ(Interval::Exact(nan), Interval::Unbounded());
  EXPECT_FALSE(IsFiniteInterval(Interval::Unbounded()));
  EXPECT_FALSE(Interval::Unbounded().excludesZero());
  EXPECT_TRUE(Interval::Unbounded().contains(kMaxFinite));

  EXPECT_TRUE(IsMagnitude(0.0));
  EXPECT_TRUE(IsMagnitude(kMaxFinite));
  EXPECT_FALSE(IsMagnitude(-kMinSubnormal));
  EXPECT_FALSE(IsMagnitude(kInfinity));
  EXPECT_FALSE(IsMagnitude(nan));
}

// The V3 gap-54 family, re-derived as ordinary binary64 addition. The
// deleted working frame kept the operands separate and never formed the
// rounded sum; plain binary64 forms it, LOSES the small term to
// round-to-nearest, and the outward step is what recovers the enclosure.
// The exact sum 2 + 2^-53 is not representable, so an enclosure is all any
// of these can give.
TEST(B3CapNumeric, AdditionWidensGap54Gap1AndMixedSigns) {
  const Interval two = Interval::Exact(2.0);
  const Interval gap54 = Interval::Exact(0x1p-53);

  // The DOMINANT-TERM case: round-to-nearest loses the addition outright.
  EXPECT_EQ(2.0 + 0x1p-53, 2.0);
  const Interval gap54Sum = two + gap54;
  ExpectStrictlyEncloses(gap54Sum, 2.0);
  EXPECT_EQ(gap54Sum.lower(), std::nextafter(2.0, -kInfinity));
  EXPECT_EQ(gap54Sum.upper(), std::nextafter(2.0, kInfinity));
  // The LOST TERM is inside the widened interval even though the rounded
  // sum dropped it: the upper endpoint is 2 + 2^-51, above the true 2 +
  // 2^-53.
  EXPECT_GT(gap54Sum.upper(), 2.0 + 0x1p-52);
  EXPECT_TRUE(gap54Sum.contains(2.0));

  const Interval gap54Difference = two - gap54;
  ExpectStrictlyEncloses(gap54Difference, 2.0);

  const Interval mixedSign = Interval::Exact(-2.0) + gap54;
  ExpectStrictlyEncloses(mixedSign, -2.0);

  // GAP 1: both terms are the same binade apart, so the rounded sum is
  // inexact in the ordinary way.
  const double high = 0x1.fffffffffffffp+0;
  const double low = 0x1.fffffffffffffp-1;
  const Interval gap1Sum = Interval::Exact(high) + Interval::Exact(low);
  const double roundedGap1 = high + low;
  ExpectStrictlyEncloses(gap1Sum, roundedGap1);
  EXPECT_TRUE(gap1Sum.contains(roundedGap1));

  // GAP 1 in the significand: 1 + ulp added to itself.
  const double neighbour = 0x1.0000000000001p+0;
  const Interval neighbourSum =
      Interval::Exact(neighbour) + Interval::Exact(neighbour);
  ExpectStrictlyEncloses(neighbourSum, 2.0 * neighbour);
}

TEST(B3CapNumeric, CancellationToZeroWidensButExactZeroDoesNot) {
  // CANCELLATION TO ZERO. The rounded sum is exactly zero and the node
  // still widens, because the OPERANDS were only endpoints of enclosures.
  const Interval cancelled = Interval::Exact(1.0) + Interval::Exact(-1.0);
  ExpectStrictlyEncloses(cancelled, 0.0);
  EXPECT_NE(cancelled, Interval());
  EXPECT_FALSE(cancelled.excludesZero());
  EXPECT_EQ(cancelled.lower(), -kMinSubnormal);
  EXPECT_EQ(cancelled.upper(), kMinSubnormal);

  // THE EXACT-ZERO SHORT-CIRCUIT, the one place a node does not widen: the
  // sum of two exact zeros is exactly representable, so a P0 leaf's zero
  // delta stays zero through any number of rebases.
  const Interval zero;
  EXPECT_EQ(zero + zero, Interval());
  EXPECT_EQ(zero - zero, Interval());
  EXPECT_EQ(zero + zero + zero, Interval());
  EXPECT_EQ(AddOutward(0.0, 0.0), 0.0);

  // 0 * anything is exact too, which is also what keeps 0 * Inf from
  // forming a NaN endpoint.
  EXPECT_EQ(zero * Interval::Exact(kMaxFinite), Interval());
  EXPECT_EQ(zero * Interval::Endpoints(-kInfinity, kInfinity), Interval());
  EXPECT_EQ(zero * Interval::Exact(kDomainEdge), Interval());

  // Adding an exact zero to a NONZERO interval is a real node and widens.
  EXPECT_NE(Interval::Exact(2.0) + zero, Interval());
  ExpectStrictlyEncloses(Interval::Exact(2.0) + zero, 2.0);
}

TEST(B3CapNumeric, ProductAndQuotientWidenAndKeepEveryOutwardExtreme) {
  // A PINNED INEXACT PRODUCT: (1 + ulp)^2 is not representable.
  const double neighbour = 0x1.0000000000001p+0;
  const Interval square =
      Interval::Exact(neighbour) * Interval::Exact(neighbour);
  const double roundedSquare = neighbour * neighbour;
  EXPECT_EQ(roundedSquare, 0x1.0000000000002p+0);
  ExpectStrictlyEncloses(square, roundedSquare);
  EXPECT_TRUE(square.contains(roundedSquare));

  const Interval quotient = Interval::Exact(1.0) / Interval::Exact(3.0);
  const double roundedQuotient = 1.0 / 3.0;
  ExpectStrictlyEncloses(quotient, roundedQuotient);
  // QUOTIENT NEIGHBOUR MUTATION: the endpoints are the immediate neighbours
  // of the rounded quotient, so an interval one step tighter would exclude
  // the true value and one step wider would be a second blanket ulp.
  EXPECT_EQ(quotient.lower(), std::nextafter(roundedQuotient, -kInfinity));
  EXPECT_EQ(quotient.upper(), std::nextafter(roundedQuotient, kInfinity));

  // A DENOMINATOR TOUCHING ZERO admits arbitrarily large quotients, so the
  // enclosing answer is unbounded and certifies nothing. Total, not
  // refused.
  EXPECT_EQ(Interval::Exact(1.0) / Interval::Endpoints(-1.0, 1.0),
            Interval::Unbounded());
  EXPECT_EQ(Interval::Exact(1.0) / Interval::Endpoints(0.0, 1.0),
            Interval::Unbounded());
  EXPECT_EQ(Interval::Exact(1.0) / Interval(), Interval::Unbounded());
  EXPECT_FALSE(
      (Interval::Exact(1.0) / Interval::Endpoints(-1.0, 1.0)).excludesZero());

  // ME: the fourth endpoint product is +10 and must remain in the interval.
  const Interval product =
      Interval::Endpoints(-1.0, 2.0) * Interval::Endpoints(-4.0, 5.0);
  EXPECT_GT(product.upper(), 10.0);
  EXPECT_LT(product.lower(), -8.0);

  // The fourth quotient is -8; a skipped fourth candidate crosses truth.
  const Interval mixedQuotient =
      Interval::Endpoints(-2.0, 8.0) / Interval::Endpoints(-4.0, -1.0);
  EXPECT_LT(mixedQuotient.lower(), -8.0);
  EXPECT_GT(mixedQuotient.upper(), 2.0);

  // An exact-zero numerator divides exactly, with no widening.
  EXPECT_EQ(Interval() / Interval::Exact(3.0), Interval());
}

TEST(B3CapNumeric, HullSelectsEndpointsExactlyAndL1FoldsOutward) {
  const Interval hull = HullIntervals(Interval::Endpoints(-2.0, 1.0),
                                      Interval::Endpoints(-1.0, 2.0));
  EXPECT_EQ(hull.lower(), -2.0);
  EXPECT_EQ(hull.upper(), 2.0);
  EXPECT_EQ(HullIntervals(hull, hull), hull);

  const IntervalVector first{Interval::Endpoints(-2.0, 1.0),
                             Interval::Exact(0.5), Interval()};
  const IntervalVector second{Interval::Endpoints(-1.0, 2.0), Interval(),
                              Interval::Exact(-3.0)};
  const IntervalVector vectorHull = HullIntervals(first, second);
  EXPECT_EQ(vectorHull[0], Interval::Endpoints(-2.0, 2.0));
  EXPECT_EQ(vectorHull[1], Interval::Endpoints(0.0, 0.5));
  EXPECT_EQ(vectorHull[2], Interval::Endpoints(-3.0, 0.0));

  // L1 WITHOUT SQUARES: the absolute uppers folded with AddOutward, in axis
  // order. Three exact ones sum to strictly more than 3 because each of the
  // two additions widens at its own node.
  const IntervalVector ones{Interval::Exact(1.0), Interval::Exact(1.0),
                            Interval::Exact(1.0)};
  EXPECT_GT(L1Upper(ones), 3.0);
  EXPECT_LT(
      L1Upper(ones),
      std::nextafter(std::nextafter(3.0, kInfinity), kInfinity) + 0x1p-40);
  // MB: choosing the smaller magnitude for either mixed-sign axis makes
  // this result no greater than 3.5 instead of the strict outward upper
  // bound.
  const IntervalVector mixed{Interval::Endpoints(-2.0, 1.0),
                             Interval::Endpoints(-0.5, 0.25),
                             Interval::Endpoints(0.0, 1.0)};
  EXPECT_GT(L1Upper(mixed), 3.5);
  // An all-zero delta has exactly zero reach - the short-circuit again.
  EXPECT_EQ(L1Upper(IntervalVector()), 0.0);

  // WHERE AN INFINITE ENVELOPE FAILS CLOSED: not at the enclosure, which is
  // outward-sound and contains its payload, but one layer later at the
  // CHARGE. An unbounded delta folds to an infinite L1 upper, and
  // IsMagnitude refuses it - so leaf-certificate finiteness rests on the
  // ENTRY DOMAIN GATE, not on anything in this substrate
  // (cru-rework-r3-attack-numeric-REPORT.md surface 3, item 2;
  // guarantee-scope-must-match-enforcement-scope).
  const IntervalVector unboundedDelta{Interval::Unbounded(), Interval(),
                                      Interval()};
  EXPECT_TRUE(unboundedDelta[0].contains(1.0));
  EXPECT_TRUE(unboundedDelta[0].contains(kMaxFinite));
  EXPECT_EQ(L1Upper(unboundedDelta), kInfinity);
  EXPECT_FALSE(IsMagnitude(L1Upper(unboundedDelta)));
  // Two distinct values in the distinguished field: the same fold over a
  // finite domain-edge delta IS a magnitude.
  const IntervalVector edgeDelta{Interval::Exact(kDomainEdge),
                                 Interval::Exact(kDomainEdge),
                                 Interval::Exact(kDomainEdge)};
  EXPECT_TRUE(IsMagnitude(L1Upper(edgeDelta)));
  EXPECT_GT(L1Upper(edgeDelta), 3.0 * kDomainEdge);

  EXPECT_GT(AddOutward(2.0, 0x1p-53), 2.0);
  EXPECT_EQ(AddOutward(2.0, 0x1p-53), std::nextafter(2.0, kInfinity));
  EXPECT_EQ(AddOutward(kMaxFinite, kMaxFinite), kInfinity);
  EXPECT_FALSE(IsMagnitude(AddOutward(kMaxFinite, kMaxFinite)));
}

// Rebase is (source - anchor) + local, elementwise through linalg. Each of
// the three nodes widens on its own; the vector form is the same law, not a
// blanket step applied once at the end.
TEST(B3CapNumeric, RebaseIsElementwiseAndWidensAtEveryNode) {
  const IntervalVector source{Interval::Exact(3.0),
                              Interval::Exact(kDomainEdge),
                              Interval::Exact(-1.0)};
  const IntervalVector anchor{Interval::Exact(1.0), Interval::Exact(1.0),
                              Interval::Exact(1.0)};
  const IntervalVector local;
  const IntervalVector rebased = (source - anchor) + local;
  ExpectStrictlyEncloses(rebased[0], 2.0);
  ExpectStrictlyEncloses(rebased[1], kDomainEdge - 1.0);
  ExpectStrictlyEncloses(rebased[2], -2.0);

  // Rebasing a point onto its own anchor gives a widened zero, never an
  // exact one: the subtraction is a node even when it cancels.
  const IntervalVector self = (anchor - anchor) + local;
  EXPECT_NE(self[0], Interval());
  ExpectStrictlyEncloses(self[0], 0.0);

  // A DISTANT-ANCHOR rebase, at the domain edge rather than at 2^700: the
  // small local offset survives beside the large anchor as an outward step.
  const IntervalVector distant{Interval::Exact(kDomainEdgeReciprocal),
                               Interval::Exact(kDomainEdgeReciprocal),
                               Interval::Exact(kDomainEdgeReciprocal)};
  const IntervalVector edgeAnchor{Interval::Exact(kDomainEdge),
                                  Interval::Exact(kDomainEdge),
                                  Interval::Exact(kDomainEdge)};
  const IntervalVector distantRebase = (distant - edgeAnchor) + local;
  EXPECT_TRUE(distantRebase[0].contains(kDomainEdgeReciprocal - kDomainEdge));
  EXPECT_LT(distantRebase[0].upper(), 0.0);
  EXPECT_NE(distantRebase[0], Interval());
}

// THE DOMAIN-EDGE MATRIX. It replaces the 2^700 / 2^-400 / min-subnormal /
// max-finite scale-extreme matrix outright: the enclosures-at-extremes law
// now binds at 2^100, the edge of the domain the operator declares
// (REVISION 5 item 6). Every primitive is falsified there.
TEST(B3CapNumeric, EveryEnclosureHoldsAtTheDeclaredDomainEdge) {
  struct EdgeCase {
    double first;
    double second;
  };
  const std::array<EdgeCase, 6> cases = {{
      {kDomainEdge, kDomainEdge},
      {kDomainEdge, kDomainEdgeReciprocal},
      {kDomainEdgeReciprocal, kDomainEdge},
      {kDomainEdge, -kDomainEdge},
      {kDomainEdge, kMinSubnormal},
      {kDomainEdgeReciprocal, kDomainEdgeReciprocal},
  }};
  for (const EdgeCase& edge : cases) {
    const Interval first = Interval::Exact(edge.first);
    const Interval second = Interval::Exact(edge.second);
    EXPECT_TRUE((first + second).contains(edge.first + edge.second));
    EXPECT_TRUE((first - second).contains(edge.first - edge.second));
    EXPECT_TRUE((first * second).contains(edge.first * edge.second));
    EXPECT_TRUE((first / second).contains(edge.first / edge.second));
    EXPECT_TRUE(IsFiniteInterval(first + second));
    EXPECT_TRUE(IsFiniteInterval(first * second));
    ExpectStrictlyEncloses(first * second, edge.first * edge.second);
  }

  // A degree-6 interior at the domain edge stays inside the finite range -
  // this is the static bound degree*E + depth <= 1022 observed, not
  // asserted: 6 * 100 is 600 binades below the top.
  Interval power = Interval::Exact(kDomainEdge);
  for (int factor = 1; factor < 6; ++factor)
    power = power * Interval::Exact(kDomainEdge);
  EXPECT_TRUE(IsFiniteInterval(power));
  EXPECT_TRUE(power.excludesZero());
  EXPECT_GT(power.lower(), 0.0);

  // The bottom of the same graph underflows GRADUALLY and stays sound: an
  // enclosure of a subnormal product is still an enclosure.
  Interval tiny = Interval::Exact(kDomainEdgeReciprocal);
  for (int factor = 1; factor < 6; ++factor)
    tiny = tiny * Interval::Exact(kDomainEdgeReciprocal);
  EXPECT_TRUE(IsFiniteInterval(tiny));
  EXPECT_TRUE(tiny.contains(0x1p-600));

  // OVERFLOW IS OUTWARD-SOUND, not a failure: the enclosure is infinite, it
  // mints no magnitude and no charge, and it never becomes a NaN endpoint.
  const Interval overflowed =
      Interval::Exact(kMaxFinite) * Interval::Exact(kMaxFinite);
  EXPECT_FALSE(IsFiniteInterval(overflowed));
  EXPECT_EQ(overflowed.upper(), kInfinity);
  EXPECT_TRUE(overflowed.contains(kMaxFinite));
  const Interval unbounded = Interval::Unbounded();
  EXPECT_TRUE((unbounded + unbounded).contains(0.0));
  EXPECT_TRUE((unbounded - unbounded).contains(0.0));
  EXPECT_TRUE((unbounded * unbounded).contains(0.0));
  EXPECT_EQ(unbounded + Interval::Exact(1.0), Interval::Unbounded());
}

// The tier-2 precondition's detection net (b3_cap.h: "default
// floating-point environment"). It replaces the deleted scoped FTZ/DAZ +
// rounding guard and its 8-way caller-environment matrix. The half of that
// matrix's obligation that asserted agreement between a bit-derived
// representation and the binary64 path DIED WITH THE REPRESENTATION - there
// is no second path left to agree with. What remains is the whole of the
// live obligation: the default environment holds, and the primitives
// neither install nor restore one.
TEST(B3CapNumeric, DefaultFloatingEnvironmentHoldsForOutwardPrimitives) {
  EXPECT_EQ(fegetround(), FE_TONEAREST);
#if defined(__SSE2__)
  const uint32_t mxcsr = _mm_getcsr();
  EXPECT_EQ(mxcsr & 0x8000U, 0U) << "flush-to-zero is set";
  EXPECT_EQ(mxcsr & 0x0040U, 0U) << "denormals-are-zero is set";
#endif

  // Min subnormal, max finite, the domain edge and its reciprocal. Under
  // FTZ/DAZ the first of these is destroyed by the arithmetic below.
  const std::array<double, 6> cases = {
      kMinSubnormal,         kMaxFinite, kDomainEdge,
      kDomainEdgeReciprocal, 2.0,        0x1p-53,
  };
  for (double value : cases) {
    const Interval exact = Interval::Exact(value);
    EXPECT_EQ(exact.lower(), value);
    EXPECT_EQ(exact.upper(), value);
    EXPECT_TRUE(exact.excludesZero());
    ExpectStrictlyEncloses(exact + Interval::Exact(1.0), value + 1.0);
  }
  EXPECT_EQ(DoubleFromBits(0x0000000000000001ULL), kMinSubnormal);
  EXPECT_GT(kMinSubnormal, 0.0);

  // The outward primitives no longer install or restore an environment. A
  // re-introduced scoped guard that leaked its mode would show up here.
  //
  // The comparison below is over the CONTROL bits only. MXCSR bits 0-5 are
  // the exception STATUS flags (IE, DE, ZE, OE, UE, PE); they are sticky
  // and the outward primitives legitimately raise PE (inexact) on the very
  // rounding this substrate is built on. Comparing the whole register
  // asserted "these primitives raise no floating-point exception", which is
  // neither the precondition's claim nor true - it made this test red in a
  // clean process and green only when some earlier test in the same process
  // had already set PE. Control bits (DAZ 6, masks 7-12, RC 13-14, FTZ 15)
  // carry the whole precondition and are what a leaked guard would move.
  const uint32_t kMxcsrStatusFlags = 0x003fU;
  const Interval minimum = Interval::Exact(kMinSubnormal);
  const Interval maximum = Interval::Exact(kMaxFinite);
  EXPECT_LT(RoundDownOutward(kMaxFinite), kMaxFinite);
  EXPECT_GT(RoundUpOutward(kMinSubnormal), kMinSubnormal);
  // At the very top of the finite range the outward step lands on infinity
  // - sound, and exactly the "an infinite endpoint certifies nothing"
  // clause.
  EXPECT_TRUE((minimum + maximum).contains(kMaxFinite));
  EXPECT_EQ((minimum + maximum).upper(), kInfinity);
  EXPECT_TRUE((maximum - minimum).contains(kMaxFinite));
  EXPECT_TRUE((maximum - minimum).lower() < kMaxFinite);
  EXPECT_TRUE((minimum * minimum).contains(0.0));
  EXPECT_TRUE((minimum / maximum).contains(0.0));
  EXPECT_EQ(fegetround(), FE_TONEAREST);
#if defined(__SSE2__)
  EXPECT_EQ(_mm_getcsr() & ~kMxcsrStatusFlags, mxcsr & ~kMxcsrStatusFlags);
  EXPECT_EQ(_mm_getcsr() & 0x8000U, 0U) << "flush-to-zero is set";
  EXPECT_EQ(_mm_getcsr() & 0x0040U, 0U) << "denormals-are-zero is set";
  EXPECT_EQ(_mm_getcsr() & 0x6000U, 0U) << "rounding is not round-to-nearest";
#endif
}

TEST(B3CapNumeric, OutwardPrimitiveLoopUsesNoHeapAllocation) {
  const Interval first = Interval::Exact(0x1.0000000000001p+0);
  const Interval second = Interval::Exact(0x1.fffffffffffffp-1);
  const IntervalVector firstVector{first, second, first};
  const IntervalVector secondVector{second, first, second};
  bool allFinite = true;
  size_t allocations = 0;
  {
    AllocationScope allocationScope;
    for (int iteration = 0; iteration < 64; ++iteration) {
      const Interval add = first + second;
      const Interval subtract = first - second;
      const Interval multiply = first * second;
      const Interval divide = first / second;
      const Interval negate = -first;
      const IntervalVector rebase =
          (firstVector - secondVector) + IntervalVector();
      const IntervalVector hull = HullIntervals(firstVector, secondVector);
      const double l1 = L1Upper(rebase);
      const double charge = AddOutward(first.upper(), second.upper());
      allFinite = allFinite && IsFiniteInterval(add) &&
                  IsFiniteInterval(subtract) && IsFiniteInterval(multiply) &&
                  IsFiniteInterval(divide) && IsFiniteInterval(negate) &&
                  IsFiniteInterval(hull[0]) && std::isfinite(l1) &&
                  std::isfinite(charge);
    }
    allocations = allocationScope.count();
  }
  EXPECT_TRUE(allFinite);
  EXPECT_EQ(allocations, 0);
}

// SELF-PROVING gate for this binary's allocation counter (REWORK-IMPL-PLAN
// R1): on the pre-R1 bare-malloc body it counts 0 instead of 2 and FAILS,
// which is what makes it a gate rather than a green assertion. Contract,
// provenance and enforcement tier: THE NOTHROW COUNTING CONTRACT, stated at
// the replacement operators at the top of this file.
TEST(B3CapNumericAllocationGate, NothrowAllocationIsCounted) {
  void* scalarAllocation = nullptr;
  void* arrayAllocation = nullptr;
  size_t counted = 0;
  {
    AllocationScope scope;
    scalarAllocation = ::operator new(64, std::nothrow);
    arrayAllocation = ::operator new[](64, std::nothrow);
    counted = scope.count();
  }
  ASSERT_NE(scalarAllocation, nullptr);
  ASSERT_NE(arrayAllocation, nullptr);
  ::operator delete(scalarAllocation, std::nothrow);
  ::operator delete[](arrayAllocation, std::nothrow);
  EXPECT_EQ(counted, 2u);
}

}  // namespace
