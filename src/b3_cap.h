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

#pragma once

#include <cmath>
#include <limits>
#ifdef MANIFOLD_DEBUG
// Only for the Interval stream operator below, which exists only in a debug
// build. A default build pulls in no iostream through this header.
#include <ostream>
#endif

#include "manifold/common.h"

// THE OUTWARD-INTERVAL CORE, AND NOTHING ELSE.
//
// This file used to be the head of a ~15,400-line CAP subsystem - leaf
// certifiers, a causal charge DAG, decision blocks, conflict closure and three
// authority-handle types. All of it was deleted on the CAP census
// (.claude/lane-reports/CAP-CENSUS.md): nothing outside b3cap ever called a CAP
// symbol, the library configured, compiled and linked with every CAP file
// removed, and the leaf certifier bounded a value no commit arm keeps.
//
// WHAT SURVIVES HERE HAS NO CONSUMER EITHER, AND THAT IS STATED RATHER THAN
// IMPLIED. Nothing in src/ or test/ calls anything below except
// test/b3_cap_numeric_test.cpp, which grades it. It is retained as the tree's
// only certified outward-rounded arithmetic, against the bounded-distortion
// receipt the ratified identity contract still owes - the obligation is
// written down at test/b3_output_oracle_test.cpp, which is where the operator's
// output gate lives. It is NOT retained on "a future change might need it":
// the code is in git either way. If the receipt gets built somewhere else, or
// does not get built, DELETE THIS FILE - it costs nothing to restore.
//
// The nearest live use anyone has named is an OBSERVER over EarClip's
// outer-versus-hole area band (src/polygon.cpp:730-742), a rounded magnitude
// deciding topology. An envelope may never DECIDE here: the ratified identity
// law bars it, so a metric authority in this operator can only ever observe.
// That law used to be quoted at src/b3_arrangement_commit.h:541-546 ("NO
// MECHANISM IS ADDED, deliberately"); that file went with the b3 subsystem on
// 2026-08-07, and the ratification itself lives in the wiki memory
// exact-vs-inexact-contract, not in any source file.

// PRECONDITION - DEFAULT FLOATING-POINT ENVIRONMENT.
//
// Every declaration in this header is stated for the default binary64
// environment: round-to-nearest-even, no flush-to-zero, no denormals-are-zero,
// and no caller-installed directed rounding mode. A caller that installs a
// different environment and then calls into this substrate gets no promise -
// the outward-step discipline, the zero-exclusion rules, and the certificate
// contents all assume correctly-rounded arithmetic with subnormal support.
//
// This matches the surrounding library: upstream, boolean3 included, contains
// zero floating-point environment manipulation and makes the same implicit
// assumption. The scoped FTZ/DAZ + rounding-mode guard that used to establish
// the environment per operation was deleted with this precondition
// (CAPCORE-IMPL-PLAN.md REVISION 5 item 5, owner: "Follow what Boolean3 does").
// The payload-rounding guard in the b3 predicates was the same class and went
// the same way, so src/ holds no FP environment manipulation at all - the
// precondition below is the whole of the requirement. (b3_predicates.cpp
// itself was deleted with the b3 subsystem on 2026-08-07; the statement about
// src/ is a property of the whole directory and is still true.)
//
// Enforcement tier: DOCUMENTED LIFECYCLE CONTRACT + REVIEW, with one smoke test
// (b3_cap_numeric_test.cpp,
// DefaultFloatingEnvironmentHoldsForOutwardPrimitives) as the detection net.
// Three caller-environment test families used to sweep FE_DOWNWARD /
// FE_UPWARD / FE_TOWARDZERO and FTZ/DAZ and assert that the substrate still
// certified. All three are retired: they asserted the promise this
// precondition disclaims.
namespace manifold::b3cap {

// ===========================================================================
// THE OUTWARD-INTERVAL CORE (CAPCORE-IMPL-PLAN.md REVISION 5 item 4).
//
// Ordinary binary64 endpoints, plus one representable step outward after every
// rounded node. There is no scaled representation, no exponent sidecar, and no
// working frame: the declared input domain D(E=100), enforced at ENTRY by the
// operator (src/boolean_result.cpp:740, declared at src/remove_overlaps3.h:30),
// bounds every graph interior well inside binary64's normal range, so range
// machinery buys nothing (cru-relax-domain-AUDIT.md sec. 2). b3_incidence
// carried the duplicate copy of that check and went on 2026-08-07.
// What survives is ROUNDING-driven and survives any domain.
//
// THE PER-NODE WIDENING LAW. Every nontrivial node widens AT THAT NODE. There
// is no final blanket ulp anywhere in this substrate. A node widens unless its
// result is EXACT (0 + 0, and 0 * anything), because an exact node has no
// rounding error to cover.
//
// TOTALITY. Every operation below returns an Interval for every input; none
// can fail. An infinite endpoint is outward-SOUND - it still encloses the true
// value.
//
// WHAT AN INFINITE ENDPOINT ACTUALLY BLOCKS, stated precisely because the
// blanket "it certifies nothing" that used to stand here is FALSE as written
// (cru-rework-r3-attack-numeric-REPORT.md, surface 3):
//  - It cannot mint a MAGNITUDE, a SEPARATION, or a CHARGE. `IsMagnitude` is
//    the finiteness check and every entry point that takes a caller-supplied
//    magnitude runs it, so an infinite L1 upper is `ChargeOutsideEnvelope` and
//    an infinite charge fails the frontier comparison against R.
//  - It does NOT block a magnitude LOWER bound. `CertifiedMagnitudeLowerBound`
//    reads only the endpoint NEAREST zero, so `[1, +Inf]` certifies a positive
//    lower bound of 1 and is right to. A certificate therefore does NOT imply
//    that the interval it came from is finite, and no caller may assume it.
//    (There is no `isFinite` accessor to reach for: it had zero production
//    consumers and was deleted with `isExactZero`, which was one `==
//    Interval()` away. Finiteness of a SCALAR is `IsMagnitude`, which is the
//    check that actually gates.)
//  - It does NOT block a leaf CERTIFICATE. An overflowed envelope delta of
//    [-inf, +inf] contains its payload and mints; what fails closed is the
//    CHARGE one layer later. Leaf-certificate finiteness rests on the ENTRY
//    DOMAIN GATE (D(E=100), src/boolean_result.cpp:740), not on a static
//    exponent bound
//    and not on anything in this file. Inside D the envelope stays finite -
//    all coordinates at 2^100 give a delta near 2^51 - and the envelope first
//    goes unbounded between 2^200 and 2^400, which entry rejects.
// That is the same practical outcome the deleted sidecar produced with a
// finite-but-enormous envelope.
//
// MAGNITUDES are plain nonnegative binary64 values. `IsMagnitude` states that
// contract; every entry point that accepts a caller-supplied magnitude checks
// it, because the deleted ScaledMagnitude token used to carry it as a type
// invariant.
// ===========================================================================

inline constexpr double kInfiniteEndpoint =
    std::numeric_limits<double>::infinity();

// One representable step outward, the whole of the outward-step discipline.
// A NaN argument can arise only where the true result is unbounded in that
// direction (Inf + (-Inf), Inf - Inf, Inf / Inf), so the enclosing answer is
// the infinite endpoint - which is what keeps every operation total without
// ever admitting a NaN endpoint.
inline double RoundDownOutward(double rounded) {
  if (std::isnan(rounded)) return -kInfiniteEndpoint;
  return std::nextafter(rounded, -kInfiniteEndpoint);
}

inline double RoundUpOutward(double rounded) {
  if (std::isnan(rounded)) return kInfiniteEndpoint;
  return std::nextafter(rounded, kInfiniteEndpoint);
}

// A charge, radius, separation lower bound or perturbation upper bound.
inline bool IsMagnitude(double value) {
  return value >= 0.0 && std::isfinite(value);
}

class Interval {
 public:
  // The exact zero interval. Also what a default-constructed linalg vector
  // element holds, which is why the zero delta needs no factory.
  constexpr Interval() = default;

  // THE ONE CONSTRUCTOR GATE. A NaN endpoint or a crossed pair cannot name a
  // set of reals, so it yields the unbounded interval: still an enclosure of
  // anything the caller could have meant, and it certifies nothing. Every
  // Interval therefore satisfies lower <= upper with no NaN endpoint.
  static Interval Endpoints(double lower, double upper) {
    if (std::isnan(lower) || std::isnan(upper) || lower > upper)
      return Unbounded();
    return Interval(lower, upper);
  }
  static Interval Exact(double value) { return Endpoints(value, value); }
  static Interval Unbounded() {
    return Interval(-kInfiniteEndpoint, kInfiniteEndpoint);
  }

  constexpr double lower() const { return lower_; }
  constexpr double upper() const { return upper_; }

  // The A2 zero-exclusion rule: a certificate may be extracted only from an
  // interval that stays strictly one side of zero.
  constexpr bool excludesZero() const { return lower_ > 0.0 || upper_ < 0.0; }
  constexpr bool contains(double value) const {
    return lower_ <= value && value <= upper_;
  }
  // max(|lower|, |upper|), exact - endpoint selection and negation only.
  double absoluteUpper() const {
    const double negatedLower = -lower_;
    return negatedLower > upper_ ? negatedLower : upper_;
  }

  friend Interval operator+(const Interval& first, const Interval& second) {
    return Interval(SumDown(first.lower_, second.lower_),
                    SumUp(first.upper_, second.upper_));
  }
  friend Interval operator-(const Interval& first, const Interval& second) {
    return first + (-second);
  }
  friend Interval operator-(const Interval& interval) {
    return Interval(-interval.upper_, -interval.lower_);
  }
  friend Interval operator*(const Interval& first, const Interval& second) {
    const Interval lowerLower = Product(first.lower_, second.lower_);
    const Interval lowerUpper = Product(first.lower_, second.upper_);
    const Interval upperLower = Product(first.upper_, second.lower_);
    const Interval upperUpper = Product(first.upper_, second.upper_);
    return Interval(Least(Least(lowerLower.lower_, lowerUpper.lower_),
                          Least(upperLower.lower_, upperUpper.lower_)),
                    Greatest(Greatest(lowerLower.upper_, lowerUpper.upper_),
                             Greatest(upperLower.upper_, upperUpper.upper_)));
  }
  // THE DIVISION RULE. A denominator that does not exclude zero admits
  // arbitrarily large quotients, so the enclosing answer is unbounded. The
  // zero-exclusion DISCIPLINE is unchanged: a producer that needs a
  // certificate refuses before it divides rather than reading this result.
  friend Interval operator/(const Interval& numerator,
                            const Interval& denominator) {
    if (!denominator.excludesZero()) return Unbounded();
    const Interval lowerLower = Quotient(numerator.lower_, denominator.lower_);
    const Interval lowerUpper = Quotient(numerator.lower_, denominator.upper_);
    const Interval upperLower = Quotient(numerator.upper_, denominator.lower_);
    const Interval upperUpper = Quotient(numerator.upper_, denominator.upper_);
    return Interval(Least(Least(lowerLower.lower_, lowerUpper.lower_),
                          Least(upperLower.lower_, upperUpper.lower_)),
                    Greatest(Greatest(lowerLower.upper_, lowerUpper.upper_),
                             Greatest(upperLower.upper_, upperUpper.upper_)));
  }

  friend bool operator==(const Interval& first, const Interval& second) {
    return first.lower_ == second.lower_ && first.upper_ == second.upper_;
  }
  friend bool operator!=(const Interval& first, const Interval& second) {
    return !(first == second);
  }

 private:
  constexpr Interval(double lower, double upper)
      : lower_(lower), upper_(upper) {}

  // std::min/std::max are unusable here: both are unspecified on NaN, and the
  // endpoints they select must be exact.
  static constexpr double Least(double first, double second) {
    return first < second ? first : second;
  }
  static constexpr double Greatest(double first, double second) {
    return first > second ? first : second;
  }

  // THE EXACT-ZERO SHORT-CIRCUIT, in the two places it applies. 0 + 0 and
  // 0 * anything are exactly representable, so they do not widen - and the
  // product case is also what keeps 0 * Inf from ever forming a NaN.
  static double SumDown(double first, double second) {
    if (first == 0.0 && second == 0.0) return 0.0;
    return RoundDownOutward(first + second);
  }
  static double SumUp(double first, double second) {
    if (first == 0.0 && second == 0.0) return 0.0;
    return RoundUpOutward(first + second);
  }
  static Interval Product(double first, double second) {
    if (first == 0.0 || second == 0.0) return Interval();
    const double rounded = first * second;
    return Interval(RoundDownOutward(rounded), RoundUpOutward(rounded));
  }
  static Interval Quotient(double numerator, double denominator) {
    if (numerator == 0.0) return Interval();
    const double rounded = numerator / denominator;
    return Interval(RoundDownOutward(rounded), RoundUpOutward(rounded));
  }

  double lower_ = 0.0;
  double upper_ = 0.0;
};

#ifdef MANIFOLD_DEBUG
// A bespoke linalg scalar owes this operator. Under MANIFOLD_DEBUG linalg
// declares `operator<<(std::ostream&, const vec<T,N>&)` for EVERY T
// (`include/manifold/linalg.h:2219-2238`) and its body streams each component;
// gtest SFINAE-probes that operator to print a failed EXPECT_EQ, the probe
// succeeds on the DECLARATION, and the body then hard-errors for any T with no
// `operator<<` - a build failure, not a worse message. Witness: `Interval`
// became a linalg scalar in R3 and `b3_cap_leaf_test` then did not compile at
// `e67f1b84` with `-DMANIFOLD_DEBUG=ON`, with every rework lane gated on the
// default OFF (R8 consolidation audit). Diagnostic only - never a decision,
// never a digest input, and it does not exist in a default build.
inline std::ostream& operator<<(std::ostream& out, const Interval& interval) {
  return out << '[' << interval.lower() << ',' << interval.upper() << ']';
}
#endif

// The envelope delta and every other three-axis interval quantity. linalg
// supplies the vector structure; Interval supplies the per-node outward
// rounding, so an elementwise sum widens at each of its three nodes exactly as
// a hand-rolled per-axis loop did (CAPCORE-IMPL-PLAN.md REVISION 5 item 4
// amendment: "evaluates geometry through the repo's linalg primitives").
using IntervalVector = la::vec<Interval, 3>;

// Exact endpoint selection only; no arithmetic occurs in either hull.
Interval HullIntervals(const Interval& first, const Interval& second);
IntervalVector HullIntervals(const IntervalVector& first,
                             const IntervalVector& second);

// Outward addition of two magnitudes - the one composition rule the C4 charge
// algebra uses. A non-finite result is the caller's fail-closed signal.
inline double AddOutward(double first, double second) {
  if (first == 0.0 && second == 0.0) return 0.0;
  return RoundUpOutward(first + second);
}

// L1 without squares: the elementwise absolute upper, folded with AddOutward
// in axis order. The fold is (((0 + x) + y) + z), which is both what this
// substrate has always computed and what la::fold produces.
double L1Upper(const IntervalVector& delta);

}  // namespace manifold::b3cap
