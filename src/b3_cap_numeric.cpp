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

// The three out-of-line bodies of the outward-interval core in b3_cap.h. See
// that header for what this file is and why it survives with no consumer.

#include "b3_cap.h"

namespace manifold::b3cap {
namespace {

// Named operations rather than lambdas: linalg's apply/fold take the callable
// by value and each of these has one definition to point a reader at.
struct HullOperation {
  Interval operator()(const Interval& first, const Interval& second) const {
    return HullIntervals(first, second);
  }
};

struct AbsoluteUpperOperation {
  double operator()(const Interval& interval) const {
    return interval.absoluteUpper();
  }
};

struct AddOutwardOperation {
  double operator()(double first, double second) const {
    return AddOutward(first, second);
  }
};

}  // namespace

Interval HullIntervals(const Interval& first, const Interval& second) {
  return Interval::Endpoints(
      first.lower() < second.lower() ? first.lower() : second.lower(),
      first.upper() > second.upper() ? first.upper() : second.upper());
}

IntervalVector HullIntervals(const IntervalVector& first,
                             const IntervalVector& second) {
  return la::apply(HullOperation{}, first, second);
}

double L1Upper(const IntervalVector& delta) {
  return la::fold(AddOutwardOperation{}, 0.0,
                  la::apply(AbsoluteUpperOperation{}, delta));
}

}  // namespace manifold::b3cap
