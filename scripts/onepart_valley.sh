#!/bin/bash
# One table across the valley: the one-part readouts at 14 jitters and two
# relative precisions, for each operator configuration named.
#
# Usage: onepart_valley.sh <build dir> <out dir> <config>...
#   config is <tag>[,VAR=value...]. Examples:
#     shared,B3_ONEPART_OP=perplane
#     alone,B3_ONEPART_OP=perplane,MANIFOLD_PER_PLANE_ALONE=1
#     current
#   Set VALLEY_JITTERS or VALLEY_PRECISIONS to run a subset.
# Each cell counts six outcomes over the 129 rows. onepart_valley_table.py says
# what they are.
set -u
BUILD="$1"; OUT="$2"; shift 2
JITTERS="${VALLEY_JITTERS:-0 1e-13 1e-12 1e-11 1e-10 1e-9 1e-8 1e-7 3e-7 1e-6 3e-6 1e-5 1e-4 1e-3}"
PRECISIONS="${VALLEY_PRECISIONS:-1e-12 1.1920929e-07}"
RUNNER="${VALLEY_RUNNER:-}"
mkdir -p "$OUT"
for config in "$@"; do
  tag="${config%%,*}"
  for rel in $PRECISIONS; do
    for jit in $JITTERS; do
      file="$OUT/$tag-$rel-$jit.txt"
      [ -s "$file" ] && grep -q "PASSED\|FAILED" "$file" && continue
      (
        unset B3_ONEPART_JITTER B3_ONEPART_OP B3_ONEPART_ONLY B3_ONEPART_SCALE
        export B3_REL_PRECISION="$rel"
        [ "$jit" != "0" ] && export B3_ONEPART_JITTER="$jit"
        IFS=',' read -ra parts <<< "$config"
        for kv in "${parts[@]:1}"; do export "$kv"; done
        $RUNNER timeout 900 "$BUILD/test/b3_onepart_grading_test" \
          --gtest_filter='OnePartGrading.Readout:OnePartInvert.Readout' \
          > "$file" 2>&1
      )
    done
  done
done
columns=()
for config in "$@"; do columns+=("${config%%,*}=$OUT"); done
python3 "$(dirname "$0")/onepart_valley_table.py" "${columns[@]}"
