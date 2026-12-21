#!/bin/bash
# Runs the offline test N times, keeping every run's output and event log, and
# the net log only for runs that fail.
n=$1
out=$2
mkdir -p "$out"
fails=0
for i in $(seq 1 "$n"); do
  dir="$out/run-$i"
  mkdir -p "$dir"
  start=$(date +%s)
  if PROBE_DIR="$dir" node ./offline-test.mjs > "$dir/out.txt" 2>&1; then
    result=PASS
    rm -f "$dir/netlog.json"
  else
    result=FAIL
    fails=$((fails + 1))
  fi
  echo "run $i $result $(( $(date +%s) - start ))s $(grep -m1 -E '^Error|TimeoutError' "$dir/out.txt")" | tee -a "$out/summary.txt"
done
echo "failures: $fails of $n" | tee -a "$out/summary.txt"
