#!/usr/bin/env bash
# int-first-trace sensitivity screening scans (0.05 T steps): n_bg x {0.5, 1.25, 2} and cl-gaps +/- step tables.
set -e
cd "$(dirname "$0")/../.."
T=${JULIA_NUM_THREADS:-6}
for f in 0.50 1.25 2.00; do
  julia --project=. -t $T src/int-first-trace/run_screening.jl bg${f}_steps $f steps 2.00 8.00 0.05
done
for v in steps_plus steps_minus; do
  julia --project=. -t $T src/int-first-trace/run_screening.jl bg1.00_${v} 1.00 $v 2.00 8.00 0.05
done
