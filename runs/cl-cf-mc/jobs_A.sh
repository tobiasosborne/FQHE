#!/usr/bin/env bash
# Job A: Laughlin ground states (fast path), p = 1, 2, 3 (1/3, 1/5, 1/7), Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
O=runs/cl-cf-mc/laughlin_gs.csv
for p in 1 2 3; do
  julia --project=. src/cl-cf-mc/production.jl $O laughlin 1 $p 1 10,20,30,40,50,60,80,100,140,200 100000
done
