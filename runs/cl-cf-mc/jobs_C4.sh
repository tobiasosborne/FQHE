#!/usr/bin/env bash
# Job C4: charge gap + gs, 5/9 (reverse flux). Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_reverse_gap.csv gap 5 1 -1 25,30,35,40,50,60 400000:300
