#!/usr/bin/env bash
# Job C2: charge gap + gs, 3/5 (reverse flux). Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_reverse_gap.csv gap 3 1 -1 12,18,24,30,39,48,60 400000:300
