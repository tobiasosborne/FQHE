#!/usr/bin/env bash
# Job C3: charge gap + gs, 4/7 (reverse flux). Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_reverse_gap.csv gap 4 1 -1 16,24,32,40,48,56 400000:300
