#!/usr/bin/env bash
# Job C1: charge gap + gs, 2/3 (reverse flux). Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_reverse_gap.csv gap 2 1 -1 10,16,24,32,40,50,60 400000:300
