#!/usr/bin/env bash
# Job B3: charge gap + gs, 3/7. Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_forward_gap.csv gap 3 1 1 12,18,24,30,39,48,60,72,81 400000:240
