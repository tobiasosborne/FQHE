#!/usr/bin/env bash
# Job D2: charge gap + gs, 3/13 (p=2 forward). Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p2_gap.csv gap 3 2 1 12,18,24,30,39,48,60 400000:240
