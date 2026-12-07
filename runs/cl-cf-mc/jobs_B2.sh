#!/usr/bin/env bash
# Job B2: charge gap + gs, 2/5. Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_forward_gap.csv gap 2 1 1 10,16,24,32,40,50,60,70,80 400000:240
