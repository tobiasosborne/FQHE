#!/usr/bin/env bash
# Job B5: charge gap + gs, 5/11. Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_forward_gap.csv gap 5 1 1 25,30,35,40,50,60,70,80 400000:240
