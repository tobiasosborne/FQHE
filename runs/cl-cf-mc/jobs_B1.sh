#!/usr/bin/env bash
# Job B1: charge gap + gs, 1/3 (CF n=1, forward p=1). Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_forward_gap.csv gap 1 1 1 10,16,24,32,40,50,60,80,100 400000:240
