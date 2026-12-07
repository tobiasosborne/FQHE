#!/usr/bin/env bash
# Job D1: charge gap + gs, 2/9 (p=2 forward). Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p2_gap.csv gap 2 2 1 10,16,24,32,40,50,60 400000:240
