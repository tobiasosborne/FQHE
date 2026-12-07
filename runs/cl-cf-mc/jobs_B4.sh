#!/usr/bin/env bash
# Job B4: charge gap + gs, 4/9. Coulomb, zero thickness.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/p1_forward_gap.csv gap 4 1 1 16,24,32,40,48,56,64,72,80 400000:240
