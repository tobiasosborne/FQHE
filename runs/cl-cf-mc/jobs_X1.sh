#!/usr/bin/env bash
# Job X1: high-statistics raw antipodal CF-exciton gap at nu=2/5, N=14 (2Q=31), to examine the
# CF044-CF045 discrepancy (Jain-Kamilla 1997 Table II). Coulomb, zero thickness. ~50 min.
set -e; cd "$(dirname "$0")/../.."
julia --project=. src/cl-cf-mc/production.jl runs/cl-cf-mc/discrepancy_cf044.csv gap 2 1 1 14 100000000:2700
