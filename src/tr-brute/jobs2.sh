#!/usr/bin/env bash
# Second batch of tr-brute heavy jobs (N = 8, Sheng et al.'s largest size). Run through bin/heavy.
set -euo pipefail
cd "$(dirname "$0")/../.."
R=src/tr-brute/run_scan.jl
J="julia --project=."
case "$1" in
  n8a) $J $R N=8 Nphi=24 Ws=0.06 seeds=1:10 M=4 groups=1 out=runs/tr-brute/wscan_N8_Nphi24.csv ;;
  n8b) $J $R N=8 Nphi=24 Ws=0.18 seeds=1:10 M=4 groups=1 out=runs/tr-brute/wscan_N8_Nphi24.csv ;;
  *) echo "unknown job $1"; exit 2 ;;
esac
