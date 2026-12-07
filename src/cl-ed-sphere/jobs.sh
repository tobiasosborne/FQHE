#!/usr/bin/env bash
# Heavy production groups for cl-ed-sphere (launched through bin/heavy, see nodes/cl-ed-sphere.md).
# usage: src/cl-ed-sphere/jobs.sh <group>     (submitted on 4 threads so jobs can share the machine; N = 12 groups take > 1 h)
set -uo pipefail
cd "$(dirname "$0")/../.."
P="julia --project=. src/cl-ed-sphere/production.jl"
M=20000000
case "$1" in
  lll1)  $P nu1_3 11 11 $M; $P nu2_5 13 13 $M; $P nu3_7 13 14 $M ;;
  lll1b) $P nu2_3 19 21 $M; $P nu1_5 8 8 $M; $P nu2_7 9 10 $M ;;
  lll2)  $P nu1_3 12 12 $M gs ;;
  lll2q) $P nu1_3 12 12 $M quasi ;;
  lll3)  $P nu2_5 14 14 $M; $P nu3_7 15 15 $M ;;
  lll3b) $P nu2_3 22 22 $M; $P nu1_5 9 9 $M ;;
  fh1)   $P nu1_3_fh 11 11 $M; $P nu1_3_ll1 11 11 $M; $P nu2_5_fh 13 13 $M; $P nu3_7_fh 13 14 $M ;;
  fh1b)  $P nu2_3_fh 19 21 $M; $P nu1_5_fh 8 8 $M; $P nu2_7_fh 9 10 $M ;;
  fh2)   $P nu1_3_fh 12 12 $M gs ;;
  ll2)   $P nu1_3_ll1 12 12 $M gs ;;
  *) echo "unknown group $1"; exit 2 ;;
esac
