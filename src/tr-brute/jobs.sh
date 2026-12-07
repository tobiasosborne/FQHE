#!/usr/bin/env bash
# Heavy-job definitions for tr-brute (each run through bin/heavy; see nodes/tr-brute.md).
set -euo pipefail
cd "$(dirname "$0")/../.."
R=src/tr-brute/run_scan.jl
J="julia --project=."
WS=0.03,0.06,0.09,0.12,0.15,0.18,0.21,0.24,0.30
case "$1" in
  wscan45)
    $J $R N=4 Nphi=12 Ws=$WS seeds=1:100 M=6 groups=2 out=runs/tr-brute/wscan_N4_Nphi12.csv
    $J $R N=5 Nphi=15 Ws=$WS seeds=1:60 M=6 groups=2 out=runs/tr-brute/wscan_N5_Nphi15.csv ;;
  wscan6)
    $J $R N=6 Nphi=18 Ws=$WS seeds=1:30 M=6 groups=2 out=runs/tr-brute/wscan_N6_Nphi18.csv ;;
  groups)
    $J $R N=4 Nphi=12 Ws=0.06 seeds=1:300 M=8 groups=5 out=runs/tr-brute/groups_N4_W0.06.csv
    $J $R N=5 Nphi=15 Ws=0.06 seeds=1:150 M=8 groups=5 out=runs/tr-brute/groups_N5_W0.06.csv ;;
  groups6)
    $J $R N=6 Nphi=18 Ws=0.06 seeds=1:40 M=8 groups=5 out=runs/tr-brute/groups_N6_W0.06.csv ;;
  offfill5)
    for P in 13 14 16 17; do
      $J $R N=5 Nphi=$P Ws=0.03,0.06,0.12,0.18 seeds=1:40 M=8 groups=2 out=runs/tr-brute/offfill_N5_Nphi$P.csv
    done ;;
  offfill6)
    for P in 17 19; do
      $J $R N=6 Nphi=$P Ws=0.03,0.06,0.12,0.18 seeds=1:20 M=8 groups=2 out=runs/tr-brute/offfill_N6_Nphi$P.csv
    done ;;
  n7)
    $J $R N=7 Nphi=21 Ws=0.06,0.12,0.18,0.24 seeds=1:10 M=6 groups=2 out=runs/tr-brute/wscan_N7_Nphi21.csv ;;
  donor)
    for NN in "5 15" "6 18"; do set -- $NN
      $J $R N=$1 Nphi=$2 Ws=0.5,1.0,2.0 seeds=1:20 M=6 groups=2 spec=runs/tr-brute/donor_spectrum_test-sheet.csv out=runs/tr-brute/donor_test-sheet_N$1_Nphi$2.csv
    done ;;
  *) echo "unknown job $1"; exit 2 ;;
esac
