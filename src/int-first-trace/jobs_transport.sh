#!/usr/bin/env bash
# int-first-trace transport stage. $1 = central | checks | sens
set -e
cd "$(dirname "$0")/../.."
P=${JULIA_NUM_THREADS:-6}
PY=.venv/bin/python
R=src/int-first-trace/run_transport.py
case "$1" in
  central) $PY $R bg1.00_steps 1.00 --procs $P ;;
  checks)
    $PY $R bg1.00_steps 1.00 --procs $P --every 5 --interp pixel --tag pixel
    $PY $R bg1.00_steps 1.00 --procs $P --every 5 --eps 1e-3 --tag eps1e-3
    $PY $R bg1.00_steps 1.00 --procs $P --every 5 --rmult 1000 --tag rc1000
    $PY $R bg1.00_steps 1.00 --procs $P --every 5 --mesh 512 --tag mesh512 ;;
  sens)   # waits for each screening case (ift-screen-sens) to finish
    for c in bg0.50_steps:0.50 bg1.25_steps:1.25 bg2.00_steps:2.00 bg1.00_steps_plus:1.00 bg1.00_steps_minus:1.00; do
      n=${c%%:*}; f=${c##*:}
      until [ -s runs/int-first-trace/screening/$n/stats.csv ]; do sleep 20; done
      $PY $R $n $f --procs $P
    done ;;
esac
