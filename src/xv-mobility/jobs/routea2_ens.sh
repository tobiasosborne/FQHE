#!/usr/bin/env bash
# round-2 route (a) ensembles: XV_PAR (default 2) parallel julia processes x 2 threads.  args: tag z ni N L dt tmax Z seeds...
cd /home/tobias/Projects/FQHE
tag=$1; z=$2; ni=$3; N=$4; L=$5; dt=$6; tmax=$7; Z=$8; shift 8
run() { julia --project=. -t 2 src/xv-mobility/run_routea2.jl $tag $z $ni $N $L $dt $tmax $1 0.3,1.0,1.7,2.4 $Z; }
export -f run 2>/dev/null
pids=(); i=0
for s in "$@"; do
  run $s & pids+=($!); i=$((i+1))
  if (( i % ${XV_PAR:-2} == 0 )); then wait; fi
done
wait
echo "ENSDONE $tag"
