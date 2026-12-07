#!/usr/bin/env bash
# round-2 route (b): z tables and scans for the four variants, both samples (att before rep: rep reads att's remote ratios)
set -e
cd /home/tobias/Projects/FQHE
for s in csathy-711 chung-2021-n1.0; do
  for v in tf_att rpa_att tf_rep rpa_rep; do
    echo "=== $s $v"; julia --project=. src/xv-mobility/run_routeb.jl $s $v all
  done
done
echo ALLDONE
