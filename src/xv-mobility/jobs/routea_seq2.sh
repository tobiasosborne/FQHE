#!/usr/bin/env bash
cd /home/tobias/Projects/FQHE
R="timeout 900 bin/light -- julia --project=. src/xv-mobility/run_routea.jl"
$R impurity 0.0 2.0e9 1024 3000 0.005 15
$R impurity 0.0 2.0e9 1024 3000 0.0025 15
$R impurity 12.5 3.0e9 1024 3000 0.0025 15
$R impurity 40.0 5.0e9 1024 3000 0.0025 15
$R impurity 0.0 2.0e9 768 3000 0.0025 15
echo SEQ_DONE
