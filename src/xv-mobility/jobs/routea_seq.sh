#!/usr/bin/env bash
# sequential light runs for route (a); each < ~10 min
cd /home/tobias/Projects/FQHE
R="timeout 900 bin/light -- julia --project=. src/xv-mobility/run_routea.jl"
$R impurity 0.0 2.0e9 1536 3000 0.02
$R impurity 12.5 3.0e9 1536 3000 0.02
$R impurity 40.0 5.0e9 1536 3000 0.02
$R impurity 0.0 2.0e9 1024 3000 0.02
$R impurity 0.0 2.0e9 1536 3000 0.01
$R remote stated 0.5
$R remote stated 1.5
$R converge 1024 16000 0.05
$R converge 1536 24000 0.1
$R remote stated 0.25
$R remote stated 1.0
$R remote 150 0.5
$R remote 150 1.5
echo SEQ_DONE
