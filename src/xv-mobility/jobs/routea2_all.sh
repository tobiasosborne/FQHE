#!/usr/bin/env bash
cd /home/tobias/Projects/FQHE
E=src/xv-mobility/jobs/routea2_ens.sh
$E ens_A 0.0 2e9 512 3000 0.005 15 1 101 102 103 104 105 106 107 108      # attractive, L = 3 um, as round 1
$E ens_D 0.0 2e9 512 3000 0.005 15 -1 201 202 203 204 205 206 207 208     # repulsive, as A
$E ens_B 0.0 2e9 1024 6000 0.005 15 1 301 302 303 304                     # 4x box area, same density
$E ens_C 0.0 5e8 1024 6000 0.005 30 1 401 402 403 404                     # 4x more dilute, same impurity number as A
echo ALLDONE
