#!/usr/bin/env bash
# th-spanning campaign: a sequence of light runs (2 threads each, ≤ 4 GB), executed one after another.
# Each call is resumable (levels already on disk are reused). Logs: scratch/th-spanning/<tag>.log
set -u
cd "$(dirname "$0")/../.."
r() { tag=$1; shift; echo "$(date -Is) start $tag $*"; bin/light -- julia --project=. src/th-spanning/scan.jl "$tag" "$@" >> scratch/th-spanning/$tag.log 2>&1; echo "$(date -Is) end $tag rc=$?"; }
#   tag      L    gap   hinv list          seeds  T  margin nbisect
r L64       64   0.05  0.5,1,2,4          5:16   0  3 10
r L32       32   0.05  0.5,1,2,4,8        1:16   0  3 10
r L128     128   0.05  0.5,1,2            1:16   0  3 10
r L64g02    64   0.02  0.5,1,2,4          1:8    0  3 10
r L64       64   0.05  0.5,1,2,4,8        1:4    0  3 10
r L32       32   0.05  0.5,1,2,4,8,16     1:4    0  3 10
r L64T03    64   0.05  0.5,1,2,4          1:4    0.3 3 10
