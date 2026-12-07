#!/usr/bin/env bash
# Materialise a read-only snapshot of dis-screening's code at a fixed commit (default d9849c0, its
# round-1 draft) under scratch/th-spanning/dis-screening@<commit>/. th-spanning's runs include this
# snapshot so that they do not change while dis-screening is being revised in the working tree.
set -euo pipefail
c="${1:-d9849c0}"
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
dst="$root/scratch/th-spanning/dis-screening@$c"
mkdir -p "$dst"
for f in $(git -C "$root" ls-tree --name-only "$c" src/dis-screening/); do
  git -C "$root" show "$c:$f" > "$dst/$(basename "$f")"
done
chmod a-w "$dst"/*.jl
echo "$dst"
