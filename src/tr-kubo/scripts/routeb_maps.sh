#!/bin/bash
# Route B on the dis-screening synthetic demo maps (nu = 0.325, 0.500, 0.675): a = 8 nm, M = 512, R = 1, m_CF = 1.0 m_e (modelled)
cd "$(dirname "$0")/../../.."
for nu in 0.325 0.500 0.675; do julia --project=. src/tr-kubo/scripts/routeb_map.jl runs/dis-screening/demo-synthetic/nu$nu 8 512 1 1.0; done
