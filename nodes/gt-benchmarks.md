# gt-benchmarks — benchmark numbers for `ground-truth/`

Status: **draft (work in progress; this skeleton is written first, filled in as the work proceeds)**.
Worker: Sonnet 5.5. Check, never feed: these files are read only by tests and validation.

## Statement

`ground-truth/*.csv` holds numbers from the literature that the project's code must reproduce.
Every row: id, quantity, value, uncertainty (or "none quoted"/"exact"), units, system, method,
source (citation + table/equation/figure + `refs/` folder), notes on convention. Numbers were read
from rendered PDF pages (not only text extraction). Anything not verified is marked
`UNVERIFIED` in the notes column.

## What was built

(see "Results" when finished)

## How it was checked

- Fano–Ortolani–Colombo 1986 Tables I–IV (sphere, ν=1/3): reproduced independently with a
  minimal sphere ED written for this node (`scratch/gt-benchmarks/sphere_ed_check.py`, uses
  sympy Wigner symbols): ground-state energy per particle for N=3,4 and the first excited state
  match to 6 digits; quasihole and quasiparticle energies ε̃± for N=3,4,5 match to 5–6 digits.
  This fixes the convention: energies in E_C with ℓ_B = R/√S, background shift −N²/(2R) in the
  total energy for the ground state and −(N²−1/m²)/(2R) for the quasi-states, R held fixed.

## Results / Unresolved / Proposed dictionary entries / References fetched

(filled in at the end)
