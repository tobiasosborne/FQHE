# cl-cf-mc — Composite-fermion wavefunctions with Monte Carlo on the sphere

Status: **draft** (work in progress; nothing here is established until reviewed and accepted).

## Statement

Variational Monte Carlo (Metropolis) of LLL-projected Jain composite-fermion (CF) wavefunctions on the
Haldane sphere, for ν = n/(2pn±1), at sizes beyond exact diagonalisation:

- ground-state Coulomb energy per particle (chord distance, with neutralising background), raw and
  density-rescaled, and extrapolated to N→∞;
- CF-exciton energies vs L and the charge gap from the largest-L exciton (qp and qh at opposite
  poles) with the point-charge correction, extrapolated to N→∞;
- optionally with a finite-thickness effective interaction.

Conventions are the dictionary's (sphere, shift, E_C, ℓ_B). Flux: 2Q = 2q + 2p(N−1), with
2|q| = N/n − n, sign of q = sign of the effective field, which reproduces the dictionary shifts
S = n+2p (forward) and S = 2p−n (reverse).

## What was built

(being written — see below)

## How it was checked

(pending)

## Results

(pending)

## Unresolved / failed

(pending)

## Proposed dictionary entries

(pending)

## References fetched

- `refs/kamilla-1997-beyond-few-cond-mat-9607147` — Kamilla & Jain, "Study of composite fermions: beyond few particle systems" (arXiv cond-mat/9607147).
- `refs/kamilla-1996-collective-cond-mat-9511136` — Kamilla, Wu & Jain, CF theory of collective excitations (arXiv cond-mat/9511136).
- `refs/kamilla-1996-excitons-cond-mat-9604023` — Kamilla, Wu & Jain, Excitons of composite fermions (arXiv cond-mat/9604023).
- `refs/balram-2016-ph-symmetry-1604.03911` — Balram & Jain, nature of CFs and PH symmetry (arXiv 1604.03911).
- `refs/davenport-2012-negative-field-1203.0004` — Davenport & Simon, spinful CFs in a negative effective field (arXiv 1203.0004); source of the reverse-flux projection formula used here.
- Used, fetched by another node: `refs/jain-1997-lll-cond-mat-9704031` (Jain & Kamilla, IJMPB 11, 2621 (1997), arXiv cond-mat/9704031) — JK projection formula and Tables I–III.
