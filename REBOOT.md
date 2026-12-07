# REBOOT — read this first

**Status (2026-12-07):** this repo is being rebuilt from zero. The first attempt
(March 2026) is deprecated and lives, unmodified, in `archive/`. The repo root is
otherwise empty on purpose: no code, no `CLAUDE.md`, no plan.

## The goal (unchanged)

Compute the iconic fractional quantum Hall plot — Hall resistance R_xy and
longitudinal resistance R_xx versus magnetic field B for a GaAs 2D electron gas —
from the Coulomb interaction and fundamental constants, with a modular pipeline
that can serve as a test harness for quantum many-body methods.

## What the next session should do

1. Write a new `CLAUDE.md` from scratch, with the user. Do not copy or adapt
   `archive/CLAUDE_fqhe.md`; its constraints are not carried over unless the user
   restates them.
2. Agree the scope with the user before writing code (see open decisions below).
3. Rebuild. Treat `archive/` as a source of hints to re-derive and re-verify,
   never as code or numbers to copy.

## Why the first attempt was archived

Found by reading the code on 2026-12-07 (nothing was re-run):

- **Wrong sphere shift for non-Laughlin states.** `archive/src/sphere.jl` uses
  shift = denominator for every odd-denominator fraction. That holds for Laughlin
  1/q only; Jain p/(2p+1) needs shift p+2 (2/5 needs 4, not 5). The Jain-sequence
  ED ran at the wrong flux, which is the likely cause of the negative
  extrapolations and exact duplicate gaps in `archive/data/ed_gaps.csv`.
- **Neutral gaps compared with a charge-gap reference.** The headline "86%" and
  "82% of 0.1036" figures compare fixed-particle-number excitation gaps with the
  published quasiparticle–quasihole (transport) gap. The DMRG number is also from
  an open finite cylinder.
- **The plot was not ab initio.** Gaps were hard-coded in
  `archive/scripts/04_make_plot.jl`: only 1/3 was computed, the Jain sequence was
  an empirical 0.56^(p−1) scaling, and several values were taken from papers.
- **Transport was a hand-tuned parameterisation**, and the output showed it (a
  non-monotonic R_xy bump between ν=2 and ν=1, R_xx peaks unlike experiment).
- **Almost no tests**: one materials test; five other test files were never written.

## What may be worth re-deriving

Reported as validated in the old docs, not re-checked:

- Sphere ED for ν=1/3 (pseudopotentials, Clebsch–Gordan, sparse Hamiltonian,
  Lanczos), said to reproduce Fano et al. 1986 at N=6.
- Cylinder Hamiltonian by Haldane pseudopotential decomposition, which avoids the
  q_y=0 Coulomb divergence; MPO said to match sparse ED to machine precision.
- The pitfalls list in `archive/HANDOFF.md` and the literature notes in
  `archive/docs/` and `archive/sources/citation_graph.md`.

## Open decisions for the user

- **What "first principles" means for transport.** Plateau positions and gaps
  follow from Coulomb plus constants; plateau widths and R_xx peak shapes are set
  by disorder, so they need an explicit disorder/transport model or an honest
  statement that they are modelled.
- **Which gap is the target** (charge/transport gap vs neutral gap) and which
  geometry and method produce it.
- **Language and tooling.** The old attempt was Julia-only with ITensors; nothing
  is decided for the rebuild.
- **Experimental comparison data.** The old overlay was a GaAs hole-gas sample
  with B rescaled; a proper electron-gas dataset is still missing.
