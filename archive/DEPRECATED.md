# DEPRECATED — do not build on this

Everything in this folder is the first attempt at the project (March 2026), archived
unmodified on 2026-12-07. It is kept for reference only.

- Nothing here is authoritative: not the code, not the numbers, not the instructions.
- `CLAUDE_fqhe.md`, `FQHE_PRD.md` and `HANDOFF.md` are the old agent instructions and plans.
  They do not apply to the rebuilt project.
- Paths inside these files (e.g. `scripts/04_make_plot.jl`) are relative to this folder now.

See `../LEARNINGS.md` for why it was archived and what is known to be wrong.

## Possibly worth re-deriving (reported as validated in the old docs, never re-checked)

- Sphere ED for ν=1/3 (pseudopotentials, Clebsch–Gordan, sparse Hamiltonian, Lanczos), said to
  reproduce Fano et al. 1986 at N=6.
- Cylinder Hamiltonian by Haldane-pseudopotential decomposition, which avoids the q_y=0 Coulomb
  divergence; MPO said to match sparse ED to machine precision.
- The pitfalls list in `HANDOFF.md` and the literature notes in `docs/` and `sources/citation_graph.md`.
