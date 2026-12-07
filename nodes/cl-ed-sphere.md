# cl-ed-sphere — exact diagonalisation on the Haldane sphere

Status: **draft** (work in progress; sections below are filled as checks complete).

## Statement

A Julia ED code on the Haldane sphere (`src/cl-ed-sphere/`) for N electrons in a single Landau
level (n = 0 or 1) at monopole 2Q, with:
- flux from the shift table for any fraction used (one function, `shift.jl`);
- pair pseudopotentials for Coulomb and Coulomb × finite-thickness form factor (Fang–Howard,
  square well), any LL n, plus planar pseudopotentials of any V(q);
- spin-polarised by default; spinful option (S_z sectors, Zeeman, ⟨S²⟩) for small systems;
  three-body hook (Σ_L V3_L P_L);
- L_z sectors, total L of each eigenstate (⟨L²⟩ and the L_z counting trick);
- ground-state energies (background included), neutral gaps, charge gaps (Morf et al. 2002 recipe),
  L-resolved low-lying spectra.

(Sections: What was built · Shift · Pseudopotentials · How it was checked · Results ·
Unresolved / failed · Proposed dictionary entries · References fetched — being written.)
