# Node `sp-solver`: Alternating Amplitude–Phase Fixed-Phase Diffusion Monte Carlo (`AP-FPDMC`) on the Haldane Sphere

**Status:** `draft` (in progress)
**Owner paths:** `nodes/sp-solver.md`, `src/sp-solver/`, `test/sp-solver/`, `runs/sp-solver/`, `scratch/sp-solver/`
**Units and conventions:** `dictionary.tex` v1 — energies in $E_C = e^2/(4\pi\varepsilon\varepsilon_0 \ell_B)$, lengths in $\ell_B = \sqrt{\hbar/(eB)}$, LL-mixing parameter $\kappa = E_C/(\hbar\omega_c)$, Haldane sphere radius $R = \sqrt{Q}\,\ell_B$ with flux $\Nphi = 2Q \in \mathbb{Z}$, shifts $\mathcal{S} = m$ (Laughlin $\nu=1/m$), $\mathcal{S} = p+2$ (polarized Jain $\nu = p/(2p+1)$), $\mathcal{S} = 3$ (spin-singlet Jain $\nu=2/5$, Halperin $(3,3,2)$), $\mathcal{S} = 2-p$ (reverse-flux $\nu = p/(2p-1)$).

---

## Statement

This node designs, implements, and benchmarks **Alternating Amplitude–Phase Fixed-Phase Diffusion Monte Carlo (`AP-FPDMC`)** on the Haldane sphere $S^2$ — a sign-problem-free, strictly variational, continuous-space quantum Monte Carlo solver working in the **full infinite-Landau-level Hilbert space** ($\Nphi = 2Q$, all $n = 0, 1, 2, \dots, \infty$) with arbitrary finite-thickness pair interaction $V_{\mathrm{eff}}(r)$, non-perturbative Landau-level mixing ($\kappa \in [0, \infty)$), and explicit spin sectors.

*(Skeleton drafted early per `nodes/WORKER.md`; full derivations, hypotheses `SPS1`–`SPS8`, measured accuracy vs exact 2-body ODE and multi-LL sphere ED, scaling to $N=50$ electrons, thermodynamic energies/charge gaps/neutral gaps, spin transitions, 2nd-LL investigation, and frank limitations will be populated as runs complete.)*

## Named Hypotheses (`SPS`)

- **SPS1 (Fixed-phase / vortex-topology restriction):** To be completed with measured error vs exact multi-LL ED.
- **SPS2 (Finite chiral-phase and backflow basis):** To be completed.
- **SPS3 (Discrete time-step error $\tau \to 0$):** To be completed.
- **SPS4 (Finite walker population / branching bias $N_w \to \infty$):** To be completed.
- **SPS5 (Jain–Kamilla LLL projection of guiding state $\Psi_0$):** To be completed.
- **SPS6 (Chord vs arc / planar finite-thickness reduction on $S^2$):** To be completed.
- **SPS7 (Finite-size extrapolation $N \to \infty$ and defect-separation assumptions):** To be completed (linking to `th-gaps` hypotheses G1–G3).
- **SPS8 (Second Landau level core-occupancy constraint for $\nu = 5/2$):** To be completed.

## What was built

*(To be populated with exact module paths in `src/sp-solver/` and `test/sp-solver/`.)*

## How it was checked

*(To be populated with exact analytic, 2-body ODE, Laughlin $V_1$ zero-mode, multi-LL sphere ED, and literature checks.)*

## Results

*(To be populated with tables and file links in `runs/sp-solver/`.)*

## Unresolved / failed

*(To be populated plainly.)*

## Proposed dictionary entries

*(To be populated if any new symbols are introduced.)*

## References fetched

- `refs/melik-alaverdian-1997-fpdmc-cond-mat-9707251/`: V. Melik-Alaverdian, N. E. Bonesteel, and G. Ortiz, *Quantum Hall Fluids on the Haldane Sphere: A Diffusion Monte Carlo Study*, Phys. Rev. Lett. **79**, 5286 (1997), `arXiv:cond-mat/9707251` (PDF + LaTeX source `hs.tex`).
- `refs/zhang-2016-llmixing-fpdmc-1606.03485/`: Y. Zhang, A. Wójs, and J. K. Jain, *Landau-Level Mixing and Particle-Hole Symmetry Breaking for Spin Transitions in the Fractional Quantum Hall Effect*, Phys. Rev. Lett. **117**, 116803 (2016), `arXiv:1606.03485` (PDF + source).
- `refs/zhao-2018-crystallization-fpdmc-1801.06695/`: J. Zhao, Y. Zhang, and J. K. Jain, *Crystallization in the Fractional Quantum Hall Regime Induced by Landau-Level Mixing*, Phys. Rev. Lett. **121**, 116802 (2018), `arXiv:1801.06695` (PDF).
- `refs/gattu-2025-cf-flow-2512.00527/`: M. Gattu, *Dressing composite fermions with artificial intelligence*, `arXiv:2512.00527` (2025) (PDF).
