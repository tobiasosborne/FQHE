# sp-transport — Non-Local Screened Multiscale Quantum–Classical Network (NL-SMQCN)

*Status: draft (in progress — skeleton established; equations, citations, prototype code, tests, and measured numbers being populated).*

## Statement

This node proposes and partially prototypes **NL-SMQCN** (Non-Local Screened Multiscale Quantum–Classical Network), a four-scale, zero-fit-parameter computational path from the disordered, interacting 3D-confined GaAs/AlGaAs Hamiltonian of `NORTHSTAR.md` to the macroscopic resistivity tensor $\rho(B, T)$ and four-terminal Hall-bar resistances $R_{xx}(B, T), R_{xy}(B, T)$ across the full magnetic-field range (low-$B$ Drude/SdH, integer plateaus, fractional Jain sequences and particle–hole conjugates, compressible $\nu = 1/2, 1/4$ composite-fermion metals, non-Jain states via direct electron-basis networks, and the transitions between all of them), within one laptop's budget (12 CPU threads, 30 GB RAM, no GPU, hours of wall time).

The core pipeline consists of four linked scales:
- **Scale 0 (Disorder separation, $z$ & $\ell_B$):** Schrödinger–Poisson envelope $\xi(z)$ and form factors $F(q), F_d(q)$; freeze-out-correlated remote donors + 3D background impurities separated into smooth ($V_{\rm smooth}$) and rare sharp ($V_{\rm sharp}$) parts, verified against $B=0$ $\mu$ and $\tau_q$.
- **Scale 1 (Microscopic clean & single-feature many-body inputs, $1\text{–}15\,\ell_B$):** Clean finite-$T$ exchange-correlation free energy $f_{\rm xc}(\nu, T; B)$ with exact integer/fractional cusps $\Delta\mu(\nu_*) = (e/e_*)\Delta_c(\nu_*)$; exact short-range broadening $\Gamma_{\rm sharp}$ from $V_{\rm sharp}$ only; non-local LLL exchange-correlation kernel $K_{\rm xc}(q)$ regularizing negative thermodynamic compressibility; **exact 3D image-charge & pseudopotential gap renormalization $\Delta_s(\nu_*; a)$** for an incompressible strip/saddle of half-width $a$ flanked by metallic compressible lakes; and **single-saddle microscopic scattering matrix** $\mathcal{T}_k(E)$ checked against exact torus diagonalization of an interacting $\nu = 1/3$ quasihole in a smooth Harper saddle potential.
- **Scale 2 (Mesoscopic non-local nonlinear electrostatic screening, $L \sim 2\text{–}10\,\mu\text{m}$):** FFT-accelerated minimization of $\Omega[n(\mathbf{r}); T]$ with non-local $K_{\rm xc}(q)$, quasiparticle coarse-graining $G_{R_{\rm qp}}(q)$, and self-consistent $\Delta_s(\nu_*; a(\mathbf{r}))$, yielding the lake–strip–saddle segmentation and the first-order collapse of narrow incompressible strips below $a_c(\nu_*)$.
- **Scale 3 (Büttiker-dephased chiral saddle network + modular CF composition + compressible random-$B$ coupling, $L \to W_{\rm Hall}$):** A four-terminal planar chiral scattering network extracted from the screened potential saddle points, equipped with unitary Fertig–Halperin/quasihole saddle $S$-matrices and Büttiker voltage/dephasing probes with probability $p_e = 1 - e^{-\ell_e / L_\phi(T)}$, coupled to finite-resistance compressible lakes (random-magnetic-field CF transport near $\nu = 1/(2k)$) and mapped to electron resistivity via exact inhomogeneous Chern–Simons composition $\rho_{\rm eff} = \rho^{\rm CF}_{\rm eff} + 2k(h/e^2)\hat{\epsilon}$ (for Jain windows) or direct multi-phase chiral networks (for non-Jain fractions).

## Named Hypotheses (prefix SPT)

*To be populated with quantitative error estimates, failure regimes, and check procedures (`SPT-1` through `SPT-10`).*

## What was built

- `src/sp-transport/SpTransport.jl` — module entry point
- `src/sp-transport/slot_screening.jl` — exact 3D coplanar hole/slot electrostatic Green's function, finite-size QP self-energy, slot-screened Haldane pseudopotentials, self-consistent strip-collapse equation
- `src/sp-transport/saddle_ed.jl` — exact LLL torus ED for $\nu=1/3$ single quasihole ($N=4,5,6$) in a Harper saddle potential (Haldane $V_1$ and full Coulomb) vs effective $e_*=e/3$ Fertig–Halperin
- `src/sp-transport/screening.jl` — 2D non-local FFT screening solver with negative-compressibility regularization, CSG 1D limit, self-consistent $\Delta_s(a)$, and saddle-point extraction
- `src/sp-transport/network.jl` — 4-terminal Büttiker-dephased chiral saddle network (BD-CSN) across $p \in [0, 1]$, block coarse-graining, exact modular CF composition, and Arrhenius/trace drivers
- `test/sp-transport/runtests.jl` — fast exact-physics verification suite
- `runs/sp-transport/` — benchmark and prototype numeric outputs with provenance headers

## How it was checked

*Pending execution.*

## Results

*Pending execution.*

## Unresolved / failed

*Pending execution.*

## Proposed dictionary entries

*Pending finalization.*

## References fetched

*Pending finalization.*
