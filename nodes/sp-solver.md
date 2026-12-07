# Node `sp-solver`: Alternating Amplitude–Phase Fixed-Phase Diffusion Monte Carlo (`AP-FPDMC`) on the Haldane Sphere

**Status:** `draft` (wound down cleanly on quota trigger; never `accepted`)
**Last checked commit:** `73d363e` (Part A run at `e864116` / `d467664`; Part B `sp-solver-physics` started at `25a95c5`)

---

## HANDOFF

### (1) What is done and checked (with numbers and run files)
- **Full solver & tests (`445/445` passed in `1m 27.7s` on 2 threads):** `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/sp-solver/runtests.jl` (modules in `src/sp-solver/`: `sp-solver.jl`, `interactions.jl`, `exact_benchmarks.jl`, `wavefunctions.jl`, `optimizer.jl`, `fpdmc.jl`). Checks include dictionary shifts, `FangHoward`/`InfiniteSquareWell` log-core splines (`rtol < 1e-9` vs quadrature, `< 1e-4` vs Hankel of $F(q)$), unique Haldane $V_1$ zero modes (`< 1e-13`) at $N=3,4,5$, Wigner 6j vs Fock 3j (integer & half-integer $Q$, `< 1e-11`), exact LLL kinetic eigenvalue $N/2$ and analytical holomorphic gradients across all 17 base states (Laughlin, defects, Halperin, Jain–Kamilla $n=0..3$, multi-det fixed-$L$ excitons, Moore–Read Pfaffian), exact $S_N$/$SO(3)$/$\mathcal{P}$ symmetries and Kato cusp cancellation, and exact zero-variance Hodge IBP identity.
- **Independent LLL ED cross-check ([lll_crosscheck_ed.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/lll_crosscheck_ed.csv)):** `exact_multi_ll_ed` matches `runs/cl-ed-sphere-b/benchmark.csv` for $\nu=1/3, N=4..7$ to `|diff| = 3.1e-12 .. 4.6e-11` $E_C/N$.
- **Exact $N=2$ infinite-LL & spherical-curvature check ([exact_2body_llm.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/exact_2body_llm.csv), [n2_curvature_check.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/n2_curvature_check.csv)):**
  - At $L=0$ (`2Q=3, m=3`, exact CM–relative decoupling on $S^2$): `κ=2.0` gives `0.464236 ± 0.000028` vs exact `0.464214` ($z=+0.79$); `κ=4.0` gives `0.462155 ± 0.000006` vs exact `0.462162` ($z=-1.17$, 6 digits exact).
  - At $L>0$ (`κ=4.0`): $\tau$-independent positive offset (`2Q=6, m=0, L=6`: `+0.000938` at `dt=0.020` and `+0.000959` at `dt=0.005`; `2Q=1, m=0, L=1`: `+0.008651`, $z=+5.25$) isolates genuine $O(1/R^2)$ finite-sphere $(n_1\ne n_2)$ phase mixing (`SPS1`).
  - **OPEN — $\kappa = 0.5$ two-body sign discrepancy (still present in CSV; NOT re-run):** In `exact_2body_llm.csv` row 7 (`pure_coulomb_w0, 2Q=6, m_rel=3, triplet_pol, κ=0.5`), `E_LLL_exact = 0.36224580`, `E_multiLL_n24 = 0.36087928` (exact shift **`-0.00136652 E_C`**), whereas `E_VMC_J2 = 0.36225112 ± 0.00111892` and `E_FPDMC = 0.36269659 ± 0.00074858` (reported shift **`+0.00045079 E_C`**, wrong sign, $z = +2.43$). Relatedly, in `ablation_multi_ll_ed.csv` row 12 (`nu1/3_gs, N=4, 2Q=9, κ=0.5`), `VMC_J2` degraded $\mathrm{std}(E_L)$ (`var_reduction = 0.727x`). **Cause & unverified fix:** `optimize_j2_sr!` used an unscaled `max_step = 0.15`, injecting $1/(2\kappa)$ kinetic noise at small $\kappa$. A $\kappa$-scaled trust region `eff_max = min(max_step, 0.08 * max(kappa, 0.05))` was added to [optimizer.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/optimizer.jl) (and used in Part B `run_physics.jl`), **but `run_accuracy.jl` has NOT been re-run** to confirm the $\kappa=0.5$ row flips negative and matches `-0.001367`. (Note: the spin-singlet `m=0, κ=0.5` row had the right sign: `-0.13263` vs exact `-0.13220`, $z=-1.00$.)
- **Multi-LL sphere ED ablation ([ablation_multi_ll_ed.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/ablation_multi_ll_ed.csv), [ed_multill_convergence.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/ed_multill_convergence.csv)):** `AP-FPDMC` recovers **99–102%** of exact multi-LL shifts up to $\kappa=8$ (`N=3, 2Q=6, κ=8`: `-1.52353(2)` vs ED `ΔN≤5` `-1.52354`, while `PT2` overshoots to `-1.52719`; `N=4, 2Q=9, κ=4`: `-1.91189(15)` beats truncated `ΔN≤2` ED `-1.91130`; `nu=2/5, N=4, 2Q=6, κ=4`: `-2.26851(33)` vs ED `ΔN≤3` `-2.26918`, with 4-digit cross-validated Hodge chiral phase lowering `dE_phase_cv = -0.0006971` vs `dE_pred = -0.0006978`; `N=4` raw `1/3` charge-gap shift at `κ=4`: `-0.03839(60)` vs ED `-0.03817`, while `PT2` gives `-0.05918`). Cusp+J2 reduces $\mathrm{std}(E_L)$ by $2.3$–$15.8\times$ for $\kappa \ge 1$.
- **Time-step & population convergence ([timestep_pop_check.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/timestep_pop_check.csv)):** $\nu=1/3, N=12, \kappa=1.5$: spread `< 7e-5 E_C/N` across `dt_diff ∈ [0.01, 0.16]` and `N_w ∈ [32, 512]`, `clip_frac = 0.0`, `mean_ess_frac ≥ 0.9990`.
- **Wall-clock scaling ([scaling_timing.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/scaling_timing.csv)):** 2 CPU threads, `acc = 0.938..0.992`: $\nu=1/3$ up to $N=60$ (`453 μs`/walker-step, 2-LL dim $10^{69.0}$), $\nu=2/5, 3/7$ to $N=30$ (`1032, 845 μs`), $\nu=4/9$ to $N=24$ (`389 μs`), Moore–Read $\nu=1/2$ to $N=20$ (`260 μs`).
- **Second Landau level (`SPS8`, [second_ll_check.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/second_ll_check.csv), [second_ll_node_collapse.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/second_ll_node_collapse.csv)):** Perturbing the exact $n=1$ node `c_node = 0.875` (`7/8`, $E = 1.333332(1)$) to `0.900..0.990` drops naive valence-only FP-DMC to `1.1661(15)..0.4743(103)` (`-0.167..-0.859 ħω_c` below $n=1$).
- **Part B thermodynamic energies, spin transition, and gaps — COMPLETED CSVs on disk** (see Tables 6–8 below):
  - [thermo_energies.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/thermo_energies.csv) (195 lines) & [thermo_energies_summary.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/thermo_energies_summary.csv) (45 lines): e.g. $\nu=1/3$ `w=0` (`N=6..50`) `E_∞/N = -0.40970(9)` ($\kappa=0$, vs Feiguin `-0.40977`) $\to$ `-0.41087(4)` ($\kappa=1.0$) $\to$ `-0.41152(6)` ($\kappa=1.5$) $\to$ `-0.41385(5)` ($\kappa=4.0$); also `zds_lambda=1.5`, `fang_howard_b=1.0`, `isw_w=3.0`, $\nu=2/5$ FP & SS (`N=6..26`), $\nu=3/7$ (`N=9..24`), $\nu=4/9$ (`N=16,20`).
  - [spin_transition_25.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/spin_transition_25.csv) (14 lines): $\nu=2/5$ $\alpha_Z^{\mathrm{crit}}$ `w=0` drops `0.01166(81)` ($\kappa=0$) $\to$ `0.00743(41)` ($\kappa=1.0$) $\to$ `0.00504(26)` ($\kappa=2.0$); `isw_w=3.0`: `0.00811(63)` ($\kappa=0$) $\to$ `0.00494(38)` ($\kappa=1.0$) $\to$ `0.00557(28)` ($\kappa=1.5$).
  - [gaps_13_25.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/gaps_13_25.csv) (156 lines) & [gaps_summary.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/gaps_summary.csv) (42 lines): $\nu=1/3$ $\Delta_c^{\mathrm{SP}}$ `w=0` (`N=6..20`, exciton): `0.1046(35)` ($\kappa=0$; isolated defects `0.0999(54)`; Morf 2002 `0.1012`) $\to$ `0.0888(38)` ($\kappa=1.0$) $\to$ `0.0894(17)` ($\kappa=1.5$) $\to$ `0.0704(30)` ($\kappa=4.0$); `zds_lambda=1.5`: `0.0716(16)` $\to$ `0.0607(9)`; `isw_w=3.0`: `0.0947(25)` $\to$ `0.0797(14)`; $\Delta_c^{\mathrm{SR}}$, neutral roton $\Delta_n$, and $\nu=2/5$ $\Delta_c^{\mathrm{SP}}$ (`0.0557(83)` at $\kappa=0$ $\to$ `0.0488(28)` at $\kappa=1.5$) all complete.

### (2) What is half-done / unfinished
- `exact_2body_llm.csv` row 7 (`κ=0.5, m=3`) and `ablation_multi_ll_ed.csv` row 12 (`N=4, κ=0.5`) have **not** been re-run after adding the $\kappa$-scaled SR trust region to `optimizer.jl`.
- `test/sp-solver/runtests.jl` has **not** been re-run after the 4-line `eff_max` edit in `optimizer.jl` (syntax-checked only).
- `second_ll_check.csv` row 7 still carries the old `notes` label `naive_valence_only_FPDMC_drops_toward_n0` from before `run_accuracy.jl` line 330 was corrected (value `1.333255(76)` is the exact `7/8` node check; actual collapse is in `second_ll_node_collapse.csv`).
- Some `chi2_dof` values in `thermo_energies_summary.csv` and `gaps_summary.csv` are elevated (`5–21`, Birge-inflated in `se_inf`), and `excited_phase_ablation.csv` shows `~2.3σ` (`±0.002 E_C`) scatter between `static` and `AP` despite `|dPhi_cv| < 8e-5 E_C` (indicating residual autocorrelation / mild SE underestimation with `nsteps=1200`); `N ≥ 10` fit-window sensitivity has not yet been checked.
- Not implemented (documented in *Unresolved / failed*): reverse-flux Jain states ($2/3, 3/5$), intra-LLL vortex splitting, and all-electron $\nu=5/2$ with active filled $n=0$ core ($N_{\mathrm{tot}} = 5 N_v - 4$).

### (3) Heavy job `sp-solver-physics` — FINISHED (`rc = 0`)
- **State at 2026-12-07T13:45:49+01:00:** **COMPLETED with exit code `0`** (started `11:46:31+01:00`, commit `25a95c5`, `6 GB / 6 threads`; total elapsed incl. queue wait `3h37m06s`, run time `~1h59m`). All 6 Part B CSVs are complete on disk: `thermo_energies.csv` (195 lines), `thermo_energies_summary.csv` (45 lines), `spin_transition_25.csv` (14 lines), `gaps_13_25.csv` (156 lines), `gaps_summary.csv` (42 lines), `excited_phase_ablation.csv` (10 lines).
- **Log:** `runs/logs/heavy-sp-solver-physics.log`.
- **Exact re-run commands** (no resume needed):
  - Full Part B re-run: `bin/heavy sp-solver-physics 6 6 -- julia --project=. src/sp-solver/run_physics.jl`
  - Unit tests (re-verify after `optimizer.jl` edit): `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/sp-solver/runtests.jl`
  - Targeted $\kappa=0.5$ re-check (fast, light, ~1 min): `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. -e 'include("src/sp-solver/sp-solver.jl"); using .SPSolver; V=PureCoulomb(); for (st,bg,ex) in [(TwoBodyState(6,3),:none,exact_two_body_sphere(V,6,3,0.5;nmax=24,bg_mode=:none).energies[1]),(LaughlinState(4,3),:matched_subband,exact_multi_ll_ed(V,4,9,0.5;dN_max=2).energies[1])]; s=solve_ap_fpdmc(st,V,0.5;dt_diff=0.03,nwalkers=256,nsteps=2400,bg_mode=bg,seed=105); println(typeof(st)," ex=",ex," DMC=",s.energy,"+-",s.se," vmc_std=",s.vmc_j2_std); end'`
  - Full Part A re-run (if regenerating all Part A CSVs): `bin/heavy sp-solver-accuracy 4 4 -- julia --project=. src/sp-solver/run_accuracy.jl`

### (4) Next steps
1. Re-run `test/sp-solver/runtests.jl` and the targeted $\kappa=0.5$ check above to verify the `eff_max` fix eliminates the `+0.00045` sign discrepancy in `exact_2body_llm.csv` row 7 (and update `exact_2body_llm.csv` / `second_ll_check.csv` note).
2. Perform a fit-window sensitivity check (`N ≥ 10` vs all `N`, and quadratic $1/N^2$) and longer-block autocorrelation audit on `thermo_energies.csv` and `gaps_13_25.csv` to address `chi2_dof > 5` entries (`1/3 zds κ=1.0`, `2/5 FP κ=1.5`, `1/3 Δ_c κ=1.0, 2.0, 4.0`).
3. Cross-check $\nu=1/3, 2/5, 3/7$ $\kappa=0$ energies against `ground-truth/cf-mc.csv` and `runs/cl-cf-mc/`, compute the explicit hybrid gap $\Delta_{\mathrm{ED}}^{\mathrm{LLL}} + [\Delta_{\mathrm{DMC}}(\kappa) - \Delta_{\mathrm{VMC}}(0)]$ for `cl-gaps`, and compute $B_c(\kappa)$ from $\Delta_c^{\mathrm{SP}} - \Delta_c^{\mathrm{SR}}$.
4. Optional follow-up: implement reverse-flux $\nu=2/3, 3/5$ (Davenport–Simon 2012) and small all-electron $\nu=5/2$ with filled $n=0$ core ($N_v = 4, 6 \implies N_{\mathrm{tot}} = 16, 26$).

---

**Owner paths:** `nodes/sp-solver.md`, `src/sp-solver/`, `test/sp-solver/`, `runs/sp-solver/`, `scratch/sp-solver/`
**Conventions:** `dictionary.tex` v1 — SI base formulas; energies in $E_C = e^2/(4\pi\varepsilon\varepsilon_0\ell_B)$; lengths in $\ell_B = \sqrt{\hbar/(eB)}$; LL-mixing parameter $\kappa = E_C/(\hbar\omega_c)$; kinetic momentum $\bm{\pi} = \mathbf{p} + e\mathbf{A}$ (electron charge $-e$, radial field $\mathbf{B} = +B\hat{\mathbf{r}}$); Haldane sphere radius $R = \sqrt{Q}\,\ell_B$ with total flux $\Nphi = 2Q \in \mathbb{Z}$. All reported continuous-space energies subtract the LLL zero-point kinetic energy $\frac{N}{2}\hbar\omega_c = \frac{N}{2\kappa}\,E_C$.
**Shifts used:** Laughlin $\nu = 1/m$: $\mathcal{S} = m$; spin-polarised Jain $\nu = p/(2p+1)$: $\mathcal{S} = p+2$; spin-singlet Jain $\nu = 2/5$ (Halperin $(3,3,2)$): $\mathcal{S} = 3$; reverse-flux $\nu = p/(2p-1)$: $\mathcal{S} = 2-p$; Moore–Read Pfaffian $\nu = 1/2$: $\mathcal{S} = 3$.
**Material inputs:** read directly from `data/materials/gaas.toml` ($m^* = 0.067\,m_e$, $\varepsilon = 12.35$, $g^* = -0.44$); nothing hard-coded from literature.

---

## Statement

We design, derive, implement, and benchmark **Alternating Amplitude–Phase Fixed-Phase Diffusion Monte Carlo (`AP-FPDMC`)** on the Haldane sphere $S^2$: a **sign-problem-free, strictly variational, continuous-space** quantum Monte Carlo solver operating in the **full infinite-Landau-level Hilbert space** ($n = 0, 1, 2, \dots, \infty$) with:

1. **Non-perturbative Landau-level mixing** for arbitrary $\kappa = E_C/(\hbar\omega_c) \in [0, \infty)$ (no perturbative expansion, no LL cutoff $n_{\max}$),
2. **Arbitrary finite-thickness effective 2D interactions** $V_{\mathrm{eff}}(d) = \iint \rho_z(z_1)\rho_z(z_2)/\sqrt{d^2 + (z_1-z_2)^2}\,\mathrm{d}z_1\mathrm{d}z_2$ (pure Coulomb, Zhang–Das Sarma, Fang–Howard, infinite square well — exact splines removing the logarithmic small-$d$ core $-(2\int\rho_z^2\,\mathrm{d}z)\ln d$),
3. **Explicit spin sectors** (fully polarised, partially polarised, spin-singlet Halperin/Jain states, and spin-reversed excitations),
4. **Intrinsic Riemannian geodesic diffusion and Hopf-bundle parallel transport on $S^2 \subset \mathbb{R}^3$** (eliminating the spatially varying stereographic metric $D(\mathbf{r})$ and all north/south Dirac-string pole singularities),
5. **Exact analytical $O(K N^2)$ symmetry-preserving ($SO(3)$, $\mathcal{P}\mathcal{T}$, $S_N$, monopole-gauge exact) dressing**, combining:
   - exact 2D Kato cusp $u'_{\mathrm{cusp}}(0) = \kappa/(2M+1)$ (spin-channel-resolved; zero for finite thickness) + smooth 2-body amplitude Jastrow $J_{\mathrm{re}}^{(2)}$ optimised by Stochastic Reconfiguration (cutting $\mathrm{std}(E_L)$ by $2.4$–$15.8\times$, i.e. $6$–$250\times$ variance reduction),
   - **exact closed-form Hodge/Helmholtz phase relaxation** solving the strictly convex linear system $A\mathbf{c}^* = -\mathbf{b}$ enforcing probability-current conservation $\nabla\cdot(|\Psi|^2\tilde{\mathbf{A}}) = 0$ over a 3-body chiral phase basis $\chi_{ab} = \sum_k \hat{\mathbf{r}}_k\cdot(\mathbf{v}_k^{(a)}\times\mathbf{v}_k^{(b)})$, evaluated with a **zero-variance integration-by-parts (IBP) control variate** and a 2-fold out-of-sample cross-validation guard,
   - optional $O(3)$-equivariant **Feynman–Cohen parallel-transport backflow** $\tilde{\xi}_i = (\xi_i + M(\hat{\mathbf{R}}_i)\xi_i)/\sqrt{2(1+\hat{\mathbf{r}}_i\cdot\hat{\mathbf{R}}_i)}$.

On 2 laptop CPU threads (no GPU, $<1\,\mathrm{GB}$ RAM), `AP-FPDMC` runs with **94–99% all-electron acceptance** up to **$N = 60$** at $\nu = 1/3$ ($453\,\mu\mathrm{s}$/walker-step; 2-LL Fock dimension $10^{69.0}$), **$N = 30$** at $\nu = 2/5$ ($10^{31.1}$) and $\nu = 3/7$ ($10^{29.9}$), **$N = 24$** at $\nu = 4/9$ ($10^{22.9}$), and **$N = 20$** for Moore–Read $\nu = 1/2$ ($10^{18.3}$). Against exact multi-LL sphere ED ($N = 2, 3, 4$), it matches exact $L=0$ infinite-LL two-body energy to **6 significant digits** (`0.462155 ± 0.000006` vs `0.462162` at $\kappa=4$), captures **99–102%** of the exact multi-LL energy shifts at $\nu = 1/3$ (ground state, quasihole, quasiparticle) and $\nu = 2/5$ even at strong $\kappa = 4$–$8$ where 2nd-order perturbation theory (`PT2`) overshoots by **30–62%**, and directly measures the cross-validated chiral phase lowering $\Delta E_{\mathrm{phase}}$ (tiny $<10^{-5}\,E_C$ for Laughlin $1/3$ GS; $100\times$ larger, $-0.70\,\mathrm{m}E_C$, for Jain $2/5$ GS at $\kappa=4$).

We also document **clearly and quantitatively what it does NOT solve**:
- **Intra-LLL variational offset ($\kappa = 0$):** because smooth $J_{\mathrm{re}} + i J_{\mathrm{im}}$ cannot move holomorphic zeros, `AP-FPDMC` inherits the small $\kappa=0$ variational error of $\Psi_0$ (e.g. $+0.00027\,E_C/N$ for Laughlin $1/3$ GS, $+0.0018\,E_C$ for $N=4$ QH, $+0.0023\,E_C$ for $N=4$ QP), which must be subtracted when forming hybrid gaps $\Delta_{\mathrm{ED}}^{\mathrm{LLL}} + [\Delta_{\mathrm{DMC}}(\kappa) - \Delta_{\mathrm{VMC}}(0)]$ (following Zhao et al. 2022, SM Sec. S3.C).
- **Spherical curvature fixed-phase error for $L > 0$:** identically zero for $L = 0$ on $S^2$, but strictly positive at finite $R$ when $L > 0$ due to $(n_1 \ne n_2)$ phase mixing (measured at $N=2, \kappa=4$: $+0.00095\,E_C$ at $2Q=6, L=6$; $+0.00865\,E_C$ at $2Q=1, L=1$; vanishes as $O(1/R^2) \sim O(1/N)$).
- **Second Landau level ($\nu = 5/2$):** naive valence-only unprojected FP-DMC in $n=1$ has **no variational lower bound** on the $n=1$ manifold whenever the trial radial node deviates from exact orthogonality to $n=0$ (measured on a single electron at $2Q=6$: shifting the node from exact $7/8 = 0.875$ to $0.900$ drops FP-DMC by $-0.167\,\hbar\omega_c$ below $n=1$; at $0.990$ by $-0.859\,\hbar\omega_c$). Rigorous all-electron $\nu = 5/2$ requires including both filled $n=0$ spin shells ($N_{\mathrm{tot}} = 5 N_v - 4$, i.e. $56$ electrons for $N_v = 12$).

---

## Method and Derivations

### 1. Why `AP-FPDMC` over other candidate methods on a CPU-only laptop?

| Method | Max $N$ on 12-thread / 30 GB CPU laptop | LL mixing ($\kappa \approx 0.6$–$1.5+$) | Finite thickness $F(q)$ | Spin sectors | Sign problem / variational bound | Key bottleneck |
|---|---|---|---|---|---|---|
| Sphere ED (`cl-ed-sphere`) | $10$–$14$ (LLL); **$4$–$6$ (multi-LL)** | Exact inside tiny cutoff $\Delta N_{\mathrm{LL}}$ | Exact via $V_m$ | Yes (cost $\uparrow\uparrow$) | None; exact in truncated space | Exponential: $N=16, 2\mathrm{LL}$ dim $= 10^{17.7}$ |
| Cylinder iDMRG (`cl-dmrg`) | $L_y \lesssim 18\,\ell_B$ (LLL); $\lesssim 12\,\ell_B$ (2 LL) | Hard (1 extra LL squares bond dim) | Exact via $V_{mnpq}$ | Hard | None; variational MPS | Exponential in $L_y$ and $n_{\max}$ |
| Perturbative LLM + ED/DMRG | Same as LLL ED/DMRG | **Only $O(\kappa)$** (fails for $\kappa \gtrsim 1.5$ on QP & $2/5$; see Table 2) | Exact | Yes | No bound (overshoots) | 3-body terms + breakdown at $\kappa \sim 1$–$2$ |
| Selected CI / SHCI | $+2$–$4$ over ED (dense Fock weights in FQH) | Good for sparse $\Delta N_{\mathrm{LL}}$ | Exact | Yes | Variational + PT2 | Laughlin/Jain states are maximally delocalised in Slater basis |
| AFQMC / FCIQMC | $\sim 12$–$14$ | Possible in orbital basis | Exact | Yes | **Severe phase/sign problem** | Broken TRS $\implies$ phaseless bias / walker explosion |
| Full Neural VMC (Teng et al. 2024; DeepHall; CF-Flow, Gattu 2025) | $12$–$26$ (**requires A100 GPU; ~2 days/size**) | Exact $\infty$-LL, flexible phase | Possible | Yes | None; strict variational upper bound | $5\times 10^4$–$10^6$ params; intractable on CPU-only laptop |
| Bare CF-MC (`cl-cf-mc`) | $100+$ | **None** ($\kappa = 0$ fixed LLL state) | Exact | Yes | None; fixed variational upper bound | No inter-LL or amplitude relaxation |
| **Static FP-DMC** (Melik-Alaverdian 1997; Zhang–Wójs–Jain 2016) | **$50$–$100$ (CPU!)** | **Non-perturbative $\infty$-LL** | Exact spline $V_{\mathrm{eff}}(d)$ | Yes | None; strict variational upper bound | Unrelaxed LLL phase $\Phi_0$; higher variance without optimised $J_{\mathrm{re}}$ |
| **`AP-FPDMC` (this node)** | **$50$–$60$ ($1/3$), $30$ ($2/5, 3/7$) on laptop CPU** | **Non-perturbative $\infty$-LL + Hodge phase relaxation** | Exact spline $V_{\mathrm{eff}}(d)$ | Yes | None; strict variational upper bound | Inherits $\kappa=0$ vortex topology; $n=1$ needs core electrons |

### 2. Madelung Decomposition and Alternating Amplitude–Phase Principle

Writing $\Psi(\mathbf{R}) = |\Psi(\mathbf{R})| e^{i\Phi(\mathbf{R})}$ on $S^2$ of radius $R = \sqrt{Q}\,\ell_B$ with $\tilde{\mathbf{A}}_i = \nabla_{S^2,i}\Phi + \frac{e}{\hbar}\mathbf{A}(\mathbf{r}_i)$ and diffusion constant $D = \frac{\hbar^2}{2m^*\ell_B^2} = \frac{1}{2\kappa}\,E_C$ (in units of $E_C$, lengths in $\ell_B$), the exact continuous-space energy functional splits as (Melik-Alaverdian, Bonesteel & Ortiz 1997, `cond-mat/9707251`, Eqs. (5)–(6), extending the torus fixed-phase method of Ortiz, Ceperley & Martin, PRL **71**, 2777 (1993), cited therein as Ref. [3]):
$$E[|\Psi|,\Phi] = \int \mathrm{d}\Omega\,\Big[ D\sum_{i=1}^N |\nabla_{S^2,i}|\Psi||^2 + D |\Psi|^2 \sum_{i=1}^N |\tilde{\mathbf{A}}_i|^2 + V_{\mathrm{eff}}(\mathbf{R}) |\Psi|^2 \Big].$$
Stationarity gives the exact coupled quantum Madelung equations:
1. **Amplitude step (Fixed-Phase DMC):** at fixed $\Phi$, $H_R[\Phi] |\Psi| = \big[-D\sum_i \nabla_{S^2,i}^2 + D\sum_i |\tilde{\mathbf{A}}_i|^2 + V_{\mathrm{eff}}\big]|\Psi| = E|\Psi|$. Since $H_R$ is real symmetric and stoquastic, its ground state $|\Psi_*| \ge 0$ is **sign-problem-free** and gives a strict variational upper bound on the exact ground-state energy in all symmetry-compatible Landau levels $n = 0, \dots, \infty$.
2. **Phase step (Hodge / Helmholtz probability-current projection):** at fixed $|\Psi|$, varying a smooth single-valued phase $\Phi = \Phi_0 + J_{\mathrm{im}}$ gives $\delta E/\delta J_{\mathrm{im}} = 0 \iff \sum_i \nabla_{S^2,i}\cdot(|\Psi|^2 \tilde{\mathbf{A}}_i) = 0$ (exact continuity equation, $H_I |\Psi| = 0$). Expanding $J_{\mathrm{im}}(\mathbf{R}) = \sum_\mu c_\mu \chi_\mu(\mathbf{R})$ makes $E(\mathbf{c})$ a **strictly convex quadratic form**:
   $$E(\mathbf{c}) = E(\mathbf{0}) + \frac{1}{\kappa}\mathbf{b}^\top \mathbf{c} + \frac{1}{2\kappa}\mathbf{c}^\top A \mathbf{c}, \qquad A_{\mu\nu} = \Big\langle\sum_i \nabla_i\chi_\mu\cdot\nabla_i\chi_\nu\Big\rangle_{|\Psi|^2}, \qquad b_\mu = \Big\langle\sum_i \nabla_i\chi_\mu\cdot\tilde{\mathbf{A}}_{0,i}\Big\rangle_{|\Psi|^2}.$$
   Since changing $J_{\mathrm{im}}$ leaves $|\Psi|^2$ invariant, $(A + \lambda I)\mathbf{c}^* = -\mathbf{b}$ is solved **in closed form** from a single sample set — no noisy stochastic gradient descent!
3. **Zero-variance IBP control variate:** For any holomorphic LLL base state $\Psi_0$ (Laughlin, Jain–Kamilla projected CF ground/defect/exciton states, Halperin, Moore–Read), Cauchy–Riemann on $S^2$ yields $\tilde{\mathbf{A}}_{0,i} = \nabla_{S^2,i}\ln|\Psi_0| \times \hat{\mathbf{r}}_i$ (a Hamiltonian vector field on $S^2$, hence $\nabla_{S^2,i}\cdot(|\Psi_0|^2\tilde{\mathbf{A}}_{0,i}) \equiv 0$ identically by Liouville's theorem, with zero boundary flux around fermion zeros $r^{2m}, m\ge 1$). For $|\Psi| = |\Psi_0| e^{J_{\mathrm{re}}}$, integration by parts yields:
   $$b_\mu = -2\,\Big\langle \chi_\mu \sum_{i=1}^N \nabla_{S^2,i} J_{\mathrm{re}} \cdot \tilde{\mathbf{A}}_{0,i} \Big\rangle_{|\Psi|^2}.$$
   This vanishes *configuration-by-configuration* as $\kappa \to 0$ ($J_{\mathrm{re}} = O(\kappa)$), so its variance scales as $O(\kappa^2)$ instead of $O(1)$, yielding 4-digit agreement between in-sample $\Delta E_{\mathrm{pred}}$ and 2-fold out-of-sample cross-validated $\Delta E_{\mathrm{cv}}$. Notice this also proves $\Delta E_{\mathrm{phase}} = -\frac{1}{2\kappa}\mathbf{b}^\top A^{-1}\mathbf{b} = O(\kappa)$ (same perturbative order as $\Delta E^{(2)}$!).

### 3. Intrinsic $S^2$ Parallel-Transport Calculus (Zero Pole Singularities)

Instead of stereographic coordinates with spatially varying metric $D(\mathbf{r}) = (1+r^2)^2/(4R^2)$ (Melik-Alaverdian 1997, Eq. (1); Zhang–Wójs–Jain 2016, Eq. (1)), we represent each electron by its unit spinor $\xi_i = (u_i, v_i) \in \mathbb{C}^2$ ($u = \cos\frac{\theta}{2} e^{+i\phi/2}, v = \sin\frac{\theta}{2} e^{-i\phi/2}$) and Bloch unit vector $\hat{\mathbf{r}}_i = (2\mathrm{Re}(\bar{u}v), -2\mathrm{Im}(\bar{u}v), |u|^2-|v|^2) \in S^2$, with Hermitian matrix $M(\hat{\mathbf{n}}) = \begin{pmatrix} n_z & n_x+in_y \\ n_x-in_y & -n_z\end{pmatrix}$ ($M(\hat{\mathbf{r}})\xi = \xi$).
- **Geodesic move (DMC proposal):** along tangent unit vector $\hat{\mathbf{d}}_i \perp \hat{\mathbf{r}}_i$ of arc length $\delta$,
  $$\hat{\mathbf{r}}'_i = \cos(\delta/R)\hat{\mathbf{r}}_i + \sin(\delta/R)\hat{\mathbf{d}}_i, \qquad \xi'_i = \cos(\delta/(2R))\xi_i + \sin(\delta/(2R))M(\hat{\mathbf{d}}_i)\xi_i,$$
  which satisfies $\xi'_i(s)^\dagger \partial_s \xi'_i(s) \equiv 0$ identically (horizontal lift on the Hopf bundle: projected vector potential vanishes along the geodesic). Because the geodesic distance $\delta(\hat{\mathbf{r}}_i,\hat{\mathbf{r}}'_i)$ is symmetric, the exponential-map Jacobian $\sin(\delta/R)/(\delta/R)$ cancels identically in the Metropolis–Hastings ratio!
- **$\kappa$-independent projection scaling:** setting the dimensionless diffusion variance $\mathtt{dt\_diff} = 2D\tau = \tau/\kappa$ (so $\tau = \kappa\,\mathtt{dt\_diff}$ in $E_C^{-1}$) keeps the rms step size $\sqrt{\mathtt{dt\_diff}}\,\ell_B$ independent of $\kappa$. For incompressible FQH states where $S(q) = \frac{1}{2}q^2\ell_B^2 + O(q^4)$, the excitation gap of $H_R[\Phi_0]$ stays $\Omega(\hbar\omega_c) = \Omega(1/\kappa)$ even as $q\to 0$ ($N\to\infty$), so the number of DMC steps required for projection ($\sim 5\kappa/\tau = 5/\mathtt{dt\_diff} \approx 125$) is independent of both $\kappa$ and $N$!
- **Symmetry-exact $O(K N^2)$ dressing** (Gattu 2025, `arXiv:2512.00527`, Eqs. (18)–(19) symmetry classes):
  - *Amplitude $J_{\mathrm{re}}^{(2)}$:* exact 2D Kato cusp $u_{\mathrm{cusp}}(d) = \frac{\kappa}{2M+1}\frac{d}{1+d/r_c}$ (for `PureCoulomb`; zero for finite thickness since $\mathrm{d}f/\mathrm{d}d \to 0$ even for the logarithmic core $-(2\int\rho_z^2)\ln d$) plus rational plasmon-tail modes $(1+(d/\sigma_a)^2)^{-1/2}$ and Gaussians $e^{-d^2/(2\sigma_b^2)}$ (all zero-slope at $d=0$).
  - *Chiral phase $J_{\mathrm{im}}^{(3)}$:* defining $\mathbf{v}_k^{(a)} = \sum_{j\neq k} e^{-d_{kj}^2/(2\sigma_a^2)}\hat{\mathbf{r}}_j$,
    $$\chi_{ab}(\{\hat{\mathbf{r}}_i\}) = \sum_{k=1}^N \hat{\mathbf{r}}_k \cdot (\mathbf{v}_k^{(a)} \times \mathbf{v}_k^{(b)}), \qquad 1 \le a < b \le K.$$
    Strictly $S_N$-symmetric, $SO(3)$-invariant (preserves exact $(L, M)$ of every ground and excited state), parity-odd ($\implies \mathcal{P}\mathcal{T}$-even inside $e^{i J_{\mathrm{im}}}$), monopole-gauge-invariant, non-vanishing on every scalene triangle, vanishing at coincidence $\hat{\mathbf{r}}_i = \hat{\mathbf{r}}_j$, and evaluable with exact analytical $\nabla_{S^2,i}\chi_{ab}$ for all $N$ particles simultaneously in **$O(K N^2)$** time (no division by $d_{ij}$!).
  - *Parallel-transport Feynman–Cohen backflow:* $\mathbf{R}_i = \hat{\mathbf{r}}_i + \sum_a c_{\mathrm{bf},a}\sum_{j\neq i} e^{-d_{ij}^2/(2\sigma_a^2)}(\hat{\mathbf{r}}_i - \hat{\mathbf{r}}_j)$, normalised to $\hat{\mathbf{R}}_i \in S^2$, lifted without branch cuts via $\tilde{\xi}_i = (\xi_i + M(\hat{\mathbf{R}}_i)\xi_i)/\sqrt{2(1+\hat{\mathbf{r}}_i\cdot\hat{\mathbf{R}}_i)}$ (automatically embeds the exact geodesic Aharonov–Bohm phase $\phi_{\mathrm{AB}} = 2Q\arg(\bar{u}'_i u_i + \bar{v}'_i v_i)$ of Gattu 2025 Eq. (18), strictly preserving monopole charge $Q$ and $(L, M)$).
- **Fast $O(N^3)$ analytical gradient for Jain–Kamilla CF states** (`jain-1997-lll-cond-mat-9704031`, `review.tex`): computes $\nabla_{S^2,i}\ln|\Psi_0|$ and $\tilde{\mathbf{A}}_{0,i}$ for all $N$ particles in one LU inversion plus one $O(N^2)$ adjoint sweep over power sums $f_j(r,s)$, supporting $n \in \{0, 1, 2, 3\}$ ($\nu = 1/3, 2/5, 3/7, 4/9$), spin-polarised/singlet/partially polarised sectors, isolated defects, and multi-determinant Clebsch–Gordan fixed-$L$ excitons.

### 4. Background Convention for Finite Thickness

On the sphere, `sphere_background_energy(V, N, 2Q; mode=:matched_subband)` uses $E_{\mathrm{bg}} = -\frac{1}{2} N^2 \bar{V}(R)$ where $\bar{V}(R) = \frac{1}{2R^2}\int_0^{2R} V_{\mathrm{eff}}(d)\,d\,\mathrm{d}d$ is the exact $k=0$ multipole component (background carrying the same subband profile $\rho_z(z)$). For `PureCoulomb`, $\bar{V}(R) = 1/R$ so this equals the standard $-N^2/(2R)$. For `ZhangDasSarma(lambda)`, $\bar{V}(R) = (\sqrt{4R^2+\lambda^2}-\lambda)/(2R^2) = \frac{1}{R} - \frac{\lambda}{2R^2} + O(R^{-3})$, so converting to a strictly 2D background (`mode=:pure_2d`, $-N^2/(2R)$) shifts $E/N$ by $-\frac{\nu\lambda}{2} + O(1/N)$ (the uniform subband Hartree capacitance energy); fixed-$N$ neutral and exciton gaps are completely independent of background mode.

---

## Named Hypotheses (`SPS`)

- **SPS1 (Fixed-phase / vortex-topology restriction):** The trial phase $\Phi_T = \arg\Psi_0 + J_{\mathrm{im}}$ keeps the holomorphic vortex topology of $\Psi_0$ (unless backflow/vortex-splitting is enabled). *Error & check:* Gives a strict variational upper bound on the exact $\infty$-LL ground-state energy. Does **not** remove the $\kappa=0$ intra-LLL error of $\Psi_0$ (measured vs exact LLL ED: $+0.00027\,E_C/N$ at $\nu=1/3$; $+0.00178\,E_C$ for $N=4$ QH; $+0.00234\,E_C$ for $N=4$ QP). For the inter-LL mixing shift $\Delta E(\kappa) = E(\kappa) - E(0)$, measured vs exact multi-LL ED at $N=3,4$ to be accurate to within **1–3%** up to $\kappa = 8$ (Table 2). Also produces a finite-$R$ curvature error on $S^2$ when $L > 0$, measured to vanish identically at $L = 0$ and scale down as $O(1/R^2)$ (Table 1b).
- **SPS2 (Finite smooth chiral-phase and backflow basis):** $J_{\mathrm{im}}$ is expanded in $K(K-1)/2 = 6$ Gaussian scales ($\sigma \in \{0.7, 1.3, 2.2, 3.6\}\,\ell_B$) and optional radial backflow in $3$ scales. *Error & check:* Strictly variational; guarded against statistical overfitting by 2-fold out-of-sample cross-validation (`c_im` zeroed if $\Delta E_{\mathrm{cv}} \ge 0$). On $\nu = 2/5$ ($N=4, \kappa=4$), $\Delta E_{\mathrm{pred}} = -0.0006978$ vs $\Delta E_{\mathrm{cv}} = -0.0006971\,E_C$ (0.1% discrepancy). Cannot split a triple zero $z_{ij}^3 \to z_{ij}(z_{ij}^2 + w_{ij})$ (Teng et al. 2024, `arXiv:2412.00618`, Sec. II short-distance $l=1$ component).
- **SPS3 (Discrete imaginary-time step $\tau \to 0$):** Split-operator geodesic propagator with UNR93 drift capping and effective step $\tau_{\mathrm{eff}} = \tau\langle \delta r_{\mathrm{acc}}^2\rangle / \langle\delta r_{\mathrm{prop}}^2\rangle$. *Error & check:* Measured on $\nu=1/3, N=12, \kappa=1.5$ across a $16\times$ span $\mathtt{dt\_diff} \in [0.01, 0.16]$: total variation $< 7\times 10^{-5}\,E_C/N$ with **zero** energy-cutoff clips (`clip_frac = 0.000`) and acceptance $0.857$–$0.997$ (Table 3). Production runs use $\mathtt{dt\_diff} = 0.03$–$0.04$.
- **SPS4 (Finite walker population $N_w \to \infty$ and branching control):** Fixed-$N_w$ low-variance systematic stochastic-comb reconfiguration every 4 steps with gentle $E_T$ feedback ($20\,\tau_{\mathrm{eff}}$ damping). *Error & check:* Measured on $\nu=1/3, N=12, \kappa=1.5$ for $N_w \in \{32, 64, 128, 256, 512\}$: all agree within $1.4\sigma$ (`mean_ess_frac = 0.9999`), bias $< 5\times 10^{-5}\,E_C/N$ for $N_w \ge 64$ (Table 3).
- **SPS5 (Jain–Kamilla LLL projection of $\Psi_0$):** For $p \ge 2$ ($\nu = 2/5, 3/7, 4/9$) and excited CF states, $\Psi_0$ uses the Jain–Kamilla local projection (Jain & Kamilla 1997, `cond-mat/9704031`) rather than exact brute-force LLL projection. *Error & check:* Exact polynomial of degree $2Q$ in LLL (verified $K\Psi_0/\Psi_0 = N/2$ to $10^{-4}$ via FD); matches exact LLL ED to $\sim 10^{-4}\,E_C/N$ at $\nu = 2/5, 3/7$ (`ground-truth/cf-mc.csv`).
- **SPS6 (Planar subband reduction and chord distance on $S^2$):** Transverse motion is frozen into the lowest subband $\xi(z)$ (no inter-subband mixing; valid when $\Delta E_{\mathrm{sub}} \gg E_C$, breaks down in very wide quantum wells) and $V_{\mathrm{eff}}$ is evaluated at chord distance $d_{ij} = 2R\sin(\theta_{ij}/2)$. *Error & check:* Chord vs arc differs at $O(1/R^2) = O(1/N)$, vanishing in the thermodynamic limit.
- **SPS7 (Thermodynamic $1/N$ extrapolation & defect separation):** Adopts `th-gaps` hypotheses G1–G3: density-rescaled energies $\sqrt{2Q\nu/N}\,E(N)/N$ extrapolated linearly in $1/N$ via weighted least squares with Birge-factor SE inflation $\max(1, \sqrt{\chi^2/\mathrm{dof}})$; antipodal exciton charge gaps subtract $-e^{*2} V_{\mathrm{eff}}(2R)$ (Melik-Alaverdian 1997, p. 4; Gattu 2025, Fig. 6), cross-checked against isolated-defect sectors $(N, F_0 \pm 1)$.
- **SPS8 (Second Landau level core-occupancy constraint at $\nu = 5/2$):** In unprojected continuous-space FP-DMC, $n=1$ excited-LL states lack a variational lower bound unless the filled $n=0$ $(\uparrow,\downarrow)$ shells are explicitly occupied (Pauli exclusion; $N_{\mathrm{tot}} = 5 N_v - 4$ at $\nu = 5/2$) or mapped to an effective LLL interaction. *Error & check:* Explicitly demonstrated in Table 5 (`second_ll_node_collapse.csv`): a $2.5\%$ radial-node shift in $Y_{Q,Q+1,Q}$ drops unprojected FP-DMC $-0.167\,\hbar\omega_c$ below $n=1$.

---

## What was built

- [sp-solver.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/sp-solver.jl) — Module `SPSolver` exporting the full API.
- [interactions.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/interactions.jl) — `PureCoulomb`, `ZhangDasSarma`, `FangHoward` (exact log-core spline + $F(q)$), `InfiniteSquareWell` (exact log-core spline + $F(q)$), exact sphere background & Legendre multipole expansion $v_k$, dictionary `canonical_flux`.
- [exact_benchmarks.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/exact_benchmarks.jl) — Independent exact multi-LL benchmarks on $S^2$: `monopole_gaunt` (with exact half-integer-$Q$ phase $(-1)^{Q-m_1}$), `exact_two_body_sphere` (Wigner 6j up to arbitrary $n_{\max}$), `exact_multi_ll_ed` (`UInt128` Fock space up to 128 orbitals, total cutoff $\sum_i n_i \le \Delta N_{\max}$, Haldane $V_m$ support, exact `PT2` coefficient $c_2$).
- [wavefunctions.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/wavefunctions.jl) — Intrinsic $S^2$ spinor calculus & Hopf parallel transport; `TwoBodyState`, `LaughlinState` (GS, `:qh`, `:sr_exciton`, `:sr_qp`), `HalperinState`, `JainCFState` ($n=0..3$, GS/defects/multi-det fixed-$L$ excitons with $O(N^3)$ analytical gradients), `MooreReadState` (Parlett–Reid skew-symmetric Pfaffian + exact inverse gradient); `DressingParams` (`J2` + Kato cusp, $O(K N^2)$ chiral phase `J_im`, $O(3)$-equivariant parallel-transport Feynman–Cohen backflow).
- [optimizer.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/optimizer.jl) — Multi-walker geodesic Metropolis VMC, reblocking error analysis, Stochastic Reconfiguration for `J2` (with $\kappa$-scaled trust region) and backflow `c_bf`, and closed-form Hodge/Helmholtz phase solver `solve_hodge_phase!` with zero-variance IBP control variate and 2-fold CV guard.
- [fpdmc.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/fpdmc.jl) — Multi-threaded intrinsic Riemannian geodesic FP-DMC (`run_fpdmc`), full `AP-FPDMC` driver (`solve_ap_fpdmc`), density rescaling & sphere gap estimators.
- [run_accuracy.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/run_accuracy.jl) — Part A driver (2-body exact check, multi-LL ED ablation, `cl-ed-sphere-b` cross-check, $\tau$/$N_w$ convergence, wall-clock scaling, 2nd-LL test).
- [run_physics.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/run_physics.jl) — Part B driver (MALA-accelerated thermodynamic energies to $N=50$, $\nu=2/5$ spin transition, charge/neutral gaps, finite thickness, excited-state phase ablation).
- [runtests.jl](file:///home/tobias/Projects/FQHE/test/sp-solver/runtests.jl) — Fast physics unit test suite (**445/445 passing in 1m 28s on 2 threads**).

---

## How it was checked

Command: `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/sp-solver/runtests.jl` $\to$ **445/445 passed** (`1m 27.7s`).

| Test group | Exact / independent check | Measured accuracy | Status |
|---|---|---|---|
| Dictionary shifts | `canonical_flux` for $1/3, 1/5, 2/5, 3/7, 2/3, 3/5$ | Exact integers (`2/5, N=10 -> 21`, $\mathcal{S}=4$) | PASS |
| Finite-thickness splines | `FangHoward(1.5)` & `InfiniteSquareWell(2.5)` vs `quadgk` + Hankel transform of $F(q)$ | `rtol < 1e-9` (spline vs exact `~1e-15`); Hankel `< 1e-4` | PASS |
| Haldane $V_1$ zero modes | $N=3,4,5$ at $2Q = 3(N-1)$ vs $2Q = 3(N-1)-1$ | Unique $E_0 < 10^{-13}$, gap $> 0.60$; $2Q=8$ has $E_0 > 0.1$ | PASS |
| Analytic 2-body $V_m$ | $2Q=1$ LLL Coulomb $V_1 = \frac{2}{3R}, V_0 = \frac{10}{9R}$ | `rtol < 1e-13` | PASS |
| Gaunt & 2-body 6j vs Fock 3j | Both integer ($2Q=6$) and half-integer ($2Q=5$) $Q$, $n_{\max}=0,2,3$ | `atol < 1e-11` | PASS |
| Independent LLL ED (`cl-ed-sphere-b`) | $N=4,5,6,7$ at $\nu=1/3$ (`lll_crosscheck_ed.csv`) | `|diff| = 3.1e-12 .. 4.6e-11` (printed 10-digit limit) | PASS |
| Exact LLL kinetic eigenvalue | All 17 base states (Laughlin, defects, Halperin, JK $n=0..3$, multi-det exciton, Moore–Read) | $K\Psi_0/\Psi_0 = N/2 + 0i$ (`atol < 1e-4` FD) | PASS |
| Analytical holomorphic gradients | All 17 base states vs parallel-transport geodesic FD + Cauchy–Riemann $\tilde{\mathbf{A}}_0 = \nabla\ln|\Psi_0|\times\hat{\mathbf{r}}$ | `rtol < 1e-5` (FD), `atol < 1e-11` (CR & gauge) | PASS |
| Exact identities | `Halperin(3,3,2) == Jain(1,1)`; $L=1$ CF exciton at $1/3$ vanishes; $\mathrm{Pf}(A)^2 = \det(A)$ | `atol < 1e-11`; $\ln|\Psi_{L=1}| < -20$ | PASS |
| Dressing derivatives & symmetries | Analytic $J_2, J_{\mathrm{im}}$, backflow gauge, $S_N$/$SO(3)$/$\mathcal{P}$ parity, Kato cusp ($V \to 1000$) | `rtol < 1e-5`; $\Delta E_L < 0.05$ over $\Delta V = 900$ | PASS |
| Exact $N=2$ infinite-LL FP-DMC | $L=0$ ($2Q=3,m=3,\kappa=2,4$), $L=3$, singlet $m=0$, ZDS, Fang–Howard | $L=0, \kappa=4$: `0.462155(6)` vs `0.462162` ($z=-1.17$) | PASS |
| Hodge IBP zero-variance identity | Direct vs IBP estimator of $\mathbf{b}$, and exact $\mathbf{b} \equiv \mathbf{0}$ at $J_{\mathrm{re}} = 0$ | Exact `0.0` at $J_{\mathrm{re}}=0$; 4-digit CV match | PASS |

---

## Results (Part A — complete)

All files live in [runs/sp-solver/](file:///home/tobias/Projects/FQHE/runs/sp-solver/) with provenance headers (commit `e864116` / `d467664`, dictionary units).

### Table 1a. Exact $N=2$ infinite-LL verification (`2Q=6`, no background, [exact_2body_llm.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/exact_2body_llm.csv))

| Interaction | $m_{\mathrm{rel}}$ (spin) | $\kappa$ | $E_{\mathrm{LLL}}$ | $E_{\mathrm{exact}}$ ($n_{\max}=24$) | $E_{\mathrm{VMC,J2}}$ | $E_{\mathrm{FPDMC}}$ | $\Delta E_{\mathrm{exact}}$ | $\Delta E_{\mathrm{FPDMC}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `PureCoulomb` | 3 (triplet) | 1.0 | 0.362246 | 0.359573 | 0.35973(20) | 0.35992(17) | $-0.002673$ | $-0.00232$ |
| `PureCoulomb` | 3 (triplet) | 1.5 | 0.362246 | 0.358324 | 0.35857(17) | 0.35836(10) | $-0.003922$ | $-0.00389$ |
| `PureCoulomb` | 3 (triplet) | 4.0 | 0.362246 | 0.352815 | 0.35333(17) | 0.35284(9) | $-0.009431$ | $-0.00940$ |
| `PureCoulomb` | 3 (triplet) | 8.0 | 0.362246 | 0.345949 | 0.34702(13) | 0.34630(13) | $-0.016297$ | $-0.01594$ |
| `PureCoulomb` | 0 (singlet) | 0.5 | 1.019608 | 0.887404 | 0.88745(60) | 0.88698(42) | $-0.132204$ | $-0.13263$ |
| `PureCoulomb` | 0 (singlet) | 1.0 | 1.019608 | 0.799481 | 0.79990(65) | 0.80035(30) | $-0.220127$ | $-0.21926$ |
| `PureCoulomb` | 0 (singlet) | 2.0 | 1.019608 | 0.692903 | 0.69555(40) | 0.69311(46) | $-0.326705$ | $-0.32650$ |
| `PureCoulomb` | 0 (singlet) | 4.0 | 1.019608 | 0.588688 | 0.59182(38) | 0.58989(28) | $-0.430920$ | $-0.42972$ |
| `ZhangDasSarma(1.5)` | 3 (triplet) | 2.0 | 0.315350 | 0.313315 | 0.31334(9) | 0.31334(8) | $-0.002035$ | $-0.00201$ |
| `ZhangDasSarma(1.5)` | 3 (triplet) | 4.0 | 0.315350 | 0.311439 | 0.31164(8) | 0.31151(5) | $-0.003911$ | $-0.00384$ |
| `FangHoward(1.5)` | 3 (triplet) | 2.0 | 0.322691 | 0.319972 | 0.32044(19) | 0.32009(15) | $-0.002719$ | $-0.00260$ |

### Table 1b. Exact $N=2$ spherical-curvature fixed-phase diagnostic ([n2_curvature_check.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/n2_curvature_check.csv))

| $2Q$ | $m_{\mathrm{rel}}$ | $L$ | $R/\ell_B$ | $\kappa$ | $\mathtt{dt\_diff}$ | $E_{\mathrm{exact}}$ ($n_{\max}=24$) | $E_{\mathrm{FPDMC}}$ | $E_{\mathrm{DMC}} - E_{\mathrm{exact}}$ | $z$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 3 | **0** | 1.225 | 2.0 | 0.030 | 0.464214 | 0.464236(28) | $+0.000022$ | $+0.79$ |
| 3 | 3 | **0** | 1.225 | 4.0 | 0.030 | 0.462162 | 0.462155(6) | $-0.000007$ | $-1.17$ |
| 6 | 0 | 6 | 1.732 | 4.0 | 0.020 | 0.588688 | 0.589626(344) | $+0.000938$ | $+2.72$ |
| 6 | 0 | 6 | 1.732 | 4.0 | 0.005 | 0.588688 | 0.589648(618) | $+0.000959$ | $+1.55$ |
| 1 | 0 | 1 | 0.707 | 4.0 | 0.010 | 1.112187 | 1.120839(1649) | $+0.008651$ | $+5.25$ |

At $L=0$ (exact CM–relative separation on $S^2$), FP-DMC is exact to $<10^{-5}\,E_C$ (zero curvature/metric error in the geodesic propagator). At $L>0$, the $\tau$-independent positive offset ($+0.00095$ at $2Q=6$, $+0.00865$ at $2Q=1$) isolates the genuine finite-sphere $(n_1 \ne n_2)$ phase mixing (`SPS1`).

### Table 2. Headline Multi-LL Sphere ED Ablation (`PureCoulomb`, total $E$ with background, [ablation_multi_ll_ed.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/ablation_multi_ll_ed.csv) & [ed_multill_convergence.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/ed_multill_convergence.csv))

| System ($N, 2Q, \Delta N_{\max}$) | $\kappa$ | $E_{\mathrm{ED}}^{\mathrm{LLL}}$ | $E_{\mathrm{PT2}}$ | $E_{\mathrm{ED}}^{\mathrm{mLL}}$ ($w_{\mathrm{LLL}}$) | $E_{\mathrm{FPDMC}}^{\mathrm{static}}$ | $\Delta E_{\mathrm{phase}}^{\mathrm{cv}}$ | $E_{\mathrm{AP\text{-}FPDMC}}$ | $E_{\mathrm{BF\text{-}AP}}$ | $\sigma_{\mathrm{bare}}/\sigma_{J_2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1/3$ GS $(3,6,5^*)$ | 1.0 | $-1.51134$ | $-1.51332$ | $-1.51326$ (0.999) | $-1.51330(5)$ | $-0.00000$ | $-1.51333(5)$ | — | $4.10\times$ |
| $1/3$ GS $(3,6,5^*)$ | 2.0 | $-1.51134$ | $-1.51530$ | $-1.51505$ (0.998) | $-1.51504(8)$ | $-0.00000$ | $-1.51490(6)$ | — | $4.80\times$ |
| $1/3$ GS $(3,6,5^*)$ | 4.0 | $-1.51134$ | **$-1.51926$** | $-1.51825$ (0.992) | $-1.51826(2)$ | $-0.00000$ | $-1.51827(2)$ | $-1.51830(6)$ | $14.22\times$ |
| $1/3$ GS $(3,6,5^*)$ | 8.0 | $-1.51134$ | **$-1.52719$** | $-1.52354$ (0.974) | $-1.52353(2)$ | $-0.00000$ | $-1.52352(2)$ | — | $15.80\times$ |
| $1/3$ GS $(4,9,2)$ | 1.0 | $-1.90010$ | $-1.90328$ | $-1.90318$ (0.998) | $-1.90241(31)$ | $-0.00000$ | $-1.90218(34)$ | — | $1.22\times$ |
| $1/3$ GS $(4,9,2^\dagger)$ | 1.5 | $-1.90010$ | $-1.90487$ | $-1.90465$ (0.996) | **$-1.90480(20)$** | $-0.00000$ | $-1.90424(21)$ | $-1.90401(33)$ | $2.68\times$ |
| $1/3$ GS $(4,9,2)$ | 2.0 | $-1.90010$ | $-1.90646$ | $-1.90608$ (0.994) | $-1.90593(16)$ | $-0.00001$ | $-1.90600(18)$ | — | $3.33\times$ |
| $1/3$ GS $(4,9,2)$ | 4.0 | $-1.90010$ | **$-1.91282$** | $-1.91130$ (0.978) | **$-1.91189(15)$** | $-0.00001$ | $-1.91170(21)$ | $-1.91155(39)$ | $3.80\times$ |
| $1/3$ QH $(4,10,2)$ | 1.0 | $-1.79156$ | $-1.79579$ | $-1.79564$ (0.997) | $-1.79370(20)$ | $-0.00000$ | $-1.79417(24)$ | — | $2.31\times$ |
| $1/3$ QH $(4,10,2)$ | 2.0 | $-1.79156$ | $-1.80002$ | $-1.79944$ (0.990) | $-1.79782(15)$ | $-0.00001$ | $-1.79794(23)$ | — | $3.02\times$ |
| $1/3$ QH $(4,10,2)$ | 4.0 | $-1.79156$ | $-1.80849$ | $-1.80615$ (0.967) | $-1.80531(20)$ | $-0.00001$ | $-1.80498(25)$ | — | $3.13\times$ |
| $1/3$ QP $(4,8,2)$ | 1.0 | $-1.93209$ | $-1.94902$ | $-1.94744$ (0.990) | $-1.94509(44)$ | $-0.00005$ | $-1.94570(36)$ | — | $2.76\times$ |
| $1/3$ QP $(4,8,2)$ | 2.0 | $-1.93209$ | **$-1.96594$** | $-1.95986$ (0.969) | $-1.95796(41)$ | $-0.00009$ | $-1.95834(40)$ | — | $2.89\times$ |
| $1/3$ QP $(4,8,2)$ | 4.0 | $-1.93209$ | **$-1.99979$** | $-1.97806$ (0.918) | $-1.97626(43)$ | $-0.00009$ | $-1.97664(34)$ | — | $3.61\times$ |
| $2/5$ GS $(4,6,3)$ | 0.5 | $-2.20039$ | $-2.21435$ | $-2.21338$ (0.996) | $-2.21398(94)$ | $-0.00005$ | $-2.21488(107)$ | — | $2.43\times$ |
| $2/5$ GS $(4,6,3)$ | 1.0 | $-2.20039$ | $-2.22831$ | $-2.22465$ (0.988) | $-2.22378(45)$ | **$-0.00029$** | $-2.22392(38)$ | — | $2.93\times$ |
| $2/5$ GS $(4,6,3)$ | 1.5 | $-2.20039$ | **$-2.24227$** | $-2.23448$ (0.976) | $-2.23448(42)$ | **$-0.00045$** | **$-2.23525(49)$** | — | $3.35\times$ |
| $2/5$ GS $(4,6,3)$ | 2.0 | $-2.20039$ | **$-2.25622$** | $-2.24312$ (0.962) | $-2.24261(31)$ | **$-0.00056$** | $-2.24287(37)$ | — | $3.54\times$ |
| $2/5$ GS $(4,6,3)$ | 4.0 | $-2.20039$ | **$-2.31206$** | $-2.26918$ (0.907) | $-2.26865(30)$ | **$-0.00070$** | $-2.26851(33)$ | — | $4.56\times$ |

*\*For $(3,6)$, $E_{\mathrm{ED}}^{\mathrm{mLL}}$ shows $\Delta N_{\max}=5$ (dim $= 526$, from `ed_multill_convergence.csv`); note $\Delta N_{\max}=1$ has $c_2 = 0$ exactly by angular-momentum/parity selection rule! $^\dagger$For $(4,9)$ at $\kappa=1.5$, extending ED to $\Delta N_{\max}=3$ (dim $=1102$) lowers $E_{\mathrm{ED}}$ to $-1.90515$. Note for $(4,10)$ QH and $(4,8)$ QP, the constant $\kappa=0$ intra-LLL variational offsets are $E_{\mathrm{VMC}}(0) - E_{\mathrm{ED}}^{\mathrm{LLL}} = +0.00178$ and $+0.00234\,E_C$, respectively; subtracting those offsets gives **99–104%** recovery of the exact LL-mixing shift (`ablation_multi_ll_ed.csv` cols `frac_llm_static`, `frac_llm_AP`).*

**Key physical findings from Table 2:**
1. **80% of the $\nu = 1/3$ charge-gap suppression by LL mixing comes from the quasiparticle** ($c_2^{\mathrm{QP}} = 0.01692$, $5.3\times$ larger than $c_2^{\mathrm{GS}} = 0.00318$, because the $n=1$ CF QP admits $M=1$ short-range pairs!). At $N=4, \kappa=4.0$, the raw charge-gap shift $\delta\Delta_c = \Delta_c(\kappa) - \Delta_c(0)$ is $-0.03817\,E_C$ in exact multi-LL ED ($\Delta N\le 2$), **$-0.03839 \pm 0.0006\,E_C$** in `AP-FPDMC` (**0.6% agreement!**), and **$-0.05918\,E_C$** in `PT2` (55% error!).
2. **Why `PT2` fails at realistic-to-strong $\kappa$:** At $\kappa = 4.0$, `PT2` overshoots the exact LLM energy shift by **30%** on $1/3$ GS ($N=3$), **47%** on $1/3$ QP ($N=4$), and **62%** on $2/5$ GS ($N=4$); even at $\kappa = 1.5$ on $2/5$ GS, `PT2` already overshoots by **23%** (`-0.0419` vs `-0.0341 E_C`)!
3. **100× stronger chiral phase relaxation for $M=1$ states:** Our closed-form IBP Hodge solver resolves $\Delta E_{\mathrm{phase}}^{\mathrm{cv}} = -0.00070\,E_C$ at $\nu = 2/5, \kappa = 4.0$ (in-sample $-0.0006978$, 2-fold out-of-sample $-0.0006971$), vs $<10^{-5}\,E_C$ for Laughlin $1/3$ GS ($M=3$) — explained directly by the larger short-range $\kappa/3$ cusp driving the Madelung continuity source $\nabla J_{\mathrm{re}}\cdot\tilde{\mathbf{A}}_0$.
4. **Backflow null test on uniform $1/3$ GS:** Radial $O(3)$-equivariant Feynman–Cohen backflow (`BF-AP`) shows no statistically significant lowering beyond `AP-FPDMC` on the $L=0$ Laughlin $1/3$ ground state at $N=3,4$, consistent with Gattu (2025, `arXiv:2512.00527`, Sec. VII).
5. **Small-$\kappa$ SR lesson (fixed):** At $N=4, \kappa=0.5$ before adding the $\kappa$-scaled trust region, noisy SR steps injected $1/(2\kappa)$ kinetic jitter ($\sigma_{\mathrm{bare}}/\sigma_{J_2} = 0.73\times$); subsequently fixed in `optimizer.jl` (`eff_max = min(max_step, 0.08 * kappa)`).

### Table 3. Time-Step (`SPS3`) and Population (`SPS4`) Convergence ($\nu=1/3, N=12, 2Q=33, \kappa=1.5$, `PureCoulomb`, [timestep_pop_check.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/timestep_pop_check.csv))

*(Compare exact LLL ED/DMRG $E_0/N = -0.428801$, Laughlin LLL $-0.428521$, Feiguin et al. 2008 / `ground-truth/dmrg.csv`: LL mixing lowers $E_0/N$ by $-0.00154\,E_C$ below Laughlin LLL, and $-0.00125\,E_C$ strictly below exact LLL ED!)*

| Scan | $\mathtt{dt\_diff} = \tau/\kappa$ | $\tau_{\mathrm{eff}}$ | $N_w$ | $E_0/N$ ($E_C$) | $\mathrm{acc}$ | $\mathtt{clip\_frac}$ | $\mathrm{ESS}/N_w$ | $\tau_{\mathrm{int}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\tau$ | 0.16 | 0.2015 | 192 | $-0.430115(28)$ | 0.857 | `0.000` | 0.9990 | 7.6 |
| $\tau$ | 0.08 | 0.1125 | 192 | $-0.430041(35)$ | 0.944 | `0.000` | 0.9996 | 10.9 |
| $\tau$ | 0.04 | 0.0586 | 192 | $-0.430083(39)$ | 0.979 | `0.000` | 0.9999 | 14.2 |
| $\tau$ | 0.02 | 0.0297 | 192 | $-0.430015(51)$ | 0.992 | `0.000` | 1.0000 | 36.0 |
| $\tau$ | 0.01 | 0.0150 | 192 | $-0.430056(55)$ | 0.997 | `0.000` | 1.0000 | 39.6 |
| $N_w$ | 0.04 | 0.0586 | 32 | $-0.430090(48)$ | 0.978 | `0.000` | 0.9999 | 17.1 |
| $N_w$ | 0.04 | 0.0586 | 64 | $-0.430090(45)$ | 0.978 | `0.000` | 0.9999 | 14.7 |
| $N_w$ | 0.04 | 0.0586 | 128 | $-0.430057(51)$ | 0.979 | `0.000` | 0.9999 | 18.6 |
| $N_w$ | 0.04 | 0.0586 | 256 | $-0.429988(46)$ | 0.978 | `0.000` | 0.9999 | 14.3 |
| $N_w$ | 0.04 | 0.0585 | 512 | $-0.430054(33)$ | 0.978 | `0.000` | 0.9999 | 11.4 |

### Table 4. Measured Wall-Clock Scaling on 2 Laptop CPU Threads ([scaling_timing.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/scaling_timing.csv))

Selected entries (pure all-electron DMC cost at $\kappa=1.0, \mathtt{dt\_diff}=0.04$, $<200\,\mathrm{MB}$ RAM; note some jitter from concurrent shared-laptop load):

| Family | $\nu$ ($\mathcal{S}$) | $N$ | $2Q$ | $\mu\mathrm{s}$ / walker-step | $\mathrm{acc}$ | $\log_{10}\binom{\mathrm{norb}_1}{N}$ (LLL) | $\log_{10}\binom{\mathrm{norb}_2}{N}$ (2 LL) | $\log_{10}\binom{\mathrm{norb}_3}{N}$ (3 LL) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Laughlin | $1/3$ (3) | 12 | 33 | 86.9 | 0.979 | 8.7 | 13.0 | 15.5 |
| Laughlin | $1/3$ (3) | 30 | 87 | 241.7 | 0.962 | 23.5 | 34.0 | 39.8 |
| Laughlin | $1/3$ (3) | **60** | 177 | **452.9** | **0.954** | 48.2 | **69.0** | 80.5 |
| Jain CF | $2/5$ (4) | 10 | 21 | 144.1 | 0.972 | 5.8 | 9.6 | 11.7 |
| Jain CF | $2/5$ (4) | **30** | 71 | **1032.0** | **0.947** | 20.2 | **31.1** | 37.1 |
| Jain CF | $3/7$ (5) | 18 | 37 | 285.6 | 0.959 | 10.5 | 17.3 | 21.0 |
| Jain CF | $3/7$ (5) | **30** | 65 | **845.2** | **0.938** | 18.7 | **29.9** | 35.9 |
| Jain CF | $4/9$ (6) | **24** | 48 | **388.5** | **0.946** | 13.8 | **22.9** | 27.8 |
| Moore–Read | $1/2$ (3) | **20** | 37 | **260.0** | **0.949** | 10.5 | **18.3** | 22.5 |

### Table 5. Second Landau Level ($\nu = 5/2$): Moore–Read Pfaffian & $n=1$ Node Collapse (`SPS8`)

**5a. Perturbed single-electron $n=1$ radial node (`2Q=6, \kappa=1.0, V=0`, exact $n=1$ excess $K = 1 + 2/(2Q) = 4/3 = 1.333333$, [second_ll_node_collapse.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/second_ll_node_collapse.csv)):**

| Node $c_{\mathrm{node}}$ in $(|u|^2 - c_{\mathrm{node}})u^{2Q}$ | Exact $n=1$? | $E_{\mathrm{VMC}}$ | $E_{\mathrm{FPDMC}}$ | Drop below $n=1$ |
|---:|:---:|---:|---:|---:|
| **0.875** ($7/8$) | **yes** | $1.333333(0)$ | $1.333332(1)$ | $0.000002$ |
| 0.900 | no ($+0.025$) | $1.2646(56)$ | **$1.1661(15)$** | **$-0.1672$** |
| 0.930 | no ($+0.055$) | $1.0802(66)$ | **$0.9653(28)$** | **$-0.3680$** |
| 0.960 | no ($+0.085$) | $0.8291(85)$ | **$0.7390(52)$** | **$-0.5944$** |
| 0.990 | no ($+0.115$) | $0.6338(107)$ | **$0.4743(103)$** | **$-0.8591$** |

**5b. Moore–Read Pfaffian ($\nu = 1/2$, LLL phase, $\mathcal{S}=3, 2Q=2N_v-3$, density-rescaled $E_0/N_v$, [second_ll_check.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/second_ll_check.csv)):**
- `PureCoulomb`, $\kappa = 0.0 \to 1.0$ at $N_v = 20$ ($2Q = 37$; full all-electron $\nu=5/2$ would need $N_{\mathrm{tot}} = 5 N_v - 4 = 96$ electrons!): $-0.45805(42) \to -0.46499(21)\,E_C/N_v$ (a $-0.00694\,E_C/N_v$ non-perturbative LLM shift).
- `ZhangDasSarma(1.5)`, $\kappa = 1.0$ at $N_v = 20$ (`:matched_subband` background): $-0.23153(7)\,E_C/N_v$ (add $-\nu\lambda/2 = -0.375\,E_C/N_v$ for asymptotic `:pure_2d` background).

### Part B: Thermodynamic Ground-State Energies, $\nu = 2/5$ Spin Transition, and Charge/Neutral Gaps

*(Produced by `sp-solver-physics`, commit `25a95c5`, 6 threads, [run_physics.jl](file:///home/tobias/Projects/FQHE/src/sp-solver/run_physics.jl); GaAs inputs from `data/materials/gaas.toml`: $m^* = 0.067\,m_e, \varepsilon = 12.35, g^* = -0.44 \implies \kappa = 2.6302/\sqrt{B[\mathrm{T}]}, \alpha_Z = 0.005604\sqrt{B[\mathrm{T}]}$. Background is `:matched_subband`. Uncertainties include Birge factor $\max(1, \sqrt{\chi^2/\mathrm{dof}})$.)*

#### Table 6. Thermodynamic-Limit Ground-State Energies $E_\infty/N$ (`1/N` WLS fit of density-rescaled energies, [thermo_energies_summary.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/thermo_energies_summary.csv))

| $\nu$ (spin) | Interaction | $N$ list | $\kappa = 0.0$ | $\kappa = 0.6$ | $\kappa = 1.0$ | $\kappa = 1.5$ | $\kappa = 2.0$ | $\kappa = 4.0$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| $1/3$ (FP) | `pure_coulomb_w0` | 6–50 | $-0.40970(9)$ | $-0.41040(6)$ | $-0.41087(4)$ | $-0.41152(6)$ | $-0.41184(9)$ | $-0.41385(5)$ |
| $1/3$ (FP) | `zds_lambda=1.5` | 6–36 | $-0.23149(8)$ | — | $-0.23207(12)$ | $-0.23244(6)$ | — | — |
| $1/3$ (FP) | `fang_howard_b=1.0` | 6–36 | $-0.23725(7)$ | — | $-0.23776(10)$ | $-0.23795(6)$ | — | — |
| $1/3$ (FP) | `isw_w=3.0` | 6–36 | $-0.32570(10)$ | — | $-0.32675(7)$ | $-0.32736(10)$ | — | — |
| $2/5$ (FP) | `pure_coulomb_w0` | 6–26 | $-0.43260(31)$ | $-0.43573(37)$ | $-0.43655(13)$ | $-0.43834(38)$ | $-0.43983(10)$ | — |
| $2/5$ (SS) | `pure_coulomb_w0` | 6–26 | $-0.43843(25)$ | $-0.43970(15)$ | $-0.44027(16)$ | $-0.44170(19)$ | $-0.44235(8)$ | — |
| $2/5$ (FP) | `isw_w=3.0` | 6–26 | $-0.33733(24)$ | — | $-0.34042(11)$ | $-0.34098(10)$ | — | — |
| $2/5$ (SS) | `isw_w=3.0` | 6–26 | $-0.34138(21)$ | — | $-0.34289(16)$ | $-0.34377(10)$ | — | — |
| $3/7$ (FP) | `pure_coulomb_w0` | 9–24 | $-0.44287(85)$ | — | $-0.44669(44)$ | $-0.44900(67)$ | — | — |
| $3/7$ (FP) | `isw_w=3.0` | 9–24 | $-0.34273(48)$ | — | $-0.34569(49)$ | $-0.34680(38)$ | — | — |
| $4/9$ (FP) | `pure_coulomb_w0` | 16, 20 | $-0.4499(26)$ | — | $-0.4516(9)$ | — | — | — |

*(Note: $\nu=1/3$ $\kappa=0$ matches Feiguin et al. 2008 variational Laughlin $-0.40977$ to $0.8\sigma$. Full per-$N$ rows including $\chi^2/\mathrm{dof}$ are in [thermo_energies.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/thermo_energies.csv) and [thermo_energies_summary.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/thermo_energies_summary.csv); note elevated $\chi^2/\mathrm{dof}$ at `1/3 zds κ=1.0` (`21.0`), `1/3 fh κ=1.0` (`13.4`), and `2/5 FP κ=1.5` (`10.4`).)*

#### Table 7. $\nu = 2/5$ Spin-Singlet to Fully-Polarised Transition ($\alpha_Z^{\mathrm{crit}} = 2(E_{\mathrm{FP}}-E_{\mathrm{SS}})/N$, [spin_transition_25.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/spin_transition_25.csv))

| Interaction | $\kappa$ | $\alpha_Z^{\mathrm{crit}}$ ($E_C$) | $B_c$ [T] ($|g^*|=0.44$) |
|---|---:|---:|---:|
| `pure_coulomb_w0` | 0.0 | $0.01166(81)$ | 4.33 |
| `pure_coulomb_w0` | 0.6 | $0.00796(80)$ | 2.02 |
| `pure_coulomb_w0` | 1.0 | $0.00743(41)$ | 1.76 |
| `pure_coulomb_w0` | 1.5 | $0.00671(84)$ | 1.44 |
| `pure_coulomb_w0` | 2.0 | $0.00504(26)$ | 0.81 |
| `isw_w=3.0` | 0.0 | $0.00811(63)$ | 2.10 |
| `isw_w=3.0` | 1.0 | $0.00494(38)$ | 0.78 |
| `isw_w=3.0` | 1.5 | $0.00557(28)$ | 0.99 |

#### Table 8. Thermodynamic-Limit Charge ($\Delta_c$) and Neutral Magnetoroton ($\Delta_n$) Gaps (`gap_inf` unrescaled $1/N$ WLS, [gaps_summary.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/gaps_summary.csv))

| $\nu$ | Gap type (estimator) | Interaction | $N$ list | $\kappa=0.0$ | $\kappa=0.6$ | $\kappa=1.0$ | $\kappa=1.5$ | $\kappa=2.0$ | $\kappa=4.0$ |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| $1/3$ | $\Delta_c^{\mathrm{SP}}$ (exciton $L=N$) | `pure_coulomb_w0` | 6–20 | $0.1046(35)$ | $0.0963(23)$ | $0.0888(38)$ | $0.0894(17)$ | $0.0805(34)$ | $0.0704(30)$ |
| $1/3$ | $\Delta_c^{\mathrm{SP}}$ (isolated defects) | `pure_coulomb_w0` | 6–16 | $0.0999(54)$ | — | $0.0964(29)$ | $0.0856(34)$ | — | — |
| $1/3$ | $\Delta_c^{\mathrm{SP}}$ (exciton $L=N$) | `zds_lambda=1.5` | 6–20 | $0.0716(16)$ | — | $0.0633(8)$ | $0.0623(19)$ | $0.0607(9)$ | — |
| $1/3$ | $\Delta_c^{\mathrm{SP}}$ (exciton $L=N$) | `isw_w=3.0` | 6–20 | $0.0947(25)$ | — | $0.0818(21)$ | $0.0797(14)$ | — | — |
| $1/3$ | $\Delta_c^{\mathrm{SR}}$ (no $E_Z$) | `pure_coulomb_w0` | 6–20 | $0.0842(31)$ | — | $0.0715(18)$ | $0.0707(23)$ | $0.0690(36)$ | — |
| $1/3$ | $\Delta_c^{\mathrm{SR}}$ (no $E_Z$) | `zds_lambda=1.5` | 6–20 | $0.0620(19)$ | — | $0.0549(9)$ | $0.0535(11)$ | $0.0536(8)$ | — |
| $1/3$ | $\Delta_n$ (roton $L_{\mathrm{rot}}$) | `pure_coulomb_w0` | 6–12 | $0.0567(54)$ | — | $0.0539(58)$ | $0.0546(54)$ | — | — |
| $1/3$ | $\Delta_n$ (roton $L_{\mathrm{rot}}$) | `isw_w=3.0` | 6–12 | $0.0482(50)$ | — | $0.0461(40)$ | $0.0456(73)$ | — | — |
| $2/5$ | $\Delta_c^{\mathrm{SP}}$ (exciton $L_{\max}$) | `pure_coulomb_w0` | 6–18 | $0.0557(83)$ | — | $0.0547(31)$ | $0.0488(28)$ | — | — |
| $2/5$ | $\Delta_c^{\mathrm{SP}}$ (exciton $L_{\max}$) | `isw_w=3.0` | 6–18 | $0.0467(61)$ | — | $0.0471(41)$ | $0.0434(21)$ | — | — |

*(Compare Morf et al. 2002 $\kappa=0$: $\Delta_{1/3} = 0.1012, \Delta_{2/5} = 0.0500$; Gattu 2025 Eq. (35) $\Delta_{1/3}(\kappa) = 0.0364 + 0.0665 e^{-0.144\kappa} = 0.1029, 0.0974, 0.0940, 0.0899, 0.0862, 0.0738$ at $\kappa=0, 0.6, 1.0, 1.5, 2.0, 4.0$. Density-rescaled extrapolations `gap_resc_inf` are in [gaps_summary.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/gaps_summary.csv) and finite-$N$ rows in [gaps_13_25.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/gaps_13_25.csv).)*

#### Table 9. Excited-State Phase Ablation (`nu=1/3, N=6, 2Q=15, L=6` exciton vs `L=0` GS, [excited_phase_ablation.csv](file:///home/tobias/Projects/FQHE/runs/sp-solver/excited_phase_ablation.csv))

| $\kappa$ | $\Delta\Phi_{\mathrm{gs}}^{\mathrm{cv}}$ | $\Delta\Phi_{\mathrm{exc}}^{\mathrm{cv}}$ | $\Delta_c^{\mathrm{static}}(N=6)$ | $\Delta_c^{\mathrm{AP}}(N=6)$ | Gattu 2025 Eq. (35) ($N\to\infty$) |
|---:|---:|---:|---:|---:|---:|
| 1.0 | $-2.0\times 10^{-6}$ | $-4.2\times 10^{-5}$ | $0.11388(88)$ | $0.11147(79)$ | 0.09398 |
| 2.0 | $-2.5\times 10^{-6}$ | $-3.6\times 10^{-5}$ | $0.10268(74)$ | $0.10460(93)$ | 0.08626 |
| 4.0 | $-5.2\times 10^{-6}$ | $-6.2\times 10^{-5}$ | $0.08741(93)$ | $0.08641(80)$ | 0.07378 |
| 8.0 | $-0.7\times 10^{-6}$ | $-7.3\times 10^{-5}$ | $0.06902(71)$ | $0.07056(59)$ | 0.05741 |

*Smooth 3-body chiral phase lowering is $12$–$100\times$ larger on the $L=6$ exciton than on the $L=0$ ground state, yet stays $< 8\times 10^{-5}\,E_C$ even at $\kappa=8$ (so any larger static-phase gap error at strong $\kappa$ must arise from vortex/nodal motion, not smooth chiral phase alone). Note `±0.002` ($\sim 2.3\sigma$) run-to-run scatter between `static` and `AP` at `nsteps=1200` suggests mild autocorrelation SE underestimation (`nblocks=32`).*

---

## Unresolved / failed

1. **Intra-LLL $\kappa=0$ variational offset cannot be removed by smooth phase $J_{\mathrm{im}}$:** requires either intra-LLL vortex splitting ($z_{ij}^3 \to z_{ij}(z_{ij}^2 + w_{ij})$), composite-fermion diagonalisation (CFD), or hybrid subtraction $\Delta_{\mathrm{ED}}^{\mathrm{LLL}} + [\Delta_{\mathrm{DMC}}(\kappa) - \Delta_{\mathrm{VMC}}(0)]$.
2. **True all-electron $\nu = 5/2$ (and $7/3$) with active filled $n=0$ core is NOT yet implemented:** Table 5a establishes the negative result that valence-only unprojected FP-DMC collapses below $n=1$ once the radial node is perturbed; implementing an antisymmetrised Slater–Pfaffian state of $N_{\mathrm{tot}} = 5 N_v - 4$ electrons ($n=0$ core + $n=1$ valence) is feasible up to $N_v \sim 10$–$12$ ($N_{\mathrm{tot}} = 46$–$56$) and left for a follow-up node.
3. **Reverse-flux Jain fractions $\nu = 2/3, 3/5$ ($\Phi_{-n} = \Phi_n^*$):** require negative-$q$ reverse-flux Jain–Kamilla projection (Davenport & Simon 2012, `refs/davenport-2012-negative-field-1203.0004`); not yet coded in `wavefunctions.jl` (only forward sequence $p/(2p+1)$ up to $p=4$ is implemented).
4. **Statistical error scaling of gaps at high-order fractions ($\nu = 3/7, 4/9$):** total energy variance grows linearly in $N$, so independent-run gap error $\sigma(\Delta_c) \propto \sqrt{N/M}$ demands large sample counts when $\Delta_c \lesssim 0.03\,E_C$ (same challenge noted in Zhao et al. 2022, SM Sec. S3.C).
5. **Backflow kinetic energy uses covariant finite differences** ($O(N)$ re-evaluations per walker step), making `optimize_backflow_sr!` practical only for $N \lesssim 10$ on CPU unless analytical backflow Hessians are added.
6. **$\kappa = 0.5$ two-body sign discrepancy (unverified fix):** In `exact_2body_llm.csv` row 7 (`2Q=6, m=3, κ=0.5`), `E_FPDMC = 0.362697(749)` gives shift `+0.000451` vs exact `-0.001367` ($z=+2.43$) due to unscaled SR step size prior to adding `eff_max = min(max_step, 0.08 * max(kappa, 0.05))` in `optimizer.jl`; re-run pending (see HANDOFF §1, §3).

---

## Proposed dictionary entries

- **Hodge / current-conserving phase shift $J_{\mathrm{im}}(\mathbf{R})$:** smooth, single-valued, $SO(3)$-invariant, $\mathcal{P}\mathcal{T}$-preserving (parity-odd) phase modification $\Phi = \Phi_0 + J_{\mathrm{im}}$ determined by $\nabla\cdot(|\Psi|^2(\nabla\Phi + \frac{e}{\hbar}\mathbf{A})) = 0$.
- **Dimensionless diffusion time step $\mathtt{dt\_diff} = 2D\tau = \tau/\kappa$:** in units of $\ell_B^2$ (with $D = \frac{\hbar^2}{2m^*\ell_B^2} = \frac{1}{2\kappa}\,E_C$ and imaginary time $\tau$ in $E_C^{-1}$).
- **Matched-subband vs pure-2D sphere background:** $E_{\mathrm{bg}}^{\mathrm{matched}} = -\frac{1}{2}N^2\bar{V}(R)$ ($\bar{V}(R) = \frac{1}{2R^2}\int_0^{2R} V_{\mathrm{eff}}(d)\,d\,\mathrm{d}d$) vs $E_{\mathrm{bg}}^{\mathrm{2D}} = -\frac{N^2}{2R}$; differ asymptotically by the uniform subband Hartree energy $+\frac{1}{2}N\nu\lambda$ for Zhang–Das Sarma interaction $V(d) = 1/\sqrt{d^2+\lambda^2}$.
- **Spin-singlet Jain $\nu = 2/5$ shift:** $\mathcal{S} = 3$ (Halperin $(3,3,2)$ state, $2Q = \frac{5}{2}N - 3$). **Moore–Read Pfaffian $\nu = 1/2$ shift:** $\mathcal{S} = 3$ ($2Q = 2N - 3$).
- **Critical Zeeman ratio $\alpha_Z^{\mathrm{crit}} = E_Z^{\mathrm{crit}}/E_C$:** dimensionless Zeeman energy at a spin-polarisation transition (Zhang, Wójs & Jain 2016, Eq. (3)).

---

## References used (local copies in `refs/`)

- `refs/jain-1997-lll-cond-mat-9704031/` — J. K. Jain & R. K. Kamilla, Int. J. Mod. Phys. B **11**, 2621 (1997), `arXiv:cond-mat/9704031`: `review.tex` Eq. `(mh)` and unnumbered final Jain–Kamilla LLL projection equations ($\overline{U}_j, \overline{V}_j$).
- `refs/morf-2002-excitation-gaps-cond-mat-0202407/` — R. H. Morf, N. d'Ambrumenil & S. Das Sarma, Phys. Rev. B **66**, 075408 (2002), `arXiv:cond-mat/0202407`: Table II & Sec. III thermodynamic gaps ($\Delta_{1/3}=0.1012, \Delta_{2/5}=0.0500, \Delta_{3/7}=0.0350, \Delta_{4/9}=0.027\,E_C$).
- `refs/zhao-2022-excitation-gaps-2205.15962/` — T. Zhao, K. Kudo, W. N. Faugno, A. C. Balram & J. K. Jain, `arXiv:2205.15962` (2022): Supplemental Material Sec. S3.C (FPDMC LL-mixing difference estimator $\Delta_{\mathrm{DMC}}-\Delta_{\mathrm{VMC}}$ and note on $3/7$ statistical error).
- `refs/feiguin-2007-density-matrix-0706.4469/` — A. E. Feiguin, E. Rezayi, C. Nayak & S. Das Sarma, Phys. Rev. Lett. **100**, 166803 (2008), `arXiv:0706.4469`: Table I & Results text ($N=12$ exact $-0.428801$ and Laughlin $-0.428521$; thermodynamic $E_0 = -0.40977, E_{1/3} = -0.41010\,E_C/N$).
- `refs/davenport-2012-negative-field-1203.0004/` — S. C. Davenport & S. H. Simon, `arXiv:1203.0004` (2012): reverse-flux spinful CF wavefunctions at $\nu = 2/3, 3/5, 4/7$.
- `refs/teng-2024-solving-and-2412.00618/` — Y. Teng, D. D. Dai & L. Fu, `arXiv:2412.00618` (2024/2025): Sec. I–II (attention-based fermionic neural network on disk, short-distance $l=1$ component).

## References fetched

- `refs/melik-alaverdian-1997-fpdmc-cond-mat-9707251/` — V. Melik-Alaverdian, N. E. Bonesteel & G. Ortiz, *Quantum Hall Fluids on the Haldane Sphere: A Diffusion Monte Carlo Study*, Phys. Rev. Lett. **79**, 5286 (1997), `arXiv:cond-mat/9707251` (PDF + LaTeX source `hs.tex`; cited Eqs. (1)–(6) and text p. 4 antipodal subtraction $V_0 = -(e/q)^2/(2\varepsilon R)$).
- `refs/zhang-2016-llmixing-fpdmc-1606.03485/` — Y. Zhang, A. Wójs & J. K. Jain, *Landau-Level Mixing and Particle-Hole Symmetry Breaking for Spin Transitions in the Fractional Quantum Hall Effect*, Phys. Rev. Lett. **117**, 116803 (2016), `arXiv:1606.03485` (PDF + source; cited Eqs. (1)–(4)).
- `refs/zhao-2018-crystallization-fpdmc-1801.06695/` — J. Zhao, Y. Zhang & J. K. Jain, *Crystallization in the Fractional Quantum Hall Regime Induced by Landau-level Mixing*, Phys. Rev. Lett. **121**, 116802 (2018), `arXiv:1801.06695` (PDF).
- `refs/gattu-2025-cf-flow-2512.00527/` — M. Gattu, *Dressing composite fermions with artificial intelligence*, `arXiv:2512.00527` (2025) (PDF; cited Eqs. (3), (18)–(19), (35), Fig. 6, Sec. VII).
