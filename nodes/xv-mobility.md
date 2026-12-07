# HANDOFF (wind-up 2026-12-07, round-1 revision in progress; NOT re-reviewed; nothing below is established)

Body below this section is still the ROUND-1 text (its claims "Born underestimates μ by ≥15%" and the
kinematic "only q ≤ 2k_F enters" are WITHDRAWN). Draft of the revised node (sections up to "How it was
checked", with `{{RESULTS}}` placeholder): `scratch/xv-mobility/node_r2_draft.md`; round-1 copy:
`scratch/xv-mobility/node_round1.md`.

**(1) Done and checked (light runs, outputs in runs/xv-mobility/):**
- Code: `Model` has signed valence `Z` and kernel `:tf`/`:rpa` (static 2D Lindhard above 2k_F, as
  dis-donors-2); new `radial.jl` (log-radius Numerov, Friedel sum, |f_ex/f_B|²(θ), `scatterer_full`,
  `friedel_scaled`); `second_order(...; ratio)` = same-config single-site exact-T prediction;
  `run_routeb.jl <sample> <variant>` (variants tf_att, tf_rep, rpa_att, rpa_rep; remote donors always
  Z=+1; inputs pinned to 7f25e2e copies in `runs/xv-mobility/inputs/`; writes calibration.csv);
  `run_routea2.jl` (density+duration in series keys); `compare_disdonors.jl` (4 variants → *_r2.csv).
- Tests: 134/134 pass, 70 s, `bin/light -- julia --project=. -t 2 test/xv-mobility/runtests.jl`.
- Centre ion (n=1e11, w=50), σ_tr exact/Born | σ_tot | δ₀ | Friedel ΔN (linear response: Z):
  TF+ 0.7570 | 0.7750 | +0.897 | +1.0294;  TF− 0.5602 | 0.5624 | −0.745 | −0.8482;
  RPA+ 0.8479 (exact/Born-q; 0.8471–0.8475 vs Born-pw) | 0.8111 | +0.941 | +1.0478;
  RPA− 0.5250 | 0.5478 | −0.727 | −0.8424.  Edge z=25: TF+ 0.8395, TF− 1.1681. z=12.5: TF+ 0.8099,
  RPA+ 0.8806. U(1 nm) = ∓19.7 (TF), ∓20.7 (RPA) meV vs E_F 3.57 meV. Matches reviewer (0.7570,
  0.5601, 0.8475, +1.029/−0.848). Numerov vs VPM |sin Δδ| ≈ 7e-8.
- Friedel-constrained rescaling λ* (ΔN=Z; sensitivity only), centre σ_tr ratio vs unscaled Born:
  TF+ 0.757→0.727 (λ*=0.971), TF− 0.560→0.716 (λ*=1.229), RPA+ 0.847→0.792, RPA− 0.525→0.676.
  `runs/xv-mobility/friedel_check.csv` (also z=12.25, 24.5). ⇒ linear-screening error is comparable to
  the Born error for repulsive ions; must go in the error budget.
- Route (b) convergence (m cut-off, npts, R) for all variants: `runs/xv-mobility/routeb_convergence.csv`
  (TF stable to 1e-6; RPA pw-ratio ±4e-4 from the 2k_F tail).
- Species: no source states background sign (sheets "not stated"; C22 Sec. V.1 "If any of the impurities
  are charged", rate ∝ charge²; H24/H25 silent) → carry both signs as a spread (XM5 in draft).
- Scan-wide numbers verified from round-1 CSVs: matched comparison μ ratio 1.216081–1.258301, τ_q
  1.001377–1.021022 (12 bg>0 points, 200 nm barriers); broad sweep (donor-plane cut-off) μ 1.0422–1.2585
  (chung), 1.0423–1.2567 (csathy), τ_q ≤1.0156; remote-only 1.0004–1.0074.
- **Route (a)/(b) at the centre — cause found (pending ensemble confirmation):** the round-1 z=0 runs
  were effectively ONE configuration and ONE k₀ direction (densities 1/2/4e9 share seed 21, the smaller
  configs are subsets of the larger). Same config (seed 21, 2e9, L=3 μm, N=512, dt=0.005), φ₀ =
  0.3/1.0/1.7/2.4 gives transport rate ratio exact/2nd = 0.854/0.662/0.870/0.676 (mean 0.766 vs route
  (b) 0.757); survival 0.818/0.665/0.880/0.716. The same-config exact-T prediction is 0.757 for every
  direction (|f_ex/f_B|² is nearly isotropic, 0.75–0.79), so the spread is multiple scattering in one
  finite-box configuration, not single-site physics. Single-run slopes are not the disorder-averaged
  correlator; estimator = −ln⟨p⟩ over configs×directions. Convergence: dt 0.005→0.0025 changes 0.8539→
  0.8549; N 512→1024 (dx 5.86→2.93 nm) 0.8549→0.8559 (`runs/xv-mobility/routea2_convergence.csv`);
  route (b) for the dx=5.86 grid-truncated potential: 0.750–0.752.

**(2) Half-done:** route (b) variant z-tables/scans/calibration for both samples (heavy job queued, not
started) → no TF/RPA × sign μ, τ_q or n_bg numbers of my own yet (reviewer's illustrative: μ central
csathy TF+ 26.09e6, RPA+ 23.99e6, TF− 28.53e6; n_bg(well) Born 7.230, TF+ 9.099, TF− 10.015e12 cm⁻³).
Route (a) ensembles queued, not started. Node text not rewritten (draft only). `routea2_probe.csv`
holds the 3 extra-direction runs; the φ₀=0.3 dt runs are in `series2/dtscan512_*` (their CSV was
deleted; numbers above).

**(3) Heavy jobs** (`runs/logs/heavy-q/waiting/`): `xv-routeb-r2` (prio 8, 4G 4t,
`src/xv-mobility/jobs/routeb_r2.sh`: run_routeb.jl for csathy-711 and chung-2021-n1.0, variants in order
tf_att rpa_att tf_rep rpa_rep) — WAITING. `xv-ra2` (prio 8, 5G 4t, `src/xv-mobility/jobs/routea2_all.sh`:
ens_A attractive 2e9 L3 μm 8 seeds×4φ; ens_D repulsive same; ens_B 2e9 L6 μm 4 seeds; ens_C 5e8 L6 μm
tmax 30, 4 seeds) — WAITING. `xv-ra2-A`, `xv-ra2-BCD` were killed by me before starting (8-thread
tickets would have blocked the queue); superseded by `xv-ra2`. Logs: `runs/logs/heavy-xv-routeb-r2.log`,
`runs/logs/heavy-xv-ra2.log`. If a job is lost, resume:
`HEAVY_PRIO=8 bin/heavy xv-routeb-r2 4 4 -- src/xv-mobility/jobs/routeb_r2.sh` (per-z cache makes it
restartable) and `HEAVY_PRIO=8 bin/heavy xv-ra2 5 4 -- src/xv-mobility/jobs/routea2_all.sh` (appends; delete
partial `runs/xv-mobility/routea2_ens_*.csv` and `series2/ens_*` first). Analysis after both finish:
`bin/light -- julia --project=. src/xv-mobility/compare_disdonors.jl` then
`.venv/bin/python src/xv-mobility/summarise_r2.py` (→ `runs/xv-mobility/summary_r2.txt`: central μ/τ_q,
fixed-ratio limits, sweep ranges, calibration N_well per variant, ensemble means ± s.e., −ln⟨p⟩ slopes).

**(4) Next steps:** (i) let both jobs finish; run the two analysis commands. (ii) Route (a): if ensemble
−ln⟨p⟩ / ⟨S_T⟩ → 1 within s.e. for A, B, C (and D vs 0.560), the discrepancy is resolved as single-config
noise; else report the residual as a range. (iii) Fill `{{RESULTS}}` in the draft: single-scatterer table
(4 variants), Friedel/linear-response error budget, central μ/τ_q table, n_bg calibration table
(Born, TF±, RPA±), scan-wide ranges each cited with its scan (matched 1.216–1.258 / τ_q 1.0014–1.0210;
sweep 1.042–1.258; fixed-ratio limit ≈1.2583 well+barrier, 1.275 well alone — recompute per variant),
route (a) as diagnostic with relabelled RATE ratios Γ_exact/Γ_2nd (round-1 tables), withdraw the ≥15 %
bound, wording "in-well deficit 16–24 %", "leading-order eikonal scale". (iv) Add "Changes after round 1"
listing every review item. (v) Replace this handoff and the round-1 body with the draft; update
runs/xv-mobility/README.toml (round1_tf_att move, new files, commit).

# xv-mobility — direct (non-Born) zero-field mobility and quantum lifetime

Status: draft (nothing here is established). Author: Opus 5.5. Language: Julia (dis-donors is Python/Muse;
its source was not read before the numbers below were final).

## Statement
For the disorder model of the accepted node `th-screening` — Poisson charged donor sheets and uniform
Z = 1 background slabs, potential projected with the subband envelope (sc:proj), **linear Thomas–Fermi
screening at B = 0** (sc:rpa with Π₀ = D_F, identical to static RPA for q ≤ 2k_F, which are the only q that
enter the lifetimes) — compute τ_t (μ = eτ_t/m*) and τ_q without the first-Born formula, by two methods,
on the same scatterer potential the Born route uses, and quantify the Born error:

- **route (b)** — exact 2D partial waves for one screened scatterer at depth z (variable-phase method,
  any phase-shift size, bound states included), exact σ_tot(z), σ_tr(z), summed incoherently
  (Boltzmann): 1/τ_q = v_F Σ n σ_tot, 1/τ_t = v_F Σ n σ_tr.
- **route (a)** — real-time Kubo: exact split-operator propagation of a Fermi-surface plane wave |k₀⟩ in
  the realised 2D potential of an explicit configuration in a periodic box. τ_q from the decay of the
  survival amplitude a(t) = ⟨k₀|ψ(t)⟩ (−ln|a|² = t/τ_q after the transient); τ_t from the decay of
  p(t) = ⟨k·k̂₀⟩/|k₀|, which is the Kubo–Greenwood velocity autocorrelation ⟨v_x(t)v_x(0)⟩/v₀² for this
  initial state (σ = e² D_F ∫⟨v_x(t)v_x(0)⟩dt = n e² τ_t/m* when p = e^{−t/τ_t}). Compared, on the
  **same configuration**, with exact second-order (time-dependent Born) perturbation theory, and with the
  continuum Born rate. Route (a) contains multiple scattering among overlapping donors, which route (b)
  does not.

Born rates are my own implementation of th-screening sc:rates / sc:rates-input (θ-quadrature).

## Model, units, hypotheses
Units nm, meV, ps internally; conversions from `data/materials/gaas.toml` defaults (m* = 0.067 m_e,
ε = 12.35, CODATA). Derived: q_TF = 2/a_B* = 0.20504 nm⁻¹, D_F = m*/(πħ²).
Single screened scatterer of valence +1 at depth z_i (from the well centre):
u(q; z_i) = −K D(q, z_i)/(q + q_TF F(q)), K = e²/(2εε₀) (th-screening sc:proj, sc:rates-input).
Real space: U(r) = U_bare(r) + ΔU(r), U_bare = −(K/2π)∫dz ρ_z(z)/√(r²+(z−z_i)²) (closed kernel),
ΔU = (1/2π)∫₀^∞ J₀(qr) K D q_TF F/(q + q_TF F) dq (decays fast in q; panel quadrature).

- **XM1 (modelled): envelope.** ρ_z = (2/w)cos²(πz/w) (lowest subband of an infinite square well of the
  stated width w). At n = 1e11 cm⁻² in a 50 nm well the self-consistent Hartree envelope is broader and
  flatter than sin²; error unknown, expected to move in-well background rates by tens of per cent (the
  strong-scattering part depends on ρ_z at the impurity). Not a Born-vs-direct issue: both routes use it.
  Closed forms: F(x=qw) = [3x + 8π²/x − 32π⁴(1−e^{−x})/(x²(x²+4π²))]/(x²+4π²); D outside the well
  = e^{−q(|z|−w/2)}(1−e^{−qw})/(qw)·b²/(q²+b²), b = 2π/w; D inside by the two one-sided integrals
  (`envelope.jl`). Both tested against adaptive quadrature to 1e-9.
- **XM2 (th-screening S5): linear TF screening, no local-field correction**, same as the Born route. The
  question "is linear screening right" is NOT addressed here (nonlinear screening is dis-screening's).
- **XM3 (modelled): donor and background densities and the background slab extent.** None is stated for
  either target sample (`sheet.toml`, "not stated"); gt-sheets has written no `[modelled]` section.
  Scan: two symmetric donor sheets, n_d per side ∈ {0.25, 0.5, 1, 1.5}·n; z_d ∈ {100,150,200,300,400 nm}
  and the stated chung-2021 value (w/2 + 259.395 = 284.4 nm); background (GaAs well, AlGaAs barrier) in
  cm⁻³: (0,0), (0.5,1.0)e13, (1.25,2.5)e13 [the Chung 2022 model assumption, a fit to *other* samples],
  (2.5,5)e13. Barrier slabs run from the well edge to the donor plane (beyond it the doping-well electrons
  screen; th-screening step ⟨2⟩4: the Born quantum rate of an unbounded slab diverges, so τ_q of the
  background depends on this cut-off — stated, not derived).
- **XM4 (route (a)): periodic box and grid.** Positions snapped to the grid, depths to 2 nm bins — that
  snapped configuration is the one computed (and the second-order comparison uses the same one). The box
  removes q = 0 and discretises q: remote-donor τ_q is dominated by q ≲ 1/(2d), so the box rate is
  compared to the same-box second order, and L-convergence is reported separately.

## Exact control parameter of the Born series for remote donors (derived here)
For two Poisson sheets of total charged density n_D at distance d, under th-screening S6
(k_F d ≫ 1, q_TF d ≫ 1): σ_U² = n_D/(8π d² D_F²) (sc:corr) and 1/τ_q = m* n_D/(2πħ³D_F²k_F d) (sc:mob).
With D_F = m*/(πħ²), ħv_F = ħ²k_F/m*, k_F² = 2πn:
⟨1⟩1 eikonal phase per correlation length α_e ≡ σ_U d/(ħ v_F) = (π/k_F)√(n_D/8π) = ¼√(n_D/n).
⟨1⟩2 d/(v_F τ_q) = π n_D/(2 k_F²) = n_D/(4n) = 4α_e².
QED: both are **independent of the setback d** at this order. Hence the Born error for remote donors is
expected to depend on n_D/n and only weakly (via the S6 corrections O((q_TF d)⁻¹, (k_F d)⁻²) and the
finite well) on d; at the minimal-neutrality value n_D = n, α_e = 1/4 and d/(v_Fτ_q) = 1/4. (Compare
th-cf-transport's α = √(n_i/2n) for composite fermions, a different quantity.) For a straight-line
(eikonal) trajectory in a Gaussian field the survival amplitude is exactly exp(−second cumulant), so the
time-dependent Born result for a(t) is exact in that limit; corrections come from trajectory bending and
the non-Gaussian (Poisson) cumulants, of relative size (n_D d²)^(−1/2) (th-screening S3).

For in-plane / in-well impurities there is no such small parameter: u(q→0) D_F = −1 for an in-plane
TF-screened charge, so the 2D Born amplitude is O(1) and phase shifts are O(1) (route (b) finds
δ₀ = 0.90 at the well centre).


## What was built
- `src/xv-mobility/xv-mobility.jl` — module `XvMobility` (includes the files below).
- `params.jl` — constants from `data/materials/gaas.toml`; k_F, E_F, v_F, D_F, q_TF, μ = eτ_t/m*.
- `envelope.jl` — sin² envelope; closed-form D(q,z_i), F(q); Gauss–Legendre.
- `born.jl` — screened single-scatterer u(q;z); Born rates (sc:rates, θ form) per sheet / slab.
- `partialwave.jl` — U(r) (bare closed kernel + screening Hankel transform), radial table;
  variable-phase equation (adaptive Dormand–Prince 5(4)); Born phase shifts; σ_tot, σ_tr.
- `propagate.jl` — route (a): grid, Poisson configuration (snapped), realised U_q and U(r), Strang
  split-operator propagation, exact second order on the same configuration, slope fits.
- `run_routeb.jl <sample> [ztable i:j | all i:j]` — σ(z) table (per-z cache) and the lifetime scan.
- `run_routea.jl remote|impurity|converge …` — route (a) runs (one short light job each).
- `test/xv-mobility/runtests.jl` — 86 tests, 77 s under `bin/light` (2 threads).
- Outputs: `runs/xv-mobility/<sample>/{sigma_z.csv, scan.csv, sidecar.toml, zcache/}` for
  chung-2021-n1.0 and csathy-711; `runs/xv-mobility/routea_{impurity,remote,converge}.csv` and the
  time series `runs/xv-mobility/series/*.csv`.

## How it was checked (test suite: 86 pass, 44–77 s under bin/light)
1. **Scales.** q_TF = 2/a_B* (a_B* = 0.0529177 nm·ε/m*) to 1e-6; k_F, E_F (ħ²/2m_e = 38.09982 meV nm²);
   Drude identity used by route (a), e²D_F v_F²/2 = n e²/m*, to 1e-12; μ conversion.
2. **Form factors.** Closed-form F and D vs adaptive quadrature at q = 1e-4…3 nm⁻¹, z inside/at/outside
   the well: rtol 1e-9 (measured agreement ≤ 2e-15 typical); F(0) = D(0,·) = 1; F continuous across the
   quadrature/closed-form switch.
3. **Born normalisation vs the accepted node th-screening (remark).** Ideal Poisson sheet, k_F d = 20,
   q_TF d = 100, rates / [m* n_d/(2πħ³D_F²)]: quantum **0.04951495** (node: 0.04951495), transport
   **3.0367713e-5** (node: 3.036771e-5), τ_t/τ_q = **1630.513** (node: 1630.51). Constant spectrum P₀:
   1/τ_t = 1/τ_q = m*P₀/ħ³ to 1e-10.
4. **Real-space potential.** Unscreened zero-thickness U(r) = −e²/(4πεε₀√(r²+z²)) to 1e-12. **Perfect-
   screening sum rule** ∫d²r U(r) = u(q→0) = −1/D_F (zero thickness at z = 20 nm, and sin² well at
   z = 8 nm) to 2e-3 (tail beyond 6 μm added analytically as C/r³). Radial table vs direct evaluation 1e-5.
5. **Partial waves vs the exact circular step potential** (attractive with bound states, weak and strong
   repulsive; m = 0…5): |sin(δ_num − δ_exact)| < 1e-7.
6. **Born limit.** Born phase shifts → cross sections equal the sc:rates q-integral (Parseval):
   σ_tr to 1e-5 (measured 1e-7…1.4e-5 over all z), σ_tot to 3e-3 (the U(r) table stops at r_max =
   40–20× the range; the 1/r³ tail beyond it carries 1e-5 (in well) to 4.7e-3 (z ≥ 85 nm) of the
   forward cross section; exact and Born share the truncation, so their ratio is unaffected).
   Weak-coupling scaling U → λU (λ = 0.02, 0.04): exact/Born − 1 is < 2% and doubles with λ (second
   Born, linear in λ) to 10%.
7. **Route (a) exact limits.** Clean (U = 0): |a| = 1 and p = 1 to 1e-12. Unitarity: norm − 1 < 1e-10.
   Weak disorder (λ = 0.05): −ln|a|² and −ln p equal the exact second-order expressions on the same
   configuration to 1% and 2% at every sampled time.

Not tested against ground-truth: there is no measured τ_q for either target sample (sheets: "not
stated"), and the measured mobilities are not independent of the modelled background densities
(sheets: `independent_of_stated_mobility = false`), so they are compared, not used as a test.

## Results — route (b): exact partial waves vs Born, single scatterers
chung-2021-n1.0 (n = 1.0e11 cm⁻², w = 50 nm, k_F = 0.07927 nm⁻¹, k_F/q_TF = 0.387); z from the well
centre. Full table `runs/xv-mobility/chung-2021-n1.0/sigma_z.csv` (csathy-711 within 0.2% of these
ratios).

| z (nm) | σ_tot exact (nm) | σ_tot Born | σ_tr exact (nm) | σ_tr Born | exact/Born tot | exact/Born tr | δ₀ |
|---|---|---|---|---|---|---|---|
| 0 (centre) | 37.47 | 48.35 | 20.16 | 26.63 | 0.775 | 0.757 | 0.897 |
| 10 | 29.60 | 34.99 | 12.54 | 15.66 | 0.846 | 0.801 | 0.735 |
| 20 | 16.04 | 17.25 | 2.796 | 3.439 | 0.929 | 0.813 | 0.428 |
| 25 (edge) | 12.18 | 12.75 | 1.209 | 1.440 | 0.955 | 0.840 | 0.324 |
| 35 | 8.231 | 8.398 | 0.3567 | 0.3890 | 0.980 | 0.917 | 0.214 |
| 60 | 4.535 | 4.562 | 0.0590 | 0.0604 | 0.994 | 0.978 | 0.115 |
| 100 | 2.624 | 2.629 | 0.01159 | 0.01168 | 0.998 | 0.993 | 0.066 |
| 200 | 1.278 | 1.279 | 1.346e-3 | 1.348e-3 | 0.9995 | 0.998 | 0.032 |
| 284.4 (donor plane) | 0.8917 | 0.8919 | 4.574e-4 | 4.578e-4 | 0.9998 | 0.9992 | 0.023 |
| 400 | 0.6305 | 0.6306 | 1.618e-4 | 1.619e-4 | 0.9999 | 0.9996 | 0.016 |

Born **overestimates** both cross sections of these attractive scatterers. For impurities in the well
the transport cross section is 19–24% too large in Born (exact/Born 0.76–0.84 across the well); for
the remote donors the error is < 0.1%.

Independent check of the variable-phase solver at the strongest scatterer (z = 0): direct radial RK4
integration of the Schrödinger equation and matching to J_m, Y_m at r = 600 and 1200 nm
(`scratch/xv-mobility/radialcheck.jl`) gives δ₁…δ₄ equal to 3e-6, and δ₀ = 0.9015 vs 0.8968 (VPM).
This changes σ_tot by 0.8%, which does not matter for anything below. Truncating u(q) at q_c = π/dx or
2√π/dx (the route-(a) grid) changes the route-(b) exact/Born ratios at z = 0 by < 0.1%
(`scratch/xv-mobility/cutcheck.jl`).

## Results — route (b): lifetimes and mobility at the target samples' parameters
Full scans: `runs/xv-mobility/{chung-2021-n1.0,csathy-711}/scan.csv`. Every density is MODELLED; the
central values and ranges are the sheets' `[modelled.H_donor_sheet]`, `[modelled.H_background_*]` and
(csathy-711) `[modelled.H_spacer]`. Background slabs run from the well edge to the donor plane. Roughness
is omitted (`[modelled.H_roughness_omitted]`), so every total is incomplete.

| sample | z_d from centre (nm) | N_d total (cm⁻²) | N_bg well/barrier (cm⁻³) | τ_q Born → exact (ps) | μ Born → exact (10⁶ cm²/Vs) | μ exact/Born |
|---|---|---|---|---|---|---|
| chung-2021-n1.0 | 284.4 | 1.0e11 | 1.0e13 / 2.0e13 | 7.785 → 7.809 | 25.71 → 31.89 | 1.240 |
| chung-2021-n1.0 | 284.4 | 1.0e11 | 1.25e13 / 2.5e13 (central) | 7.700 → 7.728 | 20.83 → 25.91 | 1.244 |
| chung-2021-n1.0 | 284.4 | 3.0e11 | 1.0e13 / 2.0e13 | 2.674 → 2.678 | 22.90 → 27.68 | 1.209 |
| chung-2021-n1.0 | 284.4 | 3.0e11 | 1.25e13 / 2.5e13 | 2.664 → 2.668 | 18.94 → 23.06 | 1.217 |
| csathy-711 | 281.1 (central) | 1.01e11 | 1.25e13 / 2.5e13 (central) | 7.587 → 7.614 | 21.01 → 26.08 | 1.242 |
| csathy-711 | 281.1 | 1.01e11 | 1.0e13 / 2.0e13 | 7.669 → 7.692 | 25.92 → 32.09 | 1.238 |
| csathy-711 | 241.9 | 3.0e11 | 1.25e13 / 2.5e13 | 2.280 → 2.283 | 17.64 → 21.09 | 1.196 |
| csathy-711 | 283.9 | 1.01e11 | 1.0e13 / 2.0e13 | 7.743 → 7.766 | 25.97 → 32.17 | 1.239 |

Stated mobilities (comparison only, not independent of the background hypotheses): 36e6 (chung) and
35e6 (csathy). Per mechanism (chung, central): remote τ_t 15948 → 15962 ps (×1.0009),
τ_q 8.148 → 8.150 ps; well background μ ×1.275, τ_q ×1.187; barrier background μ ×1.102, τ_q ×1.009.

**Born error as a function of the scan parameters** (route (b), both samples):
- **Mobility.** It depends almost only on the share of the transport rate that comes from the in-well
  background. μ_exact/μ_Born is 1.0009 for remote donors alone, for every z_d from 100 to 400 nm and
  every N_d (single-donor exact/Born in σ_tr is 0.993 at 100 nm and 0.9996 at 400 nm). With the
  background present it is 1.09–1.10 at z_d = 100 nm, 1.16–1.18 at 150 nm, 1.21–1.22 at 200 nm,
  1.24–1.25 at 284–400 nm, and lower for larger N_d (1.18–1.21 at 3e11). At fixed geometry it
  saturates at 1.275, the well-background value, as the background grows.
- **τ_q.** The Born error is ≤ 0.7% everywhere in the scan (exact/Born 1.0002–1.0068), because τ_q
  is dominated by the remote donors (single-donor exact/Born 0.9998). The background shares of
  1/τ_q are 2–4%.
- **Setback and donor density at fixed n.** The donors' own Born error is 0.03–0.1%, independent of
  N_d in route (b), which is an incoherent sum (its control parameter is the single-donor phase shift,
  δ₀ = 0.016–0.066). The many-donor (overlap) effect is tested by route (a) below; its control
  parameter α_e = ¼√(n_D/n) does not depend on d.

## Results — route (a): real-time Kubo on explicit configurations
`runs/xv-mobility/routea_{remote,impurity,converge}.csv`, time series in `runs/xv-mobility/series/`.

**Remote donors** (chung geometry, N = 1024, L = 16 μm, dt = 0.1 ps; one configuration per point, ±U and
2 directions of k₀; mean ± standard error of the 4 runs):

| z_d (nm) | n_d per side | α_e = ¼√(n_D/n) | τ_t: exact / same-config 2nd order | τ_q: exact / same-config 2nd order |
|---|---|---|---|---|
| 284.4 | 0.25 n | 0.18 | 1.002 ± 0.020 | 0.97 ± 0.06 |
| 284.4 | 0.5 n | 0.25 | 1.002 ± 0.010 | 1.02 ± 0.06 |
| 284.4 | 1.0 n | 0.35 | 1.008 ± 0.010 | 1.10 ± 0.01 |
| 284.4 | 1.5 n | 0.43 | 1.038 ± 0.019 | 1.01 ± 0.01 |
| 150 | 0.5 n | 0.25 | 0.981 ± 0.016 | 1.08 ± 0.01 |
| 150 | 1.5 n | 0.43 | 1.010 ± 0.020 | 1.00 ± 0.03 |

Convergence (n_d = n/2 per side at 284.4 nm): dt 0.05 vs 0.1 ps changes the ratios by 0.1% (τ_q) and 0.9%
(τ_t); L = 24 μm (N = 1536) gives τ_q ratio 1.074 vs 1.119 and τ_t ratio 0.990 vs 0.990. The **exact
remote-donor τ_t equals second-order (Born) theory on the same configuration within the run-to-run
scatter (±2%)** for n_d ≤ n per side and z_d = 150 and 284 nm. At n_d = 1.5n per side it is
+3.8 ± 1.9% (2σ). For τ_q the comparison is limited by ±5–10% finite-box noise. The τ_q of remote
donors is dominated by q ≲ 1/(2d), which a 16 μm box resolves with only a few modes. The plane wave
samples different modes after a few small-angle scatterings, while the second-order formula samples
only those around k₀. No Born error larger than about 10% is seen. At n_d = 1.5n per side,
d/(v_F τ_q) ≈ 0.75, so the decay of a(t) is not yet exponential when |a|² reaches e⁻³. A golden-rule
τ_q is then only loosely defined, although a(t) still follows exp(−second cumulant) to 1%. That is
the expected eikonal-Gaussian behaviour.

**Impurities in or near the well** (boosted single-depth sheets, L = 3 μm). Energy aliasing of the
split operator (ε dt/ħ > π for virtual states with k ≳ 0.4 nm⁻¹) made the first runs at dt = 0.02 ps
wrong by ≈ 13% in τ_t. Converged values (dt = 0.0025 ps; dt = 0.005 differs by 0.4%; N = 768 vs 1024
differs by 0.1% in τ_t):

| z (nm) | n_i (cm⁻²) | route (a) τ_q: exact/2nd | route (b) σ_tot exact/Born | route (a) τ_t: exact/2nd | route (b) σ_tr exact/Born |
|---|---|---|---|---|---|
| 12.5 | 3e9 | 0.880 | 0.872 | 0.818 | 0.810 |
| 40 | 5e9 | 1.04 | 0.985 | 1.01 | 0.94 |
| 0 | 1e9 | 0.925 | 0.775 | 0.863 | 0.757 |
| 0 | 2e9 | 0.815 (N=1024), 0.832 (N=768) | 0.775 | 0.856, 0.855 | 0.757 |
| 0 | 4e9 | 0.769 | 0.775 | 0.836 | 0.757 |

## Comparison with dis-donors-2 (accepted; its code read only after the numbers above were final)
Same parameter points and geometry as `runs/dis-donors/chung-2021-n1.0/scan_grid.csv`: donor sheets
259.395 nm from each well edge, total N_d ∈ {1, 1.5, 2, 2.5}·n, well N_bg ∈ {0, 1e13, 3e13, 1e14}
cm⁻³, and 200 nm barrier slabs at 2N_bg. Output: `runs/xv-mobility/compare_disdonors_chung.csv`
(16 rows).
- **Born vs Born, two independent codes and models (Python/Muse vs Julia/Opus): agree.** μ to
  ≤ 2.3e-4 relative, τ_q to ≤ 4.1e-5, τ_t to ≤ 2.3e-4 on all 16 points (e.g. N_d = n, N_bg = 1e13:
  dis-donors 25.712e6 cm²/Vs, 7.80527 ps; xv-mobility 25.718e6, 7.80530 ps). The sheet's gt-sheets
  check values of dis-donors, μ = 18.9–25.7e6 (chung) and 20.4–26.0e6 (csathy), match my Born scan
  at the same points to 3 digits.
- **Direct (route b) vs dis-donors-2 Born: disagree for the mobility.** μ_exact/μ_dd = 1.216–1.258 on
  every point with N_bg > 0 (1.2407 at N_d = n, N_bg = 1e13: 31.90e6 vs 25.71e6), and 1.0008 with remote
  donors only. τ_q,exact/τ_q,dd = 1.0014–1.021 (1.0030 at N_d = n, N_bg = 1e13). The cause is not a code
  difference. The first-Born approximation itself overestimates the transport cross section of
  background impurities inside the 50 nm well by 19–24% (route b; route a at z = 0 gives 13–16%). Any
  background density calibrated by inverting the Born mobility on csathy-711 (dis-donors-2
  `calibrate_background`) inherits this. **At fixed μ_target the calibrated N_bg would be about 1.2–1.27×
  larger with the direct cross sections** (the calibration inverts a rate linear in N_bg; the exact
  factor depends on the well/barrier split).

## Unresolved / failed
- **Disagreement between my two routes at the well centre (finding, not resolved).** For an impurity
  at z = 0, route (a) (converged in dt and dx) gives τ_t ratio exact/Born 0.84–0.86 at three
  densities, against route (b)'s 0.757. Its τ_q ratio drifts with density (0.93, 0.82, 0.77 for
  n_i = 1, 2, 4e9 cm⁻²) against route (b)'s 0.775. At z = 12.5 nm the two routes agree to 1%. Ruled
  out: phase-shift accuracy (independent radial integration), q-cut of the grid potential (no effect
  on route b), dt and dx (converged). Not ruled out: the time window and fit (−ln p is not exactly
  linear, and its local slope rises from 0.77 to 0.81 of second order between 3 and 10 ps at 4e9),
  finite-box structure-factor noise after several scatterings, and multiple scattering. If route (a)
  is right at z = 0, the in-well mobility factor 1.275 drops by roughly a third of its excess, and the
  total μ_exact/μ_Born at the central parameters falls from 1.24 to about 1.16–1.18. Both routes
  agree on the sign: **Born underestimates the mobility of these samples by at least ~15%**.
- Remote-donor τ_q in route (a): ±5–10% noise, so many-donor (beyond-incoherent) corrections to
  τ_q are bounded only at that level. More configurations or a larger box (> 30 μm) would tighten it;
  not done for lack of compute.
- Only the B = 0 linear-TF model is tested. Nonlinear screening, Hartree envelope (H_envelope;
  gt-sheets estimates tens of per cent), roughness, finite T and correlated donors are outside this
  node. They are not Born-vs-direct issues, but each can move μ by more than the Born error.
- No measured τ_q exists for either target. The measured μ is not an independent check of the
  background hypotheses (sheets: `independent_of_stated_mobility = false`). With the central
  modelled densities the direct μ is 25.9e6 (chung) and 26.1e6 (csathy), against 36e6 and 35e6
  stated; with the low background pair it is 31.9e6 and 32.1e6. These are comparisons only, nothing
  is fitted.
- The background quantum rate depends on the barrier-slab cut-off (donor plane here, 200 nm in
  dis-donors-2): τ_q 7.785 vs 7.805 ps at N_bg = 1e13. Stated as a modelled geometry.

## Proposed dictionary entries
- **Born control parameter for remote donors:** α_e = σ_U d/(ħ v_F) = ¼√(n_D/n) (two sheets,
  total n_D, under th-screening S6), with d/(v_Fτ_q) = 4α_e². Electron analogue of th-cf-transport's α;
  independent of d at leading order.
- **Exact 2D cross sections:** σ_tot = (4/k)Σ_m sin²δ_m, σ_tr = (2/k)Σ_m sin²(δ_{m+1} − δ_m),
  1/τ_q = v_F Σ_i n_i σ_tot,i, 1/τ_t = v_F Σ_i n_i σ_tr,i (incoherent Boltzmann sum). Phase-shift convention:
  R_m ∝ cos δ_m J_m(kr) − sin δ_m Y_m(kr).

## References fetched
None. Equations are restated from the accepted nodes th-screening (sc:proj, sc:spec, sc:sheet,
sc:rpa, sc:corr, sc:rates, sc:rates-input, sc:mob and the normalisation remark) and th-cf-transport
(the α definition, for comparison only). The partial-wave formulas, the variable-phase equation and
the split-operator scheme are derived or stated in this file and checked against exact solutions
in the tests rather than cited.
