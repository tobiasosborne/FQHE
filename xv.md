# Cross-validation matrix

Owned by the orchestrator, like `dag.md`. One row per quantity the pipeline produces or relies on.
A **route** is one of our own calculations: a different method, or at least different code written by
a different model without reading the other's code. A literature value is a **check**, not a route.
A disagreement between routes is a finding: it is recorded here with the numbers and chased to a
cause, never averaged away and never settled by picking the route that matches the literature.

Target: every quantity has ≥ 2 independent routes; the quantities the final plot hinges on (marked ★)
have ≥ 3. Status words: `agree` (measured, within stated tolerance), `disagree` (finding, being
chased), `pending` (routes exist or are being built, no comparison yet), `1 route` (gap).

Route notation: node · method · model · language. Draft routes count only once their node is accepted.

## Stage 1 — model and disorder

| quantity | route 1 | route 2 | route 3 | measured agreement | status |
|---|---|---|---|---|---|
| Material constants (m*, g, ε) | gt-materials · literature compilation · Luna | — | — | literature only (not a route) | n/a (input) |
| Projected two-body matrix elements / pseudopotentials V_m^(n) with thickness ★ | th-pseudopotentials · analytic + Julia ref. · Astra · Julia | cl-ed-sphere-b · own sphere V_L · Muse · Python | cl-dmrg interaction · cylinder V · Opus · Julia; cl-ed-sphere, cl-ed-torus, cl-cf-mc each have own code (Opus) | sphere: cl-ed-sphere-b vs cl-ed-sphere V_L to 5e−13; xv-deriv-pp (Muse, independent derivation) reproduces cl-ed-sphere-b V_L (2Q=9,12,18) to ≤5e−12 and plane point/Fang–Howard ground-truth to ~1e−12, no formula/sign/background/LL-index disagreement with th-pseudopotentials; cylinder: th-pseudopotentials vs cl-dmrg direct line 6.7e−16, absolute filled-LLL energy after conversion 1.6e−14 E_C (L_y=7) (computed from the cl-dmrg code by the th-pseudopotentials author and reviewer; cl-dmrg has published no outputs yet); Fano 1986 check to 1e−6 | agree (sphere, cylinder); torus pending; independent re-derivation: xv-deriv-pp (open) |
| LL-mixing two- and three-body coefficients (first order in κ) | th-llmixing · SM App. C decomposition · Astra · Julia | th-llmixing · PN-vertex evaluation (different method, same author) · Astra · Python | xv-llmix-ed · ED with perturbative terms vs multi-LL ED · Sol (open) | routes 1–2 agree to 4.2e−13 (n=1 pairs); both disagree with PN 2013 Table I (lit. check) by up to −0.0047 κE_C, cause unknown | agree (internal); 3rd route open |
| Bare disorder spectrum P_U(q), Born τ_q, τ_t, mobility ★ | dis-donors · Born formulas · Muse · Python | th-screening · analytic Born formulas (τ_t/τ_q = 1630.51 check) · Astra | xv-mobility · direct numerical transport on the same donor configuration · Opus (open) | dis-donors reproduces th-screening normalisation (see dis-donors draft). gt-sheets (Sonnet) ran the modelled scans through `dis_donors.py` (draft working copy) and through its own implementation of Chung 2022 Eqs. 1–4: the two agree to 0.1% in the remote-donor term for a 0.5 nm well and differ at 50 nm by finite-thickness physics. **Finding (vs measurement):** for csathy-711 (35e6 cm²/Vs) and chung-2021-n1.0 (36e6) dis_donors gives 17.6–26.0 and 18.9–25.7e6 over the modelled donor/background scan — no scan point within 25%; pan-2003 (10e6) is over-predicted ×1.6–2.5. The background densities in the scan were fitted by Chung 2022 with the thin-layer formula, so the thin-formula agreement is not a validation | disagree with measurement. Advisor ruling (NORTHSTAR 'Background impurities'): first get dis-donors accepted and xv-mobility agreeing, and say whether the Pan over-prediction / Csáthy–Chung under-prediction is physics or a bug; then calibrate the background density per sample on μ(B=0) as a CALIBRATED modelled input — **for those samples mobility is then no longer a check**. Independent checks kept: quantum lifetime from low-field SdH (Chung from 0 T); trace sensitivity to background ×½ and ×2. Chung-2022 formula is not independent (backgrounds fitted with it) |
| Nonlinear screening: filling map n(r) at T ★ | dis-screening · convex FFT minimiser · Opus · Julia | sp-transport · screening.jl / slot_screening.jl · Neon · Julia | analytic CSG strip (exact limit, a check) | dis-screening strip widths 5.125/8.125 ℓ vs CSG 5.198/8.219 ℓ at h=0.125 ℓ | pending (xv-screening comparison on identical inputs, open) |
| Screening functional (derivation) | th-screening · Astra | xv-deriv-screening · independent re-derivation · Sol (draft) | dis-screening functional as coded · Opus | agree on signs, thickness factors, neutral zero mode, FFT normalisation, TF response δn_q = −U_q/(f''+V_q), buried-sheet strip width 16ε₀εΔ_μ/(πe²|n'|) (CSG one-sided coefficient is half). Pinning interval width Δ_μ = DΔ_c (the first dis-screening draft conflated Δ_μ and Δ_c; fixed in the current code). Thermal model differs by construction: rigid-DOS exp(−Δ_μ/2kT) vs dilute-defect exp(−Δ_c/2kT) — a modelling choice to be stated, not an error | agree (draft); thermal-model choice open |
| Connectivity of incompressible set (diagnostic only) | th-spanning · grid clusters, 4/8-adjacency · Opus | dis-screening analysis.jl · Opus | — | — | pending (diagnostic; nothing depends on it) |

## Stage 2 — clean many-body physics

| quantity | route 1 | route 2 | route 3 | measured agreement | status |
|---|---|---|---|---|---|
| Sphere ground-state energies E_0(N, 2Q) per fraction ★ | cl-ed-sphere · ED · Opus · Julia | cl-ed-sphere-b · ED · Muse · Python | cl-cf-mc · CF Monte Carlo · Opus · Julia; xv-cheap · Laughlin-wavefunction MC · Sol (open) | routes 1–2: all 10 printed decimals on 28 rows (dim ≤ 48 417); vs Fano 1986 (check) ≤ 9.7e−7. xv-cheap (Sol, draft): Laughlin-wavefunction MC vs both ED codes on 10 overlapping rows, largest offset +0.000340 ± 0.000096 E_C (1/3) and +0.000695 ± 0.000058 (1/5) — the variational gap of the Laughlin state, as expected (MC ≥ ED). Thermodynamic limit (MC to N=128): −0.409741 ± 0.000036 (stat) ± 0.000148 (fit) at 1/3, −0.327522 ± 0.000020 ± 0.000071 at 1/5; 0.001859 / 0.000678 E_C above Fano's extrapolations, recovered within 1σ when fitted on Fano's sizes only (extrapolation-window dependence) | agree (1–2); 3rd draft |
| Neutral gap per fraction (finite N) ★ | cl-ed-sphere · Opus | cl-ed-sphere-b · Muse | cl-ed-torus · Opus; xv-cheap · SMA magnetoroton · Sol (open) | routes 1–2 agree to 10 decimals; xv-cheap SMA minima (upper bound on the magnetoroton, not the gap): 0.076918 ± 0.000120 ± 0.000330 E_C at kℓ=1.351 (1/3), 0.016577 ± 0.000016 ± 0.000203 at kℓ=1.068 (1/5), above Fano's extrapolated neutral minima by 0.000318 / 0.000577 — consistent with the bound | agree (1–2); SMA bound consistent; torus pending |
| Charge gap per fraction (finite N, then N→∞) ★ | cl-ed-sphere · qp+qh sectors · Opus | cl-ed-sphere-b · Muse | xv-ed-torus-b · μ discontinuity on the torus · Sol (draft); cl-ed-torus · Opus | routes 1–2 agree; Fano check ≤ 1e−6. **xv-ed-torus-b (draft):** point-layer torus Δ_μ/D extrapolations 1/3: 0.0806 ± 0.356 (two-parameter sensitivity 0.037); 2/5: 0.0165 ± 0.021; 1/5: 0.0276 ± 0.046 E_C (sizes N≤8, 10, 6). Sphere single-pair fits at 1/3: 0.10139 (cl-ed-sphere-b, N=4–10), 0.10157 (cl-ed-sphere, N=4–9) → torus lower by 0.021, inside its fit sensitivity. 2/5: torus 0.0165 ± 0.021 vs sphere literature (Morf) 0.0500, i.e. 1.6 standard errors — **torus extrapolation not yet informative** (advisor ruling; not a disagreement between methods). Needs larger torus sizes or a better finite-size analysis, plus cl-cf-mc and cl-dmrg as third and fourth routes | agree (1–2); torus extrapolation not yet informative at 1/3 and 2/5 |
| Torus spectra, ground-state degeneracy, Hall conductance from ED | cl-ed-torus · Opus · Julia | xv-ed-torus-b · Sol · Python (draft) | tr-brute (clean limit) · Opus | xv-ed-torus-b alone so far (cl-ed-torus has no result CSV yet): 1/3 N=8 square E_0/N = −0.411325230, Δ_n = 0.060265584; 1/3 and 2/3 neutral gaps and jumps equal to 5e−15 (particle–hole check); V_1 zero modes 3 at 1/3, V_1+V_3 zero modes 5 at 1/5 | 1 route with outputs; pending cl-ed-torus |
| Cylinder/infinite DMRG energies, correlation lengths | cl-dmrg · Opus · Julia/ITensors | cl-ed-* at small sizes (checks in cl-dmrg) | — | — | pending |
| Thermodynamic-limit energy vs filling and gaps with error bars ★ | cl-gaps · extrapolation of all clean routes · Opus (not started) | sp-solver · Monte Carlo solver · Neon | cl-cf-mc · Opus | — | pending (cl-gaps must report the spread between methods) |
| Thickness dependence of gaps (same form factor) | cl-ed-sphere (Opus) | cl-ed-torus (Opus) / cl-dmrg (Opus) | cl-cf-mc thickness.jl (Opus) | xv-ed-torus-b (Sol) square well w = 1, 2 ℓ_B on the torus: 1/3 N=7 Δ_n 0.062352 → 0.060346 → 0.056361 E_C; thickness shifts of the charge intercepts are smaller than the size-fit sensitivity. Comparison with sphere so far only against Morf's Gaussian-profile fit at matched RMS width (different profile → not a same-form-factor check) | pending; same-profile comparison awaits cl-ed-sphere / cl-dmrg thickness outputs |
| LL-mixing effect on gaps at given κ | xv-llmix-ed · perturbative terms in ED · Sol (open) | xv-llmix-ed · multi-LL ED (different method) · Sol (open) | sp-solver · Neon | — | 1 route → open |

## Stage 3 — disorder and transport

| quantity | route 1 | route 2 | route 3 | measured agreement | status |
|---|---|---|---|---|---|
| Non-interacting Kubo σ_xx, σ_xy with disorder (incl. random B) ★ | tr-kubo · KPM · Opus · Julia | tr-kubo · ED Kubo / transfer matrix (different methods, same author) · Opus | xv-kubo-b · ED Kubo, Landauer/transfer matrix, Chern numbers · Sol · Python (open) | — | pending |
| Chern number / σ_xy of interacting electrons with disorder (small) | tr-brute · many-body Chern / flux pumping · Opus | — | — | — | 1 route |
| Resistivity via force balance (sp-transport-theory Eq. (1)–(2)) vs Kubo inversion | xv-force-balance · in tr-kubo (non-interacting) and tr-brute (interacting) (open, after those nodes) | tr-kubo / tr-brute Kubo inversion | — | — | open |
| Inhomogeneous transport: R_xx, R_xy from σ(r) on a Hall bar / van der Pauw square ★ | xv-tr-local-b · FEM · Sol · Python (draft; **Route A back end once accepted**, advisor) | tr-local / tr-local-2 · SG finite volumes · Neon → Opus (tr-local rejected at r2; restated as tr-local-2, cross-check route) · Julia. **Known limitation of the finite-volume route:** asymmetric 4:1 chessboard at s=0.005, full-tensor error primal 33.75%, dual 15.59% (radial errors 3.3e−5, 2.1e−5); equal-loss chessboard dual 40% at s→0 | sp-transport · saddle network · Neon | xv-tr-local-b (Sol, draft) vs tr-local SG on identical periodic pixel maps: max difference 1.70e−4 R_K in ρ_xx; homogeneous bar within 2.1e−6 R_K of the bulk formula; van der Pauw square (corner contacts, σ_xx = 1e−7 e²/h): R_H = 0.999999999316 R_K, reciprocity to 6.3e−15 R_K; synthetic square R_H = 2.98473442 R_K (no tr-local square yet). **Finding:** sharp two-phase chessboard at low loss (σ_xx = 1e−8 e²/h): FEM gives σ*_xx = 4.51e5 e²/h vs exact e²/(3h) (tr-local primal exact; tr-local dual 40% off) — both stream-function/direct discretisations fail at sharp corners; cause understood (sub-grid corner mixing), not resolved | agree on smooth/pixel maps; chessboard limit fails in 2 of 3 discretisations |
| CF transport rule ρ = σ_CF⁻¹ + 2s R_K J (derivation) | th-cf-transport · Astra | xv-deriv-cf · independent re-derivation · Opus (draft) | — | agree on all four relations (B* = B − 2sΦ₀n; ρ = ρ_CF + 2sR_K J with (ρ_CS)_xy = +2sR_K; plateaus (2s+1/C)R_K; HLR ρ_xx at ν=1/2, Born-uncontrolled at α = 1/√2), no sign or factor-2 difference. One disagreement was in xv-deriv-cf's own first draft (CF Hall response at ν=1/2 is not zero: random B* correlates with the scalar potential) — th-cf-transport was right. Notation hazard: th-cf-transport writes p for the dictionary's s | agree (draft) |
| Plateau positions, widths, R_xx(B) on a common synthetic sample ★ | Route A (dis-screening → tr-local) | Route B (tr-kubo CF) | Route C (tr-brute) | — | open (xv-routes, after the routes exist) |

## Stage 4 — integration

| quantity | route 1 | route 2 | route 3 | measured agreement | status |
|---|---|---|---|---|---|
| R_xx(B), R_xy(B) for target T-A (csathy-711, van der Pauw) ★ | int-first-trace via Route A (not started) | via Route B | via Route C (where sizes allow) | — | open |

## Findings (disagreements between routes)

None yet between our own routes.

- **Square-well pseudopotentials at d = 1 ℓ_B (finding, 2026-12-07):** `ground-truth/pseudopotentials.csv` PP058–PP062 (our own mpmath
  evaluation in gt-benchmarks, Sonnet) are lower by exactly 0.00137955 E_C for every m than two independent evaluations of the same
  stated formula in xv-deriv-pp (Muse; V_1^(0) = 0.4376112705 vs 0.4362317208); at d = 2, 4 ℓ_B the two agree to 4e−11. A
  constant offset in m at one width only points to the d = 1 evaluation (e.g. a closed-form cancellation), not the formula. **Cause
  found** (xv-deriv-pp round-1 review, Sol): catastrophic cancellation of `1-e^{-qd}` at small qd in the generator's first
  quadrature interval, amplified by the 1/(qd)^2 coefficient. Replaying the generator byte-for-byte with only `-expm1(-qd)`
  substituted reproduces xv-deriv-pp's five values and leaves d = 2, 4 unchanged; a third route (real-space Coulomb integral with the
  relative radial density, Sol) gives V_1^(0) = 0.437611270461818. PP058–PP062 stay flagged UNVERIFIED and uncorrected until
  xv-deriv-pp is accepted (no test uses them). th-pseudopotentials' square-well numbers use its own
  width convention (Peterson et al.) and must be compared at a matched convention before being counted.

Open discrepancies inside a source or with the literature (checks, not routes):
- **CF044–CF045 (Jain–Kamilla 1997, Table II, ν=2/5, N=14, 2Q=31):** printed raw gap 0.0652 and corrected gap 0.0701(13) differ by
  0.00490 E_C, while the source's own stated correction D⁻²/(2√Q) gives 0.00508 E_C (residual 0.00018 E_C, beyond the 1e−4 rounding
  allowance). Both rows are UNVERIFIED. To be settled by our own CF Monte Carlo (cl-cf-mc, asked 2026-12-07) at ν=2/5, N=14: outcome
  — pending. It will be recorded as which printed value our raw gap supports, stated as such, not by adopting whichever value our
  code reproduces.
- th-llmixing vs Peterson–Nayak 2013 Table I: ten n=1 zero-width pair coefficients and two finite-width m=0 entries disagree; our two
  internal routes agree; cause unknown.
- gt-benchmarks: Kumar et al. activation-gap convention unresolved (text vs Fig. 3 fit slopes).
