# tr-kubo — Kubo conductivities of non-interacting fermions in B with scalar and magnetic disorder (Route B engine)

Status: **draft** (nothing here is accepted). Worker: Opus 5.5. Date: 2026-12-07.


## HANDOFF (wind-up, 2026-12-07 13:45; status: draft, nothing here is accepted)

**Done and checked (tests: 87 assertions pass; wall time 3m40s at load ≈ 40, above the 2 min target):**
- Clean Hofstadter: twist Chern number = Středa = −t_r (TKNN Eq. (9)), exact for φ = 1/5, 2/7, 3/8.
  ED Kubo σ_xy = Středa = Chern = −1 (|Δ| < 0.02). KPM Bastin (exact trace) = ED to < 0.06.
- R1, IQHE (L = 256, M = 1024, R = 4, S = 2):
  - short-range plateaus −1.0001, −1.9867, −3.0184, −4.0374, −5.0290;
  - long-range plateaus −0.9999, −2.0219, −3.0331, −4.0194.
  The growing deviation at n = 4–5 was shown by xv-kubo-b (as reported by the orchestrator) to be
  stochastic-trace noise, not physics. σ_xx peaks are listed in R1. **Transition (peak) values have no
  trace error bars**; only the R2 runs (S samples) carry standard errors.
- Born calibration at B = 0: Kubo 15.25 ± 0.60 vs Born 15.36 (W = 1). The engine agrees with dense ED.
- R2 (partial, short-range only), σ_xx at the LL0 centre:
  - L = 256: 0.479 ± 0.036 (M = 512) → 0.578 ± 0.053 (1024) → 0.78 ± 0.11 (2048);
  - smaller L: noisier.
  - ED broadening check (L = 64): 0.46 → 0.61 as σ_E goes 0.016 → 0.002.
  These are consistent with Schweitzer–Markoš 0.58 ± 0.03 but **not converged**. The R2 section text is still "(being filled)".
- R3, FSS (M = 16–64): **ν not determined**. Acceptable fits with an irrelevant term give 2.09–2.29, vs 2.593 in the literature.
- Route B: chain runs. Clean check gives ρ_xy = 1/ν (5 %).
  - SYNTHETIC demo written up below: ρ_xy ≈ 1/ν within 2 %.
  - **ρ_xx not resolved** at R = 2 (negative values = trace noise).

**Half-done:**
- R2 text: needs the long-range and shortB data plus fixed-E_c analysis.
- R3b: M = 96, 128.
- R4, random magnetic field: Kubo vs Born/Evers Eq. (2), plus transfer-matrix Λ(M). Not yet run. Born formulas are in `scripts/rmf.jl` (`drude`).
- Route B on the dis-screening maps.
- Středa vs Bastin in the mobility gaps of large disordered runs: not done.

**Heavy jobs, all QUEUED (none started; each waits in `runs/logs/heavy-q/waiting/`).** If a ticket
vanishes, resubmit it with the same line from the repo root as
`HEAVY_PRIO=<p> setsid nohup bin/heavy <label> <GB> <th> -- <cmd> >/dev/null 2>&1 </dev/null &`.

| label | prio GB th | command | output → analysis |
|---|---|---|---|
| tr-kubo-routeb-maps | 35 12 4 | `src/tr-kubo/scripts/routeb_maps.sh` | `runs/tr-kubo/routeb_map_*.csv` → fill "Route B on the dis-screening demo maps" (label as draft/synthetic input) |
| tr-kubo-rmf | 40 8 4 | `julia --project=. src/tr-kubo/scripts/rmf.jl kubo 512 4096 2` | `runs/tr-kubo/rmf_kubo_*.csv` → σ_xx(α) vs Born and small-angle (`drude(α)`), Evers Eq. (2) σ = k_F d/(4α²) |
| tr-kubo-rmf-tm | 40 14 5 | `julia --project=. -t 5 src/tr-kubo/scripts/rmf.jl tm 16,32,64,128 100000` | `runs/tr-kubo/rmf_tm_*.csv` → Λ(M) trend at B = 0 (orthogonal class: should decrease slowly) |
| tr-kubo-sxxpeak-long | 40 10 4 | `julia --project=. src/tr-kubo/scripts/sxx_peak.jl long 64:16,128:8,256:4` | `sxxpeak_long_L*.csv` → `.venv/bin/python src/tr-kubo/scripts/sxxpeak_summary.py` → R2 |
| tr-kubo-sxxpeak-shortB | 40 10 4 | `julia --project=. src/tr-kubo/scripts/sxx_peak.jl short 256:12 512,1024,2048 1000 B` | `sxxpeakB_short_L256.csv` → same summary (pool with S = 4 run) → R2 |
| tr-kubo-fss-b96 | 40 4 10 | `julia --project=. -t 10 src/tr-kubo/scripts/fss.jl 96 0.015` | `fss_M96.csv` → `.venv/bin/python src/tr-kubo/scripts/fss_fit.py` → R3b |
| tr-kubo-fss-b128 | 40 4 10 | `julia --project=. -t 10 src/tr-kubo/scripts/fss.jl 128 0.025` | `fss_M128.csv` → same → R3b |

After any of these: `bin/light -- .venv/bin/python src/tr-kubo/scripts/plots.py`. Note `sxxpeak_summary.py` and `plots.py`
glob `sxxpeak_*_L*.csv`. Check that the shortB file name is picked up.

**Next steps:**
1. When the jobs finish, fill R2, R3b, R4 and the Route-B map section.
2. Add trace error bars to the R1 transition values: rerun `iqhe.jl` with S ≥ 4 and report the spread, or cite the xv-kubo-b numbers.
3. Route-B ρ_xx needs R ≥ 16 and several maps before any statement.
4. Cut test time: Route-B clean R = 16 → 8 with a wider tolerance, or a smaller exact-trace KPM test.
5. Review (different model).

## Statement

Engine for Route B. Non-interacting spinless fermions of charge −e on a square tight-binding lattice
(lattice constant a, hopping t, Peierls phases) in a uniform field B ẑ plus (a) a random scalar
potential (white noise, Gaussian-correlated, or a map read from a file: `.npy` as written by
`dis-donors`, or a text grid) and (b) a random magnetic field δB(r) (arbitrary map). Delivers
σ_xx(E_F,T), σ_xy(E_F,T), the DOS, the conversion to ρ (dictionary signs), quasi-1D localisation
lengths (transfer matrix), and a Route-B driver that maps a density-fluctuation map onto a
composite-fermion (CF) problem following Halperin–Lee–Read (HLR) and returns the electron ρ.

**What this node does NOT establish.** It is a numerical engine for the *non-interacting* problem.
Whether Route B (non-interacting CFs in a static random B*) describes the FQHE transport is a
modelling hypothesis (HB1–HB5 below), not a result of this node. Finite temperature enters only
through the Fermi function (no dephasing, no inelastic scattering), see H4.

## Conventions and units (node-internal; dictionary conventions otherwise)

- Lattice units: a = 1, t = 1, ħ = 1; energies in t, velocities in ta/ħ. Conductivities in e²/h,
  resistivities in h/e² (= R_K).
- Charge q = −e (code: `qsign = -1`). Field B ẑ, B > 0. Flux per plaquette φ = B a²/Φ0, Φ0 = h/e
  (dictionary). The amplitude for c†_i c_j is −t exp(iθ_ij), θ_ij = (q/ħ)∫_j^i A·dl; the
  counter-clockwise phase around a plaquette is 2π·qsign·φ (tested exactly, test "gauge").
- Continuum limit near the band bottom: m = ħ²/(2ta²), ħω_c = 4πtφ, ℓ_B = a/√(2πφ); Landau levels
  E_n ≈ −4t + ħω_c(n+½) with lattice corrections O(φ) relative to ħω_c (test "lattice → continuum").
- Torus: total flux N_φ = Σφ must be an integer. Uniform part in a Landau gauge with a seam; the
  zero-mean fluctuating part δφ in the lattice Coulomb gauge θ = curl χ, Δχ = 2π qsign δφ solved by FFT.
- Velocity operator v_α = (i/ħ)[H, r_α], built from bond displacements (well defined on the torus).

## Hypotheses (named)

- **H1 (lattice discretisation).** The continuum Hamiltonian is replaced by a tight-binding lattice.
  Error: LL energies shifted by O(φ)·ħω_c (measured: 6 % of ħω_c at φ = 1/32, 12 % at φ = 1/16 for the
  mean of LL0/LL1, falling linearly with φ); the clean LL bandwidth (Hofstadter) is exponentially
  small in 1/φ. Disorder correlations shorter than a are not represented.
- **H2 (finite size, periodic).** Torus L×L (Kubo) or cylinder M×(long) (transfer matrix). Errors are
  measured by varying L, M.
- **H3 (KPM truncation and stochastic trace).** Chebyshev order M acts as an energy resolution
  ≈ π a_s/M (a_s ≈ 4.1 t half-bandwidth); stochastic trace errors ∝ 1/√(R N). Measured, not assumed.
- **H4 (temperature).** T enters only through the Fermi function: σ(μ,T) = ∫dE(−∂f/∂E)σ(E,0) for
  σ_xx, and the Fermi function inside the Bastin formula for σ_xy. Phase coherence over the whole
  sample is assumed; no dephasing length, no inelastic scattering, no variable-range hopping. Real
  plateau-transition widths at finite T are therefore NOT computed by this node.
- **HB1–HB5 (Route B only)**: see the Route-B section.

## What was built

| Path | Content |
|---|---|
| `src/tr-kubo/tr-kubo.jl` | module `TrKubo` (includes the files below) |
| `src/tr-kubo/lattice.jl` | lattice, Peierls phases for any flux map (torus / open-x), H and v_α, white / Gaussian-correlated disorder, `.npy`/text map reader, periodic resampling |
| `src/tr-kubo/ed.jl` | dense ED; Kubo σ_xy and Kubo–Greenwood σ_xx from eigenstates; Středa; Fukui–Hatsugai–Suzuki Chern number over twisted boundary conditions (`chern_twist_all`: all gaps from one diagonalisation per twist point); TKNN Diophantine solver |
| `src/tr-kubo/kpm.jl` | KPM: DOS / integrated DOS; Kubo–Greenwood σ_xx (BLAS-3 blocked, several orders M at once); Kubo–Bastin σ_αβ(μ,T) (memory-blocked moments) |
| `src/tr-kubo/transfer.jl` | transfer-matrix (MacKinnon–Kramer) smallest Lyapunov exponent on cylinders with uniform + random flux + scalar disorder |
| `src/tr-kubo/convert.jl` | σ ↔ ρ (dictionary signs) |
| `src/tr-kubo/routeb.jl` | Route-B driver (HLR mapping, CF lattice from a δn map, chemical potential from the CF density, σ_CF, ρ = ρ_CF + ρ_CS) |
| `src/tr-kubo/io.jl` | CSV writer with parameter header and commit |
| `src/tr-kubo/scripts/*.jl` | production runs: `iqhe.jl` (R1), `sxx_peak.jl` (R2), `fss.jl` (R3), `rmf.jl` (R4 and the Born calibration), `routeb_demo.jl` (synthetic Route-B demo), `routeb_map.jl` + `routeb_maps.sh` (Route B on a `dis-screening` run directory: `nu.csv` + `sidecar.toml`) |
| `src/tr-kubo/scripts/*.py` | analysis (`.venv`): `iqhe_summary.py` (plateau table), `sxxpeak_summary.py` (σ_xx at fixed E_c), `fss_fit.py` (FSS variant grid → `fss_fit.json`), `plots.py` (all PNGs) |
| `test/tr-kubo/runtests.jl` | tests (below) |

### Formulas implemented (derivations)

**Kubo σ_xy from eigenstates.** Static first-order response to H' = −qE y with j_x = q v_x/Ω and
⟨m|y|n⟩ = −i⟨m|v_y|n⟩/(E_m−E_n) (from v_y = i[H,y], ħ = 1):
δ|n⟩ = −qE Σ_m |m⟩ i⟨m|v_y|n⟩/(E_m−E_n)², so
σ_xy = j_x/E_y = (2q²/Ω) Σ_n f_n Σ_{m≠n} Im(⟨n|v_x|m⟩⟨m|v_y|n⟩)/(E_n−E_m)²,
i.e. σ_xy/(e²/h) = +(4π/Ω) Σ f_n Im(X_nm Y_mn)/(E_n−E_m)² (pairs within the occupied set cancel).
The sign is checked independently against the Středa formula (thermodynamic, no current operator).
(A first implementation copied the TKNN-form prefactor iΣ[X_nm Y_mn − Y_nm X_mn] and had the opposite
sign; the Středa test caught it — recorded here as a lesson.)

**Kubo–Greenwood σ_xx.** σ_xx = (πħe²/Ω) Tr[v_x δ(E−H) v_x δ(E−H)] → σ_xx/(e²/h) = (2π²/Ω) Tr[…]
(ħ = 1). KPM: δ(E−H) = Σ_m (2−δ_m0) g_m cos(mθ) T_m(H̃)/(π a_s sin θ), E = b + a_s cos θ, Jackson
kernel g_m (Weiße et al. 2006, refs/weisse-2005-the-kernel-cond-mat-0504627, Sec. II.C, Eq. (71)).
Per random-phase vector r: u = δ(E−H) r, w = δ(E−H) v_x r, contribution ⟨w|v_x|u⟩.
Consistency check of the normalisation: for a clean band with Lorentzian δ_η, σ = πν⟨v_x²⟩/η, which
is the Einstein/Drude σ = 2πν⟨v_x²⟩τ (e²/h, ħ = 1) with 1/τ = 2η — the correct relation between a
Lorentzian half-width and the lifetime.

**Kubo–Bastin σ_αβ(μ,T)** (García, Covaci, Rappoport 2015, refs/garcia-2015-kubo-bastin-kpm-1410.8140,
Eqs. (1)–(5)). Re-derived here from Eq. (1) with H̃ = (H−b)/a_s: δ(ε−H) = δ(ε̃−H̃)/a_s,
dG/dε = a_s⁻² dG̃/dε̃, d/dε̃[e^{±imθ}/sin θ] = e^{±imθ}(cos θ ∓ i m sin θ)/sin³θ, which gives
σ_αβ/(e²/h) = (8/(Ω a_s²)) ∫dε̃ f(ε̃)(1−ε̃²)⁻² Σ_mn Γ_mn(ε̃) μ_mn,
Γ_mn = T_m(ε̃) e^{inθ}(ε̃ − i n sin θ) + e^{−imθ}(ε̃ + i m sin θ) T_n(ε̃),
μ_mn = g̃_m g̃_n Tr[v_α T_m(H̃) v_β T_n(H̃)], g̃_m = g_m/(1+δ_m0).
This agrees with García Eq. (4)–(5) (their 4/ΔE² = 1/a_s²). Sign and normalisation verified against
ED Kubo and Středa (tests). The integral runs over the Gershgorin spectral range only (the exact
integrand vanishes outside the spectrum; the (1−ε̃²)⁻² factor amplifies kernel tails near ±1).
Bastin σ_xx at T = 0 requires a Fermi-sea cancellation and is noisy with a stochastic trace (trial
runs: |σ_xx| ≈ 0.03–0.3 in spectral gaps); production σ_xx therefore uses Greenwood (Fermi-surface
only), σ_xy uses Bastin.

**Středa.** σ_xy = ∂ρ_charge/∂B|_μ = q ∂n/∂B|_μ for μ in a spectral gap. On the torus φ = N_φ/Ω, so
σ_xy/(e²/h) = qsign·[N_<(N_φ+1) − N_<(N_φ)] at fixed μ.

**Twist Chern number.** C of the Slater determinant of the lowest N_occ states over the twist torus,
Fukui–Hatsugai–Suzuki link variables U_μ = det Ψ(k)†Ψ(k+μ̂)/|…|; equals the twist-averaged Kubo
σ_xy in a (mobility) gap (Niu–Thouless–Wu; refs/niu-1985-twists). With our conventions
σ_xy/(e²/h) = C (sign fixed by agreement with Středa in the tests, not by a separate derivation).

**TKNN.** For flux p/q per plaquette (tight-binding limit), the r-th gap carries t_r with
r = s_r q + t_r p, |t_r| ≤ q/2 (Thouless et al. 1982, refs/thouless-1982-tknn, Eq. (9) and the
tight-binding paragraph on p. 408: "t is given by Eq. (9), but now s is unconstrained and t must lie
between −q/2 and +q/2"). For charge −e and B > 0: σ_xy = −t_r e²/h (dictionary sign).

**Transfer matrix.** Cylinder, gauge θ_x = 0, θ_y[x,y] = 2π qsign Σ_{x'<x} φ[x',y];
ψ_{x+1} = (H_x − E)ψ_x − ψ_{x−1}; M vectors propagated, QR every 8 slices; γ_min from the last
column of R (QR keeps the ordering); λ_M = 1/γ_min; error from 20 block averages.

**σ ↔ ρ.** ρ = σ⁻¹ (full 2×2); for isotropic tensors ρ_xx = σ_xx/(σ_xx²+σ_xy²),
ρ_xy = −σ_xy/(σ_xx²+σ_xy²) (dictionary, Transport). Plateau σ_xy = −ν e²/h ↔ ρ_xy = +h/(νe²).

## How it was checked

### Tests (`test/tr-kubo/runtests.jl`; all pass, 87 assertions)

Run: `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/tr-kubo/runtests.jl`.
Wall time: 2m16s (first full run) to ~4 min on the shared laptop at load average 25–90; the CPU time
is ≈ 1m50s–3m30s. **This is above the ~2 min target under the present machine load**; the dominant
items are the exact-trace KPM test and the Route-B clean test (see Unresolved).

| Test | Compares | Against | Tolerance / result |
|---|---|---|---|
| gauge | counter-clockwise plaquette phase vs −2πφ for a random flux map (12×10 torus, total flux 7) and on an open-x cylinder; Hermiticity of H, v_x, v_y; non-integer total flux rejected | exact | < 1e−10 (passes) |
| clean Hofstadter, φ = 1/5, 2/7, 3/8 | twist Chern number of every gap (FHS, L = 2q, 8×8 twist grid) and Středa (p = 1, L = 2q) | −t_r from the TKNN Diophantine equation (Thouless et al. 1982, Eq. (9), tight-binding limit) | exact integers, all gaps (even-q central gap skipped); |C − round(C)| < 1e−8. Note: a 4×4 or 6×6 twist grid on L = q gives wrong integers in gaps of width ~0.02 t (FHS needs plaquette Berry flux < π); recorded in scratch/tr-kubo/t3.jl |
| ED Kubo vs Středa vs twist Chern (15×15, φ = 1/5, white disorder W = 0.6) | Kubo σ_xy (eigenstates, fixed twist) in the gap above the lowest band | Středa = −1, Chern = −1 | |σ_xy + 1| < 0.02 (passes). This test fixed the sign of the Kubo formula (see Formulas). |
| KPM Bastin vs ED (12×12, φ = 1/6, W = 0.5, exact trace, M = 256) | σ_xy at μ = −2.5 (gap) and −1.0 (band) | ED Kubo | < 0.06 (passes; e.g. −1.0075 vs −1.0026 in the gap) |
| KPM Bastin moments, blocked vs unblocked | moment matrices | each other | < 1e−10 |
| Bastin σ_xx vs Greenwood σ_xx | energy-integrated σ_xx over [−3.9, −0.5] t | each other (both exact trace) | 5 % (passes) |
| finite-T Bastin | σ_xy(μ, T = 0.05) | ∫dE(−∂f/∂E)σ_xy(E, 0) | < 0.01 (passes) |
| lattice → continuum LLs | mean energies of LL0, LL1 at φ = 1/16, 1/32 (dense ED); exactly N_φ states per Landau band | E_n = −4t + 4πtφ(n+½) | relative error/ħω_c: 0.12 (φ = 1/16) → 0.06 (φ = 1/32), ratio < 0.6 (linear in φ) |
| KPM DOS | integrated DOS up to the LL0–LL1 gap, 100×100, φ = 1/20 | exactly φ states per site | < 2e−3 |
| Gaussian-correlated disorder | sample variance; correlation at distances 2, 4, 8 a (ξ = 4) | σ_V² exactly; exp(−r²/2ξ²) | 1e−10; 0.05 |
| transfer matrix, clean | γ_min at E = 5, M = 8, B = 0 | min_k arccosh(|E + 2cos k|/2) | < 1e−3 |
| transfer matrix, 1D Anderson | γ at E = 1, W = 0.4, 4×10⁵ sites | weak-disorder (second-order) result γ = W²/(96(1 − E²/4)) | 8 % (passes). The formula is the standard Born result for the box distribution (⟨V²⟩ = W²/12, γ = ⟨V²⟩/(8 sin²k), E = −2cos k); it is not taken from a local reference — flagged. |
| conversions | ρ ↔ σ for σ_xx = 0.3, σ_xy = −2 | dictionary formulas | exact |
| Route B, clean | δn = 0 at ν = 1/3, 2/5 (40×40 CF lattice, φ* = 1/20, R = 16) | σ_CF,xy = −p; ρ_xy = 1/ν h/e²; ρ_xx = 0 | 0.05p; 5 %; 0.02 (passes) |

### Recorded calibration runs

- **B = 0, white scalar disorder, Born/Drude** (`runs/tr-kubo/born_scalar_L128.csv`, light run,
  `scripts/rmf.jl scalar 128 2048 2`): k_F = 0.8/a (E_F = −2 − 2cos k_F), σ_Born = k_F²τ with
  1/τ = 2πν₀⟨V²⟩ = W²/24 (ν₀ = 1/(4π) per site, continuum m = 1/(2t)):

  | W (t) | σ_Kubo (e²/h) | σ_Born |
  |---|---|---|
  | 1.0 | 15.25 ± 0.60 | 15.36 |
  | 1.5 | 5.15 ± 0.78 | 6.83 |
  | 2.0 | 3.35 ± 0.76 | 3.84 |

  Agreement within ≈ 2 standard errors; the systematically lower Kubo values at stronger disorder
  are of the size of a weak-localisation correction (orthogonal class at B = 0), not checked further.
  (A first attempt used E_F = −4cos k_F, i.e. the wrong k_F, and showed a spurious factor ≈ 2; the
  KPM Greenwood value agreed with dense ED Kubo–Greenwood on the same 40×40 sample, 5.13 vs 5.16, so the
  engine was not at fault.)

## Results

All runs: square lattice, φ = 1/16 (ℓ_B = 1.596 a, continuum ħω_c = 0.785 t), unless stated.
Disorder models used throughout: **short-range** = white box W = 1.2 t (SCBA-scale broadening
Γ ≈ 0.17 t ≈ 0.22 ħω_c); **long-range** = Gaussian-correlated, σ_V = 0.17 t, ξ = 2ℓ_B = 3.19 a.

### R1. Integer quantum Hall plateaus and σ_xx peaks (`runs/tr-kubo/iqhe_{short,long}_L256_M1024.{csv,png}`)

256×256 torus (N_φ = 4096), KPM M = 1024, R = 4 vectors × S = 2 realisations; σ_xy Kubo–Bastin,
σ_xx Kubo–Greenwood; T = 0, 0.02ħω_c, 0.05ħω_c (Fermi function only, H4). Heavy job
`tr-kubo-iqhe` (871 s). Gaps identified as contiguous energy windows with DOS below a threshold
(`scripts/iqhe_summary.py`; 0.005/t/site short, 0.03 long):

| gap above band | short-range σ_xy (mean; range) | max |σ_xx| in gap | long-range σ_xy (mean; range) | max |σ_xx| in gap |
|---|---|---|---|---|
| 0 | −1.0001 [−1.0051, −0.9997] | 0.003 | −0.9999 [−1.0090, −0.9889] | 0.012 |
| 1 | −1.9867 [−1.9909, −1.9861] | 0.003 | −2.0219 [−2.0331, −1.9815] | 0.023 |
| 2 | −3.0184 [−3.0190, −3.0134] | 0.002 | −3.0331 [−3.0494, −3.0170] | 0.048 |
| 3 | −4.0374 [−4.0383, −4.0359] | 0.001 | −4.0194 [−4.0417, −3.9885] | 0.024 |
| 4 | −5.0290 [−5.0309, −5.0219] | 0.001 | — | — |

σ_xy is quantised at −n e²/h (dictionary sign: ρ_xy = +h/(ne²)) to ≤ 1.3 % (short) and ≤ 1.1 %
(long) at this M, R, S; the deviation grows with n (KPM truncation and stochastic trace, H3; García et
al. report the same need for more moments at higher LLs). σ_xx peaks at the band centres (T = 0):

| band n | short σ_xx peak (T=0 / 0.02ħω_c / 0.05ħω_c) | long σ_xx peak (same) |
|---|---|---|
| 0 | 0.485 / 0.389 / 0.291 | 0.515 / 0.367 / 0.298 |
| 1 | 1.376 / 1.185 / 0.937 | 0.454 / 0.295 / 0.242 |
| 2 | 1.953 / 1.705 / 1.420 | 0.310 / 0.220 / 0.189 |
| 3 | 2.665 / 2.326 / 1.920 | 0.288 / 0.214 / 0.151 |
| 4 | 3.532 / 3.082 / 2.535 | — |

These are finite-resolution values (Jackson Gaussian width σ_E = π a_s √(1−x²)/M ≈ 9.2 t/M ≈ 0.009 t at LL0 for M = 1024; Weiße et al. Sec. II.C.3), not
converged critical conductivities (see R2). The short-range peaks grow with n; the long-range ones
do not. The finite-T curves are Fermi-smeared phase-coherent results (H4): they are NOT a model of the
measured temperature dependence of plateau transitions.

### R2. σ_xx at the centre of the lowest Landau band (`runs/tr-kubo/sxxpeak_*`)

(being filled)

## Route B (driver and synthetic demo)

**Mapping implemented** (`src/tr-kubo/routeb.jl`), following HLR (refs/halperin-1993-half-filled) now;
to be reconciled with `th-cf-transport` when that node is written (its current file is a statement
skeleton, consistent with what is used here: B* = B − 2pΦ0 n(r), (ρ_CS)_xy = 2p R_K).

1. Input: a density-fluctuation map δn(r) (m⁻²) on a periodic square box of side L_box, the mean
   density n̄, the applied field B, s = number of flux-quantum pairs attached (s = 1 for
   ν = p/(2p+1)), CF mass m_CF, temperature T, optional residual scalar potential map (meV).
2. CF field: B*(r) = B − 2sΦ0 (n̄ + δn(r)) (HLR Eq. (2.11), φ̃ = 2s). CF charge −e, CF density = n(r).
   At ν = p/(2sp+1) the mean CF field B*_0 = n̄Φ0/p > 0 and the CFs fill p Landau levels.
3. Lattice: a ≈ `a_target`, L = round(L_box/a); flux per plaquette φ*(r) = B*(r)a²/Φ0 from the map
   resampled (bilinear, periodic) onto the lattice; the total flux is rounded to an integer (torus
   quantisation) by a uniform shift, recorded as `dB_round` (|ΔB| = Φ0/L_box² ≈ 4 mT for 1 μm).
   Hopping t = ħ²/(2 m_CF a²).
4. CF chemical potential from the CF density per site n̄a² (KPM integrated DOS; at T > 0 from
   ∫ρ f = n̄a²).
5. σ_CF: xy by Kubo–Bastin with the Fermi function; xx and yy by Kubo–Greenwood convolved with −∂f/∂E.
6. ρ_CF = σ_CF⁻¹; electron ρ = ρ_CF + ρ_CS, (ρ_CS)_xy = −(ρ_CS)_yx = 2s h/e² (HLR App. B, Eqs. (B9),
   (B11), with ρ_CS = (2πφ̃/e²)[[0,1],[−1,0]] in units ħ = 1 for electron charge −e). Sign check: clean,
   ρ_CF,xy = B*/(n e) ⇒ ρ_xy = (B* + 2sΦ0 n)/(n e) = B/(n e), the dictionary Drude sign.

Hypotheses (Route B only):
- **HB1 (CF mass).** m_CF is a modelled input (not derived here); it sets t and hence how T and any
  scalar potential compare with ħω_c*. At T → 0 with no scalar potential σ_CF does not depend on m_CF.
- **HB2 (residual scalar potential).** Default zero: the CFs see only the random field δB*. A map can be
  supplied. Which scalar potential CFs see is for `th-cf-transport`.
- **HB3 (mean field).** Non-interacting CFs in a static B*(r); gauge-field fluctuations beyond the static
  δB* (which give e.g. the HLR mass renormalisation and the finite-T scattering) are not included.
- **HB4** = H4 (Fermi smearing only, full phase coherence over the box).
- **HB5 (isotropy of the off-diagonal part).** σ_yx = −σ_xy is assumed (only σ_xy is computed);
  σ_xx and σ_yy are both computed.

Checks: test "Route B, clean" — δn = 0 at ν = 1/3 and 2/5 gives σ_CF,xy = −p (within the
stochastic-trace error 0.05p), ρ_xy = 1/ν within 5 %, ρ_xx < 0.02 h/e².

### Route-B demo on a SYNTHETIC density map (`runs/tr-kubo/routeb_demo_synthetic.{csv,png}`)

**Status: synthetic input, modelled CF parameters. This is a demonstration that the chain runs end to
end, not a prediction for any sample.** Heavy job `tr-kubo-routeb-demo` (885 s),
`scripts/routeb_demo.jl 21 1024 2`.

Input: one Gaussian-correlated density map (seed 2026), n̄ = 1.0×10¹⁵ m⁻², rms δn/n̄ = 5 %,
correlation length 60 nm, periodic box 1 μm. So the rms CF field is δB*_rms = 2Φ0 δn_rms = 0.41 T,
independent of B. CF lattice 167×167, a = 5.99 nm, m_CF = 1.0 m_e (HB1, modelled), so
t = 1.06 meV. T = 0.3 K. No residual scalar potential (HB2). KPM M = 1024, R = 2 vectors. ν = 0.28 … 0.48
in steps of 0.01 (B = 14.8 … 8.6 T). Each point uses its own random vectors but the same map.

| ν | B (T) | B*_mean (T) | σ_CF,xx, σ_CF,yy | σ_CF,xy | ρ_xx | ρ_xy (h/e²) | 1/ν |
|---|---|---|---|---|---|---|---|
| 0.28 | 14.77 | 6.50 | 0.045, 0.016 | −0.649 | 0.039 | 3.537 | 3.571 |
| 0.33 | 12.53 | 4.26 | −0.000, 0.004 | −0.997 | 0.004 | 3.003 | 3.030 |
| 0.36 | 11.49 | 3.22 | 0.021, 0.122 | −1.358 | 0.066 | 2.735 | 2.778 |
| 0.40 | 10.34 | 2.07 | 0.220, 0.277 | −1.834 | 0.081 | 2.536 | 2.500 |
| 0.43 | 9.62 | 1.35 | 0.369, 0.490 | −3.012 | 0.053 | 2.326 | 2.326 |
| 0.48 | 8.62 | 0.34 | 6.04, 4.80 | −9.976 | 0.037 | 2.078 | 2.083 |

(All 21 rows are in the CSV.) What the run shows, and what it does not:
- ρ_xy tracks the classical value B/(n̄e) = 1/ν within ≈ 2 % everywhere, as it must when
  ρ_CS dominates. Near ν = 1/3 (σ_CF,xy = −0.997 ≈ −1, σ_CF,xx ≈ 0) it is 3.003. On 0.39–0.40 it is flat
  at 2.535 ± 0.001, close to the 2/5 value 2.5. **These are not resolved FQH plateaus.** The ν grid is coarse (0.01).
  The stochastic error of σ_CF,xy at R = 2 is ≈ 0.1 (test calibration: ≈ 0.2/√R at N = 1600; smaller here at N ≈ 2.8×10⁴, not
  measured). There is one map, and the flux-rounding shift ΔB_round ≤ 1.8 mT is negligible.
- **ρ_xx is not resolved.** It scatters between −0.044 and +0.081 h/e². Negative values are
  unphysical and show the stochastic-trace error of the Greenwood σ_CF,xx at R = 2. No statement about
  ρ_xx minima or maxima can be made from this run. Resolving ρ_xx at the 0.01 h/e² level needs larger R
  and several maps (not done).
- At small B* (ν → 1/2) the CFs are metallic (σ_CF,xx = 6.0 at ν = 0.48). |σ_CF,xy| = 9.98 is below the
  clean value p = ν/(1−2ν) = 12. This is consistent with the Drude form σ_xx = p ω_cτ/(1+(ω_cτ)²),
  |σ_xy| = p (ω_cτ)²/(1+(ω_cτ)²). With ω_cτ = |σ_xy|/σ̄_xx = 1.84 (σ̄_xx = 5.42, the xx/yy mean) it gives
  |σ_xy| = 9.3 and σ_xx = 5.0. This is an internal consistency check only, not a test against a reference.
  The xx/yy difference (6.04 vs 4.80) comes from one map plus the stochastic error.

### Route B on the dis-screening demo maps (`runs/tr-kubo/routeb_map_*.csv`)

(see below if the queued job `tr-kubo-routeb-maps` completed)

### R3. Localisation length and finite-size scaling (`runs/tr-kubo/fss_M*.csv`, `fss_Lambda.png`, `fss_fit.json`)

Transfer matrix on cylinders of circumference M = 16, 24, 32, 48, 64 (heavy job `tr-kubo-fss-a`,
3155 s, 10 threads), same short-range model (φ = 1/16, W = 1.2 t), 10 energies E ∈ [−3.74, −3.56] t,
lengths 2M/ε² with ε = 1 % (3.2×10⁵ … 1.28×10⁶ slices); block standard errors δΛ/Λ ≈ 0.3–0.9 %.
M/ℓ_B = 10 … 40. Λ = λ_M/M at the band centre:

| M | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|
| max_E Λ | 0.958 | 0.989 | 1.009 | 1.043 | 1.041 |
| Λ at E = −3.74 t | 0.343 | 0.270 | 0.224 | 0.166 | 0.132 |

Λ decreases with M off the centre (localised) and is ≈ size-independent near E_c ≈ −3.643 t (the
critical energy of LL0 for this disorder, shifted by the lattice and disorder from the continuum
value −3.607 t). The slow drift of the peak value (0.96 → 1.04) shows corrections to scaling at these
widths.

FSS fits (`scripts/fss_fit.py`: ln Λ = polynomial of order 2/4/6 in u = (E−E_c)M^{1/ν}, energy
windows ±0.05/0.07/0.10 t, smallest width 16/24/32, with and without a leading irrelevant term
M^{−y}(c₀ + c₁u)):
- **Without** irrelevant corrections no fit is statistically acceptable (χ²/dof = 10 … 175); ν ranges
  over 2.44 … 3.8 depending on the window and order.
- **With** the irrelevant term, 9 of 27 variants have χ²/dof < 3 (all on narrow windows); they give
  ν = 2.09 … 2.29 (median 2.22), E_c = −3.633 … −3.641 t.
- Literature: ν = 2.593 [2.587, 2.598] (Slevin & Ohtsuki 2009, refs/slevin-2009-qh-exponent-0905.1163,
  Eq. (2), Chalker–Coddington network with irrelevant corrections); the same paper lists earlier
  smaller-size values 2.34 ± 0.04 (Huckestein–Kramer) and 2.37 ± 0.02 (Cain et al.).

**Verdict: ν is not determined by this node.** At widths up to 64 a (40 ℓ_B) the data do not fix ν
within better than ≈ ±0.3, and the fits that are statistically acceptable lie below 2.59. This is
what the laptop reached in one ≈ 1 h job; widths 96 and 128 are queued (R3b, below if completed).

## Unresolved / failed

1. **Critical exponent ν not determined.** See R3: plain one-parameter fits are not statistically
   acceptable; fits with an irrelevant correction are acceptable only on narrow windows and give ν
   below the Slevin–Ohtsuki value. Widths reached: see R3. This is far from a converged exponent.
2. **Critical σ_xx not converged.** The KPM Greenwood σ_xx at the LL0 centre grows slowly as the
   energy resolution is refined (R2), consistent with an approach to the published 0.58 ± 0.03 from
   below, but the stochastic error grows with M and the η → 0 / L → ∞ extrapolation was not done.
3. **Finite temperature is Fermi smearing only (H4).** No dephasing length, no inelastic or
   hopping transport; the engine cannot produce the measured T-scaling of transitions or activated
   ρ_xx without an added model (e.g. a dephasing length L_φ(T) used as the system size).
4. **Route B is a modelled chain** (HB1–HB5). The CF mass, the residual scalar potential and the
   gauge-field fluctuations are not derived here; `th-cf-transport` is still a skeleton.
5. **Test-suite time** is ≈ 3.5 min wall at machine load ≈ 40 (target ~2 min); CPU time is lower.
   The slow items are the exact-trace KPM comparison and the Route-B clean test.
6. **Lattice discretisation (H1)** shifts LL energies by ≈ 0.12 ħω_c at φ = 1/16 (used in all runs):
   acceptable for checks of universal quantities, but Route-B runs that compare energies (T, scalar
   potential) with ħω_c* need φ* ≲ 1/32 or a correction.
7. **Středa vs Kubo–Bastin** was checked in spectral gaps of small systems (tests, exact integers) only,
   not in the mobility gaps of the large disordered runs (there the Středa formula needs the full
   Středa decomposition; not done).

## Proposed dictionary entries

- **Lattice flux.** For tight-binding models: lattice constant a, hopping t, flux per plaquette
  φ = Ba²/Φ0 (signed along +z); Peierls amplitude −t exp(iθ_ij), θ_ij = (q/ħ)∫_j^i A·dl with q = −e,
  so the counter-clockwise plaquette phase is −2πφ. Continuum limit m = ħ²/(2ta²), ħω_c = 4πtφ,
  ℓ_B = a/√(2πφ).
- **Kubo sign.** σ_xy ≡ j_x/E_y; for non-interacting states
  σ_xy = (2q²/Ω) Σ_n f_n Σ_{m≠n} Im(⟨n|v_x|m⟩⟨m|v_y|n⟩)/(E_n−E_m)² (ħ = 1), equivalently
  σ_xy = ∂ρ_charge/∂B|_μ in a gap (Středa). With q = −e, B > 0 a filled LL gives σ_xy = −e²/h.
- **Composite-fermion field and resistivity rule** (shared with `th-cf-transport`):
  B*(r) = B − 2sΦ0 n(r) (2s attached flux quanta), CF charge −e,
  ρ = ρ_CF + ρ_CS, (ρ_CS)_xy = −(ρ_CS)_yx = 2s R_K.
- **Localisation-length exponent and critical conductivity.** ξ(E) ∝ |E − E_c|^{−ν}; quasi-1D length
  λ_M on a cylinder of circumference M; Λ = λ_M/M. σ_xx^c = critical longitudinal conductivity at a
  plateau transition (Kubo, L → ∞ then broadening → 0), in e²/h.

## References fetched

- `refs/garcia-2015-kubo-bastin-kpm-1410.8140/` — J. H. García, L. Covaci, T. G. Rappoport, PRL 114, 116602 (2015), arXiv:1410.8140 (PDF + pdftotext). Used: Eqs. (1)–(5).
- `refs/schweitzer-2005-critical-conductivity-cond-mat-0511010/` — L. Schweitzer, P. Markoš, PRL 95, 256805 (2005), arXiv:cond-mat/0511010. Used: abstract and Eq. (2): σ_xx^c = (0.58 ± 0.03) e²/h (Kubo, lowest LL, extrapolated), g_c = 0.60 ± 0.02; earlier values quoted there: 0.54 (white noise, their Ref. [13]), 0.55 ± 0.05 (correlated potentials, Ref. [10]), 0.506 ± 0.01 (TB two-terminal, Ref. [18]).
- `refs/huckestein-1995-scaling-iqhe-cond-mat-9501106/` — B. Huckestein, RMP 67, 357 (1995), arXiv:cond-mat/9501106 (review; context for scaling).
- Already present and used: `refs/weisse-2005-the-kernel-cond-mat-0504627` (KPM), `refs/thouless-1982-tknn` (Eq. (9)), `refs/halperin-1993-half-filled` (Eq. (2.11), App. B Eqs. (B9), (B11)), `refs/evers-1999-random-field-cond-mat-9901070` (Eqs. (1), (2) and the Born τ_tr in Sec. II.A), `refs/slevin-2009-qh-exponent-0905.1163` (ν), `refs/codata-2018-constants` (h, e, k_B, m_e).
