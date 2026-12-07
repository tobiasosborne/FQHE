# cl-gaps — thermodynamic-limit energies and charge gaps; energy function μ(ν) for T-A

Status: **draft** (worker Opus 5.5; not reviewed). Nothing here is established.

## Statement

For target T-A (`csathy-711`, n = 1.01e11 cm⁻², 49 nm well, 2–8 T, i.e. ν̄ = 2.09 … 0.52) this node
delivers

1. thermodynamic-limit charge gaps Δ_c (dictionary "Charge gap", th-gaps estimator Eq. thgaps-ed) and
   ground-state energies per particle ε for the spin-polarised lowest-LL Jain states 1/3, 2/5, 3/7
   and their particle–hole (PH) conjugates 2/3, 3/5, 4/7, from sphere ED, at zero thickness and in an
   infinite square well of width w = 2, 3, 4, 5, 6 ℓ_B; every value with an extrapolation error bar,
   and the spread between estimators / codes / methods as separate columns;
2. the same at the sample's parameters (w = 49 nm → w/ℓ_B = 2.70 … 5.40 over 2–8 T), with a first-order
   Landau-level-mixing estimate used as an error band (not as a correction; see "LL mixing");
3. energy-function tables μ(ν) in dis-screening format v1 at 13 fields 2.0, 2.5, …, 8.0 T, each as a
   central table and ±σ tables, all loading with `load_energy_function(strict=true)`.

**What this is not.** It is a *modelled* clean energy function: polarised spin (hypothesis H-spin),
infinite-square-well envelope without self-consistent Hartree (sheet H_envelope), κ = 0 central
values while the sample has κ = 0.89 … 1.78, integer jumps from Hartree–Fock-level single-particle
arguments (labelled), and no fractions beyond 3/7 (4/9, 5/9, 6/11, 7/11, 4/5, 5/7 are absent).

## Format agreement with dis-screening (v1)

Agreed as proposed in `nodes/dis-screening.md` ("Energy-function file format v1"), no change needed.
Used optional keys: `B_T`, `form_factor`, `spin`, `jump_convention`, column `mu_err`. Extra header keys
(allowed by the loader): `variant` (central/plus/minus), `kappa`, `EZ_EC`, `hwc_EC`, `nu_bar`, `box`.
One request to dis-screening / int-first-trace: the table box is ν ∈ [0, 2.5]; check after each solve
that no cell is pinned at a box end.


## What was built

| Path | Content |
|---|---|
| `src/cl-gaps/cl-gaps.jl` | module `ClGaps`: readers (cl-ed-sphere raw, cl-ed-sphere-b benchmark, own ED rows), th-gaps triplet assembly and estimator, odd-N estimator for p = 2, extrapolation model set, exchange integrals X_nn'(w), PH relations, μ(ν) table construction |
| `src/cl-gaps/run_ed.jl` | ED driver (includes cl-ed-sphere's module, not edited): th-gaps triplets at a square-well width, with first-order LL-mixing expectation values |
| `src/cl-gaps/analyse.jl` | per-fraction, per-width thermodynamic limits (`thermo`), `runs/cl-gaps/thermo.csv` |
| `src/cl-gaps/build_tables.jl` | per-width summary `runs/cl-gaps/gaps_by_width.csv`; per-field inputs `runs/cl-gaps/T-A/fractions.csv`; the 39 tables `runs/cl-gaps/T-A/mu_B<B>T_{central,plus,minus}.csv`; `runs/cl-gaps/T-A/sidecar.toml` |
| `test/cl-gaps/runtests.jl` | tests below |
| `runs/cl-gaps/ed/ed_nu*_w*.csv` | own ED rows (energies, rescaled b, LL-mixing d1, L, dim) |

## Method

**Estimator.** Charge gap: th-gaps Eq. (thgaps-ed), δ̂_c = b(H) + b(P) − 2b(C) − A_z(N_H) − A_z(N_P),
b = c·E with c = √(Fν/N) (fixed-density rescaling, th-gaps Eq. thgaps-units), A_z = −z²√(ν/2N),
z = 1/D, with the centred triplets of th-gaps Eq. (thgaps-triplet), each defect count checked by
n_def = p(F+S) − DN in code. For p = 2 the second estimator of th-gaps ⟨2⟩1 (H and P at the same odd
N, parent energy N·ε(N) interpolated linearly in 1/N between the neighbouring parents) is also formed;
for 2/5 it is the central one (four sizes at zero width, three at w > 0, versus three centred
triplets), and the centred-triplet value is kept as `other_estimator`. ε = b(C)/N.

**Extrapolation (N → ∞ in 1/N).** Model set: ≥ 4 sizes: quadratic on all (central), linear on the
largest three, linear on all, quadratic on the largest four; 3 sizes: linear (central), quadratic
through all three, linear through the largest two; 2 sizes: line through both, σ = the whole
extrapolation distance. σ_ext = largest deviation of an alternative from the central value. This is
a model spread, not a statistical error, and with three sizes it is dominated by the exact quadratic
(e.g. 3/7: ±0.027 on 0.035).

**Thickness.** Infinite square well of width w (sheet `modelled.H_envelope`: no self-consistent
Hartree; at n = 1.01e11 cm⁻² in 49 nm the sheet itself states E_1 ≈ 2.3 meV and E_F ≈ 3.6 meV, so the
real envelope is not this one). At fixed physical width each sphere sector uses w_F = w·c(N,F) in its
own ℓ_F (th-gaps ⟨1⟩3). Chord prescription of cl-ed-sphere (its H1). Grid w/ℓ_B = 0, 2.5, 4.0, 5.5 with
a common size set at every width (1/3: N = 4…9; 2/5: centred N0 = 4…10, odd N = 5, 7, 9; 3/7:
N0 = 6, 9, 12); per field, quadratic interpolation in w through the three nearest grid points,
σ_interp = |quadratic − linear|.

**Particle–hole.** For two-body LLL interactions (κ = 0) PH is exact: e(1−ν) = e(ν) + (1−2ν)ε₁
(e = νε per flux quantum, ε₁ = −X₀₀/2 the filled-level energy per particle with background), hence
μ(1−ν) = 2ε₁ − μ(ν) and equal jumps Δ_μ(1−ν) = Δ_μ(ν) (D is the same). The conjugates 2/3, 3/5, 4/7 are
taken from 1/3, 2/5, 3/7 by this identity; the direct reverse-flux sphere sequence of 2/3 (cl-ed-sphere
raw, zero width) is a second finite-size route to the same limits, and its discrepancy is carried as
`spread_PH_direct` (relative value at w = 0 applied at every width).

**LL mixing (error band only).** First-order expectation values ⟨ψ|Σ_m D_m Π_m + Σ_M W_M P_M|ψ⟩ in
the ED eigenstates at each width, with th-llmixing's zero-width planar coefficients
(`runs/xv-llmix-ed/planar-coefficients.csv`), plane-mapped onto the sphere (V_L := D_{2l−L},
three-body V3 at L = 3l − M), pair m ≤ 9, three-body only for the non-degenerate M = 3, 5, 6, 7, 8.
**M = 9 (two-dimensional) and M > 9 are omitted**, which drops the whole three-body contribution for
Laughlin-like correlations (every triple of the 1/3 Laughlin state has M ≥ 9). κE_C = E_C²/ħω_c is
independent of B, so the coefficient needs no fixed-density rescaling. Zero-width coefficients at
w/ℓ ≈ 2.7–5.4 overestimate the pair part (ground-truth TL006–TL010: D_1 falls from −0.0328 at w = 0 to
−0.0175 at w = 4ℓ_B; used here only as a check). The band used is σ_LL = 2|κ·dΔ_c/dκ| + κ·σ(dΔ_c/dκ)
(the factor 2 for the omitted three-body part) and **is not applied as a correction**: at
κ = 0.89–1.78 a first-order expansion is uncontrolled (xv-llmix-ed: at κ = 0.75 already 0.0015 /
0.0009 E_C off the linear prediction for 2Q = 6), so the central tables are κ = 0 tables.

**Energy function.** Units E_C at the table's B (ℓ = ℓ_B(B)), constant offset μ(0⁺) = 0.
LLL, ν ∈ [0,1]: breakpoints 0, 1/3, 2/5, 3/7, 1/2, 4/7, 3/5, 2/3, 1. Exact endpoint and symmetry values:
μ(0⁺) = 0 (dilute limit, e ∝ ν^{3/2}), μ(1/2) = ε₁ (PH; ν = 1/2 itself is compressible, no jump),
μ(1⁻) = 2ε₁ = −X₀₀. At each fraction the jump Δ_μ = D·Δ_c (th-gaps; dictionary "Charge gap") is split
symmetrically about c(ν) = ε₁ + g'(ν), g = e − νε₁ fitted as ν(1−ν)(a + bν(1−ν)) through the three
fractions (**hypothesis H-split**: the separate qp/qh assignment of the jump is not computed). Between
two breakpoints a midpoint is inserted whose μ makes ∫μ dν = e(b) − e(a) exactly, so the tables
reproduce the extrapolated energies at every fraction. Between 3/7 and 4/7 the PH point μ(1/2) = ε₁ is
the midpoint and e(1/2) is an output. Slopes between fractions can be negative (negative
compressibility); dis-screening's H4 guard decides whether a table is admissible on a given grid.
ν ∈ (1,2): **hypothesis H-spin** — the added electrons form a polarised minority-spin LLL liquid on
top of the filled majority level; for two-body LLL interactions without LL mixing the inter-level
term is the uniform Hartree term (excluded) and there is no inter-spin exchange, so exactly
μ(1+ν') = E_Z + μ_LLL(ν'). This makes 4/3, 7/5, 10/7, 11/7, 8/5, 5/3 copies of 1/3 … 2/3 with the same
jumps (spin-unpolarised 4/3, 8/5 and spin-reversed quasiparticles are not considered).
ν = 1 jump: X₀₀ + E_Z, the single-spin-flip value (exact in the polarised sector; an **upper bound**
— skyrmions, which lower it, are not computed). ±σ band: ±X₀₀/2, a **modelled** band, not an error bar.
ν = 2 jump: ħω_c − E_Z + X₀₀ − X₀₁ (Hartree–Fock); ±σ band ±(X₀₀ − X₀₁) (the exchange enhancement,
fully uncertain at κ > 1). ν ∈ (2, 2.5]: n = 1 majority-spin uniform Hartree–Fock liquid,
μ = μ(2⁺) − X₁₁(ν − 2): a **model**, no numerics (no fraction of this range lies in 2–8 T).
±σ tables: every fractional jump moved by ±σ_total (floored at 0), integer jumps by their bands,
energies at the fractions unchanged. Column `mu_err`: half the jump uncertainty at jump rows,
σ(Δe)/h at midpoints (informational; the solver ignores it).

## Inputs used (rule 2)

All inputs are outputs of draft nodes, or computed here. Exact files and sha256 values are in
`runs/cl-gaps/T-A/sidecar.toml`. The repo HEAD at build time was 9853163.
- `runs/cl-ed-sphere/raw/nu1_3_N3-10.csv`, `nu2_3_N4-18.csv`, `nu2_5_N4-12.csv`, `nu3_7_N5-13.csv`
  (cl-ed-sphere, draft; **untracked in git at this commit**, identified by sha256): zero-width rows.
- Own ED (`runs/cl-gaps/ed/`) with cl-ed-sphere's code (untracked working copy, included, not edited)
  at w/ℓ = 0, 2.5, 4.0, 5.5, for 1/3, 2/5, 3/7, 2/3, 3/5 and 4/7. At w = 0 these reproduce the raw
  energies to 1e−9 (test 6).
- `runs/xv-llmix-ed/planar-coefficients.csv` (th-llmixing coefficients, as exported by xv-llmix-ed, accepted).
- `data/materials/gaas.toml` (m* = 0.067, ε = 12.35, g* = −0.44) via `DisScreening.load_materials`;
  `data/samples/csathy-711/sheet.toml` via `Sheets.jl` (inputs n, well width only).
- **cl-ed-sphere-b (REJECTED at round 2): a cross-check column only; it determines no value.** Its
  stored rows agree with cl-ed-sphere to ≤ 1e−11 in ε (1/3, 2/5, 3/7, 2/3, all common sizes) and to
  7e−11 in the 1/3 gap estimator (7 sizes). That is agreement of two codes for the same method, not a
  spread between methods.
- Not used, because no outputs exist: cl-cf-mc (job scripts only), cl-dmrg. cl-ed-torus has spectra but no
  charge-gap extraction; it is not used. The other methods below are cited as comparison columns,
  never as inputs.
- Compute: the heavy queue was blocked by a long sp-solver job, so the queued job was withdrawn
  (logged in `runs/logs/heavy-queue.log`). The ED ran as eleven `bin/light` runs of 2.5–4.5 min each
  (2 threads, ≤ 6 GB), about 40 min in total. Logs: `scratch/cl-gaps/light_chunks*.log`.

## How it was checked (`test/cl-gaps/runtests.jl`: 467/467 pass, 55 s, 2 threads, `bin/light`)

| # | Test | Against | Result |
|---|---|---|---|
| 1 | Exact finite-size PH identity on the sphere, E_int(N) − E_int(N_orb−N) = E_full(2N−N_orb)/N_orb | cl-ed-sphere raw 2/3 vs 1/3 rows at equal flux; E_full by ED of the full shell | 23 checks, to 1e−9 |
| 2 | Exchange integrals | X₀₀ = √(π/2), X₀₁ = √(π/2)/2, X₁₁ = 3√(π/2)/4, ε₁ = −√(π/8) (zero width); monotone in w | 1e−10 |
| 3 | Extrapolation model set | exact polynomial data; linear data gives σ = 0 | exact |
| 4 | μ-table bookkeeping | jumps = D·Δ_c at ν and 1−ν; ∫μ dν = e(b) − e(a) on every segment; μ(1/2) = ε₁; μ(1−ν) = 2ε₁ − μ(ν) at every breakpoint; ν = 1 jump X₀₀ + E_Z; ν = 2 jump; minority-spin copy | 1e−12 |
| 5 | Thermodynamic PH | ε(2/3) direct vs from ε(1/3) at w = 0: −0.518527(321) vs −0.518550; Δ_c(2/3) 0.1083(67) vs Δ_c(1/3) 0.0984(30) (within 2σ); ε identity vs direct conjugate sequence at every width and fraction (12 rows, within 2σ, largest offset 5e−4 at 3/7, whose direct 4/7 has two sizes) | pass |
| 6 | Driver vs raw; LL-mixing operator | own w = 0 energies vs cl-ed-sphere raw (1e−9); N = 3 Laughlin d1 = 3 × xv-llmix-ed plane-mapped pair ground slope (non-degenerate triples M ≤ 8 vanish on the M = 9 Laughlin triple) | 1e−9 |
| 7 | Tables | all 78 files load with `load_energy_function(strict=true)`; central and steps jumps = D·Δ_c of `fractions.csv` at ν and 1−ν; minus ≤ central ≤ plus at 1/3; steps variants convex | pass |
| 8 | Ground truth (verified rows; check only) | GT003 Δ_1/3 = 0.1012, GT007 Δ_2/5 = 0.050, GT009 Δ_3/7 = 0.035 (Morf et al. 2002, zero width) | ours 0.0984 ± 0.0030 (N ≤ 10), 0.0490 ± 0.0030 (odd-N, N ≤ 11), 0.0354 ± 0.0269: all within 2σ |

## Results

### Zero width, κ = 0, all available sizes (E_C; `runs/cl-gaps/thermo.csv`, test 8)

| ν | Δ_c | other route (comparison column, not averaged) | ε (per particle) | comparison |
|---|---|---|---|---|
| 1/3 | 0.0984 ± 0.0030 (N = 4…10) | direct 2/3 sequence 0.1083 ± 0.0067; torus fixed-N, xv-ed-torus-b 0.0992 (3 sizes, one dof, moves 0.089–0.105) | −0.41044 ± 0.00030 | Laughlin MC (xv-cheap, variational, N ≤ 128) −0.409741 ± 0.000036 (stat) ± 0.000148 (fit), above ED as required |
| 2/5 | 0.0490 ± 0.0030 (odd N = 5…11) | centred triplets N0 = 6, 8, 10: 0.0470 ± 0.0285; torus fixed-N 0.043 per defect (2 sizes; no error bar) | −0.43274 ± 0.00065 | — |
| 3/7 | 0.0354 ± 0.0269 (N0 = 6, 9, 12) | direct 4/7 (2 sizes) 0.0487 ± 0.0190 | −0.44211 ± 0.00115 | — |
| 2/3 | PH of 1/3 | direct 0.1083 ± 0.0067 | −0.51855 (identity) | direct −0.518527 ± 0.000321 |

### Width dependence (common sizes, κ = 0; `runs/cl-gaps/gaps_by_width.csv`)

| w/ℓ_B | Δ_1/3 | Δ_2/5 | Δ_3/7 | ε_1/3 | (dΔ_1/3/dκ)/Δ_1/3 |
|---|---|---|---|---|---|
| 0 | 0.0977 ± 0.0043 | 0.051 ± 0.020 | 0.035 ± 0.027 | −0.4106 | −0.252 |
| 2.5 | 0.0889 ± 0.0042 | 0.045 ± 0.013 | 0.028 ± 0.028 | −0.3381 | −0.280 |
| 4.0 | 0.0816 ± 0.0039 | 0.040 ± 0.009 | 0.024 ± 0.027 | −0.3056 | −0.306 |
| 5.5 | 0.0750 ± 0.0036 | 0.036 ± 0.007 | 0.020 ± 0.026 | −0.2792 | −0.335 |

### At the sample's parameters (`runs/cl-gaps/T-A/fractions.csv`; Δ_μ = D·Δ_c; σ_total in quadrature)

σ_total combines the extrapolation spread, the w-interpolation, the spread between estimators, the
PH-direct spread and the LL-mixing band.

| B (T) | ν̄ | w/ℓ_B | κ | Δ_1/3 | Δ_2/5 | Δ_3/7 | LL band (1/3) |
|---|---|---|---|---|---|---|---|
| 2.0 | 2.09 | 2.70 | 1.86 | 0.088 ± 0.047 | 0.044 ± 0.029 | 0.028 ± 0.034 | 0.046 |
| 4.0 | 1.04 | 3.82 | 1.32 | 0.082 ± 0.033 | 0.040 ± 0.021 | 0.024 ± 0.032 | 0.033 |
| 6.5 | 0.64 | 4.87 | 1.03 | 0.078 ± 0.026 | 0.037 ± 0.017 | 0.021 ± 0.030 | 0.026 |
| 8.0 | 0.52 | 5.40 | 0.93 | 0.075 ± 0.024 | 0.036 ± 0.015 | 0.020 ± 0.029 | 0.023 |

The same Δ_c applies to the conjugates (2/3, 3/5, 4/7) and, under H-spin, to 4/3, 7/5, 10/7, 5/3,
8/5 and 11/7. The LL band dominates σ_total for 1/3 and 2/5. The extrapolation dominates for 3/7,
whose jump is consistent with zero within 1σ: the minus tables floor it at 0.
Integer jumps in the central tables, in E_C at B: at ν = 1, X₀₀ + E_Z = 0.895 (2 T) … 0.719 (8 T),
an upper bound; at ν = 2, ħω_c − E_Z + X₀₀ − X₀₁ = 1.095 (2 T) … 1.551 (8 T), Hartree–Fock.

### Tables (`runs/cl-gaps/T-A/`)

`mu_B<B>T_<variant>.csv` for B = 2.00, 2.50, …, 8.00 T and six variants:
- `central`, `plus`, `minus`: the full energy function. It reproduces the energies e(ν) at every
  fraction and the jumps D·Δ_c (±σ_total).
- `steps`, `steps_plus`, `steps_minus`: the same jumps with μ flat in between (CSG-type perfect
  screening of compressible regions). They do not reproduce the energies between fractions.

`fractions.csv` gives the per-field inputs. `sidecar.toml` gives parameters, input files with sha256,
and for every table its jumps and its maximal negative slope.

## Interface finding (blocking; for dis-screening and the advisor)

The central tables have **strongly negative compressibility between fractions**: maximal
−dμ/dν = 8.5 (2 T) … 6.9 (8 T) E_C per unit ν (sidecar `max_negative_slope`). This is not an artefact of
the split rule H-split. Between 1/3 and 1/2 the jumps add up to about 0.58 E_C, but the net change of μ
from 1/3 to 1/2 is only ε₁ − c(1/3), so μ must fall by about 0.5 E_C inside compressible segments of
width Δν ≈ 0.03–0.07. Any split gives slopes of at least ≈ 5–6 E_C. The physics is real: e(ν) has
downward cusps, and the exchange–correlation liquid of dilute quasiparticles has negative
compressibility, which only the (excluded) Hartree term stabilises. dis-screening's H4 guard
(|dμ/dν| < W_min ≈ h/(π√2) in E_C·ℓ units) would admit these tables only on grids with h ≳ 30 ℓ_B
(≈ 300 nm at 6 T), far coarser than the donor-disorder scale. It will therefore refuse them on
any useful grid. Until this is ruled on, the **steps** tables are the usable input. They keep the
jumps D·Δ_c (the quantity that sets the incompressible-strip widths) and replace the compressible
regions by perfect screening. The lower convex hull of e(ν) is *not* an option: without the Hartree
term the LLL e(ν) is concave throughout (ε(ν) > ε₁), so its hull is the chord from 0 to 1 and every
fractional jump disappears. That variant was built, inspected and deleted. The choice between steps,
coarse grids and a solver that accepts this non-convexity belongs to the advisor and dis-screening.

## Unresolved / failed

- **Absent fractions (no clean numerics here):** 4/9, 5/9, 6/11, 5/11 and the rest of the sequences
  towards 1/2, so 5/9 (7.52 T) and 6/11 (7.66 T) have no jump. Also 7/11 (6.56 T, a feature in the
  trace), 4/5 (5.22 T; 1/5 exists in cl-ed-sphere-b only, which is rejected, and in xv-cheap with
  energies only) and 5/7, 2/7 and 1/5 are absent. Above ν = 1 everything is only the H-spin copy.
- **3/7 and 4/7:** three sizes (N0 = 6, 9, 12); σ_ext ≈ 0.027 against Δ ≈ 0.02–0.035, so the jump
  is not resolved from zero at 1σ.
- **LL mixing is not applied.** The first-order coefficient is converged in N only for 1/3
  ((dΔ/dκ)/Δ = −0.25 … −0.34 for w = 0 … 5.5). For 2/5 and 3/7 it changes sign with N (2/5 odd-N:
  +0.13, −0.04, −0.09 relative at N = 5, 7, 9; 3/7: −0.12, +0.08, +0.01), the plane-mapped curvature
  effect xv-llmix-ed reported. The 1/3 relative slope is used as the band for all fractions. Its
  limits: (i) the M ≥ 9 three-body terms are omitted, and these carry all the three-body weight of
  Laughlin-type states (at N = 3 the omitted three-body part of the neutral-gap slope is +0.0094
  against a pair part of −0.0242, per xv-llmix-ed); (ii) the coefficients are for zero width, while
  th-llmixing's finite-width D_m are smaller by about a factor 2 at w = 4ℓ (ground-truth TL006/TL010, a
  check only); (iii) κ = 0.93–1.86 is far outside the first-order regime (xv-llmix-ed: deviations
  appear already at κ = 0.75); (iv) PH symmetry is broken at O(κ), so 2/3 and 1/3 need not shift alike.
- **Spin (H-spin):** ν < 1 is taken fully polarised. At these fields E_Z/E_C = 0.008–0.016, a regime
  where spin-unpolarised 2/3, 4/3 and 8/5 are known candidates. This is not checked: cl-ed-sphere has a
  spinful option, but no spinful run was made. The ν = 1 jump ignores skyrmions (an upper bound) and
  carries the modelled band ±X₀₀/2.
- **Envelope:** an infinite square well without self-consistent Hartree (sheet H_envelope). At w/ℓ ≈ 5
  the real well is closer to a bilayer-like charge distribution. Bilayer-type states and the
  stability of single-component Jain states in a wide well were checked only to the extent that every
  parent sector in the runs has an L = 0 ground state (dis-screening needs nothing more).
- **Thickness × LL mixing** is not treated together; there is no DMRG and no CF-MC cross-check
  (no outputs exist).
- ν ∈ (2, 2.5] is a Hartree–Fock model with no numerics. It matters only near 2.0–2.1 T.
- H-split, the symmetric placement of each jump about the smooth background, is a modelling choice.

## Handoff / resume

Done: everything above; no job is running. To regenerate (light, < 1 min each):

    bin/light -- julia --project=. src/cl-gaps/analyse.jl        # thermo.csv
    bin/light -- julia --project=. src/cl-gaps/build_tables.jl   # gaps_by_width.csv, T-A/*
    bin/light -- julia --project=. test/cl-gaps/runtests.jl      # 467 tests, 55 s

Add a width or fraction (about 3–4 min per width and fraction group on 2 threads):

    bin/light -m 6 -- julia --project=. src/cl-gaps/run_ed.jl runs/cl-gaps/ed <w> 1/3,2/5,3/7
    bin/light -m 6 -- julia --project=. src/cl-gaps/run_ed.jl runs/cl-gaps/ed <w> 2/3,3/5,4/7

Next steps, in order of value:
(1) A ruling on the negative-compressibility interface (above).
(2) 2/5 with H at N = 11 and 3/7 with a fourth size (2/5 N0 = 12 needs P(13,28), about 2 M Lanczos
dimension — heavy queue, `HEAVY_PRIO=0`).
(3) 4/9 and 5/9 (N0 = 8, 12, 16).
(4) Spinful ED for 2/3 and 4/3 at the sample's E_Z.
(5) LL mixing with finite-width coefficients and the M = 9 three-body block (needs a 2×2 three-body
hook in cl-ed-sphere).
(6) Replace the zero-width plane-mapped coefficients with sphere-native ones (xv-llmix-ed has them).

## Proposed dictionary entries

- **Energy-function variants (cl-gaps):** *central* = the clean energy function μ = ∂e/∂ν with
  jumps D·Δ_c and the energies at fractions reproduced; *steps* = the same jumps with μ flat in between
  (CSG perfect-screening model of compressible regions).
- **PH identity in one polarised LL:** e(1−ν) = e(ν) + (1−2ν)ε₁, ε₁ = −X₀₀/2; μ(1−ν) = 2ε₁ − μ(ν).

## References fetched

None. The sources used are the accepted nodes th-gaps, th-llmixing and th-pseudopotentials, and the
ground-truth rows GT003, GT007, GT009 and TL006–TL010, used for checks only.
