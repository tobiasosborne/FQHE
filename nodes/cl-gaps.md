# cl-gaps — thermodynamic-limit energies and charge gaps; energy function μ(ν) for T-A

Status: **draft, revision 2** (worker Opus 5.5; round 1 by GPT-6.2 Sol: FIX NEEDED; this revision
answers it, see "Changes after round 1" at the end). Nothing here is established.

> **Read first.**
> 1. **Missing fractions mean "not computed", not "absent plateau".** 4/9, 5/9, 6/11, 5/11, **7/11**,
>    4/5, 5/7, 2/7, 1/5 have no jump in any table because cl-gaps has no clean numerics for them.
>    T-A is the 7/11 sample: its 7/11 feature (6.56 T) cannot appear in a trace built on these tables.
>    Every table header carries this as `fractions_not_computed`.
> 2. **Advisor ruling (2026-12-07).** For wave 1 the first trace uses the convex **steps** tables under
>    hypothesis **H-steps** (below): compressible regions screen perfectly (μ flat between the jumps),
>    the jumps are our computed D·Δ_c (the Chklovskii–Shklovskii–Glazman / Efros picture with our gaps).
>    Negative compressibility is the correction beyond it; wave 2 treats it by several routes.
> 3. **All bands are systematic sensitivities, not 1σ errors** (σ_total, the plus/minus tables, `mu_err`).
> 4. **3/7 (and 4/7, 10/7, 11/7) are conditional estimates**: every 3/7 parent sector used is aliased
>    with another sequence (section "3/7: aliased sectors").

## Statement

For target T-A (`csathy-711`, n = 1.01e11 cm⁻², 49 nm well, 2–8 T, i.e. ν̄ = 2.09 … 0.52) this node
delivers

1. thermodynamic-limit charge gaps Δ_c (dictionary "Charge gap", th-gaps estimator Eq. thgaps-ed) and
   ground-state energies per particle ε for the spin-polarised lowest-LL Jain states 1/3, 2/5, 3/7
   and their particle–hole (PH) conjugates 2/3, 3/5, 4/7, from sphere ED, at zero thickness and in an
   infinite square well of width w/ℓ_B = 0, 2.5, 4.0, 5.5; every value with an extrapolation-model
   spread, and the spread between estimators / codes / methods as separate columns;
2. the same at the sample's parameters (w = 49 nm → w/ℓ_B = 2.70 … 5.40 over 2–8 T), with a first-order
   Landau-level-mixing sensitivity used as a band (not as a correction; hypothesis H-LL);
3. energy-function tables μ(ν) in dis-screening format v1 at 13 fields 2.0, 2.5, …, 8.0 T: a central
   table, plus/minus tables (jumps moved by ± the systematic sensitivity S_total), and the three
   convex steps variants, all loading with `load_energy_function(strict=true)`.

**What this is not.** It is a *modelled* clean energy function: polarised spin (hypothesis H-spin),
infinite-square-well envelope without self-consistent Hartree (sheet H_envelope), κ = 0 central
values while the sample has κ = 0.93 … 1.86, integer jumps from Hartree–Fock-level single-particle
arguments (labelled), and no fractions beyond 3/7 (4/9, 5/9, 6/11, 7/11, 4/5, 5/7 are **not computed**,
which says nothing about whether their plateaus exist).

## Format agreement with dis-screening (v1)

Agreed as proposed in `nodes/dis-screening.md` ("Energy-function file format v1"), no change needed.
Used optional keys: `B_T`, `form_factor`, `spin`, `jump_convention`, column `mu_err`. Extra header keys
(allowed by the loader): `variant`, `variant_meaning`, `kappa`, `EZ_EC`, `hwc_EC`, `nu_bar`, `box`,
`cl_ed_sphere_revision`, `fractions_not_computed`, `mu_err_meaning` (full variants), `hypothesis`
(steps variants). **`mu_err` is not a 1σ error** although the v1 loader docstring calls the column
"1σ": here it is a systematic sensitivity (half the jump sensitivity S_total at jump rows; at inserted
midpoints only the endpoint energy spreads σ(Δe)/h, so it understates the midpoint uncertainty). The
solver ignores it. File names and format are unchanged from revision 1.
One request to dis-screening / int-first-trace: the table box is ν ∈ [0, 2.5]; check after each solve
that no cell is pinned at a box end.


## What was built

| Path | Content |
|---|---|
| `src/cl-gaps/cl-gaps.jl` | module `ClGaps`: readers (cl-ed-sphere raw, cl-ed-sphere-b benchmark, own ED rows), th-gaps triplet assembly and estimator, odd-N estimator for p = 2, extrapolation model set, exchange integrals X_nn'(w), PH relations, μ(ν) table construction |
| `src/cl-gaps/run_ed.jl` | ED driver (includes cl-ed-sphere's module, not edited): th-gaps triplets at a square-well width, with first-order LL-mixing expectation values |
| `src/cl-gaps/analyse.jl` | per-fraction, per-width thermodynamic limits (`thermo`), `runs/cl-gaps/thermo.csv` |
| `src/cl-gaps/build_tables.jl` | per-width summary `runs/cl-gaps/gaps_by_width.csv`; per-field inputs `runs/cl-gaps/T-A/fractions.csv`; the 78 tables `runs/cl-gaps/T-A/mu_B<B>T_{central,plus,minus,steps,steps_plus,steps_minus}.csv`; `compressibility.csv` (slope bounds, H4 grid thresholds); `steps_energy_error.csv`; `sidecar.toml` (provenance, code sha256, per-table jumps and slopes) |
| `src/cl-gaps/branch_check.jl` | CF counting check of the 3/7 parent sectors → `runs/cl-gaps/branch_3_7.csv` |
| `runs/cl-gaps/thermo_alt.csv` | written by `analyse.jl`: the 2/5 and 2/3 odd-N fits on all sizes (the headline 2/5 value) and the 3/7 drop-N0 = 6 fits, every width |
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
−0.0175 at w = 4ℓ_B; used here only as a check).

**Hypothesis H-LL (LL-mixing sensitivity; revision 2, one prescription in text and code).** For every
fraction ν at field B,

    S_LL(ν, B) = κ · (|r| + σ_r) · Δ_c(ν, w),   r = (dΔ_c/dκ)/Δ_c of 1/3 at w,  σ_r = σ(dΔ_c/dκ)/Δ_c of 1/3,

with r and σ_r interpolated in w like every other column (`fractions.csv`: `LLmix_rel_slope_1_3`,
`LLmix_rel_slope_spread_1_3`, `sigma_LLmix`; `build_tables.jl` lines after "LL-mixing SENSITIVITY").
Why this form: (i) the 1/3 coefficient is the only one converged in N (r = −0.252 … −0.335 for
w = 0 … 5.5, extrapolation spread ≤ 0.012 relative); the 2/5 and 3/7 coefficients change sign with N, so
their own value is not usable and the 1/3 *relative* slope is applied to each gap. (ii) Revision 1's
text said 2|κ dΔ_c/dκ| + κ·spread while the code used κ|r_{1/3}|Δ_c; the factor 2 is dropped because
both known corrections to the computed first-order number make its magnitude *smaller*, not larger:
finite-width coefficients are about half the zero-width ones at w = 4ℓ_B (ground-truth TL006–TL010,
check only), and the omitted M ≥ 9 three-body part has the opposite sign to the pair part (N = 3:
+0.0094 vs −0.0242, xv-llmix-ed). (iii) What S_LL does **not** cover: the terms beyond first order at
κ = 0.93–1.86 (xv-llmix-ed: at κ = 0.75 already 0.0015 / 0.0009 E_C off the linear prediction for
2Q = 6). No factor makes a first-order number a bound there; S_LL is a **sensitivity scale, not a 1σ
error and not a bound**. The first-order sign is negative for 1/3 (LL mixing lowers the gap), so the
minus tables are the physically favoured direction; the band is applied symmetrically. It is **not
applied as a correction**: the central tables are κ = 0 tables. Effect of the change: S_LL grew by
3–4 % (6 T, 1/3: 0.0269 → 0.0278 E_C).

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
— skyrmions, which lower it, are not computed). ± band: ±X₀₀/2, a **modelled** band, not an error bar.
ν = 2 jump: ħω_c − E_Z + X₀₀ − X₀₁ (Hartree–Fock); ± band ±(X₀₀ − X₀₁) (the exchange enhancement,
fully uncertain at κ > 1). ν ∈ (2, 2.5]: n = 1 majority-spin uniform Hartree–Fock liquid,
μ = μ(2⁺) − X₁₁(ν − 2): a **model**, no numerics (no fraction of this range lies in 2–8 T).
Plus/minus tables: every fractional jump moved by ±S_total (floored at 0), integer jumps by their
modelled bands, energies at the fractions unchanged. S_total (`fractions.csv` column `sigma_total`, name
kept for format stability) is the quadrature of the extrapolation-model spread, the w-interpolation,
the estimator spread, the PH-direct spread, S_LL and, for 3/7 only, the aliased-parent spread
(|Δ_c without N0 = 6 − Δ_c|). Every term is a model spread; **none is a 1σ error**. Column `mu_err`:
see "Format agreement".

**Hypothesis H-steps (steps tables; advisor ruling 2026-12-07 for wave 1).** Compressible regions
screen perfectly: μ is flat between the fractional and integer jumps, and the jumps are the computed
D·Δ_c (CSG/Efros picture). What is lost, quantitatively (`runs/cl-gaps/T-A/steps_energy_error.csv`):
(a) the energies between and at the fractions: in the common convention μ(0⁺) = 0 the integrated steps
energy at 1/3 is exactly 0, against the clean e(1/3) = −0.0976 E_C per flux quantum at 6 T (−0.111 at
2 T, −0.094 at 8 T); after removing the irrelevant linear term (a constant shift of μ), the largest
energy error at a fraction is still 0.23–0.30 E_C per flux quantum (at 3/7 or 4/7); (b) all negative
slopes of the clean μ (up to 4–8 E_C per unit ν, below). Jump preservation is exact (all 39 pairs; test 7).
The incompressible-strip widths and the screened profile therefore remain **model-dependent**: H-steps
keeps the quantity that sets strip existence (the jump) but not the compressible-region energetics
that set strip positions and widths beyond the CSG picture.

## Inputs used (rule 2)

All inputs are outputs of draft nodes, or computed here. Exact files and sha256 values are in
`runs/cl-gaps/T-A/sidecar.toml`.

**Provenance (revision 2).** The cl-ed-sphere code (`src/cl-ed-sphere/`) and the four raw CSVs are
tracked and unmodified at **commit 29019e1** (the orchestrator's WIP snapshot of that draft node); the
generator records this (`cl_ed_sphere_revision`, `cl_ed_sphere_tracked_and_clean = true`, checked by
`git status`/`git ls-files` at build time) in the sidecar and in every table header. The delivered
artifacts were built from the cl-gaps working copy on top of repo HEAD b33a066; that working copy is
not yet committed, so the sidecar records the **sha256 of each cl-gaps code file** (`code_sha256`) and
the table headers the generator hash (`source`, `build_tables.jl sha256=285325dc…`); the commit that
follows this revision holds exactly those files (test 13 checks the hashes against the files). The
revision-1 headers cited 5171e27, which predates the generator; that is corrected. Test 6 checks that
the tracked cl-ed-sphere code reproduces stored finite-width rows (three sectors, 1e−9).
- `runs/cl-ed-sphere/raw/nu1_3_N3-10.csv`, `nu2_3_N4-18.csv`, `nu2_5_N4-12.csv`, `nu3_7_N5-13.csv`
  (cl-ed-sphere, draft; tracked at 29019e1): zero-width rows.
- Own ED (`runs/cl-gaps/ed/`) with cl-ed-sphere's code (included, not edited)
  at w/ℓ = 0, 2.5, 4.0, 5.5, for 1/3, 2/5, 3/7, 2/3, 3/5 and 4/7. At w = 0 these reproduce the raw
  energies to 1e−9 (test 6).
- `runs/xv-llmix-ed/planar-coefficients.csv` (th-llmixing coefficients, as exported by xv-llmix-ed, accepted).
- `data/materials/gaas.toml` (m* = 0.067, ε = 12.35, g* = −0.44) via `DisScreening.load_materials`;
  `data/samples/csathy-711/sheet.toml` via `Sheets.jl` (inputs n, well width only; the sheet has since
  gained a calibration section — its hash changed, n and the well width did not).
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

## How it was checked (`test/cl-gaps/runtests.jl`: 955/955 pass, 76 s, 2 threads, `bin/light`)

| # | Test | Against | Result |
|---|---|---|---|
| 1 | Exact finite-size PH identity on the sphere, E_int(N) − E_int(N_orb−N) = E_full(2N−N_orb)/N_orb | cl-ed-sphere raw 2/3 vs 1/3 rows at equal flux; E_full by ED of the full shell | 23 checks, to 1e−9 |
| 2 | Exchange integrals | X₀₀ = √(π/2), X₀₁ = √(π/2)/2, X₁₁ = 3√(π/2)/4, ε₁ = −√(π/8) (zero width); monotone in w | 1e−10 |
| 3 | Extrapolation model set | exact polynomial data; linear data gives σ = 0 | exact |
| 4 | μ-table bookkeeping | jumps = D·Δ_c at ν and 1−ν; ∫μ dν = e(b) − e(a) on every segment; μ(1/2) = ε₁; μ(1−ν) = 2ε₁ − μ(ν) at every breakpoint; ν = 1 jump X₀₀ + E_Z; ν = 2 jump; minority-spin copy | 1e−12 |
| 5 | Thermodynamic PH | ε(2/3) direct vs from ε(1/3) at w = 0: −0.518527(321) vs −0.518550; Δ_c(2/3) 0.1083(67) vs Δ_c(1/3) 0.0984(30) (within 2σ); ε identity vs direct conjugate sequence at every width and fraction (12 rows, within 2σ, largest offset 5e−4 at 3/7, whose direct 4/7 has two sizes) | pass |
| 6 | Driver vs raw; LL-mixing operator; code revision | own w = 0 energies vs cl-ed-sphere raw (1e−9); the tracked cl-ed-sphere code (29019e1) recomputes three stored finite-width sectors (1/3, 2/5, 3/7) to 1e−9; N = 3 Laughlin d1 = 3 × xv-llmix-ed plane-mapped pair ground slope | 1e−9 |
| 7 | Tables | all 78 files load with `load_energy_function(strict=true)`; central and steps jumps = D·Δ_c of `fractions.csv` at ν and 1−ν; minus ≤ central ≤ plus at 1/3; steps variants convex; headers carry `cl_ed_sphere_revision`, `fractions_not_computed`, `mu_err_meaning` / `hypothesis` | pass |
| 9 | Input-based slope bound | exact construction (slope −C on both sides of a jump attains the bound); recomputed from `fractions.csv` at every field = `compressibility.csv` (1e−4); bound ≤ the delivered table's max negative slope; F(q_max)/q_max at the stated threshold = C | pass |
| 10 | H4 threshold vs the solver's own guard (another node's code) | dis-screening `setup` at 6 T, central table, 16×16 grid: accepts at 1.01 h_min, refuses at 0.99 h_min; steps table convex | pass |
| 11 | LL prescription H-LL | `sigma_LLmix` = κ(|r| + σ_r)Δ_c and `sigma_total` = quadrature of its six terms, every row; alias term only for 3/7 | 2e−6 |
| 12 | 3/7 aliases and CF quantum numbers | exact equality of sector energies: 3/7 (6,9) = 2/3 (6,9), (9,16) = 3/5 (9,16), (12,23) = 4/7 (12,23) (w = 0, 1e−9); qh/qp ground-state L = l_2, l_3 of the forward CF counting at every width; drop-N0 = 6 fits recorded at all four widths | pass |
| 13 | Provenance | sidecar `code_sha256` and every input sha256 equal the files on disk; cl-ed-sphere tracked and clean | pass |
| 8 | Ground truth (verified rows; check only) | GT003 Δ_1/3 = 0.1012, GT007 Δ_2/5 = 0.050, GT009 Δ_3/7 = 0.035 (Morf et al. 2002, zero width) | ours 0.0984 ± 0.0030 (N ≤ 10), 0.0490 ± 0.0030 (odd-N, N ≤ 11), 0.0354 ± 0.0269: all within 2σ |

## Results

### Zero width, κ = 0, all available sizes (E_C; `runs/cl-gaps/thermo.csv`, test 8)

| ν | Δ_c | other route (comparison column, not averaged) | ε (per particle) | comparison |
|---|---|---|---|---|
| 1/3 | 0.0984 ± 0.0030 (N = 4…10) | direct 2/3 sequence 0.1083 ± 0.0067 (centred), 0.0996 ± 0.0041 (odd-N, 7 sizes, `thermo_alt.csv`); torus fixed-N, xv-ed-torus-b 0.09917 (3 sizes, one residual dof) | −0.41044 ± 0.00030 | Laughlin MC (xv-cheap, variational, N ≤ 128) −0.409741 ± 0.000036 (stat) ± 0.000148 (fit), above ED as required |
| 2/5 | 0.0490 ± 0.0030 (odd N = 5, 7, 9, 11; `thermo_alt.csv`, row `2/5,0,oddN`) | centred triplets N0 = 4, 6, 8, 10 (the `thermo.csv` row): 0.0338 ± 0.0229; centred N0 = 6, 8, 10 only: 0.0470 ± 0.0285; torus fixed-N, xv-ed-torus-b: 0.04304 with fit sensitivity 0.00681 (2 sizes, zero residual dof) | −0.43274 ± 0.00065 | — |
| 3/7 | 0.0354 ± 0.0269 (N0 = 6, 9, 12) — **conditional**, see below | without the aliased N0 = 6: 0.0455 ± 0.0131 (2 sizes); direct 4/7 (2 sizes, N0 = 8, 12) 0.0487 ± 0.0190, not independent (below) | −0.44211 ± 0.00115 | — |
| 2/3 | PH of 1/3 | direct 0.1083 ± 0.0067 | −0.51855 (identity) | direct −0.518527 ± 0.000321 |

All ± here are extrapolation-model spreads (largest deviation of an alternative fit), not statistical
errors. The 2/5 headline uses four odd sizes; the 4/7 direct fit uses two sizes.

### 3/7: aliased sectors (round-1 major 3) — the 3/7 results are conditional estimates

Every 3/7 parent (N0, F0) used is also a member of another sequence (exact equality of the sector
energies at w = 0, test 12):
- **(6, 9)**: the 2/3 parent; equivalently the PH conjugate of the 1/3 parent (4, 9). Its effective
  flux is 2Q* = F − 2(N − 1) = **−1**, so it is not a forward three-Λ-level state at all (the formal
  lowest Λ level has 2Q* + 1 = 0 states); it is the reverse-flux two-Λ-level 2/3 state.
- **(9, 16)**: the 3/5 parent (2Q* = 0, where the forward n = 3 and reverse n = 3 constructions coincide).
- **(12, 23)**: the 4/7 parent (half-filled shell, PH self-conjugate). The two 4/7 comparison triplets
  (N0 = 8, 12) are therefore PH images of the two larger 3/7 triplets at zero width; their spread
  probes the different density rescaling and fit sequence, **not** an independent route.

Sensitivity to dropping N0 = 6 (`thermo_alt.csv`, `gaps_by_width.csv` column `Delta_c_dropN0_6`;
two sizes, σ = whole extrapolation distance):

| w/ℓ_B | Δ_3/7 (N0 = 6, 9, 12; central) | Δ_3/7 (N0 = 9, 12) | shift |
|---|---|---|---|
| 0 | 0.0354 ± 0.0269 | 0.0455 ± 0.0131 | +0.0102 |
| 2.5 | 0.0282 ± 0.0276 | 0.0387 ± 0.0125 | +0.0104 |
| 4.0 | 0.0236 ± 0.0269 | 0.0337 ± 0.0117 | +0.0102 |
| 5.5 | 0.0200 ± 0.0256 | 0.0297 ± 0.0109 | +0.0097 |

The central keeps the three-size fit (the delivered value, read by int-first-trace) and the shift
enters S_total for 3/7 as `spread_alias_dropN0_6` (≈ 0.010 E_C at every field). Neither choice is
selected by the ground truth (GT009 is a check only).

**Branch check (CF counting; `src/cl-gaps/branch_check.jl` → `runs/cl-gaps/branch_3_7.csv`).** For a
forward three-Λ-level state at 2Q*, Λ level k has l_k = Q* + k; the qh sits in l_2 and the qp in l_3,
and the lowest neutral band is one CF promoted l_2 → l_3, L = 1 … 2Q* + 5.
- qh/qp ground-state L (all widths, test 12): N0 = 9: L = 2 and 3; N0 = 12: L = 5/2 and 7/2. As
  predicted.
- Lowest multiplets above the L = 0 ground state (2L_z = 0, 14 levels; E − E0 in E_C(ℓ_F)):
  (9,16), w = 0: L = 5, 4, 2, 3 (0.068–0.098), then L = 8 at 0.120. w = 5.5: L = 5, 2, 4, 3 (0.049–0.064),
  then L = 8 at 0.089. Predicted band 1…5: found 2…5 below a gap of 0.022 / 0.026; **L = 1 absent**.
  (12,23), w = 5.5: L = 6, 2, 4, 5, 3 (0.037–0.061), then L = 10 at 0.066; predicted 1…6, found 2…6,
  L = 1 absent, separation from the next level only 0.005. At w = 0 the L = 3 member (0.095) lies above
  an L = 10 level (0.087), so the band is not separated there.
- Verdict: the quantum numbers are **consistent** with the forward 3/7 CF counting (apart from the
  missing L = 1 member, not explained here) at N0 = 9 and 12 and at both widths; the band is
  separated at N0 = 9 but barely or not at N0 = 12. This **cannot** distinguish the aliased
  descriptions of the same sectors (the 3/5 construction at (9,16) has identical counting), and no
  overlap with projected CF wave functions was computed (cl-cf-mc has no outputs). The 3/7 gap and
  the jumps at 3/7, 4/7, 10/7, 11/7 therefore stay **conditional estimates** (th-gaps G1, G3 not verified
  for this sequence). A clean member needs N0 = 15 (F0 = 30, 2Q* = 2, no alias among 2/3, 3/5, 4/7, 2/5);
  its P sector (16, 32) has an L_z = 0 dimension of order 10⁷ and was not attempted.

### Width dependence (common sizes, κ = 0; `runs/cl-gaps/gaps_by_width.csv`)

| w/ℓ_B | Δ_1/3 | Δ_2/5 | Δ_3/7 | ε_1/3 | (dΔ_1/3/dκ)/Δ_1/3 |
|---|---|---|---|---|---|
| 0 | 0.0977 ± 0.0043 | 0.051 ± 0.020 | 0.035 ± 0.027 | −0.4106 | −0.252 |
| 2.5 | 0.0889 ± 0.0042 | 0.045 ± 0.013 | 0.028 ± 0.028 | −0.3381 | −0.280 |
| 4.0 | 0.0816 ± 0.0039 | 0.040 ± 0.009 | 0.024 ± 0.027 | −0.3056 | −0.306 |
| 5.5 | 0.0750 ± 0.0036 | 0.036 ± 0.007 | 0.020 ± 0.026 | −0.2792 | −0.335 |

### At the sample's parameters (`runs/cl-gaps/T-A/fractions.csv`; Δ_μ = D·Δ_c; ± = S_total)

S_total (systematic sensitivity, not 1σ) combines the extrapolation spread, the w-interpolation, the
spread between estimators, the PH-direct spread, S_LL (H-LL) and, for 3/7, the aliased-parent spread.
Revision-2 values (central Δ_c unchanged from revision 1; S_total up by 2–6 %):

| B (T) | ν̄ | w/ℓ_B | κ | Δ_1/3 | Δ_2/5 | Δ_3/7 (conditional) | S_LL (1/3) |
|---|---|---|---|---|---|---|---|
| 2.0 | 2.09 | 2.70 | 1.86 | 0.088 ± 0.048 | 0.044 ± 0.029 | 0.028 ± 0.036 | 0.048 |
| 4.0 | 1.04 | 3.82 | 1.32 | 0.082 ± 0.034 | 0.040 ± 0.021 | 0.024 ± 0.033 | 0.034 |
| 6.5 | 0.64 | 4.87 | 1.03 | 0.078 ± 0.027 | 0.037 ± 0.017 | 0.021 ± 0.032 | 0.027 |
| 8.0 | 0.52 | 5.40 | 0.93 | 0.075 ± 0.025 | 0.036 ± 0.015 | 0.020 ± 0.031 | 0.024 |

The same Δ_c applies to the conjugates (2/3, 3/5, 4/7) and, under H-spin, to 4/3, 7/5, 10/7, 5/3,
8/5 and 11/7. S_LL dominates S_total for 1/3 and 2/5. The extrapolation spread dominates for 3/7,
whose jump is within S_total of zero: the minus tables floor it at 0.
Integer jumps in the central tables, in E_C at B: at ν = 1, X₀₀ + E_Z = 0.895 (2 T) … 0.719 (8 T),
an upper bound; at ν = 2, ħω_c − E_Z + X₀₀ − X₀₁ = 1.095 (2 T) … 1.551 (8 T), Hartree–Fock.

### Tables (`runs/cl-gaps/T-A/`)

`mu_B<B>T_<variant>.csv` for B = 2.00, 2.50, …, 8.00 T and six variants:
- `central`, `plus`, `minus`: the full energy function. It reproduces the energies e(ν) at every
  fraction and the jumps D·Δ_c (± S_total).
- `steps`, `steps_plus`, `steps_minus`: the same jumps with μ flat in between (hypothesis H-steps).
  They do not reproduce the energies (`steps_energy_error.csv`). **These are the wave-1 input.**

`fractions.csv` gives the per-field inputs. `compressibility.csv` gives, per field and full variant,
the input-based slope bound, the table's slope and the H4 grid thresholds. `sidecar.toml` gives
parameters, provenance, input files and code with sha256, and for every table its jumps, its maximal
negative slope, the input bound and the H4 thresholds.

**Values changed in revision 2 (int-first-trace reads these files):** central and steps tables: μ
values **unchanged** (only headers and `mu_err` at jump rows). plus/minus and steps_plus/steps_minus:
every fractional jump moves by D·(S_total,new − S_total,old), subject to the zero floor
(jump = max(D·Δ_c ± D·S_total, 0)): for 1/3 and 2/5 by 0.0015–0.005 E_C; for 3/7 and its
conjugate/copies by 0.01127–0.01222 E_C in the plus variants (the alias term), while in the minus
variants the 3/7-family jumps stay at zero (D·S_total > D·Δ_c at every field, before and after, so
the floor applies). Example 6 T, 1/3: plus jump 0.3178 → 0.3205, 3/7: 0.3655 → 0.3771 E_C. Integer
jumps unchanged.

## Interface finding: negative compressibility (for dis-screening and the advisor)

**Ruled for wave 1** (advisor, 2026-12-07): the first trace uses the steps tables under H-steps;
negative compressibility is the correction beyond it, treated by several routes in wave 2.

**What the inputs alone imply (independent of H-split and of the table construction).** Let μ be any
energy function that has the jumps J_k = D·Δ_c at the LLL knots ν_k ∈ {0, 1/3, 2/5, 3/7, 4/7, 3/5, 2/3, 1},
reproduces the energies e(ν_k) (so its mean on [ν_{k−1}, ν_k] is the secant m_k = Δe/h_k) and has
dμ/dν ≥ −C off the knots.

⟨1⟩1. On the left interval of a knot ν_k (width h_L), μ(ν) ≤ μ(ν_k⁻) + C(ν_k − ν), so
m_L ≤ μ(ν_k⁻) + C h_L/2. *Pf:* slope ≥ −C, integrate, average.
⟨1⟩2. On the right interval (width h_R), μ(ν) ≥ μ(ν_k⁺) − C(ν − ν_k), so m_R ≥ μ(ν_k⁺) − C h_R/2. *Pf:* same.
⟨1⟩3. J_k = μ(ν_k⁺) − μ(ν_k⁻) ≤ m_R − m_L + C(h_L + h_R)/2, i.e. **C ≥ 2(J_k + m_L − m_R)/(h_L + h_R)**.
*Pf:* subtract ⟨1⟩1 from ⟨1⟩2.
⟨1⟩4. The bound is attained when μ has slope exactly −C on both neighbouring intervals (test 9), and
the round-1 reviewer's linear programme over piecewise-linear μ with the same knots, energies, jumps
and endpoint/PH values attains the same number. *Pf:* test 9; `scratch/review-cl-gaps/check.log`.
Q.E.D. (`slope_bound` in `src/cl-gaps/cl-gaps.jl`.)

Units: C in E_C per unit ν; h (grid spacing) in ℓ_B(B).

| B (T) | C_inputs (any table) | at ν | C_table (delivered central) | H4: h_min for C_inputs | H4: h_min for C_table |
|---|---|---|---|---|---|
| 2.0 | **4.947** | 3/5 (= 2/5 by PH) | 8.487 | 24.28 ℓ_B (440 nm) | 40.08 ℓ_B (727 nm) |
| 6.0 | **4.168** | 3/5 | 7.280 | 22.25 ℓ_B (233 nm) | 36.28 ℓ_B (380 nm) |
| 8.0 | **3.938** | 3/5 | 6.918 | 21.70 ℓ_B (197 nm) | 35.21 ℓ_B (319 nm) |

(All 13 fields and the plus/minus variants: `compressibility.csv`. The minus tables have
C_inputs = 1.85–2.35 and the plus tables 5.5–8.0, so the bound is sensitive to the jump band.) The
**input-based result is the headline**: with these energies and jumps no energy function can have a
negative slope smaller than C_inputs = 3.9–4.9 E_C per unit ν (revision 1's "any split gives at least
5–6" was wrong). The delivered central tables' 6.9–8.5 is larger because of the symmetric split
H-split and the single-midpoint construction; it is interpolation-dependent.

**H4 in solver units.** dis-screening accepts a table only if C < W_min, with W_min ≈ F(q_max)/q_max,
q_max = π√2/h on an even square grid of spacing h (ℓ_B units) and F the square-well form factor of the
table's B. The thresholds above solve F(q_max)/q_max = C; test 10 checks the 6 T central threshold
against the solver's own guard (accept at 1.01 h_min, refuse at 0.99 h_min). Any table consistent with
our inputs and the **central jumps** therefore needs h ≳ 22–24 ℓ_B (≈ 200–440 nm), and the delivered
central tables 35–40 ℓ_B, far coarser than the donor-disorder scale. With the **minus jumps** the
input-based thresholds are lower, 10.32, 13.80 and 14.35 ℓ_B at 2, 6 and 8 T (the plus jumps:
38.08, 30.55, 28.91 ℓ_B; all in `compressibility.csv`), so the threshold is sensitive to the jump band. **At positive temperature H5 additionally requires a
monotone T = 0 μ**, so every full (central/plus/minus) table is refused there on any grid. The steps
tables are convex (C = 0) and pass both.

**Convex envelope.** The lower convex envelope of the LLL primitive removes every *fractional* jump:
the primitive lies on or above the global 0–1 chord on [0, 1] in all 39 full tables (all fields, all
three full variants; round-1 and round-2 reviewer checks), so the envelope is that chord. The stronger
per-segment statement (the primitive above each segment's own endpoint chord) is **false**: it fails
on 26 segments in the minus variants (e.g. at 6 T the minus primitive lies 3.38 × 10⁻⁵ E_C per flux
below its own chord at the midpoint between ν = 0.41429 and 3/7; `scratch/review-cl-gaps/round2-envelope.log`).
The global chord alone suffices for the conclusion about fractional jumps. This is a statement about the fractional jumps only; e(ν) is not globally concave (its
upward μ jumps are convex kinks). That variant was built, inspected and deleted in revision 1.

**Physics (unchanged, modelled).** e(ν) has downward cusps between fractions; the
exchange–correlation liquid of dilute quasiparticles has negative compressibility, which only the
(excluded) Hartree term stabilises.

## Unresolved / failed

- **Fractions not computed (no clean numerics here; this is NOT a claim that their plateaus are
  absent):** 4/9, 5/9, 6/11, 5/11 and the rest of the sequences towards 1/2, so 5/9 (7.52 T) and 6/11
  (7.66 T) have no jump. Also **7/11** (6.56 T; T-A is the 7/11 sample), 4/5 (5.22 T; 1/5 exists in
  cl-ed-sphere-b only, which is rejected, and in xv-cheap with energies only), 5/7, 2/7 and 1/5. Above
  ν = 1 everything is only the H-spin copy.
- **3/7 and 4/7:** conditional estimates (aliased sectors, branch only partly checked; see "3/7:
  aliased sectors"). Three sizes (N0 = 6, 9, 12) of which N0 = 6 is not a 3/7 state; S_total ≈ 0.03
  against Δ ≈ 0.02–0.035, so the jump is not resolved from zero.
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
  S_LL (H-LL) is a sensitivity scale; it is not a bound on the true LL-mixing shift.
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

Done: everything above (revision 2); no job is running. To regenerate (light, < 1 min each):

    bin/light -- julia --project=. src/cl-gaps/analyse.jl        # thermo.csv, thermo_alt.csv
    bin/light -- julia --project=. src/cl-gaps/build_tables.jl   # gaps_by_width.csv, T-A/* (needs a clean, tracked cl-ed-sphere)
    bin/light -- julia --project=. src/cl-gaps/branch_check.jl   # branch_3_7.csv (about 1 min)
    bin/light -- julia --project=. test/cl-gaps/runtests.jl      # 955 tests, 76 s

Rebuilding the tables changes the code hashes recorded in the sidecar only if the code changed (test 13
fails until the build is rerun after any code edit).

Add a width or fraction (about 3–4 min per width and fraction group on 2 threads):

    bin/light -m 6 -- julia --project=. src/cl-gaps/run_ed.jl runs/cl-gaps/ed <w> 1/3,2/5,3/7
    bin/light -m 6 -- julia --project=. src/cl-gaps/run_ed.jl runs/cl-gaps/ed <w> 2/3,3/5,4/7

Next steps, in order of value:
(1) Wave 2: negative compressibility by several routes (advisor ruling); C_inputs is the
interpolation-free number to start from.
(2) 3/7 at N0 = 15 (the first unaliased member; P sector of order 10⁷ states) or projected-CF overlaps
at N0 = 9, 12, to turn the conditional 3/7 into a checked one; 2/5 with H at N = 11 and 3/7 with a fourth size (2/5 N0 = 12 needs P(13,28), about 2 M Lanczos
dimension — heavy queue, `HEAVY_PRIO=0`).
(3) 4/9 and 5/9 (N0 = 8, 12, 16).
(4) Spinful ED for 2/3 and 4/3 at the sample's E_Z.
(5) LL mixing with finite-width coefficients and the M = 9 three-body block (needs a 2×2 three-body
hook in cl-ed-sphere).
(6) Replace the zero-width plane-mapped coefficients with sphere-native ones (xv-llmix-ed has them).

## Proposed dictionary entries

- **Energy-function variants (cl-gaps):** *central* = the clean energy function μ = ∂e/∂ν with
  jumps D·Δ_c and the energies at fractions reproduced; *steps* = the same jumps with μ flat in between
  (CSG perfect-screening model of compressible regions; hypothesis H-steps).
- **PH identity in one polarised LL:** e(1−ν) = e(ν) + (1−2ν)ε₁, ε₁ = −X₀₀/2; μ(1−ν) = 2ε₁ − μ(ν).

## References fetched

None. The sources used are the accepted nodes th-gaps, th-llmixing and th-pseudopotentials, and the
ground-truth rows GT003, GT007, GT009 and TL006–TL010, used for checks only.

## Changes after round 1

Round 1 (GPT-6.2 Sol, `reviews/cl-gaps.md`): FIX NEEDED, four majors and three minor items.

| # | Review item | Change |
|---|---|---|
| M1 | Negative-compressibility headline depends on the constructed table; H4 thresholds | Input-based bound C ≥ 2(J + m_L − m_R)/(h_L + h_R) derived (structured proof) and implemented (`slope_bound`); headline is now C_inputs = 4.947 / 4.168 / 3.938 at 2 / 6 / 8 T (reviewer: 4.946 / 4.168 / 3.938, from 6-decimal inputs); the central-table 6.9–8.5 reported separately as interpolation-dependent; the wrong "any split ≥ 5–6" removed. H4 expressed as C < F(q_max)/q_max with q_max = π√2/h; thresholds 40.08 / 36.28 / 35.21 ℓ_B (tables) and 24.28 / 22.25 / 21.70 ℓ_B (any table with these inputs), all fields in `compressibility.csv`, the 6 T one checked against the solver's guard (test 10). H5 at T > 0 needs a monotone μ: stated. |
| M2 | LL band: generator ≠ stated prescription; 1σ labelling | One prescription H-LL in text and code: S_LL = κ(|r_{1/3}| + σ_r)Δ_c, factor 2 dropped with the reason given; bands and all plus/minus/steps± tables regenerated (S_LL +3–4 %). Every band, S_total and `mu_err` labelled a systematic sensitivity, not 1σ, in the node, `fractions.csv` header, table headers (`mu_err_meaning`, `variant_meaning`) and sidecar; the v1 loader's "1σ" wording noted as not applying. |
| M3 | 3/7 extrapolation: aliased parents, insufficient phase check | Aliases flagged: (6,9) = 2/3 sector (2Q* = −1, not a three-Λ-level state, PH of the 1/3 (4,9) parent), (9,16) = 3/5, (12,23) = 4/7; the 4/7 comparison stated as not independent. Drop-N0 = 6 sensitivity at all four widths (+0.010 E_C each; `thermo_alt.csv`, `gaps_by_width.csv`) and added to S_total for 3/7. Branch checked as far as possible: qh/qp L and the lowest neutral band against the forward CF counting at N0 = 9, 12, w = 0 and 5.5 (`branch_check.jl`) — consistent, but it cannot separate aliases; 3/7 and its jumps declared conditional estimates throughout. Exact alias identities tested (test 12). |
| M4 | Provenance | cl-ed-sphere code and raw CSVs are tracked at 29019e1; the build checks they are tracked and clean and records the revision in the sidecar and every table header; own code recorded by sha256 (`code_sha256`, generator hash in `source`); the wrong 5171e27 citation removed; test 13 checks hashes, test 6 checks the tracked code reproduces stored finite-width rows. |
| m1 | Steps approximation needs a named hypothesis and error | H-steps stated with its error: integrated energy e(1/3) = 0 vs −0.0976 E_C/flux at 6 T, worst error modulo the linear term 0.23–0.30 E_C/flux, all negative slopes dropped, strip widths model-dependent (`steps_energy_error.csv`); `hypothesis` header in every steps table. |
| m2 | Convex-envelope claim | Restricted to the fractional jumps; "concave throughout" removed (the positive μ jumps are convex kinks). |
| m3 | Headline 2/5 pointer, width grid, 4/7 sizes, torus numbers | Headline 2/5 odd-N fit now in `thermo_alt.csv`; the `thermo.csv` row (all-four centred, 0.0338 ± 0.0229) and the three-size centred fit (0.0470 ± 0.0285) labelled; width grid corrected to 0, 2.5, 4.0, 5.5; "direct 4/7 uses two sizes" stated; torus comparison corrected to 2/5 0.04304 with 0.00681 fit sensitivity and 1/3 0.09917 (three sizes, one residual dof). κ range corrected to 0.93–1.86. |
| — | Advisor ruling, missing fractions | "Read first" box: steps tables are the wave-1 input under H-steps; missing fractions mean not computed (7/11 named; T-A is the 7/11 sample), also in every table header. |
| — | Values delivered to int-first-trace | Central and steps μ unchanged; ± tables' fractional jumps moved by 0.002–0.012 E_C (section "Tables"). File names and format v1 unchanged. |

## Minors after round 2

Round 2 (GPT-6.2 Sol, `reviews/cl-gaps.md`): ACCEPT with three minor items, fixed without re-review.

| # | Review item | Change |
|---|---|---|
| 1 | 22–24 ℓ_B H4 bound: name the jumps; zero floor | The bound is stated for the central jumps; minus-jump thresholds 10.32 / 13.80 / 14.35 ℓ_B at 2 / 6 / 8 T added (plus 38.08 / 30.55 / 28.91). The revision-2 ± shifts qualified by the zero floor: 3/7 family +0.01127–0.01222 E_C in the plus variants, unchanged at zero in the minus variants. |
| 2 | 3/7 caveat in the per-table headers | New header key `conditional_fractions` (3/7, 4/7, 10/7, 11/7 conditional; aliased parents) in all 78 `mu_B*T_*.csv`, written by `build_tables.jl` (constant `CONDITIONAL`) and regenerated. Data rows of all 78 tables, `fractions.csv`, `compressibility.csv` and `steps_energy_error.csv` are byte-identical to the round-2 versions (diff of non-comment lines); file names unchanged. Only headers changed: the new key and the generator hash / repo HEAD in `source`; `sidecar.toml` code hashes updated. |
| 3 | Convex-envelope wording | Corrected: the global 0–1 chord is the lower convex envelope in all 39 full tables; the per-segment endpoint-chord claim is withdrawn (fails on 26 minus-variant segments). |
