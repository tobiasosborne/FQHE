# cl-cf-mc — Composite-fermion wavefunctions with Monte Carlo on the sphere

Status: **draft**. Nothing here is established until the node is reviewed and accepted.
Worker: Opus 5.5. All energies in E_C = e²/(4πεε₀ℓ_B), lengths in ℓ_B (dictionary).

## HANDOFF (wind-up, 2026-12-07 13:45)

**(1) Done and checked** (`test/cl-cf-mc/runtests.jl`: 70/70 pass; details in "How it was checked"):
JK forward and Möller–Simon reverse-flux projection, derivatives via Taylor coefficients (Float64 = 300-bit
BigFloat to ≤1e−13 up to reverse N=80); exact identities (n=1 = Laughlin, reverse n=1 = filled LL, all
ground states exactly L=0, CF excitons exact L eigenstates only with the hole phase (−1)^{l_h+m}, L=1
exciton vanishes identically); independent small ED reproduces Fano ED/Laughlin energies and overlaps to
all printed digits; CF–ED overlaps 2/5 N=8 0.99937, 3/7 N=9 0.99856, 2/3 N=8 0.99394; exact CF energies
match JK Table I (2/5 N=6 −0.5003662 vs −0.50034(4)); MC sampler checks (N=2 exact moments + KS test,
Laughlin N=5 vs exact) pass. UNVERIFIED ground-truth rows never decide a test (gt_value errors on them)
or a validation (validate.jl reports them with status UNVERIFIED, no z).
**CF044–045:** table arithmetic done (below): N=14 is the only 2/5 row of JK Table II inconsistent beyond
rounding (−0.00018 E_C). The MC value (run X1) was **not obtained** — job never started.

**(2) Half-done:** all production. No thermodynamic number exists. Code for gap/exc/defect/thickness modes,
analysis (`analyze.jl`) and validation (`validate.jl`) is written; `analyze.jl`/`validate.jl` were only
smoke-tested on scratch data.

**(3) Heavy jobs** (none ever started; all WAITING in the priority queue at prio 30, 6 GB, 5 threads):
`cl-cf-mc-A` (ticket pid 280658), `cl-cf-mc-B1` (280786), `cl-cf-mc-B2` (280915), `cl-cf-mc-X1` (280947).
If they are lost, resume each with
`HEAVY_PRIO=30 setsid nohup bin/heavy cl-cf-mc-<J> 6 5 -- runs/cl-cf-mc/jobs_<J>.sh >/dev/null 2>&1 </dev/null &`
(J ∈ A, B1, B2, X1). Written but never queued (same command): B3–B6 (3/7…6/13), C1–C4 (reverse 2/3…5/9),
D1–D4 (p=2). Each job appends to `runs/cl-cf-mc/<file>.csv` (header written on first creation); a
re-run appends duplicate rows, which `analyze.jl` combines by inverse variance.
Analysis after any job: `julia --project=. src/cl-cf-mc/analyze.jl` (→ thermodynamic.csv, defect_gaps.csv),
then `julia --project=. src/cl-cf-mc/validate.jl` (→ validation.csv); for X1 read
`runs/cl-cf-mc/discrepancy_cf044.csv` (observable `stretched_exciton_energy`, N=14) into the CF044–045 section.

**(4) Next steps:** check A/B1/B2 against verified JK rows (validate.jl) before queueing B3–D4; write
job scripts for the separate-defect estimator (`production.jl ... removed|added`) and exciton
dispersions (`exc`); thickness runs once th-model fixes the sample width; fill Results and reconcile the
three gap estimators with th-gaps; consider variance reduction (gap σ ≈ 0.95 E_C per sweep).

## Statement

Variational Monte Carlo (Metropolis) of lowest-Landau-level-projected Jain composite-fermion (CF)
wavefunctions on the Haldane sphere, for ν = n/(2pn+s), s = ±1, at sizes beyond exact diagonalisation:

1. ground-state Coulomb energy per particle (chord distance, neutralising background), raw and
   density-rescaled, extrapolated to N → ∞;
2. the charge gap from three estimators: (a) the antipodal (largest-L) CF exciton plus the point-charge
   correction e*²/(2R) (Jain–Kamilla), (b) the same times the density factor (th-gaps Eq. thgaps-antipodal),
   (c) separate CF-removed / CF-added systems (th-gaps Eq. thgaps-ed); extrapolated to N → ∞;
3. CF-exciton (neutral) energies vs L;
4. optionally the same with a finite-thickness effective interaction.

These are **variational** energies of specific trial states (exact Coulomb energies of the CF trial
states, up to MC error), not exact Coulomb eigenvalues; the size of that difference is measured at
small N below.

### Conventions

* Spinors u = cos(θ/2)e^{iφ/2}, v = sin(θ/2)e^{−iφ/2}; electron flux 2Q = N_φ, R = √Q ℓ_B; chord
  r_ij = 2R|u_i v_j − u_j v_i|.
* CF flux: 2Q = s·2|q| + 2p(N−1) with 2|q| = N/n − n (n filled ΛLs). This reproduces the dictionary shifts
  S = n + 2p (s=+1) and S = 2p − n (s=−1) — tested for n ≤ 5, p ≤ 2.
* Energy per particle: E/N with E = Σ_{i<j} 1/r_ij − N²/(2R) (electron–background −N²/R,
  background–background +N²/(2R); JK review Sec. III.B, Davenport–Simon Sec. III.A, th-gaps Eq.
  thgaps-background). Density-rescaled: ε' = (E/N)·√(2Qν/N) (JK review Sec. III.C, after Morf).

## What was built

`src/cl-cf-mc/` (module `ClCfMc`, entry `cl-cf-mc.jl`):

| file | content |
|---|---|
| `cfwave.jl` | CF states (`CFSpec`), forward-flux Jain–Kamilla (JK) projection, reverse-flux Möller–Simon projection, determinant evaluation |
| `mc.jl` | Metropolis walker; multi-state guide function for ground state + CF excitons; CG construction of exciton states; Laughlin fast path |
| `analysis.jl` | jackknife/blocking errors; weighted polynomial extrapolation in 1/N |
| `thickness.jl` | real-space finite-thickness interaction V(r) = ∫∫ρ(z)ρ(z')/√(r²+(z−z')²) (square well, Fang–Howard) |
| `smalled.jl` | small, independent LLL sphere ED (multipole expansion of 1/chord), and Fock decomposition of CF states by least squares (tests only) |
| `production.jl` | production driver → `runs/cl-cf-mc/*.csv` |
| `analyze.jl` | thermodynamic extrapolations → `runs/cl-cf-mc/thermodynamic.csv`, `defect_gaps.csv` |
| `validate.jl` | comparison with `ground-truth/cf-mc.csv` → `runs/cl-cf-mc/validation.csv` (validation only; never read by the pipeline) |

Tests: `test/cl-cf-mc/runtests.jl` (70 tests, ≈ 65–75 s on 2 threads).

### Wavefunctions

Unprojected Φ = Φ_n(q) Π_{i<j}(u_iv_j−u_jv_i)^{2p}; projected elementwise (JK):
Ψ = det[P(Y_{k,m}(Ω_j) J_j^p)], J_j = Π_{l≠j}(u_jv_l − u_lv_j).

* Forward flux (s=+1): JK "Final Result", refs/jain-1997-lll-cond-mat-9704031 (source `review.tex`,
  Sec. II.C, equation following "Final Result"):
  P Y_{q,k,m} J_j^p ∝ N_{qkm}(−1)^{q+k−m} Σ_s (−1)^s C(k,s) C(2q+k, q+k−m−s) u^{q+m+s} v^{q−m+k−s} ∂_u^s ∂_v^{k−s} J_j^p.
* Reverse flux (s=−1): Möller–Simon form quoted in refs/davenport-2012-negative-field-1203.0004
  (Sec. II, equation after Eq. (CFprojected)):
  Ŷ_{k,m} J_j^p ∝ Σ_s (−1)^s C(k,s) C(2|q|+k, |q|+m+s) u^s v^{k−s} ∂_u^{|q|+m+s} ∂_v^{|q|−m+k−s} J_j^p.
* Derivatives: J^{-p}∂_u^a∂_v^b J^p = a! b! T(a,b), where T(a,b) are the Taylor coefficients of
  Π_{l≠j}(1 + εX_l + ηY_l)^p, X_l = v_l/d_jl, Y_l = −u_l/d_jl, d_jl = u_jv_l − u_lv_j (because
  J_j(u+ε, v+η) = Π_l(d_jl + εv_l − ηu_l)). They are computed by repeated multiplication, no division
  and no power sums. Cost per particle O(N p D²), D = maximal derivative order (k for forward flux,
  2|q|+k for reverse flux). For reverse flux this is numerically stable in Float64 up to at least
  N = 80 (logdet and determinant ratios agree with 300-bit BigFloat to ≤ 1e−13; scratch check
  `scratch/cl-cf-mc/t7.jl`), whereas Davenport–Simon (App. D) report needing extended precision
  beyond N ≈ 40 with their elementary-symmetric-polynomial method.
* Orbital labels: for reverse flux the orbital labelled m has L_z = −m (derivative counting); used for
  the stretched state.

### Excitations

* CF exciton: one CF removed from orbital m of the top ΛL (n−1) and placed in orbital m of ΛL n
  (L_z = 0), combined as Σ_m ⟨l_e m; l_h −m|L 0⟩(−1)^{l_h+m}|m⟩ (JK review Sec. III.E, χ_L^{exciton};
  the hole phase (−1)^{l_h+m} is **not** written in the JK formula; it is required for these orbital
  conventions and fixed by an exact test, see below).
* All exciton determinants are obtained from the ground-state matrix A by the matrix-determinant
  lemma: det(A with row h → b) = det(A)·(b·A^{-1}e_h). Cost per configuration O(N³) for all L.
* Sampling: guide G = Σ_k w_k|Ψ_k|² (Ψ_0 ground state, w_k ≈ 1/⟨|Ψ_k/Ψ_0|²⟩ from equilibration);
  E_k = Σ (|Ψ_k|²/G) V / Σ (|Ψ_k|²/G). All states come from the same samples, so the exciton energies
  E_k − E_0 are correlated differences.
* Charge gap (antipodal estimator): stretched single determinant (hole at the south pole of the top
  ΛL, CF at the north pole of ΛL n; L = L_z = L_max = l_h + l_e), Δ = E_stretched − E_0 + e*²/(2R),
  e* = e/|2pn+s| (JK review Sec. III.D; th-gaps step ⟨2⟩5). The “rescaled” variant multiplies by
  c = √(2Qν/N) (th-gaps Eq. thgaps-antipodal).
* Separate-defect estimator (th-gaps Eq. thgaps-ed): CF removed from the top ΛL, (N0−1, F0−2p), and CF
  added in ΛL n, (N0+1, F0+2p), at the same effective flux; the (N, F) pairs reproduce the th-gaps table
  (e.g. 2/5: H = (9,19); 2/3: (11,17)).

### Monte Carlo

Single-particle moves: isotropic Gaussian kick in R³ then normalisation (symmetric proposal),
Metropolis acceptance; step tuned during equilibration to ≈ 50% acceptance. Every move recomputes the
full matrix (each CF orbital depends on all positions, JK review Sec. III.A), so a sweep costs O(N⁴)
for forward flux with small n (dominated by LU) and O(N⁴ D²/N) for reverse flux. Measured single-chain
sweep times on the loaded laptop: forward N = 100: 0.2–0.4 s; N = 150 (n=3): 1.3 s; reverse N = 60
(n=2): 0.19 s, N = 80: 0.8 s. Independent chains run on threads (BLAS single-threaded).
Errors: jackknife over contiguous blocks (16 and 8 blocks per chain; the larger is quoted), applied to
the ratio estimators (numerator and denominator blocked together).

### Thickness (hypothesis H-thick)

V(r) = ∫∫ dz dz' ρ(z)ρ(z')/√(r² + (z−z')²) is the real-space form of the dictionary's
V(q) = 2πF(q)/q (units E_C, ℓ_B); on the sphere it is evaluated at the chord distance, and the
background term is −(N²/2)⟨V⟩_sphere with ⟨V⟩ = (1/2R²)∫_0^{2R}V(r) r dr.
**H-thick:** using the planar effective interaction at the chord distance is exact only as R → ∞; the
error is a curvature effect O(w²/R²) at each size, which the 1/N extrapolation absorbs (the same
choice as Davenport–Simon Sec. III.D). Densities: square well ρ = (2/w)sin²(πz/w); Fang–Howard
ρ = (b³/2)z²e^{−bz} (cf. th-model).

## How it was checked

All numbers below come from `test/cl-cf-mc/runtests.jl` (passes: 70/70) unless stated.

**Exact properties of the wavefunctions**

| check | compared with | result |
|---|---|---|
| n = 1 forward, p = 1, 2 | Laughlin Π(u_iv_j−u_jv_i)^{2p+1} (exact identity) | ratio constant to < 1e−12 over random configurations |
| n = 1 reverse, p = 1 (ν = 1) | filled LL Π(u_iv_j−u_jv_i) | constant to < 1e−12 |
| ground states are L = 0 | Ψ(u, v+αu) = Ψ(u+βv, v) = Ψ(u, v) (SL(2,C) extension of rotations ⇔ L±Ψ = 0) | defect < 1e−10 for 2/5 (N=8; p=2: 2/9), 3/7 (12), 4/9 (16), 2/3 (8), 3/5 (9), 4/7 (16), 2/7 (10) |
| negative control | same test with an occupied ΛL1 row replaced by a ΛL2 row | defect > 1e−3 (test detects L ≠ 0) |
| CF excitons are L eigenstates | Ψ_L(u, v+αu) and Ψ_L(u+αv, v) are polynomials of degree L in α (Fourier extraction) | excess coefficients < 1e−7 relative for 2/5, 2/3 (N=6), 1/3 (N=6); without the hole phase (−1)^{l_h+m}: O(1) excess |
| stretched state | degree 0 under one of the two maps (highest weight) | < 1e−7 |
| L = 1 exciton | annihilated by projection (stated in refs/kamilla-1996-excitons-cond-mat-9604023, PDF p. 11: "A state exists at L = 1 for the IQHE exciton, but it is annihilated by the projection operator") | |Ψ_{L=1}|/|Ψ_stretched| < 1e−11 for 2/5 (N=6,8), 2/3 (N=6), 3/7 (N=9); L = 1 is therefore excluded from all runs |
| forward 3/7 and reverse 3/5 at (N, 2Q) = (9, 16) | both have q = 0, so they must be the same state | identical Fock vectors (E/N = −0.4990927 both; overlap with ED 0.998557 both) — a cross-check of the two projection formulas (scratch t2) |

**Independent small ED (`smalled.jl`) and exact CF expectation values**

| quantity | this code | reference | source |
|---|---|---|---|
| ED E/N, 1/3, N = 3, 4, 5, 6 | −0.5037796, −0.4750244, −0.4595101, −0.4501726 | −0.503779, −0.475024, −0.45951, −0.450173 | ground-truth ED001/004/007/010 (Fano et al. 1986 Table I) |
| ⟨Laughlin|H|Laughlin⟩/N, N = 4, 5, 6 | −0.4748149, −0.4594024, −0.4499537 | −0.474815, −0.459402, −0.449954 | ground-truth ED005/008/011 |
| overlap Laughlin–ED, N = 4, 5, 6 | 0.99804, 0.99906, 0.99645 | 0.99804, 0.99906, 0.99644 | ground-truth ED006/009/012 |
| 2/5, N = 6 (2Q = 11): ED E/N; CF ⟨H⟩/N; overlap | −0.5004002; −0.5003662; 0.99969 | ED −0.50040; CF MC −0.50034(4) | JK Table I (ground-truth CF001/CF002) |
| 2/5, N = 8 (2Q = 16): ED; CF ⟨H⟩/N; overlap | −0.4802436; −0.4802013; **0.99937** | ED −0.48024; CF MC −0.48022(3) | JK Table I (CF007/CF008); scratch t5 |
| 3/7, N = 9 (2Q = 16): ED; CF; overlap | −0.4991843; −0.4990927; 0.99856 | ED −0.49918; CF MC −0.49914(7) | JK Table I |
| 2/3, N = 6 (2Q = 9); N = 8 (2Q = 12): overlap | 0.99288; 0.99394 | — | (exact CF energies −0.539130, −0.533717 vs ED −0.539636, −0.534148) |

The CF Fock vector is obtained by least squares on random configurations (relative residual
< 1e−8 in all cases above), so the CF energies and overlaps in this table are exact up to that
residual, not MC estimates. The task brief quoted "~0.99 for 2/5 at N=8"; we find 0.99937.

**Sampler**

| check | result |
|---|---|
| N = 2 Laughlin m = 3: E = (1/2R)[(m+1)/(m+½) − 4] exact | MC within 4σ (test) |
| N = 2: distribution of x = |u_1v_2−u_2v_1|², exact cdf x^{m+1} (detailed balance) | Kolmogorov–Smirnov D < 1.8/√n on 6000 thinned samples; ⟨x⟩ = (m+1)/(m+2) within 0.01 |
| Laughlin N = 5 (fast path) vs exact ⟨H⟩/N = −0.459402 | within 4σ |
| general sampler 2/5 N = 6 vs exact CF ⟨H⟩/N = −0.5003662 | within 4σ, σ/N < 1e−3 |
| excitons: L_max CG combination vs stretched determinant (same state rotated) | equal within 4σ |
| 2/5 N = 6 uncorrected gap (stretched exciton) vs JK Table I 0.07615(61) | within 4σ |
| smoke run 2/5 N = 8 (2×10⁵ sweeps): E/N = −0.480226(15) vs exact CF −0.4802013 | 1.7σ |

**Thickness**: square well w = 2: V(20)·20 = 1 ± 2e−3, V(0.5) < 2; w → 0 reproduces 1/r and the
background 1/R to 1e−3; the Fang–Howard V(r) agrees with the Hankel transform ∫F(q)J₀(qr)dq of the
closed-form F(q) = (1 + 9t/8 + 3t²/8)/(1+t)³ (t = q/b) to 2e−3 at r = 0.7, 2.

## Results

**Status at 13:25 2026-12-07: no production results yet.** The production jobs have not run: the
heavy queue (`bin/heavy`, priority queue since 11:59) has had higher-priority jobs ahead of them all
day. The jobs below are written and either queued (prio 30, 5 threads) or held back; each writes
`runs/cl-cf-mc/*.csv` with a commented header (commit, conventions) and the columns
`nu,n,p,sign,N,twoQ,interaction,observable,L,value,stat_err,units,sweeps,chains,acceptance,commit`.

| job | content | state |
|---|---|---|
| A | Laughlin 1/3, 1/5, 1/7 ground states, N = 10…200 (fast path) | queued |
| B1, B2 | 1/3 (N = 10…100), 2/5 (N = 10…80): ground state + antipodal charge gap | queued |
| X1 | 2/5, N = 14 high-statistics raw gap (CF044–CF045) | queued |
| B3–B6 | 3/7, 4/9, 5/11, 6/13 | written, not queued (wait for A/B1/B2 to be checked) |
| C1–C4 | reverse flux 2/3, 3/5, 4/7, 5/9 | written, not queued |
| D1–D4 | p = 2: 2/9, 3/13, 2/7, 3/11 | written, not queued |
| (none yet) | separate-defect estimator runs (`production.jl removed/added`), exciton dispersions (`exc`), thickness | code ready, no job scripts yet |

To finish: run the jobs, then `julia --project=. src/cl-cf-mc/analyze.jl` (→ `thermodynamic.csv`,
`defect_gaps.csv`) and `julia --project=. src/cl-cf-mc/validate.jl` (→ `validation.csv`, comparison with
the verified rows of ground-truth/cf-mc.csv).

The only production-type numbers so far are smoke runs (2 chains, scratch only, not in `runs/`):
2/5 N = 8: E/N = −0.480226(15) (exact CF −0.4802013; JK −0.48022(3)), raw antipodal gap 0.0701(13)
(JK 0.07021(87)), corrected 0.0772(13) (JK 0.0773(9)); 2/5 N = 10: E/N = −0.46944(19) (JK −0.469341(66)),
raw gap 0.0729(21) (JK 0.0681(12), 2.0σ).

## CF044–CF045 discrepancy

Question (advisor ruling): Jain–Kamilla 1997 Table II (refs/jain-1997-lll-cond-mat-9704031, source
`review.tex` table `tab:Tab2`), ν = 2/5, N = 14 (2Q = 5N/2 − 4 = 31, R = √15.5) prints raw gap 0.0652 and
corrected gap 0.0701(13) (ground-truth CF044, CF045, both UNVERIFIED). The stated correction is
D⁻²/(2√Q) with D = 5: 1/(25·2·√15.5) = 0.005081 E_C.

**Arithmetic check of the whole 2/5 column** (corrected − raw vs the stated correction at 2Q = 5N/2 − 4):

| N | 2Q | printed corr − raw | D⁻²/(2√Q) | difference |
|---|---|---|---|---|
| 4 | 6 | 0.0116 | 0.01155 | +0.00005 |
| 6 | 11 | 0.0086 | 0.00853 | +0.00007 |
| 8 | 16 | 0.0071 | 0.00707 | +0.00003 |
| 10 | 21 | 0.0061 | 0.00617 | −0.00007 |
| **14** | **31** | **0.0049** | **0.00508** | **−0.00018** |
| 16 | 36 | 0.0047 | 0.00471 | −0.00001 |
| 20 | 46 | 0.0042 | 0.00417 | +0.00003 |
| 30 | 71 | 0.0033 | 0.00336 | −0.00006 |
| 40 | 96 | 0.0029 | 0.00289 | +0.00001 |

Both columns are printed to 4 decimals, so rounding allows |difference| ≤ 0.0001. Every row but
N = 14 is consistent; N = 14 misses by 0.00018, i.e. the row is internally inconsistent beyond rounding.
Either the raw gap should read ≈ 0.0650 (0.0650 + 0.0051 = 0.0701) or the corrected gap ≈ 0.0703
(0.0652 + 0.0051). (A correction evaluated at Q ≈ 16.5–16.7 would reproduce the printed difference, but
no flux used elsewhere in the table gives that at N = 14; we do not claim this is what happened.)

**Size of the question vs the MC errors.** The two candidate raw values differ by 0.0002 E_C, while
JK's own stated MC error on this gap is 0.0013. Our estimator has a single-sweep standard deviation of
≈ 0.95 E_C for this gap (measured: 4×10⁴ sweeps → error 0.0048, scratch `t8.jl`), so an error of
1×10⁻⁴ would need ≈ 9×10⁷ sweeps — beyond this laptop for one cross-check. The dedicated run X1
(`runs/cl-cf-mc/jobs_X1.sh`, 10 chains × 45 min, output `runs/cl-cf-mc/discrepancy_cf044.csv`) gives
the value below; whatever it is, it can be consistent with both printed numbers, and we do not choose
between them on that basis.

Result of run X1: (pending — job queued in `bin/heavy`).

## Unresolved / failed

* **No thermodynamic extrapolations yet** (energies, charge gaps, neutral gaps) — production not run (see Results).
  Nothing in this node is a thermodynamic result yet.
* **Statistical efficiency of the gap estimator is poor**: single-sweep standard deviation of the
  antipodal gap ≈ 0.95 E_C (2/5, N = 14), so ±0.002 E_C per size needs ≈ 2×10⁵ sweeps. Larger N and
  n will have larger errors than JK's at equal effort; no variance reduction beyond correlated sampling
  is implemented.
* Reverse flux is costly (sweep O(N⁴·D²/N), D ≈ N/n): N ≤ 60 planned.
* Neutral-gap extrapolation (minimum of the exciton dispersion) is a rough procedure (minimum over L at
  each N, then linear in 1/N); not yet run.
* Thickness: implemented and tested, no production; the sample's width parameter must come from th-model/dis nodes.
* The charge-gap definition is to be reconciled with th-gaps: three estimators are implemented
  (antipodal JK, antipodal × density factor, separate-defect Eq. thgaps-ed); their spread will be reported.
* Test runtime: 65–75 s on a quiet machine; 8.7 min under load average ≈ 72.

## Proposed dictionary entries

* **CF flux (sphere).** 2Q = s·2|q| + 2p(N−1), 2|q| = N/n − n for n filled ΛLs; ν = n/(2pn+s); shift
  S = n+2p (s=+1), 2p−n (s=−1). [The dictionary currently lists p = 1 only; this is the general-p form.]
* **Density-rescaled energy per particle.** ε' = (E/N)√(2Qν/N) (JK review Sec. III.C).
* **Antipodal charge-gap estimator.** Δ(N) = E(L_max exciton) − E_0 + e*²/(2R) (JK convention, no density
  factor); the th-gaps variant multiplies by √(2Qν/N).

## References fetched

- `refs/kamilla-1997-beyond-few-cond-mat-9607147` — Kamilla & Jain, "Study of composite fermions: beyond few particle systems" (arXiv cond-mat/9607147).
- `refs/kamilla-1996-collective-cond-mat-9511136` — Kamilla, Wu & Jain, CF theory of collective excitations (arXiv cond-mat/9511136).
- `refs/kamilla-1996-excitons-cond-mat-9604023` — Kamilla, Wu & Jain, Excitons of composite fermions (arXiv cond-mat/9604023).
- `refs/balram-2016-ph-symmetry-1604.03911` — Balram & Jain, nature of CFs and PH symmetry (arXiv 1604.03911).
- `refs/davenport-2012-negative-field-1203.0004` — Davenport & Simon, spinful CFs in a negative effective field (arXiv 1203.0004); reverse-flux projection formula.
- Used, fetched by another node: `refs/jain-1997-lll-cond-mat-9704031` (Jain & Kamilla, IJMPB 11, 2621 (1997), arXiv cond-mat/9704031) — JK projection formula and Tables I–III. (ground-truth/cf-mc.csv cites the same paper under the folder name `refs/jain-1997-cf-hilbert-space-lll-cond-mat-9704031`.)
