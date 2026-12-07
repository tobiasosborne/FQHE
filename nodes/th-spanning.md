# th-spanning — connectivity of the pinned set on a grid with declared adjacency

Status: **draft** (worker: Opus 5.5, 2026-12-07). Not reviewed. **Diagnostic only**: nothing in
the pipeline depends on this node. Every energy function used is SYNTHETIC (dis-screening's
`ef_synthetic_ll` plus one placeholder jump at ν = 1/3); the donor parameters are dis-screening's
demo values, not a sample of record. No number here is a statement about GaAs.

## Statement

th-screening (accepted; "Advisor restatement after round 2") excised the continuum spanning
prescription: the T = 0 minimiser of the screening functional is unique only almost everywhere, so
connectivity of the pinned set {n(r) = n⋆} is undefined in the continuum (changing n on two curves
of zero area removes all wrapping). This node

1. defines connectivity of the pinned set **on the periodic grid of dis-screening, with a declared
   adjacency**, where the minimiser is unique (so the set is well defined);
2. measures, for the same physical cell and the same donor realisations, how the pinned area
   fraction Q⋆ and the wrapping (torus-spanning) behaviour depend on the grid spacing h, under
   4- and 8-adjacency;
3. says what this does and does not mean.

## Definition (discrete; all conventions declared)

**Grid.** The dis-screening cell is the torus T_L = [0, L)² (lengths in ℓ_B, dictionary), sampled
on the N × N periodic grid Λ_N = (ℤ/Nℤ)², spacing h = L/N; cell i = (i_x, i_y) ↔ point
((i_x − 1)h, (i_y − 1)h) and local filling ν_i (dis-screening's discretised functional G[ν], its
Statement). On this finite grid G is strongly convex on the constraint set mean(ν) = ν̄
(dis-screening ⟨1⟩3, under its H4), so the minimiser ν^(h) is **unique** — the ambiguity that
defeats the continuum definition is absent.

**Pinned set at T = 0 (exact pinning).** For an incompressible filling ν_f (a jump of μ at ν_f,
gap [μ⁻(ν_f), μ⁺(ν_f)]):

    P_h(ν̄) = { i ∈ Λ_N : ν_i^(h) = ν_f }.

dis-screening's prox returns ν_f exactly for every cell whose prox argument falls in the jump
interval, so the computed set is `pinned_mask(r, ν_f)` (|ν_i − ν_f| ≤ 1e-12). By the KKT condition
this equals {i : w_i ∈ [μ⁻, μ⁺]}, w_i = λ − ψ_i − V_i; the two masks are checked identical in every
test solve. The computed ν is an approximation (EL residual < tol): the mask was compared at
tol = 1e-6 … 1e-11 E_C on a 256² case and was identical (scratch probe; see "How it was checked").

**Pinned set at T > 0 (convention, not derived).** At T > 0 no cell is exactly pinned. We adopt
dis-screening's convention (`incompressible_mask`): P_{h,m} = {i : w_i ∈ [μ⁻ + m·kT, μ⁺ − m·kT]}
with m = 3 (T = 0 gap of the unsmoothed energy function, w from the T > 0 solve). It is a
convention; nothing here derives it.

**Adjacency (declared).** Two graphs on Λ_N:
- 4-adjacency: i ~ j iff j − i ∈ {±e_x, ±e_y} (mod N);
- 8-adjacency: additionally j − i ∈ {±e_x ± e_y} (diagonal contacts connect).
Clusters are connected components of the subgraph induced on P. A 4-path is an 8-path, so every
8-cluster is a union of 4-clusters and 4-wrapping ⇒ 8-wrapping. They differ exactly at diagonal
contacts (two pinned cells sharing only a corner) — the discrete image of two pinned regions
touching at a point, which is where the continuum question is ill-posed. Reporting both gives a
bracket; if it closes as h → 0, the convention does not matter.

**Wrapping (winding on the torus).** A cluster C wraps in x (y) iff it contains a closed walk whose
lift to ℤ² has displacement (k_x N, k_y N) with k_x ≠ 0 (k_y ≠ 0). Algorithm: grow C by depth-first
search carrying lifted integer coordinates along the search tree; a non-tree edge (a, b) closes a
fundamental cycle whose winding is (X_a + δ − X_b)/N; C wraps iff some fundamental cycle has non-zero
winding. Complete because every cycle of C is a ℤ-sum of fundamental cycles and the winding is
additive. "Wraps" below means wraps in x or y (`wraps_any`); x and y are recorded separately.

**Observables.** For donor realisation s, cell L, spacing h, adjacency a:
- Q⋆_h(ν̄) = |P_h(ν̄)| / N² (pinned area fraction; th-screening's Q⋆ on the grid);
- W_h^a(ν̄) ∈ {0, 1}: P_h(ν̄) wraps under adjacency a;
- wrapping window: the set of ν̄ with W = 1; its onset ν_on (lowest rising edge) and offset ν_off
  (highest falling edge), located by bisection to 0.004/2^10 ≈ 3.9e-6 in ν̄; Q⋆ at the edge is the
  mean of the bracket ends;
- crossing probability P_wrap(ν̄) = ensemble mean of W over realisations.

(Results, checks and unresolved items below; filled as runs finish.)

## What was built

- `src/th-spanning/th-spanning.jl` — module `ThSpanning`: `clusters(mask; adj=4|8)` (periodic
  clusters with winding detection), `wrap_stats`, `crosses_open` (open-rectangle crossing, for the
  duality test), `nbrs`.
- `src/th-spanning/scan.jl` — driver: per donor realisation (seed) and grid spacing h on one
  physical cell, T = 0 (or T > 0 with the margin convention) dis-screening solves at the fixed
  fillings ν̄ ∈ {0.30, 0.32, 1/3}; on the coarsest grid a scan ν̄ = 0.290:0.004:0.378 and bisection
  (10 steps) of every change of the wrap indicator (4- and 8-adjacency separately); on each finer
  grid ("refine" mode) every edge of the previous grid is re-bracketed by ±0.002, checked to flip
  in the expected sense (else a full scan is done), and bisected 10 steps. The fixed-ν̄ wrap
  indicators are checked against the parity of the edge list (warning if inconsistent).
  Warm starts from the nearest solved ν̄; a failed warm start falls back to a cold start
  (counted). Resumable per (seed, h).
- `src/th-spanning/analyse.jl` — aggregates a run directory into `summary_*.csv`.
- `src/th-spanning/tolcheck.jl` — re-solves both ends of every bisection bracket at tol 1e-10.
- `src/th-spanning/campaign.sh` — the sequence of light runs that produced `runs/th-spanning/`.
- `src/th-spanning/pin_dis_screening.sh` — dis-screening is under revision in the working tree;
  all runs and tests include a read-only snapshot of its committed draft **d9849c0**
  (`scratch/th-spanning/dis-screening@d9849c0/`, recreated by this script). Nothing in
  dis-screening's directory was edited.
- `test/th-spanning/runtests.jl` — 1330 tests, 46 s on 2 threads.

**Model used for the runs (synthetic/demo; stated so no one mistakes it for a sample).**
B = 12.407 T, fixed (the field at which n = 1e11 cm⁻² has ν = 1/3); ℓ_B = 7.284 nm,
E_C = 16.008 meV (dictionary units; data/materials/gaas.toml: ε = 12.6, m* = 0.067, g* = −0.44).
The mean filling ν̄ is varied at fixed B (a gate-like scan), so ℓ_B, E_C, the energy function and
the donor potential are identical at every ν̄ and h. Donors: Poisson sheet n_d = 1e11 cm⁻² at
setback d = 80 nm = 10.98 ℓ_B (dis-screening's demo values), potential by dis-screening's exact
Fourier sum with the Fang–Howard factor (b/(b+q))³, b = 0.2 nm⁻¹; same Fang–Howard factor in the
e–e kernel. The bare potential is band-limited (e^{−qd} < e^{−17} at the coarsest grid's
q_max = π/2 ℓ_B⁻¹), so every grid samples the *same* continuous V_dis. Energy function:
`ef_synthetic_ll(nlevels=2, box_width_meV=0.1)` + one SYNTHETIC jump Δ = 0.05 E_C (0.80 meV;
0.02 E_C in run L64g02) at ν_f = 1/3. Its dμ/dν ≥ 0, so H4 of dis-screening imposes no lower bound
on h. The dis-donors code was not used: it is under round-1 fix and its run directory holds only
a test sheet; dis-screening's own donor generator gives the same physical model (point donors
at a setback) with exactly reproducible positions across grids.

## How it was checked

Tests (`test/th-spanning/runtests.jl`, all pass; 1330 assertions, 46 s on 2 threads):

| Test | Compared against | Result |
|---|---|---|
| Full grid / empty grid | wraps both / no clusters (exact) | ✓ (4 and 8) |
| Single straight strip (one row) | wraps in x only; transposed: y only (exact) | ✓ |
| Checkerboard, N = 12 | 4-adj: 72 isolated sites, no wrap; 8-adj: one cluster, wraps x and y (exact) | ✓ |
| Diagonal line i = j | 8-adj wraps both (winding (1,1)); 4-adj N isolated sites (exact) | ✓ |
| 4-connected staircase, winding (1,1); path with winding (1,2) | wraps both (exact) | ✓ |
| 4×4 blob centred on the corner (crosses both seams) | one cluster, **no** wrap (exact) | ✓ |
| Annulus, and the same annulus shifted across the seams | contractible: no wrap (exact) | ✓ |
| Two parallel x-strips | 2 clusters (4-adj), wraps x not y (exact) | ✓ |
| Translation (random circshift) and transposition invariance, 200 random masks × 2 adjacencies | (wx, wy, #clusters) invariant / swapped (exact) | ✓ |
| Matching-pair duality on the open rectangle: A 4-crosses in x XOR complement 8-crosses in y | **exhaustive**, all 2¹⁶ masks of 4×4 and all 2¹⁵ of 3×5, 5×3 (131 072 masks) | 0 violations |
| Monotonicity of wrapping under adding sites | 200 random nested pairs | ✓ |
| Site-percolation threshold, square lattice, 4-adj: 0.5927 (value from the task brief); 8-adj: 1 − 0.5927 = 0.4073 (matching lattice, consistent with the exhaustive duality check; no source in refs/) | median over samples of the first p at which {u < p} wraps in x (16-step bisection in p, monotone); L = 128, 120 samples: **0.5925 ± 0.0014** (4-adj), **0.4072 ± 0.0014** (8-adj); L = 32, 400 samples: 0.5903 ± 0.0022, 0.4077 ± 0.0021. "Any-direction" wrap medians lie lower (0.5866 / 0.4029 at L = 128), as expected since R_any ≥ R_x | \|median − ref\| < 0.01 at L = 128: ✓ |
| Cross-check vs dis-screening's independent 4-connected `clusters` (d9849c0) | 300 random masks, sizes 3…20 × 3…20: identical labels, sizes, wrap flags | ✓ |
| T = 0 pinned set of a 32² dis-screening solve | `pinned_mask == incompressible_mask` (exact pinning ⇔ w in the gap, KKT); 4-wrap ⇒ 8-wrap; #8-clusters ≤ #4-clusters | ✓ |

Checks of the numerics in the runs:

- **Solver tolerance.** Every solve stops at ν-tolerant EL residual < 1e-7 E_C (dis-screening's
  certificate). On a 256² case (L = 64 ℓ_B, ν̄ = 0.32) the pinned mask was identical at
  tol = 1e-6, 1e-7, 1e-8, 1e-9 and 1e-11 (max |Δν| 7e-5 … 9e-8). `tolcheck.jl`: both ends of all
  16 bisection brackets of seeds 1–4 at h = ℓ_B/2 re-solved cold at tol 1e-10 (residuals
  6e-11…1e-10): wrap indicators unchanged in 16/16 (`runs/th-spanning/L64/tolcheck_h2_s1-4.txt`).
- **Bisection resolution** 0.004/2¹⁰ = 3.9e-6 in ν̄. Windows narrower than the coarse scan step
  0.004 would be missed on the coarsest grid; the fixed-ν̄ consistency check found no
  inconsistency (any warnings are listed under Results).

## Results (T = 0, SYNTHETIC gap Δ = 0.05 E_C at ν_f = 1/3; 16 donor realisations per cell)

Runs: `runs/th-spanning/<tag>/` with `scan_s<seed>_h<1/h>.csv` (every solve: ν̄, Q⋆, clusters and
wrap flags under 4/8, residual, iterations), `edges_*.csv` (bisection brackets), `summary_*.csv`
(from `analyse.jl`), `sidecar_*.toml` (parameters, code path, commit). Cells: L = 32, 64, 128 ℓ_B
(233, 466, 932 nm = 2.9, 5.8, 11.7 d). All solves converged (residual ≤ 1.0e-7 E_C; L32 2969,
L64 2952, L128 2397 solves; a failed warm start fell back to a cold start 114 / 74 / 53 times).
No fixed-ν̄/edge-list inconsistency was reported. Every realisation, at every h, had exactly one
wrapping window in ν̄ ∈ [0.29, 0.378] (no realisation with several windows). Errors: "± s.e." is
the standard error over the 16 realisations; the discretisation error is estimated separately by
paired (same-realisation) differences between grids.

### 1. The wrapping edges converge as h → 0 (to ≲ 1e-5 in ν̄)

Paired shift of the window edges (4-adjacency) relative to the finest grid of the same
realisation, max over 16 realisations (`summary_paired.csv`):

| L / ℓ_B | h = 2ℓ | h = ℓ | h = ℓ/2 | h = ℓ/4 | finest |
|---|---|---|---|---|---|
| 32, max \|Δν_on\| / max \|Δν_off\| | 2.2e-4 / 2.0e-4 | 6e-5 / 6e-5 | 3e-5 / 2e-5 | 1e-5 / 1e-5 | ℓ/8 |
| 64 | 2.0e-4 / 1.1e-4 | 9e-5 / 6e-5 | 3e-5 / 3e-5 | — | ℓ/4 |
| 128 | 2.1e-4 / 1.5e-4 | 6e-5 / 7e-5 | — | — | ℓ/2 |

(bisection resolution 3.9e-6.) The mean shifts are ≤ 4e-5 at every h. The window edges in mean
filling are therefore resolved by the grid to ~1e-5 already at h ≈ ℓ_B, while the window itself
is ~0.015–0.02 wide.

Window edges at the finest grid (4-adj; mean ± s.e.; median = where the ensemble wrapping
probability crosses 1/2):

| L / ℓ_B (finest h) | ν_on | ν_off | median ν_on | median ν_off | P_wrap(ν̄ = 1/3) |
|---|---|---|---|---|---|
| 32 (ℓ/8) | 0.32548 ± 0.00081 | 0.34046 ± 0.00092 | 0.32635 | 0.33995 | 16/16 |
| 64 (ℓ/4) | 0.32412 ± 0.00113 | 0.34306 ± 0.00094 | 0.32536 | 0.34273 | 16/16 |
| 128 (ℓ/2) | 0.32043 ± 0.00182 | 0.34336 ± 0.00169 | 0.32056 | 0.34190 | 15/16 |

At ν̄ = 1/3 the wrapping cluster wound in both directions in 9/16, 5/16, 7/16 realisations
(L = 32, 64, 128); mean number of 4-clusters 1.1, 1.4, 2.6.

### 2. Q⋆ converges more slowly, with grid order rising from ≈1 to ≈2

Q⋆ at fixed ν̄, mean over realisations (`summary_Qfixed.csv`); the coarse grids systematically
*under*-count the pinned area:

| L | ν̄ | h = 2ℓ | ℓ | ℓ/2 | ℓ/4 | ℓ/8 | successive-difference ratios | extrapolated (± last correction) |
|---|---|---|---|---|---|---|---|---|
| 32 | 1/3 | 0.6621 | 0.6832 | 0.6936 | 0.6981 | 0.6992 | 2.0, 2.4, 3.9 | 0.6996 ± 0.0004 (± 0.024 s.e.) |
| 32 | 0.32 | 0.1773 | 0.1863 | 0.1909 | 0.1926 | 0.1932 | 2.0, 2.6, 3.3 | 0.1934 ± 0.0002 (± 0.035) |
| 64 | 1/3 | 0.3976 | 0.4159 | 0.4244 | 0.4278 | — | 2.1, 2.5 | 0.430 ± 0.002 (± 0.019) |
| 64 | 0.32 | 0.2809 | 0.2946 | 0.3008 | 0.3031 | — | 2.2, 2.7 | 0.3044 ± 0.0014 (± 0.011) |
| 64 | 0.30 | 0.0405 | 0.0431 | 0.0442 | 0.0447 | — | 2.3, 2.4 | 0.0450 ± 0.0004 (± 0.014) |
| 128 | 1/3 | 0.3006 | 0.3146 | 0.3214 | — | — | 2.0 | 0.328 ± 0.007 (± 0.017) |
| 128 | 0.32 | 0.2492 | 0.2606 | 0.2662 | — | — | 2.0 | 0.272 ± 0.006 (± 0.012) |

(Extrapolation: Richardson with the order implied by the last ratio; the quoted discretisation
error is the size of the last correction. Paired per-realisation differences behave the same way:
e.g. L = 32, ν̄ = 1/3, mean ΔQ vs h = ℓ/8: −0.037, −0.016, −0.0056, −0.0011.) The observed order
≈ 1 at h ≳ ℓ_B rising to ≈ 2 at h = ℓ/8 is an observation, not a derived rate.

**Q⋆ at the wrapping edges** inherits this drift, because the edges in ν̄ are fixed while Q⋆ at a
fixed ν̄ moves with h:

| L | Q⋆ at onset: 2ℓ → finest | Q⋆ at offset: 2ℓ → finest |
|---|---|---|
| 32 | 0.398 → 0.435 ± 0.021 (h = ℓ/8; last step +0.0011) | 0.458 → 0.494 ± 0.023 |
| 64 | 0.367 → 0.394 ± 0.021 (h = ℓ/4; last step +0.0031) | 0.358 → 0.382 ± 0.015 |
| 128 | 0.276 → 0.294 ± 0.018 (h = ℓ/2; last step +0.006) | 0.289 → 0.309 ± 0.014 |

So Q⋆ at wrapping converges in h (to ~1e-3 at L = 32), but it is **not universal**: the
realisation-to-realisation spread is large (s.d. ≈ 0.06–0.09) and the mean falls with L.

### 3. The 4- vs 8-adjacency bracket closes

Difference of the edges between the two adjacencies, max over realisations
(ν_on(4) − ν_on(8), ν_off(8) − ν_off(4); both ≥ 0 since 4-wrap ⇒ 8-wrap):

| L | h = 2ℓ | ℓ | ℓ/2 | ℓ/4 | ℓ/8 |
|---|---|---|---|---|---|
| 32 | 2.2e-4 / 1.9e-4 | 1.1e-4 / 1.6e-4 | 3e-5 / 4e-5 | 1e-5 / 2e-5 | < 5e-6 / < 5e-6 |
| 64 | 1.1e-3 / 5.8e-4 | 4.9e-4 / 2.1e-4 | 1.4e-4 / 1.0e-4 | 7e-5 / 2e-5 | — |
| 128 | 7.5e-4 / 8.8e-4 | 2.7e-4 / 4.0e-4 | 9e-5 / 1.6e-4 | — | — |

Mean bracket ≤ 2.3e-4 at h = 2ℓ, falling roughly ∝ h (∝ h¹·⁵ at L = 64). The diagonal-contact
convention matters only within a ν̄-interval that shrinks with h; in Q⋆ the two adjacencies are
identical by construction (same set).

### 4. Finite-size effects are large and not controlled

Between L = 32, 64 and 128 ℓ_B: Q⋆(1/3) = 0.70, 0.43, 0.33; the median window widens
(0.0136, 0.0174, 0.0213) and its edges move outward; the s.e. of the edges grows with L rather than
shrinking (0.0008 → 0.0018); Q⋆ at onset falls 0.435 → 0.394 → 0.294. None of these has saturated
at L = 128 ℓ_B ≈ 12 d. A likely cause (not tested here): for Poisson donors the bare potential
variance grows like log L (∫dq/q at small q, from V(q) ∝ e^{−qd}/q), and the pinned regions do not
screen; a periodic cell of side L simply omits q < 2π/L. No thermodynamic-limit threshold is
claimed.

### 5. Smaller synthetic gap (Δ = 0.02 E_C, L = 64 ℓ_B, seeds 1–8; tag `L64g02`)

Same picture: paired edge shifts vs h = ℓ/4 (4-adj) max 1.5e-4, 3e-5, 2e-5 at h = 2ℓ, ℓ, ℓ/2;
4/8 bracket max 4e-4/6e-4 at 2ℓ → 2e-5/4e-5 at ℓ/4; Q⋆(1/3) = 0.262, 0.282, 0.292, 0.295
(ratios 2.3, 2.8). For the same 8 realisations at h = ℓ/4:

| Δ / E_C | ν_on | ν_off | window width | Q⋆ at onset | Q⋆ at offset |
|---|---|---|---|---|---|
| 0.05 | 0.32399 | 0.34233 | 0.0183 | 0.385 | 0.390 |
| 0.02 | 0.32517 ± 0.0020 | 0.34117 ± 0.0012 | 0.0160 | 0.290 ± 0.021 | 0.298 ± 0.022 |

Q⋆ at wrapping depends on the gap: it is not a universal percolation number for this model.
