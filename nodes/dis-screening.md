# dis-screening — nonlinear screening solver (Route A, stage 3 front end)

Status: **draft** (worker: Opus 5.5, 2026-12-07). Not reviewed. Nothing here is established.

## Statement

Given a disorder potential energy V_dis(r) in the electron plane (from a donor configuration, or any
periodic grid), the clean liquid's energy function μ(ν) at fixed B (tabulated; jumps of μ = cusps of
f = charge gaps at incompressible fillings), a mean filling ν̄ and a temperature T, the code computes
the unique minimiser ν(r) of the discretised Thomas–Fermi/LDA functional on a periodic grid, a
convergence certificate (Euler–Lagrange residual), and statistics of the incompressible regions
(area fraction and percolation per fraction), and writes local filling maps for node tr-local.

Functional (dictionary units; ℓ_B lengths, E_C energies; n = ν/(2πℓ²)):

    E[n] = ∫ f(n(r),T) d²r + ½ ∫∫ δn(r) V(r−r') δn(r') + ∫ n(r) V_dis(r),   V(q) = e²F(q)/(2εε₀q)

In ν variables, with F(ν) = ∫μ dν (energy per flux quantum), the discretised functional on an
N_x×N_y periodic grid is

    G[ν] = (1/N) Σ_i [ F(ν_i) + ½ ν_i ψ_i + V_i ν_i ],   ψ = W⋆ν,  W(q) = F(q)/(qℓ) [E_C],  W(0)=0,

minimised subject to mean(ν) = ν̄ (neutrality; the q = 0 Coulomb term is cancelled by the
background) and ν_i ∈ [ν_min, ν_max] (the table range). E/A = G/(2πℓ²). Check of the prefactor:
ψ(q) = V(q) δn(q) = V(q) δν(q)/(2πℓ²) = (2πF/(qℓ))E_Cℓ² δν/(2πℓ²) = W(q) δν(q). ✓

Euler–Lagrange (KKT) condition: there is a constant λ (electrochemical potential) with

    λ − ψ_i − V_i ∈ ∂F(ν_i)   for every cell i,

i.e. compressible cells have μ(ν_i) + ψ_i + V_i = λ; a cell pinned at an incompressible filling ν_k
has λ − ψ_i − V_i anywhere inside the gap [μ⁻(ν_k), μ⁺(ν_k)]; at the table ends the normal cone of
the box applies.

## Hypotheses (named; what is known about the error)

- **H1 (local density / Thomas–Fermi).** The energy is local in ν(r) with the clean, uniform-system
  f(ν,T); gradient and nonlocal correlation corrections are dropped. Valid when ν varies on length
  scales ≫ ℓ_B and ≫ the quasiparticle size. Error: not quantified here; it fails for features of
  width ~ℓ (e.g. CSG strips narrower than a few ℓ, cf. CSG 1992 discussion of a_k vs λ). The grid
  cell is the averaging length of the local filling (dictionary "Local filling").
- **H2 (electrostatics).** Electrons in one plane with the e–e form factor F(q) (dictionary), in a
  homogeneous dielectric ε; no gates, no surface/image charges (CSG Eq. (19′) case, not Eq. (19)).
  Error: image charges change the kernel at q ≲ 1/(distance to surface); not included.
- **H3 (Hartree).** Coulomb interaction beyond f enters only through the Hartree term (mean field).
  Exchange–correlation is only in f (via H1).
- **H4 (convexity).** μ(ν) has non-negative jumps and c := max(0, −min dμ/dν) < W_min := min_{q≠0}
  W(q) on the grid. Without this the minimisation problem is not convex and the solver refuses.
  Real energy functions have negative compressibility (dμ/dν < 0 in places): then H4 restricts the
  grid spacing h from below (W_min ≈ F(q_max)/q_max with q_max = π√2/h), which is consistent with H1.
- **H5 (temperature; "rigid effective DOS").** f(ν,T) is obtained from the T=0 table by
  n_T(w) = ∫ n_0(w+s) k_T(s) ds, k_T(s) = (4kT)⁻¹sech²(s/2kT), n_0 = (∂F)⁻¹ the T=0 Thomas–Fermi
  map. Exact for independent particles with DOS dn_0/dw; for an interacting liquid it is a model
  (thermal activation across a gap Δ then goes like e^{−Δ/2kT}, the measured activation form, but its
  prefactor and any T-dependence of the gap are not derived). If cl-gaps supplies f(ν,T) directly,
  pass that table instead and H5 is not used.
- **H6 (discretisation).** Periodic box (finite-size cut-off q_min = 2π/L), spectral (exact-in-q)
  Coulomb kernel on the grid, piecewise-linear μ(ν) between table nodes; T>0 tables are tabulated
  on a w-grid of spacing kT/48 near the corners (interpolation error ≤ 1e-5 in ν tested).

## Convexity and uniqueness (argument)

⟨1⟩1. The quadratic part Q(ν) = ½ ν·Kν, K the circulant convolution with the real even W, has
eigenvalues W(q) on the plane waves; on the constraint set mean(ν)=ν̄ the q=0 mode is fixed, so on
the affine constraint set Q is strongly convex with modulus W_min > 0 (W(q) > 0 for q ≠ 0 because
F(q) > 0 for the form factors used: F ≡ 1 and Fang–Howard). Pf: Fourier diagonalisation.
⟨1⟩2. Σ_i [F(ν_i) + (c/2)ν_i²] + box indicator is convex: each F + (c/2)ν² has nondecreasing
derivative μ + cν (slopes ≥ −c offset, jumps ≥ 0). Pf: H4.
⟨1⟩3. G = [⟨1⟩2 part] + [Q − (c/2)|ν|²] + linear: on the constraint set the second bracket is
strongly convex with modulus W_min − c > 0 (H4). Hence G is strongly convex there; the minimiser
exists (box compact) and is unique.
⟨1⟩4. The constraints are affine and the box has non-empty interior containing a feasible point when
ν_min < ν̄ < ν_max, so KKT conditions are necessary and sufficient: ν is the minimiser iff ∃λ with
λ − ψ_i − V_i ∈ ∂F(ν_i) + N_box(ν_i) ∀i. Pf: standard KKT theory for convex problems with affine constraints (no local source in refs/;
not cited to a theorem number).
⟨1⟩5. Hence res(ν) := ½ max(0, max_i(u_i + lo_i) − min_i(u_i + hi_i)), u = ψ+V, [lo_i,hi_i] =
∂F(ν_i) (±∞ at box ends), is zero iff ν is the minimiser; it is the smallest sup-norm violation of
the EL condition over all constant λ (optimal λ = midpoint). QED (argument; not a reviewed proof).

## Algorithm

FISTA (accelerated proximal gradient) with gradient-based adaptive restart on the smooth part
½ν·Kν + V·ν − (c/2)|ν|² (gradient ψ + V − cν, Lipschitz W_max − c, step t = 1/(W_max − c)); the
nonsmooth part Σ[F(ν_i) + (c/2)ν_i²] + box + mean constraint has an exact prox: per cell the
piecewise-linear monotone equation y ∈ ν(1+tc) + tμ(ν) is solved by binary search over the
thresholds (cells landing in a jump interval are returned exactly at the cusp ν_k — exact pinning,
no smoothing), and the mean constraint by a scalar shift τ found with bracketed Newton (piecewise
linear, terminates in a few steps). Coulomb by real FFTs. Stopping: ν-tolerant EL residual < tol.

The residual floor: inside a thermally smoothed gap dμ/dν ~ e^{Δ/2kT}, so the strict residual has a
floating-point floor slope·eps (observed: 1.2e-9 E_C at kT = Δ/40, never decreasing). The stopping
residual therefore allows each cell to move by δν = 1e-12 (lo_i = lo(ν_i−δν), hi_i = hi(ν_i+δν)):
it certifies that a ν within 1e-12 of the output in every cell satisfies EL to within the
residual. Both residuals are written to the sidecar.

T = 0 with cusps is solved directly (no continuation in T needed); T > 0 uses the smooth H5 table.

## What was built

- `src/dis-screening/dis-screening.jl` — module `DisScreening` (includes the files below).
- `src/dis-screening/energyfunction.jl` — `EnergyFunction` (piecewise-linear μ(ν) with jumps),
  table I/O (`load_energy_function`/`write_energy_function`: CSV `nu,mu`, a repeated ν marks a jump,
  left limit first; `# mu_unit = "..."` comment), `add_jump`, `ef_from_dos_boxes` (independent
  levels with flat-top DOS), `n0`, `nT` (closed form: ramps → kT·softplus, steps → logistic),
  `thermal_smooth` (H5).
- `src/dis-screening/solver.jl` — `Grid`, Coulomb kernel `W(q)=F(q)/q` (`fang_howard(b)` form
  factor available), `solve_screening` (FISTA + exact prox + mean constraint), `el_residual`,
  `linear_response` (exact linear TF response), `energy`.
- `src/dis-screening/analysis.jl` — `incompressible_mask` (w = λ − u inside the T=0 gap, shrunk by
  a margin), `pinned_mask`, `clusters` (4-connected, periodic, with winding/wrapping detection),
  `mask_stats`, `incompressible_stats` (per fraction: area, #clusters, largest cluster, wrapping in
  x/y of the region and of its complement).
- `src/dis-screening/io.jl` — `.npy` reader (checked against NumPy: shape and C-order indexing),
  `load_dis_donors` (reads `runs/dis-donors/<sample>/potential_bare_meV.npy` + `sidecar.toml`:
  axis 1 = x, axis 2 = y, `box_nm`, `grid`), `donor_potential` (exact Fourier sum for point donors at
  distance d, test/demo only), `random_donors`, `write_case`.
- `src/dis-screening/physical.jl` — SI constants, `load_materials` (data/materials/gaas.toml:
  m*, ε, g*), `scales(mat,B)` (ℓ_B, E_C, ħω_c, E_Z), `n_cm2_to_B`, and
  `ef_synthetic_ll` — **SYNTHETIC** energy function for demos: free spin-split LLs with a flat-top
  DOS of chosen width plus jumps of chosen size at chosen fractions. Its gap sizes are arbitrary
  placeholders, not literature values and not a model of record.
- `src/dis-screening/run_bscan.jl` — B-scan driver (one donor configuration, fixed n, ν̄ grid):
  writes `runs/dis-screening/<case>/stats.csv`, maps `nu<ν̄>/` and `sidecar.toml`.
- `test/dis-screening/runtests.jl` — 59 tests, 39 s on 2 threads (machine under load ~70).

## How it was checked (test/dis-screening/runtests.jl; all energy functions synthetic)

| Test | Compared against | Result | Tolerance |
|---|---|---|---|
| Table/jumps/primitive | hand-computed F(1), subdifferentials, box-DOS gap edges | exact | 1e-12 |
| `nT` closed form | direct `quadgk` convolution of n_0 with k_T (3 overlapping/separated boxes, kT=0.03) | agree | rtol 1e-8 |
| `nT` for a pure gap | analytic sum of two Fermi functions | agree | rtol 1e-12 |
| `thermal_smooth` table | n_T(μ_T(ν)) = ν at ν = 0.2, 0.99, 1, 1.01, 2.5 | agree | 1e-5 |
| Linear screening, single Fourier mode (q=(3,2)·2π/80, 48² grid), F=1 and Fang–Howard b=0.7/ℓ | exact δν(q) = −V(q)/(W(q)+dμ/dν) | max err 5.0e-14 / 4.5e-13 | 1e-9 |
| Neutrality | mean ν = ν̄ | |Δ| ≤ 1e-13 | 1e-13 |
| Perfect screening (μ flat), random donors 64² | ψ+V = const; = linear response with χ⁻¹=0 | spread < 2e-10 | 2e-10 / 1e-8 |
| **CSG strip** (1D, N=8000, L=1000ℓ, h=0.125ℓ; ν_lin = ν*−0.3cos(kx), gradient g=δk) | exact strip: b² = 2Δ/(πg), ν = ν* + g·sgn(x)·√(x²−b²) outside (derived below; = CSG Eq. (20) with the homogeneous-dielectric correction of Eq. (19′)) | Δ=0.02: width 5.125 vs 2b = 5.198 ℓ; Δ=0.05: 8.125 vs 8.219 ℓ (under by < 1h); profile error/(g b) = 0.0013, 0.0031 on 1.5b<|x|<3b; width ratio vs √(Δ₂/Δ₁) within 5 % | width 2.5h + 1 %; profile 2 % |
| 2D donors, cusped two-level ladder + jump at 1/3 (64², d = 5ℓ) | EL residual, neutrality, `incompressible_mask == pinned_mask` at T=0, 20 random mean-preserving perturbations never lower G | residual 4e-11, 13 % of the area pinned at 1/3 for ν̄ = 0.4; ν=1 pinned area > 0 for ν̄ = 0.9 | — |
| T → 0 | ‖ν_T − ν_0‖∞ at kT = 0.02, 0.005, 0.00125 | 0.030, 0.0125, 0.0033 (monotone ↓) | strictly decreasing |
| Percolation | band wraps in x only; two separate clusters don't wrap | ✓ | exact |
| Non-convexity guard | μ with dμ/dν = −5 > W_min refused; weakly negative (−0.05) solved | ✓ | — |

### CSG strip: exact solution used by the test (own derivation, consistent with CSG 1992)

Homogeneous dielectric, W(q) = 1/|q| (F=1): ψ(x) = −(1/π)∫ln|x−x'| δν(x') dx'. Write
ν = ν_lin + ρ with ν_lin = ν* + g x perfectly screened (ψ_lin + V = const). The step μ(ν) = Δθ(ν−ν*)
with perfect compressibility on both sides requires: ψ_ρ constant for |x| > b with a total drop −Δ
across the strip; ρ = −g x inside (ν pinned at ν*). With Φ harmonic off the plane and E = Φ_x − iΦ_z
analytic in the upper half plane, Re E = 0 on |x|>b and Im E = ρ = −gx on |x|<b. Writing
R = √(ζ²−b²), Re(E·R) = g x √(b²−x²) on |x|<b, 0 outside; Schwarz's formula with
(1/π)∫_{−b}^{b}√(b²−t²)/(ζ−t)dt = ζ − R gives E = −igζ + i[g ζ² − g b²/2 + c]/R. Regularity of the
field at x = ±b fixes c = −g b²/2, so Re E = −g√(b²−x²) inside, and the potential drop
∫Re E dx = −πg b²/2 = −Δ gives **b² = 2Δ/(πg)**, full width **a² = 8Δ/(πg)** (ℓ, E_C units).
Outside, ρ = g(sgn(x)√(x²−b²) − x), i.e. ν = ν* + g·sgn(x)√(x²−b²).
Conversion to CSG: their Eq. (20), a₁² = 2εħω_c/(π²e² dn/dx) (Gaussian units), is for electrons on
the surface of a half-space ε (field only in z<0, their Eqs. (2),(19)); for a 2DEG inside a
homogeneous ε they state (Eq. (19′) and text below it) that a is larger by 2^{1/2}, i.e.
a² = 4εΔ/(π²e² n′) (Gaussian) = 16εε₀Δ/(πe² n′) (SI) = 8Δℓ/(πE_C ν′) with n′ = ν′/(2πℓ²) and
E_C = e²/(4πεε₀ℓ). This equals the formula above. The local version at a single crossing is what the
test checks; the global strip positions (CSG Eq. (12)) are a separate gate-geometry result and are
not tested.

## Results

### Demo B-scan (SYNTHETIC energy function; pipeline demonstration only)

`runs/dis-screening/demo-synthetic/` — `stats.csv` (81 values of ν̄ = 0.25…2.25, step 0.025,
B = 16.5…1.84 T; one row per (ν̄, margin_kT ∈ {0, 3}, jump)), maps `nu0.325/ nu0.500/ nu0.675/
nu1.000/ nu1.500/ nu2.000/` (`nu.csv`, `screened_potential.csv`, `sidecar.toml`), `sidecar.toml`.
Heavy job `dis-screening-bscan` (2 threads, 1291 s; log runs/logs/heavy-dis-screening-bscan.log).
All 81 solves converged: ν-tolerant EL residual ≤ 1.0e-7 E_C, 460–1350 iterations.

Incompressible area fraction (margin 3kT), selected ν̄ — **synthetic energy function, demo only**:

| ν̄ | B (T) | 1/3 | 2/5 | 3/5 | 2/3 | 2 |
|---|---|---|---|---|---|---|
| 0.300 | 13.79 | 0.096 | 0 | 0 | 0 | 0 |
| 0.325 | 12.73 | 0.240 | 0.001 | 0 | 0 | 0 |
| 0.400 | 10.34 | 0.006 | 0.186 | 0 | 0 | 0 |
| 0.600 | 6.89 | 0 | 0 | 0.125 | 0.034 | 0 |
| 0.675 | 6.13 | 0 | 0 | 0.028 | 0.125 | 0 |
| 1.000 | 4.14 | 0 | 0 | 0 | 0 | 0 |
| 1.900 | 2.18 | 0 | 0 | 0 | 0 | 0.335 |
| 2.000 | 2.07 | 0 | 0 | 0 | 0 | 0.529 |
| 2.100 | 1.97 | 0 | 0 | 0 | 0 | 0.378 |

Percolation (wrapping) of an incompressible region occurs only for ν = 2 at ν̄ = 2.000; the
synthetic fractional regions (≤ 24 % of the area) never wrap. The ν = 1 region is empty at margin
3kT for every B because the synthetic spin gap (bare |g*|, E_Z ≈ 0.12 meV at 4 T, minus the 0.1 meV
DOS width) is ≈ kT; for B < 3.9 T the boxes overlap and there is no ν = 1 jump at all (NaN rows).
rms(ν − ν̄) grows from 0.018 (16.5 T) to 0.155 (1.84 T). These numbers describe the synthetic
input, not GaAs: they show the pipeline runs end to end and nothing more.

Inputs: Poisson donor sheet generated in `run_bscan.jl` (DEMO parameters, not a real sample:
n = n_d = 1e11 cm⁻², spacer 80 nm, Fang–Howard b = 0.2/nm, 4 µm box, 256² grid, h = 15.6 nm,
seed 1; bare potential rms 8.9 meV); materials from data/materials/gaas.toml (m* = 0.067, ε = 12.6,
g* = −0.44); T = 0.3 K under H5; energy function `ef_synthetic_ll`: spin-split free LLs with 0.1 meV
flat-top DOS width and synthetic jumps of 0.02 E_C at ν = 1/3, 2/5, 3/5, 2/3.

## Unresolved / failed

- **No real energy function yet.** All results use synthetic μ(ν). The project's μ(ν) (with its
  negative compressibility and gaps) must come from cl-gaps; the file interface is
  `load_energy_function` (CSV `nu,mu`, repeated ν = jump). To be reconciled with cl-gaps' format.
- **Not yet reconciled with th-screening** (nodes/th-screening.tex is a skeleton at the time of
  writing). Its Step ⟨1⟩3 ("minimise the fixed-density functional and determine pinning") should be
  compared with the functional and KKT conditions stated here.
- **Incompressibility at T>0 is a convention.** At T>0 no cell is exactly pinned. The stats report
  the area where w = λ−u lies inside the T=0 gap shrunk by margin·kT at both edges, for margin 0 and
  3. In the 64² smoke run at ν̄ = 0.3 with margin 0, 99.9 % of the area was "inside the 1/3 gap"
  while the mean filling was 0.3: the electrochemical potential sat within ~kT of the gap edge,
  where H5 gives a large thermally activated density. Margin 0 is therefore not a measure of
  incompressibility at T>0; for transport, tr-local should use ν(r) (or w(r)) directly, not the mask.
- **Negative compressibility.** Supported only while H4 holds on the chosen grid; a convex-envelope
  (Maxwell) option is not implemented (it would be a modelling choice to be made by th-screening).
- **H1 is not tested:** LDA validity for strips of width ~ℓ is not addressed; the CSG test is a test
  of the solver's mathematics, not of the physics at that scale.
- **No gates/images (H2).** The CSG half-space case (Eq. (19)) is not implemented.
- **dis-donors input**: the reader matches dis-donors' `make_run.py` format (checked by reading the
  code and a NumPy round trip), but no dis-donors realisation existed when this was written, so no
  run used one.
- **Convergence rate** is ~√(W_max/W_min) iterations per e-fold: 1D CSG case (κ ≈ 4000) took
  ~13 000 iterations to 1e-10; 256² donor maps ~500–900 iterations to 1e-7 (≈ 20 s each, 2 threads).

## Proposed dictionary entries

- **Energy function μ(ν) (fixed B).** μ(ν) = ∂F/∂ν, F(ν) = energy per flux quantum of the uniform
  clean liquid (with neutralising background), so the energy per area is F/(2πℓ_B²). A charge gap at
  ν_k is a jump μ⁺(ν_k) − μ⁻(ν_k) > 0 (cusp of F). [Check against th-gaps' Δ_c definition: for a
  thermodynamic system the jump of μ equals Δ_c; to be confirmed by th-gaps.]
- **Electrochemical potential λ and local w.** λ = constant of the EL condition; w(r) = λ − ψ(r) −
  V_dis(r) is the local chemical potential available to the liquid; incompressible at ν_k where
  w ∈ (μ⁻(ν_k), μ⁺(ν_k)).
- **Coulomb kernel in filling units.** W(q) = V(q)/(2πℓ_B²), i.e. in units of E_C
  W(q) = F(q)/(qℓ_B); the Hartree potential energy is ψ(q) = W(q) δν(q).

## References fetched

None fetched. Used: `refs/chklovskii-1992-edge/paper.pdf` (scanned PDF, read as images; Eqs. (2),
(19), (19′), (20), (25)–(27) and the text after Eq. (29)). Note: `refs/README.md` had no row for this
folder at the time of reading (gt-library's index).
