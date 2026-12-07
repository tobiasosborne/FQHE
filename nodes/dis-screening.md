# dis-screening — nonlinear screening solver (Route A, stage 3 front end)

Status: **draft**, revised after round-1 review (FIX NEEDED, GPT-6.2 Sol). Worker: Opus 5.5,
2026-12-07. Not re-reviewed. Nothing here is established. All energy functions used so far are
SYNTHETIC; no physical number about GaAs follows from this node yet.

## Statement

Given a disorder potential energy V_dis(r) in the electron plane (from a donor configuration, or any
periodic grid), the clean liquid's electron chemical potential μ(ν) at fixed B (tabulated; a jump
Δ_μ of μ is a cusp of F, i.e. an incompressible filling), a mean filling ν̄ and a temperature T, the
code computes the unique minimiser ν(r) of the discretised Thomas–Fermi/LDA functional on a periodic
grid, a **certified a-posteriori bound on the distance to that minimiser** (for the coupled,
neutrality-constrained problem), the coupled KKT residual, and diagnostic statistics of the
incompressible regions; it writes local filling maps ν(r) for node tr-local.

**Chemical-potential jump vs charge gap.** Δ_μ = μ⁺ − μ⁻ is the electron addition minus removal
energy per electron at fixed B. It is *not* the dictionary charge gap Δ_c (energy of one elementary
quasiparticle–quasihole pair at infinite separation). Under the charge-counting and unbinding
hypotheses G1–G2 of the accepted node th-gaps, adding one electron at ν = p/D creates D
quasiparticles, and the jump is Δ_μ = D·Δ_c (th-gaps step ⟨2⟩4; dictionary "Charge gap",
last sentence). At 1/3 this is a factor of three. Everything in this node (code, files, tables) is
in terms of Δ_μ.

**Connectivity is a diagnostic only.** By advisor ruling after th-screening round 2, wrapping /
connectivity of the incompressible set is not part of the pipeline: it is studied by node
th-spanning (which reads `src/dis-screening/analysis.jl`). Nothing in the pipeline may depend on it.
**tr-local should use the filling map ν(r) (`nu.csv`), not the incompressibility masks.**

Functional (dictionary units; ℓ_B lengths, E_C energies; n = ν/(2πℓ²)); it is th-screening's
functional, Eq. (sc:functional), step ⟨1⟩5, with u(n;B) → F and the neutraliser n₀ = n̄:

    E[n] = ∫ f(n(r),T) d²r + ½ ∫∫ δn(r) V(r−r') δn(r') + ∫ n(r) V_dis(r),   V(q) = e²F(q)/(2εε₀q)

In ν variables, with F(ν) = ∫μ dν (energy per flux quantum), the discretised functional on an
N_x×N_y periodic grid (N = N_xN_y cells) is

    G[ν] = (1/N) Σ_i [ F(ν_i) + ½ ν_i ψ_i + V_i ν_i ],   ψ = W⋆ν,  W(q) = F(q)/(qℓ) [E_C],  W(0)=0,

minimised subject to mean(ν) = ν̄ (neutrality; the q = 0 Coulomb term is cancelled by the
background) and ν_i ∈ [ν_min, ν_max] (the table range). E/A = G/(2πℓ²). Prefactor check:
ψ(q) = V(q) δn(q) = V(q) δν(q)/(2πℓ²) = (2πF/(qℓ))E_Cℓ² δν/(2πℓ²) = W(q) δν(q). ✓

KKT condition (th-screening Eq. (sc:kkt), step ⟨2⟩2, on the grid): there is a constant λ
(electrochemical potential) with

    λ − ψ_i − V_i ∈ ∂F̃(ν_i)  for every cell i,   ∂F̃(ν) := ∂(F + cν²/2 + I_box)(ν) − cν,

where ∂ is the convex subdifferential (applied to the convex function F + cν²/2 + I_box, H4) and
I_box the indicator of [ν_min, ν_max]. Compressible cells have μ(ν_i) + ψ_i + V_i = λ; a cell at a
cusp ν_k has λ − ψ_i − V_i ∈ [μ⁻(ν_k), μ⁺(ν_k)]; at the table ends the normal cone of the box
applies.

## Hypotheses (named; what is known about the error)

- **H1 (local density / Thomas–Fermi).** The energy is local in ν(r) with the clean, uniform-system
  f(ν,T); gradient and nonlocal correlation corrections are dropped. Valid when ν varies on length
  scales ≫ ℓ_B and ≫ the quasiparticle size. Error: not quantified here; it fails for features of
  width ~ℓ (e.g. CSG strips narrower than a few ℓ). The grid cell is the averaging length of the
  local filling (dictionary "Local filling").
- **H2 (electrostatics).** Electrons in one plane with the e–e form factor F(q) (dictionary), in a
  homogeneous dielectric ε; no gates, no surface/image charges (CSG Eq. (19′) case, not Eq. (19)).
  Error: image charges change the kernel at q ≲ 1/(distance to surface); not included.
- **H3 (Hartree).** Coulomb interaction beyond f enters only through the Hartree term (mean field).
  Exchange–correlation is only in f (via H1). The input μ(ν) must therefore *exclude* the
  macroscopic direct (Hartree) term (th-screening ⟨1⟩5: "neutral, clean u").
- **H4 (convexity on the grid).** μ(ν) has non-negative jumps, every retained nonzero-mode multiplier
  W(q) of the grid is finite and > 0, and c := max(0, −min dμ/dν) < W_min := min_{q≠0} W(q) over
  all nonzero modes of the grid. This is a *sufficient* condition for strong convexity of G on the
  constraint set (modulus W_min − c in the unnormalised sum) and is the solver's acceptance criterion
  (`setup`/`kernel_bounds` refuse otherwise). c = W_min still gives a convex (not strongly convex)
  functional; it is refused because the certificate needs a contraction factor κ < 1. This is
  th-screening ⟨2⟩4's "sufficient extension on a finite grid" with M = c. Real energy functions
  have negative compressibility in places: H4 then bounds the grid spacing h from below
  (W_min ≈ F(q_max)/q_max, q_max = π√2/h), consistent with H1. th-screening ⟨2⟩4 shows a
  −|n−n_⋆|^{3/2} cusp model fails this test for every finite M; such an input would be refused.
- **H5 (temperature; "rigid effective DOS").** f(ν,T) is obtained from the T=0 table by
  n_T(w) = ∫ n_0(w+s) k_T(s) ds, k_T(s) = (4kT)⁻¹sech²(s/2kT), n_0 = (∂F)⁻¹ the T=0 Thomas–Fermi
  map. **Requires a monotone (nondecreasing) T=0 μ(ν)** to define n_0; the code refuses a
  descending branch here even when the Hartree term would stabilise the full grid objective under
  H4. Exact for independent particles with DOS dn_0/dw; for an interacting liquid it is a model.
  In the model, the midgap thermal occupation inside a jump scales as exp(−Δ_μ/(2kT)); identifying
  that with a measured transport activation energy (dictionary Δ_act) requires additional physics
  and is not claimed. If cl-gaps supplies f(ν,T) (as μ = ∂f/∂ν at fixed T, format below with
  kT_EC > 0) that table is used directly and H5 is not used (th-screening ⟨2⟩5).
- **H6 (discretisation).** Periodic box (finite-size cut-off q_min = 2π/L), spectral (exact-in-q)
  Coulomb kernel on the grid, piecewise-linear μ(ν) between table nodes. H5 tables are tabulated on
  a w-grid of spacing kT/48 within 40kT of every corner; points whose n_T increment is < 1e-13
  (relative) are dropped, so deep inside a gap the T>0 table has small residual μ jumps at a
  filling resolution 1e-13. The interpolation check n_T(μ_T(ν)) = ν to 1e-5 was done at **five
  fillings of one table** (test 2) only; it is not a global bound.

## Convexity and uniqueness (argument)

⟨1⟩1. The quadratic part Q(ν) = ½ ν·Kν, K the circulant convolution with the real even W, has
eigenvalues W(q) on the plane waves; on the constraint set mean(ν)=ν̄ the q=0 mode is fixed, so on
the affine constraint set Q is strongly convex with modulus W_min > 0 provided *every* nonzero mode
has W(q) > 0 (H4; checked on all modes by `kernel_bounds`). Pf: Fourier diagonalisation.
⟨1⟩2. Σ_i [F(ν_i) + (c/2)ν_i²] + box indicator is convex: each F + (c/2)ν² has nondecreasing
derivative μ + cν (slopes ≥ −c offset, jumps ≥ 0). Pf: H4.
⟨1⟩3. G = [⟨1⟩2 part] + [Q − (c/2)|ν|²] + linear: on the constraint set the second bracket is
strongly convex with modulus W_min − c > 0 (H4). Hence G is strongly convex there; the minimiser
exists (box compact) and is unique.
⟨1⟩4. The constraints are affine and the box has non-empty interior containing a feasible point when
ν_min < ν̄ < ν_max, so KKT conditions are necessary and sufficient: ν is the minimiser iff ν is
feasible and ∃λ with λ − ψ_i − V_i ∈ ∂F̃(ν_i) ∀i. Pf: th-screening ⟨2⟩2 (accepted; the same
argument on the grid); no further source.
⟨1⟩5. For a **feasible** ν (mean ν̄, inside the box) with ψ = Wν, the strict fixed-field residual
res(ν) := ½ max(0, max_i(u_i + lo_i) − min_i(u_i + hi_i)), u = ψ+V, [lo_i,hi_i] = ∂F̃(ν_i), is zero
iff ν is the minimiser (⟨1⟩4). It is the smallest sup-norm violation of the KKT inclusion over
constant λ at *fixed* u. QED (argument; not a reviewed proof).

A positive res(ν) does not by itself bound ‖ν − ν*‖, and in floating point res has a floor
slope·eps where dμ/dν is huge (T>0 tables). Convergence is therefore certified differently (next).

## Convergence certificate (replaces the round-1 "ν-tolerant residual")

Notation: N·G = h(ν) + s(ν) with s(ν) = ½ν·Kν + V·ν − (c/2)|ν|² (gradient (K − cI)ν + V) and
h(ν) = Σ_i[F(ν_i) + (c/2)ν_i²] + I_box; H = {ν : mean ν = ν̄}; step t = 1/(W_max − c);
T(x) := prox_{t(h + I_H)}(x − t∇s(x)), the mean-constrained proximal-gradient map (computed
exactly up to rounding by `prox_mean!`: per cell a piecewise-linear monotone inverse, plus a scalar
multiplier τ for neutrality). Norms are Euclidean over cells (no 1/N).

⟨2⟩1. T is a contraction on H with factor κ = max_{q≠0}|1 − t(W(q) − c)| = 1 − (W_min − c)/(W_max − c) < 1.
Pf: for x, y ∈ H, d = x − y has mean zero and (K − cI) maps mean-zero vectors to mean-zero vectors
with eigenvalues W(q) − c ∈ [W_min − c, W_max − c]; so the gradient steps differ by (I − t(K − cI))d,
of norm ≤ κ‖d‖. The prox of the closed convex function t(h + I_H) is (firmly) nonexpansive. H4.
⟨2⟩2. T(x) = T(x̂) for x̂ = x − (mean x − ν̄)·1. Pf: K annihilates constants, so the gradient step
moves by the constant (1 + tc)(mean x − ν̄); prox_{t(h+I_H)}(y + a·1) = prox_{t(h+I_H)}(y) because
the neutrality multiplier τ absorbs a constant shift (the KKT system of the prox is invariant).
⟨2⟩3. The minimiser x* is the unique fixed point of T in H (⟨1⟩3, ⟨1⟩4 and the prox optimality
condition). Hence for any x, with x̂ ∈ H:
‖x̂ − x*‖ ≤ ‖x̂ − T x̂‖ + ‖T x̂ − T x*‖ ≤ ‖x̂ − Tx‖ + κ‖x̂ − x*‖, so
**‖x̂ − x*‖ ≤ (√N|mean x − ν̄| + ‖x − T̃x‖ + ε_T)/(1 − κ)**, where T̃x is the computed image and
ε_T ≥ ‖T̃x − Tx‖. The returned filling is x⁺ = T̃x, with **‖x⁺ − x*‖ ≤ ε_T + κ‖x̂ − x*‖ =: D**
(`dist_bound`). Since ‖·‖_∞ ≤ ‖·‖₂, D bounds the sup-norm error in every cell; D/√N bounds the rms.
⟨2⟩4. Coupled KKT residual at x⁺. The prox optimality gives, with λ := τ/t,
λ − u_i(x⁺) + e_i ∈ ∂F̃(x⁺_i), e = (x − x⁺)/t + (K − cI)(x⁺ − x), where u(x⁺) = Kx⁺ + V is the
Hartree field *updated* at x⁺ and x⁺ satisfies neutrality (up to the reported floating-point mean
error). `residual` = ‖e‖_∞ (energy units) is computed explicitly. This is the residual of the
coupled system (Hartree updated, neutrality kept), not of independent cells at fixed field.
⟨2⟩5. Floating point (a **model**, not an interval bound): ε_T = ε_y + ε_prox with
 (a) ε_y: error of y = x − t(Kx + V − cx): FFT error modelled as eps·(14 log₂N + 4)·W_max·‖x‖₂ (twice
     the radix-2 bound of Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
     Thm 24.2, quoted from memory, not from a local copy — see Unresolved), times t, plus
     elementwise roundings; the prox is nonexpansive so δy passes with factor 1. The FFT model is
     checked against a 256-bit BigFloat direct DFT on three small grids (test 9): actual errors
     ≈1e-16, model ≈2e-14.
 (b) ε_prox: per-cell rounding ρ_i of prox1 (first-order model, `prox1_err`) in ℓ2, plus the error
     of the multiplier τ: all components of p(y + τ̃) − p(y + τ*) share a sign (p monotone), so
     their ℓ2 norm is ≤ min(N·δm, √N·Δτ), δm = |mean(x⁺) − ν̄| (Neumaier sum) + summation error +
     mean ρ, and Δτ a bracket from a lower bound on the slope of m(τ) = mean p(y + τ) (`tau_bound`).
 With N = 65536 and W_max/W_min ≈ 800 (demo grids) the floor of D is ≈ 1e-7–3e-7 in filling;
 the demo uses tol = 1e-6. For the 1D CSG test (N = 8000, κ = 0.99975) the floor is ≈ 1e-8.
⟨2⟩6. Stopping rule: every 10 FISTA iterations the certificate is evaluated at x = T̃(x_k)
(one extra compensated step, removing the iterate's own mean error); stop when D < tol. The
fixed-field residuals are kept as **diagnostics only**: `residual_strict` (δν = 0) and
`residual_local` (each cell's ∂F̃ widened to its extremes over [ν_i − 1e-12, ν_i + 1e-12]; fixed
field, mean unconstrained — a zero value does **not** certify anything, see the 3-cell
counterexample in test 8).

## Algorithm

FISTA (accelerated proximal gradient) with gradient-based adaptive restart on the smooth part s,
step t = 1/(W_max − c); the nonsmooth part h + I_H has an exact prox: per cell the piecewise-linear
monotone equation y ∈ ν(1+tc) + t∂F(ν) is solved by binary search over the thresholds (cells landing
in a jump interval are returned exactly at the cusp ν_k), and the mean constraint by a scalar shift
τ found with bracketed Newton (piecewise linear, terminates in a few steps). Coulomb by real FFTs.
Convergence: certificate ⟨2⟩3–⟨2⟩6. T = 0 with cusps is solved directly; T > 0 uses the smooth
H5 table (or a supplied finite-T table).

## Incompressible regions: declared criteria (diagnostic statistics)

- **T = 0: filling criterion** (th-screening ⟨2⟩3, "use the solved density to measure pinned area").
  Mask = {i : |ν_i − ν_k| ≤ tol}, default tol = D (cells within the certified distance of ν_k cannot
  be resolved); `area_exact` reports the exactly pinned prox output (|ν_i − ν_k| = 0) alongside.
  The round-1 chemical-potential mask (w = λ − u in the closed jump interval) is **not** used at
  T = 0: at an endpoint of the interval an adjacent flat compressible branch shares the slope, so
  it can mark unpinned cells and report wrapping with zero pinned area (review issue 2; test 10
  reproduces the two-cell example: filling mask empty, chemical mask full).
- **T > 0: declared conventions** (no cell is exactly pinned): (i) `chemical`, margin m·kT:
  w = λ − u inside the T=0 jump interval shrunk by m·kT at both ends (m = 0 and 3 in the demo;
  m = 0 is not a measure of incompressibility at T > 0); (ii) `filling`, declared tolerance
  |ν − ν_k| ≤ 1e-3 (th-screening ⟨2⟩5).
- Area, cluster count, largest cluster, and wrapping in x / y of the set and of its complement on
  the 4-neighbour periodic grid (`clusters`, `mask_stats`) are **diagnostics** for th-spanning.

## Energy-function file format v1 (proposed interface for cl-gaps)

Proposal, to be agreed with cl-gaps (not yet started). Implemented by `load_energy_function`
(strict by default) and `write_energy_function`; round trip tested (test 11).

```
# format = "dis-screening energy-function v1"      (required, exact string)
# quantity = "mu"                                   (required) electron chemical potential μ(ν) = ∂F/∂ν
# mu_unit = "E_C"                                   (required) E_C = e²/(4πεε₀ℓ_B) at the stated B
# kT_EC = 0.0                                       (required) 0: ground-state table; > 0: μ = ∂f/∂ν at this T
# label = "..."                                     (required) what this is (phase sequence, method)
# source = "cl-gaps <commit>"                       (required) node and commit that produced it
# B_T = 5.0                                         (optional; required if μ in E_C depends on B, e.g. thickness or LL mixing)
# form_factor = "..."                               (optional) thickness model/parameters used for the interaction
# spin = "polarised"                                (optional) spin sectors allowed (th-gaps G1)
# jump_convention = "Delta_mu = D*Delta_c (th-gaps G1-G2)"   (recommended) how each jump was obtained
nu,mu[,mu_err]
0.0,-0.41
0.3333333333333333,-0.36       <- left limit μ⁻ at a cusp
0.3333333333333333,-0.06       <- right limit μ⁺ (same ν repeated: jump Δ_μ = μ⁺ − μ⁻ ≥ 0)
...
```

Rules: rows sorted by ν, strictly increasing except the repeated ν of a jump (at most twice);
μ piecewise linear between rows; the first and last ν are the box ends ν_min, ν_max (the density
range the table represents, th-screening S8); jumps ≥ 0 (a negative jump is refused);
dμ/dν may be negative only where H4 holds on the intended grid (the solver refuses otherwise).
μ **excludes** the macroscopic Hartree term (neutral background, H3) and includes everything else
in the clean energy per electron at fixed B (interaction within the LL, and for multi-LL tables the
LL kinetic energy ħω_c(n+½) and Zeeman energy, all in E_C at B_T); a constant offset of μ is
irrelevant. Jumps are **chemical-potential jumps Δ_μ**; if they were obtained from a charge gap
as D·Δ_c, say so in `jump_convention`. `mu_err` (1σ, E_C) is optional and ignored by the solver
(propagate uncertainty by solving with tables at ±σ). A finite-T table (kT_EC > 0) replaces H5.

## What was built

- `src/dis-screening/dis-screening.jl` — module `DisScreening` (includes the files below).
- `src/dis-screening/energyfunction.jl` — `EnergyFunction` (piecewise-linear μ(ν) with jumps Δ_μ),
  `jumps` (fields ν, μL, μR, jump), `jump_at`, `add_jump`, `ef_from_dos_boxes`, `n0`, `nT`
  (closed form), `thermal_smooth` (H5), format-v1 `load_energy_function`/`write_energy_function`.
- `src/dis-screening/solver.jl` — `Grid`, kernel `W(q)=F(q)/q` (`fang_howard(b)`), `kernel_bounds`
  (H4 on every nonzero mode), `setup`, `solve_screening` (FISTA + exact prox + mean constraint;
  stops on the certificate), `certify!`/`certify_point` (⟨2⟩), `tau_bound`, `fft_err_model`,
  `el_residual` (fixed-field diagnostics, endpoint-safe on descending branches), `linear_response`,
  `energy`.
- `src/dis-screening/analysis.jl` — `incompressible_mask` (criterion `:filling` default, `:chemical`
  for T>0), `pinned_mask`, `clusters` (4-connected periodic, winding detection), `mask_stats`,
  `incompressible_stats` (explicit absent rows for requested fillings without a jump). Diagnostic.
- `src/dis-screening/io.jl` — `.npy` reader, `load_dis_donors`, `donor_potential` (exact Fourier
  sum, test/demo only), `random_donors`, `write_case`, `provenance` (HEAD at start, dirty flag,
  SHA-256 of each source file).
- `src/dis-screening/physical.jl` — SI constants, `load_materials`, `scales`, `n_cm2_to_B`,
  `ef_synthetic_ll` (**SYNTHETIC** energy function; placeholder Δ_μ values).
- `src/dis-screening/run_bscan.jl` — B-scan driver; `src/dis-screening/summarize_bscan.jl` —
  writes `summary.md` (solver statistics, every wrapping row with direction/criterion/parameter,
  absent jumps, area table) from `stats.csv`.
- `test/dis-screening/runtests.jl` — 99 tests in 11 test sets, 67 s on 2 threads under `bin/light`
  (machine load ≈ 100), log `scratch/dis-screening/test-r2.log`.

## How it was checked (test/dis-screening/runtests.jl; all energy functions synthetic)

Run: `bin/light -- julia --project=. test/dis-screening/runtests.jl` → 99/99 pass, 67 s.
"bound" = certified distance bound D (ℓ2 over cells, filling units; ⟨2⟩3).

| # | Test | Compared against | Result | Tolerance |
|---|---|---|---|---|
| 1 | Table/jumps/primitive | hand-computed F(1), subdifferentials, box-DOS jump edges | exact | 1e-12 |
| 2 | `nT` closed form; pure gap; `thermal_smooth` inverse | `quadgk` convolution (3 boxes, kT=0.03); two Fermi functions; n_T(μ_T(ν)) = ν at ν = 0.2, 0.99, 1, 1.01, 2.5 | agree | rtol 1e-8; 1e-12; 1e-5 |
| 3 | Linear screening, single mode q=(3,2)·2π/80, 48², F=1 and Fang–Howard b=0.7/ℓ | exact δν(q) = −V(q)/(W(q)+dμ/dν) | max err 6.2e-13 / 5.1e-15; ℓ2 err ≤ bound (3.3e-10 / 4.3e-10); **bound validity far from convergence** after 3, 20, 60 iterations: F=1 0.011 ≤ 0.15, 2.1e-11 ≤ 3.3e-10, 1.9e-14 ≤ 4.5e-11; FH 0.043 ≤ 3.2, 1.6e-5 ≤ 1.2e-3, 1.2e-13 ≤ 4.3e-10 | bound < 1e-9; err < 1e-9 |
| 4 | Perfect screening (μ flat), random donors 64² | ψ+V = const; linear response with χ⁻¹=0 | spread < 2e-10, ν vs linear < 1e-8 | 2e-10 / 1e-8 |
| 5 | CSG strip (1D, N=8000, L=1000ℓ, h=0.125ℓ) | exact strip b² = 2Δ_μ/(πg) (derived below; CSG Eq. (20) with Eq. (19′)) | widths 5.125 vs 5.198ℓ and 8.125 vs 8.219ℓ (sampling, see below); profile error/(gb) 0.0013, 0.0031; width ratio within 5 %; certified at bound < 1e-7 after 8220 / 9340 iterations | width 2.5h + 1 %; profile 2 % |
| 6 | 2D donors 64², two-level ladder + μ jump 0.05 at 1/3 (synthetic) | KKT, neutrality, masks, random feasible perturbations, loose vs tight solves, T → 0 | T=0: bound 8.7e-9, coupled KKT 2.0e-10 E_C, 110 iterations; 13.26 % pinned at 1/3 (ν̄=0.4), ν=1 pinned area > 0 at ν̄=0.9; pinned cells have w in the jump interval ±2·KKT and extra chemical-mask cells lie within 2·KKT of an endpoint; 20 perturbations never lower G; loose (tol 1e-3) vs tight: 2.6e-4 ≤ 5.5e-4; T>0 (kT=0.005): bound 1.3e-7, coupled KKT 2.9e-9, strict 2.7e-9 E_C, loose vs tight 2.4e-3 ≤ 7.5e-3; ‖ν_T − ν_0‖∞ = 0.030, 0.0125, 0.0033 at kT = 0.02, 0.005, 0.00125 | monotone ↓; bounds hold |
| 7 | H4 guard on every nonzero mode | W_min = 1/(π√2) on 16² (h=1); review issue 3 | dμ/dν = −5 (magnitude 5 > W_min ≈ 0.2251) refused; c = W_min refused; W(2) = −1/2, NaN, 0 multipliers refused (the alternating trial has G = −0.0625); weakly negative −0.05 solved | exact |
| 8 | Certificate, review issue 1 | three-cell torus, exact minimiser η₃ = 150δ/103 | old relaxed residual 0 (false pass); new bound at that point 2.4e-12 ≥ true ℓ2 1.78e-12 (sup 1.46e-12 > 1e-12); solved error 6.9e-15 ≤ bound 6.2e-13; descending branch at exact uniform solution certified, strict and local residual exactly 0 | bound ≥ true |
| 9 | FFT rounding model | 256-bit BigFloat direct DFT, grids 6×10, 8×8, 9×1 | actual 7.9e-17, 1.0e-16, 2.9e-17 ≤ model 5.9e-14, 5.8e-14, 1.7e-14 | model ≥ actual |
| 10 | T=0 mask, review issue 2 | reviewer's two-cell exact solution (0.25, 0.75), cusp at 0.5 | filling mask empty, no wrapping, area_exact 0; chemical mask full (documented); explicit absent row for a filling without a jump | exact |
| 11 | Energy-function format v1 | write/read round trip; strict refusal | identical table and header; file without required keys refused, read with strict=false | exact |
| — | Percolation machinery (in 6) | band wraps in x only; two separate clusters don't wrap | ✓ | exact |

### CSG strip: exact solution used by the test (own derivation, consistent with CSG 1992)

Homogeneous dielectric, W(q) = 1/|q| (F=1): ψ(x) = −(1/π)∫ln|x−x'| δν(x') dx'. Write
ν = ν_lin + ρ with ν_lin = ν* + g x perfectly screened (ψ_lin + V = const). The step μ(ν) = Δθ(ν−ν*)
with perfect compressibility on both sides requires: ψ_ρ constant for |x| > b with a total drop −Δ
across the strip; ρ = −g x inside (ν pinned at ν*). With Φ harmonic off the plane and E = Φ_x − iΦ_z
analytic in the upper half plane, Re E = 0 on |x|>b and Im E = ρ = −gx on |x|<b. Writing
R = √(ζ²−b²), Re(E·R) = g x √(b²−x²) on |x|<b, 0 outside; Schwarz's formula with
(1/π)∫_{−b}^{b}√(b²−t²)/(ζ−t)dt = ζ − R gives E = −igζ + i[g ζ² − g b²/2 + c]/R. Regularity of the
field at x = ±b fixes c = −g b²/2, so Re E = −g√(b²−x²) inside, and the potential drop
∫Re E dx = −πg b²/2 = −Δ gives **b² = 2Δ/(πg)**, full width **a² = 8Δ/(πg)** (ℓ, E_C units; here
Δ = Δ_μ, the μ jump). Outside, ρ = g(sgn(x)√(x²−b²) − x), i.e. ν = ν* + g·sgn(x)√(x²−b²).
Conversion to CSG: their Eq. (20), a₁² = 2εħω_c/(π²e² dn/dx) (Gaussian units), is for electrons on
the surface of a half-space ε (field only in z<0, their Eqs. (2),(19)); for a 2DEG inside a
homogeneous ε they state (Eq. (19′) and text below it) that a is larger by 2^{1/2}, i.e.
a² = 4εΔ/(π²e² n′) (Gaussian) = 16εε₀Δ/(πe² n′) (SI) = 8Δℓ/(πE_C ν′) with n′ = ν′/(2πℓ²) and
E_C = e²/(4πεε₀ℓ). This equals the formula above (independently confirmed by the round-1 reviewer:
2b = 5.197978675 and 8.218725921 ℓ). On the grid h = 0.125ℓ the strip centre is a grid point and
41 resp. 65 points lie inside the analytic strips, i.e. widths 5.125 and 8.125ℓ exactly: the
width differences are sampling. The global strip positions (CSG Eq. (12)) are a gate-geometry
result and are not tested.

## Results

### Demo B-scan (SYNTHETIC energy function; pipeline demonstration only)

`runs/dis-screening/demo-synthetic/` — `stats.csv` (81 values of ν̄ = 0.25…2.25, step 0.025,
B = 16.5…1.84 T; one row per (ν̄, criterion, ν_f) for ν_f ∈ {1/3, 2/5, 3/5, 2/3, 1, 2, 3}, absent
jumps as explicit `present=false` rows), `summary.md` (generated by `summarize_bscan.jl`; copied
below), maps `nu0.325/ nu0.500/ nu0.675/ nu1.000/ nu1.500/ nu2.000/` (`nu.csv`,
`screened_potential.csv`, `sidecar.toml`), `sidecar.toml`. Heavy job `dis-screening-bscan-r1`
(2 threads, 2027 s; log `runs/logs/heavy-dis-screening-bscan-r1.log`). Provenance: HEAD c80a327 at
start, `src/dis-screening` modified relative to HEAD (uncommitted revision), SHA-256 of every source
file in the sidecars (`src_sha256`). All 81 solves certified at D < tol = 1e-6 (filling, ℓ2 over
65536 cells, so rms error < 4e-9), coupled KKT residual ≤ 2.1e-8 E_C, 420–2060 iterations.

Check against the round-0 demo (same donor configuration, old stopping rule): the new ν̄ = 0.325,
1.000, 2.000 maps differ from the old ones by at most 2.7e-7, 1.7e-7, 7.0e-7 in filling (sup); the
area fractions at margin 3kT are unchanged to the printed digits. At ν̄ = 2 the strict fixed-field
residual is 5.9e-4 E_C (as the reviewer found) while the coupled KKT residual is 3.0e-9 E_C and
D = 9.6e-7: the strict number is the slope·eps floor of the near-jump T>0 table, not a lack of
convergence.

Inputs: Poisson donor sheet generated in `run_bscan.jl` (DEMO parameters, not a real sample:
n = n_d = 1e11 cm⁻², spacer 80 nm, Fang–Howard b = 0.2/nm, 4 µm box, 256² grid, h = 15.6 nm,
seed 1, 15983 donors — count drawn with the rounded-normal approximation; bare potential rms
8.86 meV); materials from data/materials/gaas.toml (m* = 0.067, ε = 12.6, g* = −0.44);
T = 0.3 K under H5; energy function `ef_synthetic_ll`: spin-split free LLs with 0.1 meV flat-top
DOS width and synthetic **μ jumps** Δ_μ = 0.02 E_C at ν = 1/3, 2/5, 3/5, 2/3 (placeholders; under
th-gaps' hypotheses these would correspond to Δ_c = Δ_μ/3 or Δ_μ/5, but no physical meaning is
claimed). The ν = 1 μ jump is the synthetic Zeeman gap minus the DOS width; it is absent
(boxes overlap) for ν̄ ≥ 1.075 (B ≤ 3.85 T), and its area is 0 at margin 3kT wherever present.

**These numbers describe the synthetic input, not GaAs.** Wrapping depends strongly on the
declared criterion and margin (e.g. at margin 0 every synthetic fraction's "region" wraps near its
own filling, because w sits within ~kT of a jump edge there; at margin 3kT only the ν = 2 region
wraps, at ν̄ = 1.975–2.075). It is a diagnostic for th-spanning, not a result.

Generated summary (`runs/dis-screening/demo-synthetic/summary.md`):

- solves: 81; converged: 81; iterations 420–2060
- certified distance bound (ℓ2 over cells, filling): max 9.99e-07; coupled KKT residual: max 2.06e-08 E_C
- fixed-field diagnostics: strict max 6.16e-04 E_C, local (δν=1e-12) max 1.72e-08 E_C

#### Wrapping rows (4-neighbour periodic adjacency; diagnostic only, see th-spanning)

| criterion | param | ν_f | ν̄ with x-wrapping | ν̄ with y-wrapping |
|---|---|---|---|---|
| chemical | 0 | 0.3333 | 0.250, 0.275, 0.300, 0.325, 0.350 | 0.250, 0.275, 0.300, 0.325, 0.350 |
| chemical | 0 | 0.4 | 0.400, 0.425, 0.450, 0.475 | 0.375, 0.400, 0.425, 0.450, 0.475 |
| chemical | 0 | 0.6 | 0.550, 0.575, 0.600, 0.625 | 0.550, 0.575, 0.600, 0.625 |
| chemical | 0 | 0.6667 | 0.650, 0.675, 0.700, 0.725, 0.750, 0.775, 0.800 | 0.650, 0.675, 0.700, 0.725, 0.750, 0.775, 0.800 |
| chemical | 0 | 2 | 1.850, 1.875, 1.900, 1.925, 1.950, 1.975, 2.000, 2.025, 2.050, 2.075, 2.100, 2.125, 2.150, 2.175, 2.200, 2.225 | 1.850, 1.875, 1.900, 1.925, 1.950, 1.975, 2.000, 2.025, 2.050, 2.075, 2.100, 2.125, 2.150, 2.175, 2.200, 2.225, 2.250 |
| chemical | 3 | 2 | 2.000, 2.025, 2.050 | 1.975, 2.000, 2.025, 2.050, 2.075 |
| filling | 0.001 | 2 | 2.000, 2.025 | 1.975, 2.000, 2.025, 2.050, 2.075 |

Combinations (criterion, param, ν_f) not listed have no wrapping row.

#### Absent jumps (present = false)

- ν_f = 1: no jump in the T=0 table at 48 of 81 ν̄ values (1.075 … 2.250)
- ν_f = 3: no jump in the T=0 table at 48 of 81 ν̄ values (1.075 … 2.250)

#### Area fraction at selected ν̄ (chemical criterion, margin 3kT)

| ν̄ | B (T) | 0.3333 | 0.4 | 0.6 | 0.6667 | 1 | 2 | 3 |
|---|---|---|---|---|---|---|---|---|
| 0.300 | 13.79 | 0.096 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.325 | 12.73 | 0.240 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.400 | 10.34 | 0.006 | 0.186 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.600 | 6.89 | 0.000 | 0.000 | 0.125 | 0.034 | 0.000 | 0.000 | 0.000 |
| 0.675 | 6.13 | 0.000 | 0.000 | 0.028 | 0.125 | 0.000 | 0.000 | 0.000 |
| 1.000 | 4.14 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 1.900 | 2.18 | 0.000 | 0.000 | 0.000 | 0.000 | absent | 0.335 | absent |
| 2.000 | 2.07 | 0.000 | 0.000 | 0.000 | 0.000 | absent | 0.529 | absent |
| 2.100 | 1.97 | 0.000 | 0.000 | 0.000 | 0.000 | absent | 0.378 | absent |


## Unresolved / failed

- **No real energy function yet.** All results use synthetic μ(ν). The project's μ(ν) must come
  from cl-gaps in format v1 above (proposal; not yet agreed — cl-gaps has not started).
- **Floating-point part of the certificate is modelled**, not an interval bound: first-order
  rounding models for the FFT (Higham Thm 24.2, factor 2 safety; the theorem is quoted from memory,
  no local copy in `refs/`) and for the per-cell prox. The model is checked against BigFloat on
  small grids only. The exact-arithmetic part (⟨2⟩1–⟨2⟩4) is an argument in this file, not reviewed.
- **The certified bound is an ℓ2 bound** used for the sup norm; for the 256² demo grids it is
  ≈ 1e-7–1e-6 in filling, far above the actual error (tests show bound/true ≈ 10²–10⁴), because of
  the factor 1/(1−κ) ≈ W_max/W_min ≈ 800 and the √N/N factors in the rounding terms.
- **Incompressibility at T>0 is a convention** (chemical margin or declared filling tolerance);
  no criterion is derived. Transport must use ν(r).
- **Connectivity / wrapping** of masks is diagnostic only (th-spanning); the demo numbers below
  depend on the criterion, the margin and the grid.
- **Negative compressibility.** Supported only while H4 holds on the chosen grid; no convex-envelope
  option (that would be a new physical model, th-screening ⟨2⟩4).
- **H1 is not tested:** LDA validity for strips of width ~ℓ is not addressed; the CSG test is a test
  of the solver's mathematics, not of the physics at that scale.
- **No gates/images (H2).** The CSG half-space case (Eq. (19)) is not implemented.
- **dis-donors input**: the reader matches dis-donors' format and loads `runs/dis-donors/test-sheet`
  (round-1 reviewer: shape, zero mean, 9.272662 meV rms match its sidecar); no screening run with a
  dis-donors realisation has been made yet. The demo generates its own donor sheet (below).
- **Demo donor count** uses a rounded-normal approximation to the Poisson draw for mean > 500
  (kept so that the demo configuration is reproducible; labelled in code and sidecar).
- **Convergence rate** is ~√(W_max/W_min) iterations per e-fold.

## Changes after round-1 review

Review: `reviews/dis-screening.md` (round 1, FIX NEEDED). Every item, in order.

**Major 1 — the relaxed residual did not certify the coupled problem.** Fixed by a new certificate
(section "Convergence certificate", ⟨2⟩1–⟨2⟩6; code `certify!`, `certify_point`, `tau_bound`,
`fft_err_model`): under H4 the mean-constrained proximal-gradient map is a κ-contraction on the
neutrality hyperplane, so the fixed-point residual gives a bound D on ‖ν − ν*‖₂ (≥ sup-norm error)
with κ and modelled floating-point terms (FFT, per-cell prox rounding, error of the neutrality
multiplier τ) accounted for; the solver stops on D < tol (now a *filling* tolerance) and returns
the certified point x⁺ = T̃(x). The coupled KKT residual at x⁺ (Hartree updated, neutrality kept)
is reported as `residual`. The old relaxed residual is kept only as the diagnostic
`residual_local`; its endpoint reversal on descending branches is fixed (`subdiff_range` takes the
extremes over the interval). Tests (test 8): the reviewer's three-cell torus — old relaxed
residual 0 (false pass), new bound at that point 2.4e-12 ≥ true ℓ2 distance 1.78e-12 (sup 1.46e-12),
so tol = 1e-12 is not certified there; after solving, error 6.9e-15 ≤ bound 6.2e-13. The reviewer's
descending-branch case is now certified with strict and local residual exactly 0. Bound validity
is also tested far from convergence (linear mode after 3, 20, 60 iterations) and by loose-vs-tight
solves at T = 0 and T > 0 (test 6). The saved ν̄ = 2 case's discrepancy (relaxed 6e-8 vs strict
6e-4 E_C) is explained: the strict fixed-field residual has the floor slope·eps of the near-jump T>0
table; the coupled KKT residual and the distance bound do not (demo results below).

**Major 2 — the T = 0 mask could report pinning and wrapping with no pinned cell.** Fixed:
`incompressible_mask` now defaults to the filling criterion |ν − ν_k| ≤ tol (default tol = D) and
`incompressible_stats` reports `area_exact` too; the chemical-potential criterion is kept only as
the declared finite-T convention (criterion `:chemical`). Test 10 reproduces the reviewer's
two-cell example: filling mask empty and not wrapping; chemical mask full (documented). Test 6 checks
that exactly pinned cells have w inside the jump interval up to the KKT residual and that extra
chemical-mask cells lie within that residual of an endpoint.

**Major 3 — the convexity guard skipped nonpositive modes.** Fixed: `kernel_bounds` checks every
nonzero mode of the grid (all rfft entries except q = 0) and refuses a non-finite or ≤ 0 multiplier;
`setup` accepts only c < W_min, described now as the sufficient condition for strong convexity and
the acceptance criterion (c = W_min convex but refused). Test 7: the reviewer's W(1) = 1,
W(2) = −1/2 case is refused (and its alternating perturbation has G = −0.0625, confirming why);
NaN and zero multipliers are refused; c = W_min is refused; |dμ/dν| = 5 vs W_min = 0.2251 refused.

**Major 4 — μ jump conflated with the charge gap.** Fixed throughout: the node, code comments,
docstrings, labels and CSV columns use the chemical-potential jump Δ_μ (`jumps(...).jump`,
`mu_jump_EC`); Δ_μ = D·Δ_c under th-gaps G1–G2 (th-gaps step ⟨2⟩4, dictionary). H5 now says that
exp(−Δ_μ/(2kT)) is the model's midgap thermal occupation scale and that identifying it with a
transport activation energy needs additional physics. The synthetic jumps are labelled as
prescribed μ jumps. The proposed dictionary entry no longer equates the jump with Δ_c.

**Major 5 — the demo summary misreported wrapping.** The round-0 text said wrapping occurred only at
ν̄ = 2.000; the reviewer found, at margin 3kT, wrapping of the ν = 2 region at ν̄ = 1.975, 2.000,
2.025, 2.050, 2.075, and 38 wrapping rows at margin 0 (including fractional masks); the iteration
range was 360–1600, not 460–1350. That text was wrong. The demo was re-run with the new solver
(heavy job `dis-screening-bscan-r1`), `summarize_bscan.jl` now generates the wrapping table
(every wrapping row, with direction, criterion and parameter), the iteration range and the list of
absent jumps directly from `stats.csv`, and the node quotes that file. Absent jumps are explicit
rows (`present=false`, NaN statistics), not omitted rows. Provenance: `provenance()` records the
HEAD at the start of the run (once), whether `src/dis-screening` differs from HEAD, and the SHA-256
of each source file, in the top-level and every map sidecar.

**Minor.** One-sided slopes written as ∂(F + cν²/2 + I_box) − cν (∂F̃) throughout; ⟨1⟩5 now states
that zero *strict* residual gives optimality for a *feasible* filling; the non-convexity table
compares the magnitude 5 with W_min ≈ 0.2251. H5 states the monotone-μ input restriction and the
finite-T-table alternative; H6 states that the 1e-5 interpolation check covers five fillings of one
table. The demo donor count's rounded-normal approximation is labelled (code, sidecar, node); the
stale reference to th-screening is replaced by its accepted steps ⟨1⟩5 (functional), ⟨2⟩2 (KKT),
⟨2⟩3 (use the solved density), ⟨2⟩4 (grid convexity) and ⟨2⟩5 (finite T).

**Also (orchestrator brief).** Connectivity/wrapping is stated to be diagnostic only (th-spanning)
and tr-local is directed to the filling map; the energy-function file format v1 is proposed
precisely for cl-gaps and implemented with a strict loader. API changes visible to other nodes:
`solve_screening(...; tol)` is now a filling tolerance (default 1e-8; scratch probes in
`scratch/th-spanning/` that pass tol = 1e-11 will not converge below the certified floor);
`incompressible_mask` defaults to the filling criterion (pass `criterion=:chemical` for the old
behaviour); `jumps` field `gap` renamed `jump`; `load_energy_function` returns (ef, meta::Dict) and
is strict by default. `clusters`/`mask_stats` are unchanged.

## Proposed dictionary entries

- **Energy function μ(ν) (fixed B).** μ(ν) = ∂F/∂ν, F(ν) = energy per flux quantum of the uniform
  clean liquid with neutralising background and without the macroscopic Hartree term, so the energy
  per area is F/(2πℓ_B²). An incompressible filling ν_k is a jump of μ,
  **Δ_μ(ν_k) = μ⁺(ν_k) − μ⁻(ν_k) > 0** (cusp of F), the chemical-potential jump; at ν = p/D under
  th-gaps G1–G2, Δ_μ = D·Δ_c (already stated in the dictionary entry "Charge gap"; this entry only
  names the symbol Δ_μ).
- **Electrochemical potential λ and local w.** λ = the constant of the KKT condition (Lagrange
  multiplier of neutrality); w(r) = λ − ψ(r) − V_dis(r) is the local chemical potential available
  to the liquid.
- **Coulomb kernel in filling units.** W(q) = V(q)/(2πℓ_B²), i.e. in units of E_C
  W(q) = F(q)/(qℓ_B); the Hartree potential energy is ψ(q) = W(q) δν(q).

## References fetched

None fetched. Used: `refs/chklovskii-1992-edge/paper.pdf` (scanned PDF, read as images; Eqs. (2),
(19), (19′), (20), (25)–(27) and the text after Eq. (29)). Higham, *Accuracy and Stability of
Numerical Algorithms* (2nd ed.), Thm 24.2, is cited for the FFT error model from memory; it is not
in `refs/` (flagged above). O'Donoghue & Candès (2015) adaptive restart: algorithmic choice only,
no result relied on.
