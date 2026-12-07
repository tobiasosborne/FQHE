# dis-screening — nonlinear screening solver (Route A, stage 3 front end)

## HANDOFF (wind-up, 2026-12-07 ~13:50; Sonnet 5.5; round-2 review deferred to wave 2)

**1. Round-1 items of dis-screening-2 (review `reviews/dis-screening-2.md`): all four majors and both minors are fixed and tested; one item is not done.**
- Major 1 (KKT bound 0 / NaN): FIXED. Prox outputs are clamped into their segment (clamp displacement added to ρ); `kkt_bound` is now a DIRECT evaluation at the returned x⁺ and λ (⟨2⟩4); NaN → Inf; `converged` needs finite bounds. Reviewer's reproducers (W=0.3, μ=0.7; the box case) and a 90-case flat sweep + 46-case fuzz against 256-bit violations pass (test set "major 1").
- Major 2 (underflow): FIXED by accounting (absolute floor UFLOW = 2⁻¹⁰⁰⁰ in every allowance, outward rounding), not by refusal; ±floatmax / |x| > 10³ candidates (`ν0`, `certify_point`) refused. Reviewer's reproducers pass (test set "major 2").
- Major 3 (H4 vs full tables): FIXED as a narrowing of the declared coverage (steps tables only on 64²–256²; full tables only on grids ≳ 35–40 ℓ_B); tested 117/117 accepted, 117/117 refused (test set "major 3").
- Major 4 (loader/constructor): FIXED. Strict v1 rejects invalid TOML (no fallback), duplicate keys, metadata after the CSV header; the jump invariant is in the INNER constructor (test set "major 4").
- Minors: scales and slopes corrected from my own sweep (`scratch/dis-screening/scales.log`); upstream cl-gaps status updated by the coverage paragraph (cl-gaps is accepted).
- Extra (orchestrator message, th-spanning): the warm-start `prox_mean!` "no convergence" REPRODUCED on the d9849c0 snapshot (ν0 = r0.ν + 5e-3, 256² tile; bracket exhausted at adjacent floats with |mean error| 1.7e-13 > tol 1e-13: sequential-sum rounding). Fixed in the current `prox_mean!` (returns the best τ once the root is bracketed; forced bisection after two non-halving steps; errors only if never bracketed). Test set "warm starts": 6 warm starts incl. ±5e-3, 1e-2, −2e-2 converge to the cold solution. I did not reproduce the failure on the pre-fix current code at 256² (that probe was killed: its tol was below the certified floor); the mechanism, not that run, is what the test covers.
- **NOT done:** the demo B-scan re-run (below) and, therefore, the generated summary in Results. The round-2 (final) review has not happened.
- Tests: 500/500 pass, 93 s on 2 threads (`scratch/dis-screening/test-r4d.log`; was 271).

**2. State of the code: consistent and passing.** `src/dis-screening/` and `test/dis-screening/` are final for this revision (no half-edits). Signatures of `solve_screening`, `load_energy_function`, `incompressible_mask` are unchanged, so int-first-trace calls work (its `ν0`, `r.dist_bound`, `r.residual`, `r.converged` uses are compatible); its strict loader now also rejects metadata after the CSV header, duplicate keys and non-TOML values (the 78 cl-gaps tables still load). Behavioural changes int-first-trace may meet: `r.residual` is smaller and tighter (direct evaluation), `converged` is false if any bound is non-finite, `ν0` must have |ν0| ≤ 10³. A 2-point driver smoke run (N=64) completed and wrote the new CSV columns (deleted afterwards).

**3. Demo B-scan heavy job `dis-screening-bscan-r2`: NOT RUN.** It was queued twice: the first entry (13:01) was gone when I looked (no log); I re-queued at 13:40:44 (prio 6) after the code was final, and cancelled that waiting ticket at wind-up (nothing of mine is running or queued). `runs/dis-screening/demo-synthetic/` still holds the round-1 outputs (old columns) and **must not be used**. Resume (code is final, do not edit `src/dis-screening/` first so the recorded source hashes match HEAD after the commit; ~2000 s, 6 GB, 2 threads):

    HEAVY_PRIO=6 nohup bin/heavy dis-screening-bscan-r2 6 2 -- julia --project=. src/dis-screening/run_bscan.jl demo-synthetic generate > /dev/null 2>&1 &

then poll `runs/logs/heavy-dis-screening-bscan-r2.log` (ends "done in … s"); if `runs/dis-screening/demo-synthetic/summary.md` is missing run `bin/light -- julia --project=. src/dis-screening/summarize_bscan.jl demo-synthetic`, and paste it into Results below. Expect the KKT bound ≈ 10⁻³ at ν̄ ≈ 2 (steep H5 branches; the smoke run gave 5.6–7.5·10⁻⁴ at N=64), distance bound < 10⁻⁶.

**4. Next steps.** (a) Commit this revision (orchestrator). (b) Run the demo job above and fill Results. (c) Round-2 (final) review by Sol; give it the reproducers in `scratch/review-dis-screening-2/`, `scratch/dis-screening/regress.jl` (old tree `scratch/dis-screening/head-src/` fails, new passes) and the test log. (d) Open points for wave 2: a solver for the full-curve (negative-compressibility) cl-gaps tables; the FFT model is still empirical (checked to 96×64); the KKT bound includes that FFT allowance (≈ 10⁻¹⁰–10⁻⁹ at 256², dominating on flat/compressible cells).


Status: **draft** (restated as **dis-screening-2** after the round-2 REJECT by GPT-6.2 Sol; advisor
ruling: fix by a declared domain of validity; revised once after the round-1 review of dis-screening-2,
FIX NEEDED, `reviews/dis-screening-2.md`: see "Changes after round 1 (dis-screening-2)"). Original worker
Opus 5.5; dis-screening-2 fixer and its revision Sonnet 5.5, 2026-12-07. Round 2 (final) pending.
Nothing here is established. Energy functions used in the
tests and the demo are SYNTHETIC or the draft cl-gaps tables; no physical number about GaAs follows
from this node yet.

**API:** `solve_screening`, `load_energy_function`, `incompressible_mask`, `EnergyFunction`, `jumps`,
`thermal_smooth`, `certify_point`, `pinned_mask` keep their signatures. Changes visible to other nodes:
(1) new refusals (domain, stricter loader and constructor); (2) `ScreeningResult.residual` now means a
modelled UPPER BOUND on the KKT violation, evaluated directly at the returned filling and multiplier
and including rounding (before: the exact-arithmetic update identity, now `residual_update`); after the
round-1 revision `ScreeningResult.converged` additionally requires every reported bound to be finite,
and `prox_mean!` no longer throws when the root is bracketed (warm starts); `ScreeningResult` has one more field (positional constructor
changed; nobody constructs it outside this node); `Certificate` fields `kkt_inf/kkt_2` renamed
`kkt_update/kkt_update_2`, new `kkt_bound`; (3) `clusters`, `mask_stats` removed, `incompressible_stats`
rows carry `νf, jump, present, area, area_exact` only (no cluster/wrapping fields); (4) `stats.csv`
columns changed (below). th-spanning uses its own snapshot of d9849c0 and is not affected.

## Statement

Given a disorder potential energy V_dis(r) in the electron plane (from a donor configuration, or any
periodic grid), the clean liquid's electron chemical potential μ(ν) at fixed B (tabulated; a jump
Δ_μ of μ is a cusp of F, i.e. an incompressible filling), a mean filling ν̄ and a temperature T, the
code computes the unique minimiser ν(r) of the discretised Thomas–Fermi/LDA functional on a periodic
grid, an **a-posteriori bound on the distance to that minimiser** (for the coupled,
neutrality-constrained problem; exact-arithmetic argument plus a first-order floating-point model,
valid inside the declared domain below), a modelled upper bound on the coupled KKT violation, and
area fractions of the incompressible regions; it writes local filling maps ν(r) for node tr-local.
Input outside the declared domain is refused.

**Chemical-potential jump vs charge gap.** Δ_μ = μ⁺ − μ⁻ is the electron addition minus removal
energy per electron at fixed B. It is *not* the dictionary charge gap Δ_c (energy of one elementary
quasiparticle–quasihole pair at infinite separation). Under the charge-counting and unbinding
hypotheses G1–G2 of the accepted node th-gaps, adding one electron at ν = p/D creates D
quasiparticles, and the jump is Δ_μ = D·Δ_c (th-gaps step ⟨2⟩4; dictionary "Charge gap",
last sentence). At 1/3 this is a factor of three. Everything in this node (code, files, tables) is
in terms of Δ_μ.

**No connectivity here.** Wrapping / clusters / connectivity of the incompressible set is not computed
by this node at all (advisor ruling, dis-screening-2). It belongs to node th-spanning (diagnostic
only), which uses its own snapshot of an earlier revision of this code. The masks stay only as plain
area outputs. **tr-local should use the filling map ν(r) (`nu.csv`), not the incompressibility masks.**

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
- **H4 (convexity on the grid).** μ(ν) has non-negative jumps (exactly: μR ≥ μL, enforced by the
  table constructor with no tolerance), every retained nonzero-mode multiplier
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

## Domain of validity (declared; advisor ruling, dis-screening-2)

The code refuses (error message starting "outside the declared domain", tests in "declared domain:
refusals at the boundary") any input outside the following ranges, which are wide enough for every
input the pipeline currently sends (the 39 cl-gaps T-A **steps** tables, 13 fields 2–8 T, ν ∈ [0, 2.5];
4 µm tile on 64²–256²; csathy-711 temperature). Lengths in ℓ_B, energies in E_C. The ranges are
constants in `src/dis-screening/domain.jl` (`DOMAIN`); "inside" means these hold and H1–H6 are accepted.

**Declared coverage of the cl-gaps tables (advisor ruling: wave 1 uses the steps tables; the full
tables are a wave-2 problem).** The domain covers, on the 4 µm tile at 64², 128² and 256² (H4 is
checked there for all 13 fields): **the 39 `steps`, `steps_plus`, `steps_minus` tables** (they have no
negative compressibility, c = 0, so H4 holds; compressible regions screen perfectly, as the advisor
ruled). It does **not** cover the 39 full-curve tables (`central`, `plus`, `minus`) on those grids: their
negative compressibility (c ≈ 7–17 E_C) exceeds W_min of the grid (0.04–0.85 E_C), H4 fails, and the
solver refuses them correctly (test "H4 coverage": 117/117 steps table×grid combinations accepted,
117/117 full-table combinations refused). The full tables are admitted only on grids coarse enough for
H4: cl-gaps gives the thresholds h ≳ 35–40 ℓ_B for the central tables (22–24 ℓ_B for any table with
those inputs; 10–14 ℓ_B for the minus jumps, 29–38 ℓ_B for the plus jumps; `runs/cl-gaps/T-A/compressibility.csv`),
far coarser than the donor-disorder scale. Test: the 8 T central table is solved on 8×8 at 1.08 h_min
and refused ("H4 fails") at 0.92 h_min. A solver for the full curves (a different, non-convex problem)
is wave 2 and is not claimed here.

| Input | Allowed range | Pipeline inputs (for scale) |
|---|---|---|
| number of cells N = N_xN_y | 2 … 2²⁴ | 64²–256² = 4096–65536 |
| box lengths L_x, L_y | 1 … 10⁶ | 4 µm = 220–440 ℓ_B (2–8 T) |
| cell size h = L/N_axis | 10⁻² … 10³ | 0.86–1.7 (256²), 3.5–6.9 (64²) |
| candidate / warm-start filling ν0, x of `certify_point` | finite, \|x_i\| ≤ 10³ (keeps FFT/prox arithmetic away from overflow; ±floatmax refused) | within the table range [0, 2.5] |
| potential V | finite, \|V\| ≤ 10³ E_C | bare rms ≈ 0.3–1 E_C |
| table fillings | \|ν\| ≤ 100; range ν_max − ν_min ≥ 0.1 | [0, 2.5] |
| table μ | finite entries \|μ\| ≤ 10³ E_C | ≤ 7.8 |
| jumps Δ_μ = μR − μL | exactly 0, or 10⁻⁸ ≤ Δ_μ ≤ 100 E_C (negative: refused by the constructor, exactly) | 0.075 … 2.04 (cl-gaps), 0.02–0.05 (synthetic) |
| branch slopes dμ/dν | −100 … 10¹⁴ E_C | cl-gaps −16.6 … +1.4; all 39 H5-smoothed steps tables at 7.6 mK: up to 1.33·10¹³ (2 T; kT/E_C = 5.1·10⁻⁵–1.02·10⁻⁴) |
| mean filling ν̄ | ν_min + 10⁻⁶ ≤ ν̄ ≤ ν_max − 10⁻⁶ | 0.2–2.3 |
| kernel multipliers W(q), q ≠ 0 | 10⁻⁵ ≤ W_min, W_max ≤ 10⁴, all finite > 0; (W_min − c)/(W_max − c) ≥ 10⁻⁸; c < W_min (H4) | 4 µm tile, 64²–256²: W_min 0.0393–0.0787 (256²) and 0.425–0.850 (64²), W_max 34.5–69.1 (`scratch/dis-screening/scales.log`) |
| tolerance `tol` | 10⁻¹⁵ … 1 | 10⁻⁶ – 10⁻⁸ |
| H5 temperature kT/E_C (`thermal_smooth`) | 10⁻⁶ … 0.5 | csathy-711 7.6 mK: 5·10⁻⁵ (8 T) … 1.0·10⁻⁴ (2 T); demo 0.3 K: 0.002–0.006 |

Rounding assumptions inside the domain (what "right" means for the bounds): IEEE-754 binary64 with
round-to-nearest; **no overflow** of any quantity the code forms (guaranteed by the ranges above,
including |x_i| ≤ 10³ for candidates, together with scaled norms). **Gradual underflow is not excluded;
it is accounted** (review round 1, major 2). Every elementary operation obeys
|fl(a∘b) − a∘b| ≤ (ε/2)|a∘b| + 2⁻¹⁰⁷⁵, and every allowance carries an absolute floor
`UFLOW` = 2⁻¹⁰⁰⁰ ≈ 9.3·10⁻³⁰² (proximal coordinate allowance, y update, mean errors, FFT model, table
evaluation, KKT bound). The accumulated absolute underflow error of any quantity the code forms is
< 2⁻¹⁰⁴⁰ (≤ 2³⁵ operations × 2⁻¹⁰⁷⁵), so UFLOW over-covers it by more than 2⁴⁰, while it is ≪ the
smallest accepted tolerance (10⁻¹⁵). Consequences: no bound is ever exactly 0 (the distance bound is
≥ 6·10⁻³⁰⁰, the KKT bound ≥ 2·10⁻²⁹⁶ in the reviewer's two-cell underflow case, where the true errors are
≲ 10⁻³⁰⁸); both final bounds are rounded outward (× (1 + 64ε)); sequentially accumulated ℓ2 norms are
inflated by (1 + (N+8)ε). The FFT error is the empirical first-order model of ⟨2⟩5 (2–3 orders of
magnitude above the observed error on grids up to 96×64; extrapolated by log₂N beyond); per-cell
proximal rounding is the first-order model of ⟨2⟩5; sums are pairwise/compensated as stated. The
distance bound and the KKT bound are therefore **modelled** bounds, not interval arithmetic. No input
is refused for fear of subnormals; the 2⁻⁶⁰⁰ case of the round-2 review is still refused (table range
10⁻¹⁸¹ ≪ 0.1).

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
(`dist_bound`). All norms scaled. Since ‖·‖_∞ ≤ ‖·‖₂, D bounds the sup-norm error in every cell; D/√N bounds the rms.
⟨2⟩4. Coupled KKT: exact-arithmetic identity (a diagnostic), then the reported **bound**, which is a
direct evaluation (changed in the revision after the round-1 review of dis-screening-2). In exact
arithmetic the prox optimality gives, with λ := τ/t, λ − u_i(x⁺) + e_i ∈ ∂F̃(x⁺_i),
e = (x − x⁺)/t + (K − cI)(x⁺ − x), where u(x⁺) = Kx⁺ + V is the Hartree field *updated* at x⁺ and x⁺ is
neutral up to the reported mean error. `residual_update` = max_i|e_i| is this identity evaluated in
floating point: it contains **no** rounding of the proximal graph, of the intercept t·μ, of τ/t, of y or
of the FFT, and certifies nothing (round-2 issue 2: a steep branch with `residual_update = 0` has a
256-bit KKT violation of 5·10⁻⁷ E_C; round-1 major 1 of dis-screening-2: a flat table with
`residual = 0` has 1.1·10⁻¹⁶ E_C). It is **not** used in the bound.
`residual` (= `cert.kkt_bound`, CSV `kkt_bound_EC`) is evaluated **directly at the returned float
filling x⁺ and the returned float multiplier λ = fl(τ/t)**, with no model of the proximal graph:

    kb = max_i [ dist(w_i, [lo_i, hi_i]) + 3ε(|λ| + |ψ⁺_i| + |V_i|) + ε(|w_i| + |lo_i| + |hi_i|)
                 + subdiff_err_i + UFLOW ]  +  ε_FFT(x⁺) + 8·UFLOW,     rounded outward,

with w_i = fl(λ − fl(ψ⁺_i + V_i)), [lo_i, hi_i] = ∂F̃(x⁺_i) evaluated in floats at the float x⁺_i (a box
end: the normal cone, lo = −∞ or hi = +∞), subdiff_err_i = 6ε(|μR_k| + |slope_k||x⁺_i − ν_k|) + ε|m| +
UFLOW the rounding of the table interpolation (0 at a breakpoint), and ε_FFT = `fft_err_model` for
ψ⁺ = Kx⁺ (an ℓ2 allowance, ≥ the sup norm). Proof: the exact violation at (x⁺, λ) is
max_i dist(λ − (Kx⁺)_i − V_i, ∂F̃(x⁺_i)) with exact K, V and the exact piecewise-linear table; dist(·, I)
is 1-Lipschitz, and each float quantity differs from its exact counterpart by the listed allowances
(two roundings in w, one in the distance, the interpolation, the FFT). The bound holds for ANY λ and x⁺
(it does not depend on how they were produced) and is small iff λ is a good multiplier. It bounds the
sup-norm KKT violation at the returned x⁺ and λ (neutrality enters separately through `mean_err_out`).
Why the previous identity-based bound was replaced: it added the coordinate error ρ of the proximal graph
only through the table's slope (`ext`), but a coordinate error ρ also changes the identity itself by
ρ(1/t + c) + W_max‖ρ‖, which is the whole error on a flat branch (reviewer: bound 0 against 1.1·10⁻¹⁶), and on
steep branches it overstated the violation by factors 20–10⁷ in the tests (reviewer's 5 T H5 probe:
3.6·10⁻² against 1.5·10⁻³; test 13, kT = 0.01: 4.1·10⁻³ against 4.3·10⁻¹⁰). Where
cells sit on steep branches (H5 tables near a gap, slopes up to 1.3·10¹³) the bound is large because the
violation itself is: x⁺ is a float, so the KKT inclusion at it has error slope·ulp(ν) (≈ 10⁻³ E_C at slope
10¹³); on the steepest H5 branch of the 39 steps tables (2 T, 7.6 mK) the bound is 6.397158·10⁻⁴ against a
256-bit violation at the returned λ of 6.397158·10⁻⁴ (`scratch/dis-screening/scales.log`), while the
distance bound is 3·10⁻¹⁴. The distance bound is the quantity that certifies convergence.
⟨2⟩5. Floating point (a **model**, not an interval bound; valid inside the declared domain):
ε_T = ε_y + ε_prox with
 (a) ε_y: error of y = x − t(Kx + V − cx). The FFT is allowed an **empirical first-order model**
     ε·(14 log₂N + 4)·W_max·‖x‖₂ (ε = eps(Float64)); the coefficient 14 = 2 (safety) × 2 (two real
     transforms) × 3.5 (per-transform relative ℓ2 error ≈ 3.5·ε·log₂N). It is not a theorem and is not
     attributed to a source. It is checked against a 256-bit BigFloat separable direct DFT on five
     grids, 6×10, 8×8, 9×1, 32×24 and 96×64 (test "FFT rounding model"; observed errors and ratios in
     "How it was checked"); beyond 96×64 it is extrapolated by its log₂N growth, not checked. Times t,
     plus elementwise roundings and the underflow floor 8·UFLOW√N; the prox is nonexpansive so δy passes
     with factor 1. The rounding of the computed mean errors e_in, e_out (Neumaier sum, division,
     subtraction) is included (previously only for e_out), and the final bounds D are rounded outward.
 (b) ε_prox: per-cell rounding ρ_i of prox1 (first-order model, `prox1_err`; for a cell pinned at a
     cusp the allowance 3ε(|s| + threshold magnitude), because rounding of the thresholds can move the
     exact prox onto the adjacent branch; the output of a linear branch is **clamped into its segment**
     [ν_k, ν_{k+1}] (rounding could leave it by an ulp and put ν outside the table: the NaN of round-1
     major 1) and the displacement of the clamp is added, |clamp(v) − p| ≤ |v − p| + |v − clamp(v)|; plus the
     underflow floor 4·UFLOW(1 + inv)) in ℓ2, plus the error of the multiplier τ: all components of
     p(y + τ̃) − p(y + τ*) share a sign (p monotone), so their ℓ2 norm is ≤ min(N·δm, √N·Δτ),
     δm = |mean(x⁺) − ν̄| (Neumaier sum) + summation error + mean ρ, and Δτ a bracket from a lower
     bound on the slope of m(τ) = mean p(y + τ) (`tau_bound`).
 With N = 65536 and W_max/W_min ≈ 800 (demo grids) the floor of D is ≈ 1e-7–3e-7 in filling; the
 demo uses tol = 1e-6. For the 1D CSG test (N = 8000, κ = 0.99975) the floor is ≈ 1e-8.
⟨2⟩6. Stopping rule: every 10 FISTA iterations the certificate is evaluated at x = T̃(x_k)
(one extra compensated step, removing the iterate's own mean error); stop when D < tol. The
fixed-field residuals are kept as **diagnostics only** (as is `residual_update`): `residual_strict` (δν = 0) and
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

## Incompressible regions: declared criteria (area outputs only)

- **T = 0: filling criterion** (th-screening ⟨2⟩3, "use the solved density to measure pinned area").
  Mask = {i : |ν_i − ν_k| ≤ tol}, default tol = D. This is a **superset**, conditional on D, of the
  cells of the exact minimiser that are pinned at ν_k (cells farther than D from ν_k are certainly not
  pinned); it is not an estimate of the pinned area. `area_exact` reports the cells whose computed
  output equals ν_k exactly, with its own qualification: the output is a rounded prox, so at
  ν̄ = nextfloat(ν_k) a probe rounded the entire output onto the cusp although the exact solution is
  uniform above it. Example in the tests (round-2 issue 3): ν̄ = 0.5 + 10⁻¹⁰ on a 4×4 grid with
  W_min = 10⁻⁴ gives D = 5.5·10⁻¹⁰ ≥ 10⁻¹⁰, area 1, area_exact 0 — the tolerance mask is the whole
  grid because the certified distance cannot exclude pinning there.
  The round-1 chemical-potential mask (w = λ − u in the closed jump interval) is **not** used at
  T = 0: at an endpoint of the interval an adjacent flat compressible branch shares the slope, so it
  can mark unpinned cells (review issue 2; test "T = 0 mask" reproduces the two-cell example).
- **T > 0: declared conventions** (no cell is exactly pinned): (i) `chemical`, margin m·kT:
  w = λ − u inside the T=0 jump interval shrunk by m·kT at both ends (m = 0 and 3 in the demo;
  m = 0 is not a measure of incompressibility at T > 0); (ii) `filling`, declared tolerance
  |ν − ν_k| ≤ 1e-3 (th-screening ⟨2⟩5).
- **No cluster count, largest cluster or wrapping** is computed (removed in dis-screening-2:
  connectivity is th-spanning's; the round-2 mask-wrapping issue 3 therefore no longer applies to this
  node, and th-spanning must carry the "possible connectivity only, conditional on D" qualification
  for its own use of these masks).

## Energy-function file format v1 (proposed interface for cl-gaps)

Agreed in practice with cl-gaps: its draft tables (`runs/cl-gaps/T-A/`, 78 files: 13 fields × central,
±σ, steps, steps ±σ) are written in this format and load strictly. Implemented by
`load_energy_function` (strict by default; full schema validation, below) and `write_energy_function`;
round trip and 78-table load tested.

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
range the table represents, th-screening S8); jumps ≥ 0 exactly (a negative jump of any size, even −2⁻⁵⁵, is refused; a jump on the first or last
row is refused); jumps in the declared domain ({0} ∪ [10⁻⁸, 100] E_C);
dμ/dν may be negative only where H4 holds on the intended grid (the solver refuses otherwise).
μ **excludes** the macroscopic Hartree term (neutral background, H3) and includes everything else
in the clean energy per electron at fixed B (interaction within the LL, and for multi-LL tables the
LL kinetic energy ħω_c(n+½) and Zeeman energy, all in E_C at B_T); a constant offset of μ is
irrelevant. Jumps are **chemical-potential jumps Δ_μ**; if they were obtained from a charge gap
as D·Δ_c, say so in `jump_convention`. `mu_err` (1σ, E_C) is optional and ignored by the solver
(propagate uncertainty by solving with tables at ±σ). A finite-T table (kT_EC > 0) replaces H5.

**Strict validation** (`strict=true`, the default; every violation is an error): every metadata line
`# key = value` comes **before the CSV header line**, each key at most once, and each value must be
valid TOML (no fallback to a raw string: `# quantity = mu` is an error); plain `#` comments without
`key = value` may appear anywhere; the CSV header line
must be present before the first data row and be exactly `nu,mu` or `nu,mu,mu_err`; every data row has
exactly as many fields as the header (so `mu_err` is all rows or none); every field parses as a finite
Float64, `mu_err ≥ 0`; ≥ 2 rows; the required keys exist, `format`, `quantity`, `mu_unit` have the exact
values above; `kT_EC` is a finite number ≥ 0 (not a string, not a Bool); `label` and `source` are
non-empty strings; `B_T`, if present, is a finite number > 0; the table must then pass the
`EnergyFunction` constructor (strictly increasing ν except a repeated jump ν, exact jumps ≥ 0, finite μ).
`strict=false` parses only the table (finite numbers, 2–3 fields) and keeps the lenient metadata reader
(raw-string fallback, later keys overwrite).

The `EnergyFunction` invariants (≥ 2 strictly increasing finite fillings, equal lengths, box ends
μL[1] = −∞ and μR[end] = +∞, every other limit finite, **every jump μR − μL ≥ 0 exactly**) are enforced
by the **inner constructor**, so every construction path (table constructor, `add_jump`, the
four-argument constructor) refuses a negative jump such as −2⁻⁵⁵; the constructor copies its arrays.

## What was built

- `src/dis-screening/dis-screening.jl` — module `DisScreening` (includes the files below).
- `src/dis-screening/energyfunction.jl` — `EnergyFunction` (piecewise-linear μ(ν) with jumps Δ_μ),
  `jumps` (fields ν, μL, μR, jump), `jump_at`, `add_jump`, `ef_from_dos_boxes`, `n0`, `nT`
  (closed form), `thermal_smooth` (H5), format-v1 `load_energy_function`/`write_energy_function`.
- `src/dis-screening/solver.jl` — `Grid`, kernel `W(q)=F(q)/q` (`fang_howard(b)`), `kernel_bounds`
  (H4 on every nonzero mode), `setup`, `prox_mean!` (bracketed Newton/bisection; returns the best τ once the root is bracketed), `solve_screening` (FISTA + exact prox + mean constraint;
  stops on the certificate), `certify!`/`certify_point` (⟨2⟩; scaled norms `Ssq`/`l2`; `kkt_violation`, `subdiff_err`: the direct KKT evaluation), `tau_bound`,
  `fft_err_model`, `el_residual` (fixed-field diagnostics, endpoint-safe on descending branches),
  `linear_response`, `energy`.
- `src/dis-screening/domain.jl` — `DOMAIN` (the table above), `check_grid_domain`,
  `check_table_domain`, `check_problem_domain`, `check_candidate` (ν0, `certify_point` x).
- `src/dis-screening/analysis.jl` — `incompressible_mask` (criterion `:filling` default, `:chemical`
  for T>0), `pinned_mask`, `incompressible_stats` (area rows; explicit absent rows for requested
  fillings without a jump). No connectivity.
- `src/dis-screening/io.jl` — `.npy` reader, `load_dis_donors`, `donor_potential` (exact Fourier
  sum, test/demo only), `random_donors`, `write_case`, `provenance` (HEAD at start, dirty flag,
  SHA-256 of each source file).
- `src/dis-screening/physical.jl` — SI constants, `load_materials`, `scales`, `n_cm2_to_B`,
  `ef_synthetic_ll` (**SYNTHETIC** energy function; placeholder Δ_μ values).
- `src/dis-screening/run_bscan.jl` — B-scan driver; `src/dis-screening/summarize_bscan.jl` —
  writes `summary.md` (solver statistics, absent jumps, area table) from `stats.csv`.
- `test/dis-screening/runtests.jl` — 500 tests in 21 test sets, ≈ 90 s on 2 threads under `bin/light`
  (log `scratch/dis-screening/test-r4d.log`).

## How it was checked (test/dis-screening/runtests.jl; all energy functions synthetic)

Run: `bin/light -- julia --project=. test/dis-screening/runtests.jl` → 500/500 pass, 93 s
(`scratch/dis-screening/test-r4d.log`; rows 1–16 as before, bounds in rows 13 and 16 are now the direct KKT bound; rows 17–21 are new). "bound" = distance bound D (ℓ2 over cells, filling units; ⟨2⟩3;
modelled floating point). "KKT bound" = `residual` (⟨2⟩4).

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
| 9 | FFT rounding model (empirical, first order) | 256-bit BigFloat separable direct DFT, grids 6×10, 8×8, 9×1, 32×24, 96×64 | actual 7.9e-17, 1.0e-16, 2.9e-17, 1.9e-15, 9.0e-15 ≤ model 5.9e-14, 5.8e-14, 1.7e-14, 3.2e-12, 2.8e-11 (ratios 744, 578, 597, 1720, 3130) | model ≥ actual |
| 10 | T=0 mask, area only | reviewer's two-cell exact solution (0.25, 0.75), cusp at 0.5; round-2 near-cusp uniform solution ν̄=0.5+1e-10 | filling mask empty, area_exact 0; chemical mask full (documented); explicit absent row; stats rows have no cluster/wrapping fields and `clusters`, `mask_stats` are not defined; near-cusp: D = 5.5e-10 ≥ 1e-10 so the declared area is 1 (superset), area_exact 0 | exact |
| 11 | Format v1 + 78 draft cl-gaps tables | write/read round trip; 22 malformed files (wrong unit/format, missing header line, kT string/negative/NaN/Bool/missing, empty label, B_T negative/string, wrong header, NaN/Inf/text field, extra column, one row, negative mu_err, negative jump, unsorted) + mu_err on the first row only; non-strict parse; all 78 tables of `runs/cl-gaps/T-A` | every malformed file refused; round trip identical; 78/78 load strictly and lie in the table domain | exact |
| 12 | Scaled norms | `l2` on 1e-200, 3e200 vectors against BigFloat; tiny V (1e-170, 1e-150, 1e-100, squares underflow) with ν̄=0 on [−1,1], exact solution −V/W of the alternating mode; round-2 2⁻⁶⁰⁰ reproducer | l2 correct to 1e-14/1e-15; bound ≥ true error in all three; 2⁻⁶⁰⁰ case refused by the domain | bound ≥ true |
| 13 | KKT bound includes rounding | steep ramp slope 1e10, three cells, 256-bit evaluation at the returned filling; nonlinear 6×10 torus (T=0 with 6 pinned cells; H5 kT=0.01) | ramp: true KKT 5.0e-7 ≤ bound 2.1e-5, while the update identity is 0 (the round-2 failure mode); 6×10 T=0: true 1.46e-13 ≤ 1.98e-13; kT=0.01: true 4.3e-10 ≤ bound 4.1e-3 (cells in the steep part of the H5 table) | bound ≥ true |
| 14 | Table constructor, exact jumps | −2⁻⁵⁵, −1e-300, −1e-12 refused; jump at a box end, NaN, Inf, unsorted refused; Δ_μ = 1e-8 solved against the exact two-cell solution; 5e-9, 2⁻⁵⁵, 101 refused by the domain | exact | exact |
| 15 | Declared domain, boundary refusals | every row of the domain table (cells, L, h, V, ν range/magnitude, μ, jumps, slopes both ends, ν̄, tol, ν0, W_min/W_max/κ gap, H5 kT) just outside; baselines just inside accepted | 28 refusals, each with the message "outside the declared domain" | exact |
| 16 | Real draft tables | cl-gaps T-A B=5 T steps 64² and central 8² on the 4 µm tile with a synthetic two-mode V and the 49 nm square-well form factor; central 64² (H4); csathy-711 temperature 7.6 mK (kT/E_C = 6.4e-5) H5-smoothed steps table, max slope 7.8e12 | steps 64²: 20 its, D = 3.2e-8, KKT bound 3.5e-10; central 8²: 30 its, D = 3.9e-8, KKT bound 1.0e-8; central 64² refused (H4: c = 7.5 ≥ W_min = 0.67); 7.6 mK: 20 its, D = 3.2e-8, KKT bound 4.3e-10 | converged |
| 17 | KKT bound at the returned multiplier (round-1 major 1) | 256-bit violation max_i dist(λ − u_i, ∂F̃(ν_i)) at the returned λ | flat μ sweep, 90 (W, μ) cases: 9 with nonzero true violation, 0 bound failures; reviewer's W = 0.3, μ = 0.7: bound 2.1e-15 ≥ 1.1e-16 (was 0); reviewer's box case: ν inside the box, bound 7.6e-14 (was NaN with converged = true); 20000 random tables: prox outputs inside their segment (clamp); fuzz of 46 random tables (flat, ramped, slope up to 10⁷, cusps): 0 failures, largest violation/bound 0.78; test 13 values now: ramp 6.7e-7 ≥ 5.0e-7, 6×10 T=0 2.0e-13 ≥ 1.5e-13, kT=0.01 6.9e-10 ≥ 4.3e-10 | bound ≥ true |
| 18 | Underflow / overflow (major 2) | 256-bit error and KKT violation; reviewer's two-cell W = 8192 (and 1, 3) with a = 5e-324, 1e-320, 2.2e-308, 1e-300, 1e-310 | all: true error ≤ D (≥ 6e-300) and true KKT ≤ bound (≥ 2e-296), neither 0; ±floatmax, 2e3, NaN, wrong-size candidates refused (`ν0`, `certify_point`); candidate at \|x\| = 10³ certifies finite | bound ≥ true |
| 19 | H4 coverage (major 3) | square-well form factor, 4 µm tile, 13 fields × 3 grids × 78 tables | steps tables 117/117 accepted, full tables 117/117 refused; 8 T central on 8×8 accepted at 1.08 h_min = 38 ℓ_B, refused at 0.92 h_min | exact |
| 20 | Strict loader, inner constructor (major 4) | reviewer's mutations on the 5 T steps table + 6 more | bare-word TOML, unquoted source, malformed array, metadata after the last row / after the header / between rows, duplicate keys: all refused with a TOML/duplicate message; non-strict stays lenient; raw four-argument constructor refuses −2⁻⁵⁵, finite box ends, NaN, infinite interior limit, unsorted, wrong lengths; copies its arrays | exact |
| 21 | Warm starts / mean projection (th-spanning observation) | `prox_mean!` with an unattainable tol on 65536 cells; target outside the table; warm starts ν0 = cold + dν on 64² | no error, \|mean error\| < 1e-12; unbracketed target errors; 6 warm starts converge and agree with cold solutions within the bounds | exact / bound |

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

### Demo B-scan (SYNTHETIC energy function; pipeline demonstration only) — **re-run PENDING**

Configuration (unchanged from round 1): `src/dis-screening/run_bscan.jl demo-synthetic generate`:
81 values of ν̄ = 0.25…2.25 (step 0.025, B = 16.5…1.84 T); Poisson donor sheet generated in the driver
(DEMO parameters, not a real sample: n = n_d = 1e11 cm⁻², spacer 80 nm, Fang–Howard b = 0.2/nm, 4 µm
box, 256² grid, h = 15.6 nm, seed 1, 15983 donors — count drawn with the rounded-normal approximation;
bare rms 8.86 meV); materials `data/materials/gaas.toml`; T = 0.3 K under H5; energy function
`ef_synthetic_ll` (spin-split free LLs, 0.1 meV flat-top DOS width, synthetic **μ jumps** Δ_μ = 0.02 E_C
at ν = 1/3, 2/5, 3/5, 2/3, placeholders); tol = 1e-6 on D. Reported fillings 1/3, 2/5, 3/5, 2/3, 1, 2, 3
(explicit `present=false` rows when absent). Maps at ν̄ = 0.325, 0.5, 0.675, 1.0, 1.5, 2.0.

**Status: NOT RUN (see HANDOFF).** The heavy job `dis-screening-bscan-r2` (`HEAVY_PRIO=6`, 6 GB, 2
threads, ~2000 s) was not run for this revision; no summary is pasted here because none exists from the
final code. `runs/dis-screening/demo-synthetic/` still holds the **round-1 outputs**, whose `stats.csv` has
the old columns and which are **superseded and must not be used**. Resume command in the HANDOFF. The new run
overwrites `stats.csv`, `summary.md`, the maps and the sidecars (columns: `B_T, nu_bar, lB_nm, EC_meV,
kT_over_EC, nu_std, dist_bound_nu, kkt_bound_EC, kkt_update_diag_EC, el_residual_strict_EC,
el_residual_local_EC, iterations, converged, criterion, param, nu_f, mu_jump_EC, present, area,
area_exact`). A 3-point smoke run of the final driver at N = 64 (ν̄ = 1.9, 2.0, 2.1, T = 0.3 K) converged
with D ≤ 8.9e-7, 3.6e-7, 3.3e-7 and KKT bound 7.5e-4, 5.6e-4, 6.9e-4 E_C (steep H5 branches); not a result.

## Unresolved / failed

- **No physical energy function from this node.** Tests/demo use synthetic μ(ν); the project's μ(ν)
  comes from cl-gaps (draft tables load; `int-first-trace` uses them). Nothing here establishes a
  GaAs number.
- **Floating-point part of both bounds is modelled**, not an interval bound: an empirical first-order
  FFT model (checked against BigFloat on grids up to 96×64, extrapolated beyond), a first-order per-cell
  prox model, and a first-order treatment of the multiplier error. The exact-arithmetic part
  (⟨2⟩1–⟨2⟩4) is an argument in this file; the round-2 reviewer confirmed it holds under H4.
- **The distance bound is an ℓ2 bound** used for the sup norm; for the 256² demo grids ≈ 1e-7–1e-6 in
  filling, far above the actual error (bound/true ≈ 10²–10⁴), because of 1/(1−κ) ≈ W_max/W_min ≈ 800.
- **The KKT bound is large on steep branches because the violation is:** x⁺ is a float, so the inclusion
  at it has error slope·ulp (≈ 10⁻³ E_C at slope 10¹³; the direct bound equals the 256-bit violation there,
  ⟨2⟩4); on flat/compressible cells it is dominated by the empirical FFT allowance (≈ 10⁻¹⁰–10⁻⁹ at 256²).
  Convergence is judged by D.
- **Incompressibility at T>0 is a convention** (chemical margin or declared filling tolerance); no
  criterion is derived. Transport must use ν(r). At T = 0 the mask is a superset conditional on D.
- **Domain.** Inside the table above only. Outside (e.g. tiny table ranges, jumps below 10⁻⁸ E_C,
  slopes beyond 10¹⁴, W_min < 10⁻⁵, grids above 2²⁴ cells, H5 kT/E_C outside 10⁻⁶–0.5) the code refuses
  rather than guessing; if a later node needs more, the bounds must be re-checked there. The FFT model
  is checked only up to 96×64 (extrapolated to 2²⁴ cells).
- **Negative compressibility.** Supported only while H4 holds on the chosen grid (central cl-gaps
  tables need c ≈ 7–17 E_C vs W_min ≈ 0.4–0.8 at 256²–64²: refused on those grids; only coarse
  grids pass, e.g. 8² at 5 T); no convex-envelope option (that would be a new physical model,
  th-screening ⟨2⟩4).
- **H1 is not tested:** LDA validity for strips of width ~ℓ is not addressed; the CSG test is a test
  of the solver's mathematics, not of the physics at that scale.
- **No gates/images (H2).** The CSG half-space case (Eq. (19)) is not implemented.
- **dis-donors input**: the reader matches dis-donors' format and loads `runs/dis-donors/test-sheet`
  (round-1 reviewer: shape, zero mean, 9.272662 meV rms match its sidecar).
- **Demo donor count** uses a rounded-normal approximation to the Poisson draw for mean > 500
  (kept so that the demo configuration is reproducible; labelled in code and sidecar).
- **Convergence rate** is ~√(W_max/W_min) iterations per e-fold.
- **Demo re-run not done** (see HANDOFF and Results).

## Changes after round-1 review

Review: `reviews/dis-screening.md` (round 1, FIX NEEDED). Every item, in order. (Historical: statements
here about wrapping, `clusters`/`mask_stats`, the "certified" residual and Higham are superseded by
"Changes for dis-screening-2" below.)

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

## Changes for dis-screening-2

Review: `reviews/dis-screening.md`, "Round 2" (REJECT, GPT-6.2 Sol, revision 9853163); advisor ruling:
declared domain, not case-by-case. Every item:

**(0) Domain of validity.** New section "Domain of validity" (table of ranges, rounding assumptions)
and `src/dis-screening/domain.jl`; refusals via `solve_screening`/`setup`/`certify_point`/
`thermal_smooth`, tests at the boundary (test 15). The ranges cover the cl-gaps tables (13 fields,
ν ∈ [0, 2.5], jumps 0.075–2.04, slopes −16.6…+1.4, scanned over all 78 files), 4 µm tiles on
64²–256² and the csathy-711 H5 temperature (checked at 2, 5, 8 T: kT/E_C = 1.0e-4, 6.4e-5, 5.1e-5,
max slope 8.9e12).

**(1) Certificate — major 1 (2⁻⁶⁰⁰ underflow).** All ℓ2 sums in `certify!` (fixed-point residual, ρ,
‖x‖, ‖ψ‖, ‖V‖, ‖y‖, KKT ℓ2) use scaled accumulation (`Ssq`, `l2`), so squares neither underflow nor
overflow. The 2⁻⁶⁰⁰ reproducer is now **refused by the domain** (table range 10⁻¹⁸¹ < 0.1, ν̄ margin);
inside the domain tiny-V solves with underflowing squares keep bound ≥ true error (test 12). The
pinned-cell coordinate error (rounded thresholds) is now part of ρ (⟨2⟩5b); previously pinned cells
were taken as exact.

**(2) KKT residual — major 2.** Choice: **include the rounding**. `ScreeningResult.residual`
(CSV `kkt_bound_EC`, sidecar `kkt_bound`) is now a modelled upper bound including the proximal-graph
(ρ_i × local slope via the subdifferential extension), y-update and FFT rounding (⟨2⟩4); the update
identity is kept as `residual_update` (CSV `kkt_update_diag_EC`, sidecar `kkt_update_diag`), labelled a
diagnostic that certifies nothing. Test 13: steep ramp (update 0, true 5.0e-7, bound 2.1e-5) and a
6×10 torus against a 256-bit evaluation. The reviewer's exact case (slope 10¹², |μ| ~ 5·10¹¹) is outside
the domain (|μ| ≤ 10³); the slope-10¹⁰ analogue is inside. The generated summary and CSV carry the
qualification ("MODELLED upper bound…"), and the node says where the bound is loose (⟨2⟩4).

**(3) Wrapping — major 3.** Removed: `clusters`, `mask_stats`, cluster/wrapping fields of
`incompressible_stats`, the CSV columns `nclusters, largest_cluster, wraps_x, wraps_y,
complement_wraps_x, complement_wraps_y`, the wrapping table of `summary.md`, and every wrapping claim of
this file. The masks remain as plain area outputs (`area`, `area_exact`) with their qualification
(superset conditional on D; rounding of exact pinning). th-spanning is unaffected (it includes its own
snapshot of d9849c0). Its cross-check test `test/th-spanning/runtests.jl` ("cross-check with
dis-screening's 4-connected clusters") uses `DS.clusters` from that snapshot; it needs no change.

**(4) Loader and constructor — major 4.** `load_energy_function(strict=true)` now validates the whole
schema (header line present and exact, rectangular rows, all fields finite, `kT_EC` a finite real
≥ 0, `label`/`source` non-empty strings, `B_T` finite > 0, `mu_err` ≥ 0 and complete, ≥ 2 rows).
`EnergyFunction` refuses any negative jump **exactly** (the old 1e-14·max(1,|μ|) tolerance is gone;
−2⁻⁵⁵ is refused), non-finite entries and a jump on the first/last row; the domain further requires
jumps ∈ {0} ∪ [10⁻⁸, 100] E_C. Tests 11 and 14 (22 malformed files, the 78 tables, the constructor
cases).

**Rule-6 minor.** The Higham theorem attribution is removed from the node and the code. ⟨2⟩5a states
the FFT allowance as an empirical first-order model with its coefficient (14 = 2 × 2 × 3.5) and the
small-grid checks (now five grids up to 96×64, ratios 578–3130; test 9).

**Stale text.** "cl-gaps has not started" corrected: draft tables exist, load strictly and are scanned
for the domain.

**Also.** `solve_screening` now refuses `maxiter < 1`, a `ν0` of the wrong size, or non-finite `ν0`;
`certify_point` refuses an `x` of the wrong size or non-finite.

**Demo outputs.** The demo B-scan must be re-run for the new CSV columns; it is queued (heavy job
`dis-screening-bscan-r2`, prio 6) and had not started when this was written; see Results.

**API changes list.** Signatures of `solve_screening`, `load_energy_function`, `incompressible_mask`
unchanged. Behaviour: new refusals; `residual` meaning; removed `clusters`/`mask_stats` and the
cluster/wrapping fields; `Certificate` field renames; `ScreeningResult` gained `residual_update`;
`incompressible_stats` row fields.

## Changes after round 1 (dis-screening-2)

Review: `reviews/dis-screening-2.md` (round 1, FIX NEEDED, GPT-6.2 Sol). One revision; round 2 is final and deferred. Every item:

**Major 1 — KKT bound zero or NaN.** (i) `prox1` clamps every linear-branch output into [ν_k, ν_{k+1}], and the clamp displacement is added to the per-cell coordinate allowance ρ (triangle inequality). The reviewer's second case (ν₁ = 1.5983113365376924 outside [0.4548…, 1.5983113365376922]) now returns ν₁ = hi exactly. (ii) The reported `residual` is no longer the identity-based bound but the DIRECT evaluation of the coupled KKT inclusion at the returned float x⁺ and float λ = fl(τ/t) with allowances for the scalar arithmetic, the table interpolation and the FFT (⟨2⟩4, `kkt_violation`, `subdiff_err`). This includes the rounding of t·μ and τ/t on flat subdifferentials: the reviewer's case now gives 2.1·10⁻¹⁵ against 1.1·10⁻¹⁶ (was 0). (iii) A NaN bound becomes Inf, and `converged` requires finite `dist_bound`, `kkt_bound`, `dist_in`, `eps_T` and a finite filling. `subdiff` returns (NaN, NaN) for a NaN filling instead of indexing out of bounds. Tests: set "major 1" (flat sweep, reviewer's two cases, 20000-table clamp check, 46-case fuzz).

**Major 2 — underflow.** Chosen: account, plus refuse what the model cannot cover. Account: absolute floor UFLOW = 2⁻¹⁰⁰⁰ in ρ, the y-update allowance, the mean-error allowances (now also for e_in), `fft_err_model`, `subdiff_err` and the KKT bound; ℓ2 norms accumulated sequentially are inflated by (1 + (N+8)ε); final D and KKT bounds are rounded outward ((1 + 64ε)). Rationale and the size of the floor are in "Rounding assumptions". Refuse: candidate fillings (`ν0`, `certify_point` x) with a non-finite entry, the wrong size or |x_i| > 10³ (`check_candidate`, `DOMAIN.x_abs`), so ±floatmax cannot reach the arithmetic. The reviewer's reproducers (W = 8192 with a = nextfloat(floatmin), 2048·nextfloat(0), …) now give D ≥ 6·10⁻³⁰⁰ ≥ the true error and a KKT bound ≥ the true violation.

**Major 3 — H4 vs the full cl-gaps tables.** The declared coverage is narrowed explicitly (section "Domain of validity", "Declared coverage of the cl-gaps tables"): the 39 steps tables on 64²–256²; the full tables only on grids coarse enough for H4 (≳ 35–40 ℓ_B per cl-gaps). The advisor's ruling is quoted there (wave 1 uses the steps tables; the full tables are wave 2). Test set "major 3".

**Major 4 — strict v1 loader.** Malformed TOML metadata is an error (no raw-string fallback), duplicate keys are an error, and every metadata line must precede the CSV header (all in strict mode; `strict=false` unchanged). The non-negative-jump invariant (and finiteness, ordering, box ends, equal lengths) is in the INNER constructor of `EnergyFunction`, which also copies its arrays, so the four-argument constructor cannot build a negative jump. Test set "major 4".

**Minors.** Scales corrected from my own sweep of all 39 H5-smoothed steps tables at 7.6 mK (W_min 0.0393–0.0787 at 256² and 0.425–0.850 at 64²; max branch slope 1.33·10¹³ at 2 T; domain table). "KKT allowance can be large" restated with the direct bound's numbers (⟨2⟩4: steepest H5 branch 6.4·10⁻⁴ E_C, equal to the 256-bit violation). The draft status of cl-gaps is no longer described as pending: the coverage paragraph cites its accepted tables and thresholds.

**Orchestrator item (th-spanning, warm starts).** Reproduced on the d9849c0 snapshot (`scratch/dis-screening/warmprobe-dbg.log`: bracket exhausted, r = 1.7·10⁻¹³ > tol 1·10⁻¹³, N = 65536, ν̄ = 0.325, ν0 = r0.ν + 5·10⁻³). Cause: the mean of 65536 similar numbers cannot be resolved to 10⁻¹³ with a sequential sum, and the old loop had no exit at adjacent floats. Fixed in `prox_mean!` (best τ once bracketed; forced bisection when Newton stalls; error only for an unbracketed target). Test set "warm starts". int-first-trace's warm starts along a field sweep are therefore safe from this failure.

**Not done:** the demo B-scan re-run (see HANDOFF).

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
(19), (19′), (20), (25)–(27) and the text after Eq. (29)). No theorem from a source not held in `refs/`
is relied on (the FFT allowance is an empirical model, ⟨2⟩5a). O'Donoghue & Candès (2015) adaptive
restart: algorithmic choice only, no result relied on.
