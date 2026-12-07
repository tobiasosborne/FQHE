# cl-dmrg — DMRG for the FQH problem on the cylinder

Status: **draft, in progress** (worker Opus 5.5). Nothing here is accepted.

## HANDOFF (wind-up, 2026-12-07 ~13:50)

**(1) Done and checked (numbers):**
* Code in `src/cl-dmrg/`: interaction (Coulomb + square-well thickness, LL n=0,1; pseudopotentials),
  ERA compression, FSM MPO, independent ED, iDMRG (two-site, McCulloch prediction, U(1) charge),
  ES with measured momenta, density correlations, checkpointed driver `run_idmrg.jl`, `jobs.sh`,
  `analyze.jl` (written, **never run**).
* MPO = ED to ≤ 4.4e-15 (4 cases). Filled LL identity to 9e-11. V1 Laughlin zero mode: finite 2e-10,
  iDMRG 9e-13. ν=1 Coulomb iDMRG E/N + √(π/8) = 5.7e-15 (after raising the iterations to 14; this
  testset re-checked standalone, the **full suite was not re-run after that edit**; the earlier full
  run gave 26/27 pass, the failure being this testset). The suite takes ~12 min wall on the loaded
  machine, mostly compilation: **over the 2-min target**.
* ES machinery on exact V1 Laughlin, L=8, χ=13: one-sided counting 1,1,2,(2, truncated) for
  K = 0..3 in Q=0; off-diagonal momentum weight 1e-8.
* Density correlations validated against independent finite DMRG (ITensorMPS `expect` and
  `correlation_matrix`, V1, L=8, N_e=12, bulk site): C(1) 0.17054 vs iDMRG 0.17068, C(2) −0.10860
  vs −0.10878, C(3) −0.06428 vs −0.06423. Bulk occupations 0.4925/0.2534/0.2534 in both (strong
  CDW at L=8 is real, not a bug). Scripts: `scratch/cl-dmrg/esv1.jl`, `scratch/cl-dmrg/dens_fin.jl`.
* First Coulomb numbers (light runs, LLL, w=0, ν=1/3, L_y=8, in `runs/cl-dmrg/energies.csv`):
  μ=0.1: E/N = −0.4102748153 (χ=87, trunc 1e-12, iteration-convergence error 4e-11/ν);
  μ=0.05: E/N = −0.4101558427 (χ=86). The **μ→0 limit is open**: the two points differ by 1.2e-4
  and the extrapolation depends on the assumed form (μ²: −0.410116; μ² ln μ: −0.410098; the spread
  is ~2e-5 between these, larger if the form is different). A third μ (0.025, and 0.2) is needed.
  **No agreement with DM033 (−0.410164(4)) is claimed**; L_y=8 is also far from L_y→∞.
  Coulomb ES at L=8: Q=0 levels at K=0: 0.35, K=1: 3.9, K=2: 6.8, plus non-chiral levels
  K=−1: 6.8 and K=−2: 15.1; the counting is not resolvable at L=8 (needs larger L_y).

**(2) Half-done:** μ→0 extrapolation (needs μ=0.025); the ES counting at larger L_y; the
correlation length (`analyze.jl` fit never run); ν=2/5 and 1/2, the thickness case, and L_y ≥ 10
(all only queued); comparison with cl-ed-torus/sphere; charge gap (**not attempted, open**); a test
reading ground-truth (not written).

**(3) Heavy jobs, all queued (prio 50, none started), `runs/logs/heavy-q/waiting/`:**
`cl-dmrg-n13a`, `-n13b`, `-n13c`, `-n13d`, `-n13w`, `-n25a`, `-n12a`. Each was launched as
`nohup bin/heavy cl-dmrg-<job> 8 4 -- src/cl-dmrg/jobs.sh <job> &` (`<job>` = n13a…). Configs in
`src/cl-dmrg/jobs.sh`. Re-running the same command resumes from `scratch/cl-dmrg/ckpt/<label>.jls`.
At L=8 one iteration takes 1–5 s, so L≤12 jobs will probably finish well inside their walltime.
Suggest adding `nu13_L8_mu0.025` (and `mu0.2`) to n13a, with `maxits=150`.

**(4) Resume commands:**
* Tests: `OPENBLAS_NUM_THREADS=1 bin/light -- julia --project=. test/cl-dmrg/runtests.jl`
* One config, light: `OPENBLAS_NUM_THREADS=1 bin/light -- julia --project=. src/cl-dmrg/run_idmrg.jl p=1 q=3 L=8 root=100 chis=60,120 mu=0.025 maxits=150 label=lt_nu13_L8_mu0.025 walltime=540`
* Analysis: `julia --project=. src/cl-dmrg/analyze.jl` (fix the μ→0 step first: use three μ
  values and fit E0 + aμ² ln μ + bμ²; the `nrow == 1` filter breaks if `lt_` and heavy rows
  coexist for the same μ).
* Always set `OPENBLAS_NUM_THREADS=1` (12 BLAS threads made it 13× slower).

**(5) Next steps, in order:** run the full test suite; add μ=0.025/0.2 and settle μ→0; let the
queued jobs run and run `analyze.jl`; ES counting and ξ at L_y ≥ 12 vs DM034 (2.5 ℓ_B); compare
with cl-ed-torus/sphere; write a ground-truth validation test; charge gap (domain-wall/segment
method, open); fill the Results section; ask for review.

## Statement

Infinite-cylinder DMRG (McCulloch-style iDMRG with two-site updates, White's density-matrix
perturbation, U(1) charge conservation; **no momentum conservation**) for spin-polarised electrons
in a single Landau level n = 0 or 1 on a cylinder of circumference L_y (dictionary: Cylinder,
Landau gauge), with the projected interaction Ṽ(q) = V(q) F_n(q)², V(q) = 2π F(q)/q in E_C ℓ_B²
(dictionary: effective 2D interaction, LL form factor, thickness form factor). Delivers, where
reached (see Results): energy per electron and per flux vs L_y and χ, entanglement spectra with
momentum labels, density correlation lengths.

## Hamiltonian (derivation; to be turned into a structured proof by a theory node if wanted)

Units ℓ_B, E_C. Orbital k: k_y = κk, κ = 2π/L_y, centre X_k = κk. Projected density matrix element
⟨k−t| e^{−iq·r} |k⟩ = e^{−iq_x(X_k+X_{k−t})/2} F_n(q), q = (q_x, κt). Hence

    H_2b = ½ Σ_{k,k',t} V(t, k−k'−t) c†_{k−t} c†_{k'+t} c_{k'} c_k,
    V(t,s) = (1/L_y) ∫ dq_x/(2π) Ṽ(√(q_x²+κ²t²)) cos(q_x κ s).

* **t = 0 line (Coulomb).** V(0,s) diverges logarithmically at q_x → 0 (1D log interaction of the
  orbital charge lines). With a uniform neutralising background and fixed N the t = 0 part plus
  background equals exactly ½ Σ_{k≠k'} W(k−k') δn_k δn_k', δn = n − ν,
  W(s) = (1/L_y)∫dq_x/(2π) Ṽ(q_x,0)[cos(q_xκs) − 1], because the divergent constant multiplies
  ⟨(δN)²⟩ = 0. Neglected: the background's own Fourier components at q_x = jL_y (j ≠ 0), relative
  size O(e^{−L_y²/4}) (background modelled as ν per orbital line, Gaussian-smeared).
* **Self-image convention.** E_total = ⟨H⟩ + N ε_self with ε_self = Σ_{t≥1} V(t,0) − ½∫d²q/(2π)²Ṽ.
  This is the cylinder analogue of the 2D jellium energy ½ Σ_{q≠0} Ṽ(⟨ρ̄ρ̄⟩ − N)/A with the
  "−N" (self-interaction) term evaluated in the plane, i.e. each electron interacts with its own
  periodic images. It removes the log-divergent self-energy of a line charge, and gives the exact
  identity E/N = −½∫d²q/(2π)²Ṽ for a filled LL at every L_y (tested; −√(π/8) for n = 0, F ≡ 1).
  Energies per electron therefore converge to the 2D thermodynamic (jellium) value as L_y → ∞.
* **Antisymmetrised form used by the MPO.** For created pair i<j, annihilated l<m, i+j = l+m, the
  coefficient of c†_i c†_j c_m c_l is A = V(i−l, m−i) − V(m−i, i−l). With outer pair a<b, inner pair
  a+g < b−g (gap g ≥ 1, inner span d ≥ 1): A = C_g(d) = V(g, g+d) − V(g+d, g), the same for "outer
  created" and its Hermitian conjugate. g = 0 is diagonal: −V(d,0) n_i n_j (exchange) and, for
  Coulomb, W(d) δn_i δn_j (direct + background); for short-range interactions V(0,d) − V(d,0) on n n.
* **Jordan–Wigner.** With c_k = (Π_{j<k}F_j) a_k, F = (−1)^n: a site-ordered product O₁O₂O₃O₄ equals
  (o₁F)F…F o₂ (o₃F)F…F o₄ (strings on the open gaps (s₁,s₂) and (s₃,s₄)); a†F = a†, aF = −a.
  Reordering c†_a c†_b c_{b'} c_{a'} (a<a'<b'<b) to site order costs a sign −1, giving
  c†_a c†_b c_{b'} c_{a'} = + a†_a F^{g−1} a_{a'} a_{b'} F^{g−1} a†_b. Checked to machine precision
  against an independent Fock-space ED that applies the unsymmetrised H_2b with occupation-count
  signs (test "MPO equals ED").
* **Energy per electron.** E/N = e_orb/ν + ε_self (Coulomb), e_orb = ⟨H_MPO⟩ per orbital;
  E/N = e_orb/ν for short-range model interactions (no background). Energy per flux = ν E/N.

Approximations (named):
* **H1 (range cut of coefficients).** Off-diagonal C_g(d) and exchange V(d,0) sequences are cut
  where |coefficient| < tol·scale (tol = 1e-8 in production), then compressed to sums of
  exponentials (eigensystem realisation, Hankel SVD; Zaletel et al. 2015, Sec. II.A.2) with max
  error ≤ tol. Error in energy per orbital ≲ (number of terms)·tol·⟨|operator|⟩; measured by
  varying tol.
* **H2 (regulator of the direct line).** The bare direct term W(d) grows like −(2/L_y) ln d, so the
  MPO needs a range regulator. On the q_y = 0 line only, 1/|q_x| in Ṽ is replaced by
  1/√(q_x² + μ²): W_μ(s) = (1/L_y)∫dq_x/(2π) (q_xṼ(q_x,0)) cos(q_xκs)/√(q_x²+μ²), plus the constant
  ½W_μ(0)ν(1−ν) per orbital from the k = k' term. Ṽ stays ≥ 0 on every line, so H stays positive
  semidefinite; W_μ decays like e^{−μκd} and compresses to ~10 exponentials. μ → 0 recovers the
  Coulomb energy (the divergent constant multiplies ⟨(δN)²⟩ = 0). Small-μ form: the change is
  (1/L_y)∫dq [Ṽ_μ−Ṽ](q,0) S(q,0) with S ∝ q² for a gapped state, i.e. O(μ² ln μ); extrapolated
  from μ = 0.1 and 0.05 assuming E_0 + bμ² with error bar |E_0 − E(0.05)|.
  *Failed first attempt, recorded:* tapering the background-subtracted W(d) to zero beyond a range
  r_c (cos² roll-off) makes the kernel's small-k Fourier transform large and negative (the
  subtracted constant times the window), so H is unbounded below in the neutral sector; iDMRG then
  ran away (e/orbital −0.48 at L_y = 6 against a finite-DMRG bulk value −0.0234 for the same MPO).
* **H3 (no LL mixing, spin-polarised, single LL).** As in the dictionary's projected interaction.

## What was built

* `src/cl-dmrg/cl-dmrg.jl` — module `ClDMRG` (includes the files below).
* `src/cl-dmrg/interaction.jl` — Ṽ(q) (Coulomb with square-well thickness form factor, LL n=0,1,2;
  or plane-pseudopotential model interactions), V(t,s), W(s) (fast composite Gauss–Legendre and
  adaptive reference versions), coefficient sequences `hamspec`, energy constants.
* `src/cl-dmrg/hankel.jl` — sum-of-exponentials compression (ERA / Hankel SVD).
* `src/cl-dmrg/mpo.jl` — finite-state-machine MPO (bulk tensor), QN ITensor conversion,
  finite MPO, dense matrix.
* `src/cl-dmrg/ed.jl` — independent Fock-space ED Hamiltonian on an open orbital chain.
* `src/cl-dmrg/idmrg.jl` — iDMRG engine, Schmidt spectrum, momentum of left Schmidt states,
  density correlations.
* `test/cl-dmrg/runtests.jl` — tests below.

## How it was checked

(numbers being filled in; see test file)

* Thickness form factor (square well, w = 3ℓ_B): closed form (sympy) vs double quadrature,
  |Δ| ≤ 2e-16 at q = 1e-6…5.
* Plane limits: V_1(LLL Coulomb) = √π/4 to 1e-15; ∫d²q/(2π)²Ṽ = √(π/2) to 5e-16.
* Fast V(t,s), W(s) vs adaptive quadrature: max |Δ| 1e-15 (L=12, n=0) after fixing the grid.
* Filled LL identity E/N = −½∫Ṽ: holds to 9e-11 (the cut tol 1e-9 of the exchange sequence).
* MPO (exact FSM) vs independent ED, N_orb = 8, full Fock space (256 states):
  Coulomb L=6 n=0: 2.7e-15; Coulomb L=5 n=1 w=2: 4.4e-15; pure V_1 L=6: 3.6e-15 (max-row-sum norm,
  ‖H‖ ≈ 5–13).
* iDMRG, pure V_1 at ν=1/3, L=8: energy per orbital → −1e-10 (zero within the MPO fit tolerance
  1e-8), χ = 13 at cutoff 1e-12.
* iDMRG energy estimator vs finite DMRG (ITensorMPS `dmrg`, same bulk FSM, open chains, bulk
  energy from E(N₂) − E(N₁)), Coulomb ν=1/3, L_y = 6, μ = 0.1, χ ≤ 60:
  iDMRG e/orbital = −0.1093623800 (24 iterations, converging geometrically with ratio 0.53 ≈
  e^{−6μκ}); finite (E₆₀−E₃₀)/30 = −0.1092935, (E₉₀−E₆₀)/30 = −0.1093603 (approaching the iDMRG
  value; residual 2e-6 shrinks with length as expected for the e^{−μκd} range).
* Short-range model V_1 = 1, V_3 = 0.4 (gapped, not exactly solvable), L_y = 7: iDMRG e/orbital
  converged to 0.13095399795 (χ = 120, 40 iterations; finite-DMRG comparison timed out on the
  loaded machine, not done).
* Momentum of Schmidt states: diagonal of X = Σ_{k≤0} k δn_k in the Schmidt basis comes out as
  exact integers with zero off-diagonal weight (L_y = 6 smoke run), confirming K conservation of
  the iDMRG state although K is not imposed.

## Results

(running)

## Unresolved / failed

* Sum-of-exponentials compression of the Coulomb direct term W(d) (log growth) did not compress
  (exponential taper e^{−d/20}: 79 exponentials, error 2.8e-6); the taper also made H unbounded
  below (H2). Replaced by the μ-screened direct line (H2), which compresses to Λ≈10 (MPO w=54 at
  L_y=8, tol 1e-8).
* No momentum quantum number in the MPS (only U(1) charge): costs a factor in speed, and momenta
  of Schmidt states are measured, not imposed.

## Proposed dictionary entries

* **Cylinder energy convention (self-image).** On the cylinder, Coulomb energies include the
  neutralising background and the interaction of each electron with its own periodic images:
  E/N = e_orb/ν + ε_self as defined in nodes/cl-dmrg.md. With it a filled LL has the 2D value
  −½∫d²q/(2π)²Ṽ at every L_y.

## References fetched

None (used refs/zaletel-2015-infinite-cylinder-1410.3861, already present).
