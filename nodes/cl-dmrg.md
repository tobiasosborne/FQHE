# cl-dmrg — DMRG for the FQH problem on the cylinder

Status: **draft, in progress** (worker Opus 5.5). Nothing here is accepted.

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
* **H2 (direct-term range regulator).** The Coulomb direct term W(d) (growing like −(2/L_y) ln d) is
  kept exactly for d ≤ r_c and rolled off with cos² to zero at 2r_c (exact shift-register MPO, no
  fit — exponential fits of W failed to compress, see Unresolved). For a gapped state the error is
  O(ln r_c · e^{−r_c/ξ_orb}) plus the residual charge-density-wave amplitude squared; measured by
  varying r_c.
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

## Results

(running)

## Unresolved / failed

* Sum-of-exponentials compression of the Coulomb direct term W(d) (log growth) did not compress
  (exponential taper e^{−d/20}: 79 exponentials, error 2.8e-6) — replaced by an exact shift
  register of length 2r_c (MPO bond dimension grows by 2r_c).
* No momentum quantum number in the MPS (only U(1) charge): costs a factor in speed, and momenta
  of Schmidt states are measured, not imposed.

## Proposed dictionary entries

* **Cylinder energy convention (self-image).** On the cylinder, Coulomb energies include the
  neutralising background and the interaction of each electron with its own periodic images:
  E/N = e_orb/ν + ε_self as defined in nodes/cl-dmrg.md. With it a filled LL has the 2D value
  −½∫d²q/(2π)²Ṽ at every L_y.

## References fetched

None (used refs/zaletel-2015-infinite-cylinder-1410.3861, already present).
