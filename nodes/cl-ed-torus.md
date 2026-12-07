# cl-ed-torus — exact diagonalisation on the torus

Status: draft (work in progress). Worker: Opus 5.5.

## Statement
Exact diagonalisation of spin-polarised electrons projected to one Landau level (n = 0, 1) on a
torus of any lattice shape (rectangular with aspect ratio, hexagonal, general), with twisted
boundary conditions, Coulomb interaction with optional thickness form factor, Madelung
(self-image) energy, full magnetic-translation symmetry (Haldane 1985) giving (K1, K2)-resolved
spectra, and an API for one-body (disorder) potentials without momentum reduction.


## Formulation (derived here; checked numerically by the tests below)

Units ℓ_B = 1, energies in E_C (dictionary). Charge −e, B>0.

1. **Guiding centres.** With π = p + eA, [π_x, π_y] = −i (dictionary), R = (x − π_y, y + π_x)
   commutes with π and [R_x, R_y] = +i. Hence [q·R, q'·R] = i q×q' (q×q' = q_x q'_y − q_y q'_x), and
   t(d) = exp(i d×R) translates R by d, with t(d)t(d') = t(d')t(d) e^{−i d×d'}.
2. **Torus.** Lattice a1, a2 with a1×a2 = A = 2πN_φ; reciprocal b1 = 2π(a2_y, −a2_x)/A,
   b2 = 2π(−a1_y, a1_x)/A (b_i·a_j = 2πδ_ij, b1×b2 = 2π/N_φ). Boundary conditions with twists:
   t(a_i) = e^{iθ_i} on every particle. U = t(a2/N_φ), V = t(a1/N_φ) satisfy UV = VU e^{2πi/N_φ};
   the one-particle space of one Landau level is the N_φ-dimensional clock/shift representation
   U|j⟩ = e^{i(2πj+θ2)/N_φ}|j⟩, V|j⟩ = |j+1⟩, V|N_φ−1⟩ = e^{iθ1}|0⟩. For a rectangular torus
   (a2 ∥ y) |j⟩ are the Landau-gauge orbitals (k_y = (2πj+θ2)/L2). The same construction works
   for any lattice (hexagonal etc.); geometry enters only through |q|.
3. **Density operators.** For q = m1 b1 + m2 b2: e^{i b1·R} = t(−a2/N_φ) = U^{−1},
   e^{i b2·R} = V, and by BCH e^{iq·R} = U^{−m1}V^{m2} e^{iπ m1 m2/N_φ}. Matrix elements:
   ⟨a|e^{iq·R}|b⟩ = δ_{a, (b+m2) mod N_φ} exp[iθ1⌊(b+m2)/N_φ⌋ − i m1(2πa+θ2)/N_φ + iπ m1m2/N_φ].
   Projection to LL n: e^{iq·r} → F_n(q) e^{iq·R} (dictionary LL form factor).
4. **Hamiltonian.** V_per(r) = (1/A)Σ_{q≠0} V(q)e^{iq·r} (q = 0 dropped against the neutralising
   background). The electrostatic energy of N electrons + background per cell is
   ½Σ_{i≠j}V_per(r_ij) + (N/2)ξ with the Madelung (self-image) constant
   ξ = lim_{r→0}[V_per(r) − V(r)] (standard Ewald bookkeeping; this is the convention of Yoshioka's
   torus work, *not read locally*, see References). Projected:
   H = (1/2A) Σ_{q≠0} W(q) :ρ̄(q)ρ̄(−q): + Nξ/2, W(q) = V(q)F_n(q)², V(q) = 2πF(q)/q.
   Pseudopotential Hamiltonians W(q) = 4πΣ_m V_m L_m(q²)e^{−q²/2} (from the dictionary V_m formula
   and ∫₀^∞ L_m L_m' e^{−t}dt = δ) keep the q = 0 term and have ξ = 0, so H = Σ_{i<j} Σ_m V_m P_m(ij)
   exactly (up to periodic images, exponentially small in L).
5. **Two-body table.** Writing H = Σ A[a,c,d,b] c†_a c†_c c_d c_b, all θ2-dependence cancels and
   A = e^{iθ1(w1+w2)} G[t,s], t = (a−b) mod N_φ, s = (t−a+c) mod N_φ, w1 = ⌊(b+t)/N_φ⌋,
   w2 = ⌊(d−t)/N_φ⌋, G[t,s] = (1/2A) Σ_{m1,k} W(|m1b1 + (t+kN_φ)b2|) e^{2πi m1 s/N_φ}.
   Lattice sums are cut at |q| ≤ 12.5 (W ∝ e^{−q²/2}: truncation error < 1e−30 relative).
6. **Ewald Madelung constant** (point charge, lattice a1,a2): splitting 1/r = erfc(αr)/r + erf(αr)/r,
   using ∫d²r erfc(αr)/r = 2√π/α and the 2D transform of erf(αr)/r = (2π/q)erfc(q/2α):
   ξ = Σ_{L≠0} erfc(α|L|)/|L| − 2α/√π − 2√π/(αA) + (1/A)Σ_{q≠0}(2π/q)erfc(q/2α).
   **Thick layer:** ξ_F = ξ + 2π⟨|z−z'|⟩/A + Σ_{L≠0}[V_F(|L|) − 1/|L|], because
   2π(F(q)−1)/q → −2π⟨|z−z'|⟩ at q→0 (the dropped q=0 term of the thickness correction) and
   V_F(r) = ∫∫ρρ'/√(r²+(z−z')²) (image sum to |L| < 80 with a 1/r³ tail estimate). ξ_F − ξ is
   O(w/A); it vanishes in the thermodynamic limit. **H1 (Madelung convention):** the self-image
   energy uses the point-like in-plane charge, not the LL-smeared one; the difference is a
   finite-size correction O(1/A^{3/2}) per particle and does not affect the thermodynamic limit.
7. **Thickness form factors.** Fang–Howard ρ = (b³/2)z²e^{−bz}: F = (8+9t+3t²)/(8(1+t)³), t = q/b.
   Infinite square well of width w, ρ = (2/w)sin²(πz/w): autocorrelation
   P(u) = p(u/w)/w with p(s) = (1−s)(1+½cos2πs) + (3/4π)sin2πs (computed here; ∫p = 1 checked),
   so F(q) = 2∫₀¹ p(s)e^{−qws}ds. Both are checked against the defining double integral (dictionary
   'Thickness form factor') in the tests.
8. **Magnetic translations (Haldane 1985, not read locally).** J = Σ_i j_i mod N_φ is conserved.
   V_tot = Π_i V_i commutes with H and maps J → J+N. With g = gcd(N,N_φ), N_φ = g q_φ: the J values
   reached from J are all J' ≡ J (mod g), so each level is q_φ-fold degenerate (exact
   centre-of-mass degeneracy) and K2 := J mod g ∈ {0..g−1}. Within a J sector, T = V_tot^{q_φ} =
   t_tot(a1/g) is a symmetry with T^g = e^{iNθ1} (each particle wraps once, fermion sign
   (−1)^{N(N−1)} = 1), eigenvalue λ = e^{i(2πK1+Nθ1)/g}, K1 ∈ {0..g−1}. Also t_tot(a2/g) = U_tot^{q_φ}
   has eigenvalue e^{i(2πK2+Nθ2)/g}. So (K1,K2) label eigenvalues of translations by a1/g, a2/g
   (momentum k = K1 b1 + K2 b2 modulo g b1, g b2). On Fock states T shifts every orbital by q_φ,
   with phase e^{iθ1 w} and fermion sign (−1)^{w(N−w)} for w wrapped particles. Momentum basis:
   |r̃⟩ = L^{−1/2}Σ_{k<L} λ^{−k}T^k|r⟩ (r = minimal bit string of its orbit, L = orbit length,
   allowed iff λ^{−L}χ = 1 where T^L|r⟩ = χ|r⟩); matrix elements
   ⟨r̃'|H|r̃⟩ = Σ_{s} ⟨s|H|r⟩ ψ_s λ^{−m_s} √(L/L'), where T^{m_s}|s⟩ = ψ_s|r'⟩.
9. **Twists.** The clean spectrum (union over sectors) is independent of (θ1, θ2) (continuous
   magnetic translations map one twist to another); per-sector labels move. H is 2π-periodic in θ1;
   H(θ1, θ2+2π) = V_tot H(θ1, θ2) V_tot^{−1} in the fixed basis (relabelling j → j+1). Both are
   tested. With a one-body potential no translation is used (plain fixed-N basis).

## What was built
(in progress)

## How it was checked
(in progress)

## Results
(in progress)

## Unresolved / failed
(in progress)

## Proposed dictionary entries

## References fetched
