# cl-ed-torus — exact diagonalisation on the torus

Status: draft. Worker: Opus 5.5.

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
   ξ = lim_{r→0}[V_per(r) − V(r)]. This is the convention of Yoshioka, Halperin & Lee, PRL 50, 1219
   (1983) (refs/yoshioka-1983-ground-state, Eq. (2) and text below it, p. 1219–1220: a one-body
   constant "from the interaction between an electron and its image ... related to the Coulomb energy
   of the classical rectangular Wigner crystal"); the explicit Ewald formula below is derived here. Projected:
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
8. **Magnetic translations** (Haldane, PRL 55, 2095 (1985), refs/haldane-1985-many-particle-translations,
   p. 2095–2096: q-fold c.m. degeneracy common to all levels; 2D momentum k on a g×g mesh;
   spectrum independent of the twists for a translation-invariant H). J = Σ_i j_i mod N_φ is conserved.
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
   H(θ1, θ2+2π) = V_tot^† H(θ1, θ2) V_tot in the fixed basis (relabelling j → j+1). Both are
   tested. With a one-body potential no translation is used (plain fixed-N basis).

## What was built
- `src/cl-ed-torus/cl-ed-torus.jl` — module `ClEdTorus` (Julia):
  - geometry: `Torus(Nφ, a1, a2; θ)`, `rect_torus(Nφ; aspect, θ)` (aspect = L1/L2),
    `hex_torus`, `oblique_torus(Nφ; aspect, angle, θ)`; twists θ = (θ1, θ2) on every constructor;
  - interactions as functions W(|q|) (E_C ℓ_B²): `coulomb_W(n; F)` (LL n = 0, 1, …, any thickness
    form factor F), `pseudopotential_W(Dict(m => V_m))`; `fang_howard_F(b)`, `square_well_F(w)`;
    `plane_pseudopotential(m, n; F)`; `madelung_point(T)`, `madelung_thick(T, ρz, zmax)`;
  - `interaction(T, W; include_q0, madelung)` builds the G[t,s] table, `TorusProblem(I, N; onebody)`;
  - symmetry: `build_sector(T, N, K2, K1)` ((K1,K2) momentum basis; `K1 = -1`: only J = K2 fixed),
    `sector_hamiltonian` (sparse, threaded), `sector_eigs` (dense ≤ 600, else KrylovKit Lanczos),
    `spectrum_all_sectors`, `momentum_vector`;
  - no symmetry / disorder: `full_basis(Nφ, N; J)`, `full_hamiltonian(P, basis)` (includes a one-body
    matrix if `onebody` is given); `onebody_matrix(T, n, Dict((m1,m2) => U_q))`,
    `onebody_from_grid(T, n, Vgrid)` (potential on the grid r = (i/n1)a1 + (j/n2)a2),
    `density_matrix(T, m1, m2)` (e^{iq·R}), `translation_matrix_V(T)`.
  - **API for tr-brute (disorder + Chern numbers):** the Fock basis is θ-independent; H(θ) depends on
    θ only through phases. H is 2π-periodic in θ1; H(θ1, θ2+2π) = 𝒱† H(θ1, θ2) 𝒱 with 𝒱 = V_tot the
    many-body orbital shift j → j+1 (tested at the one-body level and for spectra), so a
    Fukui–Hatsugai–Suzuki link computation must insert 𝒱 on the θ2 = 2π boundary links.
- `src/cl-ed-torus/run_spectrum.jl` — production driver (single job or `--batch file`), writes
  `runs/cl-ed-torus/spectrum_<tag>.csv`; thickness `sample:<id>` reads `well_width_nm` and `n_cm2`
  from `data/samples/<id>/sheet.toml` (only these two numbers).
- `src/cl-ed-torus/analyse.jl` — ground-state manifold, neutral gap and its momentum, dispersion,
  → `runs/cl-ed-torus/summary.csv`, `runs/cl-ed-torus/dispersion_<tag>.csv`.
- `test/cl-ed-torus/runtests.jl` — the tests below.

## How it was checked

`JULIA_NUM_THREADS=2 julia --project=. test/cl-ed-torus/runtests.jl`: **379/379 pass**; wall time 51 s
(load ≈ 18) and 7.4 min (load ≈ 25, the time is then dominated by compilation; e.g. the trivial
algebra test takes 54 s), 2 threads, on the shared laptop. The suite is under 2 min only when the machine is not oversubscribed. `CLEDTORUS_TESTS=2,6` runs a subset. Exact analytic results first:

| # | Test | Compared with | Result / tolerance |
|---|---|---|---|
| 0 | one-particle algebra (rect aspect 0.6 with twists; hexagonal with twists) | e^{iqR}e^{iq'R} = e^{i(q+q')R}e^{−iq×q'/2}; unitarity; V^{N_φ} = e^{iθ1}, U^{N_φ} = e^{iθ2}, UV = VUe^{2πi/N_φ} | exact to 1e-12 |
| 1 | thickness form factors (Fang–Howard b = 1.3; square well w = 2.5; q = 0, 0.3, 1, 3) | definition F(q) = ∫∫ρρ'e^{−q\|z−z'\|} by independent quadrature | agree to ~3e-14 (tolerance 1e-8) |
| 2 | Madelung ξ | α-independence of Ewald (3 lattices); square lattice ξ√A = −3.9002649200 (also asserted in th-pseudopotentials tests); th-pseudopotentials `madelung` (rect aspect 0.7) | 1e-12 / 1e-9 / 1e-10 |
| 2 | thick-layer ξ_F − ξ for w = 1e-3, 1e-2 | 2π⟨\|z−z'\|⟩/A, ⟨\|z−z'\|⟩ = (1/3 − 5/4π²)w (analytic, from p(s)) | rtol 1e-3 |
| 3 | Laughlin exact zero modes: V_1 at 1/3 (N = 4, 5), V_1+V_3 at 1/5 (N = 4); rect aspect 0.8 with twists (0.3, 0.9) and hexagonal | exactly q zero modes (each counted with its q-fold c.m. degeneracy), next level > 0.05 | exact (|E| < 1e-10) |
| 3 | Yoshioka–Halperin–Lee 1983 p. 1220: N = 4, m = 12 Coulomb ground state threefold at J = 2, 6, 10 | our K2 = J mod 4 = 2, unique lowest sector | passes |
| 4 | (K1,K2) blocks × c.m. degeneracy vs plain Fock-basis spectrum: (N, N_φ) = (4,12) rect aspect 0.7 with twists, (4,10) hex, (3,9), (4,8) oblique angle 1.1 aspect 1.3 with twists; LL0 and LL1 | full spectrum | max deviation < 1e-11, dimensions add up |
| 4 | Haldane 1985 p. 2097: N = 6, ν = 1/3, square: largest k-sector dimension 176 | max over our 36 sectors | 176 exactly |
| 5 | aspect r vs 1/r; modular a2 → a2 + a1 (hex); rigid rotation of the lattice; twists (1.1, 2.3) vs (0,0); K vs −K sectors | exact invariances | < 1e-11 (all levels) |
| 6 | 2 particles, short-range W = V_1, V_3, V_5 = 1, 0.5, 0.25 | levels = V_m, all other relative states 0 | m = 5 deviation 1.9e-3 (N_φ = 24) → 1.2e-7 (N_φ = 40), Gaussian in L; others 0 to 1e-15 |
| 6 | 2 particles, Coulomb LL0 and LL1, N_φ = 24, 40 | level_m − ξ − V_m^{plane} = c⟨r²⟩_m, c = ¼Σ_{L≠0}\|L\|^{-3}, ⟨r²⟩ = 2(2m+1) + 2(2n+1) | e.g. n = 0, m = 1, N_φ = 40: 0.004606 vs 0.004488 (rtol 6 %); this checks the sign and size of ξ |
| 6 | V_1^{(0)} quadrature | Γ(3/2)/2 = √π/4 | 1e-13 |
| 7 | filled LL, N = N_φ = 8, 16, 32, n = 0, 1 | ground-truth EX007 −√(π/8), EX008 −(3/8)√(π/2) | error ∝ N_φ^{-3/2} (0.0065, 0.0023, 0.00078 for n = 0); Richardson value within 8e-6 (n=0) and 6e-5 (n=1) (tolerance 2e-4) |
| 8 | particle–hole symmetry: N = 4 and N = 8 at N_φ = 12 | E_e(N_φ−N) = E(N) + (2N − N_φ)·(1/2A)Σ_{q≠0}W (derived: :ρ̄ρ̄: = ρ̄ρ̄ − N̂) | 1e-9 |
| 9 | one-body API: constant potential, single cosine (Dict and grid routes), Hermiticity, 2π-periodicity in θ1, h(θ2+2π) = V†h(θ2)V and equal spectra, disorder changes the spectrum | exact relations | 1e-11 |
| 10 | N = 6, ν = 1/3 square: overlap of the Coulomb ground state with the V_1 zero mode (periodic Laughlin state) | Haldane 1985 p. 2097: "98.81 %" | **ours \|⟨C\|L⟩\|² = 0.98910 (\|⟨C\|L⟩\| = 0.99454): differs by 1.0e-3** — see Unresolved |
| 10 | E/N at N = 6 vs sphere extrapolation −0.4117 (ground-truth ED024, Fano–Ortolani–Colombo 1986) | | −0.41190, within 0.03 (a weak trend check) |
| 11 | independent torus code of node xv-ed-torus-b (Python, `runs/xv-ed-torus-b/coulomb.csv`), 90 rows with N_φ ≤ 15: 1/3, 2/5, 1/5, 2/3, aspects 0.8, 1, 1.4, LL0/LL1, point and square well w = 1, 2 | Madelung constant, ground-state E/N, neutral gap | all agree to 2e-6 (the thick ξ to ~1e-7 after the quadrature fix below) |

Production cross-check (not in the suite): the large-cell rows of `runs/xv-ed-torus-b/large_cells.csv`
agree with ours to all printed digits: 1/3 N=8 E/N −0.4113252298 / gap 0.0602656; 2/3 N=16
−0.5196062012 / 0.0602656; 1/5 N=6 −0.3288559664 / 0.0106703; 2/5 N=10 −0.4339500298 / 0.0354513.

Additional symmetry evidence used by the production runs: on every complete square-torus run
(28 runs, all fractions, LL0/LL1, point and thick) the spectrum has the D4 symmetry
K → (K2,K1), (−K1,K2) to 1e-12; the large runs (N ≥ 10 at 1/3, N = 14 at 1/2) therefore compute
only the wedge 0 ≤ K2 ≤ K1 ≤ ⌊g/2⌋ (`sectors=wedge`) and `analyse.jl` fills in the images.

Fixed during the work: the thick-layer Madelung integral first used a product Gauss rule across the
kink of |z−z'| (error ≤ 1e-5 in ξ, i.e. ≤ 5e-6 in E/N, none in gaps); it now integrates the smooth
autocorrelation P(u) (agreement with xv-ed-torus-b ~1e-7). The thick production runs were redone
with the fixed code (see Results).

## Results

All energies in E_C (dictionary), including the Madelung term Nξ/2; momenta in 1/ℓ_B; spin-polarised,
one Landau level, no LL mixing. Files: `runs/cl-ed-torus/spectrum_<tag>.csv` (lowest 4–6 levels in
every computed (K1,K2) sector; header with commit and parameters), `runs/cl-ed-torus/summary.csv`,
`runs/cl-ed-torus/dispersion_<tag>.csv`. Square torus (aspect 1) unless stated. "gap" is the
torus neutral gap Δ_n = E_{d+1} − E_d over all levels (dictionary), at the stated N; **no
thermodynamic extrapolation of gaps is claimed here** (that is cl-gaps' job).

### Zero thickness, LL0

| ν | N | N_φ | E/N | ground K | Δ_n | Δ_n at \|k\| (K) |
|---|---|---|---|---|---|---|
| 1/3 | 6 | 18 | −0.4118981 | (3,3) | 0.06301 | 1.77 (0,3) |
| 1/3 | 7 | 21 | −0.4113364 | (0,0) | 0.06235 | 1.55 (2,2) |
| 1/3 | 8 | 24 | −0.4113252 | (4,4) | 0.06027 | 1.45 (2,2)-type |
| 1/3 | 8 (hex) | 24 | −0.4114167 | (4,4) | 0.06203 | 1.46 |
| 1/3 | 9 | 27 | −0.4112876 | (0,0) | 0.05845 | 1.45 (0,3) |
| 2/5 | 6 | 15 | −0.4353144 | (0,0) | 0.04643 | 0.92 |
| 2/5 | 8 | 20 | −0.4342971 | (0,0) | 0.02300 | 1.59 |
| 2/5 | 10 | 25 | −0.4339500 | (0,0) | 0.03545 | 1.42 |
| 3/7 | 6 | 14 | −0.4437965 | (1,1) | 0.03425 | 0.67 |
| 3/7 | 9 | 21 | −0.4448603 | (0,0) | 0.04044 | 0.55 |
| 2/3 | 8, 10, 12, 14, 16 | 12…24 | −0.52268, −0.52090, −0.52023, −0.51975, −0.51961 | (0,0) | 0.04717, 0.06313, 0.06301, 0.06235, 0.06027 | — |
| 1/5 | 4, 5, 6, 7 | 20…35 | −0.33219, −0.32909, −0.32886, −0.32822 | — | 0.00796, 0.01013, 0.01067, 0.00906 | 1.1–1.3 |

- **Ground-state manifold.** For every Laughlin/Jain fraction above the lowest state is a single
  (K1,K2) state, i.e. exactly the q-fold (q = denominator) c.m.-degenerate manifold; the manifold
  "splitting" is therefore identically 0 at these sizes (no competing near-degenerate state).
- **2/3 ↔ 1/3:** the 2/3 gaps at N_φ equal the 1/3 gaps at the same N_φ to all digits (one-LL
  particle–hole symmetry; spin-polarised 2/3 only — see Unresolved).
- **Magnetoroton (1/3, N = 9):** lowest level per momentum, ΔE vs |k| (1/ℓ_B):
  0.48: 0.120, 0.68: 0.110, 0.96: 0.095, 1.08: 0.086, 1.36: 0.066, **1.45: 0.0585 (minimum)**, 1.52:
  0.061, 1.74: 0.070, 1.93: 0.085, 2.05: 0.081, 2.41: 0.081, 2.73: 0.077. Minimum at |k|ℓ_B ≈ 1.45,
  consistent with Haldane 1985 (Fig. 1, minimum at |k| ≈ 1.4 ℓ^{-1}, N = 6). Files `dispersion_*.csv`.
- **Energy per particle, 1/3:** the torus values are nearly N-independent (−0.41190, −0.41134,
  −0.41133, −0.41129 for N = 6–9; N ≥ 7 vary by 5e-5). For comparison (checks, not inputs):
  sphere extrapolations −0.4117 (ground-truth ED024, FOC 1986), −0.41010/−0.41059 (DMRG, DM029/DM037),
  cl-ed-sphere (draft) −0.41015 (linear)/−0.41038 (quadratic); CF Monte Carlo −0.409828(27) (CF175,
  variational). Our N = 9 value lies 0.0011–0.0012 below the DMRG and cl-ed-sphere extrapolations and
  0.0004 above FOC. Least-squares fits through N = 7–9 give −0.41119 (in 1/N^{3/2}) and −0.41113 (in 1/N); these are **not** a controlled
  thermodynamic estimate (torus energies at these N are not monotone and the form is assumed).
  Similarly 2/5 (N = 10) −0.43395 vs CF MC −0.432804(62), cl-ed-sphere −0.43288/−0.43339;
  3/7 (N = 9) −0.44486 vs CF MC −0.442281(62); 1/5 (N = 7) −0.32822 vs CF MC −0.327499(5);
  2/3 (N = 16) −0.51961 vs cl-ed-sphere −0.51818/−0.51858.

### Finite thickness (sample csathy-711, modelled)

Infinite square well (sin² profile, **H2**) of the sample's 49 nm width at n_e = 1.01e11 cm⁻²
(data/samples/csathy-711/sheet.toml, the only numbers read), at the field of the total filling:
w/ℓ_B = w√(2πn_e/ν_tot) = 6.761 (1/3), 6.172 (2/5), 5.963 (3/7), 4.781 (2/3), 8.728 (1/5), 2.469 (LL1 1/2 at
ν_tot = 5/2), 2.555 (LL1 1/3 at ν_tot = 7/3). The large w/ℓ_B ≈ 6–7 in the LLL makes this a strong
softening.

| ν (LL) | N | w/ℓ_B | E/N | Δ_n (zero-thickness value) | at \|k\| |
|---|---|---|---|---|---|
| 1/3 (0) | 6, 7, 8, 9 | 6.761 | −0.26187, −0.26139, −0.26132, −0.26126 | 0.03847, 0.03798, 0.03653, 0.03515 (0.06301, 0.06235, 0.06027, 0.05845) | 1.77, 1.55, 1.45, 1.45 |
| 2/5 (0) | 8, 10 | 6.172 | −0.27637, −0.27614 | 0.01330, 0.02316 (0.02300, 0.03545) | 1.59, 1.42 |
| 3/7 (0) | 9 | 5.963 | −0.28335 | 0.02650 (0.04044) | 0.55 |
| 2/3 (0) | 16 | 4.781 | −0.33077 | 0.04297 (0.06027) | 1.45 |
| 1/5 (0) | 7 | 8.728 | −0.20902 | 0.00625 (0.00906) | 1.20 |
| 1/3 (1) | 9 | 2.555 | −0.27251 | 0.01395 (0.01450) | 1.45 |
| 1/2 (1) | 12 | 2.469 | −0.28802 | 0.00532 (0.00500); triplet (0,6),(6,0),(6,6) split 3.4e-4 | — |

Thickness at w/ℓ_B ≈ 6–7 lowers the LLL neutral gaps by ~40 % at fixed N (1/3: 0.0585 → 0.0352 at
N = 9); the 1/3 roton minimum stays at |k| ≈ 1.45. In LL1 the w/ℓ_B ≈ 2.5 well changes the gaps
little; at ν = 1/2 it makes the three-fold manifold much more nearly degenerate (splitting 1.5e-3 →
3.4e-4 at N = 12) with the gap above it essentially unchanged.

### LL1 (n = 1), zero thickness

- **ν = 1/3 in LL1 (7/3 physics, spin-polarised):** E/N = −0.33467, −0.33257, −0.33369, −0.33405
  (N = 6–9). Neutral gaps 0.0022, 0.0044, 0.0104, 0.0145 — an order of magnitude below LL0 and
  strongly N-dependent; at N = 6 the lowest excitation is in the ground-state sector itself. No
  conclusion about the nature of this state is drawn here.
- **ν = 1/2 in LL1 (5/2 physics, spin-polarised, no LL mixing ⇒ exact particle–hole symmetry,
  so Pfaffian and anti-Pfaffian are degenerate on the torus and cannot be distinguished here):**
  N_φ = 2N, g = N, c.m. degeneracy 2. Expected for a Moore–Read-type state: 3 zone states
  (total 6 with c.m.) at K = (N/2,N/2), (0,N/2), (N/2,0).
  - N = 8: lowest three = (4,4), (0,4), (4,0); splitting 0.0069; next level 0.0140 above.
  - N = 12: lowest three = (6,6), (0,6), (6,0); splitting 0.0015; next level 0.0050 above.
  - N = 10: **not** this pattern: lowest are (0,5), (5,0) (exactly degenerate), then a 4-fold
    D4 multiplet at (0,1)-type 0.0097 above. (N = 10 on the square torus does not show the triplet.)
  - E/N = −0.37558 (8), −0.37068 (10), −0.36802 (12).
  - Every level in sector K = (0,0) at N = 8, 10, 12 is exactly doubly degenerate (observed, not
    analysed; presumably the PH × point-group structure at half filling).
  - Caveats: d = 3 is an assumption of the analysis script for this row; the triplet is checked
    by eye above, and the "gap" is a torus neutral gap at one aspect ratio (aspect 1) only;
    torus 5/2 results are known to depend on aspect ratio (not scanned here).

### Larger sizes (heavy queue) — status at hand-off

Queued through `bin/heavy` (job files in `runs/cl-ed-torus/jobs_heavy_*.txt`; outputs will appear as
`runs/cl-ed-torus/spectrum_<tag>[_partK].csv`, merged automatically by `analyse.jl`):
`cl-ed-torus-n10w` (1/3, N = 10, wedge, 21 sectors of ≈1.0e5 states), `cl-ed-torus-n11-{1,2,3}`
(1/3, N = 11, wedge, 21 sectors of ≈5.3e5 states, ≈2e8 non-zeros each), `cl-ed-torus-half14-{1,2}`
(LL1 1/2, N = 14, wedge, 36 sectors of ≈1.0e5 states). **None had started when this file was
written** (≈30 jobs ahead in the machine-wide queue; an earlier N = 10 submission was lost in a queue
migration and resubmitted). To finish: let them run, then `julia --project=. src/cl-ed-torus/analyse.jl`
and add the rows to the tables above. Until then the largest completed sizes are: 1/3 N = 9
(N_φ = 27), 2/5 N = 10, 3/7 N = 9, 2/3 N = 16, 1/5 N = 7, LL1 1/3 N = 9, LL1 1/2 N = 12.

## Unresolved / failed

- **Haldane's N = 6 overlap not reproduced to the quoted digits:** 0.98910 (squared) vs "98.81 %".
  Energies and gaps agree exactly with the independent code xv-ed-torus-b, and the V_1 zero mode is
  exact, so our Coulomb Hamiltonian is the standard periodic one; Haldane notes the torus prescription
  "is not a unique prescription" (p. 2096) and does not state his; the 1.0e-3 difference is not explained.
- **Largest sizes:** ν = 1/3 N = 9 complete (all sectors); N = 10, 11 and LL1 ν = 1/2 N = 14 are
  queued as heavy jobs and had not run at hand-off (section "Larger sizes"). N = 12 at 1/3 (2.9e6 states per
  sector, ~1.5e9 non-zeros) needs a matrix-free Lanczos with an O(1) state index (Lin tables); not
  built. LL1 ν = 1/2 beyond N = 14 likewise.
- **Thermodynamic E/N:** torus values at N ≤ 9 sit 0.001 below the sphere/DMRG extrapolations
  (above). Whether that is a torus finite-size offset or the spread of sphere extrapolations is not
  resolved here (cl-gaps should combine).
- **Published torus energies not compared numerically:** Yoshioka–Halperin–Lee 1983 give their
  N = 4–6 torus energies only in a figure (Fig. 1), and Haldane–Rezayi 1985
  (refs/haldane-1985-periodic-laughlin) contains no energies; from them we check only the exact
  statements (YHL ground-state J labels, Haldane's sector dimension 176, q-fold degeneracy, twist
  independence). The energy trends were instead compared with the sphere/DMRG/CF-MC ground truth
  and, exactly, with the independent torus code xv-ed-torus-b.
- **Spin:** everything is spin-polarised. 2/3 (and 2/5) in GaAs at these fields may be
  spin-unpolarised or partially polarised; the polarised 2/3 is just the PH conjugate of 1/3.
- **H2, thickness model:** the 49 nm well is modelled as an infinite square well with the sin²
  profile; the self-consistent (Hartree) profile of a wide well at this density is broader/flatter
  and may be bilayer-like; the size of this error on the gaps is unknown. No LL mixing anywhere.
- **Aspect ratio:** only aspect 1 (and one hexagonal run) was run; the parameter is supported.
- **Twisted boundaries / disorder:** API built and tested (exact relations), but no Chern number is
  computed here (tr-brute's job).

## Hypotheses

- **H1 (Madelung convention):** self-image energy of the point-like in-plane charge (Yoshioka et al.
  1983 convention); background with the electrons' transverse profile. Changes E/N by O(A^{-3/2})
  terms only; does not change gaps or spectra.
- **H2 (thickness):** infinite square well of the nominal width, sin² profile, lowest subband only.
- **H3 (single LL, spin-polarised, no LL mixing):** the projected Hamiltonian of the dictionary.
- **H4 (ν = 1/2 LL1 manifold d = 3):** used only by the summary script for the gap definition.

## Proposed dictionary entries

- **Torus Madelung constant ξ.** ξ = lim_{r→0}[V_per(r) − V(r)], V_per(r) = (1/A)Σ_{q≠0}V(q)e^{iq·r}
  (background with the electrons' transverse profile); a torus energy includes Nξ/2. Point layer:
  Ewald formula in this node; square lattice ξ = −3.9002649200/√A.
- **Torus momentum labels (K1, K2).** Eigenvalues e^{i(2πK_i + Nθ_i)/g} of the centre-of-mass-free
  translations t_tot(a_i/g), g = gcd(N, N_φ); k = K1 b1 + K2 b2 modulo g b_i; each level has an extra
  exact N_φ/g-fold c.m. degeneracy (Haldane 1985).
- **Torus neutral gap:** Δ_n = E_{d+1} − E_d over all (K1,K2) levels, d = number of zone states of the
  ground-state manifold (stated per fraction).

## References fetched

None by this node; used `refs/haldane-1985-many-particle-translations`, `refs/yoshioka-1983-ground-state`
(fetched by gt-library) and ground-truth rows EX007, EX008, ED024, CF175–CF186, DM029, DM037.

## Proposed dictionary entries

## References fetched
