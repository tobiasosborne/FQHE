# cl-ed-sphere-b — Independent second sphere exact diagonalisation

Status: draft (round-1 review FIX NEEDED addressed — see "Changes after round-1 review"
at the end; L labels of six rows had earlier been corrected after an L-labelling bug
found in the cross-implementation comparison — see Comparison. Energies were unaffected
by either labelling fix.)

## Statement

An independent implementation of exact diagonalisation (ED) for spin-polarised electrons in the
lowest Landau level (LLL) on the Haldane sphere, written from scratch in Python
(numpy/scipy/numba/sympy, `.venv/`) without reading `src/cl-ed-sphere/`,
`src/th-pseudopotentials/` or `archive/src/`. It delivers a canonical comparison table
(`runs/cl-ed-sphere-b/benchmark.csv`): for ν=1/3 N=4..10, ν=2/5 N=6,8,10, ν=2/3 N=6,8,10,
ν=1/5 N=4..7, ν=3/7 N=6,9, the ground-state total angular momentum L and energy (raw
interaction energy and energy per particle including the neutralising background), the lowest
5 distinct L-multiplet energies, the neutral gap, and for ν=1/3 the ground-state energies in
the quasihole/quasiparticle flux sectors 2Q = 3(N−1) ± 1. Flux from the dictionary shift table:
Nφ = 2Q = ν⁻¹N − S with S = m (Laughlin 1/m), S = p+2 (Jain p/(2p+1)), S = 2−p
(reverse-flux p/(2p−1), so S=0 for 2/3). All energies in units of E_C, lengths in ℓB,
sphere radius R = √Q ℓB, chord-distance Coulomb interaction (dictionary conventions).

Method (own derivation, independent of node cl-ed-sphere):

- Sphere pseudopotentials V_L (pair total angular momentum L, relative angular momentum
  m = 2Q − L) are computed as the expectation value of the chord Coulomb interaction
  1/(R√(2−2x)), x = Ω₁·Ω₂, R = √Q, in the two-particle multiplet |L, M⟩, exactly as
  implemented in `sphere_ed.pseudopotentials` (this paragraph was rewritten after round 1;
  the formula previously printed here was wrong — it gives 20/21 E_C at Q=L=m=1 where the
  code, and the correct value, give 0.7 E_C). The M-summed squared modulus
  Σ_M |Ψ_LM(Ω₁,Ω₂)|² is the projector onto the multiplet, hence rotationally invariant and
  a function of x alone, so particle 2 may be fixed at the north pole, where only its
  orbital m₂ = +Q is nonzero. With x = cos θ₁ and shell l = Q,

    S_L(x) = Σ_{m₁} |⟨l m₁, l Q | L, m₁+Q⟩|² |Y_{m₁}(θ₁)|²,
    |Y_m|² = (2Q+1)/(4π) · C(2Q, Q+m) ((1+x)/2)^{Q+m} ((1−x)/2)^{Q−m},
    V_L = (1/√Q) · [∫₋₁¹ S_L(x)/√(2−2x) dx] / [∫₋₁¹ S_L(x) dx].

  S_L(x) is (1−x)^m times a polynomial, so after extracting (1−x)^m the numerator is a
  polynomial times the Jacobi weight (1−x)^{m−1/2} and is evaluated *exactly* (to
  floating-point accuracy) by Gauss–Jacobi quadrature (`scipy.special.roots_jacobi`,
  n = 2Q+6 nodes); the denominator is analytic, Σ_{m₁}|⟨l m₁, l Q|L, m₁+Q⟩|²/(2π), from
  ∫|Y_m|²dx = 1/(2π) for every m. As an independent closed-form check (now in the test
  suite, absolute tolerance 10⁻¹²), the same numbers follow from Fano–Ortolani–Colombo
  1986, Eq. (25) of `refs/fano-1986-configuration/paper.pdf` — equivalently
  `th-pseudopotentials` Eq. (pp-foc) — with K = 2Q,
  V_L = (2/R) C(2K−2L, K−L) C(2K+2L+2, K+L+1) / C(2K+2, K+1)²; at Q=1, L=1 this is
  2·C(2,1)C(8,4)/C(6,3)² = 0.7 E_C, matching the code. The conventions agree with
  `th-pseudopotentials`: a rotational scalar pair operator diagonal in L with
  eigenvalue V_L, m = 2l−L.
- Two-body matrix elements in the orbital (Slater-determinant) basis are built from the V_L by
  Clebsch–Gordan decomposition of each orbital pair, with CG coefficients from sympy
  (exact rational arithmetic internally).
- The many-body Hamiltonian is assembled as a sparse matrix in a fixed-Lz determinant sector
  (Lz = 0, or Lz = 1/2 when Lz = 0 does not exist) using numba-compiled pair-hopping
  generation, and diagonalised with scipy/ARPACK Lanczos (`eigsh`).
- Total angular momentum of each eigenstate is obtained from the explicit L̂² operator,
  **diagonalised inside each degenerate energy eigenspace** (round-1 fix). An
  H-eigenvector at a degenerate energy can mix several L, so its expectation value
  ⟨L̂²⟩ = M² + (‖L̂₊ψ‖² + ‖L̂₋ψ‖²)/2 alone is not a label. `resolve_degenerate_L` forms the
  projected matrix P_ij = M²δ_ij + (⟨L̂₊ψ_i|L̂₊ψ_j⟩ + ⟨L̂₋ψ_i|L̂₋ψ_j⟩)/2 (L̂± applied
  explicitly determinant by determinant) within each energy group (deg_tol = 10⁻⁷ E_C),
  rotates the group to joint H/L̂² eigenvectors, and verifies every rotated state against
  the explicit operator, ‖L̂²ψ − L(L+1)ψ‖ ≤ 10⁻⁵ with L an allowed (half-)integer for the
  sector; a failure raises an error instead of emitting a mixed-L label. If a degenerate
  group straddles the requested number of eigenpairs, `spectrum` fetches more so the
  group is complete. An explicit Lz request with the wrong parity or outside the
  reachable range likewise raises `ValueError` (it previously floored silently to a
  neighbouring sector); sectors are limited to 64 orbitals (2Q ≤ 63, uint64 masks), and
  requesting the full spectrum of a sparse sector (dim > 400, k ≥ dim) raises instead of
  sending an invalid k to `eigsh`.
- Background/self-energy: a uniform neutralising background of total charge +Ne on the sphere
  is equivalent (Gauss) to a charge +Ne at the centre. Electron–background energy
  −N²/R plus background self-energy +N²/(2R) (R in ℓB, energies in E_C) give the total shift
  E_bg = −N²/(2R) = −N²/(2√Q). Energy per particle including background:
  ε = (E_int − N²/(2√Q))/N. This is the convention of Fano–Ortolani–Colombo 1986
  (Sec. II, text following Eq. (22) of `refs/fano-1986-configuration/paper.pdf`), whose
  Table I/V values of ε are reproduced as a check (see below). Raw interaction energies E_int
  are also tabulated so the comparison does not depend on this convention.

## What was built

- `src/cl-ed-sphere-b/sphere_ed.py` — pseudopotentials, CG pair matrix elements, basis,
  sparse Hamiltonian, L̂² labelling (diagonalised within degenerate eigenspaces),
  spectrum driver.
- `src/cl-ed-sphere-b/benchmark.py` — produces `runs/cl-ed-sphere-b/benchmark.csv`
  (33 rows: 19 main-flux + 14 quasihole/quasiparticle; columns include `n_def` and
  `in_sector_gap`, with `neutral_gap` filled only on parent rows) and
  `runs/cl-ed-sphere-b/pseudopotentials.csv` (fermionic V_L for every 2Q used). Both
  headers record the git commit *and* a sha256 content hash of the two producing source
  files (the previous headers cited only a commit that predated the sources).
- `test/cl-ed-sphere-b/test_sphere_ed.py` — pytest suite (see checks below).
- Comparison scripts, tracked with the validation code since round 1 (they were
  previously only in ignored `scratch/`, so the comparisons could not be regenerated
  from a fresh checkout):
  `src/cl-ed-sphere-b/compare_main.jl` → `runs/cl-ed-sphere-b/comparison_main.csv`;
  `src/cl-ed-sphere-b/compare_groundtruth.py` →
  `runs/cl-ed-sphere-b/comparison_groundtruth.csv`. (The scratch originals are
  superseded by these copies.)

## How it was checked

All checks are in `test/cl-ed-sphere-b/test_sphere_ed.py` (13 tests after round 1, all
pass in ~15 s under
`bin/light -- .venv/bin/python -m pytest -p no:cacheprovider test/cl-ed-sphere-b`,
re-run after the round-1 fixes: `13 passed`) plus the benchmark-vs-literature comparison
below. Automated tests and one-off spot runs are distinguished as such; nothing below
labelled a test is only a spot run.

1. **Pseudopotentials against the independent closed form, and the planar limit.**
   Every fermionic V_L at 2Q = 2, 5, 9, 12 agrees with Fano et al. Eq. (25) (=
   `th-pseudopotentials` Eq. (pp-foc), quoted in Statement) to absolute tolerance 10⁻¹²
   (no relative component), including the review counterexample 2Q=2, L=1: 0.7 E_C.
   Sphere V_m at 2Q = 30, 60, 120 for m = 1, 3, 5:
   (0.460631, 0.292795, 0.234639), (0.451878, 0.284802, 0.226203),
   (0.447497, 0.280857, 0.222109), converging monotonically in 1/Q to the exact planar
   LLL values Γ(m+½)/(2Γ(m+1)) = (0.443113, 0.276946, 0.218095); the test asserts the
   monotone decrease of the absolute error over the sequence (not only the 2Q=120 value).
2. **N = 2 spectrum equals the pseudopotentials, energy paired with L.** For 2Q = 5 and 9
   every two-particle eigenstate's own (E, L) pair satisfies |E − V_L^Eq.(25)| < 10⁻⁹
   (absolute), and the set of L seen is exactly the fermionic one. (The earlier version
   compared the set of energies and the set of L separately, against the code's own V_L.)
3. **Hermiticity and rotational invariance.** For N=4, 2Q=9: ‖H − Hᵀ‖∞ < 1e-12, and the
   joint H/L̂² labels of the full sector (via `resolve_degenerate_L`, not raw ⟨L̂²⟩ of
   arbitrary eigenvectors) are integers with ‖L̂²ψ − L(L+1)ψ‖ < 10⁻¹⁰ for every state,
   i.e. [H, L̂²] = 0 as built.
   The fast numba Hamiltonian was also compared element-by-element against a brute-force
   second-quantised construction (explicit c†c†cc on bitmasks, scratch script
   `scratch/cl-ed-sphere-b/debug1.py`): max difference 9e-16 for (N,2Q) = (3,6) and (4,7).
   (This comparison caught a real sign error in an earlier Slater–Condon sign formula and a
   wrong first attempt at the pseudopotential integral; both were fixed before any
   production numbers were taken.)
4. **Laughlin state as exact zero mode of V₁.** With only the relative-m=1 pseudopotential
   switched on, at 2Q = 3(N−1) for N = 4, 5, 6 (all three automated; N=6 was previously
   only a spot run): ground energy |E₀| < 3e-15, L₀ = 0, exactly
   one zero mode in the sector, next state at 0.681, 0.609, 0.586 respectively (in units of
   the switched-on V₁). At one flux less there is no zero mode (E₀ > 0.001), as required.
4b. **Exact V₁ quasihole zero-mode multiplets (round-1 regression).** In the quasihole
   sectors of the same V₁-only Hamiltonian the zero-mode count and L content in the
   minimal-|Lz| sector are known exactly: one flux quantum above the parent
   (n_def = +1) gives one Laughlin quasihole, a single L = N/2 multiplet; two flux
   quanta above (n_def = +2) give two identical quasiholes,
   whose symmetric product of two l_h = N/2 multiplets contains L = N, N−2, … down to
   0 or 1, each once. Automated cases: (N,2Q) = (4,10): L = {2}; (5,13): {5/2};
   (4,11): {0, 2, 4} (the review's reproducer — the old code returned raw labels
   1.495585, 3.693696, 1.776083, rounded to the impossible 1.5, 3.5, 2 in the Lz=0
   sector); (5,14): {1, 3, 5}. In each case the test asserts the exact count, the exact
   sorted L list, |E| < 10⁻¹⁰, L̂² residuals < 10⁻¹⁰, sector-allowed fractionality for
   every returned state, and an O(V₁) gap to the next state. A companion test asserts
   that requesting k=2 of the threefold (4,11) zero-mode space returns the completed
   group of 3, and that `resolve_degenerate_L` on a deliberately truncated pair raises
   `RuntimeError` rather than labelling it. Further companion tests assert that an
   incompatible explicit sector (e.g. twoM=0 at (5,13)), a 65-orbital sector, and a
   full-spectrum request on a dim>400 sector all raise `ValueError`.
5. **Particle–hole symmetry.** At 2Q = 9 (10 orbitals), N=3 vs N=7: the full spectra in the
   |Lz| = 1/2 sectors (dimension 10 each) differ by a single constant,
   Eᵢ(7) − Eᵢ(3) = 6.7526510970 for every i (spread < 4e-15); hence all excitation gaps
   agree exactly, as particle–hole symmetry requires.
6. **Fano–Ortolani–Colombo 1986** (PRB 34, 2670; local copy
   `refs/fano-1986-configuration/paper.pdf`; full per-quantity conventions and residuals
   in "Comparison with ground truth" below). Their Table I (ν=1/3) ground-state energies
   per particle including background (uniform +Ne background, total shift −N²/(2R),
   R = √Q₀ of the parent sector — their S is our Q; interaction-only LLL energies, in
   the parent sector's E_C unit) agree with this code to within 9.7×10⁻⁷ absolute at
   every N computed. That is the precision actually achieved — agreement to the *last
   printed decimal* does not hold in every case: e.g. N=10 ours −0.4328409711 vs Table I
   −0.432840 (ours rounds to −0.432841 at 6 decimals), while N=4: −0.47502444 vs
   −0.475024 and N=9: −0.43559128 vs −0.435591 do round to the printed values. Table V
   (ν=1/5) likewise (the test asserts N=4,5,6 of Table I and N=4 of Table V with
   tolerance 2×10⁻⁶, i.e. at the printed rounding level, and no stronger claim is made).
   Their Table IV/VIII exciton (neutral) gaps — total-energy differences at fixed
   (N, 2Q₀) above the L=0 ground state, in which the background terms cancel — are
   printed to 5 decimals and agree to within 6.8×10⁻⁶; e.g. ν=1/3, N=5 ours
   0.0931167695 vs 0.09311, and ν=1/5, N=4 ours 0.0190459173 vs 0.019044, so again not
   to the last printed decimal in every case. The residual scale is consistent with
   gaps formed from per-particle energies themselves only printed/known to 6 decimals
   (a total-energy difference amplifies that rounding by N). For the parent (main-flux)
   rows the sector dimensions also coincide with their "dimension of the CI matrix"
   (e.g. 246448 at N=10, ν=1/3), confirming the same flux (shift) convention and the
   same minimal-|Lz| block; for the charged rows Fano's dimensions are *smaller* (they
   select L = N/2 in |Lz| = N/2 blocks) — see the ground-truth comparison section.

## Results

Complete table: `runs/cl-ed-sphere-b/benchmark.csv` (energies in E_C; ε includes the
background shift −N²/(2√Q); the lowest 5 distinct multiplets with L and in-sector counts
are in the CSV). Main-flux ground states (all L₀=0):

| ν | N | 2Q | dim | E₀,int | ε (incl. bg) | neutral gap |
|---|---|---|---|---|---|---|
| 1/3 | 4 | 9 | 18 | 1.8711384121 | −0.47502444 | 0.09353321 |
| 1/3 | 5 | 12 | 73 | 2.8055532158 | −0.45951008 | 0.09311677 |
| 1/3 | 6 | 15 | 338 | 3.8716349140 | −0.45017263 | 0.08203499 |
| 1/3 | 7 | 18 | 1656 | 5.0605227078 | −0.44373485 | 0.08082519 |
| 1/3 | 8 | 21 | 8512 | 6.3626493190 | −0.43909563 | 0.08159550 |
| 1/3 | 9 | 24 | 45207 | 7.7710213921 | −0.43559128 | 0.07630091 |
| 1/3 | 10 | 27 | 246448 | 9.2798666381 | −0.43284097 | 0.07471457 |
| 2/5 | 6 | 11 | 58 | 4.6728244415 | −0.50040022 | 0.07505105 |
| 2/5 | 8 | 16 | 910 | 7.4717596811 | −0.48024360 | 0.06808831 |
| 2/5 | 10 | 21 | 16660 | 10.7358380419 | −0.46944970 | 0.05955084 |
| 2/3 | 6 | 9 | 18 | 5.2474639606 | −0.53963624 | 0.09353321 |
| 2/3 | 8 | 12 | 73 | 8.7907579692 | −0.53414842 | 0.09311677 |
| 2/3 | 10 | 15 | 338 | 12.9472470902 | −0.53101715 | 0.08203499 |
| 1/5 | 4 | 15 | 86 | 1.4108742010 | −0.37757819 | 0.01904592 |
| 1/5 | 5 | 20 | 649 | 2.1271784565 | −0.36513372 | 0.02062640 |
| 1/5 | 6 | 25 | 5444 | 2.9388705148 | −0.35871639 | 0.01389661 |
| 1/5 | 7 | 30 | 48417 | 3.8514185366 | −0.35349347 | 0.01624458 |
| 3/7 | 6 | 9 | 18 | 5.2474639606 | −0.53963624 | 0.09353321 |
| 3/7 | 9 | 16 | 910 | 9.8262537811 | −0.49918428 | 0.06808831 |

The 2/3 gap sequence equals the 1/3 one at (N=6,8,10) ↔ (N=4,5,6) and the 3/7 (N=6, 2Q=9)
row equals the 2/3 (N=6, 2Q=9) row, as particle–hole symmetry / identical (N, 2Q) require.

ν=1/3 quasihole/quasiparticle sectors (N=4..10; raw interaction-only E₀,int in each
sector's own E_C unit, ground-multiplet L₀ = N/2, and n_def = ±1 in the CSV; the CSV's
`neutral_gap` column is empty on these charged rows — their first excitation is
reported as `in_sector_gap`, an in-sector excitation of a charged system, not a neutral
gap). Fano's constant-R proper energies
ε̃± = √(Q′/Q₀) E_int(2Q₀±1) − E_int(2Q₀) + 1/(2m²√Q₀), m=3, reconstructed from the raw
sector energies, are in the **parent sector's magnetic-length unit**: R = √Q₀ ℓB is held
fixed, √(Q′/Q₀) converts the charged sector's interaction energy to that unit, and the
+1/(2m²√Q₀) term is the change of background energy when the uniform background charge
is adjusted from +Ne (parent) to (N∓1/3)e (charged sector, total shift
−(N²−1/m²)/(2R) instead of −N²/(2R)), i.e. the single-defect compensating-charge
contribution is removed once per defect. The last column is the finite-N sum
Δ̃(N) = ε̃₋+ε̃₊ in that parent unit — a finite-size charge-gap *estimator*, not the
dictionary bulk Δ_c, which is its thermodynamic limit (`th-gaps`, dictionary Gaps
section) and is not computed here:

| N | ε̃₋ (quasihole) | ε̃₊ (quasiparticle) | Δ̃(N) = ε̃₋+ε̃₊ (finite-N estimator) |
|---|---|---|---|
| 4 | 0.03782080 | 0.10469252 | 0.14251333 |
| 5 | 0.03548913 | 0.09895882 | 0.13444795 |
| 6 | 0.03362310 | 0.09363522 | 0.12725831 |
| 7 | 0.03257377 | 0.09101351 | 0.12358727 |
| 8 | 0.03171463 | 0.08877500 | 0.12048963 |
| 9 | 0.03102575 | 0.08700021 | 0.11802596 |
| 10 | 0.03050095 | 0.08567539 | 0.11617634 |

(N=10 has no Fano counterpart in this table — Fano's charged-sector Tables II/III stop
at N=9; at N=10 they computed only the ground-state ε of Table I.) No extrapolation to
N→∞ is made by this node; finite-size values only, and Δ̃(N) above is not Δ_c. Quoted
digits are the Lanczos/dense eigenvalues as printed (10 decimals in the CSV); against
Fano's tables they are supported at the level of the residuals actually observed
(≤ 9.7×10⁻⁷ for ε, ≤ 6.8×10⁻⁶ for the exciton gaps — see below), not uniformly to the
last printed decimal.

## Comparison with cl-ed-sphere

Read only after this node's benchmark was complete. `runs/cl-ed-sphere/` was empty and
`nodes/cl-ed-sphere.md` still draft/skeleton at comparison time, so the comparison was
made by *running* the main (Julia) code `src/cl-ed-sphere/` on a subset of the
benchmark rows, via `src/cl-ed-sphere-b/compare_main.jl` under `bin/light` (tracked
since round 1; originally a scratch script, and its `gap_main` column is the dictionary
neutral gap only on parent rows). The original run covered 28 rows (main-flux except
ν=1/3 N=10; charged N=4..8); since round 1 the script also covers the two N=9 charged
rows — (9, 2Q=23) at dim 30441 was inside the original subset's stated dim ≤ 48417 cap
and had been omitted only because the charged loop stopped at N=8 — for 30 of the 33
rows. The three omitted rows are exactly the ν=1/3 N=10 rows (dims 165821, 246448,
360002, i.e. 165821–360002). Side-by-side numbers:
`runs/cl-ed-sphere-b/comparison_main.csv`.

- **Conventions differ in one place.** The main code's `sector_spectrum` energies include
  the same background −N²c₀/2 with c₀=1/√Q, i.e. −N²/(2√Q) (its
  `pseudopotentials.jl:161`/`solve.jl:12`), so E_int^main = E_main + N²/(2√Q) and
  E_main/N is directly our ε. But its headline `ground_state(...).eps`
  (`gaps.jl:17,37`) additionally multiplies by the Morf density-rescale factor
  √(ν·2Q/N) — a thermodynamic-limit convention, *not* the Fano/dictionary per-particle
  energy. E.g. ν=1/3, N=6: rescaled −0.41094951 vs unscaled −0.45017263. Comparing
  `ground_state().eps` directly with Fano Table I or with this node's ε would be a
  convention error; with the rescale removed there is no discrepancy (below).
- **Shifts agree everywhere.** The main code's `flux(state_for(ν), N)` gives the same 2Q
  as this node's dictionary table for all 19 main-flux rows (S = 3, 4, 0, 5, 5 for
  ν = 1/3, 2/5, 2/3, 1/5, 3/7), and the sector dimensions match row by row.
- **Energies agree to all printed digits, with one last-digit exception.** Over the
  compared rows (28 in the original run, 30 since round 1): max |ΔE₀,int|,
  |Δε|, |Δ(gap)| and |ΔE| over all 5 multiplets are all 0 at the 10-decimal
  printing of both CSVs (< 5×10⁻¹¹ each), except a single multiplet entry
  (ν=1/3, N=9, E_mult_4: 7.8626428110 here vs 7.8626428109 in the Julia run and in this
  node's round-1 CSV — a one-unit flip in the last printed digit between Lanczos
  reruns, |Δ| = 10⁻¹⁰). Fermionic pseudopotentials agree to
  max |ΔV_L| = 5×10⁻¹³ (this node: north-pole-fixed M-summed Gauss–Jacobi integral;
  main: Wooten–Macek 6j sum) — consistent with the 12-decimal printing of
  `pseudopotentials.csv`.
- **One genuine disagreement, in this node's L labels only (pre-round-1 history).** In the odd-N
  quasihole/quasiparticle sectors (2Q odd, shell l=Q half-integer, sector 2Lz=1) the
  total L is half-integer; the main code gives e.g. L₀=5/2 (N=5) and 7/2 (N=7), where
  this node's first benchmark printed integers (2 or 3; 4). The raw ⟨L̂²⟩ values in this
  node were correct — the bug was rounding L to an integer in
  `multiplets()`/`benchmark.py`. Fixed at the time (`round_L`: nearest integer or
  half-integer), a regression test added
  (`test_half_integer_L_in_odd_N_quasihole_sector`), and the six affected sectors
  recomputed with this node's own code, verifying every energy and degeneracy against
  the original CSV (<10⁻⁸) before replacing only the L labels. No
  number was adjusted to match the main code: the corrected labels (L₀ = 5/2, 7/2, 9/2
  for N=5,7,9, both sectors) come from this node's own L̂², and agree with the
  main code on all compared rows. All other L labels already agreed. (Round 1 then
  found the deeper degenerate-eigenspace labelling flaw described in Statement and
  check 4b; the benchmark has since been fully regenerated with the joint-eigenvector
  labelling, superseding that relabelling step.)

## Comparison with ground truth

`ground-truth/ed-energies.csv` contains only Fano–Ortolani–Colombo 1986 for these
quantities (no other source). Full table (40 comparisons):
`runs/cl-ed-sphere-b/comparison_groundtruth.csv`, produced by the tracked
`src/cl-ed-sphere-b/compare_groundtruth.py` (ground truth is read only there, never by
the ED code). Conventions, stated per quantity (they are not all the same, which the
previous version of this section left implicit):

- **ε exact** — Fano Tables I (ν=1/3), V (ν=1/5) and the ν=2/5 exact row. Sectors:
  parent flux 2Q₀ at the dictionary shift, L=0 ground state, in the minimal-|Lz| block
  whose dimension is Fano's tabulated CI dimension. Energy convention: per-particle
  energy including the uniform +Ne background (electron–background −N²/R plus
  background self-energy +N²/(2R), total −N²/(2R) with R = √Q₀; Fano text following
  Eq. (22), their S = our Q), interaction-only LLL energies in the parent sector's E_C
  unit — exactly the benchmark's `eps_incl_bg` on main rows.
- **Neutral (exciton) gap Δ_exc** — Fano Tables IV (ν=1/3) and VIII (ν=1/5). Sectors:
  fixed parent (N, 2Q₀); the gap is a *total*-energy difference above the L=0 ground
  state, so the −N²/(2R) background terms cancel and only the interaction-only LLL
  energies enter. This is the benchmark's `neutral_gap` on main rows (with the
  excitation's L, which matches Fano's listed L in all 10 rows).
- **ε̃₋ / ε̃₊ proper energies** — Fano Tables II (quasihole, 2Q₀+1, n_def = +1) and III
  (quasiparticle, 2Q₀−1, n_def = −1), ν=1/3, N=4..9 (Fano have no charged-sector
  benchmark at N=10). Sector selection differs by construction: Fano's Lanczos starting
  vectors (their Eqs. (47)–(48), Sec. IV) select the **L = N/2 multiplet in
  |Lz| = N/2 blocks** — e.g. at N=5 their hole/particle CI dimensions are 98/46. This
  code instead diagonalises the full minimal-|Lz| block (102/49 at N=5) and finds the
  ground multiplet to be the same L₀ = N/2, so the ground-state energies compared are
  those of the same multiplet. Energy convention: the constant-R proper energy in the
  **parent** magnetic-length unit (see Results): interaction-only LLL sector energies,
  charged-sector energy converted by √(Q′/Q₀), background charge adjusted to
  (N∓1/3)e in the charged sector (+1/(18√Q₀) per defect in the parent unit). The
  opposite LLL cyclotron shifts at fixed R cancel in the ε̃₋+ε̃₊ sum and are not part
  of either side's interaction-only numbers.
- **Δ̃(N) = ε̃₋+ε̃₊** — Fano Table IV Δ column. A finite-N charge-gap *estimator* in the
  parent unit, named `Delta_tilde_finiteN` in the CSV. It is **not** the dictionary
  bulk Δ_c (zero-temperature bulk quasiparticle+quasihole creation energy at infinite
  separation, the N→∞ limit with the defect electrostatics removed as prescribed in
  `th-gaps`); no thermodynamic extrapolation is made or claimed here.

Summary of residuals (max |ours − GT|), against the decimals Fano actually print —
this is the precision achieved, and it is *not* agreement to the last printed decimal
in every case:

| quantity | Fano table | printed decimals | n | max |diff| |
|---|---|---|---|---|
| ε exact (1/3 N=4..10, 1/5 N=4..7, 2/5 N=6) | I, V, IX | 6 | 12 | 9.7×10⁻⁷ |
| neutral (exciton) gap Δ_exc (1/3 N=4..9, 1/5 N=4..7) | IV, VIII | 5 | 10 | 6.8×10⁻⁶ |
| ε̃₋ quasihole proper energy (1/3, N=4..9) | II | 6 | 6 | 3.7×10⁻⁷ |
| ε̃₊ quasiparticle proper energy (1/3, N=4..9) | III | 6 | 6 | 5.2×10⁻⁷ |
| Δ̃(N) = ε̃₊+ε̃₋ finite-N estimator (1/3, N=4..9) | IV | 6 | 6 | 1.0×10⁻⁶ |

Cases where the last printed decimal is *not* reproduced, reported plainly: ε at
ν=1/3, N=10: ours −0.4328409711 vs printed −0.432840; Δ_exc at ν=1/3, N=5: ours
0.0931167695 vs printed 0.09311; Δ_exc at ν=1/5, N=4: ours 0.0190459173 vs printed
0.019044. The Δ_exc residual scale (≤6.8×10⁻⁶ on 5-decimal numbers) is consistent with
the gaps being total-energy differences formed from per-particle energies at 6-decimal
rounding (amplified by N). One residual is internal to Fano's own printed tables: at
N=9, Table IV prints Δ̃ = 0.118027, while its Tables II and III entries sum to
0.031026 + 0.087000 = 0.118026; ours is 0.11802596, which rounds to the summed value.
With those cases stated, no disagreement beyond the printed rounding level was found,
and no number here was changed to match GT. Not compared (not computed by this node):
Laughlin trial-state energies and overlaps, all N→∞ extrapolations (including any
Δ_c), the ν=1/5 ε̃±/Δ̃ (this node computed ±1-flux sectors only at ν=1/3, as briefed),
and 2/5 N=4 / 2/9 (outside the brief).

## Unresolved / failed

- Nothing in the brief is missing: all 33 benchmark rows, tests, and both comparisons
  are complete.
- The three ν=1/3 N=10 rows (main dim 246448; quasihole 360002; quasiparticle 165821 —
  i.e. dims 165821–360002) were *not* cross-checked against the main Julia code by this
  node's comparison script; the other 30 rows were (the round-1 version of this text
  misstated the omitted set and its dimension range: the original 5 omitted rows spanned
  dims 30441–360002, and (9, 2Q=23) at dim 30441 was in fact inside the stated
  dim ≤ 48417 cap; both N=9 charged rows are included since round 1). The N=10 rows are
  checked against Fano where Fano have a number (the Table I ε at N=10; Fano offer no
  charged-sector benchmark at N=10) and internally (particle–hole/zero-mode tests and
  the L̂² residual checks at smaller N, plus the same residual check inside every
  benchmark row's own spectrum call).
- No thermodynamic-limit extrapolation, no overlaps with trial wavefunctions, and no
  ±1-flux sectors at ν≠1/3: outside the brief, not attempted.

## Changes after round-1 review

Review: `reviews/cl-ed-sphere-b.md` (GPT-6.2 Sol, FIX NEEDED). Item by item:

**Major 1 — L labels in degenerate spectra.** `spectrum` no longer labels states by the
raw ⟨L̂²⟩ expectation. New `resolve_degenerate_L` diagonalises L̂² (projected via the
explicit L̂± lifts) inside each degenerate energy group, rotates to joint H/L̂²
eigenvectors, and checks ‖L̂²ψ − L(L+1)ψ‖ ≤ 10⁻⁵ and sector-allowed fractionality for
every state, raising `RuntimeError` on failure; degenerate groups straddling the
eigensolver cutoff are completed by fetching more eigenpairs (dense and sparse paths).
The review reproducer — three V₁ zero modes at (4,11) formerly labelled 1.5, 3.5, 2 —
now returns L = 0, 2, 4 with residuals < 10⁻¹³. Explicit incompatible `twoM` requests
(wrong parity or unreachable, e.g. twoM=0 at (5,13), which previously returned the
2Lz=−1 determinants labelled as 0) now raise `ValueError`. New automated tests: exact
V₁ zero-mode counts and L multiplets at (4,10), (5,13), (4,11), (5,14); cutoff
completion/truncation rejection; incompatible-sector, 64-orbital-mask and
sparse-full-spectrum guards. The full benchmark was regenerated with the new labelling
(see below); no Coulomb benchmark L label changed and no energy changed beyond a
single last-printed-digit flip (ν=1/3, N=9, E_mult_4, |Δ| = 10⁻¹⁰ between Lanczos
reruns; verified row by row against the round-1 CSV), i.e. the flaw did not affect any
tabulated Coulomb row, only degenerate model spectra such as the V₁ zero modes.

**Major 2 — Pseudopotential formula.** The Statement now documents the integral the
code actually evaluates (M-summed pair projector, second particle fixed at the north
pole, S_L(x) sum over |CG|²|Y_{m₁}|², Gauss–Jacobi numerator with weight
(1−x)^{m−1/2}, analytic denominator Σ|CG|²/(2π)), and quotes the equivalent closed
form, Fano et al. Eq. (25) = `th-pseudopotentials` Eq. (pp-foc). The previously printed
squared-Jacobi-polynomial formula (which gives 20/21 E_C at Q=L=m=1 instead of the
code's correct 0.7 E_C) is removed and its error stated. A test now checks every
fermionic V_L at 2Q = 2, 5, 9, 12 against Eq. (25) at absolute tolerance 10⁻¹². No
pseudopotential value changed.

**Major 3 — Fano comparison precision and conventions.** The claims of agreement "to
printed precision / all printed digits" against Fano are replaced by the residuals
actually achieved, per quantity, with the table and printed decimals named (worst
cases listed explicitly: ε at N=10, Δ_exc at (1/3, N=5) and (1/5, N=4)); the Fano-internal
Table IV vs Tables II+III inconsistency at N=9 (0.118027 vs 0.118026) is stated as a
property of the printed tables. Per comparison, the sectors and energy conventions are
now stated: parent minimal-|Lz| block and −N²/(2R) background for ε; background-cancelling
total-energy differences for Δ_exc; for ε̃±, Fano's Eq. (47)–(48) selection of L = N/2 in
|Lz| = N/2 blocks (e.g. 98/46 at N=5) vs this code's full minimal-|Lz| block (102/49)
finding the same L₀ = N/2 multiplet, interaction-only LLL energies, adjusted charged
background (N∓1/3)e, and the parent magnetic-length unit of the constant-R estimator.
In `benchmark.csv`, charged rows no longer carry a `neutral_gap` value (new
`in_sector_gap` column on all rows; `neutral_gap` only on parent rows), an `n_def`
column was added, and the finite-N sum is named a charge-gap estimator Δ̃(N), with the
dictionary bulk Δ_c reserved for its thermodynamic limit (`th-gaps`).

**Minors.** (a) Tests: the N=6 V₁ case is automated (was a spot run); the N=2 test
pairs each energy with its own L against the independent Eq. (25) target at absolute
tolerance; the planar-limit test asserts monotone convergence over 2Q = 30, 60, 120
(was only 120). Suite is now 13 tests. (b) The 64-orbital mask limit is stated and
enforced (`twoQ ≤ 63`); full-spectrum requests on dim>400 sectors raise before `eigsh`.
(c) Run headers record a sha256 content hash of the producing sources in addition to
the git commit (the old header commit 6d84baa predated the source files); both
comparison scripts moved from ignored scratch into tracked
`src/cl-ed-sphere-b/` (`compare_groundtruth.py`, `compare_main.jl`) with headers
stating the same per-quantity conventions; the Julia-comparison coverage statement is
corrected (originally omitted rows spanned dims 30441–360002, and (9, 2Q=23) was
inside the stated cap) and the script now covers both N=9 charged rows, 30 of 33 rows,
omitting exactly the three N=10 rows. The comparison CSVs were regenerated from the
tracked scripts against the regenerated benchmark; the 40 ground-truth residuals are
unchanged (only the quantity name `Delta_tilde_finiteN` and headers changed).

**Regenerated outputs.** `runs/cl-ed-sphere-b/benchmark.csv` and
`pseudopotentials.csv` fully regenerated with the new labelling and schema, and
`comparison_groundtruth.csv` / `comparison_main.csv` regenerated from the tracked
scripts against them. Regeneration route, stated plainly: the single full-benchmark
run was queued through `bin/heavy` (`cl-ed-sphere-b-benchmark-r1fix`, 12 GB, 4 threads)
but was withdrawn after ~1 h still queued behind a growing heavy queue (recorded in
`runs/logs/heavy-queue.log`); instead every sector was produced by its own
`bin/light -m 6 -- .venv/bin/python src/cl-ed-sphere-b/benchmark.py --only "N=<n>
2Q=<tq>"` run (2 threads; the largest sector, dim 360002, took 236 s at ≤4.2 GB RSS —
inside the light envelope), and the 32 partials were merged verbatim in
`benchmark.CASES` order by `scratch/cl-ed-sphere-b/merge_partials.py`, which asserts
all 33 rows present exactly once and identical headers/source hash across partials
(this route is also recorded in the CSV header itself). A row-by-row diff against the
round-1 benchmark (kept at `scratch/cl-ed-sphere-b/benchmark_round1.csv`) shows the
changes are exactly the new `n_def`/`in_sector_gap` columns, the emptied charged-row
`neutral_gap`, and headers — all energies, L labels (including the earlier
half-integer corrections) and degeneracies reproduce, with the single
last-printed-digit exception noted under Major 1.

## Proposed dictionary entries

None.

## References fetched

None; `refs/fano-1986-configuration/paper.pdf` was already in `refs/`.
