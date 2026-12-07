# cl-ed-sphere-b — Independent second sphere exact diagonalisation

Status: draft (complete; L labels of six rows corrected after an L-labelling bug found
in the cross-implementation comparison — see Comparison. Energies were unaffected.)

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
  m = 2Q − L) are computed as a real-space expectation value of the chord Coulomb interaction
  in the two-particle monopole-harmonic state |L, M=L⟩. Rotational invariance reduces this to
  a one-dimensional integral over x = Ω₁·Ω₂ of [P_L^(m,L)(x)]² (1−x)^m (1+x)^L /
  (√Q √(2−2x)), normalised by the same integral without the Coulomb factor. Both integrals are
  evaluated *exactly* (to floating-point accuracy) by Gauss–Jacobi quadrature, since after
  extracting the Jacobi weight the remaining factor is a polynomial of degree 2L.
- Two-body matrix elements in the orbital (Slater-determinant) basis are built from the V_L by
  Clebsch–Gordan decomposition of each orbital pair, with CG coefficients from sympy
  (exact rational arithmetic internally).
- The many-body Hamiltonian is assembled as a sparse matrix in a fixed-Lz determinant sector
  (Lz = 0, or Lz = 1/2 when Lz = 0 does not exist) using numba-compiled pair-hopping
  generation, and diagonalised with scipy/ARPACK Lanczos (`eigsh`).
- Total angular momentum of each eigenstate is obtained from the explicit L̂² operator:
  ⟨L̂²⟩ = M² + (‖L̂₊ψ‖² + ‖L̂₋ψ‖²)/2, with L̂± applied explicitly determinant by determinant.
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
  sparse Hamiltonian, L̂² labelling, spectrum driver.
- `src/cl-ed-sphere-b/benchmark.py` — produces `runs/cl-ed-sphere-b/benchmark.csv`
  (33 rows: 19 main-flux + 14 quasihole/quasiparticle) and
  `runs/cl-ed-sphere-b/pseudopotentials.csv` (fermionic V_L for every 2Q used).
- `test/cl-ed-sphere-b/test_sphere_ed.py` — pytest suite (see checks below).
- Comparison scripts (written only after this node's numbers were final):
  `scratch/cl-ed-sphere-b/compare_main.jl` → `runs/cl-ed-sphere-b/comparison_main.csv`;
  `scratch/cl-ed-sphere-b/compare_groundtruth.py` →
  `runs/cl-ed-sphere-b/comparison_groundtruth.csv`.

## How it was checked

All checks are in `test/cl-ed-sphere-b/test_sphere_ed.py` (8 tests, all pass in ~11 s
under `bin/light -- .venv/bin/python -m pytest test/cl-ed-sphere-b/test_sphere_ed.py -q`,
re-run 2026-12-07: `8 passed`) plus the benchmark-vs-literature comparison below.

1. **Pseudopotential planar limit.** Sphere V_m at 2Q = 30, 60, 120 for m = 1, 3, 5:
   (0.460631, 0.292795, 0.234639), (0.451878, 0.284802, 0.226203),
   (0.447497, 0.280857, 0.222109), converging to the exact planar LLL values
   Γ(m+½)/(2Γ(m+1)) = (0.443113, 0.276946, 0.218095). The approach is monotone in 1/Q.
2. **N = 2 spectrum equals the pseudopotentials.** For 2Q = 5 and 9 the full two-particle
   spectrum in the Lz sector is exactly {V_L : fermionic L} (agreement < 1e-9), with the
   matching integer L for every state from the explicit L̂² operator (deviation < 1e-8).
3. **Hermiticity and rotational invariance.** For N=4, 2Q=9: ‖H − Hᵀ‖∞ < 1e-12 and every
   eigenstate of the full sector has integer L to < 1e-7, i.e. [H, L̂²] = 0 as built.
   The fast numba Hamiltonian was also compared element-by-element against a brute-force
   second-quantised construction (explicit c†c†cc on bitmasks, scratch script
   `scratch/cl-ed-sphere-b/debug1.py`): max difference 9e-16 for (N,2Q) = (3,6) and (4,7).
   (This comparison caught a real sign error in an earlier Slater–Condon sign formula and a
   wrong first attempt at the pseudopotential integral; both were fixed before any
   production numbers were taken.)
4. **Laughlin state as exact zero mode of V₁.** With only the relative-m=1 pseudopotential
   switched on, at 2Q = 3(N−1) for N = 4, 5, 6: ground energy |E₀| < 3e-15, L₀ = 0, exactly
   one zero mode in the sector, next state at 0.681, 0.609, 0.586 respectively (in units of
   the switched-on V₁). At one flux less there is no zero mode (E₀ > 0.001), as required.
5. **Particle–hole symmetry.** At 2Q = 9 (10 orbitals), N=3 vs N=7: the full spectra in the
   |Lz| = 1/2 sectors (dimension 10 each) differ by a single constant,
   Eᵢ(7) − Eᵢ(3) = 6.7526510970 for every i (spread < 4e-15); hence all excitation gaps
   agree exactly, as particle–hole symmetry requires.
6. **Fano–Ortolani–Colombo 1986** (PRB 34, 2670; local copy
   `refs/fano-1986-configuration/paper.pdf`). Their Table I (ν=1/3) ground-state energies
   per particle including background agree with this code to their printed precision
   (6 decimals) at every N computed; e.g. N=4: −0.4750244 vs −0.475024; N=6: −0.4501726 vs
   −0.450173; N=9: −0.4355913 vs −0.435591. Their Table V (ν=1/5) likewise at N=4
   (test asserts N=4,5,6 of Table I and N=4 of Table V with tolerance 2e-6). Their Table IV
   exciton (neutral) gaps δ_exc at ν=1/3 also match the neutral gaps in the benchmark
   table: N=4..9 ours 0.093533, 0.093117, 0.082035, 0.080825, 0.081596, 0.076301 vs theirs
   0.09353, 0.09311, 0.08204, 0.08083, 0.08160, 0.07630. The sector dimensions also coincide
   with their "dimension of the CI matrix" (e.g. 246448 at N=10, ν=1/3), confirming the same
   Lz sector and flux (shift) conventions. Note Fano et al. use the same background shift
   −N²/(2R) and R = √Q (their S is our Q), so no unit conversion was needed.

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

ν=1/3 quasihole/quasiparticle sectors (N=4..10, raw E₀,int and L₀ in the CSV). Fano's
constant-R proper energies ε̃± = √(Q′/Q₀) E_int(2Q₀±1) − E_int(2Q₀) + 1/(2m²√Q₀), m=3,
reconstructed from the raw sector energies:

| N | ε̃₋ (quasihole) | ε̃₊ (quasiparticle) | ε̃₋+ε̃₊ |
|---|---|---|---|
| 4 | 0.03782080 | 0.10469252 | 0.14251333 |
| 5 | 0.03548913 | 0.09895882 | 0.13444795 |
| 6 | 0.03362310 | 0.09363522 | 0.12725831 |
| 7 | 0.03257377 | 0.09101351 | 0.12358727 |
| 8 | 0.03171463 | 0.08877500 | 0.12048963 |
| 9 | 0.03102575 | 0.08700021 | 0.11802596 |
| 10 | 0.03050095 | 0.08567539 | 0.11617634 |

(N=10 has no Fano counterpart — Fano computed only ε at N=10.) No extrapolation to
N→∞ is made by this node; finite-size values only. Quoted digits are the
Lanczos/dense eigenvalues as printed (10 decimals in the CSV); the checks in this file
support them to at least the 6 decimals at which Fano et al. print.

## Comparison with cl-ed-sphere

Read only after this node's benchmark was complete. `runs/cl-ed-sphere/` was empty and
`nodes/cl-ed-sphere.md` still draft/skeleton at comparison time, so the comparison was
made by *running* the main (Julia) code `src/cl-ed-sphere/` on 28 of the 33 benchmark
rows (all main-flux rows except ν=1/3 N=10; quasihole/quasiparticle N=4..8; sector
dim ≤ 48417), via `scratch/cl-ed-sphere-b/compare_main.jl` under `bin/light`.
Side-by-side numbers: `runs/cl-ed-sphere-b/comparison_main.csv`.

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
- **Energies agree to all printed digits.** Over the 28 rows: max |ΔE₀,int|,
  |Δε|, |Δ(neutral gap)| and |ΔE| over all 5 multiplets are all 0 at the 10-decimal
  printing of both CSVs (i.e. < 5×10⁻¹¹ each). Fermionic pseudopotentials agree to
  max |ΔV_L| = 5×10⁻¹³ (this node: Gauss–Jacobi real-space integral; main:
  Wooten–Macek 6j sum) — consistent with the 12-decimal printing of
  `pseudopotentials.csv`.
- **One genuine disagreement, in this node's L labels only.** In the odd-N
  quasihole/quasiparticle sectors (2Q odd, shell l=Q half-integer, sector 2Lz=1) the
  total L is half-integer; the main code gives e.g. L₀=5/2 (N=5) and 7/2 (N=7), where
  this node's first benchmark printed integers (2 or 3; 4). The raw ⟨L̂²⟩ values in this
  node were correct — the bug was rounding L to an integer in
  `multiplets()`/`benchmark.py`. Fixed (`round_L`: nearest integer or half-integer), a
  regression test added (`test_half_integer_L_in_odd_N_quasihole_sector`), and the six
  affected sectors recomputed with this node's own code
  (`scratch/cl-ed-sphere-b/relabel_half_integer_L.py` under `bin/light -m 6`; a
  full-benchmark heavy rerun was queued behind four other heavy jobs and cancelled
  while still queued). The script verified every recomputed energy and degeneracy
  against the original CSV (<10⁻⁸) before replacing only the L labels; a diff against
  `scratch/cl-ed-sphere-b/benchmark_pre_Lfix.csv` confirms nothing else changed. No
  number was adjusted to match the main code: the corrected labels (L₀ = 5/2, 7/2, 9/2
  for N=5,7,9, both sectors) come from this node's own ⟨L̂²⟩, and now agree with the
  main code on all 28 compared rows. All other L labels already agreed.

## Comparison with ground truth

`ground-truth/ed-energies.csv` contains only Fano–Ortolani–Colombo 1986 for these
quantities (no other source). Full table (40 comparisons):
`runs/cl-ed-sphere-b/comparison_groundtruth.csv`, produced by
`scratch/cl-ed-sphere-b/compare_groundtruth.py`. Summary (max |ours − GT|; GT prints
5–6 decimals, so differences at that rounding level are expected):

| quantity | n | max |diff| |
|---|---|---|
| ε exact (1/3 N=4..10, 1/5 N=4..7, 2/5 N=6) | 12 | 9.7×10⁻⁷ |
| neutral (exciton) gap Δ_exc (1/3 N=4..9, 1/5 N=4..7) | 10 | 6.8×10⁻⁶ |
| ε̃₋ quasihole proper energy (1/3, N=4..9) | 6 | 3.7×10⁻⁷ |
| ε̃₊ quasiparticle proper energy (1/3, N=4..9) | 6 | 5.2×10⁻⁷ |
| charge gap Δ̃ = ε̃₊+ε̃₋ (1/3, N=4..9) | 6 | 1.0×10⁻⁶ |

The exciton multiplet L also matches Fano's listed L in all 10 neutral-gap rows. The
largest single difference, Δ̃ at N=9 (ours 0.11802596 vs GT 0.118027), is GT-internal
rounding: GT's own ε̃₋+ε̃₊ = 0.031026+0.087000 = 0.118026 ≠ its Δ̃ entry 0.118027.
No disagreement beyond printed precision was found, and no number here was changed to
match GT. Not compared (not computed by this node): Laughlin trial-state energies and
overlaps, all N→∞ extrapolations, the ν=1/5 ε̃±/Δ̃ (this node computed ±1-flux sectors
only at ν=1/3, as briefed), and 2/5 N=4 / 2/9 (outside the brief).

## Unresolved / failed

- Nothing in the brief is missing: all 33 benchmark rows, tests, and both comparisons
  are complete.
- ν=1/3 N=10 and the N=9,10 quasihole/quasiparticle rows were *not* cross-checked
  against the main Julia code (sector dims 165821–360002; the comparison subset was
  capped at dim ≤ 48417 to stay under `bin/light`). They are checked against Fano
  (N=10 ε; N=9 ε̃±) and internally (particle–hole/zero-mode tests at smaller N).
- No thermodynamic-limit extrapolation, no overlaps with trial wavefunctions, and no
  ±1-flux sectors at ν≠1/3: outside the brief, not attempted.

## Proposed dictionary entries

None.

## References fetched

None; `refs/fano-1986-configuration/paper.pdf` was already in `refs/`.
