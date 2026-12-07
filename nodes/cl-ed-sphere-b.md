# cl-ed-sphere-b — Independent second sphere exact diagonalisation

Status: draft (work in progress; numbers below are filled in as they are produced and checked).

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
- `src/cl-ed-sphere-b/benchmark.py` — produces `runs/cl-ed-sphere-b/benchmark.csv`.
- `test/cl-ed-sphere-b/test_sphere_ed.py` — pytest suite (see checks below).

## How it was checked

All checks are in `test/cl-ed-sphere-b/test_sphere_ed.py` (7 tests, all pass in ~6 s on
2 threads) plus the benchmark-vs-literature comparison below.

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

(to be filled)

## Comparison with cl-ed-sphere

(to be filled after this node's numbers are final; `src/cl-ed-sphere/` was not read before that)

## Unresolved / failed

(to be filled)

## Proposed dictionary entries

None so far.

## References fetched

None; `refs/fano-1986-configuration/paper.pdf` was already in `refs/`.
