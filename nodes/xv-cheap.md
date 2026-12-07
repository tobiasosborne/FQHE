# xv-cheap — Laughlin sphere Monte Carlo and projected-density SMA

Status: draft.

## Statement

For the fully spin-polarised LLL with zero-width Coulomb interactions, this
node estimates the energy of the Laughlin trial state on the sphere and the
planar Girvin–MacDonald–Platzman (GMP) single-mode dispersion at `ν = 1/3, 1/5`.
The Coulomb scale is `E_C`, lengths are in `ℓ_B`, and the Laughlin shift is
`2Q = m(N−1)` for `ν = 1/m`.

The SMA gives a variational upper bound on the lowest neutral excitation
energy in the specified momentum sector of the magnetoroton dispersion when
the density acts on the exact ground state. Its density-selected energy
is distinct from the neutral gap, which is the lowest excitation across all
sectors and can be density-dark. The numerical GMP curve here substitutes
the Laughlin trial state into the oscillator-strength formula. Its
difference from the exact-ground-state SMA has an uncontrolled error. For
an actual Rayleigh quotient on a Laughlin density excitation the
double commutator would also require the correction for the Coulomb
ground-state residual.

## What was built

- `src/xv-cheap/sphere.py` and `run_mc.py` implement independent sphere
  Metropolis chains and store energy, density moments, and chord histograms
  in `runs/xv-cheap/blocks-m*-n*.csv`. The joint density relative to uniform
  solid angle is proportional to `∏_{i<j} [(1−n_i·n_j)/2]^m`.
  Adding an isotropic Gaussian vector to a unit direction and renormalising
  has a symmetric proposal kernel. Each sweep proposes one update per
  electron.
- The estimator is `E/N = Σ_{i<j} 1/r_ij / N − N/(2R)` with chord
  `r_ij = R√[2(1−n_i·n_j)]` and `R = √Q`. The electron–background and
  background self-energy are `−N²/R` and `+N²/(2R)`, respectively, and the
  electron self term is excluded as in `th-pseudopotentials`, Eq. (pp-bg).
  `energies.csv` also contains the density-rescaled values
  `√[(N−1)/N] E/N`. `energy_fits.csv` varies the size window and fit order
  in `1/N` with and without that factor.
- `src/xv-cheap/analyze.py` averages each histogram with unordered pair
  normalization `g_N = 2⟨count⟩/(N² Δp)`, where `p=r²/(4R²)`. Extrapolate
  each fixed chord bin in `1/N` before applying the planar kernel. Fit
  GMP Eq. (5.1) with bin-area averaged basis functions and the exact
  thermodynamic constraints (5.2)–(5.4). The Laughlin pair zero fixes
  `c_j=−1` for odd `j<m`. An L2 penalty on the free `c_j` regularises
  their poorly constrained tail. Both `g_MC` and the fit are saved in
  `pair_correlation.csv`. The separate tapered direct Hankel check is
  `hankel_check.csv`.
- In dimensionless variables, the planar Hankel transform of the fitted
  basis gives the GMP projected static structure factor
  `s̄(k)=e^(−k²/2) G(k)`, where
  `G(k)=1−ν + 4ν e^(−k²/2) Σ_j c_j L_j(k²)`. This removes the
  cyclotron self term `1−e^(−k²/2)` from the ordinary structure factor.
  For isotropic point Coulomb, the GMP algebra gives
  `f̄(k)=2e^(−k²/2) ∫ dq e^(−q²/2) ⟨sin²(qk sinθ/2)
  [G(|q+k|)−G(q)]⟩_θ`. Here `q+k` denotes the vector sum and the radial
  Coulomb Fourier factor cancels the radial integration measure. Dividing by
  `s̄(k)` gives `Δ_SMA(k)`. This is GMP Eqs. (4.14)–(4.19) in
  guiding-centre variables. The zero-momentum limit uses
  `G(k)/k⁴ → (m−1)/8` and
  `e^(k²/2) f̄(k)/k⁴ → ∫dq e^(−q²/2)(q³+q) G′(q)/32`, obtained by angular
  expansion and integration by parts.
- `sma_dispersion.csv` stores the curve and sample errors on
  `0 ≤ kℓ_B ≤ 5` with spacing `0.0125`. `sma_minima.csv` stores the
  minimum from local quadratic interpolation and the `k→0` limit.
  `pair_coefficients.csv` records the fitted coefficients. The variation
  across fit windows, chord cutoffs, basis orders and regularisation is
  kept separately from MC error.

Reproduce from the repository root with:

```bash
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider test/xv-cheap
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/xv-cheap/run_mc.py --sizes 3 4 5 6 7 8 9 10 11 12 16 24 32 48 64 80 --blocks 56
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/xv-cheap/run_mc.py --sizes 96 112 128 --blocks 72
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/xv-cheap/analyze.py
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python test/xv-cheap/compare.py
```

## How it was checked

1. **Exact three-electron integration.** Rotate particle 1 to the pole and
   hold particle 2 at chord variable `p`. The phase average over electron
   3 retains only diagonal powers of its spinor. The remaining marginal is
   proportional to
   `p^m Σ_{j=0}^m binom(m,j)² p^j (1−p)^(m−j) B(2m−j+1,j+1)`.
   It gives moments of `p` by beta integration, including `p^(−1/2)` for
   energy. An independent phase quadrature in the test agrees with the
   inverse-chord moment within `3×10⁻¹¹`, and the independent MC seed's
   energy and dipole moment are tested at 4 standard errors.
2. **Pair and plasma checks.** Every histogram block integrates exactly to
   `N(N−1)/2` unordered pairs per sample. With
   `ρ_N=N/(4πR²)`, it follows that `∫ρ_N(g_N−1)dA=−1`. We also measure
   `S_1 = 1+(2/N)⟨Σ_{i<j} n_i·n_j⟩` without binning. The projected
   single-particle self term is `F_L=(2Q)!(2Q+1)!/[(2Q−L)!(2Q+L+1)!]`,
   obtained from the Legendre moments of the sphere LLL coherent-state
   overlap `[(1+cosγ)/2]^(2Q)`. Hence `s̄_1=S_1−1+F_1=0` for the
   singlet, since its projected dipole generates rotations. This implies
   `∫ρ_N r²(g_N−1)dA=−2Q/(Q+1) → −2`, the planar perfect-screening
   rule in these units. The filled shell gives `s̄_L=0` for all
   `L>0` and is a separate exact projection test. The planar
   compressibility coefficient `(m−1)/8` at order `k⁴` is enforced in
   the fit using GMP’s plasma sum rule, with algebra and Hankel tests.
3. **Autocorrelation and error propagation.** Use four independently seeded
   chains per `m,N`, 2,000 burn-in sweeps per chain, and save every second
   sweep into blocks of 256 measurements. Energy errors use
   batch means, with shorter block tests and the variance inflation factor
   recorded in each CSV header. Cross-bin correlations in the extrapolated
   `g` use the full covariance of the block means. Linear fitting
   propagates that covariance to the coefficients. Errors for the
   dispersion ratio, its minimum and its location use 2,500 Gaussian
   draws of those coefficients. Such errors are conditional on the fit model.
4. **GMP quadrature.** The projected norm agrees with a separate
   real-space transform of the fitted basis within `2×10⁻¹²`.
   Refining the momentum and angular quadrature checks the oscillator
   integral at representative momenta. Its leading small-`k` coefficient
   for the synthetic `G(q)=exp(−q²/2)` equals `−5√π/256`.

The seven tests pass. Across the 38 production rows, the largest unbinned
dipole residual is 2.34 standard errors and the histogram count error is
zero. The observed energy variance inflation relative to independent
samples ranges from 1.46 to 3.07. Across block lengths 32, 64, 128 and 256
the largest ratio of reported energy standard errors within a row is 1.10.
There are 57,344 observations per size through `N=80` and 73,728 per size
at `N=96,112,128`. Acceptance ranges from 0.514 to 0.558.

At `N=128` the second radial moment is `−1.9933 ± 0.0068` at 1/3 and
`−1.9977 ± 0.0069` at 1/5, in `ℓ_B²`. Their exact spherical values
are `−1.9896` and `−1.9937`. The fitted and separately tapered direct
Hankel estimates of the projected norm are `0.40221 ± 0.00064` and
`0.40196 ± 0.00075` at 1/3 and `kℓ_B=1.35`. At 1/5 and
`kℓ_B=1.0625` they are `0.67136 ± 0.00065` and `0.67548 ± 0.00080`.
The 1/5 difference of `0.00412` is a fit and finite-window sensitivity
using correlated data.

## Results

### Sphere energy

| ν | Exact N=3 | MC N=3 | MC N=48 | MC N=128 | MC N→∞ |
|---|---:|---:|---:|---:|---:|
| 1/3 | −0.503779606 | −0.503685 ± 0.000143 | −0.414267 ± 0.000040 | −0.411396 ± 0.000022 | −0.409741 ± 0.000036 ± 0.000148 |
| 1/5 | −0.398570461 | −0.398629 ± 0.000062 | −0.330890 ± 0.000023 | −0.328755 ± 0.000013 | −0.327522 ± 0.000020 ± 0.000071 |

Energies are in `E_C` per electron. The reference thermodynamic fit is a
weighted quadratic in `1/N` to the nine raw points `N=16,…,128`.
Its `χ²/dof` is `6.86/6` and `5.06/6`, respectively. The second error
is the maximum absolute shift of the intercept among the reported size
windows, fit orders and density rescalings. It describes fit sensitivity.

### Planar GMP SMA

| ν | k_min ℓ_B | Δ_SMA(k_min) / E_C | Δ_SMA(0) / E_C |
|---|---:|---:|---:|
| 1/3 | 1.3512 ± 0.0040 ± 0.0106 | 0.076918 ± 0.000120 ± 0.000330 | 0.150659 ± 0.000013 ± 0.000029 |
| 1/5 | 1.0676 ± 0.0010 ± 0.0186 | 0.016577 ± 0.000016 ± 0.000203 | 0.049526 ± 0.000001 ± 0.000023 |

The reference fit uses `N≥48`, a linear extrapolation in `1/N`,
chords through `15.2 ℓ_B`, odd basis orders through 25 and ridge strength
4. The second error is the largest absolute displacement across the
positive-norm, positive-strength fits in `sma_minima.csv`. For the 1/5
SMA magnetoroton minimum, the fit-model spread of about `±0.0002 E_C`
sets the uncertainty. The statistical error of `±0.000016 E_C` is
conditional on the reference fit. The weak
ridge fit for 1/5 develops negative `s̄(k)` at
`4.2125 ≤ kℓ_B ≤ 4.45`. At `kℓ_B=4.3` it gives
`−4.11×10⁻⁵ ± 9.04×10⁻⁶`. Its scan minimum is omitted and its
invalid points are marked in `sma_dispersion.csv`.

### Cross-validation after freezing the production estimates

The per-row differences, sources and statistical errors are in
`runs/xv-cheap/comparisons.csv`. These inputs enter only the separate
validation script in `test/xv-cheap/compare.py`.

- **Coulomb ED.** For the ten common parent-flux rows the two codes agree at the
  printed precision. The Julia `cl-ed-sphere` numbers were available via
  `runs/cl-ed-sphere-b/comparison_main.csv`, and the independent Python
  `cl-ed-sphere-b` values via `benchmark.csv`. Subtracting ED from our
  trial-state energy gives the following differences in `10⁻⁴ E_C` per
  electron. The `N=6` result at 1/3 is below ED by 0.09 statistical
  standard errors, consistent with the MC noise and the positive exact
  Laughlin–ED separation of `2.19×10⁻⁴ E_C` per electron in Fano Table I.

  | ν | N=4 | N=5 | N=6 | N=7 | N=8 | N=9 | N=10 |
  |---|---:|---:|---:|---:|---:|---:|---:|
  | 1/3 | +1.59 ± 1.34 | +0.04 ± 1.18 | −0.09 ± 1.02 | +2.31 ± 1.00 | +3.40 ± 0.96 | +1.29 ± 0.85 | +2.81 ± 0.93 |
  | 1/5 | +5.89 ± 0.74 | +1.03 ± 0.62 | +6.95 ± 0.58 | +4.20 ± 0.60 | | | |

- **CF overlap.** The exact CF-node Laughlin expectation values in
  `nodes/cl-cf-mc.md` at 1/3 and `N=4,5,6` are
  `−0.4748149, −0.4594024, −0.4499537`. Our differences are
  `−0.000051 ± 0.000134`, `−0.000104 ± 0.000118` and
  `−0.000228 ± 0.000102 E_C` per electron. Production CF outputs
  with overlapping sizes or 1/5 values were unavailable at this check.
- **Literature energy.** The matching finite-size Laughlin expectations in
  `ground-truth/ed-energies.csv` (Fano Tables I and V) agree within
  2.25 standard errors. At 1/3 the extrapolated Fano Laughlin and Coulomb
  energies are `−0.4116` and `−0.4117`. Ours is higher by `0.001859`
  and `0.001959 E_C` per electron, respectively. At 1/5 the Fano values
  are `−0.3282` and `−0.3284`, with differences `+0.000678` and
  `+0.000878`. Refitting our MC quadratically using only the Fano size
  windows gives `−0.411234 ± 0.000394` for `N=3–9` and
  `−0.328596 ± 0.000424` for `N=3–7`, both within one MC standard
  error of their trial-state extrapolations. At 1/3, the small-size quadratic
  fit to raw sphere energies accounts for the offset. Fano et al. (p. 2680,
  note 43) report that the density-rescaled exact Coulomb energies rise from
  `−0.410998` at `N=5` to `−0.410628` at `N=10` and extrapolate to `−0.410`.
  Morf–Halperin (1986, Table I) integrate the bulk disk `g(r)` with cutoff
  `C(R)=−1` and obtain `−0.4096` at `N=42,72` and `−0.4097` at `N=144`.
  Their thermodynamic estimate is `−0.410 ± 0.001` (Eq. 3.5). Our 1/3
  large-sphere result is `0.000259 E_C` per electron above the MC value
  `−0.4100 ± 0.0001` quoted in GMP Sec. V (p. 2487). This is 2.44
  combined statistical standard errors before allowing for our finite-size
  fit sensitivity.
- **Literature roton minima.** Fano Tables IV and VIII give extrapolated
  neutral minima `0.0766 ± 0.002` and `0.0160 ± 0.005 E_C`
  (uncertainties from their discussion immediately before the Appendix).
  Our planar SMA magnetoroton minima lie above these central values by
  `0.000318` and `0.000577 E_C`, respectively. Fano's uncertainties are
  too large to resolve either difference. A strict SMA bound for the
  Coulomb Hamiltonian requires its exact ground state.
  The finite ED comparison at each ED roton momentum `k=L/R` in the
  CSV gives planar-minus-sphere differences of
  `−0.01617 … +0.00222 E_C` at 1/3 and
  `−0.00314 … +0.00293 E_C` at 1/5. These pairs compare different
  geometries and different states. The variational inequality applies
  within a common Hamiltonian, ground state and momentum sector.

## Unresolved / failed

- The Coulomb Laughlin trial state is approximate. Model variation in the
  structure-factor continuation and curvature extrapolation is measured,
  while the error from substituting Laughlin for the exact Coulomb state
  is unquantified.
- The screening and compressibility checks have different status. The
  former has a measured finite-sphere dipole identity. The planar
  fourth moment enters as a constraint because high radial moments of
  noisy extrapolated histograms are sensitive to the tail.
- The legacy thermodynamic energy differences are reproduced when only
  the legacy sizes enter the quadratic extrapolation, within the
  same-window MC error. The residual against the MC value quoted in GMP
  Sec. V at 1/3 and the missing overlapping CF production comparison
  remain open.

## Proposed dictionary entries

- Projected structure factor `s̄(k)=s(k)−[1−exp(−k²ℓ_B²/2)]` for a
  homogeneous planar LLL fluid. The guiding-centre version is
  `G(k)=exp(k²ℓ_B²/2)s̄(k)`. The SMA uses the projected density acting
  on the ground state at the specified momentum.
- Spherical fixed-density Coulomb rescaling for the Laughlin shift
  `ν=1/m`. Multiply per-particle sphere energies in sphere `E_C` units
  by `√[ν(2Q)/N]=√[(N−1)/N]` to express them in reference units at
  the bulk density.

## References fetched

Girvin, MacDonald and Platzman, Phys. Rev. B **33**, 2481 (1986),
Eqs. (4.14)–(4.22), (4.29), (5.1)–(5.5), Sec. V (p. 2487) and Fig. 3, read from
`refs/girvin-1986-magnetoroton/paper.pdf`. DOI 10.1103/PhysRevB.33.2481.

Fano, Ortolani and Colombo, Phys. Rev. B **34**, 2670 (1986),
Tables I, IV, V and VIII, the discussion immediately before the Appendix,
and note 43 (p. 2680), read from
`refs/fano-1986-configuration/paper.pdf`. DOI 10.1103/PhysRevB.34.2670.

Morf and Halperin, Phys. Rev. B **33**, 2221 (1986), Table I and Eq. (3.5),
read from `refs/morf-1986-disk-excitations/paper.pdf`. DOI 10.1103/PhysRevB.33.2221.
