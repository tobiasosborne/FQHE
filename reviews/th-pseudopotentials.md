# Review of th-pseudopotentials — round 1
Reviewer: GPT-6.2 Sol
Verdict: FIX NEEDED

## Major issues

1. **Cylinder absolute energies disagree with the DMRG convention.** The cylinder proof at
   `nodes/th-pseudopotentials.tex:434–475` uses bare fixed-separation images and equates its neutral bulk
   energy to the long-torus limit. `scratch/th-pseudopotentials/crosscheck.jl:32–34` checks only nonzero
   momentum transfers. I separately matched the Coulomb direct line by comparing
   `W(d,0;d,0) − W(0,0;0,0)` with `cl-dmrg`'s `Wreg` at the same LL1 square-well parameters for
   `d=1,2,4,8`. They agree within `4.7e−14 E_C`. The **absolute** comparison fails at `L_y=7` for
   a filled point-layer LLL. The convention in the proof gives `E/N = −0.628485349184 E_C`, while
   `cl-dmrg`'s `energy_constants` gives `−0.626657068658 E_C` after the filled-state exchange
   cancels its `S_V` term (`src/cl-dmrg/interaction.jl:295–311`). The difference of
   `−0.001828280526 E_C` per electron is accounted for by
   `Σ_{h≥1} [1/(h L_y) − K_0^∨(h L_y)]` plus the filled orbital lattice's small Hartree harmonics
   (`3.27e−12 E_C`). Here `K_0^∨(r) = sqrt(π/2) exp(−r²/4) I_0(r²/4)` is the inverse Fourier
   transform of the projected point-layer LLL kernel. This follows by Poisson summation of the
   filled-state exchange term and cancellation of the bare image divergence. The reference
   long-torus trace with the bare Ewald term independently approaches this value.

   State the DMRG energy zero and its conversion to the node's periodic Coulomb convention.
   Extend the crosscheck to the subtracted direct line and to an absolute energy after conversion,
   for example the filled LLL at fixed circumference. Agreement of the hopping coefficients
   alone leaves finite-circumference energy comparisons unresolved.

2. **The default torus cutoff silently changes higher-LL matrix elements.** The statement at
   `nodes/th-pseudopotentials.tex:9–11` covers any LL. `torus_element` in
   `src/th-pseudopotentials/th-pseudopotentials.jl:128–146` defaults to `qmax=13` for every kernel
   and returns no truncation estimate. On a square `M=5` cell with bare Coulomb in LL `n=20`,
   `W(0,1;0,1)` is `0.0155096515118522 E_C` at the default cutoff and
   `0.0155694696371977 E_C` at each of `qmax=19,25,32`. At `n=40` the same call gives
   `0.00110185321296349 E_C` at the default and `0.00103621380177183 E_C` at `qmax=25,32`.
   P4 tells the reader to increase the cutoff but gives no quantitative rule for the reference
   routine. The squared Laguerre factor moves appreciable weight beyond `q=13` as `n` increases.
   Require an explicit, converged cutoff for arbitrary kernels or provide LL-aware cutoff control
   for the physical kernels. Document the range of any fixed default and add a high-LL convergence
   check. The roundoff-level LL1 solver comparison cannot establish cutoff accuracy since both
   sides use `qmax=13` and the same projected kernel.

## Minor issues and nits

- The plane proof supplies `V_m^(n)` in the relative/centre-of-mass basis. To make the statement
  about ordered product elements literal on the plane, give the product-basis transformation or the
  continuous Landau-gauge expression obtained from the cylinder formula, with its delta-function
  normalization.
- State the matched-transverse-background assumption next to the torus absolute-energy summary and
  proposed dictionary entry. When two uniform transverse profiles differ, the common divergent
  zero mode cancels at neutrality but the finite limit of
  `N²[Vee(0) − 2 Veb(0) + Vbb(0)]/(2A)`, with a common IR regulator, can survive. The
  cylinder derivation already distinguishes the two background kernels. Its strip helper currently
  takes one common kernel, which is sufficient for its documented matched-profile case.
- Cite the local source for the test constant `−3.9002649200` or give the square Epstein-zeta
  evaluation. For the finite-thickness torus, a benchmark including the finite zero-mode subtraction
  would strengthen the point-layer-only self-energy checks in the suite and solver comparison.
- The compiled node gives an unwrapped Julia command at lines 525–526. Use the `bin/light` command
  specified by `CLAUDE.md`.

## Checked

- Read `NORTHSTAR.md`, `CLAUDE.md`, `dictionary.tex`, the DAG row, `th-model`, the sphere
  compensation argument in `th-gaps`, the node source and compiled PDF, the reference module, the
  tests and the crosscheck. Orbital and Fourier signs agree with the dictionary. The code has no
  benchmark-data dependency. The Fano number is used only as a test expectation.
- **Plane and thickness.** Recomputed the guiding-centre commutator and the relative oscillator's
  doubled magnetic length. The two cyclotron factors and relative factor give the stated
  `exp(−q²)` and the radial measure cancels `2π/q`. Checked the Fang–Howard separation density
  and integrated the square-well density autocorrelation against the finite transform. Peterson
  et al. Eqs. (4), (8), (9) use the stated Fourier normalization and width convention. In an
  independent `bin/light -- .venv/bin/python -` calculation I expanded the two `m=1` integrands
  into polynomials in `q²` and summed `Γ(k+1/2)/2` moments. I obtained
  `V₁^(0) = 0.4431134627263789 E_C` and `V₁^(1) = 0.4154188713059804 E_C`.
- **Sphere.** Checked the north-gauge phase via `J_z = −iℏ∂_φ + ℏQ`, the scalar decomposition,
  exchange parity and the recoupling coefficient against Haldane p. 606 and Wooten–Macek
  Eqs. (5), (7)–(10). The `k=0` term is the same scalar in every pair channel. Re-derived the
  chord coefficient from the Legendre generating function and the Bessel transform from Rodrigues'
  formula. For an independent finite-shell value I fixed particle one at the pole, summed the
  squared SymPy Clebsch–Gordan coefficients times squared Wigner rotation entries for particle two,
  and integrated the resulting probability against the softened chord using 64 Gauss–Legendre
  nodes. At `2Q=5`, `n=1`, `L=6`, and `d=0.6`, I obtained `0.5498225788193878 E_C`, versus
  `0.5498225788193881 E_C` from the reference 6j sum. The shell average gives `U₀=1/R` for bare
  Coulomb. The electron–background contribution is `−NZ/R` and the background field energy is
  `+Z²/(2R)`. For a defect the corresponding terms are `−q_*²/R` and `+q_*²/(2R)`, so its finite
  sector correction is `+q_*²/(2R)`, once. The conversion `sqrt(K/Kref)` preserves the physical
  background at fixed radius. Checked Fano–Ortolani–Colombo Eqs. (23)–(25) and visually read the
  local PDF's Table I, p. 2674. The `N=4`, `ν=1/3` exact column says `−0.475024 E_C` per electron.
  The run gives `−0.47502443854566134 E_C`. [Fano et al.](https://doi.org/10.1103/PhysRevB.34.2670)
- **Torus.** Checked the orbital image boundary conditions, `j→j−t`, the wrap factor and the
  `θ_y` seam, then integrated the LL1 image orbitals directly over the sheared cell using SciPy.
  At `M=9`, `L_y=7`, shear `2.3`, twists `(0.5,−0.4)`, and `(j,s,t)=(0,2,1)`, the destination
  is `8` and the reduced overlap is `0.994038935836506−0.109025657718783 i`. It matches the
  reference phase within `7e−15`. A separate solver comparison using
  `U|j⟩ = exp(−i θ_x 1_{j>0}) |(−j) mod M⟩` matches the single-particle density matrices after
  conjugation within `1.1e−14` for `s=−4:4, t=−20:20`. Verified `−N` from the guiding-centre
  diagonal contraction, the separate bare self-image factor `N/2`, and the finite parent `q=0`
  term `4π N(N−1)/(2A)`. Checked Yoshioka–Halperin–Lee Eqs. (1)–(4) and the cubic zero and
  centre-of-mass section in Haldane–Rezayi Eqs. (8)–(13). The Ewald constants follow from the
  isolated-origin subtraction and the short-range background integral. Independently used the
  sum-of-two-squares representation formula to reduce the analytically continued lattice sum to
  `4 ζ(1/2) β(1/2) = −3.900264920001955883` for a unit square. For `F(q)=exp(−0.6q)` and side 2,
  summing the absolutely convergent real-space image difference and adding `2π×0.6/A` gives
  `M_F = −1.203649295680`. The regulated Fourier code approaches it as `Λ` increases, giving
  `−1.203593856133` at `Λ=128`.
- **Cylinder.** Re-derived the Landau-gauge midpoint phase, the `1/L_y` normalization and the
  Hermite factorization using the Gaussian generating function. An independent sum of the
  squared `m=1` Hermite oscillator on the relative grid at `L_y=16` gives
  `0.9999999999984043`. Checked that the `q_y=0` terms have IR coefficients proportional to
  `N(N−1)/2`, `−N²`, `N²/2` and `N/2` for pairs, electron–background, background–background
  and images. Their sum vanishes at neutrality. I checked the assembled expression for one
  LLL electron and a centred uniform strip with `W=2`, `L_y=7`. Using the real-space
  `2 K_0(μ|x|)` transform of the regulated direct line and its logarithmic limit gives
  `−0.380493799610 E_C`. The reference strip-plus-image calculation gives
  `−0.380483799898 E_C` at `μ=2e−5`, consistent with the leading regulator correction `μ/2`.
  In the filled-state bulk check above, the reference torus trace was
  `−0.628493261419 E_C` at `M=192` and `L_y=7`, converging to the cylinder value.
  Read Zaletel et al. Eqs. (1)–(6) for the orbital orientation and their range regulator.
  [Zaletel et al.](https://arxiv.org/abs/1410.3861)
- **Test evidence.** `bin/light -- julia --project=. test/th-pseudopotentials/runtests.jl` passed
  `29+47+664+81 = 821` checks. The exact parent counts are one on the sphere and three on the
  torus, including at the stated nonzero rectangular and oblique twists. The rectangular fourth
  level is `0.526410777663 E_C`. The parent counts, Fano energy, exact moments, direct
  square-well integral and relative oscillator limit are physics checks. The finite-shell spectrum
  reconstructed from the same input channel table checks the CG transform and degeneracies.
  Of the 664 torus assertions, 648 are translation relations. The diagonal relation already holds
  by momentum selection and clean spectra alone are insensitive to twist convention.
- **Reported solver comparison.** `bin/light -- julia --project=. scratch/th-pseudopotentials/crosscheck.jl`
  reproduced `2.2204e−16 E_C` for the ten point-layer LLL sphere channels at `2Q=9`,
  `8.3267e−17 E_C` for the sorted 36 antisymmetric two-electron torus levels in one LL1 sheared
  twisted cell with a shared kernel and cutoff, and zero difference for that cell's point Ewald
  constant. The cylinder difference is `7.9797e−17 E_C` over the 15 unsymmetrized LL1 square-well
  entries at `w=1.6`, `L_y=7`, with transfers `t=1:3` and separations `s=0:4`. The comparison
  covers the specified pair channels, spectrum and image constant. The direct-line and
  absolute-energy results above come from separate checks.

# Round 2
Reviewer: GPT-6.2 Sol
Verdict: ACCEPT

## Major issues

None remaining.

## Minor issues and nits

- The new suite includes `src/cl-dmrg/interaction.jl`, which is present in the shared checkout and
  still untracked at review time. Include that dependency when publishing the revision so the
  documented test command also runs from a fresh checkout.
- The cylinder conversion uses the single-component chain of `cl-dmrg`. State that scope
  explicitly next to `n_i² = n_i`. The updated node-specific PDF gives the `bin/light` command.
  The checked-in aggregate PDF still predates the revised derivation.

## Checked

- **Cylinder energy zero.** At fixed filling, inserting the diagonal into the direct pair sum
  contributes `−D₀/2` per electron and expanding around the uniform orbital occupation contributes
  `(ν/2)Σ_s D_s`. Subtracting `D₀` from the fluctuation kernel drops out by fixed total charge.
  Poisson summation in the orbital coordinate gives `Σ_s D_s = Σ_j K_n(|j|L_y)/(2π)`.
  The matched uniform background cancels the `j=0` term. The exchange identity
  `D₀ + 2S_V = Σ_h K_n^∨(|h|L_y)` then cancels the isolated projected self term from
  `energy_constants`. The remaining projected images are subtracted from the fixed-separation
  images. This gives both terms in Eq. `pp-cylzero` with the stated signs and factors.
- **Independent cylinder calculation.** For a filled point-layer LLL and regulator `μ`, substitute
  `k = sqrt(p²+μ²) sinh(u)` in the exchange integral at `p=2πt/L_y`. It gives
  `X_t = exp((μ²−p²)/4) K₀((μ²+p²)/4)/L_y`, with modified Bessel function `K₀`.
  The image energy minus `X₀/2` has the exact limit
  `[γ/2 − log(L_y) − log(8)/2]/L_y`. I evaluated this limit, the nonzero exchanges and the
  Hartree harmonics with 65-digit mpmath under `bin/light`. At `L_y=7` this gives
  `−0.628485349191093936 E_C` per electron and at `L_y=4` it gives `−0.637633418370653825 E_C`.
  The `L_y=7` result is `7.09e−12 E_C` below the rounded round-one estimate and agrees with
  the author's converted result to the displayed precision. Its image correction is
  `−0.001828280536614860 E_C` and its Hartree term is `+3.27104977949e−12 E_C`.
  The conversion and regulated quadrature in the suite differ by `1.51e−14 E_C` at `L_y=7`
  and `1.83e−14 E_C` at `L_y=4`.
- **Torus truncation.** On the generating-function circle `|z|=1/2`,
  `Re[(1+z)/(1−z)] ≥ 1/3`. Cauchy's bound followed by squaring gives the stated
  `2π·4^(n+1) exp(−q²/6)/q` envelope when `|F|≤1`. Every shear preserves the reciprocal
  spacing lower bound `2δ`, using the vertical component when `t≠0` and the horizontal
  component otherwise. The disk integration gives the factor `1+δ/u` and
  `∫_u^∞ exp(−r²/6) dr ≤ (3/u) exp(−u²/6)`. The conditions `u≥1,δ` then give the claimed
  prefactor. The guarantee is per ordered element in `E_C` and covers truncation under the
  stated kernel hypothesis. The code requires an explicit cutoff for every supplied kernel.
- **Independent torus calculation.** I summed the square reciprocal lattice at `M=5` with
  exact binomial Laguerre coefficients and 65-digit arithmetic. For `W₀₁;₀₁` only `t≡0 mod 5`
  contributes, with real phase weight `cos(2πs/5)`. The cutoffs for `10⁻¹³ E_C` are
  `20.2645264035` and `24.2041088169` for `n=20,40`. They give
  `0.01556946963719773488 E_C` and `0.00103621380177185606 E_C`. Both agree with radii
  `32` and `40` to the digits quoted here. Radius `13` shifts their values by
  `−5.9818e−5 E_C` and `+6.5639e−5 E_C`, respectively.
- **Other round-one items.** The plane coefficient is the normalized binomial expansion of
  the relative and centre-of-mass creation operators. The torus zero-mode term follows by
  combining all three transverse kernels with the same regulator. For two offset delta
  profiles it gives the uniform capacitor energy `2πdN²/A`. The square Epstein identity
  supplies the point-layer Madelung benchmark. The softened and matched bilayer benchmarks
  also test the finite zero-mode subtraction through the `+2πd/A` term.
- **Runs.** `bin/light -- julia --project=. test/th-pseudopotentials/runtests.jl` passed
  all `29+47+676+11+81 = 844` checks. The separate `bin/light -- julia --project=.
  scratch/th-pseudopotentials/crosscheck.jl` run reproduced the sphere and torus comparisons
  and the cylinder comparisons. The maximum discrepancies in the LL1 square-well hopping
  and direct differences against `cl-dmrg` were `1.32e−16 E_C` and `6.66e−16 E_C`.
