# Review of xv-deriv-screening — round 1
Reviewer: Claude Opus 5.5
Verdict: ACCEPT

The derivation is correct at every step I checked. That covers signs, SI units, thickness factors, the neutral zero mode, existence and uniqueness, the KKT pinning interval, the Thomas–Fermi response, the closed-form strip, both thermal models and the CSG coefficient read from the local scan. Each claim in "Comparison" is either right or a correctly hedged statement about the code. The issues below are presentation, precision or staleness. None changes a result. The orchestrator can fix them without another review.

## Major issues
None.

## Minor issues and nits
1. **The "Verification on the shared checkout" paragraph is out of date** (lines 664–685). It reports the old run (50 pass, 8 convergence-flag failures, 1 stale `gap` access). It also says that "these width comparisons are independent of whether the code marks the full iterative solution as converged". As written, that sentence is not justified: the CSG test builds its pinned mask from `r.dist_bound`, which depends on the certificate. On the current code the point no longer matters. I ran `test/dis-screening/runtests.jl` (2 threads, `bin/light`, 54 s) and got **99/99 pass**, with `r.converged` true in every test, including the strip test. The current run gives the same strip widths: 5.125 ℓ (8220 iterations) and 8.125 ℓ (9340 iterations), against 5.198 ℓ and 8.219 ℓ. The linear-mode errors are 6.2e−13 (F=1) and 5.1e−15 (Fang–Howard). Replace the paragraph with these numbers and delete the "independent of convergence" sentence. **None of the node's theory claims depends on the old failures.** Of the old run they used only the strip widths and the linear errors, and the converged current run reproduces both.
2. **The statement is less precise than the proof** (line 9). It says the minimiser "is unique". It should say what ⟨1⟩2 proves: unique almost everywhere (as an L² class) in the continuum, and unique as a vector on a grid with positive Hartree eigenvalues on all nonconstant modes (⟨2⟩2), with the semiconvex extension for γ < V_min.
3. **Two LaTeX errors show up in `nodes/main.pdf`:**
   - Eq. (xvsc-pin), line 290: `,qquad` is missing its backslash, so the PDF prints "qquad".
   - Eq. (xvsc-chi-T), line 319: there is a single `\` where `\\` is needed, so the three relations sit on one row.
4. **Some notation clashes with the dictionary and th-screening:**
   - `e(n)` for the energy density clashes with the elementary charge e. Use u(n), as th-screening does.
   - η = e*/e clashes with th-screening's η, the dimensionless detuning.
   - g (density gradient) sits next to the state counts g_p, g_h and next to g*.
   - K is reused; the node already flags this.
5. **Gold (1988) App. A citation.** I could not read the locator "before Eq. (A3)" because the local OCR is too poor. The formula q_TF = 2/a_B* is right: I re-derived it, and it matches th-screening (sc:rpa), q_TF = g/a_B* with g = 2. Efros (1992) Eqs. (1)–(2) agree, since q_s = 2π(e²/κ)G in SI is e²χ/(2ε_b).
6. **Wording in the "Temperature" paragraph.** "Gives the wrong activation scale for the ideal fractional defects" is correct under H7, which the sentence states. To match xv.md ("a modelling choice to be stated, not an error"), consider "is inconsistent with H7" instead.
7. **The CSG one-sided limit is an idealisation for a real surface.** It corresponds to ε₊/ε₋ → 0. A 2DEG at a GaAs/vacuum surface has ε₋+ε₊ = ε₀(ε+1), which differs by about 1/ε ≈ 8% in w². The node's sentence "the actual sum enters" covers this. Noted only so that nobody quotes the one-sided coefficient as exact for a surface.

## Checked
- **Functional and units (⟨1⟩1).**
  - Free-space Green function e^{−q|z−z′|}/(2ε_b q) and electron energy −eφ, so a positive donor gives U_s = −(e²/2ε_b q)∫G δc_s (attractive). The Hartree kernel V(q) = e²F(q)/(2ε_b q) has one transverse average for the source and two for the pair. Both match the dictionary and th-screening (sc:proj): K = 2πb = e²/(2ε_b), and D(q,z) ≡ G(q,z).
  - The zero mode is removed at fixed N, and affine terms only shift λ.
  - The SI units of every quantity check. The Coulomb-unit multiplier V/(2πℓ²) = E_C F/(qℓ) checks, and so does solver.jl's G = ⟨F_loc + νψ/2 + Uν⟩ = 2πℓ² 𝓕/A, using ⟨νψ⟩ = ⟨δν ψ⟩.
- **Existence and uniqueness (⟨1⟩2).**
  - Continuum: V(q) > 0 and bounded on the nonzero modes of the torus; weak lsc; the Hartree form is strictly convex on the fixed-mean set; hence uniqueness almost everywhere. The node rightly notes that there is no strong convexity, because V → 0.
  - Grid: uniqueness holds as a vector. The semiconvex γ ≤ V_min / γ < V_min split is right; I checked it by subtracting γ‖n‖²/2, which is constant plus −γ‖δn‖²/2 on the hyperplane.
  - The striped double-well counterexample with no minimiser is valid: Hartree energy ∝ period → 0, and a zero-energy minimiser would force uniform n̄, where f > 0.
  - The two-cell equality example (c = W_min = 1, μ = −ν) gives a constant energy of −1/8 for all splits; I checked by hand and in the author's script.
- **KKT and pinning (⟨1⟩3).**
  - Necessity follows from the convex value function of the mean and its supporting slope; sufficiency follows by integrating supporting lines plus the positive Hartree term.
  - A strict interior value of the interval forces n = n_* by monotone subgradients. At an endpoint an affine bank can share the slope.
  - Δ_μ = D(ε_p + ε_h) = DΔ_c follows from th-gaps ⟨2⟩4 under ⟨1⟩3 (D like-charge defects per added or removed electron, G1–G2, no cheaper sector per unit charge). It agrees with th-screening (sc:jump) and with the dictionary.
  - The uniform-cusp threshold ess sup U − ess inf U ≤ Δ_μ agrees with sc:osc.
- **Thermal models (⟨2⟩3 and "Temperature").**
  - Dilute-defect gas: I re-derived n_p, n_h from the Legendre transform. The barriers are η(μ₊ − x) and η(x − μ₋). At n = n_*, each density is √(g_p g_h) e^{−Δ_c/2kT}, the shift is (kT/2η) ln(g_h/g_p), and ∂n/∂x = η²(n_p + n_h)/kT. All correct.
  - Rigid DOS: the kernel (4kT)⁻¹ sech²(s/2kT) = −∂f/∂E is right, and the midgap factor is e^{−Δ_μ/2kT}.
  - The author's script gives the two factors as 1.93e−3 (rigid) and 0.1245 (e/3 defects) at kT = 0.01 and Δ_μ = 0.125. I reproduced both.
- **Thomas–Fermi response (⟨1⟩4).** δn = −U/(K+V) and W = KU/(K+V) are correct. So are q_TF = e²χ/(2ε_b) = 2/a_B* and the dielectric factor 1 + q_TF F/q. The table slope is K/(2πℓ²).
- **Strip (⟨1⟩5).**
  - Analytic check: h(z) = √(z²−a²) − z has boundary values Re h = m/g and Im h = √(a²−x²)·1_{|x|<a}, which gives W′ = −C𝓗m = −Cg√(a²−x²). The branch and signs are right, and W decreases from λ−μ₋ to λ−μ₊ across the strip.
  - Δ_μ = Cgπa²/2, so w² = 8(ε₋+ε₊)Δ_μ/(πe²g): 16ε_bΔ_μ/(πe²|g|) for a buried sheet and 8ε_bΔ_μ/(πe²|g|) for the one-sided limit.
  - Numerical check: `scratch/review-xv-deriv-screening/strip_check.py` applies the FFT multiplier C/|k| to m on a periodic 1D box (a = 3, g = 0.7). Pointwise, W′ matches the exact form to ≤ 0.75% of Cga. The integrated drop converges to −Cgπa²/2 like 1/L (error 0.188 at L = 4000, 0.047 at L = 16000).
  - **CSG, read from the local scan `refs/chklovskii-1992-edge/paper.pdf`, pp. 4029–4030.** Eq. (19) puts the full 4πe(n−n_L)/ε on one side of the sheet. Eq. (20) gives a₁² = 2εħω_c/(π²e² dn/dx). With e²/ε → e²/(4πε_b), this becomes 8ε_bΔ/(πe²g), the node's one-sided coefficient exactly (script ratio 1.000). Eq. (19′) halves the slope for a deeply buried sheet, and CSG state that this makes a_k larger by 2^{1/2}, which doubles w². That gives the buried coefficient, so **the buried coefficient is twice the one-sided CSG one**, as the node says.
  - Pikus–Efros (1993), Sec. II A, after Eq. (4), say their strip is √2 wider than CSG Eq. (20) because of the boundary conditions. This is consistent.
  - th-screening's l² = 4Δ_μ/(π²b|∇N|) with b = e²/(4πε_b) equals 16ε_bΔ_μ/(πe²|∇N|), the same formula.
  - Coulomb-unit forms check: (w/ℓ)² = (4/π²)(Δ_μ/E_C)/(gℓ³) = (8/π)(Δ_μ/E_C)/g_ν. For the dis-screening test (δ = 0.3, L = 1000, Δ = 0.02 and 0.05) these give 2b = 5.198 ℓ and 8.219 ℓ.
- **Comparison claims about the code**, spot-checked in the current source:
  - io.jl amplitude −(2π/q)e^{−qd}·ff;
  - run_bscan.jl (b/(b+q))³ for the demo, and fh_b = 0.20 hard-coded in the imported branch;
  - the rounded-normal Poisson sampler for λ > 500;
  - solver.jl strict c < W_min, documented as sufficient;
  - analysis.jl default `criterion=:filling`;
  - energyfunction.jl documenting the table jump as Δ_μ (not Δ_c), and `jumps` returning the field `jump`;
  - the thermal_smooth interpolation comment using the w-spacing (an error in its units, as the node says).
  All are as stated.
- **Author's scripts.**
  - `scratch/xv-deriv-screening/check_comparison.jl` passes 20/20 on the current code (`bin/light`, 2 threads).
  - The two-cell mask counterexample is confirmed. The unique filling is (1/4, 3/4) with λ = 0 and λ − W = (0, 1/8). The chemical mask marks both cells and wraps; the filling mask marks neither.
  - Linear certificate: fixed-point residual 3.20e−15, modelled distance bound 4.53e−11.
- **dis-screening suite:** 99/99 pass now; see item 1 above.
- **Scope:** the node matches its dag.md row ("independent re-derivation of the screening functional (not a review)"). It makes no claim beyond the local model and says so in its closing remark.
