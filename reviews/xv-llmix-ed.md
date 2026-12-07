# Review of xv-llmix-ed — round 1
Reviewer: Claude Opus 5.5
Verdict: ACCEPT

The numbers I checked are right, and I found no confident wrong claim. I rebuilt the direct multi-LL
sphere Hamiltonian from scratch with no shared code and no 3j/6j algebra, and it reproduces the
node's slopes and finite-κ energies to 1e−12–1e−9. The 2/3 gap-slope reversal under the planar map
is a real finite-size (curvature) effect in the three-body coefficients at 2Q=6. It is not a
particle–hole error or a code error: the node's sphere coefficients extrapolate in 1/(2Q) onto
th-llmixing's planar coefficients in all nine channels. The remaining issues are about wording and
presentation only.

## Major issues

None.

## Minor issues and nits

1. **Say what the 2/3 reversal is, and state the th-llmixing cross-check the node already
   contains.** (Results, "Planar-mapped minus sphere"; Reproduction, curvature paragraph.) The node
   says only that "the map changes the magnitudes strongly at 2Q=6". It should say that the cause is
   the 2Q=6 curvature of the three-body coefficients, made larger at 2/3. Evidence:
   (a) The two-body parts give identical gap slopes for the conjugate pair (−0.021908674, also
   −0.024214593 with planar D). The whole difference is three-body.
   (b) For the 4-electron L=0 ground state, every triple has L=3 (relative m=6). So the three-body
   ground slope per particle is exactly W₆. The CSVs confirm this: sphere +0.0057195 = curvature.csv
   W₆(2Q=6), and planar-mapped −0.0106812 = planar W₆. At 2Q=6 the sphere W₃, W₆ are even of
   opposite sign to the planar ones (+0.00259 vs −0.01810; +0.00572 vs −0.01068).
   (c) Fitting the node's own curvature.csv with a cubic in 1/(2Q) through 2Q=12…96 gives the
   th-llmixing planar value within 1.2e−6 in all nine channels (D₁, D₃, D₅, W₃, W₅, W₆, W₇, W₈, and
   both W₉ eigenvalues; table under Checked).
   (c) is the actual comparison with th-llmixing that the dag row asks for. It is a different
   geometry, different code and different author from th-llmixing, so it should be stated in the
   node, and xv.md row 21 can cite it. The W₈ paragraph already does this for one channel.
   At 2/3 the three-body term acts on all four triples. For the holes this is a hole three-body term
   plus an induced two-body term, which is why the 2/3 gap is more sensitive to W than the 1/3 gap.
   **Suggested xv.md wording for row 38:** "planar coefficients applied at 2Q=6 reverse the 2/3 gap
   slope (+0.0277 vs −0.0015). This is a finite-size curvature effect in W (the sphere W at 2Q=6
   differs in sign from planar for m=3, 6), not an error. Sphere coefficients extrapolate to the
   th-llmixing planar values within ~1e−6." Also, the κ=0.75 2/3 gap residual (+0.0009) is after
   reordering to the L=3 branch; the fixed L=2 branch gives −0.0057. Row 21's parenthesis "LL1
   discrepancies open" sits next to an LLL (m=0, opposite-spin) number. The m=0 pair is one of
   th-llmixing's LLL exceptions (th-llmixing l.216). It does not enter the polarised 1/3 and 2/3
   calculation.
2. **The plot is in an ignored path.** `[plot](../scratch/xv-llmix-ed/residuals.png)` is covered by
   `.gitignore:/scratch/`, so the link breaks for anyone else. Move it to `runs/xv-llmix-ed/` and
   record it in provenance.
3. **References.** Wooten–Macek is linked to arXiv, not to the local copy
   `refs/wooten-2014-sphere-1408.5379`. I checked the local PDF: Eq. (2) is
   H₀ = ħω_c[l(l+1)−Q²]/(2Q), Eqs. (4)–(5) are the 1/√Q Legendre expansion, and Eq. (9) is the
   coupled 6j matrix element. These match the code. Cite the local path. Peterson–Nayak Table I
   (−0.3422 for δV₀, −0.0016 for δV₆) and Table II (−0.0047 for W₈) match the local
   `refs/peterson-2013-…/paper.pdf`.
4. **Tests.** Three of the six tests are code against code: the normal-ordering kernel against the
   product-basis sum, the enclosure against n_max+1, and the PT/direct agreement. They are good
   consistency tests. The physics anchors are the analytic LLL pseudopotentials, the filled-shell
   energy, the PH shift and the exact all-LL two-particle solution at 2Q=1. The 2Q=1 test only
   covers L=0 with both electrons in the same LL. Inter-LL elements with different LLs for the two
   electrons were checked only between the author's two formulations, until this review. Consider
   adding a quadrature test of one density tensor with distinct LLs, in the style of
   `scratch/review-xv-llmix-ed/indep.py`.
5. **Scope.** The scope to one size is honest. Unresolved says "no thermodynamic extrapolation", and
   the crossing table is labelled a grid criterion. The xv.md "second model wanted" note should also
   say "second size wanted". All energy and gap slopes, and all margin crossings, are 2Q=6 numbers.
6. Nit: the stated test time is 11.30 s. I measured 15.9 s on a loaded machine. Fine.

## Checked

- **Tests**: `bin/light -- .venv/bin/python -B -m pytest -q -p no:cacheprovider test/xv-llmix-ed`
  gave 6 passed in 15.90 s.
- **Independent direct multi-LL ED** (`scratch/review-xv-llmix-ed/indep.py`, my own code; it
  imports nothing from src/):
  - Orbitals are built numerically as e^{imφ} d^l_{m,Q}(θ), with d from expm(−iβJ_y) (orthonormality
    error 3e−14).
  - Coulomb is (1/R)Σ_k P_k(cosγ), R=√Q, through ordinary Y_kh. θ integrals use 160-point
    Gauss–Legendre.
  - Kinetic energy is n+n(n+1)/(2Q). I derived it as [(Q+n)(Q+n+1)−Q²]/(2Q) − ½, and it agrees with
    Wooten–Macek Eq. (2).
  - My own Fock-space code at L_z=0 computes slope = −⟨ψ|V Q K⁻¹ Q V|ψ⟩.

  | n_max | 1/3 ground/N | 1/3 gap | 2/3 ground/N | 2/3 gap |
  |---|---|---|---|---|
  | 1 | −0.000519639193 | −0.015222543624 | −0.006345065506 | +0.004980742908 |
  | 2 | −0.000657271008 | −0.017915212225 | −0.007101984207 | −0.000654391139 |
  | 3 | −0.000669737929 | −0.018518806332 | −0.007392857108 | −0.001103501663 |

  These equal the node's perturbative-slopes.csv to all printed digits. They match direct-slopes.csv
  to ≤2.4e−9, the finite-difference error of the direct route.

  Bare values: E₀/N = −0.503779606 (1/3) and −0.550097722 (2/3), Δ₀ = 0.118991576 for both.

  At κ=0.75 and n_max=3, my direct energies are E/N = −0.50426697, Δ = 0.10636262 (1/3) and
  E/N = −0.55501555, Δ = 0.11217908 (2/3, L=3 branch). These equal direct-nmax-3.csv.

  So the 2.4e−9 matched-cutoff agreement is genuine. The node's PT (coupled 6j vertex, Wooten–Macek
  Eq. (9)) and its direct ED (product-basis density tensors) differ in formulation. A third
  construction with no Racah algebra agrees with both.
- **High-LL convergence**: the 1/3 gap slope moves −0.0187422 (n_max=4) → −0.0188855 (6) →
  −0.0189483 (12) → −0.0189561 (24) → −0.0189568 (48). Successive changes fall about 10× per
  doubling, so the remainder after 48 is ≈8e−8, inside the stated bound of 1.3e−7.
- **Tail-bound logic**: the per-channel omitted norm ⟨V²⟩ − Σ|V|² is divided by the minimum omitted
  kinetic energy. For n_max ≥ 2Q−1 the triangle rule leaves only two-electron promotions, so the
  pair terms are orthogonal. The V² Legendre coefficients −(2k+1)H_k/(2R²) follow from
  ∫(P_k−1)/(1−u)du = −2H_k with r² = 2R²(1−u). The contact term vanishes on antisymmetric pairs.
  Positivity of the closure is checked in code. Sound.
- **Finite-κ enclosure**: V ≥ C(N,2)/(2R) pointwise because chord ≤ 2R. θ and the floor exclude the
  background consistently (`bound_operator`: shift = C(n,2)/(2R) − θ, with θ from the matrix without
  background). The Feshbach/operator-monotone argument holds for x ≤ θ = λ₂(A), and interlacing
  gives λ₂ ≤ θ. The test confirms the enclosure numerically.
- **Level reordering**: the direct 2/3 gap state is L=3 at κ=0.75 (my run and the CSV). This is
  consistent with the stated crossing between 0.25 and 0.30.
- **Three-body is finite**: a single promotion (0,0)→(0,n) at pair angular momentum L needs n ≤ L ≤
  2Q−1. So W with top = 2Q−1 is exact, and the zero tail in curvature.csv is correct.
- **Curvature extrapolation** (cubic fit in 1/(2Q) on 2Q=12–96 from runs/xv-llmix-ed/curvature.csv,
  against planar-coefficients.csv exported from the accepted th-llmixing Julia code):

  | Channel | Fit | Planar |
  |---|---|---|
  | D₁ | −0.0327623 | −0.0327633 |
  | D₃ | −0.0055334 | −0.0055335 |
  | D₅ | −0.0021797 | −0.0021798 |
  | W₃ | −0.0181012 | −0.0181012 |
  | W₅ | 0.0032648 | 0.0032649 |
  | W₆ | −0.0106810 | −0.0106812 |
  | W₇ | 0.0059447 | 0.0059451 |
  | W₈ | −0.0047727 | −0.0047729 |
  | W₉ eigenvalue 0 | −0.0049002 | −0.0049010 |
  | W₉ eigenvalue 1 | 0.0052727 | 0.0052739 |

  This also confirms that the planar map m = 3Q−L (triples) and m = 2Q−L (pairs) is consistent with
  how the sphere coefficients approach the plane.
- **GaAs κ**: from data/materials/gaas.toml (ε=12.35, m*=0.067 m_e, CODATA constants), κ(10 T) =
  0.8317438452 and κ(12.407 T) = 0.74672. These agree with gt-materials.md l.34 ("κ=0.8317") and with
  th-model's 0.747.
- **LLL singlet**: Σ_{d≥1}(π/4)[(1/2)_d/d!]²/d = −0.34565490195 (mpmath), using th-llmixing LM.8,
  u₀₀(d) = √π(1/2)_d/(2d!). PN Table I prints δV₀ = −0.3422 and δV₆ = −0.0016, and Table II prints
  W₈ = −0.0047 (all checked in the local PDF). The node reports these as open discrepancies inherited
  from th-llmixing, which is the right strength.
- **Check, never feed**: no src/ file reads ground-truth/. Planar coefficients come from the accepted
  th-llmixing code; PN numbers appear only in the text.
