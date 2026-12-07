# Review of xv-ed-torus-b — round 1
Reviewer: Claude Opus 5.5
Verdict: FIX NEEDED

The solver is correct as far as I can test it. I checked it against direct quadrature of periodised LLL
orbitals, including the wrapped transfer, and I reproduced four table rows and the point-charge
coefficients exactly. The fit and comparison layer has two problems. First, it ignores the
aliasing hazard that `th-gaps` step ⟨2⟩6 names explicitly. Second, the headline 2/5 "disagreement
outside the torus fit envelope" depends on the two smallest sizes, both strongly aliased. That
claim is already in `xv.md`, so it is stronger than the data.

## Major issues

1. **Aliased sizes drive the fits, and the 2/5 "outside the envelope" claim depends on them.**
   (Node §Results/extrapolations, §Independent comparisons, §Unresolved; `extrapolate.py`; the `xv.md`
   charge-gap row.) At fixed flux, the N±1 sectors of several parents sit exactly at other incompressible
   fillings. The CSVs show this directly:
   - **2/5, N=6, M=15:** the N−1 sector is the 1/3 Laughlin cell (5/15). `pair_minus` = −1.058836954
     is identical to `pair_parent` of 1/3 N=5. Its Δ_μ/D = −0.00562 is the only negative 2/5 point.
   - **2/5, N=4, M=10:** the N+1 sector is ν=1/2 (5/10).
   - **1/3, N=5, M=15:** the N+1 sector is the 2/5 cell (6/15). `pair_plus` = −1.406628735 is
     identical to `pair_parent` of 2/5 N=6. This explains the dip at 0.00551 between 0.01817 and 0.01947.
   - **1/3, N=3, M=9:** the neighbours are 4/9 and 2/9.

   `th-gaps` ⟨2⟩6 warns: "A competing fraction can share (N,F) (aliasing)". The node never mentions
   it, and the sensitivity envelope never varies which sizes are admitted on that basis.

   My refits use the node's own fixed point coefficient plus a free 1/N term (script
   `scratch/review-xv-ed-torus-b/pointmodel.py`):
   - **2/5:** N=4,6,8,10 gives 0.0165 (the node's central value). Dropping N=4 (6,8,10) gives 0.0344
     (rms residual 1e−4; the node's own CSV row). The two unaliased sizes N=8,10 give 0.0334. Morf's
     0.0500 is then 0.016 E_C away, inside the node's own ±0.021 envelope. The statement "falls below
     Morf … by 0.03346 E_C, outside the tested torus fit envelope" therefore rests on N=4, whose N+1
     sector is half filling.
   - **1/3:** dropping N=3 and N=5 (4,6,7,8) gives 0.0636, and 6,7,8 gives 0.0723. The central value
     0.0806 also depends on aliased points.

   **Fix:**
   - Tabulate (N±1)/M for every parent and flag the sizes where a neighbour is a known incompressible
     or CFL filling.
   - Add fits that exclude flagged sizes to the sensitivity envelope.
   - Rewrite the 2/5 finding. The honest statement is that, at N≤10 with two of four sizes aliased,
     the torus fixed-flux route does not resolve the 2/5 charge gap. It neither agrees with nor
     contradicts 0.050.
   - Propose the matching correction of the `xv.md` row to the orchestrator.

2. **The fixed-flux estimator's defect-separation hypothesis (G2) is unexamined. Without that, the
   Δ_c column, the point correction and the "likely cause" discussion are unsupported.**
   - Adding or removing one electron at fixed flux creates D like-charge defects: 3 in 24 flux
     quanta at 1/3 N=8, and 5 in 25 flux quanta at 2/5 N=10. That is about 5 ℓ_B² per 2/5 defect,
     comparable to a 2/5 quasiparticle core.
   - The point-charge correction is the leading term of `th-gaps` Eq. thgaps-ewald, and it is
     consistent with the per-sector matched background (I re-derived [D·M₁+2ΣG]/D³·√ν and reproduced
     the coefficients). It is valid only under G2, yet it is larger than the quantity it corrects.
     At 1/3 N=8 the raw value is 0.0250 and the correction is +0.0594.
   - The node calls the model "a finite-size model" but gives no check of separation against core
     size. The 2/5 discrepancy is called "unresolved" without naming the obvious candidates: aliasing
     (issue 1) and the D=5 defect density.

   **Fix:**
   - State in §Unresolved that G2 is untested at these sizes and that 2/5 at fixed flux packs five
     defects into ≤25 flux quanta.
   - Name aliasing and defect overlap as the leading candidate causes.
   - Label the Δ_c column "fit intercept under G1–G3 and the point model", not a charge-gap estimate.
   - Recommended, not required: `th-gaps` ⟨2⟩4/⟨1⟩4 gives a second torus estimator. That is the
     fixed-N flux second difference with divisor p, which creates only p=2 defects per side at 2/5
     instead of 5. It is cheap with this code and would directly test the defect-density explanation.

## Minor issues and nits

- **1/3 comparison wording.** "Within the torus fit sensitivity" (±0.356) is true but carries no
  information. Say explicitly that the 1/3 comparison does not discriminate. Even the two-parameter
  band, 0.037, is about the size of the aliasing-excluded shift.
- **`scan.py` hard-codes two columns.** It writes `com_width = 0.0` and `com_multiplicity =
  denominator` without computing them. Either compute them (the full-zone solve is cheap at small
  N), or rename the columns or comment them as "by symmetry".
- **Neutral-gap rule.** The rule returns zero when the ground state lies at a K_x label with
  2K_x≠g, because `spectrum` duplicates the energy for (K_x, g−K_x). The node notes this. Add an
  assertion in `triplet` that the reduced ground level is unique, so that a silent zero gap cannot
  enter a CSV. All present ground states are unique; see Checked.
- **Thickness comparison.** The Gaussian-vs-square comparison at matched RMS width is correctly
  labelled as not same-form-factor. Keep it out of any "agree" statement.
- **Provenance.** `git_head` values in the run CSVs (75ff7dd, 9ed38b0) predate the commit that
  added the code. This is fine as provenance only if the code was unchanged. State that, or re-stamp.

## Checked

- **Test suite.** `bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B -m pytest -p
  no:cacheprovider -q test/xv-ed-torus-b`: **18 passed in 11.8 s.** The tests test physics:
  - V₁ zero modes, 3 at 1/3 for N=3,4, and V₁+V₃ zero modes, 5 at 1/5;
  - a two-particle tensor-product reference built from clock and shift matrices (LL0–2; point, SQ, FH);
  - a signed-permutation trace count of sector dimensions;
  - CM-partner equality across K_y→K_y+N;
  - the full particle–hole spectrum with its analytic constant shift;
  - aspect inversion;
  - the square Epstein constant 4ζ(1/2)β(1/2);
  - SQ/FH form factors against direct double integrals.
- **Wrapped matrix element, independently.** `scratch/review-xv-ed-torus-b/direct_orbitals.py`
  builds the `th-pseudopotentials` ⟨1⟩1 orbitals φ_j on a 160² grid (images |h|≤6). It computes
  ⟨a|e^{iq·r}|c⟩ by quadrature and W_{ab;cd} = A⁻¹Σ_{q≠0}(2π/q)ρ_ac(q)ρ_bd(−q), then builds the
  Fock Hamiltonian with its own sign bookkeeping.
  - M=5, aspect 1.3, θ=(0,0.47), wrapped transfer (0,2)→(3,4): code −0.014539106194903, direct
    −0.014539106194905. The full two-body matrix in every K_y agrees to 3.6e−15.
  - Many-body full-zone spectra agree to ≤6e−15 for: (N,M)=(3,9), aspect 1.2, twists (0.9,−0.3);
    (4,10), aspect 0.8; and (3,8), twists (2.0,1.1).
  - The canonical-label wrapped-sign error found in the sibling node is absent here.
- **Table rows reproduced** (`scratch/review-xv-ed-torus-b/rows.py`, under `bin/light`). All agree
  to every printed digit:

  | Row | E₀/N | Δ_n | Δ_μ | Δ_μ/D |
  |---|---:|---:|---:|---:|
  | 1/3 N=8 square point | −0.411325230 | 0.060265584 | 0.075134505 | 0.025044835 |
  | 1/3 N=7 w=1 | −0.379173944 | 0.060345587 | | 0.021952081 |
  | 2/5 N=8 point | −0.434297140 | 0.023002597 | | 0.000372707 |
  | 2/5 N=10 point | −0.433950030 | 0.035451308 | 0.020207726 | 0.004041545 |

- **Sectors and degeneracy.**
  - Reduced spectra have a unique ground level: (K_x,K_y)=(4,4) for 1/3 N=8, (0,0) for 2/5
    N=6,8,10.
  - D=M/gcd(N,M) equals 3 and 5, matching the topological degeneracy. The neutral gap therefore
    removes exactly one CM multiplet.
  - The first excitations are physical, not CM partners: 2/5 N=8 at (2,2), 0.023003 (a single
    inversion-symmetric state); 2/5 N=10 at (2,2)/(3,2)/…, 0.035451.
  - No ground state lies in an unexpected sector, so a wrong D or sector is not the 2/5 cause.
- **Point-charge coefficient, independently.**
  - Own Ewald G with a different α and a Nelder–Mead minimisation gives −0.168131 (1/3), −0.088020
    (2/5) and −0.062239 (1/5). The node uses −0.1681, −0.0880 and −0.0622, and the result is
    α-independent.
  - The formula [D·M₁+2Σ_{i<j}G]/D³·√ν/√N follows from `th-gaps` Eq. thgaps-ewald with q_i=1/D on
    both sides, divided by D and scaled to cell area 2πM.
  - The sign and use are consistent with independently neutralised N' sectors.
- **Δ_μ equals the pair second difference.** Reading `scan.triplet`, the N'·M_F/2 term cancels
  exactly. The 2/3 rows are the particle–hole conjugate of 1/3, with the shift linear in N, so they
  are not an independent route. The node says so.
- **No feeding.** `extrapolate.py` reads only the run CSVs. `ground-truth/` is read only in
  `compare_sphere.py`, which reads the frozen `extrapolations.csv`.
- **Comparison numbers spot-checked** against `comparisons.csv`: 0.08062 vs 0.10139 and 0.10157;
  2/5 0.01654 vs 0.0500; N=8 corrected 0.084488 vs 0.112708.
- **Width convention.** w is the full well width with ρ_z = (2/w)sin²(πz/w), matching the
  dictionary F(q). The test integrates exactly this density.
