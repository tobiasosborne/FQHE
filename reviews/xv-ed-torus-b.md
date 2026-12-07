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

# Round 2
Reviewer: Claude Opus 5.5
Verdict: **ACCEPT** (final round; the minors below are fixed without another review)

Both round-1 majors are resolved. The aliasing audit is implemented, applied consistently, and
reproduces. The fixed-N estimator with divisor p is correct: I checked it against an independent
construction. The 2/5 discrepancy claim is withdrawn, G2 is stated as unverified, and the 2/5 gap is
stated as unresolved. One wording issue remains. The 1/3 fixed-N intercept 0.09917 is quoted more
precisely than its three-size, one-shape support allows; see minor 1.

## Checked

- **Test suite.** `bin/light -- env PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 .venv/bin/python -B -m pytest
  -p no:cacheprovider -q test/xv-ed-torus-b`: **21 passed in 11.5 s**
  (`scratch/review-xv-ed-torus-b/pytest-r2.log`). `torus.py` is unchanged since `98162c0`. The new tests
  cover:
  - the N=2 full-zone fixed-N jump;
  - the single-defect self-image;
  - both neighbour screens;
  - particle–hole aliasing;
  - the degenerate-ground-level guard.
- **Alias screen.**
  - **Method.** A neighbour is flagged when (N′,M′) reduces exactly to a catalogue fraction. The
    catalogue is the round-1 list plus Pan et al.'s weak states plus all particle–hole conjugates.
  - **Recomputation** (`scratch/review-xv-ed-torus-b/refits_r2.py`). I recomputed every flag for both
    estimators from (N,M) and the catalogue. Zero mismatches against `estimator_comparison.csv`.
  - **Fixed flux, square point layer.** Flagged sizes by filling:
    - 1/3: N=3 (2/9, 4/9), 4 (1/4), 5 (2/5), 7 (2/7) and 8 (3/8). Only N=6 is left.
    - 2/5: N=4 (3/10, 1/2) and 6 (1/3). N=8 and 10 are left.
    - 1/5: N=2 (3/10) and 4 (1/4). N=2 is also below the three-particle floor.
    - 2/3: the conjugates of the 1/3 flags.
  - **Fixed N.**
    - 1/3: N=3, 4 and 6 are flagged.
    - 2/5: N=4 (4/9), 6 (3/7, 3/8) and 10 are flagged. N=10 is flagged because 10/26 = 5/13 exactly.
  - **The 5/13 flag at N=10 is a genuine commensurability.** Its weight is low: 5/13 is a weak
    CF-of-CF state, and the N=10 fixed-N point is not anomalous. Its raw value is 0.01938 against 0.01578
    at N=8; after the point subtraction they are 0.03699 and 0.03548. "Possible alias" is the right
    wording. I did not test whether the 26-flux ground state is a 5/13 liquid.
  - **Assessment.** The screen is systematic in the sense of a fixed, stated catalogue with an exact
    test. It is conservative: weak states such as 2/7 and 3/8 count as much as 1/3, which is why the 1/3
    fixed-flux fit disappears. It is not exhaustive. The unflagged neighbour 1/6 (1/5 N=6) and the
    even-denominator 5/12 (1/3 N=4; 2/5 fixed-N N=10) are borderline. See minor 3.
- **2/5 refit.** The point-subtracted N=8 and 10 values (0.031492 and 0.031876) give an intercept plus
  1/N fit of **0.03341 E_C**, as reported. This matches my round-1 0.0334.
- **Fixed-N estimator, independently.** `scratch/review-xv-ed-torus-b/fixedn_direct.py`
  - **Construction.** I took 1/3 with N=3 at M=8, 9 and 10. Pair energies come from my
    direct-quadrature orbitals and Fock Hamiltonian (round 1). Madelung constants come from my own
    Ewald sum, which is α-independent to 2e−16, with E = E_pair + N ξ_M/2.
  - **Results.** Pair energies agree to ≤4e−15 and Madelung constants to ≤2e−16. The jump is
    J_F/p = 0.041923669399, identical to the CSV to all 12 digits.
  - **Point subtraction.** With an independent Ewald and Nelder–Mead minimisation:
    - p=2 defects of charge 1/5 per side at M=19 and 21 give −0.019700, as in the CSV;
    - one defect of charge 1/3 at M=23 and 25 gives −0.035313, as in the CSV.

    The formula S_p·⟨M±^(−1/2)⟩/(p·D²) is correct. `_point_image_sum` returns the energy of both
    unit cells, so the factor of 2 is accounted for.
  - **Rerun.** I reran `scan.flux_triplet` for 2/5, N=8 (8 s, residual 4e−11). It gives
    J_F/p = 0.015780786566, identical to the CSV. After point subtraction this is **0.035481**. The
    five-defect fixed-flux value at the same N is **0.031492**. The node's 0.03548 and 0.03149 are
    correctly rounded (0.03549 in the brief is a rounding slip).
- **Every derived number in §Fixed-N and §Independent comparisons checks:**
  - the corrections +0.02783 and +0.01761, and the "almost seven times" ratio;
  - the differences 0.00399 and 0.00512;
  - 12 and 13 flux quanta per defect at N=10;
  - Morf differences of 0.01659 and 0.00696;
  - 0.04304 and 0.04985 for the review-catalogue fixed-N fit.
- **Conclusions are honest.**
  - The earlier "outside the envelope" 2/5 claim is withdrawn explicitly.
  - G2 is called unverified. The two-defect comparison is described only as a sensitivity test, and
    the node notes that changing the flux also changes density and geometry.
  - The 2/5 gap is stated as unresolved.
  - The statement that the full screen leaves one fixed-flux size at 1/3 is correct: only N=6
    survives. It is handled correctly: no fit is reported, and the 0.06364 and 0.07227 rows are
    labelled "round-one examples only".
  - The Δ_c column is relabelled as a fit intercept under G1–G3 and the point model.
- **Round-1 minors.**
  - **1/3 wording.** Now "cannot discriminate".
  - **COM columns.** Commented as exact by translation symmetry. com_multiplicity = D = M/gcd(N,M)
    for parent cells, and the width is zero by symmetry.
  - **Neutral-gap guard.** `triplet` now raises when the reduced ground level is not unique, so no
    silent zero gap can enter a CSV.
  - **Thickness.** The matched-RMS comparison is labelled "different form factors" and is not called
    agreement.
  - **Provenance.** Stated: old stamps predate `98162c0` and the solver is unchanged; new stamps are
    checkout bases for working-tree code.

## Minor issues (fix without another review)

1. **The 1/3 fixed-N 0.09917 needs its real support stated** in the node and in the suggested `xv.md`
   text. The orchestrator's `xv.md` row already carries the bare number next to "sphere fits
   0.1014–0.1016".
   - **Support.** The fit rests on three sizes (N=5, 7, 8), one shape (square), point layer only,
     with one residual degree of freedom. Its sensitivity of 0.0029 is a model spread only: with three
     sizes no shorter window is tried.
   - **Window spread is larger** (`refits_r2.py`):
     - 7, 8 gives 0.0888;
     - 6, 7, 8 gives 0.0988;
     - 4–8 gives 0.1051;
     - all of 3–8 gives 0.0996.
   - **What the data support.** The point-subtracted finite-N values are flat at 0.094–0.100 for
     N=3–8, which is genuine support for a value near 0.10. They support "within about 0.01 of the
     sphere fits" on one shape, not "within 0.0024".
   - **Point correction.** It is +0.035 at N=8, about 36 % of the result, although the free 1/√N fit
     (0.09904) shows the model dependence is small.
   - **Fix.** State the size count, the shape and the window spread wherever 0.09917 appears.
2. **The 2/5 fixed-flux sensitivity of 0.00171 is a two-point model spread with zero degrees of
   freedom.**
   - The node says so in prose, but the table column invites reading it as an error bar. Read that
     way, Morf's 0.0500 would look about 10σ away.
   - **Fix.** Add a footnote to the table: "not an uncertainty; two-size fits".
   - The comparison text correctly falls back on the original ±0.021.
3. **The catalogue is a stated judgment, not an exhaustive screen.**
   - Add one sentence naming the unflagged borderline neighbours: 1/6 at 1/5 N=6, and 5/12 at 1/3
     N=4 and at 2/5 fixed-N N=10.
   - Say that commensurability flags a possible competitor rather than demonstrating one. Only the 2/5
     N=6 → 1/3 case was demonstrated in round 1, by identical energies.
4. **For the orchestrator, not the author: the `xv.md` charge-gap row still opens with the superseded
   round-1 numbers.** These are "1/3: 0.0806 ± 0.356 … 2/5: 0.0165 ± 0.021 … 1.6 standard errors".
   Mark them as superseded, or remove them, so the row does not carry two incompatible 2/5 headlines.
   Add the support from minor 1 to the 0.09917 clause.
