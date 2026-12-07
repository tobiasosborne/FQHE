# Review of cl-ed-sphere-b — round 1
Reviewer: GPT-6.2 Sol
Verdict: FIX NEEDED

## Major issues

1. **Angular-momentum labels fail in degenerate spectra.** The ladder-norm formula gives the correct
   expectation of \(L^2\), but an eigenvector of \(H\) can mix different \(L\) values at the same energy.
   In the exact two-quasihole \(V_1\) problem at \((N,2Q)=(4,11)\), I found three zero modes within
   \(10^{-15}V_1\). Two Laughlin holes at this size form the symmetric product of two \(L=2\) multiplets,
   which contains \(L=0,2,4\). Directly diagonalising \(L^2\) in the numerical zero-mode space confirms
   that decomposition. The current code returned raw labels \(1.495585,3.693696,1.776083\) and rounded
   them to \(1.5,3.5,2\), including two impossible half-integers in the \(L_z=0\) sector. This is
   separate from the corrected half-integer rounding on the Coulomb rows. Resolve \(L^2\) within
   degenerate energy eigenspaces or solve in fixed \(L\) blocks. Check the joint-eigenvector residual,
   including when a degeneracy meets the eigensolver cutoff, and add this exact zero-mode spectrum as a
   regression. The explicit `twoM` argument also silently floors a parity mismatch. For \((5,13)\),
   `twoM=0` returns determinants with actual \(2L_z=-1\) and reports \(2L_z=0\). Reject incompatible
   sectors before computing their labels.
   [Basis and labels](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/sphere_ed.py:144) ·
   [Degeneracy reproducer](/home/tobias/Projects/FQHE/scratch/review-cl-ed-sphere-b/edge_cases.py)

2. **The written pseudopotential formula produces different numbers.** At \(Q=L=m=1\), the stated
   squared-Jacobi-polynomial integral gives \(20/21=0.95238095\ E_C\). The implementation and Fano Eq.
   (25) give \(0.7\ E_C\). The code sums the probability over the pair multiplet, fixes one particle at
   the pole, integrates the Coulomb-weighted finite polynomial with Gauss–Jacobi quadrature, and
   normalises analytically. Give that derivation in the node so the documented method can reproduce the
   table. [Node method](/home/tobias/Projects/FQHE/nodes/cl-ed-sphere-b.md:23) ·
   [Implemented integral](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/sphere_ed.py:33) ·
   [Fano et al., Eq. (25)](/home/tobias/Projects/FQHE/refs/fano-1986-configuration/paper.pdf)

3. **The Fano comparison overstates precision and omits the charged-sector comparison conventions.** The
   transcribed values match the local paper. Direct agreement to the last printed decimal fails in several
   cases. The \(1/3, N=5\) neutral gap is \(0.0931167695\) versus Table IV's \(0.09311\), the \(1/5,N=4\)
   gap is \(0.0190459173\) versus Table VIII's \(0.019044\), and the \(1/3,N=10\) ground-state
   \(\epsilon\) is \(-0.4328409711\) versus Table I's \(-0.432840\). Rounded per-particle inputs can
   account for the scale of the neutral-gap differences. Table IV itself prints \(0.118027\) at \(N=9\),
   while Tables II and III sum to \(0.118026\). The difference appears in the source tables. Report the
   residuals and the precision that was actually achieved. For Tables II and III, Fano's starting states
   in Eqs. (47)–(48) select \(L=N/2\) in \(|L_z|=N/2\) blocks. For example, at \(N=5\) the hole and
   particle blocks have dimensions 98 and 46, versus 102 and 49 in the Python minimum-\(|L_z|\) blocks.
   The corresponding Coulomb ground multiplets still match. State this selection, the interaction-only LLL
   energy convention, and the parent magnetic-length unit of the constant-radius charge estimator. Label
   the charged rows' `neutral_gap` values as in-sector excitations of a charged system, or omit them from
   that column. Reserve the dictionary's bulk \(\Delta_c\) for a thermodynamic limit.
   [Comparison claims](/home/tobias/Projects/FQHE/nodes/cl-ed-sphere-b.md:196) ·
   [Benchmark schema](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/benchmark.py:84) ·
   [Dictionary gap definitions](/home/tobias/Projects/FQHE/dictionary.tex:95) ·
   [Fano et al., Sec. IV and Tables I–IV and VIII](/home/tobias/Projects/FQHE/refs/fano-1986-configuration/paper.pdf)

## Minor issues and nits

- The test file exercises the \(V_1\) parent and one-flux-below sectors for \(N=4,5\). The node also
  reports \(N=6\), which I reproduced separately. Keep the distinction between automated tests and spot
  runs. The two-electron test checks the set of energies and the set of \(L\) separately. Pair the energy
  with its \(L\), use a genuinely independent finite-sphere target such as Eq. (25), and set `rtol=0` if
  claiming an absolute tolerance. The planar-limit test currently checks only \(2Q=120\).
  [Tests](/home/tobias/Projects/FQHE/test/cl-ed-sphere-b/test_sphere_ed.py:24)
- State and enforce the mask limit of 64 orbitals. At \(2Q=64\), the mask for orbital 64 is already zero
  and the compiled kernels use 64-entry occupation flags. Also handle or reject requests for the full
  spectrum of a sector above dimension 400 before sending `k >= dim` to sparse `eigsh`.
  [Mask representation](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/sphere_ed.py:174) ·
  [Sparse solver cutoff](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/sphere_ed.py:354)
- The benchmark and pseudopotential headers cite `6d84baa`, which predates the node's source files. The
  comparison and relabelling scripts are local ignored scratch files. Record the producing source revision
  or a content hash and keep the comparison scripts with the tracked validation code so the comparisons
  can be regenerated from a fresh checkout. The stated dimension range for the five rows omitted from the
  original Julia comparison is 30,441–360,002. In particular, \(N=9,2Q=23\) is inside the stated dimension
  cap of 48,417, and Fano offers no charged-sector benchmark at \(N=10\).
  [Run header](/home/tobias/Projects/FQHE/runs/cl-ed-sphere-b/benchmark.csv:2) ·
  [Coverage statement](/home/tobias/Projects/FQHE/nodes/cl-ed-sphere-b.md:224)

## Checked

- Read the dictionary, the DAG entry, the node, the spin-polarised Python and Julia paths, the test file
  and the four CSV outputs. The two production Python modules have no literature-data input. The Fano
  literals in pytest are assertion targets. The separate comparison script reads the ground-truth CSV
  after loading the benchmark.
  [Production driver](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/benchmark.py) ·
  [Literature test](/home/tobias/Projects/FQHE/test/cl-ed-sphere-b/test_sphere_ed.py:100) ·
  [Comparison script](/home/tobias/Projects/FQHE/scratch/cl-ed-sphere-b/compare_groundtruth.py)
- `env PYTHONDONTWRITEBYTECODE=1 bin/light -- .venv/bin/python -m pytest -p no:cacheprovider test/cl-ed-sphere-b`
  passed all eight tests in 9.85 s. Exact physics checks include the unique parent Laughlin zero mode,
  disappearance of the zero mode at one fewer flux, and a constant spectral shift under particle–hole
  conjugation. I also ran the production benchmark entry point with its output directed to review scratch.
  All eight selected \(N=4,5\) rows matched the committed rows field for field.
- `bin/light -- .venv/bin/python scratch/review-cl-ed-sphere-b/check.py` constructed determinants
  independently, built pair interactions using Fano Eq. (25) and the two-particle Casimir, and
  diagonalised the many-body Hamiltonian in fixed \(L\) blocks. It reproduced the first five energies and
  all five labels in nine small sectors to \(5.1\times10^{-11} E_C\). For \(\nu=1/3,N=4\), it found
  \(E_{0,\mathrm{int}}=1.8711384121\), \(\epsilon=-0.4750244385\) and \(\Delta_n=0.0935332080\) at
  excitation \(L=3\). In both \(N=5\) charged sectors the ground multiplet is \(L=5/2\). It also checked
  all 209 tabulated \(V_L\) against Eq. (25) to \(5.1\times10^{-13} E_C\).
  [Independent calculation](/home/tobias/Projects/FQHE/scratch/review-cl-ed-sphere-b/check.py) ·
  [Fano et al., publication record](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.34.2670)
- Counted all 33 determinant blocks independently from the coefficient of \(t^N x^{(2L_z+N\,2Q)/2}\) in
  \(\prod_i(1+t x^i)\). Every shifted flux, sector dimension and reported \(L\) parity and allowed
  multiplicity agrees. A minimal \(|L_z|\) block contains one state per copy of each allowed multiplet.
  The assembly's ordered fermion operators give the expected Slater signs. The six-row relabelling changed
  only the angular-momentum columns. The 28 saved Julia rows match their Python energies and labels at the
  CSV precision. Fresh Julia runs under `bin/light -m 3` reproduced the first five energies and labels at
  \((4,9)\), \((9,23)\), \((9,25)\) and \((10,26)\), with maximum raw \(L\) deviations below
  \(1.2\times10^{-15}\). For the two largest sectors I reused the draft Julia interaction terms and
  assembled the sparse matrix without triplet arrays. The first five levels at \((10,27)\) and
  \((10,28)\) matched all printed energies and labels, with \(\langle L^2\rangle\) within
  \(1.5\times10^{-14}\) of \(L(L+1)\). Those two runs took 78 s and 149 s and peaked at 1.3 GB and
  1.8 GB of RSS respectively. The saved comparison and these extra runs cover all 33 Coulomb rows.
  [Python output](/home/tobias/Projects/FQHE/runs/cl-ed-sphere-b/benchmark.csv) ·
  [Saved Julia comparison](/home/tobias/Projects/FQHE/runs/cl-ed-sphere-b/comparison_main.csv) ·
  [Large-sector check](/home/tobias/Projects/FQHE/scratch/review-cl-ed-sphere-b/compact_check.jl)
- The uniform \(+Ne\) background contributes \(-N^2/R\) from the electron–shell term and \(+N^2/(2R)\)
  from shell self-energy in the sector's Coulomb unit with \(R/\ell_B=\sqrt Q\). Dividing the
  background-neutralised total by \(N\) gives Fano's \(\epsilon\). A neutral excitation at fixed
  \((N,2Q)\) takes a **total** energy difference and the shell terms cancel. The Julia code's headline
  \(\epsilon\) uses an additional \(\sqrt{\nu\,2Q/N}\), correctly removed in the saved comparison.
  [Background implementation](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/sphere_ed.py:405) ·
  [Julia units](/home/tobias/Projects/FQHE/src/cl-ed-sphere/gaps.jl:13) ·
  [Fano et al., Sec. II after Eq. (22)](/home/tobias/Projects/FQHE/refs/fano-1986-configuration/paper.pdf)
- For \(1/3\), \(n_{\rm def}=2Q+3-3N\) is \(+1\) in the added-flux hole sector and \(-1\) in the
  removed-flux particle sector. At fixed \(R\), \(\sqrt{Q'/Q_0}\) converts an interaction energy in the
  charged sector's Coulomb unit to the parent's. Replacing \(+Ne\) by \((N\mp1/3)e\) changes the sum of
  electron–shell and shell self-energy terms by \(+1/(18\sqrt{Q_0})\) per charged sector in that parent
  unit. This removes the dictionary's compensating-charge contribution once per defect. The opposite LLL
  cyclotron shifts at fixed radius cancel in the pair sum. At \(N=4\) I obtained Fano hole and particle
  interaction formation energies \(0.0378208046\) and \(0.1046925226\), summing to \(0.1425133272\) in
  the parent unit and \(0.1234201617\) after conversion to the target-density unit of `th-gaps`. I
  reconstructed all 40 comparison values and verified the published exciton \(L\) in all ten compared rows
  of Tables IV and VIII. [Charge-gap prescription](/home/tobias/Projects/FQHE/nodes/th-gaps.tex:233) ·
  [Fano comparison data](/home/tobias/Projects/FQHE/runs/cl-ed-sphere-b/comparison_groundtruth.csv) ·
  [Fano et al., Eq. (48), Sec. IV and Tables II–IV and VIII](/home/tobias/Projects/FQHE/refs/fano-1986-configuration/paper.pdf)

# Round 2

**Final verdict — REJECT.** The angular-momentum fix still fails the joint-eigenpair and sparse cutoff requirements. The regenerated Coulomb row and the two other major revisions passed the checks below.

## Blocking findings

1. **The rotation can pair a vector and its L with the wrong energy.** `resolve_degenerate_L` groups near-degenerate energies, sorts the eigenvectors by the projected L², and leaves their energies in input order. It checks the L² residual alone. For two electrons at 2Q = 5, set V₀ = 8×10⁻⁸, V₂ = 4×10⁻⁸, and V₄ = 0. The exact pair energies are these pseudopotentials. With the default `deg_tol`, `spectrum` returns L = 0 at near-zero energy and L = 4 at 8×10⁻⁸. The largest ‖Hψ − Eψ‖ is 8×10⁻⁸ even though every L² residual is below 10⁻¹⁴. Preserve the energy and vector pairing through the rotation, resolve actual energy splittings, and check both residuals before returning. [Rotation and residual](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/sphere_ed.py:492) · [Reproducer](/home/tobias/Projects/FQHE/scratch/review-cl-ed-sphere-b/round2_check.py)

2. **The sparse extension can miss members of the cutoff group.** The retry checks only the last two fetched Ritz values. ARPACK can return only part of a degenerate space and already show higher energies at the fetch boundary. For V₁ at (N, 2Q) = (6, 19), a `k=2` call raised the truncated-eigenspace error. The four-hole sector has 18 exact zero modes at Lz = 0 by counting the symmetric product of four spin-3 holes. With deterministic Lanczos starts (seed 2 in the reproducer’s `trace` mode), the final fetch returned 17 of 18 zero modes among 30 Ritz pairs. The last two energies differed by 4.82×10⁻⁵, so the retry stopped before the residual guard rejected the incomplete group. Other starts and a `k=20` run recovered all 18. The cutoff test at (4, 11) exercises the dense solver. [Sparse fetch](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/sphere_ed.py:570) · [Cutoff test](/home/tobias/Projects/FQHE/test/cl-ed-sphere-b/test_sphere_ed.py:147) · [Reproducer](/home/tobias/Projects/FQHE/scratch/review-cl-ed-sphere-b/round2_check.py)

## Verified

- `bin/light -- .venv/bin/python -m pytest test/cl-ed-sphere-b` passed all 13 tests in 14.13 s. The incompatible `twoM` cases raise. At (4, 11), the dense `k=2` call returned all three V₁ zero modes with L = 0, 2, 4 and max H and L² residuals 1.6×10⁻¹⁵ and 6.5×10⁻¹⁴. The automated quasihole cases assert zero-mode counts, labels, residuals, parity, and a separating gap. A sparse two-hole spot check at (6, 17) also returned all four expected zero modes. [Tests](/home/tobias/Projects/FQHE/test/cl-ed-sphere-b/test_sphere_ed.py:118)
- The north-pole M-summed density and analytic denominator reproduce the Gauss–Jacobi implementation. The independent Fano Eq. (25) test uses a strict absolute 10⁻¹² tolerance across the fermionic channels at 2Q = 2, 5, 9, 12, with an explicit 0.7 E_C assertion. The two-electron test pairs each energy with its L. The three-size planar convergence check, automated N = 6 Laughlin test, 64-orbital mask guard, and sparse full-spectrum guard all passed. [Method](/home/tobias/Projects/FQHE/nodes/cl-ed-sphere-b.md:23) · [Tests](/home/tobias/Projects/FQHE/test/cl-ed-sphere-b/test_sphere_ed.py:39)
- The Fano comparison identifies Tables I, V and IX for ε, IV and VIII for the exciton gaps, II and III for the proper energies, and IV for Δ̃(N). Across 40 CSV rows the maxima are 9.711×10⁻⁷, 6.770×10⁻⁶, 3.748×10⁻⁷, 5.226×10⁻⁷, and 1.042×10⁻⁶ E_C for ε, the exciton gap, the hole, the particle, and their finite-N sum, respectively. The node records the differing charged-sector selections, the parent unit and interaction-only convention, and the Table IV versus Tables II plus III discrepancy at N = 9. The benchmark fills `neutral_gap` only on parent rows and the comparison names the sum `Delta_tilde_finiteN`. [Node comparison](/home/tobias/Projects/FQHE/nodes/cl-ed-sphere-b.md:301) · [Residuals](/home/tobias/Projects/FQHE/runs/cl-ed-sphere-b/comparison_groundtruth.csv)
- I regenerated the ν = 1/3, N = 5, 2Q = 13 quasihole benchmark row into review scratch. All fields matched, including L₀ = 5/2, E₀,int = 2.7077945149 E_C, empty `neutral_gap`, and `in_sector_gap=0.0835390124`. Both production CSV source hashes match the current files. Both comparison drivers are tracked, and the saved Julia comparison covers 30 rows including both N = 9 charged rows. Its three omissions are exactly the N = 10 sectors with dimensions 165821, 246448 and 360002. [Saved row](/home/tobias/Projects/FQHE/runs/cl-ed-sphere-b/benchmark.csv:22) · [Reproduced CSV](</home/tobias/Projects/FQHE/scratch/review-cl-ed-sphere-b/benchmark-N=5 2Q=13.csv>)

## Minor findings

- Table VIII prints six decimals for its exciton gaps. The residual summary groups it with the five-decimal Table IV entries, and the unescaped bars around `diff` break the Markdown table header. Keep the two precisions explicit and use the measured residuals in place of the blanket rounding-level claim. [Residual summary](/home/tobias/Projects/FQHE/nodes/cl-ed-sphere-b.md:346)
- The Julia comparison driver is tracked. Reproducing it from a clean checkout requires the `src/cl-ed-sphere/` implementation, which is currently untracked in this checkout. This review checked the saved Julia comparison. [Julia include](/home/tobias/Projects/FQHE/src/cl-ed-sphere-b/compare_main.jl:6) · [Saved comparison](/home/tobias/Projects/FQHE/runs/cl-ed-sphere-b/comparison_main.csv)
