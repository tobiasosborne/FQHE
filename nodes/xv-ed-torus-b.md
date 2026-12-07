# xv-ed-torus-b — independent torus exact diagonalisation (draft)

## Statement

Spin-polarised electrons in one Landau level on a rectangular torus. This node
computes magnetic-translation-resolved energies and the fixed-flux electron
addition/removal second difference. Energies are in \(E_C\) and lengths in
\(\ell_B\). The microscopic energy zero follows `th-pseudopotentials`. The
interpretation of the electron jump follows `th-gaps`, hypotheses G1–G3.

## What was built

- `src/xv-ed-torus-b/torus.py` implements the interaction, Ewald energy,
  bit-basis symmetry reduction and dense/sparse diagonalisation. The Coulomb
  interaction accepts the point layer, square-well full width \(w\),
  Fang–Howard scale \(1/b\), or an array-valued radial \(F(q)\). A custom
  form factor can supply its separately evaluated nonprojected \(\mathcal M_F\)
  for absolute energies. Angles are in radians. A model parent accepts a
  list of unit pseudopotential channels in the LLL.
- `src/xv-ed-torus-b/scan.py` calculates and saves fixed-flux triplets and
  the neutral gap. `extrapolate.py` fits triplets and records shape, size
  window and extrapolation dependence. `compare_sphere.py` reads independent
  benchmark artifacts after the fits are frozen. `test/xv-ed-torus-b/test_torus.py`
  evaluates analytic and independently constructed reference cases.

### Hamiltonian and momentum convention

1. With \(M=N_\phi\), \(A=2\pi M\) and \(\mathbf q=(2\pi s/L_x,2\pi t/L_y)\),
   use \(K_n(q)=2\pi F(q) [L_n(q^2/2)]^2 e^{-q^2/2}/q\). In the twisted
   Landau-gauge orbitals of `th-pseudopotentials`, rephase orbital \(j\)
   by \(e^{ij\theta_x/M}\). The density displacement sends \(j\) to
   \([j-t]_M\). Its twist contribution in this basis is
   \(e^{i(t\theta_x-s\theta_y)/M}\), which cancels against the second
   displacement in a pair. This proves clean spectral twist independence.
   `Cell.density` also exposes the one-body matrix in the original twisted basis.
2. Fold the reciprocal sum into \((s\bmod M,t\bmod M)\) and Fourier transform
   the \(s\) residue. For \(a+b=c+d\pmod M\), the ordered element is the
   coefficient with transfer \([c-a]_M\) and Fourier label \([a-d]_M\).
   Exchange the incoming labels and subtract for a Slater pair. The model
   parent includes the finite zero mode of \(4\pi L_m(q^2)e^{-q^2/2}\).
   The Coulomb sum uses the LL-aware ordered-element bound in
   `th-pseudopotentials` with target \(10^{-14}E_C\) and \(|F|\le 1\).
3. Set \(g=\gcd(N,M)\), \(D=M/g\). In raw Landau-gauge labels,
   \(K_y=\sum_j j n_j\bmod M\) and \(K_x\bmod g\) labels the eigenvalue
   \(e^{2\pi i K_x/g}\) of the simultaneous \(D\)-orbital cyclic shift
   with the uniform twist phase removed. Translation of a determinant
   includes the sign of moving wrapped orbitals past unwrapped orbitals.
   A signed orbit of length \(l\) contributes exactly when
   \(e^{2\pi i K_x l/g}\) equals its closure sign. In a block, a transition
   from orbit representative \(a\) to a translated member of orbit \(b\)
   carries the signed momentum phase and normalization \(\sqrt{l_a/l_b}\).
   A one-orbital simultaneous shift sends \(K_y\) to \(K_y+N\bmod M\)
   with the same \(K_x\), producing \(D\) exact partners of every level.
   The unique representatives of these \(K_y\) classes are \(0,\ldots,g-1\).
   This is the Haldane relative momentum grid in raw orbital labels, with
   the separate centre-of-mass label attached to \(K_y\). Its origin can
   differ from Haldane's parity-centred convention (1985, pp. 2096–97, Fig. 1).
4. Minimise over all reduced blocks. The reported neutral gap removes one
   exact centre-of-mass multiplet and includes excited levels from the
   ground momentum block. The multiplet width is zero by symmetry. A
   second degenerate multiplet would produce zero gap under this rule.
   For \(2/3\) the scan uses exact single-LL particle–hole conjugation.
   If \(E_2(N)\) denotes a pair eigenvalue, its conjugate has
   \(E_2(M-N)=E_2(N)+(M-2N)E_2(M)/M\), since the normal-ordering contraction
   is translation invariant and has trace \(2E_2(M)\). The identity was
   checked with both electron and hole matrices before using it in scans.

### Background, self images and the jump

Each sector \(N'=N-1,N,N+1\) has an in-plane uniform background of charge
\(+N'e\) with the same transverse profile as the electrons. With a
common infrared regulator the uniform-mode field terms per cell are
\(N'^2V(0)/(2A)\) (electron–electron density including its diagonal),
\(-N'^2V(0)/A\) (electron–background) and \(N'^2V(0)/(2A)\)
(background–background). Their sum vanishes. At nonzero momentum the
pair Hamiltonian is
\(H_2=(2A)^{-1}\sum_{q\ne0}K_n(q)[\bar\rho(q)\bar\rho(-q)-N']\).
The contraction in this formula is the guiding-centre diagonal.

Absolute energies are \(E(N',M)=E_2(N',M)+N'\mathcal M_F/2\),
where \(\mathcal M_F\) is the periodic zero-mean potential at coincidence
with the isolated self interaction subtracted using the same regulator
(`th-pseudopotentials`, Eq. `pp-M`). This term uses the unprojected effective
potential. Copies of an electron are at fixed in-plane separation before
projection. At finite thickness the self images are of the effective 2D
kernel, averaged over transverse separations. Numerically the Ewald split
is applied to \((r^2+d^2)^{-1/2}\) before averaging over the SQ or FH
separation distribution. The point case reduces to Eq. `pp-ewald`.

At fixed \(M,L_x,L_y,n,w\) or \(b\), the exact \(N'\mathcal M_F/2\) term
cancels between the three absolute energies. The regularized uniform mode
has already cancelled in each sector. The reported raw
\(\Delta_\mu=E(N+1,M)+E(N-1,M)-2E(N,M)\) therefore equals the pair-energy
second difference. It would be a different observable if a fixed total
background charge or a charging capacitance were imposed in the two
charged sectors.

There are \(D\) elementary charges per side under `th-gaps` G1–G2. The
separated-defect interpretation is \(\Delta_c=\lim_N\Delta_\mu/D\).
The finite cells contain mutual repulsion and periodic self/image energies
of the defects. The central size fit uses the periodic point-charge energy
from `th-gaps`, Eq. `eq:thgaps-ewald`, as a model for the leading
\(1/\sqrt N\) term. A periodic Green function \(G\) with its uniform mode
removed is minimized for \(D\) equal charges over positions in each cell
shape. For the two charged sectors together and after division by \(D\),
this term is \([D\mathcal M_1+2\sum_{i<j}G(r_{ij})]/D^3\), with all
quantities evaluated at the target cell size. The optimization uses 24
starts and requires two solutions at the best energy within \(10^{-8}\).
This classical point arrangement is a finite-size model. The exact
triplets require no localization assumption. The spectra do not resolve
actual defect separations, core structure or binding.

## How it was checked

The exact checks preceded every Coulomb scan. The verification command is
`bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B -m pytest -p no:cacheprovider -q test/xv-ed-torus-b`.
The final suite has 18 tests.

- Periodized zero modes at \(1/3\) for 3 and 4 electrons and at \(1/5\)
  for 3 electrons, using channels \(V_1,V_3\) at \(1/5\). Zero-mode
  tolerance \(2\times10^{-13}E_C\), maximum residual zero-mode energy
  \(6.3\times10^{-15}E_C\). At aspect 1.15 and twists \((0.31,-1.6)\) the
  first energies above the 3, 3 and 5 zero modes are \(0.52571058\),
  \(0.36564641\) and \(0.30745767\) respectively.
- A labelled two-particle tensor-product calculation using clock and shift
  matrices, direct reciprocal summation and explicit antisymmetrization.
  The full eigenvalues match within \(3\times10^{-13}E_C\) in LL0, LL1 and
  LL2 for point, FH and SQ examples, with maximum error \(2.8\times10^{-16}E_C\).
  The unit \(V_1\) model matches within
  \(2\times10^{-13}E_C\). Unit \(V_0\) vanishes on the fermionic wedge within
  the same tolerance. One-body twist amplitudes agree within \(2\times10^{-13}\).
- Signed cyclic-permutation trace counting in each \((K_x,K_y)\) at vacuum,
  filled shell, \((N,M)=(3,9),(4,8),(4,10)\). Full dimensions are
  \(1,1,84,70,210\), and each block count matches within \(10^{-12}\).
  On the \((4,12)\) thick LL1 torus all centre-of-mass partners (maximum
  difference \(4.5\times10^{-16}E_C\)) and the entire conjugate spectrum
  after its analytic constant shift
  agree within \(2\times10^{-13}E_C\). Inverting the aspect ratio gives
  the same spectrum within that tolerance.
- Square Epstein check \(L_x\mathcal M_1=-3.900264920002\), Ewald splitting
  variation on the rectangle for all profiles, and LL20/40 reciprocal cutoff
  extension to \(q\ell_B=34\) each agree within \(3\times10^{-13}\) in their
  respective units. Built-in SQ and FH form factors agree with independent
  two-integral Laplace transforms within \(10^{-12}\).
- The filled-shell spectrum agrees with the independent trace of the two
  guiding-centre densities within \(2\times10^{-13}E_C\). The fixed-flux
  triplet cancels the Ewald term to \(3\times10^{-15}E_C\). The periodic
  point-defect coefficient is invariant under reciprocal aspect ratios
  within \(3\times10^{-12}E_C\).

## Results

The baseline is `runs/xv-ed-torus-b/coulomb.csv` (153 triplets). It covers
LLL Coulomb at twists \((0,0)\), point and square well \(w=1,2\), and
\(L_x/L_y=0.8,1,1.4\). Parent sizes are \(N=3,4,5,6,7\) at \(1/3\),
\(4,6,8\) at \(2/5\), \(2,3,4,5\) at \(1/5\), and \(6,8,10,12,14\)
at \(2/3\). `large_cells.csv` extends the square point and \(w=1\) sequences
to \(N=8,10,6,16\), respectively, for 161 triplets in total. The raw
rows include both pair and absolute triplets, both chemical potentials,
the jump, and the maximum Ritz residual. The largest residual was
\(5.42\times10^{-11}E_C\).

| Filling | \(N\) | \(M\) | \(E_0/N\) | \(\Delta_n\) | Raw \(\Delta_\mu\) | Raw \(\Delta_\mu/D\) |
|---|---:|---:|---:|---:|---:|---:|
| 1/3 | 8 | 24 | −0.411325230 | 0.060265584 | 0.075134505 | 0.025044835 |
| 2/5 | 10 | 25 | −0.433950030 | 0.035451308 | 0.020207726 | 0.004041545 |
| 1/5 | 6 | 30 | −0.328855966 | 0.010670304 | −0.014697645 | −0.002939529 |
| 2/3 | 16 | 24 | −0.519606201 | 0.060265584 | 0.075134505 | 0.025044835 |

Largest point-layer square cells in \(E_C\). Conjugate \(1/3\) and \(2/3\)
have equal neutral gaps and electron jumps within \(5\times10^{-15}E_C\)
across the entire scan. The table shows the signed jump of each finite
neutralized cell. The charge interpretation concerns the extrapolation.

| Filling | \(N\) | \(E_0/N\) at 0.8, 1, 1.4 | \(\Delta_n\) at 0.8, 1, 1.4 | Raw \(\Delta_\mu/D\) at 0.8, 1, 1.4 |
|---|---:|---|---|---|
| 1/3 | 7 | −0.411574, −0.411336, −0.411848 | 0.063773, 0.062352, 0.061653 | 0.019414, 0.020465, 0.018937 |
| 2/5 | 8 | −0.434323, −0.434297, −0.434708 | 0.025106, 0.023003, 0.029143 | 0.001413, 0.000373, 0.003110 |
| 1/5 | 5 | −0.329078, −0.329094, −0.328875 | 0.010747, 0.010132, 0.011056 | −0.008037, −0.006596, −0.008415 |
| 2/3 | 14 | −0.519887, −0.519749, −0.520050 | 0.063773, 0.062352, 0.061653 | 0.019414, 0.020465, 0.018937 |

Aspect-ratio dependence for the largest point-layer size shared by all
three shapes. Energies are in \(E_C\).

| Filling | \(N\) | \(E_0/N\) at widths 0, 1, 2 | \(\Delta_n\) at widths 0, 1, 2 | Raw \(\Delta_\mu/D\) at widths 0, 1, 2 |
|---|---:|---|---|---|
| 1/3 | 7 | −0.411336, −0.379174, −0.351337 | 0.062352, 0.060346, 0.056361 | 0.020465, 0.021952, 0.021448 |
| 2/5 | 8 | −0.434297, −0.396568, −0.365025 | 0.023003, 0.022016, 0.020159 | 0.000373, 0.001671, 0.002085 |
| 1/5 | 5 | −0.329094, −0.309396, −0.291592 | 0.010132, 0.010017, 0.009711 | −0.006596, −0.005149, −0.004071 |
| 2/3 | 14 | −0.519749, −0.460471, −0.415349 | 0.062352, 0.060346, 0.056361 | 0.020465, 0.021952, 0.021448 |

Thickness comparison in the largest square cells shared by all three
widths. Energies are in \(E_C\). Width is the full square-well width in
\(\ell_B\), with zero denoting the point layer.

For `extrapolations.csv`, the central fit is the square at all available
sizes with the classical point term fixed and a free \(1/N\) term.
Only sectors with at least three electrons and three holes at the parent
are used. Alternative fits let the \(1/\sqrt N\) coefficient vary, use
all three shapes, drop the smallest size when residual degrees of freedom
remain, or float both \(1/\sqrt N\) and \(1/N\) with at least five sizes.
The reported sensitivity is the maximum of the central residual-based
intercept standard error and the largest shift from the central result
over these alternatives. The CSV also records the sensitivity when fits
are limited to two free parameters. These intervals describe finite-size
and fit dependence. ED residuals and numerical precision are reported
separately. The fits have no controlled remainder bound.

| Filling | \(w/\ell_B\) | Square fit sizes | \(\Delta_c\) candidate ± full sensitivity | Two-parameter sensitivity on \(\Delta_c\) | \(\Delta_\mu(\infty)\) candidate ± full sensitivity |
|---|---:|---|---:|---:|---:|
| 1/3 | 0 | 3–8 | 0.08062 ± 0.35630 | 0.03690 | 0.24187 ± 1.06889 |
| 1/3 | 1 | 3–8 | 0.07920 ± 0.34491 | 0.04040 | 0.23759 ± 1.03473 |
| 1/3 | 2 | 3–7 | 0.07712 ± 0.42772 | 0.05269 | 0.23136 ± 1.28317 |
| 2/5 | 0 | 4, 6, 8, 10 | 0.01654 ± 0.02091 | 0.02091 | 0.08271 ± 0.10457 |
| 2/5 | 1 | 4, 6, 8, 10 | 0.01648 ± 0.02010 | 0.02010 | 0.08238 ± 0.10051 |
| 2/5 | 2 | 4, 6, 8 | 0.00978 ± 0.02900 | 0.02900 | 0.04892 ± 0.14502 |
| 1/5 | 0 | 3–6 | 0.02760 ± 0.04643 | 0.04643 | 0.13801 ± 0.23213 |
| 1/5 | 1 | 3–6 | 0.02749 ± 0.04767 | 0.04767 | 0.13745 ± 0.23833 |
| 1/5 | 2 | 3–5 | 0.03298 ± 0.02410 | 0.02410 | 0.16488 ± 0.12052 |

The \(2/3\) results equal the \(1/3\) results at twice the listed square
sizes. All values are in \(E_C\). Floating both powers produces unstable
intercepts at \(1/3\) and \(2/3\). At zero width and aspect 0.8, the
three-parameter \(1/3\) fit to \(N=4,5,6,7\) gives \(0.43692E_C\),
about \(0.36E_C\) above the central value.
The data resolve the triplets and several neutral gaps much more precisely
than the thermodynamic charge estimates. The thickness-induced changes in
the charge intercepts are smaller than the size-fit sensitivity.

### Independent comparisons

`runs/xv-ed-torus-b/comparisons.csv` records the numerical differences for
all overlapping point-layer square/LLL parent sizes in `cl-ed-sphere-b`
and the Julia `cl-ed-sphere` rows available through
`runs/cl-ed-sphere-b/comparison_main.csv` and the snapshot of
`runs/cl-ed-sphere/raw/nu1_3_N3-10.csv` with complete triplets through \(N=7\).
Their finite geometries have
different fluxes at fixed \(N\). For a specific example at \(1/3\),
\(N=8\), the torus and both sphere routes give \(E_0/N=-0.41132523\)
and \(-0.43909563\), and neutral gaps \(0.06026558\) and \(0.08159550\).
The torus raw \(\Delta_\mu/D\) is \(0.02504483\) and the Ewald
point-model-corrected value is \(0.08448801\). The sphere single-pair
estimator is \(0.11270773\) in the common target-density unit, so the
corrected finite-cell difference is \(-0.02821972E_C\).

Fitting the sphere proper single-pair energies in that common unit gives
\(0.10139E_C\) from `cl-ed-sphere-b` at \(N=4\ldots10\) and
\(0.10157E_C\) from `cl-ed-sphere` at \(N=4\ldots9\). The point-layer
torus central value \(0.08062E_C\) lies lower by \(0.02077\) and
\(0.02095E_C\), within the torus fit sensitivity. The Julia production
snapshot at \(N=3\ldots7\) gives \(0.10070E_C\), a difference of
\(0.02008E_C\). Feiguin et al.'s
point-layer sphere DMRG intercept \(0.1010E_C\) differs by \(0.02038E_C\).
At \(2/5\), the point-layer torus intercept \(0.01654\pm0.02091E_C\)
falls below Morf et al.'s sphere value \(0.0500E_C\) by \(0.03346E_C\),
outside the tested torus fit envelope. The finite torus point-layer
\(1/3\) energy per particle at \(N=8\) is \(0.00116E_C\) below the
Zaletel et al. infinite-cylinder point-layer estimate \(-0.410164(4)E_C\).

For finite thickness the literature sphere comparison matches RMS
transverse width. An infinite square well has RMS width
\(w\sqrt{1/12-1/(2\pi^2)}\). Morf et al.'s spherical Gaussian-profile
fit gives \(0.09950,0.09519E_C\) at the corresponding RMS widths for
\(w=1,2\) at \(1/3\). The torus differences are \(-0.02030,-0.01807E_C\).
At \(2/5\) the sphere fit gives \(0.04890,0.04620E_C\), and the torus
differences are \(-0.03243,-0.03641E_C\). The two profiles share their
second moment and have different entire form factors. The in-repo sphere
runs contain only point-layer cases. The in-repo cylinder DMRG and Julia
torus directories contain no quantitative result CSV to match at the time
of comparison.

From the repository root, run the analysis and comparison drivers under
`bin/light` with `.venv/bin/python -B`. For the baseline use
`src/xv-ed-torus-b/scan.py runs/xv-ed-torus-b/coulomb.csv --profile point square:1 square:2`.
For the square extension use
`src/xv-ed-torus-b/scan.py runs/xv-ed-torus-b/large_cells.csv --aspect 1 --profile point square:1 --task 1/3:8 --task 2/3:16 --task 1/5:6 --task 2/5:10`.
The fit driver takes the output CSV followed by the two raw CSVs. The
comparison driver takes `runs/xv-ed-torus-b/comparisons.csv` as its output.

## Unresolved / failed

The finite-size extrapolation depends on the electrostatic model and the size
window. The interval quantifies that sensitivity. The implementation uses rectangular tori and a single
spin-polarised LL, and excludes LL mixing and spin textures.
The strong \(2/5\) discrepancy is unresolved. A direct same-interaction
comparison at finite thickness with the project sphere and cylinder runs
awaits their numerical outputs. The Julia torus same-cell comparison also
awaits its run outputs. The heavy queue submission was cancelled before
execution because it was behind many jobs. Eight-minute `bin/light` scopes
completed the reported square extension across two invocations.

## Proposed dictionary entries

**Electron chemical-potential jump (fixed flux, matched neutralization).**
Use independently neutralized sectors \(N-1,N,N+1\) at the same torus
flux, shape, LL and interaction. The second difference is
\(\Delta_\mu(N)=E(N+1)+E(N-1)-2E(N)\). At \(\nu=p/D\) it tends to
\(D\Delta_c\) when the \(D\) elementary defects on each side are unbound.
The linear electron self-image term cancels, while electrostatics of the
charged defects can give shape-dependent \(N^{-1/2}\) contributions.

## References fetched

None. Haldane, Phys. Rev. Lett. **55**, 2095 (1985), pp. 2096–97 and Fig. 1,
is available locally at `refs/haldane-1985-many-particle-translations/paper.pdf`.
The literature comparisons used local Morf–d'Ambrumenil–Das Sarma
`refs/morf-2002-excitation-gaps-cond-mat-0202407/paper.pdf`, Eq. (26) and
Table II, Feiguin et al. `refs/feiguin-2007-density-matrix-0706.4469/paper.pdf`,
Fig. 2, and Zaletel et al.
`refs/zaletel-2015-infinite-cylinder-1410.3861/paper.pdf`, Eq. (6) and Fig. 3.
