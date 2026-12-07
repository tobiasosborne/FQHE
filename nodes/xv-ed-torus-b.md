# xv-ed-torus-b — independent torus exact diagonalisation (draft)

## Statement

Spin-polarised electrons in one Landau level on a rectangular torus. This node
computes magnetic-translation-resolved energies and compares second
differences at fixed flux and at fixed particle number. Energies are in \(E_C\) and lengths in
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
  the neutral gap. The `--fixed-n` mode calculates perpendicular-flux
  triplets. `extrapolate.py` screens the neighbours for competing fillings
  and records fit dependence on shape, size window and model. `compare_sphere.py` reads independent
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
   ground momentum block. The CSV's `com_width` and `com_multiplicity` are
   the exact symmetry values \(0\) and \(D\). The driver requires a unique
   reduced ground level within the eigensolver tolerance. Inversion-related
   (K_x) partners with (2K_x\not\equiv0\pmod g) would trigger this check.
   For \(2/3\) the scan uses exact single-LL particle–hole conjugation.
   If \(E_2(N)\) denotes a pair eigenvalue, its conjugate has
   \(E_2(M-N)=E_2(N)+(M-2N)E_2(M)/M\), since the normal-ordering contraction
   is translation invariant and has trace \(2E_2(M)\). The identity was
   checked with both electron and hole matrices before using it in scans.

### Background, self images and the two jumps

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

At fixed \(N\), change perpendicular flux to \(M\pm1\) and set each area
to \(2\pi(M\pm1)\). The field, energy unit, aspect ratio and interaction
prescription are common to all sectors. The second difference is

\[
J_F(N)=E(N,M-1)+E(N,M+1)-2E(N,M).
\]

Each term uses its own \(N\mathcal M_F/2\) since the geometry changes.
The torus defect count \(pM-DN\) gives \(p\) quasiparticles at \(M-1\)
and \(p\) quasiholes at \(M+1\), compared with \(D\) per side for the
fixed-flux jump. Under `th-gaps` G1–G3 the thermodynamic limits of
\(J_F/p\) and \(\Delta_\mu/D\) are both \(\Delta_c\).

The point model uses `th-gaps` Eq. `thgaps-ewald`. In each charged
sector with \(t\) defects of charge magnitude \(e/D\), subtract
\([t\mathcal M_1/2+\min\sum_{i<j} G(r_{ij})]/D^2\) from the sector
energy. Here \(G\) is the periodic zero-mean Green function. The two
subtractions use their respective areas, and the sum of their contributions
to the jump is divided by \(t\). For equal cell areas this gives the
original fixed-flux term \([D\mathcal M_1+2\min\sum_{i<j}G(r_{ij})]/D^3\).
At fixed shape the term scales as \(M^{-1/2}\) in each charged sector.
For one defect only the self-image term enters. For multiple defects the
optimizer uses 24 starts and requires two solutions at the best energy
within \(10^{-8}\). The validity of the subtraction depends on G2.

## How it was checked

The exact checks preceded every Coulomb scan. The verification command is
`bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B -m pytest -p no:cacheprovider -q test/xv-ed-torus-b`.
The revised suite has 21 tests.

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
- A full-zone check at \(N=2,\nu=2/5\) reproduces the fixed-\(N\) flux
  jump with its three geometry-specific self-image terms and divisor 2.
  The single-defect subtraction is checked against the two independently
  evaluated self images. Separate checks cover both neighbour screens,
  particle–hole aliasing and rejection of degenerate reduced ground levels.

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

### Competing fillings and refits

A neighbouring torus cell \((N',M')\) aliases a catalogue filling \(p'/D'\)
when \(D'N'=p'M'\). The torus shift is zero. This condition checks exact
commensurability and flags a possible competing phase. For the fixed-flux
\(2/5\) cell at \(N=6\), the \(N-1\) sector has the same pair energy as the
\(1/3\) parent at \(N=5\) in the scan. The catalogue
uses the fillings in the reviewer's `pointmodel.py`, including the CFL
candidates at \(1/2\) and \(1/4\). The conservative screen also includes
the reported experimental candidates \(4/11,5/13,6/17,4/13,5/17,3/10\)
from Pan et al., with particle–hole conjugates throughout. Boldface marks
the catalogue matches. The same geometry screen applies across widths
and aspect ratios in this LLL scan. Borderline neighbours outside the
catalogue include \(1/6\) at \(1/5,N=6\) and \(5/12\) at fixed-flux
\(1/3,N=4\) and fixed-\(N\) \(2/5,N=10\).

| Parent filling | \(N\) | \(M\) | \((N-1)/M\) | \((N+1)/M\) |
|---|---:|---:|---:|---:|
| 1/3 | 3 | 9 | **2/9** | **4/9** |
| 1/3 | 4 | 12 | **1/4** | 5/12 |
| 1/3 | 5 | 15 | 4/15 | **2/5** |
| 1/3 | 6 | 18 | 5/18 | 7/18 |
| 1/3 | 7 | 21 | **2/7** | 8/21 |
| 1/3 | 8 | 24 | 7/24 | **3/8** |
| 2/5 | 4 | 10 | **3/10** | **1/2** |
| 2/5 | 6 | 15 | **1/3** | 7/15 |
| 2/5 | 8 | 20 | 7/20 | 9/20 |
| 2/5 | 10 | 25 | 9/25 | 11/25 |
| 1/5 | 2 | 10 | 1/10 | **3/10** |
| 1/5 | 3 | 15 | 2/15 | 4/15 |
| 1/5 | 4 | 20 | 3/20 | **1/4** |
| 1/5 | 5 | 25 | 4/25 | 6/25 |
| 1/5 | 6 | 30 | 1/6 | 7/30 |
| 2/3 | 6 | 9 | **5/9** | **7/9** |
| 2/3 | 8 | 12 | 7/12 | **3/4** |
| 2/3 | 10 | 15 | **3/5** | 11/15 |
| 2/3 | 12 | 18 | 11/18 | 13/18 |
| 2/3 | 14 | 21 | 13/21 | **5/7** |
| 2/3 | 16 | 24 | **5/8** | 17/24 |

`runs/xv-ed-torus-b/estimator_comparison.csv` lists both neighbours for
all scanned triplets, including \(N/(M-1)\) and \(N/(M+1)\) at fixed \(N\).
The main fits omit every catalogue-flagged size and require at least three
electrons and three holes in the parent. The square point-model fit
subtracts the point term then fits an intercept plus \(1/N\). Fits at
other shapes, a free \(1/\sqrt N\) fit and shorter size windows provide a
sensitivity check. The CSV allows both powers to float when at least five
sizes remain. The reported sensitivity is the maximum shift from the
central fit across the alternatives, or its residual-based intercept
standard error if larger. Two-point fits have zero residual degrees
of freedom and can only report model spread. Neither fit sensitivity
has a controlled remainder bound.

| Filling | \(w/\ell_B\) | Estimator and screen | Square fit sizes | Fit intercept under G1–G3 and the point model (\(E_C\)) | Fit sensitivity (\(E_C\)) |
|---|---:|---|---|---:|---:|
| 1/3 | 0 | Fixed flux, round-one examples only | 4, 6, 7, 8 | 0.06364 | 0.02742 |
| 1/3 | 0 | Fixed flux, narrower window of same screen | 6, 7, 8 | 0.07227 | |
| 1/3 | 0 | Fixed \(N\), catalogue | 5, 7, 8 | 0.09917† | |
| 2/5 | 0 | Fixed flux, catalogue | 8, 10 | 0.03341 | 0.00171‡ |
| 2/5 | 0 | Fixed \(N\), reviewer catalogue only | 8, 10 | 0.04304 | 0.00681‡ |
| 2/5 | 1 | Fixed flux, catalogue | 8, 10 | 0.03294 | 0.00014‡ |
| 1/5 | 0 | Fixed flux, catalogue | 3, 5, 6 | 0.02693 | 0.00840 |
| 1/5 | 1 | Fixed flux, catalogue | 3, 5, 6 | 0.02683 | 0.01024 |
| 1/5 | 2 | Fixed flux, catalogue | 3, 5 | 0.02602 | 0.01105 |

† The three sizes use a square point layer and leave one residual degree
of freedom. Changing the fitted sizes gives \(0.089\)–\(0.105E_C\).

‡ The two-size fits have zero residual degrees of freedom. These entries
measure only the spread across fit models.

The fixed-flux \(1/3\) point-model diagnostics remove \(N=3,5\), the
sizes used in the round-one refits. The full catalogue also flags
\(N=4,7,8\), leaving only \(N=6\) and hence no fixed-flux extrapolation.
The \(2/3\) diagnostics give identical values at twice the tabulated
sizes and share the same limitation. At \(2/5,w=2\) only \(N=8\)
survives the catalogue screen. At \(2/5,w=0\) the old intercept was
\(0.01654E_C\). Dropping just \(N=4\) gives \(0.03435E_C\), with \(N=6\)
still aliased. The screened intercept is \(0.03341E_C\).

### Fixed-\(N\) check of defect density

`fixed_n_flux.csv` contains ten square point-layer triplets through
\(N=8\) at \(1/3\) and \(N=10\) at \(2/5\). The maximum Ritz residual
is \(5.21\times10^{-11}E_C\). The fixed-\(N\) catalogue screen flags
\(N=3,4,6\) at \(1/3\) due to \(3/8,3/10\), \(4/11,4/13\) and \(6/17\)
respectively. At \(2/5\), \(N=4,6,10\) have matches at \(4/9,4/11\),
\(3/7,3/8\) and \(5/13\) respectively. With just \(N=8\) surviving,
the \(2/5\) fixed-\(N\) route gives a finite-cell check.

At \(1/3\), the square point-layer values after point subtraction run from
\(0.094\) to \(0.100E_C\) over \(N=3\)–\(8\). Refitting these values to an
intercept plus \(1/N\) gives \(0.0888E_C\) at \(N=7,8\), \(0.0988E_C\) at
\(N=6,7,8\), \(0.1051E_C\) at \(N=4\)–\(8\), and \(0.0996E_C\) at
\(N=3\)–\(8\). The last three refits restore catalogue-flagged sizes to
test size-choice sensitivity. The point correction at \(N=8\) is
\(+0.03531E_C\), about 36% of the corrected value. A free \(1/\sqrt N\)
fit to the raw jumps at the three screened sizes gives \(0.09904E_C\).

| Filling | \(N\) | Raw fixed flux \(\Delta_\mu/D\) | Fixed flux after point subtraction | Raw fixed \(N\) \(J_F/p\) | Fixed \(N\) after point subtraction |
|---|---:|---:|---:|---:|---:|
| 1/3 | 8 | 0.02504 | 0.08449 | 0.06339 | 0.09870 |
| 2/5 | 8 | 0.00037 | 0.03149 | 0.01578 | 0.03548 |
| 2/5 | 10 | 0.00404 | 0.03188 | 0.01938 | 0.03699 |

All entries are in \(E_C\). At \(2/5,N=10\), the fixed-flux cell
has five flux quanta per defect. The fixed-\(N\) cells have 12 and 13
flux quanta per defect. The fixed-flux point correction is \(+0.02783E_C\),
almost seven times the raw value. In the two-defect cells the correction
is \(+0.01761E_C\). The corrected fixed-\(N\) values are still higher by
\(0.00399\) and \(0.00512E_C\) at \(N=8,10\). This is consistent with
finite-size effects from overlapping defects in the denser sectors.
The change in flux also changes the finite-cell density and geometry,
so this comparison alone cannot isolate overlap. The \(N=10\) comparison
also has the possible \(5/13\) alias. Retaining \(N=10\) as in the
reviewer's narrower catalogue, the fixed-\(N\) diagnostic ranges from
\(0.04304E_C\) with the point subtraction to \(0.04985E_C\) with the
free \(1/\sqrt N\) model.

### Independent comparisons

`runs/xv-ed-torus-b/comparisons.csv` records the numerical differences for
all overlapping point-layer square/LLL parent sizes in `cl-ed-sphere-b`
and the Julia `cl-ed-sphere` rows available through
`runs/cl-ed-sphere-b/comparison_main.csv` and the snapshot of
`runs/cl-ed-sphere/raw/nu1_3_N3-10.csv` with complete triplets through \(N=10\).
Their finite geometries have
different fluxes at fixed \(N\). For a specific example at \(1/3\),
\(N=8\), the torus and both sphere routes give \(E_0/N=-0.41132523\)
and \(-0.43909563\), and neutral gaps \(0.06026558\) and \(0.08159550\).
The torus raw \(\Delta_\mu/D\) is \(0.02504483\) and the Ewald
point-model-corrected value is \(0.08448801\). The sphere single-pair
estimator is \(0.11270773\) in the common target-density unit, so the
corrected finite-cell difference is \(-0.02821972E_C\). The fixed-flux
neighbour at \(3/8\) is flagged by the full catalogue.

Fitting the sphere proper single-pair energies in that common unit gives
\(0.10139E_C\) from `cl-ed-sphere-b` at \(N=4\ldots10\) and
\(0.10157E_C\) from `cl-ed-sphere` at \(N=4\ldots9\). The Julia
production fit over \(N=3\ldots10\) gives \(0.10082E_C\).
The fixed-flux comparison at \(1/3\) cannot discriminate among these
values. Even the original two-parameter sensitivity of \(0.03690E_C\)
exceeds the shift of \(0.01698E_C\) from removing \(N=3,5\), and the
broader screen precludes a fixed-flux fit. The single-defect fixed-\(N\)
results for the square point layer support a value near \(0.10E_C\),
within about \(0.01E_C\) of the sphere fits and Feiguin et al.'s
\(0.1010E_C\) sphere DMRG result.

At \(2/5\) the screened fixed-flux intercept differs from Morf et al.'s
\(0.0500E_C\) by \(0.01659E_C\), within the original model and window
sensitivity of about \(0.021E_C\). The fixed-\(N\) diagnostic differs by
\(0.00696E_C\) under the point model and retains the potential \(5/13\)
alias. The sparse screened windows cannot resolve the \(2/5\)
thermodynamic charge gap or settle the comparison with \(0.0500E_C\).
The earlier claim of a discrepancy
beyond the fit sensitivity is withdrawn.

The finite torus point-layer \(1/3\) energy per particle at \(N=8\)
is \(0.00116E_C\) below the Zaletel et al. infinite-cylinder point-layer
estimate \(-0.410164(4)E_C\).

For finite thickness the literature sphere comparison matches RMS
transverse width. An infinite square well has RMS width
\(w\sqrt{1/12-1/(2\pi^2)}\). Morf et al.'s spherical Gaussian-profile
fit gives \(0.09950,0.09519E_C\) at the corresponding RMS widths for
\(w=1,2\) at \(1/3\). The torus diagnostics with the narrower alias
screen differ by \(-0.03707,-0.03844E_C\). At \(2/5\) the sphere fit
gives \(0.04890,0.04620E_C\), with a torus intercept available only at
\(w=1\), where the difference is \(-0.01596E_C\). The square well and
Gaussian share their second moment and have different form factors.

From the repository root, run the analysis and comparison drivers under
`bin/light` with `.venv/bin/python -B`. For the baseline use
`src/xv-ed-torus-b/scan.py runs/xv-ed-torus-b/coulomb.csv --profile point square:1 square:2`.
For the square extension use
`src/xv-ed-torus-b/scan.py runs/xv-ed-torus-b/large_cells.csv --aspect 1 --profile point square:1 --task 1/3:8 --task 2/3:16 --task 1/5:6 --task 2/5:10`.
The round-one raw scans use checkout bases `75ff7dd` and `9ed38b0`.
Those stamps predate the first commit containing the solver and raw
CSVs (`98162c0`). The Hamiltonian solver is unchanged in this revision.
The review reproduced four historical rows with that solver to all printed
digits. The new CSV stamps also identify checkout bases for runs made
with the working-tree code.

Run the new scan and analysis from the repository root.

```sh
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B src/xv-ed-torus-b/scan.py runs/xv-ed-torus-b/fixed_n_flux.csv --fixed-n --aspect 1 --task 1/3:3 --task 1/3:4 --task 1/3:5 --task 2/5:4 --task 2/5:6 --task 1/3:6 --task 1/3:7 --task 2/5:8 --task 1/3:8 --task 2/5:10
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B src/xv-ed-torus-b/extrapolate.py runs/xv-ed-torus-b/extrapolations.csv runs/xv-ed-torus-b/coulomb.csv runs/xv-ed-torus-b/large_cells.csv runs/xv-ed-torus-b/fixed_n_flux.csv --estimator-output runs/xv-ed-torus-b/estimator_comparison.csv
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B src/xv-ed-torus-b/compare_sphere.py runs/xv-ed-torus-b/comparisons.csv
```

## Unresolved / failed

The earlier \(2/5\) intercept rises when the two catalogue-flagged sizes
are omitted. Defect overlap is a possible cause of the remaining
estimator dependence. At fixed flux the cells pack five like-charge
defects into at most 25 flux
quanta per side. The two-defect comparison tests sensitivity to defect
density, while G2 itself remains unverified without defect density
profiles, core separations, or evidence against binding. The torus
data at these sizes leave the \(2/5\) gap unresolved. Same-form-factor
thickness comparisons and same-cell comparisons with the Julia torus
solver remain pending.

## Changes after round 1

- Added the zero-shift neighbour audit and catalogue-screened fits.
  The narrower \(1/3\) refits reproduce the review's numerical diagnostic
  and show why the fuller catalogue is consequential.
- Added fixed-\(N\) perpendicular-flux triplets and their sector-specific
  Ewald subtraction. Aliasing and the sensitivity to defect density now
  inform the \(2/5\) conclusion.
- Documented the symmetry-derived COM columns and checkout stamps,
  added the reduced-ground-level guard, and verified the revised suite
  with 21 passing tests. The matched-RMS entries are labelled separately
  in the comparisons CSV.

Suggested replacement for the round-one torus results in the `xv.md`
charge-gap row.
“At \(2/5\), the two screened sizes \(N=8,10\) give \(0.03341E_C\) at
fixed flux. The two-defect fixed-\(N\) estimator gives \(0.03548E_C\) after
point subtraction at \(N=8\). The possible \(5/13\) alias at \(N=10\)
leaves one screened fixed-\(N\) size. Core overlap may affect the
five-defect sectors. With the original fit sensitivity of roughly
\(0.021E_C\), the torus data leave the \(2/5\) gap unresolved. At \(1/3\),
the full alias screen leaves one fixed-flux size. The single-defect
fixed-\(N\) fit gives \(0.09917E_C\) from three square point-layer sizes
\(N=5,7,8\) with one residual degree of freedom. Changing the fitted sizes
gives \(0.089\)–\(0.105E_C\). The results support a value near \(0.10E_C\),
within about \(0.01E_C\) of the sphere fits.”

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
Pan et al. (2003), Figs. 1–3, is available in
`refs/pan-2003-cf-fqhe-cond-mat-0303429/paper.pdf`.
