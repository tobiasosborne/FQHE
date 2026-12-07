# Review of dis-donors — round 1
Reviewer: GPT-6.2 Sol
Verdict: FIX NEEDED

## Major issues

1. **Correlated donors produce inconsistent potentials and lifetimes.** The
   `suppressed-longwave` option applies the structure factor in `S_remote`,
   so it changes the Born rates and analytic variance. The same run still
   draws Poisson positions and uses those positions directly for the FFT.
   With amplitude 0.9 and correlation length 20 nm on the test sheet, the
   donor positions and potential array are bit-for-bit identical to the
   Poisson run. The analytic rms drops to 3.98 meV, the realised rms stays at
   9.27 meV, and the remote quantum lifetime changes from 2.65 to 23.96 ps.
   The downstream nonlinear solver therefore receives a field from a
   different charge law. Use a single specified charge law throughout the
   pipeline, or reject this option for combined potential and lifetime
   runs and expose it only as a labelled rate sensitivity calculation.
   Nonlinear screening requires the configuration law beyond the two-point
   spectrum.
   [Spectrum](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:148)
   [Realisation](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:237)
   [Charge-law assumptions S2–S3](/home/tobias/Projects/FQHE/nodes/th-screening.tex:27)

2. **Omitted roughness silently supplies the dominant scattering mechanism.**
   The test sheet and results table explicitly label all three roughness
   parameters as modelled. Removing the roughness table gives identical
   lifetimes because the loader inserts rms height 0.3 nm, correlation length
   5 nm and coupling 5 meV/nm. The fixture comment incorrectly describes
   the constant coupling as a well-derived fallback. These defaults provide
   88.2% of the fixture's total transport rate, and the run sidecar records no
   roughness parameter values or provenance. Require an explicit roughness
   assumption for a total that includes roughness. If it is unknown, mark
   the corresponding total incomplete. Record the values and provenance
   with the output and correct the fallback description.
   [Sheet loader](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:39)
   [Fixture](/home/tobias/Projects/FQHE/test/dis-donors/sheet_test.toml)
   [Results](/home/tobias/Projects/FQHE/nodes/dis-donors.md:104)

3. **Physics regression tests miss material normalization errors.** The Poisson
   spectrum test is a smoke test. It averages power over each bin and compares
   it with the point value at the mean radius. On the test grid the ensemble
   expectation divided by that point value ranges from 0.743 to 1.251 across
   the selected bins. Multiplying the six measured spectra by 0.70 still
   passes both assertions, with ratios 0.571–0.978 and median 0.734. The
   all-source variance test also passes after halving both Gaussian powers
   (seed 3 variance ratio 0.713, against 0.749 with the current code). The
   default absolute tolerance in the SI Coulomb assertion is roughly
   $10^{14}$ times larger than the energies it checks. Compare ensemble
   power with the analytic spectrum averaged on the exact Fourier modes
   in each bin, including the zero-mode convention, and use tolerances
   based on ensemble sampling error. Check Gaussian normalizations per
   mechanism and use `atol=0` for the nonzero Coulomb values. Add an exact
   constant-spectrum Born rate or independently quadrature-checked fixture
   rates for both lifetimes. The existing factor-five mobility bounds
   leave the Born normalization weakly constrained.
   [Test assertions](/home/tobias/Projects/FQHE/test/dis-donors/test_dis_donors.py:28)

4. **A zero-background sheet produces an incorrect background-density scan.**
   The writer sets the rate per unit background density to zero when the
   input density is zero or absent. On the test sheet with $n_{\rm bg}=0$
   it writes 324788 cm²/(V s) and 2.305 ps on every background scan
   row. For the same slab, the $10^{15}$ cm⁻³ row must give about
   155676 cm²/(V s) and 1.270 ps. Compute the rate per unit density
   directly from the slab spectrum so that the scan is independent of
   the starting density. The inverse mobility diagnostic has the same
   zero-density assumption.
   [Run writer](/home/tobias/Projects/FQHE/src/dis-donors/make_run.py:24)

## Minor issues and nits

- The fixed 721-point angular rule resolves transport well over the reported
  spacer scan. Its remote $\tau_q$ is low by 0.13% at 80 nm, 1.69% at
  320 nm and 6.19% at 640 nm. The total $\tau_q$ at 320 nm is low by
  0.91%. Resolve or record the quadrature error before quoting more digits
  or extending to wider spacers. The helper called the “small-angle
  quadrature asymptotic” actually retains the exact angular Jacobian
  and finite Thomas–Fermi denominator for ideal planes.
  [Angular integration and helper](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:194)
- The sidecar's `6d84baa` predates the code paths it names. The checked code
  and outputs match the snapshot in `02c0e21`. Record a source identifier
  that resolves to the code that generated the artifacts.
  [Run sidecar](/home/tobias/Projects/FQHE/runs/dis-donors/test-sheet/sidecar.toml)
- Specify the grid origin behind the reported `dx/2` donor displacement.
  Flooring coordinates assigns a bin, and the bound is per axis relative
  to that bin's centre. The grid retains 0.615 meV² of the 2.25 meV²
  continuum roughness variance, so state the Fourier cutoff with
  the map resolution when interpreting short-range roughness.
  [Grid and deposition](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:244)
- Same-sample comparison remains open pending usable growth inputs and
  independent measurements. The writer currently loads the measured
  quantum lifetime without producing a comparison to it.
  [Sheet fields](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:58)

## Checked

- `bin/light -- .venv/bin/python -m pytest test/dis-donors -q` gave **8 passed in
  7.42 s**. I ran the additional numerical checks through `bin/light` as
  well. I reproduced both CSV files through the normal writer with outputs
  captured in memory. The seed-1 potential and 16004 donor positions
  match the stored arrays exactly. The FFT uses the dictionary convention
  and outputs electron potential energy in meV with the DC mode removed.
  The reflected vertical coordinate preserves the donor-to-envelope
  distances and the single-donor energy is attractive.
- **Born mobility.** I integrated Hwang–Das Sarma (2008), Eq. (1), with
  $N_i(z)=n_d\delta(z-z_d)$. Integrating the radial energy delta and
  folding the angle onto $[0,\pi]$ gives
  $m^*/(\pi\hbar^3)\int_0^\pi P_{\rm scr}(q)w(\theta)\,d\theta$.
  I used $q=2k_F\sin(\theta/2)$,
  $K=e^2/(2\varepsilon\varepsilon_0)$ and
  $P_{\rm scr}=n_d[K e^{-qd_s}F_d(q)/(q+q_{\rm TF}F(q))]^2$.
  The weights are $w=1-\cos\theta$ for transport and $w=1$ for the
  quantum lifetime.
  Independent Gauss–Legendre quadratures at 48, 96 and 192 nodes agreed
  to the digits below. Sammon–Zudov–Shklovskii (2018), Eqs. (5)–(6)
  and (15)–(18), independently give the single-sheet ideal-plane limit
  in `sc:mob`. The two mobilities apply at different approximation levels.
  [Hwang–Das Sarma, Eq. (1)](/home/tobias/Projects/FQHE/refs/hwang-2008-mobility-0804.4684/paper.pdf)
  [Das Sarma–Stern, Eq. (3)](/home/tobias/Projects/FQHE/refs/dassarma-1985-lifetimes/paper.pdf)
  [Sammon–Zudov–Shklovskii](/home/tobias/Projects/FQHE/refs/sammon-2018-mobility-1804.06936/paper.pdf)
  [Theory rates and limit](/home/tobias/Projects/FQHE/nodes/th-screening.tex:310)

  | Remote-donor calculation at 80 nm | Mobility (cm²/Vs) |
  |---|---:|
  | Ideal planes, strong screening and small angles (`sc:mob`) | $9.8654\times10^6$ |
  | Ideal planes, strong screening, exact angular phase space | $9.7708\times10^6$ |
  | Ideal planes, finite $q+q_{\rm TF}$, exact angular phase space | $1.1611\times10^7$ |
  | Full Fang–Howard form factors and finite screening | $1.44767\times10^7$ |

  At the fixture's $k_Fd_s=6.34$ and $q_{\rm TF}d_s=16.08$, finite
  screening and transverse form factors account for the 0.681 ratio.
  The donor form factor suppresses scattering and the electron thickness
  factor partially offsets that suppression by weakening screening.
  The full $\tau_t=551.471$ ps, $\tau_q=2.65103$ ps and ratio
  208.02 agree with the node's rounded table. Independent depth and
  angle quadratures across all three mechanisms give a total mobility of
  292960 cm²/(V s), versus 292963 in the CSV.
- **Spacer slope.** Independent mobilities at 80, 160 and 320 nm are
  $1.44767\times10^7$, $9.59869\times10^7$ and $6.96882\times10^8$
  cm²/(V s). Over $k_Fd_s$ from 6.34 to 25.37 the fitted exponent is 2.795.
  The pairwise exponents increase from 2.729 to 2.860 and then to 2.929
  over 320–640 nm. The asymptotic/full mobility ratio rises from 0.681
  to 0.906 over the reported fit range. Both trends are consistent with
  finite screening and envelope corrections that weaken as the spacer
  grows.
- **Poisson spectrum and rms.** I used seeds 0–127, independently computed
  the periodogram $L^2|\operatorname{FFT}(U)/N^2|^2$, and compared the
  azimuthal means to the average of $n_d|u_1(q)|^2$ on the same modes.
  For the eight tested bins the mean-to-analytic ratios are 0.964–1.018
  on the 2 µm, $128^2$ grid and 0.985–1.004 on the shipped 4 µm,
  $256^2$ grid. All bins are within two ensemble standard errors of
  unity on both grids. An independent discrete sum including depth
  quadrature gives variance contributions of 100.417, 4.776 and
  0.615 meV² for donors, background and roughness. The resulting rms is
  10.2863 meV. In 128 all-source realisations the square root of the mean
  variance is 10.267 meV and the 5th–95th percentile of individual rms
  values is 8.07–12.79 meV. The seed-1 value of 9.2727 meV is ordinary
  finite-realisation scatter for the periodic bare field.
- **Measured values and provenance.** The fixture and node report
  identify the roughness-dominated result as a modelled test-sheet result.
  I ran the same writer with and without synthetic measured mobility and
  quantum lifetime. The potential, positions, lifetimes and scan outputs
  were identical. The measured mobility changed only the explicitly
  fitted background-density diagnostic in the sidecar. The forward
  calculation uses material constants and model inputs from the sheet.
  The fitted diagnostic has no reader in the pipeline.

# Round 2

**Final verdict — REJECT.** The stored Poisson runs and their Born rates reproduce.
The standard writer still fits a parameter to the measured mobility, and the
public spectrum API still admits unlabelled correlated rates. The scan path
also drops an explicitly configured roughness term from some of its outputs.

## Blocking findings

1. **The standard writer fits to measured mobility.** I added synthetic
   measurements of 200000 cm²/(V s) and 1 ps to the test sheet. The potential,
   donor positions, lifetimes and scan CSVs were byte-identical to the original.
   The sidecar added the expected mobility and quantum-lifetime ratios, plus
   `fitted_n_bg_cm3 = 5.75204e14`. Feeding that rounded density back into the
   forward solver reproduced 200000.004 cm²/(V s). This is an inverse fit
   performed by the ordinary writer before the advisor's calibration gate.
   Quantum lifetime only enters the comparison ratio. The fit is also still
   documented in the node's build summary. [Writer](/home/tobias/Projects/FQHE/src/dis-donors/make_run.py:107)
   [Synthetic sidecar](/home/tobias/Projects/FQHE/scratch/review-dis-donors/with_mu/sidecar.toml)
   [Advisor's ruling](/home/tobias/Projects/FQHE/NORTHSTAR.md:38)
2. **The correlated-donor guards cover the combined run and the high-level
   lifetime call.** The CLI, `realise`, donor-inclusive `analytic_variance_J2`,
   `remote_rate_per_density` and unflagged `all_lifetimes` all refused the
   amplitude-0.9 test. `all_lifetimes(..., rate_sensitivity=True)` labelled the
   result. The public call `lifetimes(lambda q: S_remote(q, s, mat), s, mat)`
   nevertheless returned the same correlated remote lifetime of 23.9584 ps
   with no flag or label. `S_remote` is an externally used spectrum entry
   point. [Spectrum](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:223)
   [Integrator](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:282)
3. **Roughness defaults are gone from the numerical model, with two gaps in
   enforcement.** The test run records all three explicit values and their
   provenance. Chung omits roughness and labels the total incomplete. A
   partial table fails. A full table without `provenance` still yields a
   `complete=True` total. I passed the fixture's explicit
   roughness to the Chung scan path. `lifetimes.csv` gave 310260 cm²/(V s)
   at its reference point, while the same point in `scan_grid.csv` gave
   4.18657e8 and the potential omitted roughness. The shipped Chung run is
   unaffected since its sheet has no roughness table. [Loader](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:54)
   [Scan writer](/home/tobias/Projects/FQHE/src/dis-donors/make_run.py:155)
   [Roughness replay](/home/tobias/Projects/FQHE/scratch/review-dis-donors/chung_roughness/scan_grid.csv)

## Numerical and input checks

- **Tests and angular integration.** `bin/light -- .venv/bin/python -m pytest test/dis-donors`
  passed all 17 tests in 9.66 s. Verified the independent TOML-based Coulomb,
  Thomas–Fermi and dielectric checks at `rtol=1e-12` ($E_C$ uses `1e-9`),
  exact-mode spectrum averages with ensemble SEM, separate Gaussian variances, exact
  constant-spectrum rates and the retyped Hwang–Das Sarma `scipy.quad`
  comparison. Replaying the tests with remote power scaled by 0.70 or either
  Gaussian power halved triggered the corresponding assertion. Independent
  angular integration in rate units agreed with segmented Gauss–Legendre
  to within $2\times10^{-14}$ relative for both rates at 80, 320 and 640 nm.
  [Test suite](/home/tobias/Projects/FQHE/test/dis-donors/test_dis_donors.py:30)
  [Review log](/home/tobias/Projects/FQHE/scratch/review-dis-donors/check.log)
- **Background scan.** `bg_rate_per_density` computes the slab spectrum at
  a fixed unit density. All six background-density rows were identical from
  $n_{bg}=0$ and $10^{14}$ cm⁻³, with 155007 cm²/(V s) and 1.26821 ps at
  $10^{15}$ cm⁻³. The spacer scan correctly retains each sheet's fixed
  background rate and consequently changes. [Background rate](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:293)
  [Zero-density replay](/home/tobias/Projects/FQHE/scratch/review-dis-donors/zero/scans.csv)
- **Schema v1.** All five current sample sheets loaded. Unstated values
  remained `None`, with a clear exception at the point of use. This includes
  missing donor density for explicit Chung realisations, missing setback
  for Pan and missing electron density for Nakamura. Injected values into
  Chung's `[context]` and `[modelled]` left the loaded `Sheet` unchanged.
  The local reader takes the calculated donor distance directly and runs
  its own labelled scan. The parallel gt-sheets adapter requires validated
  hypotheses and explicit caller selections, carries separate well and
  barrier densities, and can consume an explicitly calibrated entry. Its
  Chung grid uses different density points with the same nominal 200 nm
  barrier depth. These are integration differences and do not enter the
  verdict. [Local reader](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:65)
  [gt-sheets adapter](/home/tobias/Projects/FQHE/src/gt-sheets/disorder.py:186)
- **Chung.** At $n_d=n$, the remote-only mobility is $4.18657\times10^8$
  cm²/(V s), or 11.6294 times the stated $36\times10^6$. At $10^{13}$ cm⁻³
  the ratio is 0.653975–0.714221 across the donor grid. Halving the stated
  mobility in a scratch copy doubled the reported ratios and left all
  forward outputs and scan points identical. This run is an unfitted
  consistency scan with roughness omitted and no measured quantum lifetime.
  My independent square-well quadrature with the same slab geometry agreed
  across the full grid to 0.024% in mobility and 0.005% in quantum lifetime.
  [Stored scan](/home/tobias/Projects/FQHE/runs/dis-donors/chung-2021-n1.0/scan_grid.csv)
  [Square-well quadrature log](/home/tobias/Projects/FQHE/scratch/review-dis-donors/chung_rates.log)

## Calibration readiness and minors

- **Calibration.** The rate calculation supports an explicit later solve.
  At fixed donor density, envelope, screening, roughness and depth profile,
  $r_t=r_{t,\rm fixed}+A_t n_{bg}$, so
  $n_{bg}=(e/(m^*\mu_0)-r_{t,\rm fixed})/A_t$ with $\mu_0$ in SI units.
  $A_t$ is the sum of the per-density slab rates weighted by the fixed
  density ratios. A positive slope and a nonnegative solution are needed.
  The synthetic round trip verifies the one-slab inversion. For Chung,
  the downstream potential needs the same well and barrier spectra used
  for the calibration rates. Simply setting a nonzero density on the
  current reference `Sheet` would use a uniform slab in `realise` and
  change the depth profile. Any eventual calibration must follow agreement
  with `xv-mobility` using matched geometry and be recorded as calibrated
  provenance. No real-sample calibration was performed in this review.
  [Rate scan](/home/tobias/Projects/FQHE/src/dis-donors/make_run.py:145)
  [Field synthesis](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:381)
- **Sidecar and grid.** Both runs replayed byte-for-byte, with only the
  generation HEAD changing in the sidecars. The recorded source hash
  prefixes match both code files at `187afdf`. The cell-centre and per-axis
  half-cell displacement convention is correct. The quoted 0.201 nm⁻¹ is
  the per-axis Nyquist frequency. The square Fourier grid retains corner
  modes up to 0.284 nm⁻¹, including 0.113 meV² of the total 0.615 meV²
  roughness variance, so the radial-cutoff comments are incorrect.
  [FFT grid](/home/tobias/Projects/FQHE/src/dis-donors/dis_donors.py:358)
  [Test sidecar](/home/tobias/Projects/FQHE/runs/dis-donors/test-sheet/sidecar.toml)
