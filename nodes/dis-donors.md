# dis-donors-2 — donor configurations, bare potential, zero-field lifetimes

Status: accepted in round 1 by Sonnet (`reviews/dis-donors-2.md`).

## Restatement (advisor) and changes after round 2

- The ordinary writer uses the stated mobility and quantum lifetime only in
  comparison ratios. Changing measurements left the potential, positions,
  lifetimes and scan predictions unchanged in both writer modes. `scan_run`
  requires an unstated $n_{bg}$ because its reference point uses $n_{bg}=0$.
- `calibrate_background` requires the caller to attest acceptance of
  dis-donors-2 and agreement with xv-mobility for the fixed model. The gate
  checks only that `gate_passed` is `True`. The caller verifies acceptance
  and agreement, and supplies the mobility citation. The function checks
  that the citation is nonblank. Calibration inverts the linear background
  transport rate and returns a
  `[modelled.H_background_calibrated]` entry with `kind = "calibrated"` and
  `calibrated_on`. Its provenance lists the mechanisms included by
  `all_lifetimes` and the exclusions it reports. If roughness is absent,
  pass `accept_excluded=["roughness (no explicit [roughness] table)"]`.
  This acknowledges that the mobility deficit from the excluded mechanism
  is absorbed into $n_{bg}$, as recorded in the entry. On the synthetic
  sheet, $5.75204\times10^{14}\,$cm$^{-3}$
  reproduced the target $200000\,$cm²/(V s) to relative tolerance $10^{-12}$
  using the unrounded density. The synthetic 50 nm well with 200 nm barriers
  at twice the well density and roughness excluded met the same tolerance.
- `S_remote` and `lifetimes` reject correlated donors, including when a
  callback closes over a different, correlated sheet. The explicit
  `all_lifetimes(..., rate_sensitivity=True)` path labels the affected
  remote and total rates. For amplitude 0.9 and correlation length 20 nm,
  it gives remote $\tau_q=23.9584\,$ps, versus 2.64804 ps for Poisson donors.
- An explicit roughness table requires all three parameters and nonblank
  provenance. Adding the synthetic roughness to a temporary copy of the
  Chung sheet gives $310260\,$cm²/(V s) at the reference point in
  `lifetimes.csv`, `scan_grid.csv` and both slices of `scans.csv`. The
  stored field for that test includes the roughness term. The background
  spectra for the well and two barriers are shared by the scan, forward
  rates and potential synthesis.
- Both shipped runs were regenerated at seed 1. The sidecars record
  generation HEAD and full SHA-256 digests for the code and input files.
  The Chung sidecar's `sheet_sha256` (`4ebc3a28…`) identifies the uncommitted
  gt-sheets-2 sheet edit used for the run. The edit changes `[modelled]`
  prose only. Regenerate the sidecar when gt-sheets-2 lands.
  The square grid has a per-axis Nyquist frequency of 0.201062 nm$^{-1}$
  and a maximum radial frequency of 0.284345 nm$^{-1}$.

Interface note for gt-sheets-2. The adapter in `src/gt-sheets/disorder.py`
passes `corr_model=sp.donor_statistics` through `lifetimes` and `S_remote`.
Those APIs refuse correlated hypotheses. Use
`all_lifetimes(..., rate_sensitivity=True)` for labelled correlated rate
sensitivity, or remove the correlated path.

## Statement
From a growth sheet (`data/samples/<sample>/sheet.toml`) and material constants
(`data/materials/gaas.toml`), build ionised-donor / background-impurity /
interface-roughness configurations, the *bare* (unscreened) potential in the
electron plane including the subband form factor, and Born/RPA zero-field
transport and quantum lifetimes $\tau_t,\tau_q$ (mobility $\mu=e\tau_t/m^*$,
Dingle ratio $\tau_t/\tau_q$) from the *same* disorder spectrum, per mechanism.
In ordinary runs, measured mobility and quantum lifetime enter only as
comparison values.

`data/materials/gaas.toml` (gt-materials: $m^*=0.067\,m_e$, $\varepsilon=12.35$
at the time of these runs, $g^*=-0.44$) is what the tests and runs use.
Two runs are delivered: the clearly labelled test sheet in
`test/dis-donors/sheet_test.toml` (generic $\delta$-doped heterojunction:
$n=n_d=10^{11}\,$cm$^{-2}$, $d_s=80\,$nm, $n_{bg}=10^{14}\,$cm$^{-3}$ modelled,
Fang–Howard $b=0.20\,$nm$^{-1}$; **not any real sample**), and
`data/samples/chung-2021-n1.0/sheet.toml` (schema v1, gt-sheets), for which the
sheet states $n$ and the 50 nm well and gives a calculated donor-plane
distance. The sheet leaves $n_d$, $n_{bg}$ and roughness unstated. These
inputs load as `None`, and the run explicitly scans modelled values of
$n_d$ and $n_{bg}$.

Conventions: dictionary 2D Fourier convention; potentials are electron
potential *energies*. The dictionary puts donors at larger $z$ than the
electrons; the code mirrors this (interface $z=0$, envelope on $z\ge0$, donor
sheet at $z=-d_s$). Only $|z-z_i|$ enters any formula, so nothing changes.

## What was built
- `src/dis-donors/dis_donors.py` — loaders for both TOML formats; envelope
  $\rho_z$ (Fang–Howard or square well); donor form factor
  $F_d(q)=\int\!\rho_z e^{-qz}dz$ ($=(b/(b+q))^3$ for FH) and dictionary
  thickness factor $F(q)$ ($=[1+\tfrac98 x+\tfrac38 x^2]/(1+x)^3$, $x=q/b$, FH),
  each with an independent numeric implementation kept for tests; single-donor
  $u_1(q)=-(e^2/2\varepsilon\varepsilon_0 q)e^{-qd_s}F_d(q)$; bare spectra
  $S(q)$ (remote: $n_d|u_1|^2\times$ structure factor, $=1$ for the Poisson
  base case). Background uses $n_{bg}\int dz_i\,[e^2 D(q,z_i)/(2\varepsilon\varepsilon_0 q)]^2$
  over the background slabs, with $D$ from th-screening Eq. (sc:proj).
  `bg_rate_per_density` evaluates the spectrum at unit density and also
  works from $n_{bg}=0$. Roughness uses a Gaussian with $\Delta,\Lambda$
  and coupling $dE/dh$;
  $T=0$ RPA dielectric function with the full static Lindhard factor and
  $F(q)$ (no local-field correction: modelled); Born lifetimes
  $1/\tau_{q,t}=\frac{m^*}{2\pi\hbar^3}\int d\theta\,S_{\rm scr}(q)\{1,\,1-\cos\theta\}$,
  $q=2k_F\sin(\theta/2)$ — Hwang–Das Sarma (2008) Eq. (1) reduced to $T=0$,
  $\tau_q$ vs $\tau_t$ as in Das Sarma–Stern (1985); FFT realisations (below).
- `src/dis-donors/make_run.py` writes `runs/dis-donors/<sample>/` with
  `potential_bare_meV.npy` (float64, axis 1 $=x$, axis 2 $=y$, periodic,
  $q{=}0$ removed; this is the format `src/dis-screening/io.jl` already reads),
  `donor_positions_nm.csv` (unbinned), `lifetimes.csv`, `scans.csv`
  ($\mu$ vs $n_{bg}$ by rate linearity and vs $d_s$ by recalculating the
  remote contribution), `scan_grid.csv` for the two-parameter scan, and
  `sidecar.toml` (box and grid in nm, $\ell_B$ and $E_C$ at $B=5\,$T,
  seed, parameters, units and provenance).
- `test/dis-donors/` contains the synthetic sheet and 24 pytest tests.

Prefactor reconciliation with `nodes/th-screening.tex`: its
$K=e^2/(2\varepsilon\varepsilon_0)$, $u_Z=-(K/q)D$, $P_d=n_d(K^2/q^2)|D|^2$
(Eqs. sc:proj, sc:sheet) is exactly the code's $S_{\rm remote}$ with
$D=e^{-qd_s}F_d$; its screened $P_{d,\rm scr}$ (sc:rates-input) is the code's
$S/\epsilon(q)^2$ in the Thomas–Fermi (Lindhard $=1$, $q<2k_F$) limit; its
$\mu\simeq\frac{8e}{\pi\hbar}(k_Fd)^3/n_d$ (sc:mob) is tested against the full
Born integral below. Code $S(q)$ = th-screening $P_U(q)$.

**OOM incident (2026-12-07) and fix.** The first worker's `realise()` formed
the donor phase sum as an explicit $(N\times N\times N_d)$ array
`exp(-i(QX[...,None]*x + QY[...,None]*y))`. At run size ($N=256$, $L=4\,\mu$m,
$N_d\approx16000$) that is $1.05\times10^9$ complex128 $=16.8\,$GB, plus
$\sim$2 float temporaries of the same shape — $>30\,$GB peak, run uncapped;
the kernel OOM killer killed it at 24 GB. The same code also evaluated
$S_{bg}$ (a 120-depth integral) at all $N^2$ grid modes. Now: donors are
binned to the grid and one FFT gives $\sum_j e^{-i\mathbf q\cdot\mathbf r_j}$
  (bin shift $\le dx/2$ per axis from the cell centre, with $e^{-qd}$ suppressing the
modes where $q\,dx$ is not small — stated in the sidecar), $S_{bg}$ is
interpolated from 300 radial nodes, all $(q,z)$ integrals run in 2048-point
$q$-blocks, and FH form factors are analytic. Peak memory scales as
$O(N^2)$ in the grid size. A regression test runs `realise()` at the
actual run size. The rewrite also fixed a latent bug in the old Gaussian
synthesis: non-Hermitian random modes followed by `.real` halve the
background/roughness variance; synthesis now goes through the FFT of real
white noise (automatically Hermitian), guarded by the variance test.

## How it was checked

After the round-1 acceptance fixes, `bin/light -- .venv/bin/python -m pytest test/dis-donors`
passed all 24 donor tests.

The shared-checkout command `bin/light -- .venv/bin/python -m pytest test/dis-donors test/gt-sheets`
passed all 21 donor tests and 29 of 30 gt-sheets tests in 47.12 s.
The Julia/Python reader comparison failed during import of concurrently
edited `Sheets.jl`, where Julia 1.13 rejects
`Unicode.normalize(::String, ::Symbol; casefold::Bool)`.
The same donor changes passed all 51 tests in 66.55 s against the
tracked gt-sheets snapshot at `25a95c5`.

The suite was rewritten after round 1 so that material normalisations are
checked against numbers computed in the test file from `data/materials/gaas.toml`
values parsed independently. The four added regressions check the writer's
comparison-only use of measurements, the synthetic calibration round trip,
roughness consistency across outputs, and the layered spectrum against
the sum of separately integrated slab spectra (relative tolerance $10^{-14}$).

1. *Units/scales + closed forms:* $\ell_B$, $E_C$, $q_{TF}$, dielectric at
   $q<2k_F$ and $u_1(q)$ vs closed forms typed in the test (rtol $10^{-12}$,
   `atol=0`); a mis-scaled $e$, $\varepsilon$, $m^*$ or $\hbar$ in the code fails.
2. *Form factors:* numeric $z$-integrals vs analytic FH $F_d$ (rtol $2\times10^{-3}$)
   and $F$ (rtol $3\times10^{-3}$ for $q\le3.7\times10^8\,$m$^{-1}$); $F(0)=1$.
3. *Single donor:* zero-thickness limit vs $-e^2/(4\pi\varepsilon\varepsilon_0\sqrt{r^2+d^2})$
   (rtol $3\times10^{-3}$, `atol=0`); Hankel transform of $u_1(q)$ vs real-space (3%).
4. *Power spectrum, exact modes:* 24 remote-only realisations; per-mode
   periodogram $L^2|\mathrm{FFT}(U)/N^2|^2$ vs $n_d|u_1(q)|^2$ averaged over the
   exact modes in each of $\ge6$ bins, tolerance $4\times$ ensemble SEM $+2\%$
   (the reviewer's $0.70\times$ rescaling fails); zero mode identically zero.
5. *Gaussian variance per mechanism:* background-only and roughness-only
   ensembles (24 seeds) vs $(1/L^2)\sum_{q\ne0}S(q)$ per mechanism,
   $4\times$SEM $+3\%$ — a factor-1/2 in either power fails on its own.
6. *Born rates:* (a) constant screened spectrum gives the exact rate
   $m^*S_0/\hbar^3$ (rtol $10^{-9}$, $m^*,\hbar$ from the test); (b) remote
   $\tau_t,\tau_q$ vs an independent `scipy.quad` evaluation of the
   Hwang–Das Sarma Eq. (1) integrand retyped in the test (rtol $2\times10^{-3}$);
   (c) angular quadrature vs 40001-point trapezoid at $d_s=640\,$nm (rtol $2\times10^{-3}$).
7. *Refusals / no defaults:* correlated donors raise in `realise`,
   `all_lifetimes` (without the label flag) and `analytic_variance`; missing
   roughness table leaves the total incomplete, and a partial table or one
   without provenance raises. An $n_{bg}=0$ sheet gives the same per-density
   background rates as the $n_{bg}\ne0$ sheet. All five schema-v1 sample sheets load. Unstated inputs
   are `None` and raise where needed (Chung $n_d$, Pan $d_s$, Nakamura $n$).
8. *Retained:* run-size/OOM regression ($N{=}256$), spacer slope and the two
   asymptotic mobility comparisons (order-unity), Dingle/Matthiessen.

## Results

### Synthetic test sheet

The seed-1 bare potential in `runs/dis-donors/test-sheet/` uses a $256^2$
grid on $L=4\,\mu$m ($dx=15.625\,$nm) with 16004 donors. Its rms is
9.46 meV ($0.93\,E_C$ at 5 T), versus the predicted on-grid rms of
10.49 meV. The remote, background and roughness variances on the grid
are 104.5, 4.97 and 0.615 meV², respectively. The square grid contains
0.113 meV² of roughness variance in modes with $|\mathbf q|>\pi/dx$,
and omits the modes outside its square support. The continuum roughness
variance is $G^2\Delta^2=2.25\,$meV². Here $k_Fd_s=6.34$.

| mechanism | $\tau_t$ (ps) | $\tau_q$ (ps) | $\mu$ (cm²/Vs) | $\tau_t/\tau_q$ |
|---|---|---|---|---|
| remote donors | 549.6 | 2.648 | $1.443\times10^7$ | 207.5 |
| background ($n_{bg}=10^{14}$cm$^{-3}$, modelled) | 111.5 | 28.12 | $2.927\times10^6$ | 3.97 |
| roughness ($\Delta{=}0.3$nm, $\Lambda{=}5$nm, 5 meV/nm, modelled, explicit) | 12.85 | 18.11 | $3.372\times10^5$ | 0.709 |
| total (complete w.r.t. these three) | 11.28 | 2.135 | $2.962\times10^5$ | 5.28 |

The test sheet's synthetic roughness coupling dominates the total. In
`scans.csv`, $\mu$ falls from $3.30\times10^5$ to $1.55\times10^5$ cm²/(V s) for
$n_{bg}=0\to10^{15}\,$cm$^{-3}$, now identical from an $n_{bg}=0$ sheet
(round-1 issue 4, verified end-to-end: both give 155007 cm²/Vs, 1.268 ps at $10^{15}$).

### chung-2021-n1.0 (real sheet; modelled scan)
`runs/dis-donors/chung-2021-n1.0/`. From the sheet alone: $n=1.0\times10^{11}\,$cm$^{-2}$,
50.0 nm square well, donor sheets at the calculated Si:GaAs centre
$d_s=259.395\,$nm from each well edge (both sides; one effective Poisson sheet
of the total density — exact for the symmetric envelope),
$\mu_{\rm meas}=36\times10^6\,$cm²/Vs at 0.3 K (comparison only), $\tau_q$ not
stated. **Not stated, hence scanned as this node's explicit modelled
parameters (decade grids; the Chung-model fitted densities in the sheet's
`[context]`/`[modelled]` are deliberately not used as inputs):**
$n_d/n\in\{1,1.5,2,2.5\}$ total ($n_d\ge n$ = charge-neutrality scale) and
well $n_{bg}\in\{0,10^{13},3\times10^{13},10^{14}\}\,$cm$^{-3}$ ($\times2$ in
200 nm barrier slabs, modelled geometry). No roughness (absent from the
sheet): every total is **incomplete**, every $\mu$ an upper bound w.r.t.
roughness alone.

Remote alone at $n_d=n$: $\tau_t=1.59\times10^4\,$ps, $\tau_q=8.15\,$ps,
$\mu=4.19\times10^8=11.6\,\mu_{\rm meas}$; donors at 259 nm cannot limit
$\mu$ anywhere on the grid. From `scan_grid.csv`:
$\mu/\mu_{\rm meas}=0.65$–$0.71$ at $n_{bg}=10^{13}$, $0.24$–$0.25$ at
$3\times10^{13}\,$cm$^{-3}$ (weak $n_d$ dependence). So within this $T{=}0$
Born/RPA model the measured $\mu$ lies between the $n_{bg}=0$ and
$10^{13}\,$cm$^{-3}$ rows — a consistency statement about a scan, **not a
determination of $n_{bg}$**: the sheet determines neither $n_d$ nor $n_{bg}$,
hence neither $\mu$ nor the potential, and nothing was fitted or selected
against $\mu_{\rm meas}$. $\tau_q=2.8$–$8.1\,$ps over the grid, and the sheet
leaves the measured value unstated. At the reference point ($n_d=n$, $n_{bg}=0$, seed 1),
$\sigma_U=5.47\,$meV realised vs 6.15 meV analytic ($0.54\,E_C$ at 5 T,
*bare*, a scan point, not the sample's field). Consistency: gt-sheets' own
run of this code quotes total $\mu=18.9$–$25.7\times10^6$ for its hypothesis
pairs (sheet `[modelled.H_donor_sheet]` check), matching the
$n_{bg}\approx10^{13}$ rows here.

## Changes after round-1 review
Review: `reviews/dis-donors.md` (GPT-6.2 Sol, FIX NEEDED).
1. **Correlated donors.** `realise`, the donor-inclusive
   `analytic_variance_J2` and the ordinary writer reject
   `suppressed-longwave` with nonzero amplitude. The structure factor
   specifies two-point statistics. A field realisation requires a charge
   configuration law.
2. **Roughness (major 2):** defaults deleted. A `[roughness]` table must state
   all of $\Delta,\Lambda,dE/dh$ (partial → load error) and carries a
   `provenance` string; absent → mechanism not modelled, totals carry
   `complete=False` + `excludes`, in `lifetimes.csv` and the sidecar, which
   also records the values/provenance when present. The fixture comment
   claiming a well-derived coupling fallback is corrected (there is none).
3. **Tests (major 3):** rewritten as listed under "How it was checked"
   (exact-mode ensemble spectra with SEM tolerances, per-mechanism Gaussian
   variances, `atol=0`, exact constant-spectrum rate, independent-quadrature
   Born rates, closed forms from toml-parsed material values).
4. **Zero-background scan.** `bg_rate_per_density` evaluates the slab
   spectrum at a fixed unit density. The scans use this rate independently
   of the sheet's $n_{bg}$. The runs with $n_{bg}=0$ and
   $10^{14}$ sheets give identical scan rows, incl. $10^{15}\,$cm$^{-3}\to$
   155007 cm²/Vs, $\tau_q=1.268\,$ps (reviewer's 155676/1.270 with the older
   $\varepsilon$). Unit test included.
5. **Minors:** angular integral now segmented Gauss–Legendre (geometric
   segments from $\theta=0$; agrees with 72001-point trapezoid to $10^{-7}$ at
   80 nm and with 40001-point trapezoid at 640 nm in tests — the old 721-point
   $\tau_q$ errors are gone); `mu_remote_asymptotic` docstring corrected (exact
   Jacobian + finite TF, ideal planes — not small-angle); sidecars record
   `commit` (HEAD at generation) **plus** sha256 of both source files, which
   identifies the exact generating code (the old sidecar's commit predated its
   code); the sidecar gives the cell-centre convention and per-mechanism
   on-grid variances; measured $\mu$/$\tau_q$ now produce explicit
   comparison lines (sidecar ratios, `scan_grid.csv` column) and are never inputs.
6. **Sample sheets:** "not stated" → `None` →
   clear errors or labelled scans. `load_sheet` parses `[inputs.*]` /
   `[calculated]` minimally (validation stays gt-sheets' reader; switching to
   it is a follow-up). Pan's 220 nm is not used as $d_s$ (plane unstated);
   Nakamura's $n$ is unstated, so no lifetimes are attempted for it.

## Unresolved / failed
- Real-sample calibration remains pending matched-model agreement from
  xv-mobility. The independent checks will use the
  low-field SdH quantum lifetime and the high-field trace recomputed with
  half and twice the calibrated density.
- Chung $n_d$, $n_{bg}$, roughness: not stated in the sheet; the $\mu$
  comparison above is a scan-consistency statement, not a same-sample
  prediction. $\tau_q$ is not stated for any sample (extracting it from
  Chung's SdH trace is outside this node).
- Modelled, with unknown error: $T=0$ only (no thermal averaging as in
  Hwang–Das Sarma, no phonons); RPA without local-field correction; roughness
  coupling $dE/dh$ taken from the sheet, not derived from the subband;
  background slab extents and $n_{bg}$ are parameters; uniform
  $\varepsilon$ (no dielectric-mismatch image charges); donor layer is a sheet
  (finite-thickness slab factor $(1-e^{-2qt})/(2qt)$, th-screening §⟨2⟩2, not
  implemented); square-well envelope neglects barrier penetration and Hartree
  (sheet hypothesis H_envelope flags this as not small for Chung);
  variational FH $b$ (modelled) used only if a sheet omits $b$.
- For square wells $d_s$ must be the setback to the well edge (the full $D$
  integral then handles the centre offset, cf. th-screening on $d$ vs $d_s$).

## Proposed dictionary entries
- $D(q,z_i)=\int dz\,\rho_z(z)e^{-q|z-z_i|}$ (donor/impurity form factor;
  th-screening already uses it), and $F_d(q)=D$ at the donor plane factored by $e^{-qd}$.
- Bare disorder spectrum $P_U(q)$ (th-screening notation; code name $S(q)$),
  J²m², with $C_U(r)=\int d^2q\,P_U e^{iq\cdot r}/(2\pi)^2$.
- $d$ = donor-plane to electron-envelope distance entering $e^{-qd}$, distinct
  from the growth-sheet setback $d_s$ when the envelope has finite extent.

## References fetched
None this session. Used from `refs/` (read locally): Hwang & Das Sarma,
arXiv:0804.4684 (`refs/hwang-2008-mobility-0804.4684`), Eq. (1) for the Born
rate; Das Sarma & Stern, PRB 32, 8442 (1985)
(`refs/dassarma-1985-lifetimes`) for $\tau_q$ vs $\tau_t$. Ando–Fowler–Stern
is present (`refs/ando-1982-electronic-properties`) but no equation from it is
relied on beyond th-screening's citations; the FH form factors are verified
against direct numerical integration in the tests instead.
