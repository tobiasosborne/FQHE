# dis-donors — donor configurations, bare potential, zero-field lifetimes

Status: draft (not accepted; nothing here is established).

## Statement
From a growth sheet (`data/samples/<sample>/sheet.toml`) and material constants
(`data/materials/gaas.toml`), build ionised-donor / background-impurity /
interface-roughness configurations, the *bare* (unscreened) potential in the
electron plane including the subband form factor, and Born/RPA zero-field
transport and quantum lifetimes $\tau_t,\tau_q$ (mobility $\mu=e\tau_t/m^*$,
Dingle ratio $\tau_t/\tau_q$) from the *same* disorder spectrum, per mechanism.
Measured mobility is only compared with, never fed in.

As of this run `data/materials/gaas.toml` exists (gt-materials: $m^*=0.067\,m_e$,
$\varepsilon=12.6$, $g^*=-0.44$) and is what the tests and run use.
`data/samples/` still contains only `raw/` folders — no `sheet.toml` yet
(gt-experiment) — so the run below uses the clearly labelled test sheet in
`test/dis-donors/sheet_test.toml` (generic $\delta$-doped heterojunction:
$n=n_d=10^{11}\,$cm$^{-2}$, $d_s=80\,$nm, $n_{bg}=10^{14}\,$cm$^{-3}$ modelled,
Fang–Howard $b=0.20\,$nm$^{-1}$). Its numbers are **not any real sample's**.
Switching to a real sample is pointing `make_run.py` at its `sheet.toml`.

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
  base case, `suppressed-longwave` $1-ae^{-q^2\xi^2/2}$ as named modelled
  alternative; background: $n_{bg}\int dz_i\,[e^2 D(q,z_i)/(2\varepsilon\varepsilon_0 q)]^2$
  over the sheet's slab, $D$ as in th-screening Eq. (sc:proj); roughness:
  Gaussian $\Delta,\Lambda$ with coupling $dE/dh$ from the sheet, modelled);
  $T=0$ RPA dielectric function with the full static Lindhard factor and
  $F(q)$ (no local-field correction: modelled); Born lifetimes
  $1/\tau_{q,t}=\frac{m^*}{2\pi\hbar^3}\int d\theta\,S_{\rm scr}(q)\{1,\,1-\cos\theta\}$,
  $q=2k_F\sin(\theta/2)$ — Hwang–Das Sarma (2008) Eq. (1) reduced to $T=0$,
  $\tau_q$ vs $\tau_t$ as in Das Sarma–Stern (1985); FFT realisations (below).
- `src/dis-donors/make_run.py` — writes `runs/dis-donors/<sample>/`:
  `potential_bare_meV.npy` (float64, axis 1 $=x$, axis 2 $=y$, periodic,
  $q{=}0$ removed; this is the format `src/dis-screening/io.jl` already reads),
  `donor_positions_nm.csv` (unbinned), `lifetimes.csv`, `scans.csv`
  ($\mu$ vs $n_{bg}$ by exact rate linearity; vs $d_s$ recomputed),
  `sidecar.toml` (box/grid in nm and $\ell_B$, $E_C$ at $B=5\,$T, seed,
  parameters, units, commit). If a sheet carries a measured $\mu$, the
  $n_{bg}$ that would reproduce it is written to the sidecar labelled
  MODELLED/FITTED, never fed back.
- `test/dis-donors/` — test sheet + 8 pytest tests (below).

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
(bin shift $\le dx/2$; the spectrum is unbiased and $e^{-qd}$ suppresses the
modes where $q\,dx$ is not small — stated in the sidecar), $S_{bg}$ is
interpolated from 300 radial nodes, all $(q,z)$ integrals run in 2048-point
$q$-blocks, and FH form factors are analytic. Peak memory is $O(N^2)$:
the full run now takes 2.2 s and 88 MB RSS under `bin/light` (4 GB cap),
the 8-test suite 4.5 s / 98 MB. A regression test runs `realise()` at the
actual run size. The rewrite also fixed a latent bug in the old Gaussian
synthesis: non-Hermitian random modes followed by `.real` halve the
background/roughness variance; synthesis now goes through the FFT of real
white noise (automatically Hermitian), guarded by the variance test.

## How it was checked
`bin/light -- .venv/bin/python -m pytest test/dis-donors/ -q` → **8 passed in 4.45 s**.
1. *Units/scales:* $\ell_B(5\,{\rm T})=11.47\,$nm, $E_C=9.96\,$meV, sheet parsing exact.
2. *Form factors:* numeric $z$-integrals vs analytic FH $F_d$ (rtol $2\times10^{-3}$)
   and $F$ (rtol $3\times10^{-3}$ for $q\le3.7\times10^8\,$m$^{-1}$; the numeric
   integral is $z$-grid limited at $q=10^9$, 0.8%); $F(0)=1$.
3. *Single donor:* zero-thickness limit vs $-e^2/(4\pi\varepsilon\varepsilon_0\sqrt{r^2+d^2})$
   (rtol $3\times10^{-3}$); Hankel transform of $u_1(q)$ vs real-space integral (3%).
4. *Power spectrum:* 6 remote-only realisations, radial spectrum vs
   $n_d|u_1(q)|^2$: every bin in $3\times10^6<q<4\times10^7\,$m$^{-1}$ within
   $[0.35,3]\times$ analytic, median ratio within 0.25 dex of 1.
5. *Realisation variance + run size (OOM regression):* $N{=}256$, $L{=}4\,\mu$m,
   all mechanisms; $\mathrm{var}(U)$ vs $(1/L^2)\sum_{q\ne0}S(q)$ over the same
   discrete modes within $[0.6,1.6]$ (single realisation, few low-$q$ modes dominate).
6. *Remote mobility asymptotics:* $\mu(d_s)$ for $d_s=80,160,320\,$nm has log-log
   slope 2.79 ($\mu\propto(k_Fd)^3$ up to screening/form-factor corrections);
   small-angle quadrature asymptotic $1.16\times10^7$ and th-screening sc:mob
   $9.87\times10^6\,$cm$^2$/Vs vs full Born $1.45\times10^7\,$cm$^2$/Vs
   (ratios 0.80, 0.68 — order-unity, as an asymptotic formula should be).
7. *Dingle/Matthiessen:* remote $\tau_t/\tau_q=208$ (small-angle), rates add.

## Results
Test sheet only (above), `runs/dis-donors/test-sheet/`, seed 1, commit in sidecar.
Bare potential: $256^2$ on $L=4\,\mu$m ($dx=15.6\,$nm $=50\,d_s$ box), 16004 donors,
$\sigma_U=9.27\,$meV realised vs $10.29\,$meV analytic ($=0.93\,E_C$ at 5 T —
*bare*; screening is dis-screening's job). $k_Fd_s=6.34$, $q_{TF}/k_F=2.54$.

| mechanism | $\tau_t$ (ps) | $\tau_q$ (ps) | $\mu$ (cm²/Vs) | $\tau_t/\tau_q$ |
|---|---|---|---|---|
| remote donors | 551 | 2.65 | $1.45\times10^7$ | 208 |
| background ($n_{bg}=10^{14}$cm$^{-3}$, modelled) | 114 | 28.3 | $2.99\times10^6$ | 4.0 |
| roughness ($\Delta{=}0.3$nm, $\Lambda{=}5$nm, 5 meV/nm, modelled) | 12.7 | 17.8 | $3.32\times10^5$ | 0.71 |
| total | 11.2 | 2.13 | $2.93\times10^5$ | 5.2 |

The total is dominated by the test sheet's invented roughness coupling; it is
not a prediction for any sample. `scans.csv`: $\mu$ falls $3.25\to1.56\times10^5$
for $n_{bg}=0\to10^{15}\,$cm$^{-3}$; remote-$\tau_q$ drives the $d_s$ scan
($\tau_q^{\rm tot}=1.3\to5.1\,$ps for $d_s=40\to320\,$nm). No comparison with a
measured $\mu/\tau_q$ is possible until gt-experiment writes a `sheet.toml`.

## Unresolved / failed
- No real sample yet: the headline check (computed vs measured $\mu$, $\tau_q$)
  is *open*, blocked on gt-experiment `sheet.toml`, not on code.
- Modelled, with unknown error: $T=0$ only (no thermal averaging as in
  Hwang–Das Sarma, no phonons); RPA without local-field correction; roughness
  coupling $dE/dh$ taken from the sheet, not derived from the subband;
  background slab $\pm200\,$nm and $n_{bg}$ are parameters; uniform
  $\varepsilon$ (no dielectric-mismatch image charges); donor layer is a sheet
  (finite-thickness slab factor $(1-e^{-2qt})/(2qt)$, th-screening §⟨2⟩2, not
  yet in the sheet format); correlated donors affect lifetimes via $S(q)$ only,
  realisations are Poisson; variational FH $b$ used only if a sheet omits $b$.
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
