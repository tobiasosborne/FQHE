# Node `tr-local` — Local inhomogeneous magnetotransport on a Hall bar (Route A back end)

- **Status:** `draft`
- **Dependencies / checks:** `th-inhomogeneous-transport` (checks, Eqs. IT.1–IT.6), `dis-screening` (input grid interface `nu.csv` + `sidecar.toml`), `dictionary.tex` (Sections *Transport*, *Disorder*, *Status words*).
- **Code:** `src/tr-local/tr-local.jl` (module `TrLocal`) · **Tests:** `test/tr-local/runtests.jl` (507/507 passing, 36.8 s on 2 threads) · **Runs:** `runs/tr-local/` (generated at commit `e864116`).

---

## Statement

Back end of Route A: stationary linear-response classical dc current flow through a spatially varying $2\times 2$ sheet conductivity tensor $\sigma(\mathbf{r})$ ($\rho(\mathbf{r}) = \sigma(\mathbf{r})^{-1}$),
$$\nabla \cdot \mathbf{j} = 0, \qquad \mathbf{j} = \sigma(\mathbf{r})\,\mathbf{E}, \qquad \mathbf{E} = -\nabla\phi,$$
using exact `dictionary.tex` sign conventions ($\mathbf{B} = B\hat{\mathbf{z}}$, charge $-e$ with $e > 0$):
- Isotropic tensor: $\sigma = \begin{pmatrix}\sigma_{xx} & \sigma_{xy}\\ -\sigma_{xy} & \sigma_{xx}\end{pmatrix}$, $\rho = \begin{pmatrix}\rho_{xx} & \rho_{xy}\\ -\rho_{xy} & \rho_{xx}\end{pmatrix}$, $\sigma_{xx} = \rho_{xx}/(\rho_{xx}^2 + \rho_{xy}^2)$, $\sigma_{xy} = -\rho_{xy}/(\rho_{xx}^2 + \rho_{xy}^2)$.
- For electrons at $B > 0$: $\rho_{xy} = +B/(ne) > 0$, $\sigma_{xy} = -ne/B < 0$. On a quantised plateau at filling $\nu > 0$: $\rho_{xy} = +R_K/\nu$, $\sigma_{xy} = -\nu\,e^2/h$ ($R_K = h/e^2 = 25812.8074593045\,\Omega$, exact 2019 SI / CODATA 2018).
- Hall bar $[0, L_{\rm bar}] \times [0, W]$ with total current $I > 0$ flowing along $+\hat{\mathbf{x}}$ and voltage probes at $0 \le x_1 < x_2 \le L_{\rm bar}$ ($L = x_2 - x_1$):
  $$R_{xx}^{\rm bot} = \frac{\phi(x_1, 0) - \phi(x_2, 0)}{I}, \qquad R_{xx}^{\rm top} = \frac{\phi(x_1, W) - \phi(x_2, W)}{I}, \qquad R_{xx}^{\rm sym} = \frac{R_{xx}^{\rm bot} + R_{xx}^{\rm top}}{2},$$
  $$R_{xy}(x) = \frac{\phi(x, W) - \phi(x, 0)}{I}.$$
- **Modes delivered:**
  1. **Hall-bar solver** (`solve_hallbar`): equipotential current contacts (`:equipotential`, default), uniform current injection (`:uniform_current`), or custom Dirichlet stream profile (`:custom_stream`, dual only); insulating free edges $\mathbf{j}\cdot\mathbf{n} = 0$ at $y = 0, W$; noninvasive point probes and optional finite-width floating equipotential voltage probes (`FloatingProbe`, primal).
  2. **Periodic-box homogenisation** (`solve_periodic`): full $2\times 2$ effective tensors $\sigma_{\rm eff}$ and $\rho_{\rm eff} = \sigma_{\rm eff}^{-1}$ satisfying $\langle\mathbf{j}\rangle = \sigma_{\rm eff}\langle\mathbf{E}\rangle$.
  3. **Complementary dual diagnostics** (`solve_hallbar_dual_check`, `solve_periodic_dual_check`): run both dual stream-function and primal potential formulations on the identical grid to quantify discretisation discrepancy (and obtain exact upper/lower variational bounds at $B = 0$).
  4. **Route A interface** (`load_filling_map`, `route_a_hallbar`, `route_a_periodic`, `tile_to_hallbar`): reads `runs/dis-screening/<case>/` (`nu.csv` or `nu.npy` + `sidecar.toml`) or in-memory matrices, applies any pluggable local constitutive law `(nu, T) -> (sxx, sxy)` (in $e^2/h$), and returns Hall-bar resistances in `:R_K` or `:ohm` (or periodic effective tensors in `:e2_h` or `:siemens`). All built-in constitutive laws are explicitly tagged `status = "modelled"`.

### Discretisation and why it stays accurate as $|\sigma_{xy}|/\sigma_{xx} \to \infty$

Writing $\sigma = \sigma^S + \sigma_A J$ with $J = \begin{pmatrix}0 & 1\\ -1 & 0\end{pmatrix}$ and $\sigma_A = \tfrac{1}{2}(\sigma_{xy} - \sigma_{yx})$, the PDE is an advection–diffusion equation $-\nabla\cdot(\sigma^S\nabla\phi) + \mathbf{v}\cdot\nabla\phi = 0$ with incompressible velocity $\mathbf{v} = (-\partial_y\sigma_A, \partial_x\sigma_A)$. Unstabilised central differencing or bilinear $Q_1$ Galerkin FEM violates the discrete maximum principle whenever the cell Péclet number $\mathrm{Pe}_e = |c_e|/g_e \gg 1$ (e.g. across a sharp jump $\Delta\sigma_{xy}$ between plateaus at small $\sigma_{xx}$), producing $2h$ sawtooth oscillations along phase interfaces and a catastrophic $O((\Delta\sigma_{xy})^2/\sigma_{xx})$ blow-up of $\sigma_{xx}^{\rm eff}$ (verified below: $7.22\times 10^5\,e^2/h$ instead of $1/3\,e^2/h$ at $\sigma_{xx}=10^{-8}$).

We use **vertex-centred conservative finite volumes with Scharfetter–Gummel (SG) exponential fitting** (`scheme = :sg`, default; `scheme = :central` and periodic `scheme = :q1` retained for low-Péclet checks and comparison):
1. Integrating $\mathbf{j}^A = -\sigma_A\nabla^\perp\phi$ over the dual control volume around node $u$ cancels all cell-centre potentials pairwise around every loop, yielding exact edge chiral conductances $c_{u\to v} = \sigma_A^{(L)} - \sigma_A^{(R)}$ (vacuum $\sigma_A = 0$ outside free edges). Thus:
   - On constant-$\sigma_{xy}$ plateaus, $c_{u\to v} \equiv 0$ identically (zero roundoff pollution).
   - At every node, $\sum_{v} c_{u\to v} \equiv 0$ identically (exact shift invariance $\phi \to \phi + \text{const}$).
2. Combining symmetric parallel edge conductance $g_e = (h_e^*/h_e)\tfrac{1}{2}(\sigma_{xx}^{(L)} + \sigma_{xx}^{(R)})$ with $c_e$ via the Bernoulli function $B(x) = x/(e^x - 1)$ gives directed edge flux
   $$I_{u\to v} = g_e B(-c_e/g_e)\,u_u - g_e B(+c_e/g_e)\,u_v.$$
   This is strictly conservative ($I_{v\to u} = -I_{u\to v}$), yields a **strict M-matrix** for all isotropic tensors (discrete maximum principle, zero oscillations for any $\beta = |\sigma_{xy}|/\sigma_{xx}$, including $\sigma_{xx} = 0$), is **second-order accurate $O(h^2)$** when $\mathrm{Pe}_e \ll 1$ since $B(x) = 1 - x/2 + x^2/12 + O(x^4)$, reproduces **1D exponential boundary layers nodally exactly** at arbitrary Péclet number, and smoothly reduces to the chiral edge-state network $I_{u\to v} = \max(c_e,0)u_u + \min(c_e,0)u_v$ as $g_e \to 0^+$.
3. **Why `:dual` (resistivity / stream function $\psi$) is the default for Hall bars:**
   Setting $\mathbf{j} = J\nabla\psi = (\partial_y\psi, -\partial_x\psi)$ and $\mathbf{q} = J\mathbf{E} = (E_y, -E_x) = -\tilde\rho\nabla\psi$ with $\tilde\rho = J^T\rho J = \begin{pmatrix}\rho_{yy} & -\rho_{yx}\\ -\rho_{xy} & \rho_{xx}\end{pmatrix}$ ($\tilde\rho = \rho$ in the isotropic case), $\nabla\cdot\mathbf{q} = (\nabla\times\mathbf{E})_z = 0$ has the exact same operator form as the primal problem, with critical advantages on Hall bars:
   - Insulating free edges $y = 0, W$ become **exact Dirichlet conditions** ($\psi = 0, I$), so $\psi_{i+1} - \psi_i \equiv 0$ along $y = 0, W$ and the $O(h_x/(W\max(1,\beta)))$ free-edge tangential SG shunt error present in `:primal` vanishes **identically**.
   - Equipotential contacts $x = 0, L_{\rm bar}$ ($E_y = q_x = 0$) become **exact natural zero-flux conditions**.
   - Inside a strictly dissipationless quantum Hall plateau ($\sigma_{xx} = 0, \sigma_{xy} = -\nu e^2/h \ne 0$), $\rho_{xx} = 0, \rho_{xy} = +R_K/\nu$ remains completely finite.
   - Conservative nodal dual reactions $Q = A_0\psi$ along $y = 0, W$ and cut fluxes $V_{xy}(c)$ satisfy Kirchhoff's loop law $V_{xx}^{\rm bot} - V_{xx}^{\rm top} = V_{xy}(x_2) - V_{xy}(x_1)$ to machine precision ($\sim 10^{-15}$).
   - For strictly dissipationless constant-Hall interiors ($\sigma_{xx} = 0, c_e = 0$ on all incident edges), zero rows are decoupled from active boundary/interface equations and replaced by a discrete 5-point Laplace harmonic fill (`harmonic_fill_zero_rows`), keeping UMFPACK LU nonsingular without leaking any current.
   - `:primal` is retained and automatically selected by `formulation = :auto` when vacuum holes ($\det\sigma = 0$) or finite-width `FloatingProbe` electrodes are present. General off-diagonal symmetric anisotropy $\sigma_S = \tfrac{1}{2}(\sigma_{xy} + \sigma_{yx}) \ne 0$ is supported via exact $Q_1$ diagonal cell couplings.

---

## What was built

| Path | Role |
|---|---|
| `src/tr-local/tr-local.jl` | Module `TrLocal` entry point and exports |
| `src/tr-local/tensors.jl` | Exact 2019 SI constants (`R_K`, `G_K`, `E_CHARGE`, `H_PLANCK`, `K_BOLTZMANN`), `ConductivityField`, `from_resistivity`, `dual_resistivity_field`, passivity validation, Onsager reversal, unit conversion |
| `src/tr-local/fvm.jl` | Safe `bernoulli` / `sg_coeff`, bounded and periodic FVM assemblers (`:sg`, `:central`), decoupled `harmonic_fill_zero_rows`, diagnostic bilinear `solve_periodic_q1` |
| `src/tr-local/solvers.jl` | `solve_hallbar` (`:dual`, `:primal`, `:auto`; `:equipotential`, `:uniform_current`, `:custom_stream`; `FloatingProbe`), `solve_periodic`, dual-check wrappers |
| `src/tr-local/exact.jl` | Closed-form verification formulas only (Dykhne 1971a/b, Dykhne–Ruzin 1994, Ruzin–Feng 1995 Eq. 6 determinant law, Möbius transform Eq. IT.3, 1D gradient Eq. IT.6) |
| `src/tr-local/route_a.jl` | `FillingMap`, `load_filling_map` (`dis-screening` CSV/NPY + TOML), `write_filling_map`, `tile_to_hallbar`, pluggable `ModelledConstitutiveLaw` builders (`status = "modelled"`), `route_a_hallbar`, `route_a_periodic`, `synthetic_filling_map` (`status = "SYNTHETIC"`) |
| `src/tr-local/run_benchmarks.jl` | Reproducible driver writing all benchmark CSVs and synthetic Route A demo to `runs/tr-local/` (runs in ~91 s on 2 threads, < 1 GB RAM; no `bin/heavy` needed) |
| `test/tr-local/runtests.jl` | 9 physics testsets (507 assertions); runs in **36.8 s** via `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/tr-local/runtests.jl` |
| `runs/tr-local/benchmarks/` | 8 benchmark CSV tables + `sidecar.toml` |
| `runs/tr-local/demo_synthetic_bscan/` | **SYNTHETIC** Route A Hall-bar $B$-scan (`trace.csv`, `sample_nu_one_third/{nu.csv,sidecar.toml}`, `sidecar.toml`) |

---

## How it was checked

All 507 assertions in `test/tr-local/runtests.jl` pass (36.8 s on 2 threads, commit `e864116`):

| # | Testset | Exact result / source | Observed accuracy | Tolerance |
|---|---|---|---|---|
| 1 | Sign conventions & tensor algebra (48) | `dictionary.tex` Transport; exact SI $R_K$; $B(-x)-B(x)=x$ | $R_K$ to $10^{-12}$, inversion to $10^{-15}$, $B(x)$ overflow-safe to $\pm 10^4$ | `rtol=1e-12..1e-15` |
| 2 | Homogeneous Hall bar, $\beta \le 10^8$ & $\infty$, inclusions, Onsager, probes (201) | $R_{xx}=\rho_{xx}L/W$, $R_{xy}=\rho_{xy}$; Onsager $R_{2t}(+B)=R_{2t}(-B)$; $y$-mirror swap | `:dual` `:uniform_current` $\le 3.6\times 10^{-15}$ (all aspect ratios, $\beta\le 10^8$); `:dual` `:equipotential` ($d=4W$) $R_{xx}$ $\le 8.2\times 10^{-12}$, $R_{xy}$ $\le 1.5\times 10^{-7}$, KVL $\le 3.4\times 10^{-14}$; $\beta=\infty$ ($\sigma_{xx}=0$, $\nu=1,1/3,2/5$) exact $0.0$ / $R_K/\nu$ with Rendell–Girvin hot spots at $(0,0),(L_{\rm bar},W)$; spanning $\sigma_{xx}=0$ strip exact $<10^{-13}$; vacuum hole zero interior current; Onsager $<10^{-12}$; point `FloatingProbe` $<10^{-11}$ (width $0.2W$ gives physical $3.7\%$ Hall shorting) | `1e-14..1e-6` (`0.04` coarse puddle, `0.05` finite probe) |
| 3 | 1D stratified medium (5) | Exact continuum parallel/series & Hall layer average; `th-inhomogeneous-transport` line 127 | $B=0$ exact $<10^{-13}$; $B\ne 0$ dual `:central` exact to $4.3\times 10^{-15}$ (`Nx=100`) | `1e-13..0.05` |
| 4 | Dykhne (1971a) $B=0$ duality (22) | Eq. (9) $\sigma_{\rm eff}=\sqrt{\sigma_1\sigma_2}$; Sec. 6 $\sigma(c)\sigma(1-c)=\sigma_1\sigma_2$; Eq. (13) $\exp\langle\ln\sigma\rangle$; Sec. 7 polycrystal $\sqrt{\det\hat\sigma}$ | Chessboard bounds `dual <= exact <= primal` and $\sqrt{\sigma_p\sigma_d}$ exact to $\le 1.2\times 10^{-15}$ (contrast up to $100$); random $50/50$ (8 seeds) $\sqrt{\sigma_p\sigma_d} = 3.0096 \pm 0.0030$ vs $3$; smooth log-symmetric exact to $1.9\times 10^{-14}$; polycrystal within $2\%$ | `1e-12..0.04` |
| 5 | Dykhne (1971b) magnetotransport & Möbius duality (30) | Dykhne (1971b) Eqs. (21)–(23), (29)–(30); Eq. (IT.2)–(IT.3); Simon–Halperin (1994, p. 8) smooth self-dual | Algebraic equivalence $\le 10^{-13}$; chessboard dual/primal bracket exact ($\beta=1,5$); Möbius map of disk inclusion agrees within $1.5\%$–$3\%$; smooth self-dual log-normal ($\beta=100$) $\|\rho_{\rm eff}\| = \sqrt{\rho_0^2+\tilde\rho^2}$ to $8.2\times 10^{-7}$ | `1e-14..0.03` |
| 6 | Dykhne–Ruzin semicircle & extreme $\beta$ (96) | Dykhne–Ruzin (1994) Eqs. (15)–(23); Eq. (IT.4)–(IT.5); Ruzin–Feng (1995) Eqs. (1), (6) | Equal-loss chessboard down to $s=10^{-8}$: SG-primal $= (1/3, -2/3)$ ($\text{sc err } \le 10^{-15}$), SG-dual $= (0.2, -0.4)$ ($\rho=(1,2)$, $\text{sc err } \le 10^{-15}$), while unstabilised $Q_1$ blows up to $7.22\times 10^5$; $C_4$ 13-fraction sweeps $\text{sc err } \le 4.6\times 10^{-5}$; Hall insulator ($\nu=1\to 0$) $\rho_{xy}^*=0.9999\,R_K$ on conducting side; anisotropic random boxes obey Ruzin–Feng Eq. (6) determinant semicircle to $\le 2.7\times 10^{-4}$ | `1e-12..0.02` |
| 7 | Simon–Halperin (1994) & Pan (2005) resistivity law (77) | `th-inhomogeneous-transport` Eq. (IT.6); Simon–Halperin Eqs. (1)–(4), p. 5; Pan (2005) | Eq. (IT.6) dual SG-FVM error $\le 1.7\times 10^{-8}$ for $gW/r \in [0.1, 5\times 10^4]$ (`:custom_stream` $<10^{-12}$); tanh step matches $|\Delta n/n_0|B|d\rho_{xy}/dB|$ within $2\%$; periodic saddle $\omega = 0.529$ vs $0.5$; $\rho_0$-shift invariance $<10^{-11}$; exact $\rho_{xx}^{\rm eff}/\lambda$ scaling invariance $<10^{-11}$ | `1e-12..0.06` |
| 8 | Mesh convergence (8) | Smooth periodic ($\beta\approx 20$) & Hall bar ($\beta\approx 10$) | Periodic SG-primal, SG-dual, and $Q_1$ all converge cleanly at $O(h^2)$ ($p \approx 1.86$–$2.21$); Hall-bar `|dual - primal|` drops monotonically $1.42\times 10^{-3} \to 3.49\times 10^{-4}$ | `p > 1.8` |
| 9 | Route A interface & I/O (21) | `src/dis-screening/io.jl` layout; `dictionary.tex` signs | CSV + TOML round-trip $<10^{-9}$; `:ohm` vs `:R_K` matches $R_K$ to $7\times 10^{-11}$; live test on `runs/dis-screening/demo-synthetic/` ($256\times 256$) succeeded directly | `1e-12..1e-3` |

---

## Results

All units follow `dictionary.tex` (dimensionless conductivities in $e^2/h$, resistances in $R_K = h/e^2$, except the synthetic $B$-scan in SI $\Omega$). Sources in `runs/tr-local/benchmarks/` (`sidecar.toml`, commit `e864116`).

### 1. Homogeneous Hall bar (`homogeneous_hallbar.csv`, $L_{\rm bar}=10, W=1, L=2$, $100\times 10$)

| $\beta = \rho_{xy}/\rho_{xx}$ | Exact $R_{xx}$ ($R_K$) | Exact $R_{xy}$ ($R_K$) | Dual uni relerr $R_{xx}$ | Dual eq relerr $R_{xx}$ | Dual eq abserr $R_{xy}$ | Dual eq KVL | Primal eq relerr $R_{xx}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $2.000000$ | $0.000000$ | $3.55\times 10^{-15}$ | $3.55\times 10^{-15}$ | $8.88\times 10^{-15}$ | $2.74\times 10^{-14}$ | $1.11\times 10^{-14}$ |
| $1$ | $1.414214$ | $0.707107$ | $2.20\times 10^{-15}$ | $2.07\times 10^{-12}$ | $1.51\times 10^{-7}$ | $3.42\times 10^{-14}$ | $1.54\times 10^{-2}$ |
| $10$ | $0.199007$ | $0.995037$ | $1.40\times 10^{-15}$ | $7.10\times 10^{-12}$ | $3.99\times 10^{-8}$ | $1.89\times 10^{-15}$ | $8.83\times 10^{-3}$ |
| $10^2$ | $0.019999$ | $0.999950$ | $0.00$ | $8.08\times 10^{-12}$ | $4.29\times 10^{-9}$ | $4.11\times 10^{-15}$ | $9.89\times 10^{-4}$ |
| $10^4$ | $2.0000\times 10^{-4}$ | $1.000000$ | $1.63\times 10^{-15}$ | $8.20\times 10^{-12}$ | $4.32\times 10^{-11}$ | $4.33\times 10^{-15}$ | $9.62\times 10^{-6}$ |
| $10^8$ | $2.0000\times 10^{-8}$ | $1.000000$ | $6.62\times 10^{-16}$ | $8.20\times 10^{-12}$ | $7.44\times 10^{-15}$ | $6.11\times 10^{-15}$ | $3.75\times 10^{-7}$ |
| $\infty$ ($\nu=1/3$) | $0.000000$ | $3.000000$ | — | $0.00$ (abs) | $0.00$ | $0.00$ | — |

The primal SG error at moderate $\beta$ (`1.54e-2` at $\beta=1, h_x/W = 0.1$) is the exact $O(h_x / (W\max(1,\beta)))$ tangential SG free-edge shunt layer, absent in `:dual`.

### 2. Unstabilised $Q_1$ FEM vs SG-FVM on $\nu = 1 \leftrightarrow 1/3$ chessboard (`q1_vs_sg_chessboard.csv`, $m = 16$, $32\times 32$)

| $\sigma_{xx}^{\rm loc}$ | Exact $(\sigma_{xx}^*, \sigma_{xy}^*)$ | SG-primal $(\sigma_{xx}^*, \sigma_{xy}^*)$ | SG-primal sc err | SG-dual $(\sigma_{xx}^*, \sigma_{xy}^*)$ | SG-dual sc err | Unstabilised $Q_1$ $\sigma_{xx}^*$ |
|---:|:---:|:---:|---:|:---:|---:|---:|
| $10^{-1}$ | $(0.348010, -0.666667)$ | $(0.349114, -0.666667)$ | $3.17\times 10^{-3}$ | $(0.329475, -0.554189)$ | $3.88\times 10^{-4}$ | $0.347772$ |
| $10^{-2}$ | $(0.333483, -0.666667)$ | $(0.333504, -0.666667)$ | $6.32\times 10^{-5}$ | $(0.221664, -0.417502)$ | $3.00\times 10^{-5}$ | $0.772594$ |
| $10^{-3}$ | $(0.333335, -0.666667)$ | $(0.333335, -0.666667)$ | $6.67\times 10^{-7}$ | $(0.202295, -0.401735)$ | $3.18\times 10^{-7}$ | $7.220197$ |
| $10^{-5}$ | $(0.333333, -0.666667)$ | $(0.333333, -0.666667)$ | $6.71\times 10^{-11}$ | $(0.200023, -0.400017)$ | $3.20\times 10^{-11}$ | $7.2150\times 10^{2}$ |
| $10^{-8}$ | $(0.333333, -0.666667)$ | $(0.333333, -0.666667)$ | $9.99\times 10^{-16}$ | $(0.200000, -0.400000)$ | $0.00$ | $7.2150\times 10^{5}$ |

Note the subtle physics of the sharp 4-square corner when $\sigma_{xx}^{\rm loc} \ll h/a$: SG-primal selects symmetric corner mixing in potential (landing on the $\sigma$-semicircle top $(1/3, -2/3)$), while SG-dual selects symmetric mixing in stream function (landing on $(1/5, -2/5)$, whose inverse $\rho = (1, 2)\,R_K$ is the **exact top of the $\rho$-semicircle**!). Both satisfy the exact finite-loss semicircle to $10^{-15}$.

### 3. Dykhne (1971a/b) exact two-phase & smooth duality (`dykhne_1971_zero_field.csv`, `dykhne_1971_magneto.csv`)

- **Zero field** ($N = 64$ chessboard): for $(\sigma_1, \sigma_2) = (1, 4), (1, 25), (1, 100)$, primal gives $2.0110, 5.9620, 18.3410$ and dual gives $1.9891, 4.1932, 5.4523$ (exact variational bounds bracketing $2, 5, 10$), with exact discrete duality $\sqrt{\sigma_p\sigma_d} = \sqrt{\sigma_1\sigma_2}$ to $\le 1.24\times 10^{-15}$. Random $50/50$ ensemble (8 seeds, $64\times 64$, $\sigma_1=1, \sigma_2=9$): $\sigma_p = 3.060 \pm 0.043$, $\sigma_d = 2.964 \pm 0.039$, $\langle\sqrt{\sigma_p\sigma_d}\rangle = 3.0096 \pm 0.0030$ (exact $3$). Complementary $c=0.3 / 0.7$: $\langle\sqrt{\sigma_p(0.3)\sigma_d(0.7)}\rangle = 3.0048 \pm 0.0011$ (exact $3$). Smooth log-symmetric: $2.50000000$ (relerr $1.90\times 10^{-14}$).
- **Finite field** ($64\times 64$ chessboard, $\sigma_1 = 1, \sigma_2 = 4$, constant $\beta$, Dykhne 1971b Eqs. 22–23):

| $\beta$ | Exact $(\sigma_{xx}^*, \sigma_{xy}^*)$ | SG-primal | SG-dual | Primal sc err | Dual sc err |
|---:|:---:|:---:|:---:|---:|---:|
| $0.5$ | $(1.6704, -0.6400)$ | $(1.6840, -0.6456)$ | $(1.6567, -0.6352)$ | $7.66\times 10^{-5}$ | $7.54\times 10^{-5}$ |
| $1.0$ | $(1.1662, -0.8000)$ | $(1.1843, -0.8121)$ | $(1.1486, -0.7876)$ | $1.90\times 10^{-4}$ | $1.85\times 10^{-4}$ |
| $5.0$ | $(0.2433, -0.3077)$ | $(0.2738, -0.3538)$ | $(0.2105, -0.2719)$ | $1.07\times 10^{-3}$ | $8.21\times 10^{-4}$ |
| $20.0$ | $(0.0601, -0.0798)$ | $(0.0739, -0.1110)$ | $(0.0415, -0.0623)$ | $1.45\times 10^{-4}$ | $8.12\times 10^{-5}$ |

Constant-$\sigma_0$ fluctuating-$\beta$ (Eqs. 29–30, e.g. $\beta_1=2, \beta_2=10$): exact $(0.07779, -0.11321)$, SG-dual $(0.07784, -0.11310)$ (sc err $5.2\times 10^{-4}$), SG-primal $(0.11262, -0.13031)$ (sc err $5.7\times 10^{-5}$). Asymmetric Dykhne–Ruzin ($\sigma_{xx}^{(1)} = 4s, \sigma_{xx}^{(2)} = s$, $s=0.1, 0.02, 0.005$): primal and dual bracket the exact shifted fixed point and hit the finite-loss semicircle to $2.1\times 10^{-5}$ at $s = 0.005$ (slow logarithmic corner convergence as $s\to 0$, per Dykhne–Ruzin Eq. 30). Smooth self-dual log-normal ($\rho_0=5, \tilde\rho=0.05, \beta=100$, Simon–Halperin p. 8): exact $|\rho_{\rm eff}| = 5.000250$; SG-primal $(0.911610, 4.916453)$ and SG-dual $(0.911608, 4.916445)$, both relative error **$8.19\times 10^{-7}$**.

### 4. Dykhne–Ruzin semicircle sweeps (`semicircle_sweep.csv`, $N = 64$)

| Series | Points | Max primal iso sc err | Max dual iso / mean det sc err |
|---|---:|---:|---:|
| $C_4$ $\nu = 1 \leftrightarrow 1/3$, $s = 0.02$ | 13 | $8.27\times 10^{-6}$ | $1.52\times 10^{-5}$ (dual) |
| $C_4$ $\nu = 1 \leftrightarrow 1/3$, $s = 0.005$ | 13 | $5.25\times 10^{-7}$ | $9.95\times 10^{-7}$ (dual) |
| $C_4$ $\nu = 2/5 \leftrightarrow 1/3$, $s = 0.005$ | 13 | $4.18\times 10^{-5}$ | $4.60\times 10^{-5}$ (dual) |
| $C_4$ $\nu = 1 \leftrightarrow 0$, $s = 0.01$ | 13 | $9.34\times 10^{-7}$ | $4.05\times 10^{-7}$ (dual) |
| Random 5 seeds $\nu = 1 \leftrightarrow 1/3$, $s = 0.02$ | 7 | $8.60\times 10^{-1}$ (aniso $0.95$) | **$1.52\times 10^{-4}$** (Ruzin–Feng Eq. 6 det) |

Individual finite random boxes ($64\times 64$, $l_c/L = 0.08$) near percolation are strongly anisotropic (single-seed anisotropy up to $1.60$, violating the isotropy hypothesis IT4), so the isotropic circle formula deviates; the exact anisotropic determinant relation $\det(\hat\sigma_{\rm eff} - c J) = R^2$ (Ruzin–Feng 1995, Eq. 6) holds to $1.14\times 10^{-5}$–$1.52\times 10^{-4}$ across all fractions.

### 5. 1D density gradient Eq. (IT.6) & Simon–Halperin scaling (`linear_gradient_hallbar.csv`, `simon_halperin_scaling.csv`)

- **1D linear gradient** ($\rho_{xy} = 2 + 0.05 x$, $L_{\rm bar}=12, W=1, L=2$, $120\times 20$, equipotential contacts): across $gW/r \in [0.1, 5\times 10^4]$ ($r = 0.5$ down to $10^{-6}$), `:dual` SG-FVM matches Eq. (IT.6) ($R_{xx}^{\rm bot}$ from $1.05083319$ to $0.10000000$, $R_{xx}^{\rm top}$ from $0.95083319$ to $0.00000000$) with maximum relative error **$1.68\times 10^{-8}$** (reaching $5.0\times 10^{-15}$ at $gW/r = 5\times 10^4$ where the physical boundary layer is $10^3\times$ thinner than $\Delta y$). `:primal` SG-FVM has error $1.75\times 10^{-2}$ at $gW/r = 0.1$ dropping to $1.85\times 10^{-13}$ at $gW/r = 5\times 10^4$.
- **Simon–Halperin (1994, p. 5) periodic saddle lattice** ($N = 96$, $\lambda = 1, \rho_0 = 10$): $\rho_{xx}^{\rm eff}/\sqrt{\tilde\rho}$ stays in $[1.367, 1.517]$ over $\tilde\rho \in [0.003, 1.0]$ (log–log slope $\omega = 0.529$ on $[0.003, 0.1]$ vs exact $\omega = 0.5$); primal and dual agree to $6$–$8$ digits.
- **Smooth Gaussian random field** ($N = 96$, 4 seeds, $\tilde\rho/\lambda \in [0.01, 0.30]$):
  - Single-scale ($l_c = 0.05$): `scheme = :central` on $[0.04, 0.30]$ gives **$\omega = 0.246$** (close to Simon–Halperin / Isichenko single-scale percolation prediction $3/13 = 0.231$); `scheme = :sg` gives $\omega = 0.109$ because once `max_pe` exceeds $\sim 5$–$10$, upwind SG adds $O(|\nabla\rho_{xy}|h)$ cross-stream numerical diffusion flooring $\rho_{xx}^{\rm eff} \approx 0.61\lambda$.
  - Two-scale ($l_1 = 0.035, l_2 = 0.18$): `scheme = :central` gives **$\omega = 0.186$** (smaller than single-scale $0.246$, consistent with multi-scale weakening toward $R_{xx} \propto B\,dR_{xy}/dB$, though the modest $5\times$ scale separation is not yet in the asymptotic $(3/13)^2 \approx 0.053$ limit); `scheme = :sg` gives $\omega = 0.073$.

### 6. Mesh convergence (`mesh_convergence.csv`)

Smooth periodic field ($\beta \approx 20$, reference `N = 128` dual central $\sigma_{xx}^{\rm ref} = 0.1712644368$):

| $N$ | SG-primal err (order $p$) | SG-dual err | Central primal err | $Q_1$ FEM err (order $p$) |
|---:|---:|---:|---:|---:|
| 16 | $1.617\times 10^{-2}$ (—) | $1.616\times 10^{-2}$ | $4.621\times 10^{-3}$ | $3.235\times 10^{-3}$ (—) |
| 24 | $7.606\times 10^{-3}$ ($1.86$) | $7.605\times 10^{-3}$ | $1.997\times 10^{-3}$ | $1.364\times 10^{-3}$ ($2.13$) |
| 32 | $4.348\times 10^{-3}$ ($1.94$) | $4.349\times 10^{-3}$ | $1.088\times 10^{-3}$ | $7.280\times 10^{-4}$ ($2.18$) |
| 48 | $1.925\times 10^{-3}$ ($2.01$) | $1.926\times 10^{-3}$ | $4.411\times 10^{-4}$ | $2.803\times 10^{-4}$ ($2.35$) |
| 64 | $1.057\times 10^{-3}$ ($2.08$) | $1.058\times 10^{-3}$ | $2.155\times 10^{-4}$ | $1.248\times 10^{-4}$ ($2.81$) |
| 96 | $4.310\times 10^{-4}$ ($2.21$) | $4.314\times 10^{-4}$ | $5.450\times 10^{-5}$ | $1.413\times 10^{-5}$ ($5.37^\dagger$) |

($^\dagger$ Apparent order $>2$ at $N=96$ reflects proximity to the finite $N=128$ reference.) Smooth Hall bar ($\beta \approx 10$, $N_x = 4 N_y$, $N_y = 8 \to 32$ vs $N_y = 48$ dual SG): dual SG error drops from $1.09\times 10^{-5}$ to $1.90\times 10^{-7}$ ($R_{xy}$ error $2.83\times 10^{-5} \to 4.80\times 10^{-7}$), and primal–dual difference drops $O(h)$ from $1.42\times 10^{-3}$ to $3.49\times 10^{-4}$ (reflecting the $O(h_x/W)$ free-edge shunt in `:primal`).

### 7. SYNTHETIC Route A Hall-bar demo (`runs/tr-local/demo_synthetic_bscan/`)

> **PROVENANCE WARNING:** Both $\nu(\mathbf{r})$ (correlated Gaussian field with hard plateau pinning, $\delta n_{\rm rms}/n_0 = 6\%$, $l_c = 0.22\,\text{mm}$, $n_0 = 1.0\times 10^{15}\,\text{m}^{-2}$, $96\times 24$ bar $4\times 1\,\text{mm}$, $L/W = 1$) and the constitutive law (`plateau_smooth_lockin`, illustrative placeholder gaps $\Delta = 14, 5, 2, 2.5, 6\,\text{K}$ for $\nu = 1, 2/3, 3/5, 2/5, 1/3$, $\sigma_{\rm comp} = 0.12\,e^2/h$, `sxx_floor = 1e-9`) are **SYNTHETIC / MODELLED** placeholders demonstrating the pipeline interface only. Do **not** compare with experiment.

Selected rows from `trace.csv` (58 fields $B \in [3.2, 14.5]\,\text{T}$):

| Feature | $B$ (T) | $\bar\nu$ | $R_{xx}^{\rm sym}$ at $0.10\,\text{K}$ ($\Omega$) | $R_{xy}$ at $0.10\,\text{K}$ ($R_K$) | $R_{xx}^{\rm sym}$ at $0.30\,\text{K}$ ($\Omega$) | $R_{xy}$ at $0.30\,\text{K}$ ($R_K$) |
|---|---:|---:|---:|---:|---:|---:|
| $\nu \approx 1$ | $3.993$ | $1.036$ | $2.63\times 10^{-4\,*}$ | $1.000000$ | $2.63\times 10^{-4\,*}$ | $1.000000$ |
| $\nu \approx 2/3$ | $5.975$ | $0.692$ | $9.46\times 10^{-4}$ | $1.500000$ | $62.89$ | $1.499242$ |
| $\nu \approx 3/5$ | $6.967$ | $0.594$ | $567.27$ | $1.667149$ | $2111.84$ | $1.663365$ |
| $\nu \approx 1/2$ | $8.156$ | $0.507$ | $11703.1$ | $1.875203$ | $11705.4$ | $1.875022$ |
| $\nu \approx 2/5$ | $10.139$ | $0.408$ | $35.50$ | $2.500000$ | $2017.59$ | $2.497487$ |
| $\nu \approx 1/3$ | $12.121$ | $0.341$ | $6.34\times 10^{-4}$ | $3.000000$ | $9.21$ | $2.999970$ |

($^*$ Hits `sxx_floor = 1e-9 e^2/h` at both temperatures since $\Delta_1/(2T) \ge 23.3$.) Disk round-trip from `sample_nu_one_third/` at $T = 0.12\,\text{K}$ gave $R_{xy} = 77438.42\,\Omega$ ($3.000000\,R_K$), $R_{xx}^{\rm sym} = 0.7639\,\Omega$.

**Live inter-node compatibility check** on sibling `dis-screening`'s $256\times 256$ synthetic screening grids (`runs/dis-screening/demo-synthetic/{nu0.325,nu0.500,nu0.675}`, loaded directly with `load_filling_map` and solved via `route_a_periodic` at $T = 0.3\,\text{K}$ with the modelled law above):
- `nu0.325` ($\bar\nu=0.32500$): $\rho_{xy} = 3.00001\,R_K$, $\rho_{xx} = 1.613\times 10^{-3}\,R_K$.
- `nu0.500` ($\bar\nu=0.50000$): $\rho_{xy} = 1.83742\,R_K$, $\rho_{xx} = 5.425\times 10^{-1}\,R_K$.
- `nu0.675` ($\bar\nu=0.67500$): $\rho_{xy} = 1.50001\,R_K$, $\rho_{xx} = 5.383\times 10^{-3}\,R_K$.

---

## Unresolved / failed

1. **Inter-plateau local constitutive law is open / modelled.** As stated in `th-inhomogeneous-transport.tex` (hypotheses IT1–IT2), microscopic clean gaps and screening maps do not determine $\sigma_{xx}(\nu, T)$ or the non-plateau $\sigma_{xy}(\nu, T)$ from first principles. `tr-local` deliberately exposes a pluggable `(nu, T) -> (sxx, sxy)` interface; all built-in laws carry `status = "modelled"`.
2. **Sub-grid upwind cross-stream diffusion in `:sg` on under-resolved smooth random fields.** When $\mathrm{Pe}_e = |\Delta\rho_{xy}|/\tilde\rho \gg 1$ on a *smooth* 2D landscape (thin percolation channels $W \sim \sqrt{\tilde\rho s/H} < h$), `scheme = :sg` remains strictly stable but introduces $O(|\nabla\rho_{xy}| h)$ numerical diffusion (flattening the single-scale Simon–Halperin exponent from $0.246$ with `:central` to $0.109$ with `:sg` at $N=96$). Users studying smooth percolation exponents should monitor `result.max_peclet`, compare `:sg` against `:central`, and refine $h$ so $W \gtrsim h$.
3. **Sharp 4-corner singularity at $\sigma_{xx} \to 0$ with asymmetric phase conductivities ($\sigma_{xx}^{(1)} \ne \sigma_{xx}^{(2)}$).** Near a sharp meeting point of 4 chessboard squares, the continuum corner mixing parameter converges only logarithmically in grid spacing ($\propto \ln(a/h)$, Dykhne–Ruzin 1994 Eq. 30). At fixed uniform mesh and tiny $s$, `:primal` and `:dual` both stay on the exact semicircle (to $10^{-5}$–$10^{-15}$) but approach different corner mixing points (bracketing the exact fixed point from opposite sides). Resolving an extreme asymmetric corner point directly would require locally graded meshes around saddle vertices.
4. **Isolated floating chiral loops at strictly $\sigma_{xx} = 0$ everywhere.** `harmonic_fill_zero_rows` resolves decoupled constant-$\sigma_{xy}$ interior nodes, but if an entire sea separating two plateaus has strictly $\sigma_{xx} = 0$, isolated closed phase boundaries have indeterminate floating potential offsets; UMFPACK raises a clear diagnostic prompting `sxx_reg > 0` (per IT3, take $s_{\min} \downarrow 0^+$ after solving).
5. **Production `dis-screening` maps not yet available.** Only `dis-screening`'s `demo-synthetic` maps existed at run time; Stage-4 integration (`int-first-trace`) will feed real growth-sheet `dis-screening` maps and `cl-gaps` gaps into `route_a_hallbar` / `route_a_periodic`.
6. **Memory / size ceiling of direct sparse LU (UMFPACK).** On 2 threads with $<3\,\text{GB}$ RAM, direct LU handles up to $\sim 256\times 256$ ($\sim 6.5\times 10^4$ nodes) in a few seconds; very large bars ($\gtrsim 512\times 512$–$1024\times 1024$) should use `bin/heavy` (or an iterative/multigrid Krylov solver if ever required).

---

## Proposed dictionary entries

- **Four-terminal voltage sign definitions** (supplement to Section *Transport*, item *Hall bar*): specify explicitly that for current $I > 0$ flowing along $+\hat{\mathbf{x}}$ on $[0, L_{\rm bar}] \times [0, W]$ and probes at $x_1 < x_2$ ($L = x_2 - x_1$), $V_{xx} = \phi(x_1, y_{\rm edge}) - \phi(x_2, y_{\rm edge})$ (distinguishing $R_{xx}^{\rm bot}$ at $y=0$, $R_{xx}^{\rm top}$ at $y=W$, and symmetrised $R_{xx}^{\rm sym} = \tfrac{1}{2}(R_{xx}^{\rm bot} + R_{xx}^{\rm top})$) and $V_{xy}(x) = \phi(x, W) - \phi(x, 0)$, so that $R_{xy} = V_{xy}/I = +\rho_{xy} = +B/(ne) > 0$ for electrons at $B > 0$ with $\mathbf{E} = -\nabla\phi$.
- **Stream function $\psi$** (Section *Transport*): scalar potential (units A) for divergence-free 2D sheet current $\mathbf{j} = (\partial_y\psi, -\partial_x\psi) = J\nabla\psi$, with $J = \begin{pmatrix}0 & 1\\ -1 & 0\end{pmatrix}$, constant along insulating edges ($\psi(x, W) - \psi(x, 0) = I$).

---

## References fetched

None newly downloaded by this node; all cited local copies were read directly from `refs/`:
- `refs/dykhne-1971-two-phase/paper.pdf` — A. M. Dykhne, *Sov. Phys. JETP* **32**, 63–65 (1971) [*Zh. Eksp. Teor. Fiz.* **59**, 110–115 (1970)]: Eqs. (1)–(9), (11), (13), Sec. 6, Sec. 7.
- `refs/dykhne-1971-anomalous-plasma/paper.pdf` — A. M. Dykhne, *Sov. Phys. JETP* **32**, 348–351 (1971) [*Zh. Eksp. Teor. Fiz.* **59**, 641–647 (1970)]: Eqs. (1)–(2), (12)–(14), (20)–(23), (27)–(30). (Note: Eq. (2) uses $\mathbf{j} + \mathbf{j}\times\boldsymbol{\beta} = \sigma_0\mathbf{e}$, matching dictionary $\beta = \rho_{xy}/\rho_{xx} = -\sigma_{xy}/\sigma_{xx} > 0$ for electrons at $B > 0$.)
- `refs/dykhne-1994-two-phase/paper.pdf` — A. M. Dykhne and I. M. Ruzin, *Phys. Rev. B* **50**, 2369–2379 (1994): Eqs. (3)–(4), (8)–(23), (30). (Note: matrix Eq. (4) matches `dictionary.tex`, while text quotes positive $\sigma_{xy} = +\nu e^2/h$; all cited semicircle and fixed-point equations are invariant under $\sigma_{xy} \to -\sigma_{xy}$.)
- `refs/ruzin-1995-semicircle-cond-mat-9408043/paper.pdf` — I. Ruzin and S. Feng, arXiv:cond-mat/9408043 (*Phys. Rev. Lett.* **74**, 154 (1995)): Eq. (1), Eq. (6) (determinant form).
- `refs/simon-1994-resistivity-cond-mat-9406031/paper.pdf` — S. H. Simon and B. I. Halperin, arXiv:cond-mat/9406031 (*Phys. Rev. Lett.* **73**, 3278 (1994)): Eqs. (1)–(4), p. 5 (periodic saddle lattice), pp. 6–7 (single- and multi-scale $\omega$), p. 8 (exact self-dual log-normal identity).
- `refs/pan-2005-density-gradient-cond-mat-0506623/paper.pdf` — W. Pan et al., arXiv:cond-mat/0506623: macroscopic density gradient $R_{xx} \approx \Delta R_{xy}$ and $B$-reversal asymmetry.
