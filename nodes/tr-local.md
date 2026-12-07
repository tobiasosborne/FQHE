# Node `tr-local` — Local inhomogeneous magnetotransport on a Hall bar (Route A back end)

Status: `draft` (in progress)
Dependencies / checks: `th-inhomogeneous-transport` (checks), `dis-screening` (input grid interface), `dictionary.tex` (Section *Transport* & *Disorder*).
Code: `src/tr-local/TrLocal.jl` · Tests: `test/tr-local/runtests.jl` · Runs: `runs/tr-local/`

## Statement

Classical linear-response current flow solver for a 2D inhomogeneous local conductivity tensor $\sigma(\mathbf{r})$ ($\rho(\mathbf{r}) = \sigma(\mathbf{r})^{-1}$),
$$\nabla \cdot \mathbf{j} = 0, \qquad \mathbf{j} = \sigma(\mathbf{r})\,\mathbf{E}, \qquad \mathbf{E} = -\nabla\phi,$$
supporting:
1. **Hall-bar geometry** ($[0, L_{\rm bar}] \times [0, W]$, equipotential current contacts at $x=0$ and $x=L_{\rm bar}$, insulating free edges $j_y = 0$ at $y=0, W$, four-terminal voltage probes at separation $L = x_2 - x_1$ returning $R_{xx} = V_{xx}/I$ on top/bottom/symmetrized edges and $R_{xy} = V_{xy}/I$ with $V_{xy} = \phi(x, W) - \phi(x, 0)$).
2. **Periodic-box effective-medium mode** returning the full $2\times 2$ effective conductivity tensor $\sigma_{\rm eff}$ and resistivity tensor $\rho_{\rm eff} = \sigma_{\rm eff}^{-1}$ satisfying $\langle \mathbf{j} \rangle = \sigma_{\rm eff} \langle \mathbf{E} \rangle$.
3. **High-Hall-angle & incompressible limit** ($|\sigma_{xy}| \gg \sigma_{xx}$ and $\sigma_{xx} \to 0$): primal potential and dual stream-function discretisations with exact discrete cancellation of the Hall term on constant-$\sigma_{xy}$ regions and exact discrete Keller–Dykhne–Ruzin duality cross-checks (details to be filled in once finalised).
4. **Route A interface**: reads local filling maps $\nu(\mathbf{r})$ (in-memory or `runs/dis-screening/<case>/` grids with TOML sidecar) and applies a pluggable local constitutive law $\sigma(\nu, T)$ using `dictionary.tex` sign conventions ($\rho_{xy} = +B/(ne) > 0$, $\sigma_{xy} = -ne/B < 0$ for electrons with $B > 0$; on a quantised plateau $\sigma_{xy} = -\nu e^2/h$, $\rho_{xy} = +h/(\nu e^2)$). Any inter-plateau constitutive law is explicitly labelled **modelled**.

## What was built

*(To be completed during implementation.)*

## How it was checked

*(To be completed after running the test suite and benchmark runs.)*

## Results

*(To be completed after running benchmarks, mesh-convergence studies, and the synthetic Route A demo.)*

## Unresolved / failed

*(To be completed upon finishing implementation and verification.)*

## Proposed dictionary entries

*(To be reviewed on completion.)*

## References fetched

None fetched by this node (all cited papers were already present in `refs/`):
- `refs/dykhne-1971-two-phase/paper.pdf` — A. M. Dykhne, *Sov. Phys. JETP* **32**, 63–65 (1971) [*Zh. Eksp. Teor. Fiz.* **59**, 110 (1970)].
- `refs/dykhne-1971-anomalous-plasma/paper.pdf` — A. M. Dykhne, *Sov. Phys. JETP* **32**, 348–351 (1971) [*Zh. Eksp. Teor. Fiz.* **59**, 641 (1970)].
- `refs/dykhne-1994-two-phase/paper.pdf` — A. M. Dykhne and I. M. Ruzin, *Phys. Rev. B* **50**, 2369–2379 (1994).
- `refs/ruzin-1995-semicircle-cond-mat-9408043/paper.pdf` — I. Ruzin and S. Feng, arXiv:cond-mat/9408043 (*Phys. Rev. Lett.* **74**, 154 (1995)).
- `refs/simon-1994-resistivity-cond-mat-9406031/paper.pdf` — S. H. Simon and B. I. Halperin, arXiv:cond-mat/9406031 (*Phys. Rev. Lett.* **73**, 3278 (1994)).
- `refs/pan-2005-density-gradient-cond-mat-0506623/paper.pdf` — W. Pan et al., arXiv:cond-mat/0506623.
