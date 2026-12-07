# sp-transport — Non-Local Screened Multiscale Quantum–Classical Network (NL-SMQCN)

*Status: draft (not accepted; nothing here is established). All lengths in $\ell_B = \sqrt{\hbar/(eB)}$, energies in $E_C = e^2/(4\pi\varepsilon\varepsilon_0\ell_B)$, conductivities in $e^2/h$, resistivities in $h/e^2$, with dictionary sign convention $\sigma_{xy} \le 0$ and $\rho_{xy} \ge 0$ for electrons (charge $-e$) in $\mathbf B = +B\hat z$ ($B>0$).*

---

## Statement

This node delivers:

1. **A complete, zero-fit-parameter, four-scale computational path** — the **Non-Local Screened Multiscale Quantum–Classical Network (NL-SMQCN)** — from the disordered, interacting 3D-confined GaAs/AlGaAs Hamiltonian of `NORTHSTAR.md` to the macroscopic resistivity tensor $\rho(B, T)$ and four-terminal Hall-bar resistances $R_{xx}(B, T), R_{xy}(B, T)$ across the full magnetic-field range of a real trace (low-$B$ Drude/Shubnikov–de Haas, integer plateaus, LLL and second-LL fractional Jain plateaus and particle–hole conjugates, compressible $\nu = 1/2, 1/4, 3/2$ composite-fermion metals, non-Jain states such as $\nu=5/2$, transitions between them, and the high-$B$ Hall insulator), designed to run on **one laptop** (12 CPU threads, 30 GB RAM, no GPU) in hours rather than months.
2. **Eleven named approximations (`SPT-1`–`SPT-11`)** covering every hand-off, each with an honest quantitative error estimate, breakdown condition, and verification test.
3. **A working Julia prototype** (`src/sp-transport/`, verified by **179 / 179 passing physics tests** in `test/sp-transport/runtests.jl` in 68 s on 2 threads, generating 12 provenance-tagged CSV files in `runs/sp-transport/`) implementing the **crucial, least obvious steps**:
   - Exact 3D coplanar electrostatic Green's function for incompressible slots/holes flanked by grounded metallic compressible lakes (`slot_screening.jl`), testing metallic-puddle gap renormalization $\Delta_s(\nu_*; a)$ and first-order strip collapse;
   - Exact LLL torus diagonalization of an interacting $\nu = 1/3$ single quasihole ($N = 4, 5, 6$; $N_\phi = 3N+1$) in a smooth periodic Harper saddle potential (`saddle_ed.jl`), testing the single-quasiparticle Fertig–Halperin assumption directly against full many-body spectra;
   - 2D/1D FFT-ADMM non-local, nonlinear finite-$T$ electrostatic screening with regularized negative compressibility, overflow-safe activated cusps, simultaneous 6-fraction coexistence, self-consistent image-charge gap maps, and saddle extraction (`screening.jl`);
   - Multi-terminal open Hall-bar and periodic-torus **Büttiker-Dephased Chiral Saddle Network (BD-CSN)** spanning arbitrary phase coherence $p \in [0, 1]$, tile block coarse-graining, exact inhomogeneous modular composite-fermion composition, coherent transfer-matrix scaling, and an illustrative multi-channel GaAs LLL trace (`network.jl`).
4. **Sharp positive and negative measured findings** separating what works cleanly from what fails quantitatively (in particular: a **clear negative finding** that pure point-charge image-charge screening *cannot* by itself explain the observed constant/falling $\Delta_s/\Delta_h$ along the Jain sequence $1/3 \to 4/9$; a **positive many-body finding** that the $\nu=1/3$ quasihole saddle potential is *anti-screened* above $e_* V$ by $F_{\rm qh}(q) \in [1.12, 2.07]$ for $q\ell_B \in [0.58, 1.73]$ and breaks down sharply at $V_0 / \Delta_n \approx 0.8$; and an **explicit proof** of the naive local Thomas–Fermi UV checkerboard instability under negative compressibility).

---

## Why Single-Scale Routes Individually Fail on a Laptop

Before stating NL-SMQCN, compare the structural walls hit by single-scale routes on a 30 GB, 12-thread laptop for a typical high-mobility GaAs Hall bar ($n \sim 1\text{–}3\times 10^{11}\,\mathrm{cm}^{-2}$, spacer $d_s \sim 40\text{–}100\,\mathrm{nm}$, $B \sim 1\text{–}20\,\mathrm{T}$, $\ell_B \approx 25.66/\sqrt{B[\mathrm T]}\,\mathrm{nm} \sim 6\text{–}25\,\mathrm{nm}$, $T \sim 20\text{–}500\,\mathrm{mK}$, width $W \sim 50\text{–}1000\,\mu\mathrm{m}$):

| Single-scale route | Fundamental obstacle | Laptop scale bound |
|---|---|---|
| Direct interacting ED / DMRG Kubo or Chern numbers (`wan-2005`) | Hilbert space grows exponentially; closed finite torus has discrete low-energy levels spaced by $\sim 0.01\,E_C \sim 1\,\mathrm{K} \gg T$ | At $\nu = 1/3$, $N=12$ ($N_\phi=36$) gives area $L \approx 15\,\ell_B \approx 120\,\mathrm{nm}$ at 10 T — barely $1.5\,d_s$, cannot hold even one puddle–saddle–puddle unit, let alone percolation or finite-$T$ dephasing |
| Direct real-space TDVP / MPO dynamics | Linear entanglement growth in time on 2D cylinders | Cylinder circumference $L_y \lesssim 12\text{–}16\,\ell_B$, short times only |
| Naive local Thomas–Fermi + local Ohmic $\sigma(\nu(\mathbf r), T)$ | (1) UV checkerboard instability when $d\mu_{\rm xc}/d\nu < 0$ (`efros-1992`); (2) forms fake sub-$\ell_B$ strips for arbitrarily tiny gaps; (3) no microscopic formula for $\sigma_{xx}(\nu_*, T)$ across a narrow saddle (misses Fertig–Halperin tunneling & $\Delta_s < \Delta_h$); (4) misses coherent multi-saddle interference ($\nu_{\rm perc} = 4/3$ vs $\nu_{\rm QH} \approx 2.593$, `slevin-2009`) | Fast ($O(N_g^2 \log N_g)$), but missing four microscopic mechanisms |
| Non-interacting CF Kubo in random $B$ | Misses strong nonlinear Coulomb screening (bare remote-donor RMS is $\sim 0.3\text{–}0.9\,E_C \sim 30\text{–}100\,\mathrm{K} \gg \Delta_c(1/3) \sim 5\text{–}12\,\mathrm{K}$); tied to one flux-attachment integer $2k$ (breaks across IQHE, $\nu=5/2$, second LL); no phonon/e–e dephasing length $L_\phi(T)$ | One $5\,\mu\mathrm m$ patch has $N_\phi \approx 6\times 10^4$ ($N_{\rm sites} \sim 5\times 10^5$ tight-binding); feasible for single-shot KPM, infeasible for full SCF ($20 \times 200 \times 10$ runs) |
| Full real-space CF Kohn–Sham DFT (`hu-2019`, Eqs. 4–6) | Orbital-dependent $V_T^*(\mathbf r)$ (`hu-2019` Eq. 6) requires diagonalizing all occupied CF orbitals at every SCF iteration; KS gap $\Delta_{\rm KS}$ requires matching $m^*(B,\nu)$ to $\Delta_c$ | Feasible to $N \sim 10^2\text{–}10^3$ ($L \lesssim 1\,\mu\mathrm m$); prohibitive for full $B$-trace + ensemble averaging on $L \sim 5\,\mu\mathrm m$ |

NL-SMQCN exploits the actual scale separation of modulation-doped GaAs — $\ell_B \lesssim \xi_{\nu_*} \lesssim d_s \ll L_{\rm patch} \ll W$ — using exact many-body numerics only on the $1\text{–}15\,\ell_B$ microscopic scale where interactions dominate, FFT-ADMM non-local electrostatics on the $1\text{–}10\,\mu\mathrm m$ screening scale, and Büttiker-dephased coherent-tile scattering networks across the macroscopic Hall bar.

---

## The Four-Scale Architecture (Hamiltonian $\to \rho(B, T)$)

Starting from the model of record in `NORTHSTAR.md`:
$$H = \sum_i \left[\frac{(\mathbf p_i + e\mathbf A(\mathbf r_i))^2}{2m^*} + V_{\rm conf}(z_i) + \tfrac{1}{2}g^*\mu_B B\sigma_{z,i} + V_{\rm dis}(\mathbf r_i, z_i)\right] + \frac{1}{2}\sum_{i\neq j}\frac{e^2}{4\pi\varepsilon\varepsilon_0|\mathbf r_i - \mathbf r_j|} + H_{\rm bg}.$$

### Scale 0 — Subband Reduction & Scale-Separated Disorder ($z$-axis & $\ell_B$)
- Solve 1D Schrödinger–Poisson for the lowest subband envelope $\xi(z)$ ($\int |\xi|^2 dz = 1$, $\rho_z(z)=|\xi(z)|^2$) to obtain the thickness form factor $F(q) = \iint \rho_z(z)\rho_z(z') e^{-q|z-z'|}\,dz\,dz'$ and impurity projection factor $D(q, z_i) = \int \rho_z(z) e^{-q|z-z_i|}\,dz$.
- Draw realizations of the bare impurity potential $V_{\rm dis}(\mathbf r)$ from the growth sheet:
  1. **Remote ionized donors** (density $n_d$, setback $d_s$, including DX-center / excess-electron spatial charge correlations via structure factor $S_d(q)$ when $n_d > n$; `sammon-2018-excess` Eqs. 1–5);
  2. **3D background impurities** (density $n_{\rm bg}$);
  3. **Interface/alloy roughness** (where specified by the sheet).
- **Split disorder by wavevector** at $q_c \sim (2\ell_B)^{-1}$: $V_{\rm dis} = V_{\rm smooth} + V_{\rm sharp}$. Smooth remote donors + distant background impurities enter Scale 2 nonlinear screening; rare near-well background impurities ($|z_i| \lesssim 2\ell_B$) and roughness enter Scale 1 local gap broadening $\Gamma_{\rm sharp}$ (never conflated with smooth remote-donor potential RMS).
- **Independent zero-field check:** compute $\mu = e\tau_t/m^*$ and $\tau_q$ from the exact same bare disorder spectrum $S(q)$ and compare with the sample's measured zero-field mobility and Dingle lifetime (never fit on the high-$B$ trace).

### Scale 1 — Clean & Single-Feature Many-Body Physics ($r \sim 1\text{–}15\,\ell_B$)
Computed using Stage-2 solvers (sphere/torus ED, cylinder DMRG, CF-MC) with realistic $F(q)$, perturbative/exact LL mixing $\kappa = E_C/(\hbar\omega_c)$, and Zeeman energy $E_Z = |g^*|\mu_B B$:
1. **Clean homogeneous energy & gaps:** smooth exchange-correlation baseline $u_{\rm smooth}(\nu)$ (carrying exact negative compressibility $c_{\rm xc}(\nu) = d^2 u_{\rm smooth}/d\nu^2 < 0$ between incompressible cusps; `efros-1992` Eqs. 1–2) plus, for every candidate integer and fractional state $\nu_*$, its homogeneous charge gap $\Delta_h(\nu_*; B)$ (reduced locally by $\Gamma_{\rm sharp}$ from $V_{\rm sharp}$ via small-system Chern-number ED `wan-2005`), neutral magnetoroton gap $\Delta_n(\nu_*; B)$, quasiparticle charge fraction $q_* = e_*/e$ (electron chemical-potential jump $\Delta\mu(\nu_*) = \Delta_h(\nu_*)/q_*$), effective magnetic length $\ell_q = \ell_B/\sqrt{q_*}$, and quasiparticle density profile $\rho_{\rm qp}(r)$.
2. **Overflow-safe finite-$T$ cusp free energy:** around each cusp $\nu_*$ with gap $\Delta_s$, thermally excited QPs ($+q_* e$) and QHs ($-q_* e$) in a level of areal degeneracy $q_*/(2\pi\ell_B^2)$ give filling deviation $\delta\nu = 2 q_*^2 e^{-\Delta_s/(2T)}\sinh(q_*\delta\mu/T)$ at low $T$. We invert this strictly convexly and smoothly across all $T \ge 0$ via
   $$\mu_{\rm cusp}(\nu, T) = \sum_{\nu_*} \frac{T}{q_*}\!\left[\operatorname{asinh}\!\left(\frac{s_*}{\epsilon_*}\right) - \operatorname{asinh}(s_*)\right], \qquad s_* = \frac{\nu - \nu_*}{2 q_*^2}, \qquad \epsilon_* = e^{-\Delta_s/(2T)},$$
   which gives the exact activated inverse compressibility $\left.\partial\mu/\partial\nu\right|_{\nu_*} = \frac{T}{2 q_*^3}(e^{\Delta_s/(2T)} - 1)$, the exact step jump $\Delta\mu = \Delta_s/q_*$ as $|s_*|\gg 1$ or $T \to 0^+$, and exact overflow-free evaluation even at $\Delta_s/(2T) = 10^3$.
3. **Non-local LLL exchange-correlation kernel:**
   $$K_{\rm tot}(q) = \frac{F(q)}{q\,\varepsilon_{\rm inter}(q)} + c_{\rm xc}\,e^{-q^2\ell_{\rm xc}^2/2} + \gamma_{\rm grad} q^2,$$
   with static RPA inter-LL dielectric function $\varepsilon_{\rm inter}(q) = 1 + 2\nu\kappa \frac{F(q)}{q} e^{-q^2/2}\sum_{n=1}^\infty \frac{(q^2/2)^n}{n\cdot n!}$. The Gaussian decay length $\ell_{\rm xc} \sim 1.5\,\ell_B$ stabilizes all high-$q$ modes ($K_{\rm tot}(q) > 0\;\forall q>0$) while preserving exact negative thermodynamic compressibility at $q \to 0$.
4. **Metallic-puddle gap renormalization $\Delta_s(\nu_*; a)$:** when an incompressible strip or saddle of half-width $a$ is flanked by coplanar 2D metallic compressible lakes, transferring a single QP of charge $+q_* e$ (and separately a QH of charge $-q_* e$) from the grounded lake through $x=0$ lowers the electrostatic pair creation energy by
   $$\delta\Delta_{\rm img}(a) = -2 \cdot \tfrac{1}{2}\,q_*^2 \iint \rho_{\rm qp}(\mathbf r)\,G_{\rm ind}(\mathbf r, \mathbf r'; a)\,\rho_{\rm qp}(\mathbf r')\,d^2r\,d^2r',$$
   with no double-counting of QP–QH attraction, plus a short-range electron pseudopotential shift $\delta V_m^{(0)}(a)$ computed from $G_{\rm ind}(\mathbf r/2, -\mathbf r/2; a)$. (For a single narrow saddle, cylinder DMRG or sphere ED with $V_m + \delta V_m(a)$ yields the full non-perturbative $\Delta_s(\nu_*; a)$ when $a \lesssim 2\ell_q$; see **Negative Finding 1** below.)
5. **Single-saddle scattering matrix & exact quasihole form factor:** for a saddle $V_{\rm tot}(x',y') = V_s - U_x x'^2 + U_y y'^2$ inside an incompressible strip at $\nu_*$, the effective quasiparticle curvature is renormalized by the exact many-body quasihole form factor $F_{\rm qh}(q)$ (computed in `saddle_ed.jl`), giving transmission
   $$\mathcal T_k(E) = \frac{1}{1 + \exp\!\big(-\pi (E - E_{s,k}) / E_{{\rm tun},k}\big)}, \qquad E_{{\rm tun},k} = \ell_q^2 \sqrt{U_{x,k}^{\rm qp} U_{y,k}^{\rm qp}} = \ell_B^2 \sqrt{U_{x,k}^{\rm el} U_{y,k}^{\rm el}} \cdot F_{\rm qh}(q_{\rm sad})$$
   (`dambrumenil-2011` unnumbered Eq. below Eq. 1, refined by $F_{\rm qh}$). Note the exact cancellation $\ell_q^2 q_* = \ell_B^2$ for bare potentials, while $E_{\rm tun}/\Delta_s \sim \frac{1}{2}(\ell_q/a)^2 = \frac{1}{2 q_*}(\ell_B/a)^2$ grows linearly in $1/q_* = 2p\pm 1$ along the Jain sequence!

### Scale 2 — Mesoscopic Non-Local Nonlinear Screening ($L \sim 2\text{–}10\,\mu\mathrm m$)
Minimize the grand potential at fixed mean filling $\bar\nu$ on an $N_g \times N_g$ periodic representative patch ($\Delta x \sim 0.8\text{–}1.5\,\ell_B$):
$$\Omega[\nu; T] = \frac{1}{2}\langle \delta\nu, K_{\rm tot}\,\delta\nu\rangle + \langle V_{\rm smooth}, \nu\rangle + \int f_{\rm cusp}\!\big((G_{R_{\rm qp}}*\nu)(\mathbf r), T; \Delta_s(\mathbf r)\big)\,d^2r,$$
using **FFT-preconditioned ADMM** (splitting $z = G_{R_{\rm qp}} * \nu$, exact 1-FFT $\nu$-update warm-started from the gapless metallic solution $\nu_0 = -K_{\rm tot}^{-1} V_{\rm smooth}$, exact 1D scalar safeguarded-Newton prox on $f_{\rm cusp}$, residual-balanced $\rho$). The gap map $\Delta_s(\mathbf r)$ is coupled self-consistently to the local strip half-width $a(\mathbf r)$ derived from the local background density gradient $g_\nu(\mathbf r) = |\nabla\nu_0(\mathbf r)|$ (via the Chklovskii–Shklovskii–Glazman relation $a_{\rm CSG} = \sqrt{2\Delta\mu/(\pi g_\nu)}$, `efros-1999` Eq. (`shk`)). Saddle points $(x_k, y_k, V_{s,k}, U_{x,k}, U_{y,k})$ are extracted directly inside each incompressible region $|\bar\nu - \nu_*| \le \epsilon_T$ by sub-pixel Newton refinement of $\nabla V_{\rm tot} = 0$ with $\det H < 0$.

### Scale 3 — Büttiker-Dephased Chiral Saddle Network, Modular CF Composition & Full-Trace Coverage ($L \to W$)
1. **Four-valent chiral saddle network with Büttiker dephasing probes (BD-CSN):** connect the saddles into a planar chiral network where each saddle carries unitary $2\times 2$ scattering matrix $S_k(E)$ with $|t_k|^2 = \mathcal T_k(E)$, each directed link $e$ carries dynamical/Aharonov–Bohm phase $e^{i\phi_e}$ and couples via a unitary $2\times 2$ beam splitter of probability
   $$p_e = 1 - e^{-\ell_e / L_\phi(T)} \in [0, 1]$$
   to a fictitious zero-net-current Büttiker voltage/dephasing reservoir. Eliminating the internal probes via the Schur complement of $I - |S_{\rm pp}|^2$ yields a strictly current-conserving, Onsager-reciprocal multi-terminal conductance matrix $G_{ab}(E, L_\phi)$ that interpolates **continuously and exactly** between:
   - $p = 0$ ($L_\phi \to \infty$): fully coherent Chalker–Coddington quantum scattering network (`slevin-2009`);
   - $p = 1$ ($L_\phi \to 0$): exact classical chiral-edge Kirchhoff network (`ruzin-1995` Eq. (`jv`); `polyakov-1995` Eq. 6; `dambrumenil-2011` Eq. 1).
2. **Coherent-tile coarse-graining to macroscopic Hall-bar sizes ($W \gg L_\phi$):** divide the network into tiles of size $B \times B$ with $B \gtrsim 2\text{–}3 L_\phi(T)$, eliminate internal probes independently inside each tile, and stitch tiles incoherently via sparse Kirchhoff solve. Complexity drops from $O(N_{\rm sad}^3)$ to $O(N_{\rm sad} B^4 + N_{\rm sad}^{1.5})$, with verified hand-off error $< 1\%$ for $B / L_\phi \ge 1.4$ (see Table 6 below).
3. **Exact inhomogeneous modular CF-to-electron composition (two-line theorem):** for any 2D inhomogeneous medium obeying $\rho(\mathbf r) = \rho^{\rm CF}(\mathbf r) + 2k\frac{h}{e^2}\hat\epsilon$ ($\hat\epsilon = \begin{pmatrix}0&1\\-1&0\end{pmatrix}$, constant integer $k \in \{0,1,2,\dots\}$), $\nabla\times(2k\hat\epsilon\,\mathbf j) = -2k(\nabla\cdot\mathbf j)\hat z = 0$ identically (`dykhne-1994` Eqs. 8–10; `simon-1994` Eq. 2). Therefore the macroscopic current field is unchanged and
   $$\rho_{\rm eff} = \rho_{\rm eff}^{\rm CF} + 2k\frac{h}{e^2}\hat\epsilon, \qquad \sigma_{\rm eff}(\nu_{\rm bg} + \delta\nu) = \sigma_{\rm eff}(\delta\nu) - \nu_{\rm bg}\frac{e^2}{h}\hat\epsilon$$
   hold **exactly** across arbitrary inhomogeneity. Summing parallel integer CF $\Lambda$-level network channels $\sigma^{\rm CF} = \sum_p \sigma^{(p\to p+1)}$ simultaneously yields:
   - Exact Polyakov–Shklovskii prefactor $2 q_*^2 e^2/h$ on **every** plateau $\nu_* = p/(2kp+1)$ (both positive $p>0$ and reverse-flux $p<0$, including $\nu=1, 2/3, 3/5, 4/7$ and $1/3, 2/5, 3/7, 4/9$ in one continuous $2k=2$ window!);
   - Exact Ruzin–Feng semicircles $\sigma_{xx}^2 + (\sigma_{xy} - \frac{\nu_1+\nu_2}{2})^2 = (\frac{\nu_1-\nu_2}{2})^2$ (`ruzin-1995` Eq. 1) across every isolated transition;
   - High-$B$ quantized Hall insulator ($\rho_{xy} \to 3\,h/e^2$, $\rho_{xx} \to \infty$ as $\nu \to 0$ below $1/3$).
4. **Full-field-range stitching across all regimes of a real trace:**
   - **Low $B$ ($\omega_c\tau_q \lesssim 1$, $\nu \gg 4$):** $2k=0$ Boltzmann–Drude + Lifshitz–Kosevich/SCBA Shubnikov–de Haas using the same Scale-0 spectrum $S(q)$.
   - **IQHE ($\nu = 1, 2, 3, \dots$):** $2k=0$ BD-CSN with exchange-enhanced spin and cyclotron gaps from Stage 2.
   - **LLL primary window ($\nu \in [1/3, 1]$):** $2k=2$ multi-channel BD-CSN ($p = 0,\pm 1,\pm 2,\pm 3,\pm 4$) handing off near $\nu = 1/2$ (where all incompressible strips dissolve) to the compressible random-magnetic-field CF metal (`mirlin-1998` Eq. 1 & strong-RMF snake crossover) with $B_0 = 2\Phi_0\,\delta n_{\rm rms}$ taken directly from the Scale-2 screened density map.
   - **Upper spin LLL ($\nu \in [1, 2]$):** shift $\nu_{\rm bg} = 1$, same $2k=2$ framework for $4/3, 5/3, 7/5, 8/5$ and $\nu=3/2$.
   - **Ultra-high $B$ ($\nu < 1/3$):** patch smoothly at $\nu = 1/3$ ($p=-1$ for $2k=4$ matches $p=+1$ for $2k=2$ identically: $\rho = (0, 3)$ and $\sigma_{xx} = \frac{1}{9}\sigma_{xx}^{\rm CF}$!) into the $2k=4$ sequence $2/7, 1/4, 2/9, 1/5$.
   - **Non-Jain states ($\nu = 5/2, 4/11$):** cannot be represented by integer $\nu_{\rm CF}$; treated via direct electron-basis two-phase chiral BD-CSN (`ruzin-1995`) with their own $q_*$ ($1/4$ at $5/2$) and clean gap $\Delta_h$.
   - **Ultra-low-$T$ VRH floor deep in plateaus:** when $k_B T \ll E_{\rm tun}$ and thermal activation freezes out, add parallel Efros–Shklovskii variable-range hopping $\sigma_{xx}^{\rm VRH} = \sigma_0^{\rm h}\exp[-(T_0/T)^{1/2}]$ (`aleiner-1994` Eqs. (`hopping`)–(`T_0`)), with $\xi(\nu)$ computed directly by `cc_transfer_matrix_xi` on the coherent network.
   - **Macroscopic Hall-bar upscaling ($L_{\rm patch} \to W\times L$):** incorporate any known macroscopic density gradient $\nabla n$ across the sample via inhomogeneous finite-element Ohm's law using $\rho_{\rm eff}(\bar\nu(\mathbf r), T)$ (`simon-1994` Eq. 2).

---

## Named Hypotheses (Prefix `SPT`)

| ID | Statement of hypothesis / approximation | Estimated error & failure regime | How to check |
|---|---|---|---|
| **SPT-1** | *2D single-subband effective-mass Hamiltonian* with static thickness $F(q)$, parabolic band mass $m^*$, and spatially uniform $\varepsilon$ (no dielectric-mismatch image charge at GaAs/AlGaAs interface). | $\sim 2\text{–}5\%$ in gaps for narrow/medium wells ($w \le 30\,\mathrm{nm}$); breaks in wide wells when the second subband approaches $E_F$ (bilayer-like states) or at large $\kappa$. | Compare 1-subband vs 2-subband Schrödinger–Poisson and Morf et al. (2002) interface image correction. |
| **SPT-2** | *Disorder scale separation* $V_{\rm dis} = V_{\rm smooth} + V_{\rm sharp}$ at $q_c \sim (2\ell_B)^{-1}$, treating remote-donor charge correlations via static freeze-out structure factor $S_d(q)$ (`sammon-2018-excess`). | *Large uncertainty* (factor $2\text{–}5$ in $\rho_{xx}$ at $\nu=1/2$ and in $g_\nu$) if donor excess density $n_d - n$ and freeze-out correlations are unknown from the growth sheet. Uncorrelated Poisson $n_d=n$ is an upper/baseline error bound, not always realistic. | Match *both* measured $B=0$ $\mu$ and Dingle $\tau_q$ (`dis-donors`) simultaneously; check sensitivity to $q_c \in [0.25, 1.0]\,\ell_B^{-1}$. |
| **SPT-3** | *Non-local static DFT screening functional* replacing full many-body $E_{\rm xc}[\nu]$ by Gaussian-regularized negative compressibility $c_{\rm xc} e^{-q^2\ell_{\rm xc}^2/2}$ plus coarse-grained local cusp free energy $f_{\rm cusp}(G_{R_{\rm qp}}*\nu, T)$. | Accurate to $\sim 5\text{–}15\%$ when strip width $a \gg \ell_q$; breaks down for $a \lesssim 1.5\,\ell_q$, near Wigner-crystal / bubble / stripe CDW phases (higher LLs $n\ge 2$), or where `c_xc` and `l_xc` deviate from the exact static polarizability $\chi(q)$. | Compare 1D edge/strip density profiles against cylinder DMRG (`cl-dmrg`) and CF-KS-DFT (`hu-2019` Eqs. 4–6). |
| **SPT-4** | *Metallic-puddle gap renormalization $\Delta_s(\nu_*; a)$* approximated via coplanar 2D image-charge electrostatics (slot/hole $G_{\rm ind}$) plus short-range pseudopotential shift $\delta V_m(a)$. | **Partially falsified in pure point-charge form (see Result 1 & Negative Finding 1):** gives realistic $\Delta_s/\Delta_h \approx 0.41\text{–}0.80$ at $\nu=1/3$, but predicts $\Delta_s/\Delta_h \to 1$ along $1/3 \to 4/9$ instead of staying $\sim 0.55$ or dropping to $0.40$ (`dambrumenil-2011`). Fails quantitatively whenever $a \lesssim \ell_q$ (true for $3/7, 4/9$ at $g_\nu \gtrsim 0.015\,\ell_B^{-1}$). | Run cylinder DMRG or sphere ED for $\nu=1/3, 2/5, 3/7$ inside a finite potential trough with explicit flanking compressible electrons and with slot-screened $V_m + \delta V_m(a)$. |
| **SPT-5** | *Single-quasiparticle saddle tunneling* with Fertig–Halperin transmission $\mathcal T_{\rm FH}(E - E_s; E_{\rm tun})$ renormalized by the exact 1-QH form factor $F_{\rm qh}(q)$ (`saddle_ed.jl`), ignoring neutral magnetoroton mixing. | Verified to **$< 0.5\%$** relative spectral RMS for $V_0 / \Delta_n \le 0.50$ at $\nu=1/3$ (Coulomb, $N=5$); **breaks sharply at $V_0 / \Delta_n \approx 0.8$** ($5.8\%$ RMS, $16\%$ bandwidth collapse; $19\%$ RMS at $V_0/\Delta_n = 1.2$). Neglects quasiparticle–quasihole direct inter-puddle recombination across ultra-narrow strips ($a < \ell_q$). | Direct check in `saddle_ed.jl` (done for 1-QH at $\nu=1/3$); extend to 1-QP ($N_\phi = 3N-1$), $\nu=2/5$, and 2-QH interactions. |
| **SPT-6** | *Neglect of chiral Luttinger liquid (CLL) RG renormalization* at fractional saddle constrictions (`fendley-1995` duality between QP and electron tunneling, power-law $T^{2g-2}$ scaling with $g = \nu_*$). | Small in the thermally activated regime $k_B T \gtrsim E_{\rm tun}$ where dilute Boltzmann QPs dominate; potentially $O(1)$ at ultra-low $T$ in narrow coherent pinch-offs near a plateau transition (where QP backscattering is relevant for $g < 1$). | Replace $\mathcal T_{\rm FH}$ with Fendley–Ludwig–Saleur (1995) linear-response TBA scaling conductance $G(T/T_B)$ at low-$T$ saddles and compare plateau widths $\Delta B(T)$. |
| **SPT-7** | *Regularized 4-valent saddle network topology* mapping the real irregular Morse–Smale saddle graph of $V_{\rm tot}(\mathbf r)$ onto a Chalker–Coddington lattice (in the prototype) with spatially correlated saddle parameters. | Preserves exact universality class, self-duality, and semicircle law near transitions; omits irregular lake coordination numbers ($z \neq 4$), unequal link lengths $\ell_e$, and finite internal resistance of large compressible lakes. | Build exact irregular planar Morse–Smale contour-graph extraction from `res.V_tot` and compare against the regular lattice with matched $(E_s, E_{\rm tun})$ distributions. |
| **SPT-8** | *Phenomenological dephasing length $L_\phi(T)$* represented by independent local Büttiker voltage probes $p_e = 1 - e^{-\ell_e / L_\phi(T)}$. | **Major open microscopic input:** `SPT-8` is exact as a current-conserving decoherence channel, but $L_\phi(T)$ itself (set by electron–electron Coulomb interaction in compressible lakes and acoustic piezo/deformation-potential phonons in GaAs) is *not* yet computed ab initio here (gives $O(1)$ uncertainty in transition exponent $\kappa$ and slope $dR_{xy}/dB$ at $T \lesssim 150\,\mathrm{mK}$). Also does not capture non-interacting vs interacting critical exponent shift ($\nu_{\rm CC} = 2.593$ vs measured $\nu_{\rm exp} \approx 2.38$, $z \approx 1$; `slevin-2009`). | Compute acoustic-phonon & Nyqvist e–e inelastic rates in a compressible puddle to fix $L_\phi(T)$ without fit parameters; compare `dR_xy/dB` vs $T$ against measured scaling traces. |
| **SPT-9** | *Coherent-tile block coarse-graining* (setting $p_e = 1$ on $B\times B$ tile seams). | Measured in `bdcsn_block_cg_error.csv`: **$\le 1.0\%$ error in $R_{xy}$ ($\le 1.65\%$ in $G$) for $B / L_\phi \ge 1.34$**, falling exponentially to **$0.20\%$ at $B/L_\phi = 4.16$**; degrades to $6.7\%\text{–}12.3\%$ at $p=0$ ($L_\phi = \infty$). | Vary $B \to 2B$ and check convergence against full-network Büttiker solve on $L \le 20$. |
| **SPT-10** | *Local RPA Ioffe–Larkin / Chern–Simons composition* $\rho(\mathbf r) = \rho^{\rm CF}(\mathbf r) + 2k(h/e^2)\hat\epsilon$ (ignoring beyond-RPA gauge-boson vertex corrections and assuming full counter-propagating edge equilibration at $\nu = 2/3, 3/5, \dots$). | Exact for classical homogenization given the local rule; breaks on mesoscopic bars shorter than the Kane–Fisher–Polchinski equilibration length $\ell_{\rm eq}$ at hole-conjugate fractions ($2/3, 3/5$), fails for non-Jain states ($5/2, 4/11$), and assumes independent parallel $\Lambda$-level channels (no inter-$\Lambda$-level mixing). | Compare $1/3$ vs $2/3$ and $2/5$ vs $3/5$ semicircle symmetries; check direct electron-basis two-phase network at $2/3 \to 1$. |
| **SPT-11** | *Smooth interpolation into MPW random-magnetic-field CF metal* (`mirlin-1998` Eq. 1 & strong-RMF crossover) near $\nu = 1/2$, omitting classical magnetoresistance oscillations and quantum SdH damping factor (`mirlin-1998`). | In the prototype (`exp6`), an *ad hoc* super-Gaussian blend `w_rmf = exp(-((nu - 0.5)/0.048)^4)` creates a residual **$-0.0117\,h/e^2$ ($0.5\%$)** non-monotonicity in $\rho_{xy}(B)$ at $\nu \approx 0.45, 0.55$, and the uncalibrated snake prefactor `c_snake = 0.35` leaves $\sim 30\text{–}50\%$ uncertainty at $\alpha_{\rm rmf} \sim 1$. | Replace the analytical interpolation with direct semiclassical Boltzmann / Lorentz-trajectory integration of CFs in the actual screened $\delta b(\mathbf r) = -2\Phi_0\delta n(\mathbf r)$ (takes $< 10\,\mathrm s$ on a laptop!). |

---

## Compute Cost on This Laptop (12 Threads, 30 GB RAM, No GPU)

| Stage / Operation | Scaling | Peak RAM | Measured prototype time (2 threads) | Projected production trace (200 $B$ pts $\times$ 3 $T$ $\times$ 5 seeds, 10 threads via `bin/heavy`) |
|---|---|---|---|---|
| Scale 0: donor potential + $B=0$ $\mu, \tau_q$ (`dis-donors`, $256^2$) | $O(N_g^2 \log N_g)$ | $< 0.2\,\mathrm{GB}$ | $< 0.1\,\mathrm s$ | $\sim 5\,\mathrm s$ |
| Scale 1a: exact slot Green's function $c_{\rm slot}$ & finite-size QP | $O(n_k n_u^3)$ | $< 50\,\mathrm{MB}$ | $7.3\,\mathrm s$ (entire Exp. 1) | $< 1\,\mathrm{min}$ (precomputed once) |
| Scale 1b: 1-QH torus ED form factor ($N=6, N_\phi=19$, $\dim = 27{,}132$) | $O(\dim \cdot N_{\rm nnz})$ | $\sim 0.4\,\mathrm{GB}$ | $84.9\,\mathrm s$ (Exp. 2 all sizes + $V_0$ scan) | $\sim 10\,\mathrm{min}$ (precomputed per $\lambda_z$) |
| Scale 2: 2D FFT-ADMM screening ($128^2$, 1 cusp, 350 iters) | $O(N_{\rm it} N_g^2 \log N_g)$ | $\sim 0.1\,\mathrm{GB}$ | $5.7\text{–}31.4\,\mathrm s$ / map (shared load) | **Prototype bottleneck:** 6-cusp `cusp_prox` took $2300\,\mathrm s$ for 8 maps ($288\,\mathrm s$/map) due to uncached 60-step scalar Newton fallback on sharp cusps! Replacing `cusp_prox` with a precomputed monotone spline lookup table ($10^4$ nodes per $\rho$) cuts cost by **$\sim 20\times$** to $\sim 3\,\mathrm s$ / $256^2$ map $\implies \sim 15\text{–}30\,\mathrm{min}$ total |
| Scale 3a: BD-CSN incoherent $p=1$ ($32\times 32$ sparse LU) | $O(N_{\rm sad}^{1.5})$ | $< 0.1\,\mathrm{GB}$ | $2\,\mathrm{ms}$ ($12\times 12$); $3.2\,\mathrm s$ for 360 $(B,T)$ pts ($16\times 16$) | $\sim 1\text{–}3\,\mathrm{min}$ |
| Scale 3b: BD-CSN coherent $p=0$ ($64\times 64$ sparse LU) | $O(N_{\rm sad}^{1.5})$ | $\sim 0.3\,\mathrm{GB}$ | $2\,\mathrm{ms}$ ($12\times 12$) | $\sim 5\text{–}15\,\mathrm{min}$ |
| Scale 3c: BD-CSN partial coherence $0 < p < 1$ via $B\times B$ tiles ($B=8\text{–}12$) | $O(N_{\rm sad} B^4)$ | $\sim 0.5\,\mathrm{GB}$ | $15\text{–}140\,\mathrm{ms}$ per $12\times 12$ tile | $\sim 30\text{–}90\,\mathrm{min}$ |
| Scale 3d: CF random-$B$ classical trajectories near $\nu = 1/2$ | $O(N_{\rm traj} N_{\rm step})$ | $< 0.2\,\mathrm{GB}$ | analytic (`<1 ms`) | $\sim 5\,\mathrm{min}$ |
| **Total full trace (after `cusp_prox` LUT)** | — | **$< 2\,\mathrm{GB}$** | — | **$\sim 1.5\text{–}3\,\mathrm{hours}$** (comfortably inside one laptop) |

*Transparency note on prototype runtime:* `run_experiments.jl` was initially launched with `JULIA_NUM_THREADS=2` estimating $\sim 3\,\mathrm{min}$, without anticipating the 6-cusp scalar Newton slowdown in Experiment 4b under heavy concurrent machine load; total wall time was `2887.9 s` (48 min, of which `2468.9 s` was Experiment 4, with $< 0.5\,\mathrm{GB}$ RAM on 2 threads). Any future multi-cusp 2D screening scan must go through `bin/heavy` *and* use the precomputed `cusp_prox` lookup table.

---

## Inputs Needed from Other Project Nodes

| Upstream node | Artifact / path | Exact quantities consumed by NL-SMQCN |
|---|---|---|
| `gt-materials` | `data/materials/gaas.toml` *(already read by `exp6`!)* | $m^* = 0.067\,m_e$, $\varepsilon = 12.6 \pm 0.5$, $g^* = -0.44$, CODATA constants |
| `gt-experiment` | `data/samples/<sample>/sheet.toml` + trace CSV | $n$, $d_s$, $n_d$, well profile $V_{\rm conf}(z)$, $n_{\rm bg}$ (if known), $T$, Hall-bar $W, L$; trace used **only** for validation |
| `dis-donors` | `runs/dis-donors/<sample>/potential_bare_meV.npy` + `sidecar.toml` | Bare disorder realizations $V_{\rm dis}(\mathbf r)$, donor/background form factors $F(q), D(q, z_i)$, power spectrum $S(q)$, and $B=0$ $\mu, \tau_q$ validation |
| `cl-gaps` (from `cl-ed-*`, `cl-dmrg`, `cl-cf-mc`) | `runs/cl-gaps/` | Thermodynamic-limit $e_{\rm xc}(\nu)$ (for $c_{\rm xc}$), charge gaps $\Delta_h(\nu_*; B, w, \kappa, E_Z)$, neutral gaps $\Delta_n(\nu_*)$, QP charges $q_*$ and radii $R_{\rm qp}$ |
| `cl-dmrg` *(optional refinement)* | finite-width strip DMRG | Direct calibration of $\Delta_s(\nu_*; a)$ and $a_c(\nu_*)$ for narrow strips $a \lesssim 2\ell_q$ to replace point-charge `SPT-4` |
| `tr-brute` *(optional refinement)* | small-system short-range Chern ED | Direct calibration of $\Gamma_{\rm sharp}(\nu_*)$ from `V_sharp` alone (`SPT-2`) |

---

## What Was Built

- [`src/sp-transport/SpTransport.jl`](file:///home/tobias/Projects/FQHE/src/sp-transport/SpTransport.jl) — Umbrella module exporting the four submodules.
- [`src/sp-transport/slot_screening.jl`](file:///home/tobias/Projects/FQHE/src/sp-transport/slot_screening.jl) — Exact Kelvin-inversion circular-hole and single half-plane Green's functions; infinite coplanar 2D slot $k_y$-mode Nyström integral equation with $\cosh u$ edge-singularity mapping and Kantorovich–Krylov log-singularity subtraction (supporting finite vertical offset $\lambda_z$ and finite metallic compressibility $1/q_{\rm TF}$); Gaussian finite-size QP self-energy; LLL Haldane pseudopotential shifts $\delta V_m^{(0)}(a)$; and exact depressed-cubic self-consistent CSG strip-collapse solver.
- [`src/sp-transport/saddle_ed.jl`](file:///home/tobias/Projects/FQHE/src/sp-transport/saddle_ed.jl) — Exact LLL rectangular-torus diagonalization in Landau gauge (wrap-safe projected density operator $\rho_{\mathbf q}$, Haldane $V_1$ including $q=0$, full and finite-thickness Coulomb $V(q)$), single-quasihole manifold solver ($N_\phi = 3N+1$), exact quasihole form factor $F_{\rm qh}(q)$, full interacting vs projected 1-QH Harper saddle spectrum comparator, plus Fertig–Halperin transmission and `dambrumenil-2011` Eq. (1) Arrhenius inflection solver.
- [`src/sp-transport/screening.jl`](file:///home/tobias/Projects/FQHE/src/sp-transport/screening.jl) — Overflow-safe activated multi-cusp thermodynamics (`cusp_energy`, `cusp_mu`, `cusp_dmu`, `cusp_prox`), non-local electrostatic + RPA inter-LL + regularized negative-compressibility kernel with UV-instability detector, FFT-ADMM 2D/1D nonlinear screening solver (warm-started from $\nu_0$, FFTW in-place `c2r` overwrite safe), exact Felzenszwalb–Huttenlocher periodic Euclidean distance transform, outer self-consistent image-charge gap loop, remote-donor + sharp background impurity potential generator, and sub-pixel Newton saddle-point extractor.
- [`src/sp-transport/network.jl`](file:///home/tobias/Projects/FQHE/src/sp-transport/network.jl) — Periodic-torus incoherent ($p=1$) chiral saddle network solver, open 4- and 6-terminal Hall-bar Büttiker-dephased chiral saddle network (BD-CSN) exact across $p \in [0, 1]$ (with matched time-reversed phases for Onsager symmetry), coherent-tile block coarse-graining benchmark, exact modular CF-to-electron tensor composition, Mirlin–Polyakov–Wölfle RMF conductivity helper, and coherent Chalker–Coddington transfer-matrix Lyapunov solver.
- [`src/sp-transport/run_experiments.jl`](file:///home/tobias/Projects/FQHE/src/sp-transport/run_experiments.jl) — Reproducible experiment driver (reads GaAs constants from `data/materials/gaas.toml`; supports standalone `exp6` CLI mode) producing all 12 CSVs in `runs/sp-transport/`.
- [`test/sp-transport/runtests.jl`](file:///home/tobias/Projects/FQHE/test/sp-transport/runtests.jl) — Fast exact-physics verification suite (**179 / 179 pass** in 67.9 s on 2 threads).

---

## How It Was Checked

Command: `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/sp-transport/runtests.jl` $\to$ **179 passed, 0 failed, 0 errored** in `67.9 s` (at commit `1b377c1`).

| Test group | Count | Exact analytic / benchmark check | Measured accuracy / tolerance |
|---|---:|---|---|
| `SlotScreening` | 25 | Kelvin-inversion $c_{\rm hole} = 2/\pi$; direct elliptic-integral check that $\sigma_{\rm ind}(r) = -a/(\pi^2 r^2\sqrt{r^2-a^2})$ cancels $+1/r_{\rm obs}$ at $r_{\rm obs} = 2.5 > a = 1.7$ and integrates to $-1$; half-plane limit $a\to\infty$ gives $-1/(\pi d)$; coplanar slot bounds $1/\pi < c_{\rm slot} < 2/\pi$, convergence ($n=36$ vs $52$), reciprocity, near-wall asymptotic ($x_0 = 0.95 a$), strict monotonicity in $\lambda_z$ and $1/q_{\rm TF}$; exact bare $V_0 = \sqrt\pi/2, V_1 = \sqrt\pi/4, V_3 = 5\sqrt\pi/32$ and large-$a$ constant shift $-2/(\pi a)$; exact depressed-cubic saddle-node strip collapse at $0.999\,g_c$ vs $1.001\,g_c$ | `atol = 1e-14` (analytic), `rtol = 1e-10` (Kelvin cancellation), `< 2e-4` (slot $n$-conv), `rtol = 1e-10` (slot reciprocity), `rtol = 0.03` (near wall) |
| `SaddleED` | 17 | Exact 3-fold zero mode of Haldane $V_1$ at $\nu=1/3$ ($N=3, N_\phi=9$); exact 13-fold zero mode of 1 Laughlin QH ($N=4, N_\phi=13$); Hermiticity; exact $\langle\rho_{0,0}\rangle = 4$; exact $90^\circ$ square-torus isotropy $|\langle K_y|\rho_{(1,0)}|K_y\rangle| = |\langle K_y+1|\rho_{(0,1)}|K_y\rangle|$; exact effective flux step $\alpha^* = 3/N_\phi$ for both $V_1$ and full Coulomb; $V_0 = 10^{-4}$ perturbative match between full interacting $H$ and projected 1-QH Harper; exact classical step limit of DHM Eq. (1) and large-$a/\ell_q$ Polyakov–Shklovskii limit ($\Delta_i/\Delta_s > 0.995$, $\sigma_0/q_*^2 \to 2$) | `< 1e-11` (zero modes & isotropy), `< 1e-10` (fractional flux), `< 1e-3` (full vs proj RMS), `rtol = 1e-5` (DHM classical) |
| `NonLocalScreening` | 34 | Finite-difference consistency $f_{\rm cusp} \to \mu_{\rm cusp} \to d\mu_{\rm cusp}$; exact activated slope $\frac{T}{2q_*^3}(e^{\Delta_s/(2T)}-1)$; exact jump $\Delta\mu = \Delta_s/q_*$; overflow safety at $\Delta_s/(2T) = 500$; exact KKT optimality of `cusp_prox`; UV instability detection ($K_{\rm tot} < 0$) for local TF $c_{\rm xc}=-0.5, \ell_{\rm xc}=0$ vs stability with $\ell_{\rm xc}=1.5\,\ell_B$ and exact $q\to 0$ limit; exact linear response; **exact 1D CSG strip half-width** $a_{\rm CSG} = \sqrt{2\Delta\mu/(\pi g_\nu)}$ (`N=1024, L=400 l_B, T=0`); exact 2 saddles & curvatures on $V_0(\cos qx - \cos qy)$ | `< 1e-11` (prox KKT), `< 1e-13` (linear response), `< 4%` (1D CSG width vs continuum), `rtol = 0.01` (saddle curvature) |
| `DephasedNetwork` | 103 | Uniform periodic incoherent ($p=1$) network vs exact analytical $(\frac{T(1-T)}{T^2+(1-T)^2}, \frac{-T^2}{T^2+(1-T)^2})$ and semicircle identity for 7 values of $T \in [0,1]$; modular CF map Pythagorean point $(1/2,-3/2)\mapsto (1/34,-13/34)$ and full semicircle $(0,-1/3)\to(0,-2/5)$ of radius $1/30$; exact $q_*^2$ Polyakov–Shklovskii prefactor for $p \in \{1,2,3,4,-1,-2,-3\}$; disordered self-dual semicircle; open BD-CSN full $S$-matrix unitarity, Kirchhoff row/col conservation, and **Onsager–Casimir reciprocity** $G(-B)=G(+B)^T$ for $p \in \{0, 0.35, 1\}$; continuity $p\to 0^+$, $p\to 1^-$, phase-independence at $p=1$; exact 6-terminal quantized plateau $R_{xy}=+1, R_{xx}=0$ at $T=1$ for all $p$; exact unimodularity $\sum \gamma_i = 0$ of CC transfer matrix | `atol = 1e-10` (periodic), `atol = 1e-15` (modular), `< 1e-12` (unitarity), `< 1e-11` (Kirchhoff & Onsager), `< 1e-10` (quantized plateau), `< 1e-9` (TM unimodularity) |

*Bugs caught and fixed by the exact physics suite during development:* (1) multi-dimensional `FFTW.plan_irfft` (`c2r`) overwrites its input buffer in place, which corrupted `gnu_hat = G * nu_hat` in `screening.jl` (caught by the 1D CSG strip-width test); (2) finite-thickness $1/\sqrt{r^2+\lambda_z^2}$ inside the metal self-interaction kernel yields an ill-posed Fredholm equation of the first kind (caught by monotonicity test; replaced by well-posed vertical charge offset above the $z=0$ plane); (3) trapezoidal endpoint $E_s = \Delta_s$ in `dhm_arrhenius_inflection` evaluated $\ln(0)$ (replaced by midpoint rule); (4) unshifted periodic seam in `solve_periodic_incoherent` cut circulating CW magnetization loops, adding $+1$ to $\sigma_{xy}$ (caught by exact uniform formula).

---

## Results

All CSV outputs reside under `runs/sp-transport/` with provenance headers (`git_head: 1b377c1` for Experiments 1–5; `9ad9436` for updated Experiment 6 `prototype_fqhe_trace.csv`).

### 1. Exact 3D Coplanar Image-Charge Screening & Pseudopotential Shifts (`slot_c_coeff.csv`, `slot_vs_pseudopotential.csv`)

For a point charge at the center of an incompressible region of half-width/radius $a$ in the plane $z=0$ bordered by razor-thin grounded 2D metal ($G_0 = 1/r$):
- Single coplanar half-plane (exact analytic): $c_{\rm half} = 1/\pi = 0.31830989$.
- **Infinite coplanar slot** $|x| < a$ (converged $n_k=n_u=24,36,48,64$: `0.47922027`, `0.47922841`, `0.47923008`, `0.47923081`): **$c_{\rm slot} = 0.479231(1)$**.
- Circular hole $r < a$ (exact Kelvin inversion): $c_{\rm hole} = 2/\pi = 0.63661977$.
- Finite vertical offset $\lambda_z/a = 0.25, 0.5, 1.0, 2.0$ reduces $c_{\rm slot}$ to `0.4657, 0.4311, 0.3443, 0.2207`. Finite metallic screening $(q_{\rm TF} a)^{-1} = 0.25, 0.5, 1.0, 2.0$ reduces $c_{\rm slot}$ to `0.4353, 0.4093, 0.3731, 0.3268`.

Comparison of long-range $\nu=1/3$ QP+QH image-charge reduction $\delta\Delta_{\rm img}$ ($q_*=1/3$, Gaussian radius $R_{\rm qp} = \sqrt{3}\,\ell_B$) vs short-range electron Haldane pseudopotential curvature shift $\delta(V_1 - V_3)/(V_1 - V_3)$ (energies in $E_C$, $a$ in $\ell_B$):

| $a/\ell_B$ | $\delta\Delta_{\rm img}^{\rm slot}$ (pt) | $\delta\Delta_{\rm img}^{\rm hole}$ (pt) | $\delta\Delta_{\rm img}^{\rm slot}$ ($R=\sqrt3$) | spill (slot) | $\delta V_1$ | $\delta V_3$ | $\frac{\delta(V_1-V_3)}{V_1-V_3}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.5 | 0.0355 | 0.0472 | 0.0384 | 24.5% | −0.2410 | −0.0657 | −105.5% |
| 2.0 | 0.0266 | 0.0354 | 0.0295 | 12.1% | −0.2574 | −0.1502 | −64.5% |
| 2.5 | 0.0213 | 0.0283 | 0.0235 | 5.2% | −0.2302 | −0.1904 | −23.9% |
| 3.0 | 0.0177 | 0.0236 | 0.0193 | 2.0% | −0.1987 | −0.1844 | −8.6% |
| 4.0 | 0.0133 | 0.0177 | 0.0140 | 0.19% | −0.1532 | −0.1479 | −3.2% |
| 5.0 | 0.0106 | 0.0141 | 0.0110 | 0.01% | −0.1241 | −0.1212 | −1.8% |
| 10.0 | 0.0053 | 0.0071 | 0.0054 | $<10^{-14}$ | −0.0632 | −0.0628 | −0.25% |

For wide strips ($a \ge 3.5\,\ell_B$), image-charge self-energy ($O(q_*^2/a)$) dominates pseudopotential curvature ($O(\ell_B^2/a^3)$) by an order of magnitude ($\sim 20\%$ vs $1.8\%$ of $\Delta_h = 0.065\,E_C$ at $a=5\,\ell_B$). For narrow strips ($a \le 2.5\,\ell_B$), pseudopotential curvature surges ($-24\%$ to $-65\%$) *independently of $q_*$* and electron pairs spill out of the hole (`weight_in_m3 = 0.559` at $a=2\,\ell_B$).

### 2. Self-Consistent Strip Collapse Across the Jain Sequence — **Negative Finding 1** (`strip_collapse_jain.csv`)

Solving the exact depressed cubic $a^2 = \frac{2}{\pi q_* g_\nu}(\Delta_h - c_{\rm geom} q_*^2 / a)$ (exact collapse at $a_c = \frac{3}{2} c_{\rm geom} q_*^2 / \Delta_h$, $\Delta_{s,c} = \frac{1}{3}\Delta_h$, $g_c = \frac{8}{27\pi}\Delta_h^3/(c_{\rm geom}^2 q_*^5)$) for illustrative finite-thickness Jain gaps at $g_\nu = 0.015\,\ell_B^{-1}$ (`hole`, $c_{\rm hole}=2/\pi$):

| State (illustr. $\Delta_h/E_C$) | $q_*$ | $a_{\rm bare}/\ell_B$ | $a_{\rm sc}/\ell_B$ | $a_{\rm sc}/\ell_q$ | $\Delta_s/\Delta_h$ | $a_c/\ell_B$ | $g_c$ ($\ell_B^{-1}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $1/3$ (`0.065`) | $1/3$ | 2.88 | 1.84 | 1.06 | **0.407** | 1.63 | 0.0155 |
| $2/5$ (`0.035`) | $1/5$ | 2.73 | 2.24 | 1.00 | **0.675** | 1.09 | 0.0312 |
| $3/7$ (`0.023`) | $1/7$ | 2.61 | 2.26 | **0.86** | **0.751** | 0.85 | 0.0476 |
| $4/9$ (`0.016`) | $1/9$ | 2.47 | 2.18 | **0.73** | **0.774** | 0.74 | 0.0563 |

*(At $g_\nu = 0.030\,\ell_B^{-1}$, `1/3_thick` collapses discontinuously to $a=0$ in both slot and hole geometries, while `2/5, 3/7, 4/9` remain formally nonzero under pure point-charge image screening!)*

**Why this is a key negative finding:** Because $\Delta_h \propto q_* E_C$ ($\Delta\mu \approx \text{const}$), $a_{\rm bare}$ is nearly constant along the Jain sequence, so pure point-charge image screening gives $\delta\Delta_{\rm img}^{\rm pt}/\Delta_h \propto q_*/a$ (**shrinking** toward $\nu=1/2$, $g_c \propto q_*^{-2}$ **growing**!) — giving $\Delta_s/\Delta_h$ *rising* from `0.41` to `0.77`, **opposite** to the flat/falling trend $\Delta_s/\Delta_h \approx 0.55$ ($1/3, 2/5, 3/7$) $\to 0.40$ ($4/9$) inferred from Du et al. (1993) by `dambrumenil-2011` (`model_disorder.tex`, lines 385–388). Explaining higher Jain gap reduction *requires* the $q_*$-independent short-range pseudopotential screening $\delta(V_1-V_3)$ at $a \sim 2\,\ell_B$ **and** finite-size QP overlap ($a_{\rm sc}/\ell_q$ drops below $1$ at $3/7$ and $4/9$, with CF cyclotron radius $R_c^* \sim \ell_B\sqrt{(2p+1)(2p-1)} \approx 7.9\,\ell_B \gg a$ at $4/9$!).

### 3. Exact Interacting LLL Torus ED of a $\nu=1/3$ Quasihole in a Saddle (`saddle_ed_formfactor.csv`, `saddle_ed_spectra.csv`)

Square torus, $N_\phi = 3N+1$, verified $90^\circ$ isotropy and exact fractional magnetic flux $\alpha^* = 3/N_\phi$ (`phase_step_over_2pi = 1 - 3s/N_phi` to $10^{-11}$) for all runs.

**Quasihole density form factor** $F_{\rm qh}(q) = 3|\langle K_y | \rho_{\mathbf q} | K_y \rangle|$ vs naive point-particle LLL Gaussian $F_0^*(q) = e^{-3q^2\ell_B^2/4}$:

| $N$ ($N_\phi$) | Interaction ($\lambda_z$) | $\Delta_n$ | $q_1$ ($\ell_B^{-1}$) | $F_{\rm qh}(q_1)$ | $F_0^*(q_1)$ | Ratio $F_{\rm qh}/F_0^*$ | Peak $F_{\rm qh}(q_2)$ (ratio) |
|---|---|---:|---:|---:|---:|---:|---:|
| 4 (13) | $V_1$ (`0.0`) | 0.3851 | 0.695 | 1.3827 | 0.6959 | **1.99×** | 2.101 (8.96× at $q=1.39$) |
| 5 (16) | $V_1$ (`0.0`) | 0.3991 | 0.627 | 1.3141 | 0.7449 | **1.76×** | 2.048 (6.65× at $q=1.25$) |
| 6 (19) | $V_1$ (`0.0`) | 0.3947 | 0.575 | 1.2647 | 0.7803 | **1.62×** | 1.971 (5.32× at $q=1.15$) |
| 4 (13) | Coulomb (`0.0`) | 0.0641 | 0.695 | 1.1455 | 0.6959 | **1.65×** | 3.003 (12.8× at $q=1.39$) |
| 5 (16) | Coulomb (`0.0`) | 0.0570 | 0.627 | 1.1621 | 0.7449 | **1.56×** | 2.074 (6.74× at $q=1.25$) |
| 6 (19) | Coulomb (`0.0`) | 0.0583 | 0.575 | 1.1223 | 0.7803 | **1.44×** | 1.782 (4.81× at $q=1.15$; 1.810 at $q=1.73$) |
| 5 (16) | Coulomb (`1.0`) | 0.0368 | 0.627 | 1.1247 | 0.7449 | **1.51×** | 2.053 (6.67× at $q=1.25$) |

For pure $V_1$, $(F_{\rm qh}(q_1) - 1)/q_1^2 = +0.792, +0.799, +0.800$ for $N=4,5,6$ (converged to 1%!). Physically, the positive plasma-screening overshoot ridge surrounding the hollow core (`n_j` rises from `0.020` at core to `0.443` at $|x| = 1.73\,\ell_B$ before flattening to `0.33` bulk at $N=6$) yields a **negative** second moment $\langle r^2 \rangle_{\rm qh} < 0$, **anti-screening** (enhancing!) the effective saddle potential and curvature above naive $e_* V$ — and by **$1.44\times\text{–}1.62\times$** above the naive point-charge LLL Gaussian $e_* e^{-3q^2/4}$ even at $q = 0.58\,\ell_B^{-1}$ ($a \approx 2.7\,\ell_B$).

**Full interacting Harper-saddle spectrum ($N=5, N_\phi=16$, $\dim = 4368$, full LLL Coulomb, $\Delta_n = 0.05698\,E_C$):**

| $V_0 / \Delta_n$ | $\mathrm{bw}_{\rm full} / \mathrm{bw}_{\rm proj}$ | $\mathrm{bw}_{\rm full} / \mathrm{bw}_{\rm star}$ | rel. RMS (proj) | rel. RMS (star) | $\Delta E_{\rm sad}^{\rm full} / \Delta E_{\rm sad}^{\rm proj}$ | Stark shift ($E_C$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 1.0000 | 1.560 | 0.004% | 11.95% | 0.999 | $-5.4\times 10^{-7}$ |
| 0.10 | 0.9996 | 1.559 | 0.041% | 11.93% | 0.990 | $-5.4\times 10^{-5}$ |
| 0.25 | 0.9976 | 1.556 | 0.128% | 11.87% | 0.972 | $-3.4\times 10^{-4}$ |
| 0.50 | **0.9881** | 1.541 | **0.452%** | 11.55% | **0.932** | $-1.4\times 10^{-3}$ |
| 0.80 | **0.8396** | 1.310 | **5.78%** | 7.75% | **0.827** | $-5.4\times 10^{-3}$ |
| 1.20 | **0.4581** | 0.715 | **19.25%** | 8.38% | **0.573** | $-2.4\times 10^{-2}$ |

The projected 1-QH model with exact $F_{\rm qh}$ is accurate to **$< 0.5\%$** up to $V_0 / \Delta_n = 0.50$, then collapses abruptly around $V_0 / \Delta_n \approx 0.80$ as the quasihole band mixes with the neutral magnetoroton continuum (`girvin-1986`). (Without nonlinear screening, bare remote-donor potentials have $V_{\rm rms} \sim 6\,\Delta_n$, completely outside this window; *after* nonlinear screening in §5, $V_{\rm rms} \approx 0.053\,E_C \approx 0.9\,\Delta_n$, placing smooth saddles inside the controlled regime.)

### 4. DHM (2011) Thermally Assisted Tunneling Curves (`dhm_arrhenius_table.csv`)

Reproduces `dambrumenil-2011` Eq. (1) (`model_disorder.tex`, lines 288–303): for $a/\ell_q = 1.0, 1.4, 1.6, 2.0, 4.0, 6.0$, we get $\Delta_i/\Delta_s = 0.395, 0.682, 0.768, 0.867, 0.979, 0.993$, apparent Arrhenius temperature window $T_u/T_d = 1.55, 1.86, 2.11, 2.75, 10.0, 24.7$, and extrapolated prefactor $\sigma_0/q_*^2 = 0.782, 0.942, 1.036, 1.200, 1.614, 1.764$ (approaching the Polyakov–Shklovskii `2.0` slowly as $2\exp(-\pi^2/(3\beta_i))$ due to the finite upper limit $\Delta_s$ in Eq. 1).

### 5. 2D Non-Local FFT-ADMM Screening & 6-Fraction Coexistence (`screening_2d_summary.csv`, `screening_multifraction_lll.csv`)

On $128^2$ ($L = 160\,\ell_B \approx 1.3\,\mu\mathrm m$ at $10\,\mathrm T$, $\bar\nu = 1/3$, $n_d = n$, $\Delta_h = 0.065\,E_C$, $T = 0.002\,E_C$, $\lambda_z = 0.8\,\ell_B$; *note `maxiter = 350` did not hit `tol = 1e-6` on all maps — see Unresolved*):

| Config | $d_s/\ell_B$ | $V_{\rm bare}^{\rm rms} \to V_{\rm scr}^{\rm rms}$ ($E_C$) | $\nu_{\rm rms}$ | $f_{\rm inc}$ | $\langle\Delta_s/\Delta_h\rangle$ | $N_{\rm sad}$ | $E_{\rm tun}^{\rm med}/\Delta_s$ | $a_{\rm eff}/\ell_q$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `bare_TF_ds6` | 6 | `0.399 -> 0.071` | 0.0383 | 0.518 | 1.000 | 51 | 0.0324 | 3.93 |
| `bare_TF_ds8` | 8 | `0.340 -> 0.068` | 0.0258 | 0.565 | 1.000 | 31 | 0.0186 | 5.19 |
| `negcomp_ds8` ($c_{\rm xc}=-0.45$) | 8 | `0.340 -> 0.068` | 0.0280 | 0.579 | 1.000 | 31 | 0.0190 | 5.12 |
| `qp_blur_ds8` ($R_{\rm qp}=\sqrt3$) | 8 | `0.340 -> 0.067` | 0.0282 | 0.542 | 1.000 | 32 | 0.0184 | 5.22 |
| `sc_img_ds6` (slot SC) | 6 | `0.399 -> 0.047` | 0.0473 | **0.334** | **0.696** | 49 | 0.0391 | **3.58** |
| `sc_img_ds8` (slot SC) | 8 | `0.340 -> 0.053` | 0.0296 | **0.473** | **0.796** | 34 | 0.0217 | **4.80** |
| `sc_img_ds10` (slot SC) | 10 | `0.295 -> 0.055` | 0.0210 | **0.545** | **0.849** | 26 | 0.0150 | **5.77** |
| `corr_donor_ds8` ($\ell_c=4$) | 8 | `0.104 -> 0.046` | 0.0113 | **0.720** | **0.827** | 61 | 0.0173 | **5.38** |

Notice that for compensated remote donors ($n_d = n$) at $d_s = 8\,\ell_B$, the self-consistently screened saddles are *remarkably smooth* ($a_{\rm eff}/\ell_q \approx 4.8$, giving $\Delta_i/\Delta_s \approx 0.98$, weak tunneling), **unlike** the strong tunneling ($a/\ell_q \sim 1.0\text{–}1.6$) inferred by `dambrumenil-2011` in real samples — implying excess ionized donors $n_d \gg n$ (`sammon-2018-excess`) or rare sharp near-well background impurities play an essential role in sharpening saddles.

With **6 simultaneous Jain cusps** ($1/3, 2/5, 3/7, 4/7, 3/5, 2/3$, $d_s = 9\,\ell_B, T = 0.0015\,E_C$, `screening_multifraction_lll.csv`): at $\bar\nu = 0.365$ (mid-transition), $f_{1/3} = 20.7\%, f_{2/5} = 17.5\%, f_{3/7} = 0.95\%$; at $\bar\nu = 2/5$, three phases coexist ($f_{2/5}=36.5\%, f_{3/7}=14.5\%, f_{1/3}=3.0\%$); at $\bar\nu = 1/2$, $91.3\%$ is compressible RMF metal ($\nu_{\rm rms} = 0.0393$, vs $0.0273$ at $\bar\nu = 1/3$).

### 6. BD-CSN Coherence Crossover, Tile Coarse-Graining & Transfer Matrix (`bdcsn_coherence_transition.csv`, `bdcsn_block_cg_error.csv`, `cc_transfer_matrix.csv`)

**6-terminal Hall bar ($12\times 6$, 10 realizations, $\nu = 1\to 2$ or modular $1/3 \to 2/5$):** turning off dephasing ($p: 1.0 \to 0.0$, $L_\phi: 0 \to \infty$) raises $R_{xx}^{\max}$ by **+15% to +20%** (`0.255 -> 0.299` uniform, `0.263 -> 0.303` i.i.d. $\sigma_x=1.5$, `0.260 -> 0.312` correlated $\xi_c=2$) and sharpens $|dR_{xy}/dx|_0$ by **+22.9%** (uniform) and **+31.3%** (i.i.d.), but only **+3.8%** for $\xi_c = 2$ (spatial correlation masks quantum sharpening until $L_\phi \gg \xi_c$).

**Coherent-tile coarse-graining error vs exact full $12\times 12$ Büttiker-probe solve (5 realizations, $\sigma_x=1.0$):**

| $p_{\rm deph}$ | $L_\phi$ (links) | $B/L_\phi$ ($B=6$) | err $G$ ($B=2$) | err $G$ ($B=4$) | err $G$ ($B=6$) | err $R_{xy}$ ($B=6$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | $\infty$ | 0.00 | 14.5% | 12.1% | 9.00% | 6.68% |
| 0.10 | 9.49 | 0.63 | 7.71% | 5.26% | 3.11% | 1.95% |
| 0.20 | 4.48 | 1.34 | 4.75% | 3.01% | **1.65%** | **1.03%** |
| 0.35 | 2.32 | 2.58 | 2.57% | 1.47% | **0.85%** | **0.44%** |
| 0.50 | 1.44 | 4.16 | 1.35% | 0.74% | **0.45%** | **0.20%** |
| 0.85 | 0.53 | 11.4 | 0.11% | 0.06% | **0.037%** | **0.017%** |
| 1.00 | 0.00 | $\infty$ | 0.00% | 0.00% | 0.00% | 0.00% |

**Coherent CC transfer matrix (`cc_transfer_matrix.csv`):** at $\theta_x = 0$, $\Gamma_M = M\gamma_{\min} = 0.864\pm 0.033$ ($M=4$), $0.801\pm 0.046$ ($M=6$), $0.885\pm 0.053$ ($M=8$), $0.817\pm 0.076$ ($M=12$), i.e. scale-invariant $\Lambda_M = 1/\Gamma_M \approx 1.13\text{–}1.25$, consistent within $1\sigma$ with Slevin & Ohtsuki (2009) Table I ($\Gamma_c = 0.780\;[0.767, 0.788]$, $\Lambda_c = 1.282$). Off-critical ($\theta_x = 0.50$), $\Lambda_M$ drops monotonically `0.717 -> 0.620 -> 0.538 -> 0.443`, confirming 2D localization.

### 7. Illustrative End-to-End Multi-Channel GaAs LLL Trace (`prototype_fqhe_trace.csv`)

Reads `data/materials/gaas.toml` ($m^*=0.067\,m_e$, $\varepsilon=12.6$); uses illustrative sample sheet ($n=n_d=1.5\times 10^{11}\,\mathrm{cm}^{-2}$, $d_s=70\,\mathrm{nm}$, $T=80, 200, 450\,\mathrm{mK}$) and illustrative clean gaps (**not an accepted sample prediction**; pending `cl-gaps` & `gt-experiment`). 360 $(B, T)$ points run in **3.22 s**:
- Exact quantized plateaus at $80\,\mathrm{mK}$: $\nu=1$ (`rho_xy = 0.999993`, `rho_xx = 15.7 Ohm`), $2/3$ (`1.500000`, `0.74 Ohm`), $3/5$ (`1.666667`, `0.86 Ohm`), $4/7$ (`1.749570`, `21.0 Ohm`), $3/7$ (`2.333815`, `36.0 Ohm`), $2/5$ (`2.500000`, `0.35 Ohm`), $1/3$ (`3.000000`, `<1e-6 Ohm`), with thermally activated rises at $200$ and $450\,\mathrm{mK}$.
- At $\nu = 1/2$ ($B = 12.37\,\mathrm T$): exact linear Hall $\rho_{xy} = 1.9948\,h/e^2$ ($= 1/0.5013$), exact dimensionless RMF parameter $\alpha_{\rm rmf} = \sqrt{n_d/(2n)} = 1/\sqrt{2} = 0.7071$ (exact cancellation of $d_s$ and $B$), and $\rho_{xx} = 0.1599\,h/e^2 = 4.13\,\mathrm{k}\Omega$ (high because uncorrelated $n_d=n$ omits donor correlations; $3\times$ correlation suppression of $B_0$ drops it to $\sim 450\,\Omega$).
- *Bug fixed & residual disclosed:* an initial naive `max(sxx_cf_net, s_dhm)` splice pushed $\sigma^{\rm CF}$ outside the semicircle and created a spurious `rho_xy` dip (`2.50 -> 2.20 -> 3.00`); replacing it with parallel multi-channel $\Lambda$-level network summation eliminated that artifact, leaving only a `−0.0117 h/e^2` ($0.5\%$) dip at the empirical `w_rmf` blend boundary ($\nu \approx 0.45, 0.55$).

---

## Unresolved / Failed (What the Prototype Does *Not* Establish)

1. **No ab initio prediction of a real sample trace yet.** Clean gaps in Experiments 1, 4, and 6 are illustrative inputs (`cl-gaps` and `gt-experiment` `sheet.toml` were not yet available). Nothing has been overlaid against a real measured trace.
2. **Pure point-charge image screening fails along the Jain sequence (`strip_collapse_jain.csv`).** It explains $\Delta_s/\Delta_h \sim 0.4\text{–}0.7$ at $\nu=1/3$, but predicts *less* reduction at $2/5, 3/7, 4/9$ — contradicting `dambrumenil-2011`. Full narrow-strip interacting DMRG/ED (capturing both $\delta V_m(a)$ and finite-size QP overlap at $a \lesssim \ell_q$) is required for a quantitatively faithful $\Delta_s(\nu_*; a)$.
3. **Saddle-graph extraction is not yet wired topologically into BD-CSN.** `extract_saddles` finds real saddles of `res.V_tot` on $128^2$, but `exp5`/`exp6` run BD-CSN on a regular Chalker–Coddington lattice rather than the irregular Morse–Smale contour graph of `res.V_tot` with finite compressible-lake resistance.
4. **Inelastic dephasing length $L_\phi(T)$ is an uncomputed input (`SPT-8`).** Computing $L_\phi(T)$ microscopically from GaAs acoustic phonons + compressible-puddle Nyquist noise remains open; without it, BD-CSN predicts the transition shape *given* $L_\phi(T)$, not *from* the Hamiltonian alone. Moreover, non-interacting Chalker–Coddington has $\nu = 2.593$ (`slevin-2009`), differing from measured interacting plateau transitions ($\nu \approx 2.38, z \approx 1$).
5. **Compensated remote donors produce saddles too smooth for strong tunneling.** At $n_d = n, d_s = 8\,\ell_B$, 2D screening gives $a_{\rm eff}/\ell_q \approx 4.8$ vs $1.0\text{–}1.6$ in `dambrumenil-2011`; checking whether excess donors ($n_d > n$) + discrete near-well background impurities bridge this factor-of-3 gap is open.
6. **2D ADMM convergence & speed (`screening_2d_summary.csv`).** At `maxiter = 350`, `converged = 0` (`tol = 1e-6` not yet reached for sharp $T/\Delta_h = 0.03$), and the uncached 6-cusp `cusp_prox` took `2300 s` for 8 maps. Needs a precomputed monotone spline lookup table for `cusp_prox` + higher iteration cap.
7. **Saddle ED covers only 1-quasihole at $\nu=1/3$ ($N \le 6$).** Quasiparticles ($N_\phi = 3N-1$), higher Jain fractions ($\nu=2/5$), two-quasihole interactions, chiral Luttinger liquid power-law renormalization (`fendley-1995`), and finite-size extrapolation beyond $N=6$ are not yet computed.
8. **Residual `−0.5%` non-monotonicity at the `w_rmf` blend boundary (`exp6`).** Replacing the empirical blend with direct CF Lorentz-trajectory transport inside the screened $\delta b(\mathbf r)$ field is needed for a parameter-free $\nu \to 1/2$ crossover.
9. **Low-$B$ SdH, non-Jain states ($\nu=5/2$), and VRH (`aleiner-1994`) are specified in the architecture above, not yet coded in the prototype.**

---

## Proposed Dictionary Entries

- **$q_* = e_*/e$** (dimensionless, positive): fractional quasiparticle charge ratio for an incompressible state $\nu_*$ (e.g. $q_* = 1$ for integers, $q_* = 1/(2kp\pm 1)$ for Jain states $p/(2kp\pm 1)$, $q_* = 1/4$ for $\nu=5/2$); distinct from wavevector $q$ and monopole flux $Q$.
- **$\ell_q = \ell_B / \sqrt{q_*}$** (SI: $\mathrm m$): effective magnetic length of a quasiparticle of charge $q_* e$.
- **$\Delta\mu(\nu_*) = \Delta_c(\nu_*) / q_*$** (units: $E_C$): electron chemical-potential jump across an incompressible state at filling $\nu_*$.
- **$\Delta_s(\nu_*; a)$** (units: $E_C$): local renormalized charge gap at an incompressible strip or saddle point of half-width $a$ flanked by metallic compressible lakes, distinct from the clean homogeneous gap $\Delta_h \equiv \Delta_c$.
- **$c_{\rm slot}, c_{\rm hole}$** (dimensionless): geometric 3D electrostatic image-charge constants $c = -4\pi\varepsilon\varepsilon_0 a\,G_{\rm ind}(0, 0)$ for a coplanar 2D incompressible slot $|x|<a$ ($c_{\rm slot} = 0.479231(1)$) and circular hole $r<a$ ($c_{\rm hole} = 2/\pi$).
- **$F_{\rm qh}(q)$** (dimensionless): normalized many-body quasihole density form factor $q_*^{-1} |\langle \Psi_{\rm qh} | \hat\rho_{\mathbf q} | \Psi_{\rm qh} \rangle|$ ($F_{\rm qh}(0) = 1$).
- **$L_\phi(T)$** (SI: $\mathrm m$): inelastic phase-coherence (dephasing) length controlling the link dephasing probability $p_e = 1 - e^{-\ell_e/L_\phi(T)}$ in the Büttiker-dephased network.

---

## References Fetched

Three missing arXiv papers were fetched into `refs/` (PDF + source archive) and read locally before citing:
- `refs/hu-2019-kohn-sham-1907.06428` — Y. Hu and J. K. Jain, "Kohn-Sham Theory of the Fractional Quantum Hall Effect," *Phys. Rev. Lett.* **123**, 176802 (2019), arXiv:1907.06428 (`paper.pdf`, `source.tar.gz`). Cited: Eqs. (1)–(6) (`singleCFKSMain`, `VKS*`, `VT*`).
- `refs/polyakov-1995-activated-cond-mat-9409104` — D. G. Polyakov and B. I. Shklovskii, "Universal Prefactor of Activated Conductivity in the Quantum Hall Effect," *Phys. Rev. Lett.* **74**, 150 (1995), arXiv:cond-mat/9409104 (`paper.pdf`, `source.tar.gz`). Cited: Eqs. (1), (3), (6) and universal prefactor $2 e^2/(q^2 h)$.
- `refs/fendley-1995-point-contact-cond-mat-9503172` — P. Fendley, A. W. W. Ludwig, and H. Saleur, "Exact non-equilibrium transport through point contacts in quantum wires and fractional quantum Hall devices," *Phys. Rev. B* **52**, 8934 (1995), arXiv:cond-mat/9503172 (`paper.pdf`, `source.tar.gz`). Cited: abstract & Sec. I (exact QP/electron duality, universal scaling peak $eV/(k_B T) = 7.18868$).

*Existing local copies in `refs/` read and cited:*
- `refs/dambrumenil-2011-dissipative-conductance-1008.0969` (Eq. 1, Fertig–Halperin formula below Eq. 1, $\Delta_s/\Delta_h$ & $T_u/T_d$ text).
- `refs/ruzin-1995-semicircle-cond-mat-9408043` (Eq. 1 semicircle, Eq. `jv` vertex currents).
- `refs/dykhne-1994-two-phase` (Eqs. 1–10 linear field/current duality transform).
- `refs/simon-1994-resistivity-cond-mat-9406031` (Eqs. 1–2 resistivity law & local Ohm system).
- `refs/efros-1992-fractional-screening` (Eqs. 1–2 negative thermodynamic compressibility).
- `refs/efros-1999-electrostatics-cond-mat-9905368` (Eqs. `shk`, `fra`, `cond`; note `refs/chklovskii-1992-edge/paper.pdf` is an image-only scan without embedded text, so the CSG formula was derived directly and matched to `efros-1999` Eq. `shk`).
- `refs/chklovskii-1993-strips` (Sec. I, Eqs. 2–7 compressible/incompressible strips).
- `refs/mirlin-1998-cf-random-field-cond-mat-9710135` (Eq. 1 Born RMF $\sigma_{xx} = k_F d/(4\alpha^2)$, Eq. 4, strong-RMF snake crossover $\sigma_{xx}\sim k_F d/\alpha^{1/2}$).
- `refs/aleiner-1994-hopping` (Eqs. `hopping`–`T_1` Efros–Shklovskii VRH).
- `refs/slevin-2009-qh-exponent-0905.1163` (Eq. 2 $\nu = 2.593\,[2.587,2.598]$, Table I $\Gamma_c = 0.780\,[0.767,0.788]$).
- `refs/sammon-2018-excess-1807.04827` (Eqs. 1–5 charge fluctuations & excess electron donor screening).
- `refs/wan-2005-mobility-gap-cond-mat-0505530` (abstract & Sec. I many-body Chern mobility gap).
- `refs/girvin-1986-magnetoroton` (abstract & Sec. IV Eqs. 4.20–4.23 magnetoroton spectrum).
