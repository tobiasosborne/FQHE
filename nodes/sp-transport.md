# sp-transport — From a screened landscape to a transport network

**Status — speculative X-track draft, revised after round 1.** Lengths are in $\ell_B$, energies in $E_C$ (or $V_1$ for the pure pseudopotential Hamiltonian), and resistivities in $R_K$ unless labelled otherwise. The dictionary sign for electrons at positive field is $\rho_{xy}>0$.

## Statement

Three separate calculations test parts of a proposed multiscale route. Ideal-conductor electrostatics gives the image energy of a defect. Finite-torus diagonalization measures how much of a low-energy state lies in the clean one-hole subspace. An open regular network measures the response to imposed dephasing. A fourth experiment attempts two-dimensional screening and records its solver failures.

The field trace is an **illustration of periodic sheet resistivities**. It uses synthetic sample parameters, placeholder gaps and a seeded saddle field. There is no computed trace for a named sample, no four-terminal prediction for its measurement geometry and no comparison to a measured trace. The production compute budget remains unverified.

## Four-scale architecture and named hypotheses

The intended physical path starts with the growth sheet and the GaAs Hamiltonian in `NORTHSTAR.md`. The following hand-offs are a sketch. The table identifies the implementation boundary at each scale.

| Scale | Intended hand-off | What runs here |
|---|---|---|
| 0. Sample and disorder | Project the confinement and donor/background/roughness potential into the occupied subband. Use an independently specified disorder law or the North Star's permitted calibration below. | The screening experiment draws synthetic remote-donor disorder. The trace reads GaAs constants and uses an analytic uncorrelated donor variance and a typical gradient. |
| 1. Local many-body response | Supply a clean equation of state and charge gaps from Stage 2. Determine the response of an interacting strip to the adjacent compressible fluid. A Jain quasiparticle carries $-q_*e$ and a quasihole $+q_*e$. The point-image energy is even in charge. | Ideal-conductor Green functions, a point-image width model, selected pair matrix elements, and a one-hole torus spectrum. The gap values fed to screening and the trace are illustrative. |
| 2. Screening and saddles | Use a converged filling map to determine a saddle graph with barrier heights and curvatures, and check feedback of the local environment on the gaps. | A gapless reference gradient sets the local image-gap map once. One cusped ADMM solve uses those fixed gaps. A stationary-point finder acts on its final potential. No saddle graph is passed to the network. |
| 3. Transport and contacts | Supply a microscopic transmission and dephasing law, connect the saddle graph, and solve current flow in the sample's actual contacts. | Separate regular-lattice periodic and open-bar experiments use supplied transmissions and dephasing. The trace uses only the periodic incoherent solver plus a model crossover near half filling. |

In the proposed connection, the clean charge gap fixes the chemical-potential jump at each cusp. For screening, the prototype's Hartree kernel, optional static inter-LL response and Gaussian exchange-correlation kernel enter a quadratic energy in the filling fluctuation. A rounded cusp free energy acts on a smoothed filling. For $c_{\rm xc}=-0.5$ on the tested $64^2$ grid, the local model has a negative Fourier eigenvalue at high wavevector. The same test with smoothing length $1.5\,\ell_B$ has a positive minimum on that grid. Positivity on that grid is a stability check of the model functional.

A connected transport calculation would assign a scattering matrix to each saddle, propagate amplitudes along the directed links and eliminate voltage probes under zero-current conditions. In the regular network $p=0$ gives coherent scattering and $p=1$ gives classical chiral current balance. Determining link phases, lengths, curvature-dependent transmission and $L_\phi(T)$ from the same screened landscape remains open. Hu–Jain's orbital-dependent self-consistent approach is a possible independent check of a screening profile.

Where a sheet omits the background impurity density, the North Star permits calibrating that one number to the sample's zero-field mobility. Then the independent checks are the Dingle quantum lifetime and the sensitivity of the high-field trace to halving/doubling the calibrated density. Where the density is specified independently, the mobility remains a check. No sample calibration was performed here.

| Hypothesis | Assumption, evidence and outstanding test |
|---|---|
| SPT-1 | A fixed single subband and uniform dielectric suffice. Error in the gaps is unmeasured here. Compare to a multisubband calculation on the same growth profile. |
| SPT-2 | A smooth/sharp disorder split and a chosen donor correlation model describe the sample. Their effect on gradients and resistivity is unquantified. Vary the split and check lifetimes with the same disorder inputs. |
| SPT-3 | A Gaussian nonlocal exchange-correlation kernel and rounded local cusps approximate the interacting static functional. The strip check below tests one continuum limit. The error for a narrow or multi-fraction strip is open. Compare profiles at fixed inputs and refine the mesh. |
| SPT-4 | A point image in grounded metal models a gap reduction $c q_*^2/a$. The four illustrative results below disagree in trend with one DHM model inference. A matched interacting strip with the same geometry, gap and disorder would test finite defect size, pair separation and interaction screening. |
| SPT-5 | An effective particle in a quadratic saddle would have Fertig–Halperin transmission. Only a *spectral projection* of a periodic one-hole problem is tested here. A transmission test needs scattering states or leads and control of mixing outside the clean subspace. |
| SPT-6 | The illustrative network omits edge-interaction renormalization. Its size in a Jain constriction is unknown. A single Laughlin point contact provides an example of a different low-energy calculation, with edge structure and coupling to be supplied for each state. |
| SPT-7 | A four-valent regular lattice represents an irregular contour graph. The ideal lattice admits benchmarks. A comparison on matched graphs is needed to assess connectivity, critical behavior, lake resistance and the semicircle. |
| SPT-8 | A link of length $l$ dephases with probability $1-\exp(-l/L_\phi)$. The network conserves current with the imposed probes. A microscopic $L_\phi(T)$ and the error in the sample's transition slopes are open. |
| SPT-9 | Complete dephasing at tile seams approximates a larger partially coherent network. Five-realization errors are given below. An independently solved and stitched tile implementation, its scaling and larger-system errors remain open. |
| SPT-10 | The local CF resistivity shift holds and the selected channels can be added in parallel. Bulk algebra is exact conditional on the constitutive law and compatible boundary conditions. Edge equilibration, channel mixing and equipotential contact geometry require their own checks. |
| SPT-11 | A phenomenological random-magnetic-field (RMF) crossover describes the compressible region. Its width and strong-field prefactor have no calibrated error here. A transport calculation in the same screened disorder would test the interpolation. |

Low-field Drude/SdH transport, upper spin and higher LLs, other flux-attachment sequences, non-Jain states, hopping in the tails and the high-field Hall insulator are proposed extensions. Even a plateau-like curve or a static density map supplies neither the bias-induced disorder force nor its equilibrium noise required for the independent `sp-transport-theory` force-balance comparison.

## What was built

The Julia module groups the ideal-conductor and local strip models (`slot_screening.jl`), finite torus and thermal integrals (`saddle_ed.jl`), FFT-ADMM screening (`screening.jl`) and regular chiral networks (`network.jl`). The full historical driver has separate experiments. The revised screening sweeps share the same local width solver as the trace. Targeted review checks have a light entry point, `check_models.jl`. [Source](../src/sp-transport/) · [Tests](../test/sp-transport/runtests.jl) · [Data and run provenance](../runs/sp-transport/provenance.md)

## How it was checked

`bin/light -- julia --project=. test/sp-transport/runtests.jl` on two threads passed **188/188** in the revision (85.7 s wall time including startup). The original author's **179/179 in 67.9 s** was a *working-tree run* based at `1b377c1`. Round 1 independently passed the archived `47f883d` prototype, 179/179 in 73.6 s. The checks have different evidential scope.

| Kind of check | Observable and criterion |
|---|---|
| Analytic results for ideal models | Circular-hole image potential and total induced charge, including exterior conductor cancellation by independent elliptic-integral quadrature (relative tolerance $10^{-10}$). Laughlin threefold and one-hole zero modes (absolute $10^{-11}$). Uniform periodic network at seven transmissions (absolute $10^{-10}$), and the ordered six-terminal integer plateau $R_{xy}=+1,\ R_{xx}=0$ at the tested probe probabilities (absolute $10^{-10}$). |
| Structural and algebraic identities | Density at $q=0$, square-torus rotation and translation phase, cusp derivatives and proximal stationarity, transfer-matrix determinant, and bulk tensor inversion. The gapless linear-screening check substitutes the algebraic solution. The open network checks current conservation, gauge invariance and Onsager–Casimir reversal on matched reversed links (absolute $10^{-11}$). |
| Independent numerical references and code paths | Independent slot quadrature (absolute $2\times10^{-6}$), conductor bounds and reciprocity. The point fold and both sides of it have independent expected values (§2). The converged periodic 1D density profile approaches the embedded straight-strip limit (§2). The weak-$V_0$ full/projected comparison shares a Hamiltonian and checks first-order perturbation theory (relative centered spectral RMS below $10^{-3}$). |
| Empirical range checks | A projected finite-torus amplitude, one disordered network's deviation from a semicircle, and a broad finite-strip range $0.8<\Lambda_6<1.8$. These do not measure scaling exponents, errors of a real transmission, large-map convergence or production resources. |

## Results

### 1. Ideal-conductor image coefficient — analytic limits and numerical slot

For a point at the center, write $c=-a G_{\rm ind}$ in units with $G_0=1/r$. The half-plane at distance $a$ gives $1/\pi$, and the plane outside a circular hole of radius $a$ gives $2/\pi$ by Kelvin inversion. Conductor inclusion bounds the infinite strip between them. The slot requires solving the Fourier-transformed boundary problem on the two half-planes and integrating over $ka$.

**The ideal slot coefficient is $c_{\rm slot}=0.479239\ \pm 0.000001$ numerically.** This is an empirical absolute quadrature uncertainty for the center of this geometry. The original upper-order value 0.47923081 used $\log(ka)_{\min}=-14$. The independent composite product rule found 0.47923142 on that truncated range and about 0.00000763 below it, giving 0.47923905. Its two finest estimates differ by $9\times10^{-8}$. [Independent method and results](../reviews/sp-transport.md) · [Historical scan](../runs/sp-transport/slot_c_coeff.csv)

| What varies in the revised quadrature | Fixed parameters | $c_{\rm slot}$ |
|---|---|---|
| Lower limit $\log(ka)_{\min}=-14,-18,-22,-26$ | $n_k=n_u=80$, $(ka)_{\max}=24$ | 0.479231075, 0.479238531, 0.479238706, 0.479238710 |
| Upper limit $(ka)_{\max}=6,12,24,36$ | $n_k=n_u=80$, $\log(ka)_{\min}=-22$ | 0.479238424, 0.479238706, 0.479238706, 0.479238706 |
| Order $n_k=n_u=52,64,80,96$ | $\log(ka)_{\min}=-22$, $(ka)_{\max}=24$ | 0.479237973, 0.479238438, 0.479238706, 0.479238827 |

The finest revised value differs from the independent 0.47923905 by $2.2\times10^{-7}$. In the historical parameter scans $\lambda_z$ is the **vertical offset** of the source and observer above a thin metal sheet. A physical subband requires averaging both coordinates over the subband profile. The parameter `inv_chi` is the diagonal coefficient multiplying the induced density after dividing the Fourier equation by two. With $\sigma=-\chi\phi$, $G_0=1/r$ and $q_{\rm TF}=2\pi\chi$, this coefficient is $\pi/(q_{\rm TF}a)$. [Cutoff and order scan](../runs/sp-transport/slot_cutoffs.csv)

### 2. Embedded-strip width, point-model fold and illustrative Jain trend

**Continuum validation.** The embedded straight-strip half-width obeys $a^2=2\Delta\mu/(\pi g_\nu)$ in dictionary units. The periodic sinusoid ($N_x=1024$, $L=400$, $T=0$, $\Delta\mu=0.12$, $g_\nu=0.2\times2\pi/L$) gives $a=4.8828125\,\ell_B$ from the pinned length of two strips, versus the local straight-strip value $4.93124\,\ell_B$ (0.98% difference, below 1.1%). ADMM converged at iteration 43 with primal/dual residuals $7.56\times10^{-9}/9.17\times10^{-8}$. This coefficient is for the embedded geometry. Pikus–Efros (1993), Eqs. (4), (13), (19), and Efros (1999), Eq. (5), give the strip convention. The one-sided CSG edge has different boundary conditions. [Pikus–Efros](../refs/pikus-1993-magnetocapacitance/paper.pdf) · [Efros, Eq. (5)](../refs/efros-1999-electrostatics-cond-mat-9905368/paper.pdf) · [Accepted embedded-width derivation](th-screening.tex)

**Exact fold within the point-image model.** Assume $\Delta_s=\Delta_h-cq_*^2/a$, use $\Delta\mu=\Delta_s/q_*$ in the embedded formula, and set $A=2\Delta_h/(\pi q_*g_\nu)$, $B'=2cq_*/(\pi g_\nu)$. The upper positive root of $a^3-Aa+B'=0$ reaches a double root when its derivative vanishes. This gives
$$a_c=\frac{3cq_*^2}{2\Delta_h},\qquad \Delta_{s,c}=\Delta_h/3,\qquad
g_c=\frac{8\Delta_h^3}{27\pi c^2q_*^5}.$$
Above $g_c$ there is no positive root. The solver explicitly returns collapse there, includes the marginal positive root at equality, and brackets the upper root below the fold. In the independent test $\Delta_h=3/2$, $c=q_*=1$, the marginal cubic factors as $(a-1)^2(a+2)$. At $g/g_c=0.999999$ the upper root is 1.00057779508817. At 1.000001 and 1.001 the width and gap both vanish.

**Regularized model.** Replacing $a$ in the image denominator by $\sqrt{a^2+R^2}$ gives a different existence condition. In $x=a^2$ the solver brackets the upper zero of $x-A+B'/\sqrt{x+R^2}$ above its constrained minimum. It returns zero if no positive root exists. For $\Delta_h=1.1$, $c=0.5$, $q_*=1$, $g=1/(8\pi)$ and $R=3$ it gives $a=4$ and $\Delta_s=1$. At $R=1$ the preceding fold-test model still has a positive root at $1.000001\,g_c$. Returned `g_c_exact` and `a_c_exact` always describe the point limit.

| $\nu$ | Illustrative $\Delta_h/E_C$ | $a/\ell_q$ | $\Delta_s/\Delta_h$ in point-image model | DHM Fig. 3 inferred $\Delta_s$/calculated $\Delta_h$ |
|---|---:|---:|---:|---:|
| $1/3$ | 0.065 | 1.06 | 0.407 | $7.8/14=0.557$ |
| $2/5$ | 0.035 | 1.00 | 0.675 | $3.4/6.1=0.557$ |
| $3/7$ | 0.023 | 0.86 | 0.751 | $2.4/4.1=0.585$ |
| $4/9$ | 0.016 | 0.73 | 0.774 | $1.3/3.1=0.419$ |

The left comparison uses one prescribed gradient $0.015\,\ell_B^{-1}$ and $c=2/\pi$ for a circular hole. The right comparison uses Du sample A's Arrhenius data interpreted with the d'Ambrumenil–Halperin–Morf (DHM) saddle/tunnelling model. Its denominator comes from homogeneous finite-system calculations with thickness and perturbative LL mixing. The two trends differ for these choices. Widths comparable to $\ell_q$ put the point approximation in doubt in all four rows. DHM's discussion of the ratios (source lines 377–384 of `model_disorder.tex` and the following paragraph) also considers residual short-range disorder and finite pair separation. [Point-image rows](../runs/sp-transport/strip_collapse_jain.csv) · [DHM, Fig. 3 inset and adjoining discussion](../refs/dambrumenil-2011-dissipative-conductance-1008.0969/paper.pdf)

A separate circular-hole calculation fixes the electron pair's center, restricts the relative radius to $r<2(0.995)a$ and evaluates induced pair matrix elements. At $a=2\,\ell_B$, $\delta(V_1-V_3)/(V_1-V_3)=-0.645$ and the included $m=3$ weight is 0.559. At $a=5\,\ell_B$ the ratio is $-0.0175$. The denominator is a bare pair-energy difference. Converting this change or the image self-energy to one interacting gap requires a matched many-body strip calculation. Their percentages cannot be added. [Pair and image calculations](../runs/sp-transport/slot_vs_pseudopotential.csv)

### 3. Finite-torus one-hole projection — matrix elements and spectra

On the square torus at $N_\phi=3N+1$, let $P$ project onto the clean lowest one-hole manifold. The reported `F_qh` at **nonzero** $q_x$ is $3|\langle K_y|\rho_{\bf q}|K_y\rangle|$, a guiding-center matrix element of the projected **electron density** $P\rho_{\bf q}P$. At $q=0$, $\rho_0=N I$. A localized, charge-normalized defect form factor needs a localized packet, a bulk-background subtraction and a low-$q$ limit. The ridge reported in the original `n_j` is a ridge in *orbital occupation*.

| $N$ | $q_1\ell_B=\sqrt{2\pi/N_\phi}$ | $F$ for $V_1$ | $F$ for Coulomb | Point-QH comparison $\exp(-3q_1^2\ell_B^2/4)$ |
|---|---:|---:|---:|---:|
| 4 | 0.6952 | 1.38269 | 1.1455 | 0.69594 |
| 5 | 0.6267 | 1.31414 | 1.1621 | 0.74489 |
| 6 | 0.5751 | 1.26474 | 1.12227 | 0.78034 |
| 7 (independent sector check) | 0.5344 | 1.22867 | 1.11994 | 0.80719 |

Both finite models show first-mode enhancement. The independent sector check used the occupation DFT and electronic LLL envelope. Changing $N$ changes $q_1$ too. The Coulomb quotient $(F-1)/(q_1\ell_B)^2$ moves from 0.370 to 0.420 between $N=6$ and 7. A bulk Coulomb curve would need localization, aspect or fixed-$q$ checks. [Finite-torus data](../runs/sp-transport/saddle_ed_formfactor.csv) · [Independent results](../reviews/sp-transport.md)

The planar Laughlin one-hole model supplies a more specific interpretation. For the background-subtracted electron density $d(r)$, $J_{3,1}=\int [r^2/(2\ell_B^2)-1]\,d(r)\,d^2r=1/3$ and $\int d\,d^2r=-1/3$. Thus its signed second moment vanishes. If the guiding center is identified with an effective LLL and its coherent packet contributes $\exp(-3q^2\ell_B^2/4)$, the localized profile is consistent with a projected $+(3/4)(q\ell_B)^2$ term at small $q$. The identification is conditional and explains why an enhanced projected amplitude can coexist with zero localized second moment. [Comparin et al., Eqs. (1), (6), (11)–(15) and Fig. 1](https://arxiv.org/pdf/2112.02901)

**Finite spectral comparison.** For $N=5$, $N_\phi=16$ and Coulomb interaction, the clean separation $d_{\rm 1h}=0.0569791\,E_C$ is above the *one-hole* manifold at this flux. The dictionary parent neutral gap $\Delta_n$ uses the parent flux. The full Hamiltonian includes the periodic Harper potential. The RMS compares the **lowest 16 sorted** full eigenvalues with the 16 projected levels after centering each set by its own mean, then divides by the projected bandwidth. In each spectrum, the midband spacing is the average of the two gaps adjacent to the selected middle level. Weights are averages of $\langle\psi_i|P|\psi_i\rangle$ for the lowest full states.

| $V_0/d_{\rm 1h}$ | Centered RMS / projected bandwidth | Full/projected midband spacing | Mean clean one-hole weight |
|---:|---:|---:|---:|
| 0.50 | 0.452% | 0.932 | 0.983 |
| 0.80 | 5.78% | 0.827 | 0.768 |
| 1.20 | 19.25% | 0.573 | 0.432 |

At 0.50 the full midband spacing is already 6.8% below the projected spacing even though the centered RMS is small. At 0.80 the *minimum* projector weight is 0.0518. These observables show mixing with states outside this finite clean subspace. The excitation identities and any magnetoroton contribution are unresolved. Periodic energy levels do not give a transmission error bar or a universal mixing threshold. A spatial RMS potential on a screening map cannot substitute for the single Fourier amplitude $V_0$. [Spectra](../runs/sp-transport/saddle_ed_spectra.csv) · [Projector weights](../runs/sp-transport/one_hole_projection.csv)

### 4. Activated single-saddle model

In its own experiment the code integrates the Fertig–Halperin transmission against $e^{-E/(k_BT)}\,dE/(k_BT)$ from $0$ to $\Delta_s$, as in DHM Eq. (1). It samples barrier heights from a uniform distribution on $[0,\Delta_s]$, log-averages saddle conductances and adds quasiparticle and quasihole contributions. At prescribed $a/\ell_q=1,2,6$, the model returns apparent $\Delta_i/\Delta_s=0.395,0.867,0.993$ and extrapolated prefactors $\sigma_0/(q_*^2 e^2/h)=0.782,1.200,1.764$. This thermal integral is used only in the standalone saddle experiment. [Model data](../runs/sp-transport/dhm_arrhenius_table.csv) · [DHM, Eq. (1) and transmission immediately below](../refs/dambrumenil-2011-dissipative-conductance-1008.0969/paper.pdf)

### 5. Two-dimensional screening — last-iterate diagnostics

Both synthetic sweeps use a fixed gapless reference gradient to solve the *local* strip equation at each pixel if image reduction is enabled. The local width feeds a fixed gap map into one cusped ADMM solve. There is no outer update of gaps from the resulting density. The reported primal residual is the RMS splitting error $G\nu-z$ and the reported dual diagnostic is $\rho_{\rm ADMM}\,\mathrm{RMS}(z-z_{\rm old})$. Convergence requires both residuals to be below $10^{-6}$. The solver records them at the stopping iterate. For $R_{\rm qp}>0$, it then reconstructs the density used for some reported observables.

| Grid, box and experiment | Convergence at the stated cap | Meaning of the outputs |
|---|---|---|
| Historical $128^2$, $160\,\ell_B$, nine single-cusp configurations | **0/9**, all at 350. Numerical residuals were not saved. | Last iterates. For `sc_img_ds8`, $V_{\rm rms}=0.0532\,E_C$ and the median-curvature proxy gives $a_{\rm eff}/\ell_q=4.80$. Physical saddle widths and donor requirements remain undetermined. |
| Historical $128^2$, same box, eight six-cusp fillings | **Unknown**, cap 300. Flags, iteration counts and residuals were not saved. | At mean filling $1/2$, 91.3% of the last iterate lies outside six preset filling windows of half-width 0.004. This statistic carries no conductivity or RMF-metal classification. |
| Revised $32^2$, $40\,\ell_B$, same nine single-cusp configurations | **0/9** at 350. For `sc_img_ds8`, residuals $5.41\times10^{-4}/1.49\times10^{-3}$. | Targeted repeat at the same spacing in a smaller box, using the corrected width solver. Every row saves the flag, iteration count, cap, tolerance and both residuals. |
| Revised $32^2$, same box, eight six-cusp fillings | **1/8**. The $1/2$ row met tolerance at iteration 13 ($6.52\times10^{-8}/6.79\times10^{-7}$). The other seven hit 300. | The converged row refers only to the smaller model instance. The original $128^2$ status cannot be reconstructed from its area fractions. |

The large maps have neither demonstrated numerical convergence across the sweeps nor mesh control. The evidence supports no conclusion about smooth compensated donors, a need for sharp/excess donors, actual transmission, or transport through any of the filling windows. The trace never reads these maps. [Historical single-cusp](../runs/sp-transport/screening_2d_summary.csv) · [Historical six-cusp](../runs/sp-transport/screening_multifraction_lll.csv) · [Instrumented small sweeps](../runs/sp-transport/diagnostics_32/)

### 6. Regular network — finite bars, seams and transfer matrices

**Bulk identity and contacts.** For a classical local constitutive law $\rho=\rho^{\rm CF}+2sR_K\epsilon$ with a spatially constant $s$, the added field $2sR_K\epsilon j$ has curl proportional to $\nabla\cdot j=0$. At fixed mean current with compatible periodic bulk conditions this shifts the effective resistivity by the same tensor. The transformation need not preserve equipotential contacts. Experiment 5 solves an **integer** six-terminal $12\times6$ network with one ideal background channel. The last two columns copy $R_{xx}$ and add 2 to $R_{xy}$ as illustrative arithmetic. A fractional open bar would require its own boundary solution. In the i.i.d. synthetic ensemble, the mean-curve peak $R_{xx}$ changes from about 0.263 at full dephasing to 0.303 at full coherence (ten phase/disorder realizations). [Open-network rows](../runs/sp-transport/bdcsn_coherence_transition.csv)

Near an integer CF plateau the linear coefficient multiplying a small $\sigma^{\rm CF}_{xx}$ under the modular map is $q_*^2$. The Polyakov–Shklovskii factor of two also assumes two activated carrier types, smooth disorder and an appropriate temperature window. For the isotropic two-phase semicircle the dictionary convention gives
$$\sigma_{xx}^2+\left(\sigma_{xy}+\frac{\nu_1+\nu_2}{2}\right)^2
=\left(\frac{\nu_1-\nu_2}{2}\right)^2,$$
in units of $e^2/h$. The uniform incoherent lattice obeys the corresponding identity exactly. Ruzin–Feng relate it to perpendicular phase-averaged currents, with numerical evidence for the coherent case. The prototype does not establish that an arbitrary saddle graph has that property. [Polyakov–Shklovskii, Eqs. (5)–(6) and conclusion](../refs/polyakov-1995-activated-cond-mat-9409104/paper.pdf) · [Ruzin–Feng, Eqs. (1), (3)–(8)](../refs/ruzin-1995-semicircle-cond-mat-9408043/paper.pdf)

**Tile seams.** A four-terminal $12\times12$ test uses the same full solver and link phases on each side of the comparison. The modified run sets $p=1$ on seam links. For tile width 6 and $p=0.2$ ($6/L_\phi=1.339$), five realizations give **mean relative Hall error 1.031%, mean relative conductance-matrix error 1.646%, maximum conductance error 2.569%**. At $p=0.5$ ($6/L_\phi=4.159$) the means are 0.196% and 0.452% respectively. These are sample means on one grid. A universal 1% threshold, an exponential error law, and speedup by independent tile solves are unverified. [Tile data](../runs/sp-transport/bdcsn_block_cg_error.csv)

**Transfer matrix.** One A+B double layer is one longitudinal unit. $M$ counts transverse nodes per sublayer, and $\Gamma_M=M\gamma_{\min}$. At $\theta_x=0$ the saved values for $M=4,6,8,12$ are 0.864, 0.801, 0.885, 0.817. For $M=12$, seed 54 and 1,800 double layers, the paired middle QR rates on the whole path give **0.817124**. The printed **0.076334 is a nominal block SEM** from column $M$ alone, discarding the initial roughly 10% and treating successive eight-layer blocks as independent. The independent review found a 24-path mean 0.82434, path SD 0.0820 (SEM of the paired path mean about 0.0167), and median one-column block SEM 0.0808. The independent-path SEM describes sampling at fixed width and length only.

Slevin–Ohtsuki fit corrections to scaling at widths 16–128 to obtain $\Gamma_c=0.780$ [0.767, 0.788]. Their fit excluded all widths in this prototype. Here $\Lambda_M=1/\Gamma_M$ falls from 0.717 to 0.443 at $\theta_x=0.50$, consistent with localization on this sequence. The prototype fits neither a critical parameter nor an exponent. [Transfer rows](../runs/sp-transport/cc_transfer_matrix.csv) · [Independent streams](../reviews/sp-transport.md) · [Slevin–Ohtsuki, Eq. (1), Figs. 1–2 and Table I](../refs/slevin-2009-qh-exponent-0905.1163/paper.pdf)

### 7. Illustrative field trace — periodic sheet resistivities

The trace uses fixed GaAs constants, synthetic $n=n_d=1.5\times10^{11}\,\mathrm{cm}^{-2}$ and $d_s=70$ nm, hard-coded illustrative gaps and one seeded correlated Gaussian field on a periodic $16\times16$ incoherent network. The code **still sums channels when a strip collapses**, using a fallback gap $0.01\,E_C$ and width $2\,\ell_B$. Each synthetic saddle uses a logistic with heuristic energy width $\sqrt{(k_BT)^2+(E_{\rm tun}/\pi)^2}$. The near-half-filled RMF response is blended with weight $\exp[-((\nu-0.5)/0.048)^4]$. The trace uses neither DHM's thermal integral nor the torus spectra, screening maps, experimental trace or ground-truth data.

| Example at 80 mK | $B$ (T) | Actual sampled $\nu$ | $\rho_{xy}/R_K$ | $\rho_{xx}$ (Ω per square) |
|---|---:|---:|---:|---:|
| Near 1 | 6.23697 | 0.9946331 | 0.99999268 | 15.6699 |
| Near $2/3$ | 9.30588 | 0.66662153 | 1.5000000 | 0.73595 |
| Near $1/2$ | 12.37479 | 0.50130156 | 1.9948072 | 4128.506 |
| Near $1/3$ | 18.65210 | 0.33258996 | 3.0000000 | $5.43\times10^{-7}$ |

These are outputs of the specified illustrative model, with no sample prediction uncertainty. The largest adjacent Hall drop in increasing $B$ at 80 mK is $-0.0117366\,R_K$ between $\nu=0.41674195$ and $0.41287287$. Its cause was not isolated. No correlated-donor suppression factor was measured for this trace. [360 model rows at 80, 200 and 450 mK](../runs/sp-transport/prototype_fqhe_trace.csv)

## Compute and provenance

The original 2-thread driver took **2,887.9 s (48.1 min) outside `bin/heavy`**, exceeding the project's queue rule on runtime alone. The author reported 2,468.9 s in Experiment 4, including roughly 2,300 s for eight $128^2$ six-cusp maps (about 288 s/map at cap 300). The historical report gives 3.22 s for the 360-row illustrative trace alone. That time excludes the screening, graph, dephasing and contact calculations required by the architecture. Future full-driver and full-scale screening runs go through the heavy queue.

| Production planning assumption | Arithmetic or verification status |
|---|---|
| 200 fields × 3 temperatures × 5 seeds; no reuse of converged screening maps across combinations | 3,000 maps. Donor draws could be reused across temperatures, but the temperature-dependent screening solve would still be needed. |
| Hypothetical 20-fold reduction of the six-cusp cost | $288/20\simeq14.4$ s/map at the **same** $128^2$ and cap. No lookup-table speedup or cost to reach convergence has been measured. |
| Hypothetical 3 s per $256^2$ map | 150 serial minutes of screening alone, or 30 minutes at ideal five-way throughput (five simultaneous two-thread maps). Throughput, memory contention, enlarged grid and convergence cost are unmeasured. |
| **Previously quoted 1.5–3 h per production trace** | **Unverified planning estimate.** Independent tile stitching, full hand-offs, peak memory and queued end-to-end wall time have not been benchmarked. |

`1b377c1` and `9ad9436` are **base HEADs of shared working trees**. They contain sibling changes and a stub for this node. `47f883d` is the first mainline snapshot containing the prototype code, suite and CSVs. No contemporaneous digest identifies every byte used by the original uncommitted runs. The provenance record distinguishes the archival snapshot from the current executed source/input hashes and gives the commands. [Run provenance](../runs/sp-transport/provenance.md)

## Unresolved / failed

The method has no error budget from a growth sheet to a sample resistance. The immediate physics gaps are a matched interacting-strip calculation, identification of the states mixed into the one-hole band, and a scattering calculation relating those states to a transmission. The numerical gaps are converged two-dimensional maps with mesh checks, a connected saddle graph and independent tile solves. A dephasing law and the measured contact configuration are required before the network can be compared to the North Star transport observable.

## Changes after round 1

**GPT-6.2 Astra** revised Gemini 4 Neon's draft in response to GPT-6.2 Sol's review. The strip solver now uses the fold and an upper-root bracket everywhere; the tests cover the marginal root, a $10^{-6}$ supercritical gradient, regularization and independent slot quadrature. New runs isolate slot cutoffs, measure one-hole projector weights and record both ADMM residuals for both reduced sweeps. The historical records identify unavailable diagnostics and distinguish base HEADs from artifact snapshots. The physics claims now distinguish the Jain model comparison, the projected electron density, finite-network statistics, the illustrative sheet trace and the unverified production plan.

## Proposed dictionary entries

- $q_*>0$ is the magnitude of the elementary defect charge in units of $e$, and $\ell_q=\ell_B/\sqrt{q_*}$. The dictionary already specifies the defect signs and the chemical-potential jump.
- $c_{\rm hole}=2/\pi$ (analytic) and $c_{\rm slot}\simeq0.479239$ (numerical, estimated absolute uncertainty $10^{-6}$) are center self-energy coefficients for ideal *coplanar grounded metal* in the two geometries of §1.
- $\Delta_s$ denotes a model saddle barrier or local pair-creation scale with its specific model stated. The clean dictionary gap $\Delta_c$ and an apparent Arrhenius slope have separate meanings.

## References fetched

The first draft added Hu–Jain, Polyakov–Shklovskii and Fendley–Ludwig–Saleur to `refs/`. Hu–Jain Eqs. (4)–(7) include an occupied-orbital-dependent potential and self-consistency. They supply no resource ceiling for the calculation proposed here. Polyakov–Shklovskii's `source.tar.gz` contains a single compressed TeX file. Fendley–Ludwig–Saleur, Secs. V B and VI, especially Eq. (5.8), give $eV/(k_BT)=7.1886856$ as the onset of a finite-bias differential-conductance maximum for a single $\nu=1/3$ point contact. This provides neither a generic Jain-edge identification $g=\nu_*$ nor an error estimate for SPT-6. [Hu–Jain](../refs/hu-2019-kohn-sham-1907.06428/paper.pdf) · [Polyakov–Shklovskii](../refs/polyakov-1995-activated-cond-mat-9409104/paper.pdf) · [Fendley–Ludwig–Saleur](../refs/fendley-1995-point-contact-cond-mat-9503172/paper.pdf)
