# xv-llmix-ed · Landau-level mixing by exact diagonalization

## Statement

Compare first-order two- and three-body perturbation theory and explicit multi-Landau-level diagonalization for spin-polarized electrons with zero-width chord Coulomb interactions on the sphere. The particle–hole conjugate sizes are $(N,2Q)=(3,6)$ at $\nu=1/3$ (shift 3) and $(4,6)$ at $2/3$ (shift 0). Energies are in $E_C$, and the gap is the lowest neutral excitation at fixed $N,2Q$. Ground energies include the uniform background $-N^2/(2\sqrt Q)$ and exclude the LLL kinetic offset. No density rescaling is applied.

The direct Hamiltonian uses monopole harmonics at physical flux $2Q$. Its finite-sphere kinetic energy above the LLL is $[n+n(n+1)/(2Q)]/\kappa$ per electron, from the spherical Laplacian in th-pseudopotentials. The same denominator is used in the curvature-matched first-order calculation. Width, spin flips, subbands and disorder are outside this model. [Wooten–Macek, Eq. (2)](../refs/wooten-2014-sphere-1408.5379/paper.pdf#page=2)

## What was built

The direct route contracts two single-particle density tensors and diagonalizes the resulting sparse Slater Hamiltonian at $L_z=0$ in every retained LL. The Coulomb multipole coefficient is $1/\sqrt Q$ at each rank. The kinetic cutoff is on each electron's maximum LL index, with all occupations below it included. Angular momentum is recovered from $L_+$. [Wooten–Macek, Eqs. (4)–(5)](../refs/wooten-2014-sphere-1408.5379/paper.pdf#page=2)

The perturbative route starts from the analytic sphere LLL Coulomb pseudopotentials of th-pseudopotentials, Eq. (pp-foc). We evaluate th-llmixing (LM.1)–(LM.2) with independent coupled two-particle vertices. The entire two-particle correction is $D$, and the three-particle correction from one virtual excitation, after subtracting its embedded pair part, is $W$. Their LLL expectation in each bare eigenstate gives $E_1$. The numerical direct slopes use only eigenvalues of the full multi-LL Hamiltonian and a three-point Richardson extrapolation of positive-$\kappa$ difference quotients, with smallest step $0.0025$. [Wooten–Macek, Eq. (9)](../refs/wooten-2014-sphere-1408.5379/paper.pdf#page=4)

A separate LLL calculation uses th-llmixing's planar coefficients, obtained through the Julia coefficient API. Pair labels map as $m=2Q-L$. For triples the highest-weight polynomial of each sphere $L$ sector maps to the planar Bargmann space at relative degree $m=3Q-L$. The polar factor of this map gives an isometric projection of the planar matrix, including the two-dimensional planar $m=9$ sector. Ladder operators extend each highest-weight block to the multiplet. This specifies one finite-sphere mapping of planar data at the same physical flux.

Implementation paths are under [src/xv-llmix-ed](../src/xv-llmix-ed). Run the tests with `bin/light -- .venv/bin/python -m pytest test/xv-llmix-ed`. CSVs and provenance are under [runs/xv-llmix-ed](../runs/xv-llmix-ed).

## How it was checked

- The $2Q=6$ LLL pair matrix from the product-basis vertex matches the analytic pseudopotentials within $3.4\times10^{-15}E_C$ (tolerance $2\times10^{-13}E_C$). At $\kappa=0.002$ and $0.001$, the largest $N=3$ low-spectrum shifts from LLL ED were $1.18\times10^{-4}$ and $5.89\times10^{-5}E_C$ (tolerance $0.1\kappa E_C$).
- The full $2Q=6$ LLL determinant matches the exchange integral $g^2[2-B(1/2,g)]/(4R)$ before neutralization within $1.5\times10^{-14}E_C$ (tolerance $2\times10^{-13}E_C$), where $g=2Q+1$ and $R=\sqrt Q$. The one-particle multi-LL Hamiltonian has exactly the monopole kinetic spectrum. The filled LLL determinant can mix with other determinants at finite $\kappa$.
- At $2Q=1$ the two-particle $L=0$ Jacobi quadrature reproduces the full $n_{\max}=6$ $L=0$ spectrum within $7.2\times10^{-14}E_C$ (tolerance $4\times10^{-11}E_C$). Write the wave function as the LLL singlet times a radial function of $p=\sin^2(\gamma/2)$, with measure $p^{2Q}dp$. The two-particle kinetic operator above the LLL on that function, in units of $\hbar\omega_c$, is $-\{p(1-p)\partial_p^2+[2Q+1-(2Q+2)p]\partial_p\}/Q$. At $\kappa^2=(2Q+1/2)(2Q+3/2)/Q$, the radial function $1+\sqrt Q\,\kappa\sqrt p/(2Q+1/2)$ is positive and solves the full radial equation with bare energy $(2Q+3/2)/(2Q\kappa)$. The truncated ED is above this exact all-LL eigenvalue by $1.436\times10^{-5}E_C$ (tolerance $2\times10^{-4}E_C$). The $L_+$ intertwining residual is $2.85\times10^{-14}E_C$ (tolerance $3\times10^{-10}E_C$).
- The conjugate bare LLL spectra obey the exact particle–hole shift $E_{g-N}-E_N=(1-2N/g)E_{\mathrm{filled}}$, before adding the background, within $1.6\times10^{-15}E_C$ (tolerance $2\times10^{-13}E_C$). The two-body corrections alone also give identical gap slopes for the conjugates. The three-body terms split them. The explicit multi-LL calculation has different virtual occupations at the two fillings.
- At $2Q=6$, 24-point Gauss–Legendre quadrature of numerically rotated monopole harmonics gives an antisymmetrized Coulomb matrix element of $-0.0449692719E_C$ between the $(n_1,n_2)=(0,1)$ and $(1,2)$ sectors. It agrees with the product-basis vertex within $6.6\times10^{-16}E_C$ (tolerance $2\times10^{-13}E_C$).
- At $n_{\max}=2$, the normal-ordered $D+W$ matrix matches the full product-basis virtual sum for $N=2,3,4$ at two $L_z$ values within $5.0\times10^{-16}E_C$ per unit $\kappa$ (tolerance $10^{-12}E_C$).

For the slope bound, for each antisymmetric two-particle channel subtract the squared retained Coulomb transition norm from $\langle V^2\rangle$. The latter uses $I_L(2Q-1)/[4QI_L(2Q)]$ in th-pseudopotentials (the same integral as for $\langle V\rangle$, with one higher power of $1/\sqrt p$). The missing state's kinetic cost is at least $\epsilon(n_{\max}+1)+\epsilon(\max(0,n_{\max}+1-L))$ with $\epsilon(n)=n+n(n+1)/(2Q)$. Once $n_{\max}\ge 2Q-1$, a missing intermediate state has two promoted electrons by the triangle rule. Different pairs then give orthogonal terms in the omitted norm, so lifting the channel bounds gives a one-sided bound on each slope. The gap interval subtracts the two energy intervals.

For finite $\kappa$, partition the bare Hamiltonian into retained $A$, discarded $C$, and coupling $B$. The point Coulomb operator is bounded below by $\binom N2/(2R)$. For any energy $x\le\theta=\lambda_2(A)$ below the discarded kinetic threshold plus this repulsion floor, the Schur term $B^\dagger(C-x)^{-1}B$ is bounded above by replacing $C-x$ with the diagonal discarded kinetic energy plus $\binom N2/(2R)-\theta$. In labelled coordinates, terms that promote two electrons outside the cutoff are orthogonal between pairs. For those promoting one electron, Cauchy–Schwarz bounds the coherent sum at a fixed promoted label by $N-1$ times the sum of norms. A pair's kinetic energy bounds the discarded determinant kinetic energy from below. This gives an upper operator $T$ for the Schur term as a sum of weighted positive two-body operators. The first two eigenvalues of $A-T$ bound those of the full system below, and the eigenvalues of $A$ bound them above.

For the refined bound, the pair channels are summed through $n=12$. The remaining pair closure uses the exact projected $V^2$ operator and the minimum omitted pair denominator; these remainders receive the conservative factor $N-1$. The Legendre coefficients of $V^2$ after subtracting the contact term are $-(2k+1)H_k/(2R^2)$, obtained by integrating $[P_k(u)-1]/(1-u)$. The contact term vanishes on the smooth antisymmetric pair basis. The $n_{\max}=2$ finite-$\kappa$ enclosure contains the explicit $n_{\max}=3$ energies at $\kappa=0.75$ for $N=2,3$.

## Results

| Filling | $E_0/N$ | $\Delta_0$ | Sphere $E_1/N$ | Planar-mapped $E_1/N$ | Sphere $\Delta_1$ | Planar-mapped $\Delta_1$ |
|---|---:|---:|---:|---:|---:|---:|
| $1/3$ | −0.503779606 | 0.118991576 | −0.000672920 | −0.006685472 | −0.018956812 | −0.014813465 |
| $2/3$ | −0.550097722 | 0.118991576 | −0.007561447 | −0.029319491 | −0.001539679 | +0.027659813 |

These are slopes per unit $\kappa$ in $E_C$ with $n_{\max}=48$ virtual sphere LLs and the separate planar-coefficient truncation specified by the export. For the sphere ground slopes the downward cutoff bounds are $1.5\times10^{-13}$ and $5.1\times10^{-8}$ respectively. The gap slope intervals relative to the quoted centers are $[-1.34\times10^{-7},+4.3\times10^{-13}]$ and $[-3.34\times10^{-7},+2.01\times10^{-7}]$. They bound omitted LLs rather than finite-sphere curvature. The two-body contribution to both sphere gap slopes is $-0.021908674$. The three-body contributions are $+0.002951862$ and $+0.020368995$, respectively.

Planar-mapped minus sphere slopes are $(-0.006012552,-0.021758044)$ for the ground energy per particle and $(+0.004143348,+0.029199492)$ for the neutral gaps. The $2/3$ gap slope reverses because of curvature in the three-body coefficients at $2Q=6$. Both $W_3$ and $W_6$ change sign, from sphere values of $+0.00258928$ and $+0.00571953$ to planar values of $-0.01810120$ and $-0.01068120$. The three-body term acts on all four electron triples at $2/3$. In the $L=0$ ground state every triple has $L=3$ (relative $m=6$), so the three-body ground slope per particle equals $W_6$. The two-body part gives an identical gap slope at the two fillings within each geometry, $-0.021908674$ on the sphere and $-0.024214593$ with mapped planar coefficients.

At matched $n_{\max}=1,2,3,4$ the direct numerical slopes and the curvature-matched coefficients agree within $2.4\times10^{-9}E_C$ per unit $\kappa$ across both energies and gaps. Halving the extrapolation window moves any fitted slope by at most $3.4\times10^{-9}E_C$. The direct $n_{\max}=4$ ground slopes are $-0.00067206613$ and $-0.00747937992$, and the gap slopes are $-0.01874222316$ and $-0.00132505335$. The omitted virtual LLs account for further changes of about $(-8.54\times10^{-7},-8.21\times10^{-5})$ for the ground slopes and $(-2.146\times10^{-4},-2.146\times10^{-4})$ for the gap slopes. The remaining tails are the $n_{\max}=48$ bounds above. For $2/3$, retaining only $n=0,1$ instead gives a positive gap slope $+0.004980742$. The maximum direct eigenpair residual on the scan is $8.9\times10^{-11}E_C$. The two lowest absolute energies decrease monotonically with the direct cutoff at each shared grid point.

### Finite mixing

The direct $2/3$ gap branch changes from $L=2$ to $L=3$ between $\kappa=0.25$ and $0.30$. Reordering the curvature-matched linear levels predicts the crossing at $\kappa=0.2585$ with the $n_{\max}=48$ virtual sum. At $\kappa=0.75$, the $2/3$ direct-minus-linear gap residual is $+0.0008614E_C$ after reordering the first-order levels, which selects the $L=3$ branch. Retaining the initial $L=2$ line gives $-0.0057491E_C$. At $1/3$ the direct gap stays at $L=2$, while the planar-mapped lines spuriously put $L=3$ lowest above $\kappa\simeq0.266$. The branch-ordered comparisons below use the two lowest of the individual first-order energies at each sampled $\kappa$.

| Filling | $\kappa$ | Direct $E_g/N$ | Direct $\Delta_n$ | Direct minus sphere linear $E_g/N$ | Direct minus sphere linear $\Delta_n$ |
|---|---:|---:|---:|---:|---:|
| $1/3$ | 0.750000 | −0.50426836 | 0.10626725 | +0.00001593 | +0.00149329 |
| $2/3$ | 0.750000 | −0.55505307 | 0.11208768 | +0.00071574 | +0.00086140 |
| $1/3$ | 0.831744 | −0.50431985 | 0.10502800 | +0.00001945 | +0.00180364 |
| $2/3$ | 0.831744 | −0.55552390 | 0.11104126 | +0.00086301 | +0.00104025 |

At $\kappa=0.75$ increasing the direct cutoff from $n_{\max}=3$ to $4$ lowers the two ground energies per particle by $1.39\times10^{-6}$ and $3.75\times10^{-5}E_C$, and lowers the gaps by $9.54\times10^{-5}$ and $9.14\times10^{-5}E_C$. The refined all-LL ground error bounds are downward by at most $1.02\times10^{-6}$ and $1.70\times10^{-4}E_C$ per electron. The gap intervals relative to the direct values are $[-2.985\times10^{-4},+3.06\times10^{-6}]$ and $[-9.426\times10^{-4},+6.764\times10^{-4}]E_C$. At the nominal $10$ T value, the ordered sphere gap residual intervals are $[0.001469,0.001807]$ and $[-0.000023,0.001806]E_C$.

At $\kappa=0.75$, the direct-minus-planar-mapped ordered residuals are $+0.00452535$ and $+0.01703427E_C$ per electron for the ground and $+0.00472504$ and $-0.00397988E_C$ for the gap. These four deviations survive the stated all-LL bounds at this point.

The margins are $5\times10^{-4}E_C$ per electron for the ground energy and $10^{-3}E_C$ for the neutral gap. Against the branch-ordered $n_{\max}=48$ sphere linear prediction, the $n_{\max}=4$ direct grid first exceeds the margins at the following samples. The third column identifies the first of the tested samples at which the cutoff enclosure lies entirely beyond the margin.

| Observable | Grid interval containing the first sampled crossing | First sample with the cutoff enclosure beyond the margin |
|---|---:|---:|
| $1/3$ ground energy per electron | No crossing through $\kappa=2$ | — |
| $1/3$ neutral gap | $(0.60,0.65]$ | $0.75$ |
| $2/3$ ground energy per electron | $(0.60,0.65]$ | $0.75$ |
| $2/3$ neutral gap | $(0.80,0.831744]$ | $1.75$ |

With the same $n_{\max}=4$ cutoff in both routes, the first ordered gap crossings are at $0.65$ and $0.90$, and the $2/3$ ground-energy crossing is at $0.70$. The $1/3$ ground energy stays below its margin through $\kappa=2$. These are grid criteria and do not locate the first continuum crossing. The raw levels, fixed-branch and reordered residuals, and margin results are in [comparison.csv](../runs/xv-llmix-ed/comparison.csv) and [crossings.csv](../runs/xv-llmix-ed/crossings.csv).

All seven tests passed. The plot displays the ordered sphere residuals through $\kappa=1.25$ with the 10 T truncation intervals. [Residual plot](../runs/xv-llmix-ed/residuals.png)

### Reproduction

Run from the repository root.

~~~sh
bin/light -- julia --project=. --startup-file=no src/xv-llmix-ed/coefficients.jl runs/xv-llmix-ed/planar-coefficients.csv
bin/light -- .venv/bin/python -B src/xv-llmix-ed/run.py
bin/light -- .venv/bin/python -B src/xv-llmix-ed/run.py --direct-tops 4 --append-kappa 1.5 1.75 2.0
bin/light -- .venv/bin/python -B src/xv-llmix-ed/bounds.py
bin/light -- .venv/bin/python -B src/xv-llmix-ed/compare.py
bin/light -- .venv/bin/python -B src/xv-llmix-ed/planar_pair.py
bin/light -- .venv/bin/python -B src/xv-llmix-ed/curvature.py
~~~

We recomputed the sphere coefficients and fitted a cubic in $1/(2Q)$ through $2Q=12,24,48,96$ for each entry below. Across nine channels the ten fitted values agree with th-llmixing's planar values within $1.16\times10^{-6}E_C$ per unit $\kappa$. The largest difference is for the upper $W_9$ eigenvalue. The sphere pair sums use $n_{\max}=72$. The three-body sum terminates at $2Q-1$. [Sphere coefficients](../runs/xv-llmix-ed/curvature.csv) · [Extrapolation CSV](../runs/xv-llmix-ed/curvature-extrapolation.csv)

| Coefficient | Sphere fit at $1/(2Q)=0$ | th-llmixing planar |
|---|---:|---:|
| $D_1$ | −0.0327622582 | −0.0327632663 |
| $D_3$ | −0.0055334406 | −0.0055334615 |
| $D_5$ | −0.0021796686 | −0.0021797856 |
| $W_3$ | −0.0181012272 | −0.0181012024 |
| $W_5$ | +0.0032647823 | +0.0032648915 |
| $W_6$ | −0.0106810434 | −0.0106811981 |
| $W_7$ | +0.0059446794 | +0.0059450976 |
| $W_8$ | −0.0047727199 | −0.0047728920 |
| $W_9$ lower eigenvalue | −0.0049001990 | −0.0049009903 |
| $W_9$ upper eigenvalue | +0.0052727307 | +0.0052738890 |

The separate opposite-spin planar pair ED integrates the radial Coulomb matrix in a Laguerre basis. At relative $m=0$ and $n_{\max}=192$, its numerical slope is $-0.344357067$ (virtual-sum value $-0.344357047$, downward tail at most $0.001302084$). This interval excludes the published $-0.3422$ by at least $0.00215$. The all-LL integral gives $-0.345654902$, a signed difference of $-0.003454902$. At $m=6$, the independent sum gives $-0.00154853750$ versus $-0.0016$, a difference of $+0.00005146250$. Both reproduce the LLL differences identified in th-llmixing (PN Table I, zero width). For the polarized $W_8$, linear, quadratic and cubic fits in $1/(2Q)$ to the last two, three and four sphere rows give $-0.00476948$, $-0.00477487$ and $-0.00477272$. These agree with th-llmixing's $-0.00477289$ to within $3.5\times10^{-6}$ of each fit and lie $0.000069$–$0.000075$ below PN Table II's central value $-0.0047$. The spread is an extrapolation diagnostic. [Peterson–Nayak, Tables I–II](https://doi.org/10.1103/PhysRevB.87.245129)

The GaAs constants in data/materials and th-model step 8 give $\kappa=0.831743845$ at $10$ T. Its $\kappa\simeq0.747$ example uses $12.407$ T. Both the requested $\kappa=0.75$ and the nominal $10$ T value are sampled.

## Unresolved / failed

All fractional-system energies, gaps, slopes, residuals and margin crossings are for $2Q=6$ only. A second size is wanted to test the size dependence of the neutral-gap comparison. The extrapolation above is for few-body coefficients and has no rigorous curvature remainder bound.

The LL1 pair discrepancies in Peterson–Nayak Table I remain open. The fractional-system comparison uses a spin-polarized LLL.

## Proposed dictionary entries

None.

## References fetched

Used the existing local copies of Wooten–Macek, Eqs. (2), (4)–(5) and (9), and Peterson–Nayak, Tables I–II. [Wooten–Macek](../refs/wooten-2014-sphere-1408.5379/paper.pdf) · [Peterson–Nayak](../refs/peterson-2013-realistic-hamiltonians-1303.1541/paper.pdf)
