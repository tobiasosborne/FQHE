# xv-kubo-b — Independent Hofstadter transport cross-check (draft)

## Statement

Independent spinless square-lattice transport for the static one-particle Route B model with onsite disorder and optional plaquette flux disorder. The zero-temperature responses use $E/t$, $a$ as the length unit, and $\alpha=Ba^2/\Phi_0$ as the signed mean flux per plaquette. Conductivities are in $e^2/h$ and resistances in $h/e^2$. The hopping $t=\hbar^2/(2m_{\rm CF}a^2)$ matches the Route B continuum mass at the bottom of the lattice band. The band bottom is $-4t$ at zero field. Positive $\alpha$ yields negative $\sigma_{xy}$ in the first plateau, with positive upper-minus-lower $R_{xy}$, as in the dictionary.

## What was built

- `src/xv-kubo-b/transport.py` implements the Peierls torus, exact diagonalisation, Lorentzian Kubo–Bastin, twist FHS, magnetic Bloch bands, and lattice Born–Drude quadrature. Twists are spatially uniform for the current operators and confined to seams when taking periodic twist overlaps. The torus seam gives integer-total-flux quantisation even if an individual side is incommensurate with the magnetic unit cell. A discrete Fourier inversion fixes the curl of the link correction to the supplied zero-mean flux noise.
- `src/xv-kubo-b/landauer.py` computes the outgoing lead surface Green functions from the stable transfer subspace, then uses a block Schur recursion to get the contact elements of the bar Green function. It reports scattering unitarity, the two-lead conductance with side probes absent, and the six-lead response with four floating probes. The latter gives both longitudinal edges and both transverse crosses. The end leads are clean, field-matched strips. The side leads are zero-field strips three sites wide, coupled at $t$, with zero onsite shift. The imaginary energy $10^{-8}t$ in the open calculation regulates the Green function numerically. The periodic Kubo regulator is independently varied.
- `src/xv-kubo-b/benchmarks.py` regenerates the independent CSVs with `bin/light -- .venv/bin/python -B src/xv-kubo-b/benchmarks.py`. `runs/xv-kubo-b/provenance.json` identifies the command, repository HEAD, Python package versions and hashes of the uncommitted source. Raw rows preserve each disorder seed. `test/xv-kubo-b/test_transport.py` contains the exact checks.

With $r\to r+\hat\imath$ matrix element $-t\exp(iA_{r,i})$, the velocity in $ta/\hbar$ is the derivative with respect to the uniform link phase in that direction. Let $N$ be the number of sites, $Q_{nm}=(v_x)_{nm}(v_y)_{mn}$, and $Y_n=\eta/[(E_F-E_n)^2+\eta^2]$. For dimensionless energies and velocities the symmetric term is $2\sum_{nm}\mathrm{Re}(Q_{nm})Y_nY_m/N$, with \,$Q$ replaced by $\lvert v_i\rvert^2$ on the diagonal. The expression is the symmetric (Greenwood) part of García et al., Eq. (1). For $d=E_m-E_n>0$, put $\vartheta=\operatorname{atan2}[\eta d,(E_F-E_n)(E_F-E_m)+\eta^2]$. The antisymmetric Hall term is

$$
 \sigma_{xy}^{\rm A}=\frac{4}{N}\sum_{n<m}\mathrm{Im}(Q_{nm})\frac{\vartheta-\sin(2\vartheta)/2}{d^2}.
$$

The pair kernel follows by integrating the difference $Y_n\partial_E\mathrm{Re}\,G_m^+-Y_m\partial_E\mathrm{Re}\,G_n^+$ from $-\infty$ to $E_F$, including the contributions of all occupied states. If $u=(E-E_n)(E-E_m)+\eta^2$, the difference times $dE$ is $2\eta^3 d\,du/[u^2+(\eta d)^2]^2$. At zero broadening the displayed kernel tends to $\pi/d^2$ for a pair across the Fermi level and zero for a pair strictly on the same side. The code also exposes an adiabatic interband regulator with the step occupation and denominator $d^2+\eta^2$, which need not produce the same finite-$\eta$ result.

The twist Chern calculation uses the determinant link of Fukui, Hatsugai and Suzuki, Eqs. (8), (9) and (16). $C$ is minus their positive-oriented determinant circulation for the electron Peierls convention above, so that $\sigma_{xy}=-C e^2/h$. Chern values use fixed occupied rank, and the CSV gives the minimum direct gap, indirect gap, largest absolute plaquette phase and smallest overlap singular value on the twist mesh. An indirect gap maps that rank to a common Fermi energy across twists. For the Hall bar, $T_{ij}$ denotes probability from $j$ to $i$, $I_i=\sum_{j\ne i}T_{ij}(V_i-V_j)e^2/h$, and $R_{xy}$ uses the dictionary's upper-minus-lower sign. The conductivity inferred from $R_{xx}W/L$ and $R_{xy}$ is a homogeneous-sheet diagnostic. The measured open-system quantities are the resistances and transmissions.

## How it was checked

Run `bin/light -- .venv/bin/python -m pytest test/xv-kubo-b`. All ten tests pass.

| Check | Exact comparison and numerical threshold |
|---|---|
| Clean Hofstadter spectrum | At $\alpha=1/3$, $E^3-6E+2\cos k_x+2\cos(3k_y)=0$ in hopping units. Cubic residual $<4\times10^{-14}$; magnetic Bloch decomposition of a twisted torus agrees with real-space ED to $3\times10^{-14}t$. |
| TKNN and Hall sign | Solve $r=pC+qs$ in the principal window (Thouless et al., Eq. (9), in the lattice band counting). All six open gap labels at $1/3$ and $2/5$ agree with FHS to $10^{-12}$. At $\eta/t=0.001$ the maximum Hall deviation is $2.62\times10^{-5}e^2/h$. |
| Field and velocity | Test the plaquette Wilson loops with random flux on both geometries to $2\times10^{-15}$; torus velocity derivative to $4\times10^{-11}ta/\hbar$; seam and uniform-twist spectra to $10^{-14}t$. |
| Sum rules | Use $\mathrm{Tr}\,H=\sum_i V_i$, $\mathrm{Tr}\,H^2=\sum_i V_i^2+4Nt^2$, and $\sum_{nm}\lvert v_{i,nm}\rvert^2=2N(ta/\hbar)^2$. In hopping units traces agree to $2\times10^{-13}$. The optical sum of interband weight and twist stiffness equals the expectation of the diamagnetic operator to $10^{-7}t$. |
| Hall kernel and Onsager | Pair-integrated Hall response agrees with direct energy quadrature to $3\times10^{-10}e^2/h$. Reverse both the uniform and random flux, keeping onsite disorder fixed. The twist-averaged tensor transposes to $2\times10^{-13}e^2/h$, and the probe transmission matrix transposes to $10^{-9}$. |
| Landauer quantisation | The clean zero-field strip agrees with the number of open transverse modes to $8\times10^{-6}e^2/h$. At $\alpha=\pm1/3$ and $E_F/t=\pm1.4$, $G_2=1$ to $10^{-6}e^2/h$, $R_{xx}=0$ and \,$\lvert R_{xy}\rvert=1$ to $0.004h/e^2$. The lead Dyson equation is tested at the degenerate band centre to $10^{-10}$. |
| Born limit | Uniform box variance is $W^2/12$. The onsite Born transport rate is $2\pi(W^2/12)D(E_F)/\hbar$. Momentum-independent scattering and inversion cancel the scattering-in contribution for velocity. At the band edge the lattice integrals recover $m=\hbar^2/(2ta^2)$ and the parabolic Drude result to relative $2\times10^{-4}$. The finite-size numerical test is below. |

## Results

### Three-way comparison

Common parameters were $\alpha=1/3$, onsite box width $W=1.2t$, and independent plaquette box width $W_\phi=0.06\Phi_0$ before centering. The onsite disorder in the torus was the central $N$-slice window of its associated $2N\times N$ Hall bar. The periodic and open plaquette arrays were separately recentered, so their common part differs by a constant mean offset and their boundaries differ. The energy step was $0.075t$ from $-1.65t$ to $+1.65t$. Kubo used $4\times4$ twists at $\eta/t=0.035,0.10$. Values after ± are standard errors over PCG64 seeds, four seeds at $N=9,15$ and two at $N=21$.

FHS returns integer labels by construction. For the quoted gap intersections across seeds, each plateau rank must have a positive sampled indirect gap and a maximum absolute plaquette phase below $\pi/2$, a conservative cutoff away from the branch at $\pi$. All plateau ranks have maximum phase at most 0.161 rad on the $7\times7$ mesh. The $11\times11$ refinement covers only $N=9$, seed 631. It preserves both plateau labels for each disorder case, reduces the largest plateau phase from 0.158 to 0.0632 rad, and moves each sampled gap edge by at most $0.00483t$. The gap intervals at $N=15$ and $N=21$ use the $7\times7$ meshes and satisfy the same phase cutoff.

| $N$ | Chern gap intervals in $E_F/t$, $C=+1;-1$ | Kubo $\sigma_{xx};\sigma_{xy}$ at $-1.35t$, $\eta/t=0.035$ | Bar $G_2$ | Bar $R_{xx};R_{xy}$ |
|---:|---|---|---:|---|
| 9 | [−1.807,−0.890]; [0.899,1.850] | 0.0032; −0.9998 | 0.8882 ± 0.0349 | 0.0143 ± 0.0014; 1.0036 ± 0.0011 |
| 15 | [−1.858,−0.840]; [0.842,1.856] | 0.0032; −0.9999 | 0.9992 ± 0.0003 | 0.0003 ± 0.0001; 1.0001 |
| 21 | [−1.864,−0.835]; [0.859,1.875] | 0.0032; −0.9999 | 0.999990 ± 0.000003 | $1.67\times10^{-6}$; 1.0000001 |

All six Kubo midpoint standard errors at $\eta/t=0.035$ round to 0.0000 at four decimal places. At $+1.35t$, Kubo gave $\sigma_{xy}=+0.9998,+0.9999,+0.9999$ by increasing size. The corresponding bar values were $R_{xy}=-1.0037\pm0.0014,-1.0000,-1.0000006$, with $G_2=0.9286\pm0.0235,0.9992\pm0.0003,0.999987\pm0.000007$. At $\eta/t=0.10$, Kubo midpoint $\sigma_{xx}$ rises to 0.0251–0.0256 and $\lvert\sigma_{xy}\rvert$ decreases to 0.9966–0.9968. The open strip's longitudinal midpoint resistance drops by nearly four orders of magnitude with size while the fixed-regulator bulk longitudinal value changes by less than the displayed precision.

The threshold intervals require the averaged longitudinal response $\leq0.05$ in its own units and the Hall value within 0.05 of its quantised target. Their outer endpoints are limited by the scan. Inner energy edges at $N=9,15,21$ are $\pm(0.975,0.900,0.900)t$ for Kubo at $\eta/t=0.035$, $\pm1.050t$ for all sizes at 0.10, and $\pm0.825t$ for the Hall bar. With onsite disorder alone at $N=9$, the Kubo inner edges are $-0.900,+0.975$ at the smaller regulator, and the open edges retain $\pm0.825$. The corresponding Chern inner edges are $-0.878,+0.896$.

| $N$ | Kubo $\sigma_{xx}$ maximum, $\eta/t=0.035$, $E_F/t$ | Kubo maximum, $\eta/t=0.10$, $E_F/t$ | Bar $R_{xx}$ maximum, $E_F/t$ | Bar sheet-inferred $\sigma_{xx}$ maximum, $E_F/t$ |
|---:|---|---|---|---|
| 9 | 5.604 ± 0.770 at +0.150 | 3.178 ± 0.171 at +0.150 | 0.459 ± 0.023 at +0.600 | 4.578 ± 0.583 at +0.075 |
| 15 | 4.507 ± 0.293 at −0.150 | 3.168 ± 0.098 at 0 | 0.273 ± 0.054 at −0.600 | 5.405 ± 0.527 at −0.225 |
| 21 | 4.251 ± 0.147 at +0.225 | 3.096 ± 0.063 at 0 | 0.450 ± 0.173 at −0.675 | 7.330 ± 1.455 at +0.225 |

Peak energies are grid maxima within $\lvert E_F/t\rvert\leq0.8$. The Kubo transition height is regulator-dependent, for example $4.25\to3.10$ at $N=21$ over the two widths. The antisymmetric Kubo Hall response at $\eta/t=0.035$ crosses zero at $E_F/t=0.0268,0.0522,0.0248$. The bar Hall zeros are −0.0113 and +0.0677 for widths 9 and 15, with three crossings (−0.1729, −0.1215, +0.1262) at width 21. The differences are visible in the raw rows of `three_way_bar.csv` and `three_way_kubo.csv`. Bar scattering unitarity had a maximum absolute row-sum defect of $9.21\times10^{-5}$ over this scan.

A resolution spot-check at $N=15$, seed 631, changed from $4\times4$ to $8\times8$ twists at $\eta/t=0.035$. The plateau midpoints were unchanged to the eight displayed digits, and the maximum changes at $E_F/t=-0.15,0,+0.225$ were 0.0334 in $\sigma_{xx}$ and 0.0123 in $\sigma_{xy}^{\rm A}$. Reducing the strip's numerical imaginary energy tenfold at the worst unitarity point ($N=21$, seed 109, $E_F/t=0.75$) reduced its defect to $9.20\times10^{-6}$. It moved $G_2$ by $1.35\times10^{-5}e^2/h$ and the left-pair $R_{xy}$ by $2.23\times10^{-6}h/e^2$.

For transition ranks with zero-twist energies within $0.18t$ of zero, the sampled FHS values vary from −2 to +2 with seed and rank. Their sampled indirect gaps are mostly negative, and the largest sampled phase is 3.13 rad. At $N=15$, seed 224, rank 112 has a positive indirect gap of $7.8\times10^{-4}t$ but fails the plaquette-phase cutoff at 3.08 rad. At $N=9$, seed 631, scalar-only disorder, rank 29 near $-0.525t$ gives $C=0$ on $7\times7$ and $C=-1$ on $11\times11$, with indirect gaps $-0.219t$ and $-0.227t$. Consequently Chern resolves the spectral plateaus here and provides no transition peak or common Fermi-level index at that rank.

The unaveraged observables and model parameters are in `runs/xv-kubo-b/three_way_*.csv`.

### Weak-field Born–Drude

Scalar box disorder $W=1.8t$, $E_F=-2.8t$, four seeds, $2\times2$ twists and no magnetic disorder. The lattice Born calculation gives $D(E_F)=0.09436/(a^2t)$, $\tau_B=6.247\hbar/t$ and $\omega_c\tau_B=0.3448$ at $\alpha=1/192$. It uses the lattice velocity integral and a single cyclotron frequency for this approximately circular Fermi contour. The table quotes $(\sigma_{xx}+\sigma_{yy})/2$ in $e^2/h$.

| Torus | $\alpha=0$, $\eta/t=0.025;0.055;0.10$ | $\alpha=1/192$, $\eta/t=0.025;0.055;0.10$ |
|---|---|---|
| Born–Drude | 6.886 | 6.155 |
| $16\times12$ | 6.827 ± 0.976; 4.846 ± 0.330; 3.440 ± 0.114 | 4.732 ± 0.725; 3.975 ± 0.322; 3.134 ± 0.113 |
| $24\times24$ | 4.678 ± 0.303; 3.849 ± 0.115; 3.083 ± 0.055 | 5.339 ± 0.235; 4.102 ± 0.106; 3.123 ± 0.049 |
| $32\times24$ | 4.929 ± 0.415; 4.097 ± 0.214; 3.148 ± 0.103 | 5.159 ± 0.169; 4.069 ± 0.132; 3.114 ± 0.078 |

The largest torus is 28.4% below zero-field Born–Drude and 16.2% below the weak-field value at the smallest regulator. It has a weak-field increase of 4.68% in the point estimates, versus the 10.6% Born decrease. At the smallest tested width the artificial clean-band decay rate $2\eta/\hbar=0.050t/\hbar$ is 31% of $1/\tau_B$. A relaxation-time heuristic with the two decay rates added gives 5.247 and 4.908 at the smallest regulator, and 3.061 and 2.991 at the largest. This illustrates the trend with $\eta$. Finite-system spacing and coherent scattering also affect the result. The results in `runs/xv-kubo-b/born_drude.csv` do not establish numerical recovery of the Born limit.

### Route B comparison

The independent ED, Hall-bar and FHS source and outputs were hashed before opening `nodes/tr-kubo.md` and `runs/tr-kubo/`. The overlap is the zero-temperature spinless square lattice with $t=a=1$, flux $1/16$, onsite box width $1.2t$ and zero random flux. The comparison uses the reported Fermi energies in `sxxpeak_short_L64.csv` (longitudinal, 16 samples) and `iqhe_short_L256_M1024.csv` (both components, two maps with four trace vectors each). The shared resolution parameter is the Jackson order. Both codes use zero twists and the same Gershgorin bounds with 0.98 as the maximum scaled modulus and Bastin integration cutoff. The sparse polynomial comparator in `src/xv-kubo-b/match_route_b.py` independently evaluates the Greenwood trace and García's Bastin integrand by Chebyshev recurrence, using angular FFTs for the latter. The $64\times64$ comparison uses separate disorder draws. Reproduce with `bin/light -- .venv/bin/python -B src/xv-kubo-b/match_route_b.py peak` or the same command with `iqhe` for the larger system.

For a $3\times4$ disordered torus with the exact trace taken over site vectors, the comparator's Greenwood sums agree with direct Jackson broadening of the ED spectrum to $10^{-16}e^2/h$ at the two checked gap energies. The angular FFT gives these same Greenwood values within $3\times10^{-11}e^2/h$ on the production grid and $10^{-14}e^2/h$ on a doubled grid at $M=1024$. At those energies and identical zero twists, the two KPM Hall values on the doubled grid are −0.31445 and +2.49034. The original Lorentzian ED at $\eta/t=10^{-4}$ gives −0.31441 and +2.48913. Individual zero-twist Hall estimates on this small system need not be quantised.

| $64\times64$ Jackson order | Independent $\sigma_{xx}$ peak, $E_F/t$ | Route B peak, $E_F/t$ | RMS difference on the grid | Largest absolute difference |
|---:|---|---|---:|---|
| 512 | 0.394 ± 0.106 at −3.650 | 0.456 ± 0.054 at −3.675 | 0.051 | 0.141 at −3.625 |
| 1024 | 0.503 ± 0.160 at −3.6375 | 0.546 ± 0.141 at −3.675 | 0.128 | 0.342 at −3.575 |

At $M=1024$ and $E_F/t=-3.575$, the common-energy comparison is $0.456\pm0.133$ versus $0.114\pm0.088$, a difference of 2.15 combined standard errors. At $M=512$, the largest absolute difference is 1.16 combined standard errors. The largest standardised difference at that order is 2.03 at $E_F/t=-3.7375$ (0.104 ± 0.034 versus 0.196 ± 0.030). The maxima shift by $0.025t$ and $0.0375t$ on a $0.0125t$ grid despite the peak heights overlapping within the quoted errors. This is a finite-order, finite-size comparison. The Route B Chern label in its documentation has the opposite sign to the dictionary's $C$ used here. Both express the same signed $\sigma_{xy}$.

At $256\times256$ and $M=1024$, the comparator reconstructs the two exact onsite maps in Julia with `MersenneTwister(1001)` and `MersenneTwister(1002)`, using the box draw specified in Route B's `iqhe.jl` and `lattice.jl`. It evaluates four independent PCG64 random-phase vectors on each map. The longitudinal estimate averages $x$ and $y$, while Route B uses $v_x$ alone. The direction average preserves the ensemble mean by square-lattice symmetry and changes the trace variance.

At each energy, we pool the sample variances of the four vectors within each map, $s_{\rm tr}^2=(s_1^2+s_2^2)/2$. The trace standard error of an eight-vector mean on the two fixed maps is $s_{\rm tr}/\sqrt{8}$. Route B publishes only its mean, so we estimate its trace error from our $xx$-only Greenwood and full $xy$ Bastin traces on these maps. The error on the difference combines the two trace errors in quadrature. The separation of the two map means is also reported as a diagnostic and includes residual trace noise. Both methods use the same maps, so disorder sampling contributes no independent term to the error of this fixed-map difference.

#### Plateaus on identical disorder

A common qualifying interval requires $\lvert\sigma_{xx}\rvert\le0.05$ and $\sigma_{xy}$ within 0.05 of the plateau value in both means for at least three consecutive grid points. The sampled energies were fixed from the original comparison. All errors are one trace standard error in $e^2/h$.

| Plateau | Common interval in $E_F/t$, using the means | $E_F/t$ sampled | Independent $\sigma_{xy}$ | Route B $\sigma_{xy}$ | Difference |
|---:|---|---:|---:|---:|---:|
| −1 | [−3.537, −3.120] | −3.325 | −1.0042 ± 0.0027 | −0.9998 ± 0.0032 | −0.0044 ± 0.0042 |
| −2 | [−2.775, −2.484] | −2.626 | −2.0039 ± 0.0064 | −1.9865 ± 0.0084 | −0.0174 ± 0.0106 |
| −3 | [−2.139, −1.919] | −2.029 | −3.0296 ± 0.0122 | −3.0190 ± 0.0196 | −0.0107 ± 0.0231 |
| −4 | — | −1.487 | −4.0640 ± 0.0156 | −4.0377 ± 0.0176 | −0.0262 ± 0.0235 |
| −5 | — | −1.023 | −5.0694 ± 0.0287 | −5.0308 ± 0.0295 | −0.0385 ± 0.0412 |

The Hall differences at all five sampled energies are within 1.7 combined trace standard errors. The plateau standard errors are themselves uncertain by roughly 30% because the trace variance estimates pool just three degrees of freedom per map, six in total. At the fourth and fifth energies, the two longitudinal values are $(8.84\pm0.13)\times10^{-7}$ versus $(9.02\pm0.25)\times10^{-7}$ and $(2.20\pm0.34)\times10^{-5}$ versus $(1.82\pm0.50)\times10^{-5}$. The means for plateaus 4 and 5 still cross the 0.05 Hall tolerance in this trace draw. Allowing the independent one-standard-error interval to overlap the tolerance band, and retaining Route B's mean criteria, gives common intervals [−1.557, −1.432] and [−1.063, −0.976]. Switching to the matched disorder while holding the original PCG64 vectors fixed changed the five sampled Hall values by at most 0.0045. The reviewer's independent vectors on the same maps gave −4.022 and −5.024, within the 0.05 band and about $0.04e^2/h$ from the values in the table. The hard-threshold classification is sensitive to trace noise, and the measured differences give no evidence of a code disagreement.

Pooling the eight vectors used in the table with the reviewer's four vectors on the same maps gives $\sigma_{xy}=-4.050$ and $-5.054$ at the sampled energies for plateaus 4 and 5. The pooled plateau-5 mean lies 0.054 below −5.

#### Transition energies on identical disorder

The transition energies in the table are the Route B longitudinal grid maxima in the five transition windows. Each row compares both codes at the same energy, with pointwise trace standard errors.

| Transition | $E_F/t$ | Independent $\sigma_{xx}$ | Route B $\sigma_{xx}$ | Independent $\sigma_{xy}$ | Route B $\sigma_{xy}$ |
|---:|---:|---:|---:|---:|---:|
| 1 | −3.686 | 0.330 ± 0.055 | 0.485 ± 0.059 | −0.167 ± 0.104 | −0.107 ± 0.083 |
| 2 | −2.940 | 1.049 ± 0.156 | 1.376 ± 0.216 | −1.033 ± 0.146 | −1.361 ± 0.184 |
| 3 | −2.319 | 1.907 ± 0.175 | 1.953 ± 0.243 | −1.843 ± 0.192 | −1.952 ± 0.209 |
| 4 | −1.754 | 2.312 ± 0.136 | 2.665 ± 0.156 | −2.523 ± 0.130 | −2.286 ± 0.268 |
| 5 | −1.204 | 2.848 ± 0.196 | 3.532 ± 0.295 | −3.402 ± 0.114 | −3.544 ± 0.086 |

At $E_F/t=-1.204$, four single-vector longitudinal values on map 1001 span 2.06–3.56. Over energies with Route B $\sigma_{xx}>0.05$, the RMS within-map single-vector spread is 0.327 longitudinal and 0.429 Hall for the independent estimators, and 0.489 and 0.573 for the directional proxies. The independent map means are separated by RMS 0.252 and 0.297 in that region, including their remaining trace noise. With two maps, this separation gives only a rough indication of disorder variation for comparisons using separate draws.

| Energy region | RMS difference $\sigma_{xx};\sigma_{xy}$ | RMS trace SE of difference $\sigma_{xx};\sigma_{xy}$ |
|---|---:|---:|
| Route B plateau intervals 1–5 | 0.008; 0.019 | 0.007; 0.022 |
| Transitions ($\sigma_{xx}>0.05$ in Route B) | 0.198; 0.216 | 0.208; 0.253 |

The transition RMS differences are comparable to the trace errors. Near the low band edge, the longitudinal differences divided by their estimated standard errors give $z\approx-7.9$ at $E_F/t=-3.937$ and $-3.796$, where both estimates have magnitude below $0.06e^2/h$, and $z\approx+4.0$ at $E_F/t=-3.607$. The first point falls below the transition cutoff used in the table. These outliers are consistent with heavy-tailed trace noise near the band edge and imprecise standard errors from six pooled degrees of freedom. Adjacent energies share the same vectors, so these RMS summaries describe the scale of the differences across the sweep.

#### Zero-field Route B comparison

The zero-field overlap uses the Route B `born_scalar_L128.csv` settings, $128\times128$, $E_F/t=-2-2\cos(0.8)$, $M=2048$, two disorder draws and two vectors per draw. Both codes exceed lattice Born at $W/t=1$, by 41% for the independent code and 18% for Route B. At $W/t=1.5$ and 2 the independent excesses are 27% and 44%, while Route B is 10% below and 3.7% above, respectively. With two maps per route, the quoted sample SEMs are too imprecise to establish convergence to lattice Born. The lattice reference is about 16% below Route B's parabolic reference. That reference uses $k_F^2a^2=0.64$, while the lattice band-edge offset is $(E_F+4t)/t=2-2\cos(0.8)=0.607$.

| $W/t$ | Independent $\sigma_{xx}$ | Route B $\sigma_{xx}$ | Lattice Born | Parabolic Born |
|---:|---:|---:|---:|---:|
| 1.0 | 18.18 ± 2.47 | 15.25 ± 0.60 | 12.90 | 15.36 |
| 1.5 | 7.28 ± 1.41 | 5.15 ± 0.78 | 5.73 | 6.83 |
| 2.0 | 4.65 ± 0.44 | 3.34 ± 0.76 | 3.23 | 3.84 |

All matched energy rows and differences are in `runs/xv-kubo-b/tr_kubo_{peak,iqhe,born}_matched.csv` with adjacent provenance. The $256\times256$ per-vector data are in `runs/xv-kubo-b/tr_kubo_iqhe_traces.csv`. The provenance identifies the in-node comparator and records the seeds and hashes of the regenerated maps. Reproduce the zero-field comparison by passing `born` to the same comparator.

## Changes after round 1

- Rebuilt the $256\times256$ comparison on Route B's maps and replaced the two-map SEM with separate stochastic-trace errors for the plateaus and the transition energies. Both implementations use the same spectral rescaling.
- Regenerated the Route B comparison provenance from the in-node source and documented the longitudinal estimator and the deviations from lattice Born.
- Replaced the FHS integrality statement with twist-mesh refinement and a plaquette-phase cutoff for the quoted gaps. Labelled the additive-rate approximation as a heuristic.

## Unresolved / failed

- The first two Hofstadter gaps cross-validate. A thermodynamic mobility gap, a regulator-independent transition height, and a clean separation between finite-size corrections and contact effects at the transition remain unresolved.
- The weak-field ED sequences do not reproduce the Born response at the accessible sizes and regulators. Shared-parameter Route B data with random flux were unavailable in the published CSVs inspected for this comparison.

## Proposed dictionary entries

For lattice transport, $\alpha=Ba^2/\Phi_0$ is the signed dimensionless flux per plaquette, $t=\hbar^2/(2ma^2)$ is nearest-neighbour hopping, and $\eta$ is the Lorentzian half width at half maximum in the periodic regulator. The quenched flux map is a plaquette integral in units of $\Phi_0$.

## References fetched

No new files. Consulted the local TKNN copy (`refs/thouless-1982-tknn/paper.pdf`), Fukui et al. (`refs/fukui-2005-chern-discretized/paper.pdf`), and García et al. (`refs/garcia-2015-kubo-bastin-kpm-1410.8140/paper.pdf`) at the equations above.
