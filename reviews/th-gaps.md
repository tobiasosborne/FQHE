# Review of th-gaps — round 1
Reviewer: GPT-6.2 Sol
Verdict: ACCEPT

## Major issues

None.

## Minor issues and nits

- At lines 134–146 and in the proposed dictionary item, rename the defect imbalance from $h$ to a symbol such as $n_{\rm def}$. The dictionary already reserves $h$ for Planck's constant. Clarify in the proposed item that the isolated-defect subtraction includes the compensating shell's self-energy as well as the core–shell cross term.
- At lines 462–475, make the isotropic bulk tensor assumption explicit in G6 or in the inversion step. With anisotropic principal-axis conductivities and an antisymmetric Hall part, $\rho_{xx}=\sigma_{yy}/(\sigma_{xx}\sigma_{yy}+\sigma_{xy}^2)$. The stated prefactor and error term use the isotropic formula from the dictionary. State in G5 that neutrality balances the densities of the two mobile species in the intrinsic regime used in the proof.
- At lines 425–435, quantify the momenta in the large-$k$ bound in the displayed claim itself. A full $\limsup$ requires trials for all sufficiently large momenta in its domain. For a construction on a sequence $k_j$, write the $\limsup_j$ along that sequence, as the proof already indicates.
- At lines 481–493, use the explicit provenance label **modelled** for the inward edge shifts. The text already treats $\Gamma=\gamma_{\rm p}+\gamma_{\rm h}$ as a model parameter and the arithmetic as conditional on those shifts.

## Checked

- Read the DAG scope, dictionary, dependent `th-model` node and author PDF. Independently counted Jain CF orbitals using $2Q^*=F-2(N-1)$ and shell capacities $2|Q^*|+2j+1$ for $j=0,\dots,p-1$. Their sum is $p(2|Q^*|+p)$. On branch $s=\operatorname{sgn}Q^*$, the vacancy count is $p(2|Q^*|+p)-N=s[p(F+2+sp)-(2p+s)N]$. Thus $\mathcal S=2+sp$ and the CF vacancy count is $s$ times the electric hole count. A $+1$ change in physical flux at fixed $N$ increases the electric hole count by $p$. MDS Eqs. (3)–(5) independently give the direct-Jain flux increment and the $3/7$ size congruences. [Node](/home/tobias/Projects/FQHE/nodes/th-gaps.tex:134) · [MDS, Sec. II](/home/tobias/Projects/FQHE/refs/morf-2002-excitation-gaps-cond-mat-0202407/paper.pdf)

  | Filling | Shift | Parent, qh, qp $(N,F)$ | Common $2Q^*$ | Closed-shell capacity |
  |---|---:|---|---:|---:|
  | $2/5$ | $4$ | $(10,21), (9,19), (11,23)$ | $+3$ | $10$ |
  | $3/7$ | $5$ | $(12,23), (11,21), (13,25)$ | $+1$ | $12$ |
  | $2/3$ | $0$ | $(10,15), (11,17), (9,13)$ | $-3$ | $10$ |
  | $3/5$ | $-1$ | $(12,21), (13,23), (11,19)$ | $-1$ | $12$ |

  For Laughlin $1/3$, $F_0=3(N-1)$ and $F_0+1,F_0-1$ at fixed $N$ give one hole and one particle. As a cross-check on both reverse cases, particle–hole conjugation in the polarized LLL sends $N$ to $F+1-N$ and interchanges defect signs. The $2/3$ triplet gives the $1/3$ parent and its two defects, and the $3/5$ triplet gives the $2/5$ cases above.

- Derived $c(N,F)=\ell_\infty/\ell_F=\sqrt{\nu F/N}$ from the fixed-density area $4\pi R_N^2=N/n_\infty$. At fixed $N$, $c(N,F)/c(N,F_0)=\sqrt{F/F_0}$ converts a charged sector from its own magnetic-length unit to the parent's at the same radius. The $+Ne$ shell shifts the total electronic energy by $-Ke^2N^2/(2R)$. For one core of charge $q$, the compensating shell gives $-Kq^2/R+Kq^2/(2R)=-Kq^2/(2R)$, consistent with MDS Eqs. (6)–(9). For the neutral antipodal pair the correction removes the mutual energy $-K(e^*)^2/(2R)$ once. Zhao Eqs. (1)–(2) use this term and the density factor. Jain–Kamilla Sec. IV.D removes the same attraction and omits the density rescaling. [MDS](/home/tobias/Projects/FQHE/refs/morf-2002-excitation-gaps-cond-mat-0202407/paper.pdf) · [Zhao et al.](/home/tobias/Projects/FQHE/refs/zhao-2022-excitation-gaps-2205.15962/paper.pdf) · [Jain–Kamilla](/home/tobias/Projects/FQHE/refs/jain-1997-lll-cond-mat-9704031/paper.pdf)

- Read Fano–Ortolani–Colombo (FOC) Secs. II and IV and inspected Table IV on p. 2675. The neutral column is $\Delta_{\rm exc}$ and the charge column is $\widetilde\Delta=\widetilde\epsilon_++\widetilde\epsilon_-$. The comparison unit for both is the **parent** Coulomb energy, $e^2/(4\pi\varepsilon\varepsilon_0\ell_{F_0})$ in the dictionary's SI convention. Sec. IV holds $R$ fixed across the three sectors and changes the background charge by $\pm e/3$, which adds $Ke^2/(18R)$ to each charged-sector energy. Independently integrated the highest-weight pair wave functions against the chord Coulomb kernel using beta integrals, built the pair projectors from $L^2$, and diagonalized the smallest-$|L_z|$ Slater blocks. Command `bin/light -- .venv/bin/python scratch/review-th-gaps/ed.py`. [FOC Table IV and Sec. IV](/home/tobias/Projects/FQHE/refs/fano-1986-configuration/paper.pdf) · [Independent ED](/home/tobias/Projects/FQHE/scratch/review-th-gaps/ed.py)

  | $N$ | Neutral $L$ | Neutral, parent unit | Charge, parent unit | Charge, target-density unit |
  |---:|---:|---:|---:|---:|
  | 3 | 2 | 0.11899158 | 0.16237681 | 0.13258011 |
  | 4 | 3 | 0.09353321 | 0.14251333 | 0.12342016 |
  | 5 | 3 | 0.09311677 | 0.13444795 | 0.12025390 |

  The first two rows round to the four quoted entries $0.11899,0.09353,0.162377,0.142513$. The extra $N=5$ neutral result is $6.77\times10^{-6}$ above the printed $0.09311$. The charge result rounds to the printed $0.134448$. Counting determinants at $L_z/\hbar=1,2$ also recovered $0,0,1,2$ distinct $L=1$ multiplets for $N=3,4,5,6$.

- Checked the torus $D$-fold centre-of-mass orbit from $K_y\mapsto K_y+N\bmod F$, and the quadratic Ewald subtraction including the regular self-image term for each core. On the cylinder, Zaletel–Mong–Pollmann Eq. (6) determines the fractional part of the domain-wall charge and Fig. 4 exhibits the two charges at $1/3$ for a dipolar interaction. The node states the order-of-limits issue for fully periodised unscreened Coulomb. [Haldane, pp. 2096–97](/home/tobias/Projects/FQHE/refs/haldane-1985-many-particle-translations/paper.pdf) · [Zaletel–Mong–Pollmann](/home/tobias/Projects/FQHE/refs/zaletel-2013-topological-characterization-1211.3733/paper.pdf)

- The bulk inequality uses Rayleigh–Ritz on a separated conjugate pair in a compatible spin and vacuum topological sector, orthogonalised against the entire ground space. G1–G2 supply the needed existence, additivity and vanishing orthogonalisation cost. Taking the bulk limit and then the separation limit yields $\Delta_n\le\Delta_c$. The large-$k$ Coulomb asymptote is the pair-channel result in GMP Eq. (8.10). MDS Table II gives charge gaps $0.1012,0.0500$, while Balram–Pu Table II gives variational roton gaps $0.066(1),0.040(1)$ at $1/3,2/5$, respectively. [GMP](/home/tobias/Projects/FQHE/refs/girvin-1986-magnetoroton/paper.pdf) · [MDS](/home/tobias/Projects/FQHE/refs/morf-2002-excitation-gaps-cond-mat-0202407/paper.pdf) · [Balram–Pu](/home/tobias/Projects/FQHE/refs/balram-2017-magnetoroton-minima-1609.01703/paper.pdf)

- Multiplying the two Boltzmann densities cancels the chemical potential. Equal mobile densities then take the square root, giving the factor of two in $R_{xx}\propto e^{-\Delta_{\rm mob}/(2k_BT)}$ under G5–G6. Differentiating the prefactor gives the stated $+2k_BT^2\,\mathrm d\ln A/\mathrm dT$ correction to the inferred gap. Zhao Eq. (7) and Fig. 5 support the clean-intercept caveat. The saddle transmission in d'Ambrumenil–Halperin–Morf Eq. (1) and Fig. 2 changes the Arrhenius slope, and Aleiner–Shklovskii Eqs. (1), (2) and (8) support the two conditional hopping laws. [Zhao et al.](/home/tobias/Projects/FQHE/refs/zhao-2022-excitation-gaps-2205.15962/paper.pdf) · [d'Ambrumenil–Halperin–Morf](/home/tobias/Projects/FQHE/refs/dambrumenil-2011-dissipative-conductance-1008.0969/paper.pdf) · [Aleiner–Shklovskii](/home/tobias/Projects/FQHE/refs/aleiner-1994-hopping/paper.pdf)
