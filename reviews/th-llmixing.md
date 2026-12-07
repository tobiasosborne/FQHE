# Review of th-llmixing — round 1
Reviewer: GPT-6.2 Sol  
Verdict: FIX NEEDED

## Major issues

1. **The zero-width pair disagreement with Peterson–Nayak remains unresolved.** In the numerical audit, PN Table I disagrees in all ten $n=1$ channels for the same planar Coulomb problem with two filled $n=0$ spin branches. My evaluation of SM Appendix C reproduces the node, including $D_1=-0.2154672741$ against PN's $-0.2143$. The residual varies with $m$, reaching $-0.004683$ at $m=9$, so a shift of the energy zero cannot account for it. In fact, all four $n=1$ analytic differences in SR Table I are exactly PN Table I differences from $m=1$ at the printed precision. They repeat this disagreement. SR's estimate of about $0.005$ applies to SR's own sphere extrapolations. PN footnote 78 and its note added acknowledge the disagreement without identifying its cause. There are also three same-model zero-width PN exceptions in the LLL. For one of them the exact two-electron result is $D_0=2G-\pi\log 2=-0.345654901949$, with Catalan's constant $G$, against $-0.3422$ in PN. An independent planar check of the $n=1$ connected pair, for example direct normal ordering of the filled-core kernel in (LM.1) with a controlled regulator, or a numerical reconciliation of PN's formulas and cutoffs would address the outstanding $n=1$ comparison. Report the matched and unresolved comparisons explicitly and retain this exact LLL check. The recomputation supports the node's coefficients in the sampled channels. The shared SM decomposition leaves the cause of the full $n=1$ discrepancy open. [Node audit](/home/tobias/Projects/FQHE/nodes/th-llmixing.tex:167) · [PN Table I and footnote 78](/home/tobias/Projects/FQHE/refs/peterson-2013-realistic-hamiltonians-1303.1541/journal.pdf) · [SR Table I](/home/tobias/Projects/FQHE/refs/simon-2013-llmixing-perturbative-1303.2809/journal.pdf)

2. **Two finite-width residuals have the wrong sign for omitted virtual subbands.** In PN Table I at $n=0,\ m=0,\ w/\ell_B=1,2$, the published values are $-0.1963,-0.1281$. My independent square-well calculation at $K=2048$ gives $-0.19636865,-0.12815156$ for the frozen subband. Both partial sums lie below the lower edges of the respective rounding intervals, $-0.19635,-0.12815$. With two active LLL electrons and no inert core, (LM.1) is a sum of negative squares over positive excitation costs. At fixed well envelope the old intermediate states and their amplitudes are unchanged when extra subbands are opened. Adding virtual subbands, or finishing the frozen ladder, can only lower this pair coefficient. The node correctly states that the two finite-width models differ and warns against attributing every residual to virtual subbands. Flag these two entries specifically as unresolved in the audit and investigate PN's cutoff/extrapolation or independently reproduce these channels with virtual subbands. Keep the remaining finite-width entries as model comparisons until their residuals are attributed quantitatively. [Node equations (LM.1) and (LM.3)](/home/tobias/Projects/FQHE/nodes/th-llmixing.tex) · [PN Sec. II C and Table I](/home/tobias/Projects/FQHE/refs/peterson-2013-realistic-hamiltonians-1303.1541/journal.pdf)

## Minor issues and nits

- The general Slater sum in (LM.1) applies with the matrix elements of the chosen geometry. The explicit two-dimensional Fourier integral and the two independent oscillator displacements immediately below it are planar. Specify that distinction in step ⟨1⟩2 and refer to `th-pseudopotentials` for geometry-specific matrix elements.
- Document the tested momentum range at the numerical entry points or reject unsupported momenta explicitly. `pair_coefficients(0,172;K=1)` returns `-Inf` for $m=172$, where the radial gamma factors overflow separately, and `three_body(0,69;K=8)` throws an integer `binomial` overflow. These occur outside the table ranges. The analytic tail estimates assume exact arithmetic. [Pair code](/home/tobias/Projects/FQHE/src/th-llmixing/th-llmixing.jl) · [Three-body code](/home/tobias/Projects/FQHE/src/th-llmixing/threebody.jl)
- The node's statements about the $O(\kappa^2)$ remainder and the uncontrolled GaAs regime are clear in LM3. Label the displayed order symbol as formal for the infinite-plane Hamiltonian, with the finite-regulator analytic interpretation stated in LM3.

## Checked

**Audit of the 103 entries outside half a printed last place.** I recounted all 379 CSV rows and cross-checked the sample below against the publisher tables. The counts include repeated entries and both off-diagonal positions in symmetric matrices. [Comparison fixture](/home/tobias/Projects/FQHE/test/th-llmixing/tables.csv)

| Source | Count | Classification |
| --- | ---: | --- |
| BN Table I, pairs | 10 | Historical results with the documented missing normal-ordering contraction. In the LLL I recovered all five printed entries by requiring both virtual orbitals above the active LL, as in BN Eq. (7), with a reproducing single-particle cap of 15. The cap is inferred. PN Sec. II B and Eq. (26) give the missing contributions for both LLs. |
| BN Table I, $S=1/2$ triples | 4 | Same observable. Their four later PN Table II replacements agree with the node and PN describes a refined extrapolation. The original BN discrepancy remains unquantified. |
| SR Tables I–II, own numerical columns | 13 | Sphere and LL-cutoff extrapolations to the planar target. The four $n=1$ pair differences are within SR's estimated $0.005$. No such quantitative tolerance is established for every other row, notably the $n=1,m=7,8$ triples. The independent planar comparisons in Table II are much closer. |
| SR Table I, LLL Appendix A | 4 | Same analytic expression. Using $K=100$ in Eq. (A29) reproduces all four numbers to seven decimals. The infinite ladder yields increments $3.06$–$3.11\times10^{-6}$. This identifies a reproducing truncation without establishing the authors' cutoff. |
| SR Table I, $n=1$ analytic Ref. 10 | 4 | Reprints PN's same-model pair differences. Included under major issue 1. |
| SR Table I, $n=1$ numerical Ref. 9 | 3 | Historical Rezayi–Haldane seminumerical results, described by SR as rough estimates. Residuals up to $0.01598$ lack a quantitative uncertainty in the reprint. |
| SR Table II, $n=1$ analytic $m=7$ triple difference | 1 | Consistent with differencing two four-decimal entries. $0.0005-(-0.0147)=0.0152$, while the unrounded difference is $0.01513503$. The propagated half-place allowance on the difference is $0.0001$. |
| SM Table IV, individual pair contributions | 3 | Reproduced the differences using C20 and the exact C11 expression. All three are compatible with truncating the last digit toward zero. The truncation convention is unconfirmed. Every total still rounds to SM's Table IV. |
| SM Table V, $n=1,S=1/2,m=5$ | 2 | Same-model matrix discrepancy, independently reproduced below. One likely printed sign error and one smaller unresolved diagonal discrepancy. |
| PN Tables I–II, zero width | 13 | Same-model disagreements. Ten $n=1$ pairs, two LLL pairs and the LLL $m=8$ triple. The LLL $m=6$ pair and $m=8$ triple miss by about one last place or less. The exact $m=0$ pair and the $n=1$ set require the treatment described in major issue 1. |
| PN Tables I–II, nonzero width | 46 | 42 pairs and four triples with different virtual spaces. Two LLL singlet pairs also fail the sign test in major issue 2. |
| **Total** | **103** | The audit contains 276 further rows within half a printed last place. Several exceptions remain unresolved. The checks below support the low-$m$ planar formulas in the sampled channels. |

Sample of individual exceptions checked against BN Table I, SR Tables I–II, SM Tables IV–V and PN Tables I–II. The corrections and differences are in $\kappa E_C$, with $w=0$ unless a dimensionless width is listed. [BN](/home/tobias/Projects/FQHE/refs/bishara-2009-llmixing-0906.2516/journal.pdf) · [SR](/home/tobias/Projects/FQHE/refs/simon-2013-llmixing-perturbative-1303.2809/journal.pdf) · [SM](/home/tobias/Projects/FQHE/refs/sodemann-2013-llmixing-1302.3896/journal.pdf) · [PN](/home/tobias/Projects/FQHE/refs/peterson-2013-realistic-hamiltonians-1303.1541/journal.pdf)

| Source and channel | Published | Node |
| --- | ---: | ---: |
| BN I pair $n=0,m=0$ | −0.1032 | −0.34565395 |
| BN I pair $n=0,m=1$ | −0.0053 | −0.03276327 |
| BN I pair $n=1,m=1$ | +0.0042 | −0.21546727 |
| BN I pair $n=1,m=3$ | +0.0023 | −0.10558066 |
| BN I doublet triple $n=0,m=1$ | −0.0346 | −0.03453645 |
| BN I doublet triple $n=1,m=2$ | −0.0315 | −0.03054174 |
| SR I LLL analytic $\delta V_3-\delta V_1$ | 0.0272267 | 0.02722980 |
| SR I LLL numerical $\delta V_9-\delta V_1$ | 0.0321 | 0.03204836 |
| SR I $n=1$ numerical $\delta V_7-\delta V_1$ | 0.198 | 0.20088134 |
| SR I $n=1$ Ref. 9 $\delta V_7-\delta V_1$ | 0.1849 | 0.20088134 |
| SR I $n=1$ Ref. 10 $\delta V_9-\delta V_1$ | 0.2120 | 0.20848443 |
| SR II LLL numerical $W_6-W_3$ | 0.0060 | 0.00742000 |
| SR II $n=1$ numerical $W_7-W_3$ | 0.0191 | 0.01513503 |
| SR II $n=1$ analytic $W_7-W_3$ | 0.0152 | 0.01513503 |
| SM IV exchange $m=5$ | 0.0091 | 0.00915835 |
| SM IV exchange $m=6$ | −0.0004 | −0.00045252 |
| SM IV two holes $m=7$ | −0.00007 | −0.00007963 |
| SM V $S=1/2,m=5$, first diagonal | −0.00005 | −0.00002212 |
| SM V $S=1/2,m=5$, second diagonal | +0.0229 | −0.02288825 |
| PN I LLL pair $m=0$ | −0.3422 | −0.34565395 |
| PN I LLL pair $m=6$ | −0.0016 | −0.00154854 |
| PN I $n=1$ pair $m=1$ | −0.2143 | −0.21546727 |
| PN I $n=1$ pair $m=9$ | −0.0023 | −0.00698284 |
| PN I LLL $m=0,w=1$ | −0.1963 | −0.19636786 |
| PN I LLL $m=0,w=2$ | −0.1281 | −0.12815136 |
| PN I $n=1,m=1,w=2$ | −0.1815 | −0.18228346 |
| PN I $n=1,m=9,w=4$ | −0.0209 | −0.01930563 |
| PN II LLL polarised triple $m=8$ | −0.0047 | −0.00477289 |
| PN II $n=1$ polarised triple $m=8,w=1$ | −0.0013 | −0.00120694 |

**Independent computation.** My Python script loads no project coefficients or fixtures. It integrates the radial moments and computes the core diagrams directly using the complex density displacements of SM (C21), including the guiding-centre phase of (C23). It obtains $A_1=-0.203787370865$, $B_1=+0.070591499057$, $C_1=-0.047535288622$ for $n=1$. For the three-body calculation it applies each pair vertex in a labelled oscillator basis, using generalized Gauss–Laguerre quadrature for the radial overlap. The signed $t=0$ term is included for $n=1$. All four headline values reproduce as follows. [Recomputation script](/home/tobias/Projects/FQHE/scratch/review-th-llmixing/recompute.py)

| Zero-width coefficient | $n=0$ | $n=1$ |
| --- | ---: | ---: |
| $D_1$, pair | −0.032763266337 | −0.215467274145 |
| $W^{3,3/2}$, triple | −0.018101202363 | −0.014684018069 |

For the exact LLL singlet check, $u_{00}(d)=\sqrt{\pi}(1/2)_d/(2d!)$. Integrate the generating function for $\sum_{d\ge0}[(1/2)_d/d!]^2x^d$ against $1/x$ after removing $d=0$. Using its angular integral, the result for $D_0$ is $4\int_0^{\pi/4}\log(\cos t)\,dt=2G-\pi\log 2$. The difference from the node's finite sum at $K=262144$ is $9.54\times10^{-7}$, within its Wallis bound. This establishes the zero-width discrepancy with PN in this channel independently of the numerical extrapolation.

**SM Table V sign.** I inspected journal page 245425-7 and page 9 of the local arXiv v3 PDF. Both print $+0.0229$ for the second diagonal of the $n=1,S=1/2,m=5$ block. ArXiv v1 and v2 have the same entry. With SM's basis ordering $(1,2,0),(2,0,1)$ and orthogonalisation of only the second basis vector in Eq. (A25), my matrix is $\begin{pmatrix}-0.0000221195 & -0.0056462125\\-0.0056462125 & -0.0228882535\end{pmatrix}$ in $\kappa E_C$. The printed trace is $+0.02285$ and the recomputed trace is $-0.02291037$, ruling out a basis rotation or phase. PN Table II's $m=5$ value of $-0.0054$ belongs to $S=3/2$ and agrees with that separate SM channel. PN's $S=1/2$ entries are for $m=1,2$, so it supplies no direct test of the disputed block. The published sign discrepancy is real and the evidence supports a likely table error. The first diagonal also differs at its printed precision. [SM journal](/home/tobias/Projects/FQHE/refs/sodemann-2013-llmixing-1302.3896/journal.pdf) · [arXiv v1](https://arxiv.org/pdf/1302.3896v1#page=9) · [arXiv v2](https://arxiv.org/pdf/1302.3896v2#page=9) · [arXiv v3](https://arxiv.org/pdf/1302.3896v3#page=9) · [PN Table II](/home/tobias/Projects/FQHE/refs/peterson-2013-realistic-hamiltonians-1303.1541/journal.pdf)

**Derivation and error control.** The positive excitation costs in (LM.1), Slater substitutions in (LM.2), and subtraction of the core and its one-body terms yield the normal-ordered expansion in units of $\kappa E_C$ for the correction. A shared virtual line can leave four or six external active operators. The two Pauli-forbidden $n=0$ outgoing endpoints in the $n=1$ pair ladder give the square in (LM.4). The hole–hole term carries both the $1/2$ squared overlap and the $1/2$ inverse excitation cost. In (LM.7) particle and hole terms use the same signed denominator after the fermionic reordering. The dictionary conventions for the radial argument, even/odd pair spin and $E_C$ agree with the unperturbed projection. [Dictionary](/home/tobias/Projects/FQHE/dictionary.tex) · [Planar pair projection](/home/tobias/Projects/FQHE/nodes/th-pseudopotentials.tex) · [SM Appendices A–C](/home/tobias/Projects/FQHE/refs/sodemann-2013-llmixing-1302.3896/journal.pdf)

I checked the algebraic ladder bound from the positive terms in (LM.8), the Wallis inequality and integral comparison. For a physical density the Laplace representation gives nonnegative off-diagonal Laguerre matrix elements and Coulomb domination. A square-integrable density gives the sharper logarithmic majorant. In the filled-core terms, the $1/2^t$ factor follows from the radial gamma integrals, and in the connected triples it follows from the shared-particle oscillator overlap with the centre of mass conserved. Refining $K=24\to36$ leaves the headline triples stable at the displayed precision. Independently changing the sea grid from 56 radial nodes, 64 angles and $T=34$ to 72 radial nodes, 96 angles and $T=42$ changes the two disputed exchange coefficients by less than $2\times10^{-11}$. The bounds control the omitted virtual levels. Grid refinement checks quadrature separately. LM2 and LM3 separately identify the gap and matrix-element hypothesis for freezing the transverse subbands and the absence of a truncation error or phase-ordering guarantee at physical $\kappa$. The clean-plane scope matches the DAG item. [Node and hypotheses](/home/tobias/Projects/FQHE/nodes/th-llmixing.tex) · [DAG](/home/tobias/Projects/FQHE/dag.md:21)

The compiled node and its audit agree with the source text. `bin/light -- julia --project=. test/th-llmixing/runtests.jl` passed all 1,394 assertions. The fixture checks the residuals and rounding labels, while the independent calculations above test the actual values. `bin/light -- python3 scratch/review-th-llmixing/recompute.py` produced the results reported here. [Compiled node](/home/tobias/Projects/FQHE/scratch/th-llmixing/main.pdf) · [Test suite](/home/tobias/Projects/FQHE/test/th-llmixing/runtests.jl)

# Round 2
Reviewer: GPT-6.2 Sol

Verdict: ACCEPT

## Major issues

None.

## Minor issues and nits

- In step 5.4, call the direct vertex check an integration of the displayed $F_{ij}$ for the physical Coulomb matrix element. PN Eq. (4) prints an index mismatch with Eq. (3). The subband overlaps must pair $s_4$ with $s_2$ and $s_3$ with $s_1$, just as the in-plane overlaps do. At $wp=2$ I get $F_{22}=0.13158548$ with the physical pairing and $0.61714003$ with the grouping printed in Eq. (4). The node's displayed formula and code both use the physical pairing. PN's implementation and the origin of the table residuals remain unresolved. [Node step 5.4](/home/tobias/Projects/FQHE/nodes/th-llmixing.tex:189) · [PN Eqs. (3)–(4)](/home/tobias/Projects/FQHE/refs/peterson-2013-realistic-hamiltonians-1303.1541/journal.pdf)
- In step 2.1, specify that `th-pseudopotentials` gives single-LL matrix elements and background conventions. Applying (LM.1) off the plane also requires the corresponding inter-LL matrix elements. The revision now distinguishes the general Slater sum from the explicit planar vertex. It also labels the infinite-plane remainder as formal and enforces the audited $m=0,\dots,9$ range at the pair and triple entry points. [Geometry reference](/home/tobias/Projects/FQHE/nodes/th-pseudopotentials.tex:5)

## Checked

- **Zero-width PN check.** I traced the antisymmetrized vertices and the active-line contractions against PN Eqs. (17)–(19), (26) and (29). The Python implementation sums over individual outgoing LLs, uses binomial moments to perform that sum within each shell, and computes the particle–hole contraction through a magnetic-translation Hankel transform and the two spin traces. The production calculation instead uses the relative-oscillator ladder and separately evaluates the SM Appendix C bubble, exchange and vertex terms. At $K=262144,T=44$, the maximum difference between the ten PN-script results and the production totals was $4.13\times10^{-13}$ using the script's twelve-decimal output. The largest virtual-level bound was $4.77\times10^{-7}$. All ten round to SM Table IV and all ten disagree with PN Table I. For example $m=1$ gives $-0.215467274144$ against $-0.2143$ and $m=9$ gives $-0.006982840115$ against $-0.0023$, in $\kappa E_C$. The different residuals exclude a common offset. Refining the PN particle–hole quadrature and cutoff changed the totals by at most $1.18\times10^{-14}$. PN gives no fitting form or cutoff sequence for these entries. The node records the discrepancy as unresolved. [PN check](/home/tobias/Projects/FQHE/test/th-llmixing/pn_vertices.py) · [Production coefficients](/home/tobias/Projects/FQHE/src/th-llmixing/th-llmixing.jl:209) · [PN journal](/home/tobias/Projects/FQHE/refs/peterson-2013-realistic-hamiltonians-1303.1541/journal.pdf) · [SM Table IV](/home/tobias/Projects/FQHE/refs/sodemann-2013-llmixing-1302.3896/journal.pdf)
- **Exact LLL check and audit labels.** I evaluated $4\int_0^{\pi/4}\log(\cos t)\,dt=2G-\pi\log 2$ directly and obtained $-0.345654901949164$, the value used by the new test of the finite-cutoff sum and its tail. PN Table I prints $-0.3422$. Recounting the 379 audit entries gave 276 inside and 103 outside half a printed last place. PN's zero-width rows contain 21 matches and 13 unresolved discrepancies. The four analytic LL1 pair differences in SR Table I reproduce the corresponding differences of PN's printed entries. The 136 nonzero-width PN rows identify exactly two unresolved $n=m=0$ entries and 134 model comparisons. The BN and SM table labels and the inherited discrepancies agree with the round-1 audit. [Exact check](/home/tobias/Projects/FQHE/nodes/th-llmixing.tex:145) · [Row audit](/home/tobias/Projects/FQHE/test/th-llmixing/tables.csv) · [SR Table I](/home/tobias/Projects/FQHE/refs/simon-2013-llmixing-perturbative-1303.2809/journal.pdf)
- **Independent finite-width check.** I integrated the real-space interaction $1/(2\sqrt{X+v})$ using its Laplace representation. I integrated the radial Laguerre overlap analytically and computed the transverse overlaps by direct quadrature of the sine envelopes. This uses the real-space kernel in place of the author's Fourier form factors and cosine integrals. The recomputation uses the square-well gaps in PN Sec. II A and ordered intermediate spin and subband labels. At $K=4096,s_{\max}=48$ it gives $-0.1974527037311$ and $-0.1324237578918$ in $\kappa E_C$ at $w/\ell_B=1,2$, with one-sided remaining-tail bounds of $2.90094\times10^{-6}$ and $2.15997\times10^{-6}$ rounded up. These bounds use the residual squared norm of $U\lvert\psi\rangle$ divided by the smallest omitted cost. Both frozen sums at $K=2048$ already lie below PN's lower rounding edges, at $-0.1963686487395$ and $-0.1281515605133$. The full sums at these cutoffs with $s_{\max}=32$ are $-0.1974513854552$ and $-0.1324229900108$. The negative-square spectral sum makes every newly admitted term nonpositive, confirming the two unresolved entries. [Independent recomputation](/home/tobias/Projects/FQHE/scratch/review-th-llmixing/subbands_realspace.py) · [Virtual-subband formula](/home/tobias/Projects/FQHE/nodes/th-llmixing.tex:170) · [PN Table I](/home/tobias/Projects/FQHE/refs/peterson-2013-realistic-hamiltonians-1303.1541/journal.pdf)
- **Tests.** `bin/light -- julia --project=. test/th-llmixing/runtests.jl` passed all 1,620 assertions. I ran the real-space recomputation under `bin/light` at both reported cutoff pairs and refined its quadrature. Benchmark values enter only the tests. The supported channels, planar scope and error qualifications match the DAG and dictionary. [Test suite](/home/tobias/Projects/FQHE/test/th-llmixing/runtests.jl) · [DAG](/home/tobias/Projects/FQHE/dag.md:21) · [Dictionary](/home/tobias/Projects/FQHE/dictionary.tex)
