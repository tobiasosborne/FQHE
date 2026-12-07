# Review of xv-cheap — round 1
Reviewer: Claude Opus 5.5
Verdict: ACCEPT

The production numbers are reproduced by independent code: my own Metropolis sampler for the energies and
my own implementation of GMP Eq. (4.15) for the SMA. Conventions match the dictionary, and the
"upper bound" caveat is stated correctly. Nothing below is a major issue. Fix item 1 before the node
is cited anywhere, because it is a wrong attribution that comes from an OCR artefact. Items 2–4 are wording.

## Major issues

None.

## Minor issues and nits

1. **Misattributed literature value (must fix).** `nodes/xv-cheap.md`, Cross-validation, "Literature
   energy": "Sinai's `−0.4100 ± 0.0001` as reported by GMP Sec. V". GMP has no "Sinai". The page image
   (`refs/girvin-1986-magnetoroton/paper.pdf`, p. 2487, left column, Sec. V) reads "close to the value
   of E_{1/3} = −0.4100 ± 0.0001) from the essentially exact MC method". "Sinai" is pdftotext's
   rendering of "E_{1/3} = (". Attribute the value to "the MC value quoted in GMP Sec. V". Its source,
   the Levesque–Weis–MacDonald 1984 plasma MC, can be named only after it has been read.
2. **Context for the Fano and thermodynamic-limit account.** The node's explanation is right: the
   0.0019 E_C offset at 1/3 comes from the small-N quadratic extrapolation of raw sphere energies,
   not from a physics disagreement. Fano et al. say so themselves, which makes the account stronger. Their
   reference-list note on p. 2680 (`refs/fano-1986-configuration/paper.pdf`, PDF p. 11) lists density-rescaled exact energies
   E(ρ_N/ρ)^{-1/2} for N = 5…10 that *increase* with N (−0.410998 … −0.410628). They state that the
   extrapolated value "turns out to be −0.410". Also cite Morf–Halperin, PRB 33, 2221 (1986), Table I
   (`refs/morf-1986-disk-excitations`). Their bulk g(r) integration, with C(R) = −1, gives
   E/N = −0.4096 (N = 42, 72) and −0.4097 (N = 144). Their polynomial fits give −0.4092, −0.4101 and
   −0.4099, a fit-order spread the size of this node's ±0.000148. Their final value is
   −0.410 ± 0.001. These sources fit the node's −0.409741 ± 0.000036 ± 0.000148. They put the 2.4σ
   residual against the GMP-quoted −0.4100 ± 0.0001 in context. The residual remains open, as the node says.
3. **For the orchestrator (not the node's text).** In `xv.md`, "consistent with the bound" for the SMA
   against Fano's neutral minima says more than the data support. First, Fano's ±0.002 and ±0.005 are 6–9 times the
   differences, so the comparison cannot test anything. Second, with the Laughlin g(r) the SMA is not a strict
   variational bound for the Coulomb Hamiltonian. The node itself says the second point correctly ("uncontrolled
   error"). Suggested wording: "SMA minimum (Laughlin g, not a strict bound) lies within Fano's error bars". The
   `dag.md` row calls the quantity the "SMA magnetoroton gap". "SMA magnetoroton minimum" would match
   the dictionary's gap definitions.
4. **Nit: 1/5 pair fit.** The 1/5 coefficients alternate wildly (c₂₁ = −0.94, c₂₃ = +1.06), and the
   pair-fit rms (0.0060) is 3.5 times that at 1/3. The ±0.000016 statistical error on Δ_SMA(1/5) therefore has little
   meaning. The model spread ±0.000203 is the real uncertainty. The node reports both, but it should
   say in the Results table that the second error dominates. Also, `xv.md` gives the 1/3 MC versus Fano-Laughlin rows at
   N = 6 as −2.24σ. My MC (below) agrees with Fano at N = 6, so that row is a statistical fluctuation and
   not a defect.

## Checked

- **Tests.** `bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider
  test/xv-cheap`: 7 passed (14.5 s). The tests check physics: the exact N = 3 beta-integral against an independent phase
  quadrature and against the MC; the exact filled-LL projection identity on the sphere; the GMP sum rules (5.2)–(5.4); the
  analytic norm against a numerical Hankel transform; and the small-k oscillator coefficient −5√π/256.
  `src/xv-cheap/` does not read `ground-truth/` or other nodes' runs. Only `test/xv-cheap/compare.py`
  does.
- **Detailed balance.** The proposal (an isotropic Gaussian in ℝ³, then normalised) has a density
  that depends only on the angle between the old and new points, so it is symmetric. The acceptance `ratio > U^{1/m}` is
  equivalent to `ratio^m > U`, with target ∏[(1−n_i·n_j)/2]^m = ∏|u_iv_j−u_jv_i|^{2m}. Correct.
- **Energy and background.** E/N = Σ_{i<j}1/r_ij/N − N/(2R) with chord distance, R = √Q, 2Q = m(N−1). The
  terms are e–b −N²/R and b–b +N²/(2R), the same convention as Fano's (net −N²/(2√S)) and as in the ground-truth
  rows. The density rescaling √[(N−1)/N] = (ρ_N/ρ)^{-1/2} is right. It reproduces Fano's footnote numbers
  (N = 5 Coulomb: −0.459510·√(4/5) = −0.410998).
- **Independent MC** (`scratch/review-xv-cheap/mc.py`). Written without reading `sphere.py`'s sampler
  logic: uniform spherical-cap proposals, log weights, background added explicitly, 4 seeds × 20 batches.
  | case | reviewer | node | reference |
  |---|---|---|---|
  | m=3, N=6 | −0.449980 ± 0.000049 | −0.450182 ± 0.000102 | Fano Laughlin −0.449954 |
  | m=5, N=6 | −0.357965 ± 0.000030 | −0.358021 ± 0.000058 | Fano Laughlin −0.357993 |
  | m=3, N=48 | −0.414203 ± 0.000030 | −0.414267 ± 0.000040 | — (1.3σ) |
  | m=3, N=128 | −0.411408 ± 0.000022 | −0.411396 ± 0.000022 | — (0.4σ) |
  The N = 3 exact value −0.503779606 matches Fano Table I (−0.503779).
- **Equilibration and errors.** At m = 3, N = 128 the four per-chain means are −0.41147, −0.41136, −0.41130
  and −0.41146, each ±0.000045. They are consistent, and the first blocks show no drift. The block-length
  plateau (ratio ≤ 1.10) and the variance inflation factors of 1.5–3.1 recorded in the CSV headers are plausible.
- **Extrapolation.** `energy_fits.csv` confirms the reference value (−0.409741, quadratic, raw, N = 16–128,
  χ² 6.86/6) and the spread over windows and orders of 1.48×10⁻⁴ (largest: 32–128 quadratic, −0.409593). The 1/5 values match too.
  The Fano-window refits (−0.411234 ± 0.000394 against −0.4116; −0.328596 ± 0.000424 against −0.3282) are
  both 0.93σ. Literature context is in item 2.
- **ED comparison.** The rows in `comparisons.csv` match cl-ed-sphere / cl-ed-sphere-b values to the printed digits. At 1/5 every
  row has MC above ED by +1.0 to +7.0×10⁻⁴ (1.7σ to 12σ). At 1/3 the MC noise (≈1×10⁻⁴) is comparable with the
  Laughlin–Coulomb separation (0–2.5×10⁻⁴ in Fano Table I). N = 6 sits 0.09σ below ED, and the node
  states this honestly. So MC ≥ ED is satisfied within errors; at 1/3 it is a weak test.
- **SMA formula.** I reduced GMP Eq. (4.15) from the complex form myself to
  f̄ = 2e^{−k²/2}∫d²q/(2π)² v(q)e^{−q²/2} sin²(q×k/2)[G(q+k) − G(q)], which is the node's expression.
  From the generating function Σ t^j (r²/4)^j/j! e^{−r²/4} = e^{−(1−t)r²/4}, I derived
  s̄ = (1−ν)e^{−k²/2} + 4ν e^{−k²}Σc_jL_j(k²), which is the node's G. A numerical Hankel transform of the node's fitted g(r)
  gives s̄(1.35) = 0.40221, the same as the node.
- **Independent SMA evaluation** (`scratch/review-xv-cheap/sma.py`, `sma2.py`). This evaluates (4.15) directly in GMP's complex
  form on a 300×200 polar Gauss grid, with the node's model-0 coefficients:
  Δ(1.35) = 0.076918 (node 0.076918 at k_min = 1.3512), Δ(0.1) = 0.1492 → node Δ(0) = 0.15066, and
  1/5 minimum near k = 1.05–1.10 at 0.01660 (node 0.016577 at 1.0676). With GMP's own Table I
  coefficients for 1/3, the same code gives a minimum of 0.07795 at k ≈ 1.35, consistent with GMP Fig. 3. So the node's
  Laughlin g gives an SMA minimum about 0.001 E_C lower than GMP's fit to the 1984 MC g. The two g(r) fits
  differ visibly (c₃ = 0.473 ± 0.003 against GMP 0.5105; the c₅ values have opposite signs).
- **Sphere-to-plane mapping.** The pair density uses g_N = 2⟨count⟩/(N²Δp). Uncorrelated points therefore give
  (N−1)/N, so ∫ρ_N(g_N−1) = −1 holds exactly. Each fixed-chord bin is extrapolated in 1/N, and at fixed r
  the chord, arc and planar distance agree as R → ∞. k is the planar wave vector of that limit. The ED
  comparison uses k = L/R, the convention stated in th-gaps ⟨2⟩1. The screening moment at N = 128,
  −1.9933 ± 0.0068 (exact −1.9896), was checked in `energies.csv`.
- **Bound statement.** The node says that the SMA bounds the lowest state *in the momentum sector* only for the
  exact ground state, that substituting Laughlin's g gives an uncontrolled error, and that the result is distinct from the neutral gap
  Δ_n. This is correct and agrees with the dictionary and th-gaps.
