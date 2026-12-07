# gt-benchmarks — benchmark numbers for `ground-truth/`

Status: **draft**, revised after round-1 review (FIX NEEDED, GPT-6.2 Sol; author-fixer: Sonnet 5.5). See
"Changes after round-1 review" below. Check, never feed: these files are read only by tests and validation.

## Statement

`ground-truth/*.csv` holds numbers from the literature, or exactly derived, that the project's code
must reproduce. Every row has: id, quantity, value, uncertainty (or `exact` / `none quoted`), units,
system, method, source (citation + table/equation/figure + the `refs/` folder), and notes on
convention. Numbers were read from the source and, for tables and figure labels, from rendered PDF
pages rather than from text extraction alone. Anything not confirmed against a primary source or a
rendered page, or whose convention is unresolved or internally inconsistent, carries `UNVERIFIED` in its notes (counts below;
a row is verified iff the string occurs nowhere in the row, and it is always also in `notes`). Where sources disagree both values
are recorded. Nothing here is an accepted result; these are *inputs* with provenance.

## What was built

Nine files plus a "Files" section appended to `ground-truth/README.md`. Generator scripts (not part of
the pipeline) are in `scratch/gt-benchmarks/` (`build.py` rebuilds all CSVs; one `gt_*.py` data module
per topic).

| File | Rows | `UNVERIFIED` rows | Main sources |
|---|---|---|---|
| `pseudopotentials.csv` | 96 | 0 | exact closed forms and 30-digit quadrature of the dictionary integral; Sodemann–MacDonald Tables II, IV as printed cross-check; Zhang–Das Sarma Eq. (6); sphere values from the validated 6j/3j formula |
| `ed-energies.csv` | 96 | 0 | Fano–Ortolani–Colombo 1986 (sphere, ν=1/3, 1/5); reproduced independently |
| `gaps-thermodynamic.csv` | 19 | 1 (`GT018`, Kumar convention) | Morf–d'Ambrumenil–Das Sarma 2002; Balram 2018, 2020 (finite-N, n=1 LL) |
| `cf-mc.csv` | 224 | 22 (10 inconsistent raw/corrected gap pairs = 20 rows; `CF184`, `CF189` derived from them) | Jain–Kamilla 1997 tables (CF Monte Carlo vs exact) |
| `dmrg.csv` | 38 | 18 (the 18 Table I energy rows, units flag) | Feiguin et al. Table I, Figs. 1–4 and text; Zaletel et al. 2015 |
| `thickness-llmixing.csv` | 269 | 0 | Peterson, Morf, Sodemann–MacDonald, Bishara–Nayak, Simon–Rezayi, Zhang–Das Sarma, Zhao 2022 |
| `critical-exponents.csv` | 38 | 1 (`CE034`, Wei 1988 via Li) | Slevin–Ohtsuki, Obuse et al., Li et al., Huckestein |
| `activation-gaps.csv` | 107 | 70 (CF-mass sample labels 47, `AG059`–`AG105`; Kumar and derived 8, `AG045`–`AG052`; Morf/Du secondary 11, `AG034`–`AG044`; one each `AG023`, `AG033`, `AG058`, `AG106`) | Villegas Rosales 2021/2022, Dean, Pan, Kumar, Chung, Morf compilation |
| `exact.csv` | 31 | 10 (`EX010` shift derivation; `EX012`–`EX028` counting-rule citation) | CODATA 2018, derivations in this node, Dykhne 1971 |

Total 918 rows (910 before the round-1 fix; 8 rows added), 122 of them `UNVERIFIED`. Activation gaps are targeted at Δ with
ρxx ∝ exp(−Δ/2k_BT). The Villegas, Dean, Pan (5/2 fit) and Chung rows state that convention in the source;
no conversion was needed there. Kumar's convention is unresolved (text and figure disagree) and flagged; Pan 2003 (4/11) and
the Morf/Du Table IV values are flagged as inferred/secondary.

## How it was checked

- **Fano–Ortolani–Colombo 1986 Tables I–IV** reproduced with an independent sphere ED written for
  this node (`scratch/gt-benchmarks/sphere_ed_check.py`, sympy Wigner symbols): ground-state energy
  per particle for N=3,4, the first excited state, and the quasihole/quasiparticle proper energies for
  N=3,4,5 match to 5–6 digits. This fixes the convention: energies in E_C with ℓ_B = R/√S; background
  shift −N²/(2R) in the ground-state total energy and −(N²−1/m²)/(2R) for the quasi-states, R held
  fixed. (Sphere conventions matter for `th-gaps` and `cl-ed-sphere`.)
- **Plane pseudopotentials**: closed form Γ(m+1/2)/(2·m!) agrees with 30-digit mpmath quadrature of
  the dictionary integral for m=0…15; n=1 closed forms (rational × √π) agree with quadrature; the first
  ten values of each agree with Sodemann–MacDonald Tables II and IV (4 d.p.).
- **Exact counts** (`exact.csv`): the dimension of the sector with total L_z=0 (L_z=+1/2 when N·2S is odd, i.e. only
  for N=5, 2S=13; there is no L_z=0 sector then) and the number of zero-energy
  states of the V₁-only Hamiltonian in that sector were computed by direct diagonalisation for 9 (N, 2S) pairs and
  agree in every case with the independent "at most one particle in three consecutive orbitals"
  counting (1 state at 2S=3(N−1), 3 at 2S=3(N−1)+2 for N=4,5). The counting rule is not from a local source.
- **Rendered pages**: Fano tables, Dean panels, Morf Table IV (sample B), Villegas CF-mass table,
  Feiguin Table I, Zhang–Das Sarma Eq. (6) were read on page images; text extraction had scrambled
  several of them (e.g. Morf sample B 3/7: Δ_m+Γ = 4.5 K, not 3.3).
- Rows were machine-checked for 9-column structure, unique ids and no empty cells outside notes.
- No pipeline code reads these files; nothing here was used to fit anything.

## The 15 benchmarks that matter most for the project

1. `PP001–PP016` LLL Coulomb pseudopotentials V_m (exact; V₀=√π/2, V₁=√π/4, …): first test of every
   pseudopotential code.
2. `PP017–PP032` n=1 LL pseudopotentials (exact; V₀=11√π/32, V₁=15√π/64, …).
3. `ED001, ED004, ED007, ED010, …` Fano ground-state energies per particle, ν=1/3, increasing N: sphere ED check (reproduced).
4. `ED025` onward Fano quasihole/quasiparticle proper energies ε̃∓(N): defines the gap convention.
5. `GT003` thermodynamic charge gap Δ₁/₃ = 0.1012 E_C (Morf; isolated-defect-corrected defect energies in the common unit ℓ₀, linear in 1/N) with `DM030` 0.1010 (Feiguin DMRG; the paper does not state which electrostatic corrections it applies, so the agreement is the only cross-check).
6. `GT007` and `GT009` Morf ν=2/5 gap 0.0500 and 3/7 gap 0.035 (note the earlier 20%-too-high literature values).
7. `DM028–DM029` thermodynamic ground-state energy per particle from the RESCALED first-order fit (Fig. 1b): Laughlin −0.40977,
   exact −0.41010 (the UNRESCALED second-order intercepts of Fig. 1a, −0.41050 and −0.41059, are separate rows; never mix them;
   iDMRG on the cylinder: −0.410164(4), `DM033`).
8. `DM001–DM027` Feiguin Table I: N=12–20 energies and Laughlin overlaps ≈ 0.993.
9. `CF001–CF224` Jain–Kamilla CF energies vs exact: tests the CF Monte Carlo (cl-cf-mc).
10. `EX007–EX008` filled-LL exchange energies −√(π/8) = −0.62666 and −(3/8)√(π/2) = −0.46999.
11. `EX` exact zero-mode counts (1 at 2S=3(N−1); 3 at the next flux for N=4,5) and Hilbert-space
    dimensions: tests of Hamiltonian construction without any physics input.
12. `TL001` (Peterson, d=0: −0.3422) vs `TL195` (Sodemann, zero width: −0.3457) two-body LL-mixing coefficient δV₀, recorded
    separately with the discrepancy in the notes (`TL002` is Peterson at d/ℓ_B=1, −0.1963).
13. `TL` ZDS/Fang–Howard/infinite-well pseudopotentials vs width, and Morf's E_G(w) interpolation
    (Table II): thickness tests.
14. `CE001` ν = 2.593 (95% CI [2.587, 2.598]) Slevin–Ohtsuki; `CE012` ν = 2.62 ± 0.06 Obuse;
    experiment κ = 0.42, ν ≈ 2.38: transport scaling targets.
15. `AG` Villegas Rosales gaps vs width and density (e.g. Δ₁/₃ = 8.7 ± 0.1 K main text; `AG004` 8.0 ± 0.3 K SM, the main
    text's ± 0.4 K stated in its notes) and the CF-mass analysis: the experimental targets of the whole
    project. Kumar's 2+1/2…2+6/13 gaps are NOT among the verified targets (convention unresolved).

## What is missing

- **Torus ED**: no verified torus energies or gaps (nothing read from a torus source); needed by
  `cl-ed-torus`.
- Original experimental papers (Boebinger, Willett, Du, Wei κ = 0.42) were not read; those numbers
  are only via secondary compilations and are flagged. Haldane–Rezayi 1985 numbers not transcribed.
- Critical conductivity values (σ_xx*) from numerics: Evers–Mirlin review fetched but not read.
- Kamilla–Jain magnetoroton tables, Balram 2018 gap tables beyond what is listed; Zaletel/Liu iDMRG
  tables other than the 1/3 energy and correlation lengths; Wooten sphere numbers.
- Zhao 2022 gives gaps only as figures (no numeric tables), so there are no numeric "exact" VMC/ED
  gaps from it in `gaps-thermodynamic.csv`; its SM figure numbers (S1–S20) would need digitising.
- Sphere pseudopotentials are computed (not printed anywhere) at 2S = 3, 6, 9, 12, 18, 30; no
  independent source table for them was read.

## Unresolved

- **Feiguin Table I units**: the table caption does not say if energies are per particle with or
  without the background term; a direct check against `ed-energies.csv` was not possible because Table I
  starts at N=12 and Fano's tables are at smaller N. The 18 energy rows are flagged.
- **Sodemann vs Peterson** two-body LL-mixing correction δV₀ (−0.3457 vs −0.3422) and the n=1
  totals differ; both recorded. Bishara–Nayak's original two-body numbers are superseded by their
  own normal-ordering correction (noted in the rows).
- **Villegas Rosales** 1/3 gap: main text 8.0 ± 0.4 vs SM 8.0 ± 0.3; the numeric row is the SM ± 0.3 value
  (`AG004`), the main-text ± 0.4 is in its notes. The `UNVERIFIED` flags on the CF-mass rows concern the
  sample-to-column correspondence and the plotted versus tabulated numbers (see each row).
- Obuse Table V quotes Slevin's ν=2.593 ± 0.006, the original gives a 95% CI [2.587, 2.598]; both
  recorded.
- Balram 2018 "transport gap 0.0016 e²/ℓ for N=12": resolved in round 1: it is the second-LL Coulomb endpoint λ=0 of Fig. 2
  (vector read 0.00165); the H₂ endpoint is ≈ 0.0084 (new row `GT019`). Both are finite-N six-defect flux estimators
  with no isolated-defect correction specified.
- **Kumar et al. 2010 activation-gap convention** (`AG045`–`AG052`, `GT018`): UNRESOLVED. Text says
  R_xx ∝ exp(−Δ/k_BT); the Fig. 3 fit-line slopes (vector read) and the use of Δ in Fig. 4, Eq. (1) and the
  Δ+Γ = 0.021 E_C comparison say the printed number is Δ_act in the dictionary convention. The paper does not reconcile them;
  the rows are flagged and are not verified targets.
- **Jain–Kamilla Table II**: 10 raw/corrected gap pairs (5/11 at N=25,30,35,40; 2/9 at N=4,8,12,20,26,30) disagree with the
  stated point-charge correction (the observed increment is about 2× the expected D⁻²/(2√Q), 6.8× at 5/11, N=25);
  unresolved whether the table or the correction formula was misprinted; both rows of each pair and the Table III gaps
  derived from them (`CF184`, `CF189`) are flagged. All other pairs match to rounding (`CF044`–`CF045` marginally outside it).
- Wei 1988 κ = 0.42, Chung Table S1 row↔sample, Pan 2008 journal reference, Willett/Du values via Morf, the 7/15 CF mass
  typo: all flagged in notes (Simon–Rezayi reference numbering was confirmed in round 1).
- The shift formula for the Jain n/(2pn+1) states in `exact.csv` is derived algebraically here and
  was not re-derived from the cited source text: flagged.

## Changes after round-1 review

Review: `reviews/gt-benchmarks.md` (GPT-6.2 Sol, FIX NEEDED, 7 major + minor issues). Fixed by the author without a new
generator run: `scratch/gt-benchmarks/r1/patch_r1.py` edits the CSVs in place from the round-0 files (kept in
`scratch/gt-benchmarks/r1/orig/`); `build.py` and `gt_*.py` still describe the round-0 text and must not be re-run over the CSVs.
Row counts 910 → 918 (8 added: `GT019`, `DM036`–`DM038`, `CE035`–`CE038`; none dropped); `UNVERIFIED` rows 97 distinct → 122 (all with the
marker in `notes`).

1. **Kumar convention** (`AG045`–`AG052`, `GT018`). Read the fit lines of Fig. 3 from the vector drawing of PDF p.3
   (`scratch/gt-benchmarks/r1/kumar_slopes.py`): slopes of ln R_xx vs 1/T are 0.279, 0.340, 0.193 K for 5/2, 7/3, 8/3 and 0.0048,
   0.0053 K for 2+3/8, 2+6/13, each half the printed label to ≤ 1.5 % (2+2/5: 0.0444 K vs half-label 0.040 K, 11 %). So the printed
   labels are 2 × slope = the dictionary Δ_act, contradicting the text's R_xx ∝ exp(−Δ/k_BT). Both pieces recorded; rows
   marked `UNVERIFIED` (convention unresolved); propagated to `AG051`, `AG052` and `GT018`. `AG049`'s ±3 % removed (2+3/8 is not a Fig. 4
   point); `AG050` keeps it. README convention claim rewritten. The 10.5 mK → 9.26×10⁻⁵ E_C conversion at B=5.04 T, ε_r=12.9 recorded.
2. **Verification filter.** Marker now in `notes` for every row that has it anywhere (`AG045`–`AG050` method, `AG106` system, `EX010` source
   moved in); README states the filter exactly. `AG033`: relabelled as an inferred range from the strength of the R_xx minimum (30–50 mK,
   mid-point is this node's choice), `UNVERIFIED`. `AG034`–`AG041`: all eight now flagged alike as secondary Δ_m+Γ values of Du et al.
   with Γ inferred by Morf (sample B Γ = 2.1 ± 0.17 K added to each system); `AG042`–`AG044` note that Δ_m is unshifted.
3. **CF gap pairs.** Recomputed corrected−raw against D⁻²/(2√Q) for all 48 pairs (2Q = (D/n)N − (n+2p), Jain–Kamilla notation;
   check script inside `patch_r1.py`, output `scratch/gt-benchmarks/r1/cf_pairs_check.json`). 38 pairs agree to rounding
   (2/5 N=14 marginally outside). 10 pairs are inconsistent (5/11 N=25,30,35,40; 2/9 N=4,8,12,20,26,30): increment ≈ 2× expected
   (5/11 N=25: 0.0057 vs 0.00084); both rows of each pair and `CF184`, `CF189` marked `UNVERIFIED`; printed digits kept. D, 2Q, background
   cancellation (same N, flux, finite-N ℓ in both states) and "raw gap = largest-L exciton difference, pair attraction still present" are
   in every gap row; the source's "(2p+1)⁻²" is noted as its n=1 form (charge is e/D). `CF175`–`CF193` now say energies are density-rescaled by
   √(2Qν/N) and averaged over linear/quadratic/cubic fits while gaps are not rescaled; `CF194`–`CF198` are noted as the neutral variational minimum.
4. **Sphere charge-gap conventions.** `GT001`–`GT010`: Morf's common thermodynamic unit ℓ₀ at fixed density, A_q = −q²√(ν/2N) removed from each isolated
   defect before a linear 1/N fit, separate defect size sequences and interpolated parent energies for p>1, shift S, n_def = ±1, sign labels (Morf: + = hole;
   Fano: − = hole), and the stated linear-vs-quadratic fit differences (0.0005, 0.0002) as uncertainties for `GT001`–`GT002`. `GT014`: raw fixed-N flux second
   difference for four same-sign defects at the parton shift S=−3 (n_def=0, ±4), no isolated-defect/antipodal correction specified in the source. `GT015`: neutral gap,
   n_def=0, background cancels. `GT016`: corrected to the second-LL Coulomb endpoint λ=0 (0.0016); new row `GT019` for H₂ (≈ 0.0084, figure read), both labelled finite-N six-defect
   flux estimators (S=−2, n_def=0, ±6). `DM030` (0.1010, shared intercept of the raw and rescaled fits of Fig. 2, which electrostatic corrections are applied is not stated);
   `DM031` (0.0299, figure label now verified on the rendered page; upper bound with pointlike defects, N=10,14,18,22, N=18 anomalous, plotted energies and normalisation not
   spelled out). Fano rows: sign convention, common parent unit ℓ=R/√S₀ for the gap rows, source folder and fit range for `ED055`–`ED056`, `ED091`–`ED092`.
5. **Feiguin ground-state extrapolation.** `DM028`/`DM029` are the rescaled first-order intercepts of Fig. 1b (−0.40977, −0.41010; `DM029` value now the printed
   −0.41010); new rows `DM036`/`DM037` hold the unrescaled second-order intercepts of Fig. 1a (−0.41050, −0.41059). `DM032` is the number the text reports (−0.364, Fig. 3b rescaled;
   fit order not stated); the unrescaled −0.365 is the new row `DM038`.
6. **Exact targets with a non-existent sector.** `EX021`/`EX022` (N=5, 2S=13) relabelled to the L_z=+1/2 sector (N·2S odd; no L_z=0 states). The values 102 and 1 were
   always the 2L_z=1 counts (`exact_counts.py` picks the sector by parity); the one-quasihole multiplet has L=5/2. No other (N, 2S) pair in `exact.csv` has odd N·2S.
7. **Li et al. saturation temperature.** `CE029` is now the largest specimen (W = 2500 µm, 10 mK, Fig. 3b rendered p.11); the 100–500 µm series (T_s ≈ 0.33, 0.14, 0.09, 0.06 K, figure
   read, ~20 %) added as `CE035`–`CE038`; `CE030` keeps T_s ∝ W⁻¹ ⇒ p=2.

Minor issues: `AG004` claim corrected (±0.3 is the only numeric row; main-text ±0.4 in its notes); `TL001`/`TL002` swap in this node's list fixed, spin-channel question replaced by
"even M singlet, odd M triplet" in `TL001`–`TL100`; `TL250`/`TL253`/`TL256` reference [9] confirmed (Simon–Rezayi Table I header and PDF p.6) and unflagged; `EX001`–`EX008` given
15 significant digits (the old `EX001` omitted the sixth decimal, `EX003` was truncated to zeros, 2.41798924208492×10¹⁴) with the rounding stated per row; `EX029`–`EX031` state isotropy and phase interchangeability.
Not done: the Fano and Morf finite-size rows were not re-run through new code; Du et al. 1993, Wei 1988 and Bonesteel were not fetched, so those values stay secondary/flagged.

## Proposed dictionary entries

- `E_C` (already used): fix once that a sphere energy "per particle" always includes the
  background term unless stated; all sphere rows here follow Fano (ℓ = R/√S, S = 2S/2).
- `Δ_charge` vs `Δ_neutral` (quasiparticle+quasihole at fixed R vs lowest exciton at the same flux):
  `ed-energies.csv`/`gaps-thermodynamic.csv` use the Fano/Morf definition.
- `V_m^{sphere}(2S)` pseudopotential on the sphere with ℓ = R/√S, including the O(1/S) approach to
  the plane (`pseudopotentials.csv`).

## References fetched (all under `refs/`)

Folders used (all in `refs/`, untracked): `fano-1986-configuration`, `zhang-1986-excitation-gap`,
`haldane-1983-hierarchy`, `zaletel-2015-infinite-cylinder-1410.3861`, `chung-2021-ultrahq-2010.02283`,
`feiguin-2007-density-matrix-0706.4469`, `morf-2002-excitation-gaps-cond-mat-0202407`,
`sodemann-2013-llmixing-1302.3896`, `peterson-2008-finite-thickness-0801.4819`,
`slevin-2009-qh-exponent-0905.1163`, `obuse-2012-finite-size-qh-transition-1205.2763`,
`li-2009-scaling-plateau-transition-0905.0885`, `villegas-rosales-2021-fqhe-gap-thickness-2104.02590`,
`villegas-rosales-2022-cf-mass-2207.07923`, `dean-2008-intrinsic-gap-5-2-0801.3312`,
`balram-2018-fqhe-2plus6-13-1807.02997`, `balram-2020-fqhe-2plus4-9-2003.07038`,
`zhao-2022-excitation-gaps-2205.15962`, `codata-2018-constants`, `dykhne-1971-two-phase`, and the
other sources cited in individual rows. Several were fetched by other agents working in the shared
checkout at the same time, and I cannot separate them reliably. The only addition I am certain of
is `feiguin-2007-density-matrix-0706.4469/paper.pdf`. Round-1 fix: no new folders under `refs/`; Kumar, Balram 2018, Feiguin, Li and
Simon–Rezayi were re-read from the local PDFs (vector drawings and rendered pages) and Morf, Jain–Kamilla from text.


## Advisor restatement after round 2 (2026-12-07)

Round 2 (GPT-6.2 Sol) rejected the node for two narrow issues; everything else was checked (all 48 CF pairs and 32
more source rows). **Advisor ruling:** restated and accepted without further review, with these edits applied by the
orchestrator:
- CF044–CF045 (Jain–Kamilla 1997 Table II, ν=2/5, N=14, 2Q=31) are now UNVERIFIED: the printed increment
  corrected − raw = 0.00490 E_C misses the source's own correction D⁻²/(2√Q) = 0.00508 E_C by 0.00018 E_C, beyond the
  ≤ 1e−4 rounding allowance. The printed digits are kept. This is an open discrepancy recorded in `xv.md`; cl-cf-mc
  is asked to settle it at ν=2/5, N=14 and the outcome will be recorded there.
- GT014, GT016, GT019: the magnetic length is written ℓ = √(ħ/(eB)) (Balram 2018 p. 3; dictionary); GT019 now states its
  shift S = −2, n_def = 0, ±6 and that it is the raw six-defect flux estimator with no isolated-defect, antipodal or
  background correction specified in the source.
- Replay note (review round 2): the checked-in CSVs are the current artifact; `build.py` is the round-0 generator
  (commit 1c69a8d, 910 rows) and must not be re-run; `r1/patch_r1.py` on that baseline gives the 918 round-1 rows
  (122 flagged); the ruling edits above were applied by hand (now 124 flagged). Stated next to the generator
  reference in `ground-truth/README.md`.
- Advisor addition: an UNVERIFIED row must never decide a test; `ground-truth/README.md` states the rule and lists the
  known readers; the two readers that touched unverified rows (cl-ed-sphere tests: EX010, EX018; cl-cf-mc validate.jl)
  were told to skip or separately report them.
- Not done (review minors, left for a later wave): GT009/GT010 Morf size sequences, the Morf A_q ↔ th-gaps
  identification note, the Feiguin DM030 ED remark.
