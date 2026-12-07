# Review of xv-kubo-b — round 1
Reviewer: Claude Opus 5.5
Verdict: FIX NEEDED

The engine is sound. The clean tests are real physics. The sign conventions match the dictionary.
Kubo–Bastin, Landauer–Büttiker and FHS agree on the flux-1/3 plateaus, and I reproduced the
numbers. The one major issue is the comparison with tr-kubo, the node's main deliverable towards
xv.md. As written, the node reports plateaus 4–5 failing the common threshold, with differences
of up to 0.58/0.78 e²/h whose cause is "open". The node blames partly "spectral rescaling", but
both codes use the same rescaling algorithm. On Route B's own disorder maps, this comparator
qualifies all five plateaus. The differences sit at the stochastic-trace noise level, which the
node never measures. That is a mis-stated finding, and it is already recorded in xv.md as
"plateaus 4–5 disagree".

## Major issues

1. **Route B 256×256 comparison: the "plateau 4–5 failure" and the transition-region differences
   come from noise, and the node attributes them partly to a cause that does not exist**
   (`nodes/xv-kubo-b.md`, Route B comparison, last two paragraphs and the plateau/transition tables).
   - *Rescaling is the same, not different.* tr-kubo uses `kpm_scale(H; margin=0.02)`, which is
     Gershgorin with half-width (hi−lo)/2/0.98 (`src/tr-kubo/kpm.jl:13–28`). The comparator uses
     (range/2+4)/0.98 about the onsite midpoint (`match_route_b.py:operators`). The algorithm is
     identical, and the only difference comes from each realisation's extreme onsite values
     (half-width 4.69385–4.69387 in both). The two Hamiltonians are also identical in convention:
     tr-kubo has H[r+x̂,r] = −t e^{iθ} with θ_y = −2πφx, and xv-kubo-b has H[r,r+δ] = −t e^{+2πiαx}.
     The JKS order (1024), the energy grid (read from the CSV), T=0, the zero twist, the box W=1.2
     and the flux 1/16 all match. Within that model, only the disorder draws and the random vectors
     differ.
   - *Matched disorder removes the plateau failure.* I regenerated tr-kubo's two maps
     (`MersenneTwister(1000+sidx)`, `white_box(rng,256,256,1.2)`, `src/tr-kubo/scripts/iqhe.jl:19–21`)
     and ran xv-kubo-b's own `operators`/`bastin_fft`/`greenwood` on them, with two random vectors
     per map (`scratch/review-xv-kubo-b/same_disorder.py`, `analyse_same.py`). σ_xy came out
     −4.0216 vs Route B −4.0377 at E=−1.487, and −5.0238 vs −5.0308 at −1.023. All five plateaus
     meet the node's own common threshold, with intervals for plateau 4 of [−1.557,−1.408] and
     plateau 5 of [−1.063,−0.968] (Route B: [−1.557,−1.424] and [−1.063,−0.976]).
   - *Trace noise dominates and is unquantified.* On one fixed Hamiltonian, two random-phase
     vectors differ by an RMS of 0.39–0.53 e²/h in σ_xy and 0.38–0.43 in σ_xx over the sweep.
     In the transition regions the difference is 0.5–0.7, and on the plateaus about 0.05. At
     E=−1.204, single-vector σ_xx values for the same map range from 1.63 to 3.43. Two independent
     2-map × 4-vector means should therefore differ by about 0.2 RMS at transitions, which is
     what the node finds (0.156/0.174 sweep RMS). Its extreme values of 0.58/0.78 over about 150
     correlated transition points fit that spread. Trace noise is larger than the map-to-map
     spread (map-mean difference in σ_xx at transitions: 0.29). It is not a float32 artefact:
     complex64 and complex128 agree to 4×10⁻⁶ on the same vector at L=128 (`precision128.py`).
     The node's SEMs come from two realisations (one degree of freedom). They give absurd z-scores,
     for example z=58 at E=−0.866, and should not be used to judge significance.
   - *Plateau offsets are similar across all plateaus.* The independent-minus-Route-B Hall
     differences at the sampled plateau points are 0.003, 0.020, 0.006, 0.027 and 0.040.
     Plateau 2 differs by about as much as plateau 4. The 4–5 "failure" happens only because the
     independent run's offset crosses the 0.05 quantisation band. The two codes do not diverge.
   - *Fix:* (a) Delete "spectral rescaling … differ(s)". (b) Measure and report the vector-to-vector
     spread, and use it with the map-to-map spread as the error budget for the 256² comparison.
     (c) Add the matched-disorder comparison: the seeds are in `iqhe.jl`, and generating the maps
     does not touch tr-kubo's transport code. Use 4 vectors per map to match Route B; at about
     2 min per vector this is a short `bin/heavy` job. (d) Restate the finding: "no evidence of a
     disagreement; plateaus 1–5 agree within the trace-noise budget; transition-region values in
     both runs carry about ±0.2–0.3 e²/h of stochastic-trace noise at R=4, S=2."
   - *For the orchestrator:* the xv.md row ("fourth and fifth miss the shared tolerance — max
     differences 0.584 (σ_xx) and 0.784 (σ_xy)") pairs plateau qualification with
     transition-energy maxima and should be corrected accordingly. The same trace-noise magnitude
     applies to tr-kubo's own L=256 transition values, and `iqhe_short_L256_M1024.csv` carries no
     error bars.

## Minor issues and nits

1. **Born table at L=128 (zero field).** Both KPM routes lie above the node's own lattice Born
   value: independent +41%, +27% and +44%, and Route B +18%, −10% and +3%, at W=1, 1.5, 2. I
   confirmed the lattice values (12.90, 5.73, 3.23) by brute-force k-sum (12.93, 5.75, 3.23). The
   node says only that the lattice reference is 16% below Route B's parabolic one. It should state
   that neither route is shown to reach its own lattice Born value at these settings (two maps,
   SEMs unreliable). Route B's "parabolic" reference uses k_F²=0.64, whereas
   E_F+4t = 2−2cos 0.8 = 0.607t. This belongs to tr-kubo, but it affects how that Born check reads.
2. **Estimator mismatch.** The comparator's σ_xx averages x and y (`greenwood` means over both
   velocities). tr-kubo's `iqhe.jl` σ_xx uses v_x only. The two have the same mean but different
   noise; say so.
3. **Provenance.** `tr_kubo_iqhe_provenance.json` and `tr_kubo_peak_provenance.json` give the
   comparator as `scratch/xv-kubo-b/match_route_b.py` (sha 4097a8…), not the `src/` file
   (sha 42f0ac…). I diffed the two: the computation is identical, and `src/` only adds the born
   mode and git HEAD. Note this, or regenerate the files.
4. **FHS "within 10⁻¹² of an integer"** is automatic for FHS, so it is not a check. The
   admissibility diagnostic is the largest plaquette phase, which is at most 0.161 rad on all
   plateau ranks (good). Gate on it: `three_way_chern.csv` row N=15, seed 224, rank 112 has a
   positive indirect gap (7.8×10⁻⁴ t) but a plaquette phase of 3.08 rad. The node does not use
   that row, but a positive indirect gap alone is not sufficient.
5. "The Route B CSVs give neither the per-realisation rescaling nor the seeds": true of the CSVs,
   but both are fixed in `src/tr-kubo/` (see Major 1).
6. The η-dependence of the α=1/3 peak (4.25→3.10) is stated honestly, and the node claims no
   regulator-independent height. Keep the xv.md wording "regulator-dependent". The 16%
   weak-field shortfall (5.16±0.17 vs 6.155) is also stated honestly as "not established". The
   additive-rate model is a heuristic and should be labelled as one.

## Checked

- **Tests:** `bin/light -- .venv/bin/python -B -m pytest -p no:cacheprovider -q test/xv-kubo-b`
  passed 10 of 10 in 4.6 s. They test physics: the Harper cubic, TKNN plus FHS plus Kubo at
  η=0.001, Wilson loops, the trace and optical sum rules, the Bastin pair kernel against direct
  quadrature, Onsager with reversed flux and random flux, ballistic mode counting, a single-edge
  Hall bar, the Dyson equation at the band centre, LB reciprocity, and the Born parabolic edge
  limit. No ground truth is read in `src/` or `test/` (grep).
- **Clean number:** I reran `twist_conductivity` at p/q=2/5 (q×6 torus, 23² twists, η=0.001).
  Antisymmetric σ_xy = [2.000022, −1, 1, −1.999974], equal to `clean.csv`; the maximum deviation
  is 2.62×10⁻⁵. As an independent check, my own FHS on a Harper Bloch Hamiltonian I wrote
  (`fhs_clean.py`) gives C=[1,−1] at 1/3 and [−2,1,−1,2] at 2/5, matching the node's TKNN labels.
- **Sign:** with σ_xy=−C, positive α gives σ_xy=−1 in the lowest 1/3 gap. That matches the
  dictionary (σ_xy=−ne/B, charge −e) and tr-kubo's σ_xy=−ν. The plaquette orientation (electron
  phase e^{−2πiα} counter-clockwise) corresponds to B∥+ẑ. The Hall bar gives R_xy=+1.0036 h/e²,
  upper minus lower, at E=−1.35, consistent with the Lorentz-force direction for electrons. Three
  independent sign routes agree.
- **Disordered number:** at N=9, seed 631, flux box 0.06, 4×4 twists, η=0.035, E=−1.35, I get
  σ_xx=0.003164 and σ_xy=−0.999848. The Hall bar at that energy gives G_2=0.921553,
  R_xx=0.016521 and R_xy=1.004528, with unitarity error 4.9×10⁻⁷. Both agree with the CSV rows to
  every printed digit (`repro.py`).
- **Landauer:** G_2 is T_RL with the side probes absent, clean field-matched end leads and
  η=10⁻⁸. The six-lead resistances use four floating probes made of 3-site zero-field strips. The
  surface Green function comes from the stable Schur subspace, the block-Schur recursion is
  correct by inspection, and the unitarity defect is reported.
- **Bastin:** the analytic pair kernel (θ−sin2θ/2)/d² tends to π/d² across E_F, as stated. The
  test compares it with direct quadrature to 3×10⁻¹⁰.
- **Twist Chern:** seam-gauge determinant links (FHS). On plateau ranks the largest phase is
  ≤0.161 rad, and the 7² and 11² meshes agree. Transition ranks are honestly reported as
  unresolved.
- **Route B match:** tr-kubo's `kpm.jl`, `lattice.jl` and `scripts/iqhe.jl` give the same
  Hamiltonian convention, scaling, kernel and energy grid. I reproduced the qualifying intervals
  for plateaus 1–5 and the 0.156/0.174 RMS from `tr_kubo_iqhe_matched.csv`. Same-disorder rerun:
  `scratch/review-xv-kubo-b/same_disorder_vs_routeb.csv`. Everything ran under `bin/light`
  (≤2.4 GB, one thread, about 5 min of runs).

# Round 2
Reviewer: Claude Opus 5.5
Verdict: ACCEPT (minors below, to be fixed with the author; no further review)

The round-1 major issue is fixed. The 256² comparison now runs on Route B's own maps, gives a
measured stochastic-trace error and restates the finding correctly: there is no evidence of a
code disagreement. I checked every number below against the run files, with scripts in
`scratch/review-xv-kubo-b/r2_compare.py` and `r2_trans.py`.

## Verification of the round-1 items

1. **Spectral rescaling withdrawn.** The text now says "Both codes use zero twists and the same
   Gershgorin bounds with 0.98…" (Route B comparison, first paragraph), and the "Changes" list
   says the same. The claim "CSVs give neither rescaling nor seeds" is gone. Done.
2. **Identical-disorder rerun, and why the author's means differ from mine.**
   - The maps are identical. `route_b_disorder.jl` reproduces `white_box` (`W.*(rand(rng,L,L).-0.5)`,
     `src/tr-kubo/lattice.jl:167`). The map SHA-256 values in `tr_kubo_iqhe_provenance.json`
     (38e6af…, 5ff5e8…) equal those of my round-1 `V_s1.bin` and `V_s2.bin`, which were written
     by tr-kubo's own `white_box`.
   - Everything else matches too: the energy grid (the same 451 Route B energies), M=1024, and
     the code path (`operators`/`bastin_fft`, complex64; the revision only adds directional
     outputs; I diffed it against 9ad9436). KPM has no η.
   - The only difference is the random-phase vectors. The author used 4 per map from PCG64 seed
     21675. I used 2 per map from seeds 100 and 101.
   - The author's plateau Hall values barely depend on the disorder map: going from the original
     separate maps to Route B's maps with the vectors held fixed changes them by ≤0.0045 (checked
     against the 9ad9436 CSV). The plateau offsets are therefore set by the vector draw.
   - Author minus reviewer at −1.487 and −1.023 is −0.042 and −0.046. With my two-vector-per-map
     SEs, that is z ≈ −2.0 and −1.5. At −2.029 it is −0.061 (z ≈ −3.6), but my SE there rests on
     only 2 degrees of freedom. All 12 vectors pooled give −4.050 and −5.054, against Route B's
     −4.038 and −5.031. This is trace noise with poorly determined per-run SEs, not a
     discrepancy. Note that the pooled plateau-5 mean still sits 0.054 below −5, so both codes'
     M=1024 plateau-5 values lie slightly outside the 0.05 band. The node's wording ("hard-threshold
     classification is sensitive to trace noise") is right.
   - The arithmetic of the claim checks out: −0.0262/0.0235 = 1.11 and −0.0385/0.0412 = 0.93
     combined trace SE. The "within 1.7" figure for all five plateaus is the maximum
     (0.0174/0.0106 = 1.64).
3. **Trace noise and error bars.**
   - I recomputed from `tr_kubo_iqhe_traces.csv`. The independent SE is
     sqrt(mean over maps of the within-map variance (ddof=1, 4 vectors)/8). The Route B SE is
     estimated the same way from the `sigma_xx` (v_x only) and `sigma_xy_full` columns on the
     same vectors. Both reproduce the CSV columns exactly.
   - Over the 265 transition energies (Route B σ_xx > 0.05): RMS difference 0.198 against RMS SE
     0.208 (σ_xx), and 0.216 against 0.253 (σ_xy). Confirmed.
   - Beyond the node: the mean z² is 1.43 and 1.38, |z|>2 occurs in 6.8% and 9.8% of points, and
     |z|>3 in 7/265 (σ_xx). For SEs pooled over 6 degrees of freedom the Student-t expectation is
     a mean z² of 1.5, P(|t|>2) ≈ 0.09 and P(|t|>3) ≈ 0.024, so the error model is consistent.
   - The proxy for Route B's error is reasonable. Route B's Greenwood uses v_x only (`iqhe.jl:33`),
     and its Bastin uses the full xy trace (`iqhe.jl:26–29`).
4. **Born table.** The ratios to lattice Born are: independent 1.409, 1.269, 1.441 (+41/+27/+44%),
   and Route B 1.182, 0.899, 1.037 (+18/−10/+3.7%). The node's numbers are right. The earlier
   "18–44% excess" applied only to the independent code plus Route B at W=1. The node no longer
   claims that both codes exceed the Born value at every W, and it states that the SEMs from two
   maps cannot establish convergence. The k_F² 0.64 vs 0.607 note is in. Done.
5. **Provenance.** The peak, iqhe and born provenance files all name `src/xv-kubo-b/match_route_b.py`
   with sha 1e672f…, which equals the current file's sha256. The iqhe file also records the
   disorder generator, the map hashes, the trace seed and the trace CSV. Done.
6. **Chern twist-grid check.** `three_way_chern.csv` at N=9, seed 631, both disorder cases,
   7×7 → 11×11:
   - Plateau ranks 27 and 54 keep C = +1 and −1.
   - The largest plateau phase drops from 0.1577 to 0.0631.
   - The largest gap-edge shift is 0.00482 (rank 54, valence top 0.77671 → 0.78153).
   - Among all 33 positive-indirect-gap rows, the largest phase below π/2 is 0.161. The one row
     excluded by the cutoff (N=15, seed 224, rank 112, phase 3.08) is named in the text.
   - Rank 29 changing from 0 to −1 under refinement is reported as unresolved.
   Done. The integrality non-check is replaced.
7. **Remaining round-1 minors.** The estimator mismatch (x+y average vs v_x) is stated, with the
   right consequence (same mean, different variance). The additive-rate model is labelled a
   heuristic. The η-dependence of the peak and the 16% weak-field shortfall are still stated as
   not established. Done.

**Tests:** `bin/light -- .venv/bin/python -m pytest test/xv-kubo-b` passed 10 of 10 in 5.8 s
(`scratch/review-xv-kubo-b/pytest_r2.log`).

## Remaining minor issues (for the author; no re-review)

1. The ±0.0156/±0.0287 SEs on the plateau rows come from 3 degrees of freedom per map. Add one
   sentence: the SEs are themselves uncertain by about ±30%, and a second independent vector set
   on the same maps (the reviewer's) differs by about 0.04 at plateaus 4 and 5. That is the
   practical size of the trace noise there.
2. The transition comparison has a few large-z points at the low band edge (E=−3.937 and −3.796,
   z≈−7.9, where both values are ≲0.06) and at −3.607 (z=+4.0). They fit heavy-tailed trace
   noise in the Lifshitz tail plus a 6-degree-of-freedom SE. Mention them rather than leaving
   only the RMS summary.
3. The 11×11 refinement covers only N=9, seed 631. The N=15 and 21 intervals rest on 7×7 meshes
   (phase ≤0.161, so admissible). Say this explicitly.

## For the orchestrator (xv.md)

The xv.md row says "both codes sit 18–44% above the lattice Born value at L=128". That is wrong
for Route B at W/t=1.5, where it is 10% below. Use the node's per-W numbers. The row still pairs
the old "plateaus 4–5 missing tolerance" with the round-2 resolution. The superseded sentence
should go, leaving: plateaus 1–5 agree within the measured trace noise; transition RMS differences
of 0.20/0.22 against trace SEs of 0.21/0.25 e²/h.
