# Wave 1 report (orchestrator, Claude Opus 5.5)

**Final, written at wind-up (2026-12-07, about 14:20 CET).** This is the full handoff for wave 2. Statuses are those in
`dag.md` at commit time. Nothing is established unless its row says `accepted`. Nothing is running or queued: every
cancelled heavy job is listed with its exact resume line in `runs/wind-up/cancelled-heavy-jobs.txt`, and the owning
node's HANDOFF section is authoritative where the two differ.

## 0. Summary

- **First trace: it exists, and it is unreviewed.** int-first-trace (Opus, draft) ran Route A end to end for T-A
  (csathy-711, van der Pauw configuration, 2.00–8.00 T every 0.02 T, 301 fields). The run used the central n_bg ×1, the
  steps energy tables, one 4 µm tile and one disorder seed. Figure: `runs/int-first-trace/figure/first_trace.png` (§3).
  - **R_xy.** The plateau widths at 5/3, 8/5, 11/7, 10/7, 7/5, 4/3, 3/5 and 4/7 are within about ×2 of the measured
    widths. The ν = 1 plateau is 11× too narrow (0.14 T against 1.56 T). The measured 7/11, 4/5, 5/9 and 6/11 are
    absent from the model, because it has no clean energies there.
  - **R_xx is UNRESOLVED at all 301 fields:** the current layers are thinner than both the mesh and ℓ_B.
- **Three links of that chain are not accepted:**
  - dis-screening: rejected at r2. Its restatement dis-screening-2 has been fixed after r1 but not yet given round 2.
    It was used under the advisor's rule-2 exception.
  - n_bg: the calibration is PROVISIONAL, a Born inversion.
  - steps tables: these are an advisor-chosen hypothesis, LC-S.
- **The energy function itself (cl-gaps) is accepted**, at r2.
- **Accepted this session:** cal-csathy-711 (provisional), cl-gaps (r2) and gt-sheets-2 (as data).
- **Rejected at r2 this session:** dis-screening, gt-sheets-2 (its adapter) and sample-model. All rejections are tabulated in §2a.
- **Physics findings from routes disagreeing, all open:**
  - Born vs exact mobility for in-well scatterers: ×1.14–1.36.
  - The T-B quantum lifetime from the model is ×2.4–3.9 too long against the Dingle analysis.
  - The lowest-LL energy function has negative compressibility, so it cannot be a local functional below about 35–50 ℓ_B.
  - The ν = 1 plateau is far too narrow, which points to localisation in the compressible regions.
- **The review process** caught confident wrong claims as intended. It also lost whole rounds to out-of-domain edge cases
  and to guard design. The advisor's domain-of-validity rule and the "remove the freedom" rule address this (§6).

## 1. Per-node status

Format: status · evidence · author → reviewer(s). The numbers are those in the node files. Every draft below is unreviewed unless a review is stated.

### Ground truth and inputs
- **gt-library**: accepted. The advisor restated it as a finding aid; its index errors were fixed from the reviewer's list. Luna → Sonnet.
- **gt-benchmarks**: accepted (restated).
  - CF044–045 remain UNVERIFIED; cl-cf-mc did not obtain its Monte Carlo check.
  - PP058–062 were corrected after the 1−e^{−qd} cancellation was found.
  - 124 rows remain UNVERIFIED.
  - Sonnet → Sol.
- **gt-experiment-data**: accepted after the advisor split it. Sonnet → Sol.
- **gt-sheets → gt-sheets-2**: both were rejected at r2. The advisor then accepted gt-sheets-2 **as DATA**: the four
  sheets are records of what their sources state. The adapter and guard are to be retired by sample-model-2 (wave 2).
  The legacy tests were adapted to the calibrated csathy sheet with a tracked pre-calibration fixture. Sonnet → Sol.
- **gt-iconic**: accepted (r2). **gt-materials**: accepted (r2).

### Theory (all accepted)
th-model, th-screening (restated; the spanning step was excised), th-pseudopotentials, th-llmixing, th-gaps,
th-no-plateau, th-cf-transport, th-inhomogeneous-transport and sp-transport-theory, all by Astra.
- **th-llmixing** still disagrees with Peterson–Nayak 2013 Table I on ten n=1 coefficients. The cause is unknown.
- **th-spanning** (Opus, diagnostic only) is a draft with r1 FIX NEEDED: the scope of its 1e−5 edge bound is overstated,
  and its near-onset case wraps. The fix is deferred, and nothing depends on this node.

### Disorder and calibration
- **dis-donors → dis-donors-2**: accepted (Sol → Sonnet). Its quadrature error in the background rate is +1.3% to
  +0.6% at well widths of 0.5–10 nm, and 0.02% at T-A's 50 nm.
- **xv-mobility** (Opus → Sol): draft, r1 FIX NEEDED, and the fix is half done. Ratio exact/Born of the transport
  cross-section at the well centre:

  | screening | attractive | repulsive |
  |---|---|---|
  | TF | 0.757 | 0.560 |
  | RPA | 0.848 | 0.525 |

  - Friedel sums: TF +1.029 / −0.848; RPA +1.048 / −0.842. Linear screening is therefore a major error term; the
    Friedel-rescaled repulsive TF value is 0.716.
  - The route (a) vs route (b) gap is probably one-configuration noise: four directions give 0.66–0.87, mean 0.766.
  - The μ, τ_q and n_bg tables do not exist yet.
  - The production jobs xv-routeb-r2 and xv-ra2* never ran. Their scripts are in `src/xv-mobility/jobs/`, and the
    HANDOFF is in the node file.
- **cal-csathy-711** (T-A): accepted, **PROVISIONAL** (Sol → Sonnet).
  - n_bg is 7.22967e12 cm⁻³ in the well and 1.44593e13 in the barrier, with a spread of 4.71–7.25e12.
  - Born τ_q is 7.776 ps.
  - The SdH check is impossible for T-A.
- **cal-chung-2021** (T-B): draft, review deferred (Sol).
  - n_bg is 6.9552e12 in the well and 1.3910e13 in the barrier.
  - Born τ_q is 7.907 ps, against 3.29 ± 0.19 ps or 2.05 ± 0.11 ps from Dingle. **The independent check fails by ×2.4–3.9.**
- **dis-screening → dis-screening-2**: dis-screening was rejected at r2. dis-screening-2 (Sonnet fix, Sol review) has
  had its fix after r1:
  - 500 tests;
  - the domain covers 39 steps tables on 64²–256² grids, and the full tables only on grids of at least 35–40 ℓ_B;
  - a warm-start bug was fixed.

  **Round 2 is deferred to wave 2.** The demo B-scan was not re-run; the old demo outputs are invalid.
- **sample-model** (Opus → Sol): rejected at r2. It becomes sample-model-2 in wave 2 (§7).

### Clean many-body
- **cl-gaps** (Opus → Sol): **accepted (r2)**; the round-2 minors are fixed.
  - Zero-width Δ_c: 1/3 0.0984 ± 0.0030, 2/5 0.0490 ± 0.0030, 3/7 0.035 ± 0.027 (conditional on aliased sectors).
  - Direct 2/3 sequence: 0.108 ± 0.007.
  - The 78 tables are in `runs/cl-gaps/`, with the advisor's steps tables used for wave 1.
- **cl-ed-sphere** (Opus): draft, unreviewed.
  - 287 tests. Fano–Ortolani–Colombo 1986 is reproduced to the last printed digit, and Morf 2002 is reproduced.
  - It agrees with cl-ed-sphere-b to 10 decimals on 30 sectors.
  - Light runs only (1/3 up to N = 10). LLL charge gaps from linear 1/N fits: 1/3 0.1014, 2/5 0.0519, 2/3 0.1037,
    1/5 0.0222. These are fits, with no error bars.
  - LL1 is unreliable. The heavy jobs (lll1–3, fh1–2, ll2 and others) were cancelled; one was running at N = 12.
- **cl-ed-sphere-b → cl-ed-sphere-b-2**: rejected at r2; the restatement was never launched.
- **cl-ed-torus** (Opus): draft, review deferred.
  - 379 tests. Laughlin zero modes, and filled-LL EX007/EX008 to 8e−6.
  - Agrees with xv-ed-torus-b to every printed digit.
  - 1/3 N = 9: E/N −0.41129, Δ_n 0.0585.
  - The N = 10, 11 jobs never ran.
- **cl-dmrg** (Opus): draft, unreviewed.
  - The MPO equals ED to 4e−15, and ν = 1 iDMRG is exact to 6e−15.
  - Density correlations agree with an independent finite DMRG.
  - 1/3 at L_y = 8: E/N −0.41027 (μ = 0.1) and −0.41016 (μ = 0.05). **The μ → 0 limit is open**, and no agreement with
    DM033 is claimed.
  - The full suite was not re-run after the last edit, and it is over the 2-minute target.
  - The jobs never ran.
- **cl-cf-mc** (Opus): draft, unreviewed.
  - 70 tests. The JK and Möller–Simon projections work, the exact identities hold, the CF–ED overlaps are 0.994–0.999,
    and the JK Table I energies are reproduced.
  - **No production job ever started, so no thermodynamic number exists.** CF044–045 is unresolved.
- **xv-cheap, xv-ed-torus-b, xv-llmix-ed**: accepted.
- **sp-solver** (Neon): draft, unreviewed, speculative. Method: auxiliary-phase fixed-phase DMC (AP-FPDMC).
  - 445 tests, not re-run after the last optimizer edit.
  - The LLL ED cross-check agrees to 5e−11.
  - The physics run finished (rc = 0). 1/3, w = 0: E_∞/N = −0.40970(9) at κ = 0. Δ_c = 0.1046(35) at κ = 0 →
    0.0888(38) at κ = 1 → 0.0704(30) at κ = 4. The 2/5 spin-transition α_Z^crit was also computed.
  - **Open:** the κ = 0.5 two-body LL-mixing shift has the wrong sign (+0.00045 against the exact −0.00137 E_C).
    Some fits have χ²/dof of 5–21.

### Transport
- **xv-tr-local-b** (Sol → Opus): accepted. It is the Route A back end.
- **tr-local → tr-local-2** (Opus): tr-local was rejected; tr-local-2 is a draft whose review is deferred.
- **tr-kubo** (Opus): draft, unreviewed.
  - 87 tests. Clean Hofstadter Chern number = Středa, exactly.
  - IQHE plateaus −1.0001 … −5.0290. At B = 0, Born gives 15.25 ± 0.60 against 15.36.
  - The σ_xx peak is not converged (0.48 → 0.78 with M). FSS does not determine ν (2.09–2.29 against 2.593).
  - The RMF runs and Route B on the maps were not run. Seven jobs were cancelled.
- **xv-kubo-b** (Sol → Opus): accepted. On identical disorder it agrees with tr-kubo within the stochastic-trace noise.
- **tr-brute** (Opus → Sol): draft, r1 FIX NEEDED.
  - Mesh refinement changed a reported Chern number after two grids had agreed.
  - The Wilson-loop check shares the FHS overlaps, so it is not independent.
  - Invalid sectors are not flagged.
  - The Sheng E_s gap is open; there is a likely factor-2 normalisation in W.
  - Its numbers come only from light runs at N = 4, 5 and are preliminary.
  - **Production jobs** (never started; all `HEAVY_PRIO=50`, from the repo root):

        bin/heavy tr-brute-wscan45  6 5 -- src/tr-brute/jobs.sh wscan45
        bin/heavy tr-brute-wscan6   6 5 -- src/tr-brute/jobs.sh wscan6
        bin/heavy tr-brute-groups   6 5 -- src/tr-brute/jobs.sh groups
        bin/heavy tr-brute-offfill5 6 5 -- src/tr-brute/jobs.sh offfill5
        bin/heavy tr-brute-donor    6 5 -- src/tr-brute/jobs.sh donor
        bin/heavy tr-brute-groups6  8 5 -- src/tr-brute/jobs.sh groups6
        bin/heavy tr-brute-offfill6 8 5 -- src/tr-brute/jobs.sh offfill6
        bin/heavy tr-brute-n7       8 5 -- src/tr-brute/jobs.sh n7

    `src/tr-brute/jobs2.sh` adds N = 8 and was never queued. After any job, `src/tr-brute/analyse.jl` regenerates
    `runs/tr-brute/summary_*.csv`. Do the r1 fix first: a production run on the current code would inherit the mesh
    and sector issues.

### Speculative
- **sp-transport** (Neon → Sol): accepted (r2, speculative).
- **sp-transport-theory** (Astra → Sol): accepted (r2).

### Cross-validation derivations
xv-deriv-screening, xv-deriv-cf and xv-deriv-pp: all accepted.

**Never launched:** xv-force-balance, xv-screening, xv-routes and cl-ed-sphere-b-2.

### Integration
- **int-first-trace** (Opus): draft, unreviewed. It is the advisor's exception at the trigger. Detail and handoff are in
  §3 and `nodes/int-first-trace.md`.

## 2. Findings and failures

### 2a. Nodes rejected at round 2 (advisor's request: the pattern in one place)

| node (author → reviewer) | cause in a few words | what replaced it |
|---|---|---|
| gt-library (Luna → Sonnet) | index text wrong: duplicate-folder rows, "denied" copies listed as present, false arXiv provenance, wrong counts | advisor restated it as a finding aid; mechanical fix from the reviewer's row list; accepted |
| gt-benchmarks (Sonnet → Sol) | a "verified" CF044–045 pair fails the source's own stated correction (0.00018 E_C beyond rounding); ℓ = ħ/eB without the square root in GT014/016/019 | advisor restated it: CF044–045 UNVERIFIED, listed fixes applied; accepted |
| gt-experiment (Sonnet → Sol) | ED figure chip assignment, width cut-offs, calculated values in input fields, Pan wiring | split: gt-experiment-data accepted (data reproduce); sheets became gt-sheets |
| th-screening (Astra → Sol) | only the spanning step (connectivity of the incompressible set) | step excised, node accepted; the step moved to th-spanning (diagnostic only) |
| tr-local (Neon; fix by Muse → Sol) | dual readout guard scale-dependent; primal cut-off rejects a valid conducting bar; primal recommendation overreaches (4:1 chessboard 33.75% primal / 15.59% dual); sidecar failures; no van der Pauw square | Route A back end moved to xv-tr-local-b (Sol, accepted); tr-local-2 (Opus) is the second finite-volume route, draft, review deferred |
| dis-donors (Muse → Sol) | the run writer fitted n_bg to the measured μ (circular); unguarded correlated-donor spectrum API; roughness dropped from the scan path | dis-donors-2 (Sol fix, Sonnet review): accepted |
| gt-sheets (Sonnet → Sol) | the calibration guard was bypassed by a different spelling of the check target; the adapter silently accepted out-of-contract choices; Nakamura's typical current shown as a stated input; the test read an ignored CSV | gt-sheets-2 (Sonnet fix): closed normalised target set, choices raise, tests on tracked files only |
| gt-sheets-2 (Sonnet → Sol) | the adapter did not bind a calibrated n_bg to the donor and mechanism choices it was fitted in (33e6 → 25.38e6 or 48.64e6 under other choices); the density unit was ignored | advisor: no third round of guard patching. The sheets were accepted as DATA, and sample-model was created to bind by construction |
| cl-ed-sphere-b (Muse; fix by Muse → Sol) | energies and L were not assigned jointly inside degenerate clusters (L² pairing); the sparse cut-off can miss degenerate members (zero-mode counts) | cl-ed-sphere-b-2 (Sol fix, Sonnet review) specified; not launched (after the critical path). Its non-degenerate ground states stay usable as a cross-check |
| dis-screening (Opus → Sol) | numerical-certificate edge cases (underflow at 2⁻⁶⁰⁰; KKT residual blind to prox rounding; T=0 mask wrapping for an empty set); strict loader accepted malformed input. The exact contraction proof held | dis-screening-2 (Sonnet) with a declared domain of validity; round 1 FIX NEEDED, fixed after r1 (500 tests); round 2 deferred to wave 2. A one-off rule-2 exception lets the first trace use the code with call-site asserts |
| sample-model (Opus → Sol) | Julia reader only: a raw constructor bypasses the forward check; machine-Int overflow in the density-pair check; the independence flag is not re-derived. The Python side holds | sample-model-2 for wave 2: Python is the sole validator, Julia a thin hash-verifying reader |

**Pattern.** Seven of the eleven rejections are about **interfaces, guards and bookkeeping**, not the physics:
- gt-library, gt-sheets, gt-sheets-2, sample-model and gt-experiment: provenance, sheets, adapters and readers;
- dis-screening and tr-local: numerical guards and certificates outside the physical domain.

In three of them the physics or data were confirmed right in the same review: dis-screening (its proof), gt-experiment (its data) and sample-model (its Python side). The genuinely physics-level rejections are:
- dis-donors: a circular fit;
- gt-benchmarks: a source's own internal inconsistency;
- cl-ed-sphere-b: degenerate-cluster bookkeeping, which does affect L labels and zero-mode counts.

Every round-2 reject came from GPT-6.2 Sol, except gt-library (Sonnet). Two remedies were adopted late in the wave:
- the advisor's domain-of-validity rule (`reviews/REVIEWER.md`, `nodes/WORKER.md`);
- the "remove the freedom instead of adding checks" design rule.

Both target exactly this pattern.

### 2b. Physics findings (from routes disagreeing, or from a check failing)

All of these are recorded with their numbers in `xv.md` → Findings.

- **Born vs exact zero-field mobility.** This is open.
  - In-well background scatterers have phase shifts of O(1) (δ₀ = 0.90). The exact/Born mobility ratio is
    ×1.14–1.36, depending on the off-shell screening kernel and on the impurity sign.
  - The Friedel sum shows that linear screening is itself a major error term.
  - A code-vs-code check that shares the Born approximation cannot see this. It is handled by the advisor's two-stage
    calibration.
- **T-B quantum lifetime.** This is open.
  - The model gives τ_q = 7.9 ps; the Dingle analysis of the measured trace gives 2.05–3.29 ps.
  - Neither the n_bg uncertainty (4%) nor the Born bias (0.1–2% on τ_q) explains the gap.
  - Candidate causes, none examined: a missing scattering mechanism; inhomogeneous density broadening; the Dingle method itself.
- **Negative compressibility of the lowest-LL energy function.** This is open; the wave-2 direction is in §7.
  - Adjacent fractions plus jumps of D·Δ_c force μ(ν) to fall between the fractions: 3.9–4.9 E_C per unit ν from the
    inputs alone.
  - Local screening (H4) can therefore use the full tables only on grids coarser than about 35–40 ℓ_B.
  - Wave 1 used the convex steps tables (CSG/Efros).
- **ν = 1 plateau too narrow by ×11 in the first trace.** This is a hypothesis, not demonstrated.
  - The model has no localisation in the compressible regions: every compressible cell conducts with ρ_xx = r_c.
  - The measured plateau needs the compressible islands to stop dissipating.
- **Grid-scale noise in ν(r).**
  - dis-donors' in-well background term has spectral weight up to the grid Nyquist frequency (rms 0.9 meV against
    5.5 meV from the remote donors).
  - The result is salt-and-pepper structure on the scale of ℓ_B, which violates the LDA (dis-screening H1).
  - It is the likely source of the gradient-dominated R_xx between plateaus.
- **Resolved within the wave:**
  - PP058–062: a 1−e^{−qd} cancellation in our own ground-truth generator.
  - Aliasing on 2/5 small tori: sectors of a neighbouring filling, now excluded.
  - tr-kubo's plateau-4–5 offsets: stochastic-trace noise, shown by xv-kubo-b.
  - The reversal of the 2/3 LL-mixing slope on the sphere at 2Q = 6: a curvature effect, not an error.

### 2c. Failures of execution

- **Guard design in gt-sheets.** Two r2 rejections came from patching a guard instead of removing the freedom it policed.
- **Muse.** One attempt was killed by OOM from its own uncapped 24 GB run, and two attempts were cancelled.
- **Work outside the queue.**
  - Neon ran a 48-minute job outside the queue.
  - th-spanning ran 35-minute light jobs outside it, because the queue had 18 jobs waiting.
- **The queue itself.**
  - The first queue was a flock FIFO and became the bottleneck: about 28 jobs, some of 53 minutes. It was rebuilt
    with priorities at 12:00.
  - Waiters died during the 11:59 migration and when workers' sessions ended. tr-brute and cl-ed-torus lost their
    queued jobs this way.
  - sp-solver-physics, a speculative job, blocked the critical path for 20 minutes until it was demoted.
- **Other.**
  - A worker's `pkill` on the shared machine killed another agent's run.
  - One citation (Higham) was quoted from memory, against rule 6.
  - Untracked input nodes cost cl-gaps a major issue at r1, until the orchestrator committed WIP before the review.
- **Throughput.** Most production heavy jobs of the clean many-body and transport nodes never ran: 66 were never started
  (`runs/wind-up/cancelled-heavy-jobs.txt`). The light runs carry every number in this report.

## 3. The first trace

![First Route A trace for T-A against the measurement](../runs/int-first-trace/figure/first_trace.png)

`runs/int-first-trace/figure/first_trace.{png,pdf}`, with the maps in `maps.{png,pdf}`, the trace in
`runs/int-first-trace/trace/bg1.00_steps.csv` and its `.json` sidecar. **Draft, unreviewed.**

**What was run.** The Route A chain is:
1. the csathy-711 sheet;
2. dis-donors-2 disorder, with n_bg from cal-csathy-711 (provisional Born, central ×1);
3. dis-screening (rule-2 exception, call-site domain asserts), with the steps tables from cl-gaps (accepted);
4. the local σ law (Drude loss r_c in compressible cells, quantised Hall in pinned cells);
5. xv-tr-local-b, as a homogenised 4 µm tile, then the van der Pauw square with corner contacts (R_xx = R_AB,DC, R_xy = the odd part of R_AC,DB).

The screening is certified at every field (‖δν‖₂ < 1e−6). Onsager symmetry holds to 4e−14. The tests (67 Julia and 12 Python) pass.

**R_xy plateau windows.** A window is the longest run with |R_xy·ν − 1| < 2e−3; widths are in tesla.

| ν | measured | width | Route A | width |
|---|---|---|---|---|
| 5/3 | 2.47–2.57 | 0.10 | 2.48–2.54 | 0.06 |
| 8/5 | 2.60–2.65 | 0.05 | 2.60–2.64 | 0.04 |
| 11/7 | 2.66–2.68 | 0.03 | 2.66–2.70 | 0.04 |
| 10/7 | 2.92–2.95 | 0.03 | 2.88–2.96 | 0.08 |
| 7/5 | 2.98–3.03 | 0.05 | 2.98–3.04 | 0.06 |
| 4/3 | 3.09–3.21 | 0.13 | 3.10–3.20 | 0.10 |
| **1** | **3.45–5.01** | **1.56** | **4.12–4.26** | **0.14 (11× too narrow)** |
| 2/3 | 6.02–6.43 | 0.41 | 6.18–6.40 | 0.22 |
| 3/5 | 6.86–7.11 | 0.25 | 6.86–7.10 | 0.24 |
| 4/7 | 7.23–7.41 | 0.18 | 7.24–7.46 | 0.22 |
| 7/11, 4/5, 5/9, 6/11 | present | 0.05–0.12 | absent (no cl-gaps jump) | 0 |

How to read these windows:
- Plateau *positions* are not a test, because they sit at ν̄ = p/D by construction.
- Widths within about ×2 come from one realisation of a 4 µm tile, the steps tables and the draft jumps (σ_total ≥ 30%
  of Δ_c). That is **not evidence that Route A is right.**
- In the model a plateau sets in when the pinned area exceeds about 0.5–0.6 of the tile, i.e. at percolation.

**R_xx: UNRESOLVED at all 301 fields.**
- The computed values are 157–169 Ω at fully compressible fields, about 100–270 Ω between plateaus, and 0.01–0.04 Ω inside plateaus.
- The measured values between plateaus are 10–4000 Ω (median 49 Ω).
- Between plateaus the result is gradient-dominated (ρ*_xx/r_c ≈ 420).
- The current layers have width ≲ 0.1 nm, far below the 15.6 nm mesh and below ℓ_B, so hypothesis IT1 fails physically as well as numerically.
- Changing ν from bilinear to pixel-constant moves R_xx by a factor of 3–30.
- The likely driver is the sub-ℓ_B noise (§2b).

**What is wrong or missing, in order of size:**
1. Localisation in compressible regions is missing, which is why ν = 1 is 11× too narrow.
2. 7/11, 4/5, 5/9 and 6/11 have no clean energies. T-A is the 7/11 sample.
3. R_xx is unresolved.
4. There is one tile and one seed, so the trace has no ensemble error bar.
5. Grid-scale disorder noise violates the LDA.
6. Upstream drafts: dis-screening-2 round 2 has not been done; n_bg is provisional; the steps tables are hypothesis LC-S.
7. The SdH τ_q check is impossible for T-A.

At 19 fully compressible fields (4.80–5.16 T), R_xy/(B/n̄e) − 1 = −2.9e−3, a constant. Its cause has not been established.

**Sensitivity variants.**
- **Done:** the *screening* scans for n_bg ×0.5, ×1.25 and ×2 and for steps± (0.05 T), in
  `runs/int-first-trace/screening/<case>/stats.csv`.
- **Cancelled at wind-up:** their transport, and the pixel, ε = 10⁻³, r_c ×1000 and mesh-512 checks. So the figure has no
  n_bg band yet.
- **The ν maps are in `scratch/int-first-trace/maps/`, which git ignores.** If they are lost, regenerate them first
  (`ift-screen-bg1`, `ift-screen-sens`; see the node's HANDOFF).

The resume commands below are verbatim from the node's HANDOFF, run from the repo root:

    HEAVY_PRIO=5 bin/heavy ift-tr-sens 6 6 -- src/int-first-trace/jobs_transport.sh sens
    HEAVY_PRIO=7 bin/heavy ift-tr-checks 10 6 -- src/int-first-trace/jobs_transport.sh checks
    .venv/bin/python src/int-first-trace/plot.py
    .venv/bin/python src/int-first-trace/plateaus.py bg1.00_steps bg0.50_steps bg1.25_steps bg2.00_steps
    .venv/bin/python src/int-first-trace/summarise.py bg1.00_steps

The worker also lists an unrun next step: at one field, run the full `central` table on a grid coarse enough for H4
(h ≳ 30 ℓ_B) against `steps` on the same grid, to size the error of the steps tables (LC-S).
The worker started this after its handoff; I stopped it at wind-up. One partial output exists,
`runs/int-first-trace/coarse_lcs/Nc8.csv`, from `src/int-first-trace/coarse_lcs.jl` (unreviewed and not in the node file).
- The run used an 8×8 grid of 500 nm cells.
- At 2.50 T and 3.14 T, H4 fails for the `central` table even on this grid: max(−dμ/dν) is 8.3 and 8.1, against
  min W(q) of 6.4 and 7.1.
- At 4.18, 6.28, 6.98 and 7.34 T, `central` and `steps` give the same ν̄. Their pinned fractions differ by up to 0.05,
  e.g. 0.641 against 0.609 at ν = 1.
- The Nc = 16 run was killed and wrote no data.

**What is not computed:** T-B and T-C traces, and Routes B and C on any sample.

## 4. Speculative proposals

- **sp-transport (Neon, accepted r2, speculative).** It proposes the most faithful computable path, including the
  non-local exchange–correlation kernel K_xc(q). This kernel is now the advisor's route (d) for compressible regions (§7).
- **sp-transport-theory (Astra, accepted r2).** It covers the force-balance resistivity (Eq. 1–2) and what is rigorous
  about quantisation; xv-force-balance was never launched.
- **sp-solver (Neon, draft).** AP-FPDMC on the sphere with thickness and LL mixing.
  - Its timing runs reach N = 60 at 1/3 and N = 30 at 2/5 and 3/7 on 2 threads (the production fits use N ≤ 50 and N ≤ 26).
  - It recovers 99–102% of the exact multi-LL shifts up to κ = 8, where second-order perturbation theory overshoots.
  - At κ = 0 its Δ_c(1/3) = 0.1046(35) and Δ_c(2/5) = 0.0557(83) agree with cl-gaps within 1.3σ and 0.8σ.
  - It is the only route to thermodynamic gaps at finite κ.
  - The κ = 0.5 wrong-sign row must be resolved before any finite-κ number is used.
  - Its suggested hybrid is Δ_ED^LLL + [Δ_DMC(κ) − Δ_VMC(0)] for cl-gaps.

## 5. Quota

Measured from `~/.t3/caches/*.json` → `usageLimits`. The wave ran from about 08:03 to about 13:20 UTC.

| provider | window | start (08:15 UTC) | end of wave | used in wave | pace |
|---|---|---|---|---|---|
| claudeAgent (Opus, Sonnet) | weekly | 71.0% (elapsed 81.1%) | 82% at 13:16 UTC (elapsed ≈ 84.4%) | +11 | at the pace line (the trigger) |
| claudeAgent · Fable | weekly | — | 39% | — | advisor only |
| codex (Sol, Astra, Luna) | weekly | 13.0% (elapsed 24.3%) | 22% at 13:17 UTC (elapsed ≈ 27.5%) | +9 | under pace |
| antigravity · Gemini (Neon) | weekly | 5.1% (elapsed 14.6%) | 23.2% at 13:13 UTC (elapsed ≈ 17.4%) | +18.1 | over pace |
| antigravity · Claude/GPT | — | 0% | 0% | none | by rule, no Claude via Antigravity |
| muse | weekly | 0.0% (elapsed 4.9%) | 16% (cache last read 10:56 UTC; no Muse work after 09:44) | +16 | over pace |

For wave 2: Claude was the binding constraint, and Codex had the most room. Every Opus worker ended with heavy jobs that
never ran. Compute and queue throughput, not model quota, limited the clean many-body production.

## 6. Proposed LEARNINGS additions

From `scratch/orchestrator/tasks.md`. Two of them are already the advisor's own words.

1. *(advisor)* When a reviewer keeps finding new holes in a guard, remove the freedom the guard polices instead of adding checks.
2. *(advisor)* The thermodynamic energy function of the lowest Landau level cannot be used as a local-density functional
   below about 50 ℓ_B, because it is negatively compressible between fractions. The convex hull is no fix: it removes the
   fractional jumps.
3. Adversarial out-of-domain edge cases cost whole review rounds. Code nodes should declare a domain of validity and refuse
   outside it, and reviews should judge inside it. This is now in REVIEWER.md and WORKER.md.
4. Strong in-well scatterers break Born, by ×1.2 in μ. A code-vs-code cross-check that shares the approximation cannot see
   this; a cross-check must differ in method, not only in code.
5. A Born-vs-exact correction from one modelled choice (screening kernel, impurity sign) is a range, not a number.
6. A guard must bind a calibrated number to the full model it was fitted in. Otherwise build frozen, hashed models (sample-model).
7. The heavy queue needs priorities and preemption, or a reserved critical-path slot, from the start.
   - A FIFO single slot became the bottleneck.
   - A long speculative job blocked the critical path.
   - Queue starvation pushed workers to bypass the queue.
8. Processes launched from an agent's tool shell die with that session, and so do queue waiters. Long-lived waiters need
   `systemd-run --user` or a queue daemon; owners must re-check their tickets.
9. Never `pkill` by pattern on a shared machine; kill only your own PIDs.
10. Cap every worker run's memory, Python included. Muse's uncapped 24 GB run OOM-killed its own attempt.
11. The orchestrator must commit WIP of input nodes before a consumer's review; untracked inputs cost a major at r1.
12. Small tori: check for aliasing with a neighbouring filling's ground-state cell before extrapolating a Δ_μ fit.
13. Resume scripts must live in tracked paths (`src/<node>/`), never in ignored `scratch/`.
14. Plateau positions are not a test of a trace: they are fixed by the stated density. Widths, R_xx and the absence or
    presence of fractions are the tests.

## 7. Wave-2 suggestions

**Advisor's direction on compressible regions** (recorded verbatim from the ruling; not started). Treat
compressible-region physics by several routes:
- (a) coarse-grain to the H4 scale;
- (b) non-convex minimisation with a microscopic domain-wall energy;
- (d) a non-local functional whose second variation is the clean static χ(q, ν) from torus ED/DMRG (weak periodic
  potential). It is stable by construction, and its q → 0 limit reproduces the negative compressibility. This is Neon's
  sp-transport K_xc(q). **Astra derives (d)**, including when LDA is recovered;
- (e) benchmark: exact density profiles of small systems in a weak smooth potential (tr-brute/DMRG) against each functional.

The instability wavelength is below about 2π·8 ℓ_B ≈ 50 ℓ_B, which is about the disorder correlation length.

**sample-model-2** (advisor ruling) produces frozen sample models with content hashes.
- Python is the sole validator.
- Julia is a thin reader that verifies the hash, with no raw constructor, resolved flags and no machine-Int parsing.
- Stages take one frozen file and stamp its hash.
- Calibration maps a frozen model without n_bg to one with it.
- It retires the gt-sheets adapter and guard.

**Calibration rulings (advisor).**
- T-A and T-B are calibrated provisionally on Born (stage 1), with the declared Chung pair recorded as a source statement.
- Stage 2, the definitive calibration, requires all of the following:
  - xv-mobility's a/b well-centre discrepancy resolved to a cause, with convergence;
  - both impurity signs computed;
  - the Friedel sum checked;
  - dis-donors-3 taking exact background cross-sections, while the remote donors stay Born.
- T-C (nakamura-2020) gets a modelled range in wave 2.
- The failed T-B τ_q check (×2.4–3.9) must be explained before T-B's calibration is trusted.

**Pending reviews and fixes, in suggested order.**
1. **int-first-trace review.** Run the sensitivity transport and the checks (§3) first. Then a second route on the same maps: tr-local-2
   review, then xv-routes.
2. **dis-screening-2 round 2** (Sol). This is final: accept or reject.
3. **xv-mobility fix completion** (Opus → Sol r2): the μ/τ_q/n_bg tables, and the xv-routeb-r2 and xv-ra2 jobs.
4. **Localisation in compressible regions.** This is the leading hypothesis for the ν = 1 width; it is not yet a node.
5. **A coarse-grained disorder potential at about ℓ_B** (or in-well impurities beyond LDA) to remove the grid-scale noise.
   Then a mesh that resolves the R_xx current layers, or a different R_xx formulation.
6. **Clean energies for 7/11, 4/5, 5/9 and 6/11**, so cl-gaps can include those jumps. T-A is the 7/11 sample.
7. **Reviews of the clean many-body drafts** (cl-ed-sphere, cl-ed-torus, cl-dmrg, cl-cf-mc, sp-solver) after their heavy
   jobs run. Note the κ = 0.5 sign in sp-solver and the μ → 0 limit in cl-dmrg.
8. **tr-brute r1 fix, then its production jobs** (§1). **tr-kubo:** RMF, Route B on maps, and the σ_xx peak convergence.
9. **Launch:** cl-ed-sphere-b-2, xv-screening, xv-force-balance and xv-routes. **th-spanning:** fix or drop. **Dictionary:** the entries proposed at the end of the wave-1 node files were not merged into `dictionary.tex` at wind-up; merge them first.
10. **cal-chung-2021 review**, then the T-B and T-C traces.

**Queued heavy jobs to resume.** All 82 entries are in `runs/wind-up/cancelled-heavy-jobs.txt`: those running or waiting
at cancellation, plus 66 that were never started.
- **Owners:** cl-ed-sphere, cl-cf-mc, cl-ed-torus, cl-dmrg, tr-kubo, tr-brute, xv-mobility, dis-screening-2 (bscan-r2) and int-first-trace.
- Re-submit only after the owning node's fix. The node's HANDOFF is authoritative.
- Run critical-path jobs at a low HEAVY_PRIO.

## 8. Quantities with fewer than two routes

These are taken from `xv.md` → "Wave-1 close".
- **R_xx(B), R_xy(B) for T-A** ★: Route A only (draft). Routes B and C were never run on the sample.
- **Nonlinear screening map** ★: dis-screening only.
- **Inhomogeneous transport on the real maps**: xv-tr-local-b only.
- **Interacting disordered Chern number**: tr-brute only, and it has FIX NEEDED.
- **Cylinder DMRG energies**: not compared with the sphere or torus thermodynamic limit.
- **Finite-κ thermodynamic gaps**: sp-solver only.
- **Thickness at the same form factor**: no comparison.
- **Force-balance resistivity**: none.
- **Excited-multiplet L labels and zero-mode counts**: cl-ed-sphere only.
- **Calibrated n_bg**: Born inversion only.

Two quantities have routes that **disagree**: μ (Born vs exact) and τ_q (model vs Dingle).

**Agreeing with at least two routes, one of them accepted:**
- pseudopotentials;
- LL-mixing coefficients;
- sphere energies and gaps;
- torus spectra (cl-ed-torus is a draft);
- non-interacting Kubo;
- the screening and CF derivations;
- κ = 0 gaps at 1/3 and 2/5 (cl-gaps against sp-solver, a draft).
