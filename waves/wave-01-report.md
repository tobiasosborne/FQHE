# Wave 1 report (orchestrator, Claude Opus 5.5)

**DRAFT, written while workers run (2026-12-07, about 12:55 CET); finalised at wind-up.** Statuses are the ones
in `dag.md` at the time of writing. Nothing is established unless its row says `accepted`.

## 0. Summary

- **First trace.** It does not exist yet. int-first-trace (Opus) is running Route A on T-A (csathy-711)
  with every link present. Three of those links are not accepted: the screening solver (rejected, used
  under an explicit advisor exception), the energy function (draft, round-1 FIX NEEDED) and the
  background density (calibration accepted but PROVISIONAL, on Born).
- **Two physics findings** came from our own routes disagreeing:
  - Born vs exact mobility for in-well background scatterers: a factor 1.14–1.36, depending on the
    screening kernel and the impurity sign.
  - Negative compressibility of the lowest-LL energy function between fractions. It forbids its use
    as a local-density functional below about 35–50 ℓ_B.
- **Review.** It worked as intended at catching confident wrong claims. It also cost whole rounds on
  out-of-domain edge cases. The advisor has added a domain-of-validity rule
  (`reviews/REVIEWER.md`, `nodes/WORKER.md`).

## 1. Per-node status

Format: status · evidence · author → reviewer(s).

### Ground truth and inputs
- **gt-library** — accepted (restated by the advisor: the index is a finding aid). The index-text
  errors (duplicate rows, denied copies, false arXiv provenance) were fixed mechanically from the
  reviewer's list. GPT-6 Luna → Sonnet.
- **gt-benchmarks** — accepted (restated). CF044–045 remain UNVERIFIED. PP058–062 were corrected after
  xv-deriv-pp found a 1−e^{−qd} cancellation (offset 0.00137955 E_C at d = 1 ℓ_B). 124 UNVERIFIED rows
  remain. Sonnet → Sol.
- **gt-experiment-data** — accepted after the advisor's split. The traces and converters reproduce.
  Sonnet → Sol.
- **gt-sheets → gt-sheets-2** — gt-sheets was rejected at r2. gt-sheets-2 was rejected at r2 (Sol): the
  adapter does not bind a calibrated n_bg to the donor and mechanism choices it was fitted in
  (33e6 → 25.38e6 / 48.64e6 under other choices), and it ignores the density unit. The advisor then
  accepted it **as DATA**: the four sheets are records of what the sources state. The adapter and guard
  are to be retired by **sample-model**. The suite was adapted to the calibrated csathy sheet: 50 Python
  tests and 591 Julia tests pass. Sonnet → Sol.
- **gt-iconic** — accepted (r2; one cosmetic minor open). Sonnet → Sol.
- **gt-materials** — accepted (r2). Luna → Sonnet.

### Theory
- **th-model** — accepted (r2). Astra → Sol.
- **th-screening** — accepted, restated with the spanning step excised (now th-spanning, diagnostic
  only). Astra → Sol.
- **th-pseudopotentials** — accepted (r2). Astra → Sol.
- **th-llmixing** — accepted (r2). It still disagrees with Peterson–Nayak 2013 Table I on ten n=1
  coefficients; our two internal routes agree with each other; the cause is unknown. Astra → Sol.
- **th-gaps** — accepted (r1). Astra → Sol.
- **th-no-plateau** — accepted (r2). Astra → Sol.
- **th-cf-transport** — accepted (r1). Astra → Sonnet.
- **th-inhomogeneous-transport** — accepted (r1). Astra → Sonnet.
- **sp-transport-theory** — accepted (r2). Astra → Sol.

### Disorder
- **dis-donors → dis-donors-2** — dis-donors (Muse) was rejected at r2. dis-donors-2 is accepted
  (Sol fixed it; Sonnet reviewed). Its known quadrature error is +1.3% to +0.6% in the background rate
  at 0.5–10 nm widths, and 0.02% at T-A's 50 nm.
- **xv-mobility** — draft, r1 FIX NEEDED. It is being fixed together with the advisor's stage-2 items:
  RPA kernel, both signs, Friedel sum, and resolving route (a) vs (b). Opus → Sol.
- **cal-csathy-711** — accepted (Sonnet r1), **PROVISIONAL**:
  - n_bg = 7.22967e12 cm⁻³ (well) and 1.44593e13 (barrier) at the central donor choices; spread
    4.71–7.25e12 over the donor and setback choices;
  - the round trip reproduces μ = 35e6 to 2e-16; negative round-trip tests were added;
  - Born τ_q = 7.776 ps;
  - the SdH check is impossible for T-A (its trace starts at 2 T).
  - Sol → Sonnet.
- **dis-screening → dis-screening-2** — dis-screening was rejected at r2 (Sol). The exact contraction
  proof holds. The four majors were numerical-certificate edge cases and loader strictness. It is
  restated with a declared domain of validity: Sonnet fixes, Sol reviews. The advisor made a one-off
  exception to rule 2 so that int-first-trace may call the current code, with call-site asserts.
  Author Opus.
- **sample-model** — open (Opus building; Sol to review). It produces frozen, hashed sample models.

### Clean many-body
- **cl-ed-sphere, cl-ed-torus, cl-dmrg, cl-cf-mc** — open, workers running (all Opus). A WIP snapshot
  was committed at 29019e1 (FILL AT WIND-UP).
- **cl-ed-sphere-b → cl-ed-sphere-b-2** — rejected at r2 (Muse → Sol). It is restated for Sol to fix
  and Sonnet to review, and has not been launched (it comes after the critical path).
- **cl-gaps** — draft, r1 FIX NEEDED (Sol); Opus is fixing it. The zero-width gaps are within 2σ of the
  verified ground truth: Δ_c(1/3) 0.0984±0.0030, 2/5 0.0490±0.0030, 3/7 0.035±0.027 E_C (conditional).
  The negative-compressibility finding is in §2.

### Transport
- **tr-local → tr-local-2** — tr-local (Neon; fix by Muse) was rejected at r2. tr-local-2 (Opus) is a
  draft; its review is deferred by advisor priority. Known limitation: the 4:1 chessboard has primal
  33.75% / dual 15.59% error.
- **xv-tr-local-b** — accepted (r2). It is the Route A back end. Sol → Opus.
- **tr-kubo, tr-brute** — open, workers running (Opus). FILL AT WIND-UP.
- **xv-kubo-b** — accepted (r2). Sol → Opus.

### Speculative
- **sp-transport** — accepted (r2, speculative). Neon → Sol.
- **sp-solver** — open. Neon is winding down to a handoff (the κ=0.5 sign discrepancy). FILL.

### Cross-validation
- **xv-cheap** — accepted (r1). Sol → Opus.
- **xv-ed-torus-b** — accepted (r2). Sol → Opus.
- **xv-llmix-ed** — accepted (r1). Sol → Opus.
- **xv-deriv-screening** — accepted (r1). Sol → Opus.
- **xv-deriv-cf** — accepted (r2). Opus → Sol.
- **xv-deriv-pp** — accepted (r2). Muse → Sol.
- **Not launched:** xv-force-balance, xv-screening, xv-routes.

### Integration
- **int-first-trace** — open; Opus running. FILL AT WIND-UP.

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
| dis-screening (Opus → Sol) | numerical-certificate edge cases (underflow at 2⁻⁶⁰⁰; KKT residual blind to prox rounding; T=0 mask wrapping for an empty set); strict loader accepted malformed input. The exact contraction proof held | dis-screening-2 (Sonnet) with a declared domain of validity; round 1 FIX NEEDED, round 2 pending at time of writing. A one-off rule-2 exception lets the first trace use the code with call-site asserts |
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

FILL: the Born vs exact mobility finding; negative compressibility; the PP058–062 cancellation; the
2/5 torus aliasing; the tr-kubo plateau 4–5 differences (trace noise); the 2/3 LL-mixing slope
reversal (a curvature effect).

Failures of execution:
- the guard design in gt-sheets (two rejections);
- Muse OOM;
- Neon running off-queue for 48 minutes;
- the flock FIFO queue bottleneck;
- a worker's pkill on a shared machine.

## 3. The first trace

FILL AT WIND-UP. If no trace exists, list exactly which links of the chain are missing.

## 4. Speculative proposals

FILL: sp-transport (Neon) — the K_xc(q) non-local functional, now the advisor's route (d) for wave 2;
sp-transport-theory (Astra); sp-solver (Neon handoff).

## 5. Quota

Measured from `~/.t3/caches/*.json` → usageLimits. The wave began at about 08:03 UTC.

| provider | window | at 08:15 UTC | latest | used in wave |
|---|---|---|---|---|
| claudeAgent (Opus, Sonnet) | weekly | 71.0% (elapsed 81.1%) | 80.0% (elapsed 83.2%) at 11:45 UTC | +9.0 |
| claudeAgent · Fable | weekly | — | 38.0% | (advisor only) |
| codex (Sol, Astra, Luna) | weekly | 13.0% (elapsed 24.3%) | 22.0% (elapsed 26.4%) at 11:16 UTC | +9.0 |
| antigravity · Gemini (Neon) | weekly | 5.1% (elapsed 14.6%) | 21.2% (elapsed 16.8%) | +16.1 (over pace) |
| antigravity · Claude/GPT | — | 0% | 0% | none (no Claude via Antigravity) |
| muse | weekly | 0.0% (elapsed 4.9%) | 16.0% (elapsed 7.0%) | +16.0 (over pace) |

Cancelled or failed Muse attempts:
- cl-ed-sphere-b, first attempt (881548ea): cancelled after about 5 min (advisor mix-up);
- dis-donors, first attempt (4cfd0967): cancelled after about 5 min;
- dis-donors, attempt 2 (bf7ef690): OOM-killed at 09:44 by its own uncapped 24 GB Python run.

FILL final values at wind-up.

## 6. Proposed LEARNINGS additions

FILL from `scratch/orchestrator/tasks.md`.

## 7. Wave-2 suggestions

FILL; include the advisor's compressible-region direction verbatim.

## 8. xv matrix: quantities with only one route

FILL from `xv.md`.
