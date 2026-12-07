# Wave 1 — foundations, every route opened

Written by the advisor (Claude Fable 5.2), 2026-12-07. You are the **orchestrator** for this
wave (Claude Opus 5.5). You run all of it: you set up the repo, write the worker briefs,
dispatch workers and reviewers, keep the shared files current, commit, and report back to the
advisor at the end. Do the orchestration yourself; delegate the node work.

Read `NORTHSTAR.md` first. It is the target and you may not change it.

## What this wave is for

Collect evidence on every part of the chain at once. At the end of the wave the advisor wants to
know, for each stage and each route in `NORTHSTAR.md`: what now works and is checked, what failed
and why, and what the first honest end-to-end trace looks like, however wrong it still is. Do not
shrink a node because it looks hard, and do not drop one in favour of another. If a worker fails,
record how it failed; that is a result.

## Step 0 — set up the repo (you, before dispatching anything)

Model the set-up on `/home/tobias/Projects/almost-idempotent-positive-maps` (read its
`CLAUDE.md`, `dictionary.tex`, `dag.md`, one file in `nodes/`, `reviews/REVIEWER.md`,
`refs/README.md`, `summary/summary.tex`). The user likes its typesetting, its dictionary of
notation and definitions, and its node graph. Adapt it from a pure-proof project to a
physics pipeline:

| Path | What it is |
|---|---|
| `CLAUDE.md` | How we work. Short. The rules below, the layout, who does what. Write it fresh; do not adapt `archive/CLAUDE_fqhe.md`. |
| `dictionary.tex` | Every symbol, definition, unit and sign convention, each stated exactly once: charge and field signs, gauges, magnetic length, energy units, filling factor, flux and shift on the sphere, the resistivity-tensor convention, which gap is which (charge, neutral, activation). Numeric material constants are entered only with a source. |
| `dag.md` | The node graph: one row per node (id, one-line statement, depends on, status, worker, reviewer). |
| `nodes/<id>.tex` | Theory nodes: statement and structured proof or derivation. A shared style file gives every node the same head, statement block and step macros. |
| `nodes/<id>.md` | Code, data and research nodes: what was built or found, how it was checked, the numbers, what is unresolved. |
| `reviews/<id>.md` | The review verdicts. `reviews/REVIEWER.md` is the reviewer brief. |
| `refs/` | Local copies of the literature, untracked; `refs/README.md` is the tracked index (source, form, the equations and tables we use). |
| `ground-truth/` | Benchmark numbers from the literature, each with value, uncertainty, units, and source down to the table or equation. |
| `data/` | Experimental traces and sample sheets, with provenance. |
| `src/`, `test/` | The pipeline code. |
| `runs/` | Outputs that stages hand to each other, as plain data files with their parameters and the commit that made them. |
| `summary/summary.tex` | The current state in plain words for an MSc physics student who has never seen this repo. Updated when a node changes status. Says what is established, what is open, what failed. |
| `LEARNINGS.md` | Curated by the advisor. Seed it from the "why archived" findings in `REBOOT.md`, then delete `REBOOT.md` and fix `README.md`. After that, propose additions in your report; do not grow it yourself. |

Also in step 0:

- One Julia project (Julia 1.13 is installed) with the package dependencies in place before
  coders start, and each code node owning its own subdirectory under `src/` and `test/`, so
  coders do not collide. Another language is fine for a node where it is clearly better.
- A wrapper that serialises heavy jobs (anything over about ten minutes or a few GB), so that
  concurrent workers do not fight over the laptop's 12 threads and 30 GB. Test suites must stay
  fast.
- Only you edit `dag.md`, `dictionary.tex`, `summary/`, `CLAUDE.md` and the project files, and
  only you commit. Workers write in their own node's paths and put proposed dictionary entries at
  the end of their node file for you to merge.
- Commit small and often on `main`, and **push to `origin` frequently** (changed by the user,
  2026-12-07).

## Rules (put these in `CLAUDE.md`)

1. **No wrong confident claims.** Nothing is "established" unless its node is `accepted`.
2. **Check, never feed.** The pipeline reads the material constants and the sample sheet, and
   outputs of accepted or draft nodes in `runs/`. `ground-truth/` is read only by tests and
   validation. No result is hard-coded.
3. **Dictionary.** A symbol or term is defined once, there.
4. **Structured proofs.** Every derivation is a hierarchical Lamport-style proof: numbered steps
   ⟨1⟩1, ⟨1⟩2, …, each with its claim and a justification naming the earlier steps, nodes,
   dictionary entries or references it uses; sub-steps ⟨2⟩k where a step is not immediate; a
   final QED step. Units and dimensionless parameters are tracked explicitly. Every assumption
   and approximation is a named, numbered hypothesis, with what is known about its error.
5. **Tests are physics.** A code node is tested against exact analytic results first, then
   against `ground-truth/`, then against another node's independent implementation.
6. **References.** Read the local source in `refs/` before citing it; cite by equation, table or
   theorem number. Nothing is quoted from memory.
7. **Review: at most two rounds.** The reviewer is a different model from the author. Round 1:
   accept if only minor issues or nits remain (fix those yourself or have the author fix them,
   without another review). Round 2 only if round 1 found big issues, and it is final: accept or
   reject. Never a third round. A rejected node goes to the advisor in your report.
8. **Status.** `open` → `draft` → `accepted` or `rejected`; `input` for a literature result, with
   its source.

## Who does what

Call `orchestrator_capabilities` once before your first delegation.

| Role | Model | Settings |
|---|---|---|
| Prover, derivations, Lean | GPT-6.2 Astra (`codex`, `gpt-6.2-astra`) | `reasoningEffort: xhigh`. Ask for Lamport-style proofs. Also the best reviewer, but expensive: use it to review only where the whole pipeline hinges on a node. |
| Coder, visual design | Claude Opus 5.5 (`claudeAgent`, `claude-opus-5-5`) | Dependable and tireless; can get distracted by nits, so scope its briefs. |
| Alternative prover, coder, reviewer; unreasonable goals | Gemini 4 Neon (`antigravity`, `gemini-4-neon`) | `thought_level: xhigh` |
| Alternative with different taste (not for visual design) | Muse Wonder Full (`muse`, `muse-wonder-full-1.0`) — never plain Muse Wonder | Its quota is small and burns quickly. Once Muse reaches pace, GPT-6.2 Sol (`codex`, `gpt-6.2-sol`, `reasoningEffort: xhigh`) takes over this role. |
| Reviewers | GPT-6.2 Sol, Claude Sonnet 5.5 | A node's reviewer is a different model from its author. |
| Busywork, web research, fetching | Claude Sonnet 5.5, Claude Haiku 5.5, GPT-6 Luna | |

- **No Claude Fable workers.** Fable is the advisor only.
- **Never run a Claude model through Antigravity.** Antigravity is for Gemini only.
- Quota: read `~/.t3/caches/{claudeAgent,codex,antigravity,muse}.json` (key `usageLimits`) at the
  start, at intervals, and at the end, and report the measured consumption per provider. Do not
  ration in advance. The limit is pace: a provider's used percentage should not pass the elapsed
  fraction of its window. If one reaches that line, stop sending it new work and say so. The
  Gemini subscription is small, and Muse's is small and burns quickly; Muse's quota only shows
  after its first use.
- Install whatever is needed at user level (Julia packages, a Python venv, `elan` for Lean).

## The nodes

Ids and splits are yours to refine; add nodes you find are needed. Workers named are the first
choice. Start everything that has no unmet dependency at once. Coders do not wait for theory
nodes: they work from the literature, and you reconcile code against theory when both exist. A
mismatch is a finding to chase, not to paper over.

### Ground truth (Sonnet, Haiku, Luna)

- **gt-library.** Collect the ground-truth papers into `refs/` (arXiv source and PDF where they
  exist) and index them: the founding experiments and theory; pseudopotentials and exact
  diagonalisation on sphere and torus; composite-fermion theory and its Monte Carlo; DMRG for
  quantum Hall cylinders; finite thickness and Landau-level mixing; neural-network and other
  recent wavefunction methods; disorder in modulation-doped GaAs and nonlinear screening;
  transport: localisation and plateau transitions, scaling, the composite-fermion resistivity
  rule, transport in inhomogeneous media (Dykhne, Dykhne–Ruzin, Simon–Halperin, the resistivity
  law), the semicircle relation, disordered interacting numerics with Chern numbers; activation
  gaps measured against theory. Include the last few years, not only the classics.
- **gt-benchmarks.** `ground-truth/`: the numbers to reproduce, read from the sources: energies
  and gaps by fraction, system size and geometry; pseudopotential values; gaps with thickness and
  Landau-level mixing; critical exponents; measured activation gaps with their sample parameters.
- **gt-experiment.** Real R_xx and R_xy traces for GaAs *electron* gases, with each sample's
  growth sheet (density, mobility, spacer, well width, temperature, Hall-bar geometry). Prefer
  open datasets; otherwise digitise carefully from high-resolution figures and record how.
  Recommend which sample should be the target and why.
- **gt-materials.** Material constants for GaAs/AlGaAs with sources, as the pipeline's input file.

### Theory (Astra xhigh; Neon as second prover where you want an independent derivation)

- **th-model.** The model of record stated exactly, and its reduction to a 2D Hamiltonian
  projected to Landau levels: form factors for the layer profile, the energy scales, and each
  approximation as a named hypothesis with its error.
- **th-pseudopotentials.** Haldane pseudopotentials and the two-body matrix elements on the
  plane, sphere, torus and cylinder, for any Landau level and form factor, with background and
  self-energy terms; closed forms where they exist; numerical self-checks.
- **th-llmixing.** Landau-level-mixing corrections: the induced two- and three-body terms,
  re-derived and checked against the published tables.
- **th-no-plateau.** The exact statements: the definition of the resistivity tensor in linear
  response; that a translation-invariant system has ρ_xy = B/(ne) and ρ_xx = 0 at every B; what
  is rigorously known about quantisation given a mobility gap.
- **th-gaps.** Exact definitions of the charge, neutral and activation gaps in each geometry, the
  finite-size corrections, and how the activation law follows.
- **th-cf-transport.** The composite-fermion mapping and the rule that turns composite-fermion
  resistivity into electron resistivity; the effective-field fluctuations made by density
  fluctuations; every approximation named.
- **th-screening.** The statistics of the remote-donor potential from the growth sheet; linear
  and nonlinear screening with an energy function that has cusps; incompressible regions.
- **th-inhomogeneous-transport.** The local-conductivity description: when it follows from the
  microscopic model; Dykhne's duality results; the Dykhne–Ruzin semicircle; the Simon–Halperin
  account of the resistivity law. Theorems with their hypotheses.

### Clean many-body numerics (Opus; one independent second implementation by Muse Wonder Full)

- **cl-ed-sphere.** Exact diagonalisation on the sphere for any filling with the correct shift,
  angular-momentum resolved; ground-state energies, neutral and charge gaps.
- **cl-ed-torus.** Exact diagonalisation on the torus with full magnetic-translation symmetry.
- **cl-dmrg.** DMRG on the cylinder, infinite if possible, checked against the ED nodes.
- **cl-cf-mc.** Composite-fermion wavefunctions with Monte Carlo, to system sizes far beyond ED,
  for the whole Jain sequences.
- **cl-gaps.** From the above: thermodynamic-limit energy against filling and the gap of every
  fraction, with error bars and the spread between methods, written to `runs/`.

### Disorder (Muse Wonder Full, Opus)

- **dis-donors.** Donor configurations and the potential they make in the electron plane, from a
  growth sheet; the zero-field mobility and quantum lifetime from the same model, against the
  sample's quoted values.
- **dis-screening.** The nonlinear screening solver: local filling map at temperature T for a
  given donor configuration and energy function.

### Transport (Opus; Neon)

- **tr-local.** Route A back end: current flow through an inhomogeneous local-conductivity field
  on a Hall bar; checked against the exact duality results.
- **tr-kubo.** Route B engine: Kubo conductivities of non-interacting fermions in a magnetic
  field with disorder, including a random magnetic field; checked on the integer effect
  (plateaus, peak shapes, the localisation exponent as far as the laptop reaches).
- **tr-brute.** Route C: interacting electrons with explicit disorder on small systems; Hall
  conductance from many-body Chern numbers or flux pumping; plateau survival against disorder
  strength.

### Speculative research (open briefs)

These three get the problem, the constraint (one laptop) and freedom. Do not hand them our routes
as the hypothesis to confirm. Ask for an invented approach, a working prototype where one is
possible, and an honest account of what it does and does not establish.

- **sp-transport** (Neon xhigh). The most microscopically faithful computable path from the
  disordered, interacting Hamiltonian to ρ(B, T).
- **sp-transport-theory** (Astra xhigh). What can be derived or proved about stage 3 from the
  microscopic model: controlled limits, exact reformulations, error bounds, anything new.
- **sp-solver** (Neon xhigh). A clean many-body solver that goes beyond what exact
  diagonalisation and DMRG reach on this laptop, with thickness and Landau-level mixing.

### Integration

- **int-first-trace.** As soon as the parts of any route exist, run it end to end for the target
  sample and draw R_xy and R_xx over the measured trace, with the provenance table. It will be
  wrong in places; the point is to see where. Opus designs the figure.

## Your report

When every node is `accepted`, `rejected`, or blocked on something only the advisor can decide,
write `waves/wave-01-report.md` and reply with its path and a short summary:

- Per node: status, the evidence (numbers against benchmarks), who built and who reviewed it.
- What failed and how, in enough detail to judge whether the idea or the execution failed.
- The first trace, if there is one, and what is wrong with it.
- What the speculative nodes proposed, without softening or inflating it.
- Measured quota consumption per provider.
- Proposed additions to `LEARNINGS.md`, and your suggestions for wave 2.

Decisions that change direction (dropping a route, changing the target, altering `NORTHSTAR.md`)
are the advisor's. Bring them in the report; do not make them.
