# Node graph

Status: `open` → `draft` → `accepted` / `rejected`; `input` = literature, with source.
Nothing is established unless its row says `accepted`. Stage numbers refer to the chain in
`NORTHSTAR.md`. Coders do not wait for theory nodes; "checks" lists what a node is reconciled with.

| id | statement (one line) | depends on / checks | status | worker | reviewer |
|---|---|---|---|---|---|
| **Ground truth** | | | | | |
| gt-library | Ground-truth literature collected in `refs/` and indexed in `refs/README.md` | — | draft (revised; round-2 review) | GPT-6 Luna | Sonnet 5.5 |
| gt-benchmarks | `ground-truth/`: benchmark numbers (energies, gaps, pseudopotentials, exponents, measured activation gaps) with sources to the table/equation | gt-library | draft (r1 FIX NEEDED; author fixing) | Sonnet 5.5 | GPT-6.2 Sol |
| gt-experiment | Measured R_xx, R_xy traces for GaAs electron gases with growth sheets in `data/samples/`; recommended target sample | — | rejected (r2: Nakamura ED-figure chip assignment unsupported, inconsistent width cutoffs, calculated values in input fields, Pan wiring overstated; data reproduce byte-for-byte — to advisor) | Sonnet 5.5 | GPT-6.2 Sol |
| gt-materials | `data/materials/gaas.toml`: m*, ε, g*, band/alloy constants with sources | — | accepted (r2) | GPT-6 Luna | Sonnet 5.5 |
| **Stage 1 — sample model** | | | | | |
| th-model | Model of record stated exactly; reduction to a 2D LL-projected Hamiltonian; form factors; energy scales; named hypotheses with errors | gt-materials | accepted (r2) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-screening | Remote-donor potential statistics from the growth sheet; linear and nonlinear screening with a cusped energy function; incompressible regions | th-model | rejected (r2: only the continuum-spanning step ⟨1⟩6⟨2⟩3 fails — undefined on null sets; all other steps verified in r2; to advisor, split proposed) | GPT-6.2 Astra | GPT-6.2 Sol |
| dis-donors | Donor configurations → potential in the electron plane; zero-field mobility and τ_q from the same model vs the sample's | th-screening (checks), gt-experiment, gt-materials | draft (r1 FIX NEEDED; author fixing) | Muse Wonder Full | GPT-6.2 Sol |
| dis-screening | Nonlinear screening solver: local filling map at T for a donor configuration and an energy function | dis-donors, cl-gaps (energy function) | draft (in review) | Opus 5.5 | GPT-6.2 Sol |
| **Stage 2 — clean many-body physics** | | | | | |
| th-pseudopotentials | Haldane pseudopotentials and two-body matrix elements on plane, sphere, torus, cylinder, any LL and form factor; background and self-energy terms | th-model | accepted (r2; minor fixes by orchestrator) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-llmixing | LL-mixing corrections: induced two- and three-body terms, checked against published tables | th-pseudopotentials | accepted (r2; minor fixes by orchestrator) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-gaps | Exact definitions of charge, neutral, activation gaps per geometry; finite-size corrections; activation law | th-model | accepted (r1; minor fixes by orchestrator) | GPT-6.2 Astra | GPT-6.2 Sol |
| cl-ed-sphere | Sphere ED, any filling with correct shift, L-resolved; ground-state energies, neutral and charge gaps | th-pseudopotentials, th-gaps (checks) | open (worker running) | Opus 5.5 | |
| cl-ed-sphere-b | Independent second sphere ED (separate code, separate pseudopotentials) for cross-checks | — | draft (r1 FIX NEEDED; author fixing) | Muse Wonder Full | GPT-6.2 Sol |
| cl-ed-torus | Torus ED with full magnetic-translation symmetry | th-pseudopotentials (checks) | open (worker running) | Opus 5.5 | |
| cl-dmrg | DMRG on the cylinder (infinite if possible), checked against ED | cl-ed-sphere, cl-ed-torus (checks) | open (worker running) | Opus 5.5 | |
| cl-cf-mc | Composite-fermion wavefunctions with Monte Carlo, Jain sequences beyond ED sizes | cl-ed-sphere (checks) | open (worker running) | Opus 5.5 | |
| cl-gaps | Thermodynamic-limit energy vs filling and gap of every fraction, error bars, spread between methods → `runs/` | cl-ed-*, cl-dmrg, cl-cf-mc, th-gaps | open (waits for clean numerics) | Opus 5.5 | |
| **Stage 3 — disorder and transport** | | | | | |
| th-no-plateau | Linear-response ρ; translation invariance ⇒ ρ_xy = B/(ne), ρ_xx = 0; what is rigorous about quantisation given a mobility gap | th-model | accepted (r2) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-cf-transport | CF mapping, CF→electron resistivity rule, effective-field fluctuations from density fluctuations; approximations named | th-model; soft: th-screening, th-no-plateau, cl-gaps | accepted (r1; minor fixes by orchestrator) | GPT-6.2 Astra | Sonnet 5.5 |
| th-inhomogeneous-transport | Local-conductivity description and when it follows; Dykhne duality; Dykhne–Ruzin semicircle; Simon–Halperin resistivity law | th-no-plateau | accepted (r1; minor fixes applied) | GPT-6.2 Astra | Sonnet 5.5 |
| tr-local | Route A back end: current flow through an inhomogeneous σ(r) on a Hall bar; checked against exact duality results | th-inhomogeneous-transport (checks), dis-screening | draft (r1 FIX NEEDED; fixer Muse — Gemini over pace) | Gemini 4 Neon | GPT-6.2 Sol |
| tr-kubo | Route B engine: Kubo conductivities of non-interacting fermions in B with disorder incl. random magnetic field; integer-effect checks | th-cf-transport (checks) | open (worker running) | Opus 5.5 | |
| tr-brute | Route C: interacting electrons with explicit disorder on small tori/cylinders; Hall conductance from many-body Chern numbers or flux pumping | cl-ed-torus (checks) | open (worker running) | Opus 5.5 | |
| **Speculative research** | | | | | |
| sp-transport | Most faithful computable path from the disordered interacting H to ρ(B,T) | — | open (worker running) | Gemini 4 Neon | |
| sp-transport-theory | What can be derived or proved about stage 3 from the microscopic model | — | accepted (r2) | GPT-6.2 Astra | GPT-6.2 Sol |
| sp-solver | A clean many-body solver beyond ED/DMRG reach on this laptop, with thickness and LL mixing | — | open (worker running) | Gemini 4 Neon | |
| **Stage 4 — integration** | | | | | |
| int-first-trace | End-to-end run of any route for the target sample; R_xy, R_xx over the measured trace with provenance table | everything available | open (waits for a route) | Opus 5.5 | |
