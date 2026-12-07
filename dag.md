# Node graph

Status: `open` → `draft` → `accepted` / `rejected`; `input` = literature, with source.
Nothing is established unless its row says `accepted`. Stage numbers refer to the chain in
`NORTHSTAR.md`. Coders do not wait for theory nodes; "checks" lists what a node is reconciled with.

**Target (advisor decision, 2026-12-07):** T-A `csathy-711` (primary; R_xx and R_xy, 2–8 T); T-B `chung-2021-n1.0` (R_xx, 0–12.6 T); T-C `nakamura-2020` Fig. 3a (7.60–9.90 T, secondary). Each sample is compared only with a trace computed from its own sheet, in its measured (van der Pauw) configuration; samples are never spliced.

| id | statement (one line) | depends on / checks | status | worker | reviewer |
|---|---|---|---|---|---|
| **Ground truth** | | | | | |
| gt-library | Ground-truth literature collected in `refs/` and indexed in `refs/README.md` | — | accepted (restated by advisor: index is a finding aid; listed errors corrected) | GPT-6 Luna | Sonnet 5.5 |
| gt-benchmarks | `ground-truth/`: benchmark numbers (energies, gaps, pseudopotentials, exponents, measured activation gaps) with sources to the table/equation | gt-library | accepted (restated by advisor: CF044–045 unverified; listed fixes applied) | Sonnet 5.5 | GPT-6.2 Sol |
| gt-experiment-data | Measured R_xx, R_xy traces of GaAs electron gases in `data/samples/*/` (CSVs, converters, raw provenance); file `nodes/gt-experiment-data.md` | — | accepted (advisor split after r2 reject; labelling fixes by orchestrator) | Sonnet 5.5 | GPT-6.2 Sol |
| gt-sheets | The four `sheet.toml` files under the strict rule (inputs = only what the sample's source states; calculated/trace-derived values outside inputs; modelled assumptions as named hypotheses); one sheet schema shared with dis-donors | gt-experiment-data, dis-donors | rejected (r2). Advisor: restated as gt-sheets-2 | Sonnet 5.5 | GPT-6.2 Sol |
| gt-sheets-2 | gt-sheets restated (advisor): closed normalised set of check targets in both readers; out-of-contract adapter choices raise; tests read only tracked files; Nakamura typical current to context | gt-experiment-data | draft (revised; round-2 review) | Sonnet 5.5 | GPT-6.2 Sol |
| gt-iconic | A classic full-range electron-gas trace with both channels (Willett et al. 1987 or the Störmer/Tsui trace), digitised with its stated sample parameters; third comparison for the final figure | — | accepted (r2; one cosmetic minor open in unused exploratory/rxx_scale.json, see review) | Sonnet 5.5 | GPT-6.2 Sol |
| gt-materials | `data/materials/gaas.toml`: m*, ε, g*, band/alloy constants with sources | — | accepted (r2) | GPT-6 Luna | Sonnet 5.5 |
| **Stage 1 — sample model** | | | | | |
| th-model | Model of record stated exactly; reduction to a 2D LL-projected Hamiltonian; form factors; energy scales; named hypotheses with errors | gt-materials | accepted (r2) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-screening | Remote-donor potential statistics from the growth sheet; linear and nonlinear screening with a cusped energy function; incompressible regions | th-model | accepted (restated by advisor: spanning step excised) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-spanning | Diagnostic only: connectivity of the incompressible set on the dis-screening grid with declared adjacency, and its dependence on grid spacing (nothing in the pipeline depends on it) | dis-screening, th-screening | open (worker running; not on critical path) | Opus 5.5 | |
| dis-donors | Donor configurations → potential in the electron plane; zero-field mobility and τ_q from the same model vs the sample's | th-screening (checks), gt-experiment, gt-materials | rejected (r2). Advisor: restated as dis-donors-2 | Muse Wonder Full | GPT-6.2 Sol |
| dis-donors-2 | dis-donors restated (advisor): no fit in the run writer; separate gated calibrate_background writing only CALIBRATED modelled entries; public spectrum→lifetimes path refuses or labels correlated donors; provenance mandatory for a complete total; roughness carried through every output | gt-materials, gt-sheets (reader) | accepted (r1, Sonnet; minors fixed by author) | GPT-6.2 Sol | Sonnet 5.5 |
| dis-screening | Nonlinear screening solver: local filling map at T for a donor configuration and an energy function | dis-donors, cl-gaps (energy function) | draft (r1 FIX NEEDED; author fixing) | Opus 5.5 | GPT-6.2 Sol |
| **Stage 2 — clean many-body physics** | | | | | |
| th-pseudopotentials | Haldane pseudopotentials and two-body matrix elements on plane, sphere, torus, cylinder, any LL and form factor; background and self-energy terms | th-model | accepted (r2; minor fixes by orchestrator) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-llmixing | LL-mixing corrections: induced two- and three-body terms, checked against published tables | th-pseudopotentials | accepted (r2; minor fixes by orchestrator) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-gaps | Exact definitions of charge, neutral, activation gaps per geometry; finite-size corrections; activation law | th-model | accepted (r1; minor fixes by orchestrator) | GPT-6.2 Astra | GPT-6.2 Sol |
| cl-ed-sphere | Sphere ED, any filling with correct shift, L-resolved; ground-state energies, neutral and charge gaps | th-pseudopotentials, th-gaps (checks) | open (worker running) | Opus 5.5 | |
| cl-ed-sphere-b | Independent second sphere ED (separate code, separate pseudopotentials) for cross-checks | — | rejected (r2). Advisor: restated as cl-ed-sphere-b-2 | Muse Wonder Full | GPT-6.2 Sol |
| cl-ed-sphere-b-2 | cl-ed-sphere-b restated (advisor): energies and L assigned jointly inside each (near-)degenerate cluster with stated tolerance; converged degenerate-group counts (test at (6,19): 18 zero modes) | th-pseudopotentials, th-gaps (checks) | open (launch after T-A critical path) | GPT-6.2 Sol | Sonnet 5.5 |
| cl-ed-torus | Torus ED with full magnetic-translation symmetry | th-pseudopotentials (checks) | open (worker running) | Opus 5.5 | |
| cl-dmrg | DMRG on the cylinder (infinite if possible), checked against ED | cl-ed-sphere, cl-ed-torus (checks) | open (worker running) | Opus 5.5 | |
| cl-cf-mc | Composite-fermion wavefunctions with Monte Carlo, Jain sequences beyond ED sizes | cl-ed-sphere (checks) | open (worker running) | Opus 5.5 | |
| cl-gaps | Thermodynamic-limit energy vs filling and gap of every fraction, error bars, spread between methods → `runs/` | cl-ed-*, cl-dmrg, cl-cf-mc, th-gaps | open (worker running; T-A energy function first, per advisor priority) | Opus 5.5 | |
| **Stage 3 — disorder and transport** | | | | | |
| th-no-plateau | Linear-response ρ; translation invariance ⇒ ρ_xy = B/(ne), ρ_xx = 0; what is rigorous about quantisation given a mobility gap | th-model | accepted (r2) | GPT-6.2 Astra | GPT-6.2 Sol |
| th-cf-transport | CF mapping, CF→electron resistivity rule, effective-field fluctuations from density fluctuations; approximations named | th-model; soft: th-screening, th-no-plateau, cl-gaps | accepted (r1; minor fixes by orchestrator) | GPT-6.2 Astra | Sonnet 5.5 |
| th-inhomogeneous-transport | Local-conductivity description and when it follows; Dykhne duality; Dykhne–Ruzin semicircle; Simon–Halperin resistivity law | th-no-plateau | accepted (r1; minor fixes applied) | GPT-6.2 Astra | Sonnet 5.5 |
| tr-local | Route A back end: current flow through an inhomogeneous σ(r) on a Hall bar and (advisor, added scope) a van der Pauw square; checked against exact duality results | th-inhomogeneous-transport (checks), dis-screening | rejected (r2). Advisor: Route A back end is now xv-tr-local-b once accepted; tr-local continues as tr-local-2 | Gemini 4 Neon | GPT-6.2 Sol |
| tr-local-2 | tr-local restated (advisor): second, independent finite-volume route for R_xx, R_xy from σ(r); fixes the round-2 issues (scale-free tolerances in dimensionless units, primal cutoff, sidecars), builds its own van der Pauw square without reading xv-tr-local-b, withdraws the general primal recommendation, fixes or deletes the Rendell–Girvin helper | th-inhomogeneous-transport (checks); cross-checks xv-tr-local-b | draft (review deferred: advisor priority puts it behind the T-A critical path) | Opus 5.5 | |
| tr-kubo | Route B engine: Kubo conductivities of non-interacting fermions in B with disorder incl. random magnetic field; integer-effect checks | th-cf-transport (checks) | open (worker running) | Opus 5.5 | |
| tr-brute | Route C: interacting electrons with explicit disorder on small tori/cylinders; Hall conductance from many-body Chern numbers or flux pumping | cl-ed-torus (checks) | open (worker running) | Opus 5.5 | |
| **Speculative research** | | | | | |
| sp-transport | Most faithful computable path from the disordered interacting H to ρ(B,T) | — | accepted (r2; speculative; minors fixed by Astra) | Gemini 4 Neon | GPT-6.2 Sol |
| sp-transport-theory | What can be derived or proved about stage 3 from the microscopic model | — | accepted (r2) | GPT-6.2 Astra | GPT-6.2 Sol |
| sp-solver | A clean many-body solver beyond ED/DMRG reach on this laptop, with thickness and LL mixing | — | open (worker running) | Gemini 4 Neon | |
| **Cross-validation (advisor addition; see `xv.md`)** | | | | | |
| xv-cheap | Laughlin-wavefunction MC energy and SMA magnetoroton minimum (ν=1/3, 1/5), independent of the ED/CF codes | th-gaps, th-pseudopotentials | accepted (r1; minors fixed by author) | GPT-6.2 Sol | Opus 5.5 |
| xv-ed-torus-b | Independent torus ED (Python); charge gap from the torus μ-discontinuity vs sphere qp+qh; thickness | th-pseudopotentials, th-gaps; checks cl-ed-torus, cl-ed-sphere* | accepted (r2; minors fixed by author) | GPT-6.2 Sol | Opus 5.5 |
| xv-kubo-b | Independent non-interacting transport (Python): ED Kubo, Landauer/transfer matrix, Chern numbers; vs tr-kubo | th-cf-transport; checks tr-kubo | accepted (r2; minors fixed by author) | GPT-6.2 Sol | Opus 5.5 |
| xv-tr-local-b | Independent inhomogeneous-transport solver (Python FEM), Hall bar and van der Pauw square; vs tr-local. **Advisor: Route A back end once accepted (critical path)** | th-inhomogeneous-transport; checks tr-local | accepted (r2; minors fixed by author) | GPT-6.2 Sol | Opus 5.5 |
| xv-llmix-ed | LL mixing two ways in ED: th-llmixing perturbative terms vs multi-LL ED, same sizes and κ | th-llmixing | accepted (r1; minors fixed by author) | GPT-6.2 Sol | Opus 5.5 |
| xv-mobility | Zero-field μ and τ_q by direct numerical transport vs the Born formulas, same donor configuration | th-screening; checks dis-donors | draft (DISAGREES with dis-donors-2 Born μ by ×1.22–1.26 from in-well background, beyond-Born; review) | Opus 5.5 | GPT-6.2 Sol |
| xv-deriv-screening | Independent re-derivation of the screening functional (not a review) | th-model, th-gaps; compares th-screening, dis-screening | accepted (r1; minors fixed by author) | GPT-6.2 Sol | Opus 5.5 |
| xv-deriv-cf | Independent re-derivation of the CF resistivity rule (not a review) | th-model; compares th-cf-transport | accepted (r2; minors fixed by author) | Opus 5.5 | GPT-6.2 Sol |
| xv-deriv-pp | Independent re-derivation of the pseudopotential formulas the codes use (not a review) | th-model; compares th-pseudopotentials and code outputs | accepted (r2; minors fixed by Opus) | Muse Wonder Full | GPT-6.2 Sol |
| xv-force-balance | ρ from the disorder-force route (sp-transport-theory Eq. 1–2) vs Kubo inversion, in tr-kubo and tr-brute | tr-kubo, tr-brute, sp-transport-theory | open (unlaunched; waits for tr-kubo, tr-brute) | | |
| xv-screening | dis-screening vs sp-transport's screening code on identical inputs, both vs the CSG strip | dis-screening, sp-transport | open (unlaunched; waits for both) | | |
| xv-routes | One common synthetic sample through Routes A, B, C where sizes overlap | tr-local, tr-kubo, tr-brute, dis-screening | open (unlaunched; waits for the routes) | | |
| **Stage 4 — integration** | | | | | |
| int-first-trace | End-to-end run of any route for target T-A (csathy-711; then T-B, T-C) in the sample's measured configuration (van der Pauw); R_xy, R_xx over the measured trace with provenance table. Route A back end: xv-tr-local-b. Background impurity density CALIBRATED on μ(B=0) (advisor; NORTHSTAR 'Background impurities') only after gt-sheets-2 and dis-donors-2 are accepted, xv-mobility agrees, and the calibration is written through the fixed guard (does not wait for the Nakamura item); checks: quantum lifetime from low-field SdH, trace with background halved/doubled | everything available; dis-donors, xv-mobility (before calibration) | open (waits for a route) | Opus 5.5 | |
