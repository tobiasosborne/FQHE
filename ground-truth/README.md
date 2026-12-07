# Ground truth

Benchmark numbers from the literature, read only by tests and validation (never by the pipeline).
Each file is plain text (CSV or TOML) and every row carries: quantity, value, uncertainty (or
"exact" / "none quoted"), units (dictionary conventions; say if converted and how), system
(fraction, N, N_φ, geometry, thickness, LL mixing), method, and source down to the table or
equation number with the `refs/` folder it was read from.

## Files

All files are CSV with header `id,quantity,value,uncertainty,units,system,method,source,notes`
(built by node `gt-benchmarks`). **The checked-in CSVs are the current artifact.** Provenance: `scratch/gt-benchmarks/build.py` is the round-0 generator (it reproduces the round-0 CSVs of commit `1c69a8d`: 910 rows) and must not be re-run over the current files; the one-time round-1 patch `scratch/gt-benchmarks/r1/patch_r1.py` applied to that baseline reproduces the 918 round-1 rows byte for byte (122 flagged); the advisor-ruling edits of 2026-12-07 (CF044–CF045 flagged, GT014/GT016/GT019 square roots and GT019 conventions) were then applied by hand (124 flagged). PP058–PP062 (infinite well, d = 1 ℓ_B) were then flagged on finding of node xv-deriv-pp and, after that node's acceptance, corrected by +0.00137955 E_C (cause: cancellation of 1−e^{−qd} in the generator) and unflagged (124 flagged). The scripts and the round-0 snapshots live in `scratch/`, which is not tracked: a replay needs a local copy of that directory. Energies are in
`E_C = e²/(4πε ε0 ℓ_B)` unless a row says otherwise. **Filter:** a row is verified if and only if the
string `UNVERIFIED` appears nowhere in it. Tested invariant: every row that contains the marker anywhere also
contains it in `notes` (some rows also carry it in other columns), so testing `notes` is sufficient.
**Rule (advisor, 2026-12-07): an UNVERIFIED row must never decide a test.** Every reader of `ground-truth/` for tests or
validation must skip unverified rows or report them separately without asserting on them. Known readers (2026-12-07):
`test/cl-ed-sphere/runtests.jl` (used EX010, EX018 — owner told), `src/cl-cf-mc/validate.jl` (matched cf-mc.csv by quantity
string with no marker check — owner told), `test/cl-cf-mc`, `test/cl-ed-torus`, `test/th-llmixing/comparison.jl`,
`src/cl-ed-sphere-b/compare_groundtruth.py`, `src/cl-ed-sphere/gaps.jl` (these use no unverified rows). A row marked
`UNVERIFIED` was not confirmed against a primary source or a rendered page, or has an unresolved
convention, or is internally inconsistent, and must not be used as a test target; the notes say which.
Sphere rows state the shift, the defect imbalance `n_def` (dictionary), which gap is meant and which
isolated-defect/background correction is (or is not) applied; where the source differs from the dictionary the
row says so. Sign labels of charged defects differ between sources: Fano's `ε̃₋` is the quasihole, Morf's
`ε̃₊` is the quasihole (flux added, `n_def=+1`).
Where sources disagree, both values are recorded as separate rows.

| File | Contents |
|---|---|
| `pseudopotentials.csv` | Plane Haldane pseudopotentials V_m^(0), V_m^(1) (Coulomb, exact closed forms, cross-checked with Sodemann–MacDonald Tables II, IV), derived values for the ZDS, Fang–Howard and infinite-well thickness models, and sphere pseudopotentials at selected 2S. |
| `ed-energies.csv` | Fano–Ortolani–Colombo (1986) sphere ED at ν=1/3: ground-state energies and quasi-particle/hole proper energies, reproduced independently. |
| `gaps-thermodynamic.csv` | Thermodynamic-limit charge gaps and quasi-particle/hole energies (Morf et al. 2002), finite-N gaps in the n=1 LL (Balram), and comparison values. |
| `cf-mc.csv` | Jain–Kamilla CF Monte Carlo energies and gaps versus exact ED at finite N. |
| `dmrg.csv` | Feiguin et al. sphere DMRG energies/overlaps (N=12–20) and extrapolations, Zaletel et al. iDMRG energy and correlation lengths. |
| `thickness-llmixing.csv` | Finite-width and Landau-level-mixing corrections to pseudopotentials, gaps and energies (Peterson, Morf, Sodemann–MacDonald, Bishara–Nayak, Simon–Rezayi, Zhang–Das Sarma, …). |
| `critical-exponents.csv` | Integer-QH-transition exponents and related numbers (ν, z, κ=1/(νz), irrelevant exponent, Γ_c); no critical conductivity values yet from numerics and experiment. |
| `activation-gaps.csv` | Experimental activation/Arrhenius gaps and CF masses (Villegas Rosales, Dean, Pan, Kumar, Chung, Morf compilation). **Convention:** the target is Δ defined by ρ_xx ∝ exp(−Δ/2k_BT). The Villegas Rosales, Dean, Pan (5/2 fit) and Chung rows state this in the source and need no conversion. **Kumar et al. (AG045–AG052) is convention-unresolved and flagged `UNVERIFIED`:** their text writes R_xx ∝ exp(−Δ/k_BT) (which would make Δ_act twice the printed number) while the slopes of the fit lines in their Fig. 3 (read from the vector drawing) and their use of Δ in Fig. 4/Eq. (1) are consistent with the printed numbers being Δ_act; the paper does not reconcile the two. Pan 2003 (4/11, AG033) states no convention and is an inferred range; Morf Table IV rows (AG034–AG041) are secondary Δ_m+Γ values with a Γ inferred by Morf. |
| `exact.csv` | Analytic or exactly computed targets: SI constants, filled-LL exchange energies, sphere flux relations, exact Hilbert-space and zero-mode counts, Dykhne two-phase result. |
