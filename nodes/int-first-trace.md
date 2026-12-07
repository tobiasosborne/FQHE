# int-first-trace — Route A end to end for T-A (csathy-711, 2–8 T)

Status: **open → draft in progress** (worker Opus 5.5, 2026-12-07). Nothing here is established.
Every link of the chain is draft, provisional or modelled (see the provenance table); the trace is a
diagnostic of where Route A fails, not a prediction.

## HANDOFF (stopped by the advisor, 2026-12-07 14:20; status draft, unreviewed)

**Result = the central run (n_bg × 1, cl-gaps steps tables, 2.00–8.00 T every 0.02 T, 301 fields).**
Figure `runs/int-first-trace/figure/first_trace.{png,pdf}` (+ `maps.{png,pdf}`); data
`runs/int-first-trace/trace/bg1.00_steps.{csv,json}`, `runs/int-first-trace/screening/bg1.00_steps/`,
`runs/int-first-trace/potential/`. The ν maps themselves are in `scratch/int-first-trace/maps/` (not runs/).

(1) **Against the measurement.**
- *Plateau heights:* every computed plateau is at R_K/ν_k to ≤ 5 × 10⁻⁸ relative, for 2, 5/3, 8/5,
  11/7, 10/7, 7/5, 4/3, 1, 2/3, 3/5 and 4/7. The measured heights agree with these values to 2 × 10⁻³
  (they are where the measurement is, by construction).
- *Plateau widths* (|R_xy·ν − 1| < 2 × 10⁻³, measured vs computed, T):
  - ν = 1: 1.56 (3.45–5.01) vs 0.14 (4.12–4.26), **11× too narrow**.
  - 2/3: 0.41 vs 0.22.
  - 5/3: 0.10 vs 0.06.
  - 10/7: 0.03 vs 0.08.
  - 4/3: 0.13 vs 0.10.
  - 3/5: 0.25 vs 0.24.
  - 4/7: 0.18 vs 0.22.
  - 8/5, 11/7, 7/5: within 0.01–0.02 T.
  - **7/11 (6.59 T), 4/5 (5.22 T), 5/9 (7.52 T), 6/11 (7.66 T) are absent**: there is no clean energy,
    hence no jump.
  - These are one 4 µm tile and draft inputs, so the agreement for the fractions is not evidence that
    Route A is right (full table under Results).
- *R_xx:* computed 157–169 Ω, nearly flat, at fully compressible fields; ≈ 100–270 Ω between
  plateaus; 0.01–0.04 Ω inside plateaus. The measured R_xx is 10–4000 Ω and structured.
  - **R_xx is flagged UNRESOLVED at 301/301 fields.** The tile current-layer ratio
    h_∥|∇ρ_xy|/min ρ_xx is 1.3 × 10³–8.5 × 10³ (xv-tr-local-b note 4). The current layers have width
    r/|∇ρ_xy| ≲ 0.1 nm with the local Drude loss 1/(n̄eμ₀) = 1.77 Ω, far below the 15.6 nm mesh and
    below ℓ_B, so IT1 also fails physically.
  - In the smoke checks the value changes by a factor 3–30 between pixel and bilinear ν. It is
    driven by Hall gradients from grid-scale noise in ν(r), which comes from the in-well background
    term of V_dis (see "Grid-scale structure").
  - *Classical limit:* R_xy = B/(1.0029 n̄ e) at the 19 fully compressible fields (cause not settled).
  - *SdH τ_q check impossible:* the trace starts at 2 T, where ω_cτ_q ≈ 41; predicted τ_q = 7.8 ps.

(2) **Provenance:** the full table is in the section "Provenance table" below (also drawn in the figure).

(3) **Unfinished, with exact resume commands** (repo root; heavy queue).
- *Done:* the sensitivity *screening* scans `bg0.50_steps`, `bg1.25_steps`, `bg2.00_steps`,
  `bg1.00_steps_plus` and `bg1.00_steps_minus` (0.05 T; `runs/int-first-trace/screening/<case>/stats.csv`;
  maps in `scratch/int-first-trace/maps/<case>/`).
- *Not done (cancelled):* their transport, and the numerical checks (pixel, ε = 10⁻³, r_c × 1000,
  mesh 512).

      HEAVY_PRIO=5 bin/heavy ift-tr-sens 6 6 -- src/int-first-trace/jobs_transport.sh sens
      HEAVY_PRIO=7 bin/heavy ift-tr-checks 10 6 -- src/int-first-trace/jobs_transport.sh checks
      .venv/bin/python src/int-first-trace/plot.py        # redraws with the n_bg band and checks once those traces exist
      .venv/bin/python src/int-first-trace/plateaus.py bg1.00_steps bg0.50_steps bg1.25_steps bg2.00_steps
      .venv/bin/python src/int-first-trace/summarise.py bg1.00_steps

  If the maps in scratch/ are lost, regenerate them first:

      HEAVY_PRIO=5 bin/heavy ift-screen-bg1 4 6 -- julia --project=. -t 6 src/int-first-trace/run_screening.jl bg1.00_steps 1.00 steps 2.00 8.00 0.02
      HEAVY_PRIO=6 bin/heavy ift-screen-sens 4 6 -- src/int-first-trace/jobs_sens.sh

- *Tests:* `bin/light -m 6 -- julia --project=. test/int-first-trace/runtests.jl` (67 Julia + 12
  Python, all pass).
- *Next steps:*
  0. Requested by the orchestrator, not run: one field with the full `central` table on a grid
     coarse enough for H4 (h ≳ 30 ℓ_B, e.g. 16² on the 4 µm tile), against `steps` on the same grid,
     to size LC-S.
  1. Run the sensitivity transport.
  2. Coarse-grain V_dis at ≈ ℓ_B (or treat in-well impurities beyond LDA) and rerun.
  3. Use an ensemble of tiles.
  4. Get clean energies for 7/11, 4/5 and 5/9.
  5. Find a local loss law with justification, or replace it (Route B).

## Statement

Run Route A for target T-A: sample sheet → clean energy function μ(ν) (cl-gaps, draft) → bare disorder
potential (dis-donors-2, accepted; background density CALIBRATED on μ(B=0), provisional Born,
cal-csathy-711) → nonlinear screening map ν(r) on a 4 µm periodic tile (dis-screening, draft) → a
modelled local conductivity law σ(r) (this node, hypotheses LC1–LC5) → effective tensor of the tile
(xv-tr-local-b `effective_tensor`, accepted) → homogeneous van der Pauw square with corner contacts
(xv-tr-local-b `electrodes`) → R_xy(B), R_xx(B), drawn over the measured trace
`data/samples/csathy-711/{rxx,rxy}.csv`, with a provenance table, at background density
n_bg × {0.5, 1, 1.25, 2} and over the cl-gaps ± tables.

(Sections below are filled in as results arrive.)

## Hypotheses of this node (named; what is known about the error)

The hypotheses of the upstream nodes are inherited unchanged (sheet H_envelope, H_donor_sheet, H_spacer,
H_background_*, H_donor_statistics, H_donor_mirror, H_roughness_omitted, H_vdp_corner_contacts;
cl-gaps H-spin, H-split, κ = 0 central; dis-screening H1–H6; th-inhomogeneous-transport IT1–IT3). The
ones this node adds:

- **LC0 (energy function between tabulated fields).** cl-gaps tabulates μ(ν) at 2.0, 2.5, …, 8.0 T. At
  other fields μ (in E_C at that B) is interpolated linearly in B row by row (the tables share one ν
  column, checked). The jumps D·Δ_c vary by ≤ 2 % per 0.5 T step (fractions.csv), so the interpolation
  error in a jump is ≲ 0.1 % of it — far below the cl-gaps σ_total (≥ 30 % of Δ_c).
- **LC-S (steps tables, not the full energy function).** The cl-gaps `central/plus/minus` tables have
  max(−dμ/dν) ≈ 7–8.5 E_C, which dis-screening's H4 refuses on any grid finer than ≈ 30 ℓ_B (cl-gaps
  "Interface finding"). The run therefore uses `steps` (and `steps_plus/minus`): the same jumps
  Δ_μ = D·Δ_c, μ flat in between (perfect screening of compressible regions, CSG-type). Error: the
  real compressible liquid has negative compressibility between fractions; its effect on the widths of
  incompressible regions is **not known** (sign not known either). This is a modelling choice forced by
  the solver, not a physics approximation with a bound.
- **LC-T (T = 0 screening).** The sample is at 7.6 mK: kT/E_C = 5.8e-5 (2 T) … 2.9e-5 (8 T), while the
  smallest jump in the tables (3/7, 4/7) is Δ_μ ≥ 0.15 E_C. Thermal smearing of the filling map is
  therefore negligible inside the model (exp(−Δ_μ/2kT) < e^{−1000}).
- **LC1 (local Hall resistivity).** ρ_xy(r) = B/(n(r)e) = R_K/ν(r) at every point, sign reversed at
  −B. Exact for a translation-invariant patch (th-no-plateau) and therefore exact in pinned cells
  (ν = p/D gives R_K D/p) under H1 of dis-screening; in compressible regions it is the classical (and
  the mean-field composite-fermion, ρ_CF,xy + 2R_K = B/(ne)) value. Error: unknown in compressible
  regions where the local response is not local (see LC2).
- **LC2 (local loss in compressible regions).** ρ_xx(r) = r_c = 1/(n̄ e μ₀), field independent (Drude),
  with μ₀ the zero-field Born mobility of dis-donors-2 at the run's n_bg (35 × 10⁶ cm²/Vs at the
  calibrated n_bg, by construction). Not tuned to the trace. **Known to be outside IT1:** the zero-field
  transport mean free path is ħk_Fμ₀/e ≈ 180 µm (≫ tile), and the composite-fermion mean free path near
  ν = 1/2 is also ≫ the 250 nm disorder scale, so no local loss law is justified in compressible regions
  (th-inhomogeneous-transport IT1–IT2: "a clean gap or density map alone does not supply σ_xx(r)").
  The value enters R_xx roughly as r_c^ω (IT.7), so the error of R_xx is at least the error of r_c to
  that power, and unbounded.
- **LC3 (incompressible floor).** In cells with |ν − ν_k| ≤ 2 × 10⁻⁶ (the certified screening error is
  ≤ 10⁻⁶) the loss is ε·r_c with ε = 10⁻² (a positive floor required by IT3 / the FEM), rising linearly
  to r_c over a filling width 10⁻³ (a continuity regulator; the T > 0 declared filling tolerance of
  th-screening ⟨2⟩5). The physical floor at 7.6 mK is activated and far smaller; ε is varied (10⁻³)
  as a sensitivity.
- **LC4 (scale separation; xv-tr-local-b note 1).** The 4 µm × 4 µm tile is a representative periodic
  cell; `effective_tensor` homogenises it and the averaged (isotropised) tensor is used in a homogeneous
  van der Pauw square. Error: one tile realisation (no ensemble average); the tile anisotropy
  (ρ*_xx − ρ*_yy)/(ρ*_xx + ρ*_yy) is logged per field as a measure of the finite-tile error. A real
  piece is mm-sized; plateau-transition percolation of a 4 µm cell is not that of a mm piece
  (finite-size rounding of percolation thresholds). Not quantified.
- **LC5 (vdP square).** Square piece, ideal corner contacts with arm 0.01 W per edge (xv-tr-local-b
  note 2), A, B, C, D counterclockwise from bottom-left; R_xx = R_AB,DC at +B; R_xy =
  [R_AC,DB(B) − R_AC,DB(−B)]/2 (notes 3, 5). Sheet H_vdp_corner_contacts: the real contact positions and
  the R_xx configuration are not stated.

## Provenance table (every ingredient of the plotted trace)

Status words as in the dictionary. "Draft" = produced by a node that is not accepted; nothing below
is established.

| Ingredient | Value / source | Status |
|---|---|---|
| Material constants m*, ε, g* | `data/materials/gaas.toml` (gt-materials, accepted) | taken from the literature (with source there) |
| Electron density n | 1.01 × 10¹¹ cm⁻² (sheet, H25 Methods) | stated input |
| Well width w | 49 nm (sheet, H25 Methods); infinite square well, no self-consistent Hartree (H_envelope) | stated input + modelled envelope |
| Temperature | 7.6 mK (sheet); screening run at T = 0 (LC-T) | stated input; T = 0 modelled |
| Remote donors | total N_d = n = 1.01 × 10¹¹ cm⁻², one Poisson sheet at 256.595 nm from the well edge (sheet H_donor_sheet, H_spacer, H_donor_mirror central; uncorrelated, H_donor_statistics) | **modelled** (density and setback not stated for this sample) |
| Background impurity density n_bg | well 7.230 × 10¹² cm⁻³, AlGaAs 200 nm each side at 2 n_bg; **calibrated on μ(B=0), provisional (Born)** (cal-csathy-711, `runs/cal-csathy-711/born.json`, read before that node was draft); trace also at n_bg × {0.5, 1.25, 2}; ×1.25 represents the beyond-Born bias ×1.16–1.27 measured by xv-mobility (unreviewed) | **calibrated (provisional)** — μ(B=0) is no longer a check |
| Roughness | omitted (H_roughness_omitted) | modelled |
| Bare potential V_dis on the tile | dis-donors-2 `realise` (accepted code), 4 µm × 4 µm, 256², seed 1; one realisation | computed (one sample of the ensemble; no ensemble error bar) |
| Clean energy function μ(ν) | cl-gaps `steps` tables (commit of the tables: cl-gaps 5171e27 sidecar; jumps D·Δ_c from sphere ED, κ = 0 central, LL mixing only as a band); ± tables for the spread, linear in B between tabulated fields (LC0) | **draft** (cl-gaps unreviewed) |
| — hypothesis LC-S | "negative compressibility between fractions dropped; μ flat between jumps". The full tables have −dμ/dν ≈ 7–8.5 E_C, refused by dis-screening H4 on grids finer than ≈ 30 ℓ_B; the convex hull loses every fractional jump (cl-gaps), so no other convexification is used. Error unknown; ruling pending with the advisor. The coarse-grid single-field comparison with the full table was **not run** (stopped by the advisor) | modelled |
| — missing fractions | 4/9, 5/9, 6/11, 7/11, 4/5, 5/7 (no jump → no plateau possible); 7/11 at 6.59 T is a measured feature | absent |
| — ν = 1 jump | X₀₀ + E_Z, single spin flip: an **upper bound** (skyrmions not computed) | modelled |
| — ν = 2 jump | ħω_c − E_Z + X₀₀ − X₀₁, Hartree–Fock only | modelled |
| — spin | fully polarised for ν < 1; 1 < ν < 2 fractions are H-spin copies of the LLL fractions (spin-unpolarised 2/3, 4/3, 8/5 not considered) | modelled |
| Screening map ν(r) | dis-screening convex solver, T = 0, certified ‖δν‖₂ < 10⁻⁶ per field | **draft** (dis-screening round 2 pending) |
| Local conductivity law | LC1–LC3 of this node: ρ_xy = R_K/ν(r); ρ_xx = 1/(n̄eμ₀) in compressible cells; 10⁻²·that in pinned cells | **modelled** (no derivation; outside IT1 in compressible regions) |
| Homogenisation | xv-tr-local-b `effective_tensor` on the periodic tile, bilinear ν (LC4) | computed (accepted code); mesh error measured, current layers **unresolved** |
| Sample geometry / contacts | square, corner contacts, arm 0.01 W; R_xx = R_AB,DC; R_xy = odd part of R_AC,DB (sheet H_vdp_corner_contacts; LC5) | modelled (configuration not stated) |
| Measured trace | `data/samples/csathy-711/{rxx,rxy}.csv` (Fig1.xlsx of Zenodo 16236508) | used only for the plot |

## What was built

## Independent checks required by the brief

**SdH quantum lifetime — NOT POSSIBLE with this sample's data.** Predicted (dis-donors-2 Born,
T = 0 RPA, barrier depth 200 nm, at n_bg × {0.5, 1, 1.25, 2}): τ_q = 7.90, 7.78, 7.72, 7.55 ps
(remote donors alone 8.02 ps; background alone 516, 258, 207, 129 ps), so τ_q is set by the
*modelled* remote-donor sheet and is almost independent of the calibrated n_bg
(`runs/int-first-trace/potential/lifetimes.csv`). The measured trace starts at 2 T, where
ω_cτ_q ≈ 41 (Dingle factor exp(−π/ω_cτ_q) ≈ 0.93), i.e. deep in the quantum Hall regime (R_xx ≤ 0 Ω
at ν = 2); an SdH envelope needs B ≲ 0.3 T. The Zenodo record (Fig1–Fig4) has no other field range
(Fig. 2: 5.90–6.95 T; Figs. 3–4: Arrhenius data), and no source states τ_q for this sample
(sheet `quantum_lifetime_ps = "not stated"`). This check therefore cannot be made for T-A; it can for
T-B (chung-2021-n1.0, R_xx from 0 T). Also note dis-donors' τ_q is not converged in the barrier
depth (+3.5 % at 200 nm vs 3200 nm; sheet H_background_regions), and xv-mobility found τ_q Born vs
exact agreement to 0.1–2 %.

## How it was checked

## Results

## Results (central run: n_bg × 1, steps tables, 2.00–8.00 T every 0.02 T, 301 fields)

Figure: `runs/int-first-trace/figure/first_trace.{png,pdf}` (R_xy, R_xx over the measured trace;
pinned-area fractions; fraction list with 7/11; provenance). Maps: `maps.{png,pdf}`. Trace:
`runs/int-first-trace/trace/bg1.00_steps.csv` (+ `.json` sidecar). Numbers from
`src/int-first-trace/summarise.py` and `plateaus.py`.

**Fractions.** Present in the model (a cl-gaps jump in 2–8 T): 2, 5/3, 8/5, 11/7, 10/7, 7/5, 4/3, 1,
2/3, 3/5, 4/7 (> 1 only as H-spin copies of the LLL fractions). **Seen in the measured R_xy but absent
from the model: 7/11 (6.59 T)**, 4/5 (5.22 T), 5/9 (7.52 T), 6/11 (7.66 T) (and anything else without
clean numerics). The model cannot produce a plateau there: its energy function has no jump.

**R_xy plateau windows** (longest contiguous run with |R_xy·ν − 1| < 2 × 10⁻³; same criterion for
both):

| ν | measured (T) | width | Route A (T) | width | comment |
|---|---|---|---|---|---|
| 2 | 2.01–2.03 (trace starts at 2.00) | ≥ 0.02 | 2.06–2.12 | 0.06 | trace edge; not comparable |
| 5/3 | 2.47–2.57 | 0.10 | 2.48–2.54 | 0.06 | |
| 8/5 | 2.60–2.65 | 0.05 | 2.60–2.64 | 0.04 | |
| 11/7 | 2.66–2.68 | 0.03 | 2.66–2.70 | 0.04 | |
| 10/7 | 2.92–2.95 | 0.03 | 2.88–2.96 | 0.08 | |
| 7/5 | 2.98–3.03 | 0.05 | 2.98–3.04 | 0.06 | |
| 4/3 | 3.09–3.21 | 0.13 | 3.10–3.20 | 0.10 | |
| **1** | **3.45–5.01** | **1.56** | **4.12–4.26** | **0.14** | **11× too narrow — main failure** |
| 2/3 | 6.02–6.43 | 0.41 | 6.18–6.40 | 0.22 | ≈ ½ of measured |
| 3/5 | 6.86–7.11 | 0.25 | 6.86–7.10 | 0.24 | |
| 4/7 | 7.23–7.41 | 0.18 | 7.24–7.46 | 0.22 | |
| 7/11, 4/5, 5/9 | 0.05, 0.10, 0.12 | | — (no jump) | 0 | absent; a computed "window" at tolerance 10⁻² is the smooth curve crossing the value, not a plateau |

Plateau *positions* are not a test (they sit at ν̄ = p/D by construction, given the stated n). The
fractional widths agreeing within a factor ≈ 2 is **one realisation of a 4 µm tile, steps tables and
draft jumps**; with cl-gaps σ_total ≥ 30 % of Δ_c, LC-S and LC4 it is not evidence that Route A is
right. The plateau sets in where the pinned area of ν_k exceeds ≈ 0.5–0.6 of the tile (panel c),
i.e. at the percolation of the incompressible set, as the constant-Hall-offset argument
(test 4 of `test_chain.py`) requires.

**Why ν = 1 fails (hypothesis, not demonstrated).** In the model the ν = 1 plateau exists only while
the incompressible ν = 1 set percolates (4.10–4.26 T). The measured plateau extends from ν̄ = 1.21 to
0.83. This needs the compressible regions to stop dissipating and to carry the quantised Hall current,
which happens when their quasiparticles (or quasiholes) are localised by the disorder. The LDA
screening + local Drude-loss model has no localisation: every compressible cell conducts with
ρ_xx = r_c. Possible missing physics: localisation in the compressible islands; skyrmions and
the ν = 1 jump being an upper bound; the fractions 4/5, 5/7 and 6/5 between 1 and 2/3, where the
measured R_xy is structured. Not tested.

**R_xx.** Route A gives 157–169 Ω (median 163 Ω) at fully compressible fields and ≈ 100–270 Ω between
plateaus. The measured R_xx there is 10–4000 Ω and strongly structured (median 49 Ω over the same
fields; median log₁₀ ratio computed/measured = 0.13). Inside the computed plateaus R_xx falls to
0.01–0.04 Ω (the floor ε r_c × geometry). The order of magnitude between plateaus comes from the Hall
gradients, not from r_c: ρ*_xx/r_c ≈ 420, the gradient-dominated regime of IT.6/IT.7. The smoke tests
at 6.20/6.22 T gave ρ*_xx × 2.3 for r_c × 1000, so R_xx depends only weakly on the loss (ω ≈ 0.1).
**But every field is flagged R_xx UNRESOLVED** (note 4 of xv-tr-local-b): the tile current-layer
ratio is 1.3 × 10³–8.5 × 10³. The current layers have width r/|∇ρ_xy| ≲ 0.1 nm, far below the
15.6 nm mesh and below ℓ_B, so IT1 fails physically as well as numerically. Smoke checks at
6.20/6.22 T: mesh 256 → 512 changes ρ*_xx by +4 % and +0.3 %; pixel-constant instead of bilinear ν
changes it by a factor 3–30. The R_xx curve therefore depends on the field representation, and it is
not a result.

**Grid-scale structure in ν(r) (finding; `maps.png`).** The maps carry cell-to-cell
(15.6 nm ≈ 1.4 ℓ_B) salt-and-pepper fluctuations of ν on top of the smooth remote-donor landscape,
and ragged pixel-scale edges of the pinned sets. Their source is the in-well background term of the
bare potential: dis-donors' Gaussian synthesis of S_bg(q) has weight up to the grid Nyquist frequency
(rms 0.9 meV against 5.5 meV from the remote donors). Structure on the scale ℓ_B violates
dis-screening H1 (LDA), and it is the likely source of the large Hall gradients behind the
gradient-dominated R_xx between plateaus. **The computed R_xx between plateaus is therefore probably
set by sub-ℓ_B noise that the model cannot describe.** The n_bg × {0.5, 2} runs test this (the noise
amplitude scales as √n_bg). The physically motivated fix (an LDA coarse-graining of V_dis at ≈ ℓ_B,
or in-well impurities as explicit point charges treated beyond LDA) is not done.

**Classical limit.** At the 19 fully compressible fields (4.80–5.16 T, nothing pinned)
R_xy/(B/n̄e) − 1 = −2.88 × 10⁻³ at every field (constant ratio). Under steps tables (perfect
screening) n(r) is B-independent there, so the local Hall map scales with B and the homogenised
tile has an effective Hall density n_eff = 1.0029 n̄. Whether this 0.3 % is physics of the
inhomogeneous medium or a discretisation effect of the unresolved current layers is not settled; the
mesh-512 check (queued) will say. At these fields the *measured* trace sits on the ν = 1 plateau,
so it gives no classical comparison. The lowest field (2 T, ν̄ = 2.09) is not classical. Below 2 T
there are no cl-gaps tables and no measured data. The uniform-map tests reproduce B/(ne) to 10⁻¹²
(tile) and 3 × 10⁻⁴ (vdP, finite contacts).

**Numerical health.** Screening certified at every field (max distance bound 9.99 × 10⁻⁷). No cell is
at a table box end. Onsager σ*(−B) = σ*(B)ᵀ holds to 4 × 10⁻¹⁴. The vdP solves have ratio 0 and no
overshoot (the averaged medium is homogeneous). Tile anisotropy |ρ*_xx − ρ*_yy|/(sum) has median
0.011, but reaches 0.98 near plateau edges: the 4 µm tile is not self-averaging at percolation
(LC4).

## Unresolved / failed

- **R_xx unresolved at all 301 fields**; mesh, field-representation and loss-law dependence as
  above. The local Drude loss (LC2) is outside IT1 in compressible regions (mean free path ≫ tile).
- **ν = 1 plateau 11× too narrow; 7/11, 4/5, 5/9, 6/11 absent** (no clean energies).
- **Single tile, single seed**: no ensemble error bar; percolation of a 4 µm cell is not that of a
  mm piece.
- **SdH τ_q check impossible** for T-A (no low-field data); μ(B=0) is calibrated, not a check.
- Upstream: cl-gaps (draft, unreviewed), dis-screening (draft, round 2 pending), cal-csathy-711
  (provisional; node file empty when read), steps tables instead of the full energy function (LC-S).

## Handoff (kept current; 2026-12-07 13:40)

Done and checked: potentials (`runs/int-first-trace/potential/`), central screening scan
`bg1.00_steps` 2.00–8.00 T every 0.02 T (301 fields, all certified ‖δν‖₂ < 1e-6;
`runs/int-first-trace/screening/bg1.00_steps/stats.csv`; maps in `scratch/int-first-trace/maps/`),
tests 67 Julia + 12 Python pass. Running/queued heavy jobs (logs `runs/logs/heavy-<label>.log`):
`ift-tr-central` (transport of the central scan → `runs/int-first-trace/trace/bg1.00_steps.csv`),
`ift-screen-sens` (n_bg ×0.5/1.25/2 and steps± screening, 0.05 T), `ift-tr-checks` (pixel / ε=1e-3 /
r_c×1000 / mesh 512 on every 5th field). Not yet queued: transport of the sensitivity scans.
Resume commands (from the repo root):

    HEAVY_PRIO=5 bin/heavy ift-screen-bg1 4 6 -- julia --project=. -t 6 src/int-first-trace/run_screening.jl bg1.00_steps 1.00 steps 2.00 8.00 0.02
    HEAVY_PRIO=6 bin/heavy ift-screen-sens 4 6 -- src/int-first-trace/jobs_sens.sh
    HEAVY_PRIO=4 bin/heavy ift-tr-central 6 6 -- src/int-first-trace/jobs_transport.sh central
    HEAVY_PRIO=7 bin/heavy ift-tr-checks 10 6 -- src/int-first-trace/jobs_transport.sh checks
    HEAVY_PRIO=6 bin/heavy ift-tr-sens 6 6 -- src/int-first-trace/jobs_transport.sh sens     # after ift-screen-sens
    .venv/bin/python src/int-first-trace/plot.py          # figure from whatever traces exist
    .venv/bin/python src/int-first-trace/plateaus.py bg1.00_steps   # plateau windows vs measured
    bin/light -m 6 -- julia --project=. test/int-first-trace/runtests.jl
