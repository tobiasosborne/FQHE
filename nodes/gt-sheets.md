# gt-sheets — the four sample sheets under the strict rule, and one sheet schema

Status: **draft** (worker Sonnet 5.5; round-1 review by GPT-6.2 Sol: FIX NEEDED, four major issues; fixed below; round 2 pending and final). Depends on `gt-experiment-data` (accepted), `dis-donors` (draft, under revision by Muse), `gt-materials`.
Dates: 2026-12-07.

## Statement

Round-2 review of `gt-experiment` (major issue 3) found calculated values, trace metadata and an incorrect stack description inside the *input* sections of the sample sheets, and
`dis_donors.load_sheet` could not read them. This node delivers:

1. **One schema** (`data/samples/SCHEMA.md`, registry `src/gt-sheets/registry.toml`) and **two readers** (`src/gt-sheets/sheets.py`, `src/gt-sheets/Sheets.jl`) that return stated inputs, calculated values,
   trace metadata, modelled entries and context as separate objects and refuse to return a modelled value as an input. Modelled entries are either hypotheses or, as the advisor ruled for the background impurity density (NORTHSTAR.md, "Background impurities"), **calibrated** inputs (supported, **not populated**).
2. **The four `sheet.toml` files redone**: `[inputs.*]` holds only what the sample's own source states (stated single-layer thicknesses, units in the key names, exact source location per value; unknown inputs are the
   string `"not stated"`); calculated values, trace metadata and trace-derived values sit outside the inputs; every assumption the pipeline needs is a named hypothesis `H_*` in `[modelled]`
   with value or scan, reasoning, literature basis, error statement and a check.
3. **A common disorder specification and the `load_sheet` adapter** (`src/gt-sheets/disorder.py`): the mobility check and its consumer read paired background densities, slab extents, donor statistics and the donor reduction from the same sheet hypotheses.
4. **Mobility checks** of the disorder hypotheses against each sample's own stated mobility, run with the current `dis-donors` (imported read-only) and with an independent implementation of Chung 2022 Eqs. (1)–(4).
5. A per-sample provenance table (regenerated).

**Result at its true strength.**

* **The stage-1 mobility check FAILS for `csathy-711` (T-A) and `chung-2021-n1.0` (T-B)** with the literature background values and the finite-thickness model of dis-donors: predicted 17.6–26.0 × 10⁶ cm²/Vs against the stated 35 × 10⁶ (ratio 0.50–0.74, T-A) and 18.9–25.7 against 36 (0.53–0.71, T-B). Roughness is omitted and can only lower the prediction, so the omission is not the cause. Every combination of the scans is outside the 25% tolerance used here.
* **Pan is over-predicted by a factor 1.6–2.5** (16.3–24.8 vs the stated ~10 × 10⁶); the background values come from a different, later growth, so this mismatch is independent of Pan's mobility.
* **The agreement of the Chung 2022 formula with the stated mobilities is circular.** The same formula with the same literature densities gives 26.9–42.2 (T-A), 29.8–41.9 (T-B), 24.5–39.9 (Pan), and brackets the stated T-A and T-B values; but those densities (≃1×10¹³ cm⁻³, C21 Results; 1.25×10¹³ and 2.5×10¹³ cm⁻³, C22 Fig. 2 caption) were estimated from, or tuned to, mobilities of the same sample family with that formula (C21 Results: "we estimate that the residual impurity concentration … is ≃ 1×10¹³ /cm³"; C22 §V.1, p. 5: the background-impurity curves "coincide well with the experimental data at small n"). It is a consistency statement, not a validation.
* **No value is calibrated here.** The advisor's ruling is that the one number per sample (background impurity density) will later be calibrated on the stated zero-field mobility, after dis-donors is accepted and xv-mobility agrees; the mobility stops being a check for that sample then. This node only adds `kind = "calibrated"` support to the schema and both readers, tested with synthetic sheets; no sheet contains such an entry.
* T-C (`nakamura-2020`) states no density and no mobility: its density is a modelled hypothesis and no mobility check is possible.

## What was built

| Path | Content |
|---|---|
| `data/samples/SCHEMA.md` | the schema (rule, unknown-input convention, tables, layers, calculated, trace, hypotheses incl. `supplies`/`uses_calculated`/`params`, the `calibrated` kind, reader API, the disorder specification) |
| `src/gt-sheets/registry.toml` | closed registry of input keys, kinds, units and SI factors, layer fields (incl. `printed_total_nm`) and model quantities (read by both readers) |
| `src/gt-sheets/sheets.py` | Python reader and validator (`load`, `Sheet.input / input_si / get_si / input_record / layers / calculated / hypothesis / hypotheses_for / supplier_of / calibrated / provenance / dump`) |
| `src/gt-sheets/Sheets.jl` | Julia reader (same validation and API) for tr-local and int-first-trace |
| `src/gt-sheets/disorder.py` | `spec(sheet)`, `load_sheet(path_or_sheet, choices)`, `rates(model)`: the shared disorder specification and the adapter dis-donors can call (imports `dis_donors.py` read-only) |
| `src/gt-sheets/mobility_check.py` | zero-field mobility of the hypothesis scans, driven by `disorder.spec`; dis-donors and the C22 Eq. (1)–(4) formula; writes `scratch/gt-sheets/mobility_check.csv` |
| `src/gt-sheets/depth_cutoff.py` | convergence of the transport and quantum rates with the barrier depth; writes `scratch/gt-sheets/depth_cutoff.csv` |
| `src/gt-sheets/thin_limit_check.py` | normalisation check, reporting the finite-thickness and the barrier-depth differences separately |
| `src/gt-sheets/make_provenance.py` | emits the provenance tables below from the reader |
| `data/samples/{csathy-711,chung-2021-n1.0,pan-2003-n1.0,nakamura-2020}/sheet.toml` | the four sheets, schema v1 |
| `test/gt-sheets/test_sheets.py`, `test/gt-sheets/runtests.jl` | tests |
| `scratch/gt-sheets/` | CSV/log outputs, `provenance.md`, `patch_round2.py`, `patch_round2b.py` (the round-1 text edits of the sheets), renderings of Chung Fig. S3 and Nakamura Supp. Fig. 1 |

CSVs, converters and raw data of the samples were not touched; `data/samples/willett-1987/` (gt-iconic) was not touched and passes the validator (and is refused by the adapter as unsupported: it has no disorder hypotheses).

## How it was checked

All commands under `bin/light`.

1. **`bin/light -- .venv/bin/python -m pytest test/gt-sheets`**: 30 tests pass.
   * *Schema and reader (as in round 1):* four sheets parse; closed top-level tables, registry-only input keys, every core key present; every input a record with a defined source code and no hypothesis reference; layer rules; calculated values re-evaluated from their expressions; hypotheses with `value` xor `scan`, basis, error, check; modelled never returned as input; trace metadata equals the CSVs; Python and Julia readers produce identical canonical dumps on all four sheets (the dump now includes kind, `supplies`, `uses_calculated`, `params`, `calibrated_on`).
   * *Round-1 issue 1:* Pan's description contains no subband statement (it is in context); Nakamura's Si planes are `Si plane` entries between AlGaAs layers with no GaAs host layer, and the only GaAs layers are cap, three wells and substrate; the screening hypothesis is a labelled model choice whose error statement says the Fig. 3a offset sign cannot establish occupation; Chung's 4 × 4 mm and 640 °C are in context as typical values and are `"not stated"` inputs filled by no hypothesis; the superlattice has no `thickness_nm` and carries `printed_total_nm`.
   * *Round-1 issue 2:* `fills` is validated against paths marked `"not stated"`: refused are a stated layer stack (the reviewer's probe: Chung `H_donor_sheet.fills = ["structure.layers"]`), a stated scalar, an optional key the sheet does not list and an unregistered key; accepted is the same fills on a sheet whose layers are `"not stated"`. `supplies` / `uses_calculated` / `params` / unknown fields are validated; two entries cannot supply the same model quantity. Sheet-content tests: Csáthy `H_spacer` has `fills = []` and supplies only `donor_distance_from_well_edge_nm`; no hypothesis fills `structure.layers`; Csáthy's `H_vdp_corner_contacts` no longer fills `measurement.piece_size_mm`. Julia has its own rejection tests (339 assertions in total).
   * *Calibrated kind:* a synthetic sheet (Chung with its two background hypotheses replaced by a calibrated entry) is accepted by both readers and the adapter (provenance row status `calibrated`, "calibrated on mu(B=0)"); refused are a missing `calibrated_on`, a missing source, an unknown source code, a quantity that is not stated, a scan instead of a single value, an entry calibrated on the mobility but flagged independent of it, an entry checked against its own calibration, **any other entry checked against the calibrated quantity**, `calibrated_on` on a plain hypothesis, an unknown kind, an entry that supplies nothing and a second supplier of the same quantity. No real sheet is calibrated (tested).
   * *Round-1 issues 3 and 4 (adapter):* see "The `load_sheet` adapter".
2. **`bin/light -- julia --project=. test/gt-sheets/runtests.jl`**: 339 assertions pass.
3. **Mobility, depth-cutoff and thin-limit runs** (below); `dis_donors.py` (a draft that Muse edits during this round) working-copy sha256 `a59dfed7…` for the mobility and depth-cutoff runs, `c1228114…` for the final thin-limit run (round 1: `18ad65af…`); the central Csáthy value (21.0048 × 10⁶ cm²/Vs) is identical for all three versions, the scan must be re-run when dis-donors is accepted (repo HEAD fda22bf).
4. **Source reading.** Every input was read against the local source: Csáthy (`refs/hussain-2025-711-pnasnexus/paper.txt` Methods, Fig. 1 caption; `refs/huang-2024-sixflux-natcomm/paper.txt` Methods); Chung (`paper.txt` Fig. 3 caption, Methods; supplement Table S1 and Fig. S3, rendered and viewed); Pan (`paper.pdf` p. 1 right column for sample, density, mobility, ~7 Hz lock-in and "taken at T ∼ 35 mK"; the Fig. 1 caption is on arXiv PDF p. 4); Nakamura (`paper.txt` Methods and SI; Supp. Fig. 1 rendered and viewed again for this round: each Si δ-doping plane is a dashed line inside the AlGaAs, between the 65 nm and 45 nm layers at the top and between the 45 nm layer and the substrate at the bottom; no GaAs layer is drawn there; journal PDF Methods). C22 Eqs. (1)–(4) and the text around them (`refs/chung-2022-understanding-limits-2206.13902/paper.txt`, p. 4–5) for the pairs, slabs and the 200 nm statement.

## Changes after round 1

Round-1 review: `reviews/gt-sheets.md` (Sol, FIX NEEDED). Item by item:

**Major 1 — inputs beyond the source.**
* *Pan:* the single-subband statement ("A self-consistent calculation shows that at this density only one electrical subband is occupied …", arXiv p. 1, right column) is removed from `inputs.structure.description` and stays in `[context].subbands_published_calculation` (a published calculation, kept for sp-solver validation).
* *Nakamura:* the two Si planes are `delta_doping` entries with `material = "Si plane (dashed boundary inside the AlGaAs; no host layer drawn or labelled)"`; no GaAs host is implied. The lower plane's setback is now a calculated value (`delta_plane_bottom_to_primary_well_edge_nm` = 45 + 2 + 13 + 2 + 25 = 87 nm, equal to the upper one, tested). `H_screening_wells_empty` is rewritten as a **model choice** of the single-well model, not a reading of the source: the Methods state depletion near the Ohmic contacts so that there is no parallel conduction *between the contacts*; carriers in the screening wells away from the gates could still screen the primary well without any such path; and the sign of the Fig. 3a offset (1.9% above 3h/e²) cannot establish screening-well occupation. The context caveat is reworded likewise. `H_donor_sheet`'s reasoning refers to this choice.
* *Chung:* 4 × 4 mm (C21 Methods, Transport measurements: "a typical size of 4 mm×4 mm") and 640 °C (C21 Methods, Sample preparation: "typically T ≃ 640 °C") are labelled **typical** in `[context]` (`typical_sample_size`, `typical_growth_temperature`); `measurement.piece_size_mm` and `structure.growth_substrate_temperature_C` are `"not stated"`; no hypothesis fills them (the pipeline needs neither); the square shape stated collectively for the samples stays an input with a note. The SI accessor now returns `None` for both; the tests that asserted the old behaviour (Python and Julia) are replaced.
* Provenance tables regenerated.

**Major 2 — hypotheses that shadow stated data.**
* The reader refuses a `fills` path that is not marked `"not stated"` (stated scalars, a stated layer stack, absent optional keys, unregistered keys), in Python and Julia, with rejection tests in both. The reviewer's probe (Chung, `fills = ["structure.layers"]`) is refused.
* Entries describe only what they supply. New optional fields `supplies` (a closed registry of model quantities with no input key) and `uses_calculated`. Csáthy `H_spacer`: `fills = []`, `supplies = ["donor_distance_from_well_edge_nm"]`; its statement says it supplies one distance, not a stack. Csáthy `H_vdp_corner_contacts`: `measurement.piece_size_mm` removed from `fills` (size is not supplied). The spacer hypotheses of Chung/Nakamura (calculated distance) and Pan (scan, interprets the stated ~2200 Å) supply the same model quantity.

**Major 3 — mobility scan.**
* The scan reads **everything** from the sheets through `disorder.spec`: donor-sheet scan, spacer scan or calculated distance, **the background pairs from `H_background_GaAs` / `H_background_AlGaAs`**, the barrier depth. `BG_LOW`/`BG_HIGH` and the 200 nm are gone from the script (tested: changing a sheet hypothesis changes the regions the consumer builds).
* New named hypotheses in all four sheets: **`H_background_regions`** (GaAs density in the well slab (0, w); AlGaAs density in 200 nm slabs on each side; pairing by scan index), **`H_donor_statistics`** (uncorrelated donors and impurities) and **`H_donor_mirror`** (two planes → one effective sheet carrying total N_d at d_s; valid for a symmetric envelope with equal setbacks and equal N_d/2 on independent planes; the mirror algebra and its failure for unequal setbacks are tested numerically).
* Spacer sensitivity at Csáthy, honestly: d_s 217.395 → 259.395 nm raises the dis-donors prediction by 3–4% at N_d = n (low pair 24.99 → 25.97, high pair 20.39 → 21.04 × 10⁶) but **by 10.4% at N_d = 3.0×10¹¹ cm⁻²** (low pair 20.97 → 23.15; high pair +8.6%: 17.63 → 19.15), where the remote share of the transport rate reaches 24.2% (13.6–24.2% over d_s). The earlier "≤ 4%" and "< 10%" claims held only at N_d = n and are replaced in the sheet by these figures. The measured mobility still excludes every Csáthy combination at 25% tolerance.
* Depth cutoff (below): transport is converged by 200 nm; the quantum lifetime is **not**, and is qualified separately.
* The node states plainly (top of this file) that the check fails for csathy-711 and chung-2021-n1.0, that Pan is over-predicted ×1.6–2.5 and that the Chung-formula agreement is circular.

**Major 4 — `load_sheet`.** The proposal is now working code (`src/gt-sheets/disorder.py`), not a patch to dis-donors (see below): validated against the sheet's declared scans; provenance and the actual background regions carried; unsupported samples and choices rejected; Nakamura's density, temperature and the 87 nm distance mapped; tested for a full remote-plus-background rate against `dis_donors.py` imported read-only.

**Minor items.** Pan's ~7 Hz lock-in is cited at p. 1, right column; the ~35 mK condition at p. 1, right column with the Fig. 1 caption (arXiv p. 4) and plot label. Chung's "~1,100 nm" for the whole superlattice is now `printed_total_nm` (`thickness_nm` always means one layer; the period 10 nm + 1.4 nm × 100 is the stated structure). The thin-limit comparison now reports the two differences separately (finite thickness; barrier depth 200 nm → 3200 nm).

## Results

### What moved out of the input sections (round-2 issue 3 of gt-experiment)

| old location | old content | now |
|---|---|---|
| Nakamura `[structure]` | `delta_doping_to_primary_well_edge_nm = 87` (45 + 2 + 13 + 2 + 25) | `calculated.delta_plane_to_primary_well_edge_nm` (expression over stated layers), `…_centre_nm = 102`, and the lower-plane value 87; the stated 48 nm setback stays an input beside its calculated 48.5 |
| Chung `[structure]` | `barrier_thickness_sum_nm = 256`, `doping_layer_centre_from_well_edge_nm = 259.395` | `calculated.barrier_thickness_sum_nm`, `donor_layer_centre_from_well_edge_nm` (= 256 + 1.98 + 2.83/2), `well_centre_to_donor_layer_centre_nm = 284.395`, each with its reference plane |
| Nakamura `[measurement]` | `other_ranges_T`, `low_field_data`, `Rxy_sign`, `B_range_T` | `[trace.*]` (one section per CSV with B range and point count; `trace.coverage`) |
| Csáthy `[measurement]` | `B_range_T`, `Rxy_sign`, `thermal_cycles` (with the 7/11 matched-point fields) | `[trace.rxx]`, `[trace.rxy]`, `[trace.derived_checks]` |
| Chung, Pan `[measurement]` | `B_range_T`, `Rxy` remarks | `[trace.*]` |
| `[source_notes]`, `[validation_references]` | other samples' values, published calculations, mobility-based impurity estimates, trace-derived checks | `[context]` (never used) and `[trace.derived_checks]` |
| Csáthy `[structure]` | C21-series barrier/spacer/doping/cap/growth temperature as `"not stated"` text carrying values | `"not stated"` only; the C21-row values enter *only* through the hypothesis `H_spacer` (a distance), with the 1.15 / 1.00 rows and the interpolation shown |
| round 1 → 2: Pan, Chung, Nakamura | Pan's subband occupancy; Chung's typical 4 × 4 mm and 640 °C; Nakamura's GaAs:Si host layers | context (Pan, Chung); Si planes without host layer (Nakamura) |

### Nakamura stack

ED Fig. 1 (Supp. Fig. 1 of arXiv v1, rendered and read): 10 nm GaAs cap; **65 nm** Al₀.₃₆Ga₀.₆₄As; **Si δ plane** (a dashed line); **45 nm** AlGaAs; 2 nm AlAs; 13 nm GaAs (top screening well); 2 nm AlAs; 25 nm AlGaAs; 30 nm GaAs (primary);
25 nm AlGaAs; 2 nm AlAs; 13 nm GaAs (bottom screening well); 2 nm AlAs; **45 nm** AlGaAs; **Si δ plane** (a dashed line); substrate (no thickness labelled below the lower plane). The planes carry no host layer, no thickness and no assumed material beyond "Si plane".
The sheet stores these as layers. The published Methods (journal p. 7; arXiv v1 Methods step (6) says the same for the bottom well) state that gates deplete the screening layers **in the vicinity of the Ohmic contacts**, so that transport between the contacts is probed in the main well without parallel conduction.
That sentence is an *input* (`structure.bulk_parallel_conduction_statement`) with the qualifier that it concerns the contact vicinity. Carriers in the screening wells away from the gates could screen the primary well without being a parallel path between the contacts, and the Hall-plateau offset sign of Fig. 3a (1.9% above 3h/e²) cannot decide whether the wells are occupied; the single-well model therefore takes them as empty as a **model choice** (`H_screening_wells_empty`, check "pending"), carried with every Nakamura model. The journal main text's "d = 85 nm" donor–2DES distance is in `[context]` with its unspecified reference plane next to the calculated 87 nm (well edge, both planes) and 102 nm (well centre).

### Modelled entries per sample (what the pipeline needs and the sheets do not state)

All numbers are values in the sheets; "mobility check" is the zero-field Born mobility of the same model against the sample's own stated mobility (never used to choose a value).

| entry | csathy-711 (T-A) | chung-2021-n1.0 (T-B) | nakamura-2020 (T-C) | pan-2003-n1.0 |
|---|---|---|---|---|
| `H_envelope` | infinite square well, 49 nm (E₁ = 2.3 meV, E_F = 3.6 meV) | square well 50 nm (2.2, 3.6 meV) | square well 30 nm (E₁ = 6.2, E_F = 2.5 meV) | square well 50 nm |
| `H_donor_sheet` (total N_d, both sides) | scan 1.01e11, 3.0e11 cm⁻² | scan 1.0e11, 3.0e11 | 0.7e11 (= H_density) | scan 1.0e11, 3.0e11 |
| donor distance (`supplies` it) | `H_spacer` scan 217.395, 256.595, 259.395 nm (C21-SI Table S1 rows + 3.395 nm stack; a distance only, no stack) | `H_donor_plane`: **calculated** 259.395 nm | `H_donor_plane`: **calculated** 87 nm (edge, both planes) | `H_spacer_plane` scan 195, 220 nm (reference plane of the stated ~2200 Å not stated) |
| `H_background_GaAs` / `_AlGaAs` (paired by index) | pairs (1.0e13, 2.0e13), (1.25e13, 2.5e13) cm⁻³ | same | same (different MBE facility: no source for the transfer) | same (a later series) |
| `H_background_regions` | well slab; AlGaAs slabs 200 nm both sides | same | same | same |
| `H_donor_statistics`, `H_donor_mirror` | uncorrelated; single effective sheet (equal setbacks **not stated** for this device) | same (lower side "same symbols" in Fig. S3) | same (setbacks equal by calculation; equal N_d/2 assumed) | same (one distance stated for both sides) |
| `H_density` | stated | stated | **0.7e11 cm⁻²** (the source's own simulation assumption; not the trace-derived 0.718e11) | stated |
| `H_temperature` | stated (7.6 mK) | stated (30 mK) | scan 10–22 mK | stated (35 mK) |
| `H_roughness_omitted` | omitted | omitted | omitted | omitted |
| geometry | `H_vdp_corner_contacts` (fills shape, contacts, trace configuration; **not** the size) | `H_vdp_corner_contacts` (fills contacts, trace configuration) | `H_geometry` | `H_geometry` |
| `H_screening_wells_empty` | — | — | model choice, open | — |

### The mobility check

`src/gt-sheets/mobility_check.py`. Inputs through the reader; **all scan values, background pairs and the barrier depth from the sheets through `disorder.spec`**; T = 0 Born approximation, RPA screening, roughness omitted, materials `data/materials/gaas.toml`.
Two implementations: **dis-donors** (finite-thickness square-well envelope; remote sheet, well slab and the 200 nm barrier slabs on both sides as separate terms; `dis_donors.py` working copy sha256 `a59dfed7…` (a draft under revision)) and the **C22 formula** (Eqs. (1)–(4), zero-thickness layer, infinite barrier, written independently from the paper).
The reference *unit* is 10⁶ cm²/Vs. Pairs: low (1.0e13, 2.0e13), high (1.25e13, 2.5e13) cm⁻³. Full table: `scratch/gt-sheets/mobility_check.csv` (24 rows).

| sample | d_s (nm) | N_d (cm⁻²) | pair (GaAs, AlGaAs) | stated μ | dis-donors μ | remote-only | background-only | remote share | τ_q (ps) | C22 μ |
|---|---|---|---|---|---|---|---|---|---|---|
| csathy-711 | 217.395 | 1.01e+11 | low (1e+13, 2e+13) | 35 | 25.0 | 257 | 27.7 | 9.7% | 6.63 | 40.0 |
| csathy-711 | 217.395 | 1.01e+11 | high (1.25e+13, 2.5e+13) | 35 | 20.4 | 257 | 22.1 | 7.9% | 6.58 | 32.9 |
| csathy-711 | 217.395 | 3e+11 | low (1e+13, 2e+13) | 35 | 21.0 | 87 | 27.7 | 24.2% | 2.29 | 31.5 |
| csathy-711 | 217.395 | 3e+11 | high (1.25e+13, 2.5e+13) | 35 | 17.6 | 87 | 22.1 | 20.4% | 2.28 | 26.9 |
| csathy-711 | 256.595 | 1.01e+11 | low (1e+13, 2e+13) | 35 | 25.9 | 407 | 27.7 | 6.4% | 7.69 | 42.1 |
| csathy-711 | 256.595 | 1.01e+11 | high (1.25e+13, 2.5e+13) | 35 | 21.0 | 407 | 22.1 | 5.2% | 7.61 | 34.3 |
| csathy-711 | 256.595 | 3e+11 | low (1e+13, 2e+13) | 35 | 23.0 | 137 | 27.7 | 16.8% | 2.66 | 35.6 |
| csathy-711 | 256.595 | 3e+11 | high (1.25e+13, 2.5e+13) | 35 | 19.1 | 137 | 22.1 | 13.9% | 2.65 | 29.9 |
| csathy-711 | 259.395 | 1.01e+11 | low (1e+13, 2e+13) | 35 | 26.0 | 419 | 27.7 | 6.2% | 7.76 | 42.2 |
| csathy-711 | 259.395 | 1.01e+11 | high (1.25e+13, 2.5e+13) | 35 | 21.0 | 419 | 22.1 | 5.0% | 7.68 | 34.4 |
| csathy-711 | 259.395 | 3e+11 | low (1e+13, 2e+13) | 35 | 23.1 | 141 | 27.7 | 16.4% | 2.69 | 35.8 |
| csathy-711 | 259.395 | 3e+11 | high (1.25e+13, 2.5e+13) | 35 | 19.1 | 141 | 22.1 | 13.6% | 2.68 | 30.0 |
| chung-2021-n1.0 | 259.395 | 1e+11 | low (1e+13, 2e+13) | 36 | 25.7 | 419 | 27.4 | 6.1% | 7.81 | 41.9 |
| chung-2021-n1.0 | 259.395 | 1e+11 | high (1.25e+13, 2.5e+13) | 36 | 20.8 | 419 | 21.9 | 5.0% | 7.72 | 34.2 |
| chung-2021-n1.0 | 259.395 | 3e+11 | low (1e+13, 2e+13) | 36 | 22.9 | 140 | 27.4 | 16.4% | 2.68 | 35.5 |
| chung-2021-n1.0 | 259.395 | 3e+11 | high (1.25e+13, 2.5e+13) | 36 | 18.9 | 140 | 21.9 | 13.6% | 2.67 | 29.8 |
| pan-2003-n1.0 | 195 | 1e+11 | low (1e+13, 2e+13) | 10 | 24.0 | 191 | 27.4 | 12.6% | 6.06 | 38.0 |
| pan-2003-n1.0 | 195 | 1e+11 | high (1.25e+13, 2.5e+13) | 10 | 19.7 | 191 | 21.9 | 10.3% | 6.01 | 31.5 |
| pan-2003-n1.0 | 195 | 3e+11 | low (1e+13, 2e+13) | 10 | 19.1 | 64 | 27.4 | 30.1% | 2.07 | 28.2 |
| pan-2003-n1.0 | 195 | 3e+11 | high (1.25e+13, 2.5e+13) | 10 | 16.3 | 64 | 21.9 | 25.6% | 2.06 | 24.5 |
| pan-2003-n1.0 | 220 | 1e+11 | low (1e+13, 2e+13) | 10 | 24.8 | 265 | 27.4 | 9.4% | 6.74 | 39.9 |
| pan-2003-n1.0 | 220 | 1e+11 | high (1.25e+13, 2.5e+13) | 10 | 20.2 | 265 | 21.9 | 7.6% | 6.68 | 32.8 |
| pan-2003-n1.0 | 220 | 3e+11 | low (1e+13, 2e+13) | 10 | 20.9 | 88 | 27.4 | 23.7% | 2.30 | 31.5 |
| pan-2003-n1.0 | 220 | 3e+11 | high (1.25e+13, 2.5e+13) | 10 | 17.6 | 88 | 21.9 | 19.9% | 2.30 | 26.9 |

Ranges over each whole scan: Csáthy dis-donors 17.6–26.0 (stated 35; ratio 0.50–0.74), C22 formula 26.9–42.2; Chung dis-donors 18.9–25.7 (stated 36; 0.53–0.71), C22 29.8–41.9; Pan dis-donors 16.3–24.8 (stated 10; **1.63–2.48**), C22 24.5–39.9.

What this says, plainly:

* **T-A and T-B: the check fails with dis-donors.** No scan value comes within 25% of the stated mobility (closest ratio 0.74 for Csáthy, 0.71 for Chung); roughness is omitted and can only lower μ further, so the omission is not the cause. The mobility is dominated by the **background** term (background-only 22–28 vs remote-only 87–419 × 10⁶).
* **The donor hypotheses are weakly tested, not untested.** The remote share of the transport rate is 5–10% (Csáthy, Chung) and 8–13% (Pan) at N_d = n, but 14–24% (Csáthy), 14–16% (Chung) and 20–30% (Pan) at N_d = 3.0×10¹¹ cm⁻². At Csáthy, d_s changes the prediction by 3–4% (N_d = n) and by 10.4% (N_d = 3.0e11); N_d changes it by up to 16%. Because the whole scan fails, the mobility cannot select or exclude a donor value; it does not show that the donor values are unimportant.
* **The C22 thin-layer formula brackets the stated mobilities** (26.9–42.2 vs 35; 29.8–41.9 vs 36; the single combination d_s = 256.6, N_d = n, high pair gives 34.3 vs 35). **This agreement is circular**: the background densities were estimated from, or tuned to, mobilities of the same sample family with that formula (see the top of this file), so they are formula-dependent. Used in a finite-thickness model they give a different mobility.
* **The finite-thickness effect is large at w = 50 nm** and is the main difference between the two columns: at w = 0.5, 2, 10, 50 nm the dis-donors / C22 ratios are 0.999/0.973, 0.995/0.934, 0.978/0.782, 0.899/0.595 (remote/background), at the *same* 200 nm barrier depth. The depth cutoff (200 nm slabs vs an effectively infinite barrier) is a separate, much smaller difference: 0.06% in the background mobility (0.9994, thin-limit output below). The neglected Hartree potential (E₁ ≈ E_F) is not in either column.
* **Diagnostic, not an input.** The GaAs background density (AlGaAs scaled with it) that would reproduce the stated mobility at the central donor hypothesis was 7.2e12 cm⁻³ (Csáthy) and 7.0e12 cm⁻³ (Chung) in dis-donors in round 1 (not recomputed; the advisor's ruling now provides for a calibration of this kind later, after dis-donors is accepted and xv-mobility agrees).
* **Pan:** dis-donors *over*-predicts μ by a factor 1.6–2.5 (stated ~10). The C22 values are from a later series, so this mismatch is independent of Pan's mobility: the model with this background misses 40–60% of the rate for this 2003 sample (a more disordered growth is plausible, but no source quantifies it, so no larger background is adopted). Pan has no target role.
* **T-C:** no density and no mobility are stated; there is no mobility check. `H_density = 0.7e11` puts ν = 1/3 at 3nh/e = 8.685 T, at the **lower edge** of the measured low-R_xx window (8.673–9.152 T; longest contiguous run 8.697–9.147 T); the trace-derived density 0.718e11 is a check of that value and is deliberately not used.

### Depth cutoff of the background slabs (`H_background_regions`)

C22 §V.1, p. 5 (after Eq. (3)) treats the barrier as infinite and states that contributions from layers with z ≳ 200 nm "have minimal impact on the scattering rate": a statement about the scattering rate that enters the transport mobility (μ = eτ/m*). It gives no test for the quantum lifetime. `src/gt-sheets/depth_cutoff.py` (`scratch/gt-sheets/depth_cutoff.csv`; central hypotheses, high pair, N_d = n; slabs in 200 nm segments on both sides):

| sample | barrier depth (nm) | μ (10⁶ cm²/Vs) | τ_q (ps) | μ rel. to 3200 nm | τ_q rel. to 3200 nm |
|---|---|---|---|---|---|
| csathy-711 | 100 | 21.0376 | 7.670 | +0.212% | +4.31% |
| csathy-711 | 200 | 21.0048 | 7.609 | +0.056% | +3.48% |
| csathy-711 | 400 | 20.9963 | 7.546 | +0.015% | +2.62% |
| csathy-711 | 800 | 20.9940 | 7.481 | +0.004% | +1.74% |
| csathy-711 | 1600 | 20.9933 | 7.417 | +0.001% | +0.87% |
| csathy-711 | 3200 | 20.9932 | 7.353 | +0.000% | +0.00% |
| chung-2021-n1.0 | 100 | 20.8576 | 7.787 | +0.211% | +4.39% |
| chung-2021-n1.0 | 200 | 20.8254 | 7.724 | +0.056% | +3.55% |
| chung-2021-n1.0 | 400 | 20.8169 | 7.658 | +0.015% | +2.67% |
| chung-2021-n1.0 | 800 | 20.8146 | 7.592 | +0.004% | +1.78% |
| chung-2021-n1.0 | 1600 | 20.8139 | 7.525 | +0.001% | +0.89% |
| chung-2021-n1.0 | 3200 | 20.8138 | 7.459 | +0.000% | +0.00% |
| pan-2003-n1.0 | 100 | 20.2735 | 6.730 | +0.205% | +3.79% |
| pan-2003-n1.0 | 200 | 20.2430 | 6.683 | +0.054% | +3.07% |
| pan-2003-n1.0 | 400 | 20.2350 | 6.634 | +0.015% | +2.31% |
| pan-2003-n1.0 | 800 | 20.2328 | 6.583 | +0.004% | +1.54% |
| pan-2003-n1.0 | 1600 | 20.2322 | 6.533 | +0.001% | +0.77% |
| pan-2003-n1.0 | 3200 | 20.2320 | 6.484 | +0.000% | +0.00% |

* **Transport:** μ(200 nm) is within 0.06% of μ(3200 nm) for all three samples: C22's statement holds for this model (and matches the reviewer's independent value, 21.001 → 20.989 × 10⁶ at Csáthy).
* **Quantum lifetime: not converged.** τ_q(200 nm) is 3.1–3.6% above τ_q(3200 nm) and each doubling of the depth lowers it by a further ≈0.9% (the small-q quantum rate grows logarithmically with the barrier depth). A τ_q from this model is only meaningful together with its barrier depth; the 200 nm cutoff is a transport cutoff and `H_background_regions` says so in its error statement and check (status `fail` for τ_q, converged for μ).

### Thin-limit normalisation check

`src/gt-sheets/thin_limit_check.py`, Csáthy-like numbers (n = 1.0e11, d_s = 259.395 nm, N_d = n, high pair):

```
dis_donors.py sha256 c12281149f80c7275f31e01c029f41dc9a12310df0085581f753949aefdabfc6
w=  0.5 nm  dis-donors(200 nm): remote   355.58 bg   18.99 e6 | dis-donors(3200 nm) bg   18.98 | C22: remote   355.98 bg   19.52 e6 | (i) thickness, 200 nm: remote 0.999 bg 0.973 | (ii) depth 200->3200: bg 0.9994, total 0.9994
w=  2.0 nm  dis-donors(200 nm): remote   357.40 bg   19.73 e6 | dis-donors(3200 nm) bg   19.72 | C22: remote   359.02 bg   21.12 e6 | (i) thickness, 200 nm: remote 0.995 bg 0.934 | (ii) depth 200->3200: bg 0.9994, total 0.9994
w= 10.0 nm  dis-donors(200 nm): remote   367.22 bg   22.06 e6 | dis-donors(3200 nm) bg   22.04 | C22: remote   375.53 bg   28.20 e6 | (i) thickness, 200 nm: remote 0.978 bg 0.782 | (ii) depth 200->3200: bg 0.9993, total 0.9994
w= 50.0 nm  dis-donors(200 nm): remote   418.66 bg   21.92 e6 | dis-donors(3200 nm) bg   21.90 | C22: remote   465.69 bg   36.85 e6 | (i) thickness, 200 nm: remote 0.899 bg 0.595 | (ii) depth 200->3200: bg 0.9994, total 0.9994
```

(i) is the finite-thickness difference at equal (200 nm) barrier depth; (ii) the barrier-depth difference. The normalisation agrees with C22 in the thin limit to 0.1% (remote) and 3% (background); the 40% gap at w = 50 nm is finite-thickness physics, with the depth cutoff contributing 0.06%.

### The `load_sheet` adapter (`src/gt-sheets/disorder.py`)

dis-donors' real-sheet branch of `load_sheet` reads top-level `[electrons]`, `[structure]`, `[measurement]` that no longer exist in schema v1 (calling it on a v1 sheet raises `KeyError('n_m2')`, as the reviewer found); it must go through the reader. The adapter is a function dis-donors can call later; `src/dis-donors/` is not edited by this node.

```python
import sys; sys.path.insert(0, "src/gt-sheets"); import disorder
spec  = disorder.spec(sheet)           # declared scans, calculated distance, background pairs, slab depth, donor statistics ... (UnsupportedSample if the sheet lacks any)
model = disorder.load_sheet(path, {"H_donor_sheet": 1.01e11, "H_spacer": 256.595,
                                   "H_background_GaAs": 1.25e13, "H_background_AlGaAs": 2.5e13})   # "central" is accepted explicitly
model.sheet         # dis_donors.Sheet (SI); n_bg = bg_slab = None because a Sheet has ONE slab
model.bg_regions    # [(label, n_m3, z0_m, z1_m)]: well slab (0, w) and the AlGaAs slabs (-200 nm, 0), (w, w+200 nm)
model.provenance    # per quantity: stated | calculated | hypothesis | calibrated, with the source
disorder.rates(model)  # total/remote/background mu, tau_q, through dis_donors.lifetimes / S_remote / S_bg (all regions)
```

* **Validation against the sheet:** a choice names a hypothesis of the sheet and must be one of its declared scan values (or `"central"`); a 1 nm Csáthy spacer, 500 cm⁻² donors, a background value outside the scan, GaAs and AlGaAs values from different pairs, a missing choice, an undefined hypothesis name, a non-choosable one (`H_envelope`) and a calculated distance replaced by a different value (Chung: 217.395 for 259.395) are all refused (`ChoiceError`), as is the Nakamura temperature 300 mK and density 1e11 (tests).
* **Provenance and regions carried:** every quantity records stated / calculated / hypothesis / calibrated and its source; the model keeps the actual regions; `assumptions` lists the hypotheses that remain in force (`H_envelope`, `H_roughness_omitted`, `H_background_regions`, `H_donor_statistics`, `H_donor_mirror`, the chosen suppliers, and `H_screening_wells_empty` for Nakamura). Changing a sheet hypothesis (depth 200 → 400 nm, a scan value, the pairing) changes the regions the consumer builds (tests).
* **Unsupported samples and choices are rejected explicitly:** `UnsupportedSample` for `willett-1987` (no disorder hypotheses), for donor statistics other than `uncorrelated`, an unknown pairing, unequal paired scans, a roughness hypothesis other than `omitted`, a missing mirror reduction, and a calibrated entry without `params.barrier_over_well`.
* **Nakamura:** density from `H_density`, temperature from `H_temperature`, N_d from `H_donor_sheet` (explicit choices), the distance 87 nm from `calculated.delta_plane_to_primary_well_edge_nm` through `H_donor_plane`; d = 102 nm (well centre) is refused as a different reference plane.
* **Calibrated entries:** if a sheet carries one that supplies the background densities, the adapter uses it (GaAs region = value, AlGaAs = value × `params.barrier_over_well`), records status `calibrated` with its label and refuses scan choices for what it supplies (tested on a synthetic sheet; none is populated).
* **Full remote-plus-background path against dis-donors:** `test_full_remote_plus_background_path_matches_dis_donors_direct` rebuilds the total from direct `dis_donors.lifetimes(S_remote / S_bg)` calls on the model's regions and matches `rates()` to 1e-9 (mobility and τ_q), for the central Csáthy case (21.0 × 10⁶). The linear-rate shortcut that `rates()` uses by default is checked against the direct evaluation.
* **Mirror reduction:** `test_mirror_reduction_is_exact_only_for_equal_setbacks` compares two thin planes of N_d/2 at −d_s and w + d_s with one effective sheet (equal within 0.2%), and shows a 20%/−20% setback asymmetry changes the rate by more than 3%: the reduction is valid for a symmetric envelope, equal setbacks and independent planes, as stated in `H_donor_mirror`.
* **Notes for the dis-donors fixer:** (i) a v1 sheet has no `[roughness]` table, so roughness is absent and `lifetimes` totals are incomplete by `H_roughness_omitted`; (ii) `Sheet` has one `n_bg` and one `bg_slab`, while the sheet's model has three regions (well + two barriers): a `bg_regions = [(n_m3, z0, z1), …]` field would remove the adapter's workaround (a Sheet copy per region); (iii) dis-donors uses T = 0 screening, `temperature_K` is carried for tr-local; (iv) `measured_mu_cm2Vs` must stay a comparison only (and is not a check at all for a sample whose background is calibrated on it).

### Provenance tables (one per sample; every field → source location or hypothesis)

Generated by `src/gt-sheets/make_provenance.py` from the reader (round 2: regenerated after the fixes). Status words follow `dictionary.tex` (*taken from the literature*, *modelled*) plus *calculated* (arithmetic on stated layers, expression in the sheet), *not stated*, *trace metadata* and, where an entry of kind `calibrated` exists, *calibrated on μ(B=0)* (none exists yet).
Sources: H25 Hussain et al. 2025; H24 Huang et al. 2024; C21 / C21-SI Chung et al. 2021 and supplement; C22 Chung et al. 2022; N20 / N20-SI / N20J Nakamura et al. 2020 (arXiv v1, its SI, journal PDF); P03 Pan et al. 2003. Locations are in each sheet's `[sources]`.

#### csathy-711

| field | value (unit) | status | source location or hypothesis |
|---|---|---|---|
| `inputs.electrons.n_per_cm2` | 1.01e+11 (cm^-2) | taken from the literature | H25 Methods, first paragraph: 'a density of 1.01 x 10^11 /cm^2'; H24 p. 1 (introduction), same value |
| `inputs.electrons.mobility_cm2_per_Vs` | 3.5e+07 (cm^2/Vs) | taken from the literature | H25 Methods, first paragraph: 'low-temperature mobility 35 x 10^6 cm^2/Vs'; H24 p. 1, same value |
| `inputs.structure.description` | single GaAs quantum well; nothing else about the layer structure is... | taken from the literature | H25 Methods, first paragraph ('confined to a 49 nm wide quantum well'); H24 p. 1 |
| `inputs.structure.well_width_nm` | 49 (nm) | taken from the literature | H25 Methods, first paragraph; H24 p. 1 |
| `inputs.measurement.temperature_mK` | 7.6 (mK) | taken from the literature | H25 Fig. 1 caption and Results ('Data were taken at 7.6 mK'; He-3 immersion cell) |
| `inputs.measurement.wiring` | van der Pauw geometry | taken from the literature | H24 Methods, first paragraph |
| `inputs.measurement.illumination` | none: 'our sample was cooled in dark' | taken from the literature | H24 Methods, first paragraph |
| `inputs.measurement.excitation_current_nA` | 3 (nA) | taken from the literature | H25 Methods, first paragraph; H24 Methods, first paragraph |
| `inputs.measurement.excitation_frequency_Hz` | 13 (Hz) | taken from the literature | H25 Methods, first paragraph; H24 Methods, first paragraph |
| `inputs.electrons.mobility_temperature_K` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.electrons.quantum_lifetime_ps` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.contact_configuration_of_traces` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.measurement.contacts` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.measurement.hall_bar_length_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_width_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.piece_shape` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.measurement.piece_size_mm` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.structure.background_impurity_density_per_cm3` | not stated | not stated | the source does not state it; supplied only by: `H_background_GaAs`, `H_background_AlGaAs` |
| `inputs.structure.donor_sheet_density_per_cm2` | not stated | not stated | the source does not state it; supplied only by: `H_donor_sheet` |
| `inputs.structure.growth_substrate_temperature_C` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.structure.layers` | not stated | not stated | the source does not state it; supplied only by: — |
| `modelled.H_envelope` | infinite square well, width = inputs.structure.well_width_nm | modelled | model choice; basis: C22 Sec. V.1, text after Eq. (1) (p. 4); GAAS gaAs_band_edge_electron_mass (E_1 = pi^2 hbar^2 / 2 m* w^2); check: pending |
| `modelled.H_donor_sheet` | scan [1.01e+11, 3e+11] (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: C22 Sec. V.2, text around Eq. (4), p. 5 (N_RI >= n; Fig. 2(b) uses N_RI = n and 3.0e11 cm^-2); check: not possible |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_GaAs_per_cm3; basis: C21 main text, Results (~1e13 /cm^3 residual impurity concentration in the GaAs QWs); C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); check: fail |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_AlGaAs_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: fail |
| `modelled.H_spacer` | scan [217.395, 256.595, 259.395] (nm) | modelled | supplies donor_distance_from_well_edge_nm; basis: C21-SI Table S1 rows n = 1.15e11 and n = 1.00e11 (s1 + s2 = 214 nm and 256 nm); C21-SI Fig. S3 (stack AlAs 1.98 / Si:GaAs 2.83 / AlAs 1.98 nm); H24 p. 1 (citing C21 for the sample generation); check: not possible |
| `modelled.H_background_regions` | well slab (0, w); barrier slabs 200 nm deep on both sides; densitie... | modelled | supplies background_regions; basis: C22 Sec. V.1, Eqs. (2)-(3) and the text after Eq. (3) (p. 5): barrier taken as infinite, 'contributions from layers with z >~ 200 nm have minimal impact on the scattering rate' (a statement about the scattering rate, i.e. transport; not about the quantum lifetime); C22 Fig. 2 caption (p. 4): (1.25e13, 2.5e13) cm^-3 for GaAs QW and AlGaAs barriers; check: fail |
| `modelled.H_donor_statistics` | uncorrelated | modelled | supplies donor_statistics; basis: C22 Eqs. (1)-(4) (rates linear in the impurity density n_imp; p. 4-5); C22 Sec. V.2, text around Eq. (4) (remote impurities as an isolated layer of n_RI impurities); check: pending |
| `modelled.H_donor_mirror` | single effective sheet (total N_d at d_s) | modelled | supplies donor_reduction; basis: C22 Sec. V.2, Eq. (4) (n_RI is the total sheet density of remote impurities from both sides of the QW); C21-SI Fig. S3 (double-sided doping-well structure of the series); check: pass |
| `modelled.H_roughness_omitted` | omitted | modelled | model choice; basis: C22 Sec. V.3, p. 6, and Fig. 2(c) (Delta = 2.83 or 5.67 Angstrom; Lambda = 30-340 Angstrom); check: fail |
| `modelled.H_vdp_corner_contacts` | square, corner contacts; R_xx = R_12,43 ; R_xy = odd part of R_13,24 | modelled | fills measurement.piece_shape, measurement.contacts, measurement.contact_configuration_of_traces; basis: H24 Methods, first paragraph (van der Pauw geometry); C21 Methods, Transport measurements (the samples of that paper are square; typical size 4 mm x 4 mm, not adopted; rho = pi R_ave / ln 2 at B = 0); check: pending |
| `trace.rxx` | rxx.csv [2, 8] T, 6001 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.rxy` | rxy.csv [2, 8] T, 6001 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.derived_checks` | rxx.csv, rxy.csv | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |

#### chung-2021-n1.0

| field | value (unit) | status | source location or hypothesis |
|---|---|---|---|
| `inputs.electrons.n_per_cm2` | 1e+11 (cm^-2) ≈ | taken from the literature | C21 Fig. 3 caption and text below Fig. 3 ('n ~ 1.0 x 10^11 /cm^2', one significant figure); C21-SI Table S1 row n = 1.00 x 10^11 |
| `inputs.electrons.mobility_cm2_per_Vs` | 3.6e+07 (cm^2/Vs) | taken from the literature | C21-SI Table S1, row n = 1.00 (mu = 36.0 x 10^6 cm^2/Vs); identified with the Fig. 3 sample through the main-text pointer to SI Table 1 |
| `inputs.electrons.mobility_temperature_K` | 0.3 (K) ≈ | taken from the literature | C21 Methods, Transport measurements ('3He cryostat with a base temperature of T ~ 0.3 K'; mu = 1/(rho n e)) |
| `inputs.structure.description` | single GaAs quantum well, double-sided doping-well structure (DWS) ... | taken from the literature | C21-SI Sec. II text and Fig. S3, Table S1 caption |
| `inputs.structure.well_width_nm` | 50 (nm) | taken from the literature | C21-SI Table S1, row n = 1.00 (w) |
| `inputs.measurement.temperature_mK` | 30 (mK) ≈ | taken from the literature | C21 Fig. 3 caption ('T ~ 30 mK') and Methods, Transport measurements (dilution refrigerator) |
| `inputs.measurement.wiring` | van der Pauw configuration (all electronic measurements of the paper) | taken from the literature | C21 Methods, Transport measurements |
| `inputs.measurement.piece_shape` | square ≈ | taken from the literature | C21 Methods, Transport measurements ('Our samples have a square shape') |
| `inputs.measurement.illumination` | red LED, 5 min at ~4 K in the dilution refrigerator (6 mA through t... | taken from the literature | C21 Methods, Transport measurements |
| `inputs.measurement.sweep_rate_T_per_h` | 1 (T/h) | taken from the literature | C21 Methods, Transport measurements (1 T/hour except Fig. 1(b)) |
| `inputs.structure.layers[cap]` | GaAs, 10 nm | taken from the literature | C21-SI Fig. S3 ('GaAs cap layer (10 nm)') |
| `inputs.structure.layers[buffer_top]` | AlGaAs x=0.24, 300 nm | taken from the literature | C21-SI Fig. S3 ('Al0.24Ga0.76As buffer (300 nm)') |
| `inputs.structure.layers[AlAs_top_a]` | AlAs, 1.98 nm | taken from the literature | C21-SI Fig. S3 right panel (doping well structure: AlAs 1.98 nm) |
| `inputs.structure.layers[SiGaAs_top]` | GaAs:Si, 2.83 nm | taken from the literature | C21-SI Fig. S3 right panel (Si-doped GaAs 2.83 nm) |
| `inputs.structure.layers[AlAs_top_b]` | AlAs, 1.98 nm | taken from the literature | C21-SI Fig. S3 right panel (AlAs 1.98 nm); adjacent to the s1 layer |
| `inputs.structure.layers[s1_top]` | AlGaAs x=0.24, 136 nm | taken from the literature | C21-SI Table S1 row n = 1.00 (s1); Fig. S3 (Al0.24Ga0.76As spacer s1) |
| `inputs.structure.layers[s2_top]` | AlGaAs x=0.12, 120 nm | taken from the literature | C21-SI Table S1 row n = 1.00 (s2); Fig. S3 (Al0.12Ga0.88As spacer s2, adjacent to the well) |
| `inputs.structure.layers[well]` | GaAs, 50 nm | taken from the literature | C21-SI Table S1 row n = 1.00 (w) |
| `inputs.structure.layers[s2_bottom]` | AlGaAs x=0.12, 120 nm | taken from the literature | C21-SI Fig. S3 lower side (same symbol s2); value of Table S1 row n = 1.00 |
| `inputs.structure.layers[s1_bottom]` | AlGaAs x=0.24, 136 nm | taken from the literature | C21-SI Fig. S3 lower side (same symbol s1); value of Table S1 row n = 1.00 |
| `inputs.structure.layers[AlAs_bottom_a]` | AlAs, 1.98 nm | taken from the literature | C21-SI Fig. S3 right panel, lower stack; adjacent to the s1 layer |
| `inputs.structure.layers[SiGaAs_bottom]` | GaAs:Si, 2.83 nm | taken from the literature | C21-SI Fig. S3 right panel, lower stack |
| `inputs.structure.layers[AlAs_bottom_b]` | AlAs, 1.98 nm | taken from the literature | C21-SI Fig. S3 right panel, lower stack |
| `inputs.structure.layers[buffer_bottom]` | AlGaAs x=0.24, 300 nm | taken from the literature | C21-SI Fig. S3 ('Al0.24Ga0.76As buffer (300 nm)', lower) |
| `inputs.structure.layers[superlattice]` | AlGaAs/GaAs x=0.24, no single thickness; aggregate label 1100 nm for the whole group | taken from the literature | C21-SI Fig. S3 ('100 stacks of 10 nm-Al0.24Ga0.76As/1.4 nm-GaAs', '~1100 nm' for the whole superlattice) |
| `inputs.structure.layers[buffer_GaAs]` | GaAs, 500 nm | taken from the literature | C21-SI Fig. S3 ('GaAs buffer layer (500 nm)') |
| `inputs.structure.layers[substrate]` | GaAs(001), plane / no thickness stated | taken from the literature | C21-SI Fig. S3 ('GaAs (001) substrate') |
| `inputs.electrons.quantum_lifetime_ps` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.contact_configuration_of_traces` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.measurement.contacts` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.measurement.excitation_current_nA` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.excitation_frequency_Hz` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_length_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_width_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.piece_size_mm` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.structure.background_impurity_density_per_cm3` | not stated | not stated | the source does not state it; supplied only by: `H_background_GaAs`, `H_background_AlGaAs` |
| `inputs.structure.donor_sheet_density_per_cm2` | not stated | not stated | the source does not state it; supplied only by: `H_donor_sheet` |
| `inputs.structure.growth_substrate_temperature_C` | not stated | not stated | the source does not state it; supplied only by: — |
| `calculated.barrier_thickness_sum_nm` | 256 (nm) | calculated | `T("s1_top") + T("s2_top")`; from the well edge (interface of the 50.0 nm GaAs well with the Al0.12 barrier) to the first interface of the AlAs/Si:GaAs/AlAs stack; upper side as drawn |
| `calculated.donor_layer_centre_from_well_edge_nm` | 259.395 (nm) | calculated | `T("s1_top") + T("s2_top") + T("AlAs_top_b") + T("SiGaAs_top") / 2`; from the well edge to the nominal centre of the Si-doped GaAs layer; nominal thicknesses; assumes the stack order of Fig. S3 |
| `calculated.well_centre_to_donor_layer_centre_nm` | 284.395 (nm) | calculated | `T("s1_top") + T("s2_top") + T("AlAs_top_b") + T("SiGaAs_top") / 2 + T("well") / 2`; from the well centre to the nominal centre of the Si-doped GaAs layer |
| `modelled.H_envelope` | infinite square well, width = inputs.structure.well_width_nm | modelled | model choice; basis: C22 Sec. V.1, text after Eq. (1) (p. 4); GAAS gaAs_band_edge_electron_mass (E_1 = pi^2 hbar^2 / 2 m* w^2); check: pending |
| `modelled.H_donor_plane` | sheet at calculated.donor_layer_centre_from_well_edge_nm (259.395 n... (= calculated.donor_layer_centre_from_well_edge_nm = 259.395 nm) | modelled | supplies donor_distance_from_well_edge_nm; basis: C21-SI Fig. S3 right panel; C22 Eq. (4) (remote impurities as one sheet at distance s + w/2); check: not possible |
| `modelled.H_donor_sheet` | scan [1e+11, 3e+11] (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: C22 Sec. V.2, text around Eq. (4), p. 5 (N_RI >= n; Fig. 2(b) uses N_RI = n and 3.0e11 cm^-2); check: not possible |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_GaAs_per_cm3; basis: C21 main text, Results (residual impurity concentration ~1e13 /cm^3 in the GaAs QWs); C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); check: fail |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_AlGaAs_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: fail |
| `modelled.H_background_regions` | well slab (0, w); barrier slabs 200 nm deep on both sides; densitie... | modelled | supplies background_regions; basis: C22 Sec. V.1, Eqs. (2)-(3) and the text after Eq. (3) (p. 5): barrier taken as infinite, 'contributions from layers with z >~ 200 nm have minimal impact on the scattering rate' (a statement about the scattering rate, i.e. transport; not about the quantum lifetime); C22 Fig. 2 caption (p. 4): (1.25e13, 2.5e13) cm^-3 for GaAs QW and AlGaAs barriers; check: fail |
| `modelled.H_donor_statistics` | uncorrelated | modelled | supplies donor_statistics; basis: C22 Eqs. (1)-(4) (rates linear in the impurity density n_imp; p. 4-5); C22 Sec. V.2, text around Eq. (4) (remote impurities as an isolated layer of n_RI impurities); check: pending |
| `modelled.H_donor_mirror` | single effective sheet (total N_d at d_s) | modelled | supplies donor_reduction; basis: C22 Sec. V.2, Eq. (4) (n_RI is the total sheet density of remote impurities from both sides of the QW); C21-SI Fig. S3 (upper and lower stacks drawn with the same symbols); check: pass |
| `modelled.H_roughness_omitted` | omitted | modelled | model choice; basis: C22 Sec. V.3, p. 6, and Fig. 2(c) (Delta = 2.83 or 5.67 Angstrom; Lambda = 30-340 Angstrom); check: fail |
| `modelled.H_vdp_corner_contacts` | corner contacts; R_xx = R_12,43 | modelled | fills measurement.contacts, measurement.contact_configuration_of_traces; basis: C21 Methods, Transport measurements (van der Pauw; the samples are square; rho = pi R_ave / ln 2 at B = 0); check: pending |
| `trace.rxx` | rxx.csv [2e-05, 12.6] T, 41875 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.derived_checks` | rxx.csv | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |

#### nakamura-2020

| field | value (unit) | status | source location or hypothesis |
|---|---|---|---|
| `inputs.structure.description` | three GaAs quantum wells: a primary 30 nm well flanked by two 13 nm... | taken from the literature | N20-SI Supp. Fig. 1 and caption (= ED Fig. 1 of the journal version); N20J Methods, first paragraph |
| `inputs.structure.well_width_nm` | 30 (nm) | taken from the literature | N20-SI Supp. Fig. 1 caption ('a primary 30nm well') |
| `inputs.structure.screening_well_setback_centre_to_centre_nm` | 48 (nm) | taken from the literature | N20-SI Supp. Fig. 1 caption ('the total center-to-center setback of the screening wells from the main well is 48nm'); N20 main text, p. 6, 'd = 48nm the setback of the screening layers from the quantum well' |
| `inputs.structure.bulk_parallel_conduction_statement` | Additional metal gates on the surface and back side of the chip are... | taken from the literature | N20J Methods, first paragraph (p. 7); arXiv v1 Methods step (6): the backgates deplete the bottom screening well around the Ohmic contacts so that only the primary quantum well is probed |
| `inputs.measurement.contacts` | Ni/Au/Ge Ohmic contacts on a wet-etched mesa; number and positions ... | taken from the literature | N20 Methods, fabrication steps (1)-(2) (arXiv v1); N20J Methods, fourth paragraph |
| `inputs.measurement.excitation_current_nA` | 0.05 (nA) ≈ | taken from the literature | N20J Methods, third paragraph ('Typically, a 50 pA excitation current was used for the measurements') |
| `inputs.measurement.excitation_frequency_Hz` | 13 (Hz) | taken from the literature | N20J Methods, third paragraph (f = 13 Hz lock-in, 4-terminal and 2-terminal) |
| `inputs.measurement.gates` | +600 mV bias applied to the QPC and side gates while cooling from 3... | taken from the literature | N20J Methods, second and third paragraphs |
| `inputs.structure.layers[cap]` | GaAs, 10 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 10 nm GaAs |
| `inputs.structure.layers[AlGaAs_65_cap_side]` | AlGaAs x=0.36, 65 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 65 nm Al0.36Ga0.64As, between the cap and the upper Si delta plane |
| `inputs.structure.layers[delta_top]` | Si plane (dashed boundary inside the AlGaAs; no host layer drawn or labelled), plane / no thickness stated | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: Si delta-doping (upper), a dashed line between the 65 nm and 45 nm Al0.36Ga0.64As layers; no GaAs doping-well layer is drawn |
| `inputs.structure.layers[AlGaAs_45_top]` | AlGaAs x=0.36, 45 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 45 nm Al0.36Ga0.64As between the upper Si plane and the adjacent 2 nm AlAs layer |
| `inputs.structure.layers[AlAs_top_outer]` | AlAs, 2 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 2 nm AlAs (upper screening well, outer side) |
| `inputs.structure.layers[screen_top]` | GaAs, 13 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 13 nm GaAs, 'Top Screening Well' |
| `inputs.structure.layers[AlAs_top_inner]` | AlAs, 2 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 2 nm AlAs (upper screening well, primary-well side) |
| `inputs.structure.layers[AlGaAs_25_top]` | AlGaAs x=0.36, 25 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 25 nm Al0.36Ga0.64As between the upper screening well's AlAs and the primary well |
| `inputs.structure.layers[primary_well]` | GaAs, 30 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 30 nm GaAs, 'Primary Well' |
| `inputs.structure.layers[AlGaAs_25_bottom]` | AlGaAs x=0.36, 25 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 25 nm Al0.36Ga0.64As between the primary well and the lower screening well's AlAs |
| `inputs.structure.layers[AlAs_bottom_inner]` | AlAs, 2 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 2 nm AlAs (lower screening well, primary-well side) |
| `inputs.structure.layers[screen_bottom]` | GaAs, 13 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 13 nm GaAs, 'Bottom Screening Well' |
| `inputs.structure.layers[AlAs_bottom_outer]` | AlAs, 2 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 2 nm AlAs (lower screening well, outer side) |
| `inputs.structure.layers[AlGaAs_45_bottom]` | AlGaAs x=0.36, 45 nm | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: 45 nm Al0.36Ga0.64As between the adjacent 2 nm AlAs layer and the lower Si plane |
| `inputs.structure.layers[delta_bottom]` | Si plane (dashed boundary inside the AlGaAs; no host layer drawn or labelled), plane / no thickness stated | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: Si delta-doping (lower), a dashed line between the 45 nm Al0.36Ga0.64As layer and the substrate; no GaAs doping-well layer is drawn; no thickness is labelled between it and the substrate |
| `inputs.structure.layers[substrate]` | GaAs, plane / no thickness stated | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: Substrate |
| `inputs.electrons.mobility_cm2_per_Vs` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.electrons.mobility_temperature_K` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.electrons.n_per_cm2` | not stated | not stated | the source does not state it; supplied only by: `H_density` |
| `inputs.electrons.quantum_lifetime_ps` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.contact_configuration_of_traces` | not stated | not stated | the source does not state it; supplied only by: `H_geometry` |
| `inputs.measurement.hall_bar_length_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_width_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.illumination` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.piece_shape` | not stated | not stated | the source does not state it; supplied only by: `H_geometry` |
| `inputs.measurement.piece_size_mm` | not stated | not stated | the source does not state it; supplied only by: `H_geometry` |
| `inputs.measurement.temperature_mK` | not stated | not stated | the source does not state it; supplied only by: `H_temperature` |
| `inputs.measurement.wiring` | not stated | not stated | the source does not state it; supplied only by: `H_geometry` |
| `inputs.structure.background_impurity_density_per_cm3` | not stated | not stated | the source does not state it; supplied only by: `H_background_GaAs`, `H_background_AlGaAs` |
| `inputs.structure.donor_sheet_density_per_cm2` | not stated | not stated | the source does not state it; supplied only by: `H_donor_sheet` |
| `inputs.structure.growth_substrate_temperature_C` | not stated | not stated | the source does not state it; supplied only by: — |
| `calculated.delta_plane_to_primary_well_edge_nm` | 87 (nm) | calculated | `T("AlGaAs_45_top") + T("AlAs_top_outer") + T("screen_top") + T("AlAs_top_inner") + T("AlGaAs_25_top")`; from the upper Si delta plane to the upper edge of the primary well; the plane is NOT separated from the primary well by a single spacer: the upper screening well lies between (nominal thicknesses) |
| `calculated.delta_plane_to_primary_well_centre_nm` | 102 (nm) | calculated | `T("AlGaAs_45_top") + T("AlAs_top_outer") + T("screen_top") + T("AlAs_top_inner") + T("AlGaAs_25_top") + T("primary_well") / 2`; from the upper Si delta plane to the primary-well centre |
| `calculated.screening_well_setback_centre_to_centre_nm` | 48.5 (nm) | calculated | `T("primary_well") / 2 + T("AlGaAs_25_top") + T("AlAs_top_inner") + T("screen_top") / 2`; primary-well centre to upper screening-well centre; the stated value is 48 nm (inputs.structure.screening_well_setback_centre_to_centre_nm): the labelled layer thicknesses give 48.5 nm |
| `calculated.delta_plane_bottom_to_primary_well_edge_nm` | 87 (nm) | calculated | `T("AlGaAs_45_bottom") + T("AlAs_bottom_outer") + T("screen_bottom") + T("AlAs_bottom_inner") + T("AlGaAs_25_bottom")`; from the lower Si plane to the lower edge of the primary well, through the lower screening well (nominal thicknesses); equal to the upper-side value |
| `modelled.H_density` | 7e+10 (cm^-2) | modelled | fills electrons.n_per_cm2; basis: N20-SI Supplementary Discussion 2 ('A 2DES of 0.7 x 10^11 cm^-2 is assumed'); N20J Methods, first paragraph (lower density than ref. 46); check: not possible |
| `modelled.H_donor_sheet` | 7e+10 (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: N20-SI Supplementary Discussion 2 (0.7e11 cm^-2 'sets the background charge q_donor'); check: not possible |
| `modelled.H_screening_wells_empty` | screening wells empty in the bulk region | modelled | interprets structure.bulk_parallel_conduction_statement; basis: N20J Methods, first paragraph (p. 7); N20 Methods, step (6) (arXiv v1); check: pending |
| `modelled.H_donor_plane` | 87 nm from the plane to the well edge (calculated.delta_plane_to_pr... (= calculated.delta_plane_to_primary_well_edge_nm = 87 nm) | modelled | supplies donor_distance_from_well_edge_nm; basis: N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version) layer labels (through calculated.delta_plane_to_primary_well_edge_nm); N20J main text p. 932: 'd = 85 nm the distance between the donors and the 2DES' (context; reference plane unspecified); check: not possible |
| `modelled.H_envelope` | infinite square well, width = inputs.structure.well_width_nm | modelled | model choice; basis: C22 Sec. V.1, text after Eq. (1) (p. 4); GAAS gaAs_band_edge_electron_mass; check: pending |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_GaAs_per_cm3; basis: C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); C22 Sec. V.1, text after Eq. (1); check: not possible |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_AlGaAs_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: not possible |
| `modelled.H_background_regions` | well slab (0, w); barrier slabs 200 nm deep on both sides; densitie... | modelled | supplies background_regions; basis: C22 Sec. V.1, Eqs. (2)-(3) and the text after Eq. (3) (p. 5): barrier taken as infinite, 'contributions from layers with z >~ 200 nm have minimal impact on the scattering rate' (a statement about the scattering rate, i.e. transport; not about the quantum lifetime); C22 Fig. 2 caption (p. 4): (1.25e13, 2.5e13) cm^-3 for GaAs QW and AlGaAs barriers; check: pending |
| `modelled.H_donor_statistics` | uncorrelated | modelled | supplies donor_statistics; basis: C22 Eqs. (1)-(4) (rates linear in the impurity density n_imp; p. 4-5); C22 Sec. V.2, text around Eq. (4) (remote impurities as an isolated layer of n_RI impurities); check: pending |
| `modelled.H_donor_mirror` | single effective sheet (total N_d at d_s) | modelled | supplies donor_reduction; basis: N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version): Si delta-doping at both ends of the stack; N20-SI Supplementary Discussion 2 (0.7e11 cm^-2 sets the background charge q_donor); check: pass |
| `modelled.H_roughness_omitted` | omitted | modelled | model choice; basis: C22 Sec. V.3, p. 6, and Fig. 2(c); check: not possible |
| `modelled.H_temperature` | scan [10, 22] (mK) | modelled | fills measurement.temperature_mK; basis: N20J Methods, second paragraph (T ~ 10 mK mixing chamber; ~ 22 mK electron temperature from Coulomb blockade of different quantum-dot devices); check: pending |
| `modelled.H_geometry` | scan [van der Pauw square, point contacts at the corners, Hall bar with L/W as a free parameter] | modelled | fills measurement.wiring, measurement.piece_shape, measurement.piece_size_mm, measurement.contact_configuration_of_traces; basis: N20J Methods, third and fourth paragraphs; check: not possible |
| `trace.rxx` | rxx.csv [7.59899, 9.9] T, 4603 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.rxy` | rxy.csv [7.59899, 9.9] T, 4603 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.rxx_chipB` | rxx_chipB.csv [7.80039, 9.79909] T, 4997 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.rxy_chipB` | rxy_chipB.csv [7.80109, 9.79949] T, 4997 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.rxx_nu1` | rxx_nu1.csv [2.3925, 3.8055] T, 2827 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.rxy_nu1` | rxy_nu1.csv [2.388, 3.80319] T, 3953 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.rxx_T` | rxx_T.csv [7.80069, 9.79949] T, 25904 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.coverage` | rxx.csv, rxy.csv, rxx_nu1.csv, rxy_nu1.csv | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.derived_checks` | rxx.csv, rxy.csv, rxx_chipB.csv, rxy_chipB.csv, rxy_nu1.csv | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |

#### pan-2003-n1.0

| field | value (unit) | status | source location or hypothesis |
|---|---|---|---|
| `inputs.electrons.n_per_cm2` | 1e+11 (cm^-2) ≈ | taken from the literature | P03 p. 1, right column ('n ~ 1.0 x 10^11 cm^-2' after illumination) |
| `inputs.electrons.mobility_cm2_per_Vs` | 1e+07 (cm^2/Vs) ≈ | taken from the literature | P03 p. 1, right column ('mu ~ 10 x 10^6 cm^2/Vs' after illumination) |
| `inputs.structure.description` | single 500 Angstrom-wide modulation-doped GaAs/AlGaAs quantum well,... | taken from the literature | P03 p. 1, right column ('The sample consists of a 500 A-wide modulation-doped GaAs/AlGaAs quantum well ... delta-doped with silicon from both sides') |
| `inputs.structure.well_width_nm` | 50 (nm) | taken from the literature | P03 p. 1, right column ('500 Angstrom-wide') |
| `inputs.structure.delta_doping_distance_nm` | 220 (nm) ≈ | taken from the literature | P03 p. 1, right column ('at a distance of ~ 2200 Angstrom') |
| `inputs.measurement.temperature_mK` | 35 (mK) ≈ | taken from the literature | P03 p. 1, right column ('taken at T ~ 35 mK'); also the Fig. 1 caption (arXiv PDF p. 4) and the label on the Fig. 1 plot |
| `inputs.measurement.piece_size_mm` | [5, 5] (mm) ≈ | taken from the literature | P03 p. 1, right column ('a size of about 5mm x 5mm') |
| `inputs.measurement.contacts` | indium beads annealed by rapid thermal annealing along the edge; nu... | taken from the literature | P03 p. 1, right column |
| `inputs.measurement.illumination` | red light-emitting diode at low temperatures; n and mu quoted after... | taken from the literature | P03 p. 1, right column |
| `inputs.measurement.excitation_frequency_Hz` | 7 (Hz) ≈ | taken from the literature | P03 p. 1, right column ('Conventional low frequency (~7Hz) lock-in amplifier techniques were employed') |
| `inputs.electrons.mobility_temperature_K` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.electrons.quantum_lifetime_ps` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.contact_configuration_of_traces` | not stated | not stated | the source does not state it; supplied only by: `H_geometry` |
| `inputs.measurement.excitation_current_nA` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_length_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_width_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.piece_shape` | not stated | not stated | the source does not state it; supplied only by: `H_geometry` |
| `inputs.measurement.wiring` | not stated | not stated | the source does not state it; supplied only by: `H_geometry` |
| `inputs.structure.background_impurity_density_per_cm3` | not stated | not stated | the source does not state it; supplied only by: `H_background_GaAs`, `H_background_AlGaAs` |
| `inputs.structure.donor_sheet_density_per_cm2` | not stated | not stated | the source does not state it; supplied only by: `H_donor_sheet` |
| `inputs.structure.growth_substrate_temperature_C` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.structure.layers` | not stated | not stated | the source does not state it; supplied only by: — |
| `modelled.H_envelope` | infinite square well, width = inputs.structure.well_width_nm | modelled | model choice; basis: C22 Sec. V.1, text after Eq. (1) (p. 4); GAAS gaAs_band_edge_electron_mass; check: pending |
| `modelled.H_spacer_plane` | scan [195, 220] (nm) | modelled | supplies donor_distance_from_well_edge_nm; interprets structure.delta_doping_distance_nm; basis: P03 p. 1, right column (distance ~ 2200 Angstrom; 500 Angstrom well); check: not possible |
| `modelled.H_donor_sheet` | scan [1e+11, 3e+11] (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: C22 Sec. V.2, text around Eq. (4), p. 5 (N_RI >= n; Fig. 2(b) uses N_RI = n and 3.0e11 cm^-2); check: not possible |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_GaAs_per_cm3; basis: C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); C22 Sec. V.1, text after Eq. (1); check: fail |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; supplies background_density_AlGaAs_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: fail |
| `modelled.H_background_regions` | well slab (0, w); barrier slabs 200 nm deep on both sides; densitie... | modelled | supplies background_regions; basis: C22 Sec. V.1, Eqs. (2)-(3) and the text after Eq. (3) (p. 5): barrier taken as infinite, 'contributions from layers with z >~ 200 nm have minimal impact on the scattering rate' (a statement about the scattering rate, i.e. transport; not about the quantum lifetime); C22 Fig. 2 caption (p. 4): (1.25e13, 2.5e13) cm^-3 for GaAs QW and AlGaAs barriers; check: fail |
| `modelled.H_donor_statistics` | uncorrelated | modelled | supplies donor_statistics; basis: C22 Eqs. (1)-(4) (rates linear in the impurity density n_imp; p. 4-5); C22 Sec. V.2, text around Eq. (4) (remote impurities as an isolated layer of n_RI impurities); check: pending |
| `modelled.H_donor_mirror` | single effective sheet (total N_d at d_s) | modelled | supplies donor_reduction; basis: P03 p. 1, right column ('delta-doped with silicon from both sides at a distance of ~ 2200 Angstrom'); C22 Sec. V.2, Eq. (4) (n_RI is the total sheet density from both sides); check: pass |
| `modelled.H_roughness_omitted` | omitted | modelled | model choice; basis: C22 Sec. V.3, p. 6, and Fig. 2(c); check: pending |
| `modelled.H_geometry` | scan [van der Pauw square, point contacts at the corners, contacts along the edge of a 5 mm x 5 mm piece (positions unspecified)] | modelled | fills measurement.wiring, measurement.piece_shape, measurement.contact_configuration_of_traces; basis: P03 p. 1, right column; check: not possible |
| `trace.rxx` | rxx.csv [5.99764, 14.6052] T, 897 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.derived_checks` | rxx.csv | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |


## Unresolved / failed

* **The stage-1 mobility check fails** for T-A and T-B with dis-donors (predicted/stated 0.50–0.74 and 0.53–0.71, background-dominated, roughness omitted) and over-predicts Pan ×1.6–2.5. The literature background densities are formula-dependent estimates from mobilities of the same sample family, so their agreement with the thin-layer formula is circular. Per the advisor's ruling the background density will be calibrated on the stated mobility later (after dis-donors is accepted and xv-mobility agrees); the schema supports it, nothing is calibrated.
* **dis-donors is a moving target** (draft, being edited): the numbers are for the working copies named above; `mobility_check.py`, `depth_cutoff.py` and `thin_limit_check.py` must be re-run when dis-donors is accepted, and the check entries in the sheets refreshed (`scratch/gt-sheets/patch_round2b.py` shows how the numbers were written).
* **Quantum-lifetime depth cutoff.** τ_q from the uniform-background model is not converged at 200 nm (+3.5% against 3200 nm and still drifting): any τ_q comparison (the independent check that remains after calibration) must state its barrier depth; the choice of the cutoff for τ_q is open.
* **Hartree / self-consistent envelope not included** (E₁ ≈ E_F for all three wide wells); `H_envelope` is "pending". **Roughness omitted** (no stated parameters). **Donor correlations** (`H_donor_statistics`) and the **equal-setback / equal-density** conditions of `H_donor_mirror` are assumptions (not stated for Csáthy).
* **Donor hypotheses are weakly tested by mobility** (the whole scan fails; donor share of the rate 5–30%); Csáthy's spacer is an interpolation in a *different* sample's table; wafer identity is not established.
* **Chung's mobility row** is matched to the Fig. 3 sample by density through the main-text pointer to Table S1 only; the lower side of the stack is "same symbols as the upper side" in Fig. S3. The square shape is stated collectively for the samples of the paper; the 4 × 4 mm and 640 °C values are typical values only.
* **Contact configuration of every trace is unknown**; `H_vdp_corner_contacts` and `H_geometry` are untested here (their check belongs to tr-local). No finite-field conversion exists for the van der Pauw traces, so absolute R_xx amplitudes remain uncomparable until one is justified.
* **Nakamura:** no density, no mobility, no bulk-sweep temperature, no geometry. `H_density = 0.7e11` places ν = 1/3 at the edge of the measured window; the occupation of the screening wells away from the gates, and whether they screen the primary well, are open (the single-well model takes them as empty by choice); a Matters Arising (doi:10.1038/s41567-023-02309-8) has not been read.
* **Registry limits.** A donor plane at a distance through other wells (Nakamura) and a two-sided stack are expressed through `layers`, `calculated`, `supplies`/`uses_calculated` and hypotheses, not as first-class input keys; a new input key or model quantity requires a registry change (schema version bump when rules change).
* **Not done:** the dis-donors change is described and provided as `disorder.load_sheet`, not applied (`src/dis-donors/` belongs to Muse); the Julia consumers (tr-local, int-first-trace) were not changed; `refs/README.md` (tracked index) was not edited for the one source added.

## Proposed dictionary entries

* **Sample sheet: input / calculated / modelled / context.** A *sheet input* is a value the sample's own source states (with source location), or the string "not stated"; a *sheet-calculated value* is arithmetic on stated inputs with its reference plane; a *hypothesis* is a named modelled assumption `H_*` with basis, error and check; *context* is never used. (The dictionary's status words stay derived / computed / taken from the literature / modelled; a sheet-calculated value reports as "derived from stated inputs".)
* **Spacer d_s, reference plane.** In the Growth-sheet entry replace "spacer thickness" by: *d_s is the distance from the nearer well edge to the centre of the ionised-donor sheet; sources use other reference planes (Pan: not stated; Nakamura: through two screening wells, 87 nm to the edge / 102 nm to the centre) and a sheet states which one it gives.*
* **Calibrated input.** A modelled entry of kind `calibrated`: an input value fitted to a measured quantity of the same sample (e.g. the background impurity density calibrated on the stated zero-field mobility), listed in the provenance table as *calibrated on μ(B=0)*; the measured quantity is then not a check for that sample (NORTHSTAR, "Background impurities").
* **Donor sheet density N_d** in the Growth-sheet entry: *total ionised donor sheet density of both sides together*; a double-sided structure with identical sides is modelled as one sheet carrying N_d at d_s.

## References fetched

* `refs/nakamura-2020-bulk-edge-natphys/journal_manfragroup.pdf` (+ `journal_manfragroup.txt`, pymupdf text; PDF sha256 `3b25826ac30a441f0f9eb4dbbb80e9ed3107cc30fde4eb385f9f0beadc68bc22`): the public copy of Nakamura et al., Nature Physics 16, 931 (2020) at `https://manfragroup.org/wp-content/uploads/2020/09/Direct-observation-of-anyonic-braiding-statistics-1.pdf`, for the journal Methods (p. 7: surface and back gates deplete the screening layers near the Ohmic contacts; temperatures; excitation; bias-cool; the lower density than ref. 46) and the main-text "d = 85 nm" (journal p. 932). Not in `refs/README.md` (tracked index; not edited by this node).
