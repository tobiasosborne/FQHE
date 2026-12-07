# gt-sheets — the four sample sheets under the strict rule, and one sheet schema

Status: **draft** (worker Sonnet 5.5; review pending). Depends on `gt-experiment-data` (accepted), `dis-donors` (draft, under revision by Muse), `gt-materials`.
Dates: 2026-12-07.

## Statement

Round-2 review of `gt-experiment` (major issue 3) found calculated values, trace metadata and an incorrect stack description inside the *input* sections of the sample sheets, and
`dis_donors.load_sheet` could not read them. This node delivers:

1. **One schema** (`data/samples/SCHEMA.md`, registry `src/gt-sheets/registry.toml`) and **two readers** (`src/gt-sheets/sheets.py`, `src/gt-sheets/Sheets.jl`) that return stated inputs, calculated values,
   trace metadata, modelled hypotheses and context as separate objects and refuse to return a modelled value as an input.
2. **The four `sheet.toml` files redone**: `[inputs.*]` holds only what the sample's own source states (stated single-layer thicknesses, units in the key names, exact source location per value; unknown inputs are the
   string `"not stated"` — one convention, defined once); calculated values, trace metadata and trace-derived values sit outside the inputs; every assumption the pipeline needs is a named hypothesis `H_*` in `[modelled]`
   with value or scan, reasoning, literature basis, error statement and a check.
3. **Mobility checks** of the disorder hypotheses against each sample's own stated mobility, run with the current `dis-donors` (imported, not edited) and with an independent implementation of Chung 2022 Eqs. (1)–(4).
4. **The exact change** `dis_donors.load_sheet` must make to read the new sheets (below), and a per-sample provenance table.

**Result at its true strength.** The schema, the readers and the four sheets are in place and tested. The stage-1 mobility check **does not pass** for the two targets that state a mobility (T-A `csathy-711`, T-B `chung-2021-n1.0`) with the literature
background values and the finite-thickness model of `dis-donors`: predicted 17.6–26.0 × 10⁶ vs stated 35 × 10⁶ cm²/Vs (T-A) and 18.9–25.7 vs 36 (T-B), with roughness omitted (which can only lower the prediction). The same literature values do bracket
the stated mobilities with the zero-thickness formula they were fitted with (26.9–42.2 and 29.8–41.9), which is a *consistency* result, not a validation (those background densities were obtained from mobilities of the same sample family).
T-C (`nakamura-2020`) states no density and no mobility: its density is a modelled hypothesis and no mobility check is possible.

## What was built

| Path | Content |
|---|---|
| `data/samples/SCHEMA.md` | the schema (rule, unknown-input convention, tables, layers, calculated, trace, hypotheses, reader API) |
| `src/gt-sheets/registry.toml` | closed registry of input keys, kinds, units and SI factors (read by both readers) |
| `src/gt-sheets/sheets.py` | Python reader and validator (`load`, `Sheet.input / input_si / get_si / input_record / layers / calculated / hypothesis / hypotheses_for / provenance / dump`) |
| `src/gt-sheets/Sheets.jl` | Julia reader (same validation and API: `Sheets.load / input / input_si / get_si / hypothesis / calculated / dump`) for tr-local and int-first-trace |
| `src/gt-sheets/mobility_check.py` | zero-field mobility of the hypothesis scans: dis-donors (imported) and the C22 Eq. (1)–(4) formula; writes `scratch/gt-sheets/mobility_check.csv` |
| `src/gt-sheets/thin_limit_check.py` | normalisation check: dis-donors with a thin well versus the C22 formula |
| `src/gt-sheets/make_provenance.py` | emits the provenance tables below from the reader |
| `data/samples/{csathy-711,chung-2021-n1.0,pan-2003-n1.0,nakamura-2020}/sheet.toml` | the four sheets, schema v1 |
| `test/gt-sheets/test_sheets.py`, `test/gt-sheets/runtests.jl` | tests |
| `scratch/gt-sheets/` | `mobility_check.csv`, `provenance.md`, `patch_checks.py` (wrote the check results into the sheets), renderings of Chung Fig. S3 and Nakamura Supp. Fig. 1 used to read the stacks |

CSVs, converters and raw data were not touched.

## How it was checked

All commands under `bin/light`.

1. **`bin/light -- .venv/bin/python -I test/gt-sheets/test_sheets.py`**: 16 tests pass.
   * *All four sheets parse.* The reader enforces: closed top-level tables; every input key in the registry; every core key present (value or `"not stated"`); every input a record `{value, source}` with a source code defined in `[sources]` and no reference to a hypothesis;
     layer fields, roles, unique names, exactly one primary well whose thickness equals `well_width_nm`; each calculated value re-evaluated from its expression over the stated layers (relative 1e-9); each hypothesis named `H_*`, with
     `value` xor `scan`, non-empty `basis` beginning with a source code, an `error`, a `check` (method, against, status, result), and `fills` only inputs that are `"not stated"`.
   * *Inputs contain no calculated or trace fields.* All input keys are registry keys; none contains a calculated/trace word; no calculated number equals a stated input or a layer thickness (Chung 256, 259.395, 284.395; Nakamura 87, 102, 48.5 are not layers).
   * *Layers are single-layer thicknesses.* Chung s1 = 136 nm, s2 = 120 nm (no 256); Nakamura 65 nm only on the cap side, 45 nm on both sides, delta planes carry no thickness, no invented lower 65 nm layer, no 87 nm layer.
   * *Calculated values recomputed independently in the test* (Chung 136 + 120 = 256; + 1.98 + 2.83/2 = 259.395; + 25 = 284.395. Nakamura 45 + 2 + 13 + 2 + 25 = 87; + 15 = 102; 15 + 25 + 2 + 6.5 = 48.5, against the *stated* 48).
   * *Every modelled value has a hypothesis name, a basis (source code + location) and a check entry; no placeholder remains; mobility checks exist only where a mobility is stated; the non-independent ones are labelled* (`independent_of_stated_mobility = false` for T-A and T-B background).
   * *Modelled never returned as input.* In all four sheets `input()` of donor density and background density raises `NotStated`, `get_si` returns `None`, `input("modelled.H_x")` raises `SheetError`; Nakamura's density `input()` raises, `hypothesis("H_density")` returns the labelled 0.7 × 10¹¹.
   * *Trace metadata equals the CSV* (B min, B max, number of points for all 11 CSVs; the set of `trace` sections equals the set of CSVs on disk).
   * *The schema refuses 24 synthetic violations* (calculated or trace field in inputs, hypothesis source in an input, unknown source code, unknown-input spelled "n/a" or "Not stated", missing core key, number as text, missing source, a hypothesis that fills a stated input, no check, no basis, basis without a source code,
     name not `H_*`, value and scan together, bad check status, stored calculated value differing from its expression, expression using an unlisted layer, two primary wells, well width differing from its layer, layer without thickness, duplicate layer, unknown table, wrong version); the unmodified sheet passes.
   * *Python and Julia readers agree* on all four sheets: a canonical dump (inputs, not-stated list, layers, calculated values, hypotheses with `fills`, `interprets`, value or scan; numbers as `%.12g`) is identical.
   * *The dis-donors adapter below works with the current `dis_donors.Sheet`:* Chung's `d_s` = 259.395 nm comes from the calculated value and everything unknown stays `None`; Csáthy's `d_s`, `n_d`, `n_bg` stay `None` until a named hypothesis is passed explicitly; a hypothesis the sheet does not define, or one that would overwrite a calculated value, is refused.
2. **`bin/light -- julia --project=. test/gt-sheets/runtests.jl`**: 229 assertions pass (parse, SI, never-filled unknowns, calculated, hypotheses, 8 refusals).
3. **Mobility checks** (below): the dis-donors normalisation is validated against the C22 formula in the thin limit (agreement 0.1% in the remote term, 3% in the background term at w = 0.5 nm), so the 40% gap at w = 50 nm is finite-thickness physics, not a normalisation error.
4. **Source reading.** Every input value was read against the local source: Csáthy (`refs/hussain-2025-…/paper.txt` Methods, Fig. 1 caption; `refs/huang-2024-…/paper.txt` Methods); Chung (`paper.txt` Fig. 3 caption, Methods; supplement Table S1 and Fig. S3, **rendered and viewed**: the stack, thicknesses and symmetric drawing);
   Pan (`paper.txt` p. 1–2); Nakamura (`paper.txt` Methods and SI; Supp. Fig. 1 **rendered and viewed**; and the **journal** Methods and main text, fetched as a public PDF, see References fetched).

## Results

### What moved out of the input sections (round-2 issue 3)

| old location | old content | now |
|---|---|---|
| Nakamura `[structure]` | `delta_doping_to_primary_well_edge_nm = 87` (45 + 2 + 13 + 2 + 25) | `calculated.delta_plane_to_primary_well_edge_nm` (expression over stated layers), `…_centre_nm = 102`; the stated 48 nm setback stays an input beside its calculated 48.5 |
| Chung `[structure]` | `barrier_thickness_sum_nm = 256`, `doping_layer_centre_from_well_edge_nm = 259.395` | `calculated.barrier_thickness_sum_nm`, `donor_layer_centre_from_well_edge_nm` (= 256 + 1.98 + 2.83/2), `well_centre_to_donor_layer_centre_nm = 284.395`, each with its reference plane |
| Nakamura `[measurement]` | `other_ranges_T`, `low_field_data`, `Rxy_sign`, `B_range_T` | `[trace.*]` (one section per CSV with B range and point count; `trace.coverage`) |
| Csáthy `[measurement]` | `B_range_T`, `Rxy_sign`, `thermal_cycles` (with the 7/11 matched-point fields) | `[trace.rxx]`, `[trace.rxy]`, `[trace.derived_checks]` |
| Chung, Pan `[measurement]` | `B_range_T`, `Rxy` remarks | `[trace.*]`; Pan's range is the digitised 5.99764–14.6052 T, Chung's lower end 0.00002 T |
| `[source_notes]`, `[validation_references]` | other samples' values, published calculations, mobility-based impurity estimates, trace-derived checks | `[context]` (never used) and `[trace.derived_checks]` |
| Csáthy `[structure]` | `type … symmetric`, C21-series barrier/spacer/doping/cap/growth temperature as `"not stated"` text carrying values | `"not stated"` only; the C21-row values enter *only* through the hypothesis `H_spacer`, with the n = 1.15 / 1.00 rows and the interpolation shown |

### Nakamura stack (item 3 of the task)

ED Fig. 1 (Supp. Fig. 1 of arXiv v1, rendered and read): 10 nm GaAs cap; **65 nm** Al₀.₃₆Ga₀.₆₄As; **Si δ plane**; **45 nm** Al₀.₃₆Ga₀.₆₄As; 2 nm AlAs; 13 nm GaAs (top screening well); 2 nm AlAs; 25 nm AlGaAs; 30 nm GaAs (primary);
25 nm AlGaAs; 2 nm AlAs; 13 nm GaAs (bottom screening well); 2 nm AlAs; **45 nm** AlGaAs; **Si δ plane**; substrate (no thickness labelled below the lower plane). So 45 nm lies on *both* sides between a Si plane and the adjacent 2 nm AlAs; 65 nm is the cap-side layer beyond the upper plane only.
The sheet stores these as layers (no "asymmetric 65/45" description). The published Methods (journal p. 7, read in the public PDF; arXiv v1 Methods step (6) says the same for the bottom well) state that metal gates on the surface and back side deplete the screening layers in the vicinity
of the Ohmic contacts so that transport is probed in the main well without parallel conduction; this sentence is an *input* (`structure.bulk_parallel_conduction_statement`) with the qualifier that it concerns the contact vicinity, and **whether the screening wells are occupied away from the contacts remains open**
(hypothesis `H_screening_wells_empty` interprets the statement; its check is "pending", its error text says what the alternative would change). The journal main text's "d = 85 nm" donor–2DES distance is in `[context]` with its unspecified reference plane next to the calculated 87 nm (well edge) and 102 nm (well centre).

### Modelled hypotheses per sample (what the pipeline needs and the sheets do not state)

All numbers below are values in the sheets; "mobility check" is the zero-field Born mobility of the same model against the sample's own stated mobility (never used to choose a value).

| hypothesis | csathy-711 (T-A) | chung-2021-n1.0 (T-B) | nakamura-2020 (T-C) | pan-2003-n1.0 |
|---|---|---|---|---|
| `H_envelope` | infinite square well, 49 nm (E₁ = 2.3 meV, E_F = 3.6 meV) | square well 50 nm (2.2, 3.6 meV) | square well 30 nm (E₁ = 6.2, E_F = 2.5 meV) | square well 50 nm |
| `H_donor_sheet` (total ionised donors, both sides) | scan n = 1.01e11, 3.0e11 cm⁻² | scan 1.0e11, 3.0e11 | 0.7e11 (= H_density; screening wells empty) | scan 1.0e11, 3.0e11 |
| `H_background_GaAs` / `_AlGaAs` | scan 1.0–1.25e13 / 2.0–2.5e13 cm⁻³ (C22 Fig. 2 caption, Eq. (2)–(3); C21 ~1e13) | same | same (different MBE facility: no source for the transfer) | same (a later Princeton series: independent of this sample's mobility) |
| donor distance | `H_spacer` scan d_s = 217.395, 256.595, 259.395 nm (C21-SI Table S1 rows 1.15 and 1.00 + 3.395 nm stack) | **calculated** 259.395 nm from stated layers; `H_donor_plane` (sheet at the nominal Si:GaAs centre) | **calculated** 87 nm (edge) / 102 nm (centre), through two screening wells | `H_spacer_plane` scan 195, 220 nm (reference plane of the stated "~2200 Å" not stated) |
| `H_density` | stated | stated | **0.7e11 cm⁻²** (the source's own simulation assumption; not the trace-derived 0.718e11) | stated |
| `H_temperature` | stated (7.6 mK) | stated (30 mK) | scan 10–22 mK (interferometer values; bulk sweep unstated) | stated (35 mK) |
| `H_roughness_omitted` | omitted | omitted | omitted | omitted |
| geometry | `H_vdp_corner_contacts` (vdP wiring stated; shape, contacts, R_xx configuration modelled) | `H_vdp_corner_contacts` (square 4 × 4 mm typical stated; contacts modelled) | `H_geometry` (two cases, unresolved) | `H_geometry` |
| `H_screening_wells_empty` | — | — | open | — |

### Mobility checks (the stage-1 check: zero-field mobility from the sheet's model against the sample's stated mobility)

`src/gt-sheets/mobility_check.py` (2.5 min). Inputs through the reader; scan values from the sheets; T = 0 Born approximation, RPA screening, roughness omitted, materials `data/materials/gaas.toml`.
Two implementations: **dis-donors** (finite-thickness square-well envelope; remote sheet and background in the well and both barriers as three terms; `dis_donors.py` working copy sha256 `18ad65af…`, repo HEAD 9ed38b0 at run time; the module is a draft under revision) and the **C22 formula** (Eqs. (1)–(4), zero-thickness layer, written independently from the paper).
Background pairs (GaAs, AlGaAs) in cm⁻³: low (1.0e13, 2.0e13) and high (1.25e13, 2.5e13). Transport mobility μ in 10⁶ cm²/Vs. Full table: `scratch/gt-sheets/mobility_check.csv` (24 rows).

| sample | d_s (nm) | N_d (cm⁻²) | bg pair | stated μ | dis-donors μ | remote-only | background-only | τ_q (ps) | C22 μ |
|---|---|---|---|---|---|---|---|---|---|
| csathy-711 | 256.595 | 1.01e11 | low | 35 | 25.9 | 407 | 27.7 | 7.7 | 42.1 |
| csathy-711 | 256.595 | 1.01e11 | high | 35 | 21.0 | 407 | 22.1 | 7.6 | 34.3 |
| csathy-711 | 256.595 | 3.0e11 | low | 35 | 23.0 | 137 | 27.7 | 2.7 | 35.6 |
| csathy-711 | 256.595 | 3.0e11 | high | 35 | 19.1 | 137 | 22.1 | 2.7 | 29.9 |
| csathy-711 | 217.395 / 259.395 | 1.01e11 | low | 35 | 25.0 / 26.0 | 257 / 419 | 27.7 | 6.6 / 7.8 | 40.0 / 42.2 |
| chung-2021-n1.0 | 259.395 | 1.0e11 | low | 36 | 25.7 | 419 | 27.4 | 7.8 | 41.9 |
| chung-2021-n1.0 | 259.395 | 1.0e11 | high | 36 | 20.8 | 419 | 21.9 | 7.7 | 34.2 |
| chung-2021-n1.0 | 259.395 | 3.0e11 | low | 36 | 22.9 | 140 | 27.4 | 2.7 | 35.5 |
| chung-2021-n1.0 | 259.395 | 3.0e11 | high | 36 | 18.9 | 140 | 21.9 | 2.7 | 29.8 |
| pan-2003-n1.0 | 195 / 220 | 1.0e11 | low | 10 | 24.0 / 24.8 | 191 / 265 | 27.4 | 6.1 / 6.7 | 38.0 / 39.9 |
| pan-2003-n1.0 | 195 / 220 | 1.0e11 | high | 10 | 19.7 / 20.2 | 191 / 265 | 21.9 | 6.0 / 6.7 | 31.5 / 32.8 |
| pan-2003-n1.0 | 195 / 220 | 3.0e11 | low | 10 | 19.1 / 20.9 | 64 / 88 | 27.4 | 2.1 / 2.3 | 28.2 / 31.5 |
| pan-2003-n1.0 | 195 / 220 | 3.0e11 | high | 10 | 16.3 / 17.6 | 64 / 88 | 21.9 | 2.1 / 2.3 | 24.5 / 26.9 |

Ranges over each whole scan: Csáthy dis-donors 17.6–26.0 (stated 35), C22 26.9–42.2; Chung dis-donors 18.9–25.7 (stated 36), C22 29.8–41.9; Pan dis-donors 16.3–24.8 (stated 10), C22 24.5–39.9.

What this says, plainly:

* **T-A and T-B: the check fails with dis-donors.** No scan value comes within 25% of the stated mobility (closest ratio 0.74 for Csáthy, 0.71 for Chung); roughness is omitted and can only lower μ further, so the omission is not the cause. The mobility is dominated by the **background** term (background-only 22–28 vs remote-only 87–419 × 10⁶): the donor hypotheses (`H_donor_sheet`, `H_spacer`, `H_donor_plane`) are *not tested* by the stated mobility (its changes with them are ≤ 20%, ≤ 4% for d_s).
* **The C22 thin-layer formula brackets the stated mobilities** (26.9–42.2 vs 35; 29.8–41.9 vs 36; the single combination d_s = 256.6, N_d = n, high pair gives 34.3 vs 35). That agreement is expected and is **not independent**: C22's background densities were obtained by fitting mobilities of the same sample family *with that formula*, so they are formula-dependent fit parameters. Used in a finite-thickness model they give a different mobility.
* **The finite-thickness effect is large at w = 50 nm** and is the difference between the two columns: the same inputs at w = 0.5 nm give agreement of 0.999 (remote) and 0.973 (background); at 2, 10, 50 nm the dis-donors / C22 ratios are 0.995/0.934, 0.978/0.782, 0.899/0.595 (remote/background). The neglected Hartree potential (E₁ ≈ E_F) is *not* in either column.
* **Diagnostic, not an input.** The GaAs background density (AlGaAs scaled with it) that would reproduce the stated mobility at the central donor hypothesis is 7.2e12 cm⁻³ (Csáthy) and 7.0e12 cm⁻³ (Chung) in dis-donors, 1.22e13 and 1.18e13 cm⁻³ with the C22 formula. Using such a value as a model input would turn the mobility from a check into a calibration; that decision is the advisor's, not this node's.
* **Pan:** dis-donors *over*-predicts μ by a factor 1.6–2.5 (stated 10). The C22 values are from a later series, so this mismatch is independent of Pan's mobility: the model with this background misses 40–60% of the rate for this 2003 sample (a more disordered growth is plausible, but no source quantifies it, so no larger background is adopted). Pan has no target role.
* **T-C:** no density and no mobility are stated; there is no mobility check. `H_density = 0.7e11` puts ν = 1/3 at 3nh/e = 8.685 T, at the **lower edge** of the measured low-R_xx window (8.673–9.152 T; longest contiguous run 8.697–9.147 T); the trace-derived density 0.718e11 (window midpoint) is a check of that value and is deliberately not used because it would calibrate the field axis on the trace to be predicted.

### Exact change dis-donors' `load_sheet` must make (not applied; `src/dis-donors/` belongs to Muse)

The current `load_sheet` real-sheet branch (`if "electrons" in d:`) reads top-level `[electrons]`, `[structure]`, `[measurement]` with keys (`n_cm2`, `mobility_cm2Vs`, `doping_layer_centre_from_well_edge_nm`, `donor_density_cm2`, …) that no longer exist; with schema v1 it must go through the reader. The adapter below is the code exercised in `test/gt-sheets/test_sheets.py::test_dis_donors_adapter` against the current `dis_donors.Sheet`.

```python
# --- src/dis-donors/dis_donors.py, top of file -------------------------------------------------------
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gt-sheets"))
import sheets as gt_sheets                      # schema v1 reader (data/samples/SCHEMA.md)

# --- load_sheet: new first branch; the old `if "electrons" in d:` branch is deleted --------------------
def load_sheet(path, hypotheses=None):
    """... `hypotheses`: {hypothesis name: value} chosen EXPLICITLY by the caller from the sheet's [modelled]
    section (units of the sheet: nm, cm^-2, cm^-3). Unknown inputs stay None; nothing is defaulted."""
    with open(path, "rb") as f: d = tomllib.load(f)
    if "inputs" in d:                           # sample sheet, schema v1
        gs = gt_sheets.load(path); chosen = hypotheses or {}
        w = gs.get_si("structure.well_width_nm")
        calc = gs.calculated_values
        d_s = calc["donor_layer_centre_from_well_edge_nm"].value * 1e-9 if "donor_layer_centre_from_well_edge_nm" in calc else None
        n_d = gs.get_si("structure.donor_sheet_density_per_cm2")      # None unless the source states it
        n_bg = gs.get_si("structure.background_impurity_density_per_cm3")
        for name, val in chosen.items():
            gs.hypothesis(name)                                       # KeyError if the sheet does not define it
            if name == "H_donor_sheet":                assert n_d is None;  n_d = val * 1e4     # cm^-2 -> m^-2
            elif name in ("H_spacer", "H_spacer_plane"): assert d_s is None; d_s = val * 1e-9   # nm -> m
            elif name == "H_background_GaAs":          assert n_bg is None; n_bg = val * 1e6    # cm^-3 -> m^-3 (single region only)
        return Sheet(name=gs.identity["name"], n=gs.get_si("electrons.n_per_cm2"), d_s=d_s, n_d=n_d, n_bg=n_bg, bg_slab=None,
                     temperature_K=gs.get_si("measurement.temperature_mK"),
                     subband_type="square-well" if w else "fang-howard", width=w,
                     measured_mu_cm2Vs=gs.input("electrons.mobility_cm2_per_Vs") if "electrons.mobility_cm2_per_Vs" in gs.inputs else None,
                     measured_tau_q_ps=gs.input("electrons.quantum_lifetime_ps") if "electrons.quantum_lifetime_ps" in gs.inputs else None)
    ...                                         # flat test sheets as before
```

Notes for the fixer: (i) a v1 sheet has no `[roughness]` table (the top-level tables are closed), so roughness is absent and `lifetimes` totals are incomplete by `H_roughness_omitted`; (ii) `Sheet` has one `n_bg` and one `bg_slab`, but `H_background_GaAs`/`H_background_AlGaAs` are two regions (well; barriers on both sides), which
`mobility_check.py` handles by three `S_bg` terms — a `bg_regions = [(n_cm3, z0, z1), …]` field would remove that workaround; (iii) the donor sheet is one-sided in dis-donors; for two identical sides the mirror-symmetric `sin²` envelope gives the second sheet exactly the same form factor, so the total rate equals that of one sheet carrying the total `N_d` at `d_s`
(the thin-limit comparison, in which the C22 formula takes `N_RI` as the total of both sides, is consistent with this); (iv) `mu_stated` must stay a comparison only.


### Provenance tables (one per sample; every field → source location or hypothesis name)

Generated by `src/gt-sheets/make_provenance.py` from the reader. Status words follow `dictionary.tex` (*taken from the literature*, *modelled*) plus *calculated* (arithmetic on stated layers, expression in the sheet), *not stated*, and *trace metadata*.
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
| `inputs.measurement.piece_size_mm` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.structure.background_impurity_density_per_cm3` | not stated | not stated | the source does not state it; supplied only by: `H_background_GaAs`, `H_background_AlGaAs` |
| `inputs.structure.donor_sheet_density_per_cm2` | not stated | not stated | the source does not state it; supplied only by: `H_donor_sheet` |
| `inputs.structure.growth_substrate_temperature_C` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.structure.layers` | not stated | not stated | the source does not state it; supplied only by: `H_spacer` |
| `modelled.H_envelope` | infinite square well, width = inputs.structure.well_width_nm | modelled | model choice; basis: C22 Sec. V.1, text after Eq. (1) (p. 4); GAAS gaAs_band_edge_electron_mass (E_1 = pi^2 hbar^2 / 2 m* w^2); check: pending |
| `modelled.H_donor_sheet` | scan [1.01e+11, 3e+11] (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: C22 Sec. V.2, text around Eq. (4), p. 5 (N_RI >= n; Fig. 2(b) uses N_RI = n and 3.0e11 cm^-2); check: not possible |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C21 main text, Results (~1e13 /cm^3 residual impurity concentration in the GaAs QWs); C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); check: fail |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: fail |
| `modelled.H_spacer` | scan [217.395, 256.595, 259.395] (nm) | modelled | fills structure.layers; basis: C21-SI Table S1 rows n = 1.15e11 and n = 1.00e11 (s1 + s2 = 214 nm and 256 nm); C21-SI Fig. S3 (stack AlAs 1.98 / Si:GaAs 2.83 / AlAs 1.98 nm); H24 p. 1 (citing C21 for the sample generation); check: not possible |
| `modelled.H_roughness_omitted` | omitted | modelled | model choice; basis: C22 Sec. V.3, p. 6, and Fig. 2(c) (Delta = 2.83 or 5.67 Angstrom; Lambda = 30-340 Angstrom); check: fail |
| `modelled.H_vdp_corner_contacts` | square, corner contacts; R_xx = R_12,43 ; R_xy = odd part of R_13,24 | modelled | fills measurement.piece_shape, measurement.piece_size_mm, measurement.contacts, measurement.contact_configuration_of_traces; basis: H24 Methods, first paragraph (van der Pauw geometry); C21 Methods, Transport measurements (square, 4 mm x 4 mm typical; rho = pi R_ave / ln 2 at B = 0); check: pending |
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
| `inputs.structure.growth_substrate_temperature_C` | 640 (degC) ≈ | taken from the literature | C21 Methods, Sample preparation ('substrate temperature is typically T ~ 640 C during growth') |
| `inputs.measurement.temperature_mK` | 30 (mK) ≈ | taken from the literature | C21 Fig. 3 caption ('T ~ 30 mK') and Methods, Transport measurements (dilution refrigerator) |
| `inputs.measurement.wiring` | van der Pauw configuration (all electronic measurements of the paper) | taken from the literature | C21 Methods, Transport measurements |
| `inputs.measurement.piece_shape` | square ≈ | taken from the literature | C21 Methods, Transport measurements ('Our samples have a square shape') |
| `inputs.measurement.piece_size_mm` | [4, 4] (mm) ≈ | taken from the literature | C21 Methods, Transport measurements ('a typical size of 4 mm x 4 mm') |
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
| `inputs.structure.layers[superlattice]` | AlGaAs/GaAs x=0.24, 1100 nm | taken from the literature | C21-SI Fig. S3 ('100 stacks of 10 nm-Al0.24Ga0.76As/1.4 nm-GaAs', '~1100 nm') |
| `inputs.structure.layers[buffer_GaAs]` | GaAs, 500 nm | taken from the literature | C21-SI Fig. S3 ('GaAs buffer layer (500 nm)') |
| `inputs.structure.layers[substrate]` | GaAs(001), plane / no thickness stated | taken from the literature | C21-SI Fig. S3 ('GaAs (001) substrate') |
| `inputs.electrons.quantum_lifetime_ps` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.contact_configuration_of_traces` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.measurement.contacts` | not stated | not stated | the source does not state it; supplied only by: `H_vdp_corner_contacts` |
| `inputs.measurement.excitation_current_nA` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.excitation_frequency_Hz` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_length_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.measurement.hall_bar_width_um` | not stated | not stated | the source does not state it; supplied only by: — |
| `inputs.structure.background_impurity_density_per_cm3` | not stated | not stated | the source does not state it; supplied only by: `H_background_GaAs`, `H_background_AlGaAs` |
| `inputs.structure.donor_sheet_density_per_cm2` | not stated | not stated | the source does not state it; supplied only by: `H_donor_sheet` |
| `calculated.barrier_thickness_sum_nm` | 256 (nm) | calculated | `T("s1_top") + T("s2_top")`; from the well edge (interface of the 50.0 nm GaAs well with the Al0.12 barrier) to the first interface of the AlAs/Si:GaAs/AlAs stack; upper side as drawn |
| `calculated.donor_layer_centre_from_well_edge_nm` | 259.395 (nm) | calculated | `T("s1_top") + T("s2_top") + T("AlAs_top_b") + T("SiGaAs_top") / 2`; from the well edge to the nominal centre of the Si-doped GaAs layer; nominal thicknesses; assumes the stack order of Fig. S3 |
| `calculated.well_centre_to_donor_layer_centre_nm` | 284.395 (nm) | calculated | `T("s1_top") + T("s2_top") + T("AlAs_top_b") + T("SiGaAs_top") / 2 + T("well") / 2`; from the well centre to the nominal centre of the Si-doped GaAs layer |
| `modelled.H_envelope` | infinite square well, width = inputs.structure.well_width_nm | modelled | model choice; basis: C22 Sec. V.1, text after Eq. (1) (p. 4); GAAS gaAs_band_edge_electron_mass (E_1 = pi^2 hbar^2 / 2 m* w^2); check: pending |
| `modelled.H_donor_plane` | sheet at calculated.donor_layer_centre_from_well_edge_nm (259.395 n... | modelled | model choice; basis: C21-SI Fig. S3 right panel; C22 Eq. (4) (remote impurities as one sheet at distance s + w/2); check: not possible |
| `modelled.H_donor_sheet` | scan [1e+11, 3e+11] (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: C22 Sec. V.2, text around Eq. (4), p. 5 (N_RI >= n; Fig. 2(b) uses N_RI = n and 3.0e11 cm^-2); check: not possible |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C21 main text, Results (residual impurity concentration ~1e13 /cm^3 in the GaAs QWs); C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); check: fail |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: fail |
| `modelled.H_roughness_omitted` | omitted | modelled | model choice; basis: C22 Sec. V.3, p. 6, and Fig. 2(c) (Delta = 2.83 or 5.67 Angstrom; Lambda = 30-340 Angstrom); check: fail |
| `modelled.H_vdp_corner_contacts` | corner contacts; R_xx = R_12,43 | modelled | fills measurement.contacts, measurement.contact_configuration_of_traces; basis: C21 Methods, Transport measurements (van der Pauw; square, 4 mm x 4 mm; rho = pi R_ave / ln 2 at B = 0); check: pending |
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
| `inputs.structure.layers[delta_top]` | GaAs:Si delta, plane / no thickness stated | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: Si delta-doping (upper), dashed line |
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
| `inputs.structure.layers[delta_bottom]` | GaAs:Si delta, plane / no thickness stated | taken from the literature | N20-SI Supp. Fig. 1 (= ED Fig. 1 of the journal version), label: Si delta-doping (lower), dashed line; no AlGaAs thickness is labelled between it and the substrate |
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
| `modelled.H_density` | 7e+10 (cm^-2) | modelled | fills electrons.n_per_cm2; basis: N20-SI Supplementary Discussion 2 ('A 2DES of 0.7 x 10^11 cm^-2 is assumed'); N20J Methods, first paragraph (lower density than ref. 46); check: not possible |
| `modelled.H_donor_sheet` | 7e+10 (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: N20-SI Supplementary Discussion 2 (0.7e11 cm^-2 'sets the background charge q_donor'); check: not possible |
| `modelled.H_screening_wells_empty` | screening wells empty in the bulk region | modelled | interprets structure.bulk_parallel_conduction_statement; basis: N20J Methods, first paragraph (p. 7); N20 Methods, step (6) (arXiv v1); check: pending |
| `modelled.H_envelope` | infinite square well, width = inputs.structure.well_width_nm | modelled | model choice; basis: C22 Sec. V.1, text after Eq. (1) (p. 4); GAAS gaAs_band_edge_electron_mass; check: pending |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); C22 Sec. V.1, text after Eq. (1); check: not possible |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: not possible |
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
| `inputs.measurement.temperature_mK` | 35 (mK) ≈ | taken from the literature | P03 Fig. 1 caption ('T ~ 35 mK'); R_xx(T) at 35, 70, 95 mK in Fig. 2 |
| `inputs.measurement.piece_size_mm` | [5, 5] (mm) ≈ | taken from the literature | P03 p. 1, right column ('a size of about 5mm x 5mm') |
| `inputs.measurement.contacts` | indium beads annealed by rapid thermal annealing along the edge; nu... | taken from the literature | P03 p. 1, right column |
| `inputs.measurement.illumination` | red light-emitting diode at low temperatures; n and mu quoted after... | taken from the literature | P03 p. 1, right column |
| `inputs.measurement.excitation_frequency_Hz` | 7 (Hz) ≈ | taken from the literature | P03 p. 2, left column ('Conventional low frequency (~7 Hz) lock-in amplifier techniques') |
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
| `modelled.H_spacer_plane` | scan [195, 220] (nm) | modelled | interprets structure.delta_doping_distance_nm; basis: P03 p. 1, right column (distance ~ 2200 Angstrom; 500 Angstrom well); check: not possible |
| `modelled.H_donor_sheet` | scan [1e+11, 3e+11] (cm^-2) | modelled | fills structure.donor_sheet_density_per_cm2; basis: C22 Sec. V.2, text around Eq. (4), p. 5 (N_RI >= n; Fig. 2(b) uses N_RI = n and 3.0e11 cm^-2); check: not possible |
| `modelled.H_background_GaAs` | scan [1e+13, 1.25e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW); C22 Sec. V.1, text after Eq. (1); check: fail |
| `modelled.H_background_AlGaAs` | scan [2e+13, 2.5e+13] (cm^-3) | modelled | fills structure.background_impurity_density_per_cm3; basis: C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier); check: fail |
| `modelled.H_roughness_omitted` | omitted | modelled | model choice; basis: C22 Sec. V.3, p. 6, and Fig. 2(c); check: pending |
| `modelled.H_geometry` | scan [van der Pauw square, point contacts at the corners, contacts along the edge of a 5 mm x 5 mm piece (positions unspecified)] | modelled | fills measurement.wiring, measurement.piece_shape, measurement.contact_configuration_of_traces; basis: P03 p. 1, right column; check: not possible |
| `trace.rxx` | rxx.csv [5.99764, 14.6052] T, 897 pts | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |
| `trace.derived_checks` | rxx.csv | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |

## Unresolved / failed

* **Stage-1 mobility check fails for T-A and T-B with dis-donors** (above): predicted/stated 0.50–0.74 and 0.53–0.71, background-dominated, roughness omitted. The literature background densities are formula-dependent fits to mobilities of the same sample family, so even their agreement with the thin-layer formula is only a consistency result.
  Options for the advisor (not decided here): treat the background density as a *fitted nuisance parameter* determined by the stated mobility (then the mobility stops being a check and the independent stage-1 check must come from elsewhere — τ_q is not stated for any sample), or find an independent source of the background density. Either way the diagnostic values (7.2e12 and 7.0e12 cm⁻³ in dis-donors) are not in the sheets.
* **dis-donors is a moving target** (draft, round-1 FIX NEEDED, being edited): the numbers above are for the working copy sha256 `18ad65af…`; `mobility_check.py` must be re-run when dis-donors is accepted, and the check entries in the sheets refreshed (`scratch/gt-sheets/patch_checks.py` shows how they were written).
* **Hartree / self-consistent envelope not included** (E₁ ≈ E_F for all three wide wells); `H_envelope` is "pending". **Roughness omitted** (no stated parameters).
* **Donor hypotheses are untested by mobility** (background-dominated); the donor sheet density and the spacer of Csáthy remain unknown inputs filled by hypotheses of unknown accuracy. Csáthy's spacer is an interpolation in a *different* sample's table; wafer identity is not established.
* **Chung's mobility row** is matched to the Fig. 3 sample by density through the main-text pointer to Table S1 only; the lower side of the stack is "same symbols as the upper side" in Fig. S3.
* **Contact configuration of every trace is unknown**; `H_vdp_corner_contacts` and `H_geometry` are untested here (their check belongs to tr-local). No finite-field conversion exists for the van der Pauw traces, so absolute R_xx amplitudes remain uncomparable until one is justified.
* **Nakamura:** no density, no mobility, no bulk-sweep temperature, no geometry. `H_density = 0.7e11` places ν = 1/3 at the edge of the measured window; the occupation of the screening wells away from the contacts is open (journal Methods cover the contact vicinity only); a Matters Arising (doi:10.1038/s41567-023-02309-8) has not been read.
* **Registry limits.** Two regions of background impurities, a donor plane at a distance through other wells (Nakamura) and a two-sided stack are expressed through `layers`, `calculated` and hypotheses, not as first-class input keys; a new input key requires a registry change (schema version bump when rules change).
* **Not done:** the dis-donors change is described, not applied; the Julia consumers (tr-local, int-first-trace) were not changed; `refs/README.md` (tracked index) was not edited for the one source added.

## Proposed dictionary entries

* **Sample sheet: input / calculated / modelled / context.** A *sheet input* is a value the sample's own source states (with source location), or the string "not stated"; a *sheet-calculated value* is arithmetic on stated inputs with its reference plane; a *hypothesis* is a named modelled assumption `H_*` with basis, error and check; *context* is never used. (The dictionary's status words stay derived / computed / taken from the literature / modelled; a sheet-calculated value reports as "derived from stated inputs".)
* **Spacer d_s, reference plane.** In the Growth-sheet entry replace "spacer thickness" by: *d_s is the distance from the nearer well edge to the centre of the ionised-donor sheet; sources use other reference planes (Pan: not stated; Nakamura: through two screening wells, 87 nm to the edge / 102 nm to the centre) and a sheet states which one it gives.*
* **Donor sheet density N_d** in the Growth-sheet entry: *total ionised donor sheet density of both sides together*; a double-sided structure with identical sides is modelled as one sheet carrying N_d at d_s.

## References fetched

* `refs/nakamura-2020-bulk-edge-natphys/journal_manfragroup.pdf` (+ `journal_manfragroup.txt`, pymupdf text; PDF sha256 `3b25826ac30a441f0f9eb4dbbb80e9ed3107cc30fde4eb385f9f0beadc68bc22`): the public copy of Nakamura et al., Nature Physics 16, 931 (2020) at `https://manfragroup.org/wp-content/uploads/2020/09/Direct-observation-of-anyonic-braiding-statistics-1.pdf`, for the journal Methods (p. 7: surface and back gates deplete the screening layers near the Ohmic contacts; temperatures; excitation; bias-cool; the lower density than ref. 46) and the main-text "d = 85 nm" (journal p. 932). Not in `refs/README.md` (tracked index; not edited by this node).
