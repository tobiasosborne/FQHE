# Review of cal-csathy-711 — round 1
Reviewer: Claude Sonnet 5.5
Verdict: ACCEPT (stage-1 PROVISIONAL; minors only)

Scope: the six points of the brief. Not re-derived here: the dis-donors-2 Born kernel itself (accepted node) and the
xv-mobility claims quoted in the entry (1.16–1.27 bias; 1.22–1.26 × Born). xv-mobility is unreviewed, so those numbers are
carried as the author's hypothesis text, not as established.

## Major issues
None.

## Minor issues and nits
1. **The round-trip test is positive-only; the "holes closed" property is not asserted.** `test_roundtrip.py` loads the
   sheet only with `CENTRAL` choices. It passes at 2e-16, and it would fail if the entry, the unit, the geometry or the sheet's
   central donor/setback changed (see Checked, mutations M1–M5). But nothing in it asserts that another donor/setback choice
   is caught. I ran that case: `disorder.load_sheet(sheet, {H_donor_sheet: 3e11, H_spacer: 256.595})` still loads with
   `status = calibrated` and gives μ = 29.93e6 (−14.5 %); (central, 217.395 nm) gives 33.33e6 (−4.8 %); (3e11, 217.395) gives
   26.55e6 (−24.2 %). `verify_roundtrip` does raise on all three, so the check exists. The adapter does not enforce it. The
   hole is therefore closed only for callers that run `verify_roundtrip` or compare against `born.json`. `int-first-trace`
   does the latter (`potential.py:43-44` asserts donor and setback equal the JSON). **Add** to the test: three
   `pytest.raises(ValueError)` cases (other donor, other setback, unit `m^-3`) via `verify_roundtrip`. This is a
   few lines and makes the guarantee a tested one.
2. **Donor density, setback, mechanism list and unit are recorded only in prose.** `params` holds just `barrier_over_well` and
   `barrier_depth_nm`. Donor (1.01e11 cm^-2), setback (256.595 nm) and "roughness excluded" sit in `reasoning`, and in
   `born.json` (`n_d_total_cm2`, `setback_from_well_edge_nm`, `excluded`). They are tested only through string equality of
   `reasoning` with the refit, and `born.json` is not read by the test. Unit `cm^-3` is a structured field and is tested.
   Better: put `donor_cm2`, `setback_nm`, `mechanisms = ["remote","background"]` into `params` (or have the test assert them
   against `born.json`). The adapter ignores extra params keys, so this would not break it.
3. `params.barrier_depth_nm = 200.00000000000003` is a float artefact of the unit round trip. Harmless (adapter compares at
   tolerance), but 200.0 would be cleaner.
4. `error` says "Uncertainty from the fixed inputs is unquantified", yet the node's own table quantifies the donor/setback
   spread (4.71–7.25e12, −34.8 % / +0.28 %). Say "quantified only over the declared scan, in the node".
5. `born.json` records `commit = 9853163` (parent of the node commit; the working files are hashed and the hashes match the
   tree). Fine, but `cb224d5` is what a reader will look for.
6. `error` and the node carry the xv-mobility numbers (×1.16–1.27, ×1.22–1.26) as fact about an unreviewed node. The label
   "(unreviewed)" is there. Keep it, and update when xv-mobility is reviewed.

## Checked
Tests: `bin/light -- .venv/bin/python -m pytest -q -p no:cacheprovider test/cal-csathy-711` → 1 passed (10.2 s).

1. **Round trip.** `verify_roundtrip` does the right thing: it loads through `sheets.load` → `disorder.load_sheet(sheet, CENTRAL)`,
   compares stored value, unit and params with the writer, requires provenance `calibrated`, and compares a **direct forward
   Born quadrature** (`rates(model, direct=True)`) with 35e6 at rel 1e-5. That route is independent of the linear-rate inversion
   that produced the density. I get μ = 35000000.00000001, error 2.2e-16 (reproduces the claim). Mechanism set: the test
   asserts `not model.sheet.has_roughness` and `excluded == ["roughness (no explicit [roughness] table)"]`; the adapter
   refuses any sheet where `H_roughness_omitted` is not `omitted`. Mutations of a copy of the sheet (`scratch/review-cal-csathy-711/mut.py`):
   - M1 unit `m^-3`: `verify_roundtrip` ValueError ("stored density, unit or geometry differs").
   - M2 value 7.2297e18 (as m^-3 number, unit cm^-3): ValueError.
   - M3 value +1 %: ValueError.
   - M4 `barrier_over_well` 1.0: ValueError.
   - M5 `barrier_depth_nm` 400: adapter `UnsupportedSample` (geometry mismatch with `H_background_regions`).
   - M6 `H_roughness_omitted` ≠ omitted: `UnsupportedSample`.
   - Other donor/setback choices: see minor 1.
2. **Explicit record.** Donor 1.01e11 cm^-2, setback 256.595 nm, mechanisms (remote + background; roughness excluded), unit
   cm^-3 and barrier depth 200 nm / ratio 2 are all in the entry (structured: unit, depth, ratio; prose: donor, setback,
   mechanisms; see minor 2).
3. **Labelling.** Statement starts "CALIBRATED (PROVISIONAL)"; `kind = "calibrated"`; `calibrated_on` names μ(B=0) with the
   H25/H24 source; `H_Born_in_well` and the xv-mobility bias are in `error`. `provenance()` lists
   `modelled.H_background_calibrated` as `calibrated`, and the model's background provenance is `calibrated` ("no longer a check").
   The test asserts that no hypothesis checks against `input:electrons.mobility_cm2_per_Vs`. All retired mobility checks are
   `against = "none stated"`, `status = "not possible: …"`.
4. **Retired entries.** Parsed the "Before" block of the node and tested each of the 7 TOML tables
   (`H_background_GaAs`, `…AlGaAs` and their checks; `H_donor_sheet`, `H_spacer`, `H_roughness_omitted` checks) for verbatim
   substring presence in `git show cb224d5^:data/samples/csathy-711/sheet.toml`: 7/7 verbatim (`verb.py`). The diff of
   `sheet.toml` touches no `[inputs.*]` table, only `[modelled.*]` removals, the three check rewrites and the new entry.
5. **Numbers.** Re-ran the central fit, the six-point donor/setback scan and the four-point scale table without rewriting
   `runs/` (`repro.py`). Central 7.229666143e12 cm^-3 (barrier 1.445933229e13) matches. The scan rows match the node table to
   all printed digits: min 4.710428683e12 (3e11, 217.395) is 34.8 % below the central fit, max 7.249957723e12 is +0.28 %.
   The scale table matches: μ = 64.45576, 35.00000, 28.49012, 18.28647 (1e6 cm²/Vs); τ_q = 7.89506, 7.77618, 7.71807, 7.54883 ps.
   `born.json` values equal the recomputed ones, and its file hashes equal the current `sha256sum` of calibrate.py,
   sheet.toml, disorder.py, sheets.py and dis_donors.py. Note that the scan fits each point with N_d and d_s changed but the
   same exclusion set; at the scan points the stored entry is not the one used, as intended.
6. **SdH check.** Correctly reported as not possible from this trace: sheet `B_min_T = 2.0` for both traces ("does NOT include
   … B < 2 T"), `quantum_lifetime_ps = "not stated"`; the entry's own check is `pending`. The ×1 prediction τ_q = 7.776 ps is the
   number to test, conditional on the 200 nm cut-off. The node says so.

Not part of this verdict: the three legacy gt-sheets tests (known, being fixed).
