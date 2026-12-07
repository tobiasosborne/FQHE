# cal-csathy-711 — provisional background calibration (draft)

## Statement

Invert the dis-donors-2 Born mobility on the stated zero-field mobility of `csathy-711`,
conditional on the central donor-density and setback hypotheses. The fitted density is
**CALIBRATED (PROVISIONAL)** under the advisor's 2026-12-07 ruling.

The fit uses the sheet's stated electron density of 1.01 × 10¹¹ cm⁻², 49 nm well and
μ(B=0) of 35 × 10⁶ cm²/(V s) (H25 Methods, first paragraph). The central modelled
inputs are the total donor density of 1.01 × 10¹¹ cm⁻² and setback of 256.595 nm from
the well edge. The accepted [dis-donors-2](dis-donors.md) writer inverts its transport
rate with the sum of rates from the remote donors and the well and barrier backgrounds.
It uses the sheet's infinite-well envelope, uncorrelated donors and effective-sheet
reduction, with T = 0 Born/RPA scattering. The AlGaAs density is twice the GaAs
density and applies over 200 nm on each side under `H_background_regions`.

- **H_Born_in_well.** Born approximation for in-well background scatterers; xv-mobility
  (unreviewed) measures a bias in n_bg of ×1.16–1.27 toward higher density with
  beyond-Born scattering. Its exact mobility is 1.22–1.26 × Born at the comparison
  points with in-well background. The independent Born implementations agree in
  mobility to 2.3 × 10⁻⁴ relative over all 16 points, the basis for passing
  `gate_passed=True` under the provisional ruling. [xv-mobility](xv-mobility.md)
- **H_roughness_omitted.** Interface roughness and alloy roughness are the omitted
  mechanisms whose mobility deficit is absorbed into n_bg. The writer received
  the model's exact `accept_excluded = ["roughness (no explicit [roughness] table)"]`.

## What was built

- [Sample sheet](../data/samples/csathy-711/sheet.toml) with the writer's
  calibrated entry and the schema-required retirement of the superseded checks.
- [Calibration script](../src/cal-csathy-711/calibrate.py) and
  [real-sheet round-trip test](../test/cal-csathy-711/test_roundtrip.py).
- [Born sensitivity output](../runs/cal-csathy-711/born.json) with fit inputs,
  exclusions, mobility error, generation commit `9853163` and working-file hashes.

Resume from the sheet entry with these commands from the repository root. The run
recomputes the central fit, verifies it against the sheet, regenerates the JSON
and prints the six donor-scan rows for the node table.

```bash
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/cal-csathy-711/calibrate.py
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider test/cal-csathy-711
```

To regenerate the writer fragment for a re-run after dependency changes, use the
command below. If the fragment changes, replace the two calibrated tables in the
sheet and in the rollback record, then rerun the verification and sensitivity commands.

```bash
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/cal-csathy-711/calibrate.py --entry-only
```

## How it was checked

The writer's TOML was loaded with `sheets.load` and `disorder.load_sheet` using
the same central donor choices as the inversion. The adapter's direct forward
Born quadrature gave μ = 35,000,000.000000007 cm²/(V s), with absolute relative
error 2.22 × 10⁻¹⁶ against the stated mobility and tolerance 10⁻⁵. Both the reader
and the adapter report background status `calibrated`. The test verifies the
fit's unit and geometry, its recorded choices and exclusions, and that no entry
uses the measured mobility as a check. It passed in 7.49 s under `bin/light`.
The test also passed in 3.54 s in a clean export with the calibration files
overlaid. The Julia sheet reader separately loaded the same calibrated entry
with the declared cm⁻³ unit.

The reader rejected a trial that appended the fit to the original sheet because
`H_background_GaAs` already supplied the well density. Removing both background
scans exposed the check-target guard on the remaining mobility checks. The
migration below resolves both guards. The 200 nm geometry gives the writer and
adapter one slab per side and avoids the 400 nm segmentation difference in the
[gt-sheets-2 round-2 review](../reviews/gt-sheets-2.md).

## Results

The provisional central solution is **7.229666143 × 10¹² cm⁻³ in the well** and
**1.445933229 × 10¹³ cm⁻³ in the barriers**. Each row below independently inverts
the same measured mobility at the corresponding donor hypotheses. The span is
4.7104–7.2500 × 10¹² cm⁻³ in the well and 9.4209 × 10¹²–1.4500 × 10¹³ cm⁻³ in
the barriers. The minimum is 34.8% below the central fit and the maximum is
0.28% above it.

| Total donor density (cm⁻²) | Setback from well edge (nm) | Well n_bg (cm⁻³) | Barrier n_bg (cm⁻³) |
|---:|---:|---:|---:|
| 1.01e+11 | 217.395 | 6.832850582e+12 | 1.366570116e+13 |
| 1.01e+11 | 256.595 | 7.229666143e+12 | 1.445933229e+13 |
| 1.01e+11 | 259.395 | 7.249957723e+12 | 1.449991545e+13 |
| 3.00e+11 | 217.395 | 4.710428683e+12 | 9.420857366e+12 |
| 3.00e+11 | 256.595 | 5.889088764e+12 | 1.177817753e+13 |
| 3.00e+11 | 259.395 | 5.949360784e+12 | 1.189872157e+13 |

For `int-first-trace`, scale the densities in both background regions while
holding the central donors fixed. The ×1.25 run represents the beyond-Born
density correction as a sensitivity point with Born scattering. The low-field
SdH check will test the ×1 prediction **τ_q = 7.77618 ps** for the 200 nm model.

| Background density multiplier | Born μ (10⁶ cm²/(V s)) | Born τ_q (ps) |
|---:|---:|---:|
| 0.5 | 64.45576 | 7.89506 |
| 1 | 35.00000 | 7.77618 |
| 1.25 | 28.49012 | 7.71807 |
| 2 | 18.28647 | 7.54883 |

## Unresolved / failed

- The low-field SdH check is pending. The sample's sheet gives no measured τ_q,
  and the supplied longitudinal trace starts at 2 T. The quantum lifetime depends
  on the 200 nm barrier cut-off under `H_background_regions`.
- The gt-sheets-2 round-2 verdict is rejected. The tested result is for the exact
  fixed choices and mechanism set recorded above. The adapter still accepts a
  different donor choice for the same calibrated entry.
- Three targeted legacy Python tests fail on the migrated sheet. They assert an
  empty calibration, require the retired scan pair, or build a fixture from the
  live sheet and pass choices for the retired background hypotheses. The affected
  test names are `test_no_sheet_is_calibrated_yet`,
  `test_mobility_scan_uses_the_sheets_hypotheses` and
  `test_writer_reader_adapter_roundtrip_matching_depth`.

## Proposed dictionary entries

None.

## References fetched

None. The stated inputs were cross-checked in the local H25 Methods, first paragraph.

## Sheet migration and rollback

Both background scan hypotheses and their checks were removed. The three remaining
checks formerly against mobility were retired with `against = "none stated"`. Their
methods each use mobility and cannot be re-pointed as written. The calibrated entry
carries the existing SdH check from the writer. For rollback, remove the calibrated
entry, restore the two scan entries immediately before `H_spacer`, and replace the
three retired check tables with the tables below.

### Before

```toml
[modelled.H_background_GaAs]
fills = ["structure.background_impurity_density_per_cm3"]
supplies = ["background_density_GaAs_per_cm3"]
unit = "cm^-3"
scan = [1.0e13, 1.25e13]
central = 1.25e13
statement = "Residual (background) ionised impurity density inside the GaAs well, uniform, scanned between 1.0e13 and 1.25e13 cm^-3."
reasoning = "Two published estimates for the growth series that H24 cites for this sample generation (C21): ~1e13 cm^-3 (C21) and 1.25e13 cm^-3 (C22 Fig. 2(a) caption). That this sample was grown in the same chamber under the same conditions is NOT stated."
basis = ["C21 main text, Results (~1e13 /cm^3 residual impurity concentration in the GaAs QWs)", "C22 Fig. 2 caption (p. 4) and Eq. (2) (1.25e13 /cm^3 in the GaAs QW)"]
error = "The pairs, the barrier depth and the donor statistics are defined once in H_background_regions / H_donor_statistics and shared by the check and its consumer. Both values were obtained from mu(n) data of the same sample family (C22 Fig. 2(a) fit; C21 by mu(n) models), so that family's mobilities informed them. Whether this sample (or the 36e6 sample of C21 Table S1) is among the fitted data is not stated. The mobility check below is therefore a CONSISTENCY check, not an independent one."
independent_of_stated_mobility = false
[modelled.H_background_GaAs.check]
method = "as H_donor_sheet; additionally the independent implementation of C22 Eqs. (1)-(4) in src/gt-sheets/mobility_check.py"
against = "input:electrons.mobility_cm2_per_Vs"
status = "fail: with dis-donors no scan value gets within 25% of the stated mobility"
result = "dis-donors total mu = 17.6-26.0e6 cm^2/Vs over the whole scan (N_d, d_s, background), predicted/stated = 0.50-0.74, roughness omitted. The C22 thin-layer formula gives 26.9-42.2e6 (brackets 35e6) because C22 fitted these n_BI with that zero-thickness formula (the values are formula-dependent); not independent (independent_of_stated_mobility = false). Diagnostic only, NOT an input: the GaAs density that would reproduce 35e6 at d_s = 256.6 nm and N_d = n is 7.2e12 cm^-3 in dis-donors (AlGaAs scaled with it) and 1.22e13 cm^-3 with the C22 formula. dis_donors.py working copy sha256 18ad65af (repo HEAD 9ed38b0; dis-donors is a draft under revision, re-run after it is accepted)"

[modelled.H_background_AlGaAs]
fills = ["structure.background_impurity_density_per_cm3"]
supplies = ["background_density_AlGaAs_per_cm3"]
unit = "cm^-3"
scan = [2.0e13, 2.5e13]
central = 2.5e13
statement = "Residual ionised impurity density in the AlGaAs barriers, uniform, scanned between 2.0e13 and 2.5e13 cm^-3 (= 2 x the GaAs value of the same row)."
reasoning = "C22 argues Al is a getter, so the barrier can carry more impurities than the well, and uses 2.5e13 cm^-3 (twice its GaAs value). The lower scan value 2.0e13 is 2 x 1.0e13 and has NO source of its own."
basis = ["C22 Sec. V.1, text after Eq. (1) (Al as getter) and Fig. 2 caption, p. 4 (2.5e13 /cm^3 in the AlGaAs barrier)"]
error = "As H_background_GaAs; the factor 2 between barrier and well is an assumption of C22."
independent_of_stated_mobility = false
[modelled.H_background_AlGaAs.check]
method = "as H_background_GaAs"
against = "input:electrons.mobility_cm2_per_Vs"
status = "fail: as H_background_GaAs (the two background hypotheses are checked together)"
result = "see H_background_GaAs; background-only dis-donors mu = 27.7e6 (low pair) / 22.1e6 (high pair) alone is already below the stated 35e6"

[modelled.H_donor_sheet.check]
method = "zero-field mobility from dis-donors (remote + background terms) for each scan value, compared with the stated mobility; see nodes/gt-sheets.md, Mobility checks"
against = "input:electrons.mobility_cm2_per_Vs"
status = "not possible: every scan value fails the 25% tolerance mainly for background reasons (background-only mu 22-28e6 vs remote-only 87-419e6 cm^2/Vs), so the mobility cannot select N_d; N_d moves the prediction by up to 16% (24.99 vs 20.97e6 at d_s = 217.395 nm, low pair)"
result = "dis-donors total mu = 20.4-26.0e6 (N_d = n) and 17.6-23.2e6 (N_d = 3.0e11 cm^-2) over the other scans, vs stated 35e6; C22 thin-layer formula 32.9-42.2e6 and 26.9-35.8e6. dis_donors.py working copy sha256 18ad65af (repo HEAD 9ed38b0; dis-donors is a draft under revision, re-run after it is accepted)"

[modelled.H_spacer.check]
method = "zero-field mobility versus d_s over the scan (dis-donors), compared with the stated mobility; the stated mobility is NOT used to choose a value inside the scan"
against = "input:electrons.mobility_cm2_per_Vs"
status = "not possible: the stated mobility cannot select d_s: the whole scan misses it (predicted/stated 0.50-0.74, mainly background scattering, see H_background_GaAs) although d_s moves the prediction by 3-4% at N_d = n and up to 10.4% at N_d = 3.0e11"
result = "dis-donors total mu, d_s = 217.395 -> 259.395 nm with the other hypotheses fixed: N_d = n: +3.9% (low pair 24.99 -> 25.97e6), +3.2% (high pair 20.39 -> 21.04e6); N_d = 3.0e11 cm^-2: +10.4% (low pair 20.97 -> 23.15e6), +8.6% (high pair 17.63 -> 19.15e6). Remote share of the transport rate: 5.0-9.7% at N_d = n, 13.6-24.2% at N_d = 3.0e11 cm^-2. The measured 35e6 exceeds the whole scan (17.6-26.0e6): every Csathy combination fails the 25% tolerance whatever d_s. dis_donors.py working copy sha256 18ad65af (repo HEAD 9ed38b0; dis-donors is a draft under revision, re-run after it is accepted)"

[modelled.H_roughness_omitted.check]
method = "if predicted mobility is BELOW the stated mobility with roughness omitted, the check fails regardless of roughness (roughness only lowers it)"
against = "input:electrons.mobility_cm2_per_Vs"
status = "fail: the prediction without roughness is already below the stated mobility, and roughness can only lower it"
result = "max predicted mu 26.0e6 < stated 35e6 over the whole scan (dis-donors); the discrepancy is not caused by the omission"
```

### After

`H_background_GaAs` and `H_background_AlGaAs` and their checks are absent. The
calibrated entry replaces their supplies. The two unchanged prose sections
`H_background_regions` and `context` retain the historical scan description.

```toml
[modelled.H_donor_sheet.check]
method = "The former zero-field mobility comparison is archived in nodes/cal-csathy-711.md."
against = "none stated"
status = "not possible: zero-field mobility is used to calibrate the background density"
result = "No current check is declared."

[modelled.H_spacer.check]
method = "The former zero-field mobility comparison is archived in nodes/cal-csathy-711.md."
against = "none stated"
status = "not possible: zero-field mobility is used to calibrate the background density"
result = "No current check is declared."

[modelled.H_roughness_omitted.check]
method = "The former zero-field mobility comparison is archived in nodes/cal-csathy-711.md."
against = "none stated"
status = "not possible: zero-field mobility is used to calibrate the background density"
result = "No current check is declared."

[modelled.H_background_calibrated]
kind = "calibrated"
value = 7229666142830.962
unit = "cm^-3"
fills = ["structure.background_impurity_density_per_cm3"]
calibrated_on = { quantity = "electrons.mobility_cm2_per_Vs", label = "mu(B=0)", source = "H25 Methods, first paragraph: 'low-temperature mobility 35 x 10^6 cm^2/Vs'; H24 p. 1, same value" }
independent_of_stated_mobility = false
statement = "CALIBRATED (PROVISIONAL): Born inversion of the stated zero-field mobility, conditional on the fixed H_donor_sheet and H_spacer choices specified below."
reasoning = "Invert the linear background transport rate with the other model inputs fixed. The T=0 Born/RPA model includes remote, background and excludes roughness (no explicit [roughness] table). The total remote donor density H_donor_sheet = 1.01e+11 cm^-2 and setback H_spacer = 256.595 nm from the well edge are fixed. Background includes the GaAs well and 200 nm of AlGaAs on each side at 2 times the well density. H_roughness_omitted covers interface and alloy roughness. The advisor's 2026-12-07 provisional gate ruling uses the independent xv-mobility Born agreement with accepted dis-donors-2 on all 16 scan points to 2.3e-4 relative in mobility."
basis = ["H25 Methods, first paragraph: 'low-temperature mobility 35 x 10^6 cm^2/Vs'; H24 p. 1, same value"]
error = "Model-dependent density. Uncertainty from the fixed inputs is unquantified. The mobility deficit from the excluded mechanisms is absorbed into n_bg. H_Born_in_well: Born approximation for in-well background scatterers; xv-mobility (unreviewed) measures a bias in n_bg of ×1.16–1.27 toward higher density with beyond-Born scattering. Its exact mobility is 1.22–1.26 times Born on the comparison points with in-well background."
supplies = ["background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"]
params = { barrier_over_well = 2.0, barrier_depth_nm = 200.00000000000003 }
[modelled.H_background_calibrated.check]
method = "Compare the predicted quantum lifetime with the low-field SdH envelope"
against = "trace.derived_checks"
status = "pending"
result = ""
```
