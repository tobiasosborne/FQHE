# sample-model — frozen sample models (bind by construction)

Status: **draft, revised after round 1** (worker Opus 5.5, 2026-12-07; advisor's specification of 2026-12-07; round 1 GPT-6.2 Sol:
FIX NEEDED, `reviews/sample-model.md`). Depends on `gt-sheets-2` (sheet reader `src/gt-sheets/sheets.py`, used read-only),
`dis-donors-2` (accepted; `src/dis-donors/dis_donors.py` used read-only as the forward model), `gt-materials` (`data/materials/gaas.toml`).
Cross-checked against `cal-csathy-711`.

## Statement

1. **One builder** (`sample_model.build`) takes a sample sheet and an explicit, **complete** set of modelled hypotheses (14 required
   slots, no others, nothing defaulted). Every number carries its unit. The unit must be the one the sheet or materials file declares,
   and it is converted explicitly. The builder returns a **frozen sample model**:
   - every quantity resolved, in SI, with its unit in the key name;
   - each quantity tagged `stated` / `modelled` / `calibrated` with its source and hypothesis id;
   - the mechanism list;
   - a sha256 content hash, stored in the file and checked on every load.
2. **One loader** (`sample_model.load(path)`, Python; `SampleModel.load_sample_model(path)`, Julia) is the only way a stage reads a
   sample. It takes no options. Both readers refuse:
   - anything that is not a frozen file;
   - a body whose hash or canonical byte form is wrong;
   - a body that breaks the closed key registry or its **domain of validity**;
   - a body that is not exactly its verified parent plus its recorded fit (§ Binding);
   - a calibrated model whose own inputs do not reproduce the stated mobility through the forward model.
3. **Calibration is a function from frozen model to frozen model** (`sample_model.calibrate`). It maps a model whose background
   density is *pending calibration* to that model plus the fit. It accepts only `fitted_to = "mu_B0_m2_per_Vs"`. It records:
   - the mechanisms included and excluded;
   - the approximation (Born, provisional);
   - the parent's hash and exact body;
   - the hash of the forward-model code.

   It calls dis-donors-2's `calibrate_background` unchanged.
4. **Variants are separate files** (`sample_model.scale_background`, or a new `build`). Each has its own hash and embeds its parent.
5. Stages evaluate the model in one of two ways. `sample_model.forward(fm)` gives dis-donors-2 Born/RPA lifetimes of exactly the
   file's mechanisms. `sample_model.dis_donors_inputs(fm)` gives the inputs for other dis-donors functions, e.g. `realise`. Both
   refuse pending and stale models. Constants for clean physics come from `fm.materials()` / `SampleModel.materials(m)`. Every output
   carries `fm.stamp()` (the model hash), and a stage checks upstream outputs with `check_stamp`.

What this node does **not** establish: anything about the physics of the samples. The csathy-711 calibrated background density is
the provisional stage-1 Born value of cal-csathy-711, reproduced here; it is a property of the model it was fitted in, and the
mobility of a calibrated model is no longer a check. The Chung and Nakamura models carry modelled background densities taken from the
sheets' declared pairs (C22's assumption for Chung's sample series); nothing here says they are right (see Results).

## Design

### File format (language-neutral; version 2)

`runs/sample-model/<sample>/<name>.json`, a valid JSON document with a fixed first line:

```
{"format":"fqhe-sample-model","version":2,"sha256":"<64 hex>","model":
<body: canonical JSON (Python json.dumps, sorted keys, indent 1, UTF-8, no NaN/inf, Python float repr)>
}
```

The sha256 is over the **exact bytes of the body**. **Both** readers require the canonical form. The Julia reader parses the body with
its own strict parser, which keeps `2.0` a float and `2` an integer and refuses duplicate keys. It then re-serialises the body with
Python's conventions, including Python's float repr (`SampleModel.pyfloat`), and compares bytes. A hand-edited, re-hashed body is
therefore refused by both readers.

Body (top-level keys exactly):
- `format`, `version`, `sample`, `name`;
- `provenance`: the sheet and materials paths and sha256, and the sheet's calibrated entries that were *not read*;
- `hypotheses`: every hypothesis used, copied from the sheet or given in the request, with statement, basis, error, independence of
  the stated mobility, and origin `sheet` / `request` / `derived`;
- `quantities`;
- `model`: `well_structure`, envelope, donor statistics, donor reduction, background geometry, approximation and roughness, each
  `{value, hypothesis}` from a closed vocabulary; also `mechanisms`, `mechanisms_excluded` and `background_state` ∈
  {`pending_calibration`, `modelled`, `calibrated`};
- `calibration`: null, or the calibration record;
- `lineage`: `operation`, `parent_sha256`, `params`, `parent_body`;
- `bound_to_forward_code`: null, or the path and sha256 of the `dis_donors.py` used for the fit.

### Binding (round 1, major 1)

A derived model (`calibrate`, `scale_background`) carries the **exact body bytes of its parent** in `lineage.parent_body`. On load:

- **Python** (`_verify_lineage`) checks that `parent_body` hashes to `parent_sha256`. It loads the parent with the full reader
  (recursively: a variant's parent is the calibrated model, whose parent is the pending build). It then re-derives the child from the
  verified parent and the recorded fit, using the same function the writer used (`_calibrated_body`, `_scaled_body`). It requires the
  canonical bytes to be identical. The calibrated file is therefore literally "verified parent + fit". The fit is the background
  density, the name, the gate, the forward-code hash, the reproduced mobility and the inversion provenance.
- **Python physics** (`_verify_physics`). For a calibrated model the reader re-evaluates the dis-donors-2 forward model on the file's
  own inputs, which takes 2.3 s and is cached per (model hash, forward-code hash) and process. It refuses the file unless the result
  reproduces the stated mobility to `calibration_relative_residual_max` = 1e-9 and the recorded value to 1e-12. This catches a
  *coherent* forgery, where the parent itself is rebuilt (e.g. at N_d = 3e11) and the old fit is copied: forward μ = 29.93×10⁶
  against the claimed 35×10⁶ (fixture `coherent_forgery`).
- **Julia** applies an equivalent structural binding. The embedded parent must hash correctly and pass the full Julia reader. The
  child must equal it except for these fields:
  - name, lineage, calibration block and forward-code binding;
  - the background densities (a scale variant: exactly parent × factor);
  - the mobility's note;
  - exactly one added derived hypothesis.

  For the physics check of a calibrated model it runs the Python reference reader (`src/sample-model/verify.py`) once per hash and
  process. If that verifier cannot run, the file is refused. The two readers therefore refuse the same files: the 16 shared fixtures
  below.
- **Stale code.** Both readers refuse a calibrated model whose `bound_to_forward_code` is not the current `dis_donors.py`
  (`StaleForwardModel` in Python). A scale variant of it is refused as well, through its parent.

### Closed key registry and domain of validity (`src/sample-model/registry.json`, read by both languages)

Every quantity key ends in the suffix of its SI unit: `_m`, `_per_m2`, `_per_m3`, `_K`, `_m2_per_Vs`, `_J_per_m`, `_dimensionless`
(longest suffix first). Each entry is `{value, unit, status, source, [hypothesis], [note]}`, and its `unit` must equal the unit of its
key's suffix. `n_bg_AlGaAs_per_m3` must equal `n_bg_GaAs_per_m3 × bg_AlGaAs_over_GaAs_dimensionless` exactly as written. Only the
background density may be `calibrated`. `g_star_dimensionless` is new and required. Its sign follows the dictionary: negative in bulk
GaAs, with E_Z = |g*| μ_B B.

**Domain of validity** (SI, both ends inclusive; the builder and both readers refuse a value outside it, and the suites test the
refusal just outside both ends and the acceptance at both ends, for every key):

| quantity | domain | in sample units | pipeline values |
|---|---|---|---|
| n_e_per_m2 | [1e14, 1e16] | 1e10–1e12 cm⁻² | 0.7e11–1.01e11 cm⁻² |
| well_width_m | [5e-9, 1e-7] | 5–100 nm | 30–50 nm |
| temperature_K | [1e-3, 4.2] | 1 mK–4.2 K | 7.6–30 mK |
| mu_B0_m2_per_Vs | [1, 1e4] | 1e4–1e8 cm²/(V s) | 35e6, 36e6 |
| m_star_over_m_e | [0.05, 0.1] | — | 0.067 |
| epsilon_r | [10, 15] | — | 12.35 |
| g_star | [−1, −0.01] | negative (dictionary) | −0.44 |
| n_d_total_per_m2 | [1e13, 1e17] | 1e9–1e13 cm⁻² | 0.7e11–3e11 cm⁻² |
| d_s_well_edge_to_donor_sheet_m | [1e-8, 1e-6] | 10 nm–1 µm | 87–259.4 nm |
| barrier_depth_each_side_m | [1e-8, 1e-5] | 10 nm–10 µm | 200, 400 nm |
| bg_AlGaAs_over_GaAs | [0, 100] | — | 2 |
| n_bg_GaAs / n_bg_AlGaAs (per m³) | [0, 1e23] | ≤ 1e17 cm⁻³ | 3.6e12–2.5e13 cm⁻³ |
| roughness rms height / corr. length / coupling | [1e-11, 1e-8] m / [1e-10, 1e-6] m / [1e-16, 1e-11] J/m | 0.01–10 nm / 0.1 nm–1 µm / 6e-6–0.6 meV/nm | (synthetic test only) |

The domain also covers the vocabulary:
- **Structures:** a single well stated by the sheet, or the single-well simplification named by a sheet hypothesis; infinite square
  well; uncorrelated donors in a single effective sheet; a two-region background.
- **Forward model:** Born/RPA at T = 0.
- **Calibration target:** μ(B = 0) only.
- **Units the builder converts:**

  | dimension | accepted units |
  |---|---|
  | length | nm, µm, m |
  | area density | cm⁻², m⁻² |
  | volume density | cm⁻³, m⁻³ |
  | temperature | mK, K |
  | mobility | cm²/Vs, m²/(V s) |
  | energy per length | meV/nm, J/m |

  The materials slots take only m_e (m*), relative_permittivity (ε) and dimensionless (g*).

Anything else is refused with an error. The dis-donors-2 forward model's own range (Born, RPA at T = 0) is dis-donors-2's; this node
does not widen it.

### Build request (14 slots, all required; see the `build()` docstring)

| slot | content |
|---|---|
| `materials` | `m_star`, `epsilon_r`, `g_star`: gaas.toml constant names; each must carry the slot's unit |
| `electron_density`, `temperature` | `"stated"`, or a sheet hypothesis that fills the input, with value and unit |
| `well_structure` | `single_well` resting on `structure.description` (which must say "single…"), or `single_well_other_wells_empty` resting on a sheet hypothesis that declares the other wells empty |
| `envelope` | |
| `donor_sheet_density` | value and unit |
| `donor_setback` | value, unit, and `reference_plane: "well_edge"`; a calculated value must be measured from a well edge, never a well centre |
| `donor_statistics`, `donor_reduction` | |
| `background_geometry` | `barrier_depth_each_side: {value, unit}` |
| `background` | `calibrate` with a ratio, or `declared_pair` with value and unit for each region |
| `roughness` | three `{value, unit}` parameters when included |
| `mechanisms` | |
| `approximation` | |

Hypotheses and values:
- A slot names either a sheet hypothesis, whose declared content and unit must match, or an inline hypothesis given in full.
- Numbers must be **exactly** a declared value. A calculated value must agree to 1e-12, in the calculated value's own unit.
- The sheet's `kind = "calibrated"` entries are **never read**. The builder does not need the reader's calibrated-entry accessor to
  exist (`_calibrated_entries`), so the schema cleanup cannot break it.

### Why the gt-sheets-2 failures have no code path

| gt-sheets-2 failure (reviews/gt-sheets-2.md) | here |
|---|---|
| 33e6 fit loads as 25.38e6 under other donor choices | the loader takes no choices; the fit is bound to its verified parent; a model with other donor inputs is either a new build (pending until calibrated) or refused (not parent + fit; or not reproduced) |
| roughness fit loaded through the omitted-roughness adapter (48.64e6) | mechanisms are in the hashed body; `forward` evaluates exactly those; a re-hashed body without roughness is refused (calibration mechanisms differ, or not its parent) |
| 7.7e18 m⁻³ read as cm⁻³ | keys carry the unit; the builder converts only from a declared unit (§ Domain of validity) |
| +0.09% writer/adapter difference at 400 nm | one writer, one forward function (demo (a): 0 vs +0.0890%) |
| `barrier_depth_nm = 200.00000000000003` | SI floats written once (2e-07); the depth that enters the fit is the one in the file |

## Hypotheses of this node

- **S1 (one forward model).** A calibrated density is meaningful only together with the forward-model code that produced it. Any
  edit of `dis_donors.py`, even a cosmetic one, makes every calibrated model and its variants refuse to load until
  `build_runs.py` is re-run (about 25 s). This is deliberate: a refusal is cheaper than an unnoticed shift.
- **S2 (sheet identity is provenance, not physics).** The body records the sheet's sha256. An edit of the sheet's prose therefore
  changes the hash of a rebuilt model even when the physics is unchanged. The shipped files stay valid; they are frozen.
- **S3 (Julia physics check through Python).** The Julia reader has no forward model. It delegates the physics check of a calibrated
  model to the Python reference reader, and refuses the file if `.venv/bin/python` cannot run it. The structural binding is
  independent and is checked in Julia itself.

Modelled hypotheses carried by the shipped models (recorded in full in each file):

**csathy-711**
- From the sheet: `H_envelope`, `H_donor_sheet` (1.01e11 cm⁻², central), `H_spacer` (256.595 nm, central), `H_donor_statistics`,
  `H_donor_mirror`, `H_background_regions` (200 nm), `H_roughness_omitted`.
- Inline, in the request (`src/sample-model/sample_requests.py`):
  - `H_born_rpa`: Born/RPA at T = 0, provisional;
  - `H_bg_barrier_over_well`: ratio 2. Sources read: C22 Fig. 2 caption and Sec. V.1. The current sheet no longer declares the pair.
- Derived: `H_background_calibrated`, and `H_nbg_scale_*` in the variants.

**chung-2021-n1.0**
- From the sheet: `H_envelope`, `H_donor_sheet` (1e11), `H_donor_plane` (calculated 259.395 nm from the well edge),
  `H_background_GaAs`/`H_background_AlGaAs` (central pair 1.25e13 / 2.5e13 cm⁻³; in the pending model, ratio 2 of every declared pair),
  `H_background_regions`, `H_donor_statistics`, `H_donor_mirror`, `H_roughness_omitted`.
- Inline: `H_born_rpa`.

**nakamura-2020**
- From the sheet:
  - `H_density` (0.7e11 cm⁻²) and `H_temperature` (22 mK, central of 10/22);
  - `H_screening_wells_empty`, the single-well simplification; the sheet's error field marks it OPEN;
  - `H_donor_sheet` (0.7e11), `H_donor_plane` (calculated 87 nm from the edge of the primary well);
  - the central declared background pair, `H_background_regions`, `H_envelope`, `H_donor_statistics`, `H_donor_mirror`,
    `H_roughness_omitted`.
- Inline: `H_born_rpa`.

## What was built

| file | what it is |
|---|---|
| `src/sample-model/sample_model.py` | builder, writer (`_freeze`), reader (`load` → `_from_bytes`: validation, lineage, physics), `forward`, `dis_donors_inputs`, `calibrate`, `scale_background`, `check_stamp`, `FrozenModel.materials`, `write` |
| `src/sample-model/registry.json` | the closed key, unit, domain and vocabulary registry, shared by both languages |
| `src/sample-model/SampleModel.jl` | Julia reader: immutable `FrozenModel`, strict JSON parser, canonical re-serialiser, full validator, structural binding, delegated physics; `quantity`, `materials`, `check_stamp`, `body` |
| `src/sample-model/verify.py` | the Python reference reader as a command, for the Julia physics check |
| `src/sample-model/sample_requests.py` | requests for T-A, T-B and T-C |
| `src/sample-model/build_runs.py` | the run; replaces `build_csathy711.py`, which is deleted |
| `test/sample-model/test_sample_model.py` | 56 tests |
| `test/sample-model/runtests.jl` | 90 assertions |
| `test/sample-model/make_fixtures.py` | writes `test/sample-model/fixtures/`: 16 refusal fixtures and `expected.json`, read by both suites (392 kB) |
| `runs/sample-model/{csathy-711,chung-2021-n1.0,nakamura-2020}/` | eight frozen models and one `sidecar.toml` per sample |
| `scratch/sample-model/demos.py`, `demos.log` | the 400 nm comparison with the old adapter, and the six donor-scan calibrations |

Commands (repo root):
```
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/sample-model/build_runs.py                         # ~25 s
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python test/sample-model/make_fixtures.py                     # after a rebuild
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider test/sample-model     # ~55-65 s
bin/light -- julia --project=. test/sample-model/runtests.jl                                                       # ~15-30 s
```

## How it was checked

- **Python:** 56 passed in 52–64 s.
- **Julia:** 90/90 in 14–28 s (plus start-up; the Python physics check runs once).
- **Clean export.** Both suites also pass in a clean `git archive HEAD` export (HEAD b464013) with only this node's paths overlaid and
  `.venv` symlinked (`scratch/sample-model/export.log`).
- **Inputs.** The suites read tracked files only. The unit probes write modified copies of the tracked Chung sheet into pytest's
  `tmp_path`.

| test | compares | result / tolerance |
|---|---|---|
| determinism and cal-csathy-711 | `calibrate(tracked parent, run gate)` vs the shipped file; n_bg vs the sheet's `H_background_calibrated` | **byte-identical** file; n_bg **identical bits** (7229666142830.962 cm⁻³) |
| round trip | write → load → `forward` μ vs stated 35×10⁶ cm²/(V s) | residual ≤ 1e-12 (actual 2.2e-16); no duplicate density in the calibration block |
| shipped files | all eight load; sidecars agree; lineage chain; embedded parent = shipped pending body; n_bg(variant) = f × n_bg exactly | μ(×0.5), μ(×2) vs cal-csathy-711 sensitivity to 1e-9 |
| 400 nm | one writer, no second reader | residual < 1e-12; old adapter +0.0890% (demo) |
| **binding (major 1)** | the reviewer's probe (Csáthy donors 3e11 / 217.395 nm, fit kept, re-hashed); coherent forgery; variant off by 1e-7; embedded parent edited; no parent body; calibrated with a `build` lineage | refused by **both** readers (fixtures) |
| **Julia state (major 2)** | `m.body[...]["value"] = 3e15` on the shipped file (the reviewer's probe); field assignment | `quantity` still 1.01e15; assignment throws |
| **reader parity (major 2)** | 16 shared fixtures with one key phrase each: the binding cases; `fitted_to = n_e_per_m2`; negative background; non-canonical body; n_e below the domain; m* = 1.519; g* > 0; stale forward code; version 1; a `_per_cm2` key; `single_well` resting on a hypothesis | each refused by both readers with the same phrase; Python checks the tracked fixtures are current |
| **domain** | every registry key, on a body where it can move, at lo, hi, lo⁻, hi⁺; builder: 100 µm slabs, 30 nm rms roughness, ratio −1 and 200 | ends accepted, outside refused (both readers via fixtures; Python for every key) |
| **units (major 3)** | background pair declared in m⁻³ (the reviewer's probe); request in cm⁻³ against it and vice versa; calculated setback in `m` with request `nm` (refused) and `m` (259.395 m, outside the domain); setback taken from the well-centre value; `reference_plane = well_centre`; band gap (eV) and ε as m*; m* as ε; ε and the text 2D g* as g*; `Angstrom`; donor density in `m^-2` against a `cm^-2` hypothesis | m⁻³ pair → **1.25e19 m⁻³** (not 1.25e25); all others refused |
| **inputs (major 4)** | T-C: n = 7e14 m⁻² (modelled, `H_density`), T = 0.022 K (`H_temperature`), well structure = `H_screening_wells_empty`, d_s = 87 nm, w = 30 nm; Nakamura with `single_well` / `"stated"` density / 15 mK refused; Csáthy with `H_density` refused (it may not shadow a stated input); Nakamura calibration refused (no stated mobility); every model carries n, w, T, m*, ε, g* | as stated |
| calibration contract | 11 other targets; calibrated, variant or declared-background parent; blank gate | `CalibrationRefused` |
| roughness binding | synthetic roughness fit; removing roughness | hash mismatch; "calibration mechanisms differ"; with the block rewritten, "not its verified parent" |
| builder refuses | 23 incomplete or undeclared requests; ratio 0 accepted by builder and readers alike | `RequestError` |
| Julia | eight files, the hashes the Python writer produced, canonical bytes re-made in Julia; `pyfloat` vs Python repr; duplicate key; `4.9e-8` instead of `4.9e-08`; `check_stamp` | 90/90 |

## Results

These are **modelled** numbers in the stated approximation (dis-donors-2 Born/RPA, T = 0, roughness omitted, 200 nm barrier slabs). μ of
the calibrated csathy-711 model is the fitted value, not a prediction.

| file | sha256 (first 12) | n_bg well (m⁻³) | μ (10⁶ cm²/(V s)) | τ_q (ps) |
|---|---|---|---|---|
| csathy-711/central-pending | b6223c1d2682 | pending | — | — |
| csathy-711/central-born-calibrated | 6cbb00536575 | 7.229666143e18 (calibrated) | 35.000000 (fitted) | 7.77618 |
| csathy-711/nbg-x0.5 | 507193df583c | 3.614833071e18 | 64.45576 | 7.89506 |
| csathy-711/nbg-x1.25 | 42dad300c58c | 9.037082679e18 | 28.49012 | 7.71807 |
| csathy-711/nbg-x2 | 0ad8e0d9c2d6 | 1.445933229e19 | 18.28647 | 7.54883 |
| chung-2021-n1.0/central-declared-bg | 09f67464aefd | 1.25e19 (modelled, C22 pair) | **20.83** (stated 36: a failing check, see below) | 7.72404 |
| chung-2021-n1.0/central-pending | 78935086bc46 | pending (no gate ruling) | — | — |
| nakamura-2020/central-declared-bg | 093ec6b07ce5 | 1.25e19 (modelled) | 8.128 (nothing to compare: no mobility stated) | 3.41885 |

- **csathy-711.** n_bg is bit-identical to cal-csathy-711. The six donor-scan calibrations agree with its table to the 10 printed
  digits (demo (b)).
- **chung-2021-n1.0 (T-B), finding.** With the sheet's central declared background pair (C22 Fig. 2 values for Chung's series), the
  Born/RPA mobility is 20.8×10⁶, against a stated 36×10⁶: a factor 0.58. That is a failing stage-1 check *for this model*.
  - Candidate causes, none tested: the background values, the donor reduction (doping-well screening), Born for in-well background
    (xv-mobility: ×1.22–1.26).
  - Not claimed: which of these is responsible.
  - A calibrated T-B model needs the advisor's gate ruling; `central-pending.json` is ready for it.
- **nakamura-2020 (T-C).** τ_q = 3.42 ps belongs to the single-well, empty-screening-well model, which the sheet marks as an OPEN
  simplification. No mobility or τ_q is stated for the device, so there is no stage-1 check.

## Migration note (for the orchestrator, after acceptance)

### 1. Consumers and what each takes from the frozen model

| consumer | today | reads from the frozen model |
|---|---|---|
| `src/int-first-trace/potential.py` | `disorder.load_sheet` + `runs/cal-csathy-711/born.json` | `sm.dis_donors_inputs(fm)` for `dd.realise` / `dd.all_lifetimes`. The n_bg × {0.5, 1, 1.25, 2} factors become the files `central-born-calibrated` and `nbg-x*`. Writes `fm.stamp()` into its `sidecar.json` |
| `src/int-first-trace/run_screening.jl` | sheet TOML + `DS.load_materials(gaas.toml)` | `n_e_per_m2`, `well_width_m`, `materials(m)` (m*, ε, g* for E_C, ħω_c, E_Z). `check_stamp(m, potential sidecar)`. Stamps the screening outputs |
| `src/dis-screening/physical.jl` (`load_materials`, `scales`) | gaas.toml | `materials(m)`, a drop-in NamedTuple (m_star in m_e, epsilon_r, g_star): the Zeeman scale E_Z = \|g*\| μ_B B |
| `src/cl-gaps/build_tables.jl` | csathy sheet + gaas.toml | `n_e_per_m2`, `well_width_m` (the form factor), m*, ε (κ = E_C/ħω_c), g* (E_Z). Stamps the T-A tables |
| `src/cal-csathy-711/calibrate.py` | adapter | superseded by `calibrate` |
| `src/gt-sheets/{mobility_check,depth_cutoff}.py` | adapter | superseded by `forward` on frozen variants (or kept as sheet diagnostics) |

Also reading `gaas.toml` or sheets directly; migrate if they enter the trace path:
- `src/cl-ed-torus/run_spectrum.jl`, `src/xv-mobility/*`, `src/tr-brute/*`, `src/sp-*`, `src/th-spanning/scan.jl`,
  `src/xv-llmix-ed/run.py`, `src/dis-screening/run_bscan.jl`.
- `src/dis-donors/make_run.py` keeps dis-donors' own loader; it is outside this migration.

### 2. Hash chain

Every stage proceeds in four steps:
1. Load exactly one frozen model.
2. Write `fm.stamp()` (Python) or `m.sha256` (Julia) into each output and sidecar.
3. Call `check_stamp` on every upstream output it reads, which refuses outputs made with another model.
4. Never read a sheet or `gaas.toml`.

Variants (n_bg × f) are different files with different hashes. A stage that scans them loads each file.

### 3. Order

Migrate in this order:
1. `potential.py`, and the reference comparisons that read `runs/cal-csathy-711/born.json`.
2. `run_screening.jl`, `cl-gaps`, `dis-screening`.
3. Only then delete the legacy csathy outputs and the sheet's `[modelled.H_background_calibrated]`.

`test_sample_model.py` reads `born.json` / the sheet entry only as an optional cross-check, and skips visibly once they are gone.
Optionally, restore `H_background_GaAs`/`H_background_AlGaAs` in the csathy sheet as scan hypotheses; the builder can then take the
ratio from the sheet.

### 4. Retire

- In `src/gt-sheets/disorder.py`: the calibrated branch of `spec()` and `load_sheet()`, and the adapter itself once no stage calls it.
- The `kind = "calibrated"` section of `data/samples/SCHEMA.md`, and the readers' calibrated-entry support. The builder no longer
  needs the accessor.
- The gt-sheets tests of calibrated entries.

`dis_donors.calibrate_background` stays: it is the inversion primitive.

### 5. Re-run after changes

Run `build_runs.py` and then `make_fixtures.py` after any change of `dis_donors.py` (S1), a sheet or `gaas.toml`. Hashes then change,
and stage outputs stamped with an old hash are refused by `check_stamp`.

Not deleted or edited here: `src/gt-sheets/`, `src/dis-donors/`, `src/cal-csathy-711/`, the sheets.

## Changes after round 1

**Major 1 — calibration bound to its verified parent.**
- What changed:
  - The calibrated (and every derived) file embeds its parent's exact body.
  - Both readers verify the parent and require child = parent + recorded fit; Python by exact re-derivation, Julia structurally.
  - Python also re-evaluates the forward model on load (2.3 s, cached). Julia gets that check from the Python reference reader.
- Results:
  - The reviewer's probe (donors 3e11 / 217.395 nm, fit kept, re-hashed) is refused by both readers.
  - So is the stronger coherent forgery (forward 29.93×10⁶ against a claimed 35×10⁶).
  - The old test that expected acceptance of the inconsistent record has been replaced by the refusal test.

**Major 2 — the Julia reader.**
- `FrozenModel` is an immutable struct holding the exact text (an immutable `String`). `m.body` / `body(m)` re-check the hash and
  return a fresh parse. The reviewer's mutation probe leaves `quantity` at 1.01e15.
- Julia applies the full Python validator (port of `_validate`), the registry domain, canonical form, binding and forward-code
  binding.
- The two readers agree on the same 16 tracked refusal fixtures, which include the reviewer's `fitted_to = "n_e_per_m2"` and the
  negative background density.

**Major 3 — builder units.**
- Every number in a request carries its unit. It must equal the unit the sheet declares (input registry unit, hypothesis `unit`,
  calculated `unit`), and it is converted explicitly from that unit by a closed table. Anything else is refused.
- A calculated setback must come with `reference_plane = "well_edge"`, and the calculated value's reference plane must be a well edge,
  not a well centre.
- Each materials slot accepts only a constant in its unit (m_e / relative_permittivity / dimensionless).
- Covered:
  - the m⁻³ background pair, which now gives 1.25e19 m⁻³;
  - a calculated setback in `m`;
  - the well-centre plane;
  - the band gap (eV) as m*.

**Major 4 — inputs the pipeline needs.**
- New slots:
  - `electron_density` and `temperature`: stated, or a sheet hypothesis such as T-C's `H_density` and `H_temperature`;
  - `well_structure`: single well stated, or T-C's `H_screening_wells_empty`;
  - `g_star` in the materials slot, stored as `g_star_dimensionless` with the dictionary sign.
- Frozen models now exist for:
  - T-A: csathy-711;
  - T-B: chung-2021-n1.0, declared-pair model plus a pending model; not calibrated, since there is no gate ruling;
  - T-C: nakamura-2020, declared-pair model. It cannot be calibrated: no mobility is stated.
- The migration note names each consumer and its inputs, and the hash chain (`check_stamp`).

**Minors.**
- The Julia reader now requires the canonical form too.
- The build docstring gives the right shape of every slot.
- The ratio bound is the same registry domain [0, 100] in the builder and both readers; 0 is accepted everywhere, 200 and −1 are
  refused everywhere.
- The calibration record no longer duplicates the density (`inversion = {reasoning, error}`; the density lives only in the SI
  quantities).
- The builder survives the removal of the reader's calibrated-entry accessor.
- The migration note orders the potential producer before the deletion of the legacy outputs.

**New, beyond the review: domain of validity.** It is declared in the registry, enforced by the builder and both readers, and tested at
both ends for every key.

## Unresolved / failed

- **No stage reads frozen files yet.** The migration (above) is the orchestrator's. Until then the old adapter path still exists.
- **T-B check fails** for the declared-pair model (μ 20.8 vs 36 ×10⁶); the cause is not identified. A calibrated T-B model awaits the
  advisor's gate.
- **T-C** has no stage-1 check (no stated mobility or τ_q). Its single-well simplification (`H_screening_wells_empty`) is OPEN in the
  sheet.
- **The Julia reader depends on `.venv`** for the physics check of calibrated models (S3). Without it, calibrated files are refused,
  not accepted.
- **Forward models.** `forward` covers the dis-donors-2 Born/RPA zero-field model only. Other forward models (exact partial waves,
  finite T) need their own vocabulary entry and calibration path.
- **Builder scope:** single well (stated or by named simplification), infinite square well, uncorrelated donors, single effective
  sheet, two-region background. Pan (not a target) has not been built.

## Proposed dictionary entries

- **Frozen sample model.** A file `runs/sample-model/<sample>/<name>.json` that fully specifies one disorder model of one sample:
  - SI quantities with units in their keys, inside a declared domain;
  - each quantity tagged stated / modelled / calibrated with its source;
  - the mechanism list and the forward approximation;
  - for a derived model, its parent's exact body;
  - a sha256 over the body.

  Stages read only this file and stamp its hash into their outputs. A variant is a different file.
- **Calibrated (model property).** A quantity fitted to a measured quantity of the sample within one frozen model. It is tied to that
  model's verified parent, mechanisms, approximation and forward-code hash, and exists only inside that model and its declared
  variants. The measured quantity is then no longer a check of that model.

## Handoff (kept current)

- **Done:** all four round-1 majors and the minors; domain of validity; T-A, T-B and T-C frozen models. Suites pass: Python 56,
  Julia 90, also in a clean export at HEAD b464013.
- **Next (orchestrator):**
  - round-2 review;
  - then the migration note;
  - the T-B mobility finding, and a gate ruling if T-B is to be calibrated (advisor).
