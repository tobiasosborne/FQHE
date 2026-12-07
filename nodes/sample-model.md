# sample-model — frozen sample models (bind by construction)

Status: **draft** (worker Opus 5.5, 2026-12-07; advisor's specification of 2026-12-07). Depends on `gt-sheets-2` (sheet reader
`src/gt-sheets/sheets.py`, used read-only), `dis-donors-2` (accepted; `src/dis-donors/dis_donors.py` used read-only as the forward
model), `gt-materials` (`data/materials/gaas.toml`). Cross-checked against `cal-csathy-711` (draft).

## Statement

1. **One builder** (`sample_model.build`) takes a sample sheet and an explicit, **complete** set of modelled hypotheses (11 required
   slots, no others, nothing defaulted) and returns a **frozen sample model**: every quantity resolved, in SI, with its unit in the key
   name, tagged `stated` / `modelled` / `calibrated` with its source and hypothesis id; the mechanism list; and a sha256 content hash
   stored in the file and checked on every load.
2. **One loader** (`sample_model.load(path)`, Python; `SampleModel.load_sample_model(path)`, Julia) is the only way a stage reads a
   sample. It takes no options. It refuses anything that is not a frozen file, a file whose body does not match its hash, and a
   body that violates the closed key registry (unregistered key, unit not matching the key, non-finite value, missing required key,
   inconsistent background state or mechanisms).
3. **Calibration is a function from frozen model to frozen model** (`sample_model.calibrate`). It maps a model whose background
   density is *pending calibration* to a model that contains it. It accepts only `fitted_to = "mu_B0_m2_per_Vs"` and refuses
   everything else. It records the fitted-to quantity, the mechanisms included and excluded, the approximation (Born, provisional),
   the parent's hash and the hash of the forward-model code. It calls dis-donors-2's `calibrate_background` unchanged.
4. **Variants are separate files** (`sample_model.scale_background`; or a new `build`) with their own hashes and their parent's hash.
5. Stages evaluate the model through `sample_model.forward(fm)` (dis-donors-2 Born/RPA lifetimes of exactly the file's mechanisms)
   or take `sample_model.dis_donors_inputs(fm)` for other dis-donors functions (e.g. `realise`). Both have one argument and both
   refuse pending and stale models. Every output carries `fm.stamp()` (the model hash).

What this node does **not** establish: anything about the physics of csathy-711. Its calibrated background density is the
provisional stage-1 Born value of cal-csathy-711, reproduced here, and it is a property of the model it was fitted in. The mobility
of a calibrated model is no longer a check.

## Design

### File format (language-neutral)

`runs/sample-model/<sample>/<name>.json`, a valid JSON document with a fixed first line:

```
{"format":"fqhe-sample-model","version":1,"sha256":"<64 hex>","model":
<body: canonical JSON, sorted keys, indent 1, UTF-8, no NaN/inf>
}
```

The sha256 is taken over the **exact bytes of the body**, so any language verifies it without re-serialising (the Julia reader does
exactly this). The Python reader also requires the body to be in canonical form, so a body edited by hand and re-hashed is refused
unless it was written by `_freeze`. JSON was chosen over TOML because a canonical byte form is easy to define and to check, and
because JSON3 already reads it in the Julia environment.

Body (top-level keys exactly): `format`, `version`, `sample`, `name`, `provenance` (sheet and materials paths and sha256; the
sheet's calibrated entries that were *not read*), `hypotheses` (every hypothesis used, copied from the sheet or given in the request:
statement, basis, error, independence of the stated mobility, origin `sheet` / `request` / `derived`), `quantities`, `model`
(envelope, donor statistics, donor reduction, background geometry, approximation, roughness: each `{value, hypothesis}` from a closed
vocabulary; `mechanisms`, `mechanisms_excluded`, `background_state` ∈ {`pending_calibration`, `modelled`, `calibrated`}),
`calibration` (null, or the calibration record), `lineage` (`build` / `calibrate` / `scale_background`, parent hash, params) and
`bound_to_forward_code` (null, or path and sha256 of `dis_donors.py` used for the fit).

### Closed key registry (`src/sample-model/registry.json`, read by both languages)

Every quantity key ends in the suffix of its SI unit: `_m`, `_per_m2`, `_per_m3`, `_K`, `_m2_per_Vs`, `_J_per_m`,
`_dimensionless` (longest suffix first). The keys are `n_e_per_m2`, `well_width_m`, `temperature_K`, `mu_B0_m2_per_Vs`,
`m_star_over_m_e_dimensionless`, `epsilon_r_dimensionless`, `n_d_total_per_m2`, `d_s_well_edge_to_donor_sheet_m`,
`barrier_depth_each_side_m`, `bg_AlGaAs_over_GaAs_dimensionless`, `n_bg_GaAs_per_m3`, `n_bg_AlGaAs_per_m3` and the three roughness
keys. Each entry is `{value, unit, status, source, [hypothesis], [note]}`. Its `unit` must equal the unit of its key's suffix.
`n_bg_AlGaAs_per_m3` must equal `n_bg_GaAs_per_m3 × bg_AlGaAs_over_GaAs_dimensionless` exactly as written. Only the background
density may be `calibrated`. The only conversion to SI is the builder's `TO_SI` table: division by an exact power of ten, so that
200 nm is stored as 2e-07 and not 2.0000000000000002e-07.

### Build request (all 11 slots required; see `build()` docstring)

`materials`, `envelope`, `donor_sheet_density_per_cm2`, `donor_setback_nm`, `donor_statistics`, `donor_reduction`,
`background_geometry` (with `barrier_depth_each_side_nm`), `background` (`calibrate` with an explicit `AlGaAs_over_GaAs`
hypothesis, or `declared_pair` naming the sheet's declared pair), `roughness` (`omitted`, or `included` with its three parameters),
`mechanisms` (must agree with `roughness`), `approximation`. A slot names a sheet hypothesis whose declared content must match:
- a number must be **exactly** a declared scan value; a value the sheet calculates must agree to 1e-12;
- the hypothesis must fill or supply the slot's quantity;
- text values must match the declared value or params.

Alternatively, a slot gives its hypothesis inline in full (statement, basis, error, independence flag) under an id the sheet does not
use. The donor density, the setback and the background pair cannot be given inline. Stated inputs (n, w, T, μ) come from
`[inputs]` only. The sheet's `kind = "calibrated"` entries are **never read**: a slot naming one raises, and their names are listed in
`provenance.sheet_calibrated_entries_not_read`.

### Why the review failures have no code path

| gt-sheets-2 failure (reviews/gt-sheets-2.md) | here |
|---|---|
| 33e6 fit loads as 25.38e6 under other donor choices | the loader takes no choices (`load(path)` has one parameter); the donor density and setback are hashed into the body that also holds the fitted n_bg; another choice means another build, and that build is *pending* until calibrated itself |
| roughness fit loaded through the omitted-roughness adapter (48.64e6) | the mechanisms are in the hashed body; `forward` evaluates exactly those; the calibration block repeats them and the loader refuses a body whose model mechanisms differ from the calibration's |
| 7.7e18 m⁻³ read as cm⁻³ | keys carry the unit; no reader assumes a unit; the only converter is the builder |
| +0.09% writer/adapter difference at 400 nm | one writer, one forward function: calibration and every stage evaluate the same `dis_donors.Sheet` built from the same file |
| `barrier_depth_nm = 200.00000000000003` in the sheet's calibrated entry | quantities are SI floats written once; the depth that enters the fit is the one in the file |

## Hypotheses of this node

- **S1 (one forward model).** A calibrated density is meaningful only together with the forward-model code that produced it.
  `calibrate` records the sha256 of `src/dis-donors/dis_donors.py`; `forward` and `dis_donors_inputs` raise `StaleForwardModel`
  when the current file differs. Scale variants of a calibrated model inherit the binding. Consequence: **any** edit of
  `dis_donors.py`, even a cosmetic one, requires re-running `build_csathy711.py`, which takes 16 s. This is deliberate: it is cheaper
  than an unnoticed shift.
- **S2 (sheet identity is provenance, not physics).** The body records the sheet's sha256. An edit of the sheet's prose therefore
  changes the hash of a rebuilt model even when the physics is unchanged. The shipped files stay valid; they are frozen.

The csathy-711 models carry these modelled hypotheses, recorded in full in each file:
- from the sheet: `H_envelope`, `H_donor_sheet` (1.01e11 cm⁻², the sheet's central), `H_spacer` (256.595 nm, central),
  `H_donor_statistics`, `H_donor_mirror`, `H_background_regions` (200 nm), `H_roughness_omitted`;
- given in the request (`src/sample-model/build_csathy711.py`):
  - `H_born_rpa`: Born/RPA at T = 0, provisional (xv-mobility, under review: exact partial waves give μ ×1.22–1.26 above Born
    with in-well background);
  - `H_bg_barrier_over_well`: AlGaAs/GaAs density ratio 2. Source read: C22 Fig. 2 caption (1.25e13 and 2.5e13 cm⁻³) and
    Sec. V.1 (Al as a getter). The sheet declared this ratio as the pairs of `H_background_GaAs`/`H_background_AlGaAs` until
    cal-csathy-711 removed them (commit cb224d5), so it is now given inline.
- derived: `H_background_calibrated`, and in the variants `H_nbg_scale_*`.

## What was built

- `src/sample-model/sample_model.py`: builder, writer (`_freeze`), reader (`load`/`_from_bytes`), validation, `forward`,
  `dis_donors_inputs`, `calibrate`, `scale_background`, `write`.
- `src/sample-model/registry.json`: the closed key, unit and vocabulary registry, shared by both languages.
- `src/sample-model/SampleModel.jl`: minimal Julia reader (`load_sample_model`, `quantity`; SHA and JSON3).
- `src/sample-model/build_csathy711.py`: the migration run (central request, calibration, variants, sidecar).
- `test/sample-model/test_sample_model.py` (28 tests) and `test/sample-model/runtests.jl` (32 assertions).
- `runs/sample-model/csathy-711/`: five frozen models and `sidecar.toml` (index: hashes, forward μ and τ_q, git HEAD b33a066).
- `scratch/sample-model/demos.py` with `demos.log`: the 400 nm comparison with the old adapter and the six donor-scan calibrations.

Commands (repo root):
```
bin/light -- .venv/bin/python src/sample-model/build_csathy711.py
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider test/sample-model     # ~45 s
bin/light -- julia --project=. test/sample-model/runtests.jl                                                       # ~8 s
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python scratch/sample-model/demos.py                           # ~36 s
```

## How it was checked

Python suite: **28 passed in 43–52 s**. Julia: **32/32 in ~3 s** (plus ~5 s start-up). Both suites also passed in a clean
`git archive HEAD` export (HEAD b33a066) with only this node's files overlaid (`scratch/sample-model/export.log`). The suites read
tracked files only: the csathy-711 sheet, gaas.toml, `src/`, `runs/cal-csathy-711/born.json` and this node's `runs/` files (which
are tracked once the node is committed).

| test | compares | result / tolerance |
|---|---|---|
| round trip | build → calibrate → write → load → `forward` μ vs stated 35×10⁶ cm²/(V s) | relative residual 2.2e-16; tolerance **1e-12** |
| agreement with cal-csathy-711 | calibrated n_bg vs the sheet's `H_background_calibrated` (or `born.json` once it is migrated) | **identical bits**: 7229666142830.962 cm⁻³; test tolerance 1e-12 |
| shipped files | load all five, lineage chain, distinct hashes, n_bg(variant) = f × n_bg(calibrated) exactly, forward μ | μ(×1) residual < 1e-12; μ(×0.5), μ(×2) vs cal-csathy-711 sensitivity to 1e-9 (actual ≤ 2.2e-16) |
| 400 nm: one writer, no second reader | 400 nm model calibrated, written, loaded, forward | residual < 1e-12 (actual 0); the old adapter gives **+0.0890%** on the same fit (demo (a)) |
| variants differ | ×0.5, ×1.25, ×2, N_d = 3e11, a renamed model | all hashes distinct; the same request gives the same bytes (deterministic) |
| refuses non-frozen | sheet TOML, the bare body as JSON, a trailing byte, version 2, a dict passed to `forward`, a pending model to `forward` | all refused |
| refuses tampered | one digit of n_bg changed; mechanisms edited; a re-hashed non-canonical body | hash mismatch / non-canonical |
| unit keys | `n_bg_GaAs_per_cm3`, unit field `cm^-3` or `nm` under an SI key, a string value, NaN, AlGaAs ≠ GaAs × ratio, missing key | all refused; the forward model receives exactly the SI values under the keys |
| calibration refuses | 11 other targets (`tau_q`, `mu`, the sheet path, a trailing space, upper case, `n_e_per_m2`, check-target strings, None, a number, a list); a calibrated or variant parent; a blank gate | `CalibrationRefused` |
| roughness binding | fit with synthetic roughness (Δ = 0.3 nm, Λ = 10 nm, 0.1 meV/nm) | its forward reproduces μ (< 1e-12) with 3 mechanisms. Removing roughness from the file → hash mismatch; re-hashed → refused (calibration mechanisms differ); also rewriting the calibration block → a different hash, whose own forward is visibly off (> 0.1%); a no-roughness build is pending |
| stale forward code | a model bound to another `dis_donors.py` hash, and its ×2 variant | `StaleForwardModel` from `forward` and `dis_donors_inputs` |
| builder refuses | 19 incomplete or undeclared requests (missing or extra slot; unknown background mode; 1.0e11 not in scan; "central" as a value; 256.5950001; H_spacer for the donor density; the sheet's calibrated entry; an inline id shadowing H_envelope; mechanisms ≠ roughness; 400 nm vs the sheet's 200 nm; negative depth; no approximation hypothesis; other approximation; empty basis; unknown material constant; extra field; blank name) | `RequestError` |
| Julia reader | the five shipped files; hashes equal the Python writer's (sidecar); n_bg equal; refusals: sheet, trailing byte, digit flip, `_per_cm3` key, `cm^-3` unit, string value, pending state with n_bg present | 32/32 |

## Results

csathy-711, central hypotheses (N_d = 1.01×10¹¹ cm⁻², d_s = 256.595 nm, 49 nm infinite well, barrier slabs 200 nm at 2× the well
density, roughness omitted, Born/RPA T = 0). These are **calibrated (provisional)** numbers; μ(×1) is the fitted value, not a
prediction.

| file | sha256 (first 12) | n_bg well (m⁻³) | μ (10⁶ cm²/(V s)) | τ_q (ps) |
|---|---|---|---|---|
| central-pending.json | 20e1a00a876e | pending | — | — |
| central-born-calibrated.json | a758fe0d5654 | 7.229666143e18 (calibrated) | 35.000000 (fitted) | 7.77618 |
| nbg-x0.5.json | cf7d1c7f1783 | 3.614833071e18 | 64.45576 | 7.89506 |
| nbg-x1.25.json | 752dab0d0940 | 9.037082679e18 | 28.49012 | 7.71807 |
| nbg-x2.json | ab39f40441e6 | 1.445933229e19 | 18.28647 | 7.54883 |

**Reproduction of cal-csathy-711.**
- The central n_bg is bit-identical (7229666142830.962 cm⁻³; same dis_donors.py sha256 `1acb8276…`).
- The four sensitivity rows of `runs/cal-csathy-711/born.json` agree to ≤ 2.2e-16 relative in μ and τ_q.
- The six donor-scan rows of the cal-csathy-711 table agree to its 10 printed digits (relative differences ≤ 6.3e-11, which is the
  table's rounding).

The τ_q values belong to the 200 nm barrier model; the sheet's `H_background_regions` records that τ_q is not converged in depth
(+3.5% at 200 nm relative to 3200 nm).

## Migration note (for the orchestrator, after acceptance)

1. **Stages.** Replace `disorder.load_sheet(sheet, choices)` + `disorder.rates(model)` with `fm = sample_model.load(<frozen file>)`
   + `sample_model.forward(fm)`, or `sample_model.dis_donors_inputs(fm)` for `dd.realise`. Write `fm.stamp()` into every output
   sidecar. Julia stages use `src/sample-model/SampleModel.jl`. Known consumers of the old path:
   - `src/int-first-trace/potential.py`: reads `runs/cal-csathy-711/born.json` and rebuilds through the adapter;
   - `src/cal-csathy-711/calibrate.py`;
   - `src/gt-sheets/{mobility_check,depth_cutoff}.py`.
   `src/dis-donors/make_run.py` uses dis-donors' own sheet loader; it is outside this migration.
2. **Calibrated numbers.** The official csathy-711 calibration becomes `runs/sample-model/csathy-711/central-born-calibrated.json`
   (or a rebuild of it). Remove `[modelled.H_background_calibrated]` from `data/samples/csathy-711/sheet.toml`. Optionally restore
   `H_background_GaAs`/`H_background_AlGaAs` as scan hypotheses: the builder can then take the ratio from the sheet instead of
   inline.
3. **Retire.**
   - In `src/gt-sheets/disorder.py`, the calibrated branch of `spec()` and `load_sheet()`, and the adapter itself once no stage
     calls it;
   - the `kind = "calibrated"` section of `data/samples/SCHEMA.md` and the readers' calibrated-entry support (or keep it as a
     refusal: "calibrated numbers live in frozen models");
   - the gt-sheets tests of calibrated entries.
   `dis_donors.calibrate_background` stays: it is the inversion primitive, now called only through `sample_model.calibrate`.
4. **Re-run after changes.** Rebuild with `build_csathy711.py` after any change of `dis_donors.py` (S1) or of the sheet. Hashes
   change; stage outputs stamped with an old hash are then visibly stale.

Not deleted or edited here: `src/gt-sheets/`, `src/dis-donors/`, `src/cal-csathy-711/`, the sheet.

## Unresolved / failed

- **No stage reads frozen files yet.** The migration of int-first-trace and the others is the orchestrator's (above). Until then,
  the old adapter path still exists, and so does its 400 nm segmentation difference.
- The csathy-711 sheet, as committed (cb224d5), carries cal-csathy-711's calibrated entry and no background scan hypotheses. The
  ratio 2 is therefore an inline hypothesis of the request, not a sheet hypothesis. Its source (C22 Fig. 2 caption, Sec. V.1) was
  read locally.
- `forward` covers the dis-donors-2 Born/RPA zero-field model only. Other forward models (exact partial waves of xv-mobility,
  finite T) need their own `approximation` vocabulary entry and calibration path; `calibrate` refuses any approximation other than
  `born_rpa_T0_no_local_field`.
- The builder supports only what csathy-711 needs and what dis-donors maps:
  - stated n, w and T (no slot for a hypothesis on them);
  - infinite square well, uncorrelated donors, a single effective sheet;
  - a two-region background.
  Chung (calculated distance) should build with the same slots. It has not been run, and neither have Nakamura and Pan.
- The Julia reader validates the hash and the registry rules shared with Python, but not every cross-field rule. It does not check
  the calibration-block consistency or the hypothesis references; Python is the reference validator and the only writer.

## Proposed dictionary entries

- **Frozen sample model.** A file `runs/sample-model/<sample>/<name>.json` that fully specifies one disorder model of one sample:
  SI quantities with units in their keys, each tagged stated / modelled / calibrated with its source; the mechanism list; the forward
  approximation; a sha256 over the body. Stages read only this file and stamp its hash into their outputs. A variant is a different
  file.
- **Calibrated (model property).** A quantity fitted to a measured quantity of the sample within one frozen model, with that model's
  mechanisms, approximation and forward-code hash. It exists only inside that model (and its declared variants). The measured
  quantity is then no longer a check of that model.

## Handoff (kept current)

- Done: everything above. Suites pass (Python 28, Julia 32, also in a clean export). Csáthy migration files written; cal-csathy-711
  is reproduced bit for bit.
- Next (orchestrator): review; then the migration note.
