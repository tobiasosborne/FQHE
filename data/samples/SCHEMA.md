# Sample-sheet schema (version 1)

Owner: node `gt-sheets`. Readers: `src/gt-sheets/sheets.py` (Python, reference) and `src/gt-sheets/Sheets.jl` (Julia); both read the
closed key registry `src/gt-sheets/registry.toml`. Every pipeline consumer (dis-donors, tr-local, int-first-trace, ...) reads a sheet
through one of these readers. A sheet is `data/samples/<sample>/sheet.toml`.

## The rule

> `[inputs.*]` holds only what the sample's own source states, with the exact source location of every value. Everything else is
> outside it: arithmetic on inputs in `[calculated.*]`, trace metadata and trace-derived values in `[trace.*]`, assumptions in
> `[modelled.*]` (named hypotheses), other samples' values in `[context]`.

A modelled value is never presented as a sheet value: the reader returns it only as a `Hypothesis` object (`is_modelled = true`),
never from `input()`; an input that is not stated raises `NotStated` and is never replaced.

## Unknown inputs: ONE convention

An input the source does not state is the **string `"not stated"`** (exactly). It is *not* left absent. The registry marks the keys
every sheet must list (`core = true`); a core key that is absent is a schema error, so "forgot to say" cannot be mistaken for
"the source does not say". Optional keys (`core = false`) may be absent; absent then means "not applicable to this sample". A
number or a text appears in `[inputs]` only if the source states it; a value stated only for other samples is in `[context]`.

## Top-level tables (any other table is an error)

| table | holds | read by consumers as |
|---|---|---|
| `[schema]` | `version = 1` | — |
| `[sources]` | code → `{cite, local}`: every source code used in a `source` string or a `basis` entry | provenance |
| `[identity]` | name, material, carrier, grown_by_stated, dataset, `traces` (CSV file names) | metadata |
| `[inputs.electrons]`, `[inputs.structure]`, `[inputs.measurement]` | stated values (registry keys only) | `sheet.input(...)` |
| `[calculated.<name>]` | arithmetic on stated inputs | `sheet.calculated(name)` |
| `[trace.<name>]` | trace metadata (file, B range, point count, sign, coverage) and trace-derived check values | `sheet.trace` |
| `[modelled.H_<name>]` | assumptions (`kind = "hypothesis"`, default) and fitted inputs (`kind = "calibrated"`) | `sheet.hypothesis(name)`, `sheet.calibrated` |
| `[context]` | other samples' values, published calculations of others, source estimates; `used_as_input = false` | never used |

## `[inputs.*]` records

Key names carry the unit (`n_per_cm2`, `well_width_nm`, `temperature_mK`, ...); the registry gives the SI conversion
(`input_si()` returns SI: m⁻², m, K, s, ...). Each key is either `"not stated"` or a record

```toml
n_per_cm2 = { value = 1.01e11, source = "H25 Methods, first paragraph", approx = false, note = "..." }
```

`value` (number, list of numbers or non-empty text, per the registry `kind`) and `source` are required; `approx = true` marks a
source value given with `~`/`≃`; `note` carries a qualifier the source states (never a hypothesis). A `source` must start with a
source code defined in `[sources]` and must not mention a hypothesis (`H_...`). The registry lists the keys: electrons
(`n_per_cm2`, `mobility_cm2_per_Vs`, `mobility_temperature_K`, `quantum_lifetime_ps`); structure (`description`, `well_width_nm`,
`layers`, `donor_sheet_density_per_cm2`, `background_impurity_density_per_cm3`, `growth_substrate_temperature_C`, optional
`delta_doping_distance_nm`, `screening_well_setback_centre_to_centre_nm`, `bulk_parallel_conduction_statement`); measurement
(`temperature_mK`, `wiring`, `piece_shape`, `piece_size_mm`, `contacts`, `contact_configuration_of_traces`, `hall_bar_width_um`,
`hall_bar_length_um`, `illumination`, `excitation_current_nA`, `excitation_frequency_Hz`, optional `sweep_rate_T_per_h`, `gates`).
A new input key is added to the registry (one place) before a sheet may use it.
A value the source gives only as *typical* for the paper's measurements or growths (Chung's 4 mm × 4 mm and 640 °C; Nakamura's 50 pA excitation
current) is **context**, not an input: the input is `"not stated"` and the typical value is quoted in `[context]` (`typical_*`).

### Layers

`structure.layers` is `"not stated"` or an array of `[[inputs.structure.layers]]` tables in growth order (surface first, substrate last,
as the sources draw them). Each layer: `name` (unique), `role` (cap, buffer, barrier, spacer, well, screening_well, doping_AlAs,
doping_SiGaAs, delta_doping, superlattice, substrate), `material`, `source`, optional `al_fraction`, `species`, `period`, `approx`,
`note`, and `thickness_nm` — the **stated thickness of that single layer**, never a sum (required except for `delta_doping`, `substrate` and a
superlattice given by `period`). An aggregate label printed in a source for a whole group of layers (Chung Fig. S3: "~1,100 nm" for the
entire superlattice) goes in `printed_total_nm` (never in `thickness_nm`). A `delta_doping` entry is a plane: it carries a `material`
that says only what the source draws (Nakamura: "Si plane ... no host layer drawn or labelled"), not a host layer the source does not show. Exactly one layer has role `well` (the primary well); when `well_width_nm` is stated its thickness must equal it.
A layer that is not drawn or labelled in the source is absent, not guessed (Nakamura: no thickness is labelled between the lower
Si plane and the substrate).

## `[calculated.<name>]`

`value`, `unit`, `expr`, `uses`, `reference_plane`. `expr` is arithmetic (`+ - * /`, numbers, parentheses) over `T("layer_name")`
(layer thickness in nm) and `I("section.key")` (an input in its registry unit); `uses` lists exactly what `expr` references
(`"layer:<name>"` or an input path), and every used input must be stated. The reader re-evaluates `expr` and refuses a stored `value`
that differs (relative 1e-9). Examples: Chung's 256 nm barrier sum and 259.395 nm donor-centre distance; Nakamura's 87 nm
setback. A calculated value is derived from the sheet, but it is **not** a source statement and keeps its `reference_plane`.

## `[trace.<name>]`

`file` is required (CSV name(s) relative to the sample folder). Single-CSV sections also carry `channel`, `B_min_T`, `B_max_T`,
`n_points` (the test suite re-reads the CSV and checks them), and where relevant `Rxy_sign`, `temperatures_mK`, coverage notes.
`[trace.derived_checks]` holds numbers derived from the delivered traces (plateau windows, ν checks, matched-point fields): they
check inputs and hypotheses and are never inputs.

## `[modelled.H_<name>]` — named hypotheses

Where a sheet is silent on something the pipeline needs, the assumption is a hypothesis; nothing else may supply it. Fields (all required
unless marked):

| field | meaning |
|---|---|
| `fills` | list of input paths this entry supplies. **Every path must be explicitly marked `"not stated"` in the sheet** (the string, or `structure.layers = "not stated"`); the reader refuses a path that is stated (a scalar, or a stated layer stack), a path the sheet does not list (an absent optional key) and an unregistered key. A modelled value may not shadow a stated one |
| `supplies` (optional) | registry `[model_quantities]` this entry supplies although no input key exists for them (`donor_distance_from_well_edge_nm`, `background_density_GaAs_per_cm3`, `background_density_AlGaAs_per_cm3`, `background_regions`, `donor_statistics`, `donor_reduction`); at most one entry per quantity. An entry describes **only what it supplies**: a distance is not a stack (`fills = []`, `supplies = ["donor_distance_from_well_edge_nm"]`), a contact configuration is not a piece size |
| `uses_calculated` (optional) | name of the `[calculated]` value this entry takes as its value (Chung's and Nakamura's donor distance) |
| `params` (optional) | table of numbers/strings that a consumer reads (`barrier_depth_nm`, `pairing`, `model`, `reduction`, `barrier_over_well`) |
| `kind` (optional) | `"hypothesis"` (default) or `"calibrated"` (below) |
| `interprets` (optional) | **stated** input paths whose meaning the hypothesis resolves (e.g. the reference plane of a distance) |
| `statement` | the hypothesis in one precise sentence |
| `value` **xor** `scan` | one value, or the scan list; `central` (optional) the default; `unit` for numbers |
| `reasoning` | why this value / range |
| `basis` | non-empty list of literature locations (equation, table, figure, section), each starting with a `[sources]` code |
| `error` | what is known about its error, and what is not |
| `independent_of_stated_mobility` | `true` only if the value was chosen without the sample's stated mobility; a hypothesis fitted to mobilities of the same sample family is `false` |
| `[modelled.H_x.check]` | `method`, `against` (**exactly one member of the closed set of check targets**, below), `status`, `result` |

### `kind = "calibrated"` (advisor's ruling on background impurities, NORTHSTAR.md, 2026-12-07)

No published growth sheet states the density of unintentional background impurities. For a sample whose sheet is silent, that one number
will be **calibrated on the sample's stated zero-field mobility** — only after dis-donors is accepted and xv-mobility agrees, and
**no sheet carries such an entry yet**. The schema and both readers support it:

```toml
[modelled.H_background_calibrated]
kind = "calibrated"
fills = ["structure.background_impurity_density_per_cm3"]
supplies = ["background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"]
unit = "cm^-3"
value = 7.0e12                       # exactly ONE number (no scan): the GaAs-region density
params = { barrier_over_well = 2.0, barrier_depth_nm = 200.0 } # how the second supplied quantity follows from it, and the barrier slab depth the fit used (both required by the adapter; part of the calibrated model)
calibrated_on = { quantity = "electrons.mobility_cm2_per_Vs", label = "mu(B=0)", source = "C21-SI Table S1, row n = 1.00" }
independent_of_stated_mobility = false
# statement, reasoning, basis, error, [check] as for a hypothesis; the check cannot be against the calibrated quantity
```

Rules enforced by both readers: `calibrated_on` has exactly `quantity` (a **stated** input path: the measured quantity it was fitted to), `label`
and `source` (a `[sources]` code); `value` is one number; the entry supplies something; `independent_of_stated_mobility` is `false` when the
quantity is the mobility; the entry's own `check.against` is not the calibrated quantity, **and no other entry may be checked against it** (that quantity is no longer
a check); a model quantity has one supplier, so a calibrated entry replaces the scan hypotheses it supplies. Provenance shows
status `calibrated`, source "calibrated on μ(B=0) (…)". `disorder.load_sheet` uses the calibrated value (GaAs region = `value`, AlGaAs
region = `value × params.barrier_over_well`) and records `status = "calibrated"` for the background. **The adapter additionally requires the calibrated entry to match the model it builds**: it supplies both background quantities (the writer's `fills`-only well-only form is `UnsupportedSample`); `params` is exactly `barrier_over_well` and `barrier_depth_nm`, finite and > 0; `params.barrier_depth_nm` equals `H_background_regions` `params.barrier_depth_nm` (relative 1e-9); no other entry still fills or supplies the background; otherwise `UnsupportedSample`.

#### Check targets: a closed set

`check.against` must be **exactly** one of: `"none stated"`, `"trace.derived_checks"`, or `"input:<section>.<key>"` for a registered input key
(e.g. `"input:electrons.mobility_cm2_per_Vs"`). The set is defined once, in `src/gt-sheets/registry.toml` `[check_targets]` (`fixed` list and
`input_prefix`; the input paths are the registry's own), and both readers build the same set from it. The comparison is exact: leading or trailing
whitespace, a different case, a parenthetical or other suffix, a prefix or truncation of a member, a fullwidth or Cyrillic or superscript look-alike
character, a non-string value are all **refused** (`SheetError`), never "normalised and accepted". The error message uses a Unicode-NFKC/casefold
normalisation only to name the intended member of a near-miss. Explanations belong in `check.method` / `check.result`. Every guard on a check
target (the calibrated-quantity guards below) therefore compares canonical strings only and cannot be bypassed by a different spelling.

`check.status` starts with `pending` (not yet run), `pass`, `fail`, or `not possible: <reason>`. For disorder hypotheses the check is
the zero-field mobility of the same model against the sample's own stated mobility; a stated mobility is only compared, never used to
pick a value in a scan. When `independent_of_stated_mobility = false`, a pass is a consistency check, not a validation.

## Reader API (Python; Julia mirrors it)

```python
import sys; sys.path.insert(0, "src/gt-sheets"); import sheets
sh = sheets.load("data/samples/chung-2021-n1.0/sheet.toml")     # validates everything above, raises SheetError
sh.input("electrons.n_per_cm2")            # stated value or raise NotStated
sh.input_si("electrons.n_per_cm2")         # SI (m^-2); sh.get_si(path) returns None if not stated
sh.input_record(path)                      # InputValue(value, source, approx, note)
sh.layers; sh.calculated("donor_layer_centre_from_well_edge_nm").value
sh.hypothesis("H_donor_sheet")             # Hypothesis(..., is_modelled=True); sh.hypotheses_for("structure.donor_sheet_density_per_cm2")
sh.supplier_of("donor_distance_from_well_edge_nm"); sh.calibrated    # model-quantity supplier; {name: entry} of kind "calibrated" (none yet)
sh.not_stated; sh.trace; sh.context; sh.provenance()   # provenance(): (field, kind, value, source-or-hypothesis)
```

## Versioning

`[schema] version = 1`. A change of the registry or of these rules bumps the version; readers refuse any other version.

## The disorder specification and the dis-donors adapter (`src/gt-sheets/disorder.py`)

One function reads what the sheet declares for the disorder model (`disorder.spec(sheet)`: donor-sheet scan, distance scan or calculated
distance, paired background densities, barrier depth, donor statistics, mirror reduction, roughness omitted) and one builds the model from
**explicit caller choices** (`disorder.load_sheet(path_or_sheet, {hypothesis name: value or "central"})`). The mobility check and any consumer use the same two functions, so a
changed hypothesis changes both. A choice must lie in the sheet's declared scan (or be the word `"central"`, which is resolved to the sheet's `central` and then passes the **same**
scan-membership check: a `central` outside its scan is refused). Membership is **exact** (float equality with a declared scan value, no tolerance; the resolved value is that number; only a distance the sheet *calculates* is compared at relative 1e-12). The two background values must form a declared
pair (paired by index); a sheet that lacks a needed hypothesis, or declares donor statistics, reduction or roughness this adapter cannot map, raises
`UnsupportedSample`; nothing is defaulted. Provenance (`stated` | `calculated` | `hypothesis` | `calibrated`) and the actual background regions
(well slab and the 200 nm barrier slabs on both sides, in segments) are carried in the returned `DisorderModel`.

Out-of-contract input **raises** (`ChoiceError` or `UnsupportedSample`) and is never silently recorded or replaced: a physical slab depth must be a
finite number > 0 (a negative depth would drop both barriers), every declared density, distance and width must be physical, and a **calibrated
entry is fixed** (no caller value for it is accepted, not even a repetition of its own value). `DisorderModel.choices` holds the *resolved* value of
every choice the model actually used; `DisorderModel.requested` holds the caller's words as given.
