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
| `[modelled.H_<name>]` | assumptions | `sheet.hypothesis(name)` |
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

### Layers

`structure.layers` is `"not stated"` or an array of `[[inputs.structure.layers]]` tables in growth order (surface first, substrate last,
as the sources draw them). Each layer: `name` (unique), `role` (cap, buffer, barrier, spacer, well, screening_well, doping_AlAs,
doping_SiGaAs, delta_doping, superlattice, substrate), `material`, `source`, optional `al_fraction`, `species`, `period`, `approx`,
`note`, and `thickness_nm` — the **stated thickness of that single layer**, never a sum (required except for `delta_doping` and
`substrate`). Exactly one layer has role `well` (the primary well); when `well_width_nm` is stated its thickness must equal it.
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
| `fills` | list of **not stated** input paths this hypothesis supplies; the reader refuses a hypothesis that fills a *stated* input (a modelled value may not shadow a stated one) |
| `interprets` (optional) | **stated** input paths whose meaning the hypothesis resolves (e.g. the reference plane of a distance) |
| `statement` | the hypothesis in one precise sentence |
| `value` **xor** `scan` | one value, or the scan list; `central` (optional) the default; `unit` for numbers |
| `reasoning` | why this value / range |
| `basis` | non-empty list of literature locations (equation, table, figure, section), each starting with a `[sources]` code |
| `error` | what is known about its error, and what is not |
| `independent_of_stated_mobility` | `true` only if the value was chosen without the sample's stated mobility; a hypothesis fitted to mobilities of the same sample family is `false` |
| `[modelled.H_x.check]` | `method`, `against` (`input:<path>`, `trace.…` or `none stated`), `status`, `result` |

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
sh.not_stated; sh.trace; sh.context; sh.provenance()   # provenance(): (field, kind, value, source-or-hypothesis)
```

## Versioning

`[schema] version = 1`. A change of the registry or of these rules bumps the version; readers refuse any other version.
