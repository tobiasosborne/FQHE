# Material input schema

`gaas.toml` is the provenance-carrying input record for GaAs/Al_xGa_(1-x)As. It is parsed as TOML:

- `[material]` names the system, alloy-composition convention, and global unit/sign conventions.
- Each `[constants.<name>]` table has a `value`, `unit`, `uncertainty`, `conditions`, explicit `temperature`, `source`, `location`, and `default` field. `value` may be a number, a string formula, a descriptive extension marker, or a TOML table for multiple components. This keeps interpolation formulas machine-readable without pretending they are scalar numbers.
- `default = true` marks an input selected for the baseline model. Comments explain the choice; extension-only and alternative values remain false.
- `literature_alternatives` retains source-to-source disagreement. `x_max` can record a formula's machine-readable composition limit. `note` gives a concise modeling interpretation where needed.
- Sources are stored under `refs/<author-year-shortname>/` when downloadable. Exact table, equation, page, or abstract locations are given in `location`; a paywalled or abstract-only source is explicitly identified there.

Use SI in calculations. Relative dielectric constants have no units; band masses use `m_e`, the bare electron mass. Alloy formulas use `x` as the Al mole fraction. The constants file reports literature inputs, not computed or accepted-node results.
