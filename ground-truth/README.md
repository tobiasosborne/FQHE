# Ground truth

Benchmark numbers from the literature, read only by tests and validation (never by the pipeline).
Each file is plain text (CSV or TOML) and every row carries: quantity, value, uncertainty (or
"exact" / "none quoted"), units (dictionary conventions; say if converted and how), system
(fraction, N, N_φ, geometry, thickness, LL mixing), method, and source down to the table or
equation number with the `refs/` folder it was read from.
