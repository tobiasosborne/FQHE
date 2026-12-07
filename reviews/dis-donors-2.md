# Review of dis-donors-2 — round 1
Reviewer: Claude Sonnet 5.5
Verdict: ACCEPT

All three required changes hold when attacked. The ordinary writer cannot fit. The correlated-spectrum routes I tried are refused or labelled. Roughness is configured, carries provenance, and is consistent across every output. The physics is unchanged from the round-2 verified numbers; the stored runs replay byte-for-byte. Two things should be fixed before the first real calibration (minor 1 and 2).

## Major issues
None.

## Minor issues and nits

1. **Calibration does not record that the fixed model is incomplete.** `calibrate_background` runs on a sheet with no roughness table and returns an entry (probe: fixed-only μ = 329512 cm²/Vs; a 3×10⁵ target gave n_bg = 8.99×10¹⁴ cm⁻³ on the roughness-less barrier sheet). The mobility deficit from every omitted mechanism then lands in the background density. The entry's `error` says only "Model-dependent density… unquantified". Chung has no roughness and no n_d, so the real target sample will be in this situation. Fix: have `calibrate_background` read `all_lifetimes(...)["total"]["excludes"]` and write them into the entry's `error`/`statement`, or refuse unless the caller passes the exclusion explicitly (e.g. `accept_excluded=[...]`). Do this before the first real calibration, not as a later nicety.
2. **The gate is an attestation only.** `gate_passed is True` is checked, and `1`, `"yes"` and `None` are refused. Nothing checks that `dag.md` marks dis-donors-2 accepted or that xv-mobility agrees. That is as the advisor specified (explicit pass), but the node text should say plainly that the function cannot verify the gate. Also, `source` is free text and is not matched against the sheet's `[sources]`.
3. **Measurement independence is tested only on `standard_run`.** `scan_run` (the Chung path) is not covered. I checked it by hand: with the stated μ halved, the potential, donor positions, `lifetimes.csv`, `scans.csv` and `scan_grid.csv` columns 1–6 were identical, and only the ratio column doubled (11.6294 → 23.2587). Add a one-line test for `scan_run`.
4. **The calibration round-trip test covers a single uniform slab.** I checked the barrier case by hand (50 nm well, 200 nm barriers, ratio 2): 4.73×10¹⁴ cm⁻³ reproduced 200000 cm²/Vs to 2.2×10⁻¹⁶, and the entry carried `supplies` and `params`. Put that case in the test; the real target uses barriers.
5. **`scan_run` silently overrides a stated n_bg.** `s_ref` sets `n_bg=0.0` even if the sheet states a background density while leaving n_d unstated. No current sheet does this. Either refuse it or say it in the sidecar.
6. **The Chung sidecar's `sheet_sha256` (4ebc3a28…) is the SHA of the sheet's uncommitted gt-sheets-2 edit.** `HEAD:data/samples/chung-2021-n1.0/sheet.toml` hashes to 408b1a3a…. The diff touches only `[modelled]` prose, not `[inputs]` or `[calculated]`, so the run is unaffected. The hash will only resolve to a committed file once gt-sheets-2 is committed. The node should say so; regenerate if that sheet's inputs change.
7. The sidecar's `commit` records the parent HEAD (25a95c5), not the draft commit (22a0272). This is already stated in the sidecar, and the code SHA-256 pair identifies the code exactly. Not a defect.
8. The gt-sheets adapter (`src/gt-sheets/disorder.py:283`) passes `corr_model=sp.donor_statistics` through `lifetimes`/`S_remote`. It will now be refused for a correlated hypothesis. That is the intended behaviour, but gt-sheets-2 must use `all_lifetimes(..., rate_sensitivity=True)` or drop that path. Not counted against this node.

## Checked

**Tests.** `bin/light -- .venv/bin/python -m pytest test/dis-donors` → 21 passed in 20.6 s. The working tree for `src/dis-donors`, `test/dis-donors` and `runs/dis-donors` is clean against HEAD 22a0272.

**1. No fit in the writer; gated calibration.**
- I grepped every use of `measured_*` in `src/dis-donors`. It appears only in the loaders, in `calibrate_background`, in the sidecar ratio lines and in the `scan_grid.csv` ratio column.
- I did a mutation test on a scratch copy: injecting a fit into `standard_run` (n_bg from `calibrate_background` when a measurement exists) makes `test_writer_uses_measurements_only_for_comparison` fail.
- Calling `calibrate_background` without `gate_passed` raises `TypeError`. With `gate_passed` = False, None, 1 or `"yes"` it raises `ValueError`. Only `True` passes.
- It also refuses a non-positive or non-finite μ, a blank `source`, a μ that differs from the sheet's stated value, a target below the fixed-rate floor ("already exceed"), and correlated sheets. At the exact floor it returns density 0.
- Synthetic round trip: 200000 cm²/Vs → n_bg = 5.75204×10¹⁴ cm⁻³ (unrounded float); forward `all_lifetimes` gave 200000.00000000003, relative error 2.2×10⁻¹⁶ (test tolerance 1×10⁻¹²). The entry also loads through the gt-sheets `Sheet` reader as `kind="calibrated"` with `calibrated_on` (the test does this).
- The function mutates nothing; it returns `{"modelled": {"H_background_calibrated": …}}` and the sheet is untouched.
- `grep` finds no caller of `calibrate_background` outside the tests. No `kind = "calibrated"` entry exists in any `data/samples/*/sheet.toml` (only the SCHEMA.md and gt-sheets docs mention it). **No calibration has been run on a real sample.**

**2. Correlated spectra.** The test sheet with amplitude 0.9, ξ = 20 nm:
- Refused: `lifetimes(lambda q: S_remote(q, Sc, mat), Sc/S, mat)` (both the closure-over-correlated/uncorrelated integration-sheet variants), `S_remote`, `structure_factor`, `remote_rate_per_density`, `bg_rate_per_density(Sc)`, `mu_remote_asymptotic`, `calibrate_background`, `realise`, donor-inclusive `analytic_variance_J2`, `all_lifetimes` without the flag, and `make_run.main`. A model-name variant ("Suppressed-Longwave", "suppressed_longwave", "other") or NaN amplitude is also refused.
- Allowed and correct: `all_lifetimes(..., rate_sensitivity=True)` returns remote τ_q = 23.9584 ps with `label = "RATE SENSITIVITY ONLY…"` on remote and total; background-only calls on a correlated sheet, which do not involve donor statistics.
- The only remaining way to get an unlabelled correlated rate is for a caller to hand-multiply a structure factor onto `S_remote` output, which is not a library route.

**3. Roughness and provenance.**
- `has_roughness` requires all three values plus nonblank provenance. Partial tables, a blank/whitespace/non-string provenance, or `roughness_provenance=None` all raise. A missing table makes the total `complete=False` with `excludes`.
- I built Chung with the synthetic roughness (via the test's temporary copy). `lifetimes.csv`, `scan_grid.csv` (reference row) and both `scans.csv` slices agree to string equality, and μ = 310260 cm²/Vs (test asserts rel 1e-5). The sidecar says `total_complete = true` and records the roughness provenance (including a quoted string). Potential minus clean (remote+background, same seed) has std > 0.1 meV.
- **The new test would have caught the old bug.** Three mutations on a scratch copy of `make_run.py` each fail `test_scan_roughness_matches_lifetimes_and_potential`: (A) dropping roughness from `scan_grid.csv`, (B) dropping it from the potential, (C) dropping it from the `scans.csv` spacer slice.

**Physics unchanged; runs reproduced.**
- I regenerated both runs at seed 1 and N = 256 in `scratch/review-dis-donors-2/replay/`. All `.npy`/CSV artefacts are byte-identical to `runs/dis-donors/`, including `scan_grid.csv`. The sidecars differ only in the generation `commit` line.
- Round-2 numbers are reproduced: test-sheet remote 549.6 ps / 2.648 ps / 1.443×10⁷ cm²/Vs; Chung remote-only 4.18657×10⁸ cm²/Vs (11.63 × stated); the spacer scan and the 23.9584 ps correlated sensitivity.
- Sidecars carry the SHA-256 of the materials file, the sheet and both code files, plus the generation HEAD. The code SHAs match the files in the tree (`7e3a227f…`, `c2fac176…`). The Nyquist 0.201062 nm⁻¹ and corner 0.284345 nm⁻¹ values match π/dx and √2·π/dx for dx = 15.625 nm.

**Honesty of the node.** The node file states that real-sample calibration is gated and pending, that the Chung scan is a consistency statement and not a determination of n_bg, that roughness is absent for Chung (totals incomplete, μ upper bounds), and lists the modelled approximations (T = 0, RPA without local-field correction, sheet donor layer, square-well without penetration). Nothing is claimed as established beyond the tests listed. The "21 tests" count is correct. gt-sheets was not counted.

Scratch: `scratch/review-dis-donors-2/` (probe1–3, mutation copy, replays).
