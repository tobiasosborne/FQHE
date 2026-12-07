# gt-iconic — a classic full-range GaAs electron-gas trace with both channels (Willett et al. 1987, Fig. 1), digitised

Status: **draft** (worker: Sonnet 5.5; round 1 FIX NEEDED by GPT-6.2 Sol, revised below, awaiting round 2). Date: 2026-12-07.

## Statement

Deliver one classic electron-gas trace with **both** R_xx and R_xy over a full range of field, as a third comparison for the final figure, **labelled as digitised**:
Fig. 1 of R. Willett, J.P. Eisenstein, H.L. Störmer, D.C. Tsui, A.C. Gossard, J.H. English, Phys. Rev. Lett. 59, 1776 (1987) (the 5/2 paper): ρ_xx and ρ_xy of one
GaAs/AlGaAs single-interface heterostructure (n = 3.0 × 10¹¹ cm⁻², μ = 1.3 × 10⁶ cm²/Vs, both as stated by the paper) from B ≈ 0 to 30.3 T, with the integer plateaus
ν = 2, 1 and the fractions 5/3, 4/3, 4/5, 2/3, 3/5, 4/7, 3/7, 2/5 and others labelled.

This is a **reading of a printed figure**, not measured data of known precision. Three limitations are structural and are not removable by better digitising:

1. **The figure is a raster.** The only lawful copy found (CaltechAUTHORS, publicly accessible) is a 1-bit CCITT scan with no vector paths. The curves are followed on the pixel image
   (about 91.8 px/T and 794 px per h/e²; the drawn line is ~6 px thick).
2. **The ρ_xx axis of Fig. 1 has no scale.** Only its zero is marked. The longitudinal trace of record, `rxx_plotted_units.csv`, is a **raster normalisation** (pixels above the zero line divided by the pixels per h/e² of the labelled ρ_xy axis);
   it is not in Ω, not in h/e², and carries **no absolute amplitude**. The published figure supports a **shape and position (B) comparison** for this channel only. No Ω-valued ρ_xx file is delivered (see "Changes after round 1").
3. **Fig. 1 is a composite of four traces** (hybrid magnet with fixed base field), at ~150 mK except the high-field Hall trace at 85 mK, with the high-field ρ_xx "reduced in amplitude by a factor 2.5
   for clarity"; the sample geometry (Hall bar or other), contacts and excitation are **not stated** in the paper.

## What was built

| path | what |
|---|---|
| `data/samples/willett-1987/rxy.csv` | R_xy(B) in Ω = (axis value in h/e²) × 25812.80746 Ω, 2736 points, 0.04–30.21 T, `#` header with source, method, errors |
| `data/samples/willett-1987/rxx_plotted_units.csv` | the longitudinal trace of record: ρ_xx **as plotted** (raster normalisation, no stated amplitude; the caption's ×2.5 on the high-field piece **not** applied; composite join near 13.1 T); 17218 points, B non-decreasing (ties on near-vertical flanks) |
| `data/samples/willett-1987/digitise.py` | the digitiser (raster extraction from `refs/`, tick calibration, ρ_xy tracker, ρ_xx piece routing); `bin/light -- .venv/bin/python -I data/samples/willett-1987/digitise.py <diag_dir>` also writes an overlay PNG |
| `data/samples/willett-1987/exploratory/rxx_scale_estimate.py`, `rxx_scale.json` | **exploratory only, not a trace and read by nothing**: the Ω-per-plotted-unit comparison with Fig. 2 (scale from the 100 Ω bar, 100 mK curve, ×2.5 caption factor assumed irrelevant at 4–6 T) |
| `data/samples/willett-1987/checks.py`, `checks.json` | consistency checks (below) |
| `data/samples/willett-1987/verify_sheet.py` | schema and file-metadata check of `sheet.toml` for this sample (`test/gt-sheets` enumerates the original samples only) |
| `data/samples/willett-1987/calibration.json` | calibration numbers, seeds, break position, PDF sha256 |
| `data/samples/willett-1987/sheet.toml` | sample sheet, schema v1 (`data/samples/SCHEMA.md`, validated by `src/gt-sheets/sheets.py` and, for this sample specifically, by `verify_sheet.py`; `test/gt-sheets` does **not** cover this sample, see "Changes after round 1") |
| `data/samples/willett-1987/raw/PROVENANCE.md`, `raw/paper.pdf` (symlink) | source, URL, sha256; the PDF itself stays in untracked `refs/` (APS copyright) |
| `refs/willett-1987-even-denominator/{paper.pdf,SOURCE.txt}` | the local copy and its provenance |

Run order for a clean reproduction: `digitise.py` (writes rxy.csv, rxx_plotted_units.csv, calibration.json) → `checks.py` → `verify_sheet.py`; optionally `exploratory/rxx_scale_estimate.py`.

**Source choice.** Willett 1987 was chosen because a lawful local copy exists. The Störmer/Tsui multi-fraction figure was not obtained: Störmer's RMP 71, 875 (1999) is not open, and the Nobel-lecture PDFs
and the MIT reproduction are rasters of an idealised schematic (Störmer Fig. 18) or of chart-paper scans, per `nodes/gt-experiment-data.md`; I did not re-open them. Willett's sheet is poorer than
Pan's: one sentence in the text and two captions.

## Method (digitise.py)

1. **Calibration** on the figure's own tick marks: 30 of the 31 bottom ticks (0…30 T; the 3 T tick merges with the curve and is dropped) and **all six labelled left-axis ticks** (0, 0.5, 1, 1.5, 2, 2.5 h/e²; rows 2814, 2417, 2023.5, 1627.5, 1225, 830), linear least squares.
   Result: 91.79 px/T; 793.8 px per h/e². Residuals: **B max 0.029 T, rms 0.0125 T**; **ρ_xy max 0.0039 h/e²** (3.1 px).
2. **ρ_xy** (drawn on top, monotone): column-by-column run tracker on the ink mask (overlap with the previous run, expected line width; columns where the run merges with another line or an arrow shaft are trimmed to the
   expected width). 2770 columns tracked, 5 trimmed, 13 coasted (not delivered); the columns of the break-mark squiggle (x = 2488…2518 px, B = 12.94–13.27 T) are also not delivered (2736 delivered).
3. **ρ_xx**: the ink minus the ρ_xy band minus the bottom axis line splits into connected pieces. The twelve pieces that belong to ρ_xx are chosen **by hand** (one seed pixel each, `SEEDS`, checked on the overlay).
   Within a piece the centre line is the minimum-cost path (cost low on the ridge of the distance transform) from its leftmost to its rightmost ink pixel; the thin horizontal reference dashes of the ρ_xy plateaus are removed first;
   needle tips of narrow peaks, which a minimum-cost path cuts, are recovered from the connected ink; pieces are joined by straight segments (across the ρ_xy band, where the figure itself breaks ρ_xx, and along the axis
   line where ρ_xx ≈ 0). Points where the curve merges with the axis line (|ρ_xx| below ~0.014 plotted units) are set to 0 (one-sided: unresolved).
   Three earlier attempts failed and were discarded: a whole-curve shortest path (takes shortcuts along the axis line and the ρ_xy line instead of climbing the peaks), a column tracker (loses steep flanks), and a
   path with apex waypoints (still shortcuts). The overlay of the final version (`scratch/gt-iconic/diag/overlay.png`, local) follows every ρ_xx peak and flank visually.
4. **Digitisation error** (stated in the headers; an estimate, not a confidence interval): **B ±0.040 T** (tick-fit residual + 1 px); **R_xy ±0.0065 h/e² = ±167 Ω** (six-tick residual max 0.0039 + 1 px centre line + 1 px for the sensitivity to where the slightly irregular printed ticks are read; with 1 px only: ±0.0052 = ±134 Ω; an independent reading of the six ticks by the reviewer gave max residual 0.0046 and ±151 Ω; this is an **estimate that includes the tick-reading sensitivity**, not a confidence interval); ρ_xx ±0.015 plotted units (1 px + centre-line
   ambiguity), **narrow peak tips ±0.03 units, the 6.9 T needle ±0.1 units** (a needle of ~10 px width, tip recovered from the top of the ink minus a half line width), the low-field Shubnikov–de Haas region (B < 3 T) where the drawn line is up to ~20 px thick is
   less reliable still. These are errors of reading the figure; the paper states no error bar for any point.

## How it was checked

All checks are consistency checks against what the same paper states; nothing is fed back into the traces (`checks.py` reads the sheet only for the stated n). Tabulated values from `checks.json`.

**Plateau values of R_xy against h/(νe²)** (the point of smallest local slope among points within 0.03 h/e² of 1/ν; the plateau window = contiguous interval with |ρ_xy − 1/ν| < 0.01 h/e²; six-tick calibration). The 4/5 row is the value at a **local flattening in the overview**: the authors describe the quantised 4/5 and 5/7 plateaus as absent from Fig. 1 (p. 1778), and the filling label sits on the longitudinal minimum.

| ν | 1/ν | ρ_xy at the flattest point (h/e²) | deviation | plateau window (T) | implied n at the window midpoint (10¹¹ cm⁻²) |
|---|---|---|---|---|---|
| 2 | 0.5000 | 0.5022 | +0.43 % (+56 Ω) | 5.52–6.39 | 2.88 |
| 5/3 | 0.6000 | 0.5985 | −0.24 % (−38 Ω) | 6.75–7.24 | 2.82 |
| 4/3 | 0.7500 | 0.7454 | −0.62 % (−120 Ω) | 8.72–9.10 | 2.87 |
| 1 | 1.0000 | 0.9972 | −0.28 % (−72 Ω) | 10.65–12.92 (broad, asymmetric; midpoint not a density measure) | 2.85 |
| 4/5 (local flattening) | 1.2500 | 1.2479 | −0.17 % (−54 Ω) | 14.91–15.32 | 2.92 |
| 2/3 | 1.5000 | 1.4986 | −0.09 % (−37 Ω) | 17.38–18.77 | 2.91 |
| 3/5 | 1.6667 | 1.6689 | +0.14 % (+58 Ω) | 19.67–20.41 | 2.91 |
| 4/7 | 1.7500 | 1.7543 | +0.25 % (+111 Ω) | 20.75–21.24 | 2.90 |
| 3/7 | 2.3333 | 2.3338 | +0.02 % (+11 Ω) | 27.66–28.42 | 2.91 |
| 2/5 | 2.5000 | 2.4931 | −0.28 % (−178 Ω) | 29.44–30.21 (right-censored at the end of the trace) | 2.88 |

The plateau values deviate from h/(νe²) by **−0.62 % … +0.43 %** (−178 … +111 Ω). Nine of the ten deviations lie inside the quoted ±167 Ω estimate; **the 2/5 value (−178 Ω, −0.28 % of its plateau value)
lies about 7 % outside it** (the 2/5 window is right-censored: the trace ends at 30.3 T before the plateau is crossed, so its "flattest point" is a one-sided reading). The five-tick version of the calibration extrapolated this plateau;
with all six labelled ticks (up to 2.5 h/e²) it is an interpolation, and the deviation is the measured one, not a claim of agreement. The digitised plateaus are therefore consistent with exact quantisation only to roughly the quoted reading precision, with 2/5 marginally outside it.
Because the plateau value of every ν is read from a curve that the authors drew, this checks the digitiser and the figure, not the physics of the sample.

**Filling-factor positions B = nh/(νe) for the stated density.** n = 3.0 × 10¹¹ cm⁻² gives B(ν = 1) = 12.41 T. The centres of the digitised plateau windows imply **n = 2.82–2.92 × 10¹¹ cm⁻²** (mean of the ten values
2.89 × 10¹¹), i.e. **2.5–6 % below the stated 3.0 × 10¹¹** (mean 3.8 %). This span is **descriptive**: it is of the order of the plateau widths and the ±0.04 T digitisation error, the 2/5 window is right-censored, and the ν = 1 window is broad and asymmetric (its midpoint is not a density measure). At the positions
predicted from n = 3.0 × 10¹¹, ρ_xy is off its plateau by +2.0 … +4.5 % for ν = 4/5, 5/3, 4/3, 3/5, 4/7, 3/7 (the predicted B lies at the high-field edge of the plateau; 2/5 falls beyond the end of the trace at 31.0 T) and within 0.5 % at ν = 2, 1, 2/3.
The paper itself says the stated n and μ "depend slightly on the precise illumination conditions", and the figure is a composite from two magnets; I cannot tell which of these (or a field calibration of the
printed axis) explains the ~3.8 %. It is therefore **not established** that n = 3.0 × 10¹¹ cm⁻² is the density of the trace in Fig. 1; the sheet keeps the stated value as the stated input, and the density implied by the figure's own plateaus (about 2.9 × 10¹¹) is a
trace-derived check value.

**ρ_xx minima** (plotted units, a raster normalisation): `checks.py` takes the **minimum of the digitised ρ_xx within ±0.25 T of the stated-density prediction B_ν**. These are at the baseline within the digitisation for ν = 2 and ν = 1 (0.0 at 5.95 T and 12.16 T), and small elsewhere: 0.04 (5/3), 0.08 (3/5), 0.27–0.33 (4/7, 2/3), 0.54 (4/5), 0.41 (4/3), 1.93 (3/7: the minimum sits at the edge of the ±0.25 T window, 29.19 T, i.e. the window lies on a flank, not at a minimum). Qualitative consistency with the labelled minima of the figure; no quantitative claim is made, and the minima are displaced from B_ν by up to 0.25 T by construction.

**Exploratory ρ_xx scale comparison** (`exploratory/rxx_scale.json`; **not a calibration, not delivered as a trace**): the 100 mK dash-dot curve of Fig. 2 has peaks of 403 Ω (4.33 T) and 751 Ω (5.60 T) against the 100 Ω bar (167 px); the same peaks in the digitised Fig. 1 read 0.394 and 0.509 plotted units (150 mK), i.e. 1023 and 1475 Ω per plotted unit. The two ratios differ by 44 %, the matched peaks shift by 0.08 and 0.12 T between figures, the paper describes temperature-dependent peak shapes (pp. 1777–1778), and there is no stated basis for the earlier extra ±10 % widening or for extending a low-field ratio to the ×2.5 high-field piece. ρ_xx is a diagonal resistivity whose geometry factor the paper does not give, so no conversion to a four-terminal R_xx is possible. **No bounded amplitude claim is made.** Assumptions of the exploration: scale from the Fig. 2 100 Ω bar, factor 2.5 irrelevant at 4–6 T, same quantity at 100 and 150 mK.

## Results

| item | value |
|---|---|
| source figure | Willett et al., PRL 59, 1776 (1987), Fig. 1 (journal p. 1777); 1-bit raster, no vector paths |
| field range | rxy.csv 0.04–30.21 T; rxx_plotted_units.csv 0.05–30.29 T |
| temperature | ~150 mK; the high-field Hall trace at 85 mK (caption; the start field of that trace is not stated, so the transition field is uncertain; `temperatures_mK` is in each trace entry of `sheet.toml`) |
| stated sample | MBE single-interface GaAs/AlGaAs; n = 3.0 × 10¹¹ cm⁻², μ = 1.3 × 10⁶ cm²/Vs, after low-temperature LED illumination (p. 1776, last paragraph) |
| digitisation error | B ±0.040 T; R_xy ±167 Ω (0.0065 h/e², estimate incl. tick-reading sensitivity); ρ_xx ±0.015 plotted units (±0.03 at narrow tips, ±0.1 at the 6.9 T needle) |
| break of the composite | marks at x = 2497–2503 px = 13.1 T on the figure's ticks (caption: "≈12 T") |

## Unresolved / failed

* **Raster only.** The error estimate (±2–4 px) comes from the tick-fit residual and the line width; the scan and the printer's drawing add distortions that are not quantified. I did not digitise Fig. 1 twice independently
  (the round-1 reviewer re-read 13 Hall points and ten ρ_xx columns: largest differences 0.0048 T and 21.6 Ω, ρ_xx within 0.002 plotted units); only the internal checks above and that review exist.
* **The ρ_xx scale is not stated** in Fig. 1: no absolute ρ_xx amplitude is delivered. The caption's ×2.5 on the high-field ρ_xx piece is **not applied**; the join near 13.1 T is recorded in the sheet (`composite_join_T`), and it is **unresolved** which field the "high-field" label refers to (caption "≈12 T", figure marks at 13.1 T on its axis). A display correction (×2.5 above 13.1 T) would be invisible at the join since ρ_xx ≈ 0 there.
* **The implied density differs from the stated density by ~3.8 %** (see above), cause unknown.
* **Sheet is nearly empty by the paper's own sparsity:** no layer stack, spacer, donor density, well, geometry, contacts, wiring or excitation is stated. Hence **no `[modelled.*]` hypotheses were written here** (that belongs to
  gt-sheets / the pipeline); a Hall bar vs van der Pauw geometry is open.
* **Single-interface, not a quantum well:** `structure.well_width_nm` is "not stated" because there is none; a model of this sample needs a triangular-well (self-consistent) envelope, which is an assumption of the model, not of the sheet.
* **Near the break marks** (13.1 T) the ρ_xy columns are omitted and the ρ_xx path may be perturbed by up to ~0.1 plotted units within ±0.15 T (the squiggle of the marks lies on the baseline).
* Low-field ρ_xx (B < 3 T): several Shubnikov–de Haas peaks overlap and the line is thick; the minimum-cost path cuts peak tips (partly recovered); amplitudes there are lower bounds within ±0.03 units.
* The Störmer/Tsui trace was not examined here (not retrieved lawfully; see above).
* The index `refs/README.md` does not list the new folder (not my file): please add a line (below).
* `test/gt-sheets` does not cover this sample (it enumerates the original four); `verify_sheet.py` is the sample-specific check.

## Proposed dictionary entries

None. "Digitised" is a provenance label, not a symbol. (Possibly an entry for the figure unit "plotted unit" if a later node uses `rxx_plotted_units.csv`; this node does not need it.)

## References fetched

* `refs/willett-1987-even-denominator/` — R. Willett, J.P. Eisenstein, H.L. Störmer, D.C. Tsui, A.C. Gossard, J.H. English, "Observation of an Even-Denominator Quantum Number in the Fractional Quantum Hall Effect", Phys. Rev. Lett. 59, 1776 (1987), DOI 10.1103/PhysRevLett.59.1776, arXiv: none. `paper.pdf` (4-page raster scan, sha256 338a7da0…0cb652da0c), `SOURCE.txt` (URL, licence status). Retrieved 2026-12-07 from CaltechAUTHORS (`https://resolver.caltech.edu/CaltechAUTHORS:20120626-114637114`), where the record is publicly accessible and states "© 1987 American Physical Society; no commercial reproduction, distribution, display or performance rights"; kept for research reading only in untracked `refs/`, not copied into the tracked tree.

## Changes after round 1

Review: `reviews/gt-iconic.md` (GPT-6.2 Sol, FIX NEEDED, two major issues and four minor items).

1. **Plotted units for ρ_xx (major 1).** `rxx.csv` (Ω, scale 1248 Ω/unit, ×2.5 applied) is **deleted**. `rxx_plotted_units.csv` is the longitudinal trace of record, as plotted, with the ×2.5 **not** applied;
   the composite join near 13.1 T is recorded in its header and in `sheet.toml` (`composite_join_T`, with the "~12 T" caption caveat). The sheet's `identity.traces` and the trace entries list only `rxx_plotted_units.csv` and `rxy.csv`;
   `sheet.toml` states that the published figure supports a shape and position comparison for this channel and that no absolute amplitude is stated. The Fig. 2 comparison is kept as an exploratory estimate in
   `data/samples/willett-1987/exploratory/` (script + json, labelled as exploratory, 100 Ω bar, ×2.5 caption factor assumed irrelevant at 4–6 T, no bounded range; the earlier 920–1622 Ω range with an unsupported 10 % widening is dropped),
   read by nothing. Wording throughout: "plotted units" / "raster normalisation", never "units h/e²".
2. **Hall calibration (major 2).** All six labelled ticks are now fitted (the top 2.5 tick at raster row 830 was excluded by the old row window `900:`; now `800:`, the row at 767 is not a tick). Result: 793.8 px per h/e² (was 793.5),
   max residual 0.00394 h/e² (was 0.0036), stated error **±0.0065 h/e² = ±167 Ω** (was ±126 Ω; the residual + 2 px, the second pixel for the irregular printed ticks; 1 px only would give ±134 Ω, the reviewer's independent tick reading ±151 Ω).
   `calibration.json`, `checks.json`, `rxy.csv` and `rxx_plotted_units.csv` are regenerated (changes of order 0.04 % in the vertical scale). The five-tick "extrapolation" statement is removed. Measured plateau discrepancies are tabulated in Ω; the 2/5 value (−178 Ω) lies slightly outside the quoted ±167 Ω and the text says so; the claim of agreement is qualified.
3. **Minor items.** `temperatures_mK` added to both trace entries (150 mK; 85 mK high-field Hall segment, transition field kept uncertain); the 4/5 row is described as a local flattening (authors: 4/5 and 5/7 absent from Fig. 1); the density span is called descriptive (2/5 right-censored, ν = 1 broad and asymmetric; flags `window_right_censored`, `window_broad_gt_1T` added to `checks.json`); the ρ_xx minima are described as minima within ±0.25 T of the stated-density prediction; the longitudinal CSV header, docstrings and sheet use "raster normalisation" rather than "units h/e²"; `verify_sheet.py` added for the sample-specific schema and file-metadata checks (loads under schema v1, 24 provenance rows, columns, B range and point count of both CSVs match the sheet, no Ω ρ_xx file).
4. **Runs.** `checks.py` and `digitise.py` re-run; `verify_sheet.py` passes. `test/gt-sheets`: 15 passed, 1 failed (`test_stated_values_and_si`, line 173: `chung-2021-n1.0` `structure.growth_substrate_temperature_C` is now "not stated" in the sheet that the other worker is editing); unrelated to this node and not edited by me. The suite does not cover Willett in any case.
