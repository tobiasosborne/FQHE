# gt-iconic — a classic full-range GaAs electron-gas trace with both channels (Willett et al. 1987, Fig. 1), digitised

Status: **draft** (worker: Sonnet 5.5; not yet reviewed). Date: 2026-12-07.

## Statement

Deliver one classic electron-gas trace with **both** R_xx and R_xy over a full range of field, as a third comparison for the final figure, **labelled as digitised**:
Fig. 1 of R. Willett, J.P. Eisenstein, H.L. Störmer, D.C. Tsui, A.C. Gossard, J.H. English, Phys. Rev. Lett. 59, 1776 (1987) (the 5/2 paper): ρ_xx and ρ_xy of one
GaAs/AlGaAs single-interface heterostructure (n = 3.0 × 10¹¹ cm⁻², μ = 1.3 × 10⁶ cm²/Vs, both as stated by the paper) from B ≈ 0 to 30.3 T, with the integer plateaus
ν = 2, 1 and the fractions 5/3, 4/3, 4/5, 2/3, 3/5, 4/7, 3/7, 2/5 and others labelled.

This is a **reading of a printed figure**, not measured data of known precision. Three limitations are structural and are not removable by better digitising:

1. **The figure is a raster.** The only lawful copy found (CaltechAUTHORS, publicly accessible) is a 1-bit CCITT scan with no vector paths. The curves are followed on the pixel image
   (about 91.8 px/T and 794 px per h/e²; the drawn line is ~6 px thick).
2. **The ρ_xx axis of Fig. 1 has no scale.** Only its zero is marked. rxx.csv uses an *estimated* scale (1248 Ω per plotted unit, range 920–1622) obtained from the 100 Ω bar of
   Fig. 2 of the same paper; the primary digitised values (`rxx_plotted_units.csv`) are not in Ω and **not in h/e²**.
3. **Fig. 1 is a composite of four traces** (hybrid magnet with fixed base field), at ~150 mK except the high-field Hall trace at 85 mK, with the high-field ρ_xx "reduced in amplitude by a factor 2.5
   for clarity"; the sample geometry (Hall bar or other), contacts and excitation are **not stated** in the paper.

## What was built

| path | what |
|---|---|
| `data/samples/willett-1987/rxy.csv` | R_xy(B) in Ω = (axis value in h/e²) × 25812.80746 Ω, 2736 points, 0.04–30.21 T, `#` header with source, method, errors |
| `data/samples/willett-1987/rxx.csv` | R_xx(B) in Ω with the ESTIMATED scale and the caption's factor 2.5 above the break (13.10 T); 17218 points, B non-decreasing (ties on near-vertical flanks) |
| `data/samples/willett-1987/rxx_plotted_units.csv` | the primary digitised ρ_xx values, "as plotted" on the pixels-per-unit of the labelled ρ_xy axis (a plotting unit, not h/e²) |
| `data/samples/willett-1987/digitise.py` | the digitiser (raster extraction from `refs/`, tick calibration, ρ_xy tracker, ρ_xx piece routing); `bin/light -- .venv/bin/python -I data/samples/willett-1987/digitise.py <diag_dir>` also writes an overlay PNG |
| `data/samples/willett-1987/rxx_scale_estimate.py`, `rxx_scale.json` | the ρ_xx scale estimate from Fig. 2 (run after the first run of `digitise.py`; then `digitise.py` again writes rxx.csv) |
| `data/samples/willett-1987/checks.py`, `checks.json` | consistency checks (below) |
| `data/samples/willett-1987/calibration.json` | calibration numbers, seeds, break position, PDF sha256 |
| `data/samples/willett-1987/sheet.toml` | sample sheet, schema v1 (`data/samples/SCHEMA.md`, validated by `src/gt-sheets/sheets.py`; `test/gt-sheets` passes with it present: 16 passed) |
| `data/samples/willett-1987/raw/PROVENANCE.md`, `raw/paper.pdf` (symlink) | source, URL, sha256; the PDF itself stays in untracked `refs/` (APS copyright) |
| `refs/willett-1987-even-denominator/{paper.pdf,SOURCE.txt}` | the local copy and its provenance |

Run order for a clean reproduction: `digitise.py` (writes rxy.csv, rxx_plotted_units.csv) → `rxx_scale_estimate.py` (writes rxx_scale.json) → `digitise.py` again (writes rxx.csv) → `checks.py`.

**Source choice.** Willett 1987 was chosen because a lawful local copy exists. The Störmer/Tsui multi-fraction figure was not obtained: Störmer's RMP 71, 875 (1999) is not open, and the Nobel-lecture PDFs
and the MIT reproduction are rasters of an idealised schematic (Störmer Fig. 18) or of chart-paper scans, per `nodes/gt-experiment-data.md`; I did not re-open them. Willett's sheet is poorer than
Pan's: one sentence in the text and two captions.

## Method (digitise.py)

1. **Calibration** on the figure's own tick marks: 30 of the 31 bottom ticks (0…30 T; the 3 T tick merges with the curve and is dropped) and the 5 left-axis ticks (0, 0.5, 1, 1.5, 2 h/e²), linear least squares.
   Result: 91.79 px/T; 793.5 px per h/e². Residuals: **B max 0.029 T, rms 0.0125 T**; **ρ_xy max 0.0036 h/e²** (2.9 px).
2. **ρ_xy** (drawn on top, monotone): column-by-column run tracker on the ink mask (overlap with the previous run, expected line width; columns where the run merges with another line or an arrow shaft are trimmed to the
   expected width). 2770 columns tracked, 5 trimmed, 13 coasted (not delivered); the columns of the break-mark squiggle (x = 2488…2518 px, B = 12.94–13.27 T) are also not delivered (2736 delivered).
3. **ρ_xx**: the ink minus the ρ_xy band minus the bottom axis line splits into connected pieces. The twelve pieces that belong to ρ_xx are chosen **by hand** (one seed pixel each, `SEEDS`, checked on the overlay).
   Within a piece the centre line is the minimum-cost path (cost low on the ridge of the distance transform) from its leftmost to its rightmost ink pixel; the thin horizontal reference dashes of the ρ_xy plateaus are removed first;
   needle tips of narrow peaks, which a minimum-cost path cuts, are recovered from the connected ink; pieces are joined by straight segments (across the ρ_xy band, where the figure itself breaks ρ_xx, and along the axis
   line where ρ_xx ≈ 0). Points where the curve merges with the axis line (|ρ_xx| below ~0.014 plotted units) are set to 0 (one-sided: unresolved).
   Three earlier attempts failed and were discarded: a whole-curve shortest path (takes shortcuts along the axis line and the ρ_xy line instead of climbing the peaks), a column tracker (loses steep flanks), and a
   path with apex waypoints (still shortcuts). The overlay of the final version (`scratch/gt-iconic/diag/overlay.png`, local) follows every ρ_xx peak and flank visually.
4. **Digitisation error** (stated in the headers; an estimate, not a confidence interval): **B ±0.040 T** (tick-fit residual + 1 px); **R_xy ±0.0049 h/e² = ±126 Ω**; ρ_xx ±0.015 plotted units (1 px + centre-line
   ambiguity), **narrow peak tips ±0.03 units, the 6.9 T needle ±0.1 units** (a needle of ~10 px width, tip recovered from the top of the ink minus a half line width), the low-field Shubnikov–de Haas region (B < 3 T) where the drawn line is up to ~20 px thick is
   less reliable still. These are errors of reading the figure; the paper states no error bar for any point.

## How it was checked

All checks are consistency checks against what the same paper states; nothing is fed back into the traces (`checks.py` reads the sheet only for the stated n). Tabulated values from `checks.json`.

**Plateau values of R_xy against h/(νe²)** (the point of smallest local slope among points within 0.03 h/e² of 1/ν; the plateau window = contiguous interval with |ρ_xy − 1/ν| < 0.01 h/e²):

| ν | 1/ν | ρ_xy at the flattest point (h/e²) | deviation | plateau window (T) | implied n at the window midpoint (10¹¹ cm⁻²) |
|---|---|---|---|---|---|
| 2 | 0.5000 | 0.5021 | +0.42 % | 5.52–6.39 | 2.88 |
| 5/3 | 0.6000 | 0.5985 | −0.25 % | 6.75–7.24 | 2.82 |
| 4/3 | 0.7500 | 0.7454 | −0.61 % | 8.72–9.10 | 2.87 |
| 1 | 1.0000 | 0.9974 | −0.26 % | 10.65–12.92 (broad, asymmetric; midpoint not a density measure) | 2.85 |
| 4/5 | 1.2500 | 1.2481 | −0.15 % | 14.91–15.32 | 2.92 |
| 2/3 | 1.5000 | 1.4983 | −0.11 % | 17.38–18.77 | 2.91 |
| 3/5 | 1.6667 | 1.6693 | +0.16 % | 19.67–20.41 | 2.91 |
| 4/7 | 1.7500 | 1.7547 | +0.27 % | 20.75–21.24 | 2.90 |
| 3/7 | 2.3333 | 2.3344 | +0.05 % | 27.65–28.39 | 2.90 |
| 2/5 | 2.5000 | 2.4939 | −0.25 % | 29.41–30.21 | 2.88 |

The plateau values agree with h/(νe²) to **−0.6 % … +0.4 %**, which is the size of the calibration residual (0.0036 h/e² = 0.7 % at ν = 2, 0.14 % at ν = 2/5): the digitised plateaus are consistent
with exact quantisation to the precision of the reading. The 2/5 plateau (2.494) is outside the calibrated range of the left axis (ticks only up to 2.0), so that value is an extrapolation by 0.5 h/e² and a mild
test of the calibration. Because the plateau value of every ν is read from a curve that the authors drew, this checks the digitiser and the figure, not the physics of the sample.

**Filling-factor positions B = nh/(νe) for the stated density.** n = 3.0 × 10¹¹ cm⁻² gives B(ν = 1) = 12.41 T. The centres of the digitised plateau windows imply **n = 2.82–2.92 × 10¹¹ cm⁻²** (mean of the ten values
2.88 × 10¹¹), i.e. **2.5–6 % below the stated 3.0 × 10¹¹** (mean 3.8 %), consistently for all fractions (the range, ±1.8 % about its middle, is of the order of the plateau widths and the ±0.04 T digitisation error). At the positions
predicted from n = 3.0 × 10¹¹, ρ_xy is off its plateau by +2.0 … +4.5 % for ν = 4/5, 5/3, 4/3, 3/5, 4/7, 3/7 (the predicted B lies at the high-field edge of the plateau; 2/5 falls beyond the end of the trace at 31.0 T) and within 0.5 % at ν = 2, 1, 2/3.
The paper itself says the stated n and μ "depend slightly on the precise illumination conditions", and the figure is a composite from two magnets; I cannot tell which of these (or a field calibration of the
printed axis) explains the ~3.8 %. It is therefore **not established** that n = 3.0 × 10¹¹ cm⁻² is the density of the trace in Fig. 1; the sheet keeps the stated value as the stated input, and the density implied by the figure's own plateaus (2.9 × 10¹¹) is a
trace-derived check value.

**ρ_xx minima** (plotted units) at the predicted positions are at the baseline within the digitisation for ν = 2 and ν = 1 (0.0 at 5.95 T and 12.16 T) and have small values 0.04 (5/3), 0.08 (3/5), 0.26–0.33 (4/7, 2/3), 0.54 (4/5), 0.41 (4/3) elsewhere: consistent with the labelled minima of the figure; no quantitative claim is made.

**ρ_xx scale estimate** (`rxx_scale.json`): the 100 mK curve of Fig. 2 has peaks of 403 Ω (4.33 T) and 751 Ω (5.60 T) against the 100 Ω bar (167 px); the same peaks in the digitised Fig. 1 read 0.394 and 0.509 plotted units
(150 mK): 1022 and 1474 Ω per unit; mean 1248 Ω/unit, quoted range 920–1622 (min/max widened by 10 % for the temperature mismatch). The two ratios differ by 44 %, so the **amplitude of rxx.csv is uncertain by tens of percent**;
that Fig. 1's ρ_xx amplitude at 150 mK is the same quantity as the Fig. 2 100 mK amplitude is itself an assumption.

## Results

| item | value |
|---|---|
| source figure | Willett et al., PRL 59, 1776 (1987), Fig. 1 (journal p. 1777); 1-bit raster, no vector paths |
| field range | rxy.csv 0.04–30.21 T; rxx.csv 0.05–30.29 T |
| temperature | ~150 mK; the high-field Hall trace at 85 mK (caption; the start field of that trace is not stated) |
| stated sample | MBE single-interface GaAs/AlGaAs; n = 3.0 × 10¹¹ cm⁻², μ = 1.3 × 10⁶ cm²/Vs, after low-temperature LED illumination (p. 1776, last paragraph) |
| digitisation error | B ±0.040 T; R_xy ±126 Ω (0.0049 h/e²); ρ_xx ±0.015 plotted units (±0.03 at narrow tips, ±0.1 at the 6.9 T needle) |
| break of the composite | marks at x = 2497–2503 px = 13.1 T on the figure's ticks (caption: "≈12 T") |

## Unresolved / failed

* **Raster only.** The error estimate (±2–4 px) comes from the tick-fit residual and the line width; the scan and the printer's drawing add distortions that are not quantified. I did not digitise Fig. 1 twice independently
  (a second implementation, or a hand-read of a few points, would test the ±0.04 T / ±126 Ω claim); only the internal checks above exist.
* **The ρ_xx scale is not stated** in Fig. 1; the scale of rxx.csv is an estimate good to tens of percent, the factor 2.5 is applied to the whole trace above 13.1 T on the assumption that this is where the "high-field" trace begins
  (the caption says "breaks at ≈12 T" and the figure's marks are at 13.1 T on its axis; **unresolved** which field the "high-field" label refers to; the factor-2.5 step in rxx.csv is invisible only because ρ_xx ≈ 0 at the break).
* **The implied density differs from the stated density by ~3.8 %** (see above), cause unknown.
* **Sheet is nearly empty by the paper's own sparsity:** no layer stack, spacer, donor density, well, geometry, contacts, wiring or excitation is stated. Hence **no `[modelled.*]` hypotheses were written here** (that belongs to
  gt-sheets / the pipeline); a Hall bar vs van der Pauw geometry is open.
* **Single-interface, not a quantum well:** `structure.well_width_nm` is "not stated" because there is none; a model of this sample needs a triangular-well (self-consistent) envelope, which is an assumption of the model, not of the sheet.
* **Near the break marks** (13.1 T) the ρ_xy columns are omitted and the ρ_xx path may be perturbed by up to ~0.1 plotted units within ±0.15 T (the squiggle of the marks lies on the baseline).
* Low-field ρ_xx (B < 3 T): several Shubnikov–de Haas peaks overlap and the line is thick; the minimum-cost path cuts peak tips (partly recovered); amplitudes there are lower bounds within ±0.03 units.
* The Störmer/Tsui trace was not examined here (not retrieved lawfully; see above).
* The index `refs/README.md` does not list the new folder (not my file): please add a line (below).

## Proposed dictionary entries

None. "Digitised" is a provenance label, not a symbol. (Possibly an entry for the figure unit "plotted unit" if a later node uses `rxx_plotted_units.csv`; this node does not need it.)

## References fetched

* `refs/willett-1987-even-denominator/` — R. Willett, J.P. Eisenstein, H.L. Störmer, D.C. Tsui, A.C. Gossard, J.H. English, "Observation of an Even-Denominator Quantum Number in the Fractional Quantum Hall Effect", Phys. Rev. Lett. 59, 1776 (1987), DOI 10.1103/PhysRevLett.59.1776, arXiv: none. `paper.pdf` (4-page raster scan, sha256 338a7da0…0cb652da0c), `SOURCE.txt` (URL, licence status). Retrieved 2026-12-07 from CaltechAUTHORS (`https://resolver.caltech.edu/CaltechAUTHORS:20120626-114637114`), where the record is publicly accessible and states "© 1987 American Physical Society; no commercial reproduction, distribution, display or performance rights"; kept for research reading only in untracked `refs/`, not copied into the tracked tree.
