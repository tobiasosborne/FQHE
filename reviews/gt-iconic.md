# Review of gt-iconic — round 1

Reviewer: GPT-6.2 Sol

Verdict: FIX NEEDED

## Major issues

1. **The main longitudinal CSV assigns unsupported absolute amplitudes.** `digitise.py` and `sheet.toml` publish `rxx.csv` as `R_xx` in Ω through a standard trace entry and a `B_T,R_ohm` header. The comments warn that the scale is estimated, but also say amplitudes can be used within 920–1622 Ω per unit. Fig. 1 labels only the longitudinal zero. In Fig. 2 I verified the 100 Ω bar and the dash-dot 100 mK curve used by the script. Its two peak heights are about 403 and 751 Ω, yielding 1022 and 1474 Ω per plotted unit against the ~150 mK Fig. 1 peaks. The ratios differ by 44%, and the matched peaks shift by 0.077 and 0.123 T between figures. The paper describes temperature-dependent peak and minimum shapes on pp. 1777–1778 and supplies no basis for the extra 10% or for extending this low-field estimate to the high-field trace. It also supplies no geometry to convert diagonal resistivity to four-terminal longitudinal resistance under the dictionary convention. Make the as-plotted CSV the longitudinal trace of record and omit the Ω CSV from the delivered traces. Keep the two ratios as an exploratory estimate without a bounded amplitude claim. The caption supports a relative factor of 2.5 on the high-field piece, and the visible join near 13.1 T is a reasonable place for an explicitly labelled display correction. Keep the as-plotted values and identify the composite join in the metadata. The published figure supports a shape and position comparison for this channel.
2. **The Hall calibration omits the labelled 2.5 tick and understates the scope of its error estimate.** Fig. 1 has six labelled Hall ticks from 0 to 2.5 \(h/e^2\), with the top tick visible at raster row 830. `digitise.py` excludes it through the row search and subsequently hard-codes five ticks. The node's description of the 2/5 plateau as an extrapolation outside the labelled axis is therefore wrong. The reported five-tick residual and ±126 Ω are reproducible for the chosen rows. Adding the missing tick to those rows gives a max residual of 0.00394 \(h/e^2\) and about ±134 Ω with the same one-pixel allowance. My separately sampled tick centres give 0.00459 and ±151 Ω, so the exact allowance depends on where the slightly irregular printed ticks are read. Fit all six marks, regenerate the affected outputs and state the error as an estimate that includes the sensitivity to reading the ticks. The original 2/5 discrepancy is already about −158 Ω, despite being only −0.25% of its plateau value. Report the measured discrepancies and qualify the claim of agreement within the quoted reading precision.

## Minor issues and nits

- The sheet records the source's approximate 150 mK and mentions the 85 mK high-field Hall segment. Add `temperatures_mK` to the trace metadata so a reader can identify both temperatures directly. Leave the transition field uncertain because the caption gives an approximate 12 T and the scanned break marks lie near 13.1 T.
- The authors describe the quantized 4/5 and 5/7 plateaus as absent from Fig. 1 on p. 1778. Describe the 4/5 check here as the value at a local flattening in the overview, with the filling label on the longitudinal minimum. The reported density span is descriptive. The 2/5 window is right-censored and the ν = 1 window is broad and asymmetric. The longitudinal minima in `checks.py` are minima within ±0.25 T of the stated-density predictions, which should be stated in the node's summary of that check.
- Call the longitudinal plotting unit a raster normalization throughout. The parenthetical `units h/e^2` in the plotted-unit CSV header and the corresponding wording in the script docstring can be read as a unit assignment to the longitudinal channel.
- The existing `test/gt-sheets` suite enumerates the original four samples, so its pass with the new sheet present does not cover Willett. Report the separate schema and file-metadata checks explicitly.

## Checked

- Read the local scan and verified the source statements against journal pp. 1776–1778. Fig. 1 is composed of four traces, at approximately 150 mK except the high-field Hall trace at 85 mK. The high-field longitudinal reduction is 2.5. The stated illuminated density and mobility are \(3.0\times10^{11}\,\mathrm{cm^{-2}}\) and \(1.3\times10^6\,\mathrm{cm^2/(V\,s)}\). The paper says both depend on illumination. The sheet loaded with exactly five stated inputs and empty calculated and modelled tables. I checked the row count and field limits for each of the three CSVs against the sheet.
- Extracted the page rasters with `pdfimages` and measured tick positions directly from the scan. Separate 29-tick fits to the lower and upper field marks give 91.769 and 91.940 px/T and maximum residuals of 0.033 and 0.023 T. The shipped lower-tick fit gives 91.791 px/T, 0.02877 T max and 0.01252 T RMS. Adding one pixel gives 0.03966 T for that fit. The field scale agrees with the printed ticks and is far too close to the shipped scale to account for the density discrepancy.
- Re-digitised 13 Hall points by locating the midpoint of the visible ink at selected raster columns and converting with my bottom-axis and six-tick Hall fits. Table entries compare the same raster columns. The largest differences over all 13 points were 0.0048 T and 21.6 Ω. At ten of those columns I also sampled the longitudinal ink, including the 28.77 T and 29.11 T flanks. The plotted-unit CSV agrees within 0.002 plotted units using the nearest path sample within about one horizontal pixel. The scratch script and overlays are under `scratch/review-gt-iconic/`.

| Raster x (px) | Scan B (T) | CSV B (T) | Scan Hall (Ω) | CSV Hall (Ω) |
|---:|---:|---:|---:|---:|
| 1424 | 1.3634 | 1.3681 | 3095.4 | 3087.5 |
| 1848 | 5.9837 | 5.9873 | 12947.2 | 12944.0 |
| 2370 | 11.6719 | 11.6742 | 25741.5 | 25744.5 |
| 2680 | 15.0499 | 15.0514 | 32195.6 | 32201.7 |
| 3475 | 23.7129 | 23.7124 | 50891.2 | 50906.3 |
| 3939 | 28.7691 | 28.7673 | 61816.0 | 61836.3 |
| 4040 | 29.8697 | 29.8676 | 64352.1 | 64373.7 |

- Reproduced the reported Hall deviations of −0.614% to +0.417% and midpoint densities of \((2.820–2.924)\times10^{11}\,\mathrm{cm^{-2}}\). The stated density gives 12.407 T at ν = 1. The calibration and curve routing use image coordinates and printed ticks. `checks.py` uses \(1/\nu\) to select plateau windows after extraction and reads the stated density for comparison. The value implied by those windows remains a trace check.
- Confirmed `raw/paper.pdf` is a relative Git symlink (index mode `120000`), resolving into ignored `refs/`. The source PDF is absent from tracked `refs/` and its SHA-256 agrees with `SOURCE.txt` and `PROVENANCE.md`. The local MD5 also matches the repository record. This satisfies the requested handling of the paper. [CaltechAUTHORS record](https://authors.library.caltech.edu/records/kda9z-kpz92)
- `bin/light -- .venv/bin/python -m pytest test/gt-sheets -o cache_dir=scratch/review-gt-iconic/pytest-cache` passed all 16 tests. Ran `bin/light -- .venv/bin/python data/samples/willett-1987/checks.py` with equivalent paths in a scratch mirror because it writes `checks.json`. It reproduced the tracked JSON byte-for-byte. The scale estimator and digitiser in the same mirror reproduced the three CSVs and `rxx_scale.json` byte-for-byte.
