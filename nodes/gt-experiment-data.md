# gt-experiment-data — measured R_xx, R_xy traces of GaAs electron gases and their raw provenance

Status: **accepted (advisor split after round 2)**. Worker: Sonnet 5.5; reviewer GPT-6.2 Sol (round 1 FIX NEEDED, round 2 REJECT). By advisor ruling the node `gt-experiment` was split:
this node keeps the converted traces and raw provenance (the reviewer reproduced all 11 CSVs byte for byte and all 21 raw digests), with the round-2 labelling fixes applied by the orchestrator
(see "Advisor split and round-2 labelling fixes" at the end). The four `sheet.toml` files and the sheet schema are now the separate node **`gt-sheets`**; the sheet descriptions below are
historical context only and are not accepted. The target is an advisor decision, recorded under "Target (advisor decision)"; the original "Recommendation" section is superseded.
Dates: first search 2026-12-07; revision and re-search 2026-12-07.

## Statement

Find measured R_xx(B) and R_xy(B) traces for **GaAs electron** gases (not holes) together with each sample's growth sheet, and
recommend a target sample. Result, stated at its true strength:

* **Four electron-gas candidates are delivered** in `data/samples/`: `nakamura-2020` (open Source Data; **R_xx and R_xy of the same device through ν = 1/3**, 7.60–9.90 T),
  `csathy-711` (open data, R_xx and R_xy, 2–8 T, 7.6 mK), `chung-2021-n1.0` (open data, R_xx only, 0–12.6 T, ~30 mK), `pan-2003-n1.0` (R_xx only, 6.0–14.6 T, vector-path digitisation).
* **No single published sample has everything the project asked for.** None is shown to be a Hall bar with stated dimensions, and none states the donor sheet density.
  The geometry of the bulk R_xx / R_xy measurement is **not stated** for Nakamura. Van der Pauw wiring is documented for two samples: Csáthy (Huang et al. 2024, Methods; shape and size not stated) and Chung (Methods: van der Pauw, typical size 4 × 4 mm²
  for the paper's samples). Pan: an approximately 5 × 5 mm piece with indium contacts annealed along the edge; the wiring is **not documented**.
* **Open R_xy through ν = 1/3 does exist** (Nakamura et al. 2020: Fig. 3a gives bulk R_xx and R_xy of one device; Extended Data Fig. 8b gives R_xx and R_xy of device B, a second chip from the same wafer). The earlier statement "no open R_xy through 1/3" was wrong and is withdrawn.
  What I did **not** find (within a limited search, see "Re-search") is an open numerical sweep that covers **low field up to ν = 1/3 with both R_xx and R_xy on one device together with a usable same-device growth sheet**.
  The nearest is the Nakamura Fig. 3a device: R_xx and R_xy in 7.59899–9.90000 T (ν ≈ 0.39–0.30). A ν = 1 window (2.39–3.81 T, ED Fig. 6a) and an R_xx(T) series (ED Fig. 3) exist, but **the device of those traces is not identified** by the source (no chip ID in either caption).
* The Chung (R_xx) and Csáthy (R_xy + R_xx) data are **not** one target: they are same-growth-series samples of similar density (1.0 × 10¹¹ cm⁻²) and well width (49–50 nm), the wafer identity is not established,
  and they differ in cooldown (Csáthy dark, 7.6 mK; Chung illuminated, ~30 mK). Chung is delivered as a provisional same-sample R_xx comparison, Csáthy as a separate Hall benchmark.
* A first-attempt trap is avoided: the PNAS 2023 dataset that the archive overlaid is a **hole** system (Wang et al., PNAS 2023, "ultrahigh-quality GaAs 2D hole system"); it is not used, and I downloaded then deleted its data file.

## What was built

| Path | Content |
|---|---|
| `data/samples/nakamura-2020/` | `sheet.toml`; `rxx.csv`, `rxy.csv` (Fig. 3a, 4603 points, 7.59899–9.90000 T); `rxx_chipB.csv`, `rxy_chipB.csv` (ED Fig. 8b, other chip, same wafer, 4997 points each, separate field grids); `rxx_nu1.csv`, `rxy_nu1.csv` (ED Fig. 6a, ν = 1 window, **device not identified**); `rxx_T.csv` (ED Fig. 3, R_xx(B) at 334…757 mK, **device not identified**); `convert.py`; `raw/` (Springer Source Data CSVs MOESM2–11 + SI PDF, `PROVENANCE.md` with sha256) |
| `data/samples/csathy-711/` | `sheet.toml`, `rxx.csv`, `rxy.csv` (7.6 mK, 2–8 T, 6001 points), `convert.py`, `raw/` (Zenodo xlsx ×4 with `PROVENANCE.md`) |
| `data/samples/chung-2021-n1.0/` | `sheet.toml`, `rxx.csv` (~30 mK, 0–12.6 T, 41 875 points), `convert.py`, `raw/` (Nature Materials Source Data CSV ×4 + `PROVENANCE.md`) |
| `data/samples/pan-2003-n1.0/` | `sheet.toml`, `rxx.csv` (35 mK, 6.0–14.6 T, 897 vertices, vector-path digitisation), `digitise.py` (same as `scratch/gt-experiment/digitise_pan.py`), `raw/` |
| `refs/nakamura-2020-bulk-edge-natphys/` | `paper.pdf`/`paper.txt` (arXiv:2006.14115 v1 incl. SI), `nature_page.html`/`nature_fulltext.txt` (the open-access journal page: figure and Extended Data captions, Methods are in v1), `src.tar` (arXiv source) |
| `refs/chung-2021-ultrahq-2010.02283/`, `refs/hussain-2025-711-pnasnexus/`, `refs/huang-2024-sixflux-natcomm/` | source papers (see References fetched) |
| `scratch/gt-experiment/` | scratch: downloads in `dl/`, `dl2/` (Tsui–Störmer–Gossard check only), `check.png` |

CSV conventions (all): header lines start with `#` and give source, figure, temperature, method and errors; then a line `B_T,R_ohm[,…]`. B ascending, B > 0, resistances in Ω.
Csáthy `rxy.csv` additionally repeats the source value in units of h/e². Sign: the Csáthy and Nakamura R_xy are positive in the source files for B > 0, the sign of the dictionary convention (ρ_xy = +B/(ne));
the laboratory voltage-lead polarity is stated by none of the sources. No absolute-value plotting is involved. The Csáthy R_xy **increases overall** from 0.5 to 1.9 h/e² but is not monotonic
(1631 of 6000 consecutive steps are downward, i.e. noise and lock-in offset).

**Sheet rule (new).** In every `sheet.toml` the input sections (`[sample]`, `[electrons]`, `[structure]`, `[measurement]`) hold a number only if the sample's own source states it; otherwise the value is the string `"not stated"`.
Modelled estimates (background impurity, assumed donor densities), values from other samples of the same growth series, and published calculations (Pan's subband result) sit in `[source_notes]`;
numbers derived from the delivered trace sit in `[validation_references]`. Nothing in these two sections may be read as an input.

## How it was checked

No physics model was run; the checks are **consistency checks of the data against the stated sheet values** (never fed back). Scripts are re-runnable under `bin/light -- .venv/bin/python -I <script>`;
the Csáthy, Chung and Pan data lines are byte-identical to the first delivery (only headers changed, verified with `diff` on the non-comment lines).

1. **`csathy-711`** (Fig. 1 fields throughout, unscaled). n h/e = 4.177024 T for the stated n = 1.01 × 10¹¹ cm⁻² (ν = 1/3 would be at 12.531 T, outside the data). Reading Fig. 1 at the fields below
   (identical to the reviewer's independent read):

   | Feature | nominal B (T) | read at B (T) | nh/(eB) | R_xy/(h/e²) | 1/ν | R_xx (Ω) |
   |---|---:|---:|---:|---:|---:|---:|
   | 2 | 2.08851 | 2.089 | 1.99953 | 0.49904 | 0.50000 | −14.27 |
   | 1 | 4.17702 | 4.177 | 1.00001 | 1.00004 | 1.00000 | −0.35 |
   | 2/3 | 6.26554 | 6.259 | 0.66736 | 1.50038 | 1.50000 | 27.36 |
   | 7/11 (R_xx dip) | 6.56390 | 6.590 | 0.63384 | 1.56896 | 1.57143 | 113.88 |
   | 3/5 | 6.96171 | 6.981 | 0.59834 | 1.66710 | 1.66667 | 40.74 |

   The R_xx dip associated with 7/11 lies at 6.590 T, 0.40 % above the nominal field, and R_xy there is 0.16 % below 11/7 h/e²; the other rows agree to < 0.1 % in R_xy. The 0.2 % deviation of R_xy at ν = 2 (0.49904 vs 0.5) is
   **left unexplained**; a field-axis offset alone would not shift a plateau value.
   ν = 1 window: the contiguous stretch around n h/e with |R_xy − h/e²| < 2 × 10⁻⁴ is 4.128–4.187 T (midpoint 4.158 T ⇒ n = 1.005 × 10¹¹ cm⁻², a rough plateau-centre check, 0.5 % below the stated value);
   the full set of points satisfying the criterion is not contiguous (1340 points, R_xx up to 1665.7 Ω) and is **not** used (the first delivery's 1.016 × 10¹¹ used that set and is withdrawn).
   **R_xx noise window:** the central ν = 1 plateau **4.1–4.3 T**, where R_xx lies within −1.08 … +1.03 Ω and R_xy/(h/e²) within 0.99994 … 1.00027 (script output). At the 2 T edge R_xx = −15 Ω (offset), kept as published.
   *Fig. 2d versus Fig. 1.* Hussain et al. rescale only the 7.6 mK panel of Fig. 2 (Fig. 2d, `fig2.xlsx` column `T=7.6mK-d`) by 0.5 % in density to align two cooldowns. The same data point (R_xx = 113.88 Ω, R_xy = 1.56896 h/e²)
   is at 6.590 T in Fig. 1 and 6.555 T in Fig. 2d (ratio 1.0053). Whether Fig. 1 itself is rescaled is not stated; the delivered CSV preserves the Fig. 1 numbers unscaled. The Zenodo description says a small
   B-dependent offset was subtracted from R_xx in the analysis of Figs 3–4; whether Figs 1–2 carry an offset subtraction is not stated.
2. **`chung-2021-n1.0`**: the R_xx minimum nearest ν = 1/3 is at B = 12.378 T ⇒ n = 0.998 × 10¹¹ cm⁻² vs the stated "≃ 1.0 × 10¹¹" (one significant figure). Strong R_xx peaks at 3.45 T and 4.9 T
   coincide with the edges of the ν = 1 plateau seen in `csathy-711` (3.45 and 5.0 T): the two samples have the same density to a few percent (a statement about density only).
3. **`pan-2003-n1.0`**: axis calibration from the PDF's own tick marks; the fit residuals are 3.6 × 10⁻¹⁵ T in B and 1.7 × 10⁻⁴ kΩ in R. Because the vertex coordinates are read from the PDF, the R residual reflects
   the tick coordinates stored in the PDF (larger than numerical roundoff), not a pixel error. The ν = 2/5 minimum sits at B ≈ 10.35 T (n ≈ 1.0 × 10¹¹ cm⁻²); the R_xx peak maximum, 1562.9 Ω at 11.83 T, matches the printed figure (≈ 1.55 kΩ).
   Predicted positions (B = nh/(νe), n = 1.0 × 10¹¹) 6.2035, 10.3392, 11.3731, 14.4748 T for 2/3, 2/5, 4/11, 2/7 against the selected minima 6.2033, 10.3286, 11.3806, 14.4894 T (reviewer's independent check).
   The figure also contains short unlabelled dashed Hall segments near 2/3, 3/5, 7/11 and 4/11; their amplitudes are on an unlabelled axis and were not extracted. Unknown: the authors' own downsampling of the curve.
4. **`nakamura-2020`** (`convert.py` prints these; all from the delivered CSVs):
   * Fig. 3a (main device): 4603 points, 7.59899–9.90000 T, file order decreasing B. At B = 8.81999 T: R_xx = −7.50 Ω, R_xy = 78 934.2 Ω (= 1.0193 × 3h/e², 3h/e² = 77 438.4 Ω). The median R_xy over
     the stretch |R_xx| < 50 Ω (8.673–9.152 T, not contiguous) is 1.0195 × 3h/e²: **the Fig. 3a Hall plateau sits ≈ 1.9 % above 3h/e²**; the cause is not stated in the paper and is not diagnosed here.
     R_xx there is as low as −40.9 Ω (negative value kept; cause not stated by the source). R_xx at 7.60 T is 24.4 kΩ and R_xy/(3h/e²) = 0.841 at 7.60 T and 1.165 at 9.90 T.
   * ED Fig. 8b (device B, second chip of the same wafer): R_xy = 77 423.9 Ω at B = 8.8199 T (= 0.99981 × 3h/e²); R_xy is within 0.3 % of 3h/e² contiguously over 8.015–9.136 T; R_xx < 60 Ω over 8.315–9.071 T,
     minimum 18.5 Ω at 8.727 T. (The reviewer quotes 77.424 kΩ at 8.8199 T; reproduced.) Position of the smoothed R_xx minimum, 8.751 T, gives n ≈ 0.705 × 10¹¹ cm⁻² if ν = 1/3 there (check only).
   * The two chips differ: at 7.80 T device B has R_xx ≈ 3.0 kΩ, while in Fig. 3a R_xy has already crossed 3h/e² at ≈ 7.8 T with R_xx ≈ 14.8 kΩ. With one common cutoff |R_xx| < 50 Ω, the longest **contiguous** run is 8.69749–9.14700 T (0.44951 T) for Fig. 3a and 8.51549–8.96389 T (0.44840 T) for chip B (orchestrator recomputation, matching the round-2 review): the plateau widths at this cutoff are equal to within 0.3 %, and no width ordering is claimed. (The earlier 0.48 T / 0.76 T comparison used different cutoffs and a non-contiguous interval and is withdrawn.)
     Same wafer does not mean the same device (even the density is not stated for either).
   * ED Fig. 6a (ν = 1 window; **device not identified** by the source): over 2.7–3.5 T R_xx lies between −51.56 Ω (at 3.338 T) and +11.08 Ω (≈ 90 Ω at 2.6 and 3.6 T), and R_xy = 0.987 h/e² over 2.6–3.2 T (0.984–0.985 at 3.3–3.5 T), i.e. **≈ 1.3 % below h/e²** on the plateau.
   * Density check: the paper assumes n = 0.7 × 10¹¹ cm⁻² in its interferometer simulation (SI); no measured density or mobility is quoted. The paper's ℓ_B ≈ 9 nm at ν = 1/3 is consistent (ℓ_B = 25.66 nm/√(B/T) = 8.6 nm at 8.9 T).
   * ED Fig. 3 / `rxx_T.csv` (**device not identified**; its two full sweeps share all 4,997 field coordinates with the ED Fig. 8b Hall sweep, which does not identify the device either): six R_xx(B) sweeps at 334, 475, 543, 655, 705, 757 mK over ≈ 7.8–9.8 T; the Fig. 3a sweep temperature is not stated, so no temperature ordering relative to Fig. 3a is claimed (the paper fits R_xx = R₀ exp(−Δ/2kT) and quotes Δ = 5.5 K); the fit's Arrhenius points are not reproduced.
5. **Cross-sample.** Chung (~30 mK), Pan (35 mK), Csáthy (7.6 mK) are all at n ≈ 1.0 × 10¹¹ cm⁻². Pan's mobility (~10 × 10⁶) is 3.5× below Csáthy/Chung (35–36 × 10⁶ cm²/Vs); the R_xx peaks in the same ν range
   are larger in Pan's trace (≈ 0.5–1.5 kΩ vs ≈ 0.1–0.3 kΩ in Chung), qualitatively as expected for a more disordered sample. The contact configurations are unknown for all of them and the Chung zero-field
   conversion ρ = πR_ave/ln 2 gives **no** finite-field conversion, so this is **not** a quantitative check; any comparison of absolute R_xx amplitudes needs a justified measurement model first.

No error bars on the **measured** values are given by any source; negative R_xx values occur (down to −3.7 Ω in Chung's data, −6.8 Ω in Pan's extraction near the zero baseline, −15 Ω at 2 T in Csáthy, −41 Ω in Nakamura Fig. 3a) and are kept as published; their cause is not stated by the sources and is left open.

## Results — candidates

| | **nakamura-2020** | **csathy-711** | **chung-2021-n1.0** | **pan-2003-n1.0** |
|---|---|---|---|---|
| Source | Nakamura et al., Nat. Phys. 16, 931 (2020), Fig. 3a (+ ED Figs 1, 3, 6a, 8b) | Hussain et al., PNAS Nexus 4 pgaf254 (2025) Fig. 1; same sample as Huang et al., Nat. Commun. 15, 1461 (2024) | Chung et al., Nat. Mater. 20, 632 (2021), Fig. 3(a) | Pan et al., PRL 90, 016801 (2003), Fig. 1 |
| Open data / digitised | **open** (Springer Source Data CSV) | **open** (Zenodo 10.5281/zenodo.16236508, CC-BY-4.0) | **open** (journal Source Data CSV) | vector-path digitisation |
| Traces | R_xx **and** R_xy (same device); ED 8b second chip; ν = 1 window; R_xx(T) | R_xx **and** R_xy | R_xx only | R_xx only (unlabelled dashed Hall segments, not usable) |
| B range / ν coverage | 7.60–9.90 T (ν ≈ 0.39–0.30, **includes 1/3**); ν = 1 window 2.39–3.81 T (ED 6a, device not identified); **nothing at 3.81–7.60 T, nothing < 2.39 T; no 2/5, 2/3, 3/5** | 2–8 T (ν = 2 … 0.52: 2, 1, 2/3, 3/5, 7/11, 8/13, 11/17, 5/8 features); **no ν = 1/3 (12.5 T), no B < 2 T** | 0–12.6 T: SdH to ν = 106, IQH, 1, 2/3, 3/5 … 2/5, ν = 1/3 (12.38 T) at the edge | 6.0–14.6 T: 2/3 … 2/7 incl. 1/3; no low field |
| Temperature | **not stated** for bulk sweeps (interferometer: mixing chamber ~ 10 mK, electron T ~ 22 mK from other devices); ED 3: 334–757 mK | 7.6 mK (He-3 immersion cell) | ~30 mK | ~35 mK |
| n (cm⁻²) | **not stated**; data give ~0.70–0.72 × 10¹¹ (check); simulation assumes 0.7 × 10¹¹ | 1.01 × 10¹¹ | ≃ 1.0 × 10¹¹ (Table S1 row 1.00) | ~1.0 × 10¹¹ |
| μ (10⁶ cm²/Vs) | not stated | 35 (T not stated) | 36.0 (0.3 K, Table S1, density-matched row) | ~10 (after illumination) |
| Structure | **three wells**: 30 nm GaAs primary + two 13 nm screening wells; Al₀.₃₆Ga₀.₆₄As barriers (25 nm primary↔screening, 2 nm AlAs at the screening wells); Si δ-planes 45 nm outside each screening well; cap 10 nm + 65 nm (SI Fig. 1 = ED Fig. 1); δ-plane to primary-well edge nominally 87 nm | 49 nm QW; barrier, spacer, doping **not stated** | 50.0 nm QW; Al₀.₁₂ 120 nm / Al₀.₂₄ 136 nm stepped barrier; doping well AlAs 1.98 / Si:GaAs 2.83 / AlAs 1.98 nm both sides; cap, buffers (SI Fig. S3, Table S1) | 50 nm QW; Si δ both sides at "~2200 Å", reference plane unspecified; Al fraction not stated |
| Donor density | not stated | not stated | not stated | not stated |
| Background impurity | not stated | not stated | not stated (the ~10¹³ cm⁻³ of the paper is a mobility-based model estimate, in `[source_notes]`) | not stated |
| τ_q | not stated | not stated | not stated (SdH in the source could give it: needs analysis) | not stated |
| Geometry of the bulk measurement | **not stated** (Ni/Au/Ge Ohmic contacts on a mesa) | van der Pauw wiring (Huang Methods); shape, size, contacts not stated | van der Pauw, typical size 4 × 4 mm² (paper Methods); contacts and R_xx configuration of Fig. 3 not stated | ~5 × 5 mm piece, indium beads annealed along the edge; wiring not stated |
| Illumination | not stated | none (dark cooldown; Huang Methods) | red LED, 5 min at ~4 K (dilution refrigerator) | red LED at low T |
| Quantisation of the measured Hall plateau | Fig. 3a: 1.9 % above 3h/e²; ED 8b chip: −0.02 %; ED 6a ν = 1 (device not identified): −1.3 % | within 0.2 % at ν = 2, 1, 2/3, 3/5 (table above) | — | — |
| Sheet completeness (0–5) | 3 (stack complete; n, μ, T, geometry missing) | 1 | 4 (stack complete; donor density, contacts missing) | 2 |
| Trace quality | good; 4603–4997 points, ~0.3–0.6 mT step | excellent (6001 pts, 1 mT step) | excellent (41 875 pts, 0.3 mT step) | good (897 vertices; unknown downsampling) |

(The completeness score is a rough count of how much of the layer structure, density, mobility, donor data, temperature and geometry is stated; it is a judgement, not a result.)

### Re-search (2026-12-07; limited, not exhaustive)

* Nakamura 2020 was identified through the review and downloaded (Source Data MOESM2–11, SI PDF, arXiv:2006.14115 incl. source, journal page). The journal PDF itself was behind a paywall (the downloaded file is the open article page);
  the arXiv v1 text was used for the Methods and SI. The article carries a Matters Arising (doi:10.1038/s41567-023-02309-8, 27 Nov 2023) that I did **not** read; its content is unknown to me (it may bear on the interpretation of the data; I do not know whether it concerns the bulk transport).
* Other Manfra-group papers: Nakamura et al., Nat. Phys. 15, 563 (2019) (arXiv:1901.08452) and the 2/5 interferometer paper (PRX 13, 041012 (2023), arXiv:2304.12415): their data statements say "available on request" (2019 text; for 2023 no data-availability statement found in search results). Not downloaded.
  Kundu et al. (Weizmann, Nat. Phys. 19, 515 (2023)): Source Data availability not checked.
* Zenodo (API queries on GaAs/AlGaAs quantum Hall, Fabry–Pérot, Manfra, magnetotransport; one query returned a server error and was not repeated) returned two Fabry–Pérot interferometer record sets
  (10.5281/zenodo.18371748, 10.5281/zenodo.15627753) that are **graphene/hBN** (Young group, UCSB; excluded), the Csáthy record (used), and the Shayegan hole-system record (excluded).
* A public image reproduction of the Tsui–Störmer–Gossard 1982 paired figure exists in MIT lecture notes (6.732, Fig. 6.10; n = 1.23 × 10¹¹ cm⁻², μ = 9 × 10⁴ cm²/Vs, measured on "photolithographically defined Hall bridges");
  it is a 1-bit raster scan (CCITT) and was not digitised, and I could not obtain the 1982 paper (paywall; the reviewer's statements about its spacer and layer stack are unverified by me). Hall bridges are therefore not unknown in the literature; no open numerical file was found.

Other things I found and **rejected** (so nobody repeats the search):

* Wang et al., PNAS 2023, Zenodo 10.5281/zenodo.10279058 ("Next-generation even-denominator…", R_xx and R_xy to 25 T): **2D hole system**; excluded.
* Kronmüller et al. 1998 (cond-mat/9804283): 15 nm QW, spacer 120 nm, true Hall bars (80 and 800 µm), n = 1.3 × 10¹¹, μ = 1.8 × 10⁶ (complete geometry) but the sample shows a large, hysteretic, sweep-rate-dependent R_xx anomaly at ν = 2/3, 5/3 (domain/nuclear-spin effect): not a generic target; no usable R_xy.
* Manfra review (arXiv:1309.2717) Fig. 8/11: raster images, n = 3 × 10¹¹ (0.3 K, to 9 T), no ν = 1/3; Madathil et al. 2023 (2306.03704): R_xx/R_xy traces only 8–13 T, sheet partial.
* PTB (arXiv:1703.05213) Fig. 1(b): R_xx only, raster; sample sheet partial (75 nm spacer, δ-doped, 350 nm cap).
* Tsui and Störmer Nobel lectures: Fig. 18 in Störmer is an idealised schematic, the 1981 originals are scans of chart paper, and Tsui's Fig. 5 (n = 3.0 × 10¹¹, μ = 1.3 × 10⁶) stops at 30 T above ν = 1/3. Sheet of the discovery sample: n = 1.23 × 10¹¹, μ = 90 000 cm²/Vs (Störmer p. 306), 6 × 1.5 mm, nothing else.
* Graphene Fabry–Pérot Zenodo sets (see above): not GaAs.

## Recommendation (superseded — see "Target (advisor decision)")

**Target for the first end-to-end overlay: the device of Nakamura et al. 2020 (`nakamura-2020`, Fig. 3a, with ED Fig. 8b as a same-wafer cross-check)**, because it is the only candidate for which
(i) R_xx **and** R_xy are published numerically on the **same device** through ν = 1/3, and (ii) the layer stack of **that device** is stated (SI Fig. 1), i.e. trace and sheet belong together.
This is a recommendation about data pairing, not about how easy the model is. What is missing, plainly:

* **The sheet is incomplete in exactly the disorder inputs.** Density, mobility, quantum lifetime, donor sheet density, background impurities, growth temperature, bulk-sweep temperature, illumination and the geometry
  (W, L, probe spacing, contacts) are **not stated**; the density can only be inferred from the data (~0.70–0.72 × 10¹¹ cm⁻² if ν = 1/3 sits at the R_xx-window centre; the paper's simulation assumes 0.7 × 10¹¹), which makes it a check, not an input.
* **The structure is not the single-well, single-donor-plane problem of the other candidates.** Three wells, two δ-planes behind two screening wells (δ-plane to primary-well edge nominally 87 nm). Whether the screening wells hold carriers in the bulk region
  is not stated (the Methods deplete the bottom screening well only around the Ohmic contacts). The model would need a multi-well stage-1 or a demonstrated reduction to the primary well; the Hall quantisation of ED Fig. 8b (−0.02 % at ν = 1/3)
  suggests that, at least on that chip, the primary well dominates the Hall response, but that is an observation, not a proof.
* **The field window is 7.60–9.90 T for both channels.** ν = 2/5, 2/3, 3/5 and the low-field regime are absent for R_xy; only a ν = 1 window (2.39–3.81 T) exists. A full-field two-channel plot, as in the NORTHSTAR's figure,
  cannot be assembled from this data alone.
* **The Hall plateau is not quantised to better than 1.9 % in Fig. 3a** (cause unstated); the second chip (ED 8b, 0.02 %) is a different device and its stack is not shown separately.
* Absolute R_xx amplitudes require a justified measurement model: the geometry is unstated, and no zero-field-to-finite-field conversion exists in the sources.

**Parallel tracks (not one target; never overlaid as one sample):**

* `chung-2021-n1.0` — provisional **same-sample R_xx comparison**: the complete single-well sheet (stepped barrier, doping well, cap, buffers) and the full-field R_xx (SdH to ν = 106, IQH, FQH to 1/3 and the 1/2 region). The structure row is matched by density only.
  Donor density, background impurity and contacts are not stated. No R_xy.
* `csathy-711` — **separate Hall benchmark** at 7.6 mK for 2–8 T (ν = 2 … 0.52), with essentially no sheet beyond n, μ and the well width. Not a pair with Chung (see Statement).
* `pan-2003-n1.0` — fallback for a lower-mobility, more disordered sample (μ ≈ 10 × 10⁶; R_xx through ν = 1/3 including 4/11, 5/13, 3/8, 3/10), weakest sheet; R_xy not available.

**Pending (nothing here is done):** the same-sample two-channel overlay over the full field range. It would need either a data request (the authors of Chung et al. and of Huang et al. state data on request; I contacted no one),
an open R_xy sweep through 1/3 from the Chung/Csáthy family, or a decision to accept the Nakamura window of 7.6–9.9 T and its triple-well stack.

## Unresolved / failed

* No open numerical R_xx + R_xy sweep from low B through ν = 1/3 on one GaAs electron device with a usable same-device growth sheet was found (search limited as described above). Not covered: older single-heterojunction
  papers in print only (Willett 1987, Du 1993, Boebinger 1985: not checked for vector figures); data-on-request datasets; the Nakamura 2019/2023 and Kundu 2023 source data.
* Hall-bar geometry (W, L, probe spacing): not available for any of the four samples. For Csáthy, Chung and Pan the R_xx is a four-terminal configuration of a contact set that is not specified;
  for Nakamura the bulk geometry is not stated at all. Hall bridges/bars exist in the wider literature (e.g. Kronmüller; Tsui et al. 1982 per the MIT reproduction) but without open numerical data and complete sheet.
* Donor sheet density, background impurity density, quantum lifetime: not stated for any sample. Consequently the mobility/τ_q validation of `dis-donors` is **not** independent unless the donor and background inputs are fixed without using the mobility.
* Whether `csathy-711` is the n = 1.00 row of Chung's Table S1 or from the same wafer: unknown. The structure of `csathy-711` is therefore **not stated**; only the growth series is shared.
* Whether the delivered Csáthy Fig. 1 B axis is rescaled by the 0.5 % density alignment: not stated (the rescaling is explicit only for the Fig. 2d panel).
* The cause of the 1.9 % (Fig. 3a), −1.3 % (ED 6a) and 0.2 % (Csáthy ν = 2) departures of R_xy from the quantised values: not stated by the sources, not diagnosed.
* Pan: the unlabelled dashed R_xy segments (2/3, 3/5, 7/11, 4/11) were not extracted. The curve is only as good as the authors' plotting (downsampling unknown).
* **Integration with `dis-donors` is pending.** The draft `dis_donors.load_sheet` raises `KeyError: 'n_m2'` on all four sheets because it expects top-level numeric fields (`n_cm2`, `spacer_nm`, `donor_sheet_cm2`, `n_bg_cm3`, `temperature_K`, …).
  Proposed mapping, to be agreed with the owner of that node and **not** filled with fitted values: `[electrons].n_cm2` → `n_cm2` where stated (Csáthy, Chung, Pan; Nakamura: not stated); `spacer_nm` → from the sheet's
  `doping_layer_centre_from_well_edge_nm` (Chung only; Pan's reference plane unspecified); `donor_sheet_cm2`, `n_bg_cm3`: **unknown for every sample** — a run must name its assumption explicitly (e.g. as a scan), recorded as a model assumption in the run header.
  Chung's reference plane: the barrier sum s₁ + s₂ = 256 nm is the well edge to the **edge** of the AlAs/Si:GaAs/AlAs stack; the nominal centre of the Si:GaAs layer is 3.395 nm further (1.98 + 2.83/2), i.e. 259.395 nm from the well edge and 284.395 nm from the well centre.
* Licence of the Nature Materials and Springer Nature Source Data: not checked beyond "provided with the paper"; the data are in the repo for internal use, redistribution should be reviewed.
* The Nature Communications supplementary information of Huang 2024 was not read for the sample (only the main text; the only Huang supplement listed in the local record is the peer-review file).

## Changes after round-1 review

1. **Nakamura 2020 added** (`data/samples/nakamura-2020/`): Source Data and paper downloaded, traces and sheet built, field windows and growth-sheet gaps reported; brief re-search; "no open R_xy through 1/3" withdrawn and restated.
   The "ν ≥ 1/3" wording that included the Csáthy field range is removed (the Csáthy range ends at ν = 0.52).
2. **Target recommendation reassessed**: Chung and Csáthy are no longer presented as one target; Chung is a provisional R_xx comparison, Csáthy a separate Hall benchmark, and the primary recommendation is
   the Nakamura device (the only same-device paired data with a same-device stack), with what is missing stated; the same-sample full-field two-channel overlay is stated as pending.
3. **Geometry and contacts corrected**: "all van der Pauw squares" removed. Established: Chung Methods (van der Pauw, typical 4 × 4 mm²); Huang Methods (van der Pauw wiring, shape and size not stated); Pan p. 1 (≈ 5 × 5 mm piece,
   indium beads annealed along the edge, wiring not stated); Nakamura (Ni/Au/Ge Ohmic contacts on a mesa; geometry not stated). The corner/midpoint In/Sn contacts and 425 °C anneal are attributed to the Chung 2022 mobility study
   and marked as not established for the 2021 Fig. 3 device; the zero-field ρ = πR_ave/ln 2 is recorded as not a finite-field conversion; a justified measurement model is required before comparing absolute R_xx.
4. **Sheets**: modelled and fitted numbers removed from input fields. `background_impurity` (all), `donor_density_cm2` (hypothetical n_RI), and Pan's `subbands` moved to `[source_notes]`; unknowns are `"not stated"`.
   For Csáthy, barrier / spacer / doping scheme / cap-and-buffers / growth temperature are all now `"not stated"` in the inputs with the Chung-series values in `[source_notes]` (consistent provenance for all five), and `symmetric` is dropped as unverified.
   Chung: the 256 nm is described as the barrier sum and the nominal doping-layer centre (+3.395 nm) and reference planes are specified; `grown_by` now credits Y.J. Chung. Integration with `dis-donors` recorded as pending (KeyError confirmed on all four sheets).
5. **Csáthy B rescaling** fixed: the 0.5 % rescaling belongs to the 7.6 mK panel of Fig. 2 (Fig. 2d), not Fig. 1; headers, script and sheet corrected; the filling-factor check redone with Fig. 1 fields (table above); Fig. 2d shift reported separately (6.590 T vs 6.555 T, ratio 1.0053);
   the R_xx noise window is defined (central ν = 1 plateau, 4.1–4.3 T: −1.08 … +1.03 Ω); the density-from-plateau estimate now uses the contiguous 4.128–4.187 T window (1.005 × 10¹¹ cm⁻²), the earlier 1.016 × 10¹¹ is withdrawn.
6. **Minor issues**: "monotonically" → "increases overall" (1631 downward steps); ν = 1/3 stated as ≈ 12.5 T (12.531 T) in the sheet and headers; the cause of the 0.2 % deviation at ν = 2 left unspecified; Pan described as vector-path digitisation with the residual explained as tick coordinates in the PDF and the short unlabelled dashed Hall segments at 2/3 and 3/5 mentioned; Chung `grown_by` credits Y.J. Chung.

## Proposed dictionary entries

* **Bulk-transport resistance of a non-Hall-bar sample.** A quoted R_xx or R_xy from a sample whose geometry is not a Hall bar of known W, L is a four-terminal resistance of a specific contact configuration. For the datasets delivered here, the sources give no justified
  finite-field conversion to resistivity (Chung's Methods give only the zero-field calibration ρ = πR_ave/ln 2 for an isotropic sample); a comparison must therefore model the measured contact configuration. Sheet fields: `geometry`, `contact_configuration_of_Rxx…`, `Hall_bar_W_L`.
* **n_RI, n_BI (model symbols).** Remote-ionised-impurity sheet density and background impurity volume density *as used in a mobility model*, always labelled modelled; never a sheet input.
* **Spacer.** Distance from the well edge (nearest interface of the quantum well) to a stated reference plane of the donor layer; for the stepped-barrier doping-well samples the sum s = s₁ + s₂ reaches the **edge** of the AlAs/Si:GaAs/AlAs stack, and the distance to the nominal centre of the Si:GaAs layer is listed separately. For a multi-well structure (Nakamura) a single spacer is not defined; the layer stack is given instead.

## References fetched

* J. Nakamura, S. Liang, G.C. Gardner, M.J. Manfra, *Direct observation of anyonic braiding statistics*, Nat. Phys. 16, 931–936 (2020), doi:10.1038/s41567-020-1019-1 (arXiv:2006.14115) → `refs/nakamura-2020-bulk-edge-natphys/`
  (`paper.pdf`, `paper.txt` arXiv v1 incl. SI; `nature_page.html`, `nature_fulltext.txt` journal page text; `src.tar` arXiv source); Source Data (MOESM2–11) and SI PDF in `data/samples/nakamura-2020/raw/`.
* Y.J. Chung et al., *Ultra-high-quality two-dimensional electron systems*, Nat. Mater. 20, 632 (2021), arXiv:2010.02283 + SI + source data → `refs/chung-2021-ultrahq-2010.02283/` (`paper.pdf`, `paper.txt`, `supplement_nmat_MOESM1.pdf`, `supplement.txt`; the source data CSV are in `data/samples/chung-2021-n1.0/raw/`).
* W. Hussain et al., PNAS Nexus 4, pgaf254 (2025) → `refs/hussain-2025-711-pnasnexus/` (Europe PMC full-text XML `PMC12366788` and `paper.txt`; data in `data/samples/csathy-711/raw/`).
* H. Huang et al., Nat. Commun. 15, 1461 (2024) → `refs/huang-2024-sixflux-natcomm/` (Europe PMC XML `PMC10874392`, `paper.txt`). Main text only.
* Already present in `refs/` (put there by gt-library) and used here: `pan-2003-cf-fqhe-cond-mat-0303429`, `chung-2022-understanding-limits-2206.13902`, `villegas-rosales-2021-fqhe-gap-thickness-2104.02590` (not used for numbers).
* Read in `scratch/gt-experiment/dl/` and `dl2/` and **not** added to `refs/` (rejected or used only to exclude/check): Kronmüller 1998 (cond-mat/9804283), Madathil 2023 (2306.03704), Manfra review (1309.2717), Gardner 2016 (1601.05401), PTB 2017 (1703.05213),
  Murzin et al. (cond-mat/0603835, cond-mat/0504235; gate sweeps, not B sweeps), Tsui and Störmer Nobel lectures (scans), Chung 2022 1/7 (2203.10715), Singh 2023 (2309.00111), MIT 6.732 lecture notes (raster reproduction of Tsui et al. 1982 Fig. 1, `dl2/mit.pdf`).
  The 1982 Tsui–Störmer–Gossard paper itself was not obtained (paywall; the download was an HTML page).

## Advisor split and round-2 labelling fixes (orchestrator, 2026-12-07)

Round 2 (GPT-6.2 Sol, `reviews/gt-experiment-data.md`, formerly `reviews/gt-experiment.md`) rejected `gt-experiment` for four issues while reproducing all 11 CSVs byte for byte and all 21 raw
SHA-256 digests. By advisor ruling the node was split. Applied here mechanically, without further review:

1. ED Fig. 3 and ED Fig. 6a traces are labelled **device not identified** in the Statement, the file table, the checks and the CSV headers (`convert.py` changed only in header text; re-run under
   `bin/light`; every non-comment line of all nine Nakamura and Csáthy CSVs is unchanged). The confirmed pairing is Fig. 3a, 7.59899–9.90000 T, with ED Fig. 8b as a same-wafer second chip.
2. Plateau widths restated with one common cutoff (|R_xx| < 50 Ω) and explicit contiguity: 0.44951 T (Fig. 3a) and 0.44840 T (chip B). The ED Fig. 6a ±40 Ω bound was false and is replaced by
   the measured range −51.56 … +11.08 Ω over 2.7–3.5 T.
3. Pan's wiring stated as not documented; the umbrella van der Pauw statement now lists only Csáthy and Chung.
4. Proposed dictionary entry narrowed to these datasets' lack of a justified finite-field conversion.
5. Nits: the Csáthy converter names `fig2.xlsx`; the ν = 1 Hall selection is written |R_xy/R_K − 1| < 2 × 10⁻⁴; negative resistance values are reported with cause open; the ED Fig. 3
   header gives its temperature series and no longer claims it is hotter than Fig. 3a. Nakamura's main text uses an approximate 85 nm donor-to-2DES distance in a disorder estimate,
   with the reference plane unspecified; it is an estimate, distinct from the 87 nm well-edge figure computed from ED Fig. 1 (that calculation belongs to `gt-sheets`).

Moved to `gt-sheets` (round-2 issue 3): input sections holding calculated values (Nakamura 87 nm setback, Chung 256 nm / 259.395 nm), trace metadata in input sections, the Nakamura `type`
field's barrier description (ED Fig. 1: 45 nm AlGaAs on both sides between Si plane and adjacent 2 nm AlAs; 65 nm cap-side AlGaAs beyond the upper Si plane), the Methods statement that gates
deplete the screening layers near the contacts, and the `dis_donors.load_sheet` schema mismatch.

## Target (advisor decision, 2026-12-07)

No open dataset has a full trace in both channels with a complete growth sheet. The target is a small set; each sample is compared only with a trace computed from its own sheet, and samples are never spliced:

* **T-A, primary: `csathy-711`** — R_xx and R_xy on one sample, 2–8 T, 7.6 mK, n = 1.01 × 10¹¹ cm⁻²; the first overlay for both channels (ν = 2 down to ≈ 0.52).
* **T-B: `chung-2021-n1.0`** — R_xx only, 0–12.6 T, ≈ 30 mK; extends R_xx to low field and through ν = 1/2 towards 1/3. A different sample from T-A, computed separately.
* **T-C, secondary: `nakamura-2020` Fig. 3a** (7.60–9.90 T) — the only open same-device R_xx and R_xy through ν = 1/3; screening wells and an incomplete sheet, so it comes after T-A and T-B.
* These samples are measured in van der Pauw wiring (documented for T-A and T-B), not on a Hall bar: stage 4 computes the configuration of the sample it is compared with.
* `pan-2003-n1.0` remains a delivered dataset without a target role.
