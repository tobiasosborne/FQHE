# gt-experiment — measured R_xx, R_xy of GaAs electron gases, with growth sheets

Status: **draft** (worker: Sonnet 5.5). Nothing here is `accepted`. Date of search: 2026-12-07.

## Statement

Find measured R_xx(B) and R_xy(B) traces for **GaAs electron** gases (not holes) together with each sample's
growth sheet, and recommend a target sample. Result in one paragraph, stated plainly:

* Three electron-gas candidates are delivered in `data/samples/` (two from open data files, one exactly extracted from a
  vector figure). **No single published sample has everything the project asked for.** None has a Hall-bar geometry
  (all are van der Pauw squares), none states the donor sheet density, and **no source has R_xy over a range that includes
  ν = 1/3** together with R_xx. The best R_xy + R_xx pair is `csathy-711` (open data, 7.6 mK) but only for 2–8 T
  (ν from 2 down to 0.52); the only open full-field trace through ν = 1/3 is `chung-2021-n1.0` and it is R_xx only.
* The two samples are *from the same sample family* (n ≈ 1.0·10¹¹ cm⁻², 49–50 nm well, doping-well structure, Pfeiffer–West
  growth) but **it is not shown that they are the same wafer**; the sheet of `csathy-711` is incomplete and the missing fields
  are only *inferred* from the family (marked as such in `sheet.toml`).
* A first-attempt trap is avoided: the PNAS 2023 dataset that the archive overlaid is a **hole** system (verified: Wang et al.,
  PNAS 2023, "ultrahigh-quality GaAs 2D hole system"); it is not used, and I downloaded then deleted its data file.

## What was built

| Path | Content |
|---|---|
| `data/samples/csathy-711/` | `sheet.toml`, `rxx.csv`, `rxy.csv` (7.6 mK, 2–8 T, 6001 points), `convert.py`, `raw/` (Zenodo xlsx ×4 with `PROVENANCE.md`) |
| `data/samples/chung-2021-n1.0/` | `sheet.toml`, `rxx.csv` (30 mK, 0–12.6 T, 41 875 points), `convert.py`, `raw/` (Nature Materials source-data CSV ×4 + `PROVENANCE.md`) |
| `data/samples/pan-2003-n1.0/` | `sheet.toml`, `rxx.csv` (35 mK, 6.0–14.6 T, 897 vertices, **exact vector extraction**), `digitise.py` (same as `scratch/gt-experiment/digitise_pan.py`), `raw/` |
| `scratch/gt-experiment/` | scratch: downloads in `dl/`, `check.png` (plot of all three traces, used as a sanity check) |
| `refs/chung-2021-ultrahq-2010.02283/`, `refs/hussain-2025-711-pnasnexus/`, `refs/huang-2024-sixflux-natcomm/` | source papers (see References fetched) |

CSV conventions (all three): header lines start with `#` and give source, figure, temperature, method and errors; then a line
`B_T,R_ohm[,…]`. B ascending, B > 0, resistances in Ω. `rxy.csv` additionally repeats the source value in units of h/e².
Sign: the csathy R_xy is positive in the source file for B > 0, which agrees with the dictionary sign (ρ_xy = +B/(ne)); whether the
lab flipped the lock-in sign is not stated. No absolute-value plotting is involved (checked: R_xy rises monotonically from 0.5 to 1.9 h/e²).

## How it was checked

No physics model was run; the checks are **consistency checks of the data against the stated sheet values** (never fed back):

1. `csathy-711`: centre of the ν = 1 plateau (|R_xy − h/e²| < 2·10⁻⁴: 3.45–5.01 T) gives n = 1.016·10¹¹ cm⁻² vs stated 1.01·10¹¹ (0.6 %);
   R_xx on the ν = 1 plateau is within [−1.1, +1.0] Ω; R_xy at the 2 T edge is 0.499 h/e² (ν = 2 plateau, 0.2 % off 0.5: lock-in offset
   and the stated ±0.5 % density rescaling are of that size).
2. `chung-2021-n1.0`: the R_xx minimum nearest ν = 1/3 is at B = 12.378 T → n = 0.998·10¹¹ cm⁻² vs stated "≃ 1.0·10¹¹" (note the source
   gives only one significant figure). Strong R_xx peaks at 3.45 T and 4.9 T coincide with the edges of the ν = 1 plateau seen in `csathy-711`
   (3.45 and 5.0 T): the two samples have the same density to a few percent.
3. `pan-2003-n1.0`: axis calibration is the PDF's own tick marks; residuals 3.6·10⁻¹⁵ T in B and 1.7·10⁻⁴ kΩ in R (floating point); the ν = 2/5
   minimum sits at B ≈ 10.35 T → n ≈ 1.0·10¹¹; R_xx peak max 1562.9 Ω at 11.8 T matches the printed figure (≈1.55 kΩ). The only
   uncertainty beyond that is how the authors drew the curve (possible downsampling, unknown).
4. Cross-sample: Chung (30 mK), Pan (35 mK), Csáthy (7.6 mK) all at n ≈ 1.0·10¹¹. Pan's mobility (~10·10⁶) is 3.5× below Csáthy/Chung (35–36·10⁶ cm²/Vs); the R_xx
   peaks in the same ν range are larger in Pan's trace (≈0.5–1.5 kΩ vs ≈0.1–0.3 kΩ in Chung), qualitatively as expected for a more disordered sample, but the three
   use different (unspecified) van der Pauw configurations, so this is not a quantitative check.

No error bars on the **measured** values are given by any source; instrument offsets are visible (R_xx down to −3.7 Ω in Chung's data, −6.8 Ω in
Pan's extraction near the zero baseline, −13.8 Ω at 2 T in csathy) and are kept as published.

## Results — candidates

| | **csathy-711** | **chung-2021-n1.0** | **pan-2003-n1.0** |
|---|---|---|---|
| Source | Hussain et al., PNAS Nexus 4 pgaf254 (2025); same sample as Huang et al., Nat. Commun. 15, 1461 (2024) | Chung et al., Nat. Mater. 20, 632 (2021), Fig. 3(a) | Pan et al., PRL 90, 016801 (2003), Fig. 1 |
| Open data / digitised | **open** (Zenodo 10.5281/zenodo.16236508, CC-BY-4.0) | **open** (journal Source Data CSV) | **digitised, exact** (vector paths) |
| Traces | R_xx **and** R_xy | R_xx only | R_xx only (R_xy dashed pieces on an unlabelled axis, not usable) |
| B range / ν coverage | 2–8 T; ν = 2 … 0.52 (integer plateaus ν = 2, 1; fractions incl. 2/3, 3/5, 7/11, 8/13, 11/17, 5/8 marked in the paper's Fig. 1/2); **no 1/3, no B < 2 T** | 0–12.6 T; low-field SdH to ν = 106, IQH, ν = 1, 2/3, 3/5 … 2/5, **ν = 1/3 (12.38 T) at the edge**, 1/2 fine structure | 6.0–14.6 T: 2/3 … 2/7 incl. **1/3**; no low field |
| Temperature | 7.6 mK (He-3 immersion cell) | ~30 mK | ~35 mK |
| n (cm⁻²) | 1.01·10¹¹ | ≃1.0·10¹¹ (Table S1 row 1.00) | ~1.0·10¹¹ |
| μ (10⁶ cm²/Vs) | 35 (T not stated) | 36.0 (0.3 K, vdP, Table S1) | ~10 (after illumination) |
| Structure | 49 nm QW; barrier, spacer, doping **not stated** | 50.0 nm QW; Al₀.₁₂ spacer 120 nm; Al₀.₂₄ spacer 136 nm; doping well both sides (AlAs 1.98 / Si:GaAs 2.83 / AlAs 1.98 nm); cap 10 nm, buffers (SI Fig. S3, Table S1) | 50 nm QW, Si δ both sides at ~220 nm; Al fraction not stated |
| Donor density | not stated | not stated | not stated |
| Background impurity | not stated | model estimate ~1·10¹³ cm⁻³ (GaAs) (modelled, not measured) | not stated |
| τ_q | not stated | not stated (SdH in the source data could give it: needs analysis) | not stated |
| Geometry | van der Pauw, size not stated | van der Pauw, ~4 × 4 mm² | square ~5 × 5 mm², vdP vs Hall-bar not stated |
| Illumination | none (dark cooldown) | red LED 5 min at 4 K | red LED at low T |
| Sheet completeness (0–5) | 2 | 4 | 2 |
| Trace quality | excellent (6001 pts, 1 mT step) | excellent (41 875 pts, 0.3 mT step; includes SdH to ν=106) | good (897 vertices; unknown downsampling) |

Other things I found and **rejected** (so nobody repeats the search):

* Wang et al., PNAS 2023, Zenodo 10.5281/zenodo.10279058 ("Next-generation even-denominator…", R_xx and R_xy to 25 T): **2D hole system**; excluded.
* Kronmüller et al. 1998 (cond-mat/9804283): 15 nm QW, spacer 120 nm, true Hall bars (80 and 800 µm), n = 1.3·10¹¹, μ = 1.8·10⁶ (complete geometry!) but the sample shows a huge,
  hysteretic, sweep-rate-dependent R_xx anomaly at ν = 2/3, 5/3 (a domain/nuclear-spin effect): not a generic target; no usable R_xy.
* Manfra review (arXiv:1309.2717) Fig. 8/11: raster images, n = 3·10¹¹ (0.3 K, to 9 T), no ν = 1/3; Madathil et al. 2023 (2306.03704): R_xx/R_xy traces only 8–13 T, sheet partial.
* PTB (arXiv:1703.05213) Fig. 1(b): R_xx only, raster; sample sheet partial (75 nm spacer, δ-doped, 350 nm cap).
* Tsui and Störmer Nobel lectures: Fig. 18 in Störmer is an idealised schematic, the 1981 originals are scans of chart paper, and Tsui's Fig. 5 (n = 3.0·10¹¹, μ = 1.3·10⁶) stops at 30 T above ν = 1/3. Sheet of the discovery sample: n = 1.23·10¹¹, μ = 90 000 cm²/Vs (Störmer p. 306), 6 × 1.5 mm, nothing else.
* Searches of Zenodo (API), DataCite and figshare-type repositories for GaAs 2DEG R_xx/R_xy datasets found only the one in `csathy-711` (plus anyon-interferometry/collider data sets that, judging from their titles, are device conductance data, not bulk traces; I did not open them). **There is no open GaAs-electron dataset with R_xy through ν = 1/3.**

## Recommendation

**Target: the n ≈ 1.0·10¹¹ cm⁻², 49–50 nm doping-well family of Pfeiffer–West / Shayegan–Csáthy, with
`chung-2021-n1.0` as the sheet and the full-field R_xx (through ν = 1/3 and down to the SdH regime), and `csathy-711` as the R_xy + R_xx pair at 7.6 mK.**
Reasons:

1. It is the only candidate with a stated layer structure (stepped Al fractions, s₁, s₂, doping-well geometry, cap, buffers) from which `th-screening` can build V_dis;
   the doping-well geometry is actually *easier* to model than a bare δ-layer because the donors sit in a thin Si:GaAs well flanked by AlAs, i.e. a confined sheet at a known distance (256 nm from the well edge);
2. both traces are **open data** (no digitisation error), at two temperatures a factor 4 apart (7.6 and 30 mK), and one of them reaches ν = 1/3 and low field (the low-field SdH can supply τ_q for stage 1 without further data);
3. the mobility (36·10⁶) and density are in the range where the model's remote-donor spacer scale (256 nm, vs ℓ_B = 25.66 nm/√(B/T) ≈ 7–13 nm over 4–12 T) is large, i.e. weak remote-donor disorder and a large expected gap/plateau width — a clean case for a first end-to-end test (a judgement, not a result);
4. two independent measurements (Chung 30 mK, Csáthy 7.6 mK) of nominally the same family allow a check of reproducibility of the trace itself (peak positions agree; amplitude differences of R_xx are vdP-configuration and sample dependent).

What is **uncertain or missing** and must not be glossed over:

* The Csáthy and Chung samples are the same family and the same density, **not proven the same wafer**. For a prediction "from the growth sheet" the safest single sample is Chung (sheet stated, R_xx only); Csáthy is the only one with R_xy.
* **No R_xy over ν ≥ 1/3 in any open source.** The R_xy plateau at 1/3 must come from a further data request. The authors state data "on request" (Chung et al.: corresponding author; Huang et al.: G. A. Csáthy). I did not send any request (no authority to contact people).
* **Donor density, background impurity density, Si-cell data and growth-order details are not stated for any of them.** The only numbers in the literature are *model parameters fitted to the mobility* (n_RI ∈ {0.5n, n, 3·10¹¹ cm⁻²}; n_BI ≈ 1.25·10¹³ cm⁻³ in GaAs, 2.5·10¹³ cm⁻³ in AlGaAs; Chung 2022, Fig. 2 caption). They are **modelled, not measured**, and using them as sheet entries and then claiming "prediction" would be feeding. They may be used to *check* dis-donors (the model must reproduce μ and τ_q from the sheet without them being tuned on the trace), with that status.
* All samples are van der Pauw squares: "R_xx" is a vdP configuration resistance, not ρ_xx L/W. The project's Hall-bar W and L do not exist for these samples; the node `int-first-trace` must either model a vdP square (effective geometry factor π/ln 2 for ρ vs R_ave as the authors use for μ, see Chung Methods) or treat R_xx only up to a geometry factor. This is a **real problem for the "four-terminal Hall bar" in the NORTHSTAR** and is flagged to the advisor.
* If a Hall-bar sample is required, the only fully specified geometry I found is Kronmüller (80/800 µm), which is an anomalous sample (above), so it is not recommended.
* The measured R_xx baseline offsets (few Ω) and a lock-in/vdP mixing of R_xy into R_xx are not corrected in any source.

Fallback if the advisor prefers a lower-mobility, more disordered sample (easier for Route A/B, larger plateaus at higher T): `pan-2003-n1.0` (μ ≈ 10·10⁶, R_xx through ν = 1/3 incl. 4/11, 5/13, 3/8, 3/10 …) but its sheet is the weakest (no Al fraction, no donor density, spacer distance ambiguous) and R_xy is not available.

## Unresolved / failed

* No full R_xx + R_xy trace from low B through ν = 1/3 for any GaAs electron gas in open form. (Failed. Needs an author request or a different literature search: older single-heterojunction papers (Willett 1987 5/2 sample; Du 1993 ν = 1/2; Boebinger 1985) in print only, not yet checked for vector figures.)
* Hall-bar geometry (W, L, probe spacing): not available for any recommended sample (vdP).
* Donor sheet density, background impurity density, quantum lifetime: not stated.
* Whether csathy-711 is the n = 1.00 row of Chung's Table S1: unknown; the structure of csathy-711 is therefore *inferred* for 5 fields (barrier Al fraction, spacer, doping scheme, cap/buffers, growth T), all flagged in `sheet.toml`.
* The 0.5 % density rescaling in the csathy dataset was applied by the authors to lowest-T data only (Zenodo description); how it affects the ν = 1 plateau position was not studied.
* Digitisation of Pan's figure: the dashed R_xy segments (7/11 and 4/11) are on an unlabelled axis and were deliberately not extracted. The exact-vector R_xx is only as good as the authors' plotting (unknown downsampling).
* Licence of the Nature Materials source data: not checked beyond "provided with the paper"; the data are in the repo for the project's internal use, redistribution should be reviewed.
* I did not read the Nature Communications supplementary information of Huang 2024 for the sample (only the main text): it may list the structure. Worth one more look by the orchestrator.

## Proposed dictionary entries

* **vdP resistance.** A quoted R_xx from a van der Pauw square is a four-terminal resistance of a specific contact configuration, ρ ≈ π R_ave/ln 2 for an isotropic sample at B = 0 only; at B > 0 and for FQH plateaus there is no such conversion. Sheet field `geometry = "van der Pauw"` and `Hall_bar_W_L = "not applicable"`.
* **n_RI, n_BI (model symbols).** Remote-ionised-impurity sheet density and background impurity volume density *as used in a mobility model*, always labelled modelled; never a sheet entry.
* **Spacer.** Distance from the well edge (nearest interface of the QW) to the centre of the donor layer; for the stepped-barrier doping-well samples s = s₁ + s₂ (Chung) and the doping well's own thickness (2.83 nm + 2 × 1.98 nm) is listed separately.

## References fetched

* Y. J. Chung et al., *Ultra-high-quality two-dimensional electron systems*, Nat. Mater. 20, 632 (2021), arXiv:2010.02283 + SI + source data → `refs/chung-2021-ultrahq-2010.02283/` (`paper.pdf`, `paper.txt`, `supplement_nmat_MOESM1.pdf`, `supplement.txt`; the source data CSV are in `data/samples/chung-2021-n1.0/raw/`).
* W. Hussain et al., PNAS Nexus 4, pgaf254 (2025) → `refs/hussain-2025-711-pnasnexus/` (Europe PMC full-text XML `PMC12366788` and `paper.txt`; data in `data/samples/csathy-711/raw/`).
* H. Huang et al., Nat. Commun. 15, 1461 (2024) → `refs/huang-2024-sixflux-natcomm/` (Europe PMC XML `PMC10874392`, `paper.txt`). Main text only.
* Already present in `refs/` (put there by gt-library) and used here: `pan-2003-cf-fqhe-cond-mat-0303429`, `chung-2022-understanding-limits-2206.13902`, `villegas-rosales-2021-fqhe-gap-thickness-2104.02590` (not used for numbers).
* Read in `scratch/gt-experiment/dl/` and **not** added to `refs/` (rejected or used only to exclude): Kronmüller 1998 (cond-mat/9804283), Madathil 2023 (2306.03704), Manfra review (1309.2717), Gardner 2016 (1601.05401), PTB 2017 (1703.05213), Murzin et al. (cond-mat/0603835, cond-mat/0504235; gate sweeps, not B sweeps), Tsui and Störmer Nobel lectures (scans), Chung 2022 1/7 (2203.10715), Singh 2023 (2309.00111).
