# cal-chung-2021 — provisional T-B background calibration

## Statement

The accepted dis-donors-2 Born inversion of the stated μ(B=0) of
36 × 10⁶ cm²/(V s) gives **CALIBRATED (PROVISIONAL)** background densities of
**6.955218510 × 10¹² cm⁻³ in the GaAs well** and **1.391043702 × 10¹³ cm⁻³
in the AlGaAs barriers** for `chung-2021-n1.0`. The mobility is from Chung 2021
Supplementary Table S1, matched to Fig. 3 by the paper's pointer to that table
and by density. The model uses n = 1.00 × 10¹¹ cm⁻², a 50 nm infinite square
well, an uncorrelated effective donor sheet with total density
N_d = 1.00 × 10¹¹ cm⁻², and a setback of 259.395 nm from the well edge.
The background occupies the well and 200 nm of AlGaAs on each side under
`H_background_regions`, with the barrier density fixed at twice the well
density. `H_roughness_omitted` covers interface and alloy roughness. The writer
explicitly acknowledges the roughness exclusion, whose mobility deficit is
absorbed into the inferred background density.

**H_Born_in_well.** Born approximation for in-well background scatterers;
xv-mobility (unreviewed) measures a bias in n_bg of ×1.16–1.27. The provisional
gate uses the independent Born reproduction of dis-donors-2 over the 16
matched Chung scan points (relative μ error ≤ 2.3 × 10⁻⁴). The round-1 review
qualifies the bias with charge sign and screening. Its illustrative T-A
refits imply ×1.26 and ×1.39 for attractive and repulsive TF respectively.
The attractive static RPA mobility correction is smaller. [xv.md mobility row](../xv.md#L22)

> disagreement SURVIVES an independent radial (log-Numerov) calculation for attractive all-q TF scatterers (σ_tr exact/Born 0.7570 at centre; csathy-711 central μ 21.01 → 26.09e6), but its size depends on modelled choices: full static RPA off-shell kernel → 0.8475 at centre, μ 23.99e6 (×1.142); repulsive background → 0.5601 at centre, μ 28.53e6; inverting 35e6 gives illustrative n_bg(well) 7.230 (Born), 9.099 (attractive TF), 10.015 (repulsive TF) e12 cm⁻³

**Declared pair.** The source pair of 1.25 × 10¹³ and 2.5 × 10¹³ cm⁻³
remains recorded in the sample sheet. Chung 2022 selected it by comparing
its own thin-layer mobility formula with μ(n) for the growth series
(Fig. 2(a), Eqs. (2)–(3), Sec. V.1). At the central donor choice it gives
20.825 × 10⁶ cm²/(V s) in the finite-width Born model. Its absolute
densities enter this diagnostic alone. [Chung 2022](../refs/chung-2022-understanding-limits-2206.13902/paper.txt)

## Results

The declared donor scan gives a well density of **5.6465–6.9552 × 10¹² cm⁻³**
and a barrier density of **1.1293–1.3910 × 10¹³ cm⁻³**. The higher donor
density lowers the fitted background by 18.8%. `H_donor_plane` supplies
one calculated setback, so there is no declared setback scan.

| Total donor density (cm⁻²) | Setback from well edge (nm) | Well n_bg (cm⁻³) | Barrier n_bg (cm⁻³) |
|---:|---:|---:|---:|
| 1.00e11 | 259.395 | 6.955218510e12 | 1.391043702e13 |
| 3.00e11 | 259.395 | 5.646538638e12 | 1.129307728e13 |

Both background regions scale together at the central donor choice. The
quantum lifetime is conditional on the 200 nm barrier cutoff and the
uncorrelated donor model. ×1.25 represents a density sensitivity with Born
rates.

| Background multiplier | Born μ (10⁶ cm²/(V s)) | Born τ_q (ps) |
|---:|---:|---:|
| 0.5 | 66.29900 | 8.02545 |
| 1 | 36.00000 | 7.90653 |
| 1.25 | 29.30396 | 7.84838 |
| 2 | 18.80867 | 7.67896 |

## Independent low-field SdH check

The [source trace](../data/samples/chung-2021-n1.0/rxx.csv) extends from
0.02 mT. In the 91–139 mT segment, 13 consecutive resistance maxima with
prominence ≥0.11 Ω precede visible secondary peaks. Fitting their phases
at the spin-degenerate frequency F = nh/(2e) = 2.06783 T gives an inferred
offset B₀ = 22.927 mT in B_eff = B − B₀. The phase RMS falls from 1.406 to
0.061 cycles with the offset. The field zero is inferred from the
oscillations and has no independent confirmation in the sample metadata.

For the 11 interior maxima (94.09–131.94 mT nominal), take half the peak
height above the line interpolated between its adjacent troughs. Regress
ln[A sinh(X)/(X Ω)] on 1/B_eff with a free intercept, where
X = 2π²k_B Tm*/(ℏeB_eff), T ≈ 30 mK, and m* = 0.067 m_e. The slope
−0.3635 T gives **τ_q,app = 3.29 ± 0.19 ps** (formal regression standard
error, R² = 0.971). A local sinusoid plus linear baseline gives
3.33 ± 0.15 ps. With the inferred offset, the tested windows and envelope
methods span 2.76–3.39 ps. Using nominal B in the main window gives
2.05 ± 0.11 ps. [Dingle plot](../runs/cal-chung-2021/dingle.png)

The offset-corrected apparent lifetime is about 42% of the central Born
prediction. The regression error excludes systematics from field zero,
field-dependent resistance background and contact geometry, and density
inhomogeneity. Those limit the interpretation of the apparent lifetime as
an intrinsic τ_q. The comparison is independent of the mobility inversion
and is exploratory pending wave-2 review. [Qian et al., Phys. Rev. B 96, 035309 (2017)](https://doi.org/10.1103/PhysRevB.96.035309)

## Verification and reproduction

The [proposed TOML entry](../runs/cal-chung-2021/calibrated_entry.toml) was
applied to a parsed copy of the source sheet in memory. The migration retires
`H_background_GaAs` and `H_background_AlGaAs` and sets the three checks against
μ(B=0) to `against = "none stated"` with retired status
(`H_donor_plane`, `H_donor_sheet`, `H_roughness_omitted`). The live sample
sheet and its inputs are untouched. `sheets.load` validates the merged
data at its TOML boundary, and `disorder.load_sheet` records calibrated
background provenance. Direct forward quadrature gives
36,000,000.00000001 cm²/(V s), relative error **2.22 × 10⁻¹⁶** against the
10⁻⁵ round-trip tolerance. The verification rejects the alternative donor
choice, the adapter rejects a setback different from the calculated value,
and the verification rejects a density labelled `m^-3`.

The [Born output](../runs/cal-chung-2021/born.json) records the inputs,
mechanisms, scan, and source hashes. Regenerate from the repository root.

```bash
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/cal-chung-2021/calibrate_chung.py --entry-only > runs/cal-chung-2021/calibrated_entry.toml
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python src/cal-chung-2021/calibrate_chung.py
bin/light -- env PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg .venv/bin/python src/cal-chung-2021/dingle.py
bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider test/cal-chung-2021
```
