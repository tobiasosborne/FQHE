# gt-materials

## Statement

Collect sourced GaAs/AlGaAs material inputs for the model. The entries are literature inputs; this node does not establish or fit them to an experimental trace.

## What was built

- `data/materials/gaas.toml`: constants and alloy formulas, source spread, conditions, reference locations, and explicit default flags.
- `data/materials/README.md`: schema and interpretation.
- Checked local source PDFs, text extractions, and abstract records under `refs/`, including Vurgaftman et al. (2001), Adachi (1985), Ioffe NSM, CODATA 2018, Yu & Cardona, and the local spin/dielectric records. The Johnson and Hu HTML files are access-check pages and are not treated as readable sources.

## How it was checked

- TOML validity: `python3 -c "import tomllib; tomllib.load(open('data/materials/gaas.toml','rb'))"` (passed).
- Scale arithmetic: recomputed below using CODATA 2018 e, h (with ħ=h/(2π)), ε0, m_e and μB, with `m*=0.067 m_e`, selected `ε_s=12.35 ± 0.09`, `g*=-0.44`, and B=10 T.
- Source consistency: searched the local Vurgaftman, Adachi, Ioffe, CODATA, Yu & Cardona, Strzalkowski, Yugova and Tutuc files for the reported quantities. Strzalkowski is abstract-only; the Johnson PubMed HTML and Hu APS HTML are access walls, so neither is cited as readable evidence. Vurgaftman states nonresonant polaron masses are measured 1%-2% above bare mass and that it attempts to present bare mass values; the converted polaron range previously recorded here was an unsupported calculation and has been removed.

## Results

| Quantity | Baseline selection | Spread / relevant alternative | FQHE role and confidence |
|---|---:|---|---|
| GaAs band-edge mass | 0.067 m_e | 0.065-0.070 at 0 K; 0.0635-0.067 at 300 K (Vurgaftman Table I) | Sets ħωc and κ; medium/high confidence at the band edge. |
| Nonresonant polaron mass | not assigned | Vurgaftman et al. state the measured nonresonant mass is 1%-2% above bare mass; they do not assign a converted GaAs value from 0.067 | Not default; retain only the source's qualitative correction. |
| GaAs static dielectric | 12.35 ± 0.09, 0 K extrapolation | Abstract-only Strzalkowski fit from 100-300 K; unverified Johnson record reports 12.6 ± 0.5 at 8 K; room-temperature compilations 12.9 (Ioffe) to 13.18 (Adachi) | Selected because the abstract is readable locally. The source-to-source ε spread changes κ by about 2%-6% relative to the selected κ. |
| AlGaAs dielectric | Ioffe εs(x)=12.90-2.84x | Adachi: 13.18-3.12x; ε∞(x)=10.89-2.73x (Adachi) | Interface mismatch produces image-charge terms; a real z-envelope and dielectric Green function are needed for a quantitative correction. |
| GaAs g factor | -0.44, low-temperature bulk | Yugova gives signed -0.445; Tutuc gives |g_b|=0.44; no statistical uncertainty is claimed. Dilute interacting 2DES reports |g*|/|gb|=3-6 at density 0.8-6.5×10^10 cm^-2 | Sets EZ; 2D enhancement is interaction/structure-dependent. |
| CBO and Qc | Qc=0.65; ΔEc(x)=0.65[EgΓ(x)-EgΓ(0)] for low-Al direct-gap baseline | For x<0.41: Ioffe ΔEc=0.79x eV; Adachi ΔEc=1.1x eV. These differ substantially | Important to confinement and donor transfer, not the in-plane clean Coulomb problem; CBO spread is unresolved. |
| AlGaAs mass / gaps | mΓ/m_e=0.067+0.083x (x<~0.45); Adachi 300 K direct gap and X/L formulas recorded in TOML | Γ-X crossover roughly x=0.38 at low T in Vurgaftman vs x~0.4-0.5 in Adachi; the indirect valley is the conduction minimum above crossover | Useful for barriers and donor-layer modeling; not an FQHE energy-scale input directly. |
| Si donors / DX | threshold spread: x≈0.22 in general donor report, >~0.25 in Si-specific discussion; ~0.1 eV example is Te | Depends on composition, doping, thermal history and illumination | Directly affects ionized donor fraction and disorder; nominal donor density is not the active charge density. |
| Lattice, LO phonon, density | GaAs a(T)=5.65325+3.88e-5(T-300) Å; ρ=5.36 g/cm³; ħωLO=36.25 meV | AlGaAs interpolation formulas are present in TOML | Completeness and extension context; not central to baseline FQHE energy scales. |
| CODATA constants | e, h, ħ, ε0, m_e, μB, kB from 2018 table | Exact SI values for e,h,kB; uncertainties tabulated for ε0,m_e,μB | Inputs to all derived scales; numerical uncertainties negligible here. |

At B=10 T, for the explicit low-T GaAs baseline above, ℓB=8.113 nm, EC=14.371 meV, ħωc=17.279 meV, EZ=0.2547 meV, κ=EC/(ħωc)=0.8317 and EZ/EC=0.01772. The earlier ε_s=12.6 choice gave κ=0.8152; selecting 12.35 raises κ by 2.0%. The wider listed ε_s alternatives (12.35 to 13.18) span κ≈0.8317 to 0.7794, about +0%/-6% from the selected value. Exchange-enhanced spin gaps may differ and are not inserted into the baseline g*.

## Unresolved / failed

- No numerical high-field 2D polaron mass, Fröhlich coupling, or resonance claim is retained: the local Hu file is a bot-check page and the full PRL was not obtained.
- The AlGaAs dielectric curves are room-temperature compilations; a directly sourced cryogenic ε_s(x) relation was not found. The selected GaAs value 12.35 ± 0.09 is abstract-only and extrapolated from 100-300 K. The purported Johnson 12.6 ± 0.5 at 8 K remains an unverified alternative because its local PubMed file is a cookie wall.
- The CBO alternatives disagree enough that barrier calculations should expose the selected model. The reported formulas are not a substitute for sample-specific band offsets if growth composition/strain is known.
- The TOML uses strings for formulas/descriptive extension records as allowed in the documented schema; callers must evaluate alloy formulas and ignore non-default extensions until their parser supports them.

## Proposed dictionary entries

None. Existing dictionary defines m*, ε and g* and the FQHE scales.

## References fetched

- Vurgaftman, I., Meyer, J. R. & Ram-Mohan, L. R. (2001), “Band parameters for III-V compound semiconductors and their alloys,” *J. Appl. Phys.* 89, 5815-5875. Local copy `refs/vurgaftman-2001-bandparameters/`; Table I, AlGaAs Sec. IV.A.1 and Tables XII-XIII, GaAs/AlAs offset discussion (65:35 paragraph on p. 5855).
- Adachi, S. (1985), “GaAs, AlAs, and AlxGa1-xAs: Material parameters for use in research and device applications,” *J. Appl. Phys.* 58, R1-R29. Local copy `refs/adachi-1985-gaas-algaas/`; Tables I, II, IV, Eqs. (20)-(27). Open institutional copy.
- Ioffe NSM Archive, “Aluminium Gallium Arsenide—Basic Parameters” and “Band structure and carrier concentration.” Saved HTML in `refs/ioffe-nsm-algaas/` (server has a self-signed certificate; fetched with certificate verification disabled).
- Tiesinga, E. et al. (2021), CODATA 2018, *J. Phys. Chem. Ref. Data* 50, 033105. Local PDF/text in `refs/codata-2018-constants/`; Table XXXI.
- Strzalkowski, I., Joshi, S. & Crowell, C. R. (1976), *Appl. Phys. Lett.* 28, 350-352, DOI 10.1063/1.88755. Abstract-only local record in `refs/strzalkowski-1976-gaas-dielectric/`; full text paywalled.
- Johnson, C. J., Sherman, G. H. & Weil, R. (1969), *Appl. Opt.* 8, 1667-1671. Source not available locally: the saved PubMed file is a cookie wall; 12.6 ± 0.5 at 8 K is retained only as an unverified alternative.
- Hu, C. M. et al. (1996), *Phys. Rev. Lett.* 76, 1904. Source not available locally: saved APS HTML is a bot-check page; no numerical claims are assigned to it.
- Tutuc, E., Melinte & Shayegan (2002), “Spin polarization and g-factor of a dilute GaAs two-dimensional electron system,” arXiv:cond-mat/0107145v2. Local PDF/text in `refs/tutuc-2002-spin-polarization/`; reports |g_b|=0.44 and the dilute-2DES enhancement.
- Yugova et al. (2007), “Universal behavior of the electron g factor in GaAs/AlGaAs quantum wells,” local PDF/text in `refs/snelling-1991-qw-gfactor/` (legacy folder name); gives signed bulk g(GaAs)=-0.445 and energy dependence.
- Yu, P. Y. & Cardona, M. (2010), *Fundamentals of Semiconductors*, 4th ed. Local PDF/text `refs/yu-cardona-2010-fundamentals-semiconductors/`; Chapter 4 Sec. 4.2 p. 170 and Appendix C A4.1.2 p. 674. The Si threshold is stated above ~25% Al; the ~0.1 eV example is for Te donors, not a Si-specific measurement.
- Morf, R., d’Ambrumenil, N. & Das Sarma, S. (2002), local reference in `refs/morf-2002-excitation-gaps-cond-mat-0202407/`; heterostructure/image-charge discussion pp. 2-3.

## Changes after round-1 review

- Selected the locally readable Strzalkowski value ε_s=12.35 ± 0.09 (0 K extrapolation, based on 100-300 K data); the Johnson 12.6 ± 0.5 claim is now explicitly unverified. At 10 T this changes κ from 0.815 to 0.832 (+2.0%).
- Replaced unsupported g* uncertainty and Oestreich provenance with local Yugova (-0.445, signed) and Tutuc (|g_b|=0.44); no statistical uncertainty is stated.
- Corrected the AlGaAs mass attribution to Vurgaftman’s 0 K binary interpolation; recorded Ioffe’s different 300 K formula as an alternative. Hu's inaccessible APS page no longer supports numerical claims.
- Corrected the reviewed page locations, exposed the CBO domain as `x_max=0.38`, aligned stored ħ with exact h/(2π), and removed the unsupported converted polaron-mass range.
