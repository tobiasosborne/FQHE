# gt-materials

## Statement

Collect sourced GaAs/AlGaAs material inputs for the model. The entries are literature inputs; this node does not establish or fit them to an experimental trace.

## What was built

- `data/materials/gaas.toml`: constants and alloy formulas, source spread, conditions, reference locations, and explicit default flags.
- `data/materials/README.md`: schema and interpretation.
- Downloaded material-source PDFs/HTML and text extractions into source-specific folders under `refs/`, including Vurgaftman et al. (2001), Adachi (1985), Ioffe NSM, CODATA 2018, a semiconductor DX-center chapter, and spin/polaron/dielectric sources.

## How it was checked

- TOML validity: `python3 -c "import tomllib; tomllib.load(open('data/materials/gaas.toml','rb'))"` (passed).
- Scale arithmetic: short Python calculation using CODATA 2018 e, ħ, ε0, m_e and μB with `m*=0.067 m_e`, `ε_s=12.6`, `g*=-0.44`, and B=10 T. It gives ℓB=8.113 nm, EC=14.086 meV, ħωc=17.279 meV, EZ=0.2547 meV, κ=0.8152, EZ/EC=0.01808.
- Source consistency: read local text extraction for Vurgaftman Table I and AlGaAs discussion/Tables XII, Adachi Tables I/II/IV and Eqs. (20)-(27), Ioffe NSM HTML tables, CODATA Table XXXI, Yu & Cardona DX discussion, and the Tutuc et al. 2DES g-factor report. The low-temperature static dielectric estimate from Strzalkowski et al. is available only in the abstract; its full AIP article is paywalled. The Johnson et al. far-infrared paper likewise was checked through its downloaded PubMed abstract, not full text.

## Results

| Quantity | Baseline selection | Spread / relevant alternative | FQHE role and confidence |
|---|---:|---|---|
| GaAs band-edge mass | 0.067 m_e | 0.065-0.070 at 0 K; 0.0635-0.067 at 300 K (Vurgaftman Table I) | Sets ħωc and κ; medium/high confidence at the band edge. |
| Nonresonant polaron mass | extension 0.06767-0.06834 m_e (1-2% over band mass) | Nonresonant correction is approximate; 2D high-field resonant polaron masses vary with B, density and confinement and are not a universal scalar | Not default. Named extension because phonons are outside the model of record. |
| GaAs static dielectric | 12.6 ± 0.5 at 8 K | 12.35 ± 0.09 extrapolated to 0 K; room-temperature compilations 12.9 (Ioffe) to 13.18 (Adachi) | Sets EC and κ; low-T selection matters. Source spread and fit type remain material. |
| AlGaAs dielectric | Ioffe εs(x)=12.90-2.84x | Adachi: 13.18-3.12x; ε∞(x)=10.89-2.73x (Adachi) | Interface mismatch produces image-charge terms; a real z-envelope and dielectric Green function are needed for a quantitative correction. |
| GaAs g factor | -0.44 at 4 K, bulk | Dilute interacting 2DES reports |g*|/|gb|=3-6 for density 0.8-6.5×10^10 cm^-2; QW confinement also changes g* | Sets EZ; model defaults to bulk. 2D enhancement is interaction/structure-dependent. |
| CBO and Qc | Qc=0.65; ΔEc(x)=0.65[EgΓ(x)-EgΓ(0)] for low-Al direct-gap baseline | For x<0.41: Ioffe ΔEc=0.79x eV; Adachi ΔEc=1.1x eV. These differ substantially | Important to confinement and donor transfer, not the in-plane clean Coulomb problem; CBO spread is unresolved. |
| AlGaAs mass / gaps | mΓ/m_e=0.067+0.083x (x<~0.45); Adachi 300 K direct gap and X/L formulas recorded in TOML | Γ-X crossover roughly x=0.38 at low T in Vurgaftman vs x~0.4-0.5 in Adachi; the indirect valley is the conduction minimum above crossover | Useful for barriers and donor-layer modeling; not an FQHE energy-scale input directly. |
| Si donors / DX | threshold spread: x≈0.22 in general donor report, >~0.25 in Si-specific discussion; ~0.1 eV example is Te | Depends on composition, doping, thermal history and illumination | Directly affects ionized donor fraction and disorder; nominal donor density is not the active charge density. |
| Lattice, LO phonon, density | GaAs a(T)=5.65325+3.88e-5(T-300) Å; ρ=5.36 g/cm³; ħωLO=36.25 meV | AlGaAs interpolation formulas are present in TOML | Completeness and extension context; not central to baseline FQHE energy scales. |
| CODATA constants | e, h, ħ, ε0, m_e, μB, kB from 2018 table | Exact SI values for e,h,kB; uncertainties tabulated for ε0,m_e,μB | Inputs to all derived scales; numerical uncertainties negligible here. |

At B=10 T, for the explicit low-T GaAs baseline above, κ=EC/(ħωc)=0.815 and EZ/EC=0.0181. Thus m*, ε and g* directly set the cyclotron, Coulomb and Zeeman scales: κ is order unity, while the bare Zeeman energy is only about 1.8% of EC. Exchange-enhanced spin gaps may differ and are not inserted into the baseline g*.

## Unresolved / failed

- No universal numerical high-field 2D polaron mass is supported: the accessible Hu et al. record is an abstract, and the full PRL is paywalled. The source documents resonant enhancements near LL/LO-phonon crossings, which are outside the default model.
- The AlGaAs composition curves for static dielectric response are room-temperature compilations; a directly sourced cryogenic ε_s(x) relation was not found. The full-text low-temperature GaAs static dielectric measurement is paywalled; the reported 12.35 ± 0.09 value is abstract-only and extrapolated. The 8 K value 12.6 ± 0.5 is also taken from an abstract-level record. Neither should be presented as a high-precision cryogenic constant without checking the full papers.
- The CBO alternatives disagree enough that barrier calculations should expose the selected model. The reported formulas are not a substitute for sample-specific band offsets if growth composition/strain is known.
- The TOML uses strings for formulas/descriptive extension records as allowed in the documented schema; callers must evaluate alloy formulas and ignore non-default extensions until their parser supports them.

## Proposed dictionary entries

None. Existing dictionary defines m*, ε and g* and the FQHE scales.

## References fetched

- Vurgaftman, I., Meyer, J. R. & Ram-Mohan, L. R. (2001), “Band parameters for III-V compound semiconductors and their alloys,” *J. Appl. Phys.* 89, 5815-5875. Local copy `refs/vurgaftman-2001-bandparameters/`; Table I, AlGaAs Sec. IV.A.1 and Tables XII-XIII, GaAs/AlAs offset discussion.
- Adachi, S. (1985), “GaAs, AlAs, and AlxGa1-xAs: Material parameters for use in research and device applications,” *J. Appl. Phys.* 58, R1-R29. Local copy `refs/adachi-1985-gaas-algaas/`; Tables I, II, IV, Eqs. (20)-(27). Open institutional copy.
- Ioffe NSM Archive, “Aluminium Gallium Arsenide—Basic Parameters” and “Band structure and carrier concentration.” Saved HTML in `refs/ioffe-nsm-algaas/` (server has a self-signed certificate; fetched with certificate verification disabled).
- Tiesinga, E. et al. (2021), CODATA 2018, *J. Phys. Chem. Ref. Data* 50, 033105. Local PDF/text in `refs/codata-2018-constants/`; Table XXXI.
- Strzalkowski, I., Joshi, S. & Crowell, C. R. (1976), *Appl. Phys. Lett.* 28, 350-352, DOI 10.1063/1.88755. Abstract-only local record in `refs/strzalkowski-1976-gaas-dielectric/`; full text paywalled.
- Johnson, C. J., Sherman, G. H. & Weil, R. (1969), *Appl. Opt.* 8, 1667-1671. PubMed abstract is the accessible source record for the 8 K dielectric fit; full text not fetched.
- Hu, C. M. et al. (1996), *Phys. Rev. Lett.* 76, 1904. APS abstract saved in `refs/hu-1996-resonant-polaron/`; full text is paywalled.
- Tutuc, E., Melinte, S. & Shayegan, M. (2002), “Spin polarization and g-factor of a dilute GaAs two-dimensional electron system,” arXiv:cond-mat/0107145v2. Local PDF/text in `refs/tutuc-2002-spin-polarization/` (folder named for initial source year but arXiv identifies 2002 version); abstract and Fig. 5 discussion.
- Yu, P. Y. & Cardona, M. (2010), *Fundamentals of Semiconductors*, 4th ed. Local PDF/text `refs/yu-cardona-2010-fundamentals-semiconductors/`; Chapter 4 Sec. 4.2 p. 170 and Appendix C A4.1.2 p. 674. The Si threshold is stated above ~25% Al; the ~0.1 eV example is for Te donors, not a Si-specific measurement.
- Morf, R., d’Ambrumenil, N. & Das Sarma, S. (2002), local reference in `refs/morf-2002-excitation-gaps-cond-mat-0202407/`; heterostructure/image-charge discussion pp. 2-3.
