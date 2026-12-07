# Review of gt-materials — round 1
Reviewer: Claude Sonnet 5.5
Verdict: FIX NEEDED

The numbers in the file are mostly faithful to the sources that are actually present locally, and the
derived scales reproduce. The problems are provenance: the default for ε_s, the default for g*, and one
default for the AlGaAs mass each cite something that is either not in `refs/`, is not what the node says
it is, or is not where the file says it is. The first two feed κ and E_Z/E_C directly.

## Major issues

1. **The default ε_s = 12.6 ± 0.5 (8 K, Johnson et al. 1969) is not backed by any source in the repo, and the node says it was checked.**
   - Where: `gaas.toml` `[constants.gaAs_static_dielectric_low_temperature]` (`default = true`); `nodes/gt-materials.md` "How it was checked" and "References fetched" (Johnson).
   - What is wrong: the node says the Johnson paper "was checked through its downloaded PubMed abstract". The file `refs/strzalkowski-1976-gaas-dielectric/johnson-pubmed.html` is a 5.6 kB "Cookies must be enabled" page. It contains no abstract and no "12.6" (`grep -c 12.6` returns 0). I also tried to fetch the PubMed record, and it returned the same cookie wall. Neither the 12.6 nor the ±0.5 can be traced to anything. `refs/README.md` has no entry for the Johnson paper.
   - The default therefore rests on a number nobody has seen. The only low-temperature value with local text is 12.35 ± 0.09 (Strzalkowski abstract, `abstract.txt`), and that one is `default = false`. The TOML comment justifies 12.6 as "the direct 8 K result", but that claim cannot be checked.
   - Effect on the pipeline: with E_C ∝ 1/ε_s, 12.6 → 12.35 moves κ from 0.815 to 0.832 (+2.0%). With 12.35 ± 0.09 as the default, the stated spread would also be about 5× tighter.
   - Fix (either): (a) obtain the Johnson abstract or full text, save it under `refs/`, and quote the 8 K figure and its uncertainty. (b) Make the Strzalkowski 12.35 ± 0.09 the default, since its text is present. Say it is an extrapolation from 100–300 K and abstract-only, and keep Johnson as an unverified alternative. In both cases correct the node text and add the sensitivity (κ changes by about 2%).

2. **The default g* = −0.44 has no local source and its uncertainty "approximately ±0.02" appears in no source I could find.**
   - Where: `gaas.toml` `[constants.gaAs_bulk_electron_g_factor]` (`default = true`); `nodes/gt-materials.md` (Oestreich is not in "References fetched").
   - What is wrong: there is no `refs/oestreich*` folder, and the node never lists the paper. I fetched the PRB 53, 7911 abstract. It says "g factor increases linearly from −0.44 at 4 K to −0.30 at 280 K" and gives a density dependence, −0.44 below 10^16 cm^-3 to −0.33 at 10^17 cm^-3. It gives no error bar. The ±0.02 in the TOML is unsupported, and the temperature and density dependence is not recorded in `conditions`.
   - The fetch agent also reported that the paper's own ref. 18 says the experiment does not determine the sign of g*. I did not read the full text, so treat this as unverified. If it holds, the sign provenance should come from elsewhere. The value and sign are corroborated locally by `refs/snelling-1991-qw-gfactor/source.txt`, which is actually Yugova et al., arXiv:physics/0610216. It has "g(GaAs) = −0.445" and a universal energy dependence g∥(E) ≈ 0.445 + 3.38(E−1.519) − 2.21(E−1.519)², with the minus sign in the Zeeman-term convention. `refs/tutuc-2002-spin-polarization/source.txt` has |g_b| = 0.44.
   - Fix: save the Oestreich abstract in `refs/` and add it to the node's reference list. Drop the ±0.02, or source it, or replace it with the real spread (about −0.44 to −0.445 locally, and the 4 K → 280 K and density trends). Cite Yugova/Tutuc as the local corroboration of value and |g|. Fix the `refs/README.md` entry that mislabels the Yugova paper as "Snelling 1991".

3. **The default `algaas_conduction_band_mass = 0.067 + 0.083 x` is credited to the Ioffe archive at 300 K, but Ioffe gives a different formula.**
   - Where: `gaas.toml` `[constants.algaas_conduction_band_mass]` (`default = true`; `source`, `temperature`, `location`).
   - What is wrong: the saved Ioffe page (`refs/ioffe-nsm-algaas/basic.html`) reads "Effective electron mass m_e = 0.063 + 0.083x m_0 (x<0.45)". The 0.067 + 0.083x formula follows from Vurgaftman's GaAs 0.067 and AlAs 0.15 m_0 with zero bowing (Sec. IV.A.1 and Table XII; the AlAs value 0.15 m_0 is in the AlAs-parameter text just after Table I). That is a 0 K/band-edge result. So the 300 K Ioffe label is wrong, and following the stated location does not reproduce the stated formula.
   - Fix: source it to Vurgaftman (linear interpolation of 0.067 and 0.15, zero bowing, justified in Sec. IV.A.1) and set the temperature to the 0 K band-edge convention. Put Ioffe's 0.063 + 0.083x in `literature_alternatives`.

4. **`refs/hu-1996-resonant-polaron/abstract.html` is an APS bot-check page, so the Hu et al. claims cannot be checked from the repo.**
   - Where: `gaas.toml` `[constants.gaAs_2d_high_field_polaron]` (note: "Fröhlich coupling alpha=0.06–0.07", mass enhancement at LL/LO crossings); node text ("APS abstract saved in refs/hu-1996-resonant-polaron/").
   - What is wrong: the file is the "Checking your browser | American Physical Society" page (385 characters of text, no mention of polaron). The α = 0.06–0.07 figure and the resonance claims have no support in the repo. The entry is `default = false`, so it does not drive any number, but it states an unsupported specific.
   - Fix: replace the file with the real abstract, or reword the TOML and node so it says "from memory/abstract not retrieved" and drop the α range.

## Minor issues and nits

- **Mass: bare versus polaron, an interpretive claim.**
  - Vurgaftman p. 5819 says the measured mass in polar III–V compounds is the nonresonant polaron mass (1–2% above bare) and that they "attempt to present" the bare value. Of the numbers on that page, only the older 0.065 m_0 is explicitly polaron-subtracted.
  - The adopted 0.067 is stated as "the low-temperature result at the band edge" from recent cyclotron resonance, and it is not explicitly bare. The `polaron_mass` entry (0.06767–0.06834) is the node's own arithmetic on 0.067 ("converted"), and the TOML comment treats 0.067 as bare. That reading is not supported by the text. Either state it as an assumption (a named hypothesis with the ±1.5% effect on κ) or remove the converted numbers.
  - The recorded range (0.065–0.070 at 0 K) is reported faithfully. The 0.067 value and Table I (p. 5825) are verified.
- **ε_s, AlGaAs, spread.** κ is proportional to ε_s^−1, so across the recorded sources it ranges from 0.832 (12.35) through 0.815 (12.6) to 0.796 (12.9, Ioffe) and 0.779 (13.18, Adachi). The node should state this ±2–4% spread next to the κ it quotes. The Adachi 13.18 and Ioffe 12.90 values are room-temperature (Samara) and verified.
- **Page and location nits.**
  - Adachi Eqs. (20)–(22) sit between the R8 header and the R9 header in the extraction (the R8 header is at about line 640 and the equations at lines 670–676), so they are likely on R8, not "R9". Table I rows for lattice constant, density and LO phonon are contiguous, yet the TOML cites R3 for the first two and R4 for LO; the extraction suggests R3 for all. Table IV on R17 and Eq. (27) on R10 are correct.
  - Vurgaftman's 65:35 / ΔE_v = 0.53 eV = 0.34 ΔE_g paragraph is on p. 5855, ahead of the 5856 page header. The TOML says 5856.
  - CODATA: e, h, ħ, ε0 and μB are on 033105-45 (first page of Table XXXI) and m_e is on -46. The TOML gives -46 for all of them (and -47 for k_B). I did not locate k_B.
- **CBO default vs its stated domain.**
  - `algaas_conduction_band_offset` is `default = true` and mixes the 300 K Adachi direct-gap formula with the 0 K 65:35 partition. The TOML says it is intended for x < ~0.38, and that scope is only in the free-text `conditions`. A parser reading `default = true` gets no domain. Consider a machine-readable `x_max` or making the offset a documented alternative until a consumer needs it.
  - The three CBO choices at x = 0.3 are 0.81x (default), 0.79x (Ioffe) and 1.1x (Adachi): a 40% spread, honestly reported.
- **2D g* range.**
  - It is recorded as 1.32–2.64, with the paper's own g* numbers being 1.3–2.7 for density 0.8–6.5×10^10 cm^-2, which agrees. Those densities are about an order of magnitude below typical FQHE samples, so this is indicative only. The node already says it is not a default.
  - The node also mentions confinement-induced g* shifts but does not use the Yugova g∥(E) formula that is already local. A 2DEG in a heterojunction or well at ~1.52 + 0.01–0.05 eV above the band edge has g* about 0.02–0.06 less negative (|g*| ≈ 0.445 − 3.38 ΔE). That is a candidate small correction for the th-model hypothesis list, not a defect here.
- **ħ and h.** The TOML has both ħ = 1.054571817e-34 and h = 6.62607015e-34 as defaults. h/2π = 1.0545718176461565e-34, so they differ by 6×10^-10. Harmless, but the pipeline should derive ħ from h (CODATA prints "1.054 571 817…" with an ellipsis, which the TOML records).
- **Wording.** "Group IV dopants like Te" in the Yu–Cardona extraction is an OCR artefact (Te is Group VI). The node file is right to call it Te-specific.
- **Node text.** Under "How it was checked", the Johnson and Hu items say "checked through downloaded abstract". Reword once issues 1 and 4 are fixed.

## Checked

- **TOML.** `bin/light -- .venv/bin/python -c "import tomllib; ..."`: it parses, 32 `[constants.*]` tables, every table has value, unit, uncertainty, conditions, temperature, source, location and default. Defaults: m* (GaAs, AlGaAs), ε_s (12.6), g* (−0.44), E_g^Γ/X/L, CBO and ratio, lattice constants and the seven fundamental constants (e, h, ħ, ε0, m_e, μB, k_B).
- **Vurgaftman Table I (p. 5825).** a_lc = 5.65325 + 3.88×10⁻⁵(T−300) Å ✓; E_g^Γ = 1.519 eV, 1.420–1.435 (300 K) ✓; m_e*(Γ) = 0.067, range 0.065–0.07 (0 K), 0.0635–0.067 (300 K) ✓. I also confirmed that Table I's Ep = 28.8 eV, Δ = 0.341 eV, Eg = 1.519 eV and F = −1.94 reproduce m* = 0.0670 m_0 through 1/(1+2F+Ep(Eg+2Δ/3)/(Eg(Eg+Δ))), a consistency check on the transcription. The Γ–X crossover is x = 0.38 at low T ✓.
- **Adachi.** Table IV: ε_s = 13.18 − 3.12x ✓ (13.18 is Samara's value), ε_∞ = 10.89 − 2.73x ✓. Table I: a = 5.6533 + 0.0078x ✓; ρ = 5.36 − 1.6x ✓; ħω_LO GaAs-type 36.25 − 6.55x + 1.79x², AlAs-type 44.63 + 8.78x − 3.32x² ✓. Eqs. (20a,b): 1.424 + 1.247x (x ≤ 0.45), + 1.147(x−0.45)² above ✓; (21) E_g^X = 1.900 + 0.125x + 0.143x² ✓; (22) E_g^L = 1.708 + 0.642x ✓; (27a,b): ΔE_c = 1.1x, 0.43 + 0.14x ✓.
- **Ioffe NSM.** ε_s = 12.90 − 2.84x ✓; ε_∞ = 10.89 − 2.73x ✓; ΔE_c = 0.79x (x<0.41), 0.475 − 0.335x + 0.143x² ✓; m_e = 0.063 + 0.083x (differs from TOML default; see issue 3).
- **CODATA 2018 Table XXXI.** e = 1.602 176 634e-19 (exact), h = 6.626 070 15e-34 (exact), ħ = 1.054 571 817… e-34, ε0 = 8.854 187 8128(13)e-12 → 1.3e-21 ✓, m_e = 9.109 383 7015(28)e-31 → 2.8e-40 ✓, μB = 9.274 010 0783(28)e-24 → 2.8e-33 ✓, k_B = 1.380 649e-23 ✓.
- **Tutuc, Melinte & Shayegan.** Abstract: density 0.8–6.5×10^10 cm^-2, enhancement factor 6 → 3, g* from 2.7 to 1.3, |g_b| = 0.44 (cited from their ref. 6), T = 25 mK/0.3 K ✓.
- **Yu & Cardona.** Si → DX above ~25% Al (Chapter 4, p. 170 extraction) ✓. Appendix: DX discovered with Te for x ≥ 0.22, thermal ionisation energy rising from ~5 meV to ~0.1 eV ✓. Page numbers not verified.
- **Morf et al.** The image-charge/heterostructure discussion exists in the local text (jump in m* and ε at the interface); not read in detail.
- **Oestreich et al., PRB 53, 7911 (fetched, not in `refs/`).** "−0.44 at 4 K to −0.30 at 280 K" and "−0.44 → −0.33" density trend ✓; no error bar and no "±0.02" in the abstract.
- **Recomputation at B = 10 T** (CODATA 2018 e, ħ, ε0, m_e, μB; m* = 0.067 m_e, ε_s = 12.6, g* = −0.44): ℓ_B = 8.113 nm; E_C = 14.086 meV; ħω_c = 17.279 meV; E_Z = 0.2547 meV; κ = 0.8152; E_Z/E_C = 0.01808. All four numbers quoted in the node (0.815, 0.0181, 14.086 meV, 17.279 meV) reproduce. Sensitivity of κ to ε_s: 12.35 → 0.8317; 12.9 → 0.7963; 13.18 → 0.7794; ε_s ± 0.5 (12.1, 13.1) → 0.849, 0.784.
- **Sign convention.** The dictionary's Zeeman term ½ g* μ_B B σ_z with g* < 0 and E_Z = |g*| μ_B B is consistent with g* = −0.44 in the TOML (½ g* μ_B B = −0.127 meV per spin at 10 T). The TOML `conditions` say "g sign follows conduction-band convention", which matches. The sign is not independently measured by the cited source (see issue 2).
- **Scope.** The node says it collects inputs and does not fit them to a trace: nothing from `ground-truth/` feeds the file. I did not edit anything outside `reviews/gt-materials.md`.


# Review of gt-materials — round 2
Reviewer: Claude Sonnet 5.5
Verdict: ACCEPT

All four round-1 provenance issues are resolved. The constants that drive the pipeline (m*, ε_s, g*) now each rest on a
local file that contains the number it is cited for, and the 10 T scales recompute. Only minor issues remain.

## Major issues
None remaining.
1. ε_s default — resolved. The default is now Strzalkowski, Joshi & Crowell 12.35 ± 0.09, cited to
   `refs/strzalkowski-1976-gaas-dielectric/abstract.txt`. That file does contain "12.35 +/- 0.09" and the 100–300 K
   range. Johnson 12.6 ± 0.5 is `default = false`, listed under `literature_alternatives` as "source not available
   locally", and the node text says it is unverified.
2. g* — resolved. Oestreich and the unsourced ±0.02 are gone. The TOML says "no statistical uncertainty stated" and
   cites the two local sources, which contain the numbers: Yugova `g(GaAs)= −0.445` (source.txt l. 243) and Tutuc
   `|g_b| = 0.44` (l. 51, 261).
3. AlGaAs mass — resolved. The TOML now credits Vurgaftman (0 K, GaAs 0.067 and AlAs 0.15 m_0, zero bowing) and puts
   Ioffe's 0.063 + 0.083x in `literature_alternatives`. Zero bowing is consistent with Table XII, which lists only
   nonzero bowing parameters, and its entries cover E_g and Δ_so but no mass. AlAs 0.15 m_0 is at source.txt l. 797.
4. Hu — resolved by withdrawal. `gaAs_2d_high_field_polaron` has `value = "not assigned; source not available
   locally"`, no α range, and says the local file is a bot-check page. I confirmed the file is still a bot-check page
   (385 characters of visible text). No claim now rests on it.

## Minor issues and nits
- **ε_s = 12.35 is an abstract-only value, and the labelling is adequate but not perfect.**
  - Labelling: it appears in `conditions` ("abstract-only source"), in `location`, in the comment, in the node's
    Unresolved list and in the results table. It is correctly described as a linear extrapolation to 0 K from 100–300 K
    data, and not a direct cryogenic measurement.
  - Provenance of the local record: `abstract.txt` is a paraphrase ("the accessible abstract returned by scholarly
    indexing"), not a verbatim copy. I checked it independently against the scilit abstract of the paper (via web
    search): "12.35 ± 0.09 … 10.31 ± 0.08 … 8.80 ± 0.07 for GaAs, CdTe, ZnSe", "from 100 to 300 °K … vary linearly".
    The record is faithful. The same search returned a far-IR study quoting "12.8 ± 0.5 at 300 K and 12.6 ± 0.5 at 8 K",
    which matches the Johnson alternative in magnitude. I did not trace that to Johnson itself.
  - Suggested wording: put "a ≈2% shift relative to the unverified 12.6" next to the selected κ. The node does state
    +2.0% for the change from 12.6 and about +0%/−6% for the alternatives. κ uncertainty from the quoted ±0.09 alone is
    only 0.7%, so quote κ with the 2–6% systematic spread, not with the ±0.09.
- **`refs/README.md` is stale.** The `snelling-1991-qw-gfactor` row still reads "Snelling et al. (1991)" for what is
  Yugova et al., arXiv:physics/0610216. The `hu-1996` row does not say the file is a bot-check page. There is no Johnson
  row. The node text explains the folder name, but the index should be fixed by the orchestrator. I did not edit it.
- **`refs/hu-1996-resonant-polaron/abstract.html` and `johnson-pubmed.html` are still in `refs/`.** Their names suggest
  abstracts that they are not. Rename them or add a "not a source" line to the index.
- **Mass: bare versus polaron.** The unsupported converted polaron range is removed, as I asked. `gaAs_nonresonant_polaron_mass`
  is now "not assigned" with the source's qualitative 1–2% statement. The 1–2% (and therefore up to ~1–2% in κ) ambiguity
  in whether 0.067 is bare or polaron is not a numbered hypothesis. The th-model node should carry it.
- **Page-location nits from round 1 are unchanged or only partly fixed.** I did not recheck them in detail. The Adachi
  R8/R9 and R3/R4 placements and the CODATA -45/-46 pagination still look slightly loose. None affects a number.
- **`algaas_conduction_band_mass` location** gives "journal pp. 5838-5839" for Sec. IV.A.1 and the AlAs discussion. The
  AlAs 0.15 m_0 statement appears in the AlAs-parameter text that I located by content but did not map to a printed page.
- **CBO domain is now machine-readable** (`x_max = 0.38`). Good. It is still `default = true` for a formula that mixes a
  300 K direct-gap model with a 0 K partition ratio. This is stated in `temperature` and is acceptable for a baseline.
- **"Checked" text in the node** says Johnson and Hu are "access walls", which is accurate. The TOML header on the Strzalkowski
  default correctly says the Johnson record "is not used as default".

## Checked
- **TOML.** `tomllib` parses it. There are 32 `[constants.*]` tables and all have value, unit, uncertainty, conditions,
  temperature, source, location and default. The default-true entries are m*, ε_s, g*, E_g and CBO items, lattice constants and
  the seven fundamental constants. Default entries that carry caveats (ε_s, CBO) flag them in `conditions`, `temperature` or
  comments.
- **ε_s.** `abstract.txt` read in full. It contains 12.35 ± 0.09 and the 100–300 K data, and says "This is not a full-text
  copy". Independent web check against the scilit abstract confirmed the numbers. `johnson-pubmed.html` is a 5.6 kB cookie
  wall with no "12.6" (grep count 0). It is not cited as evidence.
- **g*.** grep of `refs/snelling-1991-qw-gfactor/source.txt` finds g(GaAs) = −0.445 (l. 243), "−0.44 in GaAs" (l. 42) and
  g∥(E) ≈ 0.445 + 3.38(E−1.519) − 2.21(E−1.519)². grep of `refs/tutuc-2002-spin-polarization/source.txt` finds |g_b| = 0.44
  (l. 51, 261). No ±0.02 remains anywhere. The sign convention matches the dictionary Zeeman term, as in round 1.
- **AlGaAs mass.** `refs/ioffe-nsm-algaas/basic.html` line 55 reads "0.063+0.083x m_o (x<0.45)", which now sits correctly in the
  alternatives. Vurgaftman source.txt l. 797 (AlAs 0.15 m_0) and Table XII (no mass bowing) reproduce 0.067 + 0.083x.
- **Ioffe values.** `basic.html` still has ε_s 12.90 − 2.84x and ε∞ 10.89 − 2.73x, as quoted.
- **Hu.** `abstract.html` is 173 kB of markup with 385 characters of visible text and is a bot-check page. The TOML and the node
  no longer attribute a numerical claim to it.
- **10 T recomputation** (CODATA 2018 e, h → ħ = h/2π, ε0, m_e, μB; m* = 0.067 m_e, ε_s = 12.35, |g*| = 0.44) with
  `bin/light -- .venv/bin/python`: ℓ_B = 8.1130 nm, E_C = 14.3715 meV, ħω_c = 17.2788 meV, E_Z = 0.25469 meV,
  κ = 0.83174, E_Z/E_C = 0.017722. All six numbers quoted in the node (8.113, 14.371, 17.279, 0.2547, 0.8317, 0.01772) reproduce.
  The stored ħ = 1.0545718176461565e-34 is exactly h/2π.
- **Scope.** Nothing from `ground-truth/` feeds the file. I edited only `reviews/gt-materials.md`. No commits.
