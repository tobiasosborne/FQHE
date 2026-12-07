# Review of th-cf-transport — round 1
Reviewer: Sonnet 5.5
Verdict: ACCEPT

The node's mathematical content is correct in every step I redid by hand and by script. Signs and
the plateau map agree with `dictionary.tex`. The hypotheses CF1–CF6 are honest about error. The
quoted 3.44 kΩ/□ is reproduced. What remains is minor: wording, notation, and one missing caveat
in the Statement. Nothing is a confident wrong claim.

## Major issues
None.

## Minor issues and nits
(to be fixed by the orchestrator or author without another review)

1. **Statement quotes the half-filling number without its caveat.** The Statement says
   "weak-scattering estimate ... ρ_xx/R_K ≃ 2(n_i/n)/(k_F d_s). Its control parameter is
   evaluated below." The control parameter is α = sqrt(n_i/2n), which is 1/√2 at the quoted
   n_i = n. That violates the α ≪ 1 of CF5, and ⟨1⟩4⟨2⟩4 says so. Evers et al. find σ_xx ≈ 1.0 (e²/h)k_F d
   there, against 0.5 (e²/h)k_F d in Born. So the 3.44 kΩ is a Born number that is uncontrolled at
   n_i = n, and the semiclassical value is about half of it, near 1.7 kΩ. The body says this, but the
   Statement and the sentence that quotes 3.44 kΩ should say "Born estimate, α = 1/√2, not small".
   Otherwise a reader of the Statement alone reads 3.44 kΩ as a prediction.
2. **CF1 wording.** "Projection to an electronic LL is controlled as κ → 0" is true as a statement
   about the *limit*. It could be read as "the CF construction is controlled". The next sentences
   deny that, so the content is honest. Suggest "the LL-projection error vanishes as κ → 0".
3. **Notation clash with the dictionary (risk, not an error).** `dictionary.tex` (Shift) uses p for
   the number of filled levels: Jain p/(2p+1), S = p+2, reverse-flux S = 2−p. This node uses p for
   attached flux pairs and N_L for levels. The node flags this under "Proposed dictionary
   entries". The orchestrator must rename in the dictionary when merging, because a mixed p is
   exactly how a wrong shift gets used. Per the dictionary note, the shift formulas themselves
   are not in this node and need no change.
4. **HLR phase sign not flagged.** ⟨1⟩1⟨2⟩1 says "This is HLR (2.3)–(2.11) in SI". HLR (2.3) has
   exp(+iφ̃∫arg ρ), whereas the node has exp(−2piΣθ). That is the same B-direction/charge convention
   flip the node does flag for (B11) and for Wang et al. Add "with the sign translated" there too.
   The result B* = B − 2pΦ0 n matches HLR (2.11).
5. **QED step.** Rule 4 asks that each justification name the earlier steps it uses. The QED
   justification ("Flux counting and the CS electric constraint...") should list ⟨1⟩1–⟨1⟩6 (at least
   ⟨1⟩1⟨2⟩2, ⟨1⟩2⟨2⟩3, ⟨1⟩6⟨2⟩4).
6. **Leading-log equivalence.** ⟨1⟩5⟨2⟩2 has −(3/2)(d/R_c*)² ln(ℓ/d). That is Mirlin et al. 1998 (4) exactly.
   Evers (41) has −3α²|ln α|(B/B0)² = −3|ln α|(d/R_c)², which agrees only to leading-log
   (ln(ℓ/d) = 2|ln α| − ln 2). Say "to logarithmic accuracy", since the node cites both as one result.
7. **Optional but useful for Route A.** In the node's convention E_CS = −2pR_K J j holds
   *locally* with an n-independent coefficient (b·u = 2pR_K j for any n(r)). The composition ρ =
   ρ_CF + 2pR_K J therefore holds for the *local* CF resistivity as well as for the effective bulk
   tensor, and curl E_CS = 2pR_K ∇·j = 0 at steady state. The node says only that the effective bulk
   tensor is not the average of local inverse conductivities, which is correct. A one-line remark that
   the CS part is exactly additive locally would help `th-inhomogeneous-transport` and `tr-local`.
8. **dag.md dependencies.** The dag row lists only `th-model`. The node uses `th-screening` (inputs),
   `th-no-plateau` (⟨1⟩6⟨2⟩4) and `cl-gaps` (the gap mass). Update the row, or state these as soft
   dependencies.
9. **Citations: wording only.** Du et al. (1), Fig. 2: "rises by 40%" is quoted correctly (abstract and
   Fig. 2 text). Simon–Halperin (76) and HLR (6.37)–(6.38) exist and say what the node uses them for. I
   did not re-derive the Kohn-pole statement from SH.

## Checked (what I verified and how)

**Sign bookkeeping, redone from `dictionary.tex` (charge −e, B = B ẑ > 0, ρ_xy = +B/(ne)).**
- Drude: with E = −u×B and j = −e n u, I get ρ_xy = +B/(ne). ✓.
- Gauge phase: ψ_e = e^{iφ}ψ_CF with φ = −2pΣθ gives eA_CS = ħ∇φ = −2pħΣ∇θ. A counterclockwise loop
  encloses −2pΦ0 per other particle, so b_CS = −2pΦ0 n and B* = B − 2pΦ0 n. ✓
- E_CS from the moving-flux argument: E_CS = −u×b ẑ with u = −j/(ne) gives E_CS = −2pR_K J j, using
  Φ0/e = R_K and J j = (j_y, −j_x). I also checked it against the conserved flux 3-current
  (b, E_y, −E_x) = 2pR_K(−en, j_x, j_y). ✓
- Composition: E = ρ_CF j − E_CS, so ρ = ρ_CF + 2pR_K J. In the clean Drude limit
  B*/(ne) + 2pR_K = B/(ne) holds for both signs of B* (script, p = 1, 2, B = 8…25 T, n = 1.5×10¹⁵ m⁻²). ✓
- Plateau map: σ_CF = −(C/R_K)J gives ρ_CF = R_K J/C (J² = −I) and ρ_xy = (2p + 1/C)R_K. By script
  (inverse with 10⁻⁹ regulator): (p,C) = (1,1) → 1/3, (1,2) → 2/5, (1,−2) → 2/3, (1,3) → 3/7, (1,−3) → 3/5,
  (2,1) → 1/5, (2,−1) → 1/3, (2,2) → 2/9; ρ_xx → 0 in each case. So C = +2 → 2/5 and C = −2 → 2/3, as claimed. ✓
- Reverse-flux filling: ν = |ν*|/(2p|ν*| + s) with s = sgn B*; N_L = 2, p = 1, s = −1 gives 2/3. ✓
  The LLL coordinate is holomorphic in w = x − iy for these conventions, from (π_x − iπ_y)ψ = 0 with
  [π_x,π_y] = −iħeB, and the Jastrow phase (z̄/|z|)^{2p} is the pure-phase part of Π(w_i − w_j)^{2p}. ✓
  Jain (8)–(10) says what the node uses it for. ✓
- Inversion with finite σ_xx: ρ_xx = a/(a²+b²) and ρ_xy = 2pR_K − b/(a²+b²). ✓
- PH claim in ⟨1⟩4⟨2⟩1: σ^e_xy = −1/(2R_K) ⇔ σ_CF,xy = +1/(2R_K), independent of σ_CF,xx. I derived this
  algebraically (it reduces to D(1 − 2R_K b) = 0) and confirmed it numerically for σ_xx R_K = 0.3, 1, 5. ✓
  Wang et al. have −1/4π with opposite sign convention (their (8), (16), (18)–(19)). ✓

**Spectra and units (⟨1⟩3).**
- S_bb = (2pΦ0)² S_nn has units T² m² ✓. δA = −i(ẑ×q)b/q² satisfies ẑ·(iq×δA) = b ✓.
- Closure: b = (2p m/(eħ))U follows from δn = −(m/2πħ²)U and Φ0/ħ = 2π/e; units
  kg·J/(C·J·s) = T. ✓
  Wang (20), (24) is the same relation (in their charge convention). ✓
- b_rms² = (2Φ0)² n_i/(8πd²). Radial transform gives ⟨b(r)b(0)⟩/b_rms² = (1 + r²/4d²)^{-3/2}. I checked
  this numerically at r/d = 0.3, 1, 3 to 7 digits. Mirlin 1999 (3) is the same in Gaussian units, and
  Mirlin 1998 gives B0 = k_F/(√2 d) with F = (1+r²/4d²)^{-3/2}. ✓
- HLR (5.1)–(5.4): ρ(q) ≈ e^{−qd}. ✓

**HLR (5.7)–(5.11) and the 3.44 kΩ number.**
- I read the PDF pages (7321–7322). (5.5): M = 2πφ̃ e^{−qd}k_F/(m* iq). (5.7): 1/τ = (n_imp/m*)πφ̃²/(k_F d).
  (5.10): ρ_xx = (n_imp/n)πφ̃²/(k_F d e²). (5.11): ρ_xx = (1/(k_F d))(4πħ/e²) = 2R_K/(k_F d) for
  n_i = n, φ̃ = 2. The node's (cftr:half) reproduces all of these. ✓
- The node's rate 1/τ = 4πħ n_i/(m k_F d) matches HLR with ħ restored. The mass cancels in
  ρ_xx/R_K = 2/(k_Fℓ) = 2n_i/(n k_F d). ✓
- Numbers (`bin/light`, `scratch/review-th-cf-transport/check.py`): R_K = 25 812.807 Ω; 2/15 R_K =
  **3441.7 Ω = 3.44 kΩ**. ✓ HLR itself says "of order 3000 Ω/square" and the Willett value is about
  1000 Ω/□, as the node states.
- Independent check of the *rate*: full golden-rule integral over the exact angle θ, with exact
  vertex (k+k')·(ẑ×q)/q² · 2Φ0 e^{−qd} and the (1 − cos θ) weight, at k_F d = 15. It gives 1/τ = 1.4472×10¹²
  s⁻¹ against the node's closed form 1.4476×10¹² s⁻¹, ratio 0.99972, so ρ_xx/R_K = 0.13330 against 0.13333. ✓
- Scalar/vector ratio in the rate (scalar closure, exact angles): 5.1×10⁻³, 5.6×10⁻⁴, 6.2×10⁻⁵ at
  k_F d = 5, 15, 45. That is ≈ 0.125/(k_F d)², so the "relative order (k_F d_s)^{-2}" claim holds
  (`scratch/review-th-cf-transport/scalar.py`). ✓
- α = e b_rms d/(ħk_F) = sqrt(n_i/2n) (script gives 0.70711 at n_i = n). ✓ The identity ⟨k_Fℓ⟩ = (n/n_i)k_F d
  and σ_CF,xx = (e²/h)k_Fℓ/2 give Born (e²/2h)k_F d at n_i = n, as the node says.

**Evers et al. (`refs/evers-1999-random-field-cond-mat-9901070/paper.txt`), read myself.**
- (2): σ_xx = (e²/h)k_F d/(4α²) for α ≪ 1. (16): σ_xx ∼ (e²/h)k_F d/(α^{1/2}L), α ≳ 1. (17): σ_μν = e²ρ_F∫dt⟨v_μ(0)v_ν(t)⟩. ✓
- Text after Fig. 7: "At α = 1/√2 (the value relevant to the CF problem at n = n_i ...) we find
  σ_xx ≃ 1.0(e²/h)k_F d, which is a factor of ∼ 2 larger than the Born approximation value." ✓
- (41): Δρ/ρ = −3α²|ln α|(B/B0)² for B ≪ αB0 (ω_cτ ≪ 1). (35)–(36): adiabatic exponents, Figs. 8–9 shapes. ✓
- Index order: the node writes v_i(t)v_j(0) and says the order is fixed by the Drude check. I verified that
  with θ̇ = +ω (charge −e, B* > 0, counterclockwise) this gives σ_xy = −(ne²τ/m)ωτ/(1+ω²τ²),
  matching σ_D = (ne²τ/m)(I − ω_*τ J)/(1+(ω_*τ)²) and σ_xy < 0 for B* > 0. ✓

**Mirlin, Polyakov, Wölfle 1998 (PDF p. 2) and Mirlin et al. 1999.**
- 1998 (4): Δρ_xx/ρ_xx = −(3/2)(d²/R_c²)ln(l/d). ✓ It is the node's formula.
- 1999 (1) Drude: ρ_xx independent of B ✓. (3): spectrum (2hc/e)² n_i e^{−2qd} ✓. (5): rate ✓.
- (19)–(21): Δρ/ρ0 = (B̄/B0)² for B̄ ≪ B0, with ω_cτ ≫ 1 ⇔ B̄ ≫ 2αB0. (21): ρ/ρ0 = 1/2 + √(1/4 + (B̄/B0)²),
  maximum at B̄/B0 ∼ α^{−1/3}, then adiabatic fall-off. ✓ The node's validity windows match.

**Other references.**
- HLR (B8)–(B11), (B13): ρ = ρ̄ + ρ_cs with ρ_cs = (2πħφ̃/e²)[[0,−1],[1,0]] and ρ_yx = −ρ_xy = 2πħφ̃/e². This is opposite in sign
  to the dictionary's, exactly as the node says. The structure ρ = ρ̄ + ρ_cs with ρ̄ the response to the total field (K̄
  irreducible with respect to both C⁻¹ and V) is as described. ✓
- HLR (2.12): k_F = (4πn)^{1/2} = 1/ℓ0. ✓ (6.37)–(6.38): E_k ∝ (k−k_F)ln|k−k_F|, the log mass divergence. ✓ (4.1), (4.9): scaling E_g ∼ C e²/(εℓ0) × h(ν)(2ν)^{1/2}. ✓
- Kalmeyer–Zhang (2): ρ_xx(B) = ρ̃_xx(δB), ρ_xy(B) = θ/n + ρ̃_xy(δB), a shift of the CS fermion
  resistivity. The node claims only that it "also gives the dc resistivity shift". ✓
- Wang et al.: (8), (13), (16)–(24) are the Landau-parameter and PH-symmetry statements the node cites. ✓

**Hypotheses.** CF1–CF6 are each named and numbered, with what is known about their error (several state "no
uniform error bound"). The labels "controlled" and "uncontrolled" are honest. The one place the Statement could
mislead is minor issue 1. Nothing in the proof relies on an unnamed approximation: the Born/small-angle rate is
CF5, the screening and spectra are CF3/CF4, the saddle Hamiltonian is CF2/CF3, and the spectral-width estimate is
CF6. The composition ρ = ρ_CF + ρ_CS is exact given the definition of σ_CF as the response to the total field, and
the node says so.

**Not checked.** The Kohn-pole statement from Simon–Halperin 1993 (76) beyond its existence. The 1994 PRL
Simon–Halperin law (1), which the node uses only as "a separate mechanism". The N-th band width Γ_N formula
(⟨1⟩6⟨2⟩3), which I checked only for dimension and the first-order expansion and not against a numerical
spectrum; its validity window is stated by the node and it is for tr-kubo to test it.
