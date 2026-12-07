# Review of th-inhomogeneous-transport — round 1
Reviewer: Claude Sonnet 5.5
Verdict: ACCEPT        (no major issues; the minor issues below are fixed without another review)

Scope: `nodes/th-inhomogeneous-transport.tex`, `scratch/th-inhomogeneous-transport/check.py`, the
local copies of Dykhne 1971a/b, Dykhne–Ruzin 1994, Ruzin–Feng, Simon–Halperin, Pan et al., Hilke et
al. (Nature), Shimshoni–Auerbach, Chklovskii–Shklovskii–Glazman 1992 and Chklovskii–Matveev–
Shklovskii 1993, `dictionary.tex`, `NORTHSTAR.md`, the `dag.md` row.

## Major issues
None. Every proof step I re-derived is correct, every approximation is a named hypothesis, and the
claims that cannot be proved are labelled as conditional. Two points that came close to the
threshold are recorded as minor issues 1 and 2; they concern what the node is allowed to be called
downstream, not its mathematics.

## Minor issues and nits
1. **What §1 delivers vs. what `dag.md` says the node is for (weakening; label it).** The dag row
   promises "local-conductivity description *and when it follows*". The §1 statement
   (`|δj| ≤ S₀E₀(a/ξ_E + η)`) follows from the two IT2 inequalities alone: the proof (step ⟨1⟩1) is
   add-and-subtract plus the stated first-moment and zeroth-moment bounds, and IT1's patch-size
   inequalities are never used in it. So the statement is definitional: it restates IT2. It says
   nothing about when IT2 holds, and the node says so (IT1, IT2, QED step). The text is honest, but
   the heading "IT1–IT2 imply" over-credits IT1. Fix: say "IT2 implies", mark IT1–IT3 as *modelled*
   (not derived) in `dag.md` and the summary, and state that no bound on η or on the kernel's first
   moment is available for the interacting disordered model (long-range Coulomb response makes a
   finite first moment itself non-obvious). Downstream nodes (`tr-local`, `dis-screening`) should
   cite the local-σ description as a hypothesis.
2. **Edge-vs-bulk wording in §4.** The distinction is correct (see Checked, item 7), but the closing
   sentence "The intrinsic local dissipative coefficient is still r" can be misread. In the
   gradient-dominated strip the *macroscopic dissipation is not controlled by r*: the power
   dissipated per I² is `rL∫j_x²dy = (R_bottom+R_top)/2 = (|g|L/2)·coth(|g|W/2r)`. I checked this
   numerically: 0.10000908044 (power) vs 0.10000908040 (mean of the edge readings). So the strip has
   an apparent dissipative sheet resistivity ≈ |g|W/2 ≫ r, independent of r for |g|W ≫ r. This is
   the same r-insensitive (ω→0) behaviour that Simon–Halperin discuss, with the gradient playing the
   role of the disorder. Suggested sentence: "the edge reading is the Hall-voltage difference ΔP
   between the probes, fixed by geometry and sign of g; the bulk power dissipation is half of it and
   also does not scale with r; neither equals the SH α, which is C(δn_rms/n₀)(r/λ)^ω with a
   non-universal C." Also record that reversing B sends P→−P, so g→−g, and the edges interchange
   (this is the B-polarity asymmetry Pan et al. report).
3. **Simon–Halperin's own caveat is missing.** SH (p. 8–9) note that, using the Dykhne–Ruzin bound
   R_xx ≤ |ρ₁−ρ₂|/2 as an upper bound, reproducing the typical α ≈ 0.03 by large-scale density
   fluctuations needs δn/n ~ 6 %, "probably unreasonably large". IT9/(IT.7) give no size estimate
   for C or for α_bulk. Add the caveat to the IT9 remark: it matters for the NORTHSTAR (a predicted
   R_xx amplitude), and omitting it makes the law look more predictive than SH claim.
4. **Experimental status of the semicircle peak height.** Dykhne–Ruzin §IV (p. 2374) report that
   some measured peak heights agree with `|ρ₁−ρ₂|/2` and some are low by a factor 1.8–2.3 (and
   "35 % systematically lower" in one Corbino data set). The node's IT6 caveats are the right
   mathematical ones but the remark does not say that the universal peak is empirically hit-and-miss.
   One sentence with the D–R page reference would do.
5. **SH sign slip.** SH write `B dR_xy/dB = f′φ₀n₀/B`; with ν = φ₀n/B the sign is negative. The node
   uses absolute values and notes the minus sign (step ⟨1⟩3 of §4 and IT9), which is correct. Say
   explicitly that it is SH's slip, so nobody "fixes" the node back.
6. **Checks that test less than the surrounding text suggests.**
   (a) The strip check solves the 1D ODE `r j′ = −g j` by trapezoid and compares with its own closed
   form; it does not test the 2D claim that `j_y=0, j_x=j_x(y)` solves the Hall-bar equations. The
   claim is true (checked by hand, Checked item 6), but the text says the test "checks the strip
   solution". Reword, or add a 2D finite-difference solve of ∇·(σ∇φ)=0 on a finite strip with the
   exact profile imposed at the ends.
   (b) The "T(z_*)" duality check on the coated disk (1.6e-16) is largely algebraic: the matching
   linear system commutes with the Möbius map. The independent content is the finite-loss circle
   residual (≤7.5e-14, 241 compositions) and the checkerboard. Fine, but say which is which.
   (c) The Taylor check uses a symmetric difference (error O(s²)), whereas IT7/step ⟨1⟩3 bound a
   one-sided remainder; the observed `coefficient/s − 1 = −1.1e-5` at s=0.005 is the symmetric-
   difference error, not the bound in the proof. Harmless; say so.
   (d) The code's tolerance for the random network is |mean−3| < 0.02, much looser than the reported
   0.0045; the reported 3.0054 ± 0.0045 is 1.2σ from 3, i.e. consistent, and the "0.18 % discrepancy
   includes finite size" sentence should say it is not statistically significant.
   (e) The checkerboard error falls ×3.0, ×3.0 per halving (rate ≈ h^1.6, not h²), as expected for
   Q1 elements at checkerboard corners; "within 2.1e-4" is correct but state the observed rate.
7. **Add the closed form for the finite-loss peak.** For s₁=s₂=ε the semicircle in ρ has endpoints
   −1/u, −1/v with `uv = H₁H₂ − ε²`, so `max ρ_xx = R/|H₁H₂−ε²|`, `R² = ((H₁−H₂)/2)²+ε²`. This gives
   1.0007501238, 1.0000075000, 1.0000000750 for ε = 10⁻², 10⁻³, 10⁻⁴ (my script), matching
   `check.py` to all printed digits. The reported "1.000000075 vs 1" is therefore the predicted
   finite-loss excess `≈ ε²·0.75`, not a discrepancy; the node should say so.
8. **IT7/IT9 linearisation.** The nonlinear remainder is controlled in rms against λ, but the
   relevant comparison in the r ≪ λ regime is against the dynamics at scale r. Because the leading
   term is monotone in δn, level sets of P coincide with level sets of δn, which argues the
   percolation topology is unchanged; the node does not make this argument and does not need to,
   but "to the accuracy of the linearization" is not quantified. Already flagged as having no
   uniform remainder estimate; leave as is.
9. **Citations.** Chklovskii–Shklovskii–Glazman 1992 is a scanned PDF with no text layer; I confirmed
   Eqs. (25)–(27) on p. 4030 by eye but not Fig. 1. Dykhne–Ruzin Eqs. (15)–(16) and (22)–(23) are
   garbled in the text extraction; I checked the structure against my own derivation (below). The
   `dag.md` row still says "open (worker running)"; the orchestrator should update status.
10. The `\nodehead` status says `draft`; fine for an accepted-pending-fixes node, but the
    orchestrator sets `accepted` only after the fixes above.

## Checked
Commands were run under `bin/light --` with one BLAS thread. Scripts: `scratch/review-th-inhomogeneous-transport/rev_check.py`.

1. **Reproduction of every reported number.** `.venv/bin/python scratch/th-inhomogeneous-transport/check.py`
   passes all its assertions and prints: bond mean 3.005408531, SE 0.004533139; checkerboard errors
   1.90e-3, 6.27e-4, 2.06e-4 and pair (1.03278768, −0.73312709) at 64²; equal-area disk 3.857142857
   (= 27/7); disk duality residual 1.57e-16; finite-loss residuals 1.4e-15, 6.74e-15, 7.54e-14; ρ_xx
   peaks 1.000750124, 1.000007500, 1.000000075; insulator disk ρ_xy 2.99996615 / 2.99999966 with
   ρ_xx 1.51127 / 1.50113; strip readings 0.200009080 / 9.07964e-6 vs exact 9.08040e-6; gradient
   coefficients 0.019996378, 0.009999547, 0.004999943. All agree with the node text. The "0.00499994"
   figure for a 0.5 % contrast is `contrast / |B∂_B f|` for the curved step, i.e. the coefficient
   α_edge = Δn/n₀ = 0.005 to 1.1e-5 relative.
2. **Dykhne duality, algebra (by hand and numerically).** With J(v)=(v_y,−v_x), J ↔ −i on v_x+iv_y,
   the transformation (IT.3) gives `z′ = (Az+D)/(C−Fz)` and `Im z′ = (AC+DF)Im z/|C−Fz|²`: correct.
   The tensor `s·1+HJ` acts as `−i z` with z = H+is: correct, matches the dictionary
   (σ_xy = H, σ_yx = −H). `div(JE)=curl E`, `curl(Jj)=−div j`: correct, so the primed fields obey
   the same interface conditions. For random (s₁,s₂,H₁,H₂) the map `T(z)=H₀−Q/(z−H₀)` swaps z₁,z₂ to
   2.5e-16, has fixed point `H₀+i√Q`, and (IT.2) lies on the finite-loss circle (residual ≤ 1.8e-15,
   five random draws). The determinant is `Q>0`, as stated.
3. **Statistical-symmetry hypothesis (IT5).** Dykhne 1971a (Eqs. 1–9) requires the two phases to be
   "statistically equivalent (in particular equal areas)"; Dykhne 1971b p. 349 requires the same for
   the exchanged arrangement "with the exception of the unimportant change in the sign of the
   magnetic field". The node's IT5 (invariance under 1↔2 followed by a translation or *proper*
   rotation) is the correct, slightly sharper form: a reflection would flip the Hall sign and is
   rightly excluded. The node does not claim that a 1:1 area ratio suffices; the coated-disk case
   (equal area, 27/7 ≠ 3, matches Hashin `s₂[(s₁+s₂)+p(s₁−s₂)]/[(s₁+s₂)−p(s₁−s₂)]` = 9·6/14) shows it
   does not. The periodic-stripes remark is correct (arithmetic/harmonic means, anisotropic, so
   outside IT4).
4. **Semicircle conditions (IT4+IT6).** The circle through z₁, z₂ centred on the real axis has the
   stated `c`, `R`; `T(z)=G(z−u)/(v−z)` has determinant `2GR>0` and `Re T = G[R²−(H−c)²−s²]/|v−z|²`,
   so both phases map to positive scalars; symmetry of the bilinear response plus quarter-turn
   isotropy makes the transformed effective tensor scalar, hence `Re T(z_*)=0`: the circle holds at
   every composition and needs no equal-fraction symmetry. This agrees with the structure of
   Dykhne–Ruzin Eqs. (8)–(16) and Ruzin–Feng Eqs. (3)–(6) (their theorem: semicircle ⇔ ⟨j₁⟩⊥⟨j₂⟩).
   The limit `s_i/|H₁−H₂|→0` gives centre `(H₁+H₂)/2` and radius `|H₁−H₂|/2`. The inversion
   `z_ρ = ρ_xy+iρ_xx = −1/z` is consistent with the dictionary (checked from
   `σ_xx = ρ_xx/|ρ|², σ_xy = −ρ_xy/|ρ|²`) and maps the arc to (IT.5) with endpoints `P_i = −1/H_i`. Peak
   `|P₁−P₂|/2`: attained only under the extra continuity condition, which the node states. The
   `H₂=0` case gives `|z|²=H₁σ_xy`, so `ρ_xy=−1/H₁` and an unbounded ρ_xx along the arc, as stated; this
   is Hilke et al. Eq. (1) (σ_xx² + (σ_xy−e²/2h)² = (e²/2h)² for ρ_xy = h/e²) and Fig. 3 (positive
   σ_xy convention, as the node says). The conductivity apex at `k=1`: `s_* ∝ √k/(1+k)`, correct.
5. **Locality statement (§1).** Add-and-subtract argument is correct; it gives exactly the stated
   bound under IT2. The node says plainly it is conditional and gives no estimate of η or the kernel
   moment (see minor issue 1). Weak-form existence/uniqueness (coercivity of the symmetric part, zero
   quadratic form of the skew part, `∫∇v·σ∇φ = Σ v_kI_k` with `I_k = −∫j·n`) and the sign of the
   electrochemical voltage (`E = −∇φ`, electron charge −e) are consistent with the dictionary's
   sign convention (`ρ_xy = +B/ne` for charge −e, B>0, re-derived from the force balance).
6. **Strip (IT.6).** For `ρ = r+PJ` and `j=(j_x(y),0)`: `E_x = r j_x`, `E_y = −P j_x`; `curl E = 0`
   gives `r j_x′ = −g j_x`; I verified the resulting φ is single valued and compatible with insulating
   sides. Edge readings `gL/(1−e^{−gW/r})` and `×e^{−gW/r}`; their difference is exactly `gL`;
   `g→−g` interchanges edges; uniform limit `rL/W`. Power identity: see minor issue 2.
7. **Edge vs bulk for the derivative law: verdict.** Correct. The probe reading on the more
   resistive side equals the Hall difference `ΔP = |g|L = (Δn_∥/n₀)|B∂_B f|` when `|g|W ≫ r`, so
   `α_edge = Δn_∥/n₀` is fixed by geometry and the sign of g and is independent of r and of any
   correlation function; this is exactly Pan et al.'s `c = Δn/n` (0.5 % density difference, ΔR_xy of
   the Hall trace at two densities, Figs. 2–3 and the text, "R_xx is only a reflection of R_xy").
   The SH coefficient `α_bulk = C(δn_rms/n₀)(r/λ)^ω` is a different object: a bulk, statistically
   isotropic, percolation quantity defined by power dissipation (I re-derived `ρ*_xx|j̄|² = r⟨|j|²⟩`
   and the dependence on `t = r/λ` and the normalised law only). The node keeps them apart, converts
   edge readings to a sheet resistivity with `W/L`, and states the validity condition (current layer
   `r/|g|` resolved by IT1–IT2). The refinement in minor issue 2 stands: the same strip also carries
   an r-independent dissipation `≈ ΔP/2`.
8. **SH scaling numbers.** `ω = 1/(2+νD) = 1/(2+(4/3)(7/4)) = 3/13`; two scales give `(3/13)² = 9/169`;
   `Rxx ~ λ^{1−ω}ρ̃^ω` (SH Eq. 4); `α = Cμ/n₀` (SH after Eq. 4); the node's `α_bulk` follows from
   `λ = |ν₀f′|δn_rms/n₀ = |B∂_B f|δn_rms/n₀` algebraically. SH Eqs. (1)–(5) and the quoted refs [1],[2]
   (Chang–Tsui; Störmer et al., Rötger et al.) exist as cited.
9. **Citations existence.** Dykhne 1971a Eqs. (1)–(9) (zero field, `σ_eff = √(σ₁σ₂)`, Eq. 9);
   Dykhne 1971b Eqs. (3)–(5), (14), (22)–(23) and the opposite rotation `[n×·]`; Dykhne–Ruzin Eqs.
   (8)–(23) (transformation (8)–(11), semicircle (15)–(16), limits (17)–(18), resistivity circle
   (19)–(21), phase-exchange fixed point (22)–(23)); Ruzin–Feng Eqs. (1)–(8); Shimshoni–Auerbach
   Eqs. (4), (6)–(10) (same-filling puddles, antisymmetrised Hall resistance quantised); Chklovskii
   1993 Eq. (2) and Chklovskii 1992 Eqs. (25)–(27) (p. 4030) all present in the local copies.
10. **Other.** No code under `src/` or `test/` for this node (none required). `check.py` reads no
    `ground-truth/` or `data/`: all synthetic, so "check, never feed" holds. Dictionary proposals
    (φ, J and z with `z_ρ = −1/z`, σ_*, locality scales) are consistent with `dictionary.tex`; the
    sign statement for `z_ρ` was verified above.
