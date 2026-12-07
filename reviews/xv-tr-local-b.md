# Review of xv-tr-local-b — round 1
Reviewer: Claude Opus 5.5
Verdict: FIX NEEDED

The solver is sound and the physics checks are good. The weak form, the Hall term, the contact
model, the read-out signs and the reciprocity argument are all correct. I reproduced the key
numbers with my own potential-based FEM (independent formulation, different mesh). One claim in
the cross-validation table is wrong: the metal-contact bar comparison does not compare like with
like. A related number in `xv.md` is easy to misread. Both are cheap to fix. Everything else is
minor.

## Major issues

1. **Metal-contact Hall-bar comparison: the probe positions differ, so the "FEM mesh bias
   −1.61e−6 R_K" is wrong.** (`nodes/xv-tr-local-b.md`, cross-validation table, row
   "Homogeneous bar…"; `src/xv-tr-local-b/compare.py::metal_bar`; `comparison.csv` rows
   `homogeneous_bar,…,metal_contacts`.)
   `metal_bar(…, points=(4, 6))` returns `voltage_drop(top(x1), x1)`, which reads the Hall
   voltage at **x = 4**. The tr-local reference `finitecontact_Rxy_RK = 0.7071066455073`
   (`src/tr-local/run_benchmarks.jl` l. 66: `rendell_girvin_equipotential_exact(…, 0.5*(x1+x2))`)
   is the finite-contact value at the **midpoint, x = 5**. On a 10 × 1 bar with shorting
   contacts, moving the probe one width closer to a contact changes R_xy by about 1.4e−6 R_K. That
   accounts for almost all of the reported −1.61e−6:
   - My primal P1 FEM (`scratch/review-xv-tr-local-b/bar10.py`, β = 1, length 10) at n = 10, 20, 40
     cells per width: R_xy(x=4) − R_fc(x=5) = −1.561e−6, −1.466e−6, −1.444e−6 (converged, so this
     is a continuum effect). R_xy(x=5) − R_fc(x=5) = −1.4e−8, −3.4e−9, −8.2e−10.
   - The node's own solver with the Hall probe at x = 5 (`metal_bar(100,10,10,f,(5,7))`) gives
     0.707106626452 (−1.9e−8 from the reference) at 100×10 and 0.707106644327 (−1.2e−9) at 400×40.

   The FEM discretisation bias at 100×10 is about 2e−8 R_K, the same size as tr-local's 1.49e−8.
   It is not 1.6e−6. The β = 10 row (−4.18e−7) has the same defect. The `metal_contacts` rows
   compared against the tr-local `dual_eq` error intervals also put an x = 4 reading next to a
   midpoint reading.
   *Fix:* read the Hall voltage at the midpoint (x = 5) in `compare.py`, regenerate
   `comparison.csv`, and correct the table text. Then state the result as agreement with the
   Rendell–Girvin finite-contact value to about 2e−8 at 100×10.

   The same confusion affects the headline "homogeneous bar within 2.1e−6 R_K of the bulk
   formula" (node table row 1, copied into `xv.md`). The −2.06e−6 is **not solver error**. It is
   the physical finite-length shorting correction of the length-8 bar, read 4W from each contact.
   It does not change with the mesh (Ny = 12 → 96: −2.24e−6 → −2.06e−6). My primal FEM gives the
   same −2.06e−6 at length 8 (0.79999794038 at n = 48) and less than 1e−11 at length 16. The node
   says "against bulk", which is literally true. But it presents the number as the accuracy of
   the check, and `xv.md` repeats it as such. *Fix:* label it the finite-length end correction,
   add the length-16 (or Rendell–Girvin) comparison, and ask the orchestrator to update the
   `xv.md` wording.

## Minor issues and nits

2. **Reciprocity to 6e−15 is an algebraic identity, not an accuracy check.** The node states this
   correctly (§Stream-function weak form, step 3): K(−B) = K(B)ᵀ holds exactly, and the reaction
   pairing then gives R_AB,CD(B) = R_CD,AB(−B) at any mesh. The check is useful because it tests
   sign handling and the read-out pairing. Downstream summaries (`xv.md`) should not quote it as
   precision.
3. **The synthetic-square Hall value is quoted to 9 digits** (2.98473442 R_K). The change from
   N = 128 to N = 256 is 4.8e−4 R_K, and convergence is about O(h) because of the contact
   stabilisation and the singular contact endpoints. Quote it as 2.9847 ± ~5e−4 R_K (mesh), or
   add N = 512 / a Richardson estimate.
4. **The pixel-map comparison is like for like, but say what each row tests.** I confirmed the
   field is identical in both codes: same orientation, row ↔ x as in the dis-screening sidecar
   `layout`. P1 on the aligned pixel mesh agrees with tr-local's *central* primal to 3e−14. As the
   node itself explains, it is then the same discrete scheme, so that row is a code-consistency
   check, not an independent route. The independent comparison is against SG (Δρ_xx = −1.62e−4
   primal and −1.70e−4 dual; Δρ_xy ≤ 5.2e−5). Neither code is converged on the pixel field at
   N = 256. My run of the node's solver on the same pixel field at N = 512 (each pixel split 2×2)
   gives ρ_xx = 0.5294287, ρ_xy = 2.9796232 R_K, which moves toward SG (Δρ_xx vs SG primal
   −9.7e−5). So the 1.7e−4 is discretisation error at map resolution that shrinks under
   refinement. Add the N = 512 row and say that. The bilinear-versus-pixel representation
   difference (3.4e−4 in ρ_xx) is larger than the inter-code difference, and the node correctly
   flags it.
5. **Low-loss failures: stated honestly, and no claim depends on them, but the code needs a
   guard.** The sharp chessboard at s = 1e−8 (direct P1 s* = 4.51e5 G₀ against 1/3; Möbius route
   (0.189, −0.391) against (0.334, −0.667) at loss 0.02) is reported in both the table and
   Unresolved. No other claim uses that regime. The plateau checks use constant P (homogeneous,
   or r varying smoothly), and the screening map has s ≥ 0.05 G₀. However, the uniform-mesh gradient bar at
   gW/r = 50000 also fails silently by O(1) (3.41 against 0.10 R_K). Route A plateau maps (σ_xx →
   0 with ν gradients) sit exactly in this regime. Recommend a cheap run-time diagnostic, for
   example the cell Péclet-like ratio h|∇P|/r, or the stream maximum-principle overshoot the node
   already measures, that warns when the mesh does not resolve r/|∇P|. The node does not claim to
   know the cause of the direct-P1 4.5e5 result. `xv.md`'s phrase "cause understood (sub-grid
   corner mixing)" is stronger than anything the node shows, and the orchestrator should soften
   it.
6. **Finite-contact conformal reference: what is independently confirmed.** The "orders 24 and 48
   agree to 4e−15" is quadrature stability, not correctness of the construction. My independent
   primal FEM, corner arms 0.04:
   - H = 0, N = 50/100/200 gives 0.22078988, 0.22067193, 0.22064266. The convergence is clean h²,
     and Richardson gives 0.2206329 against the reference 0.22063319 (about 3e−8).
   - s = 0.5, H = −1: N = 100/200/400 gives 0.79805711, 0.79799656, 0.79799933. Two tensor-graded
     meshes give 0.79802642 and 0.79800020. The reference is 0.79802560.

   So the Hall finite-contact reference is confirmed to about 3e−5 R_K, against a 1.97e−3 contact
   correction. Both FEMs converge slowly because of the r^(−0.85) hot-spot singularity, which is
   consistent with the node's exponents −1/2 ± θ/π. That is adequate for the 1.5e−4 test
   tolerance. A sentence saying the Hall reference is FEM-confirmed only to about 3e−5 would be
   accurate.
7. **The contact upwinding** adds h·max(0, |P|/2 − r)·∫∂_t v ∂_t ψ on contacts. This perturbs the
   equipotential condition at O(h|P|), uniformly as r → 0. It is symmetric and even in B, so
   reciprocity survives. Its error is measured only for homogeneous or constant-P cases (and
   implicitly via the mesh series on the screening map). Say this in the node so a reader does
   not assume it vanishes at fixed mesh.
8. Nit: the Statement calls the contacts "IT3 ideal current and floating voltage electrodes". IT3
   in `th-inhomogeneous-transport.tex` is the boundary hypothesis, so this is fine. Cite it as
   "hypothesis IT3", because "IT.3" is the Möbius equation.

## Checked

- **Tests.** `bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -p no:cacheprovider -q test/xv-tr-local-b`
  passed all 8 tests in 3.96 s. The tests check physics: the dictionary Hall-bar values, the
  van der Pauw point-contact identity e^{−πR_1/r} + e^{−πR_2/r} = 1, the conformal finite-contact
  reference, IT.2 (Dykhne and Dykhne–Ruzin), IT.4 (semicircle), IT.6, discrete Onsager, and
  stream bounds. No ground-truth or literature value feeds a result. `compare.py` reads tr-local
  outputs only for comparison.
- **Weak form.** With j = J∇ψ, J(v) = (v_y, −v_x) and ρ = r𝟙 + PJ, I checked that J∇φ = ρ∇ψ
  (ρJ = rJ − P, so −JρJ = ρ). Hence div(ρ∇ψ) = 0. Natural boundary condition n·ρ∇ψ = ∂_tφ = 0
  on contacts (equipotential); Dirichlet ψ = const on insulators. In `_assemble`, the local Hall
  block is ∇v·J∇u, which is antisymmetric. The constant Hall part is moved to the boundary as
  ∮v∂_tψ. For P1 this identity is exact, because J∇u·n = ∂_t u is continuous across element
  edges. The assembled ±H₀/2 off-diagonal boundary entries are correct, and the diagonal terms
  cancel around the closed loop. Under B → −B the stiffness matrix becomes its transpose: the
  stream conversion −H/(s²+H²) is odd, the loss and the upwind viscosity are even, and row
  equilibration does not change the solution. I re-derived the adjoint-reciprocity argument for
  the reaction read-out. `_coefficients` rejects s ≤ 0, so the solver is not run at σ_xx = 0, as
  stated.
- **Signs.** Bar: contacts (17,18) = left end with current in, (8,9) = right end. `voltage_drop(13,4)`
  = V(top, x=4) − V(bottom, x=4) = +0.79999794 for P = +0.8. This is upper minus lower with the
  current along +x, as the dictionary requires (R_xy = +ρ_xy, H < 0 at B > 0). Square: for current
  A→C (bottom-left to top-right) and ρ_xy > 0, E ∝ ρ_xy(1, −1), so V_D > V_B and R_AC,DB = +ρ_xy.
  The node's 0.8 and my primal FEM's +0.798 agree in sign.
- **Independent recomputation (my own primal P1 FEM).** Potential formulation with the full
  nonsymmetric σ, natural no-flux insulating edges, contacts as merged DOFs, single-diagonal mesh
  (`scratch/review-xv-tr-local-b/primal.py`, `graded.py`, `bar10.py`).
  - Bar, length 8, (r, P) = (0.3, 0.8), n = 48: R_xx = 0.60000000075, R_xy = 0.79999794038. Node
    at Ny = 96: 0.60000000075, 0.79999794145.
  - Length 16: 0.60000000000, 0.79999999999, which is the end-effect conclusion in issue 1.
  - Square: see issue 6.
- **IT.6 strip.** Re-derived independently. For ψ = ψ(y), div(ρ∇ψ) = gψ_y + rψ_yy = 0, so
  ψ_y ∝ e^{−gy/r}. This gives E_x = g e^{−gy/r}/(1−e^{−g/r}), so the bottom drop over Δx = 2 is
  2g/(1−e^{−g/r}) and the top drop is that times e^{−g/r}. R_xy(x) = P(x) = p + 2g at x = 2. These
  match `benchmarks.py` and the CSV (N = 128 error 4.0e−8, O(h²)).
- **Pixel map.** The field orientation matches the dis-screening sidecar (`row i ↔ x`). The FEM
  pixel field agrees with tr-local's central primal to 3e−14 and differs from SG by
  −1.62e−4/−1.70e−4 (ρ_xx). The N = 512 refinement moves toward SG (issue 4).
- **Low-loss chessboard.** `comparison.csv` rows at loss 1e−8 confirm the stated values (P1
  uniform N = 16: 8.6e5; the node quotes N = 32: 4.51e5). The Möbius route is corner-limited, as
  the high-contrast scalar chessboard (1, 100) shows: graded P1 gives 14.09 against 10 at N = 64.
- **Screening square.** `independent.csv` N = 256 values match the node text. R_H_odd =
  (2.98243696 + 2.98703187)/2 = 2.98473442. The even part is −2.297e−3. Reciprocity rows are
  ≤ 6.2e−15.
- **Not checked.** I did not re-run `benchmarks.py` / `compare.py` in full (load). I reproduced
  the CSV values I relied on directly as above.

# Round 2
Reviewer: Claude Opus 5.5
Verdict: **ACCEPT** (final round; the minor items below are fixed by the author without re-review)

All round-1 issues are resolved. The solver is unchanged in substance. The new run-time
diagnostic is correct and tested. The node's claims now match what it shows.

## Verification of the round-1 fixes

1. **Like-for-like probe: fixed.** `compare.py::metal_bar` now reads R_xy at
   `x_hall = (x1+x2)/2 = 5`, and R_xx over 4→6. `comparison.csv` row 19 gives β = 1, 100×10:
   0.7071066264517, which is −1.906e−8 R_K from the Rendell–Girvin finite-contact value
   0.7071066455073. Row 28 gives β = 10: −4.36e−9. These match my round-1 rerun
   (0.707106626452). The −1.61e−6 "mesh bias" claim is withdrawn in the table and in
   "Changes after round 1".
2. **End effect: fixed and tested.** The node gives length 8 −2.06e−6 and length 16 −5.83e−12 R_K.
   The new test asserts length 16 to 1e−11, and it passes. This agrees with my primal FEM from
   round 1 (length 16 below 1e−11). The node now attributes the shift to physical shorting, not
   to solver error.
3. **Pixel-map wording: fixed.** The node says the aligned P1 pixel problem *is* the central
   discretisation (code consistency). It explains why: zero symmetric coupling across the shared
   diagonal and cancelling constant-Hall terms. The independent comparison is against SG. The
   N = 512 row (ρ_xx 0.52942866, ρ_xy 2.97962320) matches my round-1 run (0.5294287,
   2.9796232). Δρ_xx against SG dual goes 1.701e−4 → 1.049e−4 R_K, so the gap shrinks with N
   and is discretisation error.
4. **Under-resolution warning: adequate, with a stated scope.** I checked
   `_warn_current_layers`. The three quadrature points are the vertex images under
   x ↦ (x + c)/2, so Σ∇λ_i P(q_i) = ∇P/2, and the factor 2 is right. `drift = J∇P`, and the ptp
   of the projections is h_∥|∇P|. The ratio uses min r over the element's samples. The criterion
   is measurable, and it is tested both ways (12.5 on 8×8 triggers; 0.78 on 8×128 clears). It
   also fires in the N = 48 screening test (ratio 2.00). My own plateau-like runs
   (`scratch/review-xv-tr-local-b/r2_warn.py`) used the bilinear `nu0.325` map with s = const
   and H = −(1/3 + 0.1(ν − ν̄)):
   - s = 1e−3: ratio 9.83 at N = 64 and 4.59 at N = 128. It warns.
   - s = 1e−5: ratio 983 at N = 64 and 459 at N = 128. It warns. R_xx = 3.53e−3 → 2.26e−3
     R_K (unconverged), and the stream overshoots to [−3.0, 3.7] against [−1, 1]. The warning is
     doing its job.
   - **The same map pixel-constant at N = 256, s = 1e−5, gives no warning**, but the stream
     overshoots to [−2.47, 1.88], so it is just as unresolved. The node says this
     ("grid-aligned jumps … fall outside its scope"), so this is not a false claim. It is the
     main practical gap (minor 1). The chessboard mechanism is left open, as asked: "The
     mechanism behind the large direct P1 value remains open." `xv.md` has been softened to
     "not demonstrated".
5. **Minors: fixed.** Reciprocity is now "an exact algebraic identity of the method … checks
   signs and reaction pairing". The synthetic-square Hall value is now 2.9847 ± 0.0005 R_K, with
   the N = 128→256 change of 4.81e−4 stated. The conformal reference is labelled quadrature
   stability, with FEM confirmation only to ~3e−5. The O(h|P|) contact-stabilisation
   perturbation that persists as r → 0 is now stated. The contacts are cited as "hypothesis IT3".

**Tests.** `bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -p no:cacheprovider -q test/xv-tr-local-b`
passed 9 tests in 4.72 s. The one RuntimeWarning is the intended under-resolution warning in
the N = 48 Onsager test.

## Remaining minor items (author fixes, no re-review)

1. **Add the stream maximum-principle check to the diagnostic.** div(ρ∇ψ) = 0 obeys a maximum
   principle, so any ψ outside the range of its Dirichlet lift shows under-resolution. This
   catches grid-aligned pixel jumps, which the ∇P criterion misses (item 4 above). It costs one
   min/max per solve.
2. **Return the diagnostic value as well as warning.** Put the ratio (and overshoot) on
   `ElectrodeSolution`. A B-scan can then log it per field point. Python's warning registry
   collapses repeated identical messages, so a warning alone can be lost.
3. **Route A section.** Say that the caller should pass a continuous (e.g. bilinear) ν map,
   since the ∇P criterion is blind to pixel steps. Also state the consequence shown above: at
   plateau-like loss (s ≲ 1e−3 G₀ with ν gradients of the screening-map size), laptop meshes
   do not resolve R_xx. The warning says so, but the node should say it in words.

## Route A interface: what int-first-trace must decide

Nothing blocks int-first-trace. The API takes explicit geometry, field and drives, and the sign
conventions are documented. I confirmed against `data/samples/csathy-711/sheet.toml` that:
- the wiring is stated only as "van der Pauw geometry";
- shape, size, contacts and trace leads are "not stated";
- `H_vdp_corner_contacts` (modelled) fixes square + corner contacts, R_xx = R_12,43, and
  R_xy = odd part of R_13,24.

int-first-trace must choose and name the following:

1. **Map-to-piece scale.** The `dis-screening` tile is 4 µm × 4 µm. The piece size is not
   stated; the group's typical 4 mm is noted but not adopted. Choose explicitly between:
   - (a) scale separation: the tile is a representative cell. Use `effective_tensor` on the
     periodic tile, then the homogeneous van der Pauw relations. The finite-contact square adds
     only the contact correction. This needs the hypothesis "disorder correlation length ≪ piece
     and contact size".
   - (b) stretching the tile to the whole piece. This is a modelled hypothesis that changes the
     disorder-to-contact length ratio by ~10³ and must be named as such.
   I recommend (a) as the primary route and (b) at most as a sensitivity check.
2. **Contact arm.** The modelled hypothesis says "point-like". At arm 0.04W the Hall
   correction is −1.97e−3 R_K at R_xy = 0.8 (0.25%), which is comparable to the 0.2% plateau
   quantisation in the sheet. Use arm ≤ 0.01W (−1.2e−4) or quote the correction from the node's
   results table.
3. **Lead polarity.** The node labels A, B, C, D counterclockwise from bottom-left, and
   R_AC,DB = V_D − V_B = +ρ_xy at B > 0 for electrons (dictionary). Mapping 1, 2, 3, 4 = A, B, C, D,
   the sheet's R_13,24 = V_2 − V_4 = −R_AC,DB. int-first-trace must state the numbering
   orientation and the sign map so the result is compared with the positive digitised R_xy.
   R_12,43 = drive A→B, read D − C needs no sign change.
4. **Local loss law and floor.** The solver needs σ_xx > 0 everywhere. The chosen floor sets
   whether plateau R_xx is resolvable (see minor 3). Record the diagnostic ratio for each field
   point, and report R_xx as unresolved wherever it exceeds ~1.
5. **Field reversal.** Antisymmetrise R_xy over ±B with H reversed (as the node does). The even
   part is not small: −2.3e−3 R_K on the synthetic square.
