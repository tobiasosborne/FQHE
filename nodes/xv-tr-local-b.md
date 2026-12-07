# xv-tr-local-b — independent local transport (draft)

## Statement

Python triangular finite elements solve the local DC problem (IT.1) with ideal
current and floating voltage electrodes under hypothesis IT3. The code handles
Hall bars, squares with corner or mid-edge van der Pauw contacts, and periodic
bulk cells. The synthetic checks use conductivity `G₀ = e²/h` and resistance
`R_K = 1/G₀`. Current into a contact counts positive. `R_{AB,CD}` measures
`(V_C−V_D)/I` for current from A to B.
The Hall-bar lead order is upper minus lower, so `R_xy > 0` for homogeneous electrons
at positive field. A square's contacts A, B, C, D follow the counterclockwise
perimeter from the bottom-left corner or from the bottom edge. The two longitudinal
readings are `R_AB,DC` and `R_BC,AD`. The Hall reading is the field-odd part of
`R_AC,DB`. The square with corner contacts is the configuration tested with the
screening map. Its contact dimensions are model choices.

## What was built

- [`transport.py`](../src/xv-tr-local-b/transport.py) assembles continuous P1 elements
  on rectangular grids split into alternating triangles. It returns voltages from
  boundary reactions and local sheet currents from the piecewise-linear stream
  function. `effective_tensor` solves periodic potential correctors for two mean
  electric fields and returns the full averaged tensor. `rectangle` and `contact_mesh`
  allow local axis grading and contact-endpoint alignment.
- [`square_exact.py`](../src/xv-tr-local-b/square_exact.py) computes an independent
  homogeneous square reference for finite, ideal electrodes. It uses conformal
  quadrature in the upper half-plane.
- [`benchmarks.py`](../src/xv-tr-local-b/benchmarks.py) generates the independent
  checks. [`compare.py`](../src/xv-tr-local-b/compare.py) reads the published
  `tr-local` CSVs and compares identical specified fields. The Julia driver
  [`tr_local_map.jl`](../src/xv-tr-local-b/tr_local_map.jl) uses the public
  `ConductivityField` and `solve_periodic` entry points for the shared screening case.

### Stream-function weak form

1. Write `j = J∇ψ`, with `J(vx,vy) = (vy,−vx)`. For `ρ = r𝟙 + PJ`, one has
   `J∇φ = ρ∇ψ`, so `div(ρ∇ψ) = 0`. Along the counterclockwise tangent `t`,
   `j·n = ∂tψ` and `n·ρ∇ψ = ∂tφ`.
2. The stream function is constant on insulating arcs. Across contact k it
   changes by `−I_k`. At an equipotential contact the weak natural condition is
   `n·ρ∇ψ = 0`. Thus a floating probe permits local exchange with the electrode
   while carrying zero net current.
3. For unit drive C→D the Dirichlet lift decreases by one across C and increases
   by one across D. Pair that lift with the boundary residual of drive A→B.
   Integration by parts gives `V_C−V_D`. This gives the contact voltages up to
   a gauge. For insulating point probes use the sum of residuals between the
   probe vertices with half weights at the endpoints. `K(−B) = K(B)ᵀ` because
   `r` is even and `P` odd under reversal. The reaction pairing gives
   `R_AB,CD(B) = R_CD,AB(−B)` including the stabilized discretization.

### Small positive loss

1. Split off a spatially constant part of `P` analytically. Its weak form is
   `∮ v P₀ ∂tψ` on the perimeter and vanishes on the torus. This avoids assembling
   interior entries by cancellation of large Hall terms. Row-equilibrated sparse
   LU then solves the problem with positive local loss.
2. On each contact segment of length `h`, add the symmetric weak term
   `h max(0, |P|/2−r) ∫(∂t v)(∂tψ)`. At constant `P` and vanishing loss the
   centered derivative plus this term gives the one-sided derivative in the
   direction of `P`. This symmetric, field-even term preserves reciprocity and
   perturbs the equipotential condition at order `h|P|`. The perturbation persists
   as `r → 0` at fixed `h` and decreases with contact mesh spacing. The homogeneous
   and constant-`P` benchmarks check combined contact and mesh error. The screening
   map gives a mesh comparison for variable `P`. With prescribed normal current
   the entire stream trace is Dirichlet and there is no contact stabilization.
3. Internal Hall gradients still require a mesh that resolves their current
   layers. Refining in `y` on the scale `r/|g|` recovers the IT.6 boundary layer
   even at `|g|W/r = 50000`. For each stream solve, the code fits `∇P` from the
   three interior quadrature samples. With `h_parallel` the triangle width along
   `J∇P`, it warns if any triangle has `h_parallel |∇P| / min(r) > 1`, using the
   minimum sampled `r` on the triangle. A width then exceeds the estimated local
   layer scale `r/|∇P|`. For a linear `P(x)` and constant `r`, this reduces to
   `Δy |∂x P| / r`. The uniform `gW/r=50000` bar triggers at `2500`. The graded
   run still triggers in the coarse interior, though it resolves the strip's edge
   layer. The ratio samples gradients within stream elements and misses jumps
   aligned with element edges. A second check compares the nodal stream extrema
   with the Dirichlet lift for each drive. It warns if a value falls outside the
   lift's range beyond roundoff, which can catch under-resolution at aligned
   pixel steps. Stream and electrode results expose the maximum gradient ratio
   as `warning_ratio` and the range flag as `stream_overshoot`. Both checks apply
   to stream solves.

### Homogeneous square reference

1. In the upper half-plane with four point contacts on the real axis, the
   longitudinal voltage for injection at `a`, extraction at `b` is
   `−(rI/π) log |(x−a)/(x−b)|`, up to a constant. For `a<b<c<d` this gives
   `exp(−π R_AB,DC/r) = (d−a)(c−b)/[(d−b)(c−a)]` and
   `exp(−π R_BC,AD/r) = (b−a)(d−c)/[(c−a)(d−b)]`. The sum is one.
   Square rotation makes the two resistances equal at zero field.
2. For uniform `r,P` the potential splits as `φ = Pψ + φ₀`, where `φ₀`
   has the zero-Hall electric field for the same prescribed boundary current.
   With opposite point current contacts, reflection about the line joining them
   cancels `φ₀` between the other two. The stream jump gives `V_D−V_B = IP`.
3. For finite ideal electrodes the normal current density is unknown. Use
   `F(z) = φ_x − iφ_y`, analytic in the upper half-plane. With
   `θ = atan2(H,s)`, `F` has phase `−θ` modulo π on insulation and `π/2`
   modulo π on metal. At the left and right real endpoints of each electrode the
   powers `−1/2−θ/π` and `−1/2+θ/π` give exactly those jumps in phase.
   Multiply the product of those endpoint powers by `exp(−iθ)` and a real
   polynomial of degree at most `m−2` for `m` electrodes. This ensures
   `F = O(z⁻²)` at the Cayley pole. Integrate `s Im(F)` across each contact to
   solve for the polynomial coefficients and `Re(F)` across the insulating arcs
   for voltage differences. The square-to-disk map is the inverse of the
   Schwarz–Christoffel integral with derivative `(1−z⁴)^(-1/2)` up to a rigid
   motion and scale. Gauss–Jacobi quadrature with subdivision integrates the
   endpoint powers. At arm length 0.04, orders 24 and 48 agree in the displayed
   four-terminal readings within `4e−15 R_K`, a quadrature stability check. At
   `s=0.5`, `H=−1`, the reviewer's independent potential FEM confirms the Hall
   reference within about `3e−5 R_K` on its finest meshes. The contact-endpoint
   field singularity slows convergence. [Round-one review](../reviews/xv-tr-local-b.md)

## How it was checked

`bin/light -- .venv/bin/python -m pytest test/xv-tr-local-b` passed all 10 tests
on two threads. The tests use the dictionary Hall-bar
formulas, the point-contact van der Pauw identity, the finite-contact reference
above, IT.2, IT.4, IT.6 and the discrete Onsager identity. The current-layer test
triggers at a ratio of `12.5` on an `8×8` mesh and clears at `0.78125` on an
`8×128` mesh, where the stream still overshoots. An aligned pixel step sets
`stream_overshoot` at a ratio of zero. The `N=48` screening reciprocity case
warns with a ratio of `2.00` and also overshoots.
Mesh-dependent errors are deterministic and are reported against the analytic
value or as successive mesh differences.

| Check | Result at the listed resolution | Absolute error or check tolerance |
|---|---|---|
| Homogeneous metal-contact bar with `W=1`, `L=2`, `(r,P)=(0.3,0.8)` | At `Ny=96`, length 8 gives `Rxx=0.60000000075`, `Rxy=0.79999794145`. Length 16 gives `Rxx=0.6000000000016`, `Rxy=0.7999999999942` | Midpoint Hall offset from bulk is `−2.06e−6 R_K` at length 8 and `−5.83e−12 R_K` at length 16. The length-8 shift persists from `Ny=12` to `96` and comes from physical shorting at the ends. |
| Homogeneous square with `s=1`, `H=0`, arms of `0.04W` | `R_AB,DC=0.22065764129` at `N=128` | Error against finite-contact `0.22063319278` decreases `3.47e−4 → 9.12e−5 → 2.44e−5 R_K` on `N=32,64,128`. Test tolerance `4e−5 R_K` |
| Square point-contact limit | At `s=1`, `H=0`, corner arms `0.001W`, `R_AB,DC=0.220635600152` against `log(2)/π=0.220635600153`. At `s=0.5`, `H=−1`, mid-edge width `10⁻⁵W` gives Hall ≈ `0.7999953` | van der Pauw exponential-sum tolerance `5e−12`. Hall tolerance `6e−6 R_K` against `0.8 R_K` |
| Finite homogeneous Hall square with `s=0.5`, `H=−1`, arms of `0.04W` | FEM Hall `0.79816787320` at `N=128` | Error against finite-contact `0.79802560038` decreases `7.03e−4 → 2.79e−4 → 1.42e−4 R_K`. Test tolerance `1.5e−4 R_K` |
| Dissipation tending to zero with `(s,H)=(10⁻⁷,−1)`, arms of `0.04W` | Stabilized `R_AB,DC=2.2066861e−8`, Hall `0.999999999316` at `N=128` | Finite-contact reference `2.2064523e−8`, `0.999999999300`. At `N=64`, relative `R_AB,DC` tolerance `5e−4`, Hall absolute tolerance `3e−10 R_K`. A variable `r=10⁻⁷(1+x+y)` at constant `P=1` also passes to `3e−9 R_K` in Hall |
| Dykhne scalar equal-area chessboard `(1,9)` | `s*=3.00949312` at graded `N=128`, exact 3 | Graded error `0.2051 → 0.07642 → 0.02732 → 0.009493 G₀`. Test tolerance `0.02 G₀` |
| Dykhne–Ruzin equal-area Hall chessboard `(s,H)=(0.8,−1),(1.2,−1/3)` | `(s*,H*)=(1.03277752,−0.73327682)` at graded `N=128` | Max error `5.65e−5 G₀` against `(1.03279556,−0.73333333)`. Uniform `N=128` error `1.64e−4 G₀`, tolerance `2e−4 G₀` |
| Finite-loss semicircle and Möbius duality | Central square inclusion at fractions `1/16,1/4,9/16`. At `N=128`, max squared-radius residual `6.66e−5 G₀²`. Transform `T(z)=(1.3z+0.2)/(0.9−0.4z)` at `p=1/4` | Semicircle test tolerance `4e−4 G₀²` at `N=64`. Max transform error falls from `2.39e−4` at `N=32` to `2.22e−5 G₀` at `N=128` |
| Simon–Halperin IT.6 compatible stream injection, `gW/r=10` | Bottom/top `0.2000090403 / 9.046565e−6` at `Ny=128`. Exact `0.2000090804 / 9.080398e−6`. Field reversal interchanges edges | Max absolute error `4.01e−8 R_K`, versus `2.30e−6` at `Ny=16`. Test tolerance `2e−7 R_K` at `Ny=64` |
| Onsager on the asymmetric screening map | Discrete reciprocity is an exact algebraic identity of the method at each mesh size. | The residual is at most `6.22e−15 R_K` for the recorded pair over `N=32,64,128,256`. This checks signs and reaction pairing. Test tolerance `2e−11 R_K` for both swaps at `N=48` |

## Results

The full mesh series and signed errors are in
[`independent.csv`](../runs/xv-tr-local-b/independent.csv). Selected contact
corrections for equal, symmetric ideal contacts follow. For the zero-field sheet
estimate use the point-contact formula on the finite-contact readings.

| Contact geometry | Estimated sheet r at `s=1`, `H=0` (`R_K`) | Hall at `s=0.5`, `H=−1` (`R_K`) | Hall shift from 0.8 (`R_K`) |
|---|---:|---:|---:|
| Point | 1 | 0.8 | 0 |
| Corner, arm `0.04W` | 0.99998909 | 0.79802560 | `−1.9744e−3` |
| Corner, arm `0.01W` | 0.99999996 | 0.79987660 | `−1.2340e−4` |
| Mid-edge, width `0.08W` | 0.99603655 | 0.76229344 | `−3.7707e−2` |
| Mid-edge, width `0.002W` | 0.99999752 | 0.79905876 | `−9.4124e−4` |

For the sample-shaped check, the `256×256` `nu0.325` map uses the source's
`x`-row and `y`-column layout. Periodic bilinear interpolation of `ν` on the
reported `4 μm × 4 μm` tile gives the continuous square field. The modelled law
is `s/G₀ = 0.05 + 0.20|ν−1/3|`, `H/G₀ = −ν` at positive B, with `H` reversed
at negative B. The Hall reading is approximately `2.9847 ± 0.0005 R_K`, where
the mesh estimate is the `4.81e−4 R_K` change from `N=128` to `256`. The two
longitudinal positive-field readings are `0.11823546` and `0.12632531 R_K`,
changing by `7.84e−5` and `6.42e−5 R_K`, respectively. The raw diagonal readings
at positive and negative field are about `+2.9824` and `−2.9870 R_K`, giving an even voltage
contribution of about `−0.0023 R_K` before antisymmetrization.

### Cross-validation against `tr-local`

[`comparison.csv`](../runs/xv-tr-local-b/comparison.csv) gives all signed
comparison differences and the source method per row. The independent solver,
tests and `independent.csv` were complete before opening `nodes/tr-local.md`
and the benchmark tables. The comparison uses the table versions marked
`9ed38b0` and the live public periodic entry point in that checkout. The Hall-bar
benchmark publishes absolute or relative errors for several readings, so those
rows compare with a two-sided interval around the printed reference.

| Common input | Independent result | `tr-local` result / finding |
|---|---|---|
| Homogeneous bar, prescribed uniform current | All finite β readings match the printed analytic values to `1e−13 R_K`, including β = `10⁸` | Consistent within printed reference precision |
| Homogeneous bar, metal contacts and matched Hall probes at `x=5` | At `β=1`, `100×10` gives `Rxy=0.707106626452 R_K` | Difference from the Rendell–Girvin finite-contact value `0.707106645507 R_K` is `−1.91e−8 R_K`, decreasing to `−1.18e−9 R_K` at `400×40`. At `β=10` the `100×10` difference is `−4.36e−9 R_K`. |
| Linear gradient `P=2+0.05x` on the length-12 bar, `r=0.025` | At `120×20`, bottom/top `0.115629459 / 0.015629461 R_K` | SG dual `0.115651762 / 0.015651765 R_K`. Largest moderate-gradient FEM difference `2.23e−5 R_K` |
| Same bar, `r=10⁻⁶`, `gW/r=50000` | Uniform `120×20` fails, `3.406804 / 3.306804 R_K`. Layer-graded `120×160` gives `0.100000000000091 / −5.1e−17 R_K` | SG dual `0.10000000 / 0.00000000 R_K` on `120×20`. Grading removes the FEM discrepancy to `9.2e−14 R_K` in absolute terms |
| Scalar chessboard `(1,100)` at `N=64` | Uniform P1 `18.34099908 G₀`, graded P1 `14.09167050 G₀` | Primal `18.34099908`, dual `5.45226569`, geometric mean `10 G₀`. Corner grading reduces the P1 error. The uniform primal agreement follows the common right-triangle central stencil at zero Hall angle |
| Constant-β chessboard, β = 20 | Graded P1 `N=128` gives `(0.069153,−0.095540) G₀` | SG primal `(0.073853,−0.110953)`, SG dual `(0.041469,−0.062301)` at `N=64`. IT.2 gives `(0.060058,−0.079800) G₀` |
| Asymmetric Hall chessboard, `s₁=0.020`, `s₂=0.005`, `H₁=−1`, `H₂=−1/3` | Graded P1 `N=128` gives `(0.327169,−0.587907) G₀` | SG primal `(0.332219,−0.635941)`, SG dual `(0.208526,−0.406476)` at `N=64`. IT.2 gives `(0.266854,−0.466667) G₀` |
| Sharp equal-loss checkerboard, `s=10⁻⁸`, `N=32` | Direct P1 `s*=4.51347e5 G₀`. Möbius-transformed P1 `(s*,H*)=(5.25e−8,−0.33333333) G₀` | Unstabilized Q1 `s*=7.21502e5 G₀`. SG primal `(0.33333333,−0.66666667)`, SG dual `(0.20000002,−0.40000002) G₀`. The exact IT.2 fixed point is `(1/3,−2/3) G₀` at the shown precision |
| Periodic synthetic `nu0.325` with identical piecewise-constant pixel tensors | See mesh series below | Central primal agrees in all components to `4.1e−14` in benchmark units on the aligned `N=256` mesh. The SG primal and dual differ in `ρxx` by up to `1.70e−4 R_K` there. |

In the sharp equal-loss check the Möbius map from IT.3 sends the local tensors to
positive scalars. The inverse map places the output on the finite-loss circle.
The scalar chessboard tests show sensitivity to corner grading. At loss `0.02`
and graded `N=128` the result `(0.188824,−0.391246) G₀` is far from the exact
`(0.333933,−0.666667) G₀`. At lower losses it moves toward one endpoint.
The SG dual result also remains on the circle while selecting a different
point from IT.2. These are failures to recover the self-dual fixed point at
these resolutions. The mechanism behind the large direct P1 value remains open.

The screened-map agreement with the central stencil has a discrete explanation.
On an aligned rectangular cell, the two right triangles have zero symmetric
coupling across their shared diagonal and the equal constant Hall contributions
cancel across it. Thus the aligned constant pixel problem reproduces the same
central discretisation and checks implementation consistency. The independent
comparison uses SG's exponential edge fluxes. The `1.70e−4 R_K` gap in `ρxx` is
discretisation error at the map resolution and decreases to `1.05e−4 R_K` when
the FEM splits each pixel into `2×2` cells. The SG reference stays at `N=256`.
Differences are FEM minus SG and all entries are in `R_K`.

| FEM mesh `N` | FEM `ρxx` | FEM `ρxy` | `Δρxx` vs SG primal | `Δρxx` vs SG dual | `Δρxy` vs SG primal | `Δρxy` vs SG dual |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 0.52936343 | 2.97965535 | `−1.624e−4` | `−1.701e−4` | `+5.223e−5` | `−4.367e−5` |
| 512 | 0.52942866 | 2.97962320 | `−9.718e−5` | `−1.049e−4` | `+2.008e−5` | `−7.582e−5` |

With bilinear `ν` on the same square, the periodic FEM
at `N=256` gives `ρxx=0.52902661`, `ρxy=2.97980493 R_K`. The differences from
constant pixel reconstruction are `−3.37e−4` and `+1.50e−4 R_K`, so the
piecewise field representation matters even at the original map resolution.

## Route A interface check

`electrodes(mesh, field, contacts, currents)` accepts any array-valued
`field(x, y) -> (σ_xx, σ_xy)` with finite coefficients and strictly positive
`σ_xx`. The caller loads `dis-screening`'s `nu.csv` and passes a continuous
filling map, for example via bilinear interpolation, before applying its local
`σ(ν)` law. The sidecar specifies x along rows and y along columns. The
gradient ratio misses jumps at aligned pixel boundaries.
`contact_mesh(side, side, nx, ny, contacts)` uses the same coordinate
units as the field. For the square-corner model, `corner_contacts(side, arm)`
takes a positive arm length per edge. Drive A→B and read D−C for `R_xx` in
this model. Drive A→C and take the field-odd part of D−B for `R_xy` in the
dictionary's sign convention. A smoke check passed a synthetic `dis-screening`
tile with a caller-supplied law through this interface after reading the
`csathy-711` geometry with [`gt-sheets`](../src/gt-sheets/sheets.py).

The reader gives stated van der Pauw wiring through
`sheet.input('measurement.wiring')` and the modelled square corner-contact
layout through `sheet.hypothesis('H_vdp_corner_contacts')`. The source leaves
piece shape and size, contact locations and dimensions, and trace leads unstated.

Laptop meshes leave small-loss plateau `R_xx` unresolved for Hall variations
on the scale of the screening map. In the round 2 check at `σ_xx=10⁻³ G₀`,
the gradient ratio falls from 9.83 at `N=64` to 4.59 at `N=128`. At
`σ_xx=10⁻⁵ G₀`, `R_xx` changes from `3.53e−3` to `2.26e−3 R_K` on
the same meshes. [Round 2 review](../reviews/xv-tr-local-b.md#round-2)

## Notes for int-first-trace

1. **Scale separation.** Name the assumption that the disorder correlation
   length is much smaller than the piece and contact sizes. The piece size is
   unstated. Treat the `4 μm × 4 μm` screening tile as a representative periodic
   cell, average it with `effective_tensor`, and use the averaged tensor in the
   homogeneous van der Pauw model.
2. **Contact arm.** Use corner arms of length `≤ 0.01W` per edge. An arm of
   `0.04W` shifts `R_xy` by about `0.25%` in the homogeneous reference above.
3. **Lead polarity.** Number A, B, C, D as 1, 2, 3, 4 counterclockwise from the
   bottom-left corner. The sheet's `R_13,24 = −R_AC,DB`. The longitudinal
   `R_12,43 = R_AB,DC` uses the same sign.
4. **Loss law and diagnostics.** Specify the local loss law and its positive
   `σ_xx` floor. Log `warning_ratio` and `stream_overshoot` at each field point.
   Report `R_xx` as unresolved wherever the ratio exceeds 1 or the overshoot
   flag is set.
5. **Field reversal.** Reverse the Hall coefficient for the solver at `−B` and
   take `[R_xy(B) − R_xy(−B)]/2` in the chosen lead order.

## Changes after round 1

- Aligned the FEM and analytic Hall probes at `x=5` and regenerated both result
  tables. The earlier `−1.61e−6 R_K` mesh-bias claim is withdrawn. It compared
  probes at different distances from the shorting contacts. The length-16 check
  confirms the finite-length origin of the length-8 shift.
- Refined the fixed pixel field and distinguished central-stencil consistency
  from the SG comparison. Added and tested the stream current-layer warning.
- Clarified the reciprocity identity, conformal quadrature check, contact
  stabilization error, and synthetic-square mesh uncertainty. Checked the
  van der Pauw inputs for Route A using synthetic data.

## Unresolved / failed

- The documented `tr-local` entry points and benchmark tables supplied Hall bars
  and periodic cells. The four-contact square has analytic and reciprocity checks
  and the reviewer's potential FEM comparison for the homogeneous finite-contact
  reference. Cross-validation of the screening square awaits a matching
  four-contact entry point in `tr-local`.
- The contacted solver requires strictly positive loss. The plateau check uses
  small regularized loss with a constant quantized Hall resistivity, including
  nonuniform dissipation. The centered contact solve at `s=10⁻⁷` gives
  `0.0527623 R_K` in place of `2.20645e−8 R_K` at `N=128` and develops stream
  overshoots of order `3.2e5 I`. Contact upwinding fixes this case. Arbitrary
  unresolved internal phase junctions still fail as recorded above.
- Extremely small longitudinal signals are subject to cancellation in the weak
  reaction sum. At `gW/r=25` the low edge is `5.69e−13 R_K` after grading
  versus `1.39e−12 R_K` analytically. The `gW/r=50000` comparison measures
  absolute errors only. The IT.7 bulk scaling exponent was outside the IT.6
  check performed here.
- The synthetic local constitutive law and contact dimensions are modelled.
  This is a node validation run without a measured target trace.

## Proposed dictionary entries

- Four-terminal notation `R_AB,CD = (V_C−V_D)/I` for current from A to B.
- The stream function `ψ` has units A and obeys `j=J∇ψ` with clockwise J.
  Moving counterclockwise around a contact changes `ψ` by minus the current
  entering the sample. This is compatible with `ψ(top)−ψ(bottom)=I` on a bar.

## References fetched

None. The bulk and strip checks refer to the supplied theory node,
[IT.1–IT.6](th-inhomogeneous-transport.tex). The square benchmarks follow the
derivation above.
