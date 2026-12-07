# tr-brute — Route C: interacting electrons with explicit disorder on the torus; many-body Chern numbers

Status: **draft** (not reviewed; nothing here is established). Worker: Opus 5.5.

## Statement

This node delivers a working, tested brute-force pipeline for Route C and its first numbers. The
pipeline is exact diagonalisation (dense, or Lanczos) of N spin-polarised electrons projected to
the lowest Landau level on a rectangular torus with N_φ flux quanta. It has a Coulomb interaction
(optional Fang–Howard thickness), an explicit one-body disorder potential and twisted boundary
conditions (θ_a, θ_b). The disorder potential is one of:
- Gaussian white noise;
- Gaussian-correlated noise;
- a Gaussian field with the power spectrum of a `runs/dis-donors/` map.

The Hall response is the total Chern number C of an energy-ordered group of g states. It is
computed with Fukui–Hatsugai–Suzuki link variables in their non-abelian determinant form. Two
other methods cross-check it: a Kubo/derivative formula for the projector curvature, and the
winding of Wilson-loop eigenphases (the charge pump). From these the node reports numbers for:
1. C and the spectral gap of the lowest ν = 1/3 multiplet against disorder strength W;
2. the same object away from N_φ = 3N (a field scan at fixed N, i.e. fixed density on a fixed area);
3. the Chern-number statistics of excited groups (the Sheng/Wan mobility-gap indicator);
4. what this finite-size evidence does and does not establish.

The convention is as follows. C is normalised so that the filled LLL has C = +1. In the dictionary
sign convention (charge −e, B > 0) the twist-averaged Hall conductance of the g-state group,
taken as the equal mixture P/g, is σ_xy = −(C/g) e²/h. This is th-no-plateau, statement (NP.5):
G_H = (e²/h) C/d with d = g.

## What was built

| Path | Content |
|---|---|
| `src/tr-brute/tr-brute.jl` | `module TrBrute`. It contains the following parts. A Fock basis: bitmasks with colex ranking. The torus interaction table, and the many-body H_int as a real sparse matrix (threaded build). The disorder fields: `white_noise`, `gaussian_correlated`, `spectrum_field`. The one-body twisted matrix and its θ-derivatives. A matrix-free twisted Hamiltonian `TwistedH`, built from H_int and a precomputed one-body hop table. The eigensolvers: dense for D ≤ 600, KrylovKit Lanczos otherwise. Twist grids, gauge conversion and the gluing operator Ŝ. The Chern-number routines: `chern_fhs`, `group_cherns`, `kubo_chern`, `wilson_loop_phases`. |
| `src/tr-brute/run_scan.jl` | Production driver. It takes key=value arguments and runs disorder realisations in parallel threads. It writes one CSV row per (seed, W). |
| `src/tr-brute/jobs.sh` | The heavy-job definitions that were run through `bin/heavy`. |
| `src/tr-brute/analyse.jl` | Summary tables: `runs/tr-brute/summary_multiplet.csv` and `summary_groups.csv`. |
| `src/tr-brute/checks.jl` | Prints every validation number quoted below. Its output is in `runs/tr-brute/checks.txt`. |
| `src/tr-brute/donor_spectrum.py` | Radial S(q) of a dis-donors potential map, in E_C² ℓ_B² at the field of ν = 1/3. Output: `runs/tr-brute/donor_spectrum_<sample>.csv`. |
| `src/tr-brute/wilson_flow.jl` | Wilson-loop (charge-pump) eigenphase flow of the multiplet. |
| `src/tr-brute/jobs2.sh` | The N = 8 jobs (not queued). |
| `test/tr-brute/runtests.jl` | The test suite: 61 tests, 1 min 45 s wall time on 2 threads (final run). |

The node does not use cl-ed-torus. That node was a skeleton when this work started, so this node
has its own implementation. Its spectra are cross-checked against cl-ed-torus to 1e-14 (see
checks).

### Formalism and conventions (derivation sketch; units ℓ_B = 1, energies in E_C)

**Torus and guiding centres.** The torus is rectangular, L1 × L2 with L1 L2 = 2π N_φ. Its
reciprocal vectors are q = (2πm/L1, 2πn/L2). Define τ1 = exp(i2πR_x/L1) and
τ2 = exp(i2πR_y/L2). They obey τ1τ2 = ω τ2τ1 with ω = e^{2πi/N_φ}. By BCH,
exp(iq·R) = τ1^m τ2^n e^{−iπmn/N_φ}. The twist angles label the irreducible representation by
the eigenvalues of τ1^{N_φ} and τ2^{N_φ}. These are the magnetic translations around the two
cycles, so the labels are the boundary phases e^{iθ}, up to orientation and constant shifts. The
code uses two gauges:

- **Gauge 2.** τ1 = e^{iθa/N_φ} Z and τ2 = e^{iθb/N_φ} X, with Z|j⟩ = ω^j|j⟩ and X|j⟩ = |j+1⟩.
  Then ρ_θ(q) = e^{i(mθa+nθb)/N_φ} ρ_0(q). The interaction is θ-independent, and a twist only
  translates the disorder potential.
- **Gauge 1.** The coefficients are c₁ = D̂(θb)† c₂, with D̂ = e^{iθbĴ/N_φ} and Ĵ = Σ_occ j. In
  this gauge H(θa, θb + 2π) = H(θa, θb) exactly. Also H(θa + 2π, θb) = Ŝ H Ŝ†, where Ŝ is the
  many-body operator of τ2^{(1)}(θb)^{−1}: it maps |j⟩ → |j−1⟩ for j ≥ 1 and |0⟩ → e^{−iθb}|N_φ−1⟩.

Both relations are tested to 1e-11. The FHS lattice uses gauge 1. The θ_a-links that cross the
boundary are formed with Ŝ(θb)ψ(0, θb). All other links are plain overlaps on the lattice torus.
The plaquette sum is therefore exactly 2π × an integer.

**Why this gluing is the physical bundle.** The algebra fixes the frame-to-physical-orbital map
only up to a phase at each θ (Schur's lemma). The ambiguity is therefore a single-particle phase
winding k per cycle. It shifts the Chern number of any N-particle bundle by N·k. With the gluing
above, the filled LLL (N = N_φ) gives C = +1 for every N_φ tested (4, 5, 6, 9). One electron's
N_φ single-particle Chern numbers sum to +1. The physical filled LLL has |C| = 1 (TKNN; NTW).
Since 1 + N_φ k = ±1 has no integer solution k ≠ 0 for N_φ ≥ 3, k = 0. This is a sketch-level
argument, not a proof. The Kubo cross-check below tests it independently.

**Interaction.** H_int = (1/2A) Σ_{q≠0} V(q) e^{−q²/2} :ρ(q)ρ(−q):, with
V(q) = 2πF(q)/q (dictionary "Effective 2D interaction"). Its matrix elements are
H_int = Σ_{j,k,t} W[t, (j−k+t) mod N_φ] c†_{j+t} c†_{k−t} c_k c_j, where
W[t,s] = (1/2A) Σ_{n≡t, m} V e^{−q²/2} ω^{ms}. W is real for a rectangular torus. q = 0 is
dropped: it is the neutralising background. No Madelung or self-image constant is added. That
constant is irrelevant at fixed (N, N_φ), but it matters when energies at different N_φ are
compared (none are compared here). The V_1 model is V(q) = 4πV_1 L_1(q²). It gives the plane
pseudopotential V_m = V_1 δ_{m1} under the dictionary definition.

**Disorder.** H_dis = Σ_i Σ_q e^{−q²/4} U_q e^{iq·R_i}. White noise has
⟨U_q U_{q'}⟩ = (W²/A) δ_{q,−q'}, i.e. ⟨U(r)U(r')⟩ = W² δ(r−r'). This is exactly the
normalisation of Sheng et al. 2003 (refs/sheng-2003-mobility-gap-collapse, the equation after
their Eq. (2)). It is also Wan et al. 2005, Eqs. (4)–(5). W is in units of E_C ℓ_B. The
Gaussian-correlated case multiplies by e^{−q²ξ²/2} (Wan Eq. (6)). q = 0 is omitted because it
is a constant shift. Each seed fixes a unit field; W scales it, so a realisation can be followed
in W.

## How it was checked

All tests are in `test/tr-brute/runtests.jl` (61/61 pass). The quoted numbers are in
`runs/tr-brute/checks.txt` (from `src/tr-brute/checks.jl`).

**Exact analytic results**

| Test | Compared with | Result |
|---|---|---|
| Laughlin zero modes, V_1 model, N_φ = 3N (N = 3, 4, 5) | Exactly 3 zero modes; gap above them | see checks.txt (3 zero modes to 1e-10; first excited > 0.05 V_1) |
| V_1 zero modes for quasiholes, (N, N_φ) = (3, 10), (3, 11), (4, 13) | Torus generalized-Pauli count (N_φ/N)·C(N_φ−2N−1, N−1) = 10, 22, 13; also counted by enumerating periodic (1,3)-admissible patterns | equal (exact counts) |
| Filled-LLL energy | Explicit lattice sum (1/2A) Σ_{q≠0} Ṽ(q)(\|tr ρ(q)\|² − N) | rtol 1e-10 (N_φ = 5, 7) |
| Clean Coulomb 1/3 (N = 4) | θ-independent spectrum and exact 3-fold degeneracy (translation symmetry) | \|ΔE\| < 1e-10, E3−E1 < 1e-10 |
| Filled LLL, N = N_φ = 4, 6, 9, W = 0 and 0.1 | C = 1 | 1 to 1e-8 |
| One electron, N_φ = 6, W = 0.2, 16×16 grid | Each state's C is an integer; the sum over all states is 1 (TKNN/NTW) | integers to 1e-8; sum = 1 (see checks.txt) |
| Kubo cross-check (no overlaps) | C_K = gν − (1/2π)∫ i tr P[∂_aP, ∂_bP] d²θ, in gauge 2, with ∂P from first-order perturbation theory using the analytic ∂H/∂θ (one-body) and full diagonalisation. Compared with the FHS integer for the lowest k states. | agree to 0.02 (one electron, k = 1, 3, 6; interacting N = 3, ν = 1/3, W = 0.08, multiplet) |
| Disorder statistics | ⟨\|U_q\|²⟩ = W²/A | 400 seeds, rtol 0.03 |
| Gauge relations (gauge 1) | H(θa+2π) = Ŝ H Ŝ†; H(θb+2π) = H; Ŝ unitary; H Hermitian | < 1e-11 |

The Kubo offset gν comes from the scalar part e^{−iNθb/N_φ} of the gauge-2 gluing. The connection
P dP is incompatible with that gluing, and adding the scalar 1-form α = i(N/N_φ)(θa/2π)dθb makes
it a global connection. The offset is not fitted: with any other sign or value the N = 1 checks
fail.

**Physics checks (multiplets)**

| System | Expected | Result |
|---|---|---|
| ν = 1/3, V_1 and Coulomb, N = 3 and 4, W = 0, 0.05, 0.1 (seed 5) | Total C of states 1–3 = 1 (Sheng 2003; Wan 2005, Sec. III B, item 1) | C = 1.00000000 on the 6×6 grid in all 12 cases. Kubo (16×16) gives 1.00000 for the six N = 3 cases. The 3×3 sub-grid agrees in 11 of 12; for Coulomb N = 4, W = 0.10 it gives −2 (under-resolved). mindet ≥ 0.71. |
| ν = 2/5 (5-fold), N = 4, N_φ = 10, W = 0, 0.02, 0.05 | C(1–5) = 2 | C = 2 on the 6×6 grid. **The 3×3 sub-grid gives −1.** See "Mesh" below. |
| ν = 2/5, N = 6, N_φ = 15, W = 0.02, 0.05 | C = 2 | C = 2 (6×6 grid) |
| Twist-grid refinement: N = 4, W = 0.06, 12×12 grid with 6×6, 4×4, 3×3 sub-grids | Same integer | all 1. **The 2×2 sub-grid gives 0** (under-resolved; the integer is still an integer). |
| Wilson-loop eigenphases, same data | Winding of Σφ over θ_b = −C (the Wilson product ∏⟨ψ_k\|ψ_{k+1}⟩ has eigenphases ≈ −∮A_a, so its θ_b-winding is −C in the FHS orientation) | −1, i.e. C = 1 |
| Lanczos vs dense, N = 5 (D = 3003), 16 states, W = 0.06, θ = (1.1, 2.3) | Same states | max \|ΔE\| = 5e-15; overlap singular values of the lowest 3 = 1.0000000000 |
| **Independent implementation (cl-ed-torus, `src/cl-ed-torus/cl-ed-torus.jl`)** | Full spectra at θ = 0 for (N, N_φ, W) = (3, 9, 0), (3, 9, 0.2), (4, 12, 0), (4, 12, 0.1), (3, 10, 0.15), same disorder coefficients | max \|ΔE\| ≤ 1.4e-14 over the whole spectrum (`scratch/tr-brute/xcheck_edtorus.jl`; 3 cases in the test suite). cl-ed-torus uses the opposite guiding-centre chirality ([R_x, R_y] = +i), so its potential coefficient U(m, n) equals this node's U(−m, n): the reflection x → −x. Without that map the disordered spectra differ. |

**Mesh requirement (found, not assumed).** In gauge 1 the Berry flux of the clean limit is
concentrated on the column of links that cross θ_a = 2π. These links carry the phase winding of
det Ŝ restricted to the multiplet, which equals gν. Each plaquette phase must stay inside (−π, π],
so the θ_b direction needs more than 2gν points. For 1/3 (gν = 1) a 3×3 grid usually works, but not always (one failure in the checks at W = 0.10). For 2/5
(gν = 2) it aliases to −1. Production uses M = 6 or 8 and records C on both the M×M grid and the
(M/2)×(M/2) sub-grid. A row with disagreement is flagged as not converged. th-no-plateau ⟨1⟩2
(near its line 715) warns that "an integer returned by a discretisation can persist even on an
under-resolved mesh". The 2×2 and 3×3 failures above are concrete instances of this.

**Eigensolver pitfall (found).** Single-vector Lanczos misses exact copies of a degenerate level.
For the clean N = 6, N_φ = 15 (2/5) system it returned a "multiplet" with C = 0, because states
from two different levels were mixed. All clean-limit checks therefore use dense ED. Production
runs have W > 0, which lifts the degeneracies. Lanczos warm starts follow a snake path through
the twist grid, and a Rayleigh–Ritz cleanup is applied in the found space. A missed state would
show up as a small link determinant (`mindet`, recorded per row).

## Results

### Charge pump / spectral flow (second method)
The file is `runs/tr-brute/wilson_flow_N4_Nphi12_W0.06_seed1.csv` (Coulomb, N = 4, W = 0.06, an
8 × 12 grid; FHS C = 1, mindet 0.93). There are three Wilson-loop eigenphases (hybrid Wannier
centres along θ_a). Each moves monotonically by ≈ −2π/3 as θ_b advances by 2π, i.e. as one flux
quantum is threaded through the other cycle. After one cycle the set maps onto itself with the
labels cycled (φ1 → φ3 − 2π, φ2 → φ1, φ3 → φ2). A given centre returns to its start only after
three flux quanta. The sum winds by exactly −2π, which is C = 1 in the FHS orientation. This is
Laughlin's pump in its fractional form: one electron charge per three flux quanta,
shared by the three states. Here it holds for a disordered sample at finite size.
The source sentence is th-no-plateau ⟨1⟩2: "a state may return only after r cycles".

**Status of the statistics.** The heavy jobs (N = 5 with 60 seeds, N = 6, N = 7, the group
statistics for N = 5–6, off-filling for N = 5–6, the donor spectrum) are written and queued in
`bin/heavy` as `tr-brute-{wscan45, wscan6, groups, offfill5, donor, groups6, offfill6, n7}`. The
definitions are in `src/tr-brute/jobs.sh`; `src/tr-brute/jobs2.sh` adds N = 8 but is not queued.
**None of them had started when this node was written.** The queue was then rebuilt with
priorities at 12:00. The numbers below come only from small light runs (2 threads, under 10 min
each): N = 4 (D = 495) and N = 5 (D = 3003). Error bars are one standard error over disorder
realisations. P(C = 1) has binomial errors of about ±0.1–0.15 at these sample sizes. Treat every
number here as **preliminary, small-sample and small-size**. When the queued runs finish,
`src/tr-brute/analyse.jl` regenerates the tables in `runs/tr-brute/summary_*.csv` automatically.

### (1) ν = 1/3: multiplet Chern number and spectral gap against white-noise disorder W
Coulomb interaction, zero thickness, square torus, N_φ = 3N, 6×6 twist grid. C is the total Chern
number of states 1–3. E_s = E_4 − E_3 at θ = 0, averaged over disorder; by gauge 2 this is the
same as a twist average. Files: `runs/tr-brute/wscan_N4_Nphi12_light.csv` and
`wscan_N5_Nphi15_light.csv`; summary in `summary_multiplet.csv`.

| W (E_C ℓ_B) | N=4: n | P(C=1) | ⟨C⟩ | E_s(θ=0) | N=5: n | P(C=1) | ⟨C⟩ | E_s(θ=0) |
|---|---|---|---|---|---|---|---|---|
| 0 (clean) | – | 1 | 1 | 0.0472 | – | 1 | 1 | 0.0631 |
| 0.03 | 10 | 1.00 | 1 | 0.0388 ± 0.0007 | 8 | 1.00 | 1 | 0.0442 ± 0.0012 |
| 0.06 | 10 | 1.00 | 1 | 0.0286 ± 0.0018 | 24 | 1.00 | 1 | 0.0295 ± 0.0009 |
| 0.09 | 10 | 1.00 | 1 | 0.0197 ± 0.0021 | 8 | 1.00 | 1 | 0.0169 ± 0.0023 |
| 0.12 | 10 | 0.90 | 0.90 ± 0.10 | 0.0143 ± 0.0014 | 24 | 0.88 | 0.96 ± 0.07 | 0.0134 ± 0.0009 |
| 0.15 | 10 | 0.90 | 0.90 ± 0.10 | 0.0111 ± 0.0011 | 8 | 0.88 | 0.88 ± 0.13 | 0.0130 ± 0.0022 |
| 0.18 | 10 | 0.60 | 0.80 ± 0.20 | 0.0101 ± 0.0015 | 24 | 0.63 | 0.63 ± 0.10 | 0.0127 ± 0.0011 |
| 0.21 | 10 | 0.50 | 0.70 ± 0.21 | 0.0113 ± 0.0018 | 8 | 0.63 | 0.63 ± 0.18 | 0.0160 ± 0.0031 |
| 0.24 | 10 | 0.40 | 0.60 ± 0.22 | 0.0139 ± 0.0019 | 24 | 0.42 | 0.42 ± 0.10 | 0.0158 ± 0.0016 |
| 0.30 | 10 | 0.50 | 0.70 ± 0.21 | 0.0190 ± 0.0022 | 8 | 0.38 | 0.38 ± 0.18 | 0.0204 ± 0.0045 |

The minimum over the grid, E_s^min, is smallest near W ≈ 0.18: 0.0044 ± 0.0009 (N = 4) and
0.0053 ± 0.0007 (N = 5). It rises again for larger W, where it becomes a level spacing. The
multiplet width E_b (median of the maximum over the grid) grows roughly linearly, from 0.002 at
W = 0.03 to 0.07 at W = 0.3. There are 6 rows with C ≠ 1 at W ≤ 0.15: 3 with C = 0 and 1 with C = 2 at N = 5, and 2 with C = 0 at N = 4. Two of the 6 disagree with the 3×3 sub-grid, and all 6 have E_s^min ≤ 0.0053, so on these rows the gap above the multiplet is small somewhere on the twist torus.

**Comparison with Sheng et al. 2003** (refs/sheng-2003-mobility-gap-collapse; same Hamiltonian
and the same W normalisation; N = 5–8, 100–2000 realisations):
- **Collapse of quantisation.** Sheng: the lowest group always has C = 1 for W < 0.12 (N = 3–8);
  at N = 6, σ_H = e²/3h for W ≤ 0.14 and 0.924 e²/3h at W = 0.17; W_c = 0.22 ± 0.025 from the
  maximum of −Δσ_H/ΔW. Here: C = 1 in every realisation for W ≤ 0.09 (N = 4, 5). There are
  10–12 % failures at W = 0.12–0.15, and the steepest drop of ⟨C⟩ is between W = 0.15 and 0.18
  (N = 5), with ⟨C⟩ ≈ 0.4–0.6 by W = 0.24. **This is qualitatively consistent. It may lie
  slightly below Sheng's W_c, but the samples are too small to separate the two at N = 4–5.**
- **Spectral gap at W = 0.06.** Sheng: E_s = 0.040 ± 0.002, size-independent for N = 5–8. Here:
  0.0286 ± 0.0018 (N = 4) and 0.0295 ± 0.0009 (N = 5), also nearly size-independent. **This is
  a ≈ 30 % discrepancy, and it is unresolved.** The Hamiltonian, the W normalisation (their
  ⟨U_qU_{q'}⟩ = W²δ/A, the same as Wan Eq. (4)), the LLL factor e^{−q²/4} and the unit E_C are
  the same as theirs as written. The clean spectrum agrees exactly with cl-ed-torus. Two
  possible causes have not been checked: Sheng's E_s may be defined at a particular boundary
  condition or ordering, or their W may differ by a factor of order √2 from the formula as
  printed. The latter would also shift W_c. Not established either way.

**What a W means for a sample** (modelled: short-range white noise only, Born approximation,
μ = eħ³/(m*²W²), Sheng 2003 text before their Fig. 4; ε and m* from data/materials). W in units
of E_C ℓ_B = e²/(4πεε₀) does not depend on B. W = 0.03, 0.06, 0.12, 0.18 and 0.22 correspond to
μ_Born = 1.6e6, 4.0e5, 1.0e5, 4.5e4 and 3.0e4 cm²/Vs (`src/tr-brute/analyse.jl`). For a
high-mobility remote-doped sample the mobility is set by long-range scattering, so this map does
not give that sample's W.

### (2) Away from ν = 1/3: is the ground multiplet's Hall conductance still 1/3?
N = 4 with N_φ = 11 (ν = 0.364, one flux quantum fewer) and N_φ = 13 (ν = 0.308, one more).
Twelve seeds per point. At fixed N the area changes with N_φ, so on a fixed physical area this
is a field scan at fixed density with ΔB = Φ₀/A (th-no-plateau ⟨1⟩3). Files:
`runs/tr-brute/offfill_N4_Nphi{11,13}_light.csv`.

| W | N_φ=11: P(C=1) | E_s(θ=0) | E_s^min | N_φ=13: P(C=1) | E_s(θ=0) | E_s^min |
|---|---|---|---|---|---|---|
| 0.03 | 0.92 | 0.0037 ± 0.0004 | 0.0017 | 0.92 | 0.0035 ± 0.0003 | 0.0018 |
| 0.06 | 0.92 | 0.0070 ± 0.0007 | 0.0027 | 0.83 | 0.0068 ± 0.0005 | 0.0034 |
| 0.12 | 0.67 | 0.0125 ± 0.0014 | 0.0041 | 0.67 | 0.0118 ± 0.0012 | 0.0053 |
| 0.18 | 0.75 | 0.0163 ± 0.0020 | 0.0047 | 0.42 | 0.0147 ± 0.0018 | 0.0058 |

In the clean system the lowest level at N_φ = 3N ± 1 is N_φ-fold degenerate (gcd(N, N_φ) = 1),
so no 3-state multiplet is isolated and C(1–3) is undefined. Disorder isolates one: the gap above
it grows ∝ W at small W, about 0.12 W. This is the pinning energy of the extra quasiparticle or
quasihole. It is about 5–10 times smaller than E_s at exact filling. In ≈ 90 % of weak-disorder
realisations the isolated multiplet has C = 1, i.e. σ_xy = −e²/3h one flux quantum away from 1/3.
The other ≈ 10 % have C = 0. Higher W lowers P(C = 1). A mesh check reran 24 rows at N_φ = 13
with a 12×12 grid; the 6×6 Chern number was reproduced in all 24. The 3×3 sub-grid test flags
rows that are in fact converged, so "frac_meshconv" in the summaries is conservative.
**What this does and does not show.** At N = 4 the disorder-pinned quasiparticle keeps the Hall
conductance of the isolated ground multiplet quantised, in most realisations, one flux quantum
off 1/3. That is the brute-force mechanism of a plateau. It does **not** give a plateau width:
±1 flux quantum on this torus is one quasiparticle per sample. A width in the thermodynamic
limit needs a fixed quasiparticle density as N → ∞ (N_φ − 3N ∝ N), and these sizes cannot reach
that. N = 5–6 at ±1 and ±2 flux are queued (`offfill5`, `offfill6`, 8×8 grid).

### (3) Chern numbers of excited groups (mobility-gap indicator), W = 0.06
N = 4, 40 seeds, an 8×8 grid with a 4×4 check. File: `runs/tr-brute/groups_N4_W0.06_light.csv`.
Groups are states (3g−2, 3g−1, 3g) in energy order (Wan 2005 Sec. III B).

| group | P(C=0) | P(C=1) | P(C=2) | other | P_ext = 1−P(1) | mean energy above group 1 | mesh-converged |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 1.00 | 0 | 0 | 0.00 | 0 | 1.00 |
| 2 | 0.05 | 0.925 | 0.025 | 0 | 0.075 | 0.0396 ± 0.0005 | 0.95 |
| 3 | 0.075 | 0.80 | 0.10 | 0.025 | 0.20 | 0.0520 ± 0.0005 | 0.95 |
| 4 | 0.10 | 0.75 | 0.125 | 0.025 | 0.25 | 0.0620 ± 0.0006 | 0.85 |
| 5 | 0.15 | 0.70 | 0.125 | 0.025 | 0.30 | 0.0704 ± 0.0006 | 0.85 |

Sheng 2003, Fig. 2 (W = 0.06; N = 5, 6, 7 with 2000, 1000 and 500 realisations) reports
P(1) = 1 for group 1 and 0.90, 0.91, 0.92 for group 2. Group 3 is ≈ 0.7, and the edge is at
N_g = 3. Here group 2 has P(1) = 0.925 ± 0.04, which agrees. Group 3 has 0.80 ± 0.06, which is
somewhat higher. By Sheng's rule the largest jump in P_ext puts the mobility edge at group 3:
**E_m(N = 4, W = 0.06) = 0.052 ± 0.0005 E_C**. That is a single size, with no extrapolation.
It is **larger than the spectral gap E_s = 0.029** at the same W, which is the
spectral-gap-versus-mobility-gap distinction of Sheng and Wan. The N = 5 and N = 6 group runs
are queued (`groups`, `groups6`).

### Remote-donor disorder on a torus: what the torus can see
`runs/tr-brute/donor_spectrum_test-sheet.csv` comes from the dis-donors **test sheet** (it is not
a real sample). It is a bare, unscreened potential: n = 1e11 cm⁻², 80 nm spacer,
n_bg = 1e14 cm⁻³. At the ν = 1/3 field (B = 12.41 T, ℓ_B = 7.28 nm, E_C = 16.0 meV, ε = 12.35
from data/materials) the potential has an rms of 0.578 E_C, LLL-smeared. A torus with
N_φ = 12–24 has side 63–89 nm. It represents only wavevectors q ≥ 2π/L = 0.72–0.51 ℓ_B⁻¹.
**Only 0.29–0.38 % of the LLL-smeared donor-potential variance lies at those wavevectors.** The
part that the torus does hold has an rms of 0.039–0.042 E_C (N_φ = 12–18). By LLL-smeared
variance this matches white noise with W ≈ 0.10–0.11. The spectral shape is different: the weight
sits at the smallest torus q. Everything at longer wavelength, which is the dominant donor
potential, is a constant across the torus and drops out. Brute-force tori of this size therefore
cannot represent the long-range donor landscape. On these tori the dominant disorder of a
remote-doped sample is absent by construction.

## Unresolved / failed

1. **Statistics and sizes are preliminary.** Production numbers exist only for N = 4 (10–40
   seeds per point) and N = 5 (8–24 seeds). The heavy jobs for N = 5 (60 seeds), N = 6, N = 7,
   the N = 5–6 groups and off-filling, and the donor-spectrum runs are queued but have not run
   (see Results). Nothing has been extrapolated in N. Neither W_c nor E_m has a
   thermodynamic-limit value.
2. **Largest sizes actually reached.** The largest twist-grid Chern computation is N = 6,
   N_φ = 15 (2/5, D = 5005). For ν = 1/3 the largest are N = 5, N_φ = 15 (D = 3003) and
   N = 4, N_φ = 13 off filling. A single Lanczos for 16 states takes about 0.27 s at N = 5 (D = 3003, unloaded). N = 6,
   N_φ = 18 (D = 18 564) has only been timed with an earlier, slower matvec. N = 7 (D = 116 280) and N = 8 (D = 735 471) are set up but not run.
   The memory estimate for N = 8 is about 2 GB for H_int, 0.6 GB for the hop table and 0.75 GB
   of Krylov space per realisation. The time estimate is about 1 min per twist point per thread,
   so a 4×4 grid takes about 1 h per realisation (`jobs2.sh`).
3. **E_s discrepancy with Sheng 2003** (≈ 30 % at W = 0.06). Unresolved; see Results (1).
4. **2/5.** The 5-state multiplet has C = 2 at N = 4 (clean and W ≤ 0.05) and at N = 6
   (W = 0.02, 0.05). No disorder scan was done.
5. **Remote-donor disorder.** The donor spectrum is the dis-donors *test sheet*, bare and
   unscreened. Feeding it in assumes Gaussian statistics (modelled). On these tori it reduces to
   a weak short-wavelength residue of about 0.04 E_C rms (see the donor subsection). The physical
   long-range landscape cannot be represented in brute force at these sizes. A screened map
   (dis-screening) was not used.
6. **Thickness and LL mixing.** The Fang–Howard option exists (`beta=`) but was not run. LL
   mixing is not included.
7. **What finite size establishes** (th-no-plateau, (NP.5), ⟨1⟩2, ⟨1⟩3, NP13). Each C here is an
   exact integer of the bundle of the chosen H(θ) sector at that size. It is checked by sub-grid
   agreement, by mindet, and, where computed, by Kubo. It gives only the *twist-averaged*
   adiabatic Hall response of the equal mixture P/3 at that size. It does not give:
   - the fixed-twist conductance;
   - the thermodynamic-limit conductance, since the gap may close as N grows;
   - ρ_xx, or anything at finite T;
   - a plateau width in B.

   The many-body mobility-gap statement (Hastings 2010, NP13) is not verified by a
   finite-size gap or by Chern statistics. P_ext and E_m are heuristics (Sheng/Wan) and not
   theorems. The off-filling result shows the mechanism, pinned quasiparticles with a quantised
   ground multiplet, but at one quasiparticle per sample. None of these numbers can feed the
   north-star plot directly. At most they are a stage-3 consistency check for the
   short-range-disorder regime.
8. **Lanczos and exact degeneracy.** Single-vector Lanczos misses exact degeneracies. Clean
   checks use dense ED. A block-Lanczos path (KrylovKit `BlockLanczos`) is wired in
   (`lowest_states` with a matrix `x0`) but is untested.
9. **Heavy-queue incident.** At the 12:00 migration to the priority queue, all migrated waiters
   (this node's and other nodes') disappeared from `runs/logs/heavy-q/waiting` without starting.
   This node's jobs were re-queued at 12:07 (prio 50, 5 threads each).

## Proposed dictionary entries

- **Many-body Chern number (torus).** C of an isolated group of g states is the first Chern
  number of its rank-g bundle over the twist torus [0, 2π)². It is normalised so that the filled
  LLL has C = +1. The twist-averaged Hall conductance of the equal mixture P/g is
  σ_xy = −(C/g) e²/h in the dictionary sign convention (th-no-plateau, NP.5).
- **Disorder strength W (white noise).** ⟨U(r)U(r')⟩ = W² δ(r − r'), with W in E_C ℓ_B (Sheng
  et al. 2003). The LLL-smeared rms is W/√(2π) in the thermodynamic limit.
- **Spectral gap E_s and bandwidth E_b (torus, disorder).** E_s = E_{g+1} − E_g. E_b = E_g − E_1.
  They are quoted at θ = 0 or as min / max over the twist grid, and the choice is stated.

## References fetched
- `refs/sheng-2003-mobility-gap-collapse/`: Sheng, Wan, Rezayi, Yang, Bhatt, Haldane, PRL 90, 256802 (2003), arXiv cond-mat/0302533 (PDF + source).
- `refs/wan-2005-mobility-gap-thickness/`: Wan, Sheng, Rezayi, Yang, Bhatt, Haldane, PRB 72, 075325 (2005), arXiv cond-mat/0505530 (PDF + source).
- `refs/fukui-2005-chern-discretized/`: Fukui, Hatsugai, Suzuki, J. Phys. Soc. Jpn. 74, 1674 (2005), arXiv cond-mat/0503172 (PDF + source).
