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
| `test/tr-brute/runtests.jl` | The test suite: 58 tests, about 80 s on 2 threads on a loaded machine. |

The node does not use cl-ed-torus. That node was a skeleton when this work started, so this node
has its own implementation. A cross-check against cl-ed-torus is still open.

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

All tests are in `test/tr-brute/runtests.jl` (58/58 pass). The quoted numbers are in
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
| ν = 1/3, V_1 and Coulomb, N = 3 and 4, W = 0, 0.05, 0.1 (seed 5) | Total C of states 1–3 = 1 (Sheng 2003; Wan 2005, Sec. III B, item 1) | see checks.txt (C = 1 on the 6×6 and 3×3 grids) |
| ν = 2/5 (5-fold), N = 4, N_φ = 10, W = 0, 0.02, 0.05 | C(1–5) = 2 | C = 2 on the 6×6 grid. **The 3×3 sub-grid gives −1.** See "Mesh" below. |
| ν = 2/5, N = 6, N_φ = 15, W = 0.02, 0.05 | C = 2 | C = 2 (6×6 grid) |
| Twist-grid refinement: N = 4, W = 0.06, 12×12 grid with 6×6, 4×4, 3×3 sub-grids | Same integer | all 1. **The 2×2 sub-grid gives 0** (under-resolved; the integer is still an integer). |
| Wilson-loop eigenphases, same data | Winding of Σφ over θ_b = −C (the Wilson product ∏⟨ψ_k\|ψ_{k+1}⟩ has eigenphases ≈ −∮A_a, so its θ_b-winding is −C in the FHS orientation) | −1, i.e. C = 1 |
| Lanczos vs dense, N = 5 (D = 3003), 16 states, W = 0.06, θ = (1.1, 2.3) | Same states | max \|ΔE\| = 5e-15; overlap singular values of the lowest 3 = 1.0000000000 |
| **Independent implementation (cl-ed-torus, `src/cl-ed-torus/cl-ed-torus.jl`)** | Full spectra at θ = 0 for (N, N_φ, W) = (3, 9, 0), (3, 9, 0.2), (4, 12, 0), (4, 12, 0.1), (3, 10, 0.15), same disorder coefficients | max \|ΔE\| ≤ 1.4e-14 over the whole spectrum (`scratch/tr-brute/xcheck_edtorus.jl`; 3 cases in the test suite). cl-ed-torus uses the opposite guiding-centre chirality ([R_x, R_y] = +i), so its potential coefficient U(m, n) equals this node's U(−m, n): the reflection x → −x. Without that map the disordered spectra differ. |

**Mesh requirement (found, not assumed).** In gauge 1 the Berry flux of the clean limit is
concentrated on the column of links that cross θ_a = 2π. These links carry the phase winding of
det Ŝ restricted to the multiplet, which equals gν. Each plaquette phase must stay inside (−π, π],
so the θ_b direction needs more than 2gν points. For 1/3 (gν = 1) a 3×3 grid works. For 2/5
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

(Heavy runs in progress through `bin/heavy`; this section is filled from `runs/tr-brute/*.csv` by
`src/tr-brute/analyse.jl`.)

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

(in progress)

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
