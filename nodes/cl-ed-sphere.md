# cl-ed-sphere — exact diagonalisation on the Haldane sphere

Status: **draft**. Worker: Opus 5.5. Nothing here is established until reviewed.

## HANDOFF (wind-up, 2026-12-07 ~13:15)

**1. Done and checked**
- The code is complete under `src/cl-ed-sphere/`. Test suite `test/cl-ed-sphere/runtests.jl`: **287/287 pass**, taking 4.6 min CPU (9 min wall at load ≈ 50; the 2-minute target is not shown).
- Reproduces Fano–Ortolani–Colombo 1986 (1/3: E/N and neutral gaps for N = 4–10; qh/qp from Tables II/III; 1/5 from Tables V–VI) to the last printed digit.
- Morf 2002 N = 4–6 extrapolation: qh/qp/gap = 0.07573 / 0.02672 / 0.10245 against the published 0.0757 / 0.0267 / 0.1024.
- ν = 1: ε = −0.626657 (exact). Agrees with cl-ed-sphere-b to 10 decimals on 30 sectors; the th-pseudopotentials cross-check passes.
- Light production runs (N ≤ 10 for 1/3) are in `runs/cl-ed-sphere/`; the analysis has been run.
- Zero-thickness, lowest-LL (LLL) charge gaps, extrapolated linearly in 1/N (quadratic fit in brackets): 1/3 0.1014 (0.0984), 2/5 0.0519 (0.0490), 2/3 0.1037, 1/5 0.0222. These are fits, not error-barred results.
- Fang–Howard 1/b = 1 ℓ_B at 1/3: gap 0.0665. LL1 at 1/3 is unreliable. Details in Results.

**2. Half-done**
- The heavy runs (larger N) have not produced data yet.
- The Results tables reflect the light runs only.
- 3/7 and 2/7 extrapolations are unstable (only three sizes).
- The th-gaps reconciliation has not started.
- The node has not been reviewed.

**3. Heavy jobs** (at wind-up: one running, nine queued; all `bin/heavy cl-ed-sphere-<g> 8 4 -- src/cl-ed-sphere/jobs.sh <g>`)
- Running: `lll2`, started 12:39, priority 20, no rows written yet. It is the ν = 1/3 ground state at N = 12 (dim ≈ 8·10⁶); expect more than 1 h on 4 threads. Log: `runs/logs/heavy-cl-ed-sphere-lll2.log`.
- Queued at priority 20: `lll1`, `lll2q`, `fh2`, `ll2`, `lll3`, `fh1`.
- Queued at priority 50: `lll1b`, `lll3b`, `fh1b`.
- What each group computes is listed in `src/cl-ed-sphere/jobs.sh`.
- Rows are flushed one at a time to `runs/cl-ed-sphere/raw/<case>_N<a>-<b>[_what].csv`, so a killed job keeps its finished rows.
- To resume a group that died or was withdrawn:
  `HEAVY_PRIO=20 setsid nohup bin/heavy cl-ed-sphere-<g> 8 4 -- src/cl-ed-sphere/jobs.sh <g> >/dev/null 2>&1 </dev/null &`
  Before rerunning, delete any partial raw CSV for that case, so the light-run rows are kept in the deduplication.
- Analysis after any group ends:
  `bin/light -- julia --project=. src/cl-ed-sphere/analysis.jl`
  then `bin/light -- julia --project=. scratch/cl-ed-sphere/tables.jl` (writes `scratch/cl-ed-sphere/tables.md`)
  then `python3 scratch/cl-ed-sphere/splice.py` (refreshes the tables between the TABLES markers below).
- Then update by hand: the "Key comparisons" table, the largest sizes reached, and the cost scaling from `runs/cl-ed-sphere/cost.csv`.

**4. Next steps**
1. Collect the heavy results and rerun the analysis as above.
2. Add the cost-scaling table.
3. Send the node to review (a different model).
4. Reconcile the charge-gap definition with th-gaps.
5. Decide on the chord vs planar prescription (H1; the difference is large in LL1).
6. Use L_z → −L_z and particle–hole (PH) symmetry to reach larger N.

## Statement

A Julia ED code on the Haldane sphere (`src/cl-ed-sphere/`) for N electrons in one Landau level
(n = 0 or 1) at monopole strength 2Q (dictionary: sphere, shift, gaps), with

- the flux from the shift table, decided in one place (`shift.jl`) for every fraction used;
- pair pseudopotentials V_L for Coulomb and for Coulomb × a layer form factor (Fang–Howard,
  square well), LL n = 0, 1, plus planar pseudopotentials of any V(q);
- spin-polarised by default; a spinful option (S_z sectors, Zeeman term, ⟨S²⟩) for small systems;
  a three-body hook (Σ_L V3_L P_L) for later LL-mixing terms;
- L_z sectors; total L of every eigenstate from ⟨L²⟩ (cross-checked with the L_z counting trick);
- ground-state energies with the background term, energies per particle in the thermodynamic
  convention, neutral gaps, quasihole/quasiparticle energies and charge gaps (Morf et al. 2002
  recipe), L-resolved low-lying spectra;
- production CSVs in `runs/cl-ed-sphere/`.

## What was built

| Path | Content |
|---|---|
| `src/cl-ed-sphere/cl-ed-sphere.jl` | module `ClEdSphere` (include this file; API listed at its top) |
| `src/cl-ed-sphere/shift.jl` | the only shift logic: CF, reverse-flux and PH-conjugate families, 2l = N/ν − S |
| `src/cl-ed-sphere/pseudopotentials.jl` | layer profiles, g(u), F(q), Legendre coefficients c_k, sphere V_L (Wooten–Macek eq. (10)), planar V_m^{(n)}, background energy |
| `src/cl-ed-sphere/basis.jl` | bit-string Fock bases: spin-polarised (O(1) Lin-table index), spinful (binary search) |
| `src/cl-ed-sphere/hamiltonian.jl` | two- and three-body term tables; matrix-free multithreaded H·x; sparse CSC assembly |
| `src/cl-ed-sphere/solve.jl` | `SphereProblem`, Lanczos (KrylovKit; dense below dim 600; sparse ≤ 4·10⁵; matrix-free above), L₊, S₊, ⟨L²⟩, ⟨S²⟩, counting trick |
| `src/cl-ed-sphere/gaps.jl` | ground state, neutral gap, quasihole/quasiparticle states, Morf charge gaps, Fano-convention check, 1/N fits |
| `src/cl-ed-sphere/production.jl`, `jobs.sh`, `analysis.jl` | production driver, heavy-job groups, post-processing |
| `test/cl-ed-sphere/runtests.jl` | tests (below) |
| `runs/cl-ed-sphere/` | `raw/*.csv` (one file per run), `spectra.csv`, `charge_gaps.csv`, `extrapolations.csv`, `cost.csv` |

Minimal use from another node:

```julia
include("src/cl-ed-sphere/cl-ed-sphere.jl"); using .ClEdSphere
st  = state_for(2//5); N = 10; tq = flux(st, N)          # 2Q = 21
V   = pseudopotentials(tq; n = 0, profile = FangHoward(1.0))   # V[L+1], L = 0..2l, E_C
sp  = sector_spectrum(SphereProblem(N, tq, V); nev = 4)  # energies (background incl.), L of each
H   = hamiltonian(SphereProblem(N, tq, V), 0)            # SphereHamiltonian: mul!(y,H,x), sparse_matrix(H)
```

## Shift (the rule that sank the first attempt)

Dictionary: Ν_φ = 2Q = ν⁻¹N − S. In LL n the shell has l = Q + n and the rule applies to 2l
(the partially filled level is the shell); `flux(st, N; n)` returns 2Q = 2l − 2n.

Derivation of the families used (composite-fermion construction, done here, not quoted):
attaching 2s flux quanta to each electron gives CFs in an effective monopole 2Q* = 2Q − 2s(N − 1).
Filling p Λ levels, the k-th of which (k = 0..p−1) has 2(Q* + k) + 1 orbitals, needs
N = Σ_k (2Q* + 2k + 1) = p·2Q* + p², i.e. 2Q* = N/p − p. Hence
2Q = N(2sp + 1)/p − (p + 2s): ν = p/(2sp+1), **S = p + 2s**.
With the effective field reversed, |2Q*| = N/p − p, 2Q* = −(N/p − p) and
2Q = N(2sp − 1)/p − (2s − p): ν = p/(2sp−1), **S = 2s − p**.
For s = 1 these are the dictionary values (Laughlin 1/m: p = 1, s = (m−1)/2, S = m; Jain
p/(2p+1): S = p + 2; reverse p/(2p−1): S = 2 − p).
Particle–hole conjugate within one LL: holes N_h = 2l + 1 − N form the state (ν, S), so
2l = N_h/ν − S, N = 2l + 1 − N_h ⇒ 2l = N/(1−ν) − (1 − νS)/(1 − ν): **S' = (1 − νS)/(1 − ν)**.
Check: PH of 1/3 gives S' = 0 = reverse-flux 2/3; PH of 2/5 gives S' = −1 = reverse-flux 3/5.

| ν | family | S | 2Q at the sizes used |
|---|---|---|---|
| 1/3 | Laughlin (CF p=1, s=1) | 3 | 3N − 3 |
| 2/5 | CF p=2, s=1 | 4 | 5N/2 − 4 (N even) |
| 3/7 | CF p=3, s=1 | 5 | 7N/3 − 5 (N ≡ 0 mod 3) |
| 2/3 | reverse p=2, s=1 (= PH of 1/3) | 0 | 3N/2 (N even) |
| 1/5 | Laughlin (CF p=1, s=2) | 5 | 5N − 5 |
| 2/7 | reverse p=2, s=2 | 2 | 7N/2 − 2 (N even) |

Quasihole (+) / quasiparticle (−) states: 2S0 ± 1/p at fixed N (Morf et al. 2002 eq. (4), stated
there for p/(2p+1); used here for every family with its own p). Elementary charge q = ν/p.

## Interaction on the sphere

Units: E_C and ℓ_B of the sphere (R = √Q ℓ_B), as in the dictionary and in Fano et al. (1986).

**Pair energies.** The interaction as a function of the angle between the two electrons is
expanded V(θ) = Σ_k c_k P_k(cos θ); then (Wooten & Macek 2014, arXiv:1408.5379, eq. (10), read in
`refs/wooten-2014-sphere-1408.5379`; their V_k = √Q c_k)

V_L = (−1)^{2Q+L} (2l+1)² Σ_{k=0}^{2l} c_k {L l l; k l l} (l k l; −Q 0 Q)²,  l = Q + n.

Coulomb at chord distance r = 2R sin(θ/2): 1/r = (1/R) Σ_k P_k(cos θ), c_k = 1/√Q.

**Finite thickness (choice made here, prescription `:chord`).** The layer interaction is the 3D
Coulomb interaction averaged over the subband density ρ_z of both electrons, evaluated with the
in-plane separation replaced by the chord: V(r) = ∫∫dz dz' ρ(z)ρ(z')/√(r² + (z−z')²) =
∫_0^∞ du g(u)/√(r² + u²), g(u) = 2∫dz ρ(z)ρ(z+u). Its 2D Fourier transform is the dictionary's
2πF(q)/q with F(q) = ∫ g(u) e^{−qu} du (equal to the dictionary double integral). Exact
Legendre expansion: with a = (u + √(u² + 4R²))/2 and b = a − u one has ab = R² and
a² + b² − 2ab cos θ = r² + u², so 1/√(r²+u²) = Σ_k (b^k/a^{k+1}) P_k(cos θ) and
c_k = ∫_0^∞ du g(u) b^k/a^{k+1}. g is tabulated once on a 400-point Gauss rule (normalisation
checked to 1e−8). Profiles: Fang–Howard ρ = (b³/2)z²e^{−bz} (parameter 1/b, in ℓ_B); square well
ρ = (2/w) sin²(πz/w). Higher LL: the same c_k with l = Q + 1 in V_L (the LL enters only through the
monopole harmonics of the shell). Alternative prescription `:planar`: planar V_m^{(n)} of any V(q)
(dictionary formula, computed by quadrature) placed on the sphere as V_L := V_{m=2l−L}; it agrees
with `:chord` only as Q → ∞.

Hypothesis **H1 (sphere prescription for thickness and LL n)**: the chord-distance layer
interaction is one of several finite-size continuations of the planar interaction; all agree as
N → ∞. Known error: none quantified here beyond the large-Q convergence tests; the difference between
`:chord` and `:planar` at the production sizes is a measure of it (to be tabulated).

**Background.** A uniform neutralising charge on the sphere couples only through c_0:
E_bg = −N²c_0/2 (electron–background −N²c_0, background–background +N²c_0/2); Coulomb:
−N²/(2√Q), the shift used by Fano et al. (ground-truth row ED001 notes). c_0 is also recovered from
all V_L by the sum rule Σ_L (2L+1) V_L = (2l+1)² c_0 (tested). Every reported energy includes E_bg.

**Thermodynamic convention.** ε(N) = (E/N)·√(ν·2Q/N): energy per particle in units e²/(εℓ_0) of the
infinite system at the same density (Morf et al. 2002, Sec. III, first paragraph:
ℓ'_0 = √((1/2πn_S)(N/2S)) on the sphere vs ℓ_0 = √(ν/2πn_S)). For LL1, ν is the partial filling of
the n = 1 level and 2Q the true monopole.

**Charge gap** (Morf et al. 2002 eqs. (5)–(8)): e±(N) = E'(2S0 ± 1/p) − E'(2S0), E' the rescaled
total energies; A_q = −q²√(ν/2N) (eq. (6): a localised charge q with its compensating charge spread
over the sphere); ẽ± = e± − A_q; gap ẽ+ + ẽ−. When 2S0 is not an integer (p > 1 at the N where
2S0 ± 1/p are), E'(2S0) = N ε(N) with ε interpolated linearly in 1/N between the nearest computed
ground states — hypothesis **H2 (interpolation)**; Morf et al. "interpolate (or extrapolate for the
largest system sizes)" without giving the form. Node `th-gaps` fixes the project's definitions; this
recipe is to be reconciled with it.

## How it was checked

Suite: `JULIA_NUM_THREADS=2 julia --project=. test/cl-ed-sphere/runtests.jl` — **287/287 pass**
(2026-12-07). Timing: 4 min 37 s CPU (user), 9 min wall, measured while the laptop ran at load
average ≈ 50 (≈ 20 other agents); most of the CPU is Julia compilation. The brief's "< 2 min on
2 threads" is therefore **not demonstrated**; on an idle machine it should be close, unverified.
Ground-truth rows are read only if the string "UNVERIFIED" appears nowhere in the row (advisor
ruling); otherwise the comparison is skipped and reported, never asserted.

Numbers below from the suite and from `scratch/cl-ed-sphere/report_checks.jl` (same code).

**1. Exact / analytic.**
- Shift: S for 1/3, 1/5, 2/5, 3/7, 4/9, 2/3, 3/5, 2/7, 2/9 (dictionary values for s = 1);
  2Q = 16 for 2/5 at N = 8 (and ≠ 15, the first attempt's value); PH conjugate of 1/3 (2/5) equals
  reverse-flux 2/3 (3/5); (N_h, 2Q) of 1/3 ↔ (2Q+1−N_h, 2Q) of 2/3 for N_h = 3..8; the CF
  condition N = p(2Q* + p) (resp. |2Q*| = N/p − p) re-checked for p ≤ 4, s ≤ 2; LL1 flux.
- N = 2: every eigenvalue equals V_L, with the allowed L only (2l − L odd), for Coulomb LL0
  (2Q = 9), LL1 (2Q = 8) and square well w = 1.5 ℓ_B (2Q = 7); |ΔE| < 1e−11. Spinful N = 2, S_z = 0:
  all L appear, S = 1 for odd 2l − L, S = 0 for even.
- Laughlin zero modes: V_1-only at 2Q = 3(N−1), N = 4..7: unique E = 0 (|E| < 1e−10), L = 0, gap
  > 1e−3. V_1, V_3 at 2Q = 5(N−1), N = 4, 5: same. Two quasiholes at 2Q = 3(N−1)+2, N = 4: exactly 3
  zero modes in L_z = 0 (= bosonic pair of l = N/2 quasiholes: L = 4, 2, 0).
- Three-body hook: projector onto the closest-packed fermion triple (L = 3l − 3) has the
  Moore–Read zero mode at 2Q = 2N − 3, N = 6, 8: unique E = 0, L = 0.
- Hermiticity ‖H − Hᵀ‖ < 1e−13 (two- and three-body); matrix-free H·x = sparse H·x (< 1e−12);
  [H, L₊] = 0 (‖L₊Hx − HL₊x‖ < 1e−11); Lin-table index is a bijection; L_z-sector dimension equals a
  brute-force count.
- ⟨L²⟩ gives integer L to < 1e−6 and agrees with the L_z counting trick for the 6 lowest
  multiplets (N = 6, 2Q = 15).
- PH symmetry: spectra relative to the ground state of N and 2l+1−N agree to < 1e−9 with the same
  L labels (LLL 2Q = 9, 11; LL1 2Q = 7).
- Pseudopotentials: sum rule Σ(2L+1)V_L = (2l+1)²/√Q (Coulomb, n = 0, 1) to 1e−12; planar Coulomb
  quadrature = Γ(m+½)/(2 m!) to 1e−9; sphere → plane for n = 0, 1 at 2Q = 20, 40, 80 with error
  falling ∝ 1/Q (max error over m = 1, 3, 5 at 2Q = 80 below 0.02); thickness c_k = direct Legendre
  projection of V(chord) (k = 0, 1, 4; 2e−5); F(0) = 1; thin-layer limit (1/b = 0.002) → Coulomb.
- ν = 1: filled-LLL ε(N) (N = 20..40, quadratic in 1/N) → −0.626657, exact −½√(π/2) = −0.626657
  (derived: E_x/N = −(n/2)∫d²r r⁻¹ e^{−r²/2}, n = 1/2π). Single hole ẽ₁⁺(N) = e₁⁺ + 1/√(2N) →
  0.313333 vs ¼√(π/2) = 0.313329 (Morf et al. 2002 eq. (9) and Fig. 1 caption).

**2. Ground truth (`ground-truth/`, all rows used are verified).**

Fano, Ortolani & Colombo, PRB 34, 2670 (1986), ν = 1/3 (ED rows), ours vs theirs:

| N | E/N (Table I) | ours | Δ_n (Table IV) | ours (L) |
|---|---|---|---|---|
| 4 | −0.475024 | −0.475024 | 0.09353 | 0.09353 (3) |
| 5 | −0.459510 | −0.459510 | 0.09311 | 0.09312 (3) |
| 6 | −0.450173 | −0.450173 | 0.08204 | 0.08203 (4) |
| 7 | −0.443735 | −0.443735 | 0.08083 | 0.08083 (4) |
| 8 | −0.439096 | −0.439096 | 0.0816 | 0.08160 (5) |
| 9 | −0.435591 | −0.435591 | 0.0763 | 0.07630 (5) |
| 10 | −0.43284 | −0.432841 | — | 0.07471 (5) |

Quasihole / quasiparticle proper energies (Tables II, III; Fano's fixed-R convention, decoded in
the ED025/ED033 notes): N = 4..9 qh 0.037821, 0.035489, 0.033623, 0.032574, 0.031715, 0.031026 and
qp 0.104693, 0.098959, 0.093635, 0.091014, 0.088775, 0.087000 — equal to the table to ±1 in the
last digit. ν = 1/5 (Tables V–VI): E/N at N = 4, 5, 6 = −0.377578, −0.365134, −0.358716 (exact
match); qh 0.010551, 0.010336, 0.008493 vs 0.010550, 0.010336, 0.008494.
Asserted tolerances: 2e−6 (energies), 2e−5 (gaps).

Sphere Coulomb pseudopotentials (PP081–084, 2S = 9; PP093–096, 2S = 30) to 2e−8. Planar
Fang–Howard (b = 1/ℓ_B, m = 1, 3: PP049, PP051) to 1e−7 and square well (d = 2ℓ_B, m = 1: PP064)
to 1e−6, with our F(q) computed numerically from ρ_z.

Morf et al. (2002) p. 4: linear 1/N extrapolation of N = 4, 5, 6 with their recipe gives
ε̃⁻ = 0.07573 (they: ≈ 0.0757), ε̃⁺ = 0.02672 (≈ 0.0267), gap 0.10245 (≈ 0.1024; GT004).

**3. Independent implementation.** Node `th-pseudopotentials`' reference code
(`src/th-pseudopotentials/th-pseudopotentials.jl`, another author, draft): its Fano–Ortolani–Colombo
binomial closed form equals our 6j/3j sum for 2Q = 9, 21, 30, all L (rtol 1e−11); its two-layer
chord coefficient equals our b^k/a^{k+1}; its `sphere_channels` with our c_k gives our V_L for
Fang–Howard in LL0 and LL1 (1e−11); its closed-form F(q) (Fang–Howard, square well) equals our
numerical F from ρ_z (1e−7); its planar LL1 Coulomb closed form equals our quadrature (1e−8).
Node `cl-ed-sphere-b` (independent Python sphere ED, another author) ran this code against its own
(`runs/cl-ed-sphere-b/comparison_main.csv` vs `benchmark.csv`, read here on 2026-12-07): 30 sectors
(ν = 1/3 ground, quasihole and quasiparticle fluxes; 1/5, 2/3, 2/5, 3/7 ground; N ≤ 10): interaction
energies, the five lowest multiplet energies and their L agree to all 10 printed decimals.

## Results

All numbers: Coulomb (× layer form factor where stated), spin-polarised, single LL, no LL mixing,
no disorder; E_C units. Files (`runs/cl-ed-sphere/`): `raw/<case>_N<a>-<b>[_what].csv` (one per run,
header with commit and parameters), `spectra.csv` (all rows merged; columns ν, N, 2Q, 2l, S, LL,
thickness model, width, sector, L, energy, energy_rescaled, E_per_particle, gap type, level, dim,
seconds), `charge_gaps.csv`, `extrapolations.csv`, `cost.csv`, `spinful_demo.csv`. Thickness case:
Fang–Howard with 1/b = 1 ℓ_B (⟨z⟩ = 3ℓ_B; chosen as an illustrative thick layer, **not** a sample
value — the sample's profile is for th-model / dis-donors). LL1 = n = 1 level at ν = 1/3 of that level.

Column meanings in the tables: ε = rescaled ground-state energy per particle; Δ_n = neutral gap
(lowest multiplet above the L = 0 ground state at the same N, 2Q), in the sphere's E_C and rescaled
by √(ν2Q/N); L_exc its L; ẽ_qh, ẽ_qp = Morf-corrected quasihole / quasiparticle energies (eq. (7));
their sum at equal N is the finite-N charge-gap estimator. **Individual ẽ± depend on the
background/chemical-potential convention; only their sum is a gap.** Extrapolations are least-squares
fits in 1/N; "linear vs quadratic" spread is a lower bound on the extrapolation error, not an error bar.

Key comparisons (zero thickness, LLL) — sizes N ≤ 10–18 from the light runs; the heavy runs below
add N = 11–12 (1/3), 13–14 (2/5), 14–15 (3/7), 19–22 (2/3), 8–9 (1/5), 9–10 (2/7):

| ν | ε (lin / quad fit) | ẽ_qh + ẽ_qp extrapolated (lin / quad) | Morf et al. 2002 gap | sizes |
|---|---|---|---|---|
| 1/3 | −0.41015 / −0.41038 | 0.1014 / 0.0984 | 0.1012 (N ≤ 12) | 4–10 |
| 2/5 | −0.43288 / −0.43339 | 0.0519 / 0.0490 | 0.0523 (N = 5,7,9), 0.0500 (7–15) | 5–11 |
| 3/7 | −0.44211 / −0.44326 | qh 0.0080/0.0133 + qp 0.0278/0.0438 (3 sizes each; unreliable) | 0.035 | 5–13 |
| 2/3 | −0.51821 / −0.51853 | 0.1037 / 0.0997 | — (PH of 1/3) | 5–18 |
| 1/5 | (sizes 3–7 only) | 0.0222 / 0.0188 | — (Fano: 0.0244) | 4–7 |
| 2/7 | (too few sizes) | 0.0103 / 0.0004 (3 sizes; unreliable) | — | 5–9 |

Thickness (FH 1/b = 1ℓ_B): 1/3 gap 0.0665 / 0.0644 (−34 %), ε = −0.2380; 2/5 gap 0.0331 / 0.0316;
2/3 0.0689 / 0.0655; 1/5 0.0175 / 0.0158. Prescription dependence (H1), N = 8 at 1/3: FH chord
ε = −0.231371, Δ_n = 0.04187; FH planar ε = −0.225169, Δ_n = 0.04123 (−1.5 %).

LL1, ν = 1/3: the ground state is L = 0 at every N = 3..10 but the neutral gap is erratic
(0.0006–0.045, smallest at N = 7, 8) and the quasihole energy changes sign; no extrapolation is
meaningful at these sizes. Prescription dependence is large here: N = 8 chord Δ_n = 0.00680,
planar Δ_n = 0.01251.

Spinful demo (E_Z = 0): ν = 1/3 at 2Q = 3N−3, N = 3..6: ground state L = 0, S = N/2 (fully
polarised); lowest excitation L = 1, S = N/2 − 1, gap 0.0210, 0.0138, 0.0107, 0.0085. ν = 2/3 at
the spin-singlet flux 2Q = 3N/2 − 1, N = 4, 6, 8: ground state L = 0, S = 0.

<!-- TABLES START -->
### Per-size tables (generated by scratch/cl-ed-sphere/tables.jl from runs/cl-ed-sphere/)

**ν = 1//3, LL 0, fang-howard (width 1.0 ℓ_B)**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 6 | 5 | -0.218604 | 0.05343 | 0.04363 | 2.0 | 0.00960 | 0.08384 | 0.09344 |
| 4 | 9 | 18 | -0.224315 | 0.04633 | 0.04013 | 3.0 | 0.00902 | 0.07726 | 0.08628 |
| 5 | 12 | 73 | -0.227198 | 0.04577 | 0.04094 | 3.0 | 0.00870 | 0.07432 | 0.08302 |
| 6 | 15 | 338 | -0.229144 | 0.04247 | 0.03877 | 4.0 | 0.00811 | 0.07169 | 0.07980 |
| 7 | 18 | 1656 | -0.230424 | 0.04154 | 0.03845 | 4.0 | 0.00782 | 0.07028 | 0.07810 |
| 8 | 21 | 8512 | -0.231371 | 0.04187 | 0.03916 | 4.0 | 0.00751 | 0.06907 | 0.07658 |
| 9 | 24 | 45207 | -0.232096 | 0.04034 | 0.03803 | 5.0 | 0.00723 | 0.06809 | 0.07532 |
| 10 | 27 | 246448 | -0.232666 | 0.03917 | 0.03716 | 5.0 | 0.00700 | 0.06734 | 0.07435 |

- E_per_particle: linear -0.23797, quadratic -0.23756 (sizes 6 7 8 9 10)

- e_corr_qh: linear 0.00576, quadratic 0.00432 (sizes 4 5 6 7 8 9 10)

- e_corr_qp: linear 0.06070, quadratic 0.06006 (sizes 4 5 6 7 8 9 10)

- charge_gap: linear 0.06646, quadratic 0.06438 (sizes 4 5 6 7 8 9 10)

**ν = 1//3, LL 0, zero**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 6 | 5 | -0.411334 | 0.11899 | 0.09716 | 2.0 | 0.03487 | 0.09771 | 0.13258 |
| 4 | 9 | 18 | -0.411383 | 0.09353 | 0.08100 | 3.0 | 0.03275 | 0.09067 | 0.12342 |
| 5 | 12 | 73 | -0.410998 | 0.09312 | 0.08329 | 3.0 | 0.03174 | 0.08851 | 0.12025 |
| 6 | 15 | 338 | -0.410950 | 0.08203 | 0.07489 | 4.0 | 0.03069 | 0.08548 | 0.11617 |
| 7 | 18 | 1656 | -0.410819 | 0.08083 | 0.07483 | 4.0 | 0.03016 | 0.08426 | 0.11442 |
| 8 | 21 | 8512 | -0.410736 | 0.08160 | 0.07633 | 5.0 | 0.02967 | 0.08304 | 0.11271 |
| 9 | 24 | 45207 | -0.410679 | 0.07630 | 0.07194 | 5.0 | 0.02925 | 0.08202 | 0.11128 |
| 10 | 27 | 246448 | -0.410629 | 0.07471 | 0.07088 | 5.0 | 0.02894 | 0.08128 | 0.11021 |

- E_per_particle: linear -0.41015, quadratic -0.41038 (sizes 6 7 8 9 10)

- e_corr_qh: linear 0.02642, quadratic 0.02564 (sizes 4 5 6 7 8 9 10)

- e_corr_qp: linear 0.07497, quadratic 0.07277 (sizes 4 5 6 7 8 9 10)

- charge_gap: linear 0.10139, quadratic 0.09841 (sizes 4 5 6 7 8 9 10)

**ν = 1//3, LL 1, zero**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 4 | 5 | -0.334639 | 0.04496 | 0.02997 | 0.0 | 0.00514 | 0.06628 | 0.07142 |
| 4 | 7 | 18 | -0.337651 | 0.03549 | 0.02711 | 2.0 | 0.01614 | 0.04406 | 0.06020 |
| 5 | 10 | 73 | -0.331104 | 0.01947 | 0.01590 | 0.0 | -0.00721 | 0.05747 | 0.05025 |
| 6 | 13 | 338 | -0.333059 | 0.02357 | 0.02003 | 2.0 | 0.00533 | 0.05791 | 0.06324 |
| 7 | 16 | 1656 | -0.330168 | 0.00064 | 0.00056 | 2.0 | -0.01497 | 0.04077 | 0.02580 |
| 8 | 19 | 8512 | -0.330711 | 0.00680 | 0.00605 | 2.0 | -0.01202 | 0.05196 | 0.03994 |
| 9 | 22 | 45207 | -0.331013 | 0.02094 | 0.01890 | 2.0 | -0.00120 | 0.05690 | 0.05570 |
| 10 | 25 | 246448 | -0.330426 | 0.01105 | 0.01009 | 2.0 | -0.00982 | 0.04858 | 0.03876 |

- E_per_particle: linear -0.32721, quadratic -0.34819 (sizes 6 7 8 9 10)

- e_corr_qh: linear -0.02565, quadratic 0.01890 (sizes 4 5 6 7 8 9 10)

- e_corr_qp: linear 0.05400, quadratic 0.02497 (sizes 4 5 6 7 8 9 10)

- charge_gap: linear 0.02835, quadratic 0.04387 (sizes 4 5 6 7 8 9 10)

**ν = 1//5, LL 0, fang-howard (width 1.0 ℓ_B)**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 10 | 13 | -0.192239 | 0.01673 | 0.01366 | 2.0 | -0.00118 | 0.02848 | 0.02731 |
| 4 | 15 | 86 | -0.197716 | 0.01253 | 0.01085 | 3.0 | -0.00124 | 0.02553 | 0.02429 |
| 5 | 20 | 649 | -0.199868 | 0.01329 | 0.01189 | 3.0 | -0.00075 | 0.02458 | 0.02383 |
| 6 | 25 | 5444 | -0.201993 | 0.00951 | 0.00868 | 4.0 | -0.00157 | 0.02277 | 0.02121 |
| 7 | 30 | 48417 | -0.202925 | 0.01089 | 0.01008 | 4.0 | -0.00098 | 0.02284 | 0.02186 |
| 8 | — | — | — | — | — | — | — | 0.02056 | — |

- e_corr_qh: linear -0.00115, quadratic -0.00265 (sizes 4 5 6 7)

- e_corr_qp: linear 0.01686, quadratic 0.00918 (sizes 4 5 6 7 8)

- charge_gap: linear 0.01748, quadratic 0.01575 (sizes 4 5 6 7)

**ν = 1//5, LL 0, zero**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 10 | 13 | -0.325431 | 0.02770 | 0.02262 | 2.0 | 0.01036 | 0.02276 | 0.03312 |
| 4 | 15 | 86 | -0.326992 | 0.01905 | 0.01649 | 3.0 | 0.00914 | 0.02024 | 0.02937 |
| 5 | 20 | 649 | -0.326586 | 0.02063 | 0.01845 | 3.0 | 0.00924 | 0.02018 | 0.02943 |
| 6 | 25 | 5444 | -0.327462 | 0.01390 | 0.01269 | 4.0 | 0.00775 | 0.01798 | 0.02574 |
| 7 | 30 | 48417 | -0.327271 | 0.01624 | 0.01504 | 4.0 | 0.00839 | 0.01869 | 0.02708 |
| 8 | — | — | — | — | — | — | — | 0.01541 | — |

- e_corr_qh: linear 0.00663, quadratic 0.00548 (sizes 4 5 6 7)

- e_corr_qp: linear 0.01265, quadratic -0.00098 (sizes 4 5 6 7 8)

- charge_gap: linear 0.02224, quadratic 0.01884 (sizes 4 5 6 7)

**ν = 2//3, LL 0, fang-howard (width 1.0 ℓ_B)**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 6 | 5 | -0.277062 | 0.05343 | 0.05343 | 2.0 | — | — | — |
| 5 | — | — | — | — | — | — | 0.02370 | 0.07892 | 0.10263 |
| 6 | 9 | 18 | -0.272592 | 0.04633 | 0.04633 | 3.0 | — | — | — |
| 7 | — | — | — | — | — | — | 0.01985 | 0.07436 | 0.09421 |
| 8 | 12 | 73 | -0.270126 | 0.04577 | 0.04577 | 3.0 | — | — | — |
| 9 | — | — | — | — | — | — | 0.01574 | 0.07269 | 0.08843 |
| 10 | 15 | 338 | -0.268720 | 0.04247 | 0.04247 | 4.0 | — | — | — |
| 11 | — | — | — | — | — | — | 0.01405 | 0.07076 | 0.08482 |
| 12 | 18 | 1656 | -0.267737 | 0.04154 | 0.04154 | 4.0 | — | — | — |
| 13 | — | — | — | — | — | — | 0.01243 | 0.06977 | 0.08219 |
| 14 | 21 | 8512 | -0.267039 | 0.04187 | 0.04187 | 4.0 | — | — | — |
| 15 | — | — | — | — | — | — | 0.01118 | 0.06893 | 0.08010 |
| 16 | 24 | 45207 | -0.266517 | 0.04034 | 0.04034 | 5.0 | — | — | — |
| 17 | — | — | — | — | — | — | 0.01026 | 0.06822 | 0.07848 |
| 18 | 27 | 246448 | -0.266108 | 0.03917 | 0.03917 | 5.0 | — | — | — |

- E_per_particle: linear -0.26288, quadratic -0.26289 (sizes 6 8 10 12 14 16 18)

- e_corr_qh: linear 0.00495, quadratic 0.00184 (sizes 5 7 9 11 13 15 17)

- e_corr_qp: linear 0.06398, quadratic 0.06364 (sizes 5 7 9 11 13 15 17)

- charge_gap: linear 0.06893, quadratic 0.06549 (sizes 5 7 9 11 13 15 17)

**ν = 2//3, LL 0, zero**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 6 | 5 | -0.550098 | 0.11899 | 0.11899 | 2.0 | — | — | — |
| 5 | — | — | — | — | — | — | 0.05627 | 0.09073 | 0.14700 |
| 6 | 9 | 18 | -0.539636 | 0.09353 | 0.09353 | 3.0 | — | — | — |
| 7 | — | — | — | — | — | — | 0.05123 | 0.08517 | 0.13641 |
| 8 | 12 | 73 | -0.534148 | 0.09312 | 0.09312 | 3.0 | — | — | — |
| 9 | — | — | — | — | — | — | 0.04499 | 0.08347 | 0.12847 |
| 10 | 15 | 338 | -0.531017 | 0.08203 | 0.08203 | 4.0 | — | — | — |
| 11 | — | — | — | — | — | — | 0.04282 | 0.08120 | 0.12402 |
| 12 | 18 | 1656 | -0.528878 | 0.08083 | 0.08083 | 4.0 | — | — | — |
| 13 | — | — | — | — | — | — | 0.04061 | 0.08012 | 0.12073 |
| 14 | 21 | 8512 | -0.527365 | 0.08160 | 0.08160 | 5.0 | — | — | — |
| 15 | — | — | — | — | — | — | 0.03890 | 0.07921 | 0.11811 |
| 16 | 24 | 45207 | -0.526238 | 0.07630 | 0.07630 | 5.0 | — | — | — |
| 17 | — | — | — | — | — | — | 0.03770 | 0.07843 | 0.11613 |
| 18 | 27 | 246448 | -0.525361 | 0.07471 | 0.07471 | 5.0 | — | — | — |

- E_per_particle: linear -0.51821, quadratic -0.51853 (sizes 6 8 10 12 14 16 18)

- e_corr_qh: linear 0.03022, quadratic 0.02593 (sizes 5 7 9 11 13 15 17)

- e_corr_qp: linear 0.07350, quadratic 0.07372 (sizes 5 7 9 11 13 15 17)

- charge_gap: linear 0.10372, quadratic 0.09965 (sizes 5 7 9 11 13 15 17)

**ν = 2//5, LL 0, fang-howard (width 1.0 ℓ_B)**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 6 | 5 | -0.214611 | 0.05343 | 0.04139 | 2.0 | — | — | — |
| 5 | — | — | — | — | — | — | 0.00044 | 0.04661 | 0.04705 |
| 6 | 11 | 58 | -0.225306 | 0.03938 | 0.03372 | 4.0 | — | — | — |
| 7 | — | — | — | — | — | — | 0.00007 | 0.04347 | 0.04353 |
| 8 | 16 | 910 | -0.230005 | 0.03514 | 0.03143 | 2.0 | — | — | — |
| 9 | — | — | — | — | — | — | -0.00011 | 0.04067 | 0.04055 |
| 10 | 21 | 16660 | -0.232751 | 0.03100 | 0.02841 | 5.0 | — | — | — |
| 11 | — | — | — | — | — | — | -0.00004 | 0.03965 | 0.03961 |
| 12 | 26 | 332578 | -0.234481 | 0.02933 | 0.02731 | 6.0 | — | — | — |

- E_per_particle: linear -0.24375, quadratic -0.24271 (sizes 6 8 10 12)

- e_corr_qh: linear -0.00058, quadratic 0.00037 (sizes 5 7 9 11)

- e_corr_qp: linear 0.03370, quadratic 0.03127 (sizes 5 7 9 11)

- charge_gap: linear 0.03312, quadratic 0.03164 (sizes 5 7 9 11)

**ν = 2//5, LL 0, zero**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 6 | 5 | -0.426104 | 0.11899 | 0.09217 | 2.0 | — | — | — |
| 5 | — | — | — | — | — | — | 0.02299 | 0.06092 | 0.08391 |
| 6 | 11 | 58 | -0.428517 | 0.07505 | 0.06427 | 4.0 | — | — | — |
| 7 | — | — | — | — | — | — | 0.01894 | 0.05687 | 0.07581 |
| 8 | 16 | 910 | -0.429543 | 0.06809 | 0.06090 | 5.0 | — | — | — |
| 9 | — | — | — | — | — | — | 0.01661 | 0.05232 | 0.06892 |
| 10 | 21 | 16660 | -0.430258 | 0.05955 | 0.05458 | 5.0 | — | — | — |
| 11 | — | — | — | — | — | — | 0.01604 | 0.05082 | 0.06686 |
| 12 | 26 | 332578 | -0.430705 | 0.05462 | 0.05085 | 6.0 | — | — | — |

- E_per_particle: linear -0.43288, quadratic -0.43339 (sizes 6 8 10 12)

- e_corr_qh: linear 0.00966, quadratic 0.01320 (sizes 5 7 9 11)

- e_corr_qp: linear 0.04227, quadratic 0.03576 (sizes 5 7 9 11)

- charge_gap: linear 0.05193, quadratic 0.04896 (sizes 5 7 9 11)

**ν = 2//7, LL 0, fang-howard (width 1.0 ℓ_B)**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 12 | 43 | -0.223455 | 0.01746 | 0.01616 | 3.0 | — | — | — |
| 5 | — | — | — | — | — | — | 0.00373 | 0.02079 | 0.02452 |
| 6 | 19 | 1242 | -0.225109 | 0.01467 | 0.01396 | 4.0 | — | — | — |
| 7 | — | — | — | — | — | — | 0.00167 | 0.01907 | 0.02074 |
| 8 | 26 | 46029 | -0.225822 | 0.01391 | 0.01341 | 4.0 | — | — | — |
| 9 | — | — | — | — | — | — | 0.00028 | 0.01799 | 0.01826 |

- e_corr_qh: linear -0.00393, quadratic -0.00604 (sizes 5 7 9)

- e_corr_qp: linear 0.01453, quadratic 0.01347 (sizes 5 7 9)

- charge_gap: linear 0.01061, quadratic 0.00743 (sizes 5 7 9)

**ν = 2//7, LL 0, zero**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 12 | 43 | -0.386012 | 0.02729 | 0.02526 | 3.0 | — | — | — |
| 5 | — | — | — | — | — | — | 0.01502 | 0.02012 | 0.03514 |
| 6 | 19 | 1242 | -0.384626 | 0.02193 | 0.02086 | 4.0 | — | — | — |
| 7 | — | — | — | — | — | — | 0.01115 | 0.01754 | 0.02868 |
| 8 | 26 | 46029 | -0.383811 | 0.02080 | 0.02005 | 4.0 | — | — | — |
| 9 | — | — | — | — | — | — | 0.00825 | 0.01564 | 0.02390 |

- e_corr_qh: linear 0.00010, quadratic -0.00604 (sizes 5 7 9)

- e_corr_qp: linear 0.01024, quadratic 0.00647 (sizes 5 7 9)

- charge_gap: linear 0.01034, quadratic 0.00043 (sizes 5 7 9)

**ν = 3//7, LL 0, fang-howard (width 1.0 ℓ_B)**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 5 | — | — | — | — | — | — | 0.00866 | — | — |
| 6 | 9 | 18 | -0.218560 | 0.04633 | 0.03715 | 3.0 | — | — | — |
| 7 | — | — | — | — | — | — | — | 0.03663 | — |
| 8 | — | — | — | — | — | — | 0.00129 | — | — |
| 9 | 16 | 910 | -0.228118 | 0.03514 | 0.03067 | 2.0 | — | — | — |
| 10 | — | — | — | — | — | — | — | 0.03159 | — |
| 11 | — | — | — | — | — | — | 0.00106 | — | — |
| 12 | 23 | 61108 | -0.232594 | 0.02864 | 0.02596 | 6.0 | — | — | — |
| 13 | — | — | — | — | — | — | — | 0.03057 | — |

- E_per_particle: linear -0.24676, quadratic -0.24481 (sizes 6 9 12)

- e_corr_qh: linear -0.00664, quadratic 0.01001 (sizes 5 8 11)

- e_corr_qp: linear 0.02279, quadratic 0.03574 (sizes 7 10 13)

**ν = 3//7, LL 0, zero**

| N | 2Q | dim(L_z min) | ε (E_C) | Δ_n (E_C, sphere ℓ) | Δ_n rescaled | L_exc | ẽ_qh | ẽ_qp | ẽ_qh+ẽ_qp |
|---|---|---|---|---|---|---|---|---|---|
| 5 | — | — | — | — | — | — | 0.02803 | — | — |
| 6 | 9 | 18 | -0.432672 | 0.09353 | 0.07499 | 3.0 | — | — | — |
| 7 | — | — | — | — | — | — | — | 0.05197 | — |
| 8 | — | — | — | — | — | — | 0.02002 | — | — |
| 9 | 16 | 910 | -0.435724 | 0.06809 | 0.05943 | 5.0 | — | — | — |
| 10 | — | — | — | — | — | — | — | 0.04361 | — |
| 11 | — | — | — | — | — | — | 0.01736 | — | — |
| 12 | 23 | 61108 | -0.437429 | 0.05253 | 0.04761 | 6.0 | — | — | — |
| 13 | — | — | — | — | — | — | — | 0.04121 | — |

- E_per_particle: linear -0.44211, quadratic -0.44326 (sizes 6 9 12)

- e_corr_qh: linear 0.00804, quadratic 0.01326 (sizes 5 8 11)

- e_corr_qp: linear 0.02778, quadratic 0.04378 (sizes 7 10 13)
<!-- TABLES END -->

## Unresolved / failed

- **Heavy runs pending** at the time of writing (queued through `bin/heavy`, prio 20, groups in
  `src/cl-ed-sphere/jobs.sh`): see the section "Heavy runs" below for what finished.
- **Test-suite time**: 4.6 min CPU on 2 threads under load ≈ 50; the 2-minute target is not shown.
- **3/7 and 2/7 charge gaps**: only three sizes each for qh and qp; extrapolations unstable
  (linear vs quadratic differ by 50–100 %). Not usable as numbers.
- **Interpolation H2** for E(2S0) at non-integer 2S0 (2/5, 3/7, 2/3, 2/7): linear in 1/N between the
  two nearest ground states, or extrapolated for sizes outside the computed range (flagged in
  `charge_gaps.csv` column E0_source). The error is not quantified.
- **Prescription H1** (finite thickness and LL1 on the sphere): only the chord continuation is used in
  production; the planar alternative differs by 1.5 % (FH, N = 8) in LL0 and by ~2× in the LL1
  neutral gap. Which continuation converges faster is not established.
- **LL1 at 1/3**: no reliable gap at N ≤ 10.
- **Charge-gap recipe** follows Morf et al. (2002); `th-gaps` (concurrent) fixes the project
  definition — to be reconciled. Neutral gaps are reported both in the sphere's E_C and rescaled.
- **Reflection (L_z → −L_z) and particle–hole symmetries** are not used to reduce dimensions (PH is
  used only as a test). Largest sector so far: dim 3.3·10⁵ (light); see heavy runs.
- **Spinful**: binary-search basis, intended for small systems only; no production spinful runs
  beyond the demo; no Zeeman scan.
- **Three-body hook**: tested (Moore–Read zero mode); no LL-mixing coefficients supplied yet.

## Proposed dictionary entries

- **Shift, general CF families**: ν = p/(2sp ± 1): S = p + 2s (+), S = 2s − p (−); PH conjugate
  within one LL: S' = (1 − νS)/(1 − ν). In LL n the rule fixes 2l = 2Q + 2n.
- **Thermodynamic energy convention on the sphere**: ε = (E/N)√(ν·2Q/N), E including −N²c_0/2.
- **Quasihole / quasiparticle on the sphere**: lowest state at 2S0 + 1/p / 2S0 − 1/p at fixed N.

## References fetched

None (all sources used were already in `refs/`: morf-2002-excitation-gaps-cond-mat-0202407,
wooten-2014-sphere-1408.5379, fano-1986-configuration via `ground-truth/ed-energies.csv`).
