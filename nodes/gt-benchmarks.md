# gt-benchmarks — benchmark numbers for `ground-truth/`

Status: **draft** (worker: Sonnet 5.5; not yet reviewed). Check, never feed: these files are read
only by tests and validation.

## Statement

`ground-truth/*.csv` holds numbers from the literature, or exactly derived, that the project's code
must reproduce. Every row has: id, quantity, value, uncertainty (or `exact` / `none quoted`), units,
system, method, source (citation + table/equation/figure + the `refs/` folder), and notes on
convention. Numbers were read from the source and, for tables and figure labels, from rendered PDF
pages rather than from text extraction alone. Anything not confirmed against a primary source or a
rendered page carries `UNVERIFIED` in its notes (counts below). Where sources disagree both values
are recorded. Nothing here is an accepted result; these are *inputs* with provenance.

## What was built

Nine files plus a "Files" section appended to `ground-truth/README.md`. Generator scripts (not part of
the pipeline) are in `scratch/gt-benchmarks/` (`build.py` rebuilds all CSVs; one `gt_*.py` data module
per topic).

| File | Rows | `UNVERIFIED` rows | Main sources |
|---|---|---|---|
| `pseudopotentials.csv` | 96 | 0 | exact closed forms and 30-digit quadrature of the dictionary integral; Sodemann–MacDonald Tables II, IV as printed cross-check; Zhang–Das Sarma Eq. (6); sphere values from the validated 6j/3j formula |
| `ed-energies.csv` | 96 | 0 | Fano–Ortolani–Colombo 1986 (sphere, ν=1/3); reproduced independently |
| `gaps-thermodynamic.csv` | 18 | 1 | Morf–d'Ambrumenil–Das Sarma 2002; Balram 2018, 2020 (finite-N, n=1 LL) |
| `cf-mc.csv` | 224 | 0 | Jain–Kamilla 1997 tables (CF Monte Carlo vs exact) |
| `dmrg.csv` | 35 | 19 (the 18 Table I energy rows plus the Δ5/2 figure label, see Unresolved) | Feiguin et al. Table I and text; Zaletel et al. 2015 |
| `thickness-llmixing.csv` | 269 | 3 | Peterson, Morf, Sodemann–MacDonald, Bishara–Nayak, Simon–Rezayi, Zhang–Das Sarma, Zhao 2022 |
| `critical-exponents.csv` | 34 | 1 | Slevin–Ohtsuki, Obuse et al., Li et al., Huckestein |
| `activation-gaps.csv` | 107 | 56 (mostly one pattern, see Unresolved) | Villegas Rosales 2021/2022, Dean, Pan, Kumar, Chung, Morf compilation |
| `exact.csv` | 31 | 10 | CODATA 2018, derivations in this node, Dykhne 1971 |

Total 910 rows. Activation gaps are targeted at Δ with ρxx ∝ exp(−Δ/2k_BT). The Villegas, Dean, Pan (5/2)
and Chung rows state that convention in the row; no conversion was needed there. Pan 2008 (range
row) and Kumar do not state theirs and are flagged.

## How it was checked

- **Fano–Ortolani–Colombo 1986 Tables I–IV** reproduced with an independent sphere ED written for
  this node (`scratch/gt-benchmarks/sphere_ed_check.py`, sympy Wigner symbols): ground-state energy
  per particle for N=3,4, the first excited state, and the quasihole/quasiparticle proper energies for
  N=3,4,5 match to 5–6 digits. This fixes the convention: energies in E_C with ℓ_B = R/√S; background
  shift −N²/(2R) in the ground-state total energy and −(N²−1/m²)/(2R) for the quasi-states, R held
  fixed. (Sphere conventions matter for `th-gaps` and `cl-ed-sphere`.)
- **Plane pseudopotentials**: closed form Γ(m+1/2)/(2·m!) agrees with 30-digit mpmath quadrature of
  the dictionary integral for m=0…15; n=1 closed forms (rational × √π) agree with quadrature; the first
  ten values of each agree with Sodemann–MacDonald Tables II and IV (4 d.p.).
- **Exact counts** (`exact.csv`): the dimension of the Lz=0 sector and the number of zero-energy
  states of the V₁-only Hamiltonian were computed by direct diagonalisation for 9 (N, 2S) pairs and
  agree in every case with the independent "at most one particle in three consecutive orbitals"
  counting (1 state at 2S=3(N−1), 3 at 2S=3(N−1)+2 for N=4,5). The counting rule is not from a local source.
- **Rendered pages**: Fano tables, Dean panels, Morf Table IV (sample B), Villegas CF-mass table,
  Feiguin Table I, Zhang–Das Sarma Eq. (6) were read on page images; text extraction had scrambled
  several of them (e.g. Morf sample B 3/7: Δ_m+Γ = 4.5 K, not 3.3).
- Rows were machine-checked for 9-column structure, unique ids and no empty cells outside notes.
- No pipeline code reads these files; nothing here was used to fit anything.

## The 15 benchmarks that matter most for the project

1. `PP001–PP016` LLL Coulomb pseudopotentials V_m (exact; V₀=√π/2, V₁=√π/4, …): first test of every
   pseudopotential code.
2. `PP017–PP032` n=1 LL pseudopotentials (exact; V₀=11√π/32, V₁=15√π/64, …).
3. `ED001, ED004, ED007, ED010, …` Fano ground-state energies per particle, ν=1/3, increasing N: sphere ED check (reproduced).
4. `ED025` onward Fano quasihole/quasiparticle proper energies ε̃∓(N): defines the gap convention.
5. `GT003` thermodynamic charge gap Δ₁/₃ = 0.1012 E_C (Morf) with `DM030` 0.1010 (Feiguin DMRG).
6. `GT007` and `GT009` Morf ν=2/5 gap 0.0500 and 3/7 gap 0.035 (note the earlier 20%-too-high literature values).
7. `DM028–DM029` thermodynamic ground-state energy per particle: Laughlin −0.40977, exact −0.41010
   (iDMRG on the cylinder: −0.410164(4), `DM033`).
8. `DM001–DM027` Feiguin Table I: N=12–20 energies and Laughlin overlaps ≈ 0.993.
9. `CF001–CF224` Jain–Kamilla CF energies vs exact: tests the CF Monte Carlo (cl-cf-mc).
10. `EX007–EX008` filled-LL exchange energies −√(π/8) = −0.62666 and −(3/8)√(π/2) = −0.46999.
11. `EX` exact zero-mode counts (1 at 2S=3(N−1); 3 at the next flux for N=4,5) and Hilbert-space
    dimensions: tests of Hamiltonian construction without any physics input.
12. `TL001–TL002` two-body LL-mixing coefficient δV₀ (Sodemann −0.3457 vs Peterson −0.3422 recorded
    separately, with the discrepancy in the notes).
13. `TL` ZDS/Fang–Howard/infinite-well pseudopotentials vs width, and Morf's E_G(w) interpolation
    (Table II): thickness tests.
14. `CE001` ν = 2.593 (95% CI [2.587, 2.598]) Slevin–Ohtsuki; `CE012` ν = 2.62 ± 0.06 Obuse;
    experiment κ = 0.42, ν ≈ 2.38: transport scaling targets.
15. `AG` Villegas Rosales gaps vs width and density (e.g. Δ₁/₃ = 8.7 ± 0.1 K main text, 8.0 ± 0.3 or
    ± 0.4 K recorded separately) and the CF-mass analysis: the experimental targets of the whole
    project.

## What is missing

- **Torus ED**: no verified torus energies or gaps (nothing read from a torus source); needed by
  `cl-ed-torus`.
- Original experimental papers (Boebinger, Willett, Du, Wei κ = 0.42) were not read; those numbers
  are only via secondary compilations and are flagged. Haldane–Rezayi 1985 numbers not transcribed.
- Critical conductivity values (σ_xx*) from numerics: Evers–Mirlin review fetched but not read.
- Kamilla–Jain magnetoroton tables, Balram 2018 gap tables beyond what is listed; Zaletel/Liu iDMRG
  tables other than the 1/3 energy and correlation lengths; Wooten sphere numbers.
- Zhao 2022 gives gaps only as figures (no numeric tables), so there are no numeric "exact" VMC/ED
  gaps from it in `gaps-thermodynamic.csv`; its SM figure numbers (S1–S20) would need digitising.
- Sphere pseudopotentials are computed (not printed anywhere) at 2S = 3, 6, 9, 12, 18, 30; no
  independent source table for them was read.

## Unresolved

- **Feiguin Table I units**: the table caption does not say if energies are per particle with or
  without the background term; a direct check against `ed-energies.csv` was not possible because Table I
  starts at N=12 and Fano's tables are at smaller N. The 18 energy rows are flagged.
- **Sodemann vs Peterson** two-body LL-mixing correction δV₀ (−0.3457 vs −0.3422) and the n=1
  totals differ; both recorded. Bishara–Nayak's original two-body numbers are superseded by their
  own normal-ordering correction (noted in the rows).
- **Villegas Rosales** 1/3 gap: main text 8.0 ± 0.4 vs SM 8.0 ± 0.3; recorded separately. The
  `UNVERIFIED` flags on 46 of its rows concern the sample-to-column correspondence and the plotted
  versus tabulated numbers (see each row).
- Obuse Table V quotes Slevin's ν=2.593 ± 0.006, the original gives a 95% CI [2.587, 2.598]; both
  recorded.
- Balram 2018 "transport gap 0.0016 e²/ℓ for N=12": the passage does not make clear whether this is
  the model Hamiltonian H₂ or the full second-LL Coulomb problem; flagged.
- Wei 1988 κ = 0.42, Simon–Rezayi reference numbering, Kumar's factor of 2, Chung Table S1 row↔sample,
  Pan 2008 journal reference, Willett/Du values via Morf, the 7/15 CF mass typo: all flagged in notes.
- The shift formula for the Jain n/(2pn+1) states in `exact.csv` is derived algebraically here and
  was not re-derived from the cited source text: flagged.

## Proposed dictionary entries

- `E_C` (already used): fix once that a sphere energy "per particle" always includes the
  background term unless stated; all sphere rows here follow Fano (ℓ = R/√S, S = 2S/2).
- `Δ_charge` vs `Δ_neutral` (quasiparticle+quasihole at fixed R vs lowest exciton at the same flux):
  `ed-energies.csv`/`gaps-thermodynamic.csv` use the Fano/Morf definition.
- `V_m^{sphere}(2S)` pseudopotential on the sphere with ℓ = R/√S, including the O(1/S) approach to
  the plane (`pseudopotentials.csv`).

## References fetched (all under `refs/`)

Folders used (all in `refs/`, untracked): `fano-1986-configuration`, `zhang-1986-excitation-gap`,
`haldane-1983-hierarchy`, `zaletel-2015-infinite-cylinder-1410.3861`, `chung-2021-ultrahq-2010.02283`,
`feiguin-2007-density-matrix-0706.4469`, `morf-2002-excitation-gaps-cond-mat-0202407`,
`sodemann-2013-llmixing-1302.3896`, `peterson-2008-finite-thickness-0801.4819`,
`slevin-2009-qh-exponent-0905.1163`, `obuse-2012-finite-size-qh-transition-1205.2763`,
`li-2009-scaling-plateau-transition-0905.0885`, `villegas-rosales-2021-fqhe-gap-thickness-2104.02590`,
`villegas-rosales-2022-cf-mass-2207.07923`, `dean-2008-intrinsic-gap-5-2-0801.3312`,
`balram-2018-fqhe-2plus6-13-1807.02997`, `balram-2020-fqhe-2plus4-9-2003.07038`,
`zhao-2022-excitation-gaps-2205.15962`, `codata-2018-constants`, `dykhne-1971-two-phase`, and the
other sources cited in individual rows. Several were fetched by other agents working in the shared
checkout at the same time, and I cannot separate them reliably. The only addition I am certain of
is `feiguin-2007-density-matrix-0706.4469/paper.pdf`.
