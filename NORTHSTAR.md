# North star

**Compute the fractional quantum Hall plot — Hall resistance R_xy and longitudinal resistance
R_xx against magnetic field B — for a real GaAs sample, starting from a realistic microscopic
model, and lay it over that sample's measured trace.**

Changed only by the user or the advisor.

## The model of record

Non-relativistic electrons in a GaAs/AlGaAs heterostructure, in the effective-mass description.
The material constants (band mass, dielectric constant, g-factor) and the sample's growth sheet
(electron density, spacer thickness, donor-layer density, well or interface profile, temperature)
are the *only* inputs. Nothing is tuned on the trace that is being predicted.

    H = Σ_i [ (p_i + eA(r_i))² / 2m*  +  V_conf(z_i)  +  ½ g* μ_B B σ_i  +  V_dis(r_i) ]
        + ½ Σ_{i≠j} e² / (4π ε ε₀ |r_i − r_j|)  +  neutralising background

- **Interaction.** Coulomb, with the finite thickness of the electron layer, Landau-level mixing
  and spin all kept.
- **Disorder `V_dis`.** The Coulomb potential of the ionised donors behind the spacer, of
  unintentional background impurities, and interface and alloy roughness. Disorder is not
  optional: in a translation-invariant system R_xy = B/(ne) exactly and there are no plateaus.
- **Bath and measurement.** Finite temperature; four-terminal linear response on a Hall bar.

Anything beyond this (non-parabolic bands, phonons as a dynamical bath, contacts) is an
extension, named as such when it is used.

## The chain

| Stage | What it produces | Independent check |
|---|---|---|
| 1. Sample model | The 2D effective Hamiltonian and the statistics of `V_dis` for the given growth sheet | Zero-field mobility and quantum lifetime computed from the same disorder model match the sample's (see the note on background impurities below) |
| 2. Clean many-body physics | Energy against filling; charge and neutral gaps; quasiparticle charge and size, for every fraction that shows in the trace | Exact results (few-body solutions, Laughlin as an exact zero mode), published tables, and agreement between methods |
| 3. Disorder and transport | The resistivity tensor ρ(B, T) | Exact results for 2D transport; the integer effect; measured activation gaps, plateau widths and their temperature dependence |
| 4. The plot | R_xy(B), R_xx(B) on the sample's Hall bar | The measured trace |

**Background impurities (advisor, 2026-12-07).** No published growth sheet states the density of
unintentional background impurities, and in the cleanest samples it is what limits the zero-field
mobility. Where the sheet is silent, that one number per sample is *calibrated* on the sample's
stated zero-field mobility, and is listed in the provenance table as a calibrated input, not a
prediction. The mobility is then no longer a check for that sample. The checks that remain
independent are the quantum lifetime (the low-field Shubnikov–de Haas envelope of the measured
trace) and the sensitivity test: the high-field trace recomputed with the background density
halved and doubled. The high-field trace itself is never used to tune anything.

Stage 3 is the open scientific problem: no controlled first-principles transport calculation
exists for the disordered, interacting system. It is attacked by several routes at once, and by
open-ended research:

- **Route A — screening and local conductivity.** Screen the donor potential with the stage-2
  energy function, obtain the map of local filling, and solve current flow through the resulting
  inhomogeneous Hall bar.
- **Route B — composite fermions in the disorder landscape.** Quantum (Kubo) transport of
  composite fermions in the random effective field made by the density fluctuations, converted
  back to electron resistivity.
- **Route C — brute force.** Interacting electrons with explicit disorder on small tori and
  cylinders; Hall conductance from many-body Chern numbers or flux pumping.
- **Route X — whatever the speculative work finds.** New routes are wanted. A route is dropped
  only on evidence, never in advance.

## Done means

One figure: computed and measured R_xy and R_xx for the same sample on the same axes, with a
provenance table that says, for every ingredient, whether it was **derived**, **computed** (with
an error bar), **taken from the literature** (with the source), or **modelled** (with the
assumption stated). Alongside it, each check in the table above either passes or is reported as
failing, with numbers.

## The one thing that matters

A confident, plausible, wrong claim is the only real failure. The first attempt (March 2026,
`archive/`) presented hard-coded and literature gaps as ab initio results and ran its
calculations at the wrong flux. Here:

- A literature value is used to *check* the pipeline, never to *feed* it.
- Every number in a plot traces back to an accepted node.
- "Open", "sketch", "modelled" and "failed" are said plainly when they are the truth.

## Constraints and licence to roam

- Compute is one laptop: 12 threads, 30 GB of memory, no GPU. That limits brute force; it does
  not limit ambition. Cleverness is expected to stand in for hardware.
- Every approach is allowed, however unreasonable it looks. Scope is not reduced, and trade-offs
  are not made, before evidence about a route has been collected.

## What we inherit

- **The first attempt** in `archive/`. A quarry for hints, not a source of truth; nothing in it
  is trusted until re-derived here. `archive/DEPRECATED.md` and `LEARNINGS.md` say what was wrong.
