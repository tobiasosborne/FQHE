# sp-transport run provenance

## Historical prototype

The twelve CSVs at the top level, excluding `slot_cutoffs.csv` and `one_hole_projection.csv`, are the original data. Their working-tree bases were `1b377c1` for experiments 1–5 and `9ad9436` for the updated experiment 6. Those revisions changed other nodes and contained only this node's draft stub. The historical CSV timestamp was generated once per driver invocation.

`47f883d` is the first mainline commit with the code, test suite and original CSVs together. The following Git objects identify the **archived snapshot**. The first run preceded the trace update, and the original author did not save a digest of either uncommitted executable tree. These objects establish what was archived. The precise historical working trees cannot be certified retrospectively.

| Archived item | Git object at `47f883d` |
|---|---|
| `src/sp-transport/` | `ca80b9ac366055815d902900ed9741320fc0d143` |
| `test/sp-transport/` | `703e51842a21e21774f5cb0f29ad06915bf39edc` |
| Original `runs/sp-transport/` | `dee295b23286446fc4eddc1d29c897ef2c33ac64` |
| `data/materials/gaas.toml` | `6b29d8b87a0df5e01fa2545fdab0d052fff725f9` |
| `Project.toml` | `31a21d997702142c573bdd2f66bb086f004ae182` |
| `Manifest.toml` | `bc01431cd16b68b5097962d35f3bc1879acb3cf5` |

The material and Julia environment blobs are identical in both recorded bases and the archive. For example, `git show 47f883d:runs/sp-transport/slot_c_coeff.csv` retrieves the original table with its original headers.

| Historical operation | Command or entry point and inputs |
|---|---|
| Full prototype | `julia --project=. src/sp-transport/run_experiments.jl` is the driver entry. The author reported two Julia threads and **2,887.9 s outside the heavy queue**. The complete historical launcher and peak-memory measurement were not saved. Future full runs require `bin/heavy`. |
| Updated synthetic trace | `julia --project=. src/sp-transport/run_experiments.jl exp6` selects the trace alone. The driver fixes the sample, gaps, channel and blend parameters. Only `gaas.toml` supplies external physics inputs. The correlated Gaussian field uses seed 2026 on a periodic $16\times16$ lattice. |
| Original test | The author reported `JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/sp-transport/runtests.jl`, 179/179 in 67.9 s on the shared working tree. Round 1 tested the suite as archived in `47f883d` under `bin/light`, 179/179 in 73.6 s. |

Experiment 5 used ten phase/disorder realizations per open-bar curve point, except for the deterministic uniform fully incoherent baseline, evaluated once. The historical single-cusp sweep used seed 2026 and a 350-iteration cap. The six-cusp sweep used seed 77 and a 300-iteration cap. Both used $128^2$ points, a periodic box of side $160\,\ell_B$ and tolerance $10^{-6}$. The original single-cusp rows recorded the convergence flag and iterations. The original six-cusp rows recorded neither. Neither table contained residuals or saved iterates. Blank diagnostic fields preserve missing observations. The round-1 revision corrects labels and adds known cap/tolerance metadata while retaining the original measured values. The unmodified records remain available in the archive above.

## Targeted runs after round 1

Run from the root with Julia 1.13.3. Each command below uses `bin/light` with two threads. The smaller screening box uses the same $1.25\,\ell_B$ spacing as the original and a different finite periodic disorder realization. It tests recording and numerical convergence at that size. The full driver and production pipeline were not rerun.

```sh
bin/light -- julia --project=. src/sp-transport/check_models.jl slot
bin/light -- julia --project=. src/sp-transport/check_models.jl projection
bin/light -- julia --project=. src/sp-transport/check_models.jl screening
bin/light -- julia --project=. test/sp-transport/runtests.jl
```

| Run | Outputs and inputs |
|---|---|
| `slot` | `slot_cutoffs.csv`. The script sets the ideal centered source, Fourier limits and integration orders. The independent reference in the test is used for validation only. |
| `projection` | `one_hole_projection.csv`. Square $N=5$, $N_\phi=16$ Coulomb LLL torus, seed 2026, six specified Harper amplitudes. Clean and full Hamiltonians are built by the code. |
| `screening` | `diagnostics_32/screening_2d_summary.csv` and `diagnostics_32/screening_multifraction_lll.csv`. The same sweep definitions, seeds and caps in `screening_sweeps.jl` on $32^2$, $L=40\,\ell_B$. Each row records actual iterations, cap, tolerance, final primal and dual residuals, and convergence status. |
| Suite | `test/sp-transport/runtests.jl` with SHA-256 `33eed21e62377a0d0d5f49478aa773e7250302ff158a9972116e2d77981b40a7`. The final two-thread run passed 188/188 in 85.66 s wall time (77.9 s in the test set). It includes the four model modules via `SpTransport.jl`. Their exact SHA-256 digests and those of the environment are in the targeted CSV headers. |

Each targeted CSV records the command, Julia version, thread count, base HEAD, and SHA-256 of the node source tree, entry script and project environment at invocation. Different base HEADs are possible while other workers commit sibling nodes. The targeted checks use their stated scalar inputs and seeds and read no experimental or ground-truth files.
