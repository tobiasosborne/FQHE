# Brief for node workers (read this, then your task)

Repo: `/home/tobias/Projects/FQHE` — a shared checkout on one laptop; many agents work in it at
once. Read `NORTHSTAR.md`, `CLAUDE.md`, `dictionary.tex` (or `dictionary.pdf`) and `dag.md` first.
`archive/` holds a failed first attempt: you may mine it for hints, but nothing there is trusted;
re-derive and re-check anything you take from it, and never copy its numbers.

## What you write

- Only the paths your task names: `nodes/<id>.tex` or `nodes/<id>.md`, `src/<id>/`, `test/<id>/`,
  `runs/<id>/`, and scratch under `scratch/<id>/`. Ground-truth workers also write their named
  folders in `refs/`, `ground-truth/` or `data/`.
- Do **not** edit `dag.md`, `dictionary.tex`, `CLAUDE.md`, `NORTHSTAR.md`, `summary/`, `waves/`,
  `LEARNINGS.md`, `Project.toml`/`Manifest.toml` (except via the locked `Pkg.add` below), or anyone
  else's files. Do **not** commit or push; the orchestrator commits.
- Write your node file EARLY (statement and skeleton within your first stretch of work) and extend
  it as you go, so partial work survives an interruption.
- Need a new symbol or definition? Put a section "Proposed dictionary entries" at the end of your
  node file. Use the dictionary's conventions (signs, units, gauge, shift, which gap) and say
  explicitly whenever a source uses a different one.

## Standards

- **The one failure that matters is a confident, plausible, wrong claim.** If something fails or
  only works in a weaker form, say so plainly and precisely; that is a good result. Never shrink
  the task silently: if you cannot finish part of it, record exactly what is missing and why.
- **Check, never feed.** Code reads material constants and sample sheets from `data/`, and other
  nodes' outputs from `runs/`. `ground-truth/` is read only by tests and validation. Nothing is
  hard-coded from the literature.
- **References.** Read the local copy in `refs/` before citing (index `refs/README.md`); cite by
  equation, table or theorem number. If a source you need is missing, download it into
  `refs/<firstauthor-year-shortname>/` (arXiv source and PDF where possible) and add a line for it in
  a section "References fetched" at the end of your node file. Never quote from memory.
- **Theory nodes** (`nodes/<id>.tex`): hierarchical Lamport-style proof, format below. Units and
  dimensionless parameters explicit. Every assumption or approximation is a named hypothesis
  `\hyp{H1}{...}` with what is known about its error.
- **Code nodes**: tests are physics. Test against exact analytic results first (few-body solutions,
  sum rules, symmetries, exact zero modes), then against `ground-truth/`, then against another
  node's independent implementation where it exists. A test suite runs in under ~2 minutes on 2
  threads: `JULIA_NUM_THREADS=2 julia --project=. test/<id>/runtests.jl`.
- **Results handed on** go to `runs/<id>/` as plain text (CSV/TOML/JSON) with a header or sidecar
  giving parameters, units (dictionary conventions), the code path and `git rev-parse --short HEAD`.

## Compute (one laptop: 12 threads, 30 GB, no GPU, shared)

- Light work: at most 2 threads, a few GB. **Run every test and small script under `bin/light -- <cmd>`**
  (2 threads, hard 4 GB cap; `bin/light -m 6 -- <cmd>` for up to 6 GB). On 2026-12-07 an uncapped
  24 GB Python run outside the queue triggered the kernel OOM killer and killed a worker.
- Heavy work (over ~10 min, or ~3 GB, or more than 2 threads) goes through the queue, launched in the
  background, then poll its log:
  `nohup bin/heavy <id>-<what> <max-GB> <threads> -- julia --project=. scripts.jl > /dev/null 2>&1 &`
  then `tail runs/logs/heavy-<id>-<what>.log`. Launch with `setsid nohup …` so the job survives the end of your
  session, and **do not end your session while your own heavy job is running**: poll its log every
  few minutes and finish the node with its results (one worker stopped mid-run on 2026-12-07 and
  the node had to be finished by another session). One heavy job runs at a time machine-wide; keep each
  under ~1 hour where you can (split long scans), max 26 GB, max 10 threads.
- Julia 1.13, environment at the repo root (`julia --project=.`); preinstalled: KrylovKit, Arpack,
  ArnoldiMethod, LinearMaps, IterativeSolvers, Krylov, ITensors, ITensorMPS, Combinatorics,
  SpecialFunctions, HypergeometricFunctions, QuadGK, HCubature, FFTW, StaticArrays, OffsetArrays,
  Distributions, StatsBase, CairoMakie, CSV, DataFrames, JSON3, Optim, Roots, Polynomials,
  ForwardDiff, Interpolations, LsqFit, BenchmarkTools, WignerSymbols, Measurements. Add a package:
  `flock .pkg.lock julia --project=. -e 'using Pkg; Pkg.add("X")'`.
- Python 3.12 venv at `.venv/` (numpy, scipy, matplotlib, sympy, mpmath, numba, pandas, h5py,
  pymupdf, requests, arxiv, beautifulsoup4, pytest); add with `uv pip install --python .venv X`.
- LaTeX: `pdflatex`. PDFs: `pdftotext`, `mutool`, or pymupdf.

## Theory node format (`nodes/<id>.tex`, compiled inside `nodes/main.tex`, macros `nodes/macros.tex`)

```
\nodehead{<id>}{<title>}{draft}{<dependencies: node ids, dictionary entries, refs with eq./thm numbers>}
\hyp{H1}{<named assumption or approximation; what is known about its error>}
\begin{statement} ... precise statement, units and parameters explicit ... \end{statement}
\begin{proof}
\step{1}{1} Claim. \pf justification naming earlier steps / nodes / dictionary entries / refs.
\step{2}{1} Sub-claim. \pf ...
\qedstep{1} \pf ...
\end{proof}
\begin{remark} What is NOT established; error estimates; where a source disagrees. \end{remark}
```
No `\documentclass`, no preamble. Use only `nodes/macros.tex` plus amsmath/amssymb/bm; a macro you
cannot avoid is defined inside your file with a name prefixed by your node id letters. Test that it
compiles: copy `nodes/main.tex` to `scratch/<id>/`, add `\input{../../nodes/<id>}` between the
NODES markers, and run pdflatex there (with `\input{../../nodes/macros}`), or any equivalent.

## Code / data / research node format (`nodes/<id>.md`)

Sections: **Statement** (what the node delivers) · **What was built** (paths) · **How it was
checked** (each test: what it compares, against what exact result or source, the numbers and the
tolerance) · **Results** (tables of numbers with units and error bars; paths in `runs/`) ·
**Unresolved / failed** (plainly) · **Proposed dictionary entries** · **References fetched**.

## Domain of validity (code nodes; advisor, 2026-12-07)

State the domain of validity of your code in the node file: the allowed range of every input
(magnitudes, sizes, slopes, temperatures, units, signs). The code refuses input outside that domain
with an error, and a test checks the refusal. Inside the domain the results, error bounds and
rounding assumptions must be right. Reviewers judge correctness inside the domain and the refusal at
its boundary; make the domain wide enough for every input the pipeline actually sends you.

## When you stop

Stop when the node file contains the complete result, or a precise account of exactly where and why
it fails. Reply in 5–15 lines: what is delivered, the key numbers against benchmarks, what failed or
is unresolved, and every file you wrote.
