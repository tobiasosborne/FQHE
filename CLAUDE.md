# How we work

Read `NORTHSTAR.md` first. This file is the whole process. Keep it short.

## The one thing that matters

A confident, plausible, wrong claim is the only real failure. Never write that something is
established unless its node is `accepted`. Say "open", "sketch", "modelled" or "failed" when that
is the truth. The first attempt (`archive/`) failed exactly this way; nothing in it is trusted.

## Layout

| Path | What it is |
|---|---|
| `NORTHSTAR.md` | The target. Changed only by the user or the advisor. |
| `waves/` | The advisor's wave briefs and the orchestrator's wave reports. |
| `LEARNINGS.md` | Lessons, curated by the advisor. Others propose additions in their reports. |
| `dictionary.tex` | Every symbol, definition, unit and sign convention, each stated exactly once. |
| `dag.md` | The node graph: id, one-line statement, depends on, status, worker, reviewer. |
| `nodes/<id>.tex` | Theory nodes: statement and structured proof (macros in `nodes/macros.tex`, compiled by `nodes/main.tex`). |
| `nodes/<id>.md` | Code, data and research nodes: what was built or found, how it was checked, the numbers, what is unresolved. |
| `reviews/<id>.md` | Review verdicts. `reviews/REVIEWER.md` is the reviewer brief; `nodes/WORKER.md` the worker brief. |
| `refs/` | Local copies of the literature (untracked); `refs/README.md` is the tracked index. |
| `ground-truth/` | Benchmark numbers from the literature, each with value, uncertainty, units and source down to the table or equation. |
| `data/` | Material constants, experimental traces and sample sheets, with provenance. |
| `src/<node>/`, `test/<node>/` | Pipeline code; each code node owns its own subdirectory. |
| `runs/<node>/` | Outputs that stages hand to each other: plain data files with their parameters and the commit that made them. |
| `summary/summary.tex` | The current state for an MSc physics student who has never seen this repo. |
| `bin/heavy` | The queue for heavy jobs (see Compute). |

## Rules

1. **No wrong confident claims.** Nothing is "established" unless its node is `accepted`.
2. **Check, never feed.** The pipeline reads only the material constants and sample sheet in
   `data/`, and outputs of accepted or draft nodes in `runs/`. `ground-truth/` is read only by
   tests and validation. No result is hard-coded.
3. **Dictionary.** A symbol or term is defined once, in `dictionary.tex`. Nodes use it and do not
   redefine it; a node that needs a new entry proposes it at the end of its file.
4. **Structured proofs.** Every derivation is a hierarchical Lamport-style proof: numbered steps
   ⟨1⟩1, ⟨1⟩2, …, each with its claim and a justification naming the earlier steps, nodes,
   dictionary entries or references it uses; sub-steps ⟨2⟩k where a step is not immediate; a
   final QED step. Units and dimensionless parameters are tracked explicitly. Every assumption
   and approximation is a named, numbered hypothesis (H1, H2, …) with what is known about its error.
5. **Tests are physics.** A code node is tested against exact analytic results first, then against
   `ground-truth/`, then against another node's independent implementation.
6. **References.** Read the local source in `refs/` before citing it; cite by equation, table or
   theorem number. Nothing is quoted from memory. If a source is missing, fetch it or say so.
7. **Review: at most two rounds.** The reviewer is a different model from the author. Round 1:
   accept if only minor issues or nits remain (they are fixed without another review). Round 2
   only if round 1 found big issues, and it is final: accept or reject. Never a third round. A
   rejected node goes to the advisor.
8. **Status.** `open` → `draft` → `accepted` or `rejected`; `input` for a literature result, with
   its source.

## Code

- One Julia environment at the root (`julia --project=.`, Julia 1.13). Each code node has
  `src/<node>/` (a module file named after the node plus helpers) and `test/<node>/runtests.jl`.
  Use another node's code by `include`-ing its module file; never edit another node's directory.
- New Julia package: `flock .pkg.lock julia --project=. -e 'using Pkg; Pkg.add("X")'`.
- Python, where clearly better: `.venv/` (`uv pip install --python .venv X`).
- Tests stay fast (a node's suite under about two minutes on two threads). Anything slower is a run.

## Compute

One laptop: 12 threads, 30 GB, no GPU, shared by every worker. Light work (tests, small runs)
uses at most 2 threads and a few GB, run under `bin/light -- <cmd>` (hard 4 GB cap). A **heavy job**
(over ~10 minutes, or over ~3 GB, or more than 2 threads) goes through the queue:

    [HEAVY_PRIO=<n>] bin/heavy <label> <max-GB> <threads> -- <command ...>

It is a priority queue: lower `HEAVY_PRIO` runs first (default 50; the orchestrator assigns 0–10 to the
critical path). Up to two jobs run at once when their combined threads (≤ 10) and memory caps (≤ 20 GB)
fit and free memory allows; each runs under its memory cap and logs to `runs/logs/heavy-<label>.log`.
Live state is in `runs/logs/heavy-q/`. Launch it in the background and poll the log.

## Who does what

- **Advisor** (Claude Fable 5.2): owns `NORTHSTAR.md`, the wave briefs and `LEARNINGS.md`; rules on
  rejected nodes and changes of direction.
- **Orchestrator** (Claude Opus 5.5): sets up and dispatches the wave, keeps `dag.md`,
  `dictionary.tex`, `summary/`, `CLAUDE.md` and the project files current, and is the only one who
  commits. Commit small and often on `main` and push (`git push origin main`; no force-push, no history rewrite).
- **Workers and reviewers**: write only in their own node's paths (`nodes/<id>.*`, `src/<id>/`,
  `test/<id>/`, `runs/<id>/`, `scratch/<id>/`, or the paths their brief names). No commits.

## Housekeeping

No hooks, no gates, no issue tracker. PDFs of `dictionary.tex`, `nodes/main.tex` and
`summary/summary.tex` are committed alongside their sources.
