# Brief for node reviewers

Repo: `/home/tobias/Projects/FQHE` (shared checkout; others are working in it). Read `NORTHSTAR.md`,
`CLAUDE.md`, `dictionary.tex`, the `dag.md` row of the node, the node file (`nodes/<id>.tex` or
`nodes/<id>.md`), its code and tests if any (`src/<id>/`, `test/<id>/`), and the nodes and
references it depends on (`refs/`; read the cited equation or table yourself). Do not edit anything
except `reviews/<id>.md` (and scratch under `scratch/review-<id>/`). No commits.

The standard: a confident, plausible, wrong claim is the only real failure. Your job is to find
one if it is there.

**Theory node.** Check every step: is the claim true, is the justification sufficient, are units and
dimensionless parameters right, is every approximation a named hypothesis with its error, does the
statement match what `dag.md` says the node is for (note any weakening), are conventions those of
`dictionary.tex` (signs, units, shift, which gap). Check citations against the local source.
Verify formulas numerically where you can (python3 in `.venv/`, or Julia).

**Code node.** Run the tests (`JULIA_NUM_THREADS=2 julia --project=. test/<id>/runtests.jl` or as the
node says). Check that the tests test physics (exact results, benchmarks with sources) rather than
the code against itself; that no literature value feeds a result (`ground-truth/` read only by
tests); that the reported numbers are reproduced by the code; that conventions match the dictionary.
Re-derive at least one key number independently (small script) where feasible. Light compute only:
at most 2 threads, a few minutes; anything heavier goes through `bin/heavy` (see `CLAUDE.md`).

**Data / ground-truth / research node.** Spot-check numbers against the sources (at least five, chosen
by you, not by the author), provenance, units, and whether claims are stated at their true strength.

## Code nodes: judge inside the declared domain (advisor, 2026-12-07)

Every code node states its **domain of validity** (allowed ranges of its inputs: fillings, sizes,
slopes, temperatures, units, …) and refuses input outside it with an error. Judge two things:
correctness **inside** the declared domain, and that the **refusal at the boundary works**. A failure
that needs input outside the declared domain is at most a **minor**, provided the code refuses that
input. If you think the declared domain is too narrow for what the pipeline needs, say so as a
**major** issue, naming the pipeline input that falls outside it.

Write `reviews/<id>.md`:
```
# Review of <id> — round <1|2>
Reviewer: <model>
Verdict: ACCEPT | FIX NEEDED | REJECT        (round 2: only ACCEPT or REJECT)
## Major issues (numbered; each: where, what is wrong or missing, what would fix it)
## Minor issues and nits
## Checked (what you verified and how, including numbers and commands)
```
Round 1: ACCEPT if only minor issues or nits remain; FIX NEEDED if there are major issues; REJECT
only if the approach is unsound beyond repair. Round 2 is final: ACCEPT if only minor issues
remain, otherwise REJECT. For round 2, append a new section to the existing file; do not delete
round 1. Reply with the verdict line and the titles of the major issues.
