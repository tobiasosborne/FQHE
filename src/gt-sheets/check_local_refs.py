"""OPT-IN check (not part of the test suite): every `[sources]` entry of the four sample sheets whose `local` path is under refs/ exists in THIS checkout.

    bin/light -- .venv/bin/python -I src/gt-sheets/check_local_refs.py

refs/ is untracked (copyright, size), so a clean export does not have the files; the suite therefore tests only tracked metadata
(test_provenance_of_every_input).  Run this where the literature copies are present.  Exit status 1 and a list if any is missing."""
import sys, tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SAMPLES = ["csathy-711", "chung-2021-n1.0", "pan-2003-n1.0", "nakamura-2020"]
missing, n = [], 0
for s in SAMPLES:
    raw = tomllib.load(open(ROOT / f"data/samples/{s}/sheet.toml", "rb"))
    for code, src in raw["sources"].items():
        loc = src["local"]
        # `local` may name more than one file: the first, then "...; ... refs/<other>" mentions inside the free text
        paths = {loc.split(" (")[0].strip()} | {t.rstrip(").,;") for t in loc.split() if t.startswith("refs/")}
        for p in sorted(paths):
            n += 1
            if not (ROOT / p).exists(): missing.append((s, code, p))
print(f"{n} local source paths checked, {len(missing)} missing")
for m in missing: print("MISSING", *m)
sys.exit(1 if missing else 0)
