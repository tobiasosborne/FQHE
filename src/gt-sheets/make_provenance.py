"""Emits the per-sample provenance tables (markdown) for nodes/gt-sheets.md from the reader. Run: bin/light -- .venv/bin/python -I src/gt-sheets/make_provenance.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import sheets
esc = lambda x: str(x).replace("|", "\\|").replace("\n", " ")
def val(v, unit=""):
    if isinstance(v, list): return "[" + ", ".join(f"{x:g}" if isinstance(x, (int, float)) else str(x) for x in v) + "]"
    if isinstance(v, float): return f"{v:.6g}"
    s = str(v); return s if len(s) < 70 else s[:67] + "..."
for name in ["csathy-711", "chung-2021-n1.0", "nakamura-2020", "pan-2003-n1.0"]:
    sh = sheets.load(ROOT / f"data/samples/{name}/sheet.toml")
    print(f"\n#### {name}\n")
    print("| field | value (unit) | status | source location or hypothesis |\n|---|---|---|---|")
    for p, r in sh.inputs.items():
        unit = r.unit or ""
        print(f"| `inputs.{p}` | {esc(val(r.value))}{' ('+unit+')' if unit else ''}{' ≈' if r.approx else ''} | taken from the literature | {esc(r.source)} |")
    if "structure.layers" not in sh.not_stated:
        for l in sh.layers:
            t = l.get("thickness_nm"); 
            print(f"| `inputs.structure.layers[{l['name']}]` | {l['material']}{' x=%g' % l['al_fraction'] if 'al_fraction' in l else ''}, {('%g nm' % t) if t is not None else 'plane / no thickness stated'} | taken from the literature | {esc(l['source'])} |")
    for p in sorted(sh.not_stated):
        cover = sh.hypotheses_for(p) + [h for h in sh.hypotheses.values() if p in h.fills and h not in sh.hypotheses_for(p)]
        hyp = ", ".join(f"`{h.name}`" for h in cover) or "—"
        print(f"| `inputs.{p}` | not stated | not stated | the source does not state it; supplied only by: {hyp} |")
    for n, c in sh.calculated_values.items():
        print(f"| `calculated.{n}` | {c.value:g} ({c.unit}) | calculated | `{esc(c.expr)}`; {esc(c.reference_plane)} |")
    for n, h in sh.hypotheses.items():
        v = ("scan " + val(list(h.scan))) if h.scan is not None else val(h.value)
        tgt = ("fills " + ", ".join(h.fills)) if h.fills else ("interprets " + ", ".join(h.interprets) if h.interprets else "model choice")
        print(f"| `modelled.{n}` | {esc(v)}{' ('+h.unit+')' if h.unit else ''} | modelled | {esc(tgt)}; basis: {esc('; '.join(h.basis))}; check: {esc(h.check['status'].split(':')[0])} |")
    for n, t in sh.trace.items():
        print(f"| `trace.{n}` | {esc(t['file'])}{(' ' + val([t['B_min_T'], t['B_max_T']]) + ' T, ' + str(t['n_points']) + ' pts') if 'n_points' in t else ''} | trace metadata / trace-derived | delivered CSV (gt-experiment-data); never an input |")
