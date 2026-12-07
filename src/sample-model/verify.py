"""Reference verifier used by the Julia reader (SampleModel.jl) for the physics check of calibrated models.

    .venv/bin/python src/sample-model/verify.py <frozen file>
prints one JSON line {"ok": true, "sha256": ...} or {"ok": false, "error": "..."}; exit status 0 / 1.  It runs the full Python reader
`sample_model.load` (format, hash, canonical form, registry, domain, parent binding, forward-model re-evaluation).
"""
import json, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sample_model as sm  # noqa: E402

try:
    fm = sm.load(sys.argv[1])
    print(json.dumps({"ok": True, "sha256": fm.sha256}))
except (sm.FrozenModelError, sm.StaleForwardModel) as e:
    print(json.dumps({"ok": False, "error": f"{type(e).__name__}: {e}"}))
    sys.exit(1)
