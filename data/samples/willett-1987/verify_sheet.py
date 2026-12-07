"""Schema and file-metadata check of sheet.toml for this sample (test/gt-sheets enumerates the original samples only).
Run:  bin/light -- .venv/bin/python -I data/samples/willett-1987/verify_sheet.py
Loads the sheet with src/gt-sheets/sheets.py (schema v1), then compares each trace entry's file, columns, B range and point count with its CSV."""
import os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.abspath(os.path.join(here, '..', '..', '..'))
sys.path.insert(0, os.path.join(root, 'src', 'gt-sheets')); import sheets
sh = sheets.load(os.path.join(here, 'sheet.toml'))
assert sh.input('electrons.n_per_cm2') == 3.0e11 and sh.input('electrons.mobility_cm2_per_Vs') == 1.3e6
assert sorted(sh.identity['traces']) == ['rxx_plotted_units.csv', 'rxy.csv'], sh.identity['traces']
assert not os.path.exists(os.path.join(here, 'rxx.csv')), 'no Ohm-valued rho_xx file may be delivered'
for name in ('rxx_plotted_units', 'rxy'):
    t = sh.trace[name]; L = [l for l in open(os.path.join(here, t['file'])) if not l.startswith('#')]
    d = np.array([[float(v) for v in l.split(',')] for l in L[1:]])
    if 'columns' in t: assert L[0].strip() == t['columns'], (L[0], t['columns'])
    assert len(d) == t['n_points'], (name, len(d), t['n_points'])
    assert abs(d[:, 0].min() - t['B_min_T']) < 1e-5 and abs(d[:, 0].max() - t['B_max_T']) < 1e-5, name
    assert np.all(np.diff(d[:, 0]) >= 0) and 'temperatures_mK' in t
    print(name, 'ok:', len(d), 'rows,', d[:, 0].min(), '-', d[:, 0].max(), 'T')
print('sheet.toml: loads under schema v1;', len(sh.provenance()), 'provenance rows; stated inputs: n, mu, temperature, structure, illumination')
