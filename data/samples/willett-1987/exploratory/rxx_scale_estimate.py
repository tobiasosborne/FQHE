"""EXPLORATORY estimate (NOT a calibration, not read by the sheet, the checks or any pipeline) of the Ohm value of one rho_xx plotted unit of Fig. 1
of Willett et al., PRL 59, 1776 (1987), from Fig. 2 of the same paper.  Fig. 1 labels only the rho_xx zero; no absolute amplitude is stated.
ASSUMPTIONS: the 100 Ohm bar of Fig. 2; caption factor 2.5 NOT applied here (low-field peaks only); Fig. 2 100 mK vs Fig. 1 ~150 mK treated as the same quantity.
Result: two ratios 44% apart -> no bounded amplitude claim.  Reading: rho_xx is diagonal RESISTIVITY of unstated geometry; no conversion to a four-terminal R_xx.

Run (repository root, after digitise.py has written rxx_plotted_units.csv):
    bin/light -- .venv/bin/python -I data/samples/willett-1987/exploratory/rxx_scale_estimate.py
Fig. 2 (PDF page 3) is an enlargement of the window 4-6 T of Fig. 1 ('section (a)') with a labelled 100 Ohm rho_xx scale bar and three
temperatures (25 mK solid, 40 mK dashed, 100 mK dash-dot).  The height of the two rho_xx peaks of the 100 mK curve above the axis line is
measured in Ohm from the bar, and divided by the height of the corresponding peak of the digitised Fig. 1 trace (T ~ 150 mK) in 'plotted units'.
Caveats (all part of the stated uncertainty): the temperatures differ (100 vs ~150 mK); Fig. 1 is a composite of different traces; the dash-dot line is
dashed, so its apex may be missed by a few px; the two peaks give different ratios.  This is an ESTIMATE of the order of magnitude, not a calibration.
Writes exploratory/rxx_scale.json (consumed by nothing)."""
import json, os
import numpy as np, pymupdf
here = os.path.dirname(os.path.abspath(__file__)); data = os.path.abspath(os.path.join(here, '..')); root = os.path.abspath(os.path.join(here, '..', '..', '..', '..'))
doc = pymupdf.open(os.path.join(root, 'refs', 'willett-1987-even-denominator', 'paper.pdf'))
pm = pymupdf.Pixmap(doc, doc.get_page_images(2)[0][0])
ink = np.frombuffer(pm.samples, dtype=np.uint8).reshape(pm.height, pm.width) < 128
# scale bar (vertical line near x = 2004) and the rho_xx zero line of Fig. 2
cols = ink[2100:2400, 1950:2100].sum(0); xb = 1950 + int(np.argmax(cols))
ys = np.nonzero(ink[2100:2400, xb - 1:xb + 2].any(1))[0] + 2100
bar_px = ys.max() - ys.min() - 3          # end-cap thickness (~3 px) removed: centre-to-centre length of the bar
rows = ink[2780:2880, 900:2200].sum(1); y_zero = 2780 + np.nonzero(rows > 500)[0].mean()
px_per_ohm = bar_px / 100.0
# B axis of Fig. 2: ticks 4, 5, 6 T (columns with a tick above the bottom axis): positions found near 977, 1541, 2103
seg = ink[int(y_zero) - 30:int(y_zero) - 6, 900:2300].sum(0); cand = np.nonzero(seg >= 14)[0] + 900
g = np.split(cand, np.nonzero(np.diff(cand) > 3)[0] + 1); tx = [float(np.mean(a)) for a in g if len(a) <= 6]
tx = [t for t in tx if min(abs(t - 977), abs(t - 1541), abs(t - 2103)) < 12]
assert len(tx) == 3, tx
sB, B0 = np.polyfit([4, 5, 6], sorted(tx), 1)               # x = sB * B + B0   (px)
B_of_x = lambda x: (x - B0) / sB
# peaks of the 100 mK dash-dot curve (isolated at these B): topmost ink in a window around the apex
peaks = {}
for name, (xa, xb_, ya) in {'left_peak_4.3T': (1148, 1170, 2120), 'right_peak_5.6T': (1858, 1898, 1400)}.items():
    # ya: first row of the window, chosen below the rho_xy curve and its reference dashes (rows ~2071 at the left peak)
    w = ink[ya:int(y_zero) - 20, xa:xb_]; yy, xx = np.nonzero(w); j = np.argmin(yy)
    top = ya + yy[j]; peaks[name] = dict(B_T=float(B_of_x(xa + xx[j])), height_ohm=float((y_zero - (top + 3)) / px_per_ohm))   # +3: half line thickness
# the same peaks in the digitised Fig. 1
lines = [l for l in open(os.path.join(data, 'rxx_plotted_units.csv')) if not l.startswith('#')][1:]
d = np.array([[float(v) for v in l.split(',')] for l in lines])
out = {}
for name, (lo, hi) in {'left_peak_4.3T': (4.1, 4.6), 'right_peak_5.6T': (5.3, 5.9)}.items():
    sel = (d[:, 0] > lo) & (d[:, 0] < hi); j = np.argmax(d[sel, 1]); u = float(d[sel, 1][j]); Bp = float(d[sel, 0][j])
    out[name] = dict(fig2_B_T=peaks[name]['B_T'], fig2_height_ohm_100mK=peaks[name]['height_ohm'], fig1_B_T=Bp, fig1_height_units=u,
                     ohm_per_unit=peaks[name]['height_ohm'] / u)
r = [v['ohm_per_unit'] for v in out.values()]
res = dict(method=__doc__.split('\n')[0], bar_length_px=int(bar_px), px_per_ohm=px_per_ohm, peaks=out, ohm_per_unit=float(np.mean(r)),
           ohm_per_unit_range=[float(min(r)) * 0.9, float(max(r)) * 1.1],
           note='EXPLORATORY ONLY. Two ratios 44% apart; the 10% widening has no basis in the paper; no bounded amplitude claim; not an input to anything.')
json.dump(res, open(os.path.join(here, 'rxx_scale.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
