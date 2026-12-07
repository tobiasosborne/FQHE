"""Consistency checks of the digitised Fig. 1 of Willett et al. (1987) against what the SAME paper states (never fed back into the traces).
Run:  bin/light -- .venv/bin/python -I data/samples/willett-1987/checks.py
Reads rxy.csv, rxx_plotted_units.csv, digitise.py's calibration.json and the stated density from sheet.toml (via src/gt-sheets/sheets.py).
For each filling factor nu in LIST:
  * plateau value: the point of smallest local slope d(rho_xy)/dB (0.15 T smoothing) among points with |rho_xy - h/(nu e^2)| < 0.03 h/e^2,
    reported as rho_xy in units of h/e^2 there and the deviation from 1/nu;
  * plateau centre B_c = midpoint of the contiguous interval around that point where |rho_xy - 1/nu| < 0.01 (h/e^2); n_c = nu e B_c / h;
  * rho_xy at the predicted position B_nu = n h / (nu e) with the STATED n (sheet.toml), and its deviation from 1/nu.
  * rho_xx: the minimum of the digitised rho_xx (plotted units = raster normalisation, NOT Ohm or h/e^2) within +/-0.25 T of B_nu (stated-density prediction), with its field.
  * the plateau window of a filling is flagged right-censored if it runs to the end of the trace, and 'broad' if wider than 1 T (then its midpoint is not a density measure).
These are consistency checks of the reading of the printed figure (and of the stated density), not measurements of known precision; the Hall deviations are also reported in Ohm.
The 4/5 and 5/7 plateaus are described by the authors as absent from Fig. 1 (p. 1778): the 4/5 row here is the value at a local flattening of the overview only.
Writes checks.json."""
import json, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.abspath(os.path.join(here, '..', '..', '..'))
sys.path.insert(0, os.path.join(root, 'src', 'gt-sheets')); import sheets
sh = sheets.load(os.path.join(here, 'sheet.toml'))
n = sh.input('electrons.n_per_cm2') * 1e4                     # m^-2
h, e = 6.62607015e-34, 1.602176634e-19
RK = h / e ** 2
def read(f, skip_header_line=True):
    L = [l for l in open(os.path.join(here, f)) if not l.startswith('#')][1:]
    return np.array([[float(v) for v in l.split(',')] for l in L])
xy = read('rxy.csv'); B = xy[:, 0]; R = xy[:, 1] / RK
xx = read('rxx_plotted_units.csv')
cal = json.load(open(os.path.join(here, 'calibration.json')))
LIST = [(2, 1), (5, 3), (4, 3), (1, 1), (4, 5), (2, 3), (3, 5), (4, 7), (3, 7), (2, 5)]
Bs = np.linspace(B.min(), B.max(), 4000)
Rs = np.interp(Bs, B, R)
k = max(1, int(0.15 / (Bs[1] - Bs[0]))); sm = np.convolve(Rs, np.ones(k) / k, mode='same'); slope = np.gradient(sm, Bs)
rows = []
for p, q in LIST:
    nu = p / q; T = 1.0 / nu
    sel = np.nonzero(np.abs(Rs - T) < 0.03)[0]
    sel = sel[(sel > k) & (sel < len(Bs) - k)]
    if len(sel) == 0: rows.append(dict(nu=f'{p}/{q}', found=False)); continue
    # restrict to the contiguous group of candidates with the smallest slope
    j = sel[np.argmin(np.abs(slope[sel]))]
    i0 = j
    while i0 > 0 and abs(Rs[i0 - 1] - T) < 0.01: i0 -= 1
    i1 = j
    while i1 < len(Bs) - 1 and abs(Rs[i1 + 1] - T) < 0.01: i1 += 1
    Bc = 0.5 * (Bs[i0] + Bs[i1]) if Rs[j] and abs(Rs[j] - T) < 0.01 else float('nan')
    Bpred = n * h / (nu * e)
    rows.append(dict(nu=f'{p}/{q}', one_over_nu=T, rxy_at_flattest_point=float(Rs[j]), dev_pct=float(100 * (Rs[j] - T) / T), dev_ohm=float((Rs[j] - T) * RK), B_flattest_T=float(Bs[j]),
                     plateau_window_T=[float(Bs[i0]), float(Bs[i1])] if i1 > i0 else None,
                     window_right_censored=bool(i1 >= len(Bs) - 2), window_broad_gt_1T=bool(Bs[i1] - Bs[i0] > 1.0), B_c_T=float(Bc), n_c_cm2=float(nu * e * Bc / h * 1e-4) if np.isfinite(Bc) else None,
                     B_pred_T=float(Bpred), rxy_at_Bpred=float(np.interp(Bpred, B, R)) if B.min() <= Bpred <= B.max() else None,
                     dev_at_Bpred_pct=float(100 * (np.interp(Bpred, B, R) - T) / T) if B.min() <= Bpred <= B.max() else None))
# rho_xx minima near B_pred (plotted units): the minimum of the digitised rho_xx within +/- 0.25 T of B_pred
for r in rows:
    if r.get('B_pred_T') and xx[:, 0].min() < r['B_pred_T'] < xx[:, 0].max():
        s = (np.abs(xx[:, 0] - r['B_pred_T']) < 0.25); j = np.argmin(xx[s, 1]); r['rxx_min_near_Bpred_units'] = float(xx[s, 1][j]); r['B_rxx_min_T'] = float(xx[s, 0][j])
Bnu1 = n * h / e
out = dict(n_stated_cm2=n * 1e-4, B_nu1_stated_n_T=float(Bnu1), RK_ohm=RK, rows=rows,
           six_tick_calibration=dict(rxy_resid_max_h_over_e2=cal['rxy_resid_max'], sigma_rxy_quoted_h_over_e2=cal['sigma_rxy_h_over_e2'], sigma_rxy_computed_1px_h_over_e2=cal['sigma_rxy_h_over_e2_computed_1px']),
           rxx_minima_note='rho_xx minima are the minimum of rxx_plotted_units within +/-0.25 T of the stated-density prediction B_pred; plotted units are a raster normalisation, not a resistance unit',
           note='consistency checks only; n_c uses the plateau-window midpoint and is uncertain by the plateau width and by the +/- 0.04 T B error of the digitisation')
json.dump(out, open(os.path.join(here, 'checks.json'), 'w'), indent=1)
print(f"stated n = {n*1e-4:.3e} cm^-2 -> B(nu=1) = {Bnu1:.3f} T")
print('six-tick calibration: resid max %.5f h/e^2, quoted sigma %.5f h/e^2 = %.0f Ohm' % (cal['rxy_resid_max'], cal['sigma_rxy_h_over_e2'], cal['sigma_rxy_h_over_e2'] * RK))
print('nu    1/nu   rxy@flat  dev%   B_flat   window(T)           B_c     n_c(1e11)  B_pred  rxy@Bpred dev%   rxx_min(units)@B')
for r in rows:
    if not r.get('rxy_at_flattest_point') and r.get('found') is False: print(r['nu'], 'no point within 0.03'); continue
    w = r['plateau_window_T']; print(f"{r['nu']:5s} {r['one_over_nu']:.4f} {r['rxy_at_flattest_point']:.4f} {r['dev_pct']:+.2f} ({r['dev_ohm']:+.0f} Ohm)  {r['B_flattest_T']:.3f}  {('%.2f-%.2f' % tuple(w)) if w else '—':>12s}   {r['B_c_T']:.3f}  {(r['n_c_cm2'] or float('nan'))/1e11:.3f}      {r['B_pred_T']:.3f}  {r['rxy_at_Bpred'] if r['rxy_at_Bpred'] is None else round(r['rxy_at_Bpred'],4)}  {r['dev_at_Bpred_pct'] if r['dev_at_Bpred_pct'] is None else round(r['dev_at_Bpred_pct'],2)}   {r.get('rxx_min_near_Bpred_units','—')}@{r.get('B_rxx_min_T','—')}")
