"""Raster digitisation of Fig. 1 of R. Willett, J.P. Eisenstein, H.L. Stormer, D.C. Tsui, A.C. Gossard, J.H. English,
Phys. Rev. Lett. 59, 1776 (1987)  (rho_xx and rho_xy of one GaAs/AlGaAs electron gas, 0-30 T, composite of four traces).

Run (from the repository root):   bin/light -- .venv/bin/python -I data/samples/willett-1987/digitise.py [diagnostics_dir]

SOURCE  The figure is a 1-bit CCITT raster inside a scanned PDF (page 2 of refs/willett-1987-even-denominator/paper.pdf,
        image 5169 x 7129 px); there are no vector paths.  This script therefore follows the drawn lines on the pixel image.
        The PDF is not copied into this folder (APS copyright; see raw/PROVENANCE.md); the script reads it from refs/.
METHOD  1. Axis calibration from the figure's own tick marks (31 bottom ticks 0..30 T; 5 left ticks 0..2 h/e^2), least squares;
           the fit residuals are printed and enter the stated digitisation error.
        2. rho_xy (monotone, drawn on top): column-by-column run tracking on the ink mask (continuity + expected line width).
        3. rho_xx: the ink with the rho_xy band and the bottom axis line removed splits into connected pieces; the pieces that
           belong to rho_xx are SELECTED BY HAND (one seed pixel each, SEEDS below, checked on the overlay).  Within each piece
           the centre line is the minimum-cost path (cost low on the ridge of the distance transform) between the piece's
           leftmost and rightmost ink pixels; pieces are joined by straight segments (across the rho_xy band, where the figure
           itself breaks rho_xx, and along the axis line where rho_xx is ~0).  Needle tips of narrow peaks, which a minimum-cost
           path cuts, are recovered from the connected ink (tip recovery).
        Nothing is read from ground-truth/; nothing is taken from the paper's text except the axis labels (tick values).
OUTPUT  rxy.csv, rxx.csv (B_T, R_ohm), rxx_plotted_units.csv, calibration.json.  rho_xx has NO labelled scale in Fig. 1
        (see the headers and nodes/gt-iconic.md): rxx.csv applies an ESTIMATED scale (rxx_scale_estimate.py), rxx_plotted_units.csv is
        the digitised value on the rho_xy axis scale (h/e^2 units) with no scale assumption beyond that axis.
"""
import json, os, sys, hashlib, subprocess
import numpy as np
import pymupdf
from scipy import ndimage as ndi
from scipy.signal import find_peaks
from skimage.graph import route_through_array

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(os.path.join(here, '..', '..', '..'))
pdf = os.path.join(root, 'refs', 'willett-1987-even-denominator', 'paper.pdf')
diag = sys.argv[1] if len(sys.argv) > 1 else None

# ------------------------------------------------------------------ image
doc = pymupdf.open(pdf)
xref = doc.get_page_images(1)[0][0]                       # page 2 of the PDF (index 1): Fig. 1
pm = pymupdf.Pixmap(doc, xref)
gray = np.frombuffer(pm.samples, dtype=np.uint8).reshape(pm.height, pm.width, pm.n)[:, :, 0]
ink = gray < 128
H, W = ink.shape
assert (H, W) == (7129, 5169)

# ------------------------------------------------------------------ calibration from tick marks
AXY = 3076.0                                    # centre of the bottom axis line (rows 3073-3079), also the rho_xx zero
def groups(idx):
    g, c = [], [idx[0]]
    for v in idx[1:]:
        if v - c[-1] <= 2: c.append(v)
        else: g.append(c); c = [v]
    g.append(c); return g
seg = ink[3045:3072, 1290:4130].sum(0)                         # tick marks rise ~30 px above the bottom axis line
cols = [i + 1290 for i, v in enumerate(seg) if v >= 20]
tick_x = [(np.mean(g), len(g)) for g in groups(cols)]
tick_x = [t for t in tick_x if t[1] <= 5]                      # drop groups where the curve merges with a tick
x0g, dxg = 1299.0, 91.8                                        # starting guess only; refined by the fit
for _ in range(3):
    pairs = []
    for Bv in range(31):
        c = [t[0] for t in tick_x if abs(t[0] - (x0g + dxg * Bv)) < 6]
        if len(c) == 1: pairs.append((Bv, c[0]))
    Bt = np.array([p[0] for p in pairs], float); xt = np.array([p[1] for p in pairs])
    dxg, x0g = np.polyfit(Bt, xt, 1)
res_B = (xt - (x0g + dxg * Bt)) / dxg
seg = ink[900:3080, 1306:1330].sum(1)
rows = [i + 900 for i, v in enumerate(seg) if v >= 18]
tick_y = [np.mean(g) for g in groups(rows)]
tick_y = [y for y in tick_y if 1200 < y < 2830]
assert len(tick_y) == 5, tick_y
yt = np.array(sorted(tick_y)); rv = np.array([2.0, 1.5, 1.0, 0.5, 0.0])      # labelled values (h/e^2), top to bottom
sy, y0y = np.polyfit(yt, rv, 1)                                # rho_xy[h/e^2] = sy*y + y0y   (sy < 0)
res_y = (sy * yt + y0y) - rv                                   # h/e^2
px_per_T = dxg; px_per_unit = -1.0 / sy
calib = dict(n_x_ticks_used=len(Bt), x0_px=x0g, px_per_T=px_per_T, B_resid_max_T=float(np.abs(res_B).max()), B_resid_rms_T=float(np.sqrt((res_B**2).mean())),
             n_y_ticks=len(yt), y_ticks_px=yt.tolist(), px_per_h_over_e2=px_per_unit, rxy_resid_max=float(np.abs(res_y).max()), axis_zero_row=AXY)
B_of_x = lambda x: (np.asarray(x, float) - x0g) / dxg
RK = 6.62607015e-34 / 1.602176634e-19 ** 2          # h/e^2 (exact SI value), ohm
rxy_of_y = lambda y: sy * np.asarray(y, float) + y0y          # h/e^2
rxx_plot_of_y = lambda y: (AXY - np.asarray(y, float)) / px_per_unit   # plotted units: same pixels-per-unit as the rho_xy axis

# ------------------------------------------------------------------ rho_xy: column tracker
def runs(col, y0, y1):
    c = col[y0:y1]; d = np.diff(np.concatenate([[0], c.view(np.int8), [0]]))
    s = np.nonzero(d == 1)[0]; e = np.nonzero(d == -1)[0] - 1
    return [(a + y0, b + y0) for a, b in zip(s, e)]
def track(mask, x_start, y_start, x_end, ymin=812, ymax=3082, L0=6):
    xs = [x_start]; cs = [y_start]; fl = [0]; Ls = [L0]; a_p, b_p = y_start - L0 / 2, y_start + L0 / 2; Lp = L0; n = 0; sv = 0.0
    for x in range(x_start + 1, x_end + 1):
        k = min(3, len(xs)); s = (cs[-1] - cs[-k]) / max(1, (xs[-1] - xs[-k])) if k > 1 else 0.0
        if n > 0: s = sv
        w = 2 + (n * (abs(s) + 1.0) * 0.5 if n > 0 else 0)
        c_pred = (a_p + b_p) / 2 + (s if n == 0 else 0)
        lo = min(a_p, a_p + s) - w; hi = max(b_p, b_p + s) + w
        best = None; bo = 0
        for a, b in runs(mask[:, x], ymin, ymax):
            o = min(b, hi) - max(a, lo) + 1
            if o > bo: bo = o; best = (a, b)
        if best is None:
            if n == 0: sv = s
            n += 1; xs.append(x); cs.append(cs[-1] + sv); fl.append(2); Ls.append(Lp); a_p += sv; b_p += sv; continue
        a, b = best; L = b - a + 1; f = 0
        if L > 1.5 * Lp + 10:                     # merged with another line / an arrow shaft: keep the window of expected width
            c = np.clip(c_pred, a + Lp / 2, b - Lp / 2); a, b = int(round(c - Lp / 2)), int(round(c + Lp / 2)); f = 1; L = b - a + 1
        n = 0
        xs.append(x); cs.append((a + b) / 2); fl.append(f); Ls.append(L); a_p, b_p = a, b
        Lp = 0.7 * Lp + 0.3 * L if f == 0 else Lp
    return np.array(xs), np.array(cs), np.array(fl), np.array(Ls)
xy_x, xy_y, xy_f, xy_L = track(ink, 1302, 2812, 4071)
good = (xy_f != 2) & ~((xy_x >= 2488) & (xy_x <= 2518))   # coasted columns and the squiggle of the break marks (x = 2497..2503 +/- 12 px) are not delivered
print('rho_xy: columns', len(xy_x), 'delivered', int(good.sum()), 'trimmed', int((xy_f == 1).sum()), 'coasted', int((xy_f == 2).sum()))

# ------------------------------------------------------------------ rho_xx: pieces, selected by hand with one seed each
SEEDS = [(1533, 2957), (1789, 2802), (1903, 2754), (1922, 1996), (2075, 2880), (2240, 1685), (2273, 2577),
         (2533, 2553), (2579, 1693), (2855, 2332), (3725, 2585), (4073, 2935)]
m = ink.copy()
m[:, :1303] = False; m[:, 4100:] = False; m[:800] = False; m[3066:] = False
for x, y, L in zip(xy_x, xy_y, xy_L):
    hw = int(L / 2 + 4); m[max(0, int(y) - hw):int(y) + hw + 1, int(x)] = False
# the thin (3 px) horizontal reference dashes of the rho_xy plateaus touch the curves: remove them (above the axis zone)
dash = ink & ~ndi.binary_opening(ink, structure=np.ones((5, 1), bool)) & ndi.binary_opening(ink, structure=np.ones((1, 15), bool))
near = np.zeros_like(ink)
for x, y in zip(xy_x, xy_y): near[max(0, int(y) - 120):int(y) + 121, int(x)] = True       # dashes lie on the rho_xy plateaus
dash &= near
m &= ~dash
lab, nlab = ndi.label(m, structure=np.ones((3, 3)))
objs = ndi.find_objects(lab)
pieces = []; piece_ids = []
for sx, sy_ in SEEDS:
    i = lab[sy_, sx]; assert i > 0, (sx, sy_)
    sl = objs[i - 1]; sub = lab[sl] == i
    dt = ndi.distance_transform_edt(np.pad(sub, 1))[1:-1, 1:-1]
    cost = np.where(sub, 1 + 2 * np.clip(1 - dt / 4.0, 0, 1), 1e6)
    ys, xs = np.nonzero(sub)
    def snap(p):
        j = np.argmin((ys - p[0]) ** 2 + (xs - p[1]) ** 2); return (ys[j], xs[j])
    a = snap((ys[xs == xs.min()].mean(), xs.min())); b = snap((ys[xs == xs.max()].mean(), xs.max()))
    path, _ = route_through_array(cost, a, b, fully_connected=True, geometric=True)
    p = np.array(path)
    P = np.c_[p[:, 1] + sl[1].start, p[:, 0] + sl[0].start].astype(float)
    # tip recovery: the minimum-cost path cuts the tips of narrow peaks; extend each prominent extremum to the end of the ink
    yy = P[:, 1]
    pk_up, _ = find_peaks(-yy, prominence=15); pk_dn, _ = find_peaks(yy, prominence=15)
    inserts = []
    for j in pk_up:
        x_, y_ = int(P[j, 0]), int(P[j, 1]); top = y_
        for xc in range(x_ - 3, x_ + 4):
            yc = y_
            while lab[yc - 1, xc] == i: yc -= 1
            top = min(top, yc)
        if y_ - top > 6: inserts.append((j, x_, top + 3))
    for j in pk_dn:
        x_, y_ = int(P[j, 0]), int(P[j, 1]); bot = y_
        for xc in range(x_ - 3, x_ + 4):
            yc = y_
            while yc + 1 < H and lab[yc + 1, xc] == i: yc += 1
            bot = max(bot, yc)
        if bot - y_ > 6: inserts.append((j, x_, bot - 3))
    for j, x_, y_new in sorted(inserts, reverse=True):
        P = np.insert(P, j + 1, [[x_, y_new], [x_, P[j, 1]]], axis=0)
    pieces.append(P); piece_ids.append(int(i)); print('  piece seed', (sx, sy_), 'x', int(P[0, 0]), '->', int(P[-1, 0]), 'start y', int(P[0, 1]), 'end y', int(P[-1, 1]), 'n', len(P))
chain = [pieces[0]]
for P in pieces[1:]:
    a = chain[-1][-1]; b = P[0]; n = int(max(abs(b[0] - a[0]), abs(b[1] - a[1]))); print('  join dx,dy', int(b[0] - a[0]), int(b[1] - a[1]))
    if n > 1: chain.append(np.c_[np.linspace(a[0], b[0], n + 1)[1:-1], np.linspace(a[1], b[1], n + 1)[1:-1]])
    chain.append(P)
Pxx = np.vstack(chain)
Pxx[:, 0] = np.maximum.accumulate(Pxx[:, 0])      # B non-decreasing (ties on near-vertical flanks)
# thin to ~1.5 px arclength
d = np.hypot(np.diff(Pxx[:, 0]), np.diff(Pxx[:, 1])); s = np.concatenate([[0], np.cumsum(d)])
keep = np.concatenate([[True], np.diff(np.floor(s / 1.5)) > 0])
Pxx = Pxx[keep]
at_zero = Pxx[:, 1] >= 3064                       # merged with the axis line: rho_xx unresolved from 0 (one-sided, <~ 0.014 plotted units)
Pxx[at_zero, 1] = AXY
print('rho_xx: pieces', piece_ids, 'points', len(Pxx), 'at-baseline points', int(at_zero.sum()))

# ------------------------------------------------------------------ write outputs
B_xy = B_of_x(xy_x[good]); R_xy = rxy_of_y(xy_y[good]) * RK; Rxy_units = rxy_of_y(xy_y[good])
B_xx = B_of_x(Pxx[:, 0]); U_xx = rxx_plot_of_y(Pxx[:, 1])
scale_file = os.path.join(here, 'rxx_scale.json')
scale = json.load(open(scale_file)) if os.path.exists(scale_file) else None
B_BREAK = float(B_of_x(2500.5))                   # the figure's break marks sit at x = 2497..2503 px in both traces
sig_B = float(np.abs(res_B).max()) + 1.0 / px_per_T          # tick-fit residual + 1 px centre-line position
sig_xy = float(np.abs(res_y).max()) + 1.0 / px_per_unit      # h/e^2
sha = hashlib.sha256(open(pdf, 'rb').read()).hexdigest()
try: commit = subprocess.run(['git', '-C', root, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
except Exception: commit = 'unknown'
common = f"""# Source: R. Willett, J.P. Eisenstein, H.L. Stormer, D.C. Tsui, A.C. Gossard, J.H. English, Phys. Rev. Lett. 59, 1776 (1987), Fig. 1 (page 2 of the PDF; 'Overview of diagonal resistivity rho_xx and Hall resistance rho_xy of sample described in text').
#   PDF sha256 {sha}; local copy refs/willett-1987-even-denominator/paper.pdf (CaltechAUTHORS record kda9z-kpz92; APS copyright, not redistributed here).
# DIGITISED FROM A 1-BIT RASTER SCAN (5169 x 7129 px, about {px_per_T:.1f} px/T horizontally and {px_per_unit:.0f} px per h/e^2 vertically; the drawn line is ~6 px thick). NOT measured data: a reading of a printed figure.
# Fig. 1 is a COMPOSITE of four traces from two cryostat-magnet systems; the caption gives: temperatures ~150 mK except the high-field Hall trace at T = 85 mK;
#   the high-field rho_xx trace is 'reduced in amplitude by a factor 2.5 for clarity'; breaks at ~12 T in the caption, at {B_BREAK:.2f} T on the axis ticks of this figure (both traces).
# Method: digitise.py in this folder (calibration on the figure's own ticks: {len(Bt)} x ticks, 5 y ticks).
# Digitisation error (estimate, not a statistical confidence interval): B +/- {sig_B:.3f} T (tick-fit residual max {np.abs(res_B).max():.3f} T + 1 px); """
hdr_xy = common + f"""R_xy +/- {sig_xy:.4f} h/e^2 = +/- {sig_xy*RK:.0f} Ohm (tick-fit residual max {np.abs(res_y).max():.4f} + 1 px).
# Quantity: R_xy = rho_xy in Ohm (axis in h/e^2; h/e^2 = {RK:.5f} Ohm exact SI). B ascending, B > 0. Sign: positive for B > 0 (dictionary sign), as drawn.
# Geometry of the measurement (Hall bar / van der Pauw) is not stated in the paper; ohm = h/e^2 x (axis value), i.e. 'resistance' of the quantised-Hall type.
# Temperature: ~150 mK (Fig. 1 caption) except 'the high-field Hall trace at T = 85 mK'; the caption does not say from which field that trace starts (the only break marks are at {B_BREAK:.1f} T). Columns at the break marks (x = 2488..2518 px, B = 12.94-13.27 T; the squiggle there is not data) and after the end of the data are omitted.
B_T,R_ohm"""
with open(os.path.join(here, 'rxy.csv'), 'w') as f:
    f.write(hdr_xy + '\n')
    for b, r in zip(B_xy, R_xy): f.write(f"{b:.5f},{r:.2f}\n")
hdr_u = common + f"""R_xx +/- 0.015 plotted units (1 px + tip/centre-line ambiguity; narrow peak tips +/- 0.03; the 6.9 T needle +/- 0.1).
# Quantity: rho_xx 'as plotted' on the SAME pixels-per-unit as the labelled rho_xy axis (units h/e^2). Fig. 1 labels only the ZERO of the rho_xx axis (there is a
#   separate 'rho_xx' axis line with no ticks); the rho_xx amplitude is therefore in arbitrary units whose scale is NOT stated in Fig. 1. Fig. 2 of the same paper (enlarged 4-6 T window,
#   100 Ohm scale bar) puts the two largest rho_xx peaks of that window (100 mK curve) at ~4.0e2 and ~7.5e2 Ohm, whereas the same peaks read 0.39 and 0.51 on the rho_xy axis scale:
#   one plotted unit is therefore ~1.0-1.5 kOhm (~0.04-0.06 h/e^2), NOT 1 h/e^2. DO NOT read this column as h/e^2 (see rxx_scale_estimate.py, rxx_scale.json).
# Zero level: centre of the bottom axis line; points where the curve merges with the axis line (|rho_xx| below ~0.014 units) are set to 0 (one-sided, unresolved).
# High-field amplitude: for B > {B_BREAK:.2f} T the caption says the plotted rho_xx is reduced by 2.5; this file is AS PLOTTED (no factor applied).
# B is non-decreasing (ties on near-vertical flanks); the rho_xx curve is drawn broken where rho_xy crosses it; those gaps are bridged by straight segments.
# The break marks of the composite (a squiggle on the baseline at x = 2497..2503 px, B ~ 13.1 T) may perturb the path by up to ~0.1 plotted units within +/-0.15 T of 13.1 T.
B_T,rxx_plotted_units"""
with open(os.path.join(here, 'rxx_plotted_units.csv'), 'w') as f:
    f.write(hdr_u + '\n')
    for b, u in zip(B_xx, U_xx): f.write(f"{b:.5f},{u:.5f}\n")
if scale is not None:
    s0 = scale['ohm_per_unit']; lo, hi = scale['ohm_per_unit_range']
    fac = np.where(B_xx > B_BREAK, 2.5, 1.0)
    R_xx = U_xx * s0 * fac
    hdr_xx = common + f"""R_xx: ESTIMATED SCALE, see below.
# Quantity: R_xx in Ohm = (plotted value) x {s0:.0f} Ohm/unit x (2.5 for B > {B_BREAK:.2f} T). Fig. 1 does NOT label the rho_xx scale. {s0:.0f} Ohm/unit (plausible range {lo:.0f}-{hi:.0f}) is estimated by rxx_scale_estimate.py
#   from the 100 mK trace of Fig. 2 of the same paper (100 Ohm scale bar) compared with Fig. 1 at the same B (different temperatures: Fig. 2 100 mK, Fig. 1 ~150 mK); the estimate is
#   uncertain by tens of percent, the factor 2.5 assumes it applies to the whole trace above the break, and the absolute amplitude is NOT known. Use the SHAPE (positions of peaks and minima in B) with confidence;
#   amplitudes only to within the quoted range. Primary digitised values: rxx_plotted_units.csv.
# Zero level: centre of the bottom axis line; points where the curve merges with the axis line are set to 0 (one-sided, unresolved: below ~{0.014*s0:.0f} Ohm after scaling).
# B is non-decreasing (ties on near-vertical flanks); rho_xx is drawn broken where rho_xy crosses it, those gaps are bridged by straight segments.
# The break marks of the composite (squiggle on the baseline, B ~ 13.1 T) may perturb the path within +/-0.15 T of 13.1 T.
B_T,R_ohm"""
    with open(os.path.join(here, 'rxx.csv'), 'w') as f:
        f.write(hdr_xx + '\n')
        for b, r in zip(B_xx, R_xx): f.write(f"{b:.5f},{r:.2f}\n")
json.dump(dict(calib, B_break_T=B_BREAK, sigma_B_T=sig_B, sigma_rxy_h_over_e2=sig_xy, rxy_points=int(good.sum()), rxx_points=len(Pxx), pdf_sha256=sha, commit=commit,
               seeds=SEEDS), open(os.path.join(here, 'calibration.json'), 'w'), indent=1)
print(json.dumps(calib, indent=1))
if diag:
    from PIL import Image, ImageDraw
    rgb = np.stack([np.where(ink, 170, 255)] * 3, -1).astype(np.uint8); im = Image.fromarray(rgb); dr = ImageDraw.Draw(im)
    for x, y in zip(xy_x[good], xy_y[good]): dr.ellipse((x - 1, y - 1, x + 1, y + 1), fill=(0, 0, 255))
    for x, y in Pxx[::2]: dr.ellipse((x - 1, y - 1, x + 1, y + 1), fill=(255, 0, 0))
    im.crop((1250, 780, 4200, 3150)).resize((2000, 1607)).save(os.path.join(diag, 'overlay.png')); im.crop((1250, 780, 4200, 3150)).save(os.path.join(diag, 'overlay_full.png'))
