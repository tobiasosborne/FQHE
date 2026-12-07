"""Convert the Source Data of Nakamura et al., Nature Physics 16, 931-936 (2020), doi:10.1038/s41567-020-1019-1, to CSV traces.
Run:  .venv/bin/python -I data/samples/nakamura-2020/convert.py      (from the repo root; paths are relative to this file)

Source Data files (Springer ESM, local copies in raw/, see raw/PROVENANCE.md):
  MOESM3.csv   Source Data Fig. 3   columns A,B,C = B (T), Rxx (ohm), Rxy (ohm) [Fig. 3a bulk transport, main device]; the rest of the
                                     sheet (cols F...) is the interferometer conductance of Fig. 3b and is NOT used here.
  MOESM11.csv  Source Data ED Fig. 8 rows 274-5274: 'Bulk Transport' of device B (other chip, same wafer): cols A,B = B, Rxx; cols D,E = B, Rxy
                                     (separate field grids for Rxx and Rxy); the rest is interferometer conductance, not used.
  MOESM9.csv   Source Data ED Fig. 6 cols A,B = B, Rxx; cols D,E = B, Rxy around nu = 1 [ED Fig. 6a]; cols G,H = interferometer, not used.
  MOESM6.csv   Source Data ED Fig. 3 six Rxx(B) sweeps at T = 334...757 mK ('bulk region away from the interferometer');
                                     cols A,B (1/T, ln rho_xx) are the Arrhenius points of the paper's gap fit, not used here.
Only units are handled: ohm and tesla are already the file units. No smoothing, no offset removal, no rescaling. Sorting by B ascending only.
(No physics enters: R_K = h/e^2 appears only in the printed consistency numbers.)"""
import csv, os
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
raw = lambda n: os.path.join(here, 'raw', n)
RK = 25812.80745            # h/e^2 in ohm (SI 2019); only for the printed checks
H = 6.62607015e-34; E = 1.602176634e-19


def f(c):
    try:
        return float(c)
    except ValueError:
        return np.nan


def rows(name):
    return list(csv.reader(open(raw(name), encoding='utf-8-sig')))


def sorted_pairs(a):
    a = np.asarray(a, float)
    a = a[~np.isnan(a).any(axis=1)]
    return a[np.argsort(a[:, 0])]


COMMON = """# Source: J. Nakamura, S. Liang, G.C. Gardner, M.J. Manfra, Nature Physics 16, 931-936 (2020), doi:10.1038/s41567-020-1019-1 (arXiv:2006.14115).
#   {fig}; numbers from the journal's Source Data file 41567_2020_1019_{moesm}_ESM.csv (local copy raw/{moesm}.csv). Open data, NOT digitised.
# Device: {device}
# Geometry of the bulk R_xx / R_xy measurement (Hall bar vs van der Pauw, W, L, probe spacing, which contacts): NOT stated in the paper.
# Temperature of the bulk sweep: NOT stated for this trace (the paper gives a mixing-chamber T ~ 10 mK and a Coulomb-blockade electron temperature ~ 22 mK
#   for the interferometer measurements; it does not say these apply to the bulk sweep). 4-terminal lock-in, f = 13 Hz, excitation typically 50 pA (Methods).
# Resistances in ohm: the ED Fig. 6/8 files label the columns 'Ohms'; the Fig. 3 file labels them 'Rxx', 'Rxy' without units (the figure axes are in kOhm; the values are ~1e4-1e5, so ohm).
#   Sign: R_xy > 0 for B > 0 as in the file.
# Values are kept as published (negative R_xx values are kept; their cause is not stated by the source). {extra}"""


def write(path, hdr, cols, data, fmt):
    with open(os.path.join(here, path), 'w') as fh:
        fh.write(hdr + '\n' + ','.join(cols) + '\n')
        for r in data:
            fh.write(','.join(fm % v for fm, v in zip(fmt, r)) + '\n')


# ---- Fig. 3a (main device) -----------------------------------------------------------------------------------------------------------
r = rows('MOESM3.csv')
a = sorted_pairs([[f(x[0]), f(x[1]), f(x[2])] for x in r[2:]])
dev = "main device of the paper (30 nm GaAs primary well + two 13 nm screening wells, layer stack: ED Fig. 1 = SI Fig. 1); the sample used for Fig. 3b."
extra = f"Range B = {a[:,0].min():.5f}..{a[:,0].max():.5f} T, {len(a)} points (file order is decreasing B; sorted ascending here)."
hdr = COMMON.format(fig='Fig. 3a (bulk magnetotransport across nu = 1/3)', moesm='MOESM3', device=dev, extra=extra)
write('rxx.csv', hdr, ['B_T', 'R_ohm'], a[:, [0, 1]], ['%.5f', '%.4f'])
write('rxy.csv', hdr, ['B_T', 'R_ohm'], a[:, [0, 2]], ['%.5f', '%.4f'])
print('Fig3a', len(a), a[:, 0].min(), a[:, 0].max())

# ---- ED Fig. 8b (device B, other chip, same wafer) ----------------------------------------------------------------------------------------
r = rows('MOESM11.csv')
assert r[273][0] == 'Bulk Transport' and r[274][:5] == ['B (T)', 'Rxx (Ohms)', '', 'B (T)', 'Rxy (Ohms)']
blk = r[275:5275]
xx = sorted_pairs([[f(x[0]), f(x[1])] for x in blk]); xy = sorted_pairs([[f(x[3]), f(x[4])] for x in blk])
dev = "'device B', a second chip fabricated on the same wafer (ED Fig. 8 caption); its layer stack is not shown separately (assumed = ED Fig. 1, NOT stated)."
for nm, d in (('rxx_chipB.csv', xx), ('rxy_chipB.csv', xy)):
    extra = f"Range B = {d[:,0].min():.5f}..{d[:,0].max():.5f} T, {len(d)} points; R_xx and R_xy have separate field grids in the source."
    write(nm, COMMON.format(fig='Extended Data Fig. 8b (bulk R_xx, R_xy of device B)', moesm='MOESM11', device=dev, extra=extra), ['B_T', 'R_ohm'], d, ['%.5f', '%.4f'])
print('ED8b', len(xx), xx[:, 0].min(), xx[:, 0].max(), len(xy), xy[:, 0].min(), xy[:, 0].max())

# ---- ED Fig. 6a (nu = 1 window, main device) ----------------------------------------------------------------------------------------------
r = rows('MOESM9.csv')
assert r[1][:5] == ['B (T)', 'Rxx (Ohms)', '', 'B (T)', 'Rxy (Ohms)']
xx1 = sorted_pairs([[f(x[0]), f(x[1])] for x in r[2:]]); xy1 = sorted_pairs([[f(x[3]), f(x[4])] for x in r[2:]])
dev = "DEVICE NOT IDENTIFIED: the ED Fig. 6 caption gives no chip ID for the bulk nu = 1 traces; they are not established to come from the Fig. 3a device."
for nm, d in (('rxx_nu1.csv', xx1), ('rxy_nu1.csv', xy1)):
    extra = f"Range B = {d[:,0].min():.5f}..{d[:,0].max():.5f} T, {len(d)} points; separate field grids for R_xx and R_xy."
    write(nm, COMMON.format(fig='Extended Data Fig. 6a (bulk transport around nu = 1)', moesm='MOESM9', device=dev, extra=extra), ['B_T', 'R_ohm'], d, ['%.5f', '%.4f'])
print('ED6a', len(xx1), xx1[:, 0].min(), xx1[:, 0].max(), len(xy1), xy1[:, 0].min(), xy1[:, 0].max())

# ---- ED Fig. 3 (R_xx(B) at six temperatures) -----------------------------------------------------------------------------------------------
r = rows('MOESM6.csv')
labels = [x for x in r[0] if x.endswith('mK')]
assert labels == ['334mK', '475mK', '543mK', '655mK', '705mK', '757mK'], labels
out = []
for k, lab in enumerate(labels):
    c = 3 + 3 * k                      # label sits over column c; series 0 has its text header in row 1, the others have DATA in row 1
    d = []
    for x in r[1:]:
        if len(x) > c + 1 and x[c] not in ('', 'B (T)'):
            v = (f(x[c]), f(x[c + 1]))
            if not np.isnan(v).any():
                d.append(v)
    d = sorted_pairs(d)
    for b, y in d:
        out.append((float(lab[:-2]), b, y))
    print('ED3', lab, len(d), d[:, 0].min(), d[:, 0].max())
out = np.array(out)
dev = "DEVICE NOT IDENTIFIED: ED Fig. 3 caption says 'bulk region away from the interferometer' and gives no chip ID; not established to be the Fig. 3a device (its two full sweeps share all field coordinates with the ED Fig. 8b Hall sweep, which cannot identify the device either)."
extra = ("Six R_xx(B) sweeps; T_mK is the label of the source column group (334, 475, 543, 655, 705, 757 mK). The paper fits R_xx = R0 exp(-Delta/2kT) at the nu = 1/3 minimum "
         "and quotes Delta = 5.5 K; the fit's Arrhenius points (cols A, B of the source) are not reproduced. Temperature series 334, 475, 543, 655, 705, 757 mK (source column labels); the Fig. 3a sweep temperature is not stated, so no comparison is made.")
write('rxx_T.csv', COMMON.format(fig='Extended Data Fig. 3 inset', moesm='MOESM6', device=dev, extra=extra), ['T_mK', 'B_T', 'R_ohm'], out, ['%.0f', '%.5f', '%.4f'])

# ---- printed consistency numbers (checks only; not fed anywhere) ---------------------------------------------------------------------------------
h3 = 3 * RK
B, Rxx, Rxy = a[:, 0], a[:, 1], a[:, 2]
m = np.abs(Rxx) < 50
print(f"Fig3a: window |Rxx|<50 ohm: B = {B[m].min():.3f}..{B[m].max():.3f} T (contiguous: {bool(np.all(np.diff(np.where(m)[0]) == 1))}),"
      f" mid {0.5*(B[m].min()+B[m].max()):.3f} T -> n = {0.5*(B[m].min()+B[m].max())/3*E/H/1e4/1e11:.3f}e11 cm^-2 (nu=1/3, check only)")
print(f"Fig3a: median Rxy on that window = {np.median(Rxy[m]):.0f} ohm = {np.median(Rxy[m])/h3:.4f} x 3h/e^2")
i = np.argmin(abs(B - 8.82)); print(f"Fig3a at B=8.81999: Rxx = {Rxx[i]:.2f} ohm, Rxy = {Rxy[i]:.3f} ohm ({Rxy[i]/h3:.4f} x 3h/e^2)")
j = np.argmin(abs(xy[:, 0] - 8.8199)); print(f"ED8b at B=8.8199: Rxy = {xy[j,1]:.3f} ohm ({xy[j,1]/h3:.5f} x 3h/e^2 = {h3:.1f})")
mm = (xx[:, 0] > 8.6) & (xx[:, 0] < 9.0); print(f"ED8b Rxx in 8.6-9.0 T: {xx[mm,1].min():.1f}..{xx[mm,1].max():.1f} ohm")
