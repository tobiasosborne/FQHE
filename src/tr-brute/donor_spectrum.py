"""Radial power spectrum S(q) of a dis-donors potential map, in units E_C^2 l_B^2 at the field where
the sample sits at filling nu (default 1/3), for use as a Gaussian-disorder spectrum on the torus.

Usage: .venv/bin/python src/tr-brute/donor_spectrum.py runs/dis-donors/<sample> [nu=1/3] [out.csv]

Convention (dictionary 2D Fourier): U(q) = int d^2r e^{-iq.r} U(r); S(q) = |U(q)|^2 / A_box, so
<U(r)^2> = int d^2q/(2pi)^2 S(q). On the torus (tr-brute) <|U_q|^2> = S(|q|)/A for U(r) = sum_q U_q e^{iq.r}.
Reads eps from data/materials/gaas.toml and physical constants from the same file; nothing else.
"""
import sys, tomllib, numpy as np
from fractions import Fraction

d = sys.argv[1]
nu = float(Fraction(sys.argv[2])) if len(sys.argv) > 2 else 1 / 3
out = sys.argv[3] if len(sys.argv) > 3 else None
side = tomllib.load(open(f"{d}/sidecar.toml", "rb"))
mat = tomllib.load(open("data/materials/gaas.toml", "rb"))["constants"]
val = lambda k: float(mat[k]["value"])
e, h, hbar, eps0 = val("elementary_charge"), val("planck_constant"), val("reduced_planck_constant"), val("vacuum_permittivity")
eps = val("gaAs_static_dielectric_low_temperature")
n = side["n_cm2"] * 1e4                     # m^-2
B = n * h / (e * nu)                        # T, filling nu at this density
lB = np.sqrt(hbar / (e * B))                # m
EC = e**2 / (4 * np.pi * eps * eps0 * lB) / e * 1e3   # meV
U = np.load(f"{d}/potential_bare_meV.npy")  # meV, periodic box
L = side["box_nm"] * 1e-9; Ng = U.shape[0]; dx = L / Ng
Uq = np.fft.fft2(U) * dx**2                 # meV m^2
S = np.abs(Uq) ** 2 / L**2                  # meV^2 m^2
k = 2 * np.pi * np.fft.fftfreq(Ng, d=dx)
KX, KY = np.meshgrid(k, k, indexing="ij")
Q = np.sqrt(KX**2 + KY**2) * lB             # dimensionless q l_B
Sd = S / (EC**2 * lB**2)                    # E_C^2 l_B^2
# radial bins (log-spaced), skip q = 0
qb = np.logspace(np.log10(Q[Q > 0].min() * 0.999), np.log10(Q.max()), 60)
idx = np.digitize(Q.ravel(), qb)
rows = []
for i in range(1, len(qb)):
    m = idx == i
    if m.sum() == 0:
        continue
    rows.append((Q.ravel()[m].mean(), Sd.ravel()[m].mean(), m.sum()))
var_total = Sd.sum() / (L / lB) ** 2        # <U^2>/E_C^2
var_lll = (Sd * np.exp(-Q**2 / 2)).sum() / (L / lB) ** 2
print(f"# B(nu={nu:.4f}) = {B:.3f} T, l_B = {lB*1e9:.3f} nm, E_C = {EC:.3f} meV, eps = {eps}")
print(f"# bare potential rms = {np.sqrt(var_total):.4f} E_C; LLL-smeared rms = {np.sqrt(var_lll):.4f} E_C")
for Nphi in (12, 15, 18, 21, 24):
    Lt = np.sqrt(2 * np.pi * Nphi)
    qmin = 2 * np.pi / Lt
    frac = (Sd * np.exp(-Q**2 / 2))[Q >= qmin * 0.999].sum() / (Sd * np.exp(-Q**2 / 2)).sum()
    print(f"# torus Nphi={Nphi}: L = {Lt:.2f} l_B = {Lt*lB*1e9:.1f} nm, q_min = {qmin:.3f}/l_B; fraction of LLL-smeared variance at q >= q_min: {frac:.4f}")
if out:
    with open(out, "w") as f:
        f.write(f"# S(q) of {d}/potential_bare_meV.npy (BARE, unscreened) in E_C^2 l_B^2 at B={B:.4f} T (nu={nu:.4f}, n={side['n_cm2']:.3e} cm^-2), l_B={lB*1e9:.4f} nm, E_C={EC:.4f} meV, eps={eps}\n")
        f.write(f"# sample={side.get('sample')} seed={side.get('seed')} dis-donors commit={side.get('commit')}; code src/tr-brute/donor_spectrum.py\n")
        f.write("q_lB,S_EC2lB2,nmodes\n")
        for r in rows:
            f.write(f"{r[0]:.6e},{r[1]:.6e},{r[2]}\n")
