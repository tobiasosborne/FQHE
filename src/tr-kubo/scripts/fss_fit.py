"""One-parameter finite-size-scaling fits of runs/tr-kubo/fss_M*.csv (transfer-matrix Λ = λ_M/M).
Model (NO irrelevant corrections): ln Λ(E,M) = Σ_{k=0..n} b_k u^k, u = (E − Ec) M^{1/ν}, polynomial
order n ∈ {2,4,6} (all powers, so the lattice asymmetry about Ec is allowed). Weighted least squares
with δlnΛ = δΛ/Λ (block standard errors). Variants: smallest width kept (Mmin), energy window
(|E − Ec| ≤ w), order n, with/without a leading irrelevant correction M^{-y}(c0 + c1 u). The spread over variants is reported as the systematic error.
usage: .venv/bin/python src/tr-kubo/scripts/fss_fit.py"""
import glob, re, json, itertools
import numpy as np, pandas as pd
from scipy.optimize import least_squares

files = sorted(glob.glob("runs/tr-kubo/fss_M*.csv"), key=lambda f: int(re.findall(r"M(\d+)", f)[0]))
rows = []
for f in files:
    M = int(re.findall(r"M(\d+)", f)[0]); d = pd.read_csv(f, comment="#")
    rows += [(M, E, L, dL) for E, L, dL in zip(d.E_t, d.Lambda, d.dLambda)]
data = np.array(rows)
Ms = sorted(set(int(m) for m in data[:, 0]))

def fit(Mmin, w, n, irr=False):
    M, E, Lam, dLam = data[data[:, 0] >= Mmin].T
    m0 = M == M.min(); c = np.polyfit(E[m0], np.log(Lam[m0]), 2); Ec0 = -c[1] / (2 * c[0])
    sel = np.abs(E - Ec0) <= w + 1e-9
    M, E, Lam, dLam = M[sel], E[sel], Lam[sel], dLam[sel]
    y, dy = np.log(Lam), dLam / Lam
    def model(p):
        u = (E - p[0]) * M ** (1 / p[1])
        f = sum(p[2 + k] * u**k for k in range(n + 1))
        if irr:   # leading irrelevant correction M^{-y}(c0 + c1 u)
            f = f + M ** (-p[n + 3]) * (p[n + 4] + p[n + 5] * u)
        return f
    p0 = [Ec0, 2.5, np.polyval(c, Ec0), 0.0, c[0] / M.min() ** 0.8] + [0.0] * (n - 2)
    lo = [Ec0 - 0.05, 1.0] + [-np.inf] * (n + 1); hi = [Ec0 + 0.05, 6.0] + [np.inf] * (n + 1)
    if irr:
        p0 += [0.5, -0.1, 0.0]; lo += [0.05, -np.inf, -np.inf]; hi += [4.0, np.inf, np.inf]
    r = least_squares(lambda p: (model(p) - y) / dy, p0, bounds=(lo, hi))
    dof = len(y) - len(p0); chi2 = float(np.sum(r.fun**2))
    cov = np.linalg.pinv(r.jac.T @ r.jac)
    err = np.sqrt(np.diag(cov)) * np.sqrt(max(1.0, chi2 / dof))
    return dict(Mmin=Mmin, window=w, order=n, irr=irr, npts=int(len(y)), Ec=float(r.x[0]), dEc=float(err[0]),
                nu=float(r.x[1]), dnu=float(err[1]), Lambda_c=float(np.exp(r.x[2])), chi2_dof=chi2 / dof)

out = []
for irr, Mmin, w, n in itertools.product((False, True), Ms[:-2], (0.05, 0.07, 0.10), (2, 4, 6)):
    try:
        res = fit(Mmin, w, n, irr)
    except Exception as e:
        continue
    if res["npts"] - (n + 3 + 3 * irr) < 3: continue
    out.append(res)
    print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in res.items()))
good = [r for r in out if r["chi2_dof"] < 3]
print(f"\nfits with chi2/dof < 3: {len(good)} of {len(out)}")
if good:
    nus = np.array([r["nu"] for r in good])
    print(f"nu over acceptable fits: median {np.median(nus):.3f}, range [{nus.min():.3f}, {nus.max():.3f}]")
json.dump(out, open("runs/tr-kubo/fss_fit.json", "w"), indent=1)
