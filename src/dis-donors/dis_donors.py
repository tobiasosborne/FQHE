"""dis-donors: donor/impurity/roughness disorder -> bare potential + Born lifetimes.

Conventions: SI throughout, dictionary.tex 2D Fourier convention
f(q)=int d2r e^{-iq.r} f(r), f(r)=int d2q/(2pi)^2 e^{iq.r} f(q).
Electron charge -e (e>0). Interface at z=0, electrons at z>=0 (envelope rho_z),
donor sheet at z=-d_s. All potentials are electron potential ENERGIES.
"""
from __future__ import annotations
import tomllib
from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import quad

E = 1.602176634e-19; HBAR = 1.054571817e-34; EPS0 = 8.8541878128e-12
ME = 9.1093837015e-31; MEV_J = 1.602176634e-22

# ---------- inputs ----------
def load_materials(path):
    """Accept data/materials/gaas.toml (nested [constants.*]) or flat test file."""
    with open(path, "rb") as f: d = tomllib.load(f)
    if "constants" in d:
        c = d["constants"]
        m = float(c["gaAs_band_edge_electron_mass"]["value"])
        eps = float(c["gaAs_static_dielectric_low_temperature"]["value"])
        g = float(c["gaAs_bulk_electron_g_factor"]["value"])
        return dict(m_star=m*ME, m_star_over_me=m, epsilon_r=eps, g_star=g, source=str(path))
    return dict(m_star=float(d["m_star_over_me"])*ME, m_star_over_me=float(d["m_star_over_me"]),
                epsilon_r=float(d["epsilon_r"]), g_star=float(d.get("g_star", -0.44)), source=str(path))

@dataclass
class Sheet:
    name: str; n: float; d_s: float; n_d: float; n_bg: float
    bg_slab: tuple; temperature_K: float
    subband_type: str = "fang-howard"; b: float | None = None; width: float | None = None
    delta: float = 0.3e-9; lam: float = 5e-9; coupling_meV_nm: float = 5.0
    corr_model: str = "uncorrelated"; corr_a: float = 0.0; corr_xi: float = 20e-9
    measured_mu_cm2Vs: float | None = None; measured_tau_q_ps: float | None = None

def load_sheet(path):
    with open(path, "rb") as f: d = tomllib.load(f)
    g = lambda k, alt=None: d.get(k, d.get(alt) if alt else None)
    n = g("n_cm2"); n = n*1e4 if n is not None else d["n_m2"]
    sub = d.get("subband", {}); rgh = d.get("roughness", {}); cor = d.get("donor_correlation", {})
    b = sub.get("b_per_nm"); w = sub.get("width_nm")
    return Sheet(
        name=d.get("name", "unnamed"), n=float(n),
        d_s=float(g("spacer_nm"))*1e-9, n_d=float(g("donor_sheet_cm2"))*1e4,
        n_bg=float(g("n_bg_cm3", 0.0) or 0.0)*1e6,
        bg_slab=tuple(np.array(d.get("bg_slab_nm", [-200.0, 200.0]))*1e-9),
        temperature_K=float(d.get("temperature_K", 0.3)),
        subband_type=sub.get("type", "fang-howard"),
        b=(float(b)*1e9 if b is not None else None),
        width=(float(w)*1e-9 if w is not None else None),
        delta=float(rgh.get("delta_nm", 0.3))*1e-9, lam=float(rgh.get("lambda_nm", 5.0))*1e-9,
        coupling_meV_nm=float(rgh.get("coupling_meV_per_nm", 5.0)),
        corr_model=cor.get("model", "uncorrelated"),
        corr_a=float(cor.get("amplitude", 0.0)), corr_xi=float(cor.get("xi_nm", 20.0))*1e-9,
        measured_mu_cm2Vs=d.get("measured_mobility_cm2Vs"),
        measured_tau_q_ps=d.get("measured_tau_q_ps"))

def fang_howard_b(mat, n):
    """Variational FH b (modelled), Ando-Fowler-Stern form in SI:
    b^3 = 33 m* e^2 n / (8 * 4pi eps eps0 hbar^2)  [cgs e^2/eps -> e^2/(4pi eps eps0)]."""
    return (33*mat["m_star"]*E**2*n/(8*4*np.pi*mat["epsilon_r"]*EPS0*HBAR**2))**(1/3)

def sheet_b(mat, s: Sheet):
    return s.b if s.b is not None else fang_howard_b(mat, s.n)

# ---------- envelope / form factors ----------
def rho_z(z, s: Sheet, mat):
    z = np.asarray(z, float)
    if s.subband_type == "square-well":
        w = s.width or 30e-9
        return np.where((z >= 0) & (z <= w), (2/w)*np.sin(np.pi*z/w)**2, 0.0)
    b = sheet_b(mat, s)
    return np.where(z >= 0, 0.5*b**3*z**2*np.exp(-b*z), 0.0)

def _zgrid(s, mat, nz=400):
    zmax = (s.width or 30e-9) if s.subband_type == "square-well" else 12.0/sheet_b(mat, s)
    return np.linspace(0, zmax, nz)

_QBLOCK = 2048  # q-points per block: every (q,z) temporary stays ~MB, never (Nq x Nz) at grid size

def donor_form_factor_fh_analytic(q, b):
    return (b/(b+q))**3

def donor_form_factor_numeric(q, s, mat):
    """F_d(q)=int dz rho_z e^{-q z}, trapezoid in q-blocks (memory O(_QBLOCK*Nz))."""
    qa = np.asarray(q, float); shp = qa.shape; qf = qa.ravel()
    z = _zgrid(s, mat); r = rho_z(z, s, mat)
    out = np.empty_like(qf)
    for i in range(0, len(qf), _QBLOCK):
        qb = qf[i:i+_QBLOCK]
        out[i:i+len(qb)] = np.trapezoid(r[None, :]*np.exp(-qb[:, None]*z[None, :]), z, axis=1)
    return out.reshape(shp) if shp else out[0]

def donor_form_factor(q, s, mat):
    """F_d(q) (donor at z=-d_s factored as e^{-q d_s}). Analytic for Fang-Howard."""
    if s.subband_type != "square-well":
        return donor_form_factor_fh_analytic(np.asarray(q, float), sheet_b(mat, s))
    return donor_form_factor_numeric(q, s, mat)

def ee_form_factor_fh_analytic(q, b):
    """FH thickness factor: [1+9x/8+3x^2/8]/(1+x)^3, x=q/b. F(0)=1, F~3b/(8q)."""
    x = np.asarray(q, float)/b
    return (1.0+9*x/8+3*x**2/8)/(1.0+x)**3

def ee_form_factor_numeric(q, s, mat):
    """Dictionary F(q)=int int rho rho' e^{-q|z-z'|}, numeric."""
    q = np.atleast_1d(np.asarray(q, float)); z = _zgrid(s, mat, 200); r = rho_z(z, s, mat)
    dz = z[1]-z[0]; K = np.abs(z[:, None]-z[None, :])
    return np.array([np.sum(np.outer(r, r)*np.exp(-qq*K))*dz*dz for qq in q])

def ee_form_factor(q, s, mat):
    if s.subband_type != "square-well":
        return np.atleast_1d(ee_form_factor_fh_analytic(q, sheet_b(mat, s)))
    return ee_form_factor_numeric(q, s, mat)

def bg_kernel(q, z_imp, s, mat):
    """D(q,z_imp)=int dz rho_z e^{-q|z-z_imp|}; q scalar or 1D array. Memory O(Nz) per q-block.
    For z_imp<0 (outside the envelope support z>=0) D=e^{q z_imp} F_d(q) exactly."""
    qa = np.atleast_1d(np.asarray(q, float))
    if z_imp < 0:
        return np.exp(qa*z_imp)*np.atleast_1d(donor_form_factor(qa, s, mat))
    z = _zgrid(s, mat); r = rho_z(z, s, mat)
    out = np.empty_like(qa)
    for i in range(0, len(qa), _QBLOCK):
        qb = qa[i:i+_QBLOCK]
        out[i:i+len(qb)] = np.trapezoid(r[None, :]*np.exp(-qb[:, None]*np.abs(z[None, :]-z_imp)), z, axis=1)
    return out

# ---------- single-impurity potentials ----------
def u1_remote(q, s, mat, d=None):
    """FT of electron energy from one +e donor at distance d (J m^2). q>0."""
    d = s.d_s if d is None else d
    q = np.asarray(q, float)
    return -(E**2/(2*mat["epsilon_r"]*EPS0*q))*np.exp(-q*d)*donor_form_factor(q, s, mat)

def single_donor_realspace(r, s, mat, d=None):
    """U(r)=-(e^2/4pi eps eps0) int dz rho_z / sqrt(r^2+(z+d)^2)  (J)."""
    d = s.d_s if d is None else d
    z = _zgrid(s, mat, 800); rr = rho_z(z, s, mat)
    r = np.atleast_1d(np.asarray(r, float))
    integ = np.trapezoid(rr[None, :]/np.sqrt(r[:, None]**2+(z[None, :]+d)**2), z, axis=1)
    return -(E**2/(4*np.pi*mat["epsilon_r"]*EPS0))*integ

# ---------- bare power spectra  S(q): <U U>_c = int d2q/(2pi)^2 S(q) e^{iq.dr} ----------
def structure_factor(q, s):
    if s.corr_model == "suppressed-longwave":
        return 1.0 - s.corr_a*np.exp(-0.5*(q*s.corr_xi)**2)
    return np.ones_like(np.asarray(q, float))

def S_remote(q, s, mat, n_d=None):
    q = np.asarray(q, float)
    return (s.n_d if n_d is None else n_d)*np.abs(u1_remote(q, s, mat))**2*structure_factor(q, s)

def S_bg(q, s, mat, n_bg=None):
    """n_bg int dz_i [K D(q,z_i)/q]^2 summed with trapezoid weights over impurity depths.
    Loops depths (120) x q-blocks; never builds a (q x z_i x z) array."""
    q = np.atleast_1d(np.asarray(q, float)); nb = s.n_bg if n_bg is None else n_bg
    if nb == 0: return np.zeros_like(q)
    zi = np.linspace(s.bg_slab[0], s.bg_slab[1], 120)
    acc = np.zeros_like(q); dz = zi[1]-zi[0]
    for j, zz in enumerate(zi):
        wj = dz*(0.5 if j in (0, len(zi)-1) else 1.0)
        acc += wj*bg_kernel(q, zz, s, mat)**2
    return nb*(E**2/(2*mat["epsilon_r"]*EPS0))**2*acc/np.maximum(q, 1e-30)**2

def S_bg_radial_interp(Q, s, mat, nnodes=300):
    """S_bg on a 2D |q| grid via log-log interpolation on radial nodes (S_bg is smooth,
    ~q^-2 at small q). Avoids evaluating the depth integral at every grid mode."""
    qmax = float(Q.max()); qmin = float(Q[Q > 0].min()) if np.any(Q > 0) else qmax
    nodes = np.geomspace(qmin*0.5, qmax, nnodes)
    vals = S_bg(nodes, s, mat)
    out = np.zeros_like(Q); pos = Q > 0
    out[pos] = np.exp(np.interp(np.log(Q[pos]), np.log(nodes), np.log(np.maximum(vals, 1e-300))))
    return out

def S_rough(q, s):
    q = np.asarray(q, float); G = s.coupling_meV_nm*MEV_J/1e-9  # J/m
    return G**2*np.pi*s.delta**2*s.lam**2*np.exp(-(q*s.lam)**2/4)

# ---------- screening (T=0 RPA, no local-field correction: modelled) ----------
def q_tf(mat):
    aB = 4*np.pi*mat["epsilon_r"]*EPS0*HBAR**2/(mat["m_star"]*E**2)
    return 2.0/aB, aB

def dielectric(q, s, mat):
    q = np.atleast_1d(np.asarray(q, float)); kF = np.sqrt(2*np.pi*s.n)
    qtf, _ = q_tf(mat); F = ee_form_factor(q, s, mat)
    x = q/(2*kF); lind = np.where(x <= 1, 1.0, 1-np.sqrt(np.clip(1-x**-2, 0, None)))
    return 1.0 + (qtf/np.maximum(q, 1e-30))*F*lind

# ---------- Born lifetimes ----------
def lifetimes(Sfun, s, mat, ntheta=721):
    """1/tau = m*/(2pi hbar^3) int dtheta S_scr(q) w, q=2kF sin(theta/2)."""
    kF = np.sqrt(2*np.pi*s.n); th = np.linspace(0, 2*np.pi, ntheta)
    q = 2*kF*np.abs(np.sin(th/2)); q = np.maximum(q, 1e3)
    eps = dielectric(q, s, mat); Ss = Sfun(q)/eps**2
    pre = mat["m_star"]/(2*np.pi*HBAR**3)
    rq = pre*np.trapezoid(Ss, th); rt = pre*np.trapezoid(Ss*(1-np.cos(th)), th)
    return dict(tau_t=1/rt if rt > 0 else np.inf, tau_q=1/rq if rq > 0 else np.inf,
                rate_t=rt, rate_q=rq, kF=kF)

def all_lifetimes(s, mat):
    res = {}
    for name, f in [("remote", lambda q: S_remote(q, s, mat)),
                    ("background", lambda q: S_bg(q, s, mat)),
                    ("roughness", lambda q: S_rough(q, s))]:
        res[name] = lifetimes(f, s, mat)
    rt = sum(r["rate_t"] for r in res.values()); rq = sum(r["rate_q"] for r in res.values())
    mu = lambda tau: E*tau/mat["m_star"]*1e4  # cm^2/Vs
    for r in res.values(): r["mu_cm2Vs"] = mu(r["tau_t"])
    res["total"] = dict(tau_t=1/rt, tau_q=1/rq, rate_t=rt, rate_q=rq,
                        mu_cm2Vs=mu(1/rt), dingle=(1/rt)/(1/rq))
    return res

def mu_remote_asymptotic(s, mat):
    """Large-kF*d closed form (small-angle, screened): mu ~ C (kF d)^3.
    Derived by q<<kF approx of the Born integral with eps~1+qTF/q, F_d~1:
    1/tau_t ~ (m*/hbar^3) n_d (e^2/2eps eps0)^2 * int dq ... evaluated here by
    1D quadrature of that asymptotic integrand (prefactor kept, no fit)."""
    kF = np.sqrt(2*np.pi*s.n); qtf, _ = q_tf(mat)
    # theta->q: 1/tau_t = m*/(2pi hbar^3) int_0^2kF dq [2 q^2/(kF^2 sqrt(4kF^2-q^2))] S_scr(q)
    f = lambda q: (2*q**2/(kF**2*np.sqrt(max(4*kF**2-q**2, 1e-30))))*np.exp(-2*q*s.d_s)/(q+qtf)**2
    val, _ = quad(f, 0, 2*kF*(1-1e-9), limit=300)
    rate = (mat["m_star"]/(2*np.pi*HBAR**3))*s.n_d*(E**2/(2*mat["epsilon_r"]*EPS0))**2*val
    return E/(mat["m_star"]*rate)*1e4 if rate > 0 else np.inf

def mu_remote_asymptotic_thscreening(s, mat):
    """th-screening Eq. (sc:mob) strong-screening large-kF*d limit:
    mu ~= (8e/(pi hbar)) (kF d)^3 / n_d  [converted to cm^2/Vs]."""
    kF = np.sqrt(2*np.pi*s.n)
    return 8*E/(np.pi*HBAR)*(kF*s.d_s)**3/s.n_d*1e4

# ---------- realisations by FFT (memory O(N^2); see nodes/dis-donors.md, OOM note) ----------
def realise(s, mat, L=4e-6, N=256, seed=1, include=("remote", "background", "roughness")):
    """Bare potential on an N x N periodic box. Remote donors: explicit Poisson positions
    binned to the grid (shift <= dx/2; spectrum unbiased, modes with q*dx<<1 carry the
    weight since e^{-qd} suppresses q >~ 1/d), then one FFT gives sum_j e^{-iq.r_j}.
    Background/roughness: Gaussian synthesis from S(q) via FFT of real white noise, which
    is automatically Hermitian, so U is real with <U^2>=int d2q/(2pi)^2 S(q) (no factor 1/2).
    The donor positions returned are the unbinned ones."""
    rng = np.random.default_rng(seed); dx = L/N
    q1 = 2*np.pi*np.fft.fftfreq(N, d=dx); QX, QY = np.meshgrid(q1, q1, indexing="ij")
    Q = np.sqrt(QX**2+QY**2); Q[0, 0] = 1.0
    Uq = np.zeros((N, N), complex); donors = np.empty((0, 2))
    if "remote" in include:
        nd = rng.poisson(s.n_d*L**2); donors = rng.uniform(0, L, (nd, 2))
        if nd:
            ix = np.minimum((donors[:, 0]/dx).astype(int), N-1)
            iy = np.minimum((donors[:, 1]/dx).astype(int), N-1)
            counts = np.bincount(ix*N+iy, minlength=N*N).reshape(N, N).astype(float)
            ph = np.fft.fft2(counts)  # sum_j e^{-iq.r_j} at binned positions
            # correlated-donor alternative enters only through S(q) in lifetimes;
            # realisations are the uncorrelated Poisson base case (stated in sidecar)
            Uq = Uq + u1_remote(Q, s, mat)*ph/L**2  # /L^2: discrete-FT normalisation below
    for name, Sgrid in [("background", lambda: S_bg_radial_interp(Q, s, mat)),
                        ("roughness", lambda: S_rough(Q, s))]:
        if name in include:
            white = rng.standard_normal((N, N))
            Uq = Uq + np.sqrt(np.maximum(Sgrid(), 0))/L*(np.fft.fft2(white)/N)
    Uq[0, 0] = 0.0  # neutralising background removes q=0
    U = np.fft.ifft2(Uq*N**2).real  # U(r)=sum_q Uq e^{iqr}
    return dict(U_J=U, U_meV=U/MEV_J, donors_m=donors, L=L, N=N, dx=dx, q=q1)

def analytic_variance_J2(s, mat, L, N, include=("remote", "background", "roughness")):
    """<U^2> from the discrete modes actually on the box: (1/L^2) sum_{q!=0} S(q).
    Evaluated on radial nodes with mode counts, O(N^2) memory for the |q| histogram only."""
    dx = L/N; q1 = 2*np.pi*np.fft.fftfreq(N, d=dx)
    Q = np.sqrt(q1[:, None]**2+q1[None, :]**2).ravel(); Q = Q[Q > 0]
    nodes = np.geomspace(Q.min()*0.9, Q.max(), 400)
    Stot = np.zeros_like(nodes)
    if "remote" in include: Stot += S_remote(nodes, s, mat)
    if "background" in include: Stot += S_bg(nodes, s, mat)
    if "roughness" in include: Stot += S_rough(nodes, s)
    Sq = np.exp(np.interp(np.log(Q), np.log(nodes), np.log(np.maximum(Stot, 1e-300))))
    return float(Sq.sum()/L**2)

def radial_power_spectrum(U, L):
    N = U.shape[0]; dx = L/N
    F = np.fft.fft2(U)/N**2*L**2  # approx continuous FT amplitude per mode *area
    q1 = 2*np.pi*np.fft.fftfreq(N, d=dx); QX, QY = np.meshgrid(q1, q1, indexing="ij")
    Q = np.sqrt(QX**2+QY**2).ravel(); S = (np.abs(F)**2/L**2).ravel()
    bins = np.linspace(0, Q.max()/np.sqrt(2), 40); idx = np.digitize(Q, bins)
    qc = np.array([Q[idx == i].mean() if np.any(idx == i) else np.nan for i in range(1, len(bins))])
    Sc = np.array([S[idx == i].mean() if np.any(idx == i) else np.nan for i in range(1, len(bins))])
    return qc, Sc

def scales(s, mat, B=5.0):
    lB = np.sqrt(HBAR/(E*B)); EC = E**2/(4*np.pi*mat["epsilon_r"]*EPS0*lB)
    return dict(B_T=B, lB_nm=lB*1e9, EC_meV=EC/MEV_J, kF_per_nm=np.sqrt(2*np.pi*s.n)*1e-9)
