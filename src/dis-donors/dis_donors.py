"""dis-donors: donor/impurity/roughness disorder -> bare potential + Born lifetimes.

Conventions: SI throughout, dictionary.tex 2D Fourier convention
f(q)=int d2r e^{-iq.r} f(r), f(r)=int d2q/(2pi)^2 e^{iq.r} f(q).
Electron charge -e (e>0). Interface at z=0, electrons at z>=0 (envelope rho_z),
donor sheet at z=-d_s. All potentials are electron potential ENERGIES.
"""
from __future__ import annotations
import tomllib
from dataclasses import dataclass, replace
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
    name: str; n: float | None; d_s: float | None; n_d: float | None; n_bg: float | None
    bg_slab: tuple | None; temperature_K: float | None = None
    subband_type: str = "fang-howard"; b: float | None = None; width: float | None = None
    # Roughness has NO defaults: all three explicitly in the sheet, or all absent
    # (absent = no roughness scattering is modelled and any total is incomplete).
    delta: float | None = None; lam: float | None = None; coupling_meV_nm: float | None = None
    roughness_provenance: str | None = None
    corr_model: str = "uncorrelated"; corr_a: float = 0.0; corr_xi: float = 20e-9
    measured_mu_cm2Vs: float | None = None; measured_tau_q_ps: float | None = None
    # Optional square-well background profile. n_bg is the density in bg_slab
    # (the well), with these (depth in m, density ratio) for each barrier.
    bg_barriers: tuple[float, float] | None = None

    @property
    def has_roughness(self):
        values = (self.delta, self.lam, self.coupling_meV_nm)
        if all(value is None for value in values):
            return False
        if any(value is None for value in values):
            raise ValueError("roughness parameters are incomplete")
        _require_roughness_provenance(self.roughness_provenance)
        return True

def _num(v):
    """A stated sheet value, else None. Strings ('not stated', prose) are never parsed."""
    return float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else None

def _req(v, what):
    if v is None: raise ValueError(f"{what} is not stated in the sheet; refusing to substitute "
                                   "a value — pass it explicitly as a named model input / scan")
    return v

def _require_roughness_provenance(provenance, where="roughness"):
    if not isinstance(provenance, str) or not provenance.strip():
        raise ValueError(f"{where} requires nonblank provenance")

def _roughness(rgh, path):
    """(delta, lam, coupling, provenance) or all-None; a partial table is an error."""
    keys = ("delta_nm", "lambda_nm", "coupling_meV_per_nm")
    if rgh is None: return None, None, None, None
    missing = [k for k in keys if _num(rgh.get(k)) is None]
    if missing: raise ValueError(f"{path}: [roughness] table is incomplete (missing {missing}); "
                                 "roughness parameters have no defaults")
    provenance = rgh.get("provenance")
    _require_roughness_provenance(provenance, f"{path}: [roughness]")
    return (_num(rgh["delta_nm"])*1e-9, _num(rgh["lambda_nm"])*1e-9,
            _num(rgh["coupling_meV_per_nm"]), provenance)

def load_sheet(path):
    """Two formats: flat test sheets, and schema-v1 sample sheets (gt-sheets,
    data/samples/<s>/sheet.toml with [inputs.*] records; unknown inputs there are
    the string 'not stated' and load as None; [modelled]/[context]/[trace] are
    never read as inputs). Nothing is substituted for a missing value."""
    with open(path, "rb") as f: d = tomllib.load(f)
    delta, lam, coup, rprov = _roughness(d.get("roughness"), path)
    if "inputs" in d:  # schema-v1 sample sheet (gt-sheets; minimal local parse —
        # full validation is src/gt-sheets/sheets.py's job). [modelled]/[context]/
        # [trace] are never read as inputs here.
        el = d["inputs"].get("electrons", {}); st = d["inputs"].get("structure", {})
        meas = d["inputs"].get("measurement", {}); calc = d.get("calculated", {})
        val = lambda rec: _num(rec.get("value")) if isinstance(rec, dict) else None
        d_s_nm = None
        for key in ("donor_layer_centre_from_well_edge_nm",
                    "delta_plane_to_primary_well_edge_nm"):
            if isinstance(calc.get(key), dict): d_s_nm = _num(calc[key].get("value"))
            if d_s_nm is not None: break
        # a stated distance whose reference plane is not stated (e.g. Pan's
        # delta_doping_distance_nm) is deliberately NOT used as d_s.
        w_nm = val(st.get("well_width_nm")); t_mK = val(meas.get("temperature_mK"))
        sc = lambda v, f: None if v is None else v*f
        return Sheet(
            name=str(d.get("identity", {}).get("name", "unnamed")),
            n=sc(val(el.get("n_per_cm2")), 1e4), d_s=sc(d_s_nm, 1e-9),
            n_d=sc(val(st.get("donor_sheet_density_per_cm2")), 1e4),
            n_bg=sc(val(st.get("background_impurity_density_per_cm3")), 1e6),
            bg_slab=None, temperature_K=sc(t_mK, 1e-3),
            subband_type="square-well" if w_nm is not None else "fang-howard",
            width=sc(w_nm, 1e-9),
            delta=delta, lam=lam, coupling_meV_nm=coup, roughness_provenance=rprov,
            measured_mu_cm2Vs=val(el.get("mobility_cm2_per_Vs")),
            measured_tau_q_ps=val(el.get("quantum_lifetime_ps")))
    sub = d.get("subband", {}); cor = d.get("donor_correlation", {})
    slab = d.get("bg_slab_nm"); n_bg = d.get("n_bg_cm3")
    return Sheet(
        name=d.get("name", "unnamed"),
        n=float(d["n_cm2"])*1e4 if "n_cm2" in d else float(d["n_m2"]),
        d_s=float(d["spacer_nm"])*1e-9, n_d=float(d["donor_sheet_cm2"])*1e4,
        n_bg=None if n_bg is None else float(n_bg)*1e6,
        bg_slab=None if slab is None else tuple(np.array(slab)*1e-9),
        temperature_K=_num(d.get("temperature_K")),
        subband_type=sub.get("type", "fang-howard"),
        b=None if sub.get("b_per_nm") is None else float(sub["b_per_nm"])*1e9,
        width=None if sub.get("width_nm") is None else float(sub["width_nm"])*1e-9,
        delta=delta, lam=lam, coupling_meV_nm=coup, roughness_provenance=rprov,
        corr_model=cor.get("model", "uncorrelated"),
        corr_a=float(cor.get("amplitude", 0.0)), corr_xi=float(cor.get("xi_nm", 20.0))*1e-9,
        measured_mu_cm2Vs=_num(d.get("measured_mobility_cm2Vs")),
        measured_tau_q_ps=_num(d.get("measured_tau_q_ps")))

def fang_howard_b(mat, n):
    """Variational FH b (modelled), Ando-Fowler-Stern form in SI:
    b^3 = 33 m* e^2 n / (8 * 4pi eps eps0 hbar^2)  [cgs e^2/eps -> e^2/(4pi eps eps0)]."""
    return (33*mat["m_star"]*E**2*n/(8*4*np.pi*mat["epsilon_r"]*EPS0*HBAR**2))**(1/3)

def sheet_b(mat, s: Sheet):
    return s.b if s.b is not None else fang_howard_b(mat, _req(s.n, "electron density n (variational FH b)"))

# ---------- envelope / form factors ----------
def rho_z(z, s: Sheet, mat):
    z = np.asarray(z, float)
    if s.subband_type == "square-well":
        w = _req(s.width, "square-well width")
        return np.where((z >= 0) & (z <= w), (2/w)*np.sin(np.pi*z/w)**2, 0.0)
    b = sheet_b(mat, s)
    return np.where(z >= 0, 0.5*b**3*z**2*np.exp(-b*z), 0.0)

def _zgrid(s, mat, nz=400):
    zmax = _req(s.width, "square-well width") if s.subband_type == "square-well" else 12.0/sheet_b(mat, s)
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
    d = _req(s.d_s, "donor-plane distance d_s") if d is None else d
    q = np.asarray(q, float)
    return -(E**2/(2*mat["epsilon_r"]*EPS0*q))*np.exp(-q*d)*donor_form_factor(q, s, mat)

def single_donor_realspace(r, s, mat, d=None):
    """U(r)=-(e^2/4pi eps eps0) int dz rho_z / sqrt(r^2+(z+d)^2)  (J)."""
    d = _req(s.d_s, "donor-plane distance d_s") if d is None else d
    z = _zgrid(s, mat, 800); rr = rho_z(z, s, mat)
    r = np.atleast_1d(np.asarray(r, float))
    integ = np.trapezoid(rr[None, :]/np.sqrt(r[:, None]**2+(z[None, :]+d)**2), z, axis=1)
    return -(E**2/(4*np.pi*mat["epsilon_r"]*EPS0))*integ

# ---------- bare power spectra  S(q): <U U>_c = int d2q/(2pi)^2 S(q) e^{iq.dr} ----------
def is_correlated(s):
    return s.corr_model != "uncorrelated" and s.corr_a != 0.0

def _check_charge_law(s, *, rate_sensitivity=False):
    """One charge law throughout: the suppressed-longwave factor specifies only a
    two-point spectrum, not a configuration law (cf. th-screening S2-S3). It may be
    used ONLY as a labelled Born-rate sensitivity (rate_sensitivity=True); a
    potential realisation from it is refused, so a field and lifetimes from
    different charge laws can never be combined."""
    if is_correlated(s) and not rate_sensitivity:
        raise ValueError("correlated donors ('suppressed-longwave') define only a two-point "
                         "spectrum, not a donor configuration law: refusing to combine it with "
                         "a potential realisation or an unlabelled lifetime run. Use "
                         "all_lifetimes(..., rate_sensitivity=True) for a labelled rate-only calculation.")

def structure_factor(q, s):
    """Public donor structure factor for a supported configuration law."""
    _check_charge_law(s)
    return _structure_factor(q, s)

def _structure_factor(q, s):
    if s.corr_model == "suppressed-longwave":
        return 1.0 - s.corr_a*np.exp(-0.5*(q*s.corr_xi)**2)
    return np.ones_like(np.asarray(q, float))

def S_remote(q, s, mat, n_d=None):
    """Bare remote-donor spectrum for a supported configuration law."""
    _check_charge_law(s)
    return _S_remote(q, s, mat, n_d)

def _S_remote(q, s, mat, n_d=None):
    q = np.asarray(q, float)
    nd = _req(s.n_d, "donor sheet density n_d") if n_d is None else n_d
    return nd*np.abs(u1_remote(q, s, mat))**2*_structure_factor(q, s)

def _background_slabs(s):
    z0, z1 = _req(s.bg_slab, "background slab bg_slab (z range of the background impurities)")
    if s.bg_barriers is None:
        return ((z0, z1, 1.0),)
    depth, ratio = s.bg_barriers
    if (s.subband_type != "square-well" or (z0, z1) != (0.0, s.width)
            or not np.isfinite(depth) or depth <= 0 or not np.isfinite(ratio) or ratio < 0):
        raise ValueError("background barriers need a square-well slab (0, width), "
                         "positive depth and a nonnegative density ratio")
    return ((z0, z1, 1.0), (z0-depth, z0, ratio), (z1, z1+depth, ratio))

def _bg_depth_integral(q, s, mat, z0, z1):
    zi = np.linspace(z0, z1, 120)
    acc = np.zeros_like(q)
    dz = zi[1]-zi[0]
    for j, zz in enumerate(zi):
        wj = dz*(0.5 if j in (0, len(zi)-1) else 1.0)
        acc += wj*bg_kernel(q, zz, s, mat)**2
    return acc

def S_bg(q, s, mat, n_bg=None):
    """Bare background spectrum from the density-weighted depth integral of [K D/q]^2.
    Integrates each slab on 120 depths with q-blocks to bound memory."""
    q = np.atleast_1d(np.asarray(q, float))
    nb = _req(s.n_bg, "background density n_bg") if n_bg is None else n_bg
    if nb == 0: return np.zeros_like(q)
    acc = sum(ratio*_bg_depth_integral(q, s, mat, z0, z1)
              for z0, z1, ratio in _background_slabs(s) if ratio > 0)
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
    if not s.has_roughness:
        raise ValueError("roughness requested but the sheet has no explicit [roughness] table; "
                         "roughness parameters have no defaults (absent = not modelled)")
    q = np.asarray(q, float); G = s.coupling_meV_nm*MEV_J/1e-9  # J/m
    return G**2*np.pi*s.delta**2*s.lam**2*np.exp(-(q*s.lam)**2/4)

# ---------- screening (T=0 RPA, no local-field correction: modelled) ----------
def q_tf(mat):
    aB = 4*np.pi*mat["epsilon_r"]*EPS0*HBAR**2/(mat["m_star"]*E**2)
    return 2.0/aB, aB

def dielectric(q, s, mat):
    q = np.atleast_1d(np.asarray(q, float)); kF = np.sqrt(2*np.pi*_req(s.n, "electron density n"))
    qtf, _ = q_tf(mat); F = ee_form_factor(q, s, mat)
    x = q/(2*kF); lind = np.where(x <= 1, 1.0, 1-np.sqrt(np.clip(1-x**-2, 0, None)))
    return 1.0 + (qtf/np.maximum(q, 1e-30))*F*lind

# ---------- Born lifetimes ----------
def _angular_gl(nn=32):
    """Gauss-Legendre nodes/weights on theta in [0, pi] with geometrically widening
    segments from theta=0 (the integrand is sharply peaked at small angles for large
    kF*d_s; a uniform 721-point rule under-resolves tau_q there, round-1 review)."""
    x, w = np.polynomial.legendre.leggauss(nn)
    edges = [0.0]; step = np.pi/1024
    while edges[-1] < np.pi: edges.append(min(np.pi, edges[-1]+step)); step *= 2
    th = np.concatenate([0.5*(a+b)+0.5*(b-a)*x for a, b in zip(edges[:-1], edges[1:])])
    wt = np.concatenate([0.5*(b-a)*w for a, b in zip(edges[:-1], edges[1:])])
    return th, wt

def lifetimes(Sfun, s, mat):
    """Born lifetimes for a bare spectrum and a supported configuration law."""
    _check_charge_law(s)
    return _lifetimes(Sfun, s, mat)

def _lifetimes(Sfun, s, mat):
    """1/tau = m*/(2pi hbar^3) int dtheta S_scr(q) w, q=2kF sin(theta/2), integrated
    on [0,pi] and doubled (integrand symmetric). GL nodes avoid theta=0 exactly."""
    kF = np.sqrt(2*np.pi*_req(s.n, "electron density n")); th, wt = _angular_gl()
    q = np.maximum(2*kF*np.sin(th/2), 1.0)
    eps = dielectric(q, s, mat); Ss = Sfun(q)/eps**2
    pre = mat["m_star"]/(2*np.pi*HBAR**3)
    rq = pre*2*np.sum(wt*Ss); rt = pre*2*np.sum(wt*Ss*(1-np.cos(th)))
    return dict(tau_t=1/rt if rt > 0 else np.inf, tau_q=1/rq if rq > 0 else np.inf,
                rate_t=rt, rate_q=rq, kF=kF)

BG_UNIT_M3 = 1e20  # 1e14 cm^-3; background rates are exactly linear in n_bg
def bg_rate_per_density(s, mat):
    """(rate_t, rate_q) per unit n_bg [s^-1 per m^-3], from the slab spectrum at
    BG_UNIT_M3 — independent of the sheet's own n_bg (works when n_bg=0 or unstated;
    the slab must be stated)."""
    lt = lifetimes(lambda q: S_bg(q, s, mat, n_bg=BG_UNIT_M3), s, mat)
    return lt["rate_t"]/BG_UNIT_M3, lt["rate_q"]/BG_UNIT_M3

def remote_rate_per_density(s, mat):
    lt = lifetimes(lambda q: S_remote(q, s, mat, n_d=1e15), s, mat)
    return lt["rate_t"]/1e15, lt["rate_q"]/1e15

def all_lifetimes(s, mat, *, rate_sensitivity=False):
    """Per-mechanism Born lifetimes for every mechanism whose inputs are stated.
    A mechanism with unstated inputs is ABSENT from the result (never defaulted);
    total then carries complete=False and excludes=[...]. With correlated donors
    this is refused unless rate_sensitivity=True (labelled rate-only result)."""
    _check_charge_law(s, rate_sensitivity=rate_sensitivity)
    res, excludes = {}, []
    if s.n_d is not None: res["remote"] = _lifetimes(lambda q: _S_remote(q, s, mat), s, mat)
    else: excludes.append("remote (n_d not stated)")
    if s.n_bg is not None: res["background"] = _lifetimes(lambda q: S_bg(q, s, mat), s, mat)
    else: excludes.append("background (n_bg not stated)")
    if s.has_roughness: res["roughness"] = _lifetimes(lambda q: S_rough(q, s), s, mat)
    else: excludes.append("roughness (no explicit [roughness] table)")
    if not res: raise ValueError("no scattering mechanism has stated inputs; nothing to compute")
    rt = sum(r["rate_t"] for r in res.values()); rq = sum(r["rate_q"] for r in res.values())
    mu = lambda tau: E*tau/mat["m_star"]*1e4  # cm^2/Vs
    for r in res.values(): r["mu_cm2Vs"] = mu(r["tau_t"])
    label = "RATE SENSITIVITY ONLY (correlated donors; no matching potential)" if is_correlated(s) else ""
    if label and "remote" in res:
        res["remote"]["label"] = label
    res["total"] = dict(tau_t=1/rt if rt > 0 else np.inf, tau_q=1/rq if rq > 0 else np.inf,
                        rate_t=rt, rate_q=rq, mu_cm2Vs=mu(1/rt) if rt > 0 else np.inf,
                        dingle=(rq/rt) if rt > 0 else np.inf,
                        complete=not excludes, excludes=excludes,
                        label=label)
    return res

def calibrate_background(s, mu_measured_cm2Vs, mat, *, gate_passed: bool, source: str,
                         accept_excluded: list[str] | tuple[str, ...] = ()):
    """Return a schema-v1 [modelled.H_background_calibrated] entry after explicit approval.

    gate_passed is the caller's attestation of dis-donors-2 acceptance and
    xv-mobility agreement for the fixed disorder model. The function checks
    only that the flag is True and cannot verify either condition. The caller
    supplies the sheet [sources] code and location for the stated zero-field
    mobility as source. The function checks that this text is nonblank.

    If all_lifetimes reports any excluded mechanisms for the calibration
    model, pass its total's excludes list as accept_excluded to acknowledge
    that their mobility deficit is absorbed into n_bg. The entry records the
    included and excluded mechanisms. The sheet stays untouched.
    """
    if gate_passed is not True:
        raise ValueError("background calibration gate requires dis-donors-2 acceptance "
                         "and agreement from xv-mobility")
    if not np.isfinite(mu_measured_cm2Vs) or mu_measured_cm2Vs <= 0:
        raise ValueError("calibration requires a positive finite zero-field mobility in cm^2/(V s)")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("calibration requires the source of the stated zero-field mobility")
    if s.measured_mu_cm2Vs is not None and mu_measured_cm2Vs != s.measured_mu_cm2Vs:
        raise ValueError("calibration mobility does not match the sheet's stated value")
    _req(s.n_d, "donor sheet density n_d (fixed for calibration)")
    model = all_lifetimes(replace(s, n_bg=0.0), mat)
    excludes = model["total"]["excludes"]
    if not isinstance(accept_excluded, (list, tuple)) or tuple(accept_excluded) != tuple(excludes):
        raise ValueError(f"calibration requires accept_excluded={excludes!r} to match the model's "
                         "exclusions. The mobility deficit from excluded mechanisms is absorbed into n_bg.")
    fixed_t = model["total"]["rate_t"]
    slope_t, _ = bg_rate_per_density(s, mat)
    if not np.isfinite(slope_t) or slope_t <= 0:
        raise ValueError("calibration requires a positive finite background rate per density")
    target_t = E*1e4/(mat["m_star"]*mu_measured_cm2Vs)
    excess_t = target_t - fixed_t
    tolerance = 8*np.finfo(float).eps*max(target_t, fixed_t)
    if not np.isfinite(excess_t) or excess_t < -tolerance:
        raise ValueError("fixed scattering rates already exceed the rate for the stated mobility")
    density_cm3 = max(0.0, float(excess_t))/slope_t/1e6
    included_text = ", ".join(mechanism for mechanism in model if mechanism != "total")
    excluded_text = ", ".join(excludes) or "none"
    error = "Model-dependent density. Uncertainty from the fixed inputs is unquantified."
    if excludes:
        error += " The mobility deficit from the excluded mechanisms is absorbed into n_bg."
    entry = dict(
        kind="calibrated", value=float(density_cm3), unit="cm^-3",
        fills=["structure.background_impurity_density_per_cm3"],
        calibrated_on=dict(quantity="electrons.mobility_cm2_per_Vs", label="mu(B=0)", source=source),
        independent_of_stated_mobility=False,
        statement="The background impurity density is calibrated to the stated zero-field mobility.",
        reasoning=("Invert the linear background transport rate with the other model inputs fixed. "
                   f"The T=0 Born/RPA model includes {included_text} and excludes {excluded_text}."),
        basis=[source],
        error=error,
        check=dict(method="Compare the predicted quantum lifetime with the low-field SdH envelope",
                   against="trace.derived_checks", status="pending", result=""),
    )
    if s.bg_barriers is not None:
        depth, ratio = s.bg_barriers
        entry["supplies"] = ["background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"]
        entry["params"] = dict(barrier_over_well=ratio, barrier_depth_nm=depth*1e9)
    return {"modelled": {"H_background_calibrated": entry}}

def mu_remote_asymptotic(s, mat):
    """Ideal-plane finite-Thomas-Fermi reference (NOT a small-angle approximation):
    F_d=F=1, eps(q)=1+qTF/q, with the exact angular Jacobian theta->q, by 1D
    quadrature (prefactor kept, no fit)."""
    _check_charge_law(s)
    kF = np.sqrt(2*np.pi*_req(s.n, "electron density n")); qtf, _ = q_tf(mat)
    _req(s.n_d, "donor sheet density n_d"); _req(s.d_s, "donor-plane distance d_s")
    # theta->q: 1/tau_t = m*/(2pi hbar^3) int_0^2kF dq [2 q^2/(kF^2 sqrt(4kF^2-q^2))] S_scr(q)
    f = lambda q: (2*q**2/(kF**2*np.sqrt(max(4*kF**2-q**2, 1e-30))))*np.exp(-2*q*s.d_s)/(q+qtf)**2
    val, _ = quad(f, 0, 2*kF*(1-1e-9), limit=300)
    rate = (mat["m_star"]/(2*np.pi*HBAR**3))*s.n_d*(E**2/(2*mat["epsilon_r"]*EPS0))**2*val
    return E/(mat["m_star"]*rate)*1e4 if rate > 0 else np.inf

def mu_remote_asymptotic_thscreening(s, mat):
    """th-screening Eq. (sc:mob) strong-screening large-kF*d limit:
    mu ~= (8e/(pi hbar)) (kF d)^3 / n_d  [converted to cm^2/Vs]."""
    _check_charge_law(s)
    kF = np.sqrt(2*np.pi*_req(s.n, "electron density n"))
    _req(s.n_d, "donor sheet density n_d"); _req(s.d_s, "donor-plane distance d_s")
    return 8*E/(np.pi*HBAR)*(kF*s.d_s)**3/s.n_d*1e4

# ---------- realisations by FFT (memory O(N^2); see nodes/dis-donors.md, OOM note) ----------
def realise(s, mat, L=4e-6, N=256, seed=1, include=("remote", "background", "roughness")):
    """Bare potential on an N x N periodic box. Remote donors: explicit Poisson positions
    binned to the grid (shift <= dx/2; spectrum unbiased, modes with q*dx<<1 carry the
    weight since e^{-qd} suppresses q >~ 1/d), then one FFT gives sum_j e^{-iq.r_j}.
    Background/roughness: Gaussian synthesis from S(q) via FFT of real white noise, which
    is automatically Hermitian, so U is real with <U^2>=int d2q/(2pi)^2 S(q) (no factor 1/2).
    The donor positions returned are the unbinned ones.
    Grid: origin is the corner (0,0); cell (i,j) covers [i dx,(i+1)dx) x [j dx,(j+1)dx)
    and a donor in it is treated as at its centre ((i+1/2)dx,(j+1/2)dx), so the
    displacement is at most dx/2 per axis relative to that centre. The square grid
    has a per-axis Nyquist frequency pi/dx and reaches sqrt(2)*pi/dx at its corners
    for an even N.
    Correlated donors are refused here (no configuration law; see _check_charge_law)."""
    _check_charge_law(s)
    if "remote" in include: _req(s.n_d, "donor sheet density n_d (realise)")
    if "background" in include: _req(s.n_bg, "background density n_bg (realise)")
    if "roughness" in include and not s.has_roughness:
        raise ValueError("roughness requested in realise() but the sheet has no explicit "
                         "[roughness] table; drop it from include= or state the parameters")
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
    Evaluated on radial nodes with mode counts, O(N^2) memory for the |q| histogram only.
    Refused for correlated donors when 'remote' is included (that spectrum has no
    matching realisation here)."""
    if "remote" in include: _check_charge_law(s)
    dx = L/N; q1 = 2*np.pi*np.fft.fftfreq(N, d=dx)
    Q = np.sqrt(q1[:, None]**2+q1[None, :]**2).ravel(); Q = Q[Q > 0]
    nodes = np.geomspace(Q.min()*0.9, Q.max(), 400)
    Stot = np.zeros_like(nodes)
    if "remote" in include: Stot += S_remote(nodes, s, mat)
    if "background" in include: Stot += S_bg(nodes, s, mat)
    if "roughness" in include: Stot += S_rough(nodes, s)
    if not np.any(Stot > 0): return 0.0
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
    return dict(B_T=B, lB_nm=lB*1e9, EC_meV=EC/MEV_J,
                kF_per_nm=np.sqrt(2*np.pi*_req(s.n, "electron density n"))*1e-9)
