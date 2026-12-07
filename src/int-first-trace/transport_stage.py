"""int-first-trace transport stage: local law sigma(nu) -> effective tensor of the tile -> van der Pauw square.

Uses xv-tr-local-b (accepted) read-only: transport.rectangle, effective_tensor, _stream_matrix (only for its
current-layer ratio), corner_contacts, contact_mesh, electrodes, current_pairs.

Units: resistivities in R_K = h/e^2, conductivities in e^2/h (G_0). Dictionary signs: at B > 0,
rho_xy = +B/(n e) > 0, sigma_xy = -rho_xy/(rho_xx^2 + rho_xy^2).

LOCAL LAW (hypotheses of node int-first-trace; see nodes/int-first-trace.md):
  LC1  local Hall: rho_xy(r) = 1/nu(r) R_K (= B/(n(r) e)), sign reversed at -B.
  LC2  local loss in compressible regions: rho_xx(r) = r_c = 1/(n_bar e mu_0), mu_0 the zero-field Born
       mobility of dis-donors-2 at the run's n_bg (= stated mu at the calibrated n_bg). Field independent.
  LC3  incompressible floor: within d(nu) = |nu - nu_k| <= pin_tol of a jump filling nu_k of the
       energy function at B, rho_xx = eps_floor * r_c; between pin_tol and pin_tol + ramp the loss rises
       linearly in d to r_c (continuity regulator).
  LC4  scale separation (xv-tr-local-b note 1): the 4 um tile is a representative periodic cell; its
       homogenised tensor is used in a homogeneous square.
"""
from dataclasses import dataclass
from pathlib import Path
import sys
import warnings

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/xv-tr-local-b"))
import transport as tr  # noqa: E402  (xv-tr-local-b, read-only)

E = 1.602176634e-19
H_PLANCK = 6.62607015e-34
R_K = H_PLANCK / E**2


@dataclass(frozen=True)
class Law:
    r_c: float              # compressible loss resistivity, R_K
    eps_floor: float = 1e-2  # incompressible rho_xx / r_c
    pin_tol: float = 2e-6    # filling tolerance for 'pinned' (>= certified screening error)
    ramp: float = 1e-3       # filling width of the linear loss ramp


def drude_r_c(n_cm2, mu_cm2Vs):
    """r_c = 1/(n e mu) in units of R_K."""
    return 1.0 / (n_cm2 * 1e4 * E * mu_cm2Vs * 1e-4) / R_K


def local_tensor(nu, jumps, law: Law, sign=+1):
    """(sigma_xx, sigma_xy) in e^2/h for local filling nu (array) under LC1-LC3; sign = sign of B."""
    nu = np.asarray(nu, float)
    d = np.full(nu.shape, np.inf)
    for nk in jumps:
        d = np.minimum(d, np.abs(nu - nk))
    frac = np.clip((d - law.pin_tol) / law.ramp, 0.0, 1.0)
    r = law.r_c * (law.eps_floor + (1 - law.eps_floor) * frac)
    P = sign / nu
    norm = r**2 + P**2
    return r / norm, -P / norm


def bilinear_field(nu_map, side, jumps, law, sign=+1):
    """Continuous field: periodic bilinear interpolation of nodal nu (node (i,j) at (i h, j h)), then the law."""
    N = nu_map.shape[0]
    h = side / N

    def field(x, y):
        fx, fy = np.asarray(x) / h, np.asarray(y) / h
        i0, j0 = np.floor(fx).astype(int), np.floor(fy).astype(int)
        tx, ty = fx - i0, fy - j0
        i0 %= N; j0 %= N
        i1, j1 = (i0 + 1) % N, (j0 + 1) % N
        v = ((1 - tx) * (1 - ty) * nu_map[i0, j0] + tx * (1 - ty) * nu_map[i1, j0]
             + (1 - tx) * ty * nu_map[i0, j1] + tx * ty * nu_map[i1, j1])
        return local_tensor(v, jumps, law, sign)
    return field


def pixel_field(nu_map, side, jumps, law, sign=+1):
    """Piecewise-constant field: cell (i,j) = [i h,(i+1)h) x [j h,(j+1)h) carries nu_map[i,j]."""
    N = nu_map.shape[0]
    h = side / N
    s, H = local_tensor(nu_map, jumps, law, sign)

    def field(x, y):
        i = np.floor(np.asarray(x) / h).astype(int) % N
        j = np.floor(np.asarray(y) / h).astype(int) % N
        return s[i, j], H[i, j]
    return field


def tile_tensor(nu_map, side, jumps, law, *, sign=+1, mesh_n=None, interp="bilinear"):
    """Homogenised conductivity tensor of the periodic tile (2x2, e^2/h) and the tile's current-layer ratio."""
    N = nu_map.shape[0]
    mesh_n = mesh_n or N
    mesh = tr.rectangle(side, side, mesh_n, mesh_n)
    field = (bilinear_field if interp == "bilinear" else pixel_field)(nu_map, side, jumps, law, sign)
    sig = tr.effective_tensor(mesh, field)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, ratio = tr._stream_matrix(mesh, field)
    return sig, ratio


def isotropic_rho(sig):
    """rho = sigma^-1, isotropised: rho_xx = (rho_xx + rho_yy)/2, rho_xy = (rho_xy - rho_yx)/2; anisotropy."""
    rho = np.linalg.inv(sig)
    rxx = 0.5 * (rho[0, 0] + rho[1, 1])
    rxy = 0.5 * (rho[0, 1] - rho[1, 0])
    aniso = (rho[0, 0] - rho[1, 1]) / (rho[0, 0] + rho[1, 1])
    sym_off = 0.5 * (rho[0, 1] + rho[1, 0])
    return rxx, rxy, aniso, sym_off


_VDP_CACHE = {}


def vdp_square(rxx, rxy, *, arm=0.01, n=128):
    """Homogeneous square, corner contacts A,B,C,D counterclockwise from bottom-left, arm per edge (units of W).
    Returns R_AB,DC and R_AC,DB (R_K) for the isotropic homogeneous resistivity (rxx, rxy), plus diagnostics."""
    key = (arm, n)
    if key not in _VDP_CACHE:
        contacts = tr.corner_contacts(1.0, arm)
        _VDP_CACHE[key] = (contacts, tr.contact_mesh(1.0, 1.0, n, n, contacts))
    contacts, mesh = _VDP_CACHE[key]
    norm = rxx**2 + rxy**2
    s, H = rxx / norm, -rxy / norm
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sol = tr.electrodes(mesh, tr.constant(s, H), contacts, tr.current_pairs(4, [(0, 1), (0, 2)]))
    R_AB_DC = sol.resistance(3, 2, drive=0)
    R_AC_DB = sol.resistance(3, 1, drive=1)
    return R_AB_DC, R_AC_DB, sol.warning_ratio, sol.stream_overshoot


def point_at(nu_map, jumps, law, side_nm, *, mesh_n=None, interp="bilinear", arm=0.01, vdp_n=128):
    """Full transport at one field: +B and -B tile tensors, isotropised rho, vdP readings, Onsager check."""
    out = {}
    sp, ratio_p = tile_tensor(nu_map, side_nm, jumps, law, sign=+1, mesh_n=mesh_n, interp=interp)
    sm, ratio_m = tile_tensor(nu_map, side_nm, jumps, law, sign=-1, mesh_n=mesh_n, interp=interp)
    out["onsager_dev"] = float(np.max(np.abs(sm - sp.T)) / np.max(np.abs(sp)))
    rp = isotropic_rho(sp); rm = isotropic_rho(sm)
    out.update(rho_xx=rp[0], rho_xy=rp[1], aniso=rp[2], rho_sym_off=rp[3], rho_xx_m=rm[0], rho_xy_m=rm[1],
               tile_ratio=max(ratio_p, ratio_m), sigma_xx=0.5 * (sp[0, 0] + sp[1, 1]), sigma_xy=0.5 * (sp[0, 1] - sp[1, 0]))
    a_p, h_p, w_p, o_p = vdp_square(rp[0], rp[1], arm=arm, n=vdp_n)
    a_m, h_m, w_m, o_m = vdp_square(rm[0], rm[1], arm=arm, n=vdp_n)
    out.update(R_AB_DC=a_p, R_AB_DC_m=a_m, R_AC_DB=h_p, R_AC_DB_m=h_m,
               R_xx=a_p, R_xy=0.5 * (h_p - h_m), vdp_ratio=max(w_p, w_m), vdp_overshoot=bool(o_p or o_m))
    return out
