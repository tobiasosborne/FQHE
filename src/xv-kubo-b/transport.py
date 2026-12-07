"""Independent periodic ED transport, in units t=a=ℏ=1 unless t is supplied.

Forward matrix element H[r,r+δ] = -t exp(i A_link) for charge -e.
Conductivities are in e²/h. Real-space arrays use the axis order (x, y).
"""

from dataclasses import dataclass
from math import gcd

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.sparse import csr_matrix


TAU = 2 * np.pi


def periodic_links(shape, flux, flux_noise=None):
    """Return link angles in Landau gauge plus a periodic transverse correction.

    `flux_noise` is a zero-mean array of *plaquette fluxes* in units of h/e.
    The magnetic seam makes the mean field legal for any integer total flux.
    """
    nx, ny = shape
    if min(shape) < 3 or abs(flux * nx * ny - round(flux * nx * ny)) > 1e-9:
        raise ValueError("a torus needs at least 3 sites per direction and integer total flux")
    ax = np.zeros(shape)
    ay = np.broadcast_to(TAU * flux * np.arange(nx)[:, None], shape).copy()
    ax[-1] = -TAU * flux * nx * np.arange(ny)
    if flux_noise is not None:
        flux_noise = np.asarray(flux_noise, dtype=float)
        if flux_noise.shape != shape or abs(flux_noise.mean()) > 1e-12:
            raise ValueError("periodic plaquette noise must match the torus and have zero mean")
        dx = np.exp(1j * TAU * np.fft.fftfreq(nx))[:, None] - 1
        dy = np.exp(1j * TAU * np.fft.fftfreq(ny))[None, :] - 1
        norm = abs(dx)**2 + abs(dy)**2
        norm[0, 0] = 1
        source = TAU * np.fft.fft2(flux_noise) / norm
        ax += np.fft.ifft2(-dy.conj() * source).real
        ay += np.fft.ifft2(dx.conj() * source).real
    return ax, ay


class Torus:
    def __init__(self, onsite, flux, flux_noise=None, hopping=1.0, *, links=None):
        self.onsite = np.asarray(onsite, dtype=float)
        self.shape = self.onsite.shape
        self.size = self.onsite.size
        self.hopping = hopping
        self.links = periodic_links(self.shape, flux, flux_noise) if links is None else links
        sites = np.arange(self.size).reshape(self.shape)
        self.sites = sites.ravel()
        self.neighbors = [np.roll(sites, -1, axis=axis).ravel() for axis in (0, 1)]

    def matrices(self, twist=(0., 0.), *, gauge="uniform", velocities=True):
        """Return H and optionally v_x,v_y. Seam gauge is exactly 2π-periodic."""
        h = np.diag(self.onsite.ravel().astype(complex))
        v = []
        for axis, (link, neighbor) in enumerate(zip(self.links, self.neighbors)):
            if gauge == "uniform":
                phase = link + twist[axis] / self.shape[axis]
            elif gauge == "seam":
                phase = link.copy()
                if axis == 0:
                    phase[-1, :] += twist[axis]
                else:
                    phase[:, -1] += twist[axis]
            else:
                raise ValueError("unknown twist gauge")
            value = (-self.hopping * np.exp(1j * phase)).ravel()
            h[self.sites, neighbor] = value
            h[neighbor, self.sites] = value.conj()
            if velocities:
                velocity = np.zeros_like(h)
                velocity[self.sites, neighbor] = 1j * value
                velocity[neighbor, self.sites] = -1j * value.conj()
                v.append(velocity)
        return (h, *v) if velocities else h


def box_disorder(shape, width, flux_width, seed):
    """Use independent uniform boxes of full widths W/t and W_phi/(h/e)."""
    rng = np.random.default_rng(seed)
    onsite = rng.uniform(-0.5, 0.5, shape) * width
    flux = rng.uniform(-0.5, 0.5, shape) * flux_width
    return onsite, flux - flux.mean()


@dataclass
class KuboSpectrum:
    energy: np.ndarray
    xx: np.ndarray
    yy: np.ndarray
    xy_symmetric: np.ndarray
    xy_antisymmetric: np.ndarray
    upper: tuple
    separation: np.ndarray

    @classmethod
    def from_matrices(cls, h, vx, vy):
        energy, u = eigh(h, check_finite=False)
        adjoint = u.conj().T
        jx = adjoint @ (csr_matrix(vx) @ u)
        jy = adjoint @ (csr_matrix(vy) @ u)
        cross = jx * jy.conj()
        upper = np.triu_indices(energy.size, 1)
        return cls(energy, abs(jx)**2, abs(jy)**2, cross.real,
                   cross.imag[upper], upper, energy[upper[1]] - energy[upper[0]])

    def conductivity(self, ef, eta, *, hall="bastin"):
        """Return xx, yy, xy, yx for each E_F; eta is a Lorentzian HWHM.

        The default integrates the antisymmetric Bastin kernel analytically.
        `adiabatic` uses the step-occupied interband formula with eta² in
        its energy-denominator; the longitudinal regulator is unchanged.
        """
        if eta <= 0:
            raise ValueError("eta must be positive for the longitudinal response")
        ef = np.atleast_1d(np.asarray(ef, dtype=float))
        offsets = ef[:, None] - self.energy
        spectral = eta / (offsets**2 + eta**2)
        symmetric = np.column_stack([
            (2 / self.energy.size) * ((spectral @ matrix) * spectral).sum(axis=1)
            for matrix in (self.xx, self.yy, self.xy_symmetric)
        ])
        left, right = self.upper
        if hall == "bastin":
            # Bound temporary storage even for many requested chemical potentials.
            antisymmetric = np.empty(ef.size)
            chunk_size = max(1, 750_000 // max(1, self.separation.size))
            for start in range(0, ef.size, chunk_size):
                section = slice(start, start + chunk_size)
                low, high = offsets[section, left], offsets[section, right]
                theta = np.arctan2(eta * self.separation, low * high + eta**2)
                kernel = theta - 0.5 * np.sin(2 * theta)
                small = theta < 1e-3
                kernel[small] = (2 / 3) * theta[small]**3 * (1 - theta[small]**2 / 5)
                gap2 = self.separation**2
                np.divide(kernel, gap2, out=kernel, where=gap2 > 0)
                antisymmetric[section] = (4 / self.energy.size) * (kernel @ self.xy_antisymmetric)
        elif hall == "adiabatic":
            weight = self.xy_antisymmetric / (self.separation**2 + eta**2)
            window = (offsets[:, left] >= 0) & (offsets[:, right] < 0)
            antisymmetric = (4 * np.pi / self.energy.size) * (window @ weight)
        else:
            raise ValueError("unknown Hall regulator")
        x, y, s = symmetric.T
        return np.column_stack((x, y, s + antisymmetric, s - antisymmetric))


def twist_conductivity(torus, ef, eta, *, mesh=5, hall="bastin"):
    """Compare multiple η at the same twists with one diagonalisation per twist."""
    eta = np.atleast_1d(eta)
    grid = TAU * (np.arange(mesh) + 0.5) / mesh
    total = np.zeros((eta.size, np.size(ef), 4))
    for tx in grid:
        for ty in grid:
            spectrum = KuboSpectrum.from_matrices(*torus.matrices((tx, ty)))
            for i, width in enumerate(eta):
                total[i] += spectrum.conductivity(ef, width, hall=hall)
    return total / mesh**2


@dataclass
class ChernResult:
    rank: int
    chern: float
    direct_gap: float
    indirect_gap: float
    max_phase: float
    min_overlap: float
    valence_top: float
    conduction_bottom: float


def twist_cherns(torus, ranks, *, mesh=7):
    """FHS on seam-gauge twists, with diagnostics for unresolved band crossings."""
    ranks = np.unique(np.asarray(ranks, dtype=int))
    if not ranks.size:
        return []
    if np.any((ranks <= 0) | (ranks >= torus.size)):
        raise ValueError("Chern diagnostics require 0 < occupied rank < site count")
    if mesh < 3:
        raise ValueError("use at least three twists per axis")
    highest = ranks[-1]
    vectors = np.empty((mesh, mesh, torus.size, highest), dtype=complex)
    lower = np.empty((mesh, mesh, ranks.size))
    upper = np.empty_like(lower)
    grid = TAU * (np.arange(mesh) + 0.5) / mesh
    for i, tx in enumerate(grid):
        for j, ty in enumerate(grid):
            h = torus.matrices((tx, ty), gauge="seam", velocities=False)
            if highest * 2 < torus.size:
                e, u = eigh(h, subset_by_index=(0, highest), check_finite=False)
            else:
                e, u = eigh(h, check_finite=False)
            vectors[i, j] = u[:, :highest]
            lower[i, j], upper[i, j] = e[ranks - 1], e[ranks]

    results = []
    for index, rank in enumerate(ranks):
        phases = np.empty((2, mesh, mesh), dtype=complex)
        smallest = np.inf
        for i in range(mesh):
            for j in range(mesh):
                u = vectors[i, j, :, :rank]
                for axis, neighbor in enumerate((((i + 1) % mesh, j), (i, (j + 1) % mesh))):
                    overlap = u.conj().T @ vectors[neighbor][:, :rank]
                    sign, _ = np.linalg.slogdet(overlap)
                    phases[axis, i, j] = sign
                    # The weakest singular value detects overlap zeros even for large rank.
                    smallest = min(smallest, np.linalg.svd(overlap, compute_uv=False)[-1])
        x, y = phases
        tile = np.angle(x * np.roll(y, -1, axis=0) * np.roll(x, -1, axis=1).conj() * y.conj())
        direct = np.min(upper[:, :, index] - lower[:, :, index])
        valence_top = lower[:, :, index].max()
        conduction_bottom = upper[:, :, index].min()
        chern = -tile.sum() / TAU if smallest > 1e-12 else np.nan
        results.append(ChernResult(rank, chern, direct, conduction_bottom - valence_top,
                                   abs(tile).max(), smallest, valence_top, conduction_bottom))
    return results


def tknn_gap(p, q, filled_bands):
    """Square-lattice gap label r=p C mod q in the principal window."""
    if q <= 0 or gcd(p, q) != 1 or not 0 <= filled_bands <= q:
        raise ValueError("use a reduced flux and an allowed band count")
    c = (pow(p, -1, q) * filled_bands) % q
    if 2 * c == q:
        raise ValueError("central nearest-neighbor square-lattice gap is closed")
    return c - q if 2 * c > q else c


def harper_bands(p, q, kx, ky, hopping=1.0):
    """Magnetic Bloch matrix in a q-site x-cell; kx is the cell twist."""
    if q < 1 or gcd(p, q) != 1:
        raise ValueError("flux must be a reduced fraction")
    h = np.diag((-2 * hopping * np.cos(ky + TAU * p * np.arange(q) / q)).astype(complex))
    for x in range(q):
        y = (x + 1) % q
        hop = -hopping * np.exp(1j * kx * (y == 0))
        h[x, y] += hop
        h[y, x] += hop.conjugate()
    return np.linalg.eigvalsh(h)


def born_drude(ef, disorder_width, flux, hopping=1.0):
    """T=0 on-shell square-lattice Born–Drude for box disorder, -4t<EF<0.

    Momentum-independent scattering and an inversion-symmetric Fermi contour
    make its collision time the transport time. The single-cyclotron-frequency
    field factor is the low-density approximation for noncircular contours.
    """
    if not -4 * hopping < ef < 0 or disorder_width <= 0:
        raise ValueError("require -4t < EF < 0 and positive box width")
    xmax = np.arccos(-ef / (2 * hopping) - 1)

    def dos_integrand(kx):
        c = -ef / (2 * hopping) - np.cos(kx)
        return 2 / (TAU**2 * hopping * np.sqrt(1 - c*c))

    dos = quad(dos_integrand, 0, xmax)[0]
    v2dos = quad(lambda x: (2 * hopping * np.sin(x))**2 * dos_integrand(x), 0, xmax)[0]
    lifetime = 1 / (TAU * (disorder_width**2 / 12) * dos)
    mass = TAU * dos
    omega_tau = TAU * flux / mass * lifetime
    sigma0 = TAU * v2dos * lifetime
    return sigma0 / (1 + omega_tau**2), lifetime, dos, omega_tau
