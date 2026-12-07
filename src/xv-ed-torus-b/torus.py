"""Rectangular torus ED for one spin-polarised Landau level (ell_B, E_C)."""

from dataclasses import dataclass
from math import comb, gcd, isfinite, log, pi, sqrt
from typing import Callable

import numpy as np
from numba import njit
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.special import erfc, erf, erfcx


@dataclass(frozen=True)
class Cell:
    flux: int
    aspect: float = 1.0
    theta_x: float = 0.0
    theta_y: float = 0.0

    def __post_init__(self):
        if not isinstance(self.flux, (int, np.integer)) or not 1 <= self.flux <= 62:
            raise ValueError("flux must be an integer from 1 to 62 (bit basis)")
        if not isfinite(self.aspect) or self.aspect <= 0:
            raise ValueError("Lx/Ly must be positive and finite")
        if not all(map(isfinite, (self.theta_x, self.theta_y))):
            raise ValueError("twists must be finite angles in radians")

    @property
    def area(self):
        return 2 * pi * self.flux

    @property
    def lx(self):
        return sqrt(self.area * self.aspect)

    @property
    def ly(self):
        return sqrt(self.area / self.aspect)

    def density(self, s, t):
        """One-particle guiding-centre density in the twisted Landau-gauge basis."""
        j = np.arange(self.flux)
        images, rows = np.divmod(j - t, self.flux)
        phase = s * (2 * pi * j - self.theta_y - pi * t) / self.flux
        matrix = np.zeros((self.flux, self.flux), dtype=complex)
        matrix[rows, j] = np.exp(1j * (phase - images * self.theta_x))
        return matrix


@dataclass(frozen=True)
class Profile:
    """Projected transverse probability density. FH scale is 1/b, SQ scale is w."""

    kind: str = "point"
    scale: float = 0.0

    def __post_init__(self):
        if self.kind not in ("point", "square", "fang-howard"):
            raise ValueError("unknown transverse profile")
        if not isfinite(self.scale) or self.scale < 0 or (self.kind == "point" and self.scale):
            raise ValueError("invalid transverse scale")

    def __call__(self, q):
        x = self.scale * np.asarray(q, dtype=float)
        if self.kind == "point" or self.scale == 0:
            return np.ones_like(x)
        if self.kind == "fang-howard":
            u = 1 / (1 + x)
            return u * (3 + u * (3 + 2 * u)) / 8
        # Laplace transform of the separation distribution below.
        z = x - 2j * pi
        j_complex = (z + np.expm1(-z)) / z**2
        b_complex = -np.expm1(-z) / z
        small = x < 0.01
        safe = np.where(small, 1, x)
        j_real = (safe + np.expm1(-safe)) / safe**2
        x_small = np.where(small, x, 0)
        series = 0.5 + x_small * (-1/6 + x_small * (1/24 + x_small * (-1/120 + x_small / 720)))
        return 2 * np.where(small, series, j_real) + j_complex.real + 3 / (2 * pi) * b_complex.imag

    def separation_density(self, s):
        """Density of s = |z-z'|/scale, for the non-point profiles."""
        if self.kind == "square":
            return (1 - s) * (2 + np.cos(2 * pi * s)) + 3 / (2 * pi) * np.sin(2 * pi * s)
        return np.exp(-s) * (3 + s * (3 + s)) / 8


def _grid(dx, dy, cutoff):
    s_max, t_max = int(cutoff / dx), int(cutoff / dy)
    s, t = np.meshgrid(np.arange(-s_max, s_max + 1), np.arange(-t_max, t_max + 1))
    radius = np.hypot(s * dx, t * dy)
    keep = radius <= cutoff
    return s[keep], t[keep], radius[keep]


def _ewald_at_separation(d, direct, reciprocal, area, alpha):
    """Periodic v_d minus isolated self, where v_d(r)=1/sqrt(r²+d²)."""
    radius = np.hypot(direct, d)
    short = np.sum(erfc(alpha * radius) / radius)
    a, b = reciprocal / (2 * alpha), alpha * d
    # Stable evaluation of e^(qd) erfc(a+b).
    long = np.sum((np.exp(-reciprocal * d) * erfc(a - b)
                   + np.exp(-a*a - b*b) * erfcx(a + b)) / reciprocal)
    isolated_long = erf(b) / d if d else 2 * alpha / sqrt(pi)
    uniform_short = 2 * sqrt(pi) / area * (np.exp(-b*b) / alpha - sqrt(pi) * d * erfc(b))
    return short + pi / area * long - isolated_long - uniform_short


def self_image(cell, profile=Profile(), alpha=None):
    """M_F with matched transverse background, independent of Landau level."""
    alpha = sqrt(pi / cell.area) if alpha is None else alpha
    if not isfinite(alpha) or alpha <= 0:
        raise ValueError("Ewald splitting must be positive and finite")
    if not isinstance(profile, Profile):
        raise ValueError("provide a separately evaluated self-image for a custom F(q)")
    _, _, direct = _grid(cell.lx, cell.ly, 10 / alpha)
    # The long-range integrand is bounded by the d=0 integrand at each u.
    _, _, reciprocal = _grid(2 * pi / cell.lx, 2 * pi / cell.ly, 20 * alpha)
    direct, reciprocal = direct[direct > 0], reciprocal[reciprocal > 0]

    def integrand(d):
        return _ewald_at_separation(d, direct, reciprocal, cell.area, alpha)

    if profile.scale == 0:
        return integrand(0.0)
    upper = 1 if profile.kind == "square" else np.inf
    return quad(lambda s: profile.separation_density(s) * integrand(s * profile.scale),
                0, upper, epsabs=2e-13, epsrel=2e-13)[0]


@njit
def _weighted_laguerre(n, arguments):
    """Evaluate e^(-x/2) L_n(x), keeping the recurrence scaled at large x."""
    out = np.empty_like(arguments)
    for i, x in enumerate(arguments):
        previous, current, scale = 0.0, 1.0, 0.0
        for k in range(n):
            following = ((2*k + 1 - x) * current - k * previous) / (k + 1)
            previous, current = current, following
            if max(abs(previous), abs(current)) > 1e100:
                previous *= 1e-100
                current *= 1e-100
                scale += log(1e100)
        out[i] = current * np.exp(scale - x/2)
    return out


def _pair_table(cell, s, t, weights):
    # Fold all aliases of the reciprocal lattice before the finite Fourier transform.
    m = cell.flux
    residues = np.zeros((m, m))
    np.add.at(residues, (t % m, s % m), weights / cell.area)
    return (np.fft.ifft(residues, axis=1).real * m).copy(order="C")


@dataclass(frozen=True)
class Interaction:
    cell: Cell
    table: np.ndarray
    image: float | None
    cutoff: float

    def absolute_energy(self, pair_energy, particles):
        if self.image is None:
            raise ValueError("supply the self-image to obtain absolute periodic energy")
        return pair_energy + particles * self.image / 2


def coulomb(cell, ll=0, profile: Callable = Profile(), qmax=None, image=None, tolerance=1e-14):
    """Normal-ordered Coulomb interaction. Custom F may supply nonprojected M_F.

    Automatic cutoffs assume |F| <= 1 over the entire reciprocal lattice.
    """
    if not isinstance(ll, (int, np.integer)) or ll < 0:
        raise ValueError("Landau level must be a nonnegative integer")
    if not isfinite(tolerance) or tolerance <= 0:
        raise ValueError("cutoff tolerance must be positive and finite")
    if qmax is None:
        delta = pi / max(cell.lx, cell.ly)
        log_bound = log(24 * pi / (cell.area * delta**2)) + (ll + 1)*log(4) - log(tolerance)
        qmax = 2 * delta + max(1, delta, sqrt(6 * max(0, log_bound)))
    if not isfinite(qmax) or qmax <= 0:
        raise ValueError("qmax must be positive and finite")
    s, t, q = _grid(2 * pi / cell.lx, 2 * pi / cell.ly, qmax)
    nonzero = q > 0
    s, t, q = s[nonzero], t[nonzero], q[nonzero]
    form_factor = np.broadcast_to(np.asarray(profile(q), dtype=float), q.shape)
    if not np.all(np.isfinite(form_factor)):
        raise ValueError("F(q) must be finite on the reciprocal lattice")
    ll_factor = _weighted_laguerre(ll, q*q/2)
    weights = 2*pi / q * form_factor * ll_factor**2
    if image is None and isinstance(profile, Profile):
        image = self_image(cell, profile)
    if image is not None and not isfinite(image):
        raise ValueError("self-image must be finite")
    return Interaction(cell, _pair_table(cell, s, t, weights), image, qmax)


def parent(cell, channels=(1,), qmax=20.0):
    """LLL model with unit pseudopotential in each supplied channel, including q=0."""
    if not isfinite(qmax) or qmax <= 0:
        raise ValueError("qmax must be positive and finite")
    s, t, q = _grid(2 * pi / cell.lx, 2 * pi / cell.ly, qmax)
    weights = np.zeros_like(q)
    for channel in channels:
        if not isinstance(channel, (int, np.integer)) or channel < 0:
            raise ValueError("channels must be nonnegative integers")
        weights += 4*pi * _weighted_laguerre(channel, q*q)
    return Interaction(cell, _pair_table(cell, s, t, weights), 0.0, qmax)


@njit
def _raw_basis(m, n, dimension):
    states = np.empty(dimension, np.int64)
    momenta = np.empty(dimension, np.int64)
    state = (1 << n) - 1
    for i in range(dimension):
        states[i] = state
        momentum = 0
        occupied = state
        while occupied:
            bit = occupied & -occupied
            momentum += _bit_index(bit)
            occupied ^= bit
        momenta[i] = momentum % m
        if i + 1 < dimension:
            bit = state & -state
            raised = state + bit
            state = raised | (((raised ^ state) >> 2) // bit)
    return states, momenta


@njit(inline="always")
def _popcount(bits):
    bits -= (bits >> 1) & 0x5555555555555555
    bits = (bits & 0x3333333333333333) + ((bits >> 2) & 0x3333333333333333)
    bits = (bits + (bits >> 4)) & 0x0F0F0F0F0F0F0F0F
    return ((bits * 0x0101010101010101) >> 56) & 0xff


@njit(inline="always")
def _bit_index(bit):
    return _popcount(bit - 1)


@njit
def _orbits(states, m, n, g, lookup):
    size = len(states)
    representatives = np.empty(size, np.int64)
    lengths = np.empty(size, np.int64)
    closures = np.empty(size, np.int8)
    orbit = np.full(size, -1, np.int32)
    shifts = np.empty(size, np.int16)
    signs = np.empty(size, np.int8)
    step = m // g
    mask = (1 << m) - 1
    count = 0
    for i, representative in enumerate(states):
        if orbit[i] >= 0:
            continue
        state, index, shift, sign = representative, i, 0, 1
        while True:
            orbit[index], shifts[index], signs[index] = count, shift, sign
            wrap = state >> (m - step)
            wrapping = _popcount(wrap)
            if wrapping * (n - wrapping) % 2:
                sign = -sign
            state = ((state << step) & mask) | wrap
            shift += 1
            if state == representative:
                break
            if lookup.size:
                index = lookup[state]
            else:
                index = np.searchsorted(states, state)
        representatives[count] = representative
        lengths[count], closures[count] = shift, sign
        count += 1
    return representatives[:count], lengths[:count], closures[:count], orbit, shifts, signs


@dataclass
class MomentumSlice:
    states: np.ndarray
    lookup: np.ndarray
    representatives: np.ndarray
    lengths: np.ndarray
    closures: np.ndarray
    orbit: np.ndarray
    shifts: np.ndarray
    signs: np.ndarray
    order: int

    def active(self, kx):
        g = self.order
        exponent = kx * self.lengths % g
        return np.flatnonzero(((self.closures == 1) & (exponent == 0))
                              | ((self.closures == -1) & (2 * exponent == g)))


class Basis:
    """K_y is mod M. Reduced spectra need only K_y=0,...,gcd(N,M)-1.

    K_x is mod gcd(N,M) and labels the translated Slater sum with the
    uniform twist phase removed from the common M/gcd(N,M) orbital shift.
    """

    def __init__(self, flux, particles):
        if not isinstance(particles, (int, np.integer)) or not 0 <= particles <= flux:
            raise ValueError("invalid particle count")
        self.flux = flux
        self.particles = particles
        self.order = gcd(flux, particles)
        states, momenta = _raw_basis(flux, particles, comb(flux, particles))
        self.sectors = [states[momenta == ky] for ky in range(flux)]

    def slice(self, ky, fast_lookup=True):
        if not 0 <= ky < self.flux:
            raise ValueError("K_y must be between zero and flux-1")
        states = self.sectors[ky]
        lookup = np.empty(0, np.int32)
        # Shared arrays are avoided across slices. One lookup costs at most 128 MiB.
        if fast_lookup and self.flux <= 25 and len(states) >= 1024:
            lookup = np.empty(1 << self.flux, np.int32)
            lookup[states] = np.arange(len(states), dtype=np.int32)
        return MomentumSlice(states, lookup, *_orbits(states, self.flux, self.particles,
                                                     self.order, lookup), self.order)


def _pair_transitions(table):
    m = table.shape[0]
    targets = np.zeros((m, m, m//2, 2), dtype=np.int64)
    values = np.zeros((m, m, m//2))
    counts = np.zeros((m, m), dtype=np.int64)
    for c in range(m):
        for d in range(c + 1, m):
            for a in range(m):
                b = (c + d - a) % m
                if a >= b:
                    continue
                index = counts[c, d]
                targets[c, d, index] = a, b
                values[c, d, index] = table[(c-a) % m, (a-d) % m] - table[(d-a) % m, (a-c) % m]
                counts[c, d] += 1
    return targets, values, counts


@njit(inline="always")
def _fermion_sign(state, bit):
    return 1 - 2 * (_popcount(state & (bit - 1)) & 1)


@njit
def _block_triplets(active, active_rows, states, lookup, reps, orbit, shifts, signs, lengths,
                    phase, targets, values, counts, m, n):
    capacity = len(active) * (1 + (n * (n - 1) // 2) * ((m - n) // 2))
    rows = np.empty(capacity, np.int32)
    columns = np.empty(capacity, np.int32)
    entries = np.empty(capacity, phase.dtype)
    used = 0
    for column, source in enumerate(active):
        state = reps[source]
        diagonal = 0.0
        first = state
        while first:
            cbit = first & -first
            first ^= cbit
            c = _bit_index(cbit)
            second = first
            one_removed = state ^ cbit
            sign_c = _fermion_sign(state, cbit)
            while second:
                dbit = second & -second
                second ^= dbit
                d = _bit_index(dbit)
                rest = one_removed ^ dbit
                removal = sign_c * _fermion_sign(one_removed, dbit)
                for pair in range(counts[c, d]):
                    value = values[c, d, pair]
                    a, b = targets[c, d, pair]
                    if a == c and b == d:
                        diagonal += value
                        continue
                    abit, bbit = 1 << a, 1 << b
                    if rest & (abit | bbit):
                        continue
                    final = rest | abit | bbit
                    index = lookup[final] if lookup.size else np.searchsorted(states, final)
                    destination = orbit[index]
                    row = active_rows[destination]
                    if row < 0:
                        continue
                    insertion = _fermion_sign(rest, bbit) * _fermion_sign(rest | bbit, abit)
                    amplitude = value * removal * insertion * signs[index]
                    weight = sqrt(lengths[source] / lengths[destination])
                    rows[used], columns[used] = row, column
                    entries[used] = amplitude * weight * phase[shifts[index]]
                    used += 1
        rows[used], columns[used], entries[used] = column, column, diagonal
        used += 1
    return rows[:used], columns[:used], entries[:used]


class TorusED:
    def __init__(self, interaction, particles):
        self.interaction = interaction
        self.basis = Basis(interaction.cell.flux, particles)
        self.transitions = _pair_transitions(interaction.table)

    def block(self, section, kx):
        g = self.basis.order
        if not 0 <= kx < g:
            raise ValueError("K_x must be between zero and gcd(N,M)-1")
        active = section.active(kx)
        if kx == 0:
            phase = np.ones(g)
        elif 2*kx == g:
            phase = (-1.0)**np.arange(g)
        else:
            phase = np.exp(2j*pi*kx*np.arange(g)/g)
        active_rows = np.full(len(section.lengths), -1, np.int32)
        active_rows[active] = np.arange(len(active), dtype=np.int32)
        rows, columns, entries = _block_triplets(
            active, active_rows, section.states, section.lookup, section.representatives,
            section.orbit, section.shifts, section.signs, section.lengths, phase,
            *self.transitions, self.basis.flux, self.basis.particles)
        return coo_matrix((entries, (rows, columns)), shape=(len(active), len(active))).tocsr()

    def spectrum(self, levels=2, full_zone=False, tolerance=2e-11):
        """Return sorted (pair energy, K_x, K_y, residual) for lowest levels in each sector.

        full_zone=True solves all K_y rather than quotienting out the COM partners.
        """
        if not isinstance(levels, (int, np.integer)) or levels < 1:
            raise ValueError("request at least one level per sector")
        g = self.basis.order
        out = []
        for ky in range(self.basis.flux if full_zone else g):
            section = self.basis.slice(ky)
            for kx in range(g//2 + 1):
                matrix = self.block(section, kx)
                dim = matrix.shape[0]
                if dim == 0:
                    continue
                count = min(dim, levels)
                if dim <= 140 or count >= dim - 1:
                    energies, vectors = eigh(matrix.toarray(), subset_by_index=(0, count-1))
                else:
                    rng = np.random.default_rng(413 + 31*ky + kx)
                    energies, vectors = eigsh(matrix, k=count, which="SA", tol=tolerance,
                                              ncv=min(dim, max(24, 2*count+1)),
                                              v0=rng.standard_normal(dim))
                errors = np.linalg.norm(matrix @ vectors - vectors * energies, axis=0)
                labels = [kx] if kx == 0 or 2*kx == g else [kx, g-kx]
                for energy, error in zip(energies, errors):
                    out.extend((energy, x, ky, error) for x in labels)
        return sorted(out)


def filled_pair_energy(interaction):
    """Full-shell pair energy from the trace over occupied antisymmetric pairs."""
    table = interaction.table
    m = len(table)
    return sum(table[0, (a-b) % m] - table[(b-a) % m, 0]
               for a in range(m) for b in range(a+1, m))
