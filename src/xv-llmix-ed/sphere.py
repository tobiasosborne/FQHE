"""Spin-polarized sphere ED in chord-Coulomb units; LL indices start at zero."""

from dataclasses import dataclass
from itertools import combinations
from math import exp, lgamma, sqrt
import warnings

import numpy as np
from numba import njit
from scipy import sparse
from scipy.linalg import eigh
from scipy.special import betaln, gammaln
from scipy.sparse.linalg import eigsh, lobpcg


@njit
def phase(power):
    return 1 if power % 2 == 0 else -1


@njit
def log_triangle(a, b, c):
    return 0.5 * (lgamma((a + b - c)//2 + 1) + lgamma((a - b + c)//2 + 1)
                  + lgamma((-a + b + c)//2 + 1) - lgamma((a + b + c)//2 + 2))


@njit
def three_j(a, b, c, x, y, z):
    """Racah sum with all angular momenta and projections doubled."""
    if x+y+z != 0 or abs(x) > a or abs(y) > b or abs(z) > c or not abs(a-b) <= c <= a+b:
        return 0.
    ab = (a + b - c)//2
    ax, by = (a - x)//2, (b + y)//2
    ca, cb = (c - b + x)//2, (c - a - y)//2
    prefactor = log_triangle(a, b, c)
    for j, m in ((a, x), (b, y), (c, z)):
        prefactor += 0.5 * (lgamma((j + m)//2 + 1) + lgamma((j - m)//2 + 1))
    result = 0.
    for k in range(max(0, -ca, -cb), min(ab, ax, by) + 1):
        den = (lgamma(k+1) + lgamma(ab-k+1) + lgamma(ax-k+1)
               + lgamma(by-k+1) + lgamma(ca+k+1) + lgamma(cb+k+1))
        result += phase(k) * exp(prefactor - den)
    return phase((a - b - z)//2) * result


@njit
def six_j(a, b, c, d, e, f):
    for i, j, k in ((a, b, c), (a, e, f), (d, b, f), (d, e, c)):
        if not abs(i-j) <= k <= i+j:
            return 0.
    lower = ((a+b+c)//2, (a+e+f)//2, (d+b+f)//2, (d+e+c)//2)
    upper = ((a+b+d+e)//2, (a+c+d+f)//2, (b+c+e+f)//2)
    prefactor = (log_triangle(a, b, c) + log_triangle(a, e, f)
                 + log_triangle(d, b, f) + log_triangle(d, e, c))
    result = 0.
    for k in range(max(lower), min(upper) + 1):
        term = prefactor + lgamma(k + 2)
        for bound in lower:
            term -= lgamma(k - bound + 1)
        for bound in upper:
            term -= lgamma(bound - k + 1)
        result += phase(k) * exp(term)
    return result


@njit
def cg(a, b, c, x, y):
    return phase((a-b+x+y)//2) * sqrt(c+1) * three_j(a, b, c, x, y, -x-y)


@dataclass(frozen=True)
class Orbitals:
    flux: int
    top: int

    @property
    def levels(self):
        return np.repeat(np.arange(self.top+1), self.flux+1+2*np.arange(self.top+1))

    @property
    def momenta(self):
        return np.concatenate([np.arange(-l, l+1, 2)
                               for l in self.flux + 2*np.arange(self.top+1)])

    @property
    def radius(self):
        return sqrt(self.flux/2)

    def kinetic(self, n):
        return n + n*(n+1)/self.flux


@njit
def density_tensors(flux, ell, momenta):
    """One-particle normalized spherical harmonic C_{kh} with h fixed by m."""
    count = len(ell)
    result = np.zeros((count, count, max(ell) + 1))
    for a in range(count):
        for c in range(count):
            h = momenta[a] - momenta[c]
            scale = phase((momenta[a]-flux)//2) * sqrt((ell[a]+1)*(ell[c]+1))
            for k in range(max(abs(h), abs(ell[a]-ell[c]))//2, (ell[a]+ell[c])//2 + 1):
                result[a,c,k] = (scale * three_j(ell[a], 2*k, ell[c], -flux, 0, flux)
                                 * three_j(ell[a], 2*k, ell[c], -momenta[a], h, momenta[c]))
    return result


def groups(momenta, order):
    grouped = {}
    for indices in combinations(range(len(momenta)), order):
        grouped.setdefault(sum(momenta[i] for i in indices), []).append(indices)
    return {m: np.asarray(indices, dtype=np.int64) for m, indices in grouped.items()}


@njit
def product_basis_vertex(tensors, momenta, pairs, multipoles):
    matrix = np.empty((len(pairs), len(pairs)))
    for i, (a, b) in enumerate(pairs):
        for j in range(i+1):
            c, d = pairs[j]
            direct_phase = phase((momenta[a]-momenta[c])//2)
            exchange_phase = phase((momenta[a]-momenta[d])//2)
            value = 0.
            for k in range(len(multipoles)):
                value += multipoles[k] * (
                    direct_phase * tensors[a,c,k] * tensors[b,d,k]
                    - exchange_phase * tensors[a,d,k] * tensors[b,c,k])
            matrix[i,j] = matrix[j,i] = value
    return matrix


def coulomb_pairs(orbitals):
    momenta = orbitals.momenta
    tensors = density_tensors(orbitals.flux, orbitals.flux+2*orbitals.levels, momenta)
    k = np.arange(tensors.shape[2])
    coulomb = np.ones(len(k))/orbitals.radius
    # Subtract the coincidence delta, which vanishes on antisymmetric pairs.
    harmonic = np.r_[0., np.cumsum(1./k[1:])]
    squared = -(2*k+1)*harmonic/(2*orbitals.radius**2)
    pairs = groups(momenta, 2)
    values, tail_norm_squared = {}, 0.
    for m, pair in pairs.items():
        interaction = product_basis_vertex(tensors, momenta, pair, coulomb)
        second_moment = product_basis_vertex(tensors, momenta, pair, squared)
        tail = second_moment - interaction @ interaction
        tail_norm_squared = max(tail_norm_squared, eigh(tail, eigvals_only=True)[-1])
        values[m] = interaction
    return pairs, values, tail_norm_squared


def ll_moment(flux, angular, power):
    """LLL pair moment <V**power> from the integral in th-pseudopotentials."""
    a = flux - power/2
    if a <= angular - 1:
        return np.inf

    def log_integral(value):
        return (gammaln(value+angular+2) + gammaln(value-angular+1)
                - 2*gammaln(value+2))

    return exp(log_integral(a) - log_integral(flux)) / (2*sqrt(flux/2))**power


def lll_pairs(flux, coefficients):
    """Lift scalar pair coefficients indexed by total angular momentum."""
    momenta = Orbitals(flux, 0).momenta
    pairs = groups(momenta, 2)
    operators = {}
    for m, pair in pairs.items():
        angular = [l for l in coefficients if 2*l >= abs(m)]
        transform = sqrt(2.) * np.asarray(
            [[cg(flux, flux, 2*l, momenta[a], momenta[b]) for l in angular] for a, b in pair])
        operators[m] = (transform * [coefficients[l] for l in angular]) @ transform.T
    return pairs, operators


def antisymmetric_channels(flux):
    return range(flux-1, -1, -2)


@njit
def popcount(value):
    count = 0
    while value:
        count += 1
        value &= value-1
    return count


@njit
def remove_pair(mask, a, b):
    abit, bbit = 1 << a, 1 << b
    sign = phase(popcount(mask & (abit-1)))
    mask ^= abit
    sign *= phase(popcount(mask & (bbit-1)))
    return mask ^ bbit, sign


@njit
def fock_csr(states, masks, pair_index, starts, targets, amplitudes):
    # Two passes avoid storing intermediate duplicate pair contributions.
    n = len(states)
    ptr = np.zeros(n+1, dtype=np.int64)
    work = np.zeros(n)
    seen = np.full(n, -1)
    touched = np.empty(n, dtype=np.int32)
    for pass_number in range(2):
        if pass_number == 1:
            seen[:] = -1
        data = np.empty(ptr[-1])
        indices = np.empty(ptr[-1], dtype=np.int32)
        for i, state in enumerate(states):
            count = 0
            for j in range(len(state)):
                a = state[j]
                for b in state[j+1:]:
                    mask, sign = remove_pair(masks[i], a, b)
                    p = pair_index[a,b]
                    for target in range(starts[p], starts[p+1]):
                        c, d = targets[target]
                        bits = (1 << c) | (1 << d)
                        if mask & bits:
                            continue
                        spot = np.searchsorted(masks, mask | bits)
                        if spot == n or masks[spot] != mask | bits:
                            continue
                        if seen[spot] != i:
                            seen[spot] = i
                            touched[count] = spot
                            count += 1
                            work[spot] = 0.
                        _, new_sign = remove_pair(mask | bits, c, d)
                        work[spot] += sign * new_sign * amplitudes[target]
            if pass_number == 0:
                ptr[i+1] = ptr[i] + count
            else:
                out = slice(ptr[i], ptr[i+1])
                indices[out] = touched[:count]
                data[out] = work[touched[:count]]
    return ptr, indices, data


def lift_pairs(states, pairs, values, orbital_count):
    if orbital_count > 62:
        raise ValueError("the direct bit-mask basis supports at most 62 orbitals")
    masks = ((np.int64(1) << states).sum(axis=1))
    order = np.argsort(masks)
    pair_index = np.empty((orbital_count, orbital_count), dtype=np.int64)
    starts, targets, amplitudes = [0], [], []
    for m, block in pairs.items():
        for p, (a, b) in enumerate(block):
            pair_index[a,b] = len(starts)-1
            nonzero = np.flatnonzero(np.abs(values[m][:,p]) > 1e-14)
            starts.append(starts[-1]+len(nonzero))
            targets.extend(block[nonzero])
            amplitudes.extend(values[m][nonzero,p])
    ptr, idx, data = fock_csr(states[order], masks[order], pair_index, np.asarray(starts),
                             np.asarray(targets).reshape(-1, 2), np.asarray(amplitudes))
    result = sparse.csr_matrix((data, idx, ptr), shape=(len(states), len(states)))
    reverse = np.argsort(order)
    return result[reverse][:,reverse]


def lift_small(states, targets, matrices):
    """Lift a low-orbital antisymmetric operator of any given body rank."""
    lookup = {tuple(state): i for i, state in enumerate(states)}
    by_input = {}
    for m, block in targets.items():
        for j, source in enumerate(block):
            by_input[tuple(source)] = list(zip(block, matrices[m][:,j]))
    rank = len(next(iter(by_input)))
    result = np.zeros((len(states), len(states)))
    for j, state in enumerate(states):
        for positions in combinations(range(len(state)), rank):
            active = tuple(state[p] for p in positions)
            remaining = tuple(p for p in state if p not in active)
            sign = phase(sum(positions) - rank*(rank-1)//2)
            for output, value in by_input[active]:
                if any(p in remaining for p in output):
                    continue
                row = lookup[tuple(sorted((*remaining, *output)))]
                swaps = sum(p < q for p in remaining for q in output)
                result[row,j] += sign * phase(swaps) * value
    return result


def sector(orbitals, particles, momentum):
    levels, momenta = orbitals.levels, orbitals.momenta
    states = np.asarray([s for s in combinations(range(len(levels)), particles)
                         if sum(momenta[i] for i in s) == momentum],
                        dtype=np.int64).reshape(-1, particles)
    return states, orbitals.kinetic(levels[states]).sum(axis=1)


def raising(orbitals, states, higher):
    momenta, levels = orbitals.momenta, orbitals.levels
    lookup = {tuple(state): j for j, state in enumerate(higher)}
    rows, cols, values = [], [], []
    for j, state in enumerate(states):
        for p, a in enumerate(state):
            ell = orbitals.flux + 2*levels[a]
            m = momenta[a]
            if m == ell or a+1 in state:
                continue
            dest = state.copy()
            dest[p] += 1
            rows.append(lookup[tuple(dest)])
            cols.append(j)
            values.append(sqrt((ell-m)*(ell+m+2))/2)
    return sparse.csr_matrix((values, (rows, cols)), shape=(len(higher), len(states)))


def lowest(matrix, count):
    if len(matrix.shape) != 2 or matrix.shape[0] == 0:
        raise ValueError("empty Hamiltonian")
    if not sparse.issparse(matrix) or matrix.shape[0] <= max(50, count+1):
        dense = matrix.toarray() if sparse.issparse(matrix) else matrix
        return eigh(dense, subset_by_index=(0, min(count, len(dense))-1))
    inverse = 1./np.maximum(1., abs(matrix.diagonal()))
    # Compact shifted sparse solve is avoided at the largest shell. A fixed
    # random start breaks exact angular-momentum selection in the M=0 basis.
    v0 = np.random.default_rng(42).normal(size=len(inverse)) * inverse
    values, vectors = eigsh(matrix, k=count, which="SA", v0=v0, tol=2e-12)
    order = np.argsort(values)
    return values[order], vectors[:,order]


def lowest_from_lll(matrix, kinetic, count):
    """Block iteration seeded with the LLL; use Lanczos if it stalls."""
    active = np.flatnonzero(kinetic == 0)
    if len(active) < count or matrix.shape[0] < 100:
        return lowest(matrix, count)
    start = np.zeros((len(kinetic), len(active)+1))
    start[active, np.arange(len(active))] = 1.
    preconditioner = sparse.diags(1./np.maximum(1., abs(matrix.diagonal())))
    start[:,-1] = preconditioner.diagonal()*np.random.default_rng(42).normal(size=len(kinetic))
    with warnings.catch_warnings():
        # LOBPCG checks every trial vector. Only the requested eigenpairs
        # enter the residual check below and in the output.
        warnings.filterwarnings("ignore", message=r"Exited (at iteration|postprocessing).*",
                                category=UserWarning, module=__name__)
        values, vectors = lobpcg(matrix, start, M=preconditioner, largest=False,
                                 maxiter=80, tol=1e-10)
    vectors, values = vectors[:,:count], values[:count]
    if np.max(np.linalg.norm(matrix @ vectors-vectors*values, axis=0)) > 2e-9:
        return lowest(matrix, count)
    return values, vectors
