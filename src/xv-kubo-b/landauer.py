"""Recursive strip Green functions and multiprobe Landauer–Büttiker response."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import schur, solve


def surface_green(z, onsite, forward):
    """Surface Green function from the stable subspace of the lead transfer matrix.

    A positive imaginary part selects outgoing modes, including at the band
    centre, where iterative decimation can start with a nearly singular block.
    The inter-layer hopping must be invertible, as it is for every lead here.
    """
    size = len(onsite)
    eye = np.eye(size)
    inverse_bare = z * eye - onsite
    top = solve(forward, np.column_stack((inverse_bare, -forward.conj().T)), check_finite=False)
    transfer = np.vstack((top, np.column_stack((eye, np.zeros_like(eye)))))
    _, basis, stable = schur(transfer, output="complex", sort=lambda value: abs(value) < 1,
                             check_finite=False)
    if stable != size:
        raise RuntimeError(f"expected {size} outgoing lead modes, found {stable}; check lead eta")
    upper, lower = basis[:size, :size], basis[size:, :size]
    propagation = solve(lower.T, upper.T, check_finite=False).T
    return solve(inverse_bare - forward @ propagation, eye, check_finite=False)


def chain(width, hopping):
    return -hopping * (np.eye(width, k=1) + np.eye(width, k=-1))


def strip_links(shape, flux, flux_noise):
    """Axial gauge with Ay=0 and plaquette circulation +2π(flux+noise)."""
    length, width = shape
    plaquettes = np.full((length - 1, width - 1), flux)
    if flux_noise is not None:
        if flux_noise.shape != plaquettes.shape:
            raise ValueError("strip flux_noise must have one value per open plaquette")
        plaquettes += flux_noise
    line = np.column_stack((np.zeros(length - 1), np.cumsum(plaquettes, axis=1)))
    return np.exp(-2j * np.pi * line)


@dataclass
class Contact:
    block: int
    sites: np.ndarray
    onsite: np.ndarray
    forward: np.ndarray
    attachment: np.ndarray


@dataclass
class Scattering:
    transmission: np.ndarray
    unitarity_error: float


class HallBar:
    """Magnetic strip with two matched end leads and optional ideal side probes.

    Lead order L, R, top-left, bottom-left, top-right, bottom-right. Side
    probes are field-free strips of width `probe_width` and coupling `probe_hop`.
    `probe_centers` are central sample x-indices. Longitudinal resistance uses
    the two top probes, and Hall uses the top-minus-bottom pair on the left.
    """

    def __init__(self, onsite, flux, flux_noise=None, *, hopping=1., probe_width=3,
                 probe_centers=None, probe_hop=None, probe_onsite=0.):
        onsite = np.asarray(onsite, dtype=float)
        length, width = onsite.shape
        if min(length, width) < 3 or hopping <= 0:
            raise ValueError("a strip needs at least three sites per direction and positive hopping")
        self.width = width
        self.probe_separation = None
        self.groups = []
        link = -hopping * strip_links(onsite.shape, flux, flux_noise)
        transverse = chain(width, hopping)
        lead_link = np.diag(-hopping * np.exp(-2j * np.pi * flux * np.arange(width)))
        probe_boundaries = {}
        if probe_centers is not None:
            x_left, x_right = probe_centers
            starts = [x - probe_width // 2 for x in probe_centers]
            if (probe_width < 1 or starts[0] < 1 or starts[0] + probe_width > starts[1]
                    or starts[1] + probe_width >= length):
                raise ValueError("side probes need disjoint interior x intervals")
            probe_boundaries = {start: probe_width for start in starts}
            self.probe_separation = x_right - x_left
        diagonal, connections = [], []
        probe_blocks = []
        x = 0
        while x < length:
            layers = probe_boundaries.get(x, 1)
            if x in probe_boundaries:
                probe_blocks.append(len(diagonal))
            self.groups.append((x, layers))
            block = np.zeros((layers * width, layers * width), dtype=complex)
            for i in range(layers):
                layer = slice(i * width, (i + 1) * width)
                block[layer, layer] = transverse + np.diag(onsite[x + i])
                if i < layers - 1:
                    next_layer = slice((i + 1) * width, (i + 2) * width)
                    block[layer, next_layer] = np.diag(link[x + i])
                    block[next_layer, layer] = np.diag(link[x + i].conj())
            diagonal.append(block)
            x += layers
            if x < length:
                connections.append(np.diag(link[x - 1]))
        self.hamiltonian = diagonal
        self.connections = []
        for left, right, connection in zip(diagonal[:-1], diagonal[1:], connections):
            cross = np.zeros((len(left), len(right)), complex)
            cross[-width:, :width] = connection
            self.connections.append(cross)
        self.contacts = [Contact(0, np.arange(width), transverse, lead_link.conj().T, lead_link.conj().T),
                         Contact(len(diagonal) - 1, np.arange(width), transverse, lead_link, lead_link)]
        probe_hop = hopping if probe_hop is None else probe_hop
        for block_index in probe_blocks:
            sites = np.arange(probe_width) * width
            probe_h = chain(probe_width, hopping) + probe_onsite * np.eye(probe_width)
            forward = -hopping * np.eye(probe_width)
            attachment = -probe_hop * np.eye(probe_width)
            self.contacts.extend([Contact(block_index, sites + width - 1, probe_h, forward, attachment),
                                  Contact(block_index, sites, probe_h, forward, attachment)])

    def scattering(self, ef, *, eta=1e-8, probes=True):
        """T[i,j] is transmission from j to i, with reflection on the diagonal."""
        z = complex(ef, eta)
        contacts = self.contacts if probes else self.contacts[:2]
        offsets = np.cumsum([0] + [len(c.sites) for c in contacts])
        lead_columns = [slice(a, b) for a, b in zip(offsets[:-1], offsets[1:])]
        columns = offsets[-1]
        rhs = [np.zeros((len(h), columns), complex) for h in self.hamiltonian]
        blocks = [z * np.eye(len(h)) - h for h in self.hamiltonian]
        factors = []
        for contact, col in zip(contacts, lead_columns):
            g = surface_green(z, contact.onsite, contact.forward)
            sigma = contact.attachment @ g @ contact.attachment.conj().T
            rows = contact.sites
            blocks[contact.block][np.ix_(rows, rows)] -= sigma
            gamma = 1j * (sigma - sigma.conj().T)
            values, vectors = np.linalg.eigh(gamma)
            root = (vectors * np.sqrt(values.clip(min=0))) @ vectors.conj().T
            rhs[contact.block][rows, col] = root
            factors.append(root)
        # Block Schur recursion followed by backward substitution for contact columns.
        transfers = []
        for i, cross in enumerate(self.connections):
            solved = solve(blocks[i], np.column_stack((rhs[i], cross)), check_finite=False)
            rhs[i], transfer = solved[:, :columns], solved[:, columns:]
            transfers.append(transfer)
            blocks[i + 1] -= cross.conj().T @ transfer
            rhs[i + 1] += cross.conj().T @ rhs[i]
        rhs[-1] = solve(blocks[-1], rhs[-1], check_finite=False)
        for i in reversed(range(len(transfers))):
            rhs[i] += transfers[i] @ rhs[i + 1]
        s = np.eye(columns, dtype=complex)
        for contact, col, root in zip(contacts, lead_columns, factors):
            s[col] -= 1j * root @ rhs[contact.block][contact.sites]
        transmission = np.array([[np.linalg.norm(s[i, j])**2 for j in lead_columns] for i in lead_columns])
        error = np.linalg.norm(s.conj().T @ s - np.eye(columns), ord=np.inf)
        return Scattering(transmission, error)

    def resistance(self, ef, *, eta=1e-8):
        """Dict of resistances in h/e², conductance in e²/h and conservation error."""
        two = self.scattering(ef, eta=eta, probes=False)
        g2 = two.transmission[1, 0]
        result = {"g2": g2, "r2": 1 / g2 if g2 > 1e-10 else np.inf,
                  "error": two.unitarity_error}
        if len(self.contacts) == 2:
            return result
        multi = self.scattering(ef, eta=eta)
        t = multi.transmission.copy()
        np.fill_diagonal(t, 0.)
        # Define diagonal via row sums so a constant voltage remains a null mode.
        current_map = np.diag(t.sum(axis=1)) - t
        probe_map = current_map[2:, 2:]
        if np.linalg.svd(probe_map, compute_uv=False)[-1] < 1e-9:
            result.update(rxx=np.nan, rxy=np.nan, rxx_bottom=np.nan, rxy_right=np.nan,
                          bar_current=np.nan, error=max(two.unitarity_error, multi.unitarity_error))
            return result
        voltage = np.r_[1., 0., solve(probe_map, -current_map[2:, 0], check_finite=False)]
        current = current_map @ voltage
        scale = 1 / current[0] if current[0] > 1e-10 else np.nan
        _, _, tl, bl, tr, br = voltage
        result.update(rxx=(tl - tr) * scale, rxx_bottom=(bl - br) * scale,
                      rxy=(tl - bl) * scale, rxy_right=(tr - br) * scale,
                      bar_current=current[0], error=max(two.unitarity_error, multi.unitarity_error))
        return result
