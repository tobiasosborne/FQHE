"""P1 planar transport in one consistent system of sheet units.

Coefficient functions accept broadcastable x, y arrays and return (sigma_xx,
 sigma_xy), with sigma_xy the upper-right entry. Coordinates can use any common
length unit. Conductivity times resistance must be dimensionless.
"""

from dataclasses import dataclass
import warnings

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu


@dataclass(frozen=True)
class Mesh:
    points: np.ndarray
    triangles: np.ndarray
    boundary: np.ndarray  # counterclockwise, starting at bottom left
    distance: np.ndarray  # distance at the boundary nodes, including closure
    periodic: np.ndarray
    length: float
    width: float


def rectangle(length, width, nx, ny, *, breaks_x=(), breaks_y=()):
    """Split each rectangle into two triangles, alternating the diagonals."""
    def axis(end, n, breaks):
        grid = np.sort(np.r_[np.linspace(0, end, n + 1), breaks])
        return grid[np.r_[True, np.diff(grid) > 1e-12 * end]]

    x, y = axis(length, nx, breaks_x), axis(width, ny, breaks_y)
    i, j = np.indices((len(y), len(x)))
    ids = i * len(x) + j
    points = np.column_stack((x[j].ravel(), y[i].ravel()))
    ll, lr, ur, ul = (ids[:-1, :-1], ids[:-1, 1:], ids[1:, 1:], ids[1:, :-1])
    a, b, c, d = (values.ravel() for values in (ll, lr, ur, ul))
    other = ((i[:-1, :-1] + j[:-1, :-1]) % 2).ravel().astype(bool)
    triangles = np.concatenate((
        np.column_stack((a, b, np.where(other, d, c))),
        np.column_stack((np.where(other, b, a), c, d)),
    ))
    boundary = np.r_[ids[0, :-1], ids[:-1, -1], ids[-1, :0:-1], ids[:0:-1, 0]]
    vectors = points[np.roll(boundary, -1)] - points[boundary]
    distance = np.r_[0.0, np.cumsum(np.linalg.norm(vectors, axis=1))]
    periodic = ((i % (len(y) - 1)) * (len(x) - 1) + j % (len(x) - 1)).ravel()
    return Mesh(points, triangles, boundary, distance, periodic, length, width)


def constant(diagonal, hall):
    return lambda x, y: (diagonal, hall)


def _coefficients(field, xy):
    s, hall = (np.broadcast_to(z, xy.shape[:-1]) for z in field(*np.moveaxis(xy, -1, 0)))
    if np.any(s <= 0) or not np.isfinite(s).all() or not np.isfinite(hall).all():
        raise ValueError("Conductivity must be finite with positive sigma_xx")
    return s, hall


def _warn_current_layers(xy, gradients, r, hall):
    # The quadrature points lie halfway from the centroid to each vertex.
    # Their affine fit gives grad(P); the drift in div(r grad ψ + PJ grad ψ)
    # runs along J grad(P) up to sign. Use the element width in that direction.
    hall_gradient = 2 * np.einsum('ti,tij->tj', hall - hall[:, :1], gradients)
    drift = np.column_stack((hall_gradient[:, 1], -hall_gradient[:, 0]))
    projections = np.einsum('tij,tj->ti', xy - xy[:, :1], drift)
    ratio = (np.ptp(projections, axis=1) / r.min(axis=1)).max()
    if ratio > 1:
        warnings.warn(
            f'Mesh may under-resolve low-loss current layers: '
            f'max h_parallel |grad(P)| / min(r) = {ratio:.3g} exceeds 1',
            RuntimeWarning, stacklevel=4,
        )
    return float(ratio)


def _elements(mesh, field):
    xy = mesh.points[mesh.triangles]
    edges = np.roll(xy, -2, axis=1) - np.roll(xy, -1, axis=1)
    a, b = xy[:, 1] - xy[:, 0], xy[:, 2] - xy[:, 0]
    area = (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / 2
    gradients = np.stack((edges[:, :, 1], -edges[:, :, 0]), axis=-1) / (2 * area[:, None, None])
    quadrature = (xy + xy.sum(axis=1, keepdims=True) / 3) / 2
    s, hall = _coefficients(field, quadrature)
    return xy, area, gradients, s, hall


def _assemble(mesh, area, gradients, s, hall, *, periodic):
    vertices = mesh.periodic[mesh.triangles] if periodic else mesh.triangles
    dofs = int(vertices.max()) + 1
    hall_offset = hall[0]
    rotated = np.stack((gradients[..., 1], -gradients[..., 0]), axis=-1)
    local = (
        s[:, None, None] * (gradients @ gradients.transpose(0, 2, 1))
        + (hall - hall_offset)[:, None, None] * (gradients @ rotated.transpose(0, 2, 1))
    ) * area[:, None, None]
    rows = np.repeat(vertices, 3, axis=1).ravel()
    columns = np.tile(vertices, (1, 3)).ravel()
    matrix = coo_matrix((local.ravel(), (rows, columns)), shape=(dofs, dofs)).tocsr()
    if not periodic:
        # The constant Hall term is ∫_boundary v ∂_t u. Assemble it there
        # to avoid cancellation of O(H) entries in interior rows at small s.
        first, second = mesh.boundary, np.roll(mesh.boundary, -1)
        values = np.full(len(first), hall_offset / 2)
        matrix += coo_matrix((np.r_[values, -values], (np.r_[first, second], np.r_[second, first])),
                             shape=matrix.shape).tocsr()
    return matrix


def _solve_free(matrix, fixed, fixed_values, source):
    free = np.setdiff1d(np.arange(matrix.shape[0]), fixed)
    result = np.zeros_like(source)
    result[fixed] = fixed_values
    if free.size:
        system = matrix[free][:, free]
        load = source[free] - matrix[free][:, fixed] @ fixed_values
        row_norm = np.asarray(abs(system).max(axis=1).toarray()).ravel()
        scale = 1 / row_norm
        result[free] = splu((diags(scale) @ system).tocsc()).solve(scale[:, None] * load)
    return result


def effective_tensor(mesh, field):
    """Volume-averaged σ for the two Cartesian mean electric fields on a torus."""
    _, area, gradients, s, hall = _elements(mesh, field)
    s, hall = s.mean(axis=1), hall.mean(axis=1)
    matrix = _assemble(mesh, area, gradients, s, hall, periodic=True)
    sigma = np.stack((s, hall, -hall, s), axis=1).reshape(-1, 2, 2)
    # The constant Hall offset pairs to zero with periodic test gradients.
    shifted = sigma - np.array([[0, hall[0]], [-hall[0], 0]])
    local_load = -area[:, None, None] * (gradients @ shifted)
    load = np.zeros((matrix.shape[0], 2))
    vertices = mesh.periodic[mesh.triangles]
    np.add.at(load, vertices, local_load)
    correction = _solve_free(matrix, np.array([0]), np.zeros((1, 2)), load)
    electric = np.eye(2) + gradients.transpose(0, 2, 1) @ correction[vertices]
    return np.einsum('t,tij->ij', area, sigma @ electric) / area.sum()


def _stream_matrix(mesh, field):
    xy, area, gradients, s, hall = _elements(mesh, field)
    norm = s**2 + hall**2
    r, p = s / norm, -hall / norm
    ratio = _warn_current_layers(xy, gradients, r, p)
    matrix = _assemble(mesh, area, gradients, r.mean(axis=1), p.mean(axis=1), periodic=False)
    return matrix, ratio


@dataclass(frozen=True)
class StreamSolution:
    mesh: Mesh
    stream: np.ndarray
    reaction: np.ndarray
    warning_ratio: float
    stream_overshoot: bool

    def voltage_drop(self, positive, negative):
        """V(positive)−V(negative) for point probes on insulating boundary nodes."""
        perimeter = self.mesh.distance[-1]
        distance = self.mesh.distance[:-1]
        for position in (positive, negative):
            if np.min(np.abs((distance - position + perimeter / 2) % perimeter - perimeter / 2)) > 1e-10 * perimeter:
                raise ValueError("Point probes must be boundary vertices")
        span = (positive - negative) % perimeter
        if np.isclose(span, 0, atol=1e-12 * perimeter):
            return np.zeros(self.stream.shape[1])
        arc = (distance - negative) % perimeter
        tolerance = 1e-12 * perimeter
        arc[np.abs(arc - perimeter) < tolerance] = 0
        weights = ((arc > tolerance) & (arc < span - tolerance)).astype(float)
        weights[(np.abs(arc - span) < tolerance) | (arc < tolerance)] = 0.5
        return weights @ self.reaction[self.mesh.boundary]


def _solve_stream(mesh, matrix, fixed, fixed_values, warning_ratio):
    load = np.zeros((len(mesh.points), fixed_values.shape[1]))
    stream = _solve_free(matrix, fixed, fixed_values, load)
    # P1 extrema are nodal. Compare each drive with its Dirichlet lift and
    # allow roundoff at the scale of that drive's boundary values.
    low, high = fixed_values.min(axis=0), fixed_values.max(axis=0)
    tolerance = 1e-12 * np.maximum(abs(low), abs(high))
    overshoot = bool(np.any(
        (stream.min(axis=0) < low - tolerance) | (stream.max(axis=0) > high + tolerance)
    ))
    if overshoot:
        warnings.warn(
            'Mesh may under-resolve the stream function: values exceed the Dirichlet range',
            RuntimeWarning, stacklevel=3,
        )
    return StreamSolution(mesh, stream, matrix @ stream, warning_ratio, overshoot)


def prescribed_stream(mesh, field, boundary_values):
    """Solve for a prescribed normal current via its boundary stream primitive."""
    boundary_values = np.asarray(boundary_values, dtype=float)
    if boundary_values.ndim == 1:
        boundary_values = boundary_values[:, None]
    matrix, ratio = _stream_matrix(mesh, field)
    return _solve_stream(mesh, matrix, mesh.boundary, boundary_values, ratio)


def corner_contacts(side, arm):
    """Contact arcs A, B, C, D starting at bottom left, each spanning two arms."""
    if not 0 < arm < side / 2:
        raise ValueError("Corner-contact arm must be in (0, side/2)")
    return [(k * side - arm, k * side + arm) for k in range(4)]


def edge_contacts(side, width):
    """Mid-edge contacts A, B, C, D starting on the bottom edge."""
    if not 0 < width < side:
        raise ValueError("Edge-contact width must be in (0, side)")
    return [((k + 0.5) * side - width / 2, (k + 0.5) * side + width / 2) for k in range(4)]


def contact_mesh(length, width, nx, ny, contacts, *, breaks_x=(), breaks_y=()):
    """Insert contact endpoints into the underlying rectangular axes."""
    breaks_x, breaks_y = list(breaks_x), list(breaks_y)
    perimeter = 2 * (length + width)
    for endpoint in np.ravel(contacts):
        arc = endpoint % perimeter
        if arc <= length:
            breaks_x.append(arc)
        elif arc <= length + width:
            breaks_y.append(arc - length)
        elif arc <= 2 * length + width:
            breaks_x.append(2 * length + width - arc)
        else:
            breaks_y.append(perimeter - arc)
    return rectangle(length, width, nx, ny, breaks_x=breaks_x, breaks_y=breaks_y)


def _contact_midpoints(mesh, contacts):
    length = mesh.distance[-1]
    starts = np.asarray(contacts)[:, 0] % length
    sizes = np.diff(np.asarray(contacts), axis=1).ravel()
    if np.any(sizes <= 0) or np.any(sizes >= length):
        raise ValueError("Invalid contact lengths")
    for endpoint in np.r_[starts, (starts + sizes) % length]:
        if np.min(abs((mesh.distance - endpoint + length / 2) % length - length / 2)) > 1e-10 * length:
            raise ValueError("Contact endpoints must be boundary vertices")
    mids = (mesh.distance[:-1] + mesh.distance[1:]) / 2
    selected = (mids[:, None] - starts) % length < sizes
    if np.any(selected.sum(axis=1) > 1) or np.any(selected.sum(axis=0) == 0):
        raise ValueError("Contacts must be disjoint, with at least one edge per contact")
    edges = np.where(selected.any(axis=1), selected.argmax(axis=1), -1)
    if np.any((edges >= 0) & (np.roll(edges, 1) >= 0) & (edges != np.roll(edges, 1))):
        raise ValueError("Contacts must be separated by insulating edges")
    return edges


def _contact_diffusion(matrix, mesh, field, contact_edges):
    first = mesh.boundary[contact_edges]
    second = np.roll(mesh.boundary, -1)[contact_edges]
    s, hall = _coefficients(field, (mesh.points[first] + mesh.points[second]) / 2)
    # Centered tangential differentiation at large Hall angle needs upwinding
    # on the natural boundary. The coefficient is even under field reversal.
    # It tends to |rho_xy|/2 at small loss and turns on only in the high-angle regime.
    viscosity = np.maximum(0, abs(hall) / 2 - s) / (s**2 + hall**2)
    return matrix + coo_matrix(
        (np.tile(viscosity, 4) * np.repeat([1, 1, -1, -1], len(first)),
         (np.r_[first, second, first, second], np.r_[first, second, second, first])),
        shape=matrix.shape,
    ).tocsr()


@dataclass(frozen=True)
class ElectrodeSolution:
    solution: StreamSolution
    voltages: np.ndarray  # electrode index by drive index, last electrode grounded

    @property
    def warning_ratio(self):
        return self.solution.warning_ratio

    @property
    def stream_overshoot(self):
        return self.solution.stream_overshoot

    def resistance(self, positive, negative, drive=0):
        """Voltage difference for a unit current drive."""
        return self.voltages[positive, drive] - self.voltages[negative, drive]


def electrodes(mesh, field, contacts, currents, *, stabilize=True):
    """Ideal equipotential electrodes under hypothesis IT3, one drive per row."""
    currents = np.atleast_2d(currents).astype(float)
    if currents.shape[1] != len(contacts) or not np.allclose(currents.sum(axis=1), 0, atol=1e-13, rtol=0):
        raise ValueError("Supply one balanced current vector per drive")
    edges = _contact_midpoints(mesh, contacts)
    # Rotate to start in an insulating arc. On a contact, Δψ = −I_in.
    start = np.flatnonzero(edges == -1)[0]
    arc = np.roll(edges, -start)
    label = np.roll(np.arange(len(edges)), -start)
    exit_contact = (arc == -1) & (np.roll(arc, 1) >= 0)
    jumps = np.zeros((len(edges), len(contacts)))
    jumps[exit_contact, np.roll(arc, 1)[exit_contact]] = -1
    lifts = jumps.cumsum(axis=0)
    fixed_mask = (arc == -1) | (np.roll(arc, 1) == -1)
    fixed = mesh.boundary[label[fixed_mask]]
    lift = lifts[fixed_mask]
    matrix, ratio = _stream_matrix(mesh, field)
    if stabilize:
        matrix = _contact_diffusion(matrix, mesh, field, edges >= 0)
    solution = _solve_stream(mesh, matrix, fixed, lift @ currents.T, ratio)
    voltage = lift.T @ solution.reaction[fixed]
    voltage -= voltage[-1].copy()
    return ElectrodeSolution(solution, voltage)


def current_pairs(count, pairs):
    currents = np.zeros((len(pairs), count))
    for drive, (source, drain) in enumerate(pairs):
        currents[drive, source] = 1
        currents[drive, drain] = -1
    return currents
