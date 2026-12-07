"""Homogeneous conducting square with ideal electrodes, by conformal quadrature."""

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import beta, betaincinv


def _disk_angle(arc, side):
    edge, fraction = divmod(arc / side, 1)
    near = min(fraction, 1 - fraction)
    angle = np.arcsin(np.sqrt(betaincinv(0.25, 0.5, 2 * near))) / 2
    return edge * np.pi / 2 + (angle if fraction <= 0.5 else np.pi / 2 - angle)


def _jacobi(order, a, b):
    """Weights (1−x)^(a−1)(1+x)^(b−1), retaining small a or b."""
    k = np.arange(1, order)
    total = a + b
    u = 2 * k + total - 2
    diagonal = np.r_[(b - a) / total, (b - a) * (total - 2) / (u * (u + 2))]
    v = u[1:]
    off_diagonal = np.r_[
        2 / total * np.sqrt(a * b / (total + 1)),
        2 / v * np.sqrt(k[1:] * (k[1:] + a - 1) * (k[1:] + b - 1)
                        * (k[1:] + total - 2) / ((v - 1) * (v + 1))),
    ]
    nodes, vectors = eigh_tridiagonal(diagonal, off_diagonal, lapack_driver='stev')
    return nodes, vectors[0]**2 * (2**(total - 1) * beta(a, b))


def _moments(endpoints, shifted_powers, left, degree, order):
    right = left + 1
    lo, hi = endpoints[[left, right]]
    cuts = [lo, hi]
    for near, neighbor, direction in ((left, left - 1, 1), (right, right + 1, -1)):
        if 0 <= neighbor < len(endpoints):
            step = abs(endpoints[near] - endpoints[neighbor])
            while step < (hi - lo) / 2:
                cuts.append(endpoints[near] + direction * step)
                step *= 4
    cuts.sort()
    result = np.zeros(degree + 1)
    for lower, upper in zip(cuts[:-1], cuts[1:]):
        a = shifted_powers[right] if upper == hi else 1
        b = shifted_powers[left] if lower == lo else 1
        half = (upper - lower) / 2
        nodes, weights = _jacobi(order, a, b)
        x = lower + half * (1 + nodes)
        others = np.ones(len(endpoints), dtype=bool)
        others[left] = lower != lo
        others[right] = upper != hi
        smooth = np.prod(abs(x[:, None] - endpoints[others]) ** (shifted_powers[others] - 1), axis=1)
        result += half ** (a + b - 1) * ((weights * smooth) @ x[:, None] ** np.arange(degree + 1))
    return result


def square_voltages(side, contacts, currents, s, hall, *, order=64):
    """Contact-by-drive voltages for homogeneous (s, hall) and balanced drives.

    ``contacts`` are ordered counterclockwise and measured along the boundary
    from the bottom-left corner. Exactly one wrap across that corner is allowed.
    """
    currents = np.atleast_2d(currents)
    count = len(contacts)
    if s <= 0 or count < 2 or currents.shape[1] != count or not np.allclose(currents.sum(axis=1), 0):
        raise ValueError("Positive loss and balanced contact drives are required")
    pole = _disk_angle((contacts[0][0] + contacts[-1][1] - 4 * side) / 2, side)
    angles = np.array([_disk_angle(arc, side) - pole for arc in np.ravel(contacts)])
    endpoints = -1 / np.tan(angles / 2)
    if np.any(np.diff(endpoints) <= 0):
        raise ValueError("Contacts must follow boundary order and be disjoint")
    # Endpoint exponents sum to −1 on each contact. atan2 avoids subtracting
    # nearly equal angles when one exponent is close to zero.
    small = np.arctan2(s, abs(hall)) / np.pi
    left = small if hall >= 0 else 1 - small
    right = 1 - small if hall >= 0 else small
    powers = np.tile([left, right], count)
    moments = np.array([_moments(endpoints, powers, i, count - 2, order) for i in range(2 * count - 1)])
    signs = (-1.) ** (count - np.arange(count))
    injection = signs[:, None] * moments[::2]
    polynomial = np.linalg.solve(injection[:-1], currents[:, :-1].T)
    if not np.allclose(injection @ polynomial, currents.T, atol=1e-7, rtol=0):
        raise ArithmeticError("Conformal integration failed the current balance check")
    differences = (-signs[:-1, None] * moments[1::2] @ polynomial) / np.hypot(s, hall)
    voltages = np.vstack((np.zeros((1, len(currents))), differences.cumsum(axis=0)))
    return voltages - voltages[-1]
