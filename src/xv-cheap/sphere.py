"""Independent Laughlin sampling in units of ell_B and E_C."""
import csv
import math
import subprocess
from pathlib import Path

import numpy as np
from numba import njit
from scipy.special import beta


ROOT = Path(__file__).resolve().parents[2]


def write_csv(path, code, parameters, units, columns, rows, *, head=None):
    if head is None:
        head = subprocess.check_output(
            ["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], text=True
        ).strip()
    with Path(path).open("w", newline="") as stream:
        stream.write(f"# parameters: {parameters}\n# units: {units}\n")
        stream.write(f"# code: {code}\n# git rev-parse --short HEAD: {head}\n")
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(rows)


def radius(n, m):
    return math.sqrt(m * (n - 1) / 2)


def exact_p_moment(n, m, power):
    """E[p**power], p=chord**2/(4R**2), obtained by beta integration."""
    if n == 2:
        return (m + 1) / (m + power + 1)
    if n != 3:
        raise ValueError("the closed beta integral is implemented for N=2,3")

    def integral(exponent):
        return sum(
            math.comb(m, j)**2 * beta(2*m-j+1, j+1)
            * beta(m+j+exponent+1, m-j+1)
            for j in range(m + 1)
        )

    return integral(power) / integral(0)


def exact_energy(n, m):
    return ((n - 1) * exact_p_moment(n, m, -0.5) / 2 - n) / (2 * radius(n, m))


@njit
def sweep(points, m, step):
    accepted = 0
    n = len(points)
    for i in range(n):
        old_x, old_y, old_z = points[i]
        x = old_x + step * np.random.normal()
        y = old_y + step * np.random.normal()
        z = old_z + step * np.random.normal()
        length = math.sqrt(x*x + y*y + z*z)
        x, y, z = x / length, y / length, z / length
        ratio = 1.0
        for j in range(n):
            if i != j:
                a, b, c = points[j]
                ratio *= (1 - (x*a + y*b + z*c)) / (1 - (old_x*a + old_y*b + old_z*c))
        if ratio > np.random.random()**(1.0/m):
            points[i, 0], points[i, 1], points[i, 2] = x, y, z
            accepted += 1
    return accepted


@njit
def measure(points, r, width, counts):
    pair_inverse_chord = 0.0
    pair_x = 0.0
    pair_x2 = 0.0
    for i in range(len(points)):
        a, b, c = points[i]
        for j in range(i):
            x, y, z = points[j]
            dot = min(1.0, max(-1.0, a*x + b*y + c*z))
            chord = r * math.sqrt(2 * (1 - dot))
            pair_inverse_chord += 1 / chord
            pair_x += dot
            pair_x2 += dot * dot
            counts[min(int(chord / width), len(counts) - 1)] += 1
    n = len(points)
    return pair_inverse_chord/n - n/(2*r), 1 + 2*pair_x/n, 1 + (3*pair_x2-n*(n-1)/2)/n


@njit
def sample(n, m, seed, burn, blocks, block_size, stride, dr):
    np.random.seed(seed)
    r = math.sqrt(m * (n - 1) / 2)
    bins = math.ceil(2*r/dr)
    points = np.random.normal(0.0, 1.0, (n, 3))
    for i in range(n):
        x, y, z = points[i]
        points[i] /= math.sqrt(x*x + y*y + z*z)
    step = 1.15 / r
    for _ in range(burn):
        sweep(points, m, step)
    counts = np.zeros((blocks, bins), dtype=np.int64)
    values = np.empty((blocks, block_size, 3))
    acceptances = np.zeros(blocks, dtype=np.int64)
    for block in range(blocks):
        for observation in range(block_size):
            for _ in range(stride):
                acceptances[block] += sweep(points, m, step)
            energy, s1, s2 = measure(points, r, dr, counts[block])
            values[block, observation, 0] = energy
            values[block, observation, 1] = s1
            values[block, observation, 2] = s2
    return values, counts, acceptances


def mean_error(blocks):
    return blocks.mean(axis=0), blocks.std(axis=0, ddof=1) / math.sqrt(len(blocks))


def autocorrelation_factor(values):
    """Sample-mean variance relative to independent samples, from batch means."""
    return values.shape[1] * values.mean(axis=1).var(axis=0, ddof=1) / values.reshape(
        -1, values.shape[-1]
    ).var(axis=0, ddof=1)


def spherical_self(k, angular_l):
    factors = np.ones(angular_l + 1)
    for l in range(1, angular_l + 1):
        factors[l] = factors[l-1] * max(0, k-l+1)/(k+l+1)
    return factors
