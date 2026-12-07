"""Regenerate the independent validation data from the project root."""

import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from square_exact import square_voltages
from transport import (
    constant, contact_mesh, corner_contacts, current_pairs, edge_contacts,
    effective_tensor, electrodes, prescribed_stream, rectangle,
)


DRIVES = current_pairs(4, [(0, 1), (1, 2), (0, 2), (3, 1)])
SQUARE_READOUTS = [(3, 2), (0, 3), (3, 1), (0, 2)]
SQUARE_NAMES = ('R_AB_DC', 'R_BC_AD', 'R_AC_DB', 'R_DB_AC')
FILLING_PATH = Path('runs/dis-screening/demo-synthetic/nu0.325/nu.csv')


def as_conductivity(r, p):
    norm = r**2 + p**2
    return r / norm, -p / norm


def field_reversed(field):
    def reversed_field(x, y):
        s, hall = field(x, y)
        return s, -hall
    return reversed_field


def square_readouts(voltage):
    return [voltage[p, i] - voltage[m, i] for i, (p, m) in enumerate(SQUARE_READOUTS)]


def screened_filling(path=FILLING_PATH):
    nu = np.loadtxt(path, delimiter=',')
    nx, ny = nu.shape
    values = np.pad(nu, ((0, 1), (0, 1)), mode='wrap')
    interp = RegularGridInterpolator((np.linspace(0, 1, nx + 1), np.linspace(0, 1, ny + 1)), values)

    def field(x, y):
        filling = interp((x, y))
        return 0.05 + 0.20 * abs(filling - 1 / 3), -filling
    return field


def unit_square(field, contacts, n, *, stabilize=False):
    mesh = contact_mesh(1, 1, n, n, contacts)
    results = electrodes(mesh, field, contacts, DRIVES, stabilize=stabilize)
    return np.array(square_readouts(results.voltages)), results.solution.stream


def bar(n, r, p, *, length=8):
    center = length / 2
    top = 2 * length + 1 - center
    contacts = [(2 * length + 1, 2 * length + 2), (length, length + 1)]
    mesh = contact_mesh(length, 1, length * n, n, contacts)
    solution = electrodes(mesh, constant(*as_conductivity(r, p)), contacts, [[1, -1]], stabilize=False).solution
    return [solution.voltage_drop(center - 1, center + 1)[0], solution.voltage_drop(top, center)[0]]


def gradient_strip(n, r, p, g):
    mesh = rectangle(4, 1, 2 * n, n)
    y = mesh.points[mesh.boundary, 1]
    boundary = np.expm1(-(g / r) * y) / np.expm1(-g / r)
    solution = prescribed_stream(mesh, lambda x, y: as_conductivity(r, p + g * x), boundary)
    return [solution.voltage_drop(1, 3)[0], solution.voltage_drop(8, 6)[0], solution.voltage_drop(7, 2)[0]]


def phase_field(phases, region):
    (s1, h1), (s2, h2) = phases

    def field(x, y):
        first = region(x, y)
        return np.where(first, s1, s2), np.where(first, h1, h2)
    return field


def chessboard(x, y):
    return (x < 0.5) == (y < 0.5)


def graded_chessboard_mesh(n):
    # Resolve the current singularities where four squares meet, including
    # the periodic copies at the cell boundary.
    half = .25 * (1 - np.cos(np.linspace(0, np.pi, n // 2 + 1)))
    graded = np.r_[half, .5 + half[1:]]
    return rectangle(1, 1, 1, 1, breaks_x=graded, breaks_y=graded)


def circle(phases):
    (s1, h1), (s2, h2) = phases
    center = (h1**2 + s1**2 - h2**2 - s2**2) / (2 * (h1 - h2))
    radius = np.hypot(s1, h1 - center)
    return center, radius


def circle_transform(phases):
    """IT.3 maps two phases on the same semicircle to positive scalars."""
    center, radius = circle(phases)
    lo, hi = center - radius, center + radius
    scalars = [(2 * radius) * s / ((hi - h)**2 + s**2) for s, h in phases]
    return [(s, 0.) for s in scalars], lambda z: (hi * z + lo) / (1 + z)


def homogenized(mesh, field):
    tensor = effective_tensor(mesh, field)
    return np.trace(tensor) / 2, (tensor[0, 1] - tensor[1, 0]) / 2


def main():
    rows = []

    def record(case, n, parameter, labels, values, reference=None):
        if reference is None:
            reference = [None] * len(labels)
        for name, value, exact in zip(labels, values, reference, strict=True):
            rows.append((case, n, parameter, name, float(value), exact,
                         None if exact is None else float(value - exact)))

    r, p = 0.3, 0.8
    for length in (8, 16):
        for n in (12, 24, 48, 96):
            record('metal_bar', n, f'r=.3,P=.8,length={length}', ('Rxx', 'Rxy'),
                   bar(n, r, p, length=length), (2 * r, p))
    for sign in (1, -1):
        r, p, g = 0.01, sign * 0.8, sign * 0.1
        bottom = 2 * g / -np.expm1(-g / r)
        top = bottom * np.exp(-g / r)
        for n in (16, 32, 64, 128):
            record('IT.6', n, f'B_sign={sign}', ('R_bottom', 'R_top', 'Rxy_x2'),
                   gradient_strip(n, r, p, g), (bottom, top, p + 2 * g))

    for contacts_at, widths in [(corner_contacts, (.04, .01, .001)), (edge_contacts, (.08, .02, .002))]:
        for width in widths:
            contacts = contacts_at(1, width)
            for s, hall in ((1., 0.), (.5, -1.), (.025, -1.), (1e-7, -1.)):
                parameter = f'{contacts_at.__name__},a={width},s={s},H={hall}'
                point = [s * np.log(2) / (np.pi * (s**2 + hall**2))] * 2
                point.extend([-hall / (s**2 + hall**2), hall / (s**2 + hall**2)])
                finite = square_readouts(square_voltages(1, contacts, DRIVES, s, hall, order=48))
                record('conformal_square', 48, parameter, SQUARE_NAMES, finite, point)
                if width != widths[0]:
                    continue
                for n in (32, 64, 128):
                    readings, stream = unit_square(constant(s, hall), contacts, n, stabilize=True)
                    record('FEM_square', n, parameter, SQUARE_NAMES, readings, finite)
                    if s == 1e-7 and contacts_at == corner_contacts:
                        centered, raw = unit_square(constant(s, hall), contacts, n)
                        record('FEM_square_centered', n, parameter, SQUARE_NAMES, centered, finite)
                        record('stream_bounds', n, parameter, ('min', 'max'),
                               (stream[:, :3].min(), stream[:, :3].max()), (-1, 0))
                        record('stream_bounds_centered', n, parameter, ('min', 'max'),
                               (raw[:, :3].min(), raw[:, :3].max()), (-1, 0))
                if s == 1 and hall == 0:
                    r_vdp = np.log(2) / np.pi
                    record('VdP_sheet', 48, parameter, ('sheet_rho',),
                           [np.mean(finite[:2]) / r_vdp], [1.])

    phases = ((0.8, -1.), (1.2, -1 / 3))
    center, radius = circle(phases)
    for n in (16, 32, 64, 128):
        mesh = rectangle(1, 1, n, n)
        graded = graded_chessboard_mesh(n)
        record('Dykhne_scalar', n, 's1=1,s2=9', ('s_eff', 'H_eff'),
               homogenized(mesh, phase_field(((1., 0.), (9., 0.)), chessboard)), (3., 0.))
        record('Dykhne_scalar_graded', n, 's1=1,s2=9', ('s_eff', 'H_eff'),
               homogenized(graded, phase_field(((1., 0.), (9., 0.)), chessboard)), (3., 0.))
        exact = (np.sqrt(.8 * 1.2 * (1 + ((-1 + 1 / 3) / 2)**2)),
                 (.8 * (-1 / 3) + 1.2 * (-1)) / 2)
        record('Dykhne_Hall', n, 's1=.8,s2=1.2,H1=-1,H2=-1/3', ('s_eff', 'H_eff'),
               homogenized(mesh, phase_field(phases, chessboard)), exact)
        record('Dykhne_Hall_graded', n, 's1=.8,s2=1.2,H1=-1,H2=-1/3', ('s_eff', 'H_eff'),
               homogenized(graded, phase_field(phases, chessboard)), exact)
        for fraction in (1 / 16, 1 / 4, 9 / 16):
            half = np.sqrt(fraction) / 2
            region = lambda x, y: (abs(x - .5) < half) & (abs(y - .5) < half)
            pair = homogenized(mesh, phase_field(phases, region))
            record('semicircle', n, f'area={fraction}', ('s_eff', 'H_eff', 'radius_squared'),
                   (*pair, pair[0]**2 + (pair[1] - center)**2), (None, None, radius**2))
        phase = phase_field(phases, lambda x, y: (abs(x - .5) < .25) & (abs(y - .5) < .25))
        z = lambda sh: sh[1] + 1j * sh[0]
        transform = lambda z0: (1.3 * z0 + .2) / (.9 - .4 * z0)
        def transformed(x, y):
            s, hall = phase(x, y)
            val = transform(hall + 1j * s)
            return val.imag, val.real
        original = z(homogenized(mesh, phase))
        expected = transform(original)
        record('IT.3_duality', n, 'area=0.25', ('s_eff', 'H_eff'),
               homogenized(mesh, transformed), (expected.imag, expected.real))

    for loss in (.02, 1e-4, 1e-7):
        phases_low = ((loss, -1), (loss, -1 / 3))
        scalars, invert = circle_transform(phases_low)
        for n in (16, 32, 64, 128):
            mesh = graded_chessboard_mesh(n)
            chi, _ = homogenized(mesh, phase_field(scalars, chessboard))
            result = invert(1j * chi)
            record('transformed_low_loss_chessboard', n, f's={loss}', ('s_eff', 'H_eff'),
                   (result.imag, result.real), (np.hypot(loss, 1 / 3), -2 / 3))

    field = screened_filling()
    for n in (32, 64, 128, 256):
        c = corner_contacts(1, .04)
        plus, _ = unit_square(field, c, n, stabilize=True)
        minus, _ = unit_square(field_reversed(field), c, n, stabilize=True)
        record('screening_map_plus_B', n, 'nu_bar=.325,arm=.04', (*SQUARE_NAMES, 'R_H_odd'),
               (*plus, (plus[2] - minus[2]) / 2))
        record('screening_map_minus_B', n, 'nu_bar=.325,arm=.04', SQUARE_NAMES, minus)
        record('screening_map_reciprocity', n, 'nu_bar=.325,arm=.04', ('R_AC_DB',), (plus[2],), (minus[3],))

    out = Path('runs/xv-tr-local-b/independent.csv')
    with out.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(('case', 'n_or_quadrature_order', 'parameters', 'quantity', 'value', 'reference', 'error'))
        writer.writerows(rows)


if __name__ == '__main__':
    main()
