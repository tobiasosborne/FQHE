"""Compare against the published tr-local tables and the public periodic API."""

import csv
from pathlib import Path

import numpy as np

from benchmarks import (
    FILLING_PATH, as_conductivity, chessboard, circle_transform, graded_chessboard_mesh,
    homogenized, phase_field, screened_filling,
)
from transport import constant, contact_mesh, effective_tensor, electrodes, prescribed_stream, rectangle


REFERENCE = Path('runs/tr-local/benchmarks')


def table(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(line for line in handle if not line.startswith('#')))


def bracket(row, prefix, quantity, baseline):
    error = float(row[prefix])
    delta = error if quantity == 'Rxy' else error * abs(baseline)
    return baseline - delta, baseline + delta


def metal_bar(nx, ny, length, field, points, *, stabilize, breaks_y=()):
    x1, x2 = points
    x_hall = (x1 + x2) / 2
    contacts = [(2 * length + 1, 2 * length + 2), (length, length + 1)]
    mesh = contact_mesh(length, 1, nx, ny, contacts, breaks_x=(*points, x_hall), breaks_y=breaks_y)
    solution = electrodes(mesh, field, contacts, [[1, -1]], stabilize=stabilize).solution
    top = lambda x: 2 * length + 1 - x
    return (solution.voltage_drop(x1, x2)[0], solution.voltage_drop(top(x1), top(x2))[0],
            solution.voltage_drop(top(x_hall), x_hall)[0])


def pixel_map():
    nu = np.loadtxt(FILLING_PATH, delimiter=',')
    sxx = 0.05 + 0.20 * abs(nu - 1 / 3)

    def field(x, y):
        i = np.floor(x * nu.shape[0]).astype(int) % nu.shape[0]
        j = np.floor(y * nu.shape[1]).astype(int) % nu.shape[1]
        return sxx[i, j], -nu[i, j]
    return field


def main():
    rows = []

    def compare(case, parameters, mesh, route, quantities, values, reference_name, references, exact=None):
        if exact is None:
            exact = [None] * len(quantities)
        for quantity, x, fvm, target in zip(quantities, values, references, exact, strict=True):
            rows.append((case, parameters, mesh, route, quantity, x, reference_name, fvm,
                         None if fvm is None else x - fvm, target))

    for row in table(REFERENCE / 'homogeneous_hallbar.csv'):
        beta = float(row['beta'])
        if not np.isfinite(beta):
            continue
        exact = [float(row['exact_Rxx_RK']), float(row['exact_Rxy_RK'])]
        field = constant(*as_conductivity(exact[0] / 2, exact[1]))
        mesh = rectangle(10, 1, 100, 10)
        stream = prescribed_stream(mesh, field, mesh.points[mesh.boundary, 1])
        values = (stream.voltage_drop(4, 6)[0], stream.voltage_drop(16, 5)[0])
        candidates = [
            ('uniform_stream', values, 'dual_uni'),
            ('metal_contacts', metal_bar(100, 10, 10, field, (4, 6), stabilize=True)[::2], 'dual_eq'),
        ]
        for name, result, prefix in candidates:
            for i, quantity in enumerate(('Rxx', 'Rxy')):
                key = f'{prefix}_{"relerr" if i == 0 else "abserr"}_{quantity}'
                low, high = bracket(row, key, quantity, exact[i])
                finite = float(row['finitecontact_Rxy_RK'])
                compare('homogeneous_bar', f'beta={beta:g}', '100x10', name, (quantity,), (result[i],),
                        'tr-local_abs_error_interval_low', (low,), (exact[i],))
                compare('homogeneous_bar', f'beta={beta:g}', '100x10', name, (quantity,), (result[i],),
                        'tr-local_abs_error_interval_high', (high,), (exact[i],))
                if name == 'metal_contacts' and i == 1 and np.isfinite(finite):
                    compare('homogeneous_bar', f'beta={beta:g}', '100x10', name, (quantity,), (result[i],),
                            'tr-local_finite_contact_analytic', (finite,), (exact[i],))

    for row in table(REFERENCE / 'linear_gradient_hallbar.csv'):
        r = float(row['rho_xx_loc'])
        field = lambda x, y: as_conductivity(r, 2 + 0.05 * x)
        values = metal_bar(120, 20, 12, field, (5, 7), stabilize=True)[:2]
        candidates = [('120x20', 'metal_contacts', values)]
        if .05 / r >= 25:
            breaks = (r / .05) * np.geomspace(.02, 30, 70)
            breaks = breaks[breaks < .35]
            breaks = np.r_[breaks, 1 - breaks]
            values = metal_bar(120, 20, 12, field, (5, 7), stabilize=True, breaks_y=breaks)[:2]
            candidates.append((f'120x{20 + len(breaks)}', 'metal_contacts_graded_y', values))
        for formulation in ('dual', 'primal'):
            references = [float(row[f'{formulation}_Rxx_{edge}']) for edge in ('bot', 'top')]
            exact = [float(row[f'exact_Rxx_{edge}']) for edge in ('bot', 'top')]
            for mesh, name, values in candidates:
                compare('linear_gradient', f'r={r:g}', mesh, name, ('R_bottom', 'R_top'),
                        values, f'tr-local_sg_{formulation}', references, exact)

    for row in table(REFERENCE / 'dykhne_1971_zero_field.csv'):
        if row['case'] != 'chessboard':
            continue
        n = int(row['N'])
        s1, s2 = float(row['s1']), float(row['s2'])
        phases = phase_field(((s1, 0), (s2, 0)), chessboard)
        for mesh, name in ((rectangle(1, 1, n, n), 'P1_uniform'), (graded_chessboard_mesh(n), 'P1_graded')):
            value, _ = homogenized(mesh, phases)
            for reference in ('primal_sxx', 'dual_sxx', 'geom_mean'):
                compare('zero_field_chessboard', f's1={s1:g},s2={s2:g}', str(n), name,
                        ('s_eff',), (value,), f'tr-local_{reference}', (float(row[reference]),),
                        (float(row['exact_seff']),))

    for row in table(REFERENCE / 'dykhne_1971_magneto.csv'):
        beta = float(row['param'])
        if row['case'] == 'const_beta':
            phases = (as_conductivity(1., beta), as_conductivity(.25, .25 * beta))
        elif row['case'].startswith('asym_DR'):
            phases = ((4 * beta, -1.), (beta, -1 / 3))
        else:
            continue
        for n in (64, 128):
            name = 'P1_graded'
            values = homogenized(graded_chessboard_mesh(n), phase_field(phases, chessboard))
            exact = [float(row['exact_sxx_or_rmod']), float(row['exact_sxy'])]
            for form in ('primal', 'dual'):
                ref = [float(row[f'{form}_sxx_or_rxx']), float(row[f'{form}_sxy_or_rxy'])]
                compare(row['case'], f'param={beta:g}', str(n), name, ('s_eff', 'H_eff'), values,
                        f'tr-local_sg_{form}_64', ref, exact)

    for row in table(REFERENCE / 'q1_vs_sg_chessboard.csv'):
        loss = float(row['sxx_loc'])
        n = 2 * int(row['m_per_square'])
        mesh = rectangle(1, 1, n, n)
        phases = ((loss, -1.), (loss, -1 / 3))
        direct = homogenized(mesh, phase_field(phases, chessboard))
        scalars, invert = circle_transform(phases)
        scalar, _ = homogenized(mesh, phase_field(scalars, chessboard))
        z = invert(1j * scalar)
        exact = [float(row['exact_sxx']), float(row['exact_sxy'])]
        for name, values in [('P1_uniform', direct), ('P1_Mobius', (z.imag, z.real))]:
            for route in ('sg_primal', 'sg_dual', 'q1_primal'):
                compare('low_loss_chessboard', f'loss={loss:g}', str(n), name, ('s_eff', 'H_eff'), values,
                        f'tr-local_{route}', [float(row[f'{route}_{entry}']) for entry in ('sxx', 'sxy')], exact)

    map_refs = table(Path('runs/xv-tr-local-b/tr_local_map.csv'))
    names = ('sxx', 'sxy', 'syx', 'syy', 'rxx', 'rxy', 'ryx', 'ryy')
    pixel_field = pixel_map()
    bilinear_field = screened_filling()
    for n in (64, 128, 256, 512):
        mesh = rectangle(1, 1, n, n)
        fields = []
        if n <= 256:
            fields.append(('periodic_bilinear_nu', bilinear_field))
        if n >= 256:
            fields.append(('same_pixel_tensor', pixel_field))
        for name, field in fields:
            sigma = effective_tensor(mesh, field)
            values = np.r_[sigma.ravel(), np.linalg.inv(sigma).ravel()]
            for refs in map_refs:
                compare('screening_map_periodic', 'nu_bar=.325', str(n), name, names, values,
                        f'tr-local_{refs["route"]}_256', [float(refs[key]) for key in names])

    with Path('runs/xv-tr-local-b/comparison.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(('case', 'parameters', 'mesh', 'python_route', 'quantity', 'python', 'other_route',
                         'other_value', 'difference', 'exact_or_bulk_reference'))
        writer.writerows(rows)


if __name__ == '__main__':
    main()
