"""Independent sparse Chebyshev comparator for the published Route B CSVs."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from scipy.fft import ifft
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src/xv-kubo-b'))
from transport import TAU, born_drude, box_disorder, periodic_links


RUN = ROOT / 'runs/xv-kubo-b'
REFERENCE = ROOT / 'runs/tr-kubo'


def operators(onsite, flux, dtype=np.complex64):
    n = onsite.size
    sites = np.arange(n).reshape(onsite.shape)
    center = (onsite.min() + onsite.max())/2
    scale = ((onsite.max() - onsite.min())/2 + 4) / .98
    components = []
    for axis, link in enumerate(periodic_links(onsite.shape, flux)):
        left, right = sites.ravel(), np.roll(sites, -1, axis=axis).ravel()
        rows, columns = np.r_[left, right], np.r_[right, left]
        fwd = (-np.exp(1j*link)).ravel()
        hop = coo_matrix((np.r_[fwd, fwd.conj()], (rows, columns)), shape=(n,n)).tocsr()
        velocity = coo_matrix((np.r_[1j*fwd, -1j*fwd.conj()], (rows, columns)), shape=(n,n)).tocsr()
        components.append((hop, velocity.astype(dtype)))
    (hx,vx), (hy,vy) = components
    h = hx + hy
    h.setdiag(onsite.ravel() - center)
    return (h/scale).astype(dtype), vx, vy, center, scale


def jackson(order):
    m = np.arange(order)
    step = np.pi / (order + 1)
    return ((order + 1 - m)*np.cos(m*step) + np.sin(m*step)/np.tan(step)) / (order + 1)


def recurrence(h, a0, order):
    a1 = h @ a0
    yield a0
    yield a1
    for _ in range(2, order):
        a0, a1 = a1, 2*(h @ a1) - a0
        yield a1


def coefficients(energy, center, scale, order):
    x = (energy-center)/scale
    theta = np.arccos(x)
    g = 2*jackson(order)
    g[0] = 1.
    return np.cos(theta[:,None]*np.arange(order)) * g / (np.pi*scale*np.sin(theta[:,None]))


def greenwood(h, velocities, r, energies, center, scale, orders):
    order = max(orders)
    n = r.size
    # Simultaneously propagate r and both current-inserted vectors.
    initial = np.column_stack((r, *(v @ r for v in velocities)))
    block = np.empty((order, n, 3), dtype=r.dtype)
    for m, state in enumerate(recurrence(h, initial, order)):
        block[m] = state
    result = []
    for m in orders:
        coefs = coefficients(energies, center, scale, m).astype(r.dtype)
        state = (coefs @ block[:m].reshape(m, -1)).reshape(energies.size, n, 3)
        currents = [(state[:,:,i+1].conj() * (v @ state[:,:,0].T).T).sum(axis=1).real
                    for i,v in enumerate(velocities)]
        result.append((2*np.pi**2/n) * np.mean(currents, axis=0))
    return result


def fft_components(bank, half, weights, derivative_weights=None):
    nfft = 2*half
    # ifft with backward scaling replaced by an unnormalised positive-frequency sum.
    exp_plus = ifft(bank * weights, n=nfft, axis=1, norm='forward')
    minus_indices = (-np.arange(1, half)) % nfft
    cos = (exp_plus[:,1:half] + exp_plus[:,minus_indices]) * .5
    derivative = (ifft(bank * derivative_weights, n=nfft, axis=1, norm='forward')[:,1:half]
                  if derivative_weights is not None else None)
    return exp_plus[:,1:half].copy(), cos, derivative


def bastin_fft(h, vx, vy, r, energies, center, scale, order, *, angle_half=2048):
    size = r.size
    # Matrices store T_m(H)v_i r and v_i T_m(H)r, in two pairs.
    banks = [np.empty((order, size), dtype=r.dtype) for _ in range(4)]
    a0 = np.column_stack((r, vx @ r, vy @ r))
    for m, state in enumerate(recurrence(h, a0, order)):
        banks[0][m], banks[1][m] = state[:,1], state[:,2]
        banks[2][m], banks[3][m] = vx @ state[:,0], vy @ state[:,0]
    weights = jackson(order).astype(r.real.dtype)
    weights[0] *= .5
    derivative_weights = weights * np.arange(order, dtype=r.real.dtype)
    theta = np.pi * np.arange(1, angle_half) / angle_half
    x, sin = np.cos(theta).astype(r.real.dtype), np.sin(theta).astype(r.real.dtype)
    hall_integrand = np.zeros(theta.size)
    longitudinal = np.zeros(theta.size)
    for i in range(0, size, 256):
        sample = slice(i, i+256)
        basis = [fft_components(bank[:,sample].T, angle_half, weights, derivative_weights)
                 for bank in banks]
        (ax, ca, na), (ay, cb, nb), (dx, cd, nd), (dy, ce, ne) = basis
        xx = (ca.conj()*cd + cb.conj()*ce).real
        longitudinal += xx.sum(axis=0, dtype=np.float64)
        xy = ca.conj()*(x*dy - 1j*sin*ne) + (x*ax - 1j*sin*na).conj()*ce
        yx = cb.conj()*(x*dx - 1j*sin*nd) + (x*ay - 1j*sin*nb).conj()*cd
        hall_integrand += (xy-yx).real.sum(axis=0, dtype=np.float64) * .5
    # The unpadded Gershgorin interval encloses the Hamiltonian spectrum.
    # Truncate the polynomial tails outside it before the endpoint divisions.
    interval = abs(x) <= .98
    support = theta[interval]
    hall = (8/(size*scale**2)) * cumulative_trapezoid((hall_integrand[interval]/sin[interval]**3)[::-1],
                                                     -support[::-1], initial=0)[::-1]
    xx = (4/(size*scale**2)) * longitudinal/sin**2
    query = np.arccos((energies-center)/scale)
    return CubicSpline(theta, xx)(query), CubicSpline(support, hall)(query)


def comparison(kind):
    if kind == 'peak':
        name, size, orders, count, repeats = 'sxxpeak_short_L64.csv', 64, (512, 1024), 16, 1
    else:
        name, size, orders, count, repeats = 'iqhe_short_L256_M1024.csv', 256, (1024,), 2, 4
    src = REFERENCE / name
    reference = pd.read_csv(src, comment='#')
    energy = reference['E_t'].to_numpy()
    rng = np.random.default_rng(21675)
    rows = []
    scale_used = []
    for seed in range(count):
        onsite, _ = box_disorder((size,size), 1.2, 0, seed + 701)
        h,vx,vy,center,scale = operators(onsite, 1/16)
        results = []
        scale_used.append((float(center), float(scale)))
        for repeat in range(repeats):
            r = np.exp(1j*TAU*rng.random(size*size)).astype(np.complex64)
            if kind == 'peak':
                results.append(greenwood(h, (vx,vy), r, energy, center, scale, orders))
            else:
                results.append(bastin_fft(h, vx, vy, r, energy, center, scale, orders[0]))
            print(f'{kind} onsite {seed+1}/{count}, trace {repeat+1}/{repeats} at {time.monotonic():.1f}', flush=True)
        rows.append(np.mean(results, axis=0))
    avg = np.mean(rows, axis=0)
    sem = np.std(rows, ddof=1, axis=0)/np.sqrt(count)
    path = RUN / f'tr_kubo_{kind}_matched.csv'
    with path.open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['lattice_n','alpha','disorder_box_width_t','energy_t','jackson_order','observable',
                         'independent','independent_sem','route_b','route_b_sem','difference'])
        for i in range(len(avg)):
            if kind == 'peak':
                order = orders[i]
                observable, ref_col = 'sigma_xx', f'sxx_M{order}'
                ref_sem = reference[f'sem_M{order}']
            else:
                order = orders[0]
                observable, ref_col = [('sigma_xx','sxx_T0'), ('sigma_xy','sxy_T0')][i]
                ref_sem = np.full(len(energy),np.nan)
            for e, val, err, ref, rerr in zip(energy, avg[i], sem[i], reference[ref_col], ref_sem):
                writer.writerow([size,1/16,1.2,e,order,observable,val,err,ref,rerr,val-ref])
    (RUN / f'tr_kubo_{kind}_provenance.json').write_text(json.dumps({
        'reference_csv': str(src.relative_to(ROOT)), 'reference_sha256': hashlib.sha256(src.read_bytes()).hexdigest(),
        'comparator': str(Path(__file__).resolve().relative_to(ROOT)),
        'comparator_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'repository_head': subprocess.check_output(['git', 'rev-parse', '--short', 'HEAD'],
                                                   cwd=ROOT, text=True).strip(),
        'hopping_t': 1., 'units': {'energy': 't', 'conductivity': 'e²/h'},
        'size': size, 'flux_h_over_e': 1/16, 'box_width_t': 1.2, 'temperature_t': 0,
        'trace_vectors': repeats, 'disorder_realizations': count, 'orders': orders,
        'scale': 'onsite Gershgorin center and 0.98 maximum scaled modulus',
        'centers_and_halfwidths': scale_used,
        'trace_sampling': 'independent PCG64 random phases and disorder, periodic torus, zero twist',
    }, indent=2)+'\n')


def born_comparison():
    src = REFERENCE / 'born_scalar_L128.csv'
    reference = pd.read_csv(src, comment='#')
    size, order, count, repeats = 128, 2048, 2, 2
    energy = -2 - 2*np.cos(.8)
    rng = np.random.default_rng(21675)
    path = RUN / 'tr_kubo_born_matched.csv'
    with path.open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['lattice_n','alpha','disorder_box_width_t','energy_t','jackson_order','observable',
                         'independent','independent_sem','route_b','route_b_sem','difference',
                         'independent_lattice_born','route_b_continuum_born'])
        for width, ref, ref_sem, ref_born in reference.itertuples(index=False, name=None):
            samples = []
            lattice_born, *_ = born_drude(energy, width, 0.)
            for seed in range(count):
                onsite, _ = box_disorder((size,size), width, 0., seed + 701)
                h,vx,vy,center,scale = operators(onsite, 0.)
                traces = []
                for _ in range(repeats):
                    r = np.exp(1j*TAU*rng.random(size*size)).astype(np.complex64)
                    traces.append(greenwood(h, (vx,vy), r, np.array([energy]), center, scale, [order])[0][0])
                samples.append(np.mean(traces))
            avg, sem = np.mean(samples), np.std(samples, ddof=1)/np.sqrt(count)
            writer.writerow([size,0.,width,energy,order,'sigma_xx',avg,sem,ref,ref_sem,
                             avg-ref,lattice_born,ref_born])
    (RUN / 'tr_kubo_born_provenance.json').write_text(json.dumps({
        'reference_csv': str(src.relative_to(ROOT)), 'reference_sha256': hashlib.sha256(src.read_bytes()).hexdigest(),
        'comparator': str(Path(__file__).resolve().relative_to(ROOT)),
        'comparator_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'repository_head': subprocess.check_output(['git', 'rev-parse', '--short', 'HEAD'],
                                                   cwd=ROOT, text=True).strip(),
        'hopping_t': 1., 'units': {'energy': 't', 'conductivity': 'e²/h'},
        'size': size, 'flux_h_over_e': 0., 'temperature_t': 0.,
        'trace_vectors': repeats, 'disorder_realizations': count, 'orders': [order],
        'scale': 'onsite Gershgorin center and 0.98 maximum scaled modulus',
        'trace_sampling': 'independent PCG64 random phases and disorder, periodic torus, zero twist',
    }, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kind', choices=('peak','iqhe','born'))
    kind = parser.parse_args().kind
    if kind == 'born':
        born_comparison()
    else:
        comparison(kind)
