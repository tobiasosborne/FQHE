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
DISORDER_GENERATOR = Path(__file__).with_name('route_b_disorder.jl')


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


def bastin_fft(h, vx, vy, r, energies, center, scale, order, *, angle_half=2048,
               return_directional=False):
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
    if return_directional:
        hall_xy = np.zeros(theta.size)
        longitudinal_x = np.zeros(theta.size)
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
        if return_directional:
            hall_xy += xy.real.sum(axis=0, dtype=np.float64)
            longitudinal_x += (ca.conj()*cd).real.sum(axis=0, dtype=np.float64)
    # The unpadded Gershgorin interval encloses the Hamiltonian spectrum.
    # Truncate the polynomial tails outside it before the endpoint divisions.
    interval = abs(x) <= .98
    support = theta[interval]
    query = np.arccos((energies-center)/scale)

    def integrate_hall(integrand):
        weight = (integrand[interval]/sin[interval]**3)[::-1]
        hall = (8/(size*scale**2)) * cumulative_trapezoid(weight, -support[::-1], initial=0)[::-1]
        return CubicSpline(support, hall)(query)

    xx = (4/(size*scale**2)) * longitudinal/sin**2
    result = (CubicSpline(theta, xx)(query), integrate_hall(hall_integrand))
    if return_directional:
        xx_x = (8/(size*scale**2)) * longitudinal_x/sin**2
        return (*result, CubicSpline(theta, xx_x)(query), integrate_hall(hall_xy))
    return result


def peak_comparison():
    name, size, orders, count, repeats = 'sxxpeak_short_L64.csv', 64, (512, 1024), 16, 1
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
            results.append(greenwood(h, (vx,vy), r, energy, center, scale, orders))
            print(f'peak onsite {seed+1}/{count}, trace {repeat+1}/{repeats} at {time.monotonic():.1f}', flush=True)
        rows.append(np.mean(results, axis=0))
    avg = np.mean(rows, axis=0)
    sem = np.std(rows, ddof=1, axis=0)/np.sqrt(count)
    path = RUN / 'tr_kubo_peak_matched.csv'
    with path.open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['lattice_n','alpha','disorder_box_width_t','energy_t','jackson_order','observable',
                         'independent','independent_sem','route_b','route_b_sem','difference'])
        for i in range(len(avg)):
            order = orders[i]
            for e, val, err, ref, rerr in zip(energy, avg[i], sem[i], reference[f'sxx_M{order}'],
                                             reference[f'sem_M{order}']):
                writer.writerow([size,1/16,1.2,e,order,'sigma_xx',val,err,ref,rerr,val-ref])
    (RUN / 'tr_kubo_peak_provenance.json').write_text(json.dumps({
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


def iqhe_comparison():
    src = REFERENCE / 'iqhe_short_L256_M1024.csv'
    reference = pd.read_csv(src, comment='#')
    energy = reference['E_t'].to_numpy()
    size, order, repeats = 256, 1024, 4
    flux, width = 1/16, 1.2
    map_seeds = (1001, 1002)
    trace_seed = 21675
    rng = np.random.default_rng(trace_seed)
    julia_version = subprocess.check_output(['julia', '--version'], text=True).strip()
    samples, maps = [], []
    for seed in map_seeds:
        raw = subprocess.check_output(['julia', '--startup-file=no', str(DISORDER_GENERATOR),
                                       str(size), str(seed), str(width)])
        onsite = np.frombuffer(raw, dtype='<f8').reshape((size, size), order='F')
        h, vx, vy, center, scale = operators(onsite, flux)
        map_hash = hashlib.sha256(raw).hexdigest()
        maps.append(dict(seed=seed, sha256=map_hash, center_t=center, halfwidth_t=scale))
        traces = []
        for repeat in range(repeats):
            start = time.monotonic()
            r = np.exp(1j*TAU*rng.random(onsite.size)).astype(np.complex64)
            traces.append(bastin_fft(h, vx, vy, r, energy, center, scale, order,
                                     return_directional=True))
            print(f'iqhe map {seed}, trace {repeat+1}/{repeats}: {time.monotonic()-start:.1f} s',
                  flush=True)
        samples.append(traces)
    samples = np.asarray(samples)  # (map, trace, estimator, energy)
    map_means = samples.mean(axis=1)
    avg = map_means.mean(axis=0)
    trace_sd = np.sqrt(samples.var(axis=1, ddof=1).mean(axis=0))
    trace_se = trace_sd / np.sqrt(len(map_seeds)*repeats)

    traces_path = RUN / 'tr_kubo_iqhe_traces.csv'
    with traces_path.open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['onsite_seed', 'trace', 'energy_t', 'sigma_longitudinal_avg',
                         'sigma_xy_antisym', 'sigma_xx', 'sigma_xy_full'])
        for seed, traces in zip(map_seeds, samples):
            for repeat, trace in enumerate(traces, start=1):
                writer.writerows((seed, repeat, e, *values) for e, *values in zip(energy, *trace))

    path = RUN / 'tr_kubo_iqhe_matched.csv'
    with path.open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['lattice_n', 'alpha', 'disorder_box_width_t', 'energy_t', 'jackson_order',
                         'observable', 'independent', 'independent_trace_sd', 'independent_trace_se',
                         'route_b', 'route_b_trace_sd_est', 'route_b_trace_se_est', 'difference',
                         'difference_trace_se_est', 'independent_map_mean_delta'])
        for i, (observable, ref_col) in enumerate((('sigma_xx', 'sxx_T0'), ('sigma_xy', 'sxy_T0'))):
            ref_sd, ref_se = trace_sd[i+2], trace_se[i+2]
            ref = reference[ref_col].to_numpy()
            writer.writerows(zip(
                np.full(energy.size, size), np.full(energy.size, flux), np.full(energy.size, width),
                energy, np.full(energy.size, order), [observable]*energy.size, avg[i], trace_sd[i],
                trace_se[i], ref, ref_sd, ref_se, avg[i]-ref, np.hypot(trace_se[i], ref_se),
                map_means[1, i]-map_means[0, i],
            ))
    (RUN / 'tr_kubo_iqhe_provenance.json').write_text(json.dumps({
        'reference_csv': str(src.relative_to(ROOT)),
        'reference_sha256': hashlib.sha256(src.read_bytes()).hexdigest(),
        'comparator': str(Path(__file__).relative_to(ROOT)),
        'comparator_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'disorder_generator': str(DISORDER_GENERATOR.relative_to(ROOT)),
        'disorder_generator_sha256': hashlib.sha256(DISORDER_GENERATOR.read_bytes()).hexdigest(),
        'julia_version': julia_version,
        'repository_head': subprocess.check_output(['git', 'rev-parse', '--short', 'HEAD'],
                                                   cwd=ROOT, text=True).strip(),
        'trace_csv': str(traces_path.relative_to(ROOT)),
        'size': size, 'hopping_t': 1., 'flux_h_over_e': flux, 'box_width_t': width, 'temperature_t': 0.,
        'trace_vectors': repeats, 'disorder_realizations': len(map_seeds), 'orders': [order],
        'scale': 'onsite Gershgorin center and 0.98 maximum scaled modulus',
        'maps': maps,
        'trace_seed': trace_seed,
        'trace_sampling': 'PCG64 random phases independent of Route B, periodic torus, zero twist',
        'trace_uncertainty': 'Pooled within-map vector SD divided by sqrt(maps * vectors). Route B '
                             'errors estimated with directional estimators on our vectors.',
        'units': {'energy': 't', 'conductivity': 'e²/h'},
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
    elif kind == 'iqhe':
        iqhe_comparison()
    else:
        peak_comparison()
