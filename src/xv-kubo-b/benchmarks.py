"""Reproduce the independent numerical benchmarks, from the repository root."""

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import scipy

from landauer import HallBar
from transport import Torus, born_drude, box_disorder, harper_bands, tknn_gap, twist_cherns, twist_conductivity


OUTPUT = Path("runs/xv-kubo-b")
SEEDS = (631, 109, 224, 812)


class CsvOutput:
    def __init__(self, path):
        self.handle = path.open("w", newline="")
        self.writer = None

    def __enter__(self):
        return self

    def row(self, data):
        if self.writer is None:
            self.writer = csv.DictWriter(self.handle, fieldnames=data.keys())
            self.writer.writeheader()
        self.writer.writerow(data)
        self.handle.flush()

    def __exit__(self, *exc):
        self.handle.close()


def clean():
    with CsvOutput(OUTPUT / "clean.csv") as out:
        for p, q in ((1, 3), (2, 5)):
            band_edges = np.sort(np.r_[harper_bands(p, q, 0., 0.), harper_bands(p, q, np.pi, np.pi/q)])
            torus = Torus(np.zeros((q, 6)), p/q)
            cherns = twist_cherns(torus, range(6, torus.size, 6), mesh=15)
            ef = [(band_edges[2*r - 1] + band_edges[2*r]) / 2 for r in range(1, q)]
            response, = twist_conductivity(torus, ef, .001, mesh=23)
            for i, (energy, c, tensor) in enumerate(zip(ef, cherns, response), 1):
                out.row(dict(p=p, q=q, nx=q, ny=6, filled_bands=i, ef_t=energy, eta_t=.001,
                             band_top_t=band_edges[2*i - 1], band_bottom_t=band_edges[2*i],
                             tknn=tknn_gap(p, q, i), **asdict(c),
                             sigma_xx=tensor[0], sigma_xy_antisym=(tensor[2]-tensor[3])/2))


def three_way():
    energies = np.linspace(-1.65, 1.65, 45)
    widths = [.035, .10]
    flux, box_width = 1/3, 1.2
    with (CsvOutput(OUTPUT / "three_way_kubo.csv") as kubo,
          CsvOutput(OUTPUT / "three_way_bar.csv") as strips,
          CsvOutput(OUTPUT / "three_way_chern.csv") as chern):
        for n in (9, 15, 21):
            for seed in SEEDS if n != 21 else SEEDS[:2]:
                for flux_width in (0., .06) if n == 9 else (.06,):
                    common = dict(n=n, flux_mean=flux, box_width_t=box_width, flux_box_width=flux_width, seed=seed)
                    u, b = box_disorder((2*n, n), box_width, flux_width, seed)
                    bd = b[:-1, :-1]
                    offset = n // 2
                    core = slice(offset, offset+n)
                    torus = Torus(u[core], flux, b[core] - b[core].mean())
                    hall_bar = HallBar(u, flux, bd-bd.mean(), probe_centers=(offset, offset+n))
                    mesh = 4
                    response = twist_conductivity(torus, energies, widths, mesh=mesh)
                    for eta, tensor in zip(widths, response):
                        for ef, (xx, yy, xy, yx) in zip(energies, tensor):
                            kubo.row(dict(**common, mesh=mesh, eta_t=eta, ef_t=ef, sigma_xx=xx,
                                          sigma_yy=yy, sigma_xy=xy, sigma_yx=yx,
                                          sigma_xy_antisym=(xy-yx)/2))
                    for ef in energies:
                        result = hall_bar.resistance(ef)
                        rxx = (result['rxx'] + result['rxx_bottom'])/2
                        rxy = (result['rxy'] + result['rxy_right'])/2
                        norm = rxx*rxx + rxy*rxy
                        strips.row(dict(**common, length=2*n, width=n, probe_separation=n,
                                        ef_t=ef, lead_eta_t=1e-8, **result,
                                        sigma_xx_sheet=rxx/norm, sigma_xy_sheet=-rxy/norm))
                    ranks = [torus.size//3, 2*torus.size//3, torus.size//2]
                    probe_ef = (-.5, 0., .5)
                    e = np.linalg.eigvalsh(torus.matrices((0, 0), velocities=False))
                    ranks += [np.searchsorted(e, ef) for ef in probe_ef]
                    meshes = (7, 11) if n == 9 and seed == SEEDS[0] else (7,)
                    if n == 21:
                        ranks = ranks[:2]
                    for mesh in meshes:
                        for result in twist_cherns(torus, ranks, mesh=mesh):
                            chern.row(dict(**common, mesh=mesh, ef_at_zero_twist_t=(e[result.rank-1]+e[result.rank])/2,
                                           **asdict(result)))
                    print(f"three-way N={n}, seed={seed}, flux box={flux_width}", flush=True)


def weak_field():
    ef, width = -2.8, 1.8
    eta = [.025, .055, .10]
    with CsvOutput(OUTPUT / "born_drude.csv") as out:
        for nx, ny in ((16, 12), (24, 24), (32, 24)):
            for flux in (0, 1/192):
                expected, tau, dos, omega_tau = born_drude(ef, width, flux)
                for seed in SEEDS:
                    onsite, _ = box_disorder((nx, ny), width, 0, seed)
                    response = twist_conductivity(Torus(onsite, flux), ef, eta, mesh=2)
                    for broadening, ((xx, yy, xy, yx),) in zip(eta, response):
                        out.row(dict(nx=nx, ny=ny, flux_mean=flux, box_width_t=width, seed=seed,
                                     mesh=2, eta_t=broadening, ef_t=ef, sigma_xx=xx, sigma_yy=yy,
                                     sigma_xy_antisym=(xy-yx)/2, drude_sigma_xx=expected,
                                     tau_hbar_over_t=tau, dos_per_site_per_t=dos, omega_tau=omega_tau))
                print(f"Born–Drude {nx}x{ny}, flux={flux}", flush=True)


def metadata():
    files = sorted(Path(__file__).parent.glob("*.py"))
    path = OUTPUT / "provenance.json"
    path.write_text(json.dumps({
        "repository_head": subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True).strip(),
        "command": "bin/light -- .venv/bin/python -B src/xv-kubo-b/benchmarks.py",
        "numpy": np.__version__, "scipy": scipy.__version__,
        "sha256": {str(file.relative_to(Path.cwd())): hashlib.sha256(file.read_bytes()).hexdigest()
                   for file in files},
        "units": {"energy": "t", "length": "a", "flux": "h/e per plaquette",
                  "sigma": "e²/h", "resistance": "h/e²", "temperature": "zero"},
        "disorder": "PCG64 independent box draws on sites and plaquettes; flux noise recentered for each geometry",
        "csv": {"clean": "gap checks against the Diophantine equation",
                "three_way_kubo": "Bastin, uniform-twist average, Lorentzian HWHM eta_t",
                "three_way_bar": "matched clean magnetic end leads, field-free 3-site side leads, eta is numerical",
                "three_way_chern": "FHS seam twist meshes at fixed occupied rank",
                "born_drude": "Born–Drude against Bastin with scalar disorder only"},
    }, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("section", nargs="?", choices=("clean", "three-way", "born"))
    section = parser.parse_args().section
    if section in (None, "clean"):
        clean()
    if section in (None, "three-way"):
        three_way()
    if section in (None, "born"):
        weak_field()
    metadata()
