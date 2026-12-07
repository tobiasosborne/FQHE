"""Finite-size fits for the chemical-potential second difference divided by D."""

import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import minimize
from scipy.special import erfc

from torus import Cell, _grid, self_image


@lru_cache(maxsize=32)
def point_defect_coefficient(filling, aspect):
    """Classical separated point-defect model for the leading 1/sqrt(N) term.

    This is a finite-size sensitivity model. No defect positions are extracted
    from the ED states. Search for the low classical energy with several starts.
    """
    cell = Cell(1, aspect)
    lengths = np.array([cell.lx, cell.ly])
    alpha = np.sqrt(np.pi / cell.area)
    xs, ys, _ = _grid(cell.lx, cell.ly, 8/alpha + np.linalg.norm(lengths)/2)
    translations = np.column_stack((xs*cell.lx, ys*cell.ly))
    dx, dy = 2*np.pi / lengths
    xs, ys, magnitude = _grid(dx, dy, 16*alpha)
    reciprocal = np.column_stack((xs*dx, ys*dy))[magnitude > 0]
    magnitude = magnitude[magnitude > 0]
    fourier = (2*np.pi/cell.area) * erfc(magnitude/(2*alpha)) / magnitude
    background = -2*np.sqrt(np.pi)/(cell.area*alpha)
    d = filling.denominator
    left, right = np.triu_indices(d, k=1)

    def objective(flat):
        coords = np.vstack((np.zeros((1, 2)), flat.reshape(-1, 2)))
        difference = coords[left] - coords[right]
        wrapped = (difference - np.rint(difference)) * lengths
        shifted = wrapped[:, None, :] + translations
        distance = np.linalg.norm(shifted, axis=2)
        if np.any(distance < 1e-14):
            return np.inf, np.zeros_like(flat)
        short = erfc(alpha*distance) / distance
        angle = wrapped @ reciprocal.T
        value = np.sum(short) + np.sum(np.cos(angle) @ fourier) + len(left)*background
        radial = -(short + 2*alpha/np.sqrt(np.pi)*np.exp(-(alpha*distance)**2)) / distance**2
        gradient = np.sum(shifted*radial[:, :, None], axis=1)
        gradient -= (np.sin(angle)*fourier) @ reciprocal
        grad_coords = np.zeros_like(coords)
        np.add.at(grad_coords, left, gradient*lengths)
        np.add.at(grad_coords, right, -gradient*lengths)
        return value, grad_coords[1:].ravel()

    rng = np.random.default_rng(85434+d)
    converged = []
    for _ in range(24):
        result = minimize(objective, rng.uniform(0, 1, 2*(d-1)), jac=True, method="BFGS",
                          options={"gtol": 1e-8, "maxiter": 200})
        if np.linalg.norm(result.jac) < 1e-6:
            converged.append(result.fun)
    if len(converged) < 2:
        raise RuntimeError(f"insufficient converged point-charge configurations for D={d}")
    best, second = sorted(converged)[:2]
    if second - best > 1e-8:
        raise RuntimeError(f"point-charge minimum was not repeated for D={d}")
    # t=D defects on both sides, charge magnitude 1/D. Divide by D and use M=N/nu.
    return (d*self_image(cell) + 2*best) * np.sqrt(float(filling)) / d**3


def fit(n, y, powers, fixed=0.0):
    x = 1/np.asarray(n, dtype=float)
    y = np.asarray(y, dtype=float) - fixed*np.sqrt(x)
    design = np.column_stack([x**power for power in powers])
    params = np.linalg.lstsq(design, y, rcond=None)[0]
    residual = y - design @ params
    rmse = np.linalg.norm(residual) / np.sqrt(len(x))
    dof = len(x) - len(powers)
    stderr = None
    if dof > 0:
        covariance_scale = np.linalg.inv(design.T @ design)[0, 0]
        stderr = np.linalg.norm(residual)*np.sqrt(covariance_scale / dof)
    return params, rmse, stderr


def _collect(paths):
    groups = {}
    for path in paths:
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                f = Fraction(row["filling"])
                n = int(row["particles"])
                if min(n, int(row["flux"])-n) < 3:
                    continue
                key = (f, int(row["ll"]), row["profile"], float(row["profile_scale_lB"]),
                       float(row["theta_x_rad"]), float(row["theta_y_rad"]))
                aspect = float(row["aspect_lx_over_ly"])
                points = groups.setdefault(key, {}).setdefault(aspect, {})
                if n in points:
                    raise ValueError(f"duplicate triplet for {key}, {aspect}, N={n}")
                points[n] = float(row["delta_mu_over_D"])
    return groups


def extrapolations(paths):
    result = []
    for (f, ll, profile, width, tx, ty), shapes in sorted(_collect(paths).items()):
        fits = []
        for aspect, points in sorted(shapes.items()):
            sizes = sorted(points)
            if len(sizes) < 3:
                continue
            coefficient = point_defect_coefficient(f, aspect)
            models = [("point_ewald_plus_1/N", (0, 1), coefficient),
                      ("free_1/sqrt(N)", (0, 0.5), 0.0)]
            if len(sizes) >= 5:
                models.append(("free_1/sqrt(N)_plus_1/N", (0, 0.5, 1), 0.0))
            for name, powers, fixed in models:
                windows = [sizes]
                if len(sizes) - len(powers) >= 2:
                    windows.append(sizes[1:])
                for window in windows:
                    params, rmse, stderr = fit(window, [points[n] for n in window], powers, fixed)
                    coefficients = dict(zip(powers, params))
                    fits.append({
                        "filling": str(f), "ll": ll, "profile": profile, "profile_scale_lB": width,
                        "theta_x_rad": tx, "theta_y_rad": ty, "aspect_lx_over_ly": aspect,
                        "sizes": " ".join(map(str, window)), "model": name, "energy_units": "E_C",
                        "delta_c_candidate": params[0], "delta_mu_candidate": f.denominator*params[0],
                        "slope_1_sqrt_N": coefficients.get(0.5, fixed),
                        "slope_1_N": coefficients.get(1, 0), "fit_rmse": rmse,
                        "fit_intercept_stderr": stderr,
                        "central": aspect == 1 and name == "point_ewald_plus_1/N" and window == sizes,
                    })
        central = next((row for row in fits if row["central"]), None)
        if central:
            differences = [(row["model"], abs(row["delta_c_candidate"]-central["delta_c_candidate"]))
                           for row in fits]
            leading = max(deviation for model, deviation in differences
                          if model != "free_1/sqrt(N)_plus_1/N")
            envelope = max(deviation for _, deviation in differences)
            central["delta_c_two_parameter_sensitivity"] = max(leading, central["fit_intercept_stderr"])
            error = max(envelope, central["fit_intercept_stderr"])
            central["delta_c_sensitivity"] = error
            central["delta_mu_sensitivity"] = f.denominator*error
        result.extend(fits)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", type=Path, nargs="+")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    head = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=root, text=True).strip()
    rows = extrapolations(args.inputs)
    if not rows:
        raise ValueError("no sufficient groups for a size fit")
    with args.output.open("w", newline="") as handle:
        fields = list(rows[0]) + ["delta_c_two_parameter_sensitivity", "delta_c_sensitivity",
                                  "delta_mu_sensitivity", "input_csvs", "code_path", "git_head"]
        writer = csv.DictWriter(handle, list(dict.fromkeys(fields)))
        writer.writeheader()
        for row in rows:
            writer.writerow(dict(row, input_csvs=" ".join(map(str, args.inputs)), git_head=head,
                                 code_path="src/xv-ed-torus-b/extrapolate.py"))


if __name__ == "__main__":
    main()
