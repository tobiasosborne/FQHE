"""Screen torus triplets for competing fillings and fit their normalized jumps."""

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import minimize
from scipy.special import erfc

from torus import Cell, _grid, self_image


def _with_conjugates(fractions):
    fillings = {Fraction(fraction) for fraction in fractions}
    return fillings | {1-filling for filling in fillings}


# The cases invoked in the round-one refits, and the broader list in the
# reviewer's pointmodel.py. Pan et al. (2003) identify additional candidates.
ROUND_ONE_CELLS = _with_conjugates(("1/3", "2/5", "2/9", "4/9", "1/2"))
REVIEW_CATALOG = ROUND_ONE_CELLS | _with_conjugates(("1/5", "1/4", "2/7", "3/8", "3/7"))
COMPETING_CELLS = REVIEW_CATALOG | _with_conjugates(("4/11", "5/13", "6/17", "4/13", "5/17", "3/10"))


@lru_cache(maxsize=32)
def _point_image_sum(aspect, defects):
    """Total regularized energy of unit point charges in both unit-flux cells.

    This is a finite-size sensitivity model. No defect positions are extracted
    from the ED states. Search for the low classical energy with several starts.
    """
    cell = Cell(1, aspect)
    if defects == 1:
        return self_image(cell)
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
    left, right = np.triu_indices(defects, k=1)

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

    rng = np.random.default_rng(85434+defects)
    converged = []
    for _ in range(24):
        result = minimize(objective, rng.uniform(0, 1, 2*(defects-1)), jac=True, method="BFGS",
                          options={"gtol": 1e-8, "maxiter": 200})
        if np.linalg.norm(result.jac) < 1e-6:
            converged.append(result.fun)
    if len(converged) < 2:
        raise RuntimeError(f"insufficient converged point-charge configurations for {defects} defects")
    best, second = sorted(converged)[:2]
    if second - best > 1e-8:
        raise RuntimeError(f"point-charge minimum was not repeated for {defects} defects")
    return defects*self_image(cell) + 2*best


def point_defect_shift(filling, aspect, defects, flux_minus, flux_plus):
    """Point Ewald term per defect, using the actual area on each charged side."""
    scale = (1/sqrt(flux_minus) + 1/sqrt(flux_plus))/2
    return _point_image_sum(aspect, defects) * scale / (defects * filling.denominator**2)


def point_defect_coefficient(filling, aspect, defects=None):
    """Leading 1/sqrt(N) coefficient of the normalized jump."""
    if defects is None:
        defects = filling.denominator
    return _point_image_sum(aspect, defects) * sqrt(filling) / (defects * filling.denominator**2)


@dataclass(frozen=True)
class TripletPoint:
    filling: Fraction
    particles: int
    flux: int
    estimator: str
    normalized_jump: float

    @property
    def defects(self):
        return self.filling.numerator if self.estimator == "fixed_N" else self.filling.denominator

    @property
    def neighbors(self):
        if self.estimator == "fixed_N":
            return (self.particles, self.flux-1), (self.particles, self.flux+1)
        return (self.particles-1, self.flux), (self.particles+1, self.flux)

    def alias_flags(self, catalog=COMPETING_CELLS):
        # A torus has shift zero. Reducing the integer ratio tests cell
        # commensurability exactly, including all multiples of the primitive cell.
        fillings = (Fraction(n, m) for n, m in self.neighbors)
        return tuple(candidate if candidate in catalog else None for candidate in fillings)

    def point_shift(self, aspect):
        return point_defect_shift(self.filling, aspect, self.defects,
                                  self.neighbors[0][1], self.neighbors[1][1])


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
                m = int(row["flux"])
                fixed_n = "delta_flux_over_p" in row
                estimator = "fixed_N" if fixed_n else "fixed_flux"
                jump = float(row["delta_flux_over_p"] if fixed_n else row["delta_mu_over_D"])
                key = (estimator, f, int(row["ll"]), row["profile"], float(row["profile_scale_lB"]),
                       float(row["theta_x_rad"]), float(row["theta_y_rad"]))
                aspect = float(row["aspect_lx_over_ly"])
                points = groups.setdefault(key, {}).setdefault(aspect, {})
                if n in points:
                    raise ValueError(f"duplicate triplet for {key}, {aspect}, N={n}")
                points[n] = TripletPoint(f, n, m, estimator, jump)
    return groups


def _fit_rows(key, shapes, screen, catalog):
    estimator, f, ll, profile, width, tx, ty = key
    result = []
    for aspect, points in sorted(shapes.items()):
        eligible = {n: point for n, point in points.items() if min(n, point.flux-n) >= 3}
        excluded = sorted(n for n, point in eligible.items() if any(point.alias_flags(catalog)))
        sizes = sorted(set(eligible) - set(excluded))
        if len(sizes) < 2:
            continue
        defects = eligible[sizes[0]].defects
        coefficient = point_defect_coefficient(f, aspect, defects)
        models = [("point_ewald_plus_1/N", (0, 1)), ("free_1/sqrt(N)", (0, 0.5))]
        if len(sizes) >= 5:
            models.append(("free_1/sqrt(N)_plus_1/N", (0, 0.5, 1)))
        for name, powers in models:
            windows = [sizes]
            if len(sizes) - len(powers) >= 2:
                windows.append(sizes[1:])
            use_point_model = name == "point_ewald_plus_1/N"
            for window in windows:
                values = np.array([eligible[n].normalized_jump for n in window])
                if use_point_model:
                    values -= [eligible[n].point_shift(aspect) for n in window]
                params, rmse, stderr = fit(window, values, powers)
                coefficients = dict(zip(powers, params))
                result.append({
                    "estimator": estimator, "admission": screen, "filling": str(f), "ll": ll,
                    "profile": profile, "profile_scale_lB": width, "theta_x_rad": tx, "theta_y_rad": ty,
                    "aspect_lx_over_ly": aspect, "sizes": " ".join(map(str, window)),
                    "alias_excluded_sizes": " ".join(map(str, excluded)), "model": name,
                    "energy_units": "E_C", "defects_per_side": defects,
                    "normalized_jump_intercept": params[0], "jump_intercept": defects*params[0],
                    "slope_1_sqrt_N": coefficients.get(0.5, coefficient if use_point_model else 0.0),
                    "slope_1_N": coefficients.get(1, 0), "fit_rmse": rmse,
                    "fit_dof": len(window) - len(powers), "fit_intercept_stderr": stderr,
                    "central": aspect == 1 and use_point_model and window == sizes,
                })
    central = next((row for row in result if row["central"]), None)
    if central:
        intercept = central["normalized_jump_intercept"]
        differences = [(row["model"], abs(row["normalized_jump_intercept"]-intercept))
                       for row in result]
        leading = max(deviation for model, deviation in differences
                      if model != "free_1/sqrt(N)_plus_1/N")
        # Even exact two-point fits get a model spread. Residual error only
        # enters when the central fit has positive residual degrees of freedom.
        stderr = central["fit_intercept_stderr"] or 0.0
        central["two_parameter_sensitivity"] = max(leading, stderr)
        central["full_sensitivity"] = max(max(deviation for _, deviation in differences), stderr)
    return result


def extrapolations(paths):
    result = []
    for key, shapes in sorted(_collect(paths).items()):
        result.extend(_fit_rows(key, shapes, "catalog", COMPETING_CELLS))
        if key[0] == "fixed_flux" and key[1] in (Fraction(1, 3), Fraction(2, 3)):
            result.extend(_fit_rows(key, shapes, "round_one_examples", ROUND_ONE_CELLS))
        if key[0] == "fixed_N" and key[1] == Fraction(2, 5):
            result.extend(_fit_rows(key, shapes, "review_catalog", REVIEW_CATALOG))
    return result


def estimator_rows(paths):
    """Finite estimator comparison and alias audit, grouped by parent and shape."""
    for (estimator, f, ll, profile, width, tx, ty), shapes in sorted(_collect(paths).items()):
        for aspect, points in sorted(shapes.items()):
            for n, point in sorted(points.items()):
                (n_minus, m_minus), (n_plus, m_plus) = point.neighbors
                flag_minus, flag_plus = point.alias_flags()
                shift = point.point_shift(aspect)
                yield dict(
                    estimator=estimator, filling=str(f), particles=n, flux=point.flux,
                    ll=ll, profile=profile, profile_scale_lB=width, aspect_lx_over_ly=aspect,
                    theta_x_rad=tx, theta_y_rad=ty, defects_per_side=point.defects,
                    n_minus=n_minus, flux_minus=m_minus, filling_minus=str(Fraction(n_minus, m_minus)),
                    n_plus=n_plus, flux_plus=m_plus, filling_plus=str(Fraction(n_plus, m_plus)),
                    aliased_minus=flag_minus is not None, aliased_plus=flag_plus is not None,
                    normalized_jump=point.normalized_jump, point_ewald_term=shift,
                    normalized_jump_after_point_subtraction=point.normalized_jump-shift,
                    energy_units="E_C",
                )


def _write_rows(path, rows, inputs, head, extra_fields=()):
    with path.open("w", newline="") as handle:
        fields = [*rows[0], *extra_fields, "input_csvs", "code_path", "git_head"]
        writer = csv.DictWriter(handle, list(dict.fromkeys(fields)))
        writer.writeheader()
        for row in rows:
            writer.writerow(dict(row, input_csvs=" ".join(map(str, inputs)), git_head=head,
                                 code_path="src/xv-ed-torus-b/extrapolate.py"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", type=Path, nargs="+")
    parser.add_argument("--estimator-output", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    head = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=root, text=True).strip()
    rows = extrapolations(args.inputs)
    if not rows:
        raise ValueError("no sufficient groups for a size fit")
    _write_rows(args.output, rows, args.inputs, head, ("two_parameter_sensitivity", "full_sensitivity"))
    if args.estimator_output:
        _write_rows(args.estimator_output, list(estimator_rows(args.inputs)), args.inputs, head)


if __name__ == "__main__":
    main()
