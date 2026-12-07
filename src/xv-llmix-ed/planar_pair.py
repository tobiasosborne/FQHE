"""Independent opposite-spin planar pair check of PN Table I (zero width)."""

import csv
from math import gamma, log, pi
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, gammaln, roots_genlaguerre


def radial_matrix(relative, top):
    # Relative distance r=2 ell_B sqrt(x). Orthonormal radial functions
    # have weight x**relative exp(-x); Coulomb changes the exponent by -1/2.
    x, w = roots_genlaguerre(top+1, relative-0.5)
    levels = np.arange(top+1)
    norms = np.exp((gammaln(levels+1)-gammaln(levels+relative+1))/2)
    polynomial = np.asarray([norm*eval_genlaguerre(n, relative, x)
                             for n,norm in enumerate(norms)])
    return (polynomial*w) @ polynomial.T/2


def radial_check(relative, top):
    matrix = radial_matrix(relative, top)
    levels = np.arange(1, top+1)
    slope = -np.sum(matrix[0,1:]**2/levels)
    # From the Laguerre moment, the rising-factorial ratio (1/2)_n/n!
    # is bounded by 1/sqrt(pi*n) and n!/(n+m)! by n**(-m).
    bound = (gamma(relative+0.5)**2 / (4*pi*gamma(relative+1)*(relative+1))
             * top**(-relative-1))
    steps = (0.001, 0.002, 0.004)
    bare = matrix[0,0]
    ground = [eigh(matrix+np.diag(np.r_[0,levels]/k), eigvals_only=True,
                   subset_by_index=(0,0))[0] for k in steps]
    differences = (np.asarray(ground)-bare)/steps
    fitted = np.dot((8/3,-2,1/3), differences)
    return slope, bound, fitted, bare


def exact_singlet_slope():
    return 4*quad(lambda t: log(np.cos(t)), 0, pi/4, epsabs=1e-14)[0]


def main():
    outfile = Path(__file__).resolve().parents[2] / "runs/xv-llmix-ed/planar-pair-check.csv"
    with outfile.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("relative_m", "max_relative_ll", "slope", "slope_tail_bound",
                         "slope_from_finite_kappa_ed", "bare_E_C", "exact_singlet_slope"))
        for relative in range(10):
            for top in (32, 96, 192):
                writer.writerow((relative, top, *radial_check(relative, top),
                                 exact_singlet_slope() if relative == 0 else ""))


if __name__ == "__main__":
    main()
