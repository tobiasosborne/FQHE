"""Planar PN (17)-(19),(26),(29), including active intermediate lines.

Opposite external spins give each relative m once. No filled-core contribution
or radial vertex is taken from the production module or a published table.
"""
import numpy as np
from scipy.special import eval_laguerre, gammaln, hyp1f1, poch, roots_legendre


def pair_and_holes(m, cutoff):
    # For outgoing ordered LLs r,s >= 1, N=r+s=d+2, the two cyclotron
    # displacement factors give (r-p²/2)(s-p²/2). Integrating the relative
    # guiding displacement leaves a common prefactor times rs+b. Sum its
    # square using the binomial moments, removing the empty endpoints.
    d = np.arange(1, cutoff + 1, dtype=float)
    N = d + 2
    # The Laguerre moment with p^(2j) contributes (1/2-j)_m/(1/2)_m
    # relative to the constant term, besides the shifted gamma factor.
    h1 = 1 / (1 - 2*m)
    h2 = 3 / ((1 - 2*m) * (3 - 2*m))
    b = -N*(d + .5)*h1/2 + (d + .5)*(d + 1.5)*h2/4
    # For m=0 the d² and d terms cancel identically.
    centered = 3/16 if m == 0 else N*(N - 1)/4 + b
    mean_square = N*(N - 1)/8 + centered**2 - np.exp2(1-N)*b**2
    log_weight = (2*gammaln(d + .5) - gammaln(d + m + 1) - gammaln(N + 1)
                  + 2*np.log(poch(.5, m)) - gammaln(m + 1))
    particle = -np.sum(np.exp(log_weight)*mean_square/d)
    # Reverse transition from (1,1) to (0,0), using d_{01}=-p exp(-p²/4)/√2.
    if m < 2:
        return particle
    amplitude = (np.exp(gammaln(2.5) - gammaln(m - 1))*poch(.5, m - 2)
                 / (4*np.sqrt(m*(m - 1))))
    return particle - amplitude**2/2


def particle_hole(momenta, cutoff, points, limit):
    # Magnetic-translation operator basis for a particle and a hole.
    # An interchanged guiding line has Fourier phase exp(i q x p).
    z, w = roots_legendre(points)
    q = (z + 1)*limit/2
    x = q**2/2
    integrand = np.zeros((len(momenta), len(q)))
    for t in range(1, cutoff + 1):
        harmonic = np.exp(t*np.log(q/np.sqrt(2)) - gammaln(t + 1)/2)
        direct = harmonic*np.exp(-x)*(1 - x)/q
        # Hankel transform of -exp(-p²/2) (p/√2)^t (t-p²/2)/√t!.
        a = t + .5
        exchange = (-harmonic*np.exp(gammaln(a) - gammaln(t + 1))/np.sqrt(2)
                    * (t*hyp1f1(a, t + 1, -x) - a*hyp1f1(a + 1, t + 1, -x)))
        # tr M_uu M_dd for forward scattering, tr M_du M_ud for crossed
        # outgoing spins; the crossed guiding state has exchange parity (-1)^m.
        forward = 2*direct*(direct - exchange)
        crossed = exchange**2
        for row, m in enumerate(momenta):
            integrand[row] -= 2*(forward - (-1)**m*crossed)/t
    for row, m in enumerate(momenta):
        integrand[row] *= q*np.exp(-x)*eval_laguerre(m, 2*x)
    return (limit/2)*(integrand @ w)


def coefficients(shells=262144, hole_levels=44, points=112, limit=18.0):
    ms = range(10)
    ph = particle_hole(ms, hole_levels, points, limit)
    return np.array([pair_and_holes(m, shells) for m in ms]) + ph


if __name__ == '__main__':
    for m, value in enumerate(coefficients()):
        print(f'{m},{value:.12f}')
