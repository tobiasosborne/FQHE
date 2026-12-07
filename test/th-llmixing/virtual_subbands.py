"""PN square well, n=m=0. Lengths in magnetic lengths, shifts in κ E_C."""
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1, gammaln, roots_legendre


def well_form_factors(A, bands):
    # φ_i φ_1 = cos((i-1)πz) - cos((i+1)πz) on the unit interval.
    # Integrate each cosine twice against the exponential kernel.
    n = np.arange(bands + 2)
    a = A[:, None]
    inv = 1 / (a**2 + (np.pi*n)**2)
    end_factor = np.where(n % 2, 1 + np.exp(-a), -np.expm1(-a))
    boundary = -2 * (a*a*end_factor*inv)[:, :, None] * inv[:, None, :]
    boundary[:, (n[:, None] - n) % 2 != 0] = 0
    boundary[:, n, n] += a*inv*np.where(n == 0, 2, 1)
    return (boundary[:, :-2, :-2] - boundary[:, :-2, 2:]
            - boundary[:, 2:, :-2] + boundary[:, 2:, 2:])


def coulomb_norm(w):
    # ⟨U²⟩ in the initial state. Separation z∈[0,1] has probability
    # density 2 times the ground-subband density autocorrelation.
    def integrand(z):
        angle = 2*np.pi*z
        overlap = (1-z)*(1 + np.cos(angle)/2) + 1.5*np.sin(angle)/(2*np.pi)
        a = (w*z/2)**2
        return overlap*np.exp(a)*exp1(a)/2
    return quad(integrand, 0, 1, epsabs=1e-12, epsrel=1e-12)[0]


def check_well_vertices():
    # Integrate the original two densities on the triangles z' ≤ z and z ≤ z'.
    # This checks excited-state signs and multiplicities independently of the
    # cosine kernel used to generate thousands of virtual vertices.
    x, weights = roots_legendre(40)
    z = (x[:, None] + 1)/2
    zp = z*z.T
    measure = weights[:, None]*weights*z*np.exp(-2*(z-zp))/4
    def density(i, pos):
        return 2*np.sin(np.pi*i*pos)*np.sin(np.pi*pos)
    form = well_form_factors(np.array([2.]), 3)[0]
    for i, j in ((1, 1), (1, 3), (2, 2), (2, 3)):
        integral = np.sum(measure*(density(i,z)*density(j,zp) + density(j,z)*density(i,zp)))
        np.testing.assert_allclose(form[i-1, j-1], integral, atol=2e-14, rtol=0)


def coefficients(w, shells=2048, bands=32, order=12):
    # Composite Gauss-Legendre on unit momentum intervals. At the upper
    # endpoint all retained p^(2d) exp(-p²)/d! kernels are beyond their peak.
    end = int(np.ceil(np.sqrt(shells) + 12))
    x, weights = roots_legendre(order)
    p = (np.arange(end)[:, None] + (x+1)/2).ravel()
    weights = np.tile(weights/2, end)
    form = well_form_factors(w*p, bands)
    # Opposite spins give ordered subband labels i,j, even for coincident i=j.
    i, j = np.triu_indices(bands)
    multiplicity = np.where(i == j, 1, 2)
    d = np.arange(shells + 1)[:, None]
    kernel = np.exp(2*d*np.log(p) - p**2 - gammaln(d + 1))
    vertices = kernel @ (weights[:, None]*form[:, i, j])
    squared = vertices**2*multiplicity
    cost = d + np.pi**2*((i+1)**2 + (j+1)**2 - 2)/(2*w**2)
    cost[0, 0] = np.inf  # the unperturbed state in P
    shifts = -squared/cost
    first_omitted_cost = min(shells + 1, np.pi**2*((bands + 1)**2 - 1)/(2*w**2))
    remainder = (coulomb_norm(w) - squared.sum())/first_omitted_cost
    return shifts[:, 0].sum(), shifts.sum(), remainder


if __name__ == '__main__':
    check_well_vertices()
    for w in (1, 2):
        frozen, full, bound = coefficients(w)
        _, coarse, coarse_bound = coefficients(w, shells=256, bands=12)
        assert coarse - coarse_bound <= full <= coarse
        print(f'{w},{frozen:.12f},{full:.12f},{bound:.12f}')
