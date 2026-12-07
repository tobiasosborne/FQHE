import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_legendre


from sphere import exact_energy, exact_p_moment, mean_error, sample, spherical_self


@pytest.mark.parametrize("m", [3, 5])
def test_three_electron_exact_and_mc(m):
    # For N=3 the stereographic polynomial in the integrated-out electron
    # has a phase average that can independently be computed on a short grid.
    phi = np.arange(2*m+1)*2*np.pi/(2*m+1)
    nodes, weights = np.polynomial.legendre.leggauss(2*m+1)
    t = (nodes+1)/2

    def density(p):
        distance = (1-p)*t[:,None] + p*(1-t[:,None])
        distance = distance - 2*np.sqrt(p*(1-p)*t*(1-t))[:,None]*np.cos(phi)
        return p**m * (weights @ (t**m * (distance**m).mean(axis=1))) / 2

    norm = quad(density, 0, 1)[0]
    inverse_chord_moment = quad(lambda p: density(p)/np.sqrt(p), 0, 1,
                                epsabs=1e-14)[0]/norm
    assert inverse_chord_moment == pytest.approx(exact_p_moment(3,m,-.5), abs=3e-11)
    assert 3-4*exact_p_moment(3,m,1) == pytest.approx(2/(2*m+2), abs=2e-14)
    values, hist, _ = sample(3,m,21+m,1000,64,256,2,.08)
    assert np.all(hist.sum(axis=1) == 3*256)
    mean, se = mean_error(values.mean(axis=1))
    assert abs(mean[0] - exact_energy(3,m)) < 4*se[0]
    assert abs(mean[1] - 2/(2*m+2)) < 4*se[1]


def test_projection_self_term():
    k = 17
    f = spherical_self(k, k+2)
    assert f[0] == 1
    assert f[1] == pytest.approx(k/(k+2))
    assert np.all(np.diff(f[:k+2]) < 0)
    assert np.all(f[k+1:] == 0)
    # Full LLL on the sphere: g=1-[(1+cos gamma)/2]^K,
    # so its projected static structure factor is identically zero.
    for angular_l in range(1,k+3):
        pair = quad(lambda x: eval_legendre(angular_l,x)*((1+x)/2)**k,-1,1)[0]
        assert (k+1)*pair/2 == pytest.approx(f[angular_l],abs=2e-14)
