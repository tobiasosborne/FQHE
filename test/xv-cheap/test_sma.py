import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import j0

from analyze import (
    fit_pair, minimum, norm_basis, oscillator_basis, pair_basis, projected_basis,
    zero_momentum_basis,
)


def test_filled_level_and_small_k_oscillator():
    g0, basis = pair_basis(np.arange(16)*0.2, np.array([1]))
    assert np.all((g0 >= 0) & (g0 < 1))
    assert np.all(basis > 0)
    # A constant guiding-centre structure drops out of the oscillator
    # strength. For exp(-q²/2), its k^4 coefficient is -5√pi/256.
    k = 0.003
    result = oscillator_basis([k],np.array([0]),q_max=12,q_nodes=120,angle_nodes=60)
    assert result[0,0]/k**4 == pytest.approx(-5*math.sqrt(math.pi)/256,rel=1e-5)


@pytest.mark.parametrize("m",[3,5])
def test_plasma_constraints_and_hankel_transform(m):
    edges = np.linspace(0,13,160)
    g, _ = pair_basis(edges,np.arange(1,20,2))
    covariance = np.eye(len(g))*0.002**2
    j, c, _, _ = fit_pair(edges,g,covariance,m,19,4)
    assert np.all(c[j<m] == -1)
    assert c.sum() == pytest.approx((1-m)/4,abs=2e-13)
    assert (c*(j+1)).sum() == pytest.approx((1-m)/8,abs=2e-13)
    assert (c*(j+1)*(j+2)).sum() == pytest.approx((1-m)**2/8,abs=2e-12)
    k = 0.003
    offset, stable_basis = norm_basis(np.array([k]),j,m)
    gc = (offset+stable_basis@c)[0]
    assert gc/k**4 == pytest.approx((m-1)/8,rel=0.005)

    def integrand(r, k):
        t = r*r/4
        h = -np.exp(-2*t) + 2*np.exp(-t)*sum(
            a*t**int(b)/math.factorial(int(b)) for a,b in zip(c,j))
        return r*j0(k*r)*h/m

    for k in (0.7,1.4,2.4):
        hankel = np.exp(-k*k/2) + quad(integrand,0,40,args=(k,),epsabs=1e-12)[0]
        analytic = np.exp(-k*k/2)*((1-1/m)+4/m*(projected_basis(k,j)@c))
        assert hankel == pytest.approx(analytic,abs=2e-12)


def test_quadrature_and_minimum():
    orders = np.arange(1,24,2)
    k = [0.2,0.8,1.4,2.7]
    main = oscillator_basis(k,orders)
    finer = oscillator_basis(k,orders,q_max=12,q_nodes=140,angle_nodes=85)
    assert np.max(np.abs(main-finer)) < 3e-13
    soft_k = 0.0001
    soft = oscillator_basis([soft_k],orders)[0]/soft_k**4
    assert np.max(np.abs(soft-zero_momentum_basis(orders))) < 5e-9
    grid = np.linspace(1,2,11)
    assert minimum(grid,(grid-1.42)**2+0.07) == pytest.approx((1.42,0.07))
