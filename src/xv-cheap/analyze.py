"""Extrapolate sphere energies and compute the planar GMP SMA."""
import argparse
import math
import re
from dataclasses import dataclass

import numpy as np
from scipy.linalg import null_space
from scipy.special import eval_genlaguerre, eval_laguerre, gammaln, j0, roots_legendre

from sphere import ROOT, exact_energy, mean_error, radius, write_csv


OUT = ROOT / "runs/xv-cheap"


@dataclass
class Blocks:
    n: int
    m: int
    samples: int
    dr: float
    stride: int
    data: np.ndarray

    @property
    def edges(self):
        return np.minimum(np.arange(self.data.shape[1]-5)*self.dr, 2*radius(self.n,self.m))

    def pair_density(self, bins):
        p = (self.edges/(2*radius(self.n,self.m)))**2
        return self.data[:, 6:6+bins] / (self.samples*self.n**2/2*np.diff(p[:bins+1]))


def read_blocks():
    for path in sorted(OUT.glob("blocks-m*-n*.csv")):
        m, n = map(int, re.fullmatch(r"blocks-m(\d+)-n(\d+)", path.stem).groups())
        with path.open() as stream:
            meta = stream.readline()
        match = re.search(r"samples_per_block=(\d+); stride_sweeps=(\d+); chord_bin_width=([^;]+)", meta)
        yield Blocks(n, m, int(match[1]), float(match[3]), int(match[2]),
                     np.loadtxt(path, delimiter=",", skiprows=5))


def intercept_weights(n, error, degree):
    # The first row of the weighted least-squares map is the intercept.
    x = np.column_stack([(min(n)/n)**p for p in range(degree+1)])
    return np.linalg.pinv(x / error[:, None])[0] / error


def energy(blocks):
    rows = []
    for b in sorted(blocks, key=lambda b: (b.m,b.n)):
        mean, se = mean_error(b.data[:, 2:5])
        q = b.m*(b.n-1)/2
        s1_exact = 1/(q+1)
        acceptance = b.data[:,5].sum()/(len(b.data)*b.samples*b.stride*b.n)
        normalization = np.max(np.abs(b.data[:,6:].sum(axis=1)/b.samples - b.n*(b.n-1)/2))
        rows.append((b.m,b.n,int(2*q),mean[0],se[0],
                     mean[0]*math.sqrt((b.n-1)/b.n),se[0]*math.sqrt((b.n-1)/b.n),
                     exact_energy(b.n,b.m) if b.n <= 3 else np.nan,
                     acceptance,len(b.data)*b.samples,normalization,
                     mean[1],se[1],s1_exact,mean[1]-s1_exact,
                     -2*q*mean[1],2*q*se[1],-2*q*s1_exact,
                     mean[2]-1+(2*q)*(2*q-1)/((2*q+2)*(2*q+3)),se[2]))
    write_csv(OUT/"energies.csv", "src/xv-cheap/analyze.py + sphere.py",
              "means of blocks-m*-n*.csv; N_phi=m(N-1); uniform neutralising shell; chord Coulomb",
              "energy E_C/electron; density-rescaled with sqrt((N-1)/N); S_L dimensionless; M2 in ell_B^2",
              ["m","N","2Q","energy","se","density_rescaled_energy","density_rescaled_se",
               "exact","acceptance","samples","pair_normalization_max_abs_error",
               "S1","S1_se","S1_exact","projected_S1","M2","M2_se","M2_exact",
               "projected_S2","projected_S2_se"],rows)
    fits = []
    for m in sorted(set(row[0] for row in rows)):
        data = np.array([row[1:7] for row in rows if row[0] == m])
        for rescale in (False,True):
            for minimum_n in (16,24,32,48):
                for degree in (1,2):
                    window = data[data[:,0] >= minimum_n]
                    if len(window) <= degree+1:
                        continue
                    size, _, raw, raw_se, scaled, scaled_se = window.T
                    value, se = (scaled,scaled_se) if rescale else (raw,raw_se)
                    weights = intercept_weights(size,se,degree)
                    design = np.column_stack([(min(size)/size)**p for p in range(degree+1)])
                    coef = np.linalg.lstsq(design/se[:,None],value/se,rcond=None)[0]
                    chi2 = np.sum(((design@coef-value)/se)**2)
                    fits.append((m,rescale,minimum_n,int(size[-1]),degree,weights@value,
                                 np.linalg.norm(weights*se),chi2,len(size)-degree-1))
    write_csv(OUT/"energy_fits.csv","src/xv-cheap/analyze.py + sphere.py",
              "weighted polynomial in 1/N; independent sizes; standard errors from block means",
              "intercept and se in E_C/electron; chi2 dimensionless",
              ["m","density_rescaled","N_min","N_max","degree","intercept","se","chi2","dof"],
              fits)


def extrapolate_pairs(blocks, cutoff, degree):
    dr = blocks[0].dr
    if any(b.dr != dr for b in blocks):
        raise ValueError("pair fits require common chord bins")
    bins = int(np.floor(cutoff/dr))
    edges = np.arange(bins+1)*dr
    if any(edges[-1] > 2*radius(b.n,b.m) for b in blocks):
        raise ValueError("fit cutoff exceeds chord diameter")
    g_blocks = [b.pair_density(bins) for b in blocks]
    n = np.asarray([b.n for b in blocks])
    estimates = [mean_error(g) for g in g_blocks]
    means, errors = map(np.array, zip(*estimates))
    # A finite floor lets empty contact bins participate without infinite weight.
    weights = np.array([intercept_weights(n, np.maximum(col, 0.0005), degree)
                        for col in errors.T]).T
    extrapolated = np.sum(weights*means, axis=0)
    deviations = [(g-mean)*weight for g,mean,weight in zip(g_blocks,means,weights)]
    covariance = sum(d.T@d / (len(d)*(len(d)-1)) for d in deviations)
    return edges, extrapolated, covariance


def pair_basis(edges, orders):
    # The histogram measures an area-weighted average in each chord bin.
    nodes, weights = roots_legendre(4)
    t = ((edges[1:,None]**2+edges[:-1,None]**2)
         +(edges[1:,None]**2-edges[:-1,None]**2)*nodes)/8
    b = 2*np.exp(-t[...,None] + np.log(t[...,None])*orders - gammaln(orders+1))
    return (-np.expm1(-2*t)) @ (weights/2), np.einsum("ibj,b->ij", b, weights/2)


def fit_pair(edges, g, covariance, m, max_order, ridge):
    orders = np.arange(1,max_order+1,2)
    base, basis = pair_basis(edges,orders)
    fixed = orders < m
    free = ~fixed
    constraints = np.array([np.ones(len(orders)), orders+1, (orders+1)*(orders+2)])
    targets = np.array([(1-m)/4,(1-m)/8,(1-m)**2/8]) + constraints[:,fixed].sum(axis=1)
    particular = np.linalg.lstsq(constraints[:,free],targets,rcond=None)[0]
    null = null_space(constraints[:,free])
    output = np.empty(len(orders))
    output[fixed] = -1
    output[free] = particular
    reference = base + basis @ output
    error = np.sqrt(np.diag(covariance) + 0.0005**2)
    design = basis[:,free]@null / error[:,None]
    # The ridge selects a bounded continuation of the noisy high-order coefficients.
    solve = np.linalg.pinv(np.vstack([design, ridge*null]))
    b = np.concatenate([(g-reference)/error, -ridge*particular])
    output[free] += null@solve@b
    response = (null@solve[:, :len(g)]) / error
    coefficient_cov = np.zeros((len(orders),len(orders)))
    coefficient_cov[np.ix_(free,free)] = response@covariance@response.T
    residual = g-base-basis@output
    return orders, output, coefficient_cov, np.sqrt(np.mean(residual**2))


def projected_basis(q, orders):
    q2 = np.asarray(q)[...,None]**2
    return np.exp(-q2/2)*eval_laguerre(orders,q2)


def norm_basis(k, orders, m):
    """Split off the exact guiding-centre small-k term before propagation."""
    basis = projected_basis(k, orders)*4/m
    small = k < 0.15
    x = k[small,None]**2
    taylor = 1 - (orders+0.5)*x + (orders*(orders+1)/4+0.125)*x*x
    basis[small] -= (4/m)*taylor
    offset = np.full(len(k),1-1/m)
    offset[small] = (m-1)*k[small]**4/8
    return offset, basis


def oscillator_basis(k, orders, q_max=10, q_nodes=85, angle_nodes=48):
    """Coefficient of e^(-p²/2) L_j(p²) in the guiding-centre oscillator strength."""
    qx, qw = roots_legendre(q_nodes)
    tx, tw = roots_legendre(angle_nodes)
    q = (qx+1)*q_max/2
    angle = (tx+1)*np.pi/2
    quadrature = (qw*q_max*np.exp(-q*q/2))[:,None]*(tw/2)
    k = np.atleast_1d(k)
    x = k[:,None,None]*q[None,:,None]
    p2 = (q[None,:,None]**2 + k[:,None,None]**2 + 2*x*np.cos(angle))
    sine2 = np.sin(x*np.sin(angle)/2)**2
    shifted = np.exp(-p2[...,None]/2)*eval_laguerre(orders,p2[...,None])
    difference = shifted - projected_basis(q,orders)[None,:,None,:]
    return np.einsum("qa,kqa,kqaj->kj",quadrature,sine2,difference,optimize=True)


def zero_momentum_basis(orders):
    """Coefficient of k^4 in the guiding-centre oscillator strength."""
    x, w = roots_legendre(120)
    q = (x[:,None]+1)*6
    q2 = q*q
    derivative = -q*(eval_laguerre(orders,q2)+2*eval_genlaguerre(orders-1,1,q2))
    return (w*6) @ ((q*q2+q)*np.exp(-q2)*derivative) / 32


def direct_hankel(edges, g, covariance, k, m):
    """Independent finite-window projected transform of the extrapolated bins."""
    t, w = roots_legendre(4)
    r2 = ((edges[1:,None]**2+edges[:-1,None]**2)
          +(edges[1:,None]**2-edges[:-1,None]**2)*t)/2
    r = np.sqrt(r2)
    end = edges[-1]
    taper = 0.5*(1+np.cos(np.pi*np.clip((r-(end-2))/2,0,1)))
    measure = taper*(edges[1:,None]**2-edges[:-1,None]**2)*w/(4*m)
    transform = np.einsum("kij,ij->ki",j0(k[:,None,None]*r),measure)
    estimate = np.exp(-k*k/2) + transform@(g-1)
    se = np.sqrt(np.einsum("ij,jk,ik->i",transform,covariance,transform))
    return estimate, se


def minimum(k, dispersion):
    i = np.argmin(dispersion)
    if i == 0 or i == len(k)-1:
        return k[i], dispersion[i]
    left, middle, right = dispersion[i-1:i+2]
    offset = (left-right)/(2*(left+right-2*middle))
    return k[i]+offset*(k[i+1]-k[i]), middle-(left-right)*offset/4


def model_grid():
    # The reference model is the first row. The others vary one assumption each.
    return [
        (48,1,15.2,25,4),
        (32,1,13.2,25,4),
        (64,1,18.0,25,4),
        (32,2,13.2,25,4),
        (48,1,15.2,19,4),
        (48,1,15.2,31,4),
        (48,1,15.2,25,1),
        (48,1,15.2,25,16),
    ]


def sma(blocks, m):
    chosen = [b for b in blocks if b.m == m]
    models = model_grid()
    if any(sum(b.n >= n for b in chosen) <= degree+1 for n,degree,*_ in models):
        raise ValueError("run all production sizes before analyzing the SMA")
    # Positive grid; the zero entry below is a separate long-wavelength limit.
    k = np.arange(1,401)*0.0125
    all_orders = np.arange(1,max(model[3] for model in models)+1,2)
    master_f = oscillator_basis(k,all_orders)*4/m
    norm_offset, master_g = norm_basis(k,all_orders,m)
    zero = zero_momentum_basis(all_orders)*(4/m)*8/(m-1)
    rng = np.random.default_rng(873928+m)
    curves = []
    minima = []
    pair_rows = []
    coefficient_rows = []
    hankel_rows = []
    for model, (n_min,degree,cutoff,max_order,ridge) in enumerate(models):
        series = [b for b in chosen if b.n >= n_min]
        edges, g, covariance = extrapolate_pairs(series,cutoff,degree)
        orders, coef, coef_cov, fit_rms = fit_pair(edges,g,covariance,m,max_order,ridge)
        samples = rng.multivariate_normal(coef,coef_cov,size=2500,method="eigh")
        gc = master_g[:, :len(coef)]
        f = master_f[:, :len(coef)]
        norm = norm_offset + gc@coef
        strength = f@coef
        acceptable = (norm > 0) & (strength > 0)
        sample_norms = norm_offset + samples@gc.T
        sample_strengths = samples@f.T
        sample_valid = (sample_norms > 0) & (sample_strengths > 0)
        ratio = np.full(len(k),np.nan)
        delta_se = np.full(len(k),np.nan)
        ratio[acceptable] = strength[acceptable]/norm[acceptable]
        delta_samples = np.divide(sample_strengths,sample_norms,where=sample_valid,
                                  out=np.full_like(sample_norms,np.nan))
        delta_se[acceptable] = np.nanstd(delta_samples[:,acceptable],axis=0,ddof=1)
        valid_draws = sample_valid.all(axis=1)
        min_k, min_gap, k_error, gap_error = (np.nan,)*4
        if acceptable.all():
            min_k, min_gap = minimum(k,ratio)
            rng_minima = np.array([minimum(k,line) for line in delta_samples[valid_draws]])
            k_error, gap_error = rng_minima.std(axis=0,ddof=1)
        zero_gap = zero[:len(coef)]@coef
        zero_gap_se = (samples@zero[:len(coef)]).std(ddof=1)
        minima.append((m,model,n_min,degree,cutoff,max_order,ridge,fit_rms,acceptable.all(),
                       valid_draws.mean(),
                       min_k,k_error,min_gap,gap_error,zero_gap,zero_gap_se))
        norm_error = np.sqrt(np.maximum(0,np.einsum("ij,jk,ik->i",gc,coef_cov,gc)))
        f_error = np.sqrt(np.maximum(0,np.einsum("ij,jk,ik->i",f,coef_cov,f)))
        curves.append((m,model,0,0,0,0,0,zero_gap,zero_gap_se))
        for i, x in enumerate(k):
            form = np.exp(-x*x/2)
            curves.append((m,model,x,norm[i]*form,norm_error[i]*form,
                           strength[i]*form,f_error[i]*form,ratio[i],delta_se[i]))
        direct, direct_se = direct_hankel(edges,g,covariance,k,m)
        hankel_rows.extend((m,model,x,s,se) for x,s,se in zip(k,direct,direct_se))
        base, basis = pair_basis(edges, orders)
        pair_rows.extend((m,model,a,b,observed,se,fit) for a,b,observed,se,fit in zip(
            edges[:-1], edges[1:],g,np.sqrt(np.diag(covariance)),base+basis@coef))
        coefficient_rows.extend((m,model,j,c,se) for j,c,se in zip(
            orders,coef,np.sqrt(np.diag(coef_cov))))
    return curves,minima,pair_rows,coefficient_rows,hankel_rows


def run(compute_sma):
    blocks = list(read_blocks())
    energy(blocks)
    if not compute_sma:
        return
    results = [sma(blocks,m) for m in (3,5)]
    curves,minima,pairs,coefficients,hankel = [a+b for a,b in zip(*results)]
    path = "src/xv-cheap/analyze.py + sphere.py"
    write_csv(OUT/"sma_minima.csv",path,
              "GMP from extrapolated spherical chord histograms; 2500 Gaussian coefficient draws; k scan 0.0125:0.0125:5",
              "k in 1/ell_B; energies in E_C; r_cut in ell_B; fit_rms dimensionless",
              ["m","model","N_min","extrapolation_degree","r_cut","last_odd_order","ridge",
               "pair_fit_rms","positive_norm_and_strength","fraction_valid_draws",
               "k_min","k_min_se","gap_min","gap_min_se","gap_k0","gap_k0_se"],minima)
    write_csv(OUT/"sma_dispersion.csv",path,
              "models in sma_minima.csv; Coulomb q integral to 10; 85x48 quadrature; k=0 from analytic k^4 coefficients",
              "k in 1/ell_B; projected structure factor Sbar dimensionless; projected oscillator strength and gap in E_C",
              ["m","model","k","Sbar","Sbar_se","fbar","fbar_se","gap","gap_se"],curves)
    write_csv(OUT/"pair_correlation.csv",path,
              "fixed ell_B chord bins extrapolated in 1/N; models in sma_minima.csv",
              "bin edges in ell_B; g dimensionless",
              ["m","model","r_lo","r_hi","g_MC","g_MC_se","g_fit"],pairs)
    write_csv(OUT/"pair_coefficients.csv",path,
              "GMP Eq. 5.1; fitted to our extrapolated Monte Carlo only; models in sma_minima.csv",
              "dimensionless",["m","model","odd_order","coefficient","se"],coefficients)
    write_csv(OUT/"hankel_check.csv",path,
              "direct finite-window J0 transform of extrapolated bins; last 2 ell_B cosine tapered; no fitted coefficients",
              "k in 1/ell_B; Sbar dimensionless",["m","model","k","Sbar","se"],hankel)
    for row in minima:
        print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--energy-only",action="store_true")
    run(not parser.parse_args().energy_only)
