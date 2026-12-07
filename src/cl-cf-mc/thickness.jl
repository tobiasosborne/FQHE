# Finite-thickness effective interaction in real space.
#
# Dictionary: V(q) = (e²/(2εε₀q)) F(q), F(q) = ∫∫ ρ_z(z)ρ_z(z') e^{-q|z-z'|}. Its 2D inverse Fourier
# transform is the real-space potential
#     V(r) = ∫∫ dz dz' ρ_z(z) ρ_z(z') / sqrt(r² + (z-z')²)      (units E_C, lengths ℓ_B),
# i.e. V(r) = ∫ dΔ g(Δ)/sqrt(r²+Δ²) with g the autocorrelation of ρ_z.
# On the sphere it is used with the chord distance (hypothesis H-thick in nodes/cl-cf-mc.md: the
# planar effective interaction evaluated at the chord; exact only for R → ∞, as for the Fang–Howard
# potential in refs/davenport-2012-negative-field-1203.0004 Sec. III.D, Eq. (finitethickness)).

using QuadGK
using Interpolations

"Square-well density of width w (ℓ_B): ρ = (2/w) sin²(πz/w), 0<z<w."
sw_density(w) = z -> (0 < z < w) ? 2 / w * sin(π * z / w)^2 : 0.0
"Fang–Howard density with parameter b (1/ℓ_B): ρ = (b³/2) z² e^{-bz}, z>0 (mean depth 3/b)."
fh_density(b) = z -> z > 0 ? b^3 / 2 * z^2 * exp(-b * z) : 0.0

"""Autocorrelation g(Δ) = ∫ ρ(z)ρ(z+Δ) dz on Δ ≥ 0 for a density supported on [0, zmax]."""
function autocorr(ρ, zmax)
    Δ -> first(quadgk(z -> ρ(z) * ρ(z + Δ), 0.0, max(zmax - Δ, 0.0) + 1e-300; rtol=1e-10))
end

"""Tabulated thickness interaction for density ρ supported on [0, zmax], for chord distances up to rmax.
Returns a PairInteraction whose background term is (1/(2R²)) ∫_0^{2R} V(r) r dr computed by quadrature."""
function thickness_interaction(name, ρ, zmax; rmax=40.0, nr=1200)
    g = autocorr(ρ, zmax)
    # g on a fine grid, then V(r) = 2 ∫_0^{zmax} g(Δ)/sqrt(r²+Δ²) dΔ
    Δs = range(0, zmax, length=801)
    gs = g.(Δs)
    gi = linear_interpolation(Δs, gs)
    rs = exp.(range(log(1e-4), log(rmax), length=nr))
    Vs = [2 * first(quadgk(Δ -> gi(Δ) / sqrt(r^2 + Δ^2), 0.0, zmax / 4, zmax / 2, zmax; rtol=1e-10)) for r in rs]
    lr = log.(rs)
    itp = cubic_spline_interpolation(range(lr[1], lr[end], length=nr), Vs)
    Vf = r -> r < rs[1] ? Vs[1] : (r > rmax ? 1 / r : itp(log(r)))
    bg = R -> first(quadgk(r -> Vf(r) * r, 0.0, 1e-4, 0.1, 1.0, 2R; rtol=1e-9)) / (2R^2)
    PairInteraction(name, Vf, bg)
end

square_well_interaction(w; kw...) = thickness_interaction("sw_w=$(w)", sw_density(w), w; kw...)
fang_howard_interaction(b; kw...) = thickness_interaction("fh_b=$(b)", fh_density(b), 40 / b; kw...)
