# xv-mobility: transverse envelope, form factors D(q,z_i) and F(q) (th-screening Eq. sc:proj,
# dictionary "Thickness form factor").  z is measured from the well centre; the electron density
# ρ_z(z) is symmetric.  Two envelopes:
#   ZeroThickness():  ρ_z = δ(z)                    => D = exp(-q|z_i|), F = 1
#   SinWell(w):       ρ_z = (2/w) cos²(π z / w), |z| ≤ w/2 (lowest subband of an infinite square
#                     well of width w; modelled hypothesis XM1 in the node file)

abstract type Envelope end
struct ZeroThickness <: Envelope end
struct SinWell <: Envelope
    w::Float64
end

rho(::ZeroThickness, z) = error("delta envelope")
rho(e::SinWell, z) = abs(z) <= e.w / 2 ? (2 / e.w) * cos(π * z / e.w)^2 : 0.0

# (1 - exp(-x))/x, stable at x → 0
_em1x(x) = x < 1e-8 ? 1 - x / 2 : -expm1(-x) / x

"""
    Dform(env, q, zi)

D(q, z_i) = ∫ dz ρ_z(z) exp(-q|z - z_i|)  (th-screening Eq. sc:proj), dimensionless, D(0,·) = 1.
SinWell: closed form, derived in the node file (Sec. "Form factors"); outside the well
D = exp(-q(|z_i| - a)) * (1 - exp(-2qa))/(2qa) * b²/(q² + b²), a = w/2, b = 2π/w.
"""
Dform(::ZeroThickness, q, zi) = exp(-q * abs(zi))
function Dform(e::SinWell, q, zi)
    w = e.w; a = w / 2; b = 2π / w
    z = abs(zi)
    if z >= a
        return exp(-q * (z - a)) * _em1x(2q * a) * b^2 / (q^2 + b^2)
    end
    # inside: ∫_0^T ρ(z_i ∓ t) e^{-qt} dt for the two sides, ρ(z) = (1/w)(1 + cos bz)
    T1 = z + a           # side towards -a
    T2 = a - z           # side towards +a
    p1 = T1 * _em1x(q * T1) + real(cis(b * z) * (1 - exp(-(q + im * b) * T1)) / (q + im * b))
    p2 = T2 * _em1x(q * T2) + real(cis(b * z) * (1 - exp(-(q - im * b) * T2)) / (q - im * b))
    return (p1 + p2) / w
end

"""
    Fform(env, q)

F(q) = ∫∫ ρ_z ρ_z' exp(-q|z - z'|) (dictionary).  SinWell closed form with x = q w:
F = [3x + 8π²/x - 32π⁴ (1 - e^{-x}) / (x² (x² + 4π²))] / (x² + 4π²); for x < 0.05 a Gauss–Legendre
quadrature of ∫ ρ_z(z) D(q,z) dz is used instead (the closed form cancels there).  Both are tested
against each other.
"""
Fform(::ZeroThickness, q) = 1.0
function Fform(e::SinWell, q)
    x = q * e.w
    if x < 0.05
        return Fform_quad(e, q)
    end
    p = 4π^2
    return (3x + 2p / x - 2p^2 * (-expm1(-x)) / (x^2 * (x^2 + p))) / (x^2 + p)
end

# Gauss–Legendre nodes on [-1,1] (Newton on P_n)
function _legendre(n, z)
    p1 = 1.0; p2 = 0.0
    for j in 1:n
        p3 = p2; p2 = p1
        p1 = ((2j - 1) * z * p2 - (j - 1) * p3) / j
    end
    p1, n * (z * p1 - p2) / (z^2 - 1)
end
function gausslegendre(n)
    x = zeros(n); w = zeros(n)
    for i in 1:n
        z = cos(π * (i - 0.25) / (n + 0.5))
        for _ in 1:100
            p, dp = _legendre(n, z)
            dz = p / dp; z -= dz
            abs(dz) < 1e-15 && break
        end
        _, dp = _legendre(n, z)
        x[i] = -z; w[i] = 2 / ((1 - z^2) * dp^2)
    end
    x, w
end
const GL64 = gausslegendre(64)

function Fform_quad(e::SinWell, q)
    a = e.w / 2; x, w = GL64
    s = 0.0
    for i in eachindex(x)
        z = a * x[i]
        s += w[i] * a * rho(e, z) * Dform(e, q, z)
    end
    s
end

"Numerical D by adaptive quadrature (test only)."
function Dform_quad(e::SinWell, q, zi)
    a = e.w / 2
    f(z) = rho(e, z) * exp(-q * abs(z - zi))
    if -a < zi < a
        return quadgk(f, -a, zi, a; rtol = 1e-12)[1]
    else
        return quadgk(f, -a, a; rtol = 1e-12)[1]
    end
end
