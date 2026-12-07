# xv-mobility: the disorder model and its first-Born lifetimes (my own implementation of
# th-screening Eqs. sc:rpa, sc:rates, sc:rates-input; derivation restated in the node file).
#
# A scatterer of signed valence Z (Z = +1 donor-like, attractive; Z = -1 acceptor-like, repulsive)
# at depth z_i gives the linearly screened electron potential energy
#   u(q; z_i) = -Z K D(q, z_i) / (q + q_TF F(q) Π̃(q))       [meV nm^2]
# with Π̃ = Π₀/D_F = 1 for the Thomas–Fermi kernel (kernel = :tf) and the full static 2D Lindhard
# Π̃ = 1 - sqrt(1 - (2k_F/q)²) for q > 2k_F (kernel = :rpa; th-screening sc:rpa, dis-donors-2
# `dielectric`).  The two kernels coincide for q ≤ 2k_F, so the ON-SHELL first-Born rates are
# identical; the exact (all-order) solution also samples q > 2k_F off shell, where they differ (XM2b).

struct Model
    mat::Material
    env::Envelope
    kF::Float64                     # nm^-1
    qtf::Float64                    # nm^-1
    sheets::Vector{Tuple{Float64,Float64}}         # (z_d [nm from well centre], n_d [nm^-2]) charged donor sheets
    slabs::Vector{Tuple{Float64,Float64,Float64}}  # (z1, z2, N [nm^-3]) uniform background slabs, Z = 1
    screen::Float64                 # 1.0 = screened (base case); 0.0 = bare (test only)
    Z::Float64                      # signed valence of every scatterer (+1 attractive, -1 repulsive)
    kernel::Symbol                  # :tf (all-q Thomas–Fermi continuation, XM2a) or :rpa (static Lindhard)
end
Model(mat, env, kF; sheets = Tuple{Float64,Float64}[], slabs = Tuple{Float64,Float64,Float64}[], screen = 1.0,
      Z = 1.0, kernel = :tf) = (kernel in (:tf, :rpa) || error("kernel must be :tf or :rpa");
    Model(mat, env, kF, qTF(mat), sheets, slabs, screen, Float64(Z), kernel))

"Static polarisability Π₀(q)/D_F: 1 (TF), or the 2D Lindhard function at T = 0 (RPA)."
pol(m::Model, q) = (m.kernel === :tf || q <= 2m.kF) ? 1.0 : 1 - sqrt(1 - (2m.kF / q)^2)
"Screening denominator ε(q) q = q + q_TF F(q) Π₀(q)/D_F (th-screening sc:rpa, sc:rates-input)."
screened_den(m::Model, q) = q + m.screen * m.qtf * Fform(m.env, q) * pol(m, q)
u_screened(m::Model, q, zi) = -m.Z * m.mat.K * Dform(m.env, q, zi) / screened_den(m, q)

"Born rates for one scatterer type with spectrum P(q) [meV^2 nm^2]; returns (1/τ_q, 1/τ_t) in ps^-1.
1/τ_a = m*/(2πħ³) ∫_0^{2π} dθ P(2k sin(θ/2)) w_a(θ), m*/ħ² = 1/(2 h2m)."
function born_rates(P, mat::Material, k; rtol = 1e-10)
    pref = 1 / (2π * mat.h2m * mat.hbar)          # (m*/(2πħ³)) * 2 (θ folded to [0, π])
    fq(θ) = P(2k * sin(θ / 2))
    rq = quadgk(θ -> fq(θ), 0, π / 2, π; rtol = rtol)[1]
    rt = quadgk(θ -> fq(θ) * (1 - cos(θ)), 0, π / 2, π; rtol = rtol)[1]
    pref * rq, pref * rt
end

"Born rates of a single sheet of density n_i (nm^-2) of Z=1 scatterers at depth zi."
born_rates_sheet(m::Model, zi, ni; k = m.kF) = born_rates(q -> ni * u_screened(m, q, zi)^2, m.mat, k)

"Born rates of the whole model, split into (sheets, slabs)."
function born_rates_model(m::Model; k = m.kF)
    rq = 0.0; rt = 0.0
    for (zd, nd) in m.sheets
        a, b = born_rates_sheet(m, zd, nd; k = k); rq += a; rt += b
    end
    sq = 0.0; st = 0.0
    for (z1, z2, N) in m.slabs
        a, b = slab_integral(z -> born_rates_sheet(m, z, N; k = k), m, z1, z2)
        sq += a; st += b
    end
    (sheet_q = rq, sheet_t = rt, slab_q = sq, slab_t = st, q = rq + sq, t = rt + st)
end

"∫_{z1}^{z2} f(z) dz for vector-valued f by Gauss–Legendre on panels that respect the well edges."
function slab_integral(f, m::Model, z1, z2; npanel_nodes = 24)
    br = [z1, z2]
    if m.env isa SinWell
        a = m.env.w / 2
        for c in (-a, 0.0, a)
            z1 < c < z2 && push!(br, c)
        end
    end
    sort!(br)
    # refine geometrically away from the well (scattering falls off with distance)
    pts = Float64[]
    for i in 1:length(br)-1
        lo, hi = br[i], br[i+1]
        nsub = max(1, ceil(Int, (hi - lo) / 40))
        for j in 0:nsub-1
            push!(pts, lo + (hi - lo) * j / nsub)
        end
    end
    push!(pts, z2)
    x, w = gausslegendre(npanel_nodes)
    acc = nothing
    for i in 1:length(pts)-1
        lo, hi = pts[i], pts[i+1]; h = (hi - lo) / 2; c = (hi + lo) / 2
        for j in eachindex(x)
            v = f(c + h * x[j])
            acc = acc === nothing ? (w[j] * h) .* v : acc .+ (w[j] * h) .* v
        end
    end
    acc
end
