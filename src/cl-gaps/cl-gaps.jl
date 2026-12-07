# cl-gaps: thermodynamic-limit energies and charge gaps from sphere ED, and the energy function
# μ(ν) in dis-screening format v1 for target T-A (csathy-711).
#
#   include("src/cl-gaps/cl-gaps.jl"); using .ClGaps
#
# Conventions (dictionary; th-gaps accepted): energies in E_C(ℓ∞) of the target field; b = c·E with
# c = √(Fν/N) (fixed-density rescaling, th-gaps Eq. thgaps-units); charge-gap estimator
# δ̂_c = b(H) + b(P) − 2b(C) − A_z(N_H) − A_z(N_P), A_z(N) = −z²√(ν/(2N)), z = 1/D (th-gaps Eq. thgaps-ed,
# thgaps-self); chemical-potential jump Δ_μ = D·Δ_c (th-gaps / th-screening; dictionary "Charge gap").
module ClGaps

using LinearAlgebra, Printf, QuadGK

export EDRow, read_ed, read_cled_raw, read_cledb, ndef, sequences, extrapolate, ExtrapResult,
       eps1_exchange, Xnn, ph_energy, ph_eps, build_mu_table, build_steps_table, MuInput, mu_rows_to_ef,
       slope_bound, h4_wmin_formula, h4_threshold

struct EDRow
    nu::Rational{Int}; w::Float64; role::Symbol; N::Int; F::Int; L::Float64
    E::Float64; b::Float64; d1::Float64; source::String
end

"Defect imbalance n_def = p(F+S) − D N (th-gaps Eq. thgaps-defect)."
ndef(p, S, D, N, F) = p * (F + S) - D * N
rolefor(n) = n == 0 ? :C : n == 1 ? :H : n == -1 ? :P : :X

"Rows written by src/cl-gaps/run_ed.jl."
function read_ed(path)
    rows = EDRow[]
    hdr = nothing
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        if hdr === nothing; hdr = f; continue; end
        g(k) = f[findfirst(==(k), hdr)]
        nu = parse(Int, split(g("nu"), '/')[1]) // parse(Int, split(g("nu"), '/')[2])
        push!(rows, EDRow(nu, parse(Float64, g("w")), Symbol(g("role")), parse(Int, g("N")), parse(Int, g("F")),
                          parse(Float64, g("L")), parse(Float64, g("E")), parse(Float64, g("b")),
                          parse(Float64, g("d1")), path))
    end
    rows
end

"cl-ed-sphere production CSV (runs/cl-ed-sphere/raw): ground / qh_state / qp_state rows; role from n_def."
function read_cled_raw(path; p, S, D)
    rows = EDRow[]
    hdr = nothing
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        if hdr === nothing; hdr = f; continue; end
        g(k) = f[findfirst(==(k), hdr)]
        g("gap_type") in ("ground", "qh_state", "qp_state") || continue
        a, d = parse.(Int, split(g("nu"), "//"))
        nu = a // d
        N = parse(Int, g("N")); F = parse(Int, g("twoQ"))
        r = rolefor(ndef(p, S, D, N, F))
        r == :X && continue
        width = parse(Float64, g("width"))
        push!(rows, EDRow(nu, width, r, N, F, parse(Float64, g("L")), parse(Float64, g("energy")),
                          parse(Float64, g("energy_rescaled")), NaN, path))
    end
    rows
end

"cl-ed-sphere-b benchmark.csv rows for fraction ν (E = E0_int − N²/(2√Q), the same background convention)."
function read_cledb(path, nu::Rational; p, S, D)
    rows = EDRow[]
    hdr = nothing
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        if hdr === nothing; hdr = f; continue; end
        g(k) = f[findfirst(==(k), hdr)]
        a, d = parse.(Int, split(g("nu"), "/"))
        a // d == nu || continue
        N = parse(Int, g("N")); F = parse(Int, g("twoQ"))
        r = rolefor(ndef(p, S, D, N, F))
        r == :X && continue
        E = parse(Float64, g("E0_int")) - N^2 / (2sqrt(F / 2))
        c = sqrt(F * Float64(nu) / N)
        push!(rows, EDRow(nu, 0.0, r, N, F, parse(Float64, g("L0")), E, c * E, NaN, path))
    end
    rows
end

"""
    sequences(rows; p, S, D) -> (gap = [(N0, δ̂_c, δ1)], eps = [(N0, ε, ε1)])

Assemble th-gaps triplets C=(N0,F0), H, P from the rows (one width) and form the estimator δ̂_c(N0)
and the first-order LL-mixing gap coefficient δ1 = d1(H) + d1(P) − 2 d1(C) (κE_C; no A_z: the
compensating-charge correction is electrostatic and belongs to the Coulomb term).
"""
function sequences(rows::Vector{EDRow}; p, S, D)
    ν = p / D
    z = 1 / D
    Az(N) = -z^2 * sqrt(ν / (2N))
    C = Dict((r.N, r.F) => r for r in rows if r.role == :C)
    H = Dict((r.N, r.F) => r for r in rows if r.role == :H)
    P = Dict((r.N, r.F) => r for r in rows if r.role == :P)
    gap = NamedTuple{(:N0, :δ, :δ1),Tuple{Int,Float64,Float64}}[]
    eps = NamedTuple{(:N0, :ε, :ε1),Tuple{Int,Float64,Float64}}[]
    s = D - 2p
    for ((N0, F0), c) in sort(collect(C); by = first)
        push!(eps, (N0 = N0, ε = c.b / N0, ε1 = c.d1 / N0))
        kH, kP = p == 1 ? ((N0, F0 + 1), (N0, F0 - 1)) : ((N0 - s, F0 - 2s), (N0 + s, F0 + 2s))
        (haskey(H, kH) && haskey(P, kP)) || continue
        h = H[kH]; q = P[kP]
        push!(gap, (N0 = N0, δ = h.b + q.b - 2c.b - Az(h.N) - Az(q.N), δ1 = h.d1 + q.d1 - 2c.d1))
    end
    # p = 2 alternative (th-gaps ⟨2⟩1 remark; MDS Eqs. (4)–(8)): H and P at the same odd N about a
    # half-integer parent; b(C)(N) = N·ε(N) with ε linear in 1/N between the neighbouring parents.
    alt = NamedTuple{(:N0, :δ, :δ1),Tuple{Int,Float64,Float64}}[]
    if p == 2
        Hn = Dict(r.N => r for r in rows if r.role == :H)
        Pn = Dict(r.N => r for r in rows if r.role == :P)
        Ce = Dict(N0 => (c.b / N0, c.d1 / N0) for ((N0, _), c) in C)
        for N in sort(collect(keys(Hn)))
            (haskey(Pn, N) && haskey(Ce, N - 1) && haskey(Ce, N + 1)) || continue
            t = (1 / N - 1 / (N + 1)) / (1 / (N - 1) - 1 / (N + 1))
            εN = t * Ce[N-1][1] + (1 - t) * Ce[N+1][1]
            ε1N = t * Ce[N-1][2] + (1 - t) * Ce[N+1][2]
            push!(alt, (N0 = N, δ = Hn[N].b + Pn[N].b - 2N * εN - 2Az(N), δ1 = Hn[N].d1 + Pn[N].d1 - 2N * ε1N))
        end
    end
    (gap = gap, eps = eps, alt = alt)
end

struct ExtrapResult
    value::Float64; sigma::Float64; model::String; alternatives::Vector{Pair{String,Float64}}; npts::Int; Nmax::Int
end

function _polyfit(x, y, deg)
    A = hcat([x .^ k for k in 0:deg]...)
    A \ y
end

"""
    extrapolate(Ns, ys) -> ExtrapResult

N → ∞ limit in x = 1/N. Model set: quadratic on all sizes (≥4 points; central), linear on the largest
three, linear on all. With 3 points: central linear on all, alternatives quadratic (exact) and linear
on the largest two. With 2 points: linear through both, σ = |intercept − y(Nmax)| (the whole
extrapolation distance). σ = largest |alternative − central| (a model spread, not a statistical
error; ED energies themselves are exact to ~1e−10).
"""
function extrapolate(Ns::AbstractVector, ys::AbstractVector)
    o = sortperm(Ns); N = collect(Ns[o]); y = collect(ys[o]); x = 1.0 ./ N
    n = length(N)
    n ≥ 2 || return ExtrapResult(NaN, NaN, "none", Pair{String,Float64}[], n, n == 0 ? 0 : N[end])
    if n == 2
        a = _polyfit(x, y, 1)[1]
        return ExtrapResult(a, abs(a - y[end]), "linear-2pt", ["last size" => y[end]], n, N[end])
    end
    alts = Pair{String,Float64}[]
    if n ≥ 4
        central = _polyfit(x, y, 2)[1]; model = "quadratic-all"
        push!(alts, "linear-last3" => _polyfit(x[end-2:end], y[end-2:end], 1)[1])
        push!(alts, "linear-all" => _polyfit(x, y, 1)[1])
        n ≥ 5 && push!(alts, "quadratic-last4" => _polyfit(x[end-3:end], y[end-3:end], 2)[1])
    else
        central = _polyfit(x, y, 1)[1]; model = "linear-all3"
        push!(alts, "quadratic-3pt" => _polyfit(x, y, 2)[1])
        push!(alts, "linear-last2" => _polyfit(x[end-1:end], y[end-1:end], 1)[1])
    end
    σ = maximum(abs(last(a) - central) for a in alts)
    ExtrapResult(central, σ, model, alts, n, N[end])
end

"Exchange integral X_{nn'}(w) = ∫₀^∞ dq F(q) e^{−q²/2} L_n(q²/2) L_{n'}(q²/2) (E_C, ℓ = 1); F = form factor."
function Xnn(n, np, F::Function)
    lag(k, t) = k == 0 ? 1.0 : k == 1 ? 1 - t : error("n ≤ 1 only")
    if n == np
        return quadgk(q -> F(q) * exp(-q^2 / 2) * lag(n, q^2 / 2)^2, 0, Inf; rtol = 1e-12)[1]
    else
        (min(n, np), max(n, np)) == (0, 1) || error("only X00, X01, X11")
        return quadgk(q -> F(q) * exp(-q^2 / 2) * (q^2 / 2), 0, Inf; rtol = 1e-12)[1]
    end
end

"Energy per particle of the filled polarised LLL with background: ε₁ = −X₀₀/2."
eps1_exchange(F::Function) = -Xnn(0, 0, F) / 2

"Particle–hole conjugate within one polarised LL: e(1−ν) = e(ν) + (1−2ν)ε₁, e = νε (energy per flux)."
ph_energy(ν, e, ε1) = e + (1 - 2ν) * ε1
ph_eps(ν, ε, ε1) = ph_energy(ν, ν * ε, ε1) / (1 - ν)

"""
One LLL fraction for the μ table: ν, e = νε (per flux quantum, E_C), σ_e, jump Δ_μ = D·Δ_c and σ.
"""
struct MuInput
    ν::Float64; e::Float64; σe::Float64; Δμ::Float64; σΔμ::Float64; label::String
end

"""
    build_mu_table(fr::Vector{MuInput}; ε1, EZ, hwc, X01, X11, σΔ1, σΔ2, νmax=2.5, csplit=:smooth)

Polarised energy function on [0, νmax] at one field (E_C units; constant offset: μ(0⁺)=0).
LLL ν∈[0,1]: breakpoints 0, the fractions (both sides of 1/2, PH-closed input), 1/2, 1.
Exact endpoints: μ(0⁺) = 0 (dilute limit), μ(1/2) = ε₁ (PH), μ(1⁻) = 2ε₁ = −X₀₀.
At each fraction the jump Δ_μ is split symmetrically about c(ν) = ε₁ + g'(ν), g = e − νε₁ fitted as
ν(1−ν)(a + bν(1−ν)) (hypothesis H-split); between two breakpoints a midpoint is inserted whose μ makes
∫μ dν equal the energy difference e(b) − e(a) exactly.
ν∈(1,2): minority-spin polarised LLL on top of the filled level (hypothesis H-spin):
μ(1+ν') = E_Z + μ_LLL(ν') — exact for two-body LLL interactions (inter-level direct term is uniform).
ν∈(2,νmax]: LL n=1 majority spin, Hartree–Fock uniform liquid: μ = ħω_c − X₀₁ − X₁₁(ν−2) (MODEL).
Returns rows (ν, μ, σμ) with jump rows repeated, and the list of jumps.
"""
function build_mu_table(fr::Vector{MuInput}; ε1, EZ, hwc, X01, X11, σΔ1, σΔ2, νmax = 2.5, Δ1 = nothing, Δ2 = nothing)
    X00 = -2ε1
    # smooth background for the split
    xs = [f.ν for f in fr]; gs = [f.e - f.ν * ε1 for f in fr]
    u = xs .* (1 .- xs)
    A = hcat(u, u .^ 2)
    ab = A \ gs
    gp(ν) = (1 - 2ν) * (ab[1] + 2ab[2] * ν * (1 - ν))
    cen(ν) = ε1 + gp(ν)
    # breakpoints of the LLL part
    pts = [(ν = 0.0, e = 0.0, σe = 0.0, μL = 0.0, μR = 0.0, Δ = 0.0, σΔ = 0.0, lab = "nu=0 (dilute limit)")]
    for f in sort(fr; by = x -> x.ν)
        c = cen(f.ν)
        push!(pts, (ν = f.ν, e = f.e, σe = f.σe, μL = c - f.Δμ / 2, μR = c + f.Δμ / 2, Δ = f.Δμ, σΔ = f.σΔμ, lab = f.label))
    end
    push!(pts, (ν = 1.0, e = ε1, σe = 0.0, μL = -X00, μR = -X00, Δ = 0.0, σΔ = 0.0, lab = "nu=1"))
    sort!(pts; by = p -> p.ν)
    # LLL rows with midpoints (the segment containing 1/2 gets the PH point μ(1/2) = ε1)
    lll = Tuple{Float64,Float64,Float64}[]   # (ν, μ, σ)
    for k in eachindex(pts)
        a = pts[k]
        if a.Δ > 0
            push!(lll, (a.ν, a.μL, a.σΔ / 2), (a.ν, a.μR, a.σΔ / 2))
        else
            push!(lll, (a.ν, a.ν == 1.0 ? a.μL : a.μR, 0.0))
        end
        k == length(pts) && break
        b = pts[k+1]
        if a.ν < 0.5 < b.ν
            push!(lll, (0.5, ε1, 0.0))   # PH-symmetric point; e(1/2) is an output
        else
            h = (b.ν - a.ν) / 2
            Δe = b.e - a.e
            μm = Δe / h - (a.μR + b.μL) / 2
            σm = sqrt(a.σe^2 + b.σe^2) / h
            push!(lll, (a.ν + h, μm, σm))
        end
    end
    rows = copy(lll)
    # ν = 1 jump: right limit E_Z + μ_LLL(0+) = E_Z (single spin flip); (optionally override)
    jump1 = Δ1 === nothing ? X00 + EZ : Δ1
    rows[end] = (1.0, -X00, σΔ1 / 2)
    push!(rows, (1.0, -X00 + jump1, σΔ1 / 2))
    shift = (-X00 + jump1) - 0.0     # μ(1+ν') = shift + μ_LLL(ν')
    for (ν, μ, σ) in lll[2:end]
        push!(rows, (1 + ν, μ + shift, σ))
    end
    # ν = 2 jump to LL n=1 (HF)
    μ2L = rows[end][2]
    jump2 = Δ2 === nothing ? hwc - EZ + X00 - X01 : Δ2   # HF: ħω_c − E_Z + X00 − X01
    μ2R = μ2L + jump2
    rows[end] = (2.0, μ2L, σΔ2 / 2)
    push!(rows, (2.0, μ2R, σΔ2 / 2))
    if νmax > 2
        push!(rows, (νmax, μ2R - X11 * (νmax - 2), σΔ2 / 2))
    end
    # merge exact duplicates of ν that are not jumps (none expected) and return
    rows
end

"""
    build_steps_table(jumps; νmax=2.5)

STEPS variant (MODEL; Chklovskii–Shklovskii–Glazman-type perfect screening of compressible regions):
μ is piecewise constant with the given jumps [(ν_k, Δ_k)] and zero slope elsewhere, μ(0⁺) = 0. Keeps
the jumps exactly; does NOT reproduce the clean energies between fractions (their negative
compressibility is dropped). Convex by construction.
"""
function build_steps_table(jumps::Vector{Tuple{Float64,Float64}}; νmax = 2.5)
    js = sort(filter(j -> 0 < j[1] < νmax, jumps); by = first)
    rows = Tuple{Float64,Float64,Float64}[(0.0, 0.0, 0.0)]
    μ = 0.0
    for (ν, Δ) in js
        push!(rows, (ν, μ, 0.0)); μ += Δ; push!(rows, (ν, μ, 0.0))
    end
    push!(rows, (νmax, μ, 0.0))
    rows
end

"""
    slope_bound(knots, e, J) -> (C, k)

Input-based lower bound on the negative slope of ANY μ(ν) that (i) has the jumps J[k] at the knots
ν_k, (ii) reproduces the energies e(ν_k) (so the mean of μ on [ν_{k−1}, ν_k] is the secant
m_k = (e_k − e_{k−1})/h_k) and (iii) has dμ/dν ≥ −C everywhere off the knots. For an interior knot
with neighbouring widths h_L, h_R and secants m_L, m_R:
  m_L ≤ μ(ν_k⁻) + C h_L/2,  m_R ≥ μ(ν_k⁺) − C h_R/2  ⇒  C ≥ 2(J_k + m_L − m_R)/(h_L + h_R).
Returns the largest of these bounds (floored at 0) and the knot index where it is attained.
The bound is attained when μ has slope exactly −C on both neighbouring intervals (test 9).
"""
function slope_bound(knots::AbstractVector, e::AbstractVector, J::AbstractVector)
    h = diff(knots); m = diff(e) ./ h
    C = 0.0; kk = 0
    for k in 2:length(knots)-1
        c = 2 * (J[k] + m[k-1] - m[k]) / (h[k-1] + h[k])
        c > C && (C = c; kk = k)
    end
    (C, kk)
end

"H4 multiplier at the corner of an even square grid of spacing h (ℓ units): W_min ≈ F(q_max)/q_max, q_max = π√2/h (nodes/dis-screening.md H4)."
h4_wmin_formula(h, F::Function) = (q = π * sqrt(2) / h; F(q) / q)

"Smallest grid spacing h (ℓ units) with h4_wmin_formula(h, F) > C (bisection; W_min increases with h)."
function h4_threshold(C, F::Function; lo = 1e-3, hi = 1e4)
    C ≤ 0 && return 0.0
    for _ in 1:200
        mid = sqrt(lo * hi)
        h4_wmin_formula(mid, F) > C ? (hi = mid) : (lo = mid)
        hi / lo < 1 + 1e-13 && break
    end
    hi
end

"Convert rows to the ν, μ vectors (jump rows already repeated)."
mu_rows_to_ef(rows) = ([r[1] for r in rows], [r[2] for r in rows], [r[3] for r in rows])

end
