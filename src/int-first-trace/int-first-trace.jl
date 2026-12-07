# int-first-trace: Route A screening stage for T-A (csathy-711).
# Uses dis-screening (draft) read-only via include; reads cl-gaps (draft) tables from runs/cl-gaps/T-A/.
module IntFirstTrace

include(joinpath(@__DIR__, "..", "dis-screening", "dis-screening.jl"))
using .DisScreening
const DS = DisScreening
using Printf, TOML

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const CLG = joinpath(ROOT, "runs", "cl-gaps", "T-A")
const TABLE_B = collect(2.0:0.5:8.0)

"""
    sqwell_ff(x)

Electron–electron form factor F(q) (dictionary "Thickness form factor") of the ground state of an
infinite square well, as a function of x = q·w. Closed form of the double integral
∫∫ρ(z)ρ(z')e^{−q|z−z'|}, ρ = (2/w)sin²(πz/w); checked against direct quadrature in
test/int-first-trace (not quoted from a source). F(0) = 1.
"""
function sqwell_ff(x::Float64)
    x < 1e-4 && return 1.0 - x * (1 / 3 - 5 / (4π^2))   # small-x: F = 1 − x⟨|z−z'|⟩/w + O(x²); checked in tests
    a = 4π^2
    (3x + 2a / x - 2a^2 * (1 - exp(-x)) / (x^2 * (x^2 + a))) / (x^2 + a)
end

"Physical scales at B for csathy-711 materials."
scales(mat, B) = DS.scales(mat, B)

"Read one cl-gaps table (format v1, strict)."
function read_table(B::Float64, variant::AbstractString)
    path = joinpath(CLG, @sprintf("mu_B%.2fT_%s.csv", B, variant))
    ef, meta = DS.load_energy_function(path; strict=true)
    ef, meta, path
end

"""
    table_at(B, variant) -> (ef, info)

Energy function at field B (T) in E_C(B) units. At a tabulated field the table itself; between two
tabulated fields B_k < B < B_{k+1} a row-by-row linear interpolation in B of μ (hypothesis LC0,
interpolation; the tables share the ν column, checked here). Refuses outside [2, 8] T.
"""
function table_at(B::Float64, variant::AbstractString)
    2.0 - 1e-9 <= B <= 8.0 + 1e-9 || error("B = $B outside the cl-gaps field range [2, 8] T")
    k = clamp(searchsortedlast(TABLE_B, B + 1e-12), 1, length(TABLE_B) - 1)
    B0, B1 = TABLE_B[k], TABLE_B[k+1]
    if abs(B - B0) < 1e-9 || abs(B - B1) < 1e-9
        Bt = abs(B - B0) < 1e-9 ? B0 : B1
        ef, meta, path = read_table(Bt, variant)
        return ef, Dict("tables" => [path], "weights" => [1.0], "meta" => meta)
    end
    e0, m0, p0 = read_table(B0, variant)
    e1, m1, p1 = read_table(B1, variant)
    e0.ν == e1.ν || error("tables at $B0 and $B1 T have different ν columns")
    t = (B - B0) / (B1 - B0)
    # rebuild the row list (repeated ν at jumps) from left/right limits
    νs = Float64[]; μs = Float64[]
    for i in eachindex(e0.ν)
        L = (1 - t) * e0.μL[i] + t * e1.μL[i]
        R = (1 - t) * e0.μR[i] + t * e1.μR[i]
        if i == 1
            push!(νs, e0.ν[i]); push!(μs, R)
        elseif i == length(e0.ν)
            push!(νs, e0.ν[i]); push!(μs, L)
        else
            push!(νs, e0.ν[i]); push!(μs, L)
            if R - L > 0
                push!(νs, e0.ν[i]); push!(μs, R)
            end
        end
    end
    ef = DS.EnergyFunction(νs, μs; label=@sprintf("cl-gaps %s interpolated linearly in B between %.2f and %.2f T (t=%.4f)", variant, B0, B1, t))
    ef, Dict("tables" => [p0, p1], "weights" => [1 - t, t], "meta" => m0)
end

"""
    screen(U_meV, box_nm, B, n_cm2, mat, w_nm; variant, tol, ν0) -> (r, g, s, ef)

Solve the T = 0 screening problem at field B for the bare potential U (meV) on the periodic tile.
Grid in ℓ_B units; V in E_C units; e–e form factor of the square well of width w_nm.
"""
function screen(U_meV::AbstractMatrix, box_nm::Float64, B::Float64, n_cm2::Float64, mat, w_nm::Float64;
                variant="steps", tol=1e-6, ν0=nothing, maxiter=200_000)
    s = DS.scales(mat, B)
    N = size(U_meV, 1)
    g = DS.Grid(N, N, box_nm / s.ℓ_nm, box_nm / s.ℓ_nm)
    V = U_meV ./ s.EC_meV
    ef, info = table_at(B, variant)
    ν̄ = DS.filling(n_cm2, B)
    wl = w_nm / s.ℓ_nm
    r = DS.solve_screening(g, V, ef, ν̄; formfactor=q -> sqwell_ff(q * wl), tol=tol, maxiter=maxiter, ν0=ν0)
    r, g, s, ef, info, ν̄
end

"Write a Float32 or Float64 matrix as .npy (C order of the Julia array's transpose = row-major of A)."
function write_npy(path::AbstractString, A::AbstractMatrix{T}) where {T<:Union{Float32,Float64}}
    descr = T === Float32 ? "<f4" : "<f8"
    # store A[i,j] at row i, column j: write row-major = Julia's permutedims
    hdr = "{'descr': '$descr', 'fortran_order': True, 'shape': ($(size(A,1)), $(size(A,2))), }"
    pad = 64 - (10 + length(hdr) + 1) % 64
    hdr = hdr * " "^pad * "\n"
    open(path, "w") do io
        write(io, UInt8[0x93]); write(io, "NUMPY"); write(io, UInt8[1, 0])
        write(io, UInt16(length(hdr))); write(io, hdr); write(io, A)
    end
end

"Statistics of one solve: pinned area at each jump (filling criterion |ν−ν_k| ≤ tol), box-end cells."
function solve_stats(r, ef, tolpin)
    out = Dict{String,Float64}()
    for J in DS.jumps(ef; mingap=1e-9)
        out[@sprintf("pin_%.4f", J.ν)] = count(x -> abs(x - J.ν) <= tolpin, r.ν) / length(r.ν)
    end
    out["box_lo"] = count(x -> x <= ef.ν[1] + 1e-12, r.ν) / length(r.ν)
    out["box_hi"] = count(x -> x >= ef.ν[end] - 1e-12, r.ν) / length(r.ν)
    out
end

end # module
