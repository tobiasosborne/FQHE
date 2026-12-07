# Inputs (dis-donors potential grids, test donor configurations) and outputs (runs/dis-screening).

using TOML, Random, SHA

"Minimal reader for NumPy .npy (little-endian float64, C or Fortran order) as used by dis-donors."
function read_npy(path::AbstractString)
    open(path) do io
        magic = read(io, 6)
        magic == UInt8[0x93, UInt8('N'), UInt8('U'), UInt8('M'), UInt8('P'), UInt8('Y')] ||
            error("$path is not a .npy file")
        major = read(io, UInt8); _ = read(io, UInt8)
        hlen = major == 1 ? Int(ltoh(read(io, UInt16))) : Int(ltoh(read(io, UInt32)))
        hdr = String(read(io, hlen))
        occursin("'<f8'", hdr) || error("only little-endian float64 supported; header: $hdr")
        fortran = occursin("'fortran_order': True", hdr)
        shp = Tuple(parse.(Int, filter(!isempty, strip.(split(match(r"'shape':\s*\(([^)]*)\)", hdr)[1], ',')))))
        if fortran
            A = Array{Float64}(undef, shp...); read!(io, A); return ltoh.(A)
        else
            A = Array{Float64}(undef, reverse(shp)...); read!(io, A)
            return permutedims(ltoh.(A), length(shp):-1:1)
        end
    end
end

"""
    load_dis_donors(dir) -> (U_meV::Matrix, box_nm, sidecar::Dict)

Read a dis-donors realisation: `potential_bare_meV.npy` (axis 1 = x, axis 2 = y, periodic, q=0
removed; electron potential energy in meV) and `sidecar.toml` (box_nm, grid, …).
"""
function load_dis_donors(dir::AbstractString)
    sc = TOML.parsefile(joinpath(dir, "sidecar.toml"))
    U = read_npy(joinpath(dir, "potential_bare_meV.npy"))
    size(U, 1) == size(U, 2) == sc["grid"] || error("grid mismatch in $dir")
    U, Float64(sc["box_nm"]), sc
end

"""
    donor_potential(grid, R, d; formfactor) -> V

Electron potential energy (units E_C, lengths ℓ_B) of point donors of charge +e at in-plane
positions R (2×Nd, in ℓ_B) a distance d (ℓ_B) from the electron plane, in a homogeneous dielectric:
V(q) = −(2π/q) e^{−qd} Σ_j e^{−iq·R_j}, q = 0 removed (neutralising background). Exact Fourier sum
over the grid's wavevectors (no deposition error). TEST/DEVELOPMENT generator; production
potentials come from node dis-donors.
"""
function donor_potential(g::Grid, R::AbstractMatrix, d::Float64; formfactor=q -> 1.0)
    qx = 2π .* (0:g.Nx÷2) ./ g.Lx
    qy = 2π .* fftfreq(g.Ny, g.Ny) ./ g.Ly
    A = g.Lx * g.Ly
    Vq = zeros(ComplexF64, length(qx), length(qy))
    for (jb, b) in enumerate(qy), (ia, a) in enumerate(qx)
        q = sqrt(a^2 + b^2)
        q == 0 && continue
        s = zero(ComplexF64)
        @inbounds for j in axes(R, 2)
            s += cis(-(a * R[1, j] + b * R[2, j]))
        end
        Vq[ia, jb] = -(2π / q) * exp(-q * d) * formfactor(q) * s
    end
    # V(r_i) = (1/A) Σ_q V(q) e^{iq r_i};  irfft includes 1/N, so multiply by N/A
    irfft(Vq, g.Nx) .* (g.Nx * g.Ny / A)
end

"Poisson-random donor positions with sheet density nd (per ℓ_B²) in the box."
function random_donors(rng::AbstractRNG, g::Grid, nd::Float64)
    Nd = rand_poisson(rng, nd * g.Lx * g.Ly)
    vcat((rand(rng, Nd) .* g.Lx)', (rand(rng, Nd) .* g.Ly)')
end
function rand_poisson(rng, λ)
    # APPROXIMATION for λ > 500: rounded normal N(λ, λ) (not an exact Poisson draw; relative error
    # of the count distribution O(λ^{-1/2}) in shape). Kept unchanged so that the demo donor
    # configuration (seed 1) is reproducible. Exact inversion for λ ≤ 500.
    λ > 500 && return max(0, round(Int, λ + sqrt(λ) * randn(rng)))
    L = exp(-λ); k = 0; p = 1.0
    while true
        p *= rand(rng); p <= L && return k; k += 1
    end
end

gitcommit() = try strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String)) catch; "unknown" end

"""
    provenance() -> Dict

Verifiable provenance of the code that runs: repository HEAD, whether src/dis-screening differs
from HEAD (`git status --porcelain`), and the SHA-256 of every source file in src/dis-screening/.
Call once at the start of a run (HEAD can move during a long run in this shared checkout).
"""
function provenance()
    dir = @__DIR__
    files = sort(filter(f -> endswith(f, ".jl"), readdir(dir)))
    hashes = Dict(f => bytes2hex(open(SHA.sha256, joinpath(dir, f))) for f in files)
    st = try strip(read(`git -C $dir status --porcelain -- .`, String)) catch; "unknown" end
    Dict{String,Any}("git_head_at_start" => gitcommit(),
                     "src_dirty_vs_head" => st == "" ? "no" : "yes: " * replace(st, "\n" => "; "),
                     "src_sha256" => hashes)
end

"""
    write_case(dir, grid, r, meta::Dict)

Write a local filling map: `nu.csv` (row i ↔ x = (i−1)Δx, column j ↔ y = (j−1)Δy),
`screened_potential.csv` (u = ψ + V, energy units of `meta["energy_unit"]`), and `sidecar.toml`.
"""
function write_case(dir::AbstractString, g::Grid, r::ScreeningResult, meta::Dict)
    mkpath(dir)
    writemat(joinpath(dir, "nu.csv"), r.ν)
    writemat(joinpath(dir, "screened_potential.csv"), r.u)
    sc = Dict{String,Any}(
        "grid" => [g.Nx, g.Ny], "box" => [g.Lx, g.Ly],
        "layout" => "row i <-> x=(i-1)*Lx/Nx, column j <-> y=(j-1)*Ly/Ny; periodic",
        "mean_nu_achieved" => sum(r.ν) / length(r.ν),
        "lambda" => r.λ,
        "dist_bound_nu" => r.dist_bound,
        "dist_bound_note" => "bound on the l2 norm over cells of nu - nu_exact (>= sup-norm error): exact-arithmetic contraction argument + first-order floating-point MODEL (not an interval bound), valid inside the declared domain (nodes/dis-screening.md)",
        "tol_nu" => r.tol,
        "kkt_bound" => r.residual,
        "kkt_bound_note" => "MODELLED upper bound (evaluated directly at this nu and multiplier lambda: distance of lambda-psi-V to the subdifferential plus scalar-rounding, table-evaluation and FFT allowances) on the sup-norm KKT violation (coupled: Hartree updated; neutrality error separate: mean_nu_achieved); energy_unit",
        "kkt_update_diag" => r.residual_update,
        "kkt_update_diag_note" => "exact-arithmetic update identity max_i|e_i| WITHOUT rounding: a diagnostic, certifies nothing; energy_unit",
        "fixed_point_residual" => r.cert.fixed_point, "contraction_factor" => r.cert.kappa,
        "el_residual_strict_diag" => r.residual_strict, "el_residual_local_diag" => r.residual_local,
        "el_residual_local_dnu" => r.res_δν, "converged" => r.converged,
        "iterations" => r.iterations, "code" => "src/dis-screening/dis-screening.jl",
        "commit" => gitcommit())
    merge!(sc, meta)
    open(joinpath(dir, "sidecar.toml"), "w") do io
        TOML.print(io, sc; sorted=true)
    end
end

function writemat(path, A)
    open(path, "w") do io
        for i in axes(A, 1)
            println(io, join((string(round(A[i, j]; sigdigits=10)) for j in axes(A, 2)), ","))
        end
    end
end
