# tr-kubo: square tight-binding lattice with Peierls phases, flux maps and disorder.
#
# Units (node-internal, stated in nodes/tr-kubo.md): lattice constant a = 1, hopping t = 1, ħ = 1.
# Energies in t, lengths in a, velocities in t a/ħ. Conductivities are returned in units of e²/h.
#
# Sign conventions (dictionary.tex): field B ẑ with B > 0 along +z; particle charge q = qsign·e
# (electrons: qsign = -1). Flux per plaquette φ = B a²/Φ0 with Φ0 = h/e > 0, signed (+ along +z).
# The amplitude for c†_i c_j is -t exp(iθ_ij), θ_ij = (q/ħ)∫_j^i A·dl, so the counter-clockwise
# (seen from +z) product of phases around a plaquette is exp(i 2π qsign φ).
#
# Site (x,y), 1 ≤ x ≤ Lx, 1 ≤ y ≤ Ly, index i = x + (y-1)Lx.
# θx[x,y]: phase of hop (x,y) → (x+1,y)  [H[(x+1,y),(x,y)] = -t e^{iθx}];
# θy[x,y]: phase of hop (x,y) → (x,y+1).  Plaquette (x,y) has corners (x,y),(x+1,y),(x+1,y+1),(x,y+1);
# its circulation θx[x,y] + θy[x+1,y] - θx[x,y+1] - θy[x,y] = 2π qsign φ[x,y]  (mod 2π).

using SparseArrays, LinearAlgebra, FFTW, Random

struct Lattice
    Lx::Int
    Ly::Int
    px::Bool          # periodic in x
    py::Bool          # periodic in y
    t::Float64
    θx::Matrix{Float64}
    θy::Matrix{Float64}
    V::Matrix{Float64}
    twist::NTuple{2,Float64}   # extra boundary twist phases (θ1 on seam x-bonds, θ2 on seam y-bonds)
end

nsites(L::Lattice) = L.Lx * L.Ly
idx(L::Lattice, x, y) = x + (y - 1) * L.Lx

"""
    plaquette_circulation(L) -> Matrix

Counter-clockwise phase circulation of every plaquette (mod 2π, in (-π, π]), including twists.
For a periodic direction the seam plaquettes are included; for an open direction they are absent.
"""
function plaquette_circulation(L::Lattice)
    nx = L.px ? L.Lx : L.Lx - 1
    ny = L.py ? L.Ly : L.Ly - 1
    c = zeros(nx, ny)
    for y in 1:ny, x in 1:nx
        x1 = x == L.Lx ? 1 : x + 1
        y1 = y == L.Ly ? 1 : y + 1
        s = L.θx[x, y] + L.θy[x1, y] - L.θx[x, y1] - L.θy[x, y]
        c[x, y] = mod(s + π, 2π) - π
    end
    c
end

wrap(a) = mod(a + π, 2π) - π

"""
    phases_torus(φ, qsign) -> (θx, θy)

Link phases on an Lx×Ly torus realising the plaquette flux map φ (units Φ0, signed along +z).
Requires Σφ to be an integer (flux quantisation on the torus). Uniform part: Landau gauge with a
seam; zero-mean fluctuating part: lattice Coulomb gauge θ = curl χ with Δχ = 2π qsign δφ (FFT).
"""
function phases_torus(φ::AbstractMatrix, qsign::Real)
    Lx, Ly = size(φ)
    F = sum(φ)
    abs(F - round(F)) < 1e-8 || error("total flux $F is not an integer on the torus")
    φbar = F / (Lx * Ly)
    θx = zeros(Lx, Ly); θy = zeros(Lx, Ly)
    for y in 1:Ly, x in 1:Lx
        θy[x, y] = 2π * qsign * φbar * (x - 1)
    end
    for y in 1:Ly
        θx[Lx, y] = -2π * qsign * φbar * Lx * (y - 1)
    end
    δφ = φ .- φbar
    if maximum(abs, δφ) > 0
        # Δχ[x,y] = χ[x+1,y]+χ[x-1,y]+χ[x,y+1]+χ[x,y-1]-4χ[x,y] = 2π qsign δφ[x,y]
        ρ = fft(2π * qsign .* δφ)
        χk = similar(ρ)
        for ky in 0:Ly-1, kx in 0:Lx-1
            λ = 2cos(2π * kx / Lx) + 2cos(2π * ky / Ly) - 4
            χk[kx+1, ky+1] = (kx == 0 && ky == 0) ? 0 : ρ[kx+1, ky+1] / λ
        end
        χ = real(ifft(χk))
        for y in 1:Ly, x in 1:Lx
            ym = y == 1 ? Ly : y - 1
            xm = x == 1 ? Lx : x - 1
            θx[x, y] += χ[x, ym] - χ[x, y]
            θy[x, y] += χ[x, y] - χ[xm, y]
        end
    end
    θx, θy
end

"""
    phases_openx(φ, qsign) -> (θx, θy)

Link phases for a lattice open in x (any y boundary): θx = 0, θy[x,y] = 2π qsign Σ_{x'<x} φ[x',y].
φ is (Lx-1)×Ly (periodic y) or (Lx-1)×(Ly-1) (open y). Returned arrays are Lx×Ly.
"""
function phases_openx(φ::AbstractMatrix, qsign::Real, Lx::Int, Ly::Int)
    θx = zeros(Lx, Ly); θy = zeros(Lx, Ly)
    ny = size(φ, 2)
    for y in 1:ny, x in 2:Lx
        θy[x, y] = θy[x-1, y] + 2π * qsign * φ[x-1, y]
    end
    θx, θy
end

"""
    torus(Lx, Ly; φ, V=0, qsign=-1, t=1, twist=(0,0))

Periodic Lx×Ly lattice. `φ` is a number (uniform flux per plaquette; φ Lx Ly must be an integer) or
an Lx×Ly flux map. `V` a number or Lx×Ly onsite potential (energy units t).
"""
function torus(Lx, Ly; φ, V = 0.0, qsign = -1, t = 1.0, twist = (0.0, 0.0))
    φm = φ isa Number ? fill(float(φ), Lx, Ly) : float.(φ)
    θx, θy = phases_torus(φm, qsign)
    Vm = V isa Number ? fill(float(V), Lx, Ly) : float.(V)
    Lattice(Lx, Ly, true, true, t, θx, θy, Vm, (float(twist[1]), float(twist[2])))
end

"""Open-in-x lattice (strip/cylinder or open square); used for transfer matrices and Chern markers."""
function openx(Lx, Ly; φ, V = 0.0, qsign = -1, t = 1.0, py = true)
    ny = py ? Ly : Ly - 1
    φm = φ isa Number ? fill(float(φ), Lx - 1, ny) : float.(φ)
    θx, θy = phases_openx(φm, qsign, Lx, Ly)
    Vm = V isa Number ? fill(float(V), Lx, Ly) : float.(V)
    Lattice(Lx, Ly, false, py, t, θx, θy, Vm, (0.0, 0.0))
end

"""
    hamiltonian(L) -> (H, vx, vy)

Sparse Hermitian H and velocity operators v_α = i[H, r_α] (ħ = 1), with bond displacements
(minimal image across seams), so the v_α are well defined on the torus.
"""
function hamiltonian(L::Lattice)
    N = nsites(L)
    I = Int[]; J = Int[]; Hv = ComplexF64[]; Dx = Float64[]; Dy = Float64[]
    function bond!(i, j, amp, dx, dy)   # H[i,j] = amp (hop j → i), displacement r_i - r_j = (dx,dy)
        push!(I, i); push!(J, j); push!(Hv, amp); push!(Dx, dx); push!(Dy, dy)
        push!(I, j); push!(J, i); push!(Hv, conj(amp)); push!(Dx, -dx); push!(Dy, -dy)
    end
    for y in 1:L.Ly, x in 1:L.Lx
        j = idx(L, x, y)
        if x < L.Lx || L.px
            x1 = x == L.Lx ? 1 : x + 1
            ph = L.θx[x, y] + (x == L.Lx ? L.twist[1] : 0.0)
            bond!(idx(L, x1, y), j, -L.t * cis(ph), 1.0, 0.0)
        end
        if y < L.Ly || L.py
            y1 = y == L.Ly ? 1 : y + 1
            ph = L.θy[x, y] + (y == L.Ly ? L.twist[2] : 0.0)
            bond!(idx(L, x, y1), j, -L.t * cis(ph), 0.0, 1.0)
        end
    end
    Hhop = sparse(I, J, Hv, N, N)
    # v_α[i,j] = i (r_j - r_i)_α H[i,j] = -i (r_i - r_j)_α H[i,j]
    vx = sparse(I, J, -im .* Dx .* Hv, N, N)
    vy = sparse(I, J, -im .* Dy .* Hv, N, N)
    H = Hhop + spdiagm(0 => ComplexF64.(vec(L.V)))
    H, vx, vy
end

# ---------------------------------------------------------------- disorder maps

"""Uncorrelated onsite disorder, uniform in [-W/2, W/2] (variance W²/12)."""
white_box(rng, Lx, Ly, W) = W .* (rand(rng, Lx, Ly) .- 0.5)

"""
    gaussian_correlated(rng, Lx, Ly, σV, ξ)

Gaussian random field on the periodic Lx×Ly lattice with ⟨V⟩ = 0, ⟨V²⟩ = σV² and correlation
⟨V(r)V(r')⟩ = σV² exp(-|r-r'|²/(2ξ²)) (ξ in units of a; generated in Fourier space, then the
sample variance is normalised to σV² exactly).
"""
function gaussian_correlated(rng, Lx, Ly, σV, ξ)
    w = randn(rng, Lx, Ly)
    if ξ <= 0
        v = w
    else
        S = [exp(-0.25 * ξ^2 * ((2π * min(kx, Lx - kx) / Lx)^2 + (2π * min(ky, Ly - ky) / Ly)^2))
             for kx in 0:Lx-1, ky in 0:Ly-1]       # sqrt of the power spectrum ∝ e^{-ξ²k²/2}
        v = real(ifft(fft(w) .* S))
    end
    v .-= sum(v) / length(v)
    v .* (σV / sqrt(sum(abs2, v) / length(v)))
end

"""Read a .npy file holding a 2D little-endian Float64/Float32 array (C or Fortran order)."""
function read_npy(path)
    open(path) do io
        magic = read(io, 6)
        magic == UInt8[0x93, 'N', 'U', 'M', 'P', 'Y'] || error("not a .npy file: $path")
        major = read(io, UInt8); read(io, UInt8)
        hlen = major == 1 ? Int(read(io, UInt16)) : Int(read(io, UInt32))
        hdr = String(read(io, hlen))
        descr = match(r"'descr':\s*'([^']*)'", hdr)[1]
        fortran = occursin("'fortran_order': True", hdr)
        shp = Tuple(parse.(Int, filter(!isempty, strip.(split(match(r"'shape':\s*\(([^)]*)\)", hdr)[1], ',')))))
        T = descr == "<f8" ? Float64 : descr == "<f4" ? Float32 : error("unsupported dtype $descr")
        data = Vector{T}(undef, prod(shp)); read!(io, data)
        if fortran
            reshape(Float64.(data), shp)
        else
            permutedims(reshape(Float64.(data), reverse(shp)), reverse(1:length(shp)))
        end
    end
end

"""
    read_map(path) -> Matrix

Read a 2D map: `.npy`, or a delimited text grid (comma or whitespace; lines starting with '#' skipped).
Element [i,j] of the returned matrix is row i, column j of the file. The caller states which axis is x.
"""
function read_map(path)
    endswith(path, ".npy") && return read_npy(path)
    rows = Vector{Vector{Float64}}()
    for ln in eachline(path)
        s = strip(ln)
        (isempty(s) || startswith(s, "#")) && continue
        f = split(s, occursin(',', s) ? ',' : r"\s+")
        v = tryparse.(Float64, strip.(f))
        any(isnothing, v) && continue      # header line
        push!(rows, Float64.(v))
    end
    reduce(vcat, permutedims.(rows))
end

"""
    resample_periodic(M, Lx, Ly) -> Matrix

Bilinear periodic resampling of a map M (covering one period of the box in both directions,
M[i,j] at ((i-1)/size1, (j-1)/size2) of the box) onto an Lx×Ly lattice covering the same box.
"""
function resample_periodic(M::AbstractMatrix, Lx, Ly)
    n1, n2 = size(M)
    out = zeros(Lx, Ly)
    for y in 1:Ly, x in 1:Lx
        u = (x - 1) / Lx * n1; w = (y - 1) / Ly * n2
        i0 = floor(Int, u); j0 = floor(Int, w); fu = u - i0; fw = w - j0
        i1 = mod(i0 + 1, n1) + 1; j1 = mod(j0 + 1, n2) + 1; i0 = mod(i0, n1) + 1; j0 = mod(j0, n2) + 1
        out[x, y] = (1 - fu) * (1 - fw) * M[i0, j0] + fu * (1 - fw) * M[i1, j0] +
                    (1 - fu) * fw * M[i0, j1] + fu * fw * M[i1, j1]
    end
    out
end

"""Clean continuum LL energies of the lattice model near the band bottom: -4t + 4πtφ(n+1/2)."""
continuum_LL(n, φ; t = 1.0) = -4t + 4π * t * abs(φ) * (n + 0.5)
