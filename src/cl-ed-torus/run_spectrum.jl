# Production driver for cl-ed-torus: (K1,K2)-resolved low-lying spectra.
# usage: julia --project=. src/cl-ed-torus/run_spectrum.jl [--batch file] | <p> <q> <N> <LL n> <thickness: zero|sample:<id>> \
#            [aspect=1.0] [nev=4] [sectors=all|gs|line] [geometry=rect|hex]
# ν = p/q (filling of the partially filled LL), N_φ = q N / p.  Writes
# runs/cl-ed-torus/spectrum_<tag>.csv with a commented header (commit, parameters, units).
# Thickness 'sample:<id>': infinite square well of the sample's well_width_nm (data/samples/<id>/sheet.toml)
# at the field of total filling ν_tot (= p/q + 2n for LL n, spin-polarised partially filled level,
# both spins of lower LLs filled): w/ℓ_B = w·sqrt(2π n_e/ν_tot) (ℓ_B² = ν_tot/(2π n_e)).
using TOML, Printf, LinearAlgebra, SparseArrays
include(joinpath(@__DIR__, "cl-ed-torus.jl"))
using .ClEdTorus

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

function parse_kw(args)
    d = Dict{String,String}()
    for a in args
        k, v = split(a, "="; limit=2); d[k] = v
    end
    d
end

function main(args)
    p, q, N, n = parse.(Int, args[1:4])
    thick = args[5]
    kw = parse_kw(args[6:end])
    aspect = parse(Float64, get(kw, "aspect", "1.0"))
    nev = parse(Int, get(kw, "nev", "4"))
    which = get(kw, "sectors", "all")
    geom = get(kw, "geometry", "rect")
    (q*N) % p == 0 || error("N_φ = qN/p not integer")
    Nφ = q*N ÷ p
    T = geom == "hex" ? hex_torus(Nφ) : rect_torus(Nφ; aspect)
    if thick == "zero"
        F = q -> 1.0; width = 0.0; ξ = madelung_point(T); thname = "zero"
    elseif startswith(thick, "sample:")
        sid = split(thick, ":")[2]
        sh = TOML.parsefile(joinpath(ROOT, "data", "samples", sid, "sheet.toml"))
        # schema v1 (data/samples/SCHEMA.md): [inputs.electrons].n_per_cm2.value, [inputs.structure].well_width_nm.value
        val(x) = x isa AbstractDict ? x["value"] : x
        ne_cm2 = Float64(val(sh["inputs"]["electrons"]["n_per_cm2"]))
        wnm = Float64(val(sh["inputs"]["structure"]["well_width_nm"]))
        ne = ne_cm2*1e4                               # m^-2
        νtot = p/q + 2n
        width = wnm*1e-9*sqrt(2π*ne/νtot)           # in ℓ_B
        F = square_well_F(width)
        ξ = madelung_thick(T, z -> sin(π*z/width)^2, width)
        thname = "square_well(sample=$sid,w_nm=$wnm,n_cm2=$(ne_cm2),nu_tot=$(round(νtot, digits=4)))"
    else
        error("thickness must be zero or sample:<id>")
    end
    W = coulomb_W(n; F)
    I = interaction(T, W; madelung=ξ)
    P = TorusProblem(I, N)
    g = gcd(N, Nφ); qcm = Nφ ÷ g
    sectors = if which == "all"
        # inversion K → −K is a symmetry of the clean spectrum (two-fold rotation); compute one of each pair
        seen = Set{Tuple{Int,Int}}(); lst = Tuple{Int,Int}[]
        for K2 in 0:g-1, K1 in 0:g-1
            (K1, K2) in seen && continue
            push!(lst, (K1, K2)); push!(seen, (K1, K2)); push!(seen, (mod(-K1, g), mod(-K2, g)))
        end
        lst
    elseif which == "wedge"
        # square torus only: the spectrum has the D4 symmetry K → (K2,K1), (−K1,K2) (verified on every
        # complete square-torus run, nodes/cl-ed-torus.md); compute 0 ≤ K2 ≤ K1 ≤ ⌊g/2⌋
        (geom == "rect" && aspect == 1.0) || error("wedge needs a square torus")
        [(K1, K2) for K1 in 0:g÷2 for K2 in 0:K1]
    else
        [Tuple(parse.(Int, split(s, ":"))) for s in split(which, ",")]
    end
    commit = try readchomp(`git -C $ROOT rev-parse --short HEAD`) catch; "unknown" end
    tag = @sprintf("nu%d-%d_N%d_LL%d_%s_%s_a%.3f", p, q, N, n, thick == "zero" ? "w0" : replace(thick, ":" => "-"), geom, aspect)
    haskey(kw, "part") && (tag *= "_part" * kw["part"])
    out = joinpath(ROOT, "runs", "cl-ed-torus", "spectrum_$tag.csv")
    println("# $tag  N_φ=$Nφ g=$g c.m. degeneracy=$qcm ξ=$ξ width=$width sectors=$(length(sectors))"); flush(stdout)
    rows = String[]
    t0 = time()
    for (K1, K2) in sectors
        t1 = time()
        S = build_sector(T, N, K2, K1)
        D = sector_dim(S)
        D == 0 && continue
        H = sector_hamiltonian(P, S)
        E = sector_eigs(H; nev=min(nev, D), krylovdim=max(40, 3nev + 10))
        k = momentum_vector(T, g, K1, K2)
        for (i, e) in enumerate(E)
            push!(rows, @sprintf("%d/%d,%d,%d,%.6f,%.6f,%d,%s,%.6f,%d,%d,%.10f,%.10f,%d,%.12f,%.12f,%d,%d",
                p, q, N, Nφ, aspect, geom == "hex" ? 60.0 : 90.0, n, thick == "zero" ? "zero" : "square_well", width,
                K1, K2, k[1], k[2], i, e, e/N, qcm, D))
            # the inverse momentum has the same spectrum (two-fold rotation symmetry; checked in tests)
        end
        @printf("  K=(%d,%d) dim=%d nnz=%d E0/N=%.8f  %.1fs\n", K1, K2, D, nnz(H), E[1]/N, time() - t1); flush(stdout)
    end
    open(out, "w") do io
        println(io, "# cl-ed-torus spectrum; commit $commit; code src/cl-ed-torus/run_spectrum.jl; date $(Sys.time())")
        println(io, "# nu=$p/$q (partially filled LL, spin-polarised) N=$N N_phi=$Nφ LL=$n geometry=$geom aspect(L1/L2)=$aspect")
        println(io, "# thickness=$thname width_over_lB=$width madelung_xi=$ξ (E_C); energies include N*xi/2")
        println(io, "# units: energies in E_C=e^2/(4 pi eps eps0 l_B), momenta in 1/l_B; K1,K2 in 0..g-1, g=gcd(N,N_phi)=$g;")
        println(io, "# each level has an extra exact centre-of-mass degeneracy cm_deg=N_phi/g; sectors related by K->-K computed once (sectors=$which)")
        println(io, "nu,N,Nphi,aspect,angle_deg,LL,thickness,width_lB,K1,K2,kx,ky,level,energy,energy_per_N,cm_deg,sector_dim")
        foreach(r -> println(io, r), rows)
    end
    println("# wrote $out in $(round(time()-t0, digits=1)) s")
end

# batch mode: julia ... run_spectrum.jl --batch <file>  (one argument list per line, '#' comments)
if length(ARGS) >= 2 && ARGS[1] == "--batch"
    for line in eachline(ARGS[2])
        l = strip(line)
        (isempty(l) || startswith(l, "#")) && continue
        try
            main(split(l))
        catch err
            println("# FAILED: $l :: $err"); flush(stdout)
        end
    end
else
    main(ARGS)
end
