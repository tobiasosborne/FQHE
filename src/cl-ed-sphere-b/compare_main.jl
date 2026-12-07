# Comparison only: run the main implementation src/cl-ed-sphere/ (read-only
# for this node) for a subset of the cl-ed-sphere-b benchmark rows and write
# its numbers. Tracked copy of the original scratch script so the comparison
# regenerates from a fresh checkout:
#   bin/light -- env JULIA_NUM_THREADS=2 julia --project=. src/cl-ed-sphere-b/compare_main.jl
include(joinpath(@__DIR__, "..", "cl-ed-sphere", "cl-ed-sphere.jl"))
using .ClEdSphere
using Printf

# (kind, nu_num//nu_den label, N, twoQ) -- 30 of the 33 benchmark rows: all
# except the three nu=1/3 N=10 rows (dims 165821, 246448, 360002). The N=9
# charged rows (dims 30441, 65809) are included since the round-1 fix; the
# original subset stopped the charged rows at N=8 even though (9, 2Q=23)
# was inside its stated dim <= 48417 cap.
cases = Tuple{String,String,Int,Int}[]
for N in 4:9; push!(cases, ("main","1/3",N,3(N-1))); end
for N in 4:9
    push!(cases, ("quasihole","1/3",N,3(N-1)+1))
    push!(cases, ("quasiparticle","1/3",N,3(N-1)-1))
end
for (N,tq) in [(6,11),(8,16),(10,21)]; push!(cases, ("main","2/5",N,tq)); end
for (N,tq) in [(6,9),(8,12),(10,15)]; push!(cases, ("main","2/3",N,tq)); end
for N in 4:7; push!(cases, ("main","1/5",N,5(N-1))); end
for (N,tq) in [(6,9),(9,16)]; push!(cases, ("main","3/7",N,tq)); end

# shift check: main code's flux vs the twoQ used in cl-ed-sphere-b
println(stderr, "# shift check (nu, N, main flux, our twoQ):")
for (nu,Ns) in [(1//3,4:10),(2//5,[6,8,10]),(2//3,[6,8,10]),(1//5,4:7),(3//7,[6,9])]
    st = state_for(nu)
    for N in Ns
        println(stderr, "#   $nu N=$N S=$(st.S) main2Q=$(flux(st,N))")
    end
end

outpath = joinpath(@__DIR__, "..", "..", "runs", "cl-ed-sphere-b", "comparison_main.csv")
open(outpath, "w") do io
    println(io, "# cl-ed-sphere (Julia, main) vs cl-ed-sphere-b benchmark rows; energies E_C")
    println(io, "# main sector_spectrum energies include background -N^2/(2 sqrt(Q)); E0_int_main = E_main - Ebg")
    println(io, "# eps_main_unscaled = E_main/N (Fano/dictionary per-particle incl. bg).")
    println(io, "# NOTE: main ground_state().eps instead multiplies by density_rescale sqrt(nu*2Q/N) (Morf thermodynamic convention); not used here.")
    println(io, "# gap_main = E_main_2 - E_main_1: the dictionary neutral gap only on main (parent) rows; on quasihole/quasiparticle rows it is an in-sector excitation gap of a charged system.")
    println(io, "kind,nu,N,twoQ,dim_main,E0_int_main,eps_main_unscaled,L0_main,gap_main,E_main_1,E_main_2,E_main_3,E_main_4,E_main_5,L_main_1,L_main_2,L_main_3,L_main_4,L_main_5,max_abs_Vdiff_fermionic")
    # our pseudopotentials
    ourV = Dict{Tuple{Int,Int},Float64}()
    for line in readlines(joinpath(@__DIR__, "..", "..", "runs", "cl-ed-sphere-b", "pseudopotentials.csv"))
        (startswith(line,"#") || startswith(line,"twoQ") || isempty(strip(line))) && continue
        f = split(line,",")
        ourV[(parse(Int,f[1]), parse(Int,f[2]))] = parse(Float64,f[4])
    end
    for (kind,nu,N,tq) in cases
        V = pseudopotentials(tq)   # V[L+1], L=0..2Q (n=0)
        maxdiff = 0.0
        for ((tq2,L),v) in ourV
            tq2==tq || continue
            maxdiff = max(maxdiff, abs(V[L+1]-v))
        end
        p = SphereProblem(N, tq, V)
        sp = sector_spectrum(p; nev=5)
        Ebg = -N^2/(2*sqrt(tq/2))
        E0int = sp.energies[1] - Ebg
        gap = sp.energies[2]-sp.energies[1]
        fmt(x) = @sprintf("%.10f", x)
        println(io, join([kind,nu,N,tq,sp.dim,fmt(E0int),fmt(sp.energies[1]/N),sp.L[1],fmt(gap),
                          [fmt(e-Ebg) for e in sp.energies]..., sp.L..., @sprintf("%.3e",maxdiff)], ","))
        println(stderr, "done $kind $nu N=$N 2Q=$tq dim=$(sp.dim) E0int=$(fmt(E0int)) L0=$(sp.L[1]) maxVdiff=$(maxdiff)")
        flush(io)
    end
end
println(stderr, "wrote $outpath")
