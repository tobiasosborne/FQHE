# Small spinful runs (Coulomb, LLL, zero thickness, E_Z = 0): lowest multiplets with L and S.
#   julia --project=. src/cl-ed-sphere/spinful_demo.jl  ->  runs/cl-ed-sphere/spinful_demo.csv
# ν = 1/3 at the polarised Laughlin flux 2Q = 3N − 3; ν = 2/3 at 2Q = 3N/2 − 1, the flux of the
# spin-singlet reverse-flux state (one Λ level per spin: N/2 = |2Q*| + 1, 2Q = 2(N−1) − (N/2 − 1)),
# which differs from the polarised 2/3 flux 3N/2 (S = 0). The S-resolution uses the S_z = 0 (or 1/2) sector.
include(joinpath(@__DIR__, "cl-ed-sphere.jl"))
using .ClEdSphere, Printf
commit = try readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`) catch; "unknown" end
out = joinpath(@__DIR__, "..", "..", "runs", "cl-ed-sphere", "spinful_demo.csv")
open(out, "w") do io
    println(io, "# cl-ed-sphere spinful demo, commit $commit; Coulomb LLL chord, zero thickness, E_Z = 0; energies E_C (sphere l_B), background included")
    println(io, "# flux_rule: '3N-3' (polarised Laughlin 1/3), '3N/2-1' (spin-singlet 2/3); sector Nup = ceil(N/2); L, S from <L^2>, <S^2>")
    println(io, "nu,N,twoQ,flux_rule,Nup,level,energy,L,S,dim")
    for (nu, rule, Ns, fq) in (("1/3", "3N-3", 3:6, N -> 3N - 3), ("2/3", "3N/2-1", (4, 6, 8), N -> 3N ÷ 2 - 1))
        for N in Ns
            tq = fq(N)
            V = pseudopotentials(tq)
            p = SphereProblem(N, tq, V; spinful = true)
            Nup = cld(N, 2)
            sp = sector_spectrum(p; nev = 6, Nup)
            for k in eachindex(sp.energies)
                println(io, join([nu, N, tq, rule, Nup, k - 1, @sprintf("%.10f", sp.energies[k]), sp.L[k], sp.S[k], sp.dim], ","))
            end
            println("ν=$nu N=$N 2Q=$tq: ground L=$(sp.L[1]) S=$(sp.S[1]); next L=$(sp.L[2]) S=$(sp.S[2]) gap $(sp.energies[2]-sp.energies[1])")
        end
    end
end
