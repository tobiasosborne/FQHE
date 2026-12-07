# cl-gaps: composite-fermion (CF) counting check of the 3/7 branch (round-1 review, major 3).
#
# For each 3/7 parent sector (N0, F0) at width w: the lowest `nev` multiplets (sector 2L_z = 0, each
# multiplet once, L from ⟨L²⟩) and the CF single-exciton prediction for a forward three-Λ-level state
# at effective flux 2Q* = F − 2(N − 1): Λ level k has l_k = Q* + k; the lowest neutral band is one CF
# promoted from l_2 to l_3, L ∈ {1, …, 2Q* + 5}. For the H and P sectors the CF prediction of the
# ground-state L is l_2 (one hole) and l_3 (one extra CF) at that sector's own 2Q*.
# This checks quantum numbers only. It cannot distinguish the aliased conjugate descriptions of the same
# sector (the 3/5 reverse-flux state at (9,16) has the identical counting), so it does not establish
# the phase (th-gaps G1).
#
# usage: julia --project=. src/cl-gaps/branch_check.jl   → runs/cl-gaps/branch_3_7.csv
using Printf, Dates
include(joinpath(@__DIR__, "..", "cl-ed-sphere", "cl-ed-sphere.jl")); using .ClEdSphere
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

twoQstar(N, F) = F - 2(N - 1)
"Predicted lowest neutral band of the forward three-Λ-level state: L = 1 … l_2 + l_3 = 2Q* + 5."
cf_band(N, F) = 1:(twoQstar(N, F) + 5)

function main(; out = joinpath(ROOT, "runs", "cl-gaps", "branch_3_7.csv"), widths = (0.0, 5.5), nev = 14)
    ν = 3 / 7
    open(out, "w") do io
        println(io, "# cl-gaps 3/7 CF counting check (src/cl-gaps/branch_check.jl, $(now())); cl-ed-sphere module (include), chord prescription, LLL, polarised")
        println(io, "# per parent: lowest $nev multiplets in 2Lz=0 (each multiplet once), energies E_C(l_F) background included; band_pred = forward 3-Lambda-level single CF exciton L = 1..2Q*+5")
        println(io, "N0,F0,twoQstar,w,level,L,E,E_minus_E0")
        for w in widths, (N, F) in ((6, 9), (9, 16), (12, 23))
            c = sqrt(F * ν / N)
            prof = w == 0 ? ZeroThickness() : SquareWell(w * c)
            V = pseudopotentials(F; n = 0, profile = prof)
            sp = sector_spectrum(SphereProblem(N, F, V); nev = min(nev, 18))
            E0 = sp.energies[1]
            for k in eachindex(sp.energies)
                @printf(io, "%d,%d,%d,%g,%d,%.1f,%.12f,%.12f\n", N, F, twoQstar(N, F), w, k - 1, sp.L[k], sp.energies[k], sp.energies[k] - E0)
            end
            flush(io)
        end
    end
    out
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(main())
end
