# cl-gaps: sphere ED at the sample's thickness, with first-order LL-mixing expectation values.
#
# Uses node cl-ed-sphere's code (include of its module file, not edited). For every fraction and
# every layer width w (infinite square well, width in units of ℓ∞, the magnetic length of the
# target field) it diagonalises the th-gaps triplet sectors C (parent), H (one +e/D defect) and
# P (one −e/D defect) — th-gaps Eq. (thgaps-triplet) — and records:
#   E      ground energy of the sector, E_C(ℓ_F) of the sector, background −N²c0/2 included
#   b      = c·E,  c = √(Fν/N)   (th-gaps Eq. (thgaps-units)/(thgaps-background), fixed density)
#   d1     first-order LL-mixing expectation ⟨ψ|Σ D_m Π_m + Σ W_M P_M|ψ⟩ (units κE_C; κE_C is
#          independent of B, so the same number in every sector's units; see nodes/cl-gaps.md)
# Thickness at fixed physical width: the sector at flux F sees w_F = w·c(N,F) in its own ℓ_F
# (th-gaps step ⟨1⟩3: recompute form factors at the sector's actual field).
#
# usage: julia --project=. src/cl-gaps/run_ed.jl <outdir> <widths comma-separated> [fractions]
using Printf, Dates, LinearAlgebra
include(joinpath(@__DIR__, "..", "cl-ed-sphere", "cl-ed-sphere.jl")); using .ClEdSphere

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

"Planar first-order LL-mixing coefficients (zero width) from runs/xv-llmix-ed/planar-coefficients.csv."
function load_llmix(path = joinpath(ROOT, "runs", "xv-llmix-ed", "planar-coefficients.csv"))
    D = Dict{Int,Float64}(); T = Dict{Int,Vector{Tuple{Int,Int,Float64}}}()
    for line in Iterators.drop(eachline(path), 1)
        f = split(line, ',')
        kind, m, i, j, v = f[1], parse(Int, f[2]), parse(Int, f[3]), parse(Int, f[4]), parse(Float64, f[5])
        kind == "pair" && i == 0 && j == 0 && (D[m] = v)
        kind == "triple" && push!(get!(T, m, Tuple{Int,Int,Float64}[]), (i, j, v))
    end
    W = Dict{Int,Float64}(); degenerate = Int[]
    for (m, rows) in T
        length(rows) == 1 ? (W[m] = rows[1][3]) : push!(degenerate, m)   # one relative state ⇔ projector
    end
    D, W, sort(degenerate)
end

"Plane-mapped sphere perturbation: δV_L = D_{2l−L} (odd m only, polarised), V3_L at 2L = 2(3l−M)."
function llmix_sphere(twol::Int, D, W)
    dV = zeros(twol + 1)
    for L in 0:twol
        m = twol - L
        isodd(m) && haskey(D, m) && (dV[L+1] = D[m])
    end
    V3 = Dict{Int,Float64}()
    for (M, w) in W
        twoL = 3twol - 2M              # L = 3l − M  ⇒ 2L = 3·2l − 2M
        twoL ≥ 0 && (V3[twoL] = w)
    end
    dV, V3
end

# th-gaps triplets for each fraction: (role, N, F) with n_def checked
function triplets(st::FQHState, N0s)
    p = st.p; D = denominator(st.nu); S = st.S
    out = Tuple{Symbol,Int,Int,Int}[]   # role, N, F, N0
    for N0 in N0s
        F0 = D * N0 // p - S
        denominator(F0) == 1 || error("F0 not integer at N0=$N0 for ν=$(st.nu)")
        F0 = Int(F0)
        if p == 1
            push!(out, (:C, N0, F0, N0), (:H, N0, F0 + 1, N0), (:P, N0, F0 - 1, N0))
        else
            s = D - 2p      # +1 forward, −1 reverse
            push!(out, (:C, N0, F0, N0), (:H, N0 - s, F0 - 2s, N0), (:P, N0 + s, F0 + 2s, N0))
        end
    end
    for (role, N, F, _) in out
        ndef = p * (F + S) - D * N
        want = role == :C ? 0 : role == :H ? 1 : -1
        ndef == want || error("defect count $ndef ≠ $want for $role (N=$N, F=$F, ν=$(st.nu))")
    end
    out
end

const PLAN = Dict(
    "1/3" => (laughlin_state(3), 4:9),
    "2/5" => (state_for(2//5), [4, 6, 8, 10]),
    "3/7" => (state_for(3//7), [6, 9, 12]),
    "2/3" => (state_for(2//3), [6, 8, 10, 12, 14, 16]),
    "3/5" => (state_for(3//5), [6, 9, 12]),
    "4/7" => (state_for(4//7), [8, 12]),
)

function run(outdir, widths, fracs)
    mkdir!(outdir)
    D, W, degen = load_llmix()
    commit = strip(read(`git -C $ROOT rev-parse --short HEAD`, String))
    for fr in fracs
        st, N0s = PLAN[fr]
        ν = Float64(st.nu)
        trip = triplets(st, N0s)
        # 2/5 N0=4 has no H/P inside the plan's sizes needed? keep all; skip sectors that do not exist
        for w in widths
            path = joinpath(outdir, "ed_nu$(replace(fr, "/" => "_"))_w$(w).csv")
            open(path, "w") do io
                println(io, "# cl-gaps ED (src/cl-gaps/run_ed.jl), commit $commit, $(now())")
                println(io, "# code: cl-ed-sphere module (include), chord prescription, LLL, spin-polarised; state ν=$(st.nu) S=$(st.S) p=$(st.p) family=$(st.family)")
                println(io, "# profile: infinite square well, width w=$(w) ℓ∞ (sector width w_F = w·c, c = √(Fν/N)); w=0 → zero thickness")
                println(io, "# LL mixing: first-order expectation d1 = <Σ D_m Π_m + Σ W_M P_M> (κE_C), plane-mapped (V_L := D_{2l-L}, V3 at L = 3l-M), zero-width coefficients runs/xv-llmix-ed/planar-coefficients.csv, M in $(sort(collect(keys(W)))) (degenerate M=$(degen) omitted)")
                println(io, "# columns: b = c·E (E_C(ℓ∞)), E sector energy (E_C(ℓ_F), background included)")
                println(io, "nu,w,role,N0,N,F,c,wF,L,E,b,d1,neutral_gap_sector,dim,seconds")
                for (role, N, F, N0) in trip
                    N ≤ F + 1 || continue
                    c = sqrt(F * ν / N)
                    wF = w * c
                    prof = w == 0 ? ZeroThickness() : SquareWell(wF)
                    t = @elapsed begin
                        V = pseudopotentials(F; n = 0, profile = prof)
                        prob = SphereProblem(N, F, V)
                        sp = sector_spectrum(prob; nev = role == :C ? 2 : 1, keepvecs = true)
                        ψ = sp.vectors[1]
                        dV, V3 = llmix_sphere(F, D, W)
                        p1 = SphereProblem(N, F, dV; V3 = V3)
                        H1 = hamiltonian(p1, min_twoLz(p1))
                        y = similar(ψ); mul!(y, H1, ψ)
                        d1 = dot(ψ, y) / dot(ψ, ψ) - p1.ebg
                    end
                    E = sp.energies[1]
                    gn = length(sp.energies) ≥ 2 ? sp.energies[2] - E : NaN
                    @printf(io, "%s,%g,%s,%d,%d,%d,%.12f,%.6f,%.1f,%.12f,%.12f,%.12f,%.12f,%d,%.1f\n",
                            fr, w, role, N0, N, F, c, wF, sp.L[1], E, c * E, d1, gn, sp.dim, t)
                    flush(io)
                    @printf("%s w=%g %s N=%d F=%d dim=%d %.1fs\n", fr, w, role, N, F, sp.dim, t); flush(stdout)
                end
            end
        end
    end
end
mkdir!(d) = isdir(d) || mkpath(d)

if abspath(PROGRAM_FILE) == @__FILE__
    outdir = ARGS[1]
    widths = parse.(Float64, split(ARGS[2], ','))
    fracs = length(ARGS) ≥ 3 ? split(ARGS[3], ',') : ["1/3", "2/5", "3/7", "2/3", "3/5", "4/7"]
    run(outdir, widths, String.(fracs))
end
