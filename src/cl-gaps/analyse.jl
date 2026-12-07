# cl-gaps: thermodynamic-limit table from the ED rows (zero width from cl-ed-sphere raw + own runs).
# usage: julia --project=. src/cl-gaps/analyse.jl   → runs/cl-gaps/thermo.csv
using Printf
include(joinpath(@__DIR__, "cl-gaps.jl")); using .ClGaps

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const RAW = joinpath(ROOT, "runs", "cl-ed-sphere", "raw")

# (p, S, D) per fraction (dictionary shifts; th-gaps triplet table)
const FRAC = Dict("1/3" => (1, 3, 3), "2/5" => (2, 4, 5), "3/7" => (3, 5, 7),
                  "2/3" => (2, 0, 3), "3/5" => (3, -1, 5), "4/7" => (4, -2, 7))
const RAWFILE = Dict("1/3" => "nu1_3_N3-10.csv", "2/5" => "nu2_5_N4-12.csv", "3/7" => "nu3_7_N5-13.csv",
                     "2/3" => "nu2_3_N4-18.csv")
const MIN_N0 = Dict("1/3" => 4, "2/5" => 4, "3/7" => 6, "2/3" => 6, "3/5" => 6, "4/7" => 8)

"All rows for fraction fr at width w: own ED runs, plus cl-ed-sphere raw at w = 0 (deduplicated by (role,N,F))."
function rows_for(fr, w; edir = joinpath(ROOT, "runs", "cl-gaps", "ed"), use_raw = true)
    p, S, D = FRAC[fr]
    rows = EDRow[]
    f = joinpath(edir, "ed_nu$(replace(fr, "/" => "_"))_w$(Float64(w)).csv")
    isfile(f) && append!(rows, read_ed(f))
    if w == 0 && use_raw && haskey(RAWFILE, fr)
        seen = Set((r.role, r.N, r.F) for r in rows)
        for r in read_cled_raw(joinpath(RAW, RAWFILE[fr]); p, S, D)
            (r.role, r.N, r.F) in seen || push!(rows, r)
        end
    end
    rows
end

function thermo(fr, w; nmax = typemax(Int), kw...)
    p, S, D = FRAC[fr]
    rows = rows_for(fr, w; kw...)
    sq = sequences(rows; p, S, D)
    g = filter(x -> MIN_N0[fr] ≤ x.N0 ≤ nmax, sq.gap)
    e = filter(x -> MIN_N0[fr] ≤ x.N0 ≤ nmax, sq.eps)
    xg = extrapolate([x.N0 for x in g], [x.δ for x in g])
    xe = extrapolate([x.N0 for x in e], [x.ε for x in e])
    g1 = filter(x -> isfinite(x.δ1), g); e1 = filter(x -> isfinite(x.ε1), e)
    xg1 = extrapolate([x.N0 for x in g1], [x.δ1 for x in g1])
    xe1 = extrapolate([x.N0 for x in e1], [x.ε1 for x in e1])
    (fr = fr, w = w, p = p, D = D, gap = xg, eps = xe, gap1 = xg1, eps1 = xe1, gseq = g, eseq = e)
end

altstr(x::ExtrapResult) = join(["$(k)=$(@sprintf("%.6f", v))" for (k, v) in x.alternatives], ";")

function main(; widths = [0.0, 2.5, 4.0, 5.5], out = joinpath(ROOT, "runs", "cl-gaps", "thermo.csv"))
    commit = strip(read(`git -C $ROOT rev-parse --short HEAD`, String))
    open(out, "w") do io
        println(io, "# cl-gaps thermodynamic-limit sphere-ED values (src/cl-gaps/analyse.jl, commit $commit)")
        println(io, "# Delta_c: th-gaps estimator, E_C(l_inf); eps: energy per particle with background, E_C(l_inf); w: square-well width / l_inf")
        println(io, "# *_1: first-order LL-mixing coefficient d/dkappa (units E_C), pair D_m (m<=9) + non-degenerate triples M=3,5,6,7,8 only (M>=9 omitted)")
        println(io, "# sigma = spread of the extrapolation-model set (src/cl-gaps/cl-gaps.jl extrapolate); not statistical")
        println(io, "nu,w,Delta_c,sigma_Delta_c,model_Delta_c,alternatives_Delta_c,sizes_Delta_c,Nmax_Delta_c,eps,sigma_eps,model_eps,sizes_eps,Nmax_eps,dDelta_c_dkappa,sigma_dDelta_c_dkappa,deps_dkappa,sigma_deps_dkappa,seq_N0,seq_Delta")
        for fr in ["1/3", "2/5", "3/7", "2/3", "3/5", "4/7"], w in widths
            t = thermo(fr, w)
            t.gap.npts == 0 && t.eps.npts == 0 && continue
            @printf(io, "%s,%g,%.6f,%.6f,%s,%s,%d,%d,%.6f,%.6f,%s,%d,%d,%.6f,%.6f,%.6f,%.6f,%s,%s\n",
                    fr, w, t.gap.value, t.gap.sigma, t.gap.model, altstr(t.gap), t.gap.npts, t.gap.Nmax,
                    t.eps.value, t.eps.sigma, t.eps.model, t.eps.npts, t.eps.Nmax,
                    t.gap1.value, t.gap1.sigma, t.eps1.value, t.eps1.sigma,
                    join([x.N0 for x in t.gseq], " "), join([@sprintf("%.6f", x.δ) for x in t.gseq], " "))
        end
    end
    out
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(main())
end
