# analyze.jl — post-processing of runs/cl-dmrg/energies.csv (node cl-dmrg)
#   julia --project=. src/cl-dmrg/analyze.jl
# 1. per run label: extrapolation of E/N in the truncation error ε of the last two χ stages,
#    E(ε) = E_∞ + a ε (linear); error bar = |E_∞ − E(largest χ)| + convergence error of that stage.
# 2. per (ν, L, LL, thickness): μ → 0 from the μ pair (0.1, 0.05) assuming E(μ) = E_0 + b μ²
#    (H2; the true small-μ form has a μ² ln μ term, so the error bar is |E_0 − E(0.05)|).
# 3. correlation length from corr_<label>.csv: slope of ln|C| vs x over the local maxima of |C|
#    with |C| > 1e-10.
# Writes runs/cl-dmrg/summary.csv.

using CSV, DataFrames, Printf, Statistics
root = normpath(joinpath(@__DIR__, "..", ".."))
dir = joinpath(root, "runs", "cl-dmrg")
df = CSV.read(joinpath(dir, "energies.csv"), DataFrame; comment="#")
commit = try readchomp(`git -C $root rev-parse --short HEAD`) catch; "unknown" end

rows = []
for g in groupby(df, :label)
    g = sort(g, :maxdim)
    last = g[end, :]
    conv = abs(last.e_spread) / eval(Meta.parse(last.nu))
    if nrow(g) >= 2
        a, b = g[end-1, :], g[end, :]
        ε1, ε2 = a.truncerr, b.truncerr
        if abs(ε1 - ε2) > 1e-14
            slope = (b.E_per_N - a.E_per_N) / (ε2 - ε1)
            Einf = b.E_per_N - slope * ε2
        else
            Einf = b.E_per_N
        end
        err = abs(Einf - b.E_per_N) + conv + abs(b.E_per_N - a.E_per_N) * 0.0
    else
        Einf = last.E_per_N; err = NaN
    end
    push!(rows, (label=last.label, nu=last.nu, L=last.L, LL=last.LL, thickness=last.thickness, mu=last.mu,
                 chi=last.chi, truncerr=last.truncerr, E_lastchi=last.E_per_N, E_chi_inf=Einf, err=err,
                 S=last.S_center))
end
s = DataFrame(rows)

# μ → 0
mu0 = []
for g in groupby(s, [:nu, :L, :LL, :thickness])
    m1 = filter(r -> isapprox(r.mu, 0.1), g); m2 = filter(r -> isapprox(r.mu, 0.05), g)
    (nrow(m1) == 1 && nrow(m2) == 1) || continue
    E1, E2 = m1[1, :E_chi_inf], m2[1, :E_chi_inf]
    E0 = (4E2 - E1) / 3
    push!(mu0, (nu=g[1, :nu], L=g[1, :L], LL=g[1, :LL], thickness=g[1, :thickness], E_mu0=E0,
                err=abs(E0 - E2) + max(m1[1, :err], m2[1, :err])))
end

# correlation lengths
function corrlen(label, L)
    f = joinpath(dir, "corr_$(label).csv")
    isfile(f) || return NaN
    c = CSV.read(f, DataFrame; comment="#")
    x = c.x; y = abs.(c.C)
    idx = [i for i in 2:length(y)-1 if y[i] >= y[i-1] && y[i] >= y[i+1] && y[i] > 1e-10]
    length(idx) < 3 && return NaN
    X = x[idx]; Y = log.(y[idx])
    k = cov(X, Y) / var(X)
    return -1 / k
end
s.xi_density = [corrlen(r.label, r.L) for r in eachrow(s)]

open(joinpath(dir, "summary.csv"), "w") do io
    println(io, "# cl-dmrg summary (analyze.jl, commit $commit). E in E_C per electron (self-image convention). " *
                "E_chi_inf: linear extrapolation in truncation error of the last two chi stages; err includes the iteration-convergence error. " *
                "xi_density: decay length (l_B) of connected <dn dn> maxima on the left half. Rows 'mu->0' use E(mu)=E0+b mu^2 from mu=0.1,0.05.")
    CSV.write(io, s; append=true, writeheader=true)
    if !isempty(mu0)
        println(io, "# mu -> 0")
        CSV.write(io, DataFrame(mu0); append=true, writeheader=true)
    end
end
show(s; allrows=true, allcols=true); println()
isempty(mu0) || (show(DataFrame(mu0); allrows=true); println())
