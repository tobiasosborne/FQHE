# Black-box use of TrLocal's public periodic entry point.
using DelimitedFiles
include(joinpath(pwd(), "src/tr-local/tr-local.jl"))
using .TrLocal

nu = readdlm("runs/dis-screening/demo-synthetic/nu0.325/nu.csv", ',', Float64)
sxx = 0.05 .+ 0.20 .* abs.(nu .- 1/3)
sxy = -nu
field = ConductivityField(sxx, sxx, sxy, -sxy; Lx=1.0, Ly=1.0)
open("runs/xv-tr-local-b/tr_local_map.csv", "w") do io
    println(io, "route,sxx,sxy,syx,syy,rxx,rxy,ryx,ryy")
    for (formulation, scheme) in ((:primal,:sg), (:dual,:sg), (:primal,:central))
        result = solve_periodic(field; formulation, scheme)
        sigma = result.sigma_eff
        rho = inv(sigma)
        println(io, join(("$(formulation)_$(scheme)", sigma[1,1], sigma[1,2], sigma[2,1], sigma[2,2],
                          rho[1,1], rho[1,2], rho[2,1], rho[2,2]), ','))
    end
end
