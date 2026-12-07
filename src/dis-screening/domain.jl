# Declared domain of validity of the solver and certificate (nodes/dis-screening.md, "Domain of
# validity"; advisor ruling 2026-12-07). Input outside the domain is REFUSED with an error whose message
# starts "outside the declared domain". Inside the domain the certificate/KKT bound are modelled to be
# valid under the rounding assumptions stated in the node file.
#
# Units: lengths in ℓ_B, energies in E_C, fillings dimensionless (the pipeline's units).

const DOMAIN = (
    ncells = (2, 2^24),            # N = Nx·Ny
    box = (1.0, 1e6),              # Lx, Ly  [ℓ_B]
    cell = (1e-2, 1e3),            # h_x = Lx/Nx, h_y = Ly/Ny  [ℓ_B]
    V_abs = 1e3,                   # max |V_i|  [E_C]
    nu_abs = 100.0,                # max |ν| of any table node
    x_abs = 1e3,                   # max |x_i| of a candidate / warm-start filling (ν0, certify_point)
    nu_range_min = 0.1,            # ν_max − ν_min of the table
    nubar_margin = 1e-6,           # ν̄ − ν_min and ν_max − ν̄ at least this
    mu_abs = 1e3,                  # max |μ| of any finite table entry  [E_C]
    jump = (1e-8, 100.0),          # every nonzero jump Δ_μ lies in this interval  [E_C]
    slope = (-100.0, 1e14),        # branch slopes dμ/dν  [E_C]; negative end is c = weak convexity
    Wmin_min = 1e-5,               # smallest nonzero-mode multiplier of the grid
    Wmax_max = 1e4,                # largest multiplier
    kappa_gap = 1e-8,              # (W_min − c)/(W_max − c) ≥ this, i.e. 1 − κ ≥ this
    tol = (1e-15, 1.0),            # requested distance bound
    kT = (1e-6, 0.5),              # kT/E_C for thermal_smooth (H5)
)

refuse(what) = error("outside the declared domain: " * what)

"""
    check_table_domain(ef)

Refuses a table outside DOMAIN: fillings, μ magnitude, jump sizes (0 or within `DOMAIN.jump`) and branch
slopes. (Non-negative jumps and finiteness are enforced already by the `EnergyFunction` constructor.)
"""
function check_table_domain(ef::EnergyFunction)
    D = DOMAIN
    all(abs.(ef.ν) .<= D.nu_abs) || refuse("table filling |ν| > $(D.nu_abs)")
    ef.ν[end] - ef.ν[1] >= D.nu_range_min || refuse("table range ν_max − ν_min = $(ef.ν[end] - ef.ν[1]) < $(D.nu_range_min)")
    for k in eachindex(ef.ν)
        for m in (ef.μL[k], ef.μR[k])
            isfinite(m) && abs(m) > D.mu_abs && refuse("|μ| = $(abs(m)) > $(D.mu_abs) E_C at ν = $(ef.ν[k])")
        end
    end
    for k in 2:length(ef.ν)-1
        J = ef.μR[k] - ef.μL[k]
        (J == 0 || D.jump[1] <= J <= D.jump[2]) ||
            refuse("jump Δ_μ = $J at ν = $(ef.ν[k]) outside {0} ∪ [$(D.jump[1]), $(D.jump[2])] E_C")
    end
    for k in 1:nseg(ef)
        s = slope(ef, k)
        D.slope[1] <= s <= D.slope[2] ||
            refuse("slope dμ/dν = $s on segment $k outside [$(D.slope[1]), $(D.slope[2])] E_C")
    end
    nothing
end

"Refuses a grid outside DOMAIN: number of cells, box lengths, cell sizes."
function check_grid_domain(g::Grid)
    D = DOMAIN
    N = g.Nx * g.Ny
    (g.Nx >= 1 && g.Ny >= 1 && D.ncells[1] <= N <= D.ncells[2]) ||
        refuse("grid $(g.Nx)×$(g.Ny): number of cells outside $(D.ncells)")
    for (L, n, nm) in ((g.Lx, g.Nx, "x"), (g.Ly, g.Ny, "y"))
        (isfinite(L) && D.box[1] <= L <= D.box[2]) || refuse("box length L$nm = $L outside $(D.box) ℓ_B")
        D.cell[1] <= L / n <= D.cell[2] || refuse("cell size h$nm = $(L / n) outside $(D.cell) ℓ_B")
    end
    nothing
end

"""
    check_problem_domain(g, V, ef, ν̄, Wmin, Wmax, c; tol)

Refuses a grid/field/table/filling/tolerance outside DOMAIN (see the node file for the physical
reading of every range). Called by `setup`, `solve_screening` and `certify_point`.
"""
function check_problem_domain(g::Grid, V::AbstractMatrix, ef::EnergyFunction, ν̄, Wmin, Wmax, c; tol=nothing)
    D = DOMAIN
    check_table_domain(ef)
    check_grid_domain(g)
    all(isfinite, V) || refuse("non-finite V")
    maximum(abs, V) <= D.V_abs || refuse("max |V| = $(maximum(abs, V)) > $(D.V_abs) E_C")
    if ν̄ !== nothing
        isfinite(ν̄) || refuse("ν̄ not finite")
        (ν̄ - ef.ν[1] >= D.nubar_margin && ef.ν[end] - ν̄ >= D.nubar_margin) ||
            refuse("ν̄ = $ν̄ closer than $(D.nubar_margin) to a table end ($(ef.ν[1]), $(ef.ν[end]))")
    end
    (Wmin >= D.Wmin_min && Wmax <= D.Wmax_max) ||
        refuse("kernel multipliers W_min = $Wmin, W_max = $Wmax outside [$(D.Wmin_min), $(D.Wmax_max)]")
    (Wmin - c) / (Wmax - c) >= D.kappa_gap ||
        refuse("(W_min − c)/(W_max − c) = $((Wmin - c) / (Wmax - c)) < $(D.kappa_gap): contraction too weak to certify")
    if tol !== nothing
        (isfinite(tol) && D.tol[1] <= tol <= D.tol[2]) || refuse("tol = $tol outside $(D.tol)")
    end
    nothing
end

"""
    check_candidate(g, x, name)

Refuses a candidate/warm-start filling `x` (`ν0` of `solve_screening`, `x` of `certify_point`) of the wrong
size, with a non-finite entry, or with |x_i| > DOMAIN.x_abs (the FFT, prox and certificate arithmetic
are modelled for magnitudes up to this; ±floatmax overflows them).
"""
function check_candidate(g::Grid, x::AbstractMatrix, name::AbstractString)
    size(x) == (g.Nx, g.Ny) || refuse("$name has size $(size(x)), expected $((g.Nx, g.Ny))")
    all(isfinite, x) || refuse("$name has a non-finite entry")
    m = maximum(abs, x)
    m <= DOMAIN.x_abs || refuse("max |$name| = $m > $(DOMAIN.x_abs)")
    nothing
end
