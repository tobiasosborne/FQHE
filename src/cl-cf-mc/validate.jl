# Validation (reads ground-truth/, never feeds the pipeline): compare runs/cl-cf-mc results with the
# published CF Monte Carlo values transcribed in ground-truth/cf-mc.csv (Jain & Kamilla 1997 tables).
# Usage: julia --project=. src/cl-cf-mc/validate.jl   → runs/cl-cf-mc/validation.csv

using Printf
const ROOT = joinpath(@__DIR__, "..", "..")
const RUNS = joinpath(ROOT, "runs", "cl-cf-mc")

"Split a CSV line with double-quoted fields."
function csvsplit(line)
    out = String[]; buf = IOBuffer(); q = false
    for c in line
        if c == '"'
            q = !q
        elseif c == ',' && !q
            push!(out, String(take!(buf)))
        else
            write(buf, c)
        end
    end
    push!(out, String(take!(buf)))
    out
end

"Parse '-0.50034(4)' → (value, error); plain numbers get error NaN."
function parse_paren(s)
    m = match(r"^\s*(-?[0-9.]+)\((\d+)\)", s)
    if m === nothing
        v = tryparse(Float64, strip(s)); return (v === nothing ? NaN : v, NaN)
    end
    v = m.captures[1]; e = m.captures[2]
    dec = occursin('.', v) ? length(split(v, '.')[2]) : 0
    (parse(Float64, v), parse(Int, e) * 10.0^(-dec))
end

function load_mine()
    rows = Dict{Tuple{String,Int,String},Vector{Tuple{Float64,Float64}}}()
    for f in readdir(RUNS; join=true)
        (endswith(f, ".csv") && !(basename(f) in ("thermodynamic.csv", "validation.csv"))) || continue
        hdr = nothing
        for line in eachline(f)
            startswith(line, "#") && continue
            hdr === nothing && (hdr = split(line, ","); continue)
            v = split(line, ","); d = Dict(zip(hdr, v))
            d["interaction"] == "coulomb" || continue
            push!(get!(rows, (String(d["nu"]), parse(Int, d["N"]), String(d["observable"])), Tuple{Float64,Float64}[]),
                  (parse(Float64, d["value"]), parse(Float64, d["stat_err"])))
        end
    end
    rows
end

function load_thermo()
    rows = Dict{Tuple{String,String},Tuple{Float64,Float64}}()
    f = joinpath(RUNS, "thermodynamic.csv"); isfile(f) || return rows
    hdr = nothing
    for line in eachline(f)
        startswith(line, "#") && continue
        hdr === nothing && (hdr = split(line, ","); continue)
        d = Dict(zip(hdr, split(line, ",")))
        d["interaction"] == "coulomb" || continue
        rows[(String(d["nu"]), String(d["observable"]))] = (parse(Float64, d["value"]), parse(Float64, d["total_err"]))
    end
    rows
end

function main()
    mine = load_mine(); thermo = load_thermo()
    # quantity strings of ground-truth/cf-mc.csv, matched by prefix (current strings; older strings kept)
    qprefix = ["CF-wavefunction ground-state energy per particle" => "e_per_particle_gs",
               "CF charge gap, corrected" => "charge_gap_corrected",
               "CF raw finite-sphere gap" => "stretched_exciton_energy",
               "CF charge gap, uncorrected" => "stretched_exciton_energy",
               "CF gap (excitation energy at maximum separation" => "stretched_exciton_energy"]
    tprefix = ["thermodynamic-limit ground-state energy per particle (CF MC)" => "e_per_particle_gs_rescaled",
               "thermodynamic-limit charge gap (CF MC, corrected)" => "charge_gap_corrected"]
    lookup(pfx, q) = (i = findfirst(x -> startswith(q, x[1]), pfx); i === nothing ? nothing : pfx[i][2])
    out = open(joinpath(RUNS, "validation.csv"), "w")
    println(out, "# Comparison with ground-truth/cf-mc.csv (Jain & Kamilla 1997). z = (mine - ref)/sqrt(err_mine² + err_ref²); err_ref NaN = none quoted.")
    println(out, "# Rows containing the marker UNVERIFIED (ground-truth/README.md) are not validation targets: status=UNVERIFIED, z not computed.")
    println(out, "gt_id,status,nu,N,observable,ref,ref_err,mine,mine_err,z")
    for line in Iterators.drop(eachline(joinpath(ROOT, "ground-truth", "cf-mc.csv")), 1)
        f = csvsplit(line); length(f) < 6 && continue
        id, q, val, sys = f[1], f[2], f[3], f[6]
        verified = !occursin("UNVERIFIED", line)
        mν = match(r"nu=(\d+/\d+)", sys); mν === nothing && continue
        ν = mν.captures[1]
        (r, e) = parse_paren(val)
        mN = match(r"N=(\d+)", sys)
        obs = mN === nothing ? lookup(tprefix, q) : lookup(qprefix, q)
        obs === nothing && continue
        if mN !== nothing
            key = (ν, parse(Int, mN.captures[1]), obs)
            haskey(mine, key) || continue
            vs = mine[key]; w = [1 / x[2]^2 for x in vs]
            m = sum(w .* first.(vs)) / sum(w); me = 1 / sqrt(sum(w)); Ntxt = string(key[2])
        else
            haskey(thermo, (ν, obs)) || continue
            m, me = thermo[(ν, obs)]; Ntxt = "inf"
        end
        z = verified ? (m - r) / sqrt(me^2 + (isnan(e) ? 0.0 : e^2)) : NaN
        @printf(out, "%s,%s,%s,%s,%s,%.6f,%.6f,%.6f,%.6f,%.2f\n", id, verified ? "verified" : "UNVERIFIED",
                ν, Ntxt, obs, r, e, m, me, z)
    end
    close(out)
    print(read(joinpath(RUNS, "validation.csv"), String))
end

main()
