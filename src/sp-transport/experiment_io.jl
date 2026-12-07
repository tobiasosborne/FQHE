using Dates, Printf, SHA

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "runs", "sp-transport")
mkpath(OUTDIR)

function git_short_head()
    try
        return strip(read(Cmd(`git rev-parse --short HEAD`; dir = ROOT), String))
    catch
        return "unknown"
    end
end

const BASE_HEAD = git_short_head()
const TIMESTAMP = Dates.format(now(), "yyyy-mm-ddTHH:MM:SS")

# Capture the node source tree, entry script and Julia environment once per invocation.
const ENTRY_SCRIPT = isempty(PROGRAM_FILE) ? nothing : abspath(PROGRAM_FILE)
const SOURCE_SNAPSHOT = let
    files = filter(f -> endswith(f, ".jl"), readdir(@__DIR__; join=true))
    !isnothing(ENTRY_SCRIPT) && isfile(ENTRY_SCRIPT) && push!(files, ENTRY_SCRIPT)
    append!(files, [joinpath(ROOT, "Project.toml"), joinpath(ROOT, "Manifest.toml")])
    [(relpath(file, ROOT), bytes2hex(open(sha256, file))) for file in sort(unique(files))]
end

function write_csv_with_header(path::String, meta::Vector{String}, cols::Vector{String}, rows)
    open(path, "w") do io
        println(io, "# node: sp-transport")
        if isnothing(ENTRY_SCRIPT)
            println(io, "# command: interactive/include invocation; exact caller unrecorded")
        else
            println(io, "# command: julia --project=. ", join([relpath(ENTRY_SCRIPT, ROOT); ARGS], " "))
        end
        println(io, "# base_head: $BASE_HEAD")
        println(io, "# Julia: $VERSION, threads: ", Threads.nthreads())
        for (file, digest) in SOURCE_SNAPSHOT
            println(io, "# snapshot_sha256: ", digest, "  ", file)
        end
        println(io, "# generated: $TIMESTAMP")
        for m in meta
            println(io, "# $m")
        end
        println(io, join(cols, ","))
        for r in rows
            println(io, join([x isa AbstractFloat ? @sprintf("%.8g", x) : string(x) for x in r], ","))
        end
    end
    println("Wrote $(relpath(path, ROOT)) ($(length(rows)) rows)")
end
