# tr-kubo: plain-text run output with a parameter header (runs/README.md).
gitcommit() = try strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String)) catch; "unknown" end

"""
    write_csv(path, header::Dict, cols::Vector{Pair{String,Vector}})

CSV with '#'-comment header lines: every key = value of `header`, plus commit, code path and date.
"""
function write_csv(path, header, cols)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "# node: tr-kubo; code: src/tr-kubo/ (", basename(PROGRAM_FILE), "); commit: ", gitcommit(),
                " (+ uncommitted working tree)")
        for k in sort(collect(keys(header)))
            println(io, "# ", k, " = ", header[k])
        end
        println(io, join(first.(cols), ","))
        n = length(last(cols[1]))
        for i in 1:n
            println(io, join((string(c[2][i]) for c in cols), ","))
        end
    end
    path
end
