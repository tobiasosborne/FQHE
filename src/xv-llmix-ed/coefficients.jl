include(joinpath(@__DIR__, "..", "th-llmixing", "th-llmixing.jl"))
using .LLMixing

function export_coefficients(destination)
    pair = pair_coefficients(0, 9; K=262144)
    open(destination, "w") do out
        println(out, "kind,m,i,j,value,tail_bound")
        for m in 0:9
            println(out, "pair,$m,0,0,", pair.total[m+1], ",", pair.particle_tail_bound[m+1])
        end
        for m in (3, 5, 6, 7, 8, 9)
            triple = three_body(0, m, 3; K=36).matrix
            tail = three_tail_bound(0, m, 36)
            _, vectors = LLMixing.spin_basis(m, 3)
            for i in axes(triple, 1), j in axes(triple, 2)
                println(out, "triple,$m,$(i-1),$(j-1),", triple[i,j], ",", tail)
            end
            for (i, vector) in enumerate(vectors), j in eachindex(vector)
                println(out, "basis,$m,$(i-1),$(j-1),", vector[j], ",0")
            end
        end
    end
end

export_coefficients(only(ARGS))
