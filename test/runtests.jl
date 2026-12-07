# Runs every node's test suite: julia --project=. test/runtests.jl
using Test
@testset "FQHE" begin
    for d in sort(readdir(@__DIR__))
        f = joinpath(@__DIR__, d, "runtests.jl")
        isfile(f) && @testset "$d" begin include(f) end
    end
end
