"""
TrKubo — node tr-kubo (Route B engine). Kubo conductivities of non-interacting fermions on a square
lattice in a magnetic field with scalar and magnetic disorder. See nodes/tr-kubo.md.
"""
module TrKubo
using LinearAlgebra, SparseArrays, Random, FFTW
include("lattice.jl")
include("ed.jl")
include("kpm.jl")
include("transfer.jl")
include("routeb.jl")
include("convert.jl")
include("io.jl")
end
