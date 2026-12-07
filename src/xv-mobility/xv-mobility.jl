# xv-mobility: direct (non-Born) zero-field τ_q, τ_t and mobility for the th-screening disorder model.
# Route (b): exact 2D partial waves per TF-screened scatterer + Boltzmann (partialwave.jl).
# Route (a): real-time Kubo by split-operator propagation in a realised configuration (propagate.jl).
# Born rates from my own implementation of th-screening sc:rates (born.jl).  Units: nm, meV, ps.
module XvMobility
using QuadGK, SpecialFunctions, TOML, FFTW, Random, LinearAlgebra
include("params.jl")
include("envelope.jl")
include("born.jl")
include("partialwave.jl")
include("radial.jl")
isfile(joinpath(@__DIR__, "propagate.jl")) && include("propagate.jl")
end
