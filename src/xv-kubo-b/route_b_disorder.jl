# Reproduce the short-range IQHE draw in tr-kubo/scripts/iqhe.jl.
# Return little-endian Float64 in Julia's (x, y) column-major order.
using Random

L, seed = parse.(Int, ARGS[1:2])
width = parse(Float64, ARGS[3])
onsite = width .* (rand(MersenneTwister(seed), L, L) .- 0.5)
write(stdout, htol.(reinterpret(UInt64, vec(onsite))))
