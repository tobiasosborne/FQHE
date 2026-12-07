"""
SpTransport — Prototype implementation for node `sp-transport`
(Non-Local Screened Multiscale Quantum-Classical Network, NL-SMQCN).

Independent model experiments:
  - SlotScreening: analytic hole and half-plane Green functions, numerical
    slot electrostatics, pair matrix elements, and a local strip-width model.
  - SaddleED: finite-torus spectra and clean one-hole projections. A separate
    quadrature evaluates the DHM activated saddle conductance.
  - NonLocalScreening: FFT-ADMM for a model functional at fixed gap maps.
  - DephasedNetwork: regular periodic/open networks, seam-probe comparisons,
    bulk tensor algebra and finite-strip transfer matrices.
"""
module SpTransport

include("slot_screening.jl")
include("saddle_ed.jl")
include("screening.jl")
include("network.jl")

using .SlotScreening
using .SaddleED
using .NonLocalScreening
using .DephasedNetwork

export SlotScreening, SaddleED, NonLocalScreening, DephasedNetwork

end # module
