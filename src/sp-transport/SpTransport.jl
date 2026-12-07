"""
SpTransport — Prototype implementation for node `sp-transport`
(Non-Local Screened Multiscale Quantum-Classical Network, NL-SMQCN).

Submodules:
  - `SlotScreening`: exact 3D coplanar hole/slot image-charge Green's functions,
    finite-size quasiparticle gap renormalization, Haldane pseudopotential shifts,
    and self-consistent CSG strip-collapse solver.
  - `SaddleED`: exact LLL torus diagonalization of an interacting nu = 1/3
    single quasihole (N_phi = 3N + 1) in a smooth Harper saddle potential
    (Haldane V_1 and full Coulomb), plus Fertig-Halperin & DHM (2011) Eq. (1).
  - `NonLocalScreening`: 2D/1D FFT-ADMM non-local nonlinear finite-T electrostatic
    screening with regularized negative compressibility, overflow-safe cusps,
    self-consistent image-charge gap maps, remote-donor disorder, and saddle finder.
  - `DephasedNetwork`: periodic incoherent and multi-terminal Buettiker-dephased
    chiral saddle network (BD-CSN) across p in [0, 1], block coarse-graining,
    exact modular CF composition, and coherent Chalker-Coddington transfer matrix.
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
