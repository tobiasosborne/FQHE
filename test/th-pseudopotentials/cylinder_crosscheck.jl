module OtherCylinder
include("../../src/cl-dmrg/interaction.jl")
end
using SpecialFunctions: besselix, zeta

function cylinder_direct_crosscheck(Ly)
    interaction = OtherCylinder.CylInteraction(Ly; n=1, thickness=1.6)
    K(q) = projected_coulomb(q, 1, q -> square_well(1.6q))
    hopping = maximum(abs(cylinder_element(s,t,s+t,0,Ly,K) - OtherCylinder.Vts(interaction,t,s))
                      for t in 1:3, s in 0:4)
    direct = [cylinder_element(d,0,d,0,Ly,K; subtract=K) - OtherCylinder.Wreg(interaction,d)
              for d in (1,2,4,8)]
    (; hopping, direct)
end

# Independent absolute-energy routes: assemble the screened periodic Hamiltonian in
# momentum space, then compare to cl-dmrg with the real-space image conversion.
function filled_cylinder_crosscheck(Ly)
    interaction = OtherCylinder.CylInteraction(Ly)
    _, _, self = OtherCylinder.energy_constants(interaction)
    tmax = ceil(Int, 14Ly/(2π))  # beyond q_y=14 the LLL Gaussian is below 3e-43
    exchange = sum(OtherCylinder.Vts(interaction,t,0) for t in 1:tmax)
    dmrg = -exchange + self

    image_difference(r) = 1/r - sqrt(π/2)*besselix(0, r*r/4)
    K(q) = projected_coulomb(q)
    images = 512
    # The first omitted term is -1/(2r³), the next is -9/(8r⁵).
    shift = cylinder_energy_shift(Ly, 1, K, image_difference; images, harmonics=3) -
        zeta(3, images+1)/(2Ly^3)

    function periodic(μ)
        screened(q) = projected_coulomb(q; μ)
        hartree = sum(screened(j*Ly) for j in 1:3)/(2π)
        x(t) = cylinder_element(0,t,t,0,Ly,screened; atol=1e-14)
        cylinder_image_energy(Ly, μ) + hartree - x(0)/2 - sum(x, 1:tmax)
    end
    # Remove the leading linear regulator term; repeat at half the scale.
    e1, e2, e3 = periodic.((4e-7, 2e-7, 1e-7))
    (; dmrg, shift, converted=dmrg+shift, periodic=2*e3-e2, coarser=2*e2-e1)
end
