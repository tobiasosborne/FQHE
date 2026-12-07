# Prints the validation numbers quoted in nodes/tr-brute.md (light: 1-2 threads, a few minutes).
include(joinpath(@__DIR__, "tr-brute.jl"))
using .TrBrute, LinearAlgebra, Random, Printf
LinearAlgebra.BLAS.set_num_threads(1)
const TB = TrBrute
commit = try strip(read(`git rev-parse --short HEAD`, String)) catch; "unknown" end
println("# tr-brute checks, commit $commit (code src/tr-brute/checks.jl)")
setup(Nphi, N, V; kw...) = (t = Torus(Nphi); b = Basis(Nphi, N); (t, b, build_Hint(b, interaction_table(t, V; kw...)), build_hops(b)))
function main()

# 1. V1 zero modes
for (Nphi, N) in ((9,3),(12,4),(15,5),(10,3),(11,3),(13,4))
    t, b, Hint, hops = setup(Nphi, N, v1model(1.0); include_q0 = true)
    e = eigvals(Symmetric(Matrix(Hint)))
    nz = count(abs.(e) .< 1e-9)
    @printf("V1 model N=%d Nphi=%d: zero modes %d (pattern count %d), max|E_zero| %.1e, first nonzero %.5f\n", N, Nphi, nz, Nphi*binomial(Nphi-2N-1,N-1)÷N, maximum(abs.(e[1:nz])), e[nz+1])
end
# 2. single particle + disorder: individual C, sum, Kubo
t, b, Hint, hops = setup(6, 1, coulomb())
dis = white_noise(t, 0.2, MersenneTwister(11))
E, Ψ = twist_grid(t, b, Hint, hops, dis, 16, 16, 6)
Cs = [chern_fhs(b, Ψ, k:k)[1] for k in 1:6]
@printf("N=1 Nphi=6 W=0.2: single-state C = %s, sum = %.10f\n", string(round.(Cs, digits=8)), sum(Cs))
for k in 1:6
    @printf("   lowest %d: FHS %.6f  Kubo(32x32) %.6f  min gap above %.4f\n", k, chern_fhs(b, Ψ, 1:k)[1], kubo_chern(t, b, Hint, hops, dis, k, 32), k < 6 ? minimum(E[k+1,:,:] .- E[k,:,:]) : NaN)
end
# 3. nu=1/3 multiplets: V1 and Coulomb, clean and disordered, FHS and Kubo
for (V, lab) in ((v1model(1.0), "V1"), (coulomb(), "Coulomb"))
    for (N, Nphi) in ((3, 9), (4, 12))
        t, b, Hint, hops = setup(Nphi, N, V)
        for W in (0.0, 0.05, 0.1)
            dis = W * white_noise(t, 1.0, MersenneTwister(5))
            E, Ψ = twist_grid(t, b, Hint, hops, dis, 6, 6, 4; dense_max = 10^4)
            C6, md = chern_fhs(b, Ψ, 1:3); C3, _ = chern_fhs(b, Ψ, 1:3; step = 2)
            K = N == 3 ? kubo_chern(t, b, Hint, hops, dis, 3, 16) : NaN
            @printf("%s N=%d Nphi=%d W=%.2f: C(1-3) 6x6 %.8f 3x3 %.8f Kubo(16x16) %.5f mindet %.3f gap E4-E3 min %.5f width E3-E1 max %.2e\n",
                    lab, N, Nphi, W, C6, C3, K, md, minimum(E[4,:,:] .- E[3,:,:]), maximum(E[3,:,:] .- E[1,:,:]))
        end
    end
end
# 4. nu=2/5: 5-fold multiplet, C = 2
for (N, Nphi) in ((4, 10), (6, 15))
    t, b, Hint, hops = setup(Nphi, N, coulomb())
    for W in (0.0, 0.02, 0.05)
        dis = W * white_noise(t, 1.0, MersenneTwister(1))
        (N == 6 && W == 0) && continue    # exact 5-fold degeneracy: Lanczos unreliable, dense too costly here
        E, Ψ = twist_grid(t, b, Hint, hops, dis, 6, 6, 6; dense_max = 1000)
        C6, md = chern_fhs(b, Ψ, 1:5); C3, _ = chern_fhs(b, Ψ, 1:5; step = 2)
        @printf("2/5 N=%d Nphi=%d W=%.2f: C(1-5) 6x6 %.6f 3x3 %.6f mindet %.3f gap E6-E5 min %.5f width E5-E1 max %.2e\n",
                N, Nphi, W, C6, C3, md, minimum(E[6,:,:] .- E[5,:,:]), maximum(E[5,:,:] .- E[1,:,:]))
    end
end
# 5. Lanczos vs dense at N=5 (D=3003), one disordered realisation, one twist
t, b, Hint, hops = setup(15, 5, coulomb())
dis = 0.06 * white_noise(t, 1.0, MersenneTwister(1))
H = TwistedH(b, Hint, hops, onebody_matrix(t, dis, 1.1, 2.3))
eL, VL = TB.lowest_states(H, 16; dense_max = 0)
eD, VD = TB.lowest_states(H, 16; dense_max = 10^5)
@printf("Lanczos vs dense N=5 (16 states): max |ΔE| = %.2e, singular values of overlap (lowest 3) min = %.10f\n", maximum(abs.(eL .- eD)), minimum(svdvals(VD[:,1:3]' * VL[:,1:3])))
# 6. clean Coulomb 1/3 spectrum at theta=0 for cross-check with cl-ed-torus (no Madelung term)
for N in (4, 5)
    t, b, Hint, hops = setup(3N, N, coulomb())
    e = eigvals(Symmetric(Matrix(Hint)))[1:6]
    @printf("clean Coulomb N=%d Nphi=%d square torus, interaction energy without Madelung/self-image term: E1..E6 = %s\n", N, 3N, string(round.(e, digits=8)))
end
end
main()
