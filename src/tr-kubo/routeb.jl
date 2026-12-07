# tr-kubo: Route-B driver — composite fermions (CF) in the disorder landscape, Halperin–Lee–Read (HLR)
# mean-field mapping (Phys. Rev. B 47, 7312 (1993)):
#   * effective field  B*(r) = B − 2s Φ0 n(r)          (HLR Eq. (2.11), with φ̃ = 2s flux quanta; s = 1 for
#                                                       the ν = p/(2p+1) sequence), Φ0 = h/e;
#   * CFs carry charge −e (same as electrons), density n(r) = n̄ + δn(r);
#   * electron resistivity  ρ = ρ_CF + ρ_CS,  (ρ_CS)_xy = −(ρ_CS)_yx = 2s h/e²  (HLR App. B, Eqs. (B9), (B11)).
# Modelled inputs (named hypotheses in nodes/tr-kubo.md): CF mass m_CF (HB1), residual scalar potential
# seen by CFs (HB2, default zero), non-interacting CFs in a static field (HB3: no gauge-field fluctuations
# beyond the static δB*), phase-coherent transport over the whole box with Fermi smearing only (HB4).

# Fundamental constants, SI (CODATA 2018, refs/codata-2018-constants, Table "adopted values";
# h, e, k_B exact; m_e measured).
const h_SI = 6.62607015e-34
const e_SI = 1.602176634e-19
const kB_SI = 1.380649e-23
const me_SI = 9.1093837015e-31
const ħ_SI = h_SI / 2π
const Φ0_SI = h_SI / e_SI

"""
    cf_lattice(δn, Lbox, n̄, B; s=1, a_target, Vres=nothing, m_cf)

Build the CF lattice problem. `δn` is a density-fluctuation map (m⁻², zero mean is enforced) on a
periodic square box of side `Lbox` (m); n̄ mean density (m⁻²); B the applied field (T, along +z).
Returns (lattice, info) where info holds a (m), t (J), the CF filling per site, the mean CF flux per
plaquette, and the flux-rounding correction (torus quantisation).
"""
function cf_lattice(δn::AbstractMatrix, Lbox, n̄, B; s = 1, a_target, Vres = nothing, m_cf)
    L = max(4, round(Int, Lbox / a_target))
    a = Lbox / L
    δnL = resample_periodic(δn, L, L)
    δnL .-= sum(δnL) / length(δnL)
    # CF flux per plaquette (units Φ0, signed along +z)
    φ = (B .- 2s * Φ0_SI .* (n̄ .+ δnL)) .* a^2 ./ Φ0_SI
    F = sum(φ); Fq = round(F)
    φ .+= (Fq - F) / L^2
    ΔBround = (Fq - F) / L^2 * Φ0_SI / a^2
    t = ħ_SI^2 / (2 * m_cf * me_SI * a^2)
    V = Vres === nothing ? 0.0 : resample_periodic(Vres, L, L) .* (1e-3 * e_SI / t)   # meV → t
    lat = torus(L, L; φ = φ, V = V, qsign = -1)
    info = (L = L, a = a, t_J = t, t_meV = t / (1e-3 * e_SI), nsite = n̄ * a^2,
            φmean = Fq / L^2, Bstar_mean = Fq / L^2 * Φ0_SI / a^2, ΔB_round = ΔBround,
            δφ_rms = sqrt(sum(abs2, φ .- Fq / L^2) / L^2))
    lat, info
end

"""
    chemical_potential(μdos, a, b, nsite, T) -> μ (lattice energy units)

Fix the chemical potential from the CF filling per site using the KPM DOS (bisection on
∫ρ(E) f(E) dE = nsite; T = 0 uses the exact integrated Chebyshev series).
"""
function chemical_potential(μdos, a, b, nsite, T)
    lo = b - a; hi = b + a
    if T == 0
        g(μ) = kpm_idos(μdos, a, b, [μ])[1] - nsite
    else
        Eg = range(b - 0.999a, b + 0.999a, length = 8000)
        ρ = kpm_dos(μdos, a, b, Eg); dE = step(Eg)
        g = μ -> sum(ρ .* fermi.(Eg, μ, T)) * dE - nsite
    end
    for _ in 1:80
        mid = (lo + hi) / 2
        g(mid) > 0 ? (hi = mid) : (lo = mid)
    end
    (lo + hi) / 2
end

"""
    routeb_point(δn, Lbox, n̄, B; s=1, m_cf, T_K, a_target, M, R, rng, Vres=nothing)

One field value. σ_CF,xy by KPM Kubo–Bastin at the CF chemical potential and temperature (Fermi
function); σ_CF,xx and σ_CF,yy by KPM Kubo–Greenwood at T = 0 on an energy grid, convolved with
-∂f/∂E (exact for non-interacting fermions); σ_yx = -σ_xy (HB5: the symmetric off-diagonal part
vanishes on average for statistically isotropic disorder). Inverts to ρ_CF and adds ρ_CS.
Returns a NamedTuple (σ in e²/h, ρ in h/e²).
"""
function routeb_point(δn, Lbox, n̄, B; s = 1, m_cf, T_K, a_target, M = 1024, R = 8,
                      rng = Random.default_rng(), Vres = nothing, block = M, nEgrid = 41)
    lat, info = cf_lattice(δn, Lbox, n̄, B; s = s, a_target = a_target, Vres = Vres, m_cf = m_cf)
    H, vx, vy = hamiltonian(lat)
    sc = kpm_scale(H)
    T = kB_SI * T_K / info.t_J
    μd, a, b = kpm_dos_moments(H, max(M, 512); R = R, rng = rng, scale = sc)
    μc = chemical_potential(μd, a, b, info.nsite, T)
    μm, _, _, N = kpm_bastin_moments(H, vx, vy, M; R = R, rng = rng, scale = sc, block = block)
    x, I = bastin_integrand(μm, a, N)
    σxy = real(bastin_sigma(x, I, a, b, [μc]; T = T)[1])
    if T > 0
        Eg = collect(range(μc - 12T, μc + 12T, length = nEgrid))
        w = @. 1 / (4T * cosh((Eg - μc) / (2T))^2); w ./= sum(w)
    else
        Eg = [μc]; w = [1.0]
    end
    σxx = sum(w .* kpm_sigma_xx_greenwood(H, vx, Eg, M; R = R, rng = rng, scale = sc))
    σyy = sum(w .* kpm_sigma_xx_greenwood(H, vy, Eg, M; R = R, rng = rng, scale = sc))
    S = [σxx σxy; -σxy σyy]
    ρcf = inv(S)
    ρe = ρcf .+ [0 2s; -2s 0]
    (B = B, Bstar = info.Bstar_mean, νe = n̄ * Φ0_SI / B, σcf = S, ρcf = ρcf, ρe = ρe, μ = μc,
     T_lattice = T, info = info)
end
