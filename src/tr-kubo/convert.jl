# tr-kubo: conductivity ↔ resistivity (dictionary.tex, Transport). Units: σ in e²/h, ρ in h/e².
# Isotropic tensors: σ = [[σxx, σxy], [-σxy, σxx]], ρ = σ^{-1}:
#   ρxx = σxx/(σxx² + σxy²),  ρxy = -σxy/(σxx² + σxy²).
# The KPM/ED code returns σxx and σxy separately (σyy is not assumed equal to σxx unless stated);
# `rho_from_sigma` inverts the full 2×2 tensor when σyy and σyx are given.

function rho_from_sigma(σxx, σxy; σyy = σxx, σyx = -σxy)
    S = [σxx σxy; σyx σyy]
    R = inv(S)
    R[1, 1], R[1, 2], R[2, 2], R[2, 1]     # ρxx, ρxy, ρyy, ρyx
end

sigma_from_rho(ρxx, ρxy) = (ρxx / (ρxx^2 + ρxy^2), -ρxy / (ρxx^2 + ρxy^2))
