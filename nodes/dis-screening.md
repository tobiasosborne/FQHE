# dis-screening — nonlinear screening solver (Route A, stage 3 front end)

Status: **draft** (worker: Opus 5.5). Work in progress; sections below are filled as work proceeds.

## Statement

Given a disorder potential V_dis(r) in the electron plane (from a donor configuration or any grid),
the clean system's energy function μ(ν) (tabulated, with jumps = charge gaps at incompressible
fillings), a mean filling ν̄ and a temperature T, compute the minimiser ν(r) of the
Thomas–Fermi(–LDA) functional on a periodic grid, together with a convergence certificate.
