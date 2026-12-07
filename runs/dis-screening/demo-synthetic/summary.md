# Summary of runs/dis-screening/demo-synthetic/stats.csv (SYNTHETIC energy function; demo only)

- solves: 81; converged: 81; iterations 420–2060
- certified distance bound (ℓ2 over cells, filling): max 9.99e-07; coupled KKT residual: max 2.06e-08 E_C
- fixed-field diagnostics: strict max 6.16e-04 E_C, local (δν=1e-12) max 1.72e-08 E_C

## Wrapping rows (4-neighbour periodic adjacency; diagnostic only, see th-spanning)

| criterion | param | ν_f | ν̄ with x-wrapping | ν̄ with y-wrapping |
|---|---|---|---|---|
| chemical | 0 | 0.3333 | 0.250, 0.275, 0.300, 0.325, 0.350 | 0.250, 0.275, 0.300, 0.325, 0.350 |
| chemical | 0 | 0.4 | 0.400, 0.425, 0.450, 0.475 | 0.375, 0.400, 0.425, 0.450, 0.475 |
| chemical | 0 | 0.6 | 0.550, 0.575, 0.600, 0.625 | 0.550, 0.575, 0.600, 0.625 |
| chemical | 0 | 0.6667 | 0.650, 0.675, 0.700, 0.725, 0.750, 0.775, 0.800 | 0.650, 0.675, 0.700, 0.725, 0.750, 0.775, 0.800 |
| chemical | 0 | 2 | 1.850, 1.875, 1.900, 1.925, 1.950, 1.975, 2.000, 2.025, 2.050, 2.075, 2.100, 2.125, 2.150, 2.175, 2.200, 2.225 | 1.850, 1.875, 1.900, 1.925, 1.950, 1.975, 2.000, 2.025, 2.050, 2.075, 2.100, 2.125, 2.150, 2.175, 2.200, 2.225, 2.250 |
| chemical | 3 | 2 | 2.000, 2.025, 2.050 | 1.975, 2.000, 2.025, 2.050, 2.075 |
| filling | 0.001 | 2 | 2.000, 2.025 | 1.975, 2.000, 2.025, 2.050, 2.075 |

Combinations (criterion, param, ν_f) not listed have no wrapping row.

## Absent jumps (present = false)

- ν_f = 1: no jump in the T=0 table at 48 of 81 ν̄ values (1.075 … 2.250)
- ν_f = 3: no jump in the T=0 table at 48 of 81 ν̄ values (1.075 … 2.250)

## Area fraction at selected ν̄ (chemical criterion, margin 3kT)

| ν̄ | B (T) | 0.3333 | 0.4 | 0.6 | 0.6667 | 1 | 2 | 3 |
|---|---|---|---|---|---|---|---|---|
| 0.300 | 13.79 | 0.096 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.325 | 12.73 | 0.240 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.400 | 10.34 | 0.006 | 0.186 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.600 | 6.89 | 0.000 | 0.000 | 0.125 | 0.034 | 0.000 | 0.000 | 0.000 |
| 0.675 | 6.13 | 0.000 | 0.000 | 0.028 | 0.125 | 0.000 | 0.000 | 0.000 |
| 1.000 | 4.14 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 1.900 | 2.18 | 0.000 | 0.000 | 0.000 | 0.000 | absent | 0.335 | absent |
| 2.000 | 2.07 | 0.000 | 0.000 | 0.000 | 0.000 | absent | 0.529 | absent |
| 2.100 | 1.97 | 0.000 | 0.000 | 0.000 | 0.000 | absent | 0.378 | absent |
