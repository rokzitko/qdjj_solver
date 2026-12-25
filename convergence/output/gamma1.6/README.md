# Lowest odd doublet at total hybridization 1.6 in gap units

**QP grids.** Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

DMRG: $E_{\mathrm{ref}}/\Delta=-4.1978493437709$ at $N=40$, $\chi_{\max}=192$. The estimated finite-bath energy error from Temple's inequality is at most 2.09e-12 in gap units. The empirical resolution including bath discretization is 1e-10. Extra digits are retained for subtraction.

For the two largest reference baths the largest energy changes in gap units were 1.07e-11 on refining the bath and 3.37e-13 on increasing the bond dimension. The largest spread between starting states at $N=24,32,40$ was 4.35e-14.

The signed discrepancies $(E_{K,N}-E_{\mathrm{ref}})/\Delta$ are the sum of [QP truncation](qp_error.md) and [bath discretization](bath_error.md) errors.

At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

A dash marks points outside the grid. White curves mark the levels indicated on the colour bars.

## QP truncation error at fixed bath size

The signed difference $(E_{K,N}-D_N)/\Delta$ uses the same bath for both solves. A dagger (†) marks values within the [finite-bath resolution](bath_error.md) for that column. The sign of such a difference is unresolved.

[Markdown table](qp_error.md) · [Full precision](qp_error.csv)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +9.70e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 |
| 2 | +2.35e-01 | +2.38e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 |
| 3 | +4.27e-02 | +4.03e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 |
| 4 | +4.36e-03 | +3.79e-03 | +3.86e-03 | +3.89e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 |
| 5 | +2.26e-04 | +1.85e-04 | +1.85e-04 | +1.89e-04 | +1.89e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 |
| 6 | +6.43e-06 | +5.21e-06 | +5.03e-06 | +5.22e-06 | +5.21e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 |
| 7 | +1.01e-07 | +8.83e-08 | +8.04e-08 | +8.53e-08 | +8.53e-08 | +8.50e-08 | +8.51e-08 | +8.51e-08 | +8.51e-08 | +8.51e-08 | +8.51e-08 | — | — | — |
| 8 | +8.73e-10 | +9.43e-10 | +7.95e-10 | +8.64e-10 | +8.70e-10 | +8.65e-10 | +8.65e-10 | +8.65e-10 | — | — | — | — | — | — |
| 9 | +3.92e-12 | +6.34e-12 | +4.95e-12 | +5.46e-12 | +5.66e-12 | +5.54e-12 | +5.04e-12 | — | — | — | — | — | — | — |

## Bath discretization error

The signed difference $(D_N-E_{\mathrm{ref}})/\Delta$ is independent of $K$. DMRG: $E_{\mathrm{ref}}/\Delta=-4.1978493437709$ at $N=40$, $\chi_{\max}=192$. A dagger (†) marks values within the empirical reference resolution of 1e-10. The last columns give the change with bond dimension, the largest spread between starting states, the numerical Temple bound on the DMRG energy error and the resolution used in the [QP table](qp_error.md). All energies are in gap units.

[Markdown table](bath_error.md) · [Full precision](bath_error.csv)

| $N$ | $\chi_{\max}$ | $D_N/\Delta$ | Bath error | Bond change | Seed spread | Temple bound | QP resolution |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 192 | -4.19479029848764 | +3.06e-03 | 0.00e+00 | 8.88e-16 | 6.83e-18 | 1.00e-12 |
| 8 | 192 | -4.19745337159394 | +3.96e-04 | 0.00e+00 | 5.33e-15 | 1.22e-15 | 1.00e-12 |
| 10 | 192 | -4.19809142836849 | -2.42e-04 | 7.99e-15 | 9.77e-15 | 5.18e-15 | 1.00e-12 |
| 12 | 192 | -4.19788318620693 | -3.38e-05 | 1.78e-14 | 2.04e-14 | 3.79e-15 | 1.00e-12 |
| 14 | 192 | -4.19783954285481 | +9.80e-06 | 0.00e+00 | 1.24e-14 | 1.55e-14 | 1.00e-12 |
| 16 | 192 | -4.19784667263954 | +2.67e-06 | 6.22e-15 | 1.15e-14 | 3.37e-14 | 1.00e-12 |
| 18 | 192 | -4.19784960269645 | -2.59e-07 | 1.24e-14 | 1.07e-14 | 1.29e-13 | 1.00e-12 |
| 20 | 192 | -4.19784950563970 | -1.62e-07 | 4.97e-14 | 2.22e-14 | 2.57e-13 | 1.31e-12 |
| 22 | 192 | -4.19784934538723 | -1.62e-09 | 8.70e-14 | 2.31e-14 | 4.00e-13 | 2.04e-12 |
| 24 | 192 | -4.19784933556044 | +8.21e-09 | 9.15e-14 | 1.24e-14 | 6.67e-13 | 3.09e-12 |
| 26 | 192 | -4.19784934292043 | +8.50e-10 | 1.32e-13 | 1.07e-14 | 7.03e-13 | 3.39e-12 |
| 28 | 192 | -4.19784934411526 | -3.44e-10 | 1.61e-13 | 1.95e-14 | 1.03e-12 | 4.84e-12 |
| 30 | 192 | -4.19784934384699 | -7.61e-11† | 1.83e-13 | 1.15e-14 | 1.18e-12 | 5.52e-12 |
| 32 | 192 | -4.19784934376019 | +1.07e-11† | 2.22e-13 | 1.78e-14 | 1.32e-12 | 6.25e-12 |

## Signed energy discrepancy in gap units

Unresolved discrepancies (†): 0 of 110. The colour map uses absolute discrepancies. White dots mark resolved negative values.

[Markdown table](error.md) · [Full precision](error.csv) · [Vector figure](error.svg)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +9.73e-01 | +9.81e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 |
| 2 | +2.38e-01 | +2.38e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 |
| 3 | +4.58e-02 | +4.07e-02 | +4.08e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 |
| 4 | +7.42e-03 | +4.19e-03 | +3.62e-03 | +3.86e-03 | +3.89e-03 | +3.89e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 |
| 5 | +3.28e-03 | +5.81e-04 | -5.68e-05 | +1.55e-04 | +1.98e-04 | +1.91e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 |
| 6 | +3.07e-03 | +4.01e-04 | -2.37e-04 | -2.86e-05 | +1.50e-05 | +7.87e-06 | +4.94e-06 | +5.04e-06 | +5.20e-06 | +5.21e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 |
| 7 | +3.06e-03 | +3.96e-04 | -2.42e-04 | -3.38e-05 | +9.89e-06 | +2.76e-06 | -1.74e-07 | -7.68e-08 | +8.35e-08 | +9.33e-08 | +8.59e-08 | — | — | — |
| 8 | +3.06e-03 | +3.96e-04 | -2.42e-04 | -3.38e-05 | +9.80e-06 | +2.67e-06 | -2.58e-07 | -1.61e-07 | — | — | — | — | — | — |
| 9 | +3.06e-03 | +3.96e-04 | -2.42e-04 | -3.38e-05 | +9.80e-06 | +2.67e-06 | -2.59e-07 | — | — | — | — | — | — | — |

![Absolute energy discrepancy versus cutoff and bath size](error.png)

## QP solve time in seconds

Wall times include basis construction and sparse assembly on one numerical thread. They exclude model construction and named observables. If the first solve took less than 0.1 s, the entry is the median of five solves.

[Markdown table](time.md) · [Full precision](time.csv) · [Vector figure](time.svg)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.00245 | 0.00279 | 0.00289 | 0.00316 | 0.00347 | 0.00373 | 0.00409 | 0.004 | 0.00365 | 0.00383 | 0.00356 | 0.00377 | 0.00402 | 0.00401 |
| 2 | 0.00492 | 0.00552 | 0.00515 | 0.00539 | 0.00607 | 0.00612 | 0.00615 | 0.00713 | 0.00712 | 0.00744 | 0.00781 | 0.00768 | 0.00711 | 0.00736 |
| 3 | 0.0061 | 0.00771 | 0.00786 | 0.0086 | 0.00972 | 0.0104 | 0.0131 | 0.02 | 0.0179 | 0.0199 | 0.023 | 0.0288 | 0.0305 | 0.0343 |
| 4 | 0.00685 | 0.0096 | 0.0107 | 0.0147 | 0.0201 | 0.0292 | 0.047 | 0.0808 | 0.105 | 0.151 | 0.226 | 0.338 | 0.375 | 0.457 |
| 5 | 0.00777 | 0.0122 | 0.018 | 0.0349 | 0.0674 | 0.128 | 0.269 | 0.517 | 1.29 | 2.17 | 3.43 | 3.05 | 5.4 | 6.62 |
| 6 | 0.00844 | 0.0159 | 0.0372 | 0.101 | 0.271 | 0.72 | 1.8 | 2.92 | 8.02 | 12.7 | 20.5 | 31.6 | 58.6 | 79 |
| 7 | 0.00901 | 0.0225 | 0.0719 | 0.263 | 0.966 | 2.9 | 6.77 | 16.7 | 38.3 | 70.3 | 119 | — | — | — |
| 8 | 0.00898 | 0.0296 | 0.136 | 0.662 | 2.62 | 9.22 | 28 | 72 | — | — | — | — | — | — |
| 9 | 0.00979 | 0.0372 | 0.22 | 1.4 | 6.84 | 28.8 | 91.7 | — | — | — | — | — | — | — |

![QP solve time versus cutoff and bath size](time.png)

[Reference checks and resource usage](summary.json) · [Original measurements](measurements.json) · [Additional DMRG measurements](bath_measurements.json)
