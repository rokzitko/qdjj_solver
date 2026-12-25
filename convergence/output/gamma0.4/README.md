# Lowest odd doublet at total hybridization 0.4 in gap units

**QP grids.** Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

DMRG: $E_{\mathrm{ref}}/\Delta=-1.0885207095918$ at $N=40$, $\chi_{\max}=192$. The estimated finite-bath energy error from Temple's inequality is at most 3.03e-13 in gap units. The empirical resolution including bath discretization is 1e-10. Extra digits are retained for subtraction.

For the two largest reference baths the largest energy changes in gap units were 1.54e-13 on refining the bath and 2.51e-14 on increasing the bond dimension. The largest spread between starting states at $N=24,32,40$ was 9.33e-15.

The signed discrepancies $(E_{K,N}-E_{\mathrm{ref}})/\Delta$ are the sum of [QP truncation](qp_error.md) and [bath discretization](bath_error.md) errors.

At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

A dash marks points outside the grid. White curves mark the levels indicated on the colour bars.

## QP truncation error at fixed bath size

The signed difference $(E_{K,N}-D_N)/\Delta$ uses the same bath for both solves. A dagger (†) marks values within the [finite-bath resolution](bath_error.md) for that column. The sign of such a difference is unresolved.

[Markdown table](qp_error.md) · [Full precision](qp_error.csv)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +1.16e-01 | +1.19e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 |
| 2 | +1.06e-02 | +1.08e-02 | +1.10e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 |
| 3 | +5.37e-04 | +5.13e-04 | +5.29e-04 | +5.28e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 |
| 4 | +1.48e-05 | +1.29e-05 | +1.35e-05 | +1.36e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 |
| 5 | +2.15e-07 | +1.73e-07 | +1.79e-07 | +1.83e-07 | +1.81e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 |
| 6 | +1.78e-09 | +1.38e-09 | +1.39e-09 | +1.45e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 | +1.43e-09 |
| 7 | +8.18e-12 | +6.78e-12 | +6.33e-12 | +6.83e-12 | +6.76e-12 | +6.73e-12 | +6.75e-12 | +6.73e-12 | +6.73e-12 | +6.67e-12 | +6.73e-12 | — | — | — |
| 8 | +2.31e-14† | +1.95e-14† | +2.07e-14† | +1.55e-14† | +2.07e-14† | +9.55e-15† | +1.35e-14† | -5.11e-15† | — | — | — | — | — | — |
| 9 | +1.78e-15† | -2.66e-15† | +3.55e-15† | -4.44e-15† | +1.33e-15† | -1.09e-14† | -6.00e-15† | — | — | — | — | — | — | — |

## Bath discretization error

The signed difference $(D_N-E_{\mathrm{ref}})/\Delta$ is independent of $K$. DMRG: $E_{\mathrm{ref}}/\Delta=-1.0885207095918$ at $N=40$, $\chi_{\max}=192$. A dagger (†) marks values within the empirical reference resolution of 1e-10. The last columns give the change with bond dimension, the largest spread between starting states, the numerical Temple bound on the DMRG energy error and the resolution used in the [QP table](qp_error.md). All energies are in gap units.

[Markdown table](bath_error.md) · [Full precision](bath_error.csv)

| $N$ | $\chi_{\max}$ | $D_N/\Delta$ | Bath error | Bond change | Seed spread | Temple bound | QP resolution |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 192 | -1.08758364609980 | +9.37e-04 | 0.00e+00 | 1.11e-15 | 1.00e-18 | 1.00e-12 |
| 8 | 192 | -1.08875718990079 | -2.36e-04 | 2.22e-16 | 6.66e-16 | 1.32e-16 | 1.00e-12 |
| 10 | 192 | -1.08855440860888 | -3.37e-05 | 4.44e-16 | 3.77e-15 | 1.01e-15 | 1.00e-12 |
| 12 | 192 | -1.08851436768449 | +6.34e-06 | 2.22e-15 | 2.00e-15 | 1.07e-15 | 1.00e-12 |
| 14 | 192 | -1.08851955526466 | +1.15e-06 | 2.00e-15 | 1.33e-15 | 2.01e-15 | 1.00e-12 |
| 16 | 192 | -1.08852090426287 | -1.95e-07 | 3.33e-15 | 2.89e-15 | 4.95e-15 | 1.00e-12 |
| 18 | 192 | -1.08852074337836 | -3.38e-08 | 2.89e-15 | 3.11e-15 | 1.10e-14 | 1.00e-12 |
| 20 | 192 | -1.08852070384389 | +5.75e-09 | 1.78e-15 | 2.00e-15 | 1.68e-14 | 1.00e-12 |
| 22 | 192 | -1.08852070859078 | +1.00e-09 | 8.88e-16 | 2.66e-15 | 3.50e-14 | 1.00e-12 |
| 24 | 192 | -1.08852070975996 | -1.68e-10 | 3.11e-15 | 4.00e-15 | 6.03e-14 | 1.00e-12 |
| 26 | 192 | -1.08852070962158 | -2.98e-11† | 6.66e-15 | 2.29e-14 | 6.07e-14 | 1.00e-12 |
| 28 | 192 | -1.08852070958682 | +4.93e-12† | 2.66e-15 | 6.66e-15 | 6.08e-14 | 1.00e-12 |
| 30 | 192 | -1.08852070959088 | +8.72e-13† | 8.22e-15 | 1.55e-15 | 1.04e-13 | 1.00e-12 |
| 32 | 192 | -1.08852070959191 | -1.54e-13† | 1.53e-14 | 9.33e-15 | 2.03e-13 | 1.00e-12 |

## Signed energy discrepancy in gap units

Unresolved discrepancies (†): 1 of 110. The colour map uses absolute discrepancies. White dots mark resolved negative values.

[Markdown table](error.md) · [Full precision](error.csv) · [Vector figure](error.svg)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +1.17e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 | +1.18e-01 |
| 2 | +1.15e-02 | +1.06e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 | +1.09e-02 |
| 3 | +1.47e-03 | +2.76e-04 | +4.96e-04 | +5.34e-04 | +5.28e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 | +5.27e-04 |
| 4 | +9.52e-04 | -2.24e-04 | -2.02e-05 | +1.99e-05 | +1.47e-05 | +1.33e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 | +1.35e-05 |
| 5 | +9.37e-04 | -2.36e-04 | -3.35e-05 | +6.52e-06 | +1.34e-06 | -1.32e-08 | +1.48e-07 | +1.87e-07 | +1.83e-07 | +1.81e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 | +1.82e-07 |
| 6 | +9.37e-04 | -2.36e-04 | -3.37e-05 | +6.34e-06 | +1.16e-06 | -1.93e-07 | -3.24e-08 | +7.18e-09 | +2.43e-09 | +1.26e-09 | +1.40e-09 | +1.44e-09 | +1.43e-09 | +1.43e-09 |
| 7 | +9.37e-04 | -2.36e-04 | -3.37e-05 | +6.34e-06 | +1.15e-06 | -1.95e-07 | -3.38e-08 | +5.75e-09 | +1.01e-09 | -1.62e-10 | -2.31e-11† | — | — | — |
| 8 | +9.37e-04 | -2.36e-04 | -3.37e-05 | +6.34e-06 | +1.15e-06 | -1.95e-07 | -3.38e-08 | +5.75e-09 | — | — | — | — | — | — |
| 9 | +9.37e-04 | -2.36e-04 | -3.37e-05 | +6.34e-06 | +1.15e-06 | -1.95e-07 | -3.38e-08 | — | — | — | — | — | — | — |

![Absolute energy discrepancy versus cutoff and bath size](error.png)

## QP solve time in seconds

Wall times include basis construction and sparse assembly on one numerical thread. They exclude model construction and named observables. If the first solve took less than 0.1 s, the entry is the median of five solves.

[Markdown table](time.md) · [Full precision](time.csv) · [Vector figure](time.svg)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.00218 | 0.00236 | 0.00239 | 0.00228 | 0.00238 | 0.00242 | 0.00236 | 0.00255 | 0.00289 | 0.00277 | 0.00274 | 0.00307 | 0.00306 | 0.00308 |
| 2 | 0.00343 | 0.00345 | 0.00356 | 0.0039 | 0.00406 | 0.00415 | 0.00429 | 0.00444 | 0.0049 | 0.00488 | 0.00481 | 0.00481 | 0.00557 | 0.00536 |
| 3 | 0.00374 | 0.00436 | 0.00448 | 0.00499 | 0.00539 | 0.0065 | 0.00715 | 0.00917 | 0.0101 | 0.0118 | 0.0136 | 0.016 | 0.019 | 0.023 |
| 4 | 0.00409 | 0.00498 | 0.00613 | 0.00828 | 0.012 | 0.0176 | 0.0259 | 0.0385 | 0.0527 | 0.0774 | 0.106 | 0.146 | 0.197 | 0.277 |
| 5 | 0.00453 | 0.0067 | 0.0109 | 0.0214 | 0.041 | 0.0772 | 0.139 | 0.26 | 0.454 | 0.703 | 1.2 | 1.67 | 2.27 | 3.77 |
| 6 | 0.00493 | 0.00943 | 0.0224 | 0.059 | 0.151 | 0.358 | 0.82 | 1.53 | 3.08 | 5.89 | 10.1 | 16.7 | 25.7 | 41.9 |
| 7 | 0.00582 | 0.0137 | 0.0488 | 0.177 | 0.651 | 1.63 | 4.23 | 10.2 | 21.4 | 41.1 | 73.9 | — | — | — |
| 8 | 0.00572 | 0.0182 | 0.0885 | 0.431 | 1.86 | 6.06 | 18.2 | 45 | — | — | — | — | — | — |
| 9 | 0.00623 | 0.0225 | 0.147 | 0.936 | 4.74 | 19.4 | 59.9 | — | — | — | — | — | — | — |

![QP solve time versus cutoff and bath size](time.png)

[Reference checks and resource usage](summary.json) · [Original measurements](measurements.json) · [Additional DMRG measurements](bath_measurements.json)
