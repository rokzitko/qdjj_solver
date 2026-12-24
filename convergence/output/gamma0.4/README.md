# Lowest odd doublet at total hybridization 0.4 in gap units

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

DMRG: $E_{\mathrm{ref}}/\Delta=-1.0885207095918$ at $N=40$, $\chi_{\max}=192$. The estimated finite-bath energy error from Temple's inequality is at most 3.03e-13 in gap units. The empirical resolution including bath discretization is 1e-10. Extra digits are retained for subtraction.

The largest energy changes in gap units were 1.54e-13 on the last bath refinement, 2.51e-14 on the last bond refinement and 9.33e-15 between starting states.

The signed discrepancies $(E_{K,N}-E_{\mathrm{ref}})/\Delta$ include bath and QP truncation errors. Unresolved points: 1 of 110. A dagger marks values within the reference resolution; a dash marks points outside the grid. The colour map uses absolute discrepancies. White dots mark resolved negative values. White curves mark the levels indicated on the colour bars.

## Signed energy discrepancy in gap units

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

[Reference checks and resource usage](summary.json) · [Raw measurements](measurements.json)
