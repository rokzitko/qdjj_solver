# Lowest odd doublet at total hybridization 1.6 in gap units

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

DMRG: $E_{\mathrm{ref}}/\Delta=-4.1978493437709$ at $N=40$, $\chi_{\max}=192$. The estimated finite-bath energy error from Temple's inequality is at most 2.09e-12 in gap units. The empirical resolution including bath discretization is 1e-10. Extra digits are retained for subtraction.

The largest energy changes in gap units were 1.07e-11 on the last bath refinement, 3.37e-13 on the last bond refinement and 4.35e-14 between starting states.

The signed discrepancies $(E_{K,N}-E_{\mathrm{ref}})/\Delta$ include bath and QP truncation errors. Unresolved points: 0 of 110. A dagger marks values within the reference resolution; a dash marks points outside the grid. The colour map uses absolute discrepancies. White dots mark resolved negative values. White curves mark the levels indicated on the colour bars.

## Signed energy discrepancy in gap units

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

[Reference checks and resource usage](summary.json) · [Raw measurements](measurements.json)
