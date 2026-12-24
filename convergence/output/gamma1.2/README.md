# Lowest odd doublet at total hybridization 1.2 in gap units

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

DMRG: $E_{\mathrm{ref}}/\Delta=-3.1911956835448$ at $N=40$, $\chi_{\max}=192$. The estimated finite-bath energy error from Temple's inequality is at most 5.65e-13 in gap units. The empirical resolution including bath discretization is 1e-10. Extra digits are retained for subtraction.

The largest energy changes in gap units were 8.9e-12 on the last bath refinement, 1.21e-13 on the last bond refinement and 2.31e-14 between starting states.

The signed discrepancies $(E_{K,N}-E_{\mathrm{ref}})/\Delta$ include bath and QP truncation errors. Unresolved points: 0 of 110. A dagger marks values within the reference resolution; a dash marks points outside the grid. The colour map uses absolute discrepancies. White dots mark resolved negative values. White curves mark the levels indicated on the colour bars.

## Signed energy discrepancy in gap units

[Markdown table](error.md) · [Full precision](error.csv) · [Vector figure](error.svg)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +6.52e-01 | +6.59e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 |
| 2 | +1.38e-01 | +1.37e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 |
| 3 | +2.27e-02 | +1.88e-02 | +1.89e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 |
| 4 | +4.47e-03 | +1.45e-03 | +1.19e-03 | +1.39e-03 | +1.41e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 |
| 5 | +2.96e-03 | +1.39e-04 | -1.50e-04 | +3.93e-05 | +6.16e-05 | +5.40e-05 | +5.24e-05 | +5.27e-05 | +5.28e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 |
| 6 | +2.89e-03 | +8.87e-05 | -2.01e-04 | -1.25e-05 | +9.93e-06 | +2.37e-06 | +8.21e-07 | +1.06e-06 | +1.15e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 |
| 7 | +2.89e-03 | +8.76e-05 | -2.02e-04 | -1.37e-05 | +8.80e-06 | +1.25e-06 | -3.05e-07 | -6.41e-08 | +2.40e-08 | +1.89e-08 | +1.45e-08 | — | — | — |
| 8 | +2.89e-03 | +8.76e-05 | -2.02e-04 | -1.37e-05 | +8.79e-06 | +1.23e-06 | -3.19e-07 | -7.87e-08 | — | — | — | — | — | — |
| 9 | +2.89e-03 | +8.76e-05 | -2.02e-04 | -1.37e-05 | +8.79e-06 | +1.23e-06 | -3.19e-07 | — | — | — | — | — | — | — |

![Absolute energy discrepancy versus cutoff and bath size](error.png)

## QP solve time in seconds

Wall times include basis construction and sparse assembly on one numerical thread. They exclude model construction and named observables. If the first solve took less than 0.1 s, the entry is the median of five solves.

[Markdown table](time.md) · [Full precision](time.csv) · [Vector figure](time.svg)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.00267 | 0.00269 | 0.00321 | 0.00341 | 0.00305 | 0.00325 | 0.00372 | 0.00337 | 0.00332 | 0.0037 | 0.00344 | 0.00362 | 0.00365 | 0.00367 |
| 2 | 0.00444 | 0.00503 | 0.00522 | 0.00521 | 0.00533 | 0.00533 | 0.00556 | 0.0063 | 0.00612 | 0.00656 | 0.00651 | 0.00702 | 0.00677 | 0.00723 |
| 3 | 0.00554 | 0.00718 | 0.00691 | 0.00799 | 0.00837 | 0.00931 | 0.011 | 0.0145 | 0.0155 | 0.0184 | 0.0217 | 0.0287 | 0.0282 | 0.0314 |
| 4 | 0.00635 | 0.00841 | 0.00941 | 0.0126 | 0.0177 | 0.0259 | 0.0406 | 0.0634 | 0.0951 | 0.153 | 0.212 | 0.254 | 0.357 | 0.418 |
| 5 | 0.0066 | 0.0105 | 0.0165 | 0.0316 | 0.0591 | 0.113 | 0.218 | 0.424 | 1.13 | 1.24 | 2.24 | 2.55 | 4.59 | 6.8 |
| 6 | 0.00736 | 0.0148 | 0.0346 | 0.0879 | 0.234 | 0.561 | 1.3 | 2.63 | 6.03 | 9.45 | 16.2 | 24.6 | 40.9 | 69.1 |
| 7 | 0.00805 | 0.0207 | 0.0681 | 0.246 | 0.947 | 2.55 | 6.07 | 14.8 | 32.2 | 58.4 | 118 | — | — | — |
| 8 | 0.00781 | 0.0256 | 0.124 | 0.625 | 2.16 | 8.39 | 24.6 | 63.2 | — | — | — | — | — | — |
| 9 | 0.00815 | 0.0319 | 0.202 | 1.39 | 6.34 | 25.7 | 80.6 | — | — | — | — | — | — | — |

![QP solve time versus cutoff and bath size](time.png)

[Reference checks and resource usage](summary.json) · [Raw measurements](measurements.json)
