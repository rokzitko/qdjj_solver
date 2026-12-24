# QP solve time in seconds

Lowest odd doublet at total hybridization $\Gamma/\Delta=1.2$.

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

Wall times include basis construction and sparse assembly on one numerical thread. They exclude model construction and named observables. If the first solve took less than 0.1 s, the entry is the median of five solves. A dash (—) marks points outside the grid.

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

[Full precision](time.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
