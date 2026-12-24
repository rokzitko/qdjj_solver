# QP solve time in seconds

Lowest odd doublet at total hybridization $\Gamma/\Delta=1.6$.

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

Wall times include basis construction and sparse assembly on one numerical thread. They exclude model construction and named observables. If the first solve took less than 0.1 s, the entry is the median of five solves. A dash (—) marks points outside the grid.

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

[Full precision](time.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
