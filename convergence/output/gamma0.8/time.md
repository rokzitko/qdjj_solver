# QP solve time in seconds

Lowest odd doublet at total hybridization $\Gamma/\Delta=0.8$.

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

Wall times include basis construction and sparse assembly on one numerical thread. They exclude model construction and named observables. If the first solve took less than 0.1 s, the entry is the median of five solves. A dash (—) marks points outside the grid.

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.00287 | 0.00278 | 0.00262 | 0.0028 | 0.00295 | 0.00273 | 0.00317 | 0.00313 | 0.00335 | 0.00349 | 0.00318 | 0.0031 | 0.00307 | 0.0037 |
| 2 | 0.00397 | 0.00447 | 0.0045 | 0.00443 | 0.00465 | 0.00479 | 0.00532 | 0.0056 | 0.00568 | 0.00567 | 0.00624 | 0.00686 | 0.00594 | 0.00623 |
| 3 | 0.00487 | 0.00559 | 0.00566 | 0.00682 | 0.00718 | 0.00793 | 0.0093 | 0.0111 | 0.0139 | 0.0191 | 0.0196 | 0.0207 | 0.0264 | 0.0284 |
| 4 | 0.00518 | 0.00665 | 0.00813 | 0.0109 | 0.0149 | 0.0217 | 0.0322 | 0.0488 | 0.0747 | 0.103 | 0.139 | 0.194 | 0.286 | 0.402 |
| 5 | 0.00588 | 0.00874 | 0.0142 | 0.0258 | 0.0502 | 0.0946 | 0.182 | 0.323 | 0.673 | 0.973 | 1.61 | 1.85 | 2.85 | 4.97 |
| 6 | 0.00623 | 0.0121 | 0.0282 | 0.0725 | 0.196 | 0.465 | 0.942 | 1.81 | 4.13 | 7.19 | 12.4 | 19.9 | 31.4 | 49.2 |
| 7 | 0.00695 | 0.0167 | 0.0619 | 0.215 | 0.714 | 1.79 | 5.13 | 12.4 | 26.4 | 49 | 86.7 | — | — | — |
| 8 | 0.00735 | 0.0222 | 0.107 | 0.524 | 2.15 | 7.01 | 20.8 | 52.7 | — | — | — | — | — | — |
| 9 | 0.00735 | 0.0267 | 0.175 | 0.995 | 5.39 | 22.7 | 69.8 | — | — | — | — | — | — | — |

[Full precision](time.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
