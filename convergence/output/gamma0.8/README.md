# Lowest odd doublet at total hybridization 0.8 in gap units

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

DMRG: $E_{\mathrm{ref}}/\Delta=-2.1540900900927$ at $N=40$, $\chi_{\max}=192$. The estimated finite-bath energy error from Temple's inequality is at most 1.43e-13 in gap units. The empirical resolution including bath discretization is 1e-10. Extra digits are retained for subtraction.

The largest energy changes in gap units were 1.88e-12 on the last bath refinement, 2.4e-14 on the last bond refinement and 2.66e-14 between starting states.

The signed discrepancies $(E_{K,N}-E_{\mathrm{ref}})/\Delta$ include bath and QP truncation errors. Unresolved points: 0 of 110. A dagger marks values within the reference resolution; a dash marks points outside the grid. The colour map uses absolute discrepancies. White dots mark resolved negative values. White curves mark the levels indicated on the colour bars.

## Signed energy discrepancy in gap units

[Markdown table](error.md) · [Full precision](error.csv) · [Vector figure](error.svg)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +3.57e-01 | +3.62e-01 | +3.61e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 |
| 2 | +5.91e-02 | +5.78e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 |
| 3 | +8.00e-03 | +5.32e-03 | +5.52e-03 | +5.64e-03 | +5.64e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 |
| 4 | +2.50e-03 | +9.93e-05 | +1.56e-04 | +2.87e-04 | +2.88e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 |
| 5 | +2.19e-03 | -1.66e-04 | -1.18e-04 | +1.02e-05 | +1.27e-05 | +7.44e-06 | +7.15e-06 | +7.35e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 |
| 6 | +2.18e-03 | -1.73e-04 | -1.26e-04 | +2.88e-06 | +5.42e-06 | +1.97e-07 | -9.17e-08 | +9.97e-08 | +1.18e-07 | +1.12e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 |
| 7 | +2.18e-03 | -1.73e-04 | -1.26e-04 | +2.77e-06 | +5.31e-06 | +8.68e-08 | -2.02e-07 | -1.03e-08 | +8.47e-09 | +1.73e-09 | +7.34e-10 | — | — | — |
| 8 | +2.18e-03 | -1.73e-04 | -1.26e-04 | +2.77e-06 | +5.31e-06 | +8.58e-08 | -2.03e-07 | -1.13e-08 | — | — | — | — | — | — |
| 9 | +2.18e-03 | -1.73e-04 | -1.26e-04 | +2.77e-06 | +5.31e-06 | +8.58e-08 | -2.03e-07 | — | — | — | — | — | — | — |

![Absolute energy discrepancy versus cutoff and bath size](error.png)

## QP solve time in seconds

Wall times include basis construction and sparse assembly on one numerical thread. They exclude model construction and named observables. If the first solve took less than 0.1 s, the entry is the median of five solves.

[Markdown table](time.md) · [Full precision](time.csv) · [Vector figure](time.svg)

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

![QP solve time versus cutoff and bath size](time.png)

[Reference checks and resource usage](summary.json) · [Raw measurements](measurements.json)
