# Lowest odd doublet at total hybridization 0.8 in gap units

**QP grids.** Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md).

DMRG: $E_{\mathrm{ref}}/\Delta=-2.1540900900927$ at $N=40$, $\chi_{\max}=192$. The estimated finite-bath energy error from Temple's inequality is at most 1.43e-13 in gap units. The empirical resolution including bath discretization is 1e-10. Extra digits are retained for subtraction.

For the two largest reference baths the largest energy changes in gap units were 1.88e-12 on refining the bath and 2.4e-14 on increasing the bond dimension. The largest spread between starting states at $N=24,32,40$ was 2.66e-14.

The signed discrepancies $(E_{K,N}-E_{\mathrm{ref}})/\Delta$ are the sum of [QP truncation](qp_error.md) and [bath discretization](bath_error.md) errors.

At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

A dash marks points outside the grid. White curves mark the levels indicated on the colour bars.

## QP truncation error at fixed bath size

The signed difference $(E_{K,N}-D_N)/\Delta$ uses the same bath for both solves. A dagger (†) marks values within the [finite-bath resolution](bath_error.md) for that column. The sign of such a difference is unresolved.

[Markdown table](qp_error.md) · [Full precision](qp_error.csv)

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +3.55e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 | +3.62e-01 |
| 2 | +5.69e-02 | +5.80e-02 | +5.85e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 | +5.84e-02 |
| 3 | +5.82e-03 | +5.50e-03 | +5.64e-03 | +5.64e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 | +5.63e-03 |
| 4 | +3.15e-04 | +2.73e-04 | +2.82e-04 | +2.84e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 | +2.83e-04 |
| 5 | +8.81e-06 | +7.09e-06 | +7.24e-06 | +7.40e-06 | +7.36e-06 | +7.35e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 | +7.36e-06 |
| 6 | +1.39e-07 | +1.09e-07 | +1.07e-07 | +1.12e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 | +1.11e-07 |
| 7 | +1.20e-09 | +1.02e-09 | +9.36e-10 | +1.01e-09 | +1.00e-09 | +9.96e-10 | +9.97e-10 | +9.97e-10 | +9.97e-10 | +9.97e-10 | +9.97e-10 | — | — | — |
| 8 | +5.69e-12 | +6.02e-12 | +5.06e-12 | +5.60e-12 | +5.60e-12 | +5.54e-12 | +5.48e-12 | +5.48e-12 | — | — | — | — | — | — |
| 9 | +1.55e-14† | +2.04e-14† | +2.18e-14† | +4.00e-15† | +8.88e-16† | +7.99e-15† | -8.48e-14† | — | — | — | — | — | — | — |

## Bath discretization error

The signed difference $(D_N-E_{\mathrm{ref}})/\Delta$ is independent of $K$. DMRG: $E_{\mathrm{ref}}/\Delta=-2.1540900900927$ at $N=40$, $\chi_{\max}=192$. A dagger (†) marks values within the empirical reference resolution of 1e-10. The last columns give the change with bond dimension, the largest spread between starting states, the numerical Temple bound on the DMRG energy error and the resolution used in the [QP table](qp_error.md). All energies are in gap units.

[Markdown table](bath_error.md) · [Full precision](bath_error.csv)

| $N$ | $\chi_{\max}$ | $D_N/\Delta$ | Bath error | Bond change | Seed spread | Temple bound | QP resolution |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 192 | -2.15190925227890 | +2.18e-03 | 0.00e+00 | 8.88e-16 | 1.68e-17 | 1.00e-12 |
| 8 | 192 | -2.15426336980506 | -1.73e-04 | 0.00e+00 | 4.88e-15 | 6.16e-17 | 1.00e-12 |
| 10 | 192 | -2.15421574592601 | -1.26e-04 | 4.44e-16 | 5.33e-15 | 8.18e-16 | 1.00e-12 |
| 12 | 192 | -2.15408731758014 | +2.77e-06 | 7.11e-15 | 2.22e-15 | 4.61e-15 | 1.00e-12 |
| 14 | 192 | -2.15408477720794 | +5.31e-06 | 4.44e-15 | 3.55e-15 | 1.06e-15 | 1.00e-12 |
| 16 | 192 | -2.15409000426358 | +8.58e-08 | 8.88e-16 | 7.55e-15 | 8.12e-15 | 1.00e-12 |
| 18 | 192 | -2.15409029276440 | -2.03e-07 | 3.11e-15 | 3.11e-15 | 1.39e-14 | 1.00e-12 |
| 20 | 192 | -2.15409010138924 | -1.13e-08 | 1.11e-14 | 5.33e-15 | 2.39e-14 | 1.00e-12 |
| 22 | 192 | -2.15409008261654 | +7.48e-09 | 4.88e-15 | 7.55e-15 | 4.99e-14 | 1.00e-12 |
| 24 | 192 | -2.15409008935673 | +7.36e-10 | 1.15e-14 | 4.88e-15 | 5.83e-14 | 1.00e-12 |
| 26 | 192 | -2.15409009035508 | -2.62e-10 | 8.88e-15 | 1.07e-14 | 1.03e-13 | 1.00e-12 |
| 28 | 192 | -2.15409009013168 | -3.90e-11† | 8.88e-15 | 2.00e-14 | 1.22e-13 | 1.00e-12 |
| 30 | 192 | -2.15409009008398 | +8.67e-12† | 2.93e-14 | 2.62e-14 | 9.13e-14 | 1.00e-12 |
| 32 | 192 | -2.15409009009077 | +1.88e-12† | 4.44e-16 | 5.33e-15 | 1.68e-13 | 1.00e-12 |

## Signed energy discrepancy in gap units

Unresolved discrepancies (†): 0 of 110. The colour map uses absolute discrepancies. White dots mark resolved negative values.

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

[Reference checks and resource usage](summary.json) · [Original measurements](measurements.json) · [Additional DMRG measurements](bath_measurements.json)
