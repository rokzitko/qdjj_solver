# QP truncation error at fixed bath size

Lowest odd doublet at total hybridization $\Gamma/\Delta=1.2$.

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md). At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(E_{K,N}-D_N)/\Delta$ uses the same bath for both solves. A dagger (†) marks values within the [finite-bath resolution](bath_error.md) for that column. The sign of such a difference is unresolved. A dash (—) marks points outside the grid.

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +6.49e-01 | +6.59e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 | +6.58e-01 |
| 2 | +1.35e-01 | +1.37e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 | +1.38e-01 |
| 3 | +1.98e-02 | +1.87e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 | +1.91e-02 |
| 4 | +1.57e-03 | +1.36e-03 | +1.39e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 | +1.40e-03 |
| 5 | +6.33e-05 | +5.13e-05 | +5.19e-05 | +5.30e-05 | +5.28e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 | +5.27e-05 |
| 6 | +1.42e-06 | +1.13e-06 | +1.10e-06 | +1.15e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 | +1.14e-06 |
| 7 | +1.76e-08 | +1.51e-08 | +1.38e-08 | +1.47e-08 | +1.47e-08 | +1.46e-08 | +1.47e-08 | +1.47e-08 | +1.47e-08 | +1.47e-08 | +1.47e-08 | — | — | — |
| 8 | +1.19e-10 | +1.27e-10 | +1.07e-10 | +1.17e-10 | +1.18e-10 | +1.17e-10 | +1.18e-10 | +1.18e-10 | — | — | — | — | — | — |
| 9 | +4.18e-13† | +6.70e-13† | +5.07e-13† | +5.54e-13† | +4.89e-13† | +3.11e-13† | +1.19e-12 | — | — | — | — | — | — | — |

[Full precision](qp_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
