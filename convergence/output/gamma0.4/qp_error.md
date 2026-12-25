# QP truncation error at fixed bath size

Lowest odd doublet at total hybridization $\Gamma/\Delta=0.4$.

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md). At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(E_{K,N}-D_N)/\Delta$ uses the same bath for both solves. A dagger (†) marks values within the [finite-bath resolution](bath_error.md) for that column. The sign of such a difference is unresolved. A dash (—) marks points outside the grid.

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

[Full precision](qp_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
