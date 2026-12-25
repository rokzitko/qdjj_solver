# QP truncation error at fixed bath size

Lowest odd doublet at total hybridization $\Gamma/\Delta=0.8$.

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md). At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(E_{K,N}-D_N)/\Delta$ uses the same bath for both solves. A dagger (†) marks values within the [finite-bath resolution](bath_error.md) for that column. The sign of such a difference is unresolved. A dash (—) marks points outside the grid.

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

[Full precision](qp_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
