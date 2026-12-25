# QP truncation error at fixed bath size

Lowest odd doublet at total hybridization $\Gamma/\Delta=1.6$.

Rows give the maximum bath QP number $K$; columns give the number $N$ of signed normal levels per lead. See the [parameters and reference checks](../../README.md). At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(E_{K,N}-D_N)/\Delta$ uses the same bath for both solves. A dagger (†) marks values within the [finite-bath resolution](bath_error.md) for that column. The sign of such a difference is unresolved. A dash (—) marks points outside the grid.

| $K$ / $N$ | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | +9.70e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 | +9.80e-01 |
| 2 | +2.35e-01 | +2.38e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 | +2.39e-01 |
| 3 | +4.27e-02 | +4.03e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 | +4.11e-02 |
| 4 | +4.36e-03 | +3.79e-03 | +3.86e-03 | +3.89e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 | +3.88e-03 |
| 5 | +2.26e-04 | +1.85e-04 | +1.85e-04 | +1.89e-04 | +1.89e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 | +1.88e-04 |
| 6 | +6.43e-06 | +5.21e-06 | +5.03e-06 | +5.22e-06 | +5.21e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 | +5.20e-06 |
| 7 | +1.01e-07 | +8.83e-08 | +8.04e-08 | +8.53e-08 | +8.53e-08 | +8.50e-08 | +8.51e-08 | +8.51e-08 | +8.51e-08 | +8.51e-08 | +8.51e-08 | — | — | — |
| 8 | +8.73e-10 | +9.43e-10 | +7.95e-10 | +8.64e-10 | +8.70e-10 | +8.65e-10 | +8.65e-10 | +8.65e-10 | — | — | — | — | — | — |
| 9 | +3.92e-12 | +6.34e-12 | +4.95e-12 | +5.46e-12 | +5.66e-12 | +5.54e-12 | +5.04e-12 | — | — | — | — | — | — | — |

[Full precision](qp_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
