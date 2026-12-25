# Bath discretization error

Lowest odd doublet at total hybridization $\Gamma/\Delta=0.8$.

Here $N$ counts signed normal levels per lead. At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(D_N-E_{\mathrm{ref}})/\Delta$ is independent of $K$. DMRG: $E_{\mathrm{ref}}/\Delta=-2.1540900900927$ at $N=40$, $\chi_{\max}=192$. A dagger (†) marks values within the empirical reference resolution of 1e-10. The last columns give the change with bond dimension, the largest spread between starting states, the numerical Temple bound on the DMRG energy error and the resolution used in the [QP table](qp_error.md). All energies are in gap units.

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

[Full precision](bath_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
