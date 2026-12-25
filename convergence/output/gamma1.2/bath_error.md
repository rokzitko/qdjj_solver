# Bath discretization error

Lowest odd doublet at total hybridization $\Gamma/\Delta=1.2$.

Here $N$ counts signed normal levels per lead. At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(D_N-E_{\mathrm{ref}})/\Delta$ is independent of $K$. DMRG: $E_{\mathrm{ref}}/\Delta=-3.1911956835448$ at $N=40$, $\chi_{\max}=192$. A dagger (†) marks values within the empirical reference resolution of 1e-10. The last columns give the change with bond dimension, the largest spread between starting states, the numerical Temple bound on the DMRG energy error and the resolution used in the [QP table](qp_error.md). All energies are in gap units.

| $N$ | $\chi_{\max}$ | $D_N/\Delta$ | Bath error | Bond change | Seed spread | Temple bound | QP resolution |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 192 | -3.18830226198804 | +2.89e-03 | 0.00e+00 | 3.55e-15 | 1.52e-18 | 1.00e-12 |
| 8 | 192 | -3.19110810303680 | +8.76e-05 | 6.22e-15 | 1.78e-15 | 7.23e-16 | 1.00e-12 |
| 10 | 192 | -3.19139780565127 | -2.02e-04 | 2.66e-15 | 4.88e-15 | 2.37e-15 | 1.00e-12 |
| 12 | 192 | -3.19120935483813 | -1.37e-05 | 2.22e-15 | 3.55e-15 | 3.38e-15 | 1.00e-12 |
| 14 | 192 | -3.19118689592452 | +8.79e-06 | 8.88e-16 | 9.33e-15 | 7.61e-15 | 1.00e-12 |
| 16 | 192 | -3.19119445306466 | +1.23e-06 | 6.22e-15 | 7.99e-15 | 3.93e-14 | 1.00e-12 |
| 18 | 192 | -3.19119600304481 | -3.19e-07 | 0.00e+00 | 9.77e-15 | 4.35e-14 | 1.00e-12 |
| 20 | 192 | -3.19119576232759 | -7.88e-08 | 2.71e-14 | 2.35e-14 | 7.59e-14 | 1.00e-12 |
| 22 | 192 | -3.19119567423433 | +9.31e-09 | 1.33e-14 | 3.02e-14 | 1.56e-13 | 1.00e-12 |
| 24 | 192 | -3.19119567926614 | +4.28e-09 | 2.31e-14 | 2.31e-14 | 2.37e-13 | 1.13e-12 |
| 26 | 192 | -3.19119568367597 | -1.31e-10 | 4.35e-14 | 2.22e-14 | 2.73e-13 | 1.36e-12 |
| 28 | 192 | -3.19119568375102 | -2.06e-10 | 4.04e-14 | 2.35e-14 | 3.39e-13 | 1.61e-12 |
| 30 | 192 | -3.19119568355316 | -8.33e-12† | 4.88e-14 | 2.18e-14 | 4.69e-13 | 2.16e-12 |
| 32 | 192 | -3.19119568353593 | +8.90e-12† | 1.04e-13 | 2.18e-14 | 4.34e-13 | 2.24e-12 |

[Full precision](bath_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
