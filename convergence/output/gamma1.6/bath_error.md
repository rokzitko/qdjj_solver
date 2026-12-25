# Bath discretization error

Lowest odd doublet at total hybridization $\Gamma/\Delta=1.6$.

Here $N$ counts signed normal levels per lead. At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(D_N-E_{\mathrm{ref}})/\Delta$ is independent of $K$. DMRG: $E_{\mathrm{ref}}/\Delta=-4.1978493437709$ at $N=40$, $\chi_{\max}=192$. A dagger (†) marks values within the empirical reference resolution of 1e-10. The last columns give the change with bond dimension, the largest spread between starting states, the numerical Temple bound on the DMRG energy error and the resolution used in the [QP table](qp_error.md). All energies are in gap units.

| $N$ | $\chi_{\max}$ | $D_N/\Delta$ | Bath error | Bond change | Seed spread | Temple bound | QP resolution |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 192 | -4.19479029848764 | +3.06e-03 | 0.00e+00 | 8.88e-16 | 6.83e-18 | 1.00e-12 |
| 8 | 192 | -4.19745337159394 | +3.96e-04 | 0.00e+00 | 5.33e-15 | 1.22e-15 | 1.00e-12 |
| 10 | 192 | -4.19809142836849 | -2.42e-04 | 7.99e-15 | 9.77e-15 | 5.18e-15 | 1.00e-12 |
| 12 | 192 | -4.19788318620693 | -3.38e-05 | 1.78e-14 | 2.04e-14 | 3.79e-15 | 1.00e-12 |
| 14 | 192 | -4.19783954285481 | +9.80e-06 | 0.00e+00 | 1.24e-14 | 1.55e-14 | 1.00e-12 |
| 16 | 192 | -4.19784667263954 | +2.67e-06 | 6.22e-15 | 1.15e-14 | 3.37e-14 | 1.00e-12 |
| 18 | 192 | -4.19784960269645 | -2.59e-07 | 1.24e-14 | 1.07e-14 | 1.29e-13 | 1.00e-12 |
| 20 | 192 | -4.19784950563970 | -1.62e-07 | 4.97e-14 | 2.22e-14 | 2.57e-13 | 1.31e-12 |
| 22 | 192 | -4.19784934538723 | -1.62e-09 | 8.70e-14 | 2.31e-14 | 4.00e-13 | 2.04e-12 |
| 24 | 192 | -4.19784933556044 | +8.21e-09 | 9.15e-14 | 1.24e-14 | 6.67e-13 | 3.09e-12 |
| 26 | 192 | -4.19784934292043 | +8.50e-10 | 1.32e-13 | 1.07e-14 | 7.03e-13 | 3.39e-12 |
| 28 | 192 | -4.19784934411526 | -3.44e-10 | 1.61e-13 | 1.95e-14 | 1.03e-12 | 4.84e-12 |
| 30 | 192 | -4.19784934384699 | -7.61e-11† | 1.83e-13 | 1.15e-14 | 1.18e-12 | 5.52e-12 |
| 32 | 192 | -4.19784934376019 | +1.07e-11† | 2.22e-13 | 1.78e-14 | 1.32e-12 | 6.25e-12 |

[Full precision](bath_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
