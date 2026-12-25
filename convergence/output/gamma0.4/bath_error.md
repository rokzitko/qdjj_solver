# Bath discretization error

Lowest odd doublet at total hybridization $\Gamma/\Delta=0.4$.

Here $N$ counts signed normal levels per lead. At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different starting states at the larger bond dimension, without a QP cutoff.

The signed difference $(D_N-E_{\mathrm{ref}})/\Delta$ is independent of $K$. DMRG: $E_{\mathrm{ref}}/\Delta=-1.0885207095918$ at $N=40$, $\chi_{\max}=192$. A dagger (†) marks values within the empirical reference resolution of 1e-10. The last columns give the change with bond dimension, the largest spread between starting states, the numerical Temple bound on the DMRG energy error and the resolution used in the [QP table](qp_error.md). All energies are in gap units.

| $N$ | $\chi_{\max}$ | $D_N/\Delta$ | Bath error | Bond change | Seed spread | Temple bound | QP resolution |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 192 | -1.08758364609980 | +9.37e-04 | 0.00e+00 | 1.11e-15 | 1.00e-18 | 1.00e-12 |
| 8 | 192 | -1.08875718990079 | -2.36e-04 | 2.22e-16 | 6.66e-16 | 1.32e-16 | 1.00e-12 |
| 10 | 192 | -1.08855440860888 | -3.37e-05 | 4.44e-16 | 3.77e-15 | 1.01e-15 | 1.00e-12 |
| 12 | 192 | -1.08851436768449 | +6.34e-06 | 2.22e-15 | 2.00e-15 | 1.07e-15 | 1.00e-12 |
| 14 | 192 | -1.08851955526466 | +1.15e-06 | 2.00e-15 | 1.33e-15 | 2.01e-15 | 1.00e-12 |
| 16 | 192 | -1.08852090426287 | -1.95e-07 | 3.33e-15 | 2.89e-15 | 4.95e-15 | 1.00e-12 |
| 18 | 192 | -1.08852074337836 | -3.38e-08 | 2.89e-15 | 3.11e-15 | 1.10e-14 | 1.00e-12 |
| 20 | 192 | -1.08852070384389 | +5.75e-09 | 1.78e-15 | 2.00e-15 | 1.68e-14 | 1.00e-12 |
| 22 | 192 | -1.08852070859078 | +1.00e-09 | 8.88e-16 | 2.66e-15 | 3.50e-14 | 1.00e-12 |
| 24 | 192 | -1.08852070975996 | -1.68e-10 | 3.11e-15 | 4.00e-15 | 6.03e-14 | 1.00e-12 |
| 26 | 192 | -1.08852070962158 | -2.98e-11† | 6.66e-15 | 2.29e-14 | 6.07e-14 | 1.00e-12 |
| 28 | 192 | -1.08852070958682 | +4.93e-12† | 2.66e-15 | 6.66e-15 | 6.08e-14 | 1.00e-12 |
| 30 | 192 | -1.08852070959088 | +8.72e-13† | 8.22e-15 | 1.55e-15 | 1.04e-13 | 1.00e-12 |
| 32 | 192 | -1.08852070959191 | -1.54e-13† | 1.53e-14 | 9.33e-15 | 2.03e-13 | 1.00e-12 |

[Full precision](bath_error.csv) · [Energy errors](error.md) · [Tables and plots](README.md)
