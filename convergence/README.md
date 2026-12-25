# Convergence of the lowest odd doublet

This study extends [Iličin and Žitko, arXiv:2610.08557v2, Appendix B,
Table I](https://arxiv.org/html/2610.08557v2#A2.T1). It uses the doublet energy in
the table, including when a singlet has lower energy. The two independent
variables are the maximum number $K$ of bath quasiparticles (the paper's $Q$)
and the number $N$ of **signed normal levels per lead**. We denote the
resulting QP doublet energy by $E_{K,N}$.

## Separating the two errors

For each $N$, let $D_N$ be the DMRG doublet energy at $\chi_{\max}=192$ on
the same bath as the QP solver, without a QP cutoff. We use
$E_{\mathrm{ref}}=D_{40}$ as the continuum estimate. The two signed
differences in gap units add to the total discrepancy:

```math
\begin{aligned}
q_{K,N} &= \frac{E_{K,N}-D_N}{\Delta}
&&\text{(QP truncation at fixed bath)},\\
b_N &= \frac{D_N-D_{40}}{\Delta}
&&\text{(bath discretization)},\\
\delta_{K,N} &= q_{K,N}+b_N
=\frac{E_{K,N}-D_{40}}{\Delta}.
\end{aligned}
```

![QP truncation versus cutoff at 18 levels per lead and bath discretization versus level count for the four hybridizations](output/error_components.png)

**(a)** Circles show the resolved QP errors at $N=18$, the largest bath
available at all nine cutoffs. **(b)** Upward and downward triangles show
positive and negative bath errors, respectively. Both panels use the same
logarithmic scale for magnitudes. The gold band in (a) spans the four
values of $\lvert b_{18}\rvert$ highlighted in (b). Crosses sit at the
[resolution](#resolution-used-in-the-figures) of each difference. The grey
region lies below the empirical resolution of $D_{40}$. Symbols within a
column are offset horizontally for visibility.
[Vector figure](output/error_components.svg).

### Which parameter should I increase?

![First cutoff at which the QP error falls below the bath error, for each bath size and hybridization](output/cutoff_map.png)

Each number gives the first measured $K$ with $\lvert q_{K,N}\rvert < \lvert b_N\rvert$.
Below it, increase $K$. At or above it, check convergence in $N$. A dash
means that QP truncation still dominates at the largest measured $K$.
A cross means that the bath error is too small to resolve.
[Vector figure](output/cutoff_map.svg).

At $N=18$ the bath error is negative throughout. Once it dominates, increasing
$K$ brings the energy closer to $D_{18}$ but farther from $D_{40}$ as the
two errors [cease to cancel](#why-a-qp-energy-can-lie-below-the-reference).
For $K=1,\ldots,6$, changing $N$ from 18 to 32 changes $q_{K,N}$ by less
than 0.03% at each hybridization.

The tables retain the signs and flag unresolved values with a dagger.
The links in the first column open the complete reports, including the
contour plots of total error and computation time.

| $\Gamma/\Delta$ | $D_{40}/\Delta$ | QP truncation | Bath discretization | Total discrepancy | QP time |
|---:|---:|:---|:---|:---|:---|
| [0.4](output/gamma0.4/README.md) | −1.0885207096 | [QP](output/gamma0.4/qp_error.md) | [Bath](output/gamma0.4/bath_error.md) | [Total](output/gamma0.4/error.md) | [Runtime](output/gamma0.4/time.md) |
| [0.8](output/gamma0.8/README.md) | −2.1540900901 | [QP](output/gamma0.8/qp_error.md) | [Bath](output/gamma0.8/bath_error.md) | [Total](output/gamma0.8/error.md) | [Runtime](output/gamma0.8/time.md) |
| [1.2](output/gamma1.2/README.md) | −3.1911956835 | [QP](output/gamma1.2/qp_error.md) | [Bath](output/gamma1.2/bath_error.md) | [Total](output/gamma1.2/error.md) | [Runtime](output/gamma1.2/time.md) |
| [1.6](output/gamma1.6/README.md) | −4.1978493438 | [QP](output/gamma1.6/qp_error.md) | [Bath](output/gamma1.6/bath_error.md) | [Total](output/gamma1.6/error.md) | [Runtime](output/gamma1.6/time.md) |

## When does QP cost as much as DMRG?

![QP and DMRG wall times relative to DMRG at bond dimension 128, for QP cutoffs 6 to 9](output/cost_crossover.png)

The dashed line is the DMRG wall time at $\chi_{\max}=128$. We normalize
the QP times and the DMRG time at $\chi_{\max}=192$ (grey) to this baseline
at the same $N$ and $\Gamma$. Lines and bands show the median and range
of these ratios across the four hybridizations. All measured QP points
outside the plot ($N\le12$ or $K\le5$) cost less than 8% of the baseline.
Each DMRG time includes both starting states. Some DMRG jobs
[ran concurrently](#timing-and-memory).
[Vector figure](output/cost_crossover.svg).

**Cost crossover.** As $N$ increases, the median QP time ratio first exceeds one at
$N=18$ for $K=9$, $N=20$ for $K=8$ and $N=26$ for $K=7$. At $(K,N)=(7,24)$
the ratio ranges from 0.68 to 1.12. At $K=6$ QP remains faster
through $N=32$. All 440 QP solves took less time than the corresponding
DMRG solve at $\chi_{\max}=192$.

**Accuracy before crossover.** Through $N=20$, $K=7$ brings the QP error
below the bath error at less than one third of the baseline time in all
32 cases. On finer baths, only 3 of 13 resolved cases reach this condition
within the measured grid.

## Accuracy at comparable cost

![Smallest measured sum of error magnitudes for each time budget, comparing QP with two-start DMRG at bond dimension 128](output/accuracy_time.png)

**One setting for all four hybridizations.** The fastest measured QP
choices for targets of $10^{-6}\Delta$ and $10^{-7}\Delta$ are
$(K,N)=(7,18)$ and $(7,22)$, respectively. At $10^{-8}\Delta$, DMRG
at $N=22$ meets the target. No measured QP setting does.

To avoid cancellation we add magnitudes at each hybridization:
$\lvert q_{K,N}\rvert+\lvert b_N\rvert$ for QP and $c_N+\lvert b_N\rvert$
for two-start DMRG at $\chi_{\max}=128$. Here $c_N$ is the absolute energy
change in gap units on increasing $\chi_{\max}$ to 192.

Each point gives the longest solve time and the largest such sum across
the four hybridizations. The steps trace the lowest resolved sum within
each time budget. Pale points show the remaining settings. The crosses
at $N=30,32$ overlap at the [empirical resolution](#resolution-used-in-the-figures).
[Vector figure](output/accuracy_time.svg).

At $(7,20)$ and $\Gamma/\Delta=1.6$,
[partial cancellation](#why-a-qp-energy-can-lie-below-the-reference)
brings the absolute discrepancy below $10^{-7}\Delta$ even though the
sum of magnitudes exceeds the target.

<details>
<summary>Numerical comparison at similar QP solve times</summary>

At $(K,N)=(7,18)$ the largest sum of magnitudes is $3.44\times10^{-7}$
and the solve times are 4.2–6.8 s. At longer times, $(7,24)$ improves on
$(6,32)$ at every hybridization, both in absolute discrepancy and in the
sum of magnitudes. At $N=32$ the bath error is unresolved throughout.

| $\Gamma/\Delta$ | $\delta_{6,32}$ | $t_{6,32}$ (s) | $q_{7,24}$ | $b_{24}$ | $\delta_{7,24}$ | $t_{7,24}$ (s) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.4 | +1.43e-09 | 41.9 | +6.67e-12 | −1.68e-10 | −1.62e-10 | 41.1 |
| 0.8 | +1.11e-07 | 49.2 | +9.97e-10 | +7.36e-10 | +1.73e-09 | 49.0 |
| 1.2 | +1.14e-06 | 69.1 | +1.47e-08 | +4.28e-09 | +1.89e-08 | 58.4 |
| 1.6 | +5.20e-06 | 79.0 | +8.51e-08 | +8.21e-09 | +9.33e-08 | 70.3 |

</details>

## How hybridization changes the QP distribution

![Bath quasiparticle probabilities at K = 9 and N = 18, highlighting the sectors omitted at K = 6](output/qp_weights.png)

Each curve gives the probability $w_n$ of exactly $n$ bath quasiparticles
in a single normalized $K=9$ doublet at $N=18$. Symbols at $n<4$ are
offset for visibility. The shaded sectors are absent at $K=6$. Their
combined weight $w_7+w_8+w_9$ grows by a factor of about 3500 as
$\Gamma/\Delta$ rises from 0.4 to 1.6. This helps explain why stronger
hybridization requires larger cutoffs. The [weights](../docs/qp_convergence.md#qp-weights-are-useful-diagnostics)
alone give no bound on the energy error. [Vector figure](output/qp_weights.svg).

## Physical parameters

In units of $\Delta=1$ the symmetric junction has $U=2$, normal half-bandwidth
$D=100$, phases $(-\phi/2,+\phi/2)$ with $\phi=3\pi/5$, zero detuning, zero
field and no direct hopping. The **total** hybridization is
$\Gamma=\Gamma_L+\Gamma_R$, split equally between the leads. We use the
dot Hamiltonian $U(n_d-1)^2/2$ and subtract the two isolated BCS vacuum
energies. Both leads use the same `cosh_grid(N//2)` with the original
quadrature weights. See [model conventions](../docs/models.md).

The [input](input.json) covers even $N$ starting at 6 and ending at 32 for
$K=1,\ldots,6$, at 26 for $K=7$, at 20 for $K=8$ and at 18 for $K=9$.
This gives 110 measured cells per hybridization. The upper limits keep
the largest basis below 27 million states. Empty cells lie outside the grid.

### Why a QP energy can lie below the reference

Write $E_{\infty,N}$ for the exact finite-bath energy without a QP cutoff.
At fixed $N$ the QP spaces are nested, so the variational principle gives

```math
E_{K,N}\ge E_{K+1,N}\ge E_{\infty,N}.
```

Increasing $N$ changes the Gauss–Legendre nodes and weights, hence the
Hamiltonian. The variational principle gives no ordering between baths.
The two signed errors reproduce all 440 original discrepancies exactly
at the stored precision. In all 66 cases with a resolved negative
discrepancy, the bath contribution is negative and larger in magnitude
than the QP contribution. White dots mark these cases in the total-error
maps. White contours interpolate logarithms between adjacent measurements
and stop at missing cells.

![Signed QP and bath errors nearly cancel at cutoff five. At cutoff six the QP error shrinks and the total discrepancy grows in magnitude.](output/cancellation.png)

At $N=16$ and $\Gamma/\Delta=0.4$, both errors exceed $10^{-7}\Delta$
in magnitude at $K=5$, yet their sum lies well within that target.
Increasing $K$ to 6 reduces the [QP error](output/gamma0.4/qp_error.md)
by a factor of 127. The [bath error](output/gamma0.4/bath_error.md)
then dominates and the absolute discrepancy grows nearly fifteenfold.
[Vector figure](output/cancellation.svg).

## Reference and accuracy checks

<details>
<summary>Variational ordering, agreement with Table I and reference resolution</summary>

All 384 increases of $K$ at fixed $N$ lowered the computed energy.
All 412 resolved QP truncation differences are positive. Of the 28
unresolved differences, six are negative by at most $8.49\times10^{-14}\Delta$.

At $\Gamma/\Delta=0.4$, the six $N=32$ energies reproduce Table I to every
printed digit. The largest difference from the [full-precision QP
archive](../docs/benchmarks/qp_convergence/README.md) over both $N=24$ and
$N=32$ was $1.98\times10^{-13}\Delta$.

Refining $N$ from 32 to 40 changed the DMRG energy by at most
$1.07\times10^{-11}\Delta$. Increasing $\chi_{\max}$ from 128 to 192 at
these two bath sizes changed it by at most $3.37\times10^{-13}\Delta$.
All four references reached the empirical reporting floor of
$10^{-10}\Delta$. This resolves the $K=6$ discrepancy at $N=32$ left
unresolved in Table I. At this resolution, 11 of the 56 bath differences
and only one of the 440 total discrepancies are unresolved. The latter
occurs at $(7,26)$ for $\Gamma/\Delta=0.4$.

</details>

At each hybridization we run two-site DMRG independently at both
$\chi_{\max}=128,192$ for every even $N$ from 6 to 32 and for $N=40$.
We use $\chi_{\max}=192$ for every $D_N$. The analysis checks that the
stored bath and Hamiltonian agree between the QP and DMRG calculations
at each $N$. The DMRG calculation fixes odd parity,
$2S_z=1$ and eta parity $+1$, with no additive-charge or QP-number
restriction. We group equal-energy modes of the same eta label on each
MPS site and place the dot between the two groups of sites. Each solve starts
from two different seeds: a product state and a randomized state. The lower
physical expectation value is retained. The analysis checks the sweep flags
for both seeds, the last three sweep energies of the selected state,
normalization and the residual $r=\lVert(H-E)\psi\rVert$ from an untruncated
MPO application and QR sweep.

For $N=6,8,10$ we also diagonalized the full finite model in the same
compressed coordinates using sparse ARPACK, with only odd parity and
$2S_z=1$ fixed. The largest difference from $D_N$ across all twelve
checks was $1.10\times10^{-13}\Delta$. The [tests](test_study.py) compare
both bond dimensions with this calculation; the $N=10$ tests use the
`slow` marker.

The QP solver also fixes $C=\sum_i s_i\eta_i n_i=1$ in the canonical basis,
where $s_i=\pm1$ is twice the spin projection and $\eta_i$ the eta label.
At $2S_z=1$, positive eta parity requires $C\equiv1\bmod 4$. For each bath,
[study.py](study.py) drops the nonnegative dot interaction and exchanges
particles and holes on modes with $s_i\eta_i=-1$. The resulting quadratic
Hamiltonian conserves the transformed particle number $M=N+C$. Filling
the lowest $(M+1)/2$ and $(M-1)/2$ levels of the positive and negative eta
blocks gives a lower bound for each allowed charge. Every competing charge
must lie above the dense $K=1$, $C=1$ energy, which is an upper bound
for all $K\ge1$ in that charge sector.

### Independent check of the lowest state and the finite-bath error

[report.py](report.py) also constructs the quadratic **electron** Hamiltonian
at $U=0$ from the stored bath, retaining the dark modes frozen in both solvers.
Replacing down-spin electrons by holes gives $L+2S_z$ particles, where
$L=1+2N$ counts spinful orbitals. For ascending one-particle energies
$\lambda_1,\ldots,\lambda_{2L}$, the lowest two energies at $2S_z=1$ are

```math
\begin{aligned}
E_0^{(0)} &= 2\sum_{j=1}^N \sqrt{\xi_j^2+\Delta^2}
           +\sum_{j=1}^{L+1}\lambda_j,\\
E_1^{(0)} &= E_0^{(0)}+\lambda_{L+2}-\lambda_{L+1}.
\end{aligned}
```

The constant restores the chosen vacuum subtraction. Positivity of
$U(n_d-1)^2/2$ and the min–max principle bound the interacting second
energy from below by $E_1^{(0)}$, also after QP projection. Filling $L+3$
levels gives the corresponding free lower bound for $2S_z=3$. We take
$\beta$ to be the smaller of these bounds less $10^{-9}\Delta$ for numerical
roundoff. All DMRG energies and all QP energies with $K\ge2$ must lie below
$\beta$. This isolates the lowest doublet even when the discarded modes and
other eta sectors are considered. At $K=1$ only the spin-up dot state has
zero bath QPs; states outside its coupled block have one QP and an even dot,
with positive diagonal energy. We check the negative lowest energy against
dense diagonalization.

For a normalized DMRG state with physical expectation $E<\beta$, Temple's
inequality gives the finite-bath bound

```math
0\le E-E_{\infty,N}\le \frac{r^2}{\beta-E}.
```

With $E=D_N$, denote the right-hand side divided by $\Delta$ by $T_N$.
The finite-bond error in $D_N$ enters the two differences with opposite
signs. In exact arithmetic,

```math
q_{K,N}\le\frac{E_{K,N}-E_{\infty,N}}{\Delta}\le q_{K,N}+T_N.
```

The numerical evaluation is subject to floating-point roundoff. We reject
$q_{K,N}<-T_N-10^{-12}$. The projected QP residual tests only the
eigensolver in its truncated space.

### Resolution used in the figures

For **QP truncation**, both energies use the same bath. At each $N$, let
$c_N$ be the absolute change from $\chi_{\max}=128$ to 192 and $s_N$ the
larger two-seed spread at these bond dimensions, both in gap units. We mark
$\lvert q_{K,N}\rvert\le\epsilon_N$ as unresolved, where

```math
\epsilon_N=\max\left(10^{-12},4(c_N+s_N+T_N)\right).
```

The floor allows for numerical roundoff in the two finite-bath energies.
Across the 56 baths used by the QP solver, the largest $c_N$, $s_N$ and
$T_N$ were $2.22\times10^{-13}$, $3.02\times10^{-14}$ and
$1.32\times10^{-12}$, respectively. The bath tables give $\epsilon_N$
for each column of the QP tables. Signed differences are retained even
below this resolution.

For **bath discretization and the total discrepancy**, let $d_N$ be the
larger absolute change from 32 to 40 levels at fixed $\chi_{\max}$, and
$d_\chi$ the larger change from bond dimension 128 to 192 at fixed
$N=32,40$. Let $d_s$ be the largest two-seed spread over the six solves
at $N=24,32,40$ and $d_T$ the larger Temple bound at $N=32,40$ with
$\chi_{\max}=192$. The empirical resolution is

```math
\epsilon_{\mathrm{ref}}=\max\left(10^{-10},4(d_N+d_\chi+d_s+d_T)\right).
```

This reporting convention is an empirical estimate of stability under
refinement. It gives no rigorous bound on the continuum error. We require
$\epsilon_N\le\epsilon_{\mathrm{ref}}\le10^{-8}$ throughout the full grid.
We mark $b_N$ and $\delta_{K,N}$ as unresolved when their magnitudes are
at most $\epsilon_{\mathrm{ref}}$. The $N=24$ data permit direct
comparison with Appendix B. For $\Gamma/\Delta=0.4$ the six $N=32$ QP
energies must reproduce the published digits and the reference must agree
with the paper's $-1.08852071(1)$.

## Timing and memory

The measurements use an Apple M1 Max (arm64, macOS) with `qdjj_solver` 0.5.0.
The 440 QP points took 38.8 minutes including repetitions. The initial 24
DMRG calculations took 59.9 minutes and the additional 96 took 109.1
minutes, summed over solver calls including both starts. The additional
calculations ran concurrently across hybridizations, with a peak sampled
process-tree RSS of 4.34 GB. The overall peak was 9.81 GB, at $(K,N)=(7,26)$
and $\Gamma/\Delta=1.2$.

Each cell starts in a fresh process. Times cover the entire call to
`qdjj_solver.qp_solver.solve`: dimension check, enumeration, sparse assembly,
preconditioned LOBPCG, residual verification and QP weights. We skip named
observables, interpreter startup, model construction and file I/O. There is
no reuse of the basis, matrix or eigenvectors. If the first call takes less
than 0.1 s, the table gives the median of five fresh solves in that process;
otherwise it gives one solve. The records contain every repetition, timings
by stage for the last call and solver versions. Wall times depend on machine
load, particularly at reduced priority.

The timed QP study uses a single worker. The 96 additional DMRG solves
use up to four workers, one per hybridization. Every worker uses one
numerical thread and niceness at least 15. The QP runner checks basis and
solver storage before allocation and limits sparse assembly to 300 million
entries and an estimated budget of 21 GiB. A separate
parent samples the summed resident memory of the process tree about every
0.1 s and stops the worker at 26 decimal GB, leaving 6 GB of headroom below
32 GB. It also checks the worker's OS high-water mark. Sampling cannot impose
an instantaneous kernel limit.

## Reproduction

From the repository root on macOS or Linux, in a Python environment set up
for [building the solver](../README.md#install):

```sh
python -m pip install -e '.[dmrg,plots,test]' psutil
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
nice -n 15 python -B -m pytest -q convergence/test_study.py
nice -n 15 python -B -m pytest -q -m slow convergence/test_study.py
nice -n 15 python -B -m convergence.run --profile quick
nice -n 15 python -B -m convergence.references --profile quick
nice -n 15 python -B -m convergence.report --profile quick
nice -n 15 python -B -m convergence.run --profile full --dry-run
nice -n 15 python -B -m convergence.run --profile full
nice -n 15 python -B -m convergence.references --profile full --jobs 4
nice -n 15 python -B -m convergence.report --profile full
```

`quick` checks the workflow on small baths at $\Gamma/\Delta=0.4$.
Its $N=6$ reference serves only this test. The additional $N=8,10$ baths
use the full bond dimensions. Use `--gamma 0.8`, for example, to isolate one
parameter set. Omit `--gamma` on the full report to draw all six summary
figures in PNG and SVG formats.

The first calculation saves the timed grid and the reference ladder.
[references.py](references.py) adds only the missing baths. A lock prevents
concurrent study runs. Each completed point is saved atomically under `runs/`.
Repeat the corresponding command to resume with unchanged inputs, worker
count, scripts, solver and environment. Preserve a previous run and any
reviewed `output/` separately before repeating the timed study. The report
requires both grids. For a fresh run, omit `--report` on `convergence.run`
and run `convergence.report` after `convergence.references`.
The report writes the full study under `output/` and quick
results under `runs/quick/output/`. Each `measurements.json` preserves
the original rows, run checksum and software versions. The companion
`bath_measurements.json` links the additional DMRG results to that run
by checksum. The complete environment record stays in `runs/`.

To regenerate the tables and figures from archived measurements alone:

```sh
nice -n 15 python -B -m convergence.report --profile full --archive
```
