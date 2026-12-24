# Convergence of the lowest odd doublet

This study extends [Iličin and Žitko, arXiv:2610.08557v2, Appendix B,
Table I](https://arxiv.org/html/2610.08557v2#A2.T1). It uses the doublet energy in
the table, including when a singlet has lower energy. The two independent
variables are the maximum number $K$ of bath quasiparticles (the paper's $Q$)
and the number $N$ of **signed normal levels per lead**. Each parameter set
has a signed energy-error table, a wall-time table and their two contour plots.

## Results

At all four hybridizations, $(K,N)=(7,24)$ gives a smaller absolute
discrepancy than $(6,32)$ at comparable wall time. The largest discrepancy
falls from $5.20\times10^{-6}\Delta$ to $9.33\times10^{-8}\Delta$.
The links open the full tables and figures. Here $\delta_{K,N}$ is the
signed energy difference from DMRG in gap units and $t_{K,N}$ is the QP
solve time.

| $\Gamma/\Delta$ | $E_{\mathrm{ref}}/\Delta$ | $\delta_{6,32}$ | $t_{6,32}$ (s) | $\delta_{7,24}$ | $t_{7,24}$ (s) | Markdown tables |
|---:|---:|---:|---:|---:|---:|:---|
| [0.4](output/gamma0.4/README.md) | −1.0885207096 | +1.43e-09 | 41.9 | −1.62e-10 | 41.1 | [Errors](output/gamma0.4/error.md) · [Runtime](output/gamma0.4/time.md) |
| [0.8](output/gamma0.8/README.md) | −2.1540900901 | +1.11e-07 | 49.2 | +1.73e-09 | 49.0 | [Errors](output/gamma0.8/error.md) · [Runtime](output/gamma0.8/time.md) |
| [1.2](output/gamma1.2/README.md) | −3.1911956835 | +1.14e-06 | 69.1 | +1.89e-08 | 58.4 | [Errors](output/gamma1.2/error.md) · [Runtime](output/gamma1.2/time.md) |
| [1.6](output/gamma1.6/README.md) | −4.1978493438 | +5.20e-06 | 79.0 | +9.33e-08 | 70.3 | [Errors](output/gamma1.6/error.md) · [Runtime](output/gamma1.6/time.md) |

All 384 increases of $K$ at fixed $N$ lowered the computed energy. At
$\Gamma/\Delta=0.4$, the six $N=32$ energies reproduce Table I to every
printed digit. The largest difference from the [full-precision QP
archive](../docs/benchmarks/qp_convergence/README.md) over both $N=24$ and
$N=32$ was $1.98\times10^{-13}\Delta$.

The largest DMRG energy changes on refining $N$ from 32 to 40 and
$\chi_{\max}$ from 128 to 192 were $1.07\times10^{-11}\Delta$ and
$3.37\times10^{-13}\Delta$, respectively. All four references reached the
empirical reporting floor of $10^{-10}\Delta$. This resolves the $K=6$
discrepancy at $N=32$ left unresolved in Table I. Only one of the 440
points lies within the new resolution: $(7,26)$ at $\Gamma/\Delta=0.4$.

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

For each $\Gamma$ we form

```math
\begin{aligned}
\delta_{K,N}&=\frac{E_{K,N}-E_{\mathrm{ref}}}{\Delta}\\
&=\frac{E_{K,N}-E_{\infty,N}}{\Delta}
+\frac{E_{\infty,N}-E_{\mathrm{ref}}}{\Delta}.
\end{aligned}
```

Here $E_{\infty,N}$ is the exact finite-bath energy without a QP cutoff.
Only the first term is variational and nonnegative. At fixed $N$ the
energies must decrease or stay constant with $K$. At fixed $K$ the bath
error can have either sign. An unusually small discrepancy on a coarse
grid can result from cancellation. The tables retain the signs and flag
unresolved values. The colour scale shows the magnitude; white dots mark
resolved negative discrepancies. White contours interpolate logarithms
between adjacent measured points; they do not fill missing cells.

For example, at $\Gamma/\Delta=0.4$ the $K=7$ energy at $N=24$ is
$6.67\times10^{-12}\Delta$ above DMRG on the **same bath**. The $N=24$
DMRG energy lies $1.68\times10^{-10}\Delta$ below the $N=40$ reference,
accounting for the negative discrepancy in the table. At
$\Gamma/\Delta=1.6$ and $N=18$, increasing $K$ from 8 to 9 lowers the
energy by just $8.60\times10^{-10}\Delta$ while the discrepancy remains
about $-2.59\times10^{-7}\Delta$. Further accuracy then requires refining
the bath.

## Reference and accuracy checks

At each hybridization we run two-site DMRG independently at all six pairs
of $N=24,32,40$ and $\chi_{\max}=128,192$. The reference is the result at
$N=40$, $\chi_{\max}=192$. The DMRG calculation fixes odd parity,
$2S_z=1$ and eta parity $+1$, with no additive-charge or QP-number
restriction. We group equal-energy modes of the same eta label on each
MPS site and place the dot between the two groups of sites. Each solve starts
from two different seeds: a product state and a randomized state. The lower
physical expectation value is retained. The analysis checks the sweep flags
for both seeds, the last three sweep energies of the selected state,
normalization and the residual $r=\lVert(H-E)\psi\rVert$ from an untruncated
MPO application and QR sweep.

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

These are numerical evaluations of the bound, subject to floating-point
roundoff. The projected QP residual tests only the eigensolver in its
truncated space. The bath discretization still requires independent checks.

### Resolution used in the figures

In gap units, let $d_N$ be the larger absolute change from 32 to 40 levels
at fixed $\chi_{\max}$, and $d_\chi$ the larger change from bond dimension
128 to 192 at fixed $N=32,40$. Let $d_s$ be the largest two-seed spread
over all six solves and $d_T$ the larger Temple bound at $N=32,40$ with
$\chi_{\max}=192$. The empirical resolution is

```math
\epsilon_{\mathrm{ref}}=\max\left(10^{-10},4(d_N+d_\chi+d_s+d_T)\right).
```

This reporting convention is an empirical estimate of stability under
refinement. It gives no rigorous bound on the continuum error. We reject a
resolution above $10^{-8}$ and mark $|\delta_{K,N}|\le\epsilon_{\mathrm{ref}}$
as unresolved. The $N=24$ data provide a coarser check and permit direct
comparison with Appendix B. For $\Gamma/\Delta=0.4$ the six $N=32$ QP
energies must reproduce the published digits and the reference must agree
with the paper's $-1.08852071(1)$.

## Timing and memory

The measurements use an Apple M1 Max (arm64, macOS) with `qdjj_solver` 0.5.0.
The 440 QP points took 38.8 minutes including repetitions, and the 24 DMRG
calculations took 59.9 minutes including both starts. These sums count solver
calls only. The largest sampled process-tree RSS was 9.81 GB, at
$(K,N)=(7,26)$ and $\Gamma/\Delta=1.2$.

Each cell starts in a fresh process. Times cover the entire call to
`qdjj_solver.qp_solver.solve`: dimension check, enumeration, sparse assembly,
preconditioned LOBPCG, residual verification and QP weights. We skip named
observables, interpreter startup, model construction and file I/O. There is
no reuse of the basis, matrix or eigenvectors. If the first call takes less
than 0.1 s, the table gives the median of five fresh solves in that process;
otherwise it gives one solve. The records contain every repetition, timings
by stage for the last call and solver versions. Wall times depend on machine
load, particularly at reduced priority.

The runner uses a single worker, one numerical thread and niceness at least
15. It checks basis and solver storage before allocation and limits sparse
assembly to 300 million entries and an estimated budget of 21 GiB. A separate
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
nice -n 15 python -B -m convergence.run --profile quick
nice -n 15 python -B -m convergence.report --profile quick
nice -n 15 python -B -m convergence.run --profile full --dry-run
nice -n 15 python -B -m convergence.run --profile full --report
```

`quick` checks the workflow on small baths at $\Gamma/\Delta=0.4$.
Use `--gamma 0.8`, for example, to isolate one parameter set. A lock
prevents concurrent study runs. Each completed point is saved
atomically under `runs/`. Repeat the run command to resume with unchanged
inputs, scripts, solver and environment. Preserve a previous run and any
reviewed `output/` separately before repeating the timed study. The report
requires a complete grid. It writes the full study under `output/` and quick
results under `runs/quick/output/`. Each `measurements.json` preserves the
numerical rows, the original run checksum and the Python and package
versions. The complete environment record stays in `runs/`.
To regenerate the tables and figures from archived measurements alone:

```sh
nice -n 15 python -B -m convergence.report --profile full --archive
```
