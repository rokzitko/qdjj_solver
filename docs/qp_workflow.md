# QP calculations and observable-specific convergence

The QP expansion retains every impurity configuration but restricts the total
number of bath quasiparticles. Increasing the cutoff enlarges a variational
space for the **same finite Hamiltonian**, keeping the bath fixed. Diagonalization
optimizes all amplitudes within the retained space, including repeated tunnelling processes.

## Estimate the basis dimension before allocating memory

```python
from qdjj_solver import Sector, cosh_grid, reference_model, solve
from qdjj_solver.qp_solver import dimension

h = reference_model(cosh_grid(pairs=1, bandwidth=5.), u=1.6,
                    gamma=.3, phi=.8, symmetry=False, compress=False)
sector = Sector(1, 1)
for q in [1, 2, 3, 4, h.bath_modes]:
    print(q, dimension(h.nimp, h.spins, q, sector, h.eta_labels))
```

`dimension` counts basis states without constructing them. Use an integer
from zero to `h.bath_modes` **after compression**. A count of zero means an
empty sector; `solve` rejects it. For the full count use `h.bath_modes`;
`solve` also accepts `cutoff=None`. Counts grow combinatorially with bath
size and cutoff, so start with a deliberately small case.

For legacy QP inputs, `qpsolver dimension examples/qp_legacy.json` reports 31
states. The legacy command rejects the `backend` key of a unified input such as
`examples/qp.json`. It also defaults to `compress=true` for reference models,
whereas `qdjj-solver` defaults to `false`. Set compression explicitly when
comparing counts, or use `dimension` on the actual Hamiltonian as above.

After a solve, `result.basis` is the [QP backend's](reference/api.md#qp-backend-qdjj_solverqp_solver)
`FockBasis`. Its `occupations()` and `qp_counts()` rows follow the order of
`result.vectors[:, i]` for state `i`. Each occupation row is an array of
unsigned 64-bit words. Canonical mode `j` occupies bit `j % 64` of word
`j // 64`, counting from the least significant bit. The first `h.nimp` modes
are excluded from the bath count. For example, summing squared amplitudes
by QP number recovers the first state's weights:

```python
import numpy as np

result = solve(h, cutoff=2, sector=sector)
weights = np.bincount(result.basis.qp_counts(), weights=abs(result.vectors[:, 0])**2,
                      minlength=3)
np.testing.assert_allclose(weights, result.qp_weights[0], rtol=0, atol=1e-12)
```

## Choose an eigensolver

For dimension $D$ and `eigenpairs` $k$, check the following in order:

1. Require $1\le k\le D$. `schur` requires cutoff two and $k=1$.
2. `auto` selects `dense` through $D=128$, `sparse` through $D=400000$,
   then `matrix-free`. It does not retry another method on a memory error.
3. If $D\le k+1$, even an explicit iterative request becomes `dense`.
   Otherwise `block` and `sparse-block` require $D\ge 5k$; for a smaller
   problem choose `dense` explicitly.

Use `preflight` with the backend's `SolverOptions` to check the sector and
estimate storage without enumerating kets. Include the intended `initial`
array: even a complex array with zero imaginary parts selects complex arithmetic
for a real Hamiltonian.

```python
from qdjj_solver.qp_solver import SolverOptions, solve as qp_solve
from qdjj_solver.qp_solver.solver import preflight

plan = preflight(h, 2, sector, SolverOptions(method="sparse", eigenpairs=30))
assert plan["dimension"] == 31 and plan["method"] == "dense"
print(plan["estimated_peak_bytes"], plan["real"])
```

`estimated_solver_bytes` includes basis and solver workspaces.
`estimated_peak_bytes` adds space for four dense square arrays when dense
diagonalization is selected. A direct solve tests each estimate component
separately against `max_memory_gib`; a workspace checks their sum alongside
live data. Sparse assembly is budgeted separately **during**
the solve: `dense`, `sparse`, `sparse-block` and `schur` first build a sparse
matrix, limited by both `max_nnz` and the remaining `max_memory_gib`. A
successful estimate can therefore be followed by an assembly failure.
`matrix-free` and `block` still need the basis and work vectors. Allow extra
memory for the process and libraries. After solving, check `metadata["method"]`
for the actual selection and `metadata["options"]["method"]` for the request.
See the [option reference](reference/options.md#qp-solver).

For an energy scan, the QP backend can omit named observables. The example below
checks the additional [eta charge](models.md#sectors-and-canonical-coordinates)
for the lowest odd state against a dense calculation at the same cutoff:

```python
junction = reference_model(cosh_grid(3), u=2., gamma=.4, symmetry=True, compress=True)
odd = qp_solve(junction, 3, Sector(1, 1, 1), SolverOptions(method="dense"), observables=())
charged = qp_solve(junction, 3, Sector(1, 1, 1, eta_charge=1),
                   SolverOptions(method="sparse-block"), observables=())
assert abs(odd.energies[0] - charged.energies[0]) < 1e-11
assert abs(abs(odd.overlaps(charged)[0, 0]) - 1.) < 1e-10
print(odd.basis.dimension, charged.basis.dimension, charged.metadata["nnz"])
```

`sparse-block` stores the projected Hamiltonian in compressed sparse row form.
For a real matrix with 32-bit indices, the final arrays use 12 bytes per nonzero
plus four bytes per row pointer. Assembly, basis storage and iterative vectors
require additional memory. Use `block` for matrix-free LOBPCG.

## Refine the cutoff at fixed bath

```python
exact = solve(h, cutoff=None, sector=sector)
for q in [1, 2, 3, 4]:
    state = solve(h, cutoff=q, sector=sector)
    print(q, state.energies[0], state.residuals[0],
          state.observables["impurity_spin_z"][0], state.qp_weights[0, -1])
    assert state.energies[0] >= exact.energies[0] - 1e-10
```

For nested spaces and an accurately solved ground state of one sector, the
energy approaches the finite-space value from above. Differences between two
sector energies can approach their converged values from either side. A parity-transition
location can therefore move even when both absolute energies look stable.

The projected residual measures eigensolver accuracy for $P_q H P_q$.
Comparing successive cutoffs measures the effect of including additional QP
configurations in the variational space.

To start the next iterative solve from the previous state, apply the identity
between bases. Matching kets receive their old amplitudes and new kets receive
zero. Appending zeros to the old array would assume the old row order is a
prefix of the new one.

```python
from qdjj_solver import FermionOperator
from qdjj_solver.qp_solver import FockBasis, ProjectedOperator

coarse = solve(h, cutoff=1, sector=sector)
target = FockBasis(h.nimp, h.spins, 2, sector, h.eta_labels)
identity = ProjectedOperator(FermionOperator.scalar(1.), coarse.basis)
start = identity.action_between(coarse.vectors[:, 0], target)
assert (coarse.basis.dimension, target.dimension) == (9, 31)
np.testing.assert_allclose(np.linalg.norm(start), 1., rtol=0, atol=1e-12)
fine = solve(h, cutoff=2, sector=sector, initial=start, options={"method": "sparse"})
np.testing.assert_allclose(np.vdot(fine.vectors[:, 0], start),
                           fine.overlaps(coarse)[0, 0], rtol=0, atol=1e-12)
```

The identity here assumes identical canonical modes. A different bath or
Bogoliubov transformation generally invalidates it. In the reverse direction
the operation projects out the extra configurations and can give a zero vector.
ARPACK takes a finite nonzero vector of shape `(D,)`. LOBPCG also accepts a
nonzero `(D, n)` block, uses at most the first $k$ columns and initializes missing
or zero columns randomly. Dense and Schur solutions need no starting vector.

## Reuse preparation and check spectrum coverage

`QPWorkspace` reuses compatible bases, projected operators and matrices within
a memory budget. Dense calculations can reuse the complete eigensystem when
the requested number of states or measured observables changes:

```python
from qdjj_solver.qp_solver import ExecutionContext, QPWorkspace, SolverOptions

workspace = QPWorkspace(max_memory_gib=0.1)
options = SolverOptions(method="dense", eigenpairs=2)
events = []
prepared = workspace.solve(h, cutoff=2, sector=sector, options=options,
                           context=ExecutionContext(progress=events.append))
reused = workspace.solve(h, cutoff=2, sector=sector, options=options,
                         observables=["impurity_spin_z"])
np.testing.assert_allclose(reused.energies, prepared.energies, rtol=0, atol=1e-12)
assert reused.metadata["reuse"]["eigensystem"]
assert not prepared.vectors.flags.writeable

spin = workspace.project_operator(h, 2, sector, h.probe("spin_z"))
np.testing.assert_allclose(spin.expectation(reused.vectors[:, 0]),
                           reused.observables["impurity_spin_z"][0], atol=1e-12)
edge = float((prepared.energies[0] + prepared.energies[1])/2)
count = workspace.count_below(h, 2, sector, edge, margin=1e-8)
print(count)  # below/through count states at the two boundaries edge +/- margin
assert count["status"] == "checked" and count["below"] == count["through"] == 1
workspace.clear()
```

The workspace maintains three caches, each limited by `max_entries` (16 by default):

- Basis enumeration depends on `nimp`, `spins`, `eta_labels`, sector and
  resolved cutoff. A coefficient change can reuse the enumeration.
- Prepared problems also require the full Hamiltonian fingerprint, including
  observables and metadata. `prepare(h, cutoff, sector, options)` checks the
  budget and prepares the basis and counts. `solve` additionally constructs
  the projected Hamiltonian. After either call, `project_operator` caches a
  canonical operator by its terms in that source basis.
- Automatic starting states require matching basis parameters and canonical
  coordinates. With `initial=None`, request `sparse` or `matrix-free` explicitly
  to reuse the first vector, `block` or `sparse-block` to reuse the block.
  `auto` skips this lookup even when it selects ARPACK.

Each supplied or reused nonzero vector is mixed with a random
vector of relative norm 0.1, controlled by `SolverOptions.seed`. This lets the
iteration reach a lower state of a different symmetry after a level crossing,
even when the previous state remains an exact eigenstate. A small residual
alone cannot establish that all lower levels were found.

Returned numerical arrays are read-only snapshots. The workspace budget
(default 0.5 GiB) covers `live_bytes` plus estimated working storage and can
reduce the solver's own limit. Eviction or `clear()` cannot free results still
held by the caller. For additional arrays, pass e.g. `retained=lambda: [data]`;
the callback returns an iterable of objects, **not** a byte count.
`reserve(estimated_bytes)` checks space for a temporary allocation, evicting
entries or raising `MemoryError` as needed. It does not hold that space for
future calls. Inspect `metadata["reuse"]` and `metadata["workspace"]` for the
last solve's reuse flags and cumulative counters.

`ExecutionContext` sends `progress(event)` a dictionary with `stage`, `elapsed`
(seconds since context creation) and stage-specific details. `interval=0.1`
throttles repeated events in the same stage. `cancelled()` is still checked
at every checkpoint; a true return raises `CalculationCancelled`, a subclass
of `KeyboardInterrupt`. Catch it explicitly (`except Exception` misses it).
Long library calls can delay cancellation until the next checkpoint. Native QP
loops also check Python signals. Completed results remain usable.

`count_below` requires a prepared problem and a positive `margin` in energy
units. With a cached full dense spectrum, `below` counts energies strictly
below `edge - margin`; `through` counts energies up to and including
`edge + margin`. Their difference counts levels in the closed interval. This
works even with `count_limit=0`. Otherwise the projected Hamiltonian must be
available. For dimensions within `count_limit` (default 512) and the memory
budget, dense Hermitian LDL factorizations check both boundaries. A nearly
singular boundary can prevent a count; move the boundary into a gap. Inspect `status`:
`"unavailable"` means a resource or preparation limit, and `"unresolved"` means
the boundary count could not be validated. A checked count concerns this finite
bath and QP cutoff; it does not determine continuum accuracy.

## Decide which accuracy matters

Choose a tolerance for the reported quantity before claiming convergence. For
an excitation, compare excitation differences; for a current, compare the
phase derivative; for a correlation, compare the correlation itself. Assess
wavefunction and observable accuracy through their own convergence checks.

The [observable-convergence study](qp_convergence.md) provides a useful example:

![Observable convergence in the archived QP-cutoff study](benchmarks/qp_convergence/observables.svg)

That study uses a different junction from the installation example: interaction
two, total hybridization 0.4, half-bandwidth 100 and phase $3\pi/5$, in a selected
odd eta sector with dark modes frozen. Its full report specifies finite-bath
and MPS checks. At two QPs the local-spin discrepancy is about 1.52%, while the
dot–bath spin-correlation magnitude differs by about 32.46%. Those are properties
of that recorded case; determine the cutoff error for each new parameter regime.

The probability at the QP cutoff is a useful diagnostic of the state composition.
Observable-error estimates require explicit refinement: enlarging the space changes
amplitudes already retained, and observables can connect QP sectors through coherent
matrix elements. Store the distribution alongside the refinement results.

## Choose between a larger cutoff and a finer bath

The **[doublet convergence study](https://github.com/rokzitko/qdjj_solver/blob/main/convergence/README.md)**
in the Git checkout varies both parameters. At each number $N$ of signed
levels per lead, compare the QP energy with the same-bath DMRG energy $D_N$.
Then compare $D_N$ with the study's continuum estimate $D_{40}$. These
signed differences can cancel. At $N=18$ a higher cutoff can improve the
finite-bath energy while moving it farther from $D_{40}$. The
[cutoff map](https://github.com/rokzitko/qdjj_solver/blob/main/convergence/README.md#which-parameter-should-i-increase)
shows which contribution dominates and flags unresolved differences.
The map concerns the energy of the lowest odd doublet, including where the
singlet is the ground state. Repeat the comparison for other observables.

## Recognize numerical rather than truncation failures

- Increase `ncv` or `maxiter` to converge the iterative solver before assessing
  the QP-cutoff error.
- At exact degeneracy, a single-vector iteration can miss repeated eigenvalues.
  Resolve symmetries or compare the complete subspace with a small dense reference calculation.
- For an empty or incompatible sector, check the model's symmetries and choose
  compatible quantum numbers.
- Requesting most eigenpairs can force dense diagonalization. Estimate storage
  for the actual requested problem, including Floquet harmonic blocks if used.
- Compare states in compatible coordinates and basis orderings. Reusing a previous
  vector after a cutoff change requires an explicit embedding into the new basis.

The [numerical guide](numerics.md) gives eigensolver and residual details. Then
refine the [bath](reservoir_workflow.md) independently, at fixed
physical parameters and adequate many-body convergence.
