# DMRG states and bond-dimension refinement

DMRG represents a correlated state as a matrix-product state (MPS). The bond
dimension limits the entanglement represented by the MPS while retaining all bath-QP numbers.
The same finite `Hamiltonian` can be passed to QP and DMRG. Matching its bath,
coordinates, compression and sector is essential for a meaningful comparison.

## Start with a small reference problem

Install `.[dmrg,plots]` from the source root and run:

```sh
python -B examples/11_dmrg_convergence/run.py --output runs/dmrg-ladder
```

This [complete tutorial](../examples/11_dmrg_convergence/README.md) uses the
physical parameters of the installation test with `symmetry=False` and
`compress=False`. It compares DMRG with full ED of the same finite Hamiltonian.
It records diagnostics at each bond limit, then saves, reloads and continues
the final MPS. The full profile adds
intermediate and final steps:

```sh
python -B examples/11_dmrg_convergence/run.py --profile full --output runs/dmrg-ladder-full
```

Both commands use a fixed seed and one computational thread. Small bond limits
are intentionally inadequate: TeNPy can print truncation/canonical-form notices
at those steps. The saved diagnostics show how the approximation improves. The final
result must pass the residual and empirical-stability checks at the stated
tolerances. All diagnostic messages remain visible throughout the refinement.

## Interpret the refinement sequence

![Energy and residual versus MPS bond limit](../examples/11_dmrg_convergence/expected.png)

The energy discrepancy is relative to full ED on the same bath. The residual
is the norm of the full finite-Hamiltonian eigenvalue equation. Values below
1e-14 are placed at that plotting floor. The two curves quantify different aspects
of finite-Hamiltonian accuracy; bath refinement assesses continuum accuracy.

The first coarse state is inaccurate and marked unconverged; the refined energy
agrees with ED within the checked 1e-9 tolerance. `history.json` records the
requested and actual bond dimensions, energies, charge, residuals and overlap errors for
each completed step. The final assessment is also saved in `results.json`.

## Which controls should be changed?

| Question | Controls and evidence |
|---|---|
| Is the state representation large enough? | Increase `chi_max`; compare energy and the observable being reported |
| Has each optimization converged? | Inspect sweep histories; vary the number of sweeps and local-solver precision |
| Is an excited state reliable? | Use independent trials; inspect energy ordering and the full Gram matrix |
| Is the finite eigenvalue equation satisfied? | Evaluate `residuals`; inspect `finite_problem_converged` |
| Does the bath represent the target continuum? | Refine the bath separately, with fixed physical parameters |

`require_convergence=False`, the default, returns coarse states with their
diagnostics. Use `True` for a calculation that must satisfy finite-problem
criteria. The residual calculation has temporary memory costs and can be more
demanding than an expectation value. Turning it off leaves convergence unverified.

To inspect the MPS layout, use `result.prepared`, a
[`PreparedModel`](reference/api.md#dmrg-backend-qdjj_solverdmrg_solver).
It records the mode permutation `order`, the modes per site `groups` and
the conserved `target_charge`. `qdjj_solver.dmrg_solver.prepare(h, sector)`
constructs the layout without running sweeps. Match `mode_order` and
`group_size` to the solver options when reproducing a saved calculation.

The local Lanczos probability tolerance and the full-state residual tolerance
are distinct. Convergence requires both adequate bond dimension and sufficiently
accurate local solves. Increasing the bond dimension can reveal an optimization precision
limit that was previously hidden by truncation.

## Use the existing refinement helper

This example runs the tutorial's quick refinement and writes `history.json`
and an MPS checkpoint under `runs/dmrg-ladder`. Import `solve` and `SolverOptions`
from `qdjj_solver.dmrg_solver` for the continuation. The top-level `solve`
defaults to QP. Here `exact_solve` names the QP solver used for the full
finite-bath reference.

<!-- BEGIN generated: dmrg-example (tools/gen_docs.py) -->
<!-- docs-test: requires dmrg -->
```python
from pathlib import Path

from qdjj_solver import Sector, cosh_grid, load_result, reference_model, save_result
from qdjj_solver.common.io import numerical_environment, write_json
from qdjj_solver.dmrg_solver import SolverOptions, solve
from qdjj_solver.dmrg_solver.convergence import converge_bond_dimension
from qdjj_solver.qp_solver import solve as exact_solve

profile = "quick"
output = Path("runs/dmrg-ladder")
output.mkdir(parents=True, exist_ok=True)

h = reference_model(cosh_grid(pairs=1, delta=1., bandwidth=5.),
                    u=1.6, gamma=.3, phi=.8, symmetry=False, compress=False)
sector = Sector(1, 1)
exact = exact_solve(h, cutoff=None, sector=sector)
rows = []

def archive(result, entry):
    row = {**entry, "max_actual_bond": max(max(state.chi, default=1) for state in result.states),
           "charge": result.observables["impurity_charge"],
           "gram_error": result.metadata["gram_error"]}
    rows.append(row)
    write_json(output/"history.json", dict(rows=rows, exact_energy=exact.energies[0]))
    print(f"chi={entry['chi_max']:2d} E={result.energies[0]:.12f} "
          f"r={max(result.residuals):.3e} converged={entry['finite_problem_converged']}")

options = SolverOptions(eigenpairs=1, seed_trials=1, seed=1729,
                        max_sweeps=40, min_sweeps=8, mixer_sweeps=4,
                        lanczos_probability_tolerance=1e-22)
chis = [2, 4, 16, 32] if profile == "quick" else [2, 4, 8, 16, 32, 64]
result, assessment = converge_bond_dimension(
    h, chis, sector=sector, options=options, stable_steps=1 if profile == "quick" else 2,
    energy_tolerance=1e-9, observable_tolerance=1e-8, callback=archive)
if not assessment["empirical_convergence"]:
    raise RuntimeError("bond ladder did not converge; inspect history.json")
save_result(result, output/"state.json", save_states=True)
restored = load_result(output/"state.json")
continued = solve(h, sector=sector, options=SolverOptions(
    eigenpairs=1, chi_max=chis[-1], seed_trials=1, require_convergence=True,
    lanczos_probability_tolerance=1e-22), initial=restored)
```
<!-- END generated: dmrg-example -->

`converge_bond_dimension` runs **every** strictly increasing positive integer
in `chi_values`. It overrides `chi_max` at each step, forces `require_convergence=False`
to allow coarse states, and starts the next step from the previous result. It
returns the **last result** and an assessment. Use `callback(result, entry)`
to save intermediate states or diagnostics.

Read `assessment["empirical_convergence"]` as follows:

1. The first calculation establishes a baseline. Each subsequent comparison
   requires `finite_problem_converged` at the **new** bond limit and absolute
   changes at most `energy_tolerance` and `observable_tolerance` for all matched
   states. These are refinement tolerances, separate from `SolverOptions`.
2. Only observables present in both results are compared. `observables=()`
   removes the observable test; `calculate_residuals=False` prevents a positive
   assessment. Use tolerances appropriate to the units of the quantities compared.
3. A failed comparison resets the counter. Only the **final consecutive** run
   of passing comparisons counts. The default `stable_steps=2` requires at
   least three bond limits; a two-point sequence cannot pass. The quick
   tutorial requests one stable comparison and the full profile two.

## Request excited states deliberately

Set `eigenpairs` to the number of low states needed in the selected sector.
TeNPy optimizes them sequentially, projecting out previously found states
with `orthogonal_to` and using a [shifted search Hamiltonian](numerics.md#excited-states-and-search-shift).
Different initial trials can converge to different candidate eigenstates. Inspect the
diagnostics for each state and the overlap matrix, especially near degeneracies. Comparing
retained subspaces is more meaningful than comparing individual eigenvectors
inside an exactly degenerate multiplet.

For each root, `seed_trials` includes the first attempt. Its priority is:

1. A copy of the corresponding `initial` state, if available.
2. For an excited root without a continuation state, the fluctuation of
   `excitation_operator` applied to the preceding root from this solve. Use
   a sector-preserving **model observable** name, e.g. `impurity_charge`.
   The name and symmetry are checked even if continuation takes precedence.
3. A product state if neither seed is available or the fluctuation vanishes
   in the [numerical test](numerics.md#excited-states-and-search-shift).

Further attempts use product seeds, randomized unless `seed_randomization_steps=0`.
With `seed_trials=1` a continued root has no independent trial. Inspect
`metadata["roots"][i]["seed"]` and `["seed_trials"]` to see which starts were
used. The solver chooses the lowest energy among candidates passing the
overlap test (among all candidates if none pass), **before** checking the
selected states' residuals and convergence. A poor seed can produce a
duplicate root. Check the Gram matrix even for a run with small residuals.

`compare_states(previous, current)` maximizes the sum of squared overlap
magnitudes over one-to-one assignments. With unequal state counts it matches
only as many as the smaller set contains. `assignment` lists pairs of previous
and current indices; changes are current minus previous in that order. The
singular values of the overlap matrix are diagnostics outside the pass criteria. Those
singular values are invariant under rotations within the compared retained
subspaces. Establishing the completeness of the low-energy spectrum requires
additional state searches or comparison with an independent reference.

## Save and continue

`save_result(..., save_states=True)` creates JSON plus a named HDF5 companion.
`load_result` checks the record and restores the states; pass that result as
`initial` to a new DMRG solve. The new call supplies its own tolerances and bond
limit. Compatible continuation requires matching canonical coordinates, mode
ordering, grouping, sector and types of conserved quantum numbers.

A checkpoint supplies completed states as initial wavefunctions for a new
optimization. Bath changes usually change the canonical coordinates, so perform a
new optimization when refining the bath. A parameter change is allowed when
those coordinates and the MPS layout remain identical.

The [numerical guide](numerics.md#residuals-and-convergence-checks) explains the
diagnostic definitions, the [option reference](reference/options.md#dmrg-solver)
lists every control, and the [record reference](reference/records.md) specifies
saved fields and companion artifacts.
