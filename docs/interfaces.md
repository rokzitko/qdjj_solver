# Using the solver and saving results

This chapter uses the small installation-test Hamiltonian. Its Python examples
form one session. Begin with the complete setup below; the larger reference
junction is developed in [static calculations](static_calculations.md).

<!-- BEGIN generated: interface-setup (tools/gen_docs.py) -->
```python
from qdjj_solver import Sector, cosh_grid, reference_model, solve


bath = cosh_grid(pairs=1, delta=1.0, bandwidth=5.0)
h = reference_model(bath, u=1.6, gamma=0.3, phi=0.8, compress=False)
sector = Sector(parity=1, twice_sz=1)
qp = solve(h, cutoff=2, sector=sector, backend="qp")
print(qp.energies, qp.qp_weights)

assert abs(qp.energies[0] - (-0.2950595967187083)) < 1e-10
assert max(qp.residuals) < 1e-9
assert abs(qp.qp_weights[0].sum() - 1) < 1e-12
```
<!-- END generated: interface-setup -->

For the DMRG examples, install the `dmrg` extra and add:

<!-- docs-test: requires dmrg -->
```python
mps = solve(h, sector=sector, backend="dmrg",
            options={"eigenpairs": 2, "chi_max": 32, "require_convergence": True})
```

## Calculations in Python

Import model constructors and the functions `solve`, `save_result`, and
`load_result` from `qdjj_solver`. Their arguments are:

```text
solve(hamiltonian, cutoff=None, sector=Sector(), options=None, initial=None, *, backend="qp")
save_result(result, path, save_states=False)
load_result(path)
```

- `solve` returns the calculated `Eigenstates`. Supply the physical `Hamiltonian`
  as `hamiltonian` and the conserved quantum numbers as `sector`. Choose the
  method with `backend="qp"` or `"dmrg"`. `options=None` uses default numerical
  settings; a dictionary changes individual settings. A `SolverOptions` object
  must come from the chosen solver's module.
- `save_result` saves energies, observables, calculation settings, and diagnostics
  to a filename ending in `.json`. Set `save_states=True` to save the wavefunctions
  in a companion file. The function returns `None`.
- `load_result` reconstructs QP or DMRG `Eigenstates` from the JSON and its
  companion wavefunction file. It also reads the earlier QP result format.

The modules `qdjj_solver.qp_solver` and `qdjj_solver.dmrg_solver` also provide
their own `solve` and `SolverOptions`. When calling either module's `solve`
directly, use its `SolverOptions`; the top-level `qdjj_solver.solve` additionally
accepts a dictionary. Starting states are described [below](#starting-states-and-continuation).

Sector labels, bath level counts, QP cutoffs and integer settings of the QP
and Floquet solvers accept Python and NumPy integers. For integer DMRG settings
use Python integers. Booleans and floats such as `True` and `1.0` are rejected
in these fields. The solver `seed` must be a nonnegative integer.

### Defaults

| Setting | Python | `qdjj-solver` command |
|---|---|---|
| Numerical method | QP | QP |
| QP cutoff | `None`: all bath configurations allowed by the sector | `2` |
| Reference-model compression | `reference_model(..., compress=True)` | `false` |
| Sector | Odd parity, `twice_sz=1`, unrestricted eta/number | Same |
| Requested eigenstates | `1` | `1` |

Compression applies only to eligible symmetric reference models. Use
`compress=False` explicitly in Python when the full finite-bath spectrum is
intended. DMRG always requires `cutoff=None`, and its default
`require_convergence=False` returns diagnostics even for coarse, unconverged calculations.
Set `require_convergence=True` for calculations that must meet all convergence
checks for the finite Hamiltonian. QP results must always pass the projected-residual and orthonormality checks.

### QP solver options

Use `qdjj_solver.qp_solver.SolverOptions` or a dictionary of its fields. All fields, defaults and
units are listed in the [option reference](reference/options.md#qp-solver).

Requesting all or all but one eigenpair forces dense diagonalization. Check
[the selected method and storage](qp_workflow.md#choose-an-eigensolver) before
requesting many states.

### DMRG solver options

Use `qdjj_solver.dmrg_solver.SolverOptions`; this requires installation with `[dmrg]`. All fields,
defaults and units are listed in the [option reference](reference/options.md#dmrg-solver).

Require `min_sweeps <= max_sweeps` and, with the mixer enabled,
`mixer_sweeps < min_sweeps`. `require_convergence=True` requires residual
evaluation. Disabling residuals leaves `finite_problem_converged=False`.
Residual evaluation has its own temporary memory cost, described in
[numerics](numerics.md#residuals-and-convergence-checks).

The local Lanczos threshold `lanczos_probability_tolerance` (TeNPy's `P_tol`, default
`1e-14`) is independent of `energy_tolerance` and of the residual tolerance
`residual_tolerance`. The solver derives the local `E_tol` from `energy_tolerance`
and the search shift. It disables TeNPy's adaptive updates of both local
tolerances based on truncation error. Saved results record the input settings
in `metadata["options"]`. Check the full-state residual explicitly.

### Results and transitions

The fields of both result types are listed in the [result reference](reference/results.md):
`energies`, `residuals`, `observables`, `hamiltonian`, `metadata` and `timings` for both
methods; `vectors`, `basis` and `qp_weights` for QP; `states` and `prepared` for DMRG. State indices
are zero-based.

Named observable definitions and units are in the [observable reference](reference/observables.md).
For QP, all named observables are measured by default; the backend's `solve` and
`QPWorkspace.solve` accept `observables` to select a subset. DMRG's `observables`
option can also select a subset. Residuals measure how well the state satisfies the eigenvalue equation
for the finite Hamiltonian; QP residuals refer to the chosen projected space.

The snippets below continue this chapter's `h`, `sector`, `qp`, and (with the
optional DMRG installation) `mps` calculation. **Functions on DMRG results** return
overlaps or transition matrices with bra eigenstates as rows and ket eigenstates as columns:

```python
gram = mps.overlaps()
matrix = mps.matrix_elements(h.observables["impurity_spin_z"])
```

`bra_result.matrix_elements(operator, ket_result)[i, j]` evaluates
$\langle\mathrm{bra}_i\vert\mathrm{operator}\vert\mathrm{ket}_j\rangle$.
DMRG transition results require identical canonical coordinates, mode ordering,
grouping, and types of conserved quantum numbers. Their values may differ. For example,
both results must use parity-only tensors or both must use parity-plus-spin tensors.
Pass an explicit canonical `FermionOperator`, for example `h.probe("charge")`.
Symmetry-forbidden DMRG transitions can return zero, as for charge between
even and odd states.

**QP results** also provide overlaps and matrix elements. The operator may be a `FermionOperator`
in canonical coordinates or a probe name (`h.probe(name)`; see the
[probe list](reference/observables.md#probes)); any other name selects a model
observable. The ket result may belong to another sector or QP cutoff.

```python
odd = solve(h, cutoff=2, sector=Sector(1, 1))
even = solve(h, cutoff=2, sector=Sector(0, 0), options={"eigenpairs": 2})
addition = odd.matrix_elements("d_up_dagger", even)   # <D|d_up^dagger|S>, <D|d_up^dagger|S*>
pair = even.matrix_elements("current")                 # includes <S|dH/dphi|S*>
```

The QP sector check requires at least one term with the right quantum-number
changes. A label left unrestricted on either side imposes no test. To avoid
counting roundoff from a change of coordinates, a term counts only if its
coefficient magnitude **exceeds** $10^{-12}$ times the largest in the operator.
For Floquet probes this test is applied separately to each harmonic; one
connecting harmonic suffices. This test can reject a small physical component
of a mixed probe. Pass that component separately to study it. The check leaves
the operator coefficients intact, and a permitted matrix element can still vanish.

For single vectors, `ProjectedOperator` gives direct access:

```python
from qdjj_solver.qp_solver import ProjectedOperator

spin = ProjectedOperator(h.observables["impurity_spin_z"], qp.basis)
mean_spin = spin.expectation(qp.vectors[:, 0])
```

`ProjectedOperator(operator, ket_result.basis).transition(bra, bra_basis, ket)`
acts between compatible Fock bases, allowing different sectors and cutoffs.
The caller is responsible for supplying operators and vectors in the same canonical
coordinates, in addition to satisfying the dimension and spin-label checks.
Use `h.physical_operator(electron_operator)` to transform physical electron
operators through an uncompressed model's electron-to-canonical transformation.

### Local orbital density matrices

`orbital_density_matrix` works with both QP and DMRG eigenstates. Orbital and
state indices are zero-based. Its basis is **empty, up, down, up-down**, with
the doubly occupied state defined by creating up before down.

```python
from qdjj_solver import orbital_density_matrix, orbital_density_properties

rho = orbital_density_matrix(qp, orbital=0, state=0)  # shape (4, 4)
properties = orbital_density_properties(rho)
print(properties["empty"], properties["single"], properties["double"])
print(properties["pair_amplitude"], properties["plus"], properties["minus"])
all_rho = orbital_density_matrix(qp, orbital=0, state=None)  # shape (k, 4, 4)
# Equal mixture of a complete two-state multiplet, for a result with k=2:
# mixed = orbital_density_matrix(qp, 0, state=None, weights=[1, 1])
```

`weights` must be real, finite, nonnegative, one per retained state, and have a
positive sum. Supply them with `state=None`. They are normalized to sum one and describe an **incoherent**
mixture. A complete, equally weighted degenerate eigenspace has a
basis-independent RDM; an individual degenerate eigenvector generally does not.
For comparison, [Floquet line strengths](spectroscopy.md#choose-populations-and-line-shape-conventions)
scale with the supplied populations.

`orbital_density_properties` accepts one finite $4\times4$ matrix at a time.
It checks Hermiticity, unit trace and positivity to absolute tolerance $10^{-9}$
without repairing the input. Its dictionary contains:

| Keys | Meaning |
|---|---|
| `empty`, `up`, `down`, `double` | Diagonal probabilities in basis order |
| `single`, `even_weight`, `occupation` | `up + down`, `empty + double` and `single + 2*double` |
| `pair_amplitude` | Complex $F=\rho[3,0]$ |
| `plus`, `minus` | `even_weight/2` plus or minus $`\mathrm{Re}\,F`$ |
| `phase_optimized_plus`, `phase_optimized_minus` | Extremal probabilities as the relative phase varies: `even_weight/2` plus or minus $\lvert F\rvert$ |
| `purity` | $\mathrm{Tr}(\rho^2)$ |

The default `physical=True` transforms physical impurity-electron operators
through the saved coordinate map. The impurity-only eta map also supports
verified paired-mode compression. For a manually constructed canonical-mode
Hamiltonian without an electron map, pass `physical=False` explicitly.
This API concerns impurity orbitals, not arbitrary reservoir subsystems.

`orbital_density_operators(orbital=0, hamiltonian=h)` supplies the canonical
operators for independent measurement or matrix caching. It returns a mapping
`(row,column) -> operator`, where the expectation equals `rho[row,column]`.
Without `hamiltonian`, it returns physical-electron expressions. Composite
projectors are built before QP truncation, preserving vacuum contractions.
See [density-matrix conventions](models.md#local-orbital-density-matrix) for
the signs, coherences, and paired-state probabilities.

### Floquet calculations

Periodic drives of model parameters are described by `PeriodicHamiltonian`,
which samples a model builder over one period:

```python
from qdjj_solver import ParameterDrive, PeriodicHamiltonian, reference_model
from qdjj_solver.qp_solver import floquet_propagator, rwa_model, solve_floquet

periodic = PeriodicHamiltonian.from_parameters(
    reference_model, dict(bath=bath, phi=.8, symmetry=False, compress=False),
    ParameterDrive.cosine("phi", .05), omega=.57)
floquet = solve_floquet(periodic, cutoff=2, sector=sector, options=dict(floquet_cutoff=4, states=2))
```

`solve_floquet`, `floquet_propagator` and `rwa_model` return `FloquetStates`
with quasienergies, harmonic weights, static-state weights and Floquet modes.
`periodic.van_vleck(order)` returns a static high-frequency `Hamiltonian` for
either backend. Options are collected in `FloquetOptions`
([option reference](reference/options.md#floquet-calculations)). Persistence through
`save_result` currently supports static QP and DMRG eigenstates. Conventions, methods, result fields and
convergence checks are described in [Floquet calculations](floquet.md).

### Starting states and continuation

QP iterative solvers accept a finite, nonzero vector of shape `(D,)` in the
target basis ordering. For example, refine the same sector and cutoff with:

```python
continued_qp = solve(h, cutoff=2, sector=sector,
                     options={"method": "sparse", "tolerance": 1e-12},
                     initial=qp.vectors[:, 0])
```

The vector is used by sparse/matrix-free iterations. The block eigensolver also
accepts a starting array of shape `(D, n)` and supplements it with random columns
up to the requested number of states. Dense and Schur methods compute their
states directly. QP continuation across cutoffs requires an [explicit embedding
into the new Fock basis](qp_workflow.md#refine-the-cutoff-at-fixed-bath). A [QP workspace](qp_workflow.md#reuse-preparation-and-check-spectrum-coverage)
reuses compatible preparation and starting states across repeated calculations.

DMRG takes a prior DMRG `Eigenstates` object:

```python
continued_mps = solve(h, sector=sector, backend="dmrg", initial=mps,
                      options={"eigenpairs": 2, "chi_max": 64,
                               "require_convergence": True})
```

The canonical basis, MPS mode ordering and grouping, types of conserved quantum
numbers, and sector must match. Parameter changes are allowed when the
electron-to-canonical transformation remains identical; changing bath nodes
generally changes that transformation. The first trial for each previously
calculated eigenstate uses its previous MPS; other trials remain independent.

## Input files and terminal commands

The `qdjj-solver` command reads a JSON input file, with settings enclosed in
`{...}`. Version 1 accepts the following entries:

| Field | JSON type | When omitted |
|---|---|---|
| `format_version` | Integer `1` | `1` |
| `backend` | String `"qp"` or `"dmrg"` | `"qp"` |
| `cutoff` | Integer from `0` through `h.bath_modes`, or `null` for full space | `2` for QP; `null` for DMRG |
| `model` | Object | [Reference-model defaults](models.md#reference_model), with `compress=false` in `qdjj-solver` |
| `bath` | Object | `{"pairs": 8}` for a reference model; other model kinds specify their own modes/reservoirs |
| `sector` | Object | `{"parity": 1, "twice_sz": 1}`; unrestricted eta/number |
| `solver` | Object | Chosen method's `SolverOptions` defaults |
| `spectrum` | Object | Required by `spectrum`; unused by `solve` |

**Set parity and spin together.** Each missing field keeps its own default.
`{"parity": 0}` still selects `twice_sz=1`, incompatible with even parity.
Use `{"parity": 0, "twice_sz": 0}` for the even $S_z=0$ sector or
`{"parity": 0, "twice_sz": null}` for all even states regardless of spin
projection. The Python equivalents are `Sector(0, 0)` and `Sector(0, None)`.

Unknown top-level keys and unknown settings in the sections used by the
command are reported with their location, such as `model.impurity.terms[0]`.
`solve` ignores the contents of `spectrum`; only `reference` models read
the top-level `bath`. Even unused sections must be JSON objects. Use JSON
`true`/`false` for yes/no settings and integers for the cutoff and sector labels.
Where a bath or model specification accepts `metadata`, that dictionary can
contain your own notes. Place such notes inside the supported bath or model entry.
See the [examples](../examples/README.md).
The command-line option `--backend` overrides the `backend` of the input file. DMRG requires
an omitted or null `cutoff`. Cutoff and solver options must be valid for the selected method,
also when `--backend` overrides it.
The `qdjj-solver` command defaults to QP with cutoff two; Python `solve` defaults instead
to full finite space (`cutoff=None`). DMRG `--resume` names a result JSON with
a companion saved MPS file.

`--resume` initializes a new optimization from the previously saved states;
settings such as `chi_max` and tolerances come from the new configuration. The
saved file supplies completed MPS states as the initial wavefunctions for this
new optimization. The canonical basis, MPS mode ordering and grouping,
sector, and types of conserved quantum numbers must be compatible.
See [`examples/dmrg_refined.json`](../examples/dmrg_refined.json) for a refinement
of [`examples/dmrg.json`](../examples/dmrg.json).

The command uses an uncompressed reference-model bath by default for both
methods. Switching only the method therefore preserves the finite Hamiltonian;
any dark-mode restriction must be requested explicitly with `compress=true`.

### Reproduce a command-line input in Python

`validate_config` checks the version, top-level keys, object types, cutoff
and selected integer and boolean fields. It does not instantiate the model,
sector or solver options. For example, `validate_config({"solver": {"typo": 1}})`
succeeds; constructing the selected backend's options rejects `typo`.
`model_from_config` constructs only the Hamiltonian. For a QP input, reproduce
the unified `solve` command's defaults as follows:

```python
from qdjj_solver.common.io import model_from_config, validate_config

config = validate_config({
    "bath": {"pairs": 1, "bandwidth": 5.0},
    "model": {"u": 1.6, "gamma": 0.3, "phi": 0.8},
})
backend = config.get("backend", "qp")
settings = dict(backend=backend, sector=Sector(**config.get("sector", {})),
                cutoff=config.get("cutoff", 2 if backend == "qp" else None),
                options=config.get("solver", {}))
full_model = model_from_config(config, default_compress=False)
compact_model = model_from_config(config)
assert solve(full_model, **settings).basis.dimension == 31
assert solve(compact_model, **settings).basis.dimension == 10
```

Both counts use cutoff two and the same odd sector. The second call freezes
eligible dark modes because `default_compress=True` in the Python loader.
An explicit `model.compress` takes precedence in both calls. To reproduce a
`--backend` override, change `backend` before resolving the cutoff and options.
Keep an explicit JSON `null` as `None`; it has a different meaning from an
omitted QP cutoff.

### Specify the physical model

Model kinds:

- `reference`: parameters for [`reference_model`](models.md#reference_model), plus a top-level bath.
- `multi-orbital`: `impurity` with `orbitals` and polynomial `terms`, `reservoirs`,
  `tunneling`, and optional `direct` entries with `leads` and `matrix`. An optional
  `direct_derivatives` entry associates observable names with lists in the same contact
  format. Duplicate direct contacts are rejected. Other [`make_model`](models.md#make_model)
  options, including `phases`, `phase_velocities`, `bath_reference`, `eta_basis`,
  `compress_pairs`, and `coefficient_tolerance`, also belong inside `model`.
- `hamiltonian`: the fields of `Hamiltonian.record()`, plus `kind`.

Bath kinds are `cosh-grid` (the default; the arguments of `cosh_grid`), `twisted-grid`
(the arguments of `twisted_grid`), `surrogate` (the arguments of `fit_surrogate`), `chain-expansion` (`levels`, `delta`, `bandwidth` and
the optional boolean `wide_band`), and `discrete` (`xi`, `weights`, `delta`, `bandwidth` and
optional `metadata`). Complex arrays use `{"real": [...], "imag": [...]}`. Impurity
observables may also be given as lists of fermion-operator terms in a multiorbital input
file.

For example, this complete QP input describes two interacting orbitals and two
reservoirs. Its literal impurity terms specify the energy zero; include the
constant explicitly to reproduce the convention of `Impurity.anderson`. Operator indices in `terms` are signed
and one-based, while reservoir indices in `leads` are zero-based:

```json
{
  "format_version": 1,
  "backend": "qp",
  "model": {
    "kind": "multi-orbital",
    "impurity": {
      "orbitals": 2,
      "terms": [
        {"operators": [1, -1], "real": -0.4, "imag": 0.0},
        {"operators": [2, -2], "real": -0.4, "imag": 0.0},
        {"operators": [3, -3], "real": -0.3, "imag": 0.0},
        {"operators": [4, -4], "real": -0.3, "imag": 0.0},
        {"operators": [1, 2, -2, -1], "real": 0.8, "imag": 0.0},
        {"operators": [3, 4, -4, -3], "real": 0.6, "imag": 0.0}
      ]
    },
    "reservoirs": [
      {"kind": "cosh-grid", "pairs": 1, "delta": 1.0, "bandwidth": 5.0},
      {"kind": "cosh-grid", "pairs": 1, "delta": 1.0, "bandwidth": 5.0}
    ],
    "tunneling": [
      [[0.2, 0.0, 0.0, 0.0], [0.0, 0.2, 0.0, 0.0]],
      [[0.0, 0.0, 0.15, 0.0], [0.0, 0.0, 0.0, 0.15]]
    ],
    "phases": [-0.4, 0.4],
    "phase_velocities": [-0.5, 0.5],
    "direct": [{"leads": [0, 1], "matrix": [[0.02, 0.0], [0.0, 0.02]]}],
    "bath_reference": "isolated",
    "eta_basis": false,
    "compress_pairs": false,
    "coefficient_tolerance": 1e-14
  },
  "cutoff": 2,
  "sector": {"parity": 0, "twice_sz": 0},
  "solver": {"eigenpairs": 1}
}
```

The [bath representation guide](bath_representations.md#switching-in-python-and-configuration-files)
provides examples of changing bath representations and reusing saved fits, all generator
parameters, and accuracy/time benchmarks.
The [ChE guide](chain_expansion.md) explains its low-frequency Padé construction
and the density-normalization meaning of `bandwidth` when `wide_band=true`.

### Continuum spectra

`qdjj-solver spectrum input.json --output spectrum.json` computes a probe spectrum from a
discrete initial state into the continuum ([continuum spectra](spectroscopy.md#spectra-into-the-continuum)).
The input file needs at least one bath of kind `twisted-grid` and a `spectrum` block. The command
sets the twist of every such bath; omit `twist` from the input. It uses the QP
backend. The initial `cutoff` must be a nonnegative integer (default two);
`null` is rejected. The top-level `sector` is the default initial sector.

```json
{
  "format_version": 1,
  "model": {"u": 2.0, "gamma": 0.4, "geometry": "single", "symmetry": false},
  "bath": {"kind": "twisted-grid", "pairs": 3},
  "cutoff": 1,
  "sector": {"parity": 1, "twice_sz": 1},
  "spectrum": {"probe": "charge", "omega_max": 5.0, "twists": 16, "estimator": "flow",
               "grid": {"start": 1.0, "stop": 3.0, "points": 41}}
}
```

The `estimator` is `flow` (eigenpairs with flow velocities, the default) or `lanczos`
(continued fractions, requiring a positive numerical `eta`). **For Lanczos,
check `spectrum.metadata.converged` in the output JSON.** The command can save
an unconverged result and exit with status 0 when `max_steps` is exhausted.
Inspect `spectrum.metadata.fractions` and repeat with more steps. The output
stores the estimator's `record()`, the broadened spectrum, the half-set estimate
for even twist counts and, for `flow`, the histogram between consecutive grid points. The
[input reference](reference/configuration.md#continuum-spectrum-block) lists every key and the
[record reference](reference/records.md#continuum-spectrum-record) every output field.

The parser checks even unused estimator settings. Only flow uses `threshold`
and, for `eta="auto"`, `accuracy`. Only Lanczos uses `spectrum.tolerance` and
`spectrum.max_steps`. `solver.tolerance` controls the static eigensolver.
Both estimators [choose eigenpair counts](spectroscopy.md#solver-settings-and-convergence)
and use `omega_max` for the search or convergence test, independently of `grid.stop`.

In `qdjj_solver.common.io`, `spectrum_from_config(config)` resolves sectors
and grid. `twisted_model_factory(config)` returns a callable that varies
**one common twist** on all twisted reservoirs, keeping the others fixed.
To change the output grid, restore `record["spectrum"]` with
`TwistedSpectrum.from_record` for flow or `TwistedResolvent.from_record` for
Lanczos. This cannot recover omitted poles or improve convergence.

## Saved results and reproducibility

For a complete scan, scalar-only analysis and saved-wavefunction workflow, see
[Parameter scans, saved results and reproducible analysis](workflows.md).
The [record reference](reference/records.md) specifies nested fields and companion files.

The JSON format `qdjj-eigenstates`, version 1, contains the numerical method,
energies, residuals, observables, elapsed times, solver settings, symmetry
sectors, Hilbert-space restrictions, and convergence diagnostics. It also saves
the complete Hamiltonian, software versions, and SHA-256 checksums identifying
the Hamiltonian and the solver files used. Wavefunctions are optional and saved
in a separate file. Non-finite JSON numbers are rejected; undefined initial
sweep differences are stored as `null`.
The Python result's `metadata` is stored under `calculation` in JSON, and
`timings` under `timings_seconds`.

`qdjj_solver.common.io.source_provenance()` hashes package files and the
loaded native extension using package-relative paths. Even a docstring edit
changes the source checksum. Compare the individual file hashes in
`implementation.files` to locate differences between installations.

```python
from qdjj_solver import save_result, load_result
save_result(qp, "results/state.json", save_states=True)
restored = load_result("results/state.json")
```

`qdjj_solver.save_result` uses this format for both methods. `load_result`
identifies the method from the saved file and requires the companion
wavefunctions. Results saved without wavefunctions can still be read with
Python's standard `json` module. `restored.backend` is `"qp"` or `"dmrg"`.
The base installation suffices for loading QP states.
To move a calculation, copy its JSON and the companion file named in
`record["state_artifact"]["file"]` together into the destination directory.
Legacy QP records use `state_amplitudes` instead of `state_artifact`. Keep
annotations in a separate file: editing a bound scalar record can prevent
loading its wavefunctions. The loader checks consistency of saved data;
it does not rerun the eigensolver or establish convergence.

The DMRG wavefunction file `state.<unique-id>.mps.h5` is identified by
`kind="tenpy-mps-hdf5"`. Its checksum and recorded basis identify the matching
JSON result and prevent combining files from different saves. Reading the MPS
depends on TeNPy's support for its saved-state format; the JSON remains readable
independently. Use TeNPy MPS files from trusted calculations.

QP wavefunction files have `kind="fock-amplitudes-npz"` and contain energies,
eigenvector columns, Fock occupations, and QP counts. They are read with NumPy's
`allow_pickle=False`. New NPZ files identify the matching JSON by its
`result_sha256` checksum. Loading verifies both file checksums, the energies,
basis ordering, dimensions, and orthonormality. Earlier four-array NPZ files
remain readable, with checksum, energy, and basis checks.

Always obtain the companion filename from the JSON record. Each save uses a
unique wavefunction filename and replaces the JSON only after that file has
been written successfully. A failed save therefore preserves the previous
result. Older wavefunction files remain available for copies of the earlier
JSON. They can be removed once they are no longer needed by a retained result
or a running analysis. An interrupted save may also leave an unused wavefunction
file.

Version 1 allows additional information to be saved. Loading rejects unsupported
JSON or wavefunction-format versions. Reading MPS files also depends on the
installed TeNPy version.

### Compare a legacy QP result with NRG

`qdjj_solver.qp_solver.nrg.compare(reference, result, qp_uncertainty, state=0)`
compares a **single-dot reference model** with externally supplied NRG data.
It takes two decoded dictionaries. Use the version-1 `bcs-qp-eigenstates`
record from `qpsolver solve` or the legacy writer below. The unified
`qdjj-eigenstates` format is rejected. Scalar results suffice.

This example uses **synthetic data** to illustrate the record and the decision
rule. The QP state `qp` is from the installation example at the top of this
chapter. Replace the illustrative NRG value, settings and uncertainties with
independently converged data for a physical comparison.

```python
import json
from pathlib import Path
from qdjj_solver.common.io import write_json
from qdjj_solver.qp_solver.io import save_result as save_legacy
from qdjj_solver.qp_solver.nrg import compare

save_legacy(qp, "results/legacy.json")
legacy = json.loads(Path("results/legacy.json").read_text())
reference = dict(
    format="bcs-qp-nrg-reference", format_version=1,
    status="converged-reference",
    conventions=dict(hybridization="total", phase_bias="phi_R-phi_L",
                     impurity_convention="charge-square",
                     energy_reference="isolated BCS reservoirs subtracted"),
    parameters=dict(u=1.6, gamma=.3, phi=.8, rho_ws=0., rho_wn=0.,
                    detuning=0., field=0., delta=1., bandwidth=5.,
                    geometry="2-reservoir", parity=1, twice_sz=1),
    nrg=dict(version="synthetic", kept_states=1000, Lambda=2., z_values=[.5, 1.],
             temperature_over_delta=0., symmetry="parity and Sz",
             convergence_notes="Format example only; no NRG calculation"),
    observables={"energy": dict(value=-.30, uncertainty=.002)})
write_json("results/reference.json", reference)
report = compare(reference, legacy, qp_uncertainty=.01)
assert report["consistent"]
assert not compare(reference, legacy, qp_uncertainty=.001)["consistent"]
```

The equivalent command, also available as `python -m qpsolver.nrg`, is:

```sh
python -m qdjj_solver.qp_solver.nrg results/reference.json results/legacy.json \
    --qp-uncertainty .01 --state 0 --output results/comparison.json
```

Use the **recorded** geometry (`single-reservoir` or `2-reservoir`), total
hybridization and phase convention shown above. Numerical parameters are
matched with `rtol=1e-12`, `atol=1e-14`. Supply a positive retained-state count,
`Lambda > 1`, nonnegative temperature in gap units, at least one $z$ in $(0,1]$,
software version, symmetry and convergence notes. The helper checks these
declarations; you must establish convergence and identify the same physical
state, including any extra sector restrictions.

Use `energy` (requires matching energy zeros) or names of real scalar
observables present in the QP result. For each, the signed difference is QP
minus NRG. Agreement requires its magnitude to be at most the **sum** of the
two nonnegative absolute uncertainties. Include QP cutoff and bath errors.
One `--qp-uncertainty` applies to every row, so compare quantities with
different units or error budgets separately. A completed comparison exits 0
if all rows agree and 1 otherwise. `--output` saves the report in either case.
Argument errors exit 2; invalid records can raise an exception before a report
is produced.

## Troubleshooting and exit status

Exit codes, common error messages and their remedies are collected in
[troubleshooting](troubleshooting.md).
