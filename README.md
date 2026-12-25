# qdjj_solver

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23104978.svg)](https://doi.org/10.5281/zenodo.23104978)

**Quasiparticle (QP) expansion and density-matrix renormalization group (DMRG)
solvers for superconducting quantum impurities.**

Authors: **Teodor Iličin and Rok Žitko**. License:
[BSD-3-Clause](https://github.com/rokzitko/qdjj_solver/blob/main/LICENSE).

`qdjj_solver` calculates low-lying many-body energies, impurity charge and spin,
Josephson currents, and transition matrix elements for interacting impurities
coupled to superconducting reservoirs. Models can contain one or more impurity
orbitals and several superconducting leads.

Both numerical methods solve the same finite-bath Hamiltonian:

| Method | Approximation and convergence parameter |
|---|---|
| Quasiparticle expansion | Retains all impurity configurations and limits the number of bath QPs. Increase the QP cutoff to check convergence; removing it gives exact diagonalization (ED) of the finite-bath model in the selected symmetry sector. |
| DMRG | Represents the state as a matrix-product state (MPS). Increase the MPS bond dimension and check the optimization to establish convergence for the finite bath. |

Bath discretization is a separate approximation. Small finite models allow
direct comparisons between the two methods and unrestricted ED.
Both backends support static states and matrix elements. **Floquet states and
twist-averaged continuum spectra use the QP backend.** DMRG can also solve a
static effective Hamiltonian obtained from a high-frequency expansion.

The [QP method references](https://github.com/rokzitko/qdjj_solver/blob/main/docs/references.md#qp-variational-method)
describe our Andreev spin-qubit (ASQ) variational theory and its earlier single-impurity and
quantum-dot Josephson-junction formulations.

The Python modules `qdjj_solver.common`, `qdjj_solver.qp_solver`, and
`qdjj_solver.dmrg_solver` provide the common model definitions and the two solvers.

## Find a calculation

| I want to… | Start here |
|---|---|
| Run a checked calculation | [Install and check the environment](https://github.com/rokzitko/qdjj_solver/blob/main/docs/getting_started.md), then [calculate a doublet](#first-calculation) or [run a JSON input](#command-line) |
| Locate a parity transition or calculate a current | [Reproduce the junction spectrum](https://github.com/rokzitko/qdjj_solver/blob/main/examples/01_subgap_states/README.md#run), [set your own parameters](https://github.com/rokzitko/qdjj_solver/blob/main/docs/static_calculations.md#use-a-measured-gap-and-gate-setting) and [locate the crossing](https://github.com/rokzitko/qdjj_solver/blob/main/docs/workflows.md#locate-a-parity-crossing) |
| Decide whether to increase the QP cutoff or the bath size | **[Convergence study and cutoff map](https://github.com/rokzitko/qdjj_solver/blob/main/convergence/README.md#which-parameter-should-i-increase)**: separate both errors against DMRG for the odd doublet |
| Check a new parameter set | [QP dimensions and cutoffs](https://github.com/rokzitko/qdjj_solver/blob/main/docs/qp_workflow.md), [reservoir refinement](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reservoir_workflow.md) and [DMRG bond dimensions](https://github.com/rokzitko/qdjj_solver/blob/main/docs/dmrg.md) |
| Drive a junction or compute a spectrum | [Floquet calculations](https://github.com/rokzitko/qdjj_solver/blob/main/docs/floquet.md) and [spectroscopy](https://github.com/rokzitko/qdjj_solver/blob/main/docs/spectroscopy.md) |
| Look up a function or option | [API and reference tables](#reference) |

## Browser applet

Try the [QD Josephson Junction Explorer](https://qdjj.rok-zitko.workers.dev/)
for interactive QP-expansion calculations of a quantum dot coupled to one or two
superconducting leads. Explore many-body spectra, inspect state composition and
physical observables, run parameter sweeps, and export data and plots.

The numerical solver runs locally in your browser using WebAssembly, with no
installation required.

## Install

Install the current version from [source](https://github.com/rokzitko/qdjj_solver).
Building the native extension requires **Python 3.11+**, a **C++17-capable
compiler**, and **Python development headers** for the interpreter being used.
Install them before running pip:

- **Linux:** GCC or Clang; on Debian/Ubuntu, for example, install
  `build-essential`, `python3-dev` and `python3-venv` (use packages matching your
  Python version).
- **macOS:** Xcode Command Line Tools (`xcode-select --install`).
- **Windows:** Visual Studio C++ Build Tools with the C++ workload and Windows SDK.

Pip obtains CMake and pybind11 as needed, but does **not** install a C++ compiler
or Python development headers.

Use Git to get the source, or unpack a release source archive. Keep the source
directory for the example scripts and inputs; pip installs the package and
commands separately.

```sh
git clone https://github.com/rokzitko/qdjj_solver.git
cd qdjj_solver
```

From the directory containing `pyproject.toml`, create a virtual environment.
On macOS/Linux:

```sh
python3 -m venv .venv
source .venv/bin/activate
```

In Windows PowerShell use `py -3 -m venv .venv` and `.\.venv\Scripts\Activate.ps1`.
Choose **one** command in the activated environment:

| Calculation | Install from the source directory |
|---|---|
| Models, QP, finite-bath ED and the first example | `python -m pip install .` |
| QP with Matplotlib for phase scans | `python -m pip install '.[plots]'` |
| QP and DMRG, including TeNPy and HDF5 for MPS checkpoints | `python -m pip install '.[dmrg]'` |
| Both backends and plotting | `python -m pip install '.[dmrg,plots]'` |

Check `qdjj-solver --version`, then run `python -B examples/quickstart.py`.
If either command fails, see [installation checks](https://github.com/rokzitko/qdjj_solver/blob/main/docs/getting_started.md#check-the-installation).
For an editable development installation see [Contributing](https://github.com/rokzitko/qdjj_solver/blob/main/CONTRIBUTING.md).

## First calculation

```python
from qdjj_solver import Sector, cosh_grid, reference_model, solve

bath = cosh_grid(pairs=1, delta=1.0, bandwidth=5.0)
h = reference_model(bath, u=1.6, gamma=0.3, phi=0.8, compress=False)
sector = Sector(parity=1, twice_sz=1)  # odd parity, S_z = 1/2
qp = solve(h, cutoff=2, sector=sector, backend="qp")
print(qp.energies, qp.qp_weights)

assert abs(qp.energies[0] - (-0.2950595967187083)) < 1e-10
assert max(qp.residuals) < 1e-9
assert abs(qp.qp_weights[0].sum() - 1) < 1e-12
```

`examples/quickstart.py` runs this calculation and exits. To try the subsequent
Python blocks, run the block above in the same Python session first.

The calculation gives the lowest state in one sector of a small finite model.
Here energies are in units of the gap, `gamma=0.3` is the total hybridization
of both leads, and `phi=0.8` is their phase difference in radians. To identify
the global ground state, compare the relevant even and odd sectors.

The bath and many-body settings are:

- `pairs=1`: one mirrored pair of normal-state bath energies, at $+\xi$ and
  $-\xi$, per lead. Increasing `pairs` refines the bath discretization; it does
  not count leads or spin directions.
- `compress=False`: retain all bath modes. In this symmetric model, some linear
  combinations of degenerate bath QP modes have tunnelling amplitudes to the
  impurity that cancel exactly. These "dark" combinations decouple from the
  impurity, although occupying them still costs excitation energy.
  `compress=True` retains the coupled ("bright") combinations and freezes the
  discarded dark modes in their vacuum, omitting states with dark-mode
  excitations. Use `False` when the full finite-bath spectrum is needed.
- `parity=1`: select odd total fermion parity; `0` selects even parity. This
  includes the impurity and both reservoirs, not only the impurity.
- `twice_sz=1`: select total spin projection $S_z=+1/2$, in units where
  $\hbar=1$. This also includes both impurity and reservoir spins.
- `cutoff=2`: allow at most two bath QPs in total across both leads and spins.
  All impurity configurations remain available, subject to the selected total
  sector. `cutoff=None` removes this bath-QP truncation.

The printed output is approximately:

```text
[-0.2950596] [[0.89270561 0.10104019 0.00625420]]
```

`qp.energies` contains the computed many-body energies in the selected sector,
not excitation gaps. By default, `solve` returns only the lowest state.
`qp.qp_weights[i, n]` is the probability of exactly `n` bath QPs in eigenstate
`i`, obtained by summing squared amplitudes of the corresponding configurations;
impurity occupation is not counted. Here the single row gives probabilities
of approximately **89.27%, 10.10%, and 0.63%** for zero, one, and two bath QPs.
Each row sums to one. Odd total parity does not require odd bath-QP number,
because the impurity also contributes to parity.

The assertions check the reference energy, the eigenvalue-equation residual
`qp.residuals`, and normalization of the QP weights. The residual measures
eigensolver accuracy within the truncated space; neither a small residual nor
normalized weights establishes convergence with QP cutoff or bath size.

To continue with DMRG, the `[dmrg]` extra must be installed. If you chose the base
installation, first run `python -m pip install '.[dmrg]'` from the main source
directory, then continue in the same Python session:

```python
import numpy as np

mps = solve(h, sector=sector, backend="dmrg",
            options={"eigenpairs": 2, "chi_max": 32, "require_convergence": True})
exact = solve(h, cutoff=None, sector=sector, options={"eigenpairs": 2})
np.testing.assert_allclose(mps.energies, exact.energies, rtol=0, atol=1e-9)
print(mps.energies, mps.residuals)
print(mps.matrix_elements(h.observables["impurity_spin_z"]))
```

Both methods use the same finite Hamiltonian and energy zero. The first
QP calculation, `qp`, uses cutoff two; `exact` includes every configuration
allowed by the selected symmetry sector. DMRG includes the same modes and
approximates the state through its MPS bond dimension. Eigensolver accuracy,
QP/MPS convergence, and bath convergence must be assessed separately.

To save a result and its wavefunctions, then load them for further analysis:

```python
from qdjj_solver import save_result, load_result

save_result(qp, "results/state.json", save_states=True)
restored = load_result("results/state.json")
```

Python `solve` includes all configurations of the specified finite bath by
default; the `qdjj-solver` terminal command defaults to QP cutoff two.
Set `compress=False` explicitly when constructing a full reference
model in Python. See the
[defaults table](https://github.com/rokzitko/qdjj_solver/blob/main/docs/interfaces.md#defaults)
and [convergence guidance](https://github.com/rokzitko/qdjj_solver/blob/main/docs/numerics.md)
before increasing problem sizes.

[Tutorial 00](https://github.com/rokzitko/qdjj_solver/blob/main/examples/00_first_calculation/README.md)
provides JSON inputs and reference outputs for these calculations.
Run `python -B examples/00_first_calculation/run.py` for QP with the base installation.
With the `[dmrg]` extra installed, add `--profile full` for all three
calculations (QP expansion, DMRG and exact diagonalization).

For a junction whose ground state **changes parity** as the phase varies, run
`python -B examples/01_subgap_states/run.py`. The base installation suffices.
[Tutorial 01](https://github.com/rokzitko/qdjj_solver/blob/main/examples/01_subgap_states/README.md)
uses a different bath and dot; expect `critical_phase` near `1.843` radians
at cutoff two. The [phase scan](https://github.com/rokzitko/qdjj_solver/blob/main/docs/workflows.md)
shows how to repeat this calculation with your own JSON input.

## Command line

To specify a calculation in an input file, save the following text as
`model.json` in your working directory. This example requires only the base
installation:

```json
{
  "format_version": 1,
  "backend": "qp",
  "model": {"kind": "reference", "u": 1.6, "gamma": 0.3, "phi": 0.8, "compress": false},
  "bath": {"kind": "cosh-grid", "pairs": 1, "bandwidth": 5.0},
  "cutoff": 2,
  "sector": {"parity": 1, "twice_sz": 1},
  "solver": {"eigenpairs": 2}
}
```

```sh
qdjj-solver solve model.json --output results/qp.json --save-states
```

The command creates the output directory and prints a lowest energy near
`-0.2950595967`. It saves the energies and calculation settings in JSON, and the
wavefunction coefficients in a companion NumPy file (NPZ). Load the result with
`load_result("results/qp.json")`.

### Repository examples and DMRG continuation

The following commands use input files supplied with the source code; run them
from the main source directory. The DMRG solve and `--resume` commands require
the `[dmrg]` extra: install it first with `python -m pip install '.[dmrg]'`.

```sh
qdjj-solver solve examples/qp.json --output results/repository-qp.json --save-states
qdjj-solver solve examples/dmrg.json --output results/dmrg.json --save-states
qdjj-solver solve examples/dmrg_refined.json --resume results/dmrg.json --output results/refined.json --save-states
```

`dmrg_refined.json` raises `chi_max` from 32 to 64, permits more sweeps, and tightens
energy and residual tolerances. `--resume` starts a new optimization from the
saved, completed MPS states using the new settings. This small example normally
already converges at bond dimension 32; the same procedure is useful for larger models.

`qdjj-solver` saves both methods' results in a common JSON format. Wavefunctions
are saved separately as NPZ files for QP calculations and TeNPy HDF5 files for
DMRG. Keep the JSON and its named wavefunction file together when copying a
calculation.

## Documentation

The documentation has three parts, each with its own purpose. The release workflow
also publishes the user/reference handbook and physics manual as **versioned PDFs**;
see [PDF editions and local builds](https://github.com/rokzitko/qdjj_solver/blob/main/docs/user_manual.md).

- **User and developer manual**: how to run, check, save and extend calculations. Its pages are
  the Markdown files listed below; they can be read on GitHub or built into a website with
  `python -m pip install '.[dmrg,docs]'` and `python -m sphinx -c docs -b html . build/docs`.
  The separate PDF uses the same canonical guide and reference sources, with
  complete calculation workflows and selected convergence evidence.
- **[Physics manual](https://github.com/rokzitko/qdjj_solver/blob/main/docs/manual/README.md)** (LaTeX, PDF): the models, equations, methods and
  physical interpretation, with worked examples.
- **[Tutorials](https://github.com/rokzitko/qdjj_solver/blob/main/examples/README.md)**: runnable, checked calculations that accompany the
  physics manual.

### User guide

- [Installation and a first checked calculation](https://github.com/rokzitko/qdjj_solver/blob/main/docs/getting_started.md)
- [Static states, observables and transitions](https://github.com/rokzitko/qdjj_solver/blob/main/docs/static_calculations.md)
- [Choosing and refining reservoirs](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reservoir_workflow.md)
- [QP calculations, memory estimates and observable convergence](https://github.com/rokzitko/qdjj_solver/blob/main/docs/qp_workflow.md)
- [Parameter scans and reproducible saved results](https://github.com/rokzitko/qdjj_solver/blob/main/docs/workflows.md)
- [DMRG refinement](https://github.com/rokzitko/qdjj_solver/blob/main/docs/dmrg.md) and [custom models](https://github.com/rokzitko/qdjj_solver/blob/main/docs/custom_models.md)
- [Tutorial 00: the first calculation with inputs and reference outputs](https://github.com/rokzitko/qdjj_solver/blob/main/examples/00_first_calculation/README.md)
- [Models, units, sectors, and observables](https://github.com/rokzitko/qdjj_solver/blob/main/docs/models.md)
- [Python functions, input files, and saved results](https://github.com/rokzitko/qdjj_solver/blob/main/docs/interfaces.md)
- [Floquet calculations, matrix elements, and spectra](https://github.com/rokzitko/qdjj_solver/blob/main/docs/floquet.md)
- [Probe spectra, including spectra into the quasiparticle continuum](https://github.com/rokzitko/qdjj_solver/blob/main/docs/spectroscopy.md)
- [Bath representations: parameters, convergence, and precision/time benchmarks](https://github.com/rokzitko/qdjj_solver/blob/main/docs/bath_representations.md)
- [Padé chain-expansion reservoirs](https://github.com/rokzitko/qdjj_solver/blob/main/docs/chain_expansion.md)
- [Numerical methods and convergence](https://github.com/rokzitko/qdjj_solver/blob/main/docs/numerics.md), including a
  [worked parity, excitation, and current calculation](https://github.com/rokzitko/qdjj_solver/blob/main/docs/numerics.md#worked-parity-and-current-example)
- [QP-cutoff convergence: energy, local moment, charge probabilities, and dot–lead spin correlation](https://github.com/rokzitko/qdjj_solver/blob/main/docs/qp_convergence.md)
- [Troubleshooting](https://github.com/rokzitko/qdjj_solver/blob/main/docs/troubleshooting.md)

### Reference

For rendered Python signatures and class methods, open the **API reference**
in the [User's Guide and Reference Manual PDF](https://github.com/rokzitko/qdjj_solver/blob/main/docs/user_manual.md#download-a-matching-edition)
or `build/docs/docs/reference/api.html` after the HTML build above. GitHub
displays the [API page source](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/api.md)
with Sphinx directives. The following tables can be read directly on GitHub:

- [Model/drive constructors](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/models.md),
  [JSON configuration](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/configuration.md) and
  [saved records and artifacts](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/records.md)
- [Options](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/options.md),
  [results](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/results.md), [command line](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/cli.md),
  [observables and probes](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/observables.md),
  [conventions](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/conventions.md) and
  [from the equations to the code](https://github.com/rokzitko/qdjj_solver/blob/main/docs/reference/concordance.md)
- [Citation and method references](https://github.com/rokzitko/qdjj_solver/blob/main/docs/references.md)

### Research results

- **[QP cutoff versus bath size: convergence of the lowest odd doublet](https://github.com/rokzitko/qdjj_solver/blob/main/convergence/README.md)**.
  At four hybridizations this study separates QP truncation from bath error,
  shows where they cancel and compares QP and DMRG runtimes. The scripts,
  plots and tables in `convergence/` are available in the Git checkout only;
  they are excluded from source distributions and wheels.
- [Ten literature reproductions](https://github.com/rokzitko/qdjj_solver/blob/main/applications/README.md), with inputs, parameter mappings and comparisons to published data
- [Large-hybridization study: 2QP, 4QP, 6QP and DMRG through Gamma/Delta = 10](https://github.com/rokzitko/qdjj_solver/blob/main/large_Gamma/README.md)
- [Independent NRG comparisons](https://github.com/rokzitko/qdjj_solver/blob/main/NRG_comparisons/README.md), starting with [test 1](https://github.com/rokzitko/qdjj_solver/blob/main/NRG_comparisons/test1/README.md)

### Development

- [Contributing](https://github.com/rokzitko/qdjj_solver/blob/main/CONTRIBUTING.md), [architecture and extension guide](https://github.com/rokzitko/qdjj_solver/blob/main/docs/developer.md) and
  [documentation policy](https://github.com/rokzitko/qdjj_solver/blob/main/docs/documentation.md)
- [Validation and development](https://github.com/rokzitko/qdjj_solver/blob/main/docs/validation.md)
- [Release guide for maintainers and developers](https://github.com/rokzitko/qdjj_solver/blob/main/docs/releases.md)

## Support and contributing

Before opening a [GitHub issue](https://github.com/rokzitko/qdjj_solver/issues),
consult the [troubleshooting and issue-report checklist](https://github.com/rokzitko/qdjj_solver/blob/main/docs/troubleshooting.md).
See [CONTRIBUTING.md](https://github.com/rokzitko/qdjj_solver/blob/main/CONTRIBUTING.md)
for development setup and the test, style-check (`ruff`), and packaging commands used by
the continuous-integration (CI) checks on GitHub.
Reinstall after changing the native C++ implementation or build configuration.
