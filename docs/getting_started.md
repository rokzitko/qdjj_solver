# Installation and a first checked calculation

This chapter explains how to install the package from source and calculate a quantum-impurity
state. It assumes basic Python, including imports, function calls and dictionaries.
The numerical methods are introduced as they are used. The physics
manual explains the Hamiltonian and subgap states; this handbook explains how to
set up and reproduce the corresponding numerical calculation.

## Install the package

Use Python 3.11 or later. Building from source needs a C++17 compiler and the
development headers for that Python interpreter. On Debian/Ubuntu these normally
come from `build-essential` and the matching `python3-dev`; install `python3-venv`
for the virtual environment as well. macOS uses the Xcode
Command Line Tools; Windows uses Visual Studio C++ Build Tools and the Windows
SDK. Install the compiler and headers first; pip supplies CMake and pybind11.

Use Git to obtain the source:

```sh
git clone https://github.com/rokzitko/qdjj_solver.git
cd qdjj_solver
```

If you already have the source, including an unpacked release archive, start
here. The **source root** contains `pyproject.toml`, `src/` and `examples/`.
Keep it for the inputs and scripts: installing the wheel gives you the Python
package and terminal commands. Use the documentation and examples from the
same revision as the installed solver.

In the source root, check the interpreter version, then create and activate
a private environment. Repeat just the activation step in a new terminal.

| Step | macOS/Linux (bash or zsh) | Windows PowerShell |
|---|---|---|
| Check for Python 3.11 or newer | `python3 --version` | `py -3 --version` |
| Create | `python3 -m venv .venv` | `py -3 -m venv .venv` |
| Activate | `source .venv/bin/activate` | `.\.venv\Scripts\Activate.ps1` |

Use the activated `python` for pip and for calculations. Choose one command:

- `python -m pip install .` for the base package (models, QP and finite-bath ED).
- `python -m pip install '.[plots]'` for the QP phase scan with Matplotlib.
- `python -m pip install '.[dmrg]'` for both solvers and HDF5 storage of MPS states.
- `python -m pip install '.[dmrg,plots]'` for all the calculations and plots in this guide.

You can add extras later by running the corresponding command in the same
environment. The dot means the current source directory. A regular install
builds a copy; repeat the installation after updating the source.

## Check the installation

Run these commands in the terminal:

```sh
python -m pip check
python -c "import qdjj_solver; print(qdjj_solver.__version__, qdjj_solver.__file__)"
qdjj-solver --version
```

Expect no broken dependencies, the same version twice and, for the regular
installation above, a module path inside `.venv`. If the terminal cannot find
`qdjj-solver`, use `python -m qdjj_solver.cli --version`. The same substitution
works for `solve` and `spectrum`. See [installation problems](troubleshooting.md#installation-and-example-files).

Run the examples below from the source root. Paths you supply, including
`--output`, are relative to the working directory unless absolute. The scripts
find their bundled inputs relative to the script itself.

## Calculate one state

The following code is generated from the complete, independently runnable
[`examples/quickstart.py`](../examples/quickstart.py). Copy it into a Python
session, or run `python -B examples/quickstart.py`.

<!-- BEGIN generated: quickstart (tools/gen_docs.py) -->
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
<!-- END generated: quickstart -->

The output contains one energy followed by the probabilities of zero, one and
two bath quasiparticles. They are approximately 89.27%, 10.10% and 0.63% here.
The script checks the energy against its finite-model reference, the residual
of the eigenvalue equation, and normalization of those probabilities.

An **object** stores related information: `bath` holds a discretized reservoir,
`h` holds the finite Hamiltonian, `sector` identifies allowed quantum numbers,
and `qp` holds the numerical result. A **backend** is the numerical method used
to solve that same Hamiltonian. The top-level `solve` selects one with `backend`.

| Input | Meaning in this calculation |
|---|---|
| `pairs=1` | Two signed normal levels per lead, each with two spin modes |
| `delta=1` | Energy unit: the superconducting gap |
| `bandwidth=5` | Normal-state half-bandwidth |
| `gamma=0.3` | Total hybridization, shared equally by the two leads |
| `compress=False` | Retain the full declared finite bath, including dark modes |
| `Sector(1, 1)` | Odd total parity and total spin projection +1/2 |
| `cutoff=2` | At most two bath QPs; all impurity configurations are retained |

The reported energy is the many-body energy of a state in the selected sector.
Excitation energies are differences between state energies, and identifying the global
ground state requires comparison with the other relevant sectors. The projected residual
measures eigensolver accuracy within the chosen space; cutoff and bath refinement assess
the accuracy of the approximations defining that space.

## Run the same case through an input file

Tutorial 00 supplies complete inputs for QP, unrestricted same-bath ED and DMRG:

```sh
qdjj-solver solve examples/00_first_calculation/input/qp.json --output results/first.json --save-states
```

Expect `State 0: E=-0.2950595967...` and a residual below `1e-9`.
The command creates `results/first.json` and a uniquely named NPZ file.
To check the saved data in a new Python session from the source root:

<!-- docs-test: skip -->
```python
from qdjj_solver import load_result

first = load_result("results/first.json")
print(first.metadata["dimension"], first.energies[0])  # 31, about -0.2950596
print(first.qp_weights[0])
```

`--output` here is a **JSON filename**; the tutorial runners below take an
**output directory**. Give distinct calculations distinct paths. Omitting
`--save-states` leaves a scalar record readable with `json.load`, while
`load_result` needs the companion too.

Python and CLI defaults differ. In particular, Python `solve` defaults to
`cutoff=None`, while the QP CLI defaults to two. Always set consequential numerical
and representation choices explicitly in a scientific calculation. The full
[defaults table](interfaces.md#defaults) lists these differences.

## Compare methods and keep the result

With the base installation, run `python -B examples/sector_convergence.py`.
It compares both parities through full ED for this small bath. The ground state
is odd and the parity-changing excitation costs about $0.2776743\Delta$.
See the [worked example](numerics.md#worked-parity-and-current-example).

With the `dmrg` extra installed, run the full first-calculation tutorial:

```sh
python -B examples/00_first_calculation/run.py --profile full --output runs/first-comparison
```

In `runs/first-comparison/results.json`, `values.exact_energy_0` should be
about `-0.29631249`. The QP cutoff-two result lies `0.00125289` higher.
The tutorial checks DMRG against both ED energies to `1e-9` and requires
`calculation.finite_problem_converged` in `dmrg.json`. Agreement here tests
the finite bath; [bath refinement](reservoir_workflow.md) tests its accuracy
as a continuum approximation. A general DMRG run can
return unconverged states; inspect that flag even after a successful exit.
For your own DMRG input start from [Tutorial 00's DMRG file](../examples/00_first_calculation/input/dmrg.json):
`--backend dmrg` alone leaves an explicit QP cutoff in place and the command fails.

Use the [saved-result workflow](workflows.md) to distinguish scalar-only analysis
from reloading wavefunctions. The latter requires keeping the JSON and its named
companion file together. A **checkpoint** here is a completed saved MPS state
used as the initial wavefunction for a new optimization.

## Choose your next route

- To calculate subgap states and current, run
  `python -B examples/01_subgap_states/run.py`. This changes to a four-pair
  bath with $U/\Delta=1$ and $\Gamma/\Delta=0.5$. At $\phi=0.8$ the **even**
  state wins. The [static calculation](static_calculations.md) explains the
  input; the [phase scan](workflows.md) follows the change to odd parity.
- To establish accuracy, read [reservoir refinement](reservoir_workflow.md),
  [QP convergence](qp_workflow.md) or [DMRG refinement](dmrg.md).
- To calculate driven spectra, first obtain and interpret the static states,
  then follow [Floquet calculations](floquet.md) and [spectroscopy](spectroscopy.md).
- To look up a parameter, use the [constructor reference](reference/models.md),
  [solver options](reference/options.md) and [input-format reference](reference/configuration.md).
