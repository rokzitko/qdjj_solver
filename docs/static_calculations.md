# Static states, observables and transitions

The aim is to find the ground-state parity, the lowest parity-changing and pair
excitations, and the current of a superconducting dot junction. This chapter uses
the reference junction of the physics manual and Tutorial 01. Its finite basis is larger than
that of the installation example, but the calculation remains inexpensive at QP cutoff two.
For a first run, use the [supplied input](#run-the-complete-example). Then
[change the gate setting](#use-a-measured-gap-and-gate-setting) and
[scan the phase](workflows.md#run-a-phase-scan).

## Declare the physical and numerical problem

The shared input is
[`examples/01_subgap_states/input/reference.json`](../examples/01_subgap_states/input/reference.json).
It is also a complete unified-CLI input for the even sector. Its physical model
and bath parameters are also used by the tutorial and physics-manual figure scripts.

<!-- BEGIN generated: reference-input (tools/gen_docs.py) -->
```json
{
  "format_version": 1,
  "backend": "qp",
  "bath": {
    "kind": "cosh-grid",
    "pairs": 4,
    "delta": 1.0,
    "bandwidth": 10.0
  },
  "model": {
    "kind": "reference",
    "u": 1.0,
    "gamma": 0.5,
    "phi": 0.8,
    "detuning": 0.2,
    "field": 0.0,
    "symmetry": false,
    "compress": false
  },
  "sector": {
    "parity": 0,
    "twice_sz": 0
  },
  "cutoff": 2,
  "solver": {
    "eigenpairs": 2
  }
}
```
<!-- END generated: reference-input -->

`model` and `bath` define a finite physical Hamiltonian. `sector`, `cutoff` and
`solver` define the calculation performed on it. In particular, changing the
cutoff changes the retained many-body space at fixed bath; bath refinement changes
the finite Hamiltonian approximating the continuum. The labels and units are explained in
[physical models and conventions](models.md).

Here `pairs=4` gives 32 bath spin modes across the two leads. The $S_z=0$
even sector has **546** states at cutoff two and **2,333,606,220** in the
full space. Keep the explicit cutoff when translating this example to Python:
`solve(h, sector=...)` alone requests the latter and exceeds the default
dimension limit. [Count states](qp_workflow.md#estimate-the-basis-dimension-before-allocating-memory)
before increasing the cutoff.

## Run the complete example

With the [base package](getting_started.md#install-the-package) installed, run
from the source root:

```sh
python -B examples/handbook/static.py --output runs/handbook/static
```

The [complete Python script](../examples/handbook/static.py) reads that JSON,
constructs the model, solves even and both odd spin sectors, evaluates matrix
elements and checks the reloaded even energies. In `runs/handbook/static/`:

- `summary.json` contains the supplied `input` and the printed `values`.
  `doublet_splitting` is the absolute separation of the two odd projections.
  `max_residual` covers both even roots and the spin-up odd root.
- `even.json` and its named NPZ companion contain the two even states.
  The script does not save the odd wavefunctions.

For a variant, pass `--input FILE` with an uncompressed reference junction
and an explicit `cutoff`. The script takes the Hamiltonian and cutoff from
the file, but fixes the QP backend, sectors and root counts shown below.
Changing `backend`, `sector` or `solver` in the file does not change those
choices. The default output directory is `results/handbook-static/`.

### Solve one sector at a time

The unified command honours the sector and solver settings in the input.
Repeat the even calculation with:

```sh
qdjj-solver solve examples/01_subgap_states/input/reference.json --output runs/handbook/cli-even.json --save-states
```

For the doublet, copy the input to `runs/handbook/odd-input.json` and replace
the **whole** `sector` object with `{"parity": 1, "twice_sz": 1}`.
Changing only `parity` would leave the even spin projection in place.

```sh
qdjj-solver solve runs/handbook/odd-input.json --output runs/handbook/cli-odd.json --save-states
```

The first energies should be $E_S/\Delta=-0.82215427$ and
$E_D/\Delta=-0.72636617$. Subtract **state 0 of the even run from state 0
of the odd run** for the signed gap. State 1 of the even run gives the pair
excitation after subtracting state 0 of that same run.

### Calculate in a Python session

After installation, run this block in a fresh Python session from the
source root. It writes the even states to a separate directory and
prints the two energy differences and the even-state phase derivative.

<!-- BEGIN generated: static-example (tools/gen_docs.py) -->
<!-- docs-test: skip -->
```python
import json
from pathlib import Path
import numpy as np
from qdjj_solver import Sector, load_result, save_result, solve
from qdjj_solver.common.io import model_from_config

source = Path("examples/01_subgap_states/input/reference.json")
config = json.loads(source.read_text())
output = Path("runs/handbook/python-static")

h = model_from_config(config, default_compress=False)
even = solve(h, cutoff=config["cutoff"], sector=Sector(0, 0), options={"eigenpairs": 2})
odd = solve(h, cutoff=config["cutoff"], sector=Sector(1, 1))
partner = solve(h, cutoff=config["cutoff"], sector=Sector(1, -1))
signed_gap = float(odd.energies[0] - even.energies[0])
pair_gap = float(even.energies[1] - even.energies[0])
addition = odd.matrix_elements("d_up_dagger", even)
pair = even.matrix_elements("current")
current = float(np.real(even.observables["phase_derivative"][0]))
save_result(even, output/"even.json", save_states=True)
restored = load_result(output/"even.json")
np.testing.assert_allclose(restored.energies, even.energies, rtol=0, atol=1e-13)
print(signed_gap, pair_gap, current)
```
<!-- END generated: static-example -->

## Read the energies before plotting

<!-- BEGIN generated: static-results (tools/gen_docs.py) -->
| Quantity | Expected value | Meaning |
|---|---:|---|
| `signed_gap` | 0.09578810633 | Signed doublet-minus-singlet energy, in gap units |
| `pair_gap` | 0.7159930829 | Even pair excitation, in gap units |
| `current` | 0.05034773273 | Singlet current in units of 2e Delta/hbar |
| `ground_parity` | 0 | Global ground-state parity (zero is even) |
| `addition_weight` | 0.4821031006 | Squared dot spin-up electron-addition matrix element |
| `pair_weight` | 0.0007372261697 | Squared phase-derivative pair matrix element, in squared gap units |
<!-- END generated: static-results -->

At this point the lowest even state is the global ground state. The positive
quantity `signed_gap = E_D - E_S` gives the lowest electron-addition/removal
excitation. When a sweep makes it negative, the doublet becomes the ground state;
the physical excitation energy is then its absolute value. The even-sector pair
excitation is `E_Sstar - E_S` and is evaluated independently of the parity-changing gap.

**The summary assumes a degenerate doublet.** `static.py` reports
`doublet_splitting`, but uses only `twice_sz=1` for `signed_gap` and
`ground_parity`. It reports even parity for an exact tie. `current` always
refers to the lowest even state. Changing only `field` to `0.4` above gives
a reported gap of $+0.25917\Delta$, although the other odd projection lies
$0.05874\Delta$ **below** the even state at this cutoff.

For a split doublet use `min(odd.energies[0], partner.energies[0])` for
$E_D$ and take the current of the lowest branch. At a parity crossing retain
both branches. To include all spin projections, solve `Sector(0, None)` and
`Sector(1, None)` and compare their minima. This also works with spin mixing.

## Interpret observables and array axes

`result.energies[i]`, `result.residuals[i]` and `result.observables[name][i]`
refer to the same zero-based state index. QP vectors are columns of
`result.vectors`, with rows in `result.basis` order. `qp_weights[i, n]` gives the
probability of finding `n` bath quasiparticles in state `i`. Physical dot charge
is a local observable, while total parity labels the full dot-plus-reservoir state
and is specified by the chosen sector.

`bra_result.matrix_elements(operator, ket_result)[i, j]` has bra states as rows
and ket states as columns. Thus the shape of `addition` in the example is one
odd final state by two even initial states. For the pair matrix, the transition
from the lower to the upper even state is `[1, 0]`. Its squared magnitude is a
probe strength. The golden-rule transition rate also depends on the probe's
amplitude and frequency; initial-state populations determine the contributions
to the measured response.

Use named probes such as `d_up_dagger` to obtain physical dot-electron operators
in the Hamiltonian's canonical coordinates. For an arbitrary electron operator,
use `h.physical_operator(...)` with an uncompressed declared electron map.
Multiplying individually projected operators can omit virtual intermediate
states: form the full fermionic product before projecting it.

## Convert the current to physical units

The observable `phase_derivative` and the named probe `current` represent
the derivative of the Hamiltonian along its declared phase coordinate. Multiply
its expectation value by $2e/\hbar$ to obtain the physical current. With all energies
normalized to the gap, the example's number is $I/(2e\Delta/\hbar)$. Positive
current flows from left to right for $\phi=\phi_R-\phi_L$.

For example, take a measured gap of $200$ microelectronvolts. Convert the
gap to joules once for the current. With the **gap-normalized** results above:

```python
from scipy.constants import e, electron_volt, hbar

delta_eV = 200e-6
current_unit_nA = 2*e*(delta_eV*electron_volt)/hbar * 1e9
print(0.09578810633 * delta_eV * 1e6)   # 19.1576 microelectronvolts
print(0.05034773273 * current_unit_nA)  # 4.90213 nA
```

If you supply energies in meV, divide both the reported gap and `current`
by the numerical `bath.delta` in meV before using these conversion factors.
`addition_weight` is dimensionless; `pair_weight` scales as energy squared.

Check a branch current against a finite difference of the **same sector's**
energy. Across a ground-state parity crossing, first follow each smooth sector
branch, then take the lower energy. Differentiating an excitation energy gives
a difference of state currents. At the crossing, evaluate the appropriate
one-sided ground-state derivatives, which can differ.

## Use a measured gap and gate setting

Suppose $\Delta=0.20$ meV, the normal band extends from $-2$ to $+2$ meV,
$U=0.20$ meV and each contact contributes $0.05$ meV. The input takes the
**half**-bandwidth, the **sum** of the contact hybridizations, and
`detuning` $=\epsilon_d+U/2$. Thus $\epsilon_d=-0.06$ meV reproduces the
reference junction. Moving the level to $-0.08$ meV changes the detuning
to $0.02$ meV.

From the source root, make a **copy** for the new gate setting. This example
uses meV throughout and keeps the reference phase of 0.8 radians:

<!-- docs-test: skip -->
```python
import json
from pathlib import Path

source = Path("examples/01_subgap_states/input/reference.json")
gate = json.loads(source.read_text())
gate["bath"].update(delta=0.20, bandwidth=2.0)
gate["model"].update(u=0.20, gamma=0.10, detuning=0.02)
target = Path("runs/handbook/gate.json")
target.parent.mkdir(parents=True, exist_ok=True)
target.write_text(json.dumps(gate, indent=2))
```

```sh
python -B examples/handbook/static.py --input runs/handbook/gate.json --output runs/handbook/gate
```

Expect `signed_gap` near `0.0154563` meV and `current` near `0.0107355` meV
per radian. The even state is lower, giving a ground-state current of
about **5.226 nA** at this cutoff. Changing just `bath.delta` would change
all other energies relative to the gap. When changing units, review absolute
[solver tolerances](reference/options.md#qp-solver) as well.

## Sweep and assess the result

![Subgap energies and current of the reference junction](../examples/01_subgap_states/expected.png)

This [Tutorial 01](../examples/01_subgap_states/README.md#run) figure uses
the original reference input and QP cutoff. Its
shading marks the lowest continuum threshold across sectors; determine the threshold
for each probe from its allowed final sector. Both tutorial profiles check
current derivatives, spin degeneracy, particle–hole symmetry and the
decoupled-dot limit. These are independent physical checks of the selected finite
calculation. Establish suitable cutoffs and bath sizes by refinement in each
parameter regime.

Next use the [scan-and-save workflow](workflows.md), then vary the
[QP cutoff](qp_workflow.md) and [bath resolution](reservoir_workflow.md)
separately. The [result reference](reference/results.md) describes all fields;
the [record reference](reference/records.md) describes their on-disk representation.
