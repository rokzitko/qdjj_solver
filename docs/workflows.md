# Parameter scans, saved results and reproducible analysis

A reproducible parameter scan retains the results at each point alongside the final curve.
Record the physical model, approximation, sector, diagnostics and failed points
so that a change of ground-state parity can be distinguished from a numerical
failure. This chapter follows the reference junction of
[static calculations](static_calculations.md).

## Run a phase scan

Run from the source root. The first command adds Matplotlib if you have
only the base package:

```sh
python -m pip install '.[plots]'
python -B examples/handbook/scan.py --output runs/handbook/scan
```

The scan normally finishes silently. Look for `runs/handbook/scan/scan.png`,
`scan.json` and nine pairs of files `000-even.json`, `000-odd.json` through
`008-even.json`, `008-odd.json`. The [script](../examples/handbook/scan.py)
accepts `--points` (at least two) and `--input` for a **zero-field, two-lead
QP reference junction**. It requires
`field=0` and `rho_ws=0` so that the two doublet projections are degenerate.
It uses the input's bath, cutoff (default two) and solver options, replacing
`phi` and `sector` with the scan coordinate and the two sectors below. The
table stores energies and phase derivatives in the input energy units; plotting
divides both by the gap. For a split doublet, [compare both spin
projections](static_calculations.md#read-the-energies-before-plotting).

The nine default phases run from zero to $\pi$ in steps of $\pi/8$.
**The horizontal axis is phase divided by $\pi$**; the file stores radians.
Point `002` is at $\pi/4$, close to but distinct from the static example's
0.8 radians. The left panel shows the signed gap. The right panel shows
the two branch currents. The ground state follows the singlet (S) where
the gap is positive and the doublet (D) where it is negative.

To scan the [modified gate input](static_calculations.md#use-a-measured-gap-and-gate-setting)
instead, keep its results separate:

```sh
python -B examples/handbook/scan.py --input runs/handbook/gate.json --points 17 --output runs/handbook/gate-scan
```

### Recover a plot

Use a fresh `--output` directory for each scan (default `results/handbook-scan`).
Rerunning starts at index zero and can leave old files beyond a shorter grid.
`--plot-only` reads just `scan.json` there, using its saved input and grid.
After interruption check the row count and final phase: a partial table
containing only successful rows can still produce a plot.

If the run failed on `import matplotlib` after saving the points, install
`.[plots]` as above and replot the completed table without solving again:

```sh
python -B examples/handbook/scan.py --output runs/handbook/scan --plot-only
```

### Run the numerical loop in Python

This optional alternative needs only the base installation. It uses the
supplied zero-field input and writes a separate `runs/handbook/python-scan/`
directory. The complete script also checks the input restrictions above
and plots the results. For your own inputs use its `--input` option.

<!-- BEGIN generated: scan-example (tools/gen_docs.py) -->
<!-- docs-test: skip -->
```python
import json
from pathlib import Path
import numpy as np
from qdjj_solver import Sector, save_result, solve
from qdjj_solver.common.io import model_from_config, write_json

source = Path("examples/01_subgap_states/input/reference.json")
config = json.loads(source.read_text())
output = Path("runs/handbook/python-scan")
points = 9
records = []

for index, phi in enumerate(np.linspace(0., np.pi, points)):
    point = {**config, "model": {**config.get("model", {}), "phi": float(phi)}}
    row = dict(index=index, phi=float(phi), status="ok")
    try:
        h = model_from_config(point, default_compress=False)
        settings = dict(cutoff=point.get("cutoff", 2), options=point.get("solver"))
        even = solve(h, sector=Sector(0, 0), **settings)
        odd = solve(h, sector=Sector(1, 1), **settings)
        save_result(even, output/f"{index:03d}-even.json")
        save_result(odd, output/f"{index:03d}-odd.json")
        row.update(singlet=float(even.energies[0]), doublet=float(odd.energies[0]),
                   current_singlet=float(np.real(even.observables["phase_derivative"][0])),
                   current_doublet=float(np.real(odd.observables["phase_derivative"][0])),
                   residual=max(float(even.residuals[0]), float(odd.residuals[0])))
    except (ValueError, TypeError, RuntimeError, MemoryError) as error:
        row.update(status="failed", error=str(error))
    records.append(row)
    write_json(output/"scan.json", dict(input=config, points=records))
```
<!-- END generated: scan-example -->

The script rejects unsupported inputs before the scan. Once it starts, each
point is saved immediately; model or solver failures remain in `scan.json`
with their error messages. Plotting a complete scan requires
successful results at every point. In a separate DMRG scan, also store and inspect the convergence
flags to identify which states satisfy the finite-problem checks.

## Locate a parity crossing

Run this analysis from the source root after the [nine-point scan](#run-a-phase-scan). With the
Python loop above, change `folder` to `runs/handbook/python-scan`. For the
gate example use `runs/handbook/gate-scan` and `points = 17`.

<!-- docs-test: skip -->
```python
import json
from math import isclose, pi
from pathlib import Path

folder = Path("runs/handbook/scan")
points = 9
scan = json.loads((folder/"scan.json").read_text())
rows = scan["points"]
if len(rows) != points or any(
    r["status"] != "ok" or not isclose(r["phi"], i*pi/(points-1))
    for i, r in enumerate(rows)
):
    raise ValueError("Check scan.json for failed or missing points")

gaps = [r["doublet"] - r["singlet"] for r in rows]
brackets = [(rows[i]["phi"], rows[i+1]["phi"])
            for i, (x, y) in enumerate(zip(gaps, gaps[1:])) if x*y < 0]
print(brackets)
```

`scan.json` stores the original `input` and the `points` array. Use each
row's `phi`, even if `input.model.phi` still reads `0.8`. `singlet` and
`doublet` are sector energies, and `residual` is the larger of the two
**lowest-state** residuals. For the other roots inspect the sector files.

### Identify branches before taking a minimum

The excitation energy is the absolute gap. To obtain the ground-state
current, keep the sign: take `current_singlet` for a positive gap and
`current_doublet` for a negative one. At a crossing retain both one-sided
currents. For the supplied junction, two rows bracket the sign change:

| Index | Phase (radians) | $(E_D-E_S)/\Delta$ | Lower state | $I/(2e\Delta/\hbar)$ |
|---|---:|---:|---|---:|
| 4 | 1.57080 | +0.029982 | S | +0.090543 |
| 5 | 1.96350 | −0.013962 | D | −0.013605 |

Excited states can change order within a sector. To follow one state,
compare symmetry labels, observables and overlaps in compatible coordinates.
At exact degeneracy compare the whole relevant subspace.

### Refine the crossing

The test above finds **strict** sign changes between neighbours. If a
sample is zero or comparable to the numerical uncertainty, examine both
sides before assigning parity. A tangency or two crossings in a single
interval can escape this test. Increase `--points` and inspect the branches
when the gap is small.

To refine each bracket, continue in the same session. Brent's method
recalculates the two sector minima at trial phases, using the saved input:

<!-- docs-test: skip -->
```python
from scipy.optimize import brentq
from qdjj_solver import Sector, solve
from qdjj_solver.common.io import model_from_config

config = scan["input"]
settings = dict(cutoff=config.get("cutoff", 2), options=config.get("solver"))

def signed_gap(phi):
    model = {**config.get("model", {}), "phi": phi}
    h = model_from_config({**config, "model": model}, default_compress=False)
    even = solve(h, sector=Sector(0, 0), **settings)
    odd = solve(h, sector=Sector(1, 1), **settings)
    return odd.energies[0] - even.energies[0]

crossings = [brentq(signed_gap, a, b) for a, b in brackets]
print(crossings)  # radians
```

Expect **1.84260 radians** for the supplied junction and **1.63069 radians**
for the changed gate. [Tutorial 01](../examples/01_subgap_states/README.md#run)
scans a full period, so it also finds the symmetry-related crossing at
$2\pi-\phi_c$ for the supplied junction.

## Check the precision of the transition phase

Repeat the scan and root search with copies of the original input. Change
`cutoff` and `bath.pairs` independently and use a fresh output directory
each time. The same nine-point grid brackets the first crossing for all
four cases below. Recheck the bracket after each parameter change.

| Level pairs per lead | QP cutoff | Crossing (radians) |
|---:|---:|---:|
| 4 | 2 | 1.84260 |
| 4 | 3 | 1.91205 |
| 6 | 2 | 1.84311 |
| 6 | 3 | 1.91284 |

At four pairs the cutoff step moves the crossing by about 0.069 radians.
The bath step at cutoff two moves it by only 0.00052 radians. For a target
of 0.01 radians the cutoff change alone exceeds the tolerance. Test higher
cutoffs at both bath sizes before drawing a continuum conclusion. The digits
above identify reproducible finite calculations; these two refinements give
no bound on the remaining error.

## Analyse scalar records without a solver

Scalar JSON records suffice for energies, previously calculated observables,
diagnostics and plotting. From the source root, read the first even record:

<!-- docs-test: skip -->
```python
import json
from pathlib import Path

record = json.loads(Path("runs/handbook/scan/000-even.json").read_text())
print(record["energies"])
print(record["observables"]["phase_derivative"])
print(record["calculation"]["qp_cutoff"])
```

Expect two energies starting near `-0.842549`, a vanishing ground-state
phase derivative at zero phase and a cutoff of two.
Complex values use real/imaginary objects;
`qdjj_solver.common.io.complex_array` decodes that representation when needed.

## Reload states when new matrix elements are needed

`scan.py` saves scalar sector records. Calling `load_result` on them raises
`this result has no supported Fock state artifact`. For new matrix elements
at a scan point, take `scan["input"]`, set `model.phi` from the row and
`sector` for each required state, then rerun `qdjj-solver solve` with
`--save-states` and new output filenames.

For the fixed point at 0.8 radians, first run the
[static script](static_calculations.md#run-the-complete-example). It already
saved the two even wavefunctions. From the source root:

<!-- docs-test: skip -->
```python
from qdjj_solver import load_result

states = load_result("runs/handbook/static/even.json")
charge = states.matrix_elements("charge")
print(abs(charge[1, 0])**2)  # about 0.3731953
```

The companion filename is stored in `state_artifact.file`. Keep it alongside the
JSON when moving the result. QP states use NPZ; DMRG uses TeNPy HDF5. Checksums
associate the companion with the scalar record. Preserve that pair and save
derived results separately to retain a valid checkpoint. `save_result` currently
supports static QP and DMRG eigenstates.

## What belongs in the calculation record?

- The resolved physical model, bath coefficients and energy reference.
- Sector, QP cutoff or MPS settings, eigensolver tolerances and seeds.
- State-resolved energies and observables, with named units in derived tables.
- Residuals and other convergence diagnostics.
- Software/numerical-library information and implementation identity.
- The scan coordinate and a status for every attempted point.

The standard result format already records much of this information. The scan
table adds the relationship between points and preserves failures. A repository
commit identifies the source checkout; the stored implementation digest
identifies the installed solver files actually used. They answer different
provenance questions.

## Continue safely

QP `initial` is a nonzero vector in the target basis ordering. Reusing a vector
after changing cutoff needs an explicit embedding. DMRG `initial` is a prior
result with compatible coordinates and layout. The detailed constraints are in
[starting states and continuation](interfaces.md#starting-states-and-continuation).

A reproducible report also states its limitations: describe the achieved convergence of the
reported quantity and retain unresolved differences. Support continuum-accuracy
estimates with explicit many-body and bath refinements. See the
[configuration](reference/configuration.md) and [record](reference/records.md)
appendices for complete field definitions.
