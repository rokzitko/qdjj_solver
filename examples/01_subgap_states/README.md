# Tutorial 01: subgap states, singlet and doublet

## Goal

Compute the bound states of the reference junction used throughout the physics manual: the
singlet $S$ and the excited singlet $S^*$ (even fermion parity) and the spin doublet $D$ (odd
parity). The tutorial shows

- their energies at the reference point, and versus the phase difference $\phi$ and the
  detuning $\epsilon$;
- how the ground state is found by comparing the parity sectors, and the singlet–doublet
  (0–π) transition at $E_D=E_S$;
- the supercurrents of $S$ and $D$, which flow in opposite directions, checked against a finite
  difference of the energy.

## Physics in brief

A quantum dot with charging energy $U$ is coupled to two superconducting leads with gap $\Delta$
and phases $\mp\phi/2$. The dot Hamiltonian is written relative to half filling,

```math
H_d=\frac U2(n_d-1)^2+\epsilon(n_d-1),\qquad \epsilon=\epsilon_d+\frac U2 .
```

Pairing changes the electron number by two, so the fermion parity is conserved and the
calculation is done separately in the even sector, `Sector(0, 0)`, and in the odd sector,
`Sector(1, 1)` ($S_z=+1/2$). In the large-gap limit the leads induce a local pairing
$\Gamma_\phi=\Gamma\cos(\phi/2)$, where $\Gamma$ is the total hybridization. The empty and doubly
occupied dot configurations then hybridize into two singlets, while the doublet is unaffected:

```math
E_{S,S^*}=\frac U2\mp\sqrt{\epsilon^2+\Gamma_\phi^2},\qquad E_D=0 .
```

The ground state is a singlet when $\sqrt{\epsilon^2+\Gamma_\phi^2}>U/2$ and a doublet
for the reverse inequality. At equality the two are degenerate.
Since $\lvert\Gamma_\phi\rvert$ is smallest at $\phi=\pi$, the phase can drive a
singlet–doublet transition. For $\Delta$ comparable with $U$ and $\Gamma$, quasiparticles of the
leads also take part in the bound states, so these formulas are only qualitative; the
calculation below includes them. The shading starts at the lowest continuum edge
across sectors, $E_{\mathrm{ground}}+\Delta$. The even and odd edges are
$E_D+\Delta$ and $E_S+\Delta$, respectively.

The supercurrent follows from the phase dependence of the energy (Hellmann–Feynman),

```math
I=\frac{2e}{\hbar}\frac{\partial E}{\partial\phi}=\frac{2e}{\hbar}\left\langle\frac{\partial H}{\partial\phi}\right\rangle .
```

The observable `phase_derivative` is $\partial H/\partial\phi$ in units of $\Delta$, so its
expectation value is the current in units of $2e\Delta/\hbar$. The singlet energy is lowest at
$\phi=0$ (a 0 junction, $I_S>0$ for $0<\phi<\pi$); the doublet energy is lowest at $\phi=\pi$
(a π junction, $I_D<0$).

## Physics manual

<!-- BEGIN generated: physics-manual (tools/gen_docs.py) -->
The physics behind this tutorial is explained in the
[physics manual](../../docs/manual/README.md):

- section “Subgap states: singlet and doublet” (`sec:subgap`)
- chapter “The model” (`ch:model`)
- chapter “Static solution methods” (`ch:static`)
<!-- END generated: physics-manual -->

## Run

From the repository root, with the [base installation](../../docs/getting_started.md#install-the-package)
or `python -m pip install '.[plots]'` for the figure:

```sh
python -B examples/01_subgap_states/run.py                    # quick: coarse scans, about 3 s
python -B examples/01_subgap_states/run.py --profile full     # dense scans, about 10 s
```

Both profiles use the reference junction of the physics manual: $U=1$, $\Gamma=0.5$ (0.25 per
lead), $\epsilon=0.2$, $\phi=0.8$, half-bandwidth $D=10$, $\Delta=1$, a `cosh_grid` bath with
four level pairs per lead, `symmetry=False`, `compress=False` and QP cutoff two. The quick
profile scans 25 phases and 25 detunings and compares the current with the finite difference at
four phases. The full profile scans 121 phases and 97 detunings and compares the currents at 24
phases. The single-point results do not depend on the scans and are identical in both
profiles. Results are written to `runs/examples/01_subgap_states/<profile>/`
or `--output DIR`: `results.json` with the numbers below and the scans, and
`subgap_states.png` if Matplotlib is available.

`run.py` uses the bundled input and fixed profiles. For a different JSON
file, use the [single-point calculation](../../docs/static_calculations.md#use-a-measured-gap-and-gate-setting)
and [phase scan](../../docs/workflows.md#run-a-phase-scan) with `--input`.
The tutorial covers $0\leq\phi\leq 2\pi$ and scans detuning from
$-1.2\Delta$ to $1.2\Delta$ at $\phi=0.8$. The handbook scan covers only
the first half-period and saves separate sector records.

In `results.json`, `values.doublet_energy` and `values.excited_energy`
are **differences from the singlet**. The `phase_scan` and `detuning_scan`
arrays `doublet`, `excited` and `singlet` contain **sector energies**.
The plot subtracts the lower of the singlet and doublet at each point.
Phase arrays and crossings are in radians; the plot uses $\phi/\pi$.

The scans assume `field=0` and `rho_ws=0` and reject a nonzero value of
either. Only the reference point checks the second doublet projection.
For a split doublet see [the sector comparison](../../docs/static_calculations.md#read-the-energies-before-plotting).
`critical_phase` is the first refined sign change of $E_D-E_S$ on the
phase scan (`null` if none is resolved); `phase_scan.crossings` lists all
resolved changes. A tangency or two crossings in one grid interval can be missed.
The current check uses a centred phase difference with a step of $10^{-4}$
radians on each branch. `run.py` reports deviations; use the checker below
to test them against the reference bounds.

## Expected results

The tolerances test reproducibility at this bath size and cutoff. The
checker uses the full-precision values in the linked JSON files.

<!-- BEGIN generated: expected-results (tools/gen_docs.py) -->
`python tools/check_tutorials.py 01_subgap_states` runs the quick profile and compares it with
[`reference/quick.json`](reference/quick.json); add `--profile full` for
[`reference/full.json`](reference/full.json).

| Quantity | Key | Quick profile | Full profile | Tolerance |
|---|---|---|---|---|
| Singlet energy $E_S$ at the reference point | `singlet_energy` | -0.8221542714 | -0.8221542714 | ±1e-09 |
| Excited-singlet energy $E_{S^*}-E_S$ | `excited_energy` | 0.7159930829 | 0.7159930829 | ±1e-09 |
| Doublet energy $E_D-E_S$ | `doublet_energy` | 0.0957881063 | 0.0957881063 | ±1e-09 |
| Ground-state parity at $\phi=0.8$ (0 even, 1 odd) | `ground_parity` | 0 | 0 | exact |
| Difference of $E_D$ between $S_z=+1/2$ and $-1/2$ (spin symmetry) | `doublet_sz_splitting` | at most 1e-10 | at most 1e-10 | upper bound |
| Current of $S$, $\langle\partial H/\partial\phi\rangle$ in units of $\Delta$ | `current_singlet` | 0.0503477327 | 0.0503477327 | ±1e-09 |
| Current of $D$, $\langle\partial H/\partial\phi\rangle$ in units of $\Delta$ | `current_doublet` | -0.0111143382 | -0.0111143382 | ±1e-09 |
| Largest difference between $\langle\partial H/\partial\phi\rangle$ and the finite difference $\partial E/\partial\phi$ | `current_deviation` | at most 1e-08 | at most 1e-08 | upper bound |
| Singlet–doublet transition phase $\phi_c$ (radians) | `critical_phase` | 1.842596501 | 1.842596501 | ±1e-08 |
| Ground-state parity at $\phi=\pi$ | `ground_parity_pi` | 1 | 1 | exact |
| $E_D-E_S$ at $\phi=\pi$ | `doublet_energy_pi` | -0.1150921790 | -0.1150921790 | ±1e-09 |
| $E_D-E_S$ at $\epsilon=0$, $\phi=0.8$ | `doublet_energy_half_filling` | 0.0709053181 | 0.0709053181 | ±1e-09 |
| Largest difference between energies at $\epsilon$ and $-\epsilon$ | `particle_hole_asymmetry` | at most 1e-10 | at most 1e-10 | upper bound |
| Deviation from the atomic energies at $\Gamma=0$ | `atomic_deviation` | at most 1e-12 | at most 1e-12 | upper bound |
<!-- END generated: expected-results -->

The full profile reproduces the subgap spectrum of section “Subgap states: singlet and doublet”
(`sec:subgap`) in panels (a) and (b), and adds the currents in panel (c):

![Subgap spectrum versus phase and detuning, and the supercurrents of the singlet and the doublet](expected.png)

## What to look at

- **Panel (a).** At small phases the singlet is the ground state. The doublet crosses it at
  $\phi_c=1.843$ (about $0.59\pi$) and remains the ground state up to $2\pi-\phi_c$. At the
  reference point $E_D-E_S=0.096$, and the excited singlet lies at $E_{S^*}-E_S=0.716$, well
  below the continuum. The pair transition $S\to S^*$ is driven in tutorials
  [06](../06_phase_drive/README.md), [07](../07_gate_drive/README.md) and
  [08](../08_two_tone/README.md).
- **Ground-state parity.** A single sector does not determine the ground state: the script
  compares the lowest energies of the even and the odd sector. At zero field the doublet partners
  `Sector(1, 1)` and `Sector(1, -1)` are degenerate to machine precision; at finite field both
  must be compared.
- **Panel (b).** At $\phi=0.8$ the singlet remains the ground state for every detuning of the scan;
  $E_D-E_S$ is smallest at half filling, $0.071$ at $\epsilon=0$. The spectrum is symmetric in
  $\epsilon$, by particle–hole symmetry. At large $\lvert\epsilon\rvert$ the excited singlet enters
  the shaded region, but it stays below $E_D+\Delta$, where the continuum of the even sector
  (the doublet plus one quasiparticle) begins.
- **Panel (c).** $I_S$ and $I_D$ have opposite signs: the singlet forms a 0 junction and the
  doublet a π junction. The ground-state current (aqua) jumps and reverses at $\phi_c$. The
  circles, finite differences $\partial E/\partial\phi$, lie on the curves. The
  Hellmann–Feynman relation is exact for eigenstates of the truncated Hamiltonian, and the two
  agree to better than $10^{-9}$.
- **Large-gap limit.** The formulas above predict the transition at $\phi_c\approx0.82$, while the
  finite-gap calculation gives $1.84$. At $\Delta=1$ virtual quasiparticle excitations of the leads
  lower the singlet more than the doublet, which moves the transition to larger phases.
- **Atomic limit.** At $\Gamma=0$ the **dot** energies are $U/2-\epsilon$, $U/2+\epsilon$ and $0$.
  The check orders them by energy and includes free bath excitations, which can
  enter the lowest levels when the parameters change. Unshifted ARPACK can miss
  the zero-energy doublet; the solver iterates with a
  shifted operator and checks the result against a bound from the diagonal elements
  ([numerics](../../docs/numerics.md#qp-diagonalization)), so the default method reproduces the
  atomic energies to rounding error.
- **What is converged.** The energies are those of the finite bath at QP cutoff two. The small
  eigensolver residuals do not establish convergence in the QP cutoff or in the bath
  discretization; those are separate checks.

## Try next

- Copy `examples/01_subgap_states/input/reference.json` to `junction.json` at the repository root. Set
  `model.detuning` to `0.0` and run
  `python -B examples/handbook/scan.py --input junction.json --output runs/half`
  with the `plots` extra. Then set `model.u` to `2.0` and rerun with
  `--output runs/half-u2`. The doublet now wins at every sampled phase,
  including zero. Check the sign of `doublet` minus `singlet` in `scan.json`.
- With the original detuning and interaction, raise `cutoff` to 3 or
  `bath.pairs` to 6. [Compare the shifts of the crossing](../../docs/workflows.md#check-the-precision-of-the-transition-phase)
  to distinguish QP-cutoff and bath refinement.
- Keep the phase scan at zero field. To see the splitting at a positive
  Zeeman field, compare both spin projections with the even sector separately:

  ```python
  from qdjj_solver import Sector, cosh_grid, reference_model, solve

  h = reference_model(cosh_grid(4, bandwidth=10.), u=1., gamma=.5, detuning=.2,
                      phi=.8, field=.02, symmetry=False, compress=False)
  energies = [solve(h, cutoff=2, sector=s).energies[0]
              for s in (Sector(0, 0), Sector(1, 1), Sector(1, -1))]
  print(energies, min(energies))
  ```
- Evaluate the large-gap energies $U/2\mp\sqrt{\epsilon^2+\Gamma_\phi^2}$ along the phase scan and
  compare them with panel (a).
- Measure the singlet and doublet [local orbital density matrices](../../docs/interfaces.md#local-orbital-density-matrices).
  Compare the single-occupancy probability and pair coherence even where their mean charges agree.
- Repeat a fixed-bath calculation with a [QP workspace](../../docs/qp_workflow.md#reuse-preparation-and-check-spectrum-coverage)
  and check its reuse diagnostics and independent state count against dense diagonalization.

## Files

| File | Content |
|---|---|
| [`run.py`](run.py) | The calculation: reference point, phase and detuning scans, current check and the figure |
| [`input/reference.json`](input/reference.json) | Shared zero-field junction, bath and cutoff; leave unchanged for reference runs |
| [`reference/quick.json`](reference/quick.json), [`reference/full.json`](reference/full.json) | Expected values and tolerances |
| [`expected.png`](expected.png) | Figure of the full profile |

The script builds the junction with `reference_model` and a `cosh_grid` bath, solves the even
and odd sectors with `solve(h, cutoff, Sector(...), SolverOptions(eigenpairs=...))`, reads
`result.observables["phase_derivative"]` for the currents and refines each sign
change of $E_D-E_S$ with Brent's method.

## See also

- [Physical models and conventions](../../docs/models.md): the
  [energy reference](../../docs/models.md#units-and-energy-reference),
  [`reference_model`](../../docs/models.md#reference_model) and
  [currents](../../docs/models.md#physical-derivatives-and-transitions)
- [Using the solver and saving results](../../docs/interfaces.md)
- [Numerical methods and convergence](../../docs/numerics.md), including the
  [worked parity and current example](../../docs/numerics.md#worked-parity-and-current-example)
- [Observable reference](../../docs/reference/observables.md)
- The [tutorial index](../README.md)
