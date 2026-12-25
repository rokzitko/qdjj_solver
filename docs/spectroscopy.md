# Probe matrix elements and spectra

Calculating a spectrum requires the probe operator and initial-state populations, as well as the energies.
Specify which operator acts, which sector contains the final states and which
initial states are occupied. The physics manual develops the selection rules in
“Subgap spectroscopy and Andreev qubits” (`ch:experiments`) and
“Probing the driven junction” (`ch:probes`).

## Start with a static matrix element

The [static workflow](static_calculations.md) computes both the pair matrix
element and electron-addition strength. Rows are final bra states and columns
are initial ket states. A charge/phase probe preserves parity; an electron
operator changes the probed junction's parity. The complete system, including
the electron source, still conserves parity.

`matrix_elements` returns amplitudes. Combine coherent terms with their complex
phases intact, then square the resulting magnitudes to obtain strengths.
Energy differences determine possible line positions, while matrix elements
and populations determine visibility.
Static QP results accept probe names; for DMRG pass the operator, as in
`mps.matrix_elements(h.probe("charge"))` ([backend conventions](interfaces.md)).
The Floquet and continuum examples below require the QP backend.

## A small independent Floquet spectrum

The following complete example drives a proximitized dot. It is deliberately
small so that all final states in its even sector can be retained.

```python
import numpy as np
from qdjj_solver import Hamiltonian, PeriodicHamiltonian, Sector
from qdjj_solver import create, hermitian_pair, number
from qdjj_solver.qp_solver import solve_floquet

def paired_dot(detuning=.2):
    n = number(0) + number(1)
    op = detuning*(n-1) - .3*hermitian_pair(create(0)*create(1))
    return Hamiltonian(op, 2, (1, -1), observables={"impurity_charge": n})

periodic = PeriodicHamiltonian.from_callable(
    lambda t: paired_dot(.2 + .02*np.cos(.72*t)), omega=.72,
    reference=paired_dot(), assume_fixed_coordinates=True)
options = dict(floquet_cutoff=4, selection="all", method="dense")
states = solve_floquet(periodic, cutoff=0, sector=Sector(0, 0), options=options)
table = states.matrix_elements("charge")
initial = states.dressed_state(0)
lines = table.lines(initial=initial)
grid = np.linspace(-1.5, 1.5, 1001)
spectrum = table.spectrum(grid, initial=initial, width=.01, kind="signed")
print(lines.frequencies, lines.strengths)
assert np.all(np.isfinite(spectrum))
```

The explicit assumption of fixed coordinates is appropriate here because the specified
modes are fixed physical dot modes at every detuning. Use this option after
verifying that the canonical coordinates remain fixed throughout the drive.

## Inspect the line list before broadening

Floquet transition frequencies include integer multiples of the drive frequency.
`FloquetTransitions.photons` holds those harmonic indices;
`elements`, `frequencies` and `strengths` share the documented bra/ket axes.
`lines` averages the initial populations within each degenerate multiplet and sums
the final strengths at each physical frequency. Quasienergies can coincide modulo
$\Omega$ while lying on different branches. Each multiplet uses the branch of its
lowest selected state index. If state $a$ lies $r_a$ replicas above that branch,
the photon number in `SpectralLines` is $q+r_a-r_b$ for a transition from $b$ to
$a$. The raw table is unchanged. Within one multiplet `lines` drops the
zero-frequency contribution and keeps elastic harmonics at nonzero multiples
of $\Omega$. Use `merge_degenerate=False` to retain the selected states and raw
photon numbers separately.

The named probes and their physical meanings are listed in the
[observable/probe reference](reference/observables.md). Under a parameter drive,
a named observable uses its sampled time-dependent harmonics. Replacing a driven
current operator by its static value changes the probe problem.

## Choose populations and line-shape conventions

- `kind="signed"` displays absorption at positive frequency and stimulated
  emission at negative frequency.
- `kind="rate"` combines the positive- and negative-frequency contributions at
  a positive probe frequency.
- `kind="net"` subtracts stimulated emission from absorption.
- `width` is the half width at half maximum of the selected line shape.

For a single line of strength $W$ at $\omega_0$, use
`W * line_shape(grid - omega0, width, shape="gaussian")` from `qdjj_solver`.
The Gaussian and the default Lorentzian have unit area over the real axis;
a finite plotting window can lose appreciable Lorentzian tails.

Supply the initial-state populations explicitly through their weights. Predicting
steady-state populations requires an additional model of relaxation. Broadening
specifies the plotted line shape; physical line widths require a dynamical model
of the relevant decay and dephasing processes. A visible line requires both a
nonzero matrix element and population in its initial state.

## Check captured strength and convergence

The sum rule compares the raw transition table, before merging or dropping elastic
lines, with the squared probe-image norm in the destination QP space.

| Diagnostic | What it tests |
|---|---|
| `table.complete` | All final states of the chosen representation were returned without a `bra_states` restriction. The representation may itself be truncated. |
| `table.completeness` | `captured/total` per initial state with nonzero strength. `total` precedes projection onto the retained static eigenstates. A finite harmonic window can give ratios above one. |
| `states.residuals` | For Sambe diagonalization, the eigenvector residual including harmonic leakage in the chosen representation. |
| `states.fock_residuals` | For a static eigenbasis, the corresponding residual in the full destination sector at the chosen QP cutoff. |
| `states.boundary_weights` | Weight at the edges of the Sambe window, or omitted Fourier weight for the propagator. |

Continue the paired-dot example with just one static eigenstate:

```python
options = dict(basis="eigen", states=1, basis_states=1,
               floquet_cutoff=5, method="dense", selection="all")
small = solve_floquet(periodic, cutoff=0, sector=Sector(0, 0), options=options)
probe = small.matrix_elements("charge")
print(probe.complete, probe.completeness, small.residuals, small.fock_residuals)
```

Here `complete` is true but the retained state accounts for only 22% of the
strength. Its residual is near roundoff in the one-state basis and about 0.012
in the Fock basis. Increase the number of final states, the static basis size and
the harmonic window independently; check both the sum rule and the lines. A complete
finite basis still needs QP and bath convergence. For transitions between different
sectors, use results from the same periodic Hamiltonian and scalar gauge.

For a realistic junction, first check the static spectrum and weak-drive limit
using a small retained state space. Then use [Tutorial 08](../examples/08_two_tone/README.md),
[photon-assisted tunnelling](../examples/09_photon_assisted_tunnelling/README.md)
and [spin resonance](../examples/10_spin_resonance/README.md) for worked extensions.
The [Floquet guide](floquet.md#transitions-and-spectra) describes compatibility
rules and the [result reference](reference/results.md) gives complete array layouts.

## Spectra into the continuum

A finite bath turns the continuum above a threshold into discrete lines. Broadening them by
more than the level spacing smears thresholds and the BCS edge. The functions in this section
average a family of baths instead. The moving levels of
[`twisted_grid`](bath_representations.md#twisted-grids-for-continuum-spectra) sweep
outwards as the twist $z$ runs over $[0,1)$, so that the twist average of the line spectrum
approximates the continuum spectrum. This includes threshold singularities and resonance widths
below the level spacing. The physics manual derives the construction and its error control in
“Transitions into the continuum” (`sec:continuum-spectra`). It applies it to the ionization of a
trapped quasiparticle in “Example: ionization of a trapped quasiparticle” (`ch:ex-ionization`).

```python
import numpy as np
from qdjj_solver import Sector
from qdjj_solver.qp_solver import (reference_factory, twisted_resolvent,
                                   twisted_transitions)

# One lead, doublet -> singlet + QP
factory = reference_factory(3, u=2., gamma=.4, geometry="single",
                            symmetry=False)
common = dict(initial_sector=Sector(1, 1), cutoff=1, omega_max=5.)
spectrum = twisted_transitions(factory, "charge", twists=16, **common)
edges = np.linspace(1., 3., 41)
histogram = spectrum.density(edges, "continuum")  # flow boxes
omega = np.linspace(1., 3., 201)
eta = spectrum.suggested_eta(1e-3, window=(1., 3.))
smooth = spectrum.broadened(omega, eta)           # Lorentzians
aliasing = spectrum.aliasing_error(omega, eta)
fractions = twisted_resolvent(factory, "charge", twists=16, **common)
assert fractions.metadata["converged"]
assert np.max(abs(fractions.spectrum(omega, eta) - smooth)) < 1e-3
print(spectrum.thresholds.mean(), spectrum.metadata["onset_offset"])
print(aliasing.max())
```

Both calculations use the **connected probe image** within a single sector.
For an isolated initial state this means applying $X-\langle i\vert X\vert i\rangle$.
For a degenerate multiplet the entire initial subspace is removed from $X\vert i\rangle$
before projecting into the final space. This preserves transitions in which the probe
creates an extra QP, and adding a constant to the probe leaves all strengths unchanged.
At unequal cutoffs both calculations also remove the elastic continuation of the
multiplet in the final basis. It is identified by a summed squared overlap with the
initial multiplet above one half. `totals` gives the mean squared norm after these
projections. For transitions to a different sector, specify `final_sector`; the
Hamiltonian must conserve its quantum numbers and the probe must connect the sectors.

At a degeneracy, the diagonal entries of the derivative in an arbitrary
eigenbasis need not be the level slopes. `qdjj_solver.common.flow_velocities`
diagonalizes the derivative within each degenerate multiplet.
For example, the following two crossing levels have slopes $-1$ and $+1$.
Rotate the transition amplitudes along with the states:

```python
from qdjj_solver.common import flow_velocities

slopes, rotation = flow_velocities([0., 0.], [[0., 1.], [1., 0.]])
amplitudes = rotation.conj().T @ np.array([1., 0.])  # fixed initial state
np.testing.assert_allclose(slopes, [-1., 1.], atol=1e-14)
np.testing.assert_allclose(abs(amplitudes)**2, [.5, .5], atol=1e-14)
```

The two estimators check each other:

- **Flow boxes** (`TwistedSpectrum.density`). Each pole carries its Hellmann–Feynman velocity
  $d\omega/dz$. Over its share of the twist period it is spread uniformly across the interval that
  it sweeps. The bin averages need no broadening parameter, and they converge as the
  number of twists and the bath grow.
- **Twist-averaged resolvent** (`broadened`, `resolvent`, `TwistedResolvent.spectrum`). The
  Lorentzian spectrum of half width `eta` is averaged over the twists. A periodic integrand
  analytic in a strip gives exponential convergence. Locally linear pole motion suggests
  the scale $e^{-2\pi N_z\eta/v_{\max}}$. `suggested_eta(accuracy)` uses this estimate
  to propose a starting width. It samples continuum velocities, dropping poles below
  $10^{-8}$ of the largest selected strength. If the estimate is zero, choose a positive
  width explicitly. `twisted_resolvent` uses Lanczos continued fractions. At unequal cutoffs
  it may need low final eigenstates to identify the elastic subspace.

`aliasing_error` is half the absolute difference between the spectra on alternating
twists. Both halves can miss the same variation. To assess the quadrature error,
keep the width, frequency grid, bath and cutoffs fixed while refining the twist set:

```python
previous = smooth
for count in (32, 64):
    refined = twisted_transitions(factory, "charge", twists=count, **common)
    current = refined.broadened(omega, eta)
    print(count, np.max(abs(current - previous))/np.max(current))
    previous = current
```

Compare the changes with the accuracy needed for your observable. Narrow features
can require further refinement. Repeat at smaller widths to assess broadening.

Choosing the parameters:

| Setting | Role | Check |
|---|---|---|
| `pairs`, `scale` | Level density of the twisted grid | Repeat with more pairs; the flow boxes converge as the grid is refined, not only as the twist set grows. |
| `window`, `tail_nodes` | Twisted levels only for $\lvert\xi\rvert<$ `window`; fixed Gauss nodes beyond | Keep `window` well above the largest frequency of interest; `measure_error` reports the tail quadrature. |
| `twists` | Number $N_z$ of bath members | Even counts allow the half-set diagnostic. Compare successive counts at fixed width. |
| `cutoff`, `final_cutoff` | QP cutoffs of the initial and final sectors | The default `min(cutoff + 1, h.bath_modes)` allows one additional outgoing QP. Refine both cutoffs. |
| `omega_max` | Final states computed by `twisted_transitions`; for `twisted_resolvent`, the upper end of the Ritz-value convergence check | Lines above `omega_max` are missing from `twisted_transitions`, and so are their Lorentzian tails inside the window; `completeness` gives the fraction of the sum rule retained. The continued fractions always carry the whole sum rule, so set `omega_max` just above the window there: converging every Ritz value of a large sector takes many steps. |
| `threshold` | Static poles below this frequency are classified as bound | Check the symmetry-allowed continuum channel; `None` disables the classification. |

At each twist, `"auto"` estimates the one-QP threshold as the lowest energy
of the residual complex plus the smallest lead gap minus the initial energy.
The complex is solved at the initial cutoff, with parity opposite to the **final**
sector and `twice_sz` shifted by either sign of one (unrestricted if the final
spin projection is unrestricted). It leaves `eta`, `eta_charge` and
`particle_number` unrestricted. For additional selection rules or inaccessible
low-gap channels, supply a frequency or a Python callable `threshold(z, h)`.

Diagnostics and pitfalls:

- Check `fractions.metadata["converged"]` and individual entries in `metadata["fractions"]`.
  The Lanczos recursion stops on closure of the Krylov space or after two successive
  checks resolve the same nonempty set of poles with small residuals and stable weights.
  An empty window alone cannot establish convergence. Repeat with a wider window and
  more `max_steps` to test weak or closely spaced peaks.
- Inspect the spread of `thresholds` and `initial_energy_spread`. A small spread can
  coexist with a systematic error; compare the means across bath sizes and cutoffs.
- `metadata["onset_offset"]` takes the smallest level offset at or above the
  threshold over all twists (within degeneracy tolerance), regardless of strength.
  It is `None` if no such level was found. Check the per-twist `lowest_continuum`
  values and the onset of appreciable probe weight. A large offset can reflect a
  small final cutoff, finite level spacing or an inappropriate threshold.
- The factory must keep its mode labels fixed. Use twists strictly inside $(0,1)$; the
  velocities come from central differences of `factory(z ± derivative_step)`.
- A fixed `FermionOperator` probe may act on impurity modes only. Bath operators change with the
  twist; pass a callable `h -> FermionOperator` instead.
- `reference_factory` sets `compress=False`. Compression removes the dark-mode final states
  of probes such as `current`.
- Continuum spectra use the QP backend. The populations of driven states, and with them a
  master equation that would use the decay rates as loss channels, are not computed.

From the command line, `qdjj-solver spectrum` runs the same calculation from a JSON file with a
`twisted-grid` bath and a `spectrum` block ([input files](interfaces.md#continuum-spectra)).
Driven junctions use `twisted_floquet_transitions` and `twisted_dressed_spectrum`
([Floquet guide](floquet.md#decay-of-dressed-states)). [Tutorial 12](../examples/12_ionization/README.md)
works through an ionization spectrum and the decay rate of a driven doublet.
