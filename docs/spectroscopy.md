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
states = solve_floquet(periodic, cutoff=0, sector=Sector(0, 0),
                       options=dict(floquet_cutoff=4, selection="all", method="dense"))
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
`lines` merges degenerate multiplets, making the combined strength invariant under
changes of basis within a retained degenerate subspace. It omits the same-state,
zero-photon expectation contribution while retaining elastic harmonics.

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

Supply the initial-state populations explicitly through their weights. Predicting
steady-state populations requires an additional model of relaxation. Broadening
specifies the plotted line shape; physical line widths require a dynamical model
of the relevant decay and dephasing processes. A visible line requires both a
nonzero matrix element and population in its initial state.

## Check captured strength and convergence

Inspect `completeness`, the fraction of the sum-rule strength included in the calculation.
Increase the number of final states and the harmonic window, and verify that the spectral lines are stable. A complete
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
average a family of baths instead. The levels of `twisted_grid(pairs, twist)` move up by one
spacing as the twist $z$ runs over $[0,1)$, so that the twist average of the line spectrum
approximates the continuum spectrum. This includes threshold singularities and resonance widths
below the level spacing. The physics manual derives the construction and its error control in
“Transitions into the continuum” (`sec:continuum-spectra`). It applies it to the ionization of a
trapped quasiparticle in “Example: ionization of a trapped quasiparticle” (`ch:ex-ionization`).

```python
import numpy as np
from qdjj_solver import Sector
from qdjj_solver.qp_solver import reference_factory, twisted_resolvent, twisted_transitions

# z -> reference_model(twisted_grid(3, z), ...): one lead, compress=False by default
factory = reference_factory(3, u=2., gamma=.4, geometry="single", symmetry=False)
spectrum = twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), cutoff=1,
                               omega_max=5., twists=16)       # doublet -> singlet + QP
edges = np.linspace(1., 3., 41)
histogram = spectrum.density(edges, "continuum")               # flow boxes: no broadening parameter
omega = np.linspace(1., 3., 201)
eta = spectrum.suggested_eta(1e-3, window=(1., 3.))
smooth = spectrum.broadened(omega, eta)                        # twist-averaged Lorentzian
aliasing = spectrum.aliasing_error(omega, eta)                 # from the two halves of the twist set
fractions = twisted_resolvent(factory, "charge", initial_sector=Sector(1, 1), cutoff=1,
                              omega_max=5., twists=16)         # Lanczos, no final eigenstates
assert np.max(abs(fractions.spectrum(omega, eta) - smooth)) < 1e-3
print(spectrum.thresholds.mean(), spectrum.metadata["onset_offset"], aliasing.max())
```

The two estimators check each other:

- **Flow boxes** (`TwistedSpectrum.density`). Each pole carries its Hellmann–Feynman velocity
  $d\omega/dz$. Over its share of the twist period it is spread uniformly across the interval that
  it sweeps. The bin averages need no broadening parameter, and they converge as the
  number of twists and the bath grow.
- **Twist-averaged resolvent** (`broadened`, `resolvent`, `TwistedResolvent.spectrum`). The
  Lorentzian spectrum of half width `eta` is averaged over the twists. Its aliasing error decays
  as $e^{-2\pi N_z\eta/v_{\max}}$. `suggested_eta(accuracy)` chooses `eta` for a target accuracy,
  and `aliasing_error` estimates the error from the even and odd halves of an equally spaced
  twist set. `twisted_resolvent` obtains it from Lanczos continued fractions without final
  eigenstates, so larger final sectors are affordable.

Choosing the parameters:

| Setting | Role | Check |
|---|---|---|
| `pairs`, `scale` | Level density of the twisted grid | Repeat with more pairs; the flow boxes converge as the grid is refined, not only as the twist set grows. |
| `window`, `tail_nodes` | Twisted levels only for $\lvert\xi\rvert<$ `window`; fixed Gauss nodes beyond | Keep `window` well above the largest frequency of interest; `measure_error` reports the tail quadrature. |
| `twists` | Number $N_z$ of bath members | Use an even number; compare `aliasing_error` with the spectrum. |
| `cutoff`, `final_cutoff` | QP cutoffs of the initial and final sectors | The default `final_cutoff = cutoff + 1` describes a bound complex plus one outgoing QP as accurately as the complex itself; `metadata["onset_offset"]` must be small. |
| `omega_max` | Final states computed by `twisted_transitions`; for `twisted_resolvent`, the upper end of the Ritz-value convergence check | Lines above `omega_max` are missing from `twisted_transitions`, and so are their Lorentzian tails inside the window; `completeness` gives the fraction of the sum rule retained. The continued fractions always carry the whole sum rule, so set `omega_max` just above the window there: converging every Ritz value of a large sector takes many steps. |
| `threshold` | Lower poles are bound lines (`lines()`) | `"auto"` uses the opposite-parity ground state plus the gap. |

Diagnostics and pitfalls:

- `thresholds` should vary little with the twist. A large `initial_energy_spread` in the
  metadata means that the bath is too coarse for the bound states.
- An onset of the continuum well above `thresholds` signals a QP cutoff that is too small
  for the final states.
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
