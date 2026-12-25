# Floquet calculations

Periodic modulation of model parameters, such as the impurity level, the
superconducting phase, the hybridization or the interaction, dresses the subgap
states and splits them at resonances. This page explains how to specify a drive,
which method to use, how to read the results, how to compute probe matrix elements
and spectra, and how to check convergence. The calculation yields quasienergies,
harmonic weights, Floquet modes and transition matrix elements. Specify Floquet-state
populations explicitly; predicting steady-state populations requires an additional model of dissipation.

The theory is developed in the physics manual: chapters “Floquet theory for periodically
driven systems” (`ch:floquet`), “Driving the junction” (`ch:driving`), “Numerical methods for driven
problems” (`ch:drivenmethods`) and “Probing the driven junction” (`ch:probes`). The
[tutorials](../examples/README.md) work through examples from an isolated dot to
spectroscopy of the driven junction.

Sambe diagonalization, the one-period propagator and the rotating-wave model use
the QP backend. The high-frequency effective Hamiltonian is an ordinary static
`Hamiltonian`, so it can also be solved with DMRG.

## Conventions

For a first driven calculation, read [Specifying a drive](#specifying-a-drive)
and [Methods](#methods), then use the conventions below to interpret the output.
Start from a checked [static calculation](static_calculations.md), retain fixed
coordinates, and identify the relevant undriven transition before choosing a
frequency. [Probe matrix elements and spectra](spectroscopy.md) supplies a small,
self-contained spectroscopy example.

Energies and the drive frequency $\Omega$ use the Hamiltonian's energy unit
(typically $\Delta=1$), with $\hbar=1$. `residual_tolerance` and
`step_tolerance` use this unit; the ARPACK `tolerance` is relative.
The period is
$T=2\pi/\Omega$ and the time origin is $t=0$. A periodic Hamiltonian is stored as
harmonics

```math
H(t)=\sum_k H_k\,e^{ik\Omega t},\qquad H_{-k}=H_k^\dagger,\qquad
H_k=\frac{1}{T}\int_0^T H(t)\,e^{-ik\Omega t}\,dt .
```

Only $k\ge 0$ is stored for the Hamiltonian; probe harmonics carry both
signs. A Floquet state and its periodic modes $u_m$ are

```math
\psi(t)=e^{-i\varepsilon t}\sum_m e^{im\Omega t}\,u_m ,
```

and the truncated Sambe (extended-space) eigenvalue problem is

```math
\sum_{m'}\left(H_{m-m'}+m\Omega\,\delta_{mm'}\right)u_{m'}=\varepsilon\,u_m ,
\qquad -M\le m,m'\le M .
```

The Floquet cutoff $M$ is `FloquetOptions.floquet_cutoff`. The pair
$`(\varepsilon+\ell\Omega,\,u_{m-\ell})`$ describes the same physical state for
every integer $\ell$, and moves the harmonic centroid
$\langle m\rangle=\sum_m m\lVert u_m\rVert^2$ to $\langle m\rangle+\ell$. The
mean energy

```math
\bar E=\varepsilon-\Omega\langle m\rangle=\frac{1}{T}\int_0^T\langle\psi(t)\vert H(t)\vert\psi(t)\rangle\,dt
```

is invariant under this choice. Sambe and rotating-wave results use the
centroid formula for `mean_energies`. The propagator uses the time average
before truncating the mode harmonics. Its `centroids` are normalized by
the retained weight, so substituting them in the formula can give a
different value at finite $M$.

Quasienergies are reported on one branch:

- `branch="label"`, the default for tracked states: let $a$ be the static state
  assigned to a Floquet state. The branch is chosen so that the centroid of the
  projection onto $a$,
  $c_a=\sum_m m\lvert\langle a\vert u_m\rangle\rvert^2/\sum_m\lvert\langle a\vert u_m\rangle\rvert^2$,
  lies in $[-1/2,1/2)$. For a uniquely assigned nonresonant state the
  quasienergy then tends to the static energy as the drive vanishes. Labels
  can exchange at a resonance; follow both members of the resonant pair.
- `branch="centroid"`, the default for `selection="all"`: the total centroid
  $\langle m\rangle$ lies in $[-1/2,1/2)$.
- `folded` maps every quasienergy into the zone $[c-\Omega/2,c+\Omega/2)$,
  where $c$ is `zone_center`.

The branch shift can move mode components beyond $\lvert m\rvert=M$. The stored
harmonic window then grows accordingly, and the `harmonic_indices` field lists the
retained $m$.

The **energy zero** is that of the model ([models](models.md#units-and-energy-reference)).
$H_0$ contains all c-number constants, so quasienergies are directly comparable
with static energies. Driving $\epsilon$ or $U$ also drives the constants of
$H_d=(U/2)(n_d-1)^2+\epsilon(n_d-1)$. A constant term in $H_k$ with $k\ne0$
multiplies $\psi(t)$ by a periodic global phase. Such terms are kept by default,
so the Floquet problem uses $H(t)$ exactly as built; their values are recorded in
`periodic.metadata["floquet"]["scalar_harmonics"]`. With
`drop_scalar_harmonics=True` they are removed. In the infinite harmonic space
this leaves quasienergies, mean energies and static weights unchanged, while
redistributing the harmonic weights of $u_m$. At finite $M$ check convergence
in the chosen gauge.
For a decoupled dot driven by $\epsilon(t)=\epsilon_0+A\cos\Omega t$, a state of
charge $n_d$ has harmonic weights $J_m((n_d-1)A/\Omega)^2$ with the constants kept
and $J_m(n_dA/\Omega)^2$ with them dropped. Keeping them measures the charge from
half filling, reducing the largest Bessel argument across all charge sectors
from $2A/\Omega$ to $A/\Omega$ for $A>0$.

## Specifying a drive

`PeriodicHamiltonian.from_parameters` samples a model builder over one period:

```python
import numpy as np
from qdjj_solver import ParameterDrive, PeriodicHamiltonian, Sector, cosh_grid, reference_model
from qdjj_solver.qp_solver import solve_floquet

base = dict(bath=cosh_grid(pairs=2, bandwidth=5.), u=1.6, gamma=.3, phi=.8, detuning=.2,
            symmetry=False, compress=False)
drives = [ParameterDrive.cosine("phi", .05),                        # phi0 + 0.05 cos(omega t)
          ParameterDrive.cosine("detuning", .02, phase=np.pi/2)]    # epsilon0 + 0.02 cos(omega t + pi/2)
periodic = PeriodicHamiltonian.from_parameters(reference_model, base, drives, omega=.57)
states = solve_floquet(periodic, cutoff=2, sector=Sector(0, 0), options=dict(floquet_cutoff=4, states=2))
print(states.quasienergies, states.static_weights[:, :2])
```

Each `ParameterDrive` displaces one builder keyword,
$p(t)=p_0+\sum_n A_n\cos(n\Omega t+\theta_n)$, with one `Harmonic(order, amplitude, phase)`
per term. Amplitudes carry the parameter's units, so phase amplitudes are in
radians. The keyword must be a real scalar or, with `index=`, a selected
element of a real one-dimensional array, such as the `phases`
of `make_model`. Several parameters may be driven together, with relative phases
$\theta_n$. `PeriodicHamiltonian.from_callable(function, omega)` samples an
arbitrary `function(t)` that returns a `Hamiltonian`. The static states that label
the dressed states are eigenstates of a reference Hamiltonian: the undriven model
`builder(**base)` for `from_parameters`, and for `from_callable` the `reference=`
argument or, without it, the time average $H_0$. A builder failure, such as
$\Gamma(t)<0$, is reported with the time at which it occurred.

**Sampling.** The model is built at `samples` equally spaced times (default 64).
Each operator coefficient is Fourier transformed, which retains harmonics up to
$k=\lceil N/2\rceil-1$ for $N$ samples. With `verify=True` the builder is also
evaluated at the midpoints between samples. There the $\ell_1$ norm of the
coefficient differences must not exceed `sampling_tolerance` (default $10^{-9}$).
This bounds the Hamiltonian operator-norm error **at those midpoints**.
`periodic.metadata["floquet"]` records `harmonic_l1` and `hermiticity_error`.
With `verify=False` the midpoint evaluations and `interpolation_error` are
omitted. `sample_cleanup_bound` is the largest reported Hamiltonian cleanup
bound at the original sample times. The independent Fourier
`coefficient_tolerance` (default $10^{-14}$) removes small real and imaginary
parts separately, **including those of observables**. `cleanup_bound` sums
coefficient changes only for the nonnegative Hamiltonian harmonics.

With `observables=True` (default), every sample must provide the same observable
names. `periodic.observables[name][k]` stores their nonzero Fourier components.
With `False` a named reference observable such as `phase_derivative` cannot
be recovered as a driven probe. Supply its signed harmonics explicitly or
resample. An electron probe obtained from a fixed electron map remains available.
The midpoint check covers the Hamiltonian only. For a highest harmonic $k_{\max}$
use $N>2k_{\max}$. For example, $\cos(16\Omega t)$ is unity at all eight samples
and their midpoints for $N=8$, so even a zero interpolation error can conceal
aliasing. With $N=33$ the harmonic is resolved. For nonlinear drives, refine
`samples` until both the energies and the probe matrix elements are stable.

**Fixed canonical coordinates.** The QP basis is defined in the canonical
(Bogoliubov) coordinates of the model. Every sample must have the same
canonical coordinates as the reference, compared through `coordinate_fingerprint()`,
a checksum of the declared electron-to-canonical map; otherwise construction raises
`ValueError`. The implemented methods assume fixed coordinates; a moving basis
would additionally require the connection term $-iU^\dagger\partial_tU$.
Examples of changes that can cause rejection are:

- the gap $\Delta$ or the bath grid, which define the Bogoliubov transformation;
- a phase drive with paired-mode compression, whose retained modes depend on $\phi$;
- a detuning or $\rho W_N$ drive of `reference_model(symmetry=True)` that
  switches the eta representation on and off;
- driven phases or direct hopping that change the reservoir eigenmodes
  with `bath_reference="coupled"`.

Build Floquet models with `symmetry=False, compress=False`. The check compares
coordinates rather than options, so a drive that leaves them fixed, such as $U$
in eta coordinates, is accepted. A Hamiltonian without
`metadata["coordinates"]` needs `from_callable(..., assume_fixed_coordinates=True)`
or a [coordinate declaration](custom_models.md). This option bypasses the
fingerprint check even when a declaration exists. The mode labels must still
match. Use it only when the physical transformation is known to be fixed.

Each harmonic must also conserve the requested sector, because a projection
silently drops terms that leave it. Drives of $\epsilon$, $\phi$, $\Gamma$, $U$
and a longitudinal field conserve parity and $S_z$, while a transverse field
requires `twice_sz=None`. A detuning drive breaks eta parity.

### Phase drive and voltage

Phases enter the hoppings as $e^{i\phi_l/2}C_l^\dagger T_l d$, so a time-dependent phase
describes a voltage drive. With $\phi=\phi_R-\phi_L$ and the bias voltage $V=V_L-V_R$, the
electric potential of the left lead relative to the right one, the Josephson relation is
$\dot\phi=2eV/\hbar$ ([conventions](reference/conventions.md)). For a weak
drive $\phi(t)=\phi_0+A\cos(\Omega t+\theta)$,
$`H_{\pm1}\approx(A/2)e^{\pm i\theta}\,\partial H/\partial\phi`$: the drive couples through the
`phase_derivative` operator; the current operator is $2e/\hbar$ times it. The exact harmonics
(a Jacobi–Anger series) and the gauge equivalence with a level drive are derived in the
physics manual, section “Phase drive, voltage and the Josephson relation”
(`sec:phase-voltage`).

## Methods

### Sambe diagonalization

`solve_floquet(periodic, cutoff=None, sector=..., options=None, static=None)`
diagonalizes the truncated Sambe matrix. Both representations first build
the sparse Fock-space matrix of each Hamiltonian harmonic. `max_nnz` applies
to each of these matrices separately; `metadata["sambe_nnz"]` can be larger.

- `basis="fock"` uses the full QP Fock basis of the sector at the given cutoff,
  so the Sambe dimension is $(2M+1)d$, with $d$ the dimension of the sector.
  In **either basis**, `method="auto"` diagonalizes Sambe matrices up to
  `dense_dimension` (default 2000) densely and uses shift-invert for larger ones.
  Even explicit shift-invert falls back to dense for Sambe dimension below
  `max(8, 2*eigenpairs_per_target + 2)`. Check `metadata["eigensolver"]`.
  An explicit `method="dense"` bypasses `dense_dimension` for the Sambe
  matrix; `max_dimension` and the dense storage check still apply.
  - Shift-invert factorizes $Q-\sigma$ by sparse LU at each target $\sigma$ and
    runs ARPACK. The default targets are the static energies of the tracked states
    plus `target_shift` (default $10^{-7}$ in energy units).
  - The vectors from all targets are merged by pivoted QR and a Rayleigh–Ritz
    step, and identified replicas are removed.
  - Each tracked state must be assigned a distinct Floquet state with at least
    `tracking_threshold` weight on it. Near a resonance, the eigenpairs closest to
    one target can be replicas of the state assigned at another target; the number
    of eigenpairs for a missing **default** target is doubled, up to
    `max_eigenpairs_per_target` and at most the Sambe dimension minus two.
    Explicit `targets` are used once, as supplied, without offset or doubling.
    Avoid exact eigenvalues: the shifted matrix can be singular.
  - LU fill-in grows quickly with $d$ and $M$. The solver checks the sparse
    Sambe storage estimate before factorization and the LU factor sizes **after**
    factorization. Leave headroom beyond `max_memory_gib` for peak usage.
- `basis="eigen"` truncates to the `basis_states` lowest static eigenstates
  of the reference Hamiltonian, uses the matrix elements $\langle a\vert H_k\vert b\rangle$
  between them and gives Sambe dimension $(2M+1)K$ for $K$ retained states.
  - Choose the truncation to retain complete degenerate static multiplets;
    splitting a multiplet raises `ValueError`.
  - `fock_residuals` reports each state's residual in the full cutoff Fock
    space, providing a diagnostic of convergence in the number $K$ of retained static states.
- `selection="tracked"` (default) matches up to `states` low-lying static states
  (at most the sector dimension) to Floquet states by maximizing the sum of
  their assigned weights. An assigned weight below
  `tracking_threshold` raises `RuntimeError`.
- `selection="all"` returns the candidates left after removing identified replicas, ordered by
  quasienergy **before** the reporting branch shift. The returned quasienergies
  need not be sorted. Labels can repeat; `dressed_state(a)` uses the unique
  state labelled `a` if available, otherwise the largest static weight on `a`.
  For a complete set, use dense diagonalization and check `metadata["complete"]`.
  This flag compares the state count with the representation dimension. At small
  $M$, distorted replicas can survive the overlap test. Check the residuals and
  repeat with a larger $M$ even if the count agrees. Shift-invert requires
  explicit `targets` with this selection and finds only nearby states.

`residuals` combine two parts:

- the window residual $\lVert(Q_M-\varepsilon)u\rVert$ of the truncated matrix
  before the reporting branch shift, which measures eigensolver
  accuracy and is enforced against `residual_tolerance`;
- the leakage of $H$ into the omitted harmonics $\lvert m\rvert>M$.

Both are also stored separately, as `metadata["window_residuals"]` and
`metadata["leakage"]`. Because the untruncated Sambe operator is
self-adjoint, an exact quasienergy in the chosen many-body space lies within the
combined residual. The bound is first order; for an isolated quasienergy the
actual error is usually much smaller.

### Reuse a static calculation

Pass QP `Eigenstates` as `static=` to reuse a reference in a frequency or
amplitude scan. The solver checks the coordinates against the reference or
time average, the Fock basis (including sector and cutoff) and the eigenpair
count. It does **not** compare physical Hamiltonians. To track the undriven
reference, solve `periodic.reference` and check its full fingerprint before
reuse. Even in identical coordinates a different reference can change labels,
shift-invert targets and the subspace retained by `basis="eigen"`.

For Fock dimension $D$ the minimum counts are:

| Calculation | Required static eigenpairs |
|---|---|
| Sambe or propagator, `basis="fock"` | `min(states, D)`; supply one more if available to diagnose a split multiplet |
| Sambe or propagator, `basis="eigen"` | `min(basis_states + 1, D)`; `states` must not exceed `basis_states` |
| `rwa_model` | `max(states) + 1` for the list of static indices; no gap check |

For example, the following scan point retains two static states and uses the
third to check the gap:

```python
from qdjj_solver import solve

even = Sector(0, 0)
ref = solve(periodic.reference, 2, even, options={"eigenpairs": 3})
assert ref.hamiltonian.fingerprint() == periodic.reference.fingerprint()
projected = solve_floquet(periodic, 2, even, static=ref,
                          options=dict(basis="eigen", basis_states=2, states=2))
print(projected.residuals, projected.fock_residuals)
```

For $K<D$, a gap smaller than $10^{-8}\max(1,\lvert E_{K-1}\rvert)$
between the last retained and first omitted static eigenvalue is rejected
(indices start at zero). A well-separated boundary still requires convergence
checks in $K$: a tiny projected residual can coexist with a large
`fock_residuals` value.

### One-period propagator

`floquet_propagator` has the same signature. Like QuTiP's `FloquetBasis`, it
avoids the extended (Sambe) space.

- **Integration.** The Schrödinger equation with $H(t)=\sum_k H_k e^{ik\Omega t}$ is
  integrated over one period, with all stored harmonics and no Floquet cutoff. The
  scheme is the fourth-order commutator-free Magnus integrator, with `steps` steps
  per period. The initial `steps` must exceed `2*floquet_cutoff + 1`,
  including when `step_check=True`. This is separate from the number of
  `samples` used to construct the drive.
  Exponentials come from eigendecompositions, so every step is unitary up to roundoff.
- **Quasienergies.** Complex Schur decomposition gives the eigenvalues $\lambda$
  of $U(T)$. The solver folds $-\arg\lambda/T$ into the zone centred on `zone_center`.
- **Modes.** Mean energies from time averages select the central replica. The
  modes are then Fourier transformed and truncated to $\lvert m\rvert\le M$;
  `boundary_weights` reports the weight outside this window. `static_weights`
  sums only the retained harmonics, so increasing $M$ can change state assignments.
- **Step check.** With `step_check=True` (default) the propagation is done with
  `steps` and with `2*steps` steps, and the finer result is reported.
  `metadata["step_errors"]` holds the Richardson estimate
  $\lvert\Delta\varepsilon\rvert/15$ of its error, which `step_tolerance` can enforce.
  The matching minimizes total quasienergy distance modulo $\Omega$ before
  state selection. The tolerance applies to **all** matched states. The
  dimensionless `residuals` test the diagonalization of the computed $U(T)$;
  they can be tiny even with a large time-step error.

The representation is dense and limited to `dense_dimension` in the
many-body space. Sambe `method` and `targets` have no effect here. For $N$
steps in the reported calculation and dimension $d$, the solver caches step
propagators and sampled states if each array ($16Nd^2$ bytes) fits in less
than a quarter of `max_memory_gib`. Otherwise it repeats the propagation
and accumulates Fourier coefficients directly. A Fock-basis propagator
provides an independent check of the Floquet cutoff $M$ for small $D$.

### High-frequency expansion

`periodic.van_vleck(order)` returns the van Vleck effective Hamiltonian through
order $\Omega^{-n}$, where $n$ is `order` (0, 1 or 2, default 2); the expansion is
given in the physics manual, section “The high-frequency expansion” (`sec:van-vleck`).

For $\Omega$ large compared with the many-body spectral width, the order-$n$
quasienergy error is $O(\Omega^{-(n+1)})$ at fixed drive harmonics. The
first-order term vanishes when each $H_k$ commutes with $H_{-k}$, as for a
single cosine drive with any phase. For subgap resonances use Sambe
diagonalization or the propagator.

The result is a static `Hamiltonian` for either backend. The commutators
are formed before QP truncation: projecting a commutator can retain virtual
transitions lost by projecting each harmonic first. Use `cutoff=None` on
both sides to test the predicted scaling against Sambe results for a small
finite bath. The copied observables are time averages without the
$O(1/\Omega)$ kick-operator correction.

### Rotating-wave model

`rwa_model(periodic, states, photons, ...)` restricts the Sambe matrix to the
pairs $\vert a_i,n_i\rangle$ of static states and photon numbers:

```math
Q^{\mathrm{RWA}}_{ij}=\big(H_{n_i-n_j}\big)_{a_ia_j}+n_i\Omega\,\delta_{ij}.
```

Choose the photon numbers so that the diagonal entries
$(H_0)_{a_i a_i}+n_i\Omega$ are nearly degenerate. For absorption from $a$
to $b$ with $E_b-E_a\approx\Omega$, use `states=[a, b]` and `photons=[0, -1]`.
When the two diagonal entries coincide, the matrix has splitting
$2\lvert(H_1)_{ab}\rvert$. For a weak phase drive this is
$A\lvert\langle a\vert\partial_\phi H\vert b\rangle\rvert$ to leading order;
the time average $H_0$ itself changes at order $A^2$. The model neglects
counter-rotating terms (Bloch–Siegert shift) and the AC Stark shifts from all
other states, both of second order in the drive amplitude. `effective_matrix`
holds $Q^{\mathrm{RWA}}$. Supply equal-length, nonempty lists of nonnegative
integer state indices and signed integer photon numbers. Each pair must
be distinct. A static index can occur at several photon numbers. All levels of this matrix
are returned, with the reporting branch shift applied to `quasienergies`.
Use `np.linalg.eigvalsh(result.effective_matrix)` for the unshifted levels.
`residuals` refers to this small matrix alone; zero
`boundary_weights` here carries no information about omitted harmonics.

At the particle–hole-symmetric point ($\epsilon=0$, $\rho W_N=0$), a phase drive
conserves eta parity, restricting allowed couplings to states within each eta sector. For
the parameters of [`examples/floquet.py`](../examples/floquet.py)
the lowest two even states have opposite eta parity at $\epsilon=0$, so the
example uses $\epsilon=0.2$.

## Transitions and spectra

For a probe $`X(t)=\sum_kX_k\,e^{ik\Omega t}`$, the $q$-th harmonic of the
matrix element from $\beta$ to $\alpha$ gives a line of strength
$\lvert X^{(q)}_{\alpha\beta}\rvert^2$ at $\varepsilon_\alpha-\varepsilon_\beta+q\Omega$.
Positive frequencies indicate absorption and negative ones stimulated emission.
For the sum rule and the Mollow and Autler–Townes patterns see
“Probing the driven junction” (`ch:probes`).

Continue with `periodic` and the imports from [Specifying a drive](#specifying-a-drive):

```python
options = dict(floquet_cutoff=6, selection="all", method="dense")
states = solve_floquet(periodic, 2, Sector(0, 0), options)
table = states.matrix_elements("charge")
lines = table.lines(initial=states.dressed_state(0))
omega_grid = np.linspace(0., 1.5, 1501)
spectrum = table.spectrum(omega_grid, width=0.002, kind="rate")
odd = solve_floquet(periodic, 2, Sector(1, 1), dict(floquet_cutoff=6, states=2))
tunnelling = odd.matrix_elements("d_up_dagger", states)
```

- **Calling convention.** The [QP function](reference/api.md#qp-backend-qdjj_solverqp_solver)
  `floquet_matrix_elements(odd, "d_up_dagger", states)` is equivalent to the
  last line above. Use `ket_states` and `bra_states` to restrict the initial
  and final state indices, respectively.
- **Probes.** Probes are given by name (`periodic.probe(name)`), as a `FermionOperator`
  (treated as time independent), or as a dictionary of harmonics. Named observables use
  their sampled harmonics: the current under a phase drive depends on time, while charge,
  spin and electron operators remain time independent in fixed coordinates.
- **Compatibility.** The two results must belong to the same drive (equal checksums
  `PeriodicHamiltonian.fingerprint()`) and the same scalar gauge (`drop_scalar_harmonics`).
  Sectors, QP cutoffs, representations and methods may differ.
- **`FloquetTransitions`.** It holds `photons` ($q$), `elements` $X^{(q)}_{\alpha\beta}$,
  `frequencies`, `strengths`, `total` (the sum-rule value in the destination QP space)
  and `completeness` (`captured/total`). `complete` checks the final-state
  selection and count. Check [captured strength and convergence](spectroscopy.md#check-captured-strength-and-convergence)
  even when it is true.
- **`lines(initial, weights)`.** It returns `SpectralLines` out of the chosen initial states,
  by default the dressed ground state if selected. Merging complete degenerate
  multiplets removes the dependence on their basis. Photon numbers are [aligned to a common
  branch](spectroscopy.md#inspect-the-line-list-before-broadening) before merging.
  For a transition table formed from **one result object**, the zero-frequency
  contribution within one multiplet is dropped; elastic lines at nonzero
  multiples of $\Omega$ are kept by default.
- **`spectrum(..., kind)`.** The default `kind="signed"` gives $`S(\omega)=\sum_l s_l\,L(\omega-\omega_l)`$
  with Lorentzian or Gaussian half width `width` at half maximum. `kind="net"` gives
  absorption minus stimulated emission. `kind="rate"` gives $S(\omega)+S(-\omega)$.
  For a probe $\lambda X(t)\cos(\omega t+\theta)$, multiply this sum by $\pi\lambda^2/2$
  for the phase-averaged golden-rule rate at $\omega>0$ with $\hbar=1$.

Choose the initial populations explicitly; predicting steady-state populations
requires a model of relaxation. Probing the pumped pair from one dressed state
gives the Mollow pattern. An initial state outside the pair can reveal the
Autler–Townes doublet.

### Decay of dressed states

A drive can ionize a subgap state when a replica reaches a symmetry-allowed continuum
and the coupling is nonzero. A single finite bath shows avoided crossings. With
twist averaging, an isolated resonance in a smooth continuum can be approximately
Lorentzian. Its centre relative to the static energy estimates the AC Stark shift
and its full width at half maximum estimates the decay rate in units with $\hbar=1$.

```python
from qdjj_solver import ParameterDrive, Sector
from qdjj_solver.qp_solver import (periodic_reference_factory,
                                   twisted_dressed_spectrum)

family = periodic_reference_factory(
    2, ParameterDrive.cosine("detuning", .2), 2.2, samples=16,
    u=2., gamma=.4, geometry="single", detuning=0.)
dressed = twisted_dressed_spectrum(
    family, 0, sector=Sector(1, 1), window=(-.3, .3), cutoff=2,
    twists=8, options=dict(floquet_cutoff=2))
resonance = dressed.resonance(0., .1)              # quartiles of the twist-averaged weight
print(resonance["center"], 2*resonance["hwhm"])    # Stark shift and decay rate
```

- **`twisted_dressed_spectrum`** returns the twist average of
  $`A_a(\omega)=\sum_{\alpha m}\lvert\langle a\vert u_{\alpha m}\rangle\rvert^2\,\delta(\omega+E_a-\varepsilon_\alpha+m\Omega)`$
  for the static state `label`, subtracting its energy $E_a$ at each twist. `method="states"`
  diagonalizes the Sambe matrix densely and returns a `TwistedSpectrum`. `method="lanczos"`
  returns continued fractions of the Fock-space Sambe matrix (`TwistedResolvent`),
  even when `options.basis="eigen"`. The outer `method` determines the
  algorithm. `window` filters the reported poles for `"states"`; for Lanczos it
  sets the convergence interval. Both average the static multiplet uniformly.
  For Lanczos, check `metadata["converged"]`: the [convergence checks](spectroscopy.md#spectra-into-the-continuum)
  apply to both ends of `window`.
- **Line shape.** `resonance` infers the width from quartiles assuming a truncated
  Lorentzian. Inspect the peak and vary the fitting window. Overlapping peaks,
  a nearby threshold or an infinite `hwhm` invalidate a simple lifetime estimate.
- **`twisted_floquet_transitions`** gives probe lines from a dressed state to the
  selected Floquet candidates, with Sambe Hellmann–Feynman velocities.
  The final sector always uses dense Sambe diagonalization with `selection="all"`.
  The same sector reuses this result and excludes **all** harmonics within the
  initial multiplet. A different initial sector uses the supplied method and
  selection. The interval from `omega_min` (default zero) to `omega_max` includes
  both endpoints. Set a negative lower limit to include stimulated emission.
  To recover the static lines at zero drive, match the bath, sectors, initial
  state and frequency window and use `final_cutoff=cutoff` in `twisted_transitions`.
- **Replica checks.** For dense Sambe calculations, inspect `metadata["twists"]`
  at each twist. Compare `bra_states` (transitions) or `floquet_states` (dressed
  spectrum) with `sambe_dimension` divided by $2M+1$. Excess replicas at small
  $M$ can double-count spectral weight. Check `max_residual` and repeat at larger $M$.
- **Bound states.** Both eigenstate calculations classify a Floquet state
  as bound when its time-averaged weight on the selected static subspace
  exceeds one half. `bound_states="auto"` selects static levels at least
  `degeneracy_tolerance` below the estimated one-QP edge. A positive integer
  selects that many lowest levels; `None` or zero leaves all lines unbound.
  Sideband frequencies alone cannot determine this classification.
  The automatic and positive-integer choices can trigger dense static solves
  even for `twisted_dressed_spectrum(method="lanczos")`. Pass `bound_states=None`
  there to skip this work: the continued fractions carry no bound-state labels.
  The Lanczos path still evaluates the factory at neighbouring twists and
  needs room for the sparse Sambe matrix as well as the [Lanczos basis](spectroscopy.md#solver-settings-and-convergence).
- **Static multiplets.** For these twist families, `basis="eigen"` starts at
  `basis_states` and searches for a gap separately at each twist, computing up
  to 16 additional static eigenpairs. The gap must exceed
  $\max(10^{-6},\tau)\max(1,\lvert E\rvert)$, where $\tau$ is
  `degeneracy_tolerance` and $E$ the lower energy of the pair. If no such
  gap is found, the full basis is used if reached; otherwise change
  `basis_states`. Allow for the larger Sambe matrices when estimating storage.
- **Weak drive.** For $`H(t)=H_0+A\,X\cos\Omega t`$ the one-photon absorption rate approaches the golden rule
  $`\Gamma=(\pi A^2/2)\,S_X(\Omega)`$, with $S_X$ from the static twisted spectrum of the same
  bath family. The Floquet calculation uses one QP cutoff for all states, so compute $S_X$ with
  `final_cutoff=cutoff`. Check the [static onset and threshold](spectroscopy.md#spectra-into-the-continuum):
  the common cutoff can raise the onset relative to the default static calculation.
- **Twists.** A narrow resonance can transfer weight between levels over a small
  twist interval. Double the twist count and check both the peak shape and the
  inferred width. Repeat at a finer bath discretization.
- **Apparent widths.** Even when all relevant decay channels are closed, the AC Stark shift
  varies with the twist. This gives an apparent width that decreases as the bath is refined.
  Above $2\Delta$ the drive can also break a pair, and the final states contain two continuum
  quasiparticles. The twist average of these states converges only as the bath is refined.

## Results

`FloquetStates` uses one layout for all methods; its fields are listed in the
[result reference](reference/results.md#floquet-states).

`fock_modes()` expresses static-basis modes in the Fock basis, and
`mode_at(t)` and `state_at(t)` return $u(t)$ and $\psi(t)$. Persistence through
`save_result` currently supports static eigenstates. `PeriodicHamiltonian.record()` and
`from_record()` give a JSON-compatible description of the drive.

## Convergence and pitfalls

- **Separate approximations.** Check convergence in the Floquet cutoff $M$
  (leakage, boundary weights, propagator comparison), the static basis $K$
  (`fock_residuals`), the QP cutoff, the bath discretization, the number of
  samples (`interpolation_error`) and the propagator steps (`step_errors`).
  Assess continuum accuracy through bath refinement with the other approximations converged at each size.
- **Discretized continuum.** A finite bath replaces the continuum by discrete
  levels. Replicas of these levels cross the subgap quasienergies at multiphoton
  resonances and produce many narrow avoided crossings. Their positions and gaps
  depend on the discretization. In the continuum limit they represent the
  decay of the dressed subgap state; the closed finite-bath calculation represents
  their effect as a redistribution of spectral weight among discrete states.
  Follow dressed states through their `static_weights` and identify physical features
  by their stability under bath refinement. Average over a twisted bath family to obtain
  the decay rate ([decay of dressed states](#decay-of-dressed-states)).
- **Degeneracies.** The modes and labels of states inside a degenerate static
  multiplet depend on the basis. Compare whole multiplets. At an isolated
  two-state resonance the rotating-wave model gives equal weights on both states.
- **Resonances.** A harmonic window can retain only one member of a resonant
  pair $\vert a,m\rangle$, $\vert b,m-1\rangle$ at its edge. Check convergence
  in $M$ even for weak drives. The solver raises an error if it identifies two
  tracked states as replicas of one Floquet state.
- **Branches.** Replicas differ in quasienergy by multiples of $\Omega$.
  Distinct degenerate states can also have equal `folded` values.
  A branch shift leaves `folded` and `mean_energies` unchanged. The choice of a lowest
  quasienergy depends on the selected zone; use the label of the dressed static
  ground state to identify that reference state.

## Validation

The tests of the Floquet methods, of probe matrix elements and of spectra, and the
independent electron-space propagation, are listed in
[validation](validation.md#independent-physics-checks).

## References

The Sambe (extended-space) formulation follows Shirley and Sambe; the
high-frequency expansion follows Eckardt and Anisimovas, and Bukov, D'Alessio
and Polkovnikov; the propagator uses the commutator-free Magnus integrators of
Blanes and Moan, and of Alvermann and Fehske. Full citations are listed under
[Floquet methods](references.md#floquet-methods).
