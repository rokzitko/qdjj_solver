# Physical models and conventions

## From objects to a calculation

The usual sequence is `DiscreteBath` → `Hamiltonian` → `solve` → `Eigenstates`.
`reference_model` constructs a symmetric dot junction; `make_model` combines an
explicit `Impurity`, reservoir list and tunnelling matrices. `Sector` selects
conserved total quantum numbers. Solver options control the numerical method
applied to that fixed Hamiltonian.

The [static workflow](static_calculations.md) maps a complete physical example
onto these objects. The [constructor reference](reference/models.md) lists
parameter names and defaults extracted from the implementation; this chapter explains
their physical conventions. The [custom-model chapter](custom_models.md) develops the
general construction with matched Python and JSON examples.

## Units and energy reference

Energies, gaps, hybridizations and Hamiltonian residual norms use the units
of the supplied Hamiltonian. The units of solver tolerances depend on the
[method and criterion](reference/options.md).
`Impurity.anderson(u, detuning, field)` constructs

```math
H_d=\frac U2(n_d-1)^2+\epsilon(n_d-1)+B S_d^z,
\qquad S_d^z=(n_\uparrow-n_\downarrow)/2.
```

Here $n_d=n_\uparrow+n_\downarrow$. The empty, spin-up, spin-down, and doubly
occupied states have energies $U/2-\epsilon$, $B/2$, $-B/2$, and $U/2+\epsilon$,
respectively, with `detuning` $=\epsilon$ and `field` $=B$.
$B$ is a Zeeman **energy**, supplied as `field`. Convert a magnetic field in tesla
to this energy using the relevant $g$-factor. Positive `field` raises the spin-up level. For the conventional Anderson
impurity $H_A=\epsilon_d n+U n_\uparrow n_\downarrow+B S_z$, the conversion is

```math
\epsilon=\epsilon_d+\frac U2,\qquad H_d=H_A-\epsilon_d.
```

Thus set `detuning=epsilon_d+u/2`. Add $\epsilon_d$ to the reported impurity energy
to recover the conventional additive reference; excitation differences are
unaffected. For a complete reservoir model, also account for the bath reference
below. Spin observables use units of $\hbar$, and `field` is the energy multiplying
that dimensionless spin.

The functions `make_model` and `reference_model` subtract the disconnected
BCS vacuum energy

```math
E_{\mathrm{BCS}}^{(0)}=
\sum_l\sum_i\left(\xi_{li}-\sqrt{\xi_{li}^2+\Delta_l^2}\right).
```

For one Anderson impurity, the full finite-system energy in the conventional
electron Hamiltonian is therefore

```math
E_{\mathrm{conventional}}=E_{\mathrm{reported}}+\epsilon_d+E_{\mathrm{BCS}}^{(0)}.
```

A coupled-reservoir QP vacuum retains its energy difference from that same
reference in `metadata["bath_vacuum_shift"]` and in the Hamiltonian.
At `gamma=0` the dot decouples, but a direct interlead contact can still
shift the reservoir ground energy and carry current.
A user-built `Hamiltonian` uses exactly its specified additive constant.

## Reservoir measure

The [bath representation guide](bath_representations.md) gives complete parameter
tables, switching examples, convergence properties, and measured accuracy/cost
comparisons for the quadratures and surrogate fits summarized here.

`DiscreteBath(xi, weights, delta, bandwidth)` describes spin-degenerate signed
normal levels. For a flat band of half-width $D$, the normal-state density of
states **per spin** is $\rho=1/(2D)$, and

```math
C_{l\sigma}=\sum_i\sqrt{w_{li}}c_{li\sigma},\qquad w_{li}\simeq\rho_l\,d\xi.
```

Weights represent the normal-state measure. The contact operator has normalization
$`\{C_{l\sigma},C_{l\sigma}^\dagger\}=\sum_i w_{li}`$, which may differ from one.
The constructor preserves the supplied weights, since rescaling them to unit sum
would change the physical tunnelling amplitudes.
Each signed level contributes two positive-energy Bogoliubov modes. Weights
must be positive. The bath keeps a fixed copy of the supplied energies and
weights; exact symmetry reductions require exactly mirrored grids.

`cosh_grid(pairs, delta, bandwidth)` uses Gauss–Legendre quadrature in

```math
\xi=\pm\Delta\sinh t,\quad E=\Delta\cosh t,
\quad 0\le t\le\mathrm{asinh}(D/\Delta).
```

It yields `2*pairs` signed levels **per reservoir** and includes the
$\Delta\cosh t$ Jacobian. The weights retain their quadrature values; the zeroth-moment
error is `bath.metadata['measure_error']`.

`fit_surrogate(levels, ...)` fits positive residues to the finite-band function

```math
g(i\omega)=\frac{2}{\pi}
\frac{\arctan[D/\sqrt{\omega^2+\Delta^2}]}{\sqrt{\omega^2+\Delta^2}}.
```

Its default logarithmic mesh and absolute least-squares criterion follow the
published construction in [references](references.md). Settings and fit errors
are recorded. Check excitation energies themselves under bath refinement to assess their accuracy.

`chain_expansion(levels, ...)` constructs the Padé ChE bath of Bobok et al.
(2025), with a finite-band target by default and analytic wide-band coefficients
selected by `wide_band=True`. The returned bath has exact mirrored star
coordinates and unnormalized positive contact weights. In wide-band mode,
`bandwidth` only fixes the density normalization and cancels from physical
hybridizations. See [chain-expansion reservoirs](chain_expansion.md) for the
construction, parameters and independent validation.

## Contacts, phases, and spin mixing

The phase convention places the superconducting phases in the hopping terms.
In this gauge, each reservoir has the real-gap Hamiltonian

```math
H_l=\sum_{i,\sigma}\xi_{li}c_{li\sigma}^\dagger c_{li\sigma}
-\Delta_l\sum_i\left(c_{li\uparrow}^\dagger c_{li\downarrow}^\dagger
+c_{li\downarrow}c_{li\uparrow}\right),\qquad \Delta_l>0.
```

This fixes the pairing sign and operator order used for anomalous expectation
values. Its vacuum contribution is included in the subtraction described above.
In the physical gauge, with real tunnelling amplitudes, the pairing term of lead
$l$ is instead $`-\Delta_l\sum_i(e^{-i\phi_l}c_{li\uparrow}^\dagger c_{li\downarrow}^\dagger+\mathrm{h.c.})`$,
so the pair amplitude $`\langle c_{li\uparrow}^\dagger c_{li\downarrow}^\dagger\rangle`$ is
proportional to $e^{i\phi_l}$. The substitution $c_{li\sigma}\to e^{-i\phi_l/2}c_{li\sigma}$
makes the pair potential real and moves the phase into the tunnelling terms.

In `make_model`, `tunneling[l]` is a matrix with two reservoir-spin rows and
`2*impurity.orbitals` impurity-spin-orbital columns. It enters as
$e^{i\phi_l/2}C_l^\dagger T_l d+\mathrm{h.c.}$ Here $C_l$ and $d$ are columns
of reservoir-contact and impurity annihilation operators. `direct[(l,m)]`
specifies $W_{lm}$, for $l<m$, and contributes
$e^{i(\phi_l-\phi_m)/2}C_l^\dagger W_{lm}C_m+\mathrm{h.c.}$ Both matrices may be
complex and may mix spin projections. Use `twice_sz=None` if spin projection is not conserved.

`bath_reference='coupled'` first diagonalizes the quadratic reservoir Hamiltonian;
that transformation currently requires spin-conserving direct hopping and an
unpolarized quasiparticle vacuum with a nonzero excitation gap. The
isolated-vacuum construction supports general spin-mixing contacts.

`reference_model` constructs a single dot with symmetric lead couplings.
`gamma` is **total** hybridization:
$`\Gamma_l=\pi\rho\,t_l^2`$ for the tunnelling amplitude $t_l$ of lead $l$, $\Gamma=\sum_l\Gamma_l$.
A symmetric junction uses $\Gamma/2$ per lead and phases $[-\phi/2,+\phi/2]$.
Phases are in radians, with $\phi=\phi_R-\phi_L$. In the `(up, down)` spin order,
the reference model's direct contact matrix is

```math
W_{LR}=W_N I+iW_S\sigma_z
=\begin{pmatrix}W_N+iW_S&0\\0&W_N-iW_S\end{pmatrix},
\qquad W_N=\frac{\texttt{rho\_wn}}{\rho},\quad
W_S=\frac{\texttt{rho\_ws}}{\rho}.
```

Both `rho_ws` and `rho_wn` are dimensionless $\rho W$ inputs. The Hamiltonian term
is $e^{-i\phi/2}C_L^\dagger W_{LR}C_R+\mathrm{h.c.}$ This spin-diagonal $W_S$ term
conserves $S_z$; more general spin-mixing contacts can be supplied to `make_model`.

## Model constructors

Import `reference_model` and `make_model` from `qdjj_solver`. Both return a
`Hamiltonian`; calculate its eigenstates by choosing the backend and QP cutoff in
`solve`. The name `reference_model` denotes the convenience constructor used for
the reference junction in the authors' [ASQ variational manuscript](references.md#qp-variational-method).
The earlier single-reservoir and QD-junction
variational papers are listed there as well.

### `reference_model`

| Parameter | Default | Meaning and constraints |
|---|---|---|
| `bath` | Required | One `DiscreteBath`, reused for both leads in a symmetric junction |
| `u` | `2.0` | Impurity interaction $U$, in energy units |
| `gamma` | `0.4` | Nonnegative **total** hybridization, in energy units; split equally between junction leads |
| `phi` | `3*pi/5` | Junction phase difference in radians; ignored for a single reservoir |
| `rho_ws` | `0.0` | Dimensionless spin-dependent direct contact $\rho W_S$ defined above |
| `rho_wn` | `0.0` | Dimensionless spin-independent direct contact $\rho W_N$ defined above |
| `geometry` | `"junction"` | `"junction"` for two leads or `"single"` for one; the latter requires both direct contacts to be zero |
| `detuning` | `0.0` | $\epsilon_d+U/2$, in energy units; zero makes the empty and doubly occupied **isolated dot** degenerate |
| `field` | `0.0` | Local Zeeman energy; positive values raise spin-up |
| `symmetry` | `True` | Use eta coordinates when eligible; otherwise keep physical-impurity coordinates |
| `compress` | `True` | Freeze dark modes in their vacuum when eligible; use `False` for the full finite-bath spectrum |
| `bath_reference` | `"isolated"` | `"isolated"` BCS reservoirs or `"coupled"` quadratic environment |
| `coefficient_tolerance` | `1e-14` | Nonnegative Hamiltonian-coefficient cleanup tolerance, in energy units |

All scalar physical parameters and the cleanup tolerance must be finite.
At zero detuning, a particle–hole asymmetric bath or nonzero `rho_wn` can
shift the mean dot occupation away from one. Eta
coordinates require a junction with an exactly mirrored bath, `detuning=0`,
`rho_wn=0`, and `bath_reference="isolated"`. Compression additionally requires
`rho_ws=0`. Inspect `h.metadata["paired_mode_compression"]` for the actual choice.
These are Python defaults; the unified CLI instead defaults to `compress=false`.

### `make_model`

This constructor supports multiple impurity orbitals and distinct reservoirs.
Let `L` be the number of reservoirs and `M=impurity.orbitals`.

| Parameter | Default | Meaning and constraints |
|---|---|---|
| `impurity` | Required | An `Impurity` with `M` positive-integer orbitals and a Hermitian fermion operator |
| `baths` | Required | Nonempty sequence of `L` `DiscreteBath` objects |
| `tunneling` | Required | `L` finite complex matrices of shape `(2, 2*M)`, in energy units; reservoir-spin rows, impurity-spin-orbital columns |
| `phases` | `None` | `L` finite phases in radians; `None` means all zero |
| `direct` | `None` | Mapping `(l, m)` to finite complex `(2, 2)` contact matrices in energy units, with `0 <= l < m < L`; `None` means no direct contacts |
| `phase_velocities` | `None` | `L` finite phase derivatives with respect to the chosen parameter; `None` means zero, so no `phase_derivative` observable is added |
| `eta_basis` | `False` | Request verified symmetric single-dot eta coordinates; incompatible models raise an error |
| `compress_pairs` | `False` | Freeze dark modes; requires eligible eta coordinates and zero direct hopping |
| `bath_reference` | `"isolated"` | `"isolated"` or `"coupled"`; coupled coordinates require spin-conserving direct hopping and a gapped, unpolarized reservoir vacuum |
| `coefficient_tolerance` | `1e-14` | Finite nonnegative Hamiltonian-coefficient cleanup tolerance, in energy units |
| `direct_derivatives` | `None` | Mapping of observable names to contact mappings in the same form as `direct`; choose names distinct from impurity observables and `phase_derivative` |

Eta coordinates require two identical mirrored baths, a half-filled Anderson
impurity, equal real spin-independent tunnel contacts, and only the pure $W_S$
direct contact defined above, together with `bath_reference="isolated"`.
For `eta_basis=True` use `Impurity.anderson(..., detuning=0.)`. The constructor
checks `impurity.metadata["kind"] == "anderson"` and an explicit zero
`detuning` in that metadata. Algebraically equivalent terms alone do not
identify the model. In a multi-orbital JSON input these declarations belong in
`model.impurity.metadata`; use them only when the terms implement that impurity.
Both baths must have the same gap and exactly equal, identically ordered `xi`
and `weights`. The contact symmetry tests allow absolute roundoff of $10^{-14}$;
`compress_pairs=True` requires the direct contact to vanish exactly.
See [coordinates and compression](bath_representations.md#coordinates-compression-and-chains)
for representation choices and [input files](interfaces.md#input-files-and-terminal-commands)
for the JSON equivalents.

## General impurities and finite geometries

Impurity modes are `(orbital 0 up, down, orbital 1 up, down, ...)`; their
Hilbert space is untruncated. `Impurity(orbitals, operator)` accepts arbitrary
fermionic interactions, exchange, pair hopping, and local pairing.
`Impurity.from_integrals(one_body, interaction=None, constant=0.0)` uses

```math
H=C+\sum_{ab}h_{ab}d_a^\dagger d_b
+\frac14\sum_{abcd}U_{abcd}d_a^\dagger d_b^\dagger d_d d_c,
```

with $`h_{ab}=\texttt{one\_body}[a,b]`$, antisymmetrized two-electron integrals,
and $C=\texttt{constant}$. All indices label spin-orbitals. The factor $1/4$
accounts for antisymmetry in
both index pairs.

For arbitrary chains, stars, or imported discretizations, use
`Hamiltonian(operator, nimp, spins, eta_labels=None, observables={}, metadata={})`.
`spins[i]` is a twice-spin mode label `+1` or `-1`; the first `nimp` modes are
exempt from the QP cutoff. The operator expression specifies all hoppings
and interactions and hence the physical geometry.

## Fermionic algebra

Monomials use signed, one-based indices: `+(i+1)` creates, `-(i+1)` annihilates.
Products have mathematical order, with the rightmost factor acting first.
The stored normal-ordered form lists creation operators in ascending mode order
and annihilation operators in descending order. Saved terms contain this
operator sequence and the real and imaginary parts of its coefficient.

The Python functions `create(i)`, `annihilate(i)`, and `number(i)` instead take
zero-based mode indices. For example, `number(0).to_records()` returns
`[{"operators": [1, -1], "real": 1.0, "imag": 0.0}]`.

Operator multiplication and changes of basis apply anticommutation relations
to the full operator **before** projection. For a bath-QP annihilation operator
$c$ and a projector $P$ onto its vacuum, $Pc c^\dagger P=P$, whereas
$(PcP)(Pc^\dagger P)=0$. This matters for composite observables at cutoff boundaries.

`Hamiltonian` checks its operator's mode ranges and parity. It accepts a
Hermiticity error up to $10^{-12}$ times the largest coefficient magnitude.
`h.check_sector(sector)` checks the requested symmetries term by term;
both solvers call it. In `make_model` and
`reference_model`, `coefficient_tolerance` sets an absolute energy scale:
`FermionOperator.cleaned` zeros the real and imaginary parts **separately**
when their absolute values are strictly below the tolerance. For example, at
tolerance one, $0.8+0.8i$ vanishes and $1+0.8i$ becomes 1. Zero disables this
cleanup. The sum of the magnitudes of the coefficient **changes** is recorded in
`metadata["coefficient_cleanup_bound"]`; it bounds the operator-norm change
from this step. Model observables keep their own scales and are exempt from
this Hamiltonian cleanup. Direct `Hamiltonian` construction also leaves the
coefficients as supplied. Conversion to a matrix product operator (MPO)
preserves all remaining coefficients.

## Sectors and canonical coordinates

Both solvers use `Sector(parity=1, twice_sz=1, eta=None, particle_number=None, eta_charge=None)`.
Parity is zero for even, one for odd. `twice_sz=None` retains all spin projections.
`eta` is the product of occupied modes' assigned eta labels and is available only
in compatible representations. `particle_number` fixes total occupation of the
**chosen canonical modes**, when conserved. In a Bogoliubov basis this is the
occupation of the transformed modes; physical electron number is a distinct operator.

In the symmetric half-filled junction at $W=0$, the eta coordinates also give an
additive conserved charge. With mode labels $s_i=\pm1$ (twice the spin projection)
and $\eta_i=\pm1$, including the impurity,

```math
C=\sum_i s_i\eta_i n_i,\qquad
\eta=\prod_i\eta_i^{n_i}=(-1)^{(2S_z-C)/2}.
```

`eta_charge` fixes $C$. At fixed $S_z$, eta parity alone fixes $C$ only modulo
four. Both backends verify conservation term by term when this restriction is
requested. Check which charge contains the state of interest by comparing with
the sector with `eta_charge=None` or by resolving its charge sectors separately.

Model constructors save the electron-to-canonical transformation in
`metadata['coordinates']`.
`h.physical_operator(op)` transforms an expression in electron operators using
that fixed map. Electron ordering is impurity modes, followed by reservoir, level, and
spin indices. User-built models may specify the transformation explicitly.
If none is specified, compatibility checks require an identical Hamiltonian
before reusing states in another calculation.

Eta/paired-mode reduction is restricted to verified symmetric single-dot models.
**`compress=True` fixes discarded dark modes in their vacuum.** The resulting
spectrum is restricted to that subspace. Both QP and DMRG act on the modes retained
by the constructor. For a full finite-bath spectrum, retain all modes with
`compress=False`; the `qdjj-solver` terminal command defaults to this setting for both methods.

Transforming an arbitrary electron operator with `h.physical_operator` requires
an uncompressed model: multiplying separately projected electron operators
would miss vacuum contractions of the discarded modes. The supplied observables
include these contractions. Saved model information identifies the restriction
and the energies of discarded modes.

## Built-in observables

`h.observables` maps names to operators in the model's canonical coordinates.
Solvers report their expectation values as `result.observables[name][i]` for
eigenstate `i`. `Impurity` supplies the default impurity observables; specify
its `observables` dictionary to add operators or replace these definitions.

The names, definitions, availability and units are listed in the
[observable reference](reference/observables.md).

Choose distinct names for custom observables. In particular:

- `Impurity` fills missing `impurity_charge`, `impurity_spin_z` and
  `double_occupancy_0`, `double_occupancy_1`, ... entries. Supplying your own
  `impurity_charge` also changes the `charge` probe without an orbital index.
  `make_model` writes `phase_derivative` whenever any phase velocity is nonzero,
  replacing an impurity observable of that name.
- Static probe names take precedence over a same-named custom observable.
  For instance, `h.probe("charge")` selects `h.observables["impurity_charge"]`;
  use `h.observables["charge"]` explicitly for a custom operator called `charge`.
  Without `orbital`, a periodic probe looks up the sampled observable after
  resolving the `current`, `charge` and `spin_z` aliases. A collision such as
  `spin_plus` can therefore select different operators in static and driven
  calculations. Avoid all names in `qdjj_solver.PROBES` for custom quantities.

The `geometry="single"` reference model has the three impurity observables and
no interlead/phase derivative. General models can supply additional impurity
observables and named `direct_derivatives`. Their units follow the supplied
operator coefficients. Built-in operators already include the transformations
and contractions associated with the constructor's representation.

## Local orbital density matrix

For one impurity orbital, use the ordered basis
$|0\rangle,|\uparrow\rangle,|\downarrow\rangle,|2\rangle$, with
$|2\rangle=d_\uparrow^\dagger d_\downarrow^\dagger|0\rangle$.
In a state of fixed total fermion parity its local RDM is

```math
\rho=\begin{pmatrix}
P_0&0&0&F^*\\
0&P_\uparrow&C&0\\
0&C^*&P_\downarrow&0\\
F&0&0&P_2
\end{pmatrix},\qquad
F=\langle d_\downarrow d_\uparrow\rangle,\qquad
C=\langle d_\downarrow^\dagger d_\uparrow\rangle.
```

Here $P_1=P_\uparrow+P_\downarrow$ and $\langle N\rangle=P_1+2P_2$.
In particular, $\rho_{ab}=\langle |b\rangle\langle a|\rangle$:
the matrix element $\rho_{0,2}=F^*$ is conjugate to the expectation of
$|0\rangle\langle2|=d_\downarrow d_\uparrow$.

For normalized local paired states,

```math
|\pm\rangle=\frac{|0\rangle\pm|2\rangle}{\sqrt2},\qquad
P_\pm=\frac{P_0+P_2}{2}\pm\mathrm{Re}\,F.
```

These are unconditional probabilities and sum to the local even weight
$P_0+P_2$, not necessarily one. Divide by that weight for probabilities
conditioned on even local occupancy. For a variable relative phase,

```math
P_+(\theta)=\frac{P_0+P_2}{2}+\mathrm{Re}(e^{-i\theta}F),\qquad
\max_\theta P_+(\theta)=\frac{P_0+P_2}{2}+|F|.
```

The fixed $P_\pm$ refer to the declared electron gauge. The optimized
probability is different if $F$ is complex. Unit occupation alone does not
distinguish a local spin from a coherent empty/double state or an incoherent
mixture. `orbital_density_properties` reports all of these diagnostics and the
purity, validating Hermiticity, trace, and positivity without renormalizing
the matrix. [Usage examples](interfaces.md#local-orbital-density-matrices)
cover eigenstates and degenerate mixtures.

## Physical derivatives and transitions

To vary the lead phases along a parameter $x$, supply
$\mathrm{d}\phi_l/\mathrm{d}x$ as `phase_velocities`. With all other physical
parameters fixed, the resulting `phase_derivative` is

```math
O_x=\sum_l\frac{\mathrm{d}\phi_l}{\mathrm{d}x}
\frac{\partial H}{\partial\phi_l}.
```

This is the derivative along the specified phase variation, at fixed tunnelling
amplitudes, gaps and other model parameters.
`direct_derivatives[name][(l,m)]` specifies a physical contact observable even
when the corresponding Hamiltonian coupling is zero. Operators are constructed
in the physical gauge and then transformed. Differentiating a parameter-dependent
basis without connection terms would give a different operator. For phase bias,
multiply $\partial H/\partial\phi$ by $2e/\hbar$ to obtain current.

For an exact eigenstate on a differentiable energy branch, the
Hellmann–Feynman relation gives

```math
I_i=\frac{2e}{\hbar}\left\langle\psi_i\left|
\frac{\partial H}{\partial\phi}\right|\psi_i\right\rangle
=\frac{2e}{\hbar}\frac{\partial E_i}{\partial\phi}.
```

At zero temperature, use the lowest branch for the equilibrium current.
At a level crossing, take the appropriate one-sided branch derivatives.
For approximate states, check agreement between the current expectation and
the energy derivative as part of convergence. A parameter-dependent truncated
variational space can contribute additional terms to the derivative of its
approximate energy.

If the numerical Hamiltonian is expressed in an energy unit $E_0$ (`E0`), the current is
`I = (2*e*E0/hbar) * result.observables["phase_derivative"][i]`, with $e>0$.
Convert `E0` to joules to obtain amperes. With gap `delta=1`, the numerical
expectation is a current in units of $2e\Delta/\hbar$. With $\phi=\phi_R-\phi_L$, a
positive $I$ is an electric current from the left to the right lead; the
[conventions](reference/conventions.md) also define the sign of the bias voltage.

Transition matrix elements require states and operators in the same canonical
basis. DMRG also checks the MPS mode ordering, site grouping, and conserved
quantum numbers, and includes the required Jordan–Wigner strings for operators
of odd fermion parity. Independently calculated eigenvectors have arbitrary
phases; compare squared matrix-element magnitudes (transition strengths), or
complete degenerate subspaces, when comparing calculations.
