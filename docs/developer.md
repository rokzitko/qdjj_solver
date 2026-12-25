# Architecture and extension guide

This page is for developers who change or extend the package. The physical definitions
are defined in the physics manual and summarized in the
[conventions reference](reference/conventions.md); the test and CI policy is in
[validation](validation.md), and the documentation rules are in
[documentation](documentation.md).

## Layout

| Location | Responsibility |
|---|---|
| `src/qdjj_solver/common/` | Backend-independent physics: fermionic algebra (`algebra.py`), reservoirs (`baths.py`), models and observables (`models.py`), orbital density matrices (`density.py`), Hamiltonians and sectors (`problem.py`), periodic drives (`floquet.py`), probes (`probes.py`), spectra (`spectra.py`), configuration files and records (`io.py`) |
| `src/qdjj_solver/qp_solver/` | Fock basis and diagonalization (`basis.py`, `solver.py`), reusable calculations (`workspace.py`), progress and cancellation (`execution.py`), Floquet states and matrix elements (`floquet.py`, `transitions.py`), twisted-bath calculations (`continuum.py`), comparisons with supplied NRG data (`nrg.py`), legacy DMRG references (`reference.py`), persistence and the legacy command line |
| `cpp/core.cpp` | Native C++17/pybind11 Fock basis and operator action, used by `qp_solver` |
| `src/qdjj_solver/dmrg_solver/` | MPS layout and MPO compilation (`mpo.py`), TeNPy optimization and residuals (`solver.py`), bond refinement and state comparisons (`convergence.py`), checkpoints (`io.py`) and legacy references (`legacy.py`) |
| `src/qdjj_solver/api.py`, `cli.py` | Backend dispatch (`solve`, `save_result`, `load_result`) and the unified command line |
| `src/qpsolver/` | Compatibility imports and the legacy `qpsolver` command; keep this façade working |
| `tests/` | Numerical, interface, persistence, packaging and documentation checks |
| `examples/` | Tutorials (`examples/NN_topic/`) and small interface examples |
| `applications/` | [Literature reproductions](../applications/README.md) with inputs, references and reports |
| `convergence/`, `large_Gamma/`, `NRG_comparisons/` | [QP and bath errors](https://github.com/rokzitko/qdjj_solver/blob/main/convergence/README.md) (checkout only), [large hybridization](../large_Gamma/README.md) and [NRG comparisons](../NRG_comparisons/README.md) |
| `docs/`, `docs/manual/`, `tools/` | User and developer manual, physics manual, generators and checks |

## Design rules

- **Shared physical definitions.** Models, operator algebra, coordinate conventions and serialization routines
  belong in `common`. The backends use the same `Hamiltonian` and do not maintain separate
  physical conventions.
- **Lazy optional dependencies.** The base package and the QP backend must work without
  TeNPy or HDF5; import them only inside `dmrg_solver`, and dispatch to the DMRG backend
  lazily in `api.py`.
- **Canonical coordinates.** Every operator, observable and probe acts in the canonical
  (Bogoliubov) coordinates of its model. Physical electron operators are transformed with
  `Hamiltonian.physical_operator`, which requires an uncompressed model; results with
  different `coordinate_fingerprint()` values cannot be combined.
- **Explicit numerical settings.** Options are frozen dataclasses with validated fields and
  a docstring per field; the [option reference](reference/options.md) is generated from them.
- **Python 3.11 compatibility** and the style of the surrounding code; `ruff` runs in CI.

## Numerical conventions and pitfalls

- `bandwidth` is the normal-state **half**-bandwidth; bath weights represent the
  normal-state measure. Do not silently normalize coarse quadrature or surrogate weights.
- `reference_model(gamma=...)` uses the **total** hybridization; papers may quote per-lead
  couplings. `detuning=epsilon_d+u/2` vanishes at the particle–hole symmetry
  point of the isolated dot. Check the [junction symmetry](models.md#reference_model) separately.
- Phases are in radians; the reference junction uses $[-\phi/2,+\phi/2]$ with
  $\phi=\phi_R-\phi_L$. A positive local `field` raises the spin-up level.
- Python `solve(..., cutoff=None)` keeps the full declared finite bath, while the
  `qdjj-solver` command defaults to cutoff two.
- `compress=True` freezes discarded dark modes in their vacuum; use `compress=False` for a
  full finite-bath spectrum, for electron operators and for every drive.
- Find the global ground state by comparing the relevant sectors; at finite field, include
  both doublet spin projections.
- The current is $`(2e/\hbar)\,\partial E/\partial\phi`$, positive from the left to the right
  lead; state its normalization explicitly. The bias voltage is $V=V_L-V_R$, so
  $\dot\phi=2eV/\hbar$.
- Distinguish the eigensolver residual, QP-cutoff or bond-dimension convergence, and bath
  convergence: a small residual does not establish continuum accuracy.
- At exact degeneracy compare complete multiplets; individual eigenvectors are basis
  dependent and single-vector Lanczos may miss a repeated eigenvalue.

## Extending the package

Each extension needs an independent test ([validation](validation.md)) and documentation
in all three places ([documentation](documentation.md)). Typical cases:

- **A model or impurity.** Build it with `Impurity` (or `Impurity.from_integrals`) and
  `make_model`; declare observables in canonical coordinates and keep the
  electron-to-canonical map in `metadata["coordinates"]`. Test against the independent
  tensor-product electron Hamiltonian of `tests/electron_oracle.py`.
- **A built-in observable.** Add it to the model and describe it in `OBSERVABLE_DOCS`
  (`common/models.py`); `tests/test_docs.py` requires the descriptions to cover exactly the
  built-in observables.
- **A probe.** In `common/probes.py`, add the name to `PROBES` and its description to
  `PROBE_DOCS`, in the same order. Map an observable probe to its model observable in
  `OBSERVABLE_PROBES`; for an electron operator, add the name to `ELECTRON_PROBES` and the
  operator to `electron_probe`.
- **A drivable parameter.** Supply the undriven value in `base`. `ParameterDrive`
  accepts a real scalar or, with `index`, one element of a real one-dimensional
  array. To drive a complex hopping, for example, expose its real amplitude
  and phase as separate builder keywords. Keep canonical coordinates fixed
  throughout the period. Compare the sampled harmonics with a known modulation
  and refine the samples for both Hamiltonian and observables.
- **A reservoir representation.** Return a `DiscreteBath` whose weights represent the
  normal-state measure, and document its parameters and convergence in
  [bath representations](bath_representations.md). For JSON support register
  the kind in `common.io.bath_from_config` and document it in `docs/formats.toml`.
  Test the kernel against the intended band and compare Python and JSON bath records.
- **A spectrum estimator.** Keep state preparation and operator projection in
  `qp_solver/continuum.py`, and evaluation from saved poles or fractions in
  `common/spectra.py`. Check a small dense spectrum, a degenerate multiplet
  and a zero probe. For CLI support update `SPECTRUM_KEYS`, `spectrum_from_config`
  and `cli.spectrum_main` together. Test the restored record on a second grid.
- **An option or result field.** Add the dataclass field with a docstring (plain text and
  double-backtick literals), validate it in `__post_init__`, then run
  `python tools/gen_docs.py` to regenerate the reference pages.
- **A user-facing error message.** Add an entry to `docs/troubleshooting.toml`;
  the generator checks that the quoted message occurs in the code.

### Exposing an extension

1. Export a public name in the appropriate `__init__.py` and `__all__`.
   Check imports with the base installation and preserve the `qpsolver` façade.
   Add any newly supported constructor to `docs/parameters.toml`. The
   [API reference](reference/api.md) also lists selected submodule functions
   from `API_HELPERS` in `tools/gen_docs.py`.
2. Keep backend dispatch in `api.py`. For a new calculation option, check
   direct solves and, where applicable, `QPWorkspace.solve`. Include settings
   that affect a reused result in the corresponding cache key. Compare fresh
   and reused results after varying the setting.
3. If persisted data change, update writers, loaders, validation and
   `docs/formats.toml`. Round-trip complex results and test old and unsupported
   versions. For changes to physical coordinates or MPS layout, test that
   incompatible saved states are rejected.
4. Regenerate the references, run the focused numerical tests and follow
   the [documentation checks](documentation.md#checks). For shipped assets,
   check the source archive and installed wheel as described in
   [validation](validation.md#local-checks).

## Native extension

`cpp/core.cpp` enumerates Fock bases and applies operators. Reinstall the package
(`python -m pip install -e '.[dmrg,dev]'`) after changing it or the build configuration, so
that Python uses the rebuilt extension. The sanitizer and native-coverage CI jobs are
described in [validation](validation.md#native-instrumentation).
