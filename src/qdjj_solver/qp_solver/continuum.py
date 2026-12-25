"""Continuum spectra from families of twisted finite baths.

A twisted bath family H(z), 0 <= z < 1 (``twisted_grid``), moves the mirrored levels
outwards within the twisted window. The twist average of the discrete line spectrum
of the finite Hamiltonian then approximates the continuum spectrum, including
threshold singularities and resonance widths below the level spacing.
``twisted_transitions`` returns the poles with their Hellmann--Feynman flow
velocities (``TwistedSpectrum``); ``twisted_resolvent`` returns Lanczos continued
fractions of the connected probe images (``TwistedResolvent``). The Floquet functions
apply the same construction to driven junctions.
"""

from __future__ import annotations

from dataclasses import asdict, replace
from numbers import Real
from time import perf_counter

import numpy as np
from scipy.linalg import eigh_tridiagonal
from threadpoolctl import threadpool_limits

from ..common.algebra import FermionOperator, is_integer
from ..common.baths import twist_points, twisted_grid
from ..common.floquet import PeriodicHamiltonian, quasienergy_distance
from ..common.models import reference_model
from ..common.problem import Sector, check_transition
from ..common.spectra import TwistedResolvent, TwistedSpectrum, degenerate_groups, flow_velocities
from .basis import FockBasis
from .solver import ProjectedOperator, SolverOptions, preflight, same_basis, solve


def _twists(twists):
    if is_integer(twists):
        return twist_points(int(twists))
    values = np.asarray(twists, float)
    if values.ndim != 1 or len(values) == 0:
        raise ValueError("twists must be a positive integer or a sequence of twists")
    return values


def _nonnegative_integer(value, name):
    if not is_integer(value) or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer")
    return int(value)


def _options(options):
    if options is None:
        return SolverOptions()
    if isinstance(options, dict):
        return SolverOptions(**options)
    if not isinstance(options, SolverOptions):
        raise ValueError("options must be SolverOptions, a dict or None")
    return options


def _with(options, **changes):
    values = asdict(options)
    values.update(changes)
    return SolverOptions(**values)


def _probe(hamiltonian, probe, orbital):
    """The probe in the canonical coordinates of one member of the family."""
    if isinstance(probe, str):
        return hamiltonian.probe(probe, orbital)
    if orbital is not None:
        raise ValueError("orbital applies to named probes only")
    if isinstance(probe, FermionOperator):
        if any(abs(op) > hamiltonian.nimp for key in probe.terms for op in key):
            raise ValueError("a fixed FermionOperator probe may act on impurity modes only, because the bath "
                             "coordinates change with the twist; pass a callable h -> FermionOperator")
        return probe
    if callable(probe):
        operator = probe(hamiltonian)
        if not isinstance(operator, FermionOperator):
            raise ValueError("a probe callable must return a FermionOperator")
        return operator
    raise ValueError("the probe must be a name, an impurity FermionOperator or a callable")


def _labels(h):
    return h.nimp, tuple(h.spins), None if h.eta_labels is None else tuple(h.eta_labels)


def _derivative_samples(factory, twist, step):
    """Require three distinct interior twists before evaluating the model family."""
    if not isinstance(step, Real) or not 0 < twist - step < twist < twist + step < 1:
        raise ValueError("derivative_step must be positive and give distinct twists strictly inside (0, 1)")
    return factory(twist), factory(twist + step), factory(twist - step)


def _derivative(factory, twist, step):
    """H(z) and the central difference dH/dz of a model family with fixed mode labels."""
    h, plus, minus = _derivative_samples(factory, twist, step)
    if _labels(plus) != _labels(h) or _labels(minus) != _labels(h):
        raise ValueError("the model family changes its mode labels with the twist; keep the number of levels fixed")
    derivative = ((plus.operator - minus.operator)*(1/(2*step))).cleaned(0.)
    return h, derivative


def _group_solve(h, cutoff, sector, state, options, tolerance):
    """Eigenstates up to and including the complete degenerate group of ``state``."""
    dimension = preflight(h, cutoff, sector, _with(options, eigenpairs=1))["dimension"]
    if state >= dimension:
        raise ValueError("initial_state exceeds the dimension of the initial sector")
    count = min(dimension, state + 2)
    while True:
        method = "dense" if count >= dimension - 1 else options.method
        result = solve(h, cutoff, sector, _with(options, eigenpairs=count, method=method), observables=())
        labels = degenerate_groups(result.energies, tolerance=tolerance)
        members = np.flatnonzero(labels == labels[state])
        if members[-1] < count - 1 or count == dimension:
            return result, members
        count = min(dimension, 2*count)


def _window_solve(h, cutoff, sector, upper, options, tolerance, dense_dimension):
    """All eigenstates with energy <= upper, and the complete degenerate group at the top."""
    dimension = preflight(h, cutoff, sector, _with(options, eigenpairs=1))["dimension"]
    if dimension <= dense_dimension:
        result = solve(h, cutoff, sector, _with(options, eigenpairs=dimension, method="dense"), observables=())
    else:
        count = min(64, dimension - 2)
        while True:
            result = solve(h, cutoff, sector, _with(options, eigenpairs=count), observables=())
            labels = degenerate_groups(result.energies, tolerance=tolerance)
            inside = int(np.searchsorted(result.energies, upper, "right"))
            # Complete once a state above the window is found that does not share a group with the window's top.
            if result.energies[-1] > upper and (inside == 0 or labels[-1] != labels[inside - 1]):
                break
            if count >= dimension - 2:
                result = solve(h, cutoff, sector, _with(options, eigenpairs=dimension, method="dense"),
                               observables=())
                break
            count = min(dimension - 2, 2*count)
    keep = int(np.searchsorted(result.energies, upper, "right"))
    # The elastic projector needs the full top multiplet even when only
    # its first members lie in the requested frequency window.
    end = keep
    while 0 < end < len(result.energies) and result.energies[end] - result.energies[end-1] <= tolerance:
        end += 1
    result = replace(result, energies=result.energies[:end], vectors=np.asarray(result.vectors)[:, :end],
                     residuals=result.residuals[:end], qp_weights=result.qp_weights[:end])
    return result, keep, dimension


def _threshold(h, energy, sector, cutoff, options):
    """One-QP edge relative to the initial energy, resolving final parity and spin only."""
    baths = h.metadata.get("bath")
    if not baths:
        raise ValueError("threshold='auto' needs the bath records of a model constructor; pass a threshold")
    gap = min(b["delta"] for b in baths)
    spins = [None] if sector.twice_sz is None else [sector.twice_sz - 1, sector.twice_sz + 1]
    energies = []
    for twice_sz in spins:
        complex_sector = Sector(1 - sector.parity, twice_sz)
        try:
            energies.append(solve(h, cutoff, complex_sector, _with(options, eigenpairs=1), observables=()).energies[0])
        except ValueError:
            continue
    if not energies:
        raise ValueError("no opposite-parity sector found for the continuum threshold")
    return float(min(energies) + gap - energy)


def _elastic_vectors(h, basis, embedded, state, options, tolerance, final):
    """Find the continuation of an initial multiplet at a different QP cutoff."""
    # Additional states can move below the multiplet when the cutoff changes.
    # Stop once no omitted direction can carry more than half the initial weight.
    vectors = final.vectors if final is not None else np.empty((basis.dimension, 0))
    gram = embedded.conj().T @ embedded
    while True:
        overlaps = vectors.conj().T @ embedded
        missing = gram - overlaps.conj().T @ overlaps
        if len(overlaps) == basis.dimension or np.linalg.eigvalsh(missing)[-1] <= .5:
            break
        index = min(basis.dimension - 1, max(state, 2*len(overlaps) - 1))
        final, group = _group_solve(h, basis.cutoff, basis.sector, index, options, tolerance)
        vectors = final.vectors[:, :group[-1]+1]
    if not len(overlaps):
        return vectors
    # Sum squared overlaps over the initial multiplet. In a degenerate final
    # eigenspace use the eigenvectors of the restricted initial projector, so
    # that an arbitrary choice of final eigenbasis cannot change the subtraction.
    labels = degenerate_groups(final.energies[:len(overlaps)], tolerance=tolerance)
    weights = np.sum(abs(overlaps)**2, axis=1)
    elastic = []
    for label in np.flatnonzero(np.bincount(labels, weights=weights) > .5):
        indices = np.flatnonzero(labels == label)
        directions, singular, _ = np.linalg.svd(overlaps[indices], full_matrices=False)
        elastic.append(vectors[:, indices] @ directions[:, singular**2 > .5])
    return np.column_stack(elastic) if elastic else vectors[:, :0]


def _probe_images(operator, ini, members, basis, options, tolerance, final=None):
    """Connected probe images and the final elastic subspace at one twist."""
    vi = np.asarray(ini.vectors[:, members])
    same_sector = ini.basis.sector == basis.sector
    if same_sector and () in operator.terms:
        operator = operator - operator.terms[()]  # cancel an arbitrary constant exactly
    probe = ProjectedOperator(operator, ini.basis)
    if same_basis(ini.basis, basis):
        images = np.column_stack([probe.action(v) for v in vi.T])
        return images - vi @ (vi.conj().T @ images), vi

    def between(projected):
        return np.column_stack([projected.action_between(np.ascontiguousarray(v), basis) for v in vi.T])

    images = between(probe)
    if not same_sector:
        return images, None
    # P_f (1 - P_i) X |i>: evaluate X directly into the final basis so
    # that a bath probe can create QPs beyond the initial cutoff.
    embedded = between(ProjectedOperator(FermionOperator.scalar(1.), ini.basis))
    if basis.cutoff >= ini.basis.cutoff:
        within = embedded.conj().T @ images
    else:
        within = vi.conj().T @ np.column_stack([probe.action(v) for v in vi.T])
    images -= embedded @ within
    elastic = _elastic_vectors(ini.hamiltonian, basis, embedded, int(members[-1]), options, tolerance, final)
    images -= elastic @ (elastic.conj().T @ images)
    return images, elastic


def _threshold_value(threshold, z, h, energy, sector, cutoff, options):
    if threshold is None:
        return np.nan
    if isinstance(threshold, str):
        if threshold != "auto":
            raise ValueError("threshold must be 'auto', a number, a callable or None")
        return _threshold(h, energy, sector, cutoff, options)
    if callable(threshold):
        return float(threshold(z, h))
    return float(threshold)


def twisted_transitions(factory, probe, *, initial_sector, omega_max, twists=16, final_sector=None, cutoff=2,
                        final_cutoff=None, initial_state=0, threshold="auto", options=None, orbital=None,
                        derivative_step=1e-5, degeneracy_tolerance=1e-8, dense_dimension=2000) -> TwistedSpectrum:
    """Probe transitions from a discrete state into the computed final states of a twisted-bath family.

    ``factory(z)`` returns the ``Hamiltonian`` at twist z, with mode labels that do
    not depend on z (for example ``reference_factory``). ``probe`` is a probe name, a
    FermionOperator acting on the impurity, or a callable ``h -> FermionOperator``.
    For each twist the initial state ``initial_state`` of ``initial_sector`` (with its
    degenerate partners, uniformly weighted) and all final states up to the frequency
    ``omega_max`` are computed; their flow velocities follow from the
    Hellmann--Feynman theorem with dH/dz from a central difference of step
    ``derivative_step``. Within one sector the probe image is projected off the
    initial multiplet before restriction to the final space. Its elastic continuation
    there (summed squared overlap above one half) is omitted as well.
    ``threshold`` ('auto', a number or ``callable(z, h)``) classifies a level as
    bound only if its energy relative to the initial multiplet mean is strictly
    below the threshold minus ``degeneracy_tolerance``. None disables classification.
    The automatic edge adds the minimum gap to the lowest energy at the initial
    cutoff with parity opposite to the final sector and spin compatible with one
    outgoing QP, then subtracts the initial energy. For further symmetry restrictions
    check the allowed channels and supply an explicit threshold if needed.
    ``final_cutoff`` defaults to ``min(cutoff + 1, h.bath_modes)`` to allow an
    outgoing QP. Final sectors up to ``dense_dimension`` are diagonalized densely.
    The estimator sets the eigenpair counts. An integer ``twists`` selects
    midpoints; an explicit sequence gives equal weight to every entry.
    ``metadata['onset_offset']`` is the minimum over twists of the lowest level
    offset at or above the edge (within tolerance), regardless of probe strength,
    or None if no such level was found.
    """
    options = _options(options)
    initial_state = _nonnegative_integer(initial_state, "initial_state")
    dense_dimension = _nonnegative_integer(dense_dimension, "dense_dimension")
    final_sector = initial_sector if final_sector is None else final_sector
    automatic = final_cutoff is None
    if automatic:
        cutoff = _nonnegative_integer(cutoff, "cutoff")
    if not np.isfinite(omega_max) or omega_max <= 0:
        raise ValueError("omega_max must be positive and finite")
    values = _twists(twists)
    poles = dict(twist_index=[], frequencies=[], strengths=[], velocities=[], bound=[], final=[], initial=[])
    thresholds, totals, energies, details = [], [], [], []
    start = perf_counter()
    for k, z in enumerate(values):
        h, derivative = _derivative(factory, float(z), derivative_step)
        operator = _probe(h, probe, orbital)
        h.check_sector(final_sector)
        check_transition(operator, h.spins, h.eta_labels, initial_sector, final_sector)
        final_cutoff = min(cutoff + 1, h.bath_modes) if automatic else final_cutoff
        ini, members = _group_solve(h, cutoff, initial_sector, initial_state, options, degeneracy_tolerance)
        energy = float(np.mean(ini.energies[members]))
        fin, keep, dimension = _window_solve(h, final_cutoff, final_sector, energy + omega_max, options,
                                             degeneracy_tolerance, dense_dimension)
        with threadpool_limits(limits=options.threads):
            images, excluded = _probe_images(operator, ini, members, fin.basis, options, degeneracy_tolerance, fin)
            vf, vi = np.asarray(fin.vectors[:, :keep]), np.asarray(ini.vectors[:, members])
            df = vf.conj().T @ (ProjectedOperator(derivative, fin.basis).sparse_matrix() @ vf)
            di = vi.conj().T @ (ProjectedOperator(derivative, ini.basis).sparse_matrix() @ vi)
            velocity_f, rotation_f = flow_velocities(fin.energies[:keep], df, degeneracy_tolerance)
            velocity_i, rotation_i = flow_velocities(ini.energies[members], di, degeneracy_tolerance)
            amplitudes = rotation_f.conj().T @ (vf.conj().T @ images) @ rotation_i
            total = np.sum(abs(images)**2)/len(members)
            elastic = np.zeros(keep, bool)
            if excluded is not None:
                # At a crossing a flow eigenvector can also have an inelastic component.
                overlaps = rotation_f.conj().T @ (vf.conj().T @ excluded)
                elastic = np.sum(abs(overlaps)**2, axis=1) > 1 - 1e-10
        edge = _threshold_value(threshold, float(z), h, energy, final_sector, cutoff, options)
        frequencies = fin.energies[:keep] - energy
        for a in np.flatnonzero(~elastic):
            for b in range(len(members)):
                poles["twist_index"].append(k)
                poles["frequencies"].append(fin.energies[a] - ini.energies[members[b]])
                poles["strengths"].append(abs(amplitudes[a, b])**2/len(members))
                poles["velocities"].append(velocity_f[a] - velocity_i[b])
                poles["bound"].append(bool(np.isfinite(edge) and frequencies[a] < edge - degeneracy_tolerance))
                poles["final"].append(int(a))
                poles["initial"].append(int(members[b]))
        thresholds.append(edge)
        totals.append(float(total))
        energies.append(energy)
        above = frequencies[np.isfinite(edge) & (frequencies >= edge - degeneracy_tolerance)]
        details.append(dict(twist=float(z), initial_dimension=int(ini.basis.dimension), final_dimension=int(dimension),
                            lowest_continuum=float(above.min()) - edge if len(above) else None,
                            final_states=int(keep), elastic_states=int(elastic.sum()),
                            initial_group=[int(m) for m in members], top_final_energy=float(fin.energies[keep-1]) if keep else None))
    count = len(poles["frequencies"])
    spectrum = TwistedSpectrum(values, None, poles["twist_index"], poles["frequencies"], poles["strengths"],
                               poles["velocities"], poles["bound"], np.zeros(count, int), poles["final"],
                               poles["initial"], thresholds, totals, energies)
    probe_name = probe if isinstance(probe, str) else type(probe).__name__
    spectrum.metadata = dict(
        kind="static-transitions", probe=probe_name, orbital=orbital, initial_sector=asdict(initial_sector),
        final_sector=asdict(final_sector), cutoff=cutoff, final_cutoff=final_cutoff, initial_state=initial_state,
        omega_max=float(omega_max), derivative_step=derivative_step, degeneracy_tolerance=degeneracy_tolerance,
        options=asdict(options), twists=details, bath=factory(float(values[0])).metadata.get("bath"),
        initial_energy_spread=float(np.ptp(energies)), seconds=perf_counter() - start,
        onset_offset=min((d["lowest_continuum"] for d in details if d["lowest_continuum"] is not None), default=None),
        completeness=spectrum.completeness.tolist(), max_velocity=spectrum.max_velocity(),
        convention="omega_f = E_f - E_i; connected strengths averaged over the initial multiplet")
    return spectrum


def _lanczos(apply, start, *, upper, tolerance, max_steps, lower=-np.inf, check=10, min_steps=10):
    """Fully reorthogonalized Lanczos; check both the poles and their normalized weights."""
    norm = np.linalg.norm(start)
    if norm == 0:
        return np.array([0.]), np.array([]), 0., dict(steps=0, converged=True, invariant=True)
    basis = np.empty((max_steps, len(start)), dtype=start.dtype)
    basis[0] = start/norm
    alphas, betas = [], []
    info = dict(converged=False, invariant=False)
    previous = None
    for n in range(max_steps):
        w = apply(basis[n])
        alpha = float(np.vdot(basis[n], w).real)
        alphas.append(alpha)
        for _ in range(2):
            w = w - basis[:n+1].T @ (basis[:n+1].conj() @ w)
        beta = float(np.linalg.norm(w))
        if beta <= 1e-12*max(1., abs(alpha)):
            info["invariant"] = info["converged"] = True
            break
        if n + 1 >= min_steps and (n + 1) % check == 0:
            ritz, vectors = eigh_tridiagonal(np.array(alphas), np.array(betas))
            residuals = beta*abs(vectors[-1])
            weight = vectors[0]**2
            relevant = (ritz >= lower) & (ritz <= upper) & (weight > 1e-14)
            # An empty Ritz window can precede the arrival of even the strongest
            # pole. Require two successive, nonempty and stable resolutions.
            poles, weights = ritz[relevant], weight[relevant]
            resolved = len(poles) > 0 and np.all(residuals[relevant] < tolerance)
            if (resolved and previous is not None and len(poles) == len(previous[0])
                    and np.max(abs(poles - previous[0])) < tolerance
                    and np.sum(abs(weights - previous[1])) < 1e-10):
                info["converged"] = True
                break
            previous = (poles, weights) if resolved else None
        if n + 1 == max_steps:
            break
        betas.append(beta)
        basis[n+1] = w/beta
    info["steps"] = len(alphas)
    return np.array(alphas), np.array(betas[:len(alphas)-1]), float(norm**2), info


def twisted_resolvent(factory, probe, *, initial_sector, omega_max, twists=16, final_sector=None, cutoff=2,
                      final_cutoff=None, initial_state=0, options=None, orbital=None, tolerance=1e-8,
                      max_steps=2000, degeneracy_tolerance=1e-8) -> TwistedResolvent:
    """Twist family of Lanczos continued fractions for the connected probe response.

    The Lanczos recursion starts from the projected probe image ``X|i>`` in the final
    sector, with the same multiplet subtraction and averaging as ``twisted_transitions``.
    At unequal cutoffs this can require low final states to identify the elastic subspace.
    With full reorthogonalization, convergence requires an invariant Krylov space or
    two consecutive checks ten steps apart resolving the same nonempty set of poles
    below ``omega_max`` (normalized weight above 1e-14). Residuals and pole shifts
    must be below ``tolerance`` in energy units, and the sum of absolute changes in
    normalized weights below 1e-10. Inspect ``metadata["converged"]`` if the
    recursion reaches ``max_steps``. For final dimension D budget at least
    ``16*D*min(max_steps, D)`` bytes for the Lanczos basis.
    """
    options = _options(options)
    initial_state = _nonnegative_integer(initial_state, "initial_state")
    if not is_integer(max_steps) or max_steps < 1:
        raise ValueError("max_steps must be a positive integer")
    final_sector = initial_sector if final_sector is None else final_sector
    automatic = final_cutoff is None
    if automatic:
        cutoff = _nonnegative_integer(cutoff, "cutoff")
    if not np.isfinite(omega_max) or omega_max <= 0:
        raise ValueError("omega_max must be positive and finite")
    values = _twists(twists)
    weights = np.full(len(values), 1/len(values))
    entries = dict(twist_index=[], alphas=[], betas=[], norms=[], initial_energies=[])
    details = []
    start_time = perf_counter()
    for k, z in enumerate(values):
        h = factory(float(z))
        operator = _probe(h, probe, orbital)
        h.check_sector(final_sector)
        check_transition(operator, h.spins, h.eta_labels, initial_sector, final_sector)
        final_cutoff = min(cutoff + 1, h.bath_modes) if automatic else final_cutoff
        ini, members = _group_solve(h, cutoff, initial_sector, initial_state, options, degeneracy_tolerance)
        basis = FockBasis(h.nimp, h.spins, final_cutoff, final_sector, h.eta_labels, options.max_dimension)
        steps = min(int(max_steps), basis.dimension)
        itemsize = 16
        if steps*basis.dimension*itemsize > options.max_memory_gib*1024**3:
            raise MemoryError("the Lanczos basis exceeds max_memory_gib; reduce max_steps or the final sector")
        hamiltonian = ProjectedOperator(h.operator, basis)
        with threadpool_limits(limits=options.threads):
            images, _ = _probe_images(operator, ini, members, basis, options, degeneracy_tolerance)
        for m, image in zip(members, images.T, strict=True):
            with threadpool_limits(limits=options.threads):
                alphas, betas, norm, info = _lanczos(hamiltonian.action, np.asarray(image, complex),
                                                     upper=ini.energies[m] + omega_max,
                                                     tolerance=tolerance, max_steps=steps)
            entries["twist_index"].append(k)
            entries["alphas"].append(alphas)
            entries["betas"].append(betas)
            entries["norms"].append(norm/len(members))
            entries["initial_energies"].append(float(ini.energies[m]))
            details.append(dict(twist=float(z), state=int(m), final_dimension=int(basis.dimension), **info))
    resolvent = TwistedResolvent(values, weights, entries["twist_index"], entries["alphas"], entries["betas"],
                                 entries["norms"], entries["initial_energies"])
    probe_name = probe if isinstance(probe, str) else type(probe).__name__
    resolvent.metadata = dict(
        kind="static-resolvent", probe=probe_name, orbital=orbital, initial_sector=asdict(initial_sector),
        final_sector=asdict(final_sector), cutoff=cutoff, final_cutoff=final_cutoff, initial_state=initial_state,
        omega_max=float(omega_max), tolerance=tolerance, options=asdict(options), fractions=details,
        converged=all(d["converged"] for d in details), bath=factory(float(values[0])).metadata.get("bath"),
        seconds=perf_counter() - start_time)
    return resolvent


def reference_factory(pairs, *, scale=None, window=None, tail_nodes=4, delta=1., bandwidth=100., **model):
    """``z -> reference_model(twisted_grid(pairs, z, ...), **model)`` with ``compress=False`` by default.

    Mirror-symmetric twisted grids keep the eta coordinates of ``symmetry=True``
    available. Compression is off by default because it removes the dark-mode final
    states of probes such as ``current``.
    """
    model.setdefault("compress", False)

    def factory(z):
        return reference_model(twisted_grid(pairs, z, delta, bandwidth, scale, window, tail_nodes), **model)

    factory.settings = dict(pairs=pairs, scale=scale, window=window, tail_nodes=tail_nodes, delta=delta,
                            bandwidth=bandwidth, model={k: v for k, v in model.items()
                                                        if isinstance(v, (bool, int, float, str))})
    return factory


def _periodic_derivative(factory, twist, step):
    """P(z) and the central differences dH_k/dz of a periodic family with fixed mode labels."""
    periodic, plus, minus = _derivative_samples(factory, twist, step)
    if not all(isinstance(p, PeriodicHamiltonian) for p in (periodic, plus, minus)):
        raise ValueError("the factory must return PeriodicHamiltonians")
    labels = (periodic.nimp, periodic.spins, periodic.eta_labels, periodic.omega)
    if any((p.nimp, p.spins, p.eta_labels, p.omega) != labels for p in (plus, minus)):
        raise ValueError("the periodic family changes its mode labels or drive frequency with the twist")
    derivative = {k: ((plus.harmonic(k) - minus.harmonic(k))*(1/(2*step))).cleaned(0.)
                  for k in set(plus.harmonics) | set(minus.harmonics)}
    reference = ((plus.reference.operator - minus.reference.operator)*(1/(2*step))).cleaned(0.)
    return periodic, derivative, reference


def _fock_harmonics(derivative, basis):
    """Projected dH_k/dz for both signs of k."""
    matrices = {}
    for k, operator in derivative.items():
        if not operator.terms:
            continue
        matrix = ProjectedOperator(operator, basis).sparse_matrix().astype(complex)
        matrices[k] = matrix
        if k:
            matrices[-k] = matrix.conj().T.tocsr()
    return matrices


def _sambe_images(matrices, modes, window):
    """(dQ/dz u)_m = sum_k dH_k/dz u_{m-k} on the stored harmonic window."""
    images = np.zeros_like(modes)
    for k, matrix in matrices.items():
        for i, m in enumerate(window):
            j = m - k - window[0]
            if 0 <= j < len(window):
                images[i] += matrix @ modes[j]
    return images


def _floquet_velocities(states, matrices, energies, tolerance):
    """Sambe Hellmann--Feynman velocities and the rotations inside degenerate groups.

    Returns the velocities and a list of (members, vectors) rotations; the rotated
    state j of a group is sum_i vectors[i, j] u_{members[i]}.
    """
    modes = states.fock_modes()
    window = np.asarray(states.harmonic_indices)
    images = _sambe_images(matrices, modes, window)
    velocities = np.real(np.einsum("mdn,mdn->n", modes.conj(), images))
    rotations = []
    labels = degenerate_groups(energies, tolerance=tolerance)
    for label in np.unique(labels):
        members = np.flatnonzero(labels == label)
        if len(members) > 1:
            block = np.einsum("mda,mdb->ab", modes[:, :, members].conj(), images[:, :, members])
            values, vectors = np.linalg.eigh((block + block.conj().T)/2)
            velocities[members] = values
            rotations.append((members, vectors))
    return velocities, rotations


def _rotate(array, rotations, axis):
    """Apply the group rotations to one axis of ``array`` (amplitudes transform like kets)."""
    array = np.moveaxis(np.array(array, complex), axis, -1)
    for members, vectors in rotations:
        array[..., members] = array[..., members] @ vectors
    return np.moveaxis(array, -1, axis)


def _bound_vectors(periodic, cutoff, sector, bound_states, static_options, tolerance, dense_dimension):
    """Static bound states of a sector and the absolute static continuum threshold."""
    if bound_states is None:
        return None, np.nan
    reference = periodic.reference
    if isinstance(bound_states, str):
        if bound_states != "auto":
            raise ValueError("bound_states must be 'auto', a nonnegative integer or None")
        edge = _threshold(reference, 0., sector, cutoff, static_options)
        result, keep, _ = _window_solve(reference, cutoff, sector, edge - tolerance, static_options, tolerance,
                                        dense_dimension)
        return np.asarray(result.vectors[:, :keep], complex), edge
    if not is_integer(bound_states) or bound_states < 0:
        raise ValueError("bound_states must be 'auto', a nonnegative integer or None")
    if bound_states == 0:
        return np.zeros((0, 0), complex), np.nan
    result = solve(reference, cutoff, sector, _with(static_options, eigenpairs=int(bound_states)), observables=())
    return np.asarray(result.vectors, complex), np.nan


def _bound_weights(states, vectors, rotations):
    """Time-averaged weight of each (rotated) Floquet state on the static bound states."""
    if vectors is None:
        return np.zeros(len(states.quasienergies))
    if vectors.shape[1] == 0:
        return np.zeros(len(states.quasienergies))
    projections = np.einsum("da,mdn->man", vectors.conj(), states.fock_modes())
    projections = _rotate(projections, rotations, 2)
    return np.sum(abs(projections)**2, axis=(0, 1))


def _floquet_probe(periodic, probe):
    if isinstance(probe, (str, dict)):
        return probe
    if isinstance(probe, FermionOperator):
        if any(abs(op) > periodic.nimp for key in probe.terms for op in key):
            raise ValueError("a fixed FermionOperator probe may act on impurity modes only, because the bath "
                             "coordinates change with the twist; pass a callable P -> probe")
        return probe
    if callable(probe):
        return probe(periodic)
    raise ValueError("the probe must be a name, an impurity FermionOperator, a dict of harmonics or a callable")


def _floquet_cutoff(periodic, cutoff):
    return periodic.reference.bath_modes if cutoff is None else cutoff


def _solve_floquet(periodic, cutoff, sector, options, tolerance):
    """``solve_floquet``; for ``basis='eigen'`` K grows to the next gap of the static spectrum.

    Degenerate static multiplets move with the twist, so a fixed ``basis_states`` would
    split one at some twists.
    """
    from .floquet import _static_options, solve_floquet
    if options.basis != "eigen":
        return solve_floquet(periodic, cutoff, sector, options)
    dimension = FockBasis(periodic.nimp, periodic.spins, cutoff, sector, periodic.eta_labels,
                          options.max_dimension).dimension
    count = min(dimension, options.basis_states + 16)
    static = solve(periodic.reference, cutoff, sector,
                   _static_options(options, count, dimension <= options.dense_dimension))
    energies = static.energies
    # Iterative eigenvalues split exact multiplets by more than 1e-8; accept only clear gaps.
    gaps = np.flatnonzero(np.diff(energies) > max(tolerance, 1e-6)*np.maximum(1., abs(energies[:-1]))) + 1
    gaps = gaps[gaps >= options.basis_states]
    if not len(gaps):
        if count < dimension:
            raise ValueError("no gap of the static spectrum within 16 states above basis_states; change basis_states")
        size = dimension
    else:
        size = int(gaps[0])
    if size + 1 > len(energies) and size < dimension:
        raise ValueError("no gap of the static spectrum within 16 states above basis_states; change basis_states")
    return solve_floquet(periodic, cutoff, sector, replace(options, basis_states=size,
                                                           states=min(options.states, size)), static=static)


def twisted_floquet_transitions(factory, probe, *, ket_sector, omega_max, bra_sector=None, cutoff=None, twists=16,
                                ket_label=0, omega_min=0., options=None, orbital=None, bound_states="auto",
                                derivative_step=1e-5, degeneracy_tolerance=1e-8) -> TwistedSpectrum:
    """Probe lines into the retained Floquet representation for a twisted-bath drive family.

    ``factory(z)`` returns the ``PeriodicHamiltonian`` at twist z (for example
    ``periodic_reference_factory``). For each twist the final (bra) sector is solved
    by dense Sambe diagonalization in the chosen basis; the initial state is the dressed
    state of the static state ``ket_label`` of ``ket_sector`` (with its degenerate
    partners, uniformly weighted). Lines eps_a - eps_i + q Omega in
    [``omega_min``, ``omega_max``] are kept, with the Sambe Hellmann--Feynman
    velocities. Within one sector all harmonics connecting members of the
    initial multiplet are omitted. In the static eigenbasis the twist family
    searches up to 16 additional eigenpairs for a gap at the truncation. A final
    state is bound when more than half of its time-averaged weight lies on the static
    bound states of its sector: ``bound_states='auto'`` takes the static states below
    the one-QP continuum, an integer the lowest static states, None none.
    To compare with ``twisted_transitions`` at zero drive, set its ``final_cutoff``
    equal to the common QP cutoff used here.
    """
    from .floquet import _options as floquet_options
    from .floquet import _static_options
    options = floquet_options(options)
    ket_label = _nonnegative_integer(ket_label, "ket_label")
    bra_sector = ket_sector if bra_sector is None else bra_sector
    if not np.isfinite(omega_max) or not np.isfinite(omega_min) or omega_max <= omega_min:
        raise ValueError("omega_min and omega_max must be finite with omega_min < omega_max")
    values = _twists(twists)
    same = bra_sector == ket_sector
    complete = replace(options, selection="all", method="dense", states=max(options.states, ket_label + 1))
    tracked = replace(options, states=max(options.states, ket_label + 1))
    poles = dict(twist_index=[], frequencies=[], strengths=[], velocities=[], bound=[], photons=[], final=[],
                 initial=[])
    thresholds, totals, energies, details = [], [], [], []
    start = perf_counter()
    for k, z in enumerate(values):
        periodic, derivative, _ = _periodic_derivative(factory, float(z), derivative_step)
        qp_cutoff = _floquet_cutoff(periodic, cutoff)
        bra = _solve_floquet(periodic, qp_cutoff, bra_sector, complete, degeneracy_tolerance)
        ket = bra if same else _solve_floquet(periodic, qp_cutoff, ket_sector, tracked, degeneracy_tolerance)
        initial = ket.dressed_state(ket_label)
        distance = abs(quasienergy_distance(ket.quasienergies, ket.quasienergies[initial], ket.omega))
        members = np.flatnonzero(distance < degeneracy_tolerance)
        with threadpool_limits(limits=options.threads):
            bra_matrices = _fock_harmonics(derivative, bra.basis)
            bra_velocity, bra_rotations = _floquet_velocities(bra, bra_matrices, bra.quasienergies,
                                                              degeneracy_tolerance)
            if same:
                ket_velocity, ket_rotations = bra_velocity, bra_rotations
            else:
                ket_velocity, ket_rotations = _floquet_velocities(
                    ket, _fock_harmonics(derivative, ket.basis), ket.quasienergies, degeneracy_tolerance)
            transitions = bra.matrix_elements(_floquet_probe(periodic, probe), ket, orbital=orbital)
            elements = _rotate(_rotate(transitions.elements.conj(), bra_rotations, 1).conj(), ket_rotations, 2)
            vectors, edge = _bound_vectors(periodic, qp_cutoff, bra_sector, bound_states,
                                           _static_options(options, 1, True), degeneracy_tolerance,
                                           options.dense_dimension)
            bound = _bound_weights(bra, vectors, bra_rotations) > .5
        frequencies = (bra.quasienergies[None, :, None] - ket.quasienergies[None, None, members]
                       + transitions.photons[:, None, None]*bra.omega)
        strengths = abs(elements[:, :, members])**2
        total = transitions.total[members]
        if same:
            elastic = strengths[:, members, :]
            total = total - np.array([elastic[:, :, b].sum() for b in range(len(members))])
            strengths[:, members, :] = 0.
        keep = (frequencies >= omega_min) & (frequencies <= omega_max) & (strengths > 0)
        for q, a, b in zip(*np.nonzero(keep), strict=True):
            poles["twist_index"].append(k)
            poles["frequencies"].append(frequencies[q, a, b])
            poles["strengths"].append(strengths[q, a, b]/len(members))
            poles["velocities"].append(bra_velocity[a] - ket_velocity[members[b]])
            poles["bound"].append(bool(bound[a]))
            poles["photons"].append(int(transitions.photons[q]))
            poles["final"].append(int(a))
            poles["initial"].append(int(members[b]))
        energy = float(np.mean(ket.mean_energies[members]))
        thresholds.append(edge - float(np.mean(ket.quasienergies[members])) if np.isfinite(edge) else np.nan)
        totals.append(float(np.mean(total)))
        energies.append(float(np.mean(ket.quasienergies[members])))
        details.append(dict(twist=float(z), bra_states=int(len(bra.quasienergies)), initial_group=members.tolist(),
                            mean_energy=energy, bound_states=int(bound.sum()),
                            max_residual=float(np.max(bra.residuals)),
                            max_boundary_weight=float(np.max(bra.boundary_weights)),
                            sambe_dimension=bra.metadata.get("sambe_dimension")))
    spectrum = TwistedSpectrum(values, None, poles["twist_index"], poles["frequencies"], poles["strengths"],
                               poles["velocities"], poles["bound"], poles["photons"], poles["final"],
                               poles["initial"], thresholds, totals, energies)
    probe_name = probe if isinstance(probe, str) else type(probe).__name__
    spectrum.metadata = dict(
        kind="floquet-transitions", probe=probe_name, orbital=orbital, ket_sector=asdict(ket_sector),
        bra_sector=asdict(bra_sector), cutoff=cutoff, ket_label=ket_label, omega_min=float(omega_min),
        omega_max=float(omega_max), omega=float(factory(float(values[0])).omega), derivative_step=derivative_step,
        degeneracy_tolerance=degeneracy_tolerance, bound_states=bound_states, options=asdict(options),
        twists=details, seconds=perf_counter() - start, completeness=spectrum.completeness.tolist(),
        max_velocity=spectrum.max_velocity(),
        convention="omega = eps_a - eps_i + q Omega; strength |X^(q)_ai|^2 averaged over the initial multiplet")
    return spectrum


def _sambe_start(problem, harmonics, vectors):
    """Static vectors placed in the harmonic block m = 0 of the truncated Sambe space."""
    start = np.zeros((2*harmonics + 1, problem.basis.dimension, vectors.shape[1]), complex)
    start[harmonics] = vectors
    return start.reshape(-1, vectors.shape[1])


def twisted_dressed_spectrum(factory, label=0, *, sector, window, cutoff=None, twists=16, options=None,
                             method="states", bound_states="auto", derivative_step=1e-5, degeneracy_tolerance=1e-8,
                             tolerance=1e-8, max_steps=2000):
    """Twist family of the dressed spectral function A_a(eps) of the static state ``label``.

    ``A_a(w) = sum_{alpha,m} |<a|u_{alpha,m}>|^2 delta(w + E_a - eps_alpha + m Omega)`` is the
    time-averaged spectral density of the static state ``|a>`` of the reference
    Hamiltonian under the drive. Frequencies are measured from the static energy E_a,
    so for an isolated Lorentzian peak the centre estimates the AC Stark shift and
    the full width at half maximum estimates the decay rate. ``window`` = (lo, hi) selects the
    frequencies relative to E_a. ``method='states'`` diagonalizes the Sambe matrix
    densely and returns a ``TwistedSpectrum``; ``method='lanczos'`` returns Lanczos
    continued fractions of the Fock-space Sambe matrix from ``|a, m=0>``
    (``TwistedResolvent``), regardless of ``options.basis``. Pass
    ``bound_states=None`` with Lanczos to skip the extra static solves for
    bound-state classification; the fractions have no bound-state labels.
    A degenerate static multiplet is averaged uniformly.
    """
    from .floquet import _options as floquet_options
    from .floquet import _prepare, _sambe, _static_options
    options = floquet_options(options)
    label = _nonnegative_integer(label, "label")
    if method not in ("states", "lanczos"):
        raise ValueError("method must be 'states' or 'lanczos'")
    if method == "lanczos" and (not is_integer(max_steps) or max_steps < 1):
        raise ValueError("max_steps must be a positive integer")
    lo, hi = (float(v) for v in window)
    if not np.isfinite(lo) or not np.isfinite(hi) or lo >= hi:
        raise ValueError("window must be a finite interval (lo, hi) with lo < hi")
    values = _twists(twists)
    tracked = replace(options, states=max(options.states, label + 1))
    complete = replace(tracked, selection="all", method="dense")
    poles = dict(twist_index=[], frequencies=[], strengths=[], velocities=[], bound=[], photons=[], final=[],
                 initial=[])
    entries = dict(twist_index=[], alphas=[], betas=[], norms=[], initial_energies=[])
    thresholds, energies, details = [], [], []
    start = perf_counter()
    for k, z in enumerate(values):
        periodic, derivative, reference_derivative = _periodic_derivative(factory, float(z), derivative_step)
        qp_cutoff = _floquet_cutoff(periodic, cutoff)
        static_options = _static_options(options, 1, True)
        if method == "states":
            states = _solve_floquet(periodic, qp_cutoff, sector, complete, degeneracy_tolerance)
            static = states.static
        else:
            problem = _prepare(periodic, qp_cutoff, sector, replace(tracked, basis="fock"), None, "fock",
                               tracked.states)
            static = problem.static
        if label >= len(static.energies):
            raise ValueError(f"static state label {label} is not tracked")
        groups = degenerate_groups(static.energies, tolerance=degeneracy_tolerance)
        members = np.flatnonzero(groups == groups[label])
        if members[-1] >= len(static.energies) - 1 and len(static.energies) < static.basis.dimension:
            raise ValueError("the static multiplet of label is cut by the tracked states; increase options.states")
        vectors = np.asarray(static.vectors[:, members], complex)
        energy = float(np.mean(static.energies[members]))
        static_velocity = float(np.mean(np.real(np.einsum(
            "dn,dn->n", vectors.conj(), ProjectedOperator(reference_derivative, static.basis).sparse_matrix()
            @ vectors))))
        bound_vectors, edge = _bound_vectors(periodic, qp_cutoff, sector, bound_states, static_options,
                                             degeneracy_tolerance, options.dense_dimension)
        thresholds.append(edge - energy if np.isfinite(edge) else np.nan)
        energies.append(energy)
        if method == "states":
            with threadpool_limits(limits=options.threads):
                velocity, rotations = _floquet_velocities(states, _fock_harmonics(derivative, states.basis),
                                                          states.quasienergies, degeneracy_tolerance)
                projections = _rotate(np.einsum("da,mdn->man", vectors.conj(), states.fock_modes()), rotations, 2)
                bound = _bound_weights(states, bound_vectors, rotations) > .5
            window_m = np.asarray(states.harmonic_indices)
            frequencies = states.quasienergies[None, :] - window_m[:, None]*states.omega - energy
            strengths = np.mean(abs(projections)**2, axis=1)
            keep = (frequencies >= lo) & (frequencies <= hi) & (strengths > 0)
            for i, alpha in zip(*np.nonzero(keep), strict=True):
                poles["twist_index"].append(k)
                poles["frequencies"].append(frequencies[i, alpha])
                poles["strengths"].append(strengths[i, alpha])
                poles["velocities"].append(velocity[alpha] - static_velocity)
                poles["bound"].append(bool(bound[alpha]))
                poles["photons"].append(-int(window_m[i]))
                poles["final"].append(int(alpha))
                poles["initial"].append(int(label))
            details.append(dict(twist=float(z), floquet_states=int(len(states.quasienergies)),
                                multiplet=members.tolist(), max_residual=float(np.max(states.residuals)),
                                max_boundary_weight=float(np.max(states.boundary_weights)),
                                sambe_dimension=states.metadata.get("sambe_dimension")))
        else:
            harmonics = options.floquet_cutoff
            dimension = (2*harmonics + 1)*problem.basis.dimension
            steps = min(int(max_steps), dimension)
            if 16*steps*dimension > options.max_memory_gib*1024**3:
                raise MemoryError("the Lanczos basis exceeds max_memory_gib; reduce max_steps or the Floquet cutoff")
            q = _sambe(problem.blocks, harmonics, periodic.omega, problem.basis.dimension)
            starts = _sambe_start(problem, harmonics, vectors)
            for column in range(starts.shape[1]):
                with threadpool_limits(limits=options.threads):
                    alphas, betas, norm, info = _lanczos(q.dot, starts[:, column], lower=energy + lo,
                                                         upper=energy + hi, tolerance=tolerance, max_steps=steps)
                entries["twist_index"].append(k)
                entries["alphas"].append(alphas)
                entries["betas"].append(betas)
                entries["norms"].append(norm/starts.shape[1])
                entries["initial_energies"].append(energy)
                details.append(dict(twist=float(z), multiplet_member=int(members[column]),
                                    sambe_dimension=int(dimension), **info))
    probe_meta = dict(label=label, sector=asdict(sector), cutoff=cutoff, window=[lo, hi], options=asdict(options),
                      omega=float(factory(float(values[0])).omega), derivative_step=derivative_step,
                      degeneracy_tolerance=degeneracy_tolerance, bound_states=bound_states, twists=details,
                      static_energies=energies, seconds=perf_counter() - start,
                      convention="A_a(eps) = sum |<a|u_{alpha,m}>|^2 delta(eps - eps_alpha + m Omega); "
                                 "frequencies relative to the static energy E_a")
    if method == "lanczos":
        resolvent = TwistedResolvent(values, None, entries["twist_index"], entries["alphas"], entries["betas"],
                                     entries["norms"], entries["initial_energies"])
        resolvent.metadata = dict(kind="dressed-resolvent", probe="dressed-state", tolerance=tolerance,
                                  converged=all(d["converged"] for d in details), **probe_meta)
        return resolvent
    count = len(values)
    spectrum = TwistedSpectrum(values, None, poles["twist_index"], poles["frequencies"], poles["strengths"],
                               poles["velocities"], poles["bound"], poles["photons"], poles["final"],
                               poles["initial"], thresholds, np.ones(count), np.zeros(count))
    spectrum.metadata = dict(kind="dressed-spectrum", probe="dressed-state", max_velocity=spectrum.max_velocity(
        include="all"), completeness=spectrum.completeness.tolist(), **probe_meta)
    return spectrum


def periodic_reference_factory(pairs, drives, omega, *, scale=None, window=None, tail_nodes=4, delta=1.,
                               bandwidth=100., samples=64, **base):
    """``z -> PeriodicHamiltonian.from_parameters(reference_model, base + twisted bath, drives, omega)``.

    ``base`` holds the undriven keywords of ``reference_model``; ``symmetry`` and
    ``compress`` default to False, so that the canonical coordinates do not depend
    on the driven parameters.
    """
    base.setdefault("symmetry", False)
    base.setdefault("compress", False)

    def factory(z):
        bath = twisted_grid(pairs, z, delta, bandwidth, scale, window, tail_nodes)
        return PeriodicHamiltonian.from_parameters(reference_model, dict(base, bath=bath), drives, omega,
                                                   samples=samples)

    factory.settings = dict(pairs=pairs, scale=scale, window=window, tail_nodes=tail_nodes, delta=delta,
                            bandwidth=bandwidth, omega=float(omega), samples=samples,
                            model={k: v for k, v in base.items() if isinstance(v, (bool, int, float, str))})
    return factory


__all__ = ["periodic_reference_factory", "reference_factory", "twisted_dressed_spectrum",
           "twisted_floquet_transitions", "twisted_resolvent", "twisted_transitions"]
