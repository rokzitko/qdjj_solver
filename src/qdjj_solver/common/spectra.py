"""Transition tables, spectral lines and line shapes for weak probes of driven states.

For Floquet states psi(t)=exp(-i eps t) sum_m exp(i m Omega t) u_m and a probe
X(t)=sum_k X_k exp(i k Omega t), with Omega the drive frequency (attribute ``omega``),
<psi_a(t)|X(t)|psi_b(t)> = sum_q X^(q)_ab exp[i(eps_a - eps_b + q Omega) t],
X^(q)_ab = sum_{m,k} <u_{a,m+k-q}|X_k|u_{b,m}>.
A line at omega_ab^(q) = eps_a - eps_b + q Omega carries the strength |X^(q)_ab|^2;
a positive frequency absorbs a probe quantum, a negative one corresponds to
stimulated emission into the probe. Spectra are functions of the probe frequency omega.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .algebra import is_integer

SHAPES = ("lorentzian", "gaussian")
KINDS = ("signed", "rate", "net")


def _integer_indices(selection, name):
    # Object dtype preserves booleans in mixed lists such as [0, True].
    values = np.atleast_1d(np.asarray(selection, dtype=object))
    if values.ndim != 1 or not values.size or not all(is_integer(i) for i in values):
        raise ValueError(f"{name} must be an integer or a nonempty one-dimensional sequence of integers")
    return [int(i) for i in values]


def line_shape(x, width, shape="lorentzian"):
    """Unit-area line shape; ``width`` is the half width at half maximum."""
    if not np.isfinite(width) or width <= 0:
        raise ValueError("the line width must be positive and finite")
    x = np.asarray(x, float)
    if shape == "lorentzian":
        return width/np.pi/(x*x + width*width)
    if shape == "gaussian":
        sigma = width/np.sqrt(2*np.log(2))
        return np.exp(-x*x/(2*sigma*sigma))/(sigma*np.sqrt(2*np.pi))
    raise ValueError(f"shape must be one of: {', '.join(SHAPES)}")


def degenerate_groups(values, omega=None, tolerance=1e-8):
    """Assign common labels to (quasi)energies that agree within ``tolerance`` (modulo ``omega``)."""
    values = np.asarray(values, float)
    if values.ndim != 1:
        raise ValueError("degenerate groups need a one-dimensional array of energies")
    if len(values) == 0:
        return np.zeros(0, dtype=int)
    folded = values if omega is None else np.mod(values, omega)
    order = np.argsort(folded, kind="stable")
    labels = np.empty(len(values), dtype=int)
    group = 0
    labels[order[0]] = 0
    for previous, current in zip(order[:-1], order[1:], strict=True):
        if folded[current] - folded[previous] > tolerance:
            group += 1
        labels[current] = group
    if omega is not None and group and folded[order[0]] + omega - folded[order[-1]] <= tolerance:
        labels[labels == group] = labels[order[0]]
    return labels


def _replica_groups(energies, indices, omega, tolerance):
    """Group modulo Omega and measure each replica from the lowest-index member's branch."""
    groups = degenerate_groups(energies, omega, tolerance)
    order = np.argsort(indices, kind="stable")
    _, first = np.unique(groups[order], return_index=True)
    reference = energies[order[first]][groups]
    return groups, np.rint((energies - reference)/omega).astype(int)


@dataclass
class SpectralLines:
    """Discrete lines omega_l with strengths s_l, weighted by the initial populations.

    ``final`` and ``initial`` list the state indices merged into each line (degenerate
    groups), ``photons`` the photon number q, and ``elastic`` is true for lines between
    states of one group at q != 0 (the central line of a Mollow triplet).
    """

    frequencies: np.ndarray
    """Sorted line frequencies; positive values correspond to absorption of a probe quantum."""
    strengths: np.ndarray
    """Line strengths, weighted by the initial populations."""
    final: list
    """Final-state indices merged into each line (a degenerate group)."""
    initial: list
    """Initial-state indices that contribute to each line."""
    photons: np.ndarray
    """Photon number q on the common branch of each merged multiplet."""
    elastic: np.ndarray
    """True for elastic lines, between states of one degenerate group at q != 0."""
    metadata: dict = field(default_factory=dict)
    """Probe, initial states, weights and merging options."""

    def __len__(self):
        return len(self.frequencies)

    def spectrum(self, frequencies, width, *, shape="lorentzian", kind="signed"):
        """Broadened spectrum S(omega) = sum_l s_l L(omega - omega_l) with a unit-area line shape L.

        ``kind="signed"`` returns S(omega); ``kind="rate"`` returns S(omega)+S(-omega),
        proportional to the golden-rule transition rate out of the initial states at
        probe frequency omega>0; ``kind="net"`` returns S(omega)-S(-omega), absorption
        minus stimulated emission. ``width`` is the half width at half maximum.
        """
        if kind not in KINDS:
            raise ValueError(f"kind must be one of: {', '.join(KINDS)}")
        omega = np.asarray(frequencies, float)
        def signed(x):
            return np.sum(self.strengths[None, :]*line_shape(x[:, None] - self.frequencies[None, :], width, shape),
                          axis=1) if len(self) else np.zeros(len(x))
        if kind == "signed":
            return signed(omega)
        if kind == "rate":
            return signed(omega) + signed(-omega)
        return signed(omega) - signed(-omega)

    def record(self):
        """JSON-ready line positions, strengths, contributing state indices and metadata."""
        return dict(frequencies=self.frequencies.tolist(), strengths=self.strengths.tolist(),
                    final=[list(map(int, f)) for f in self.final], initial=[list(map(int, i)) for i in self.initial],
                    photons=self.photons.tolist(), elastic=self.elastic.tolist(), metadata=self.metadata)


@dataclass
class FloquetTransitions:
    """Probe matrix elements X^(q) between two sets of Floquet states of one drive.

    ``elements[i, a, b]`` is X^(q) for ``photons[i]``, bra state ``bra_indices[a]``
    (final) and ket state ``ket_indices[b]`` (initial) of the two FloquetStates.
    ``total[b]`` is ``sum_m ||(X u_b)_m||^2``, the right-hand side of the sum rule
    ``sum_a sum_q |X^(q)_ab|^2 = total[b]`` for a complete orthonormal basis at each
    time in the destination Fock space. Check harmonic and static-basis convergence.
    """

    omega: float
    """Drive frequency."""
    photons: np.ndarray
    """Photon numbers q of the stored harmonics."""
    elements: np.ndarray
    """``elements[i, a, b]`` is X^(q) for ``photons[i]``, final state a and initial state b."""
    bra_quasienergies: np.ndarray
    """Quasienergies of the final (bra) states."""
    ket_quasienergies: np.ndarray
    """Quasienergies of the initial (ket) states."""
    bra_labels: np.ndarray
    """Static labels of the final states."""
    ket_labels: np.ndarray
    """Static labels of the initial states."""
    bra_indices: np.ndarray
    """Indices of the final states in their ``FloquetStates``."""
    ket_indices: np.ndarray
    """Indices of the initial states in their ``FloquetStates``."""
    total: np.ndarray
    """Time-averaged squared probe-image norm in the destination QP space, before static-basis truncation."""
    same_states: bool
    """True when bra and ket come from the same ``FloquetStates`` object. Only then can
    ``lines`` identify and remove elastic contributions."""
    complete: bool
    """Sambe or propagator with ``selection="all"``, the expected bra state count and no bra subset.
    Check ``completeness`` and harmonic convergence separately."""
    default_initial: int
    """Initial state used by ``lines()`` without arguments: the dressed ground state of the ket sector,
    ``dressed_state(0)``, or the first ket state if that state was not selected."""
    probe: str
    """Name of the probe."""
    metadata: dict = field(default_factory=dict)
    """Probe harmonics, sectors, methods and the matrix-element convention."""

    @property
    def frequencies(self):
        """Line frequencies eps_a - eps_b + q Omega, with the shape of ``elements``."""
        return (self.bra_quasienergies[None, :, None] - self.ket_quasienergies[None, None, :]
                + self.photons[:, None, None]*self.omega)

    @property
    def strengths(self):
        """Line strengths ``|X^(q)_ab|^2``, with the shape of ``elements``."""
        return np.abs(self.elements)**2

    @property
    def captured(self):
        """Total transition strength from each initial state to the computed final (bra) states."""
        return self.strengths.sum(axis=(0, 1))

    @property
    def completeness(self):
        """``captured/total`` for each ket. Finite harmonic windows can give ratios above one."""
        return self.captured/np.maximum(self.total, np.finfo(float).tiny)

    def element(self, q):
        """The matrix X^(q), shape (bra states, ket states); zero if q is not stored."""
        if not is_integer(q):
            raise ValueError("the photon number q must be an integer")
        positions = np.flatnonzero(self.photons == q)
        if not len(positions):
            return np.zeros(self.elements.shape[1:], complex)
        return self.elements[positions[0]]

    def lines(self, initial=None, weights=None, *, merge_degenerate=True, elastic=True, threshold=None,
              tolerance=1e-8):
        """Spectral lines originating from the specified initial states (indices of the ket result).

        Default: ``default_initial`` with unit weight. Multiple initial states
        share unit weight equally unless explicit weights are supplied. Explicit
        weights are nonnegative and used without normalization. Merging distributes each initial
        weight uniformly over its degenerate group and sums the strengths of degenerate
        final states, which makes the lines independent of the basis chosen within
        degenerate multiplets. Each group uses the branch of its lowest selected state
        index; photon numbers are shifted accordingly before merging. With the
        same result object on both sides, the zero-photon term within each
        group is dropped; ``elastic=False`` also drops its other harmonics.
        Keep strengths strictly above the absolute ``threshold``, which defaults
        to 1e-12 times the strongest merged line.
        """
        if merge_degenerate and self.metadata.get("multiplet_split"):
            raise ValueError("the computed states split a degenerate static multiplet; increase states or basis_states")
        initial = [self.default_initial] if initial is None else _integer_indices(initial, "initial state")
        positions = []
        for state in initial:
            found = np.flatnonzero(self.ket_indices == state)
            if not len(found):
                raise ValueError(f"initial state {state} is not among the ket states")
            positions.append(int(found[0]))
        weights = np.full(len(positions), 1./len(positions)) if weights is None else np.asarray(weights, float)
        if weights.shape != (len(positions),) or np.any(weights < 0) or not np.all(np.isfinite(weights)):
            raise ValueError("give one nonnegative finite weight per initial state")
        population = np.zeros(len(self.ket_indices))
        if not merge_degenerate:
            bra_groups, ket_groups = self.bra_indices, self.ket_indices
            bra_shifts, ket_shifts = np.zeros_like(bra_groups), np.zeros_like(ket_groups)
        elif self.same_states:
            # Selections and their ordering can differ. Use one branch and one
            # group label on both sides, even for disjoint parts of a multiplet.
            groups, shifts = _replica_groups(np.r_[self.bra_quasienergies, self.ket_quasienergies],
                                              np.r_[self.bra_indices, self.ket_indices], self.omega, tolerance)
            n = len(self.bra_indices)
            bra_groups, ket_groups = groups[:n], groups[n:]
            bra_shifts, ket_shifts = shifts[:n], shifts[n:]
        else:
            bra_groups, bra_shifts = _replica_groups(self.bra_quasienergies, self.bra_indices, self.omega, tolerance)
            ket_groups, ket_shifts = _replica_groups(self.ket_quasienergies, self.ket_indices, self.omega, tolerance)
        for position, weight in zip(positions, weights, strict=True):
            members = np.flatnonzero(ket_groups == ket_groups[position])
            population[members] += weight/len(members)
        merged = {}
        frequencies, strengths = self.frequencies, self.strengths
        for b in np.flatnonzero(population > 0):
            for i, q in enumerate(self.photons):
                for a in range(len(self.bra_indices)):
                    value = population[b]*strengths[i, a, b]
                    if value == 0:
                        continue
                    # eps_a = eps_group + shift_a*Omega. Keep the physical
                    # frequency fixed when moving both states to their group branches.
                    photon = int(q + bra_shifts[a] - ket_shifts[b])
                    same_group = self.same_states and ket_groups[b] == bra_groups[a]
                    if same_group and (photon == 0 or not elastic):
                        continue
                    key = (int(bra_groups[a]), int(ket_groups[b]), photon)
                    entry = merged.setdefault(key, dict(strength=0., frequency=[], final=set(), initial=set(),
                                                        elastic=bool(same_group), photons=photon))
                    entry["strength"] += value
                    entry["frequency"].append(frequencies[i, a, b])
                    entry["final"].add(int(self.bra_indices[a]))
                    entry["initial"].add(int(self.ket_indices[b]))
        if threshold is None:
            threshold = 1e-12*max((e["strength"] for e in merged.values()), default=0.)
        rows = sorted(((float(np.mean(e["frequency"])), e) for e in merged.values() if e["strength"] > threshold),
                      key=lambda row: row[0])
        return SpectralLines(np.array([f for f, _ in rows]), np.array([e["strength"] for _, e in rows]),
                             [tuple(sorted(e["final"])) for _, e in rows], [tuple(sorted(e["initial"])) for _, e in rows],
                             np.array([e["photons"] for _, e in rows], dtype=int),
                             np.array([e["elastic"] for _, e in rows], dtype=bool),
                             dict(probe=self.probe, initial=[int(s) for s in initial], weights=weights.tolist(),
                                  merge_degenerate=merge_degenerate))

    def spectrum(self, frequencies, width, *, shape="lorentzian", kind="signed", **line_options):
        """Broadened spectrum of ``lines(**line_options)``; see ``SpectralLines.spectrum``."""
        return self.lines(**line_options).spectrum(frequencies, width, shape=shape, kind=kind)


INCLUDE = ("all", "continuum", "bound")


def flow_velocities(energies, derivative, tolerance=1e-8):
    """Hellmann--Feynman velocities dE/dz of eigenstates and the rotation that defines them.

    ``derivative[i, j]`` is <i|dH/dz|j> between eigenstates of energies ``energies``.
    Within groups of energies that agree within ``tolerance`` the derivative is
    diagonalized (degenerate perturbation theory), so that each returned velocity
    belongs to a state that varies smoothly with z. Returns ``(velocities, rotation)``;
    column j of ``rotation`` expresses the new state j in the given states, and
    amplitudes must be transformed with the same rotation.
    """
    energies = np.asarray(energies, float)
    derivative = np.asarray(derivative)
    if derivative.shape != (len(energies), len(energies)):
        raise ValueError("the derivative must be a square matrix over the given states")
    hermitian = (derivative + derivative.conj().T)/2
    velocities = np.real(np.diag(hermitian)).copy()
    rotation = np.eye(len(energies), dtype=complex)
    labels = degenerate_groups(energies, tolerance=tolerance)
    for label in np.unique(labels):
        members = np.flatnonzero(labels == label)
        if len(members) > 1:
            values, vectors = np.linalg.eigh(hermitian[np.ix_(members, members)])
            velocities[members] = values
            rotation[np.ix_(members, members)] = vectors
    return velocities, rotation


def _twist_weights(twists, weights):
    twists = np.asarray(twists, float)
    if twists.ndim != 1 or len(twists) == 0 or not np.all(np.isfinite(twists)) \
            or np.any(twists < 0) or np.any(twists >= 1):
        raise ValueError("twists must be a nonempty one-dimensional array of values in [0, 1)")
    if weights is None:
        weights = np.full(len(twists), 1/len(twists))
    weights = np.asarray(weights, float)
    if weights.shape != twists.shape or np.any(weights <= 0) or not np.all(np.isfinite(weights)) \
            or abs(weights.sum() - 1) > 1e-10:
        raise ValueError("twist weights must be positive, one per twist, and sum to one")
    return twists, weights


def _twist_mask(twists, count):
    indices = _integer_indices(twists, "twists")
    if min(indices) < -count or max(indices) >= count:
        raise ValueError("twists must index the stored twist array")
    mask = np.zeros(count, bool)
    mask[indices] = True
    return mask


def _halves(twists, weights):
    """Index sets of the two interleaved halves of an equally spaced, equally weighted twist set."""
    order = np.argsort(twists)
    count = len(twists)
    spacing = np.diff(np.r_[twists[order], twists[order[0]] + 1])
    if count < 2 or count % 2 or not np.allclose(weights, 1/count, rtol=0, atol=1e-12) \
            or not np.allclose(spacing, 1/count, rtol=0, atol=1e-9):
        raise ValueError("the aliasing estimate needs an even number of equally spaced, equally weighted twists")
    return order[0::2], order[1::2]


@dataclass
class TwistedSpectrum:
    """Poles omega_f(z), strengths W_f(z) and flow velocities d omega_f/dz of a family of twisted baths.

    The arrays ``frequencies``, ``strengths``, ``velocities``, ``bound``, ``photons``,
    ``final``, ``initial`` and ``twist_index`` have one entry per pole; ``twist_index``
    selects the twist in ``twists``. The twist average of the line spectrum,
    sum_k c_k sum_f W_f delta(omega - omega_f(z_k)), approximates the continuum
    spectrum. ``density`` spreads each pole uniformly over the interval that it sweeps
    during its share c_k of the twist period (flow boxes, no broadening parameter);
    ``resolvent`` and ``broadened`` average broadened lines over the twists.
    """

    twists: np.ndarray
    """Twists z_k in [0, 1), shape (n_z,)."""
    twist_weights: np.ndarray
    """Quadrature weights c_k of the twists, positive and summing to one; also the twist interval of a pole."""
    twist_index: np.ndarray
    """Index into ``twists`` of each pole, shape (n,)."""
    frequencies: np.ndarray
    """Transition frequencies including photon shifts, or dressed poles relative to the static energy, shape (n,)."""
    strengths: np.ndarray
    """Nonnegative strengths W_f, for example squared probe matrix elements, shape (n,)."""
    velocities: np.ndarray
    """Flow velocities d omega_f/dz from the Hellmann--Feynman theorem, shape (n,)."""
    bound: np.ndarray
    """Static: below threshold. Driven: time-averaged weight on the chosen static bound subspace exceeds 1/2. Shape (n,)."""
    photons: np.ndarray
    """Photon number q of each pole (zero for static transitions), shape (n,)."""
    final: np.ndarray
    """Final-state index of each pole within its twist, shape (n,)."""
    initial: np.ndarray
    """Initial-state index of each pole within its twist, shape (n,)."""
    thresholds: np.ndarray
    """Continuum threshold at each twist, in frequency units; NaN if undetermined; shape (n_z,)."""
    totals: np.ndarray
    """Sum-rule total of the strengths at each twist (all final states, not only the computed ones); NaN if
    unknown; shape (n_z,)."""
    initial_energies: np.ndarray
    """Energy (or quasienergy) of the initial state at each twist, shape (n_z,)."""
    metadata: dict = field(default_factory=dict)
    """Probe, sectors, cutoffs, bath and solver settings, and diagnostics."""

    def __post_init__(self):
        self.twists, self.twist_weights = _twist_weights(self.twists, self.twist_weights)
        count = len(self.twists)
        self.twist_index = np.asarray(self.twist_index, dtype=int)
        n = len(self.twist_index)
        for name, dtype in (("frequencies", float), ("strengths", float), ("velocities", float), ("bound", bool),
                            ("photons", int), ("final", int), ("initial", int)):
            value = np.asarray(getattr(self, name), dtype=dtype)
            if value.shape != (n,):
                raise ValueError(f"{name} must have one entry per pole")
            setattr(self, name, value)
        for name in ("thresholds", "totals", "initial_energies"):
            value = np.asarray(getattr(self, name), dtype=float)
            if value.shape != (count,):
                raise ValueError(f"{name} must have one entry per twist")
            setattr(self, name, value)
        if n and (np.any(self.twist_index < 0) or np.any(self.twist_index >= count)):
            raise ValueError("twist indices must select one of the twists")
        if not (np.all(np.isfinite(self.frequencies)) and np.all(np.isfinite(self.velocities))
                and np.all(np.isfinite(self.strengths)) and np.all(self.strengths >= 0)):
            raise ValueError("frequencies, velocities and nonnegative strengths must be finite")

    def __len__(self):
        return len(self.frequencies)

    def _selection(self, include):
        if include not in INCLUDE:
            raise ValueError(f"include must be one of: {', '.join(INCLUDE)}")
        if include == "all":
            return np.ones(len(self), bool)
        return self.bound if include == "bound" else ~self.bound

    def cumulative(self, omega, include="all"):
        """Twist-averaged integrated strength below each frequency, with each pole spread over its flow box."""
        omega = np.asarray(omega, float)
        selected = np.flatnonzero(self._selection(include))
        weight = self.twist_weights[self.twist_index[selected]]*self.strengths[selected]
        width = self.twist_weights[self.twist_index[selected]]*abs(self.velocities[selected])
        lower = self.frequencies[selected] - width/2
        result = np.zeros(omega.shape)
        flat = omega.reshape(-1)
        out = result.reshape(-1)
        for start in range(0, len(selected), 2048):
            part = slice(start, start + 2048)
            w, lo, mass = width[part], lower[part], weight[part]
            positive = w > 0
            fraction = np.where(positive, (flat[:, None] - lo)/np.where(positive, w, 1.),
                                (flat[:, None] >= lo).astype(float))
            out += np.clip(fraction, 0, 1) @ mass
        return result

    def density(self, edges, include="all"):
        """Bin averages of the twist-averaged spectral density between consecutive ``edges`` (flow boxes)."""
        edges = np.asarray(edges, float)
        if edges.ndim != 1 or len(edges) < 2 or np.any(np.diff(edges) <= 0):
            raise ValueError("edges must be a strictly increasing one-dimensional array")
        return np.diff(self.cumulative(edges, include))/np.diff(edges)

    def resolvent(self, omega, eta, include="all", twists=None):
        """Twist average of sum_f W_f/(omega + i*eta - omega_f); ``twists`` restricts the average to some twists."""
        if not np.isfinite(eta) or eta <= 0:
            raise ValueError("eta must be positive and finite")
        omega = np.asarray(omega, float)
        selected = self._selection(include)
        weights = self.twist_weights
        if twists is not None:
            mask = _twist_mask(twists, len(self.twists))
            selected = selected & mask[self.twist_index]
            weights = weights/weights[mask].sum()
        index = np.flatnonzero(selected)
        mass = weights[self.twist_index[index]]*self.strengths[index]
        flat = omega.reshape(-1)
        result = np.zeros(flat.shape, complex)
        for start in range(0, len(index), 2048):
            part = slice(start, start + 2048)
            result += (1/(flat[:, None] + 1j*eta - self.frequencies[index[part]])) @ mass[part]
        return result.reshape(omega.shape)

    def broadened(self, omega, width, shape="lorentzian", include="all"):
        """Twist-averaged broadened spectrum; for a Lorentzian, -Im(resolvent)/pi with eta = ``width`` (HWHM)."""
        if shape == "lorentzian":
            return -self.resolvent(omega, width, include).imag/np.pi
        omega = np.asarray(omega, float)
        selected = np.flatnonzero(self._selection(include))
        mass = self.twist_weights[self.twist_index[selected]]*self.strengths[selected]
        return (line_shape(omega.reshape(-1)[:, None] - self.frequencies[selected], width, shape) @ mass
                ).reshape(omega.shape)

    def aliasing_error(self, omega, eta, include="all"):
        """Half the absolute difference of the Lorentzian spectra on the two interleaved twist sets.

        Both halves can share a quadrature error. Check this diagnostic by
        repeating the calculation with more twists at the same ``eta``.
        """
        even, odd = _halves(self.twists, self.twist_weights)
        return abs(self.resolvent(omega, eta, include, even).imag
                   - self.resolvent(omega, eta, include, odd).imag)/(2*np.pi)

    def max_velocity(self, window=None, include="continuum", relative=1e-8):
        """Largest ``|d omega/dz|`` among poles with a strength above ``relative`` times the largest, optionally in a window."""
        selected = self._selection(include)
        if window is not None:
            selected = selected & (self.frequencies >= window[0]) & (self.frequencies <= window[1])
        if not np.any(selected):
            return 0.
        strong = selected & (self.strengths >= relative*np.max(self.strengths[selected]))
        return float(np.max(abs(self.velocities[strong])))

    def suggested_eta(self, accuracy=1e-3, window=None):
        """Trial Lorentzian HWHM v_max ln(1/accuracy)/(2 pi N_z) for locally linear flow.

        Uses ``max_velocity`` with its default continuum and strength filters.
        Zero indicates no resolved motion in the selection. Check accuracy by
        refining the twist set at fixed positive width.
        """
        if not 0 < accuracy < 1:
            raise ValueError("accuracy must lie between zero and one")
        return self.max_velocity(window)*np.log(1/accuracy)/(2*np.pi*len(self.twists))

    @property
    def captured(self):
        """Sum of the computed strengths at each twist."""
        return np.bincount(self.twist_index, weights=self.strengths, minlength=len(self.twists))

    @property
    def completeness(self):
        """``captured/totals`` at each twist: the fraction of the sum rule in the computed poles."""
        return self.captured/np.maximum(self.totals, np.finfo(float).tiny)

    def lines(self, tolerance=1e-8):
        """Twist-averaged discrete (bound) lines as ``SpectralLines``.

        Merge degenerate bound poles per photon number and twist, sort by
        frequency then photon number, and average by rank. Counts must agree.
        Check crossings separately: labels come from the first twist. The
        frequency range of each line is recorded in ``metadata['spread']``.
        """
        per_twist = []
        for k in range(len(self.twists)):
            index = np.flatnonzero(self.bound & (self.twist_index == k))
            merged = {}
            for photons in np.unique(self.photons[index]):
                members = index[self.photons[index] == photons]
                labels = degenerate_groups(self.frequencies[members], tolerance=tolerance)
                for label in np.unique(labels):
                    group = members[labels == label]
                    merged[(int(photons), float(np.mean(self.frequencies[group])))] = (
                        float(self.strengths[group].sum()), tuple(sorted(set(self.final[group].tolist()))),
                        tuple(sorted(set(self.initial[group].tolist()))))
            per_twist.append(sorted(merged.items(), key=lambda item: (item[0][1], item[0][0])))
        counts = {len(lines) for lines in per_twist}
        if len(counts) > 1:
            raise ValueError("the twists have different numbers of bound lines; check the threshold and tolerance")
        count = counts.pop() if counts else 0
        frequencies, strengths, spread, photons, final, initial = [], [], [], [], [], []
        for j in range(count):
            values = np.array([lines[j][0][1] for lines in per_twist])
            masses = np.array([lines[j][1][0] for lines in per_twist])
            frequencies.append(float(self.twist_weights @ values))
            strengths.append(float(self.twist_weights @ masses))
            spread.append(float(np.ptp(values)))
            photons.append(per_twist[0][j][0][0])
            final.append(per_twist[0][j][1][1])
            initial.append(per_twist[0][j][1][2])
        return SpectralLines(np.array(frequencies), np.array(strengths), final, initial, np.array(photons, dtype=int),
                             np.zeros(count, bool), dict(probe=self.metadata.get("probe"), twist_averaged=True,
                                                         spread=spread))

    def resonance(self, center, half_width, include="all", iterations=3):
        """Centre and half width of a Lorentzian resonance from the quartiles of its twist-averaged weight.

        Within the window [c - half_width, c + half_width] the median of the strength
        gives the centre c (iterated), and half the interquartile range q gives the
        half width at half maximum of a Lorentzian truncated to the window,
        gamma = q/sqrt(1 - 2q/half_width). ``weight`` is the strength in the window and
        ``total`` that weight corrected for the Lorentzian tails outside it.
        Check that the peak is isolated and the result stable under changes of
        window. ``hwhm`` is infinite when 2q >= half_width.
        """
        if not np.isfinite(half_width) or half_width <= 0:
            raise ValueError("the half width of the window must be positive")
        for _ in range(max(1, int(iterations))):
            grid = np.linspace(center - half_width, center + half_width, 20001)
            cdf = self.cumulative(grid, include)
            weight = cdf[-1] - cdf[0]
            if weight <= 0:
                raise ValueError("no strength inside the resonance window")
            fraction = (cdf - cdf[0])/weight
            q1, median, q3 = np.interp([.25, .5, .75], fraction, grid)
            center = float(median)
        q = (q3 - q1)/2
        gamma = q/np.sqrt(1 - 2*q/half_width) if 2*q < half_width else np.inf
        total = weight/(2/np.pi*np.arctan(half_width/gamma)) if np.isfinite(gamma) and gamma > 0 else weight
        return dict(center=center, hwhm=float(gamma), quartile_half_width=float(q), weight=float(weight),
                    total=float(total), window=[float(center - half_width), float(center + half_width)])

    def record(self):
        """JSON-ready pole arrays, twists, thresholds, totals and metadata."""
        return dict(twists=self.twists.tolist(), twist_weights=self.twist_weights.tolist(),
                    twist_index=self.twist_index.tolist(), frequencies=self.frequencies.tolist(),
                    strengths=self.strengths.tolist(), velocities=self.velocities.tolist(),
                    bound=self.bound.tolist(), photons=self.photons.tolist(), final=self.final.tolist(),
                    initial=self.initial.tolist(), thresholds=[None if not np.isfinite(t) else float(t) for t in self.thresholds],
                    totals=[None if not np.isfinite(t) else float(t) for t in self.totals],
                    initial_energies=self.initial_energies.tolist(), metadata=self.metadata)

    @classmethod
    def from_record(cls, record):
        """Reconstruct a ``TwistedSpectrum`` from ``record()``."""
        values = dict(record)
        for name in ("thresholds", "totals"):
            values[name] = [np.nan if t is None else t for t in values[name]]
        return cls(**values)


@dataclass
class TwistedResolvent:
    """Lanczos continued fractions of ``<phi|(E - H(z))^-1|phi>`` for a family of twisted baths.

    Entry e belongs to the twist ``twists[twist_index[e]]``; ``alphas[e]`` and
    ``betas[e]`` are its Lanczos coefficients, started from the probe image phi with the
    weighted squared norm ``norms[e]``, and frequencies are measured from its initial
    energy ``initial_energies[e]``. Exponential twist convergence at fixed
    positive eta requires a periodic integrand analytic in a strip about the real axis.
    """

    twists: np.ndarray
    """Twists z_k in [0, 1), shape (n_z,)."""
    twist_weights: np.ndarray
    """Quadrature weights of the twists, positive and summing to one."""
    twist_index: np.ndarray
    """Index into ``twists`` of each continued fraction, shape (n,)."""
    alphas: list
    """Diagonal Lanczos coefficients, one array per continued fraction, in energy units."""
    betas: list
    """Off-diagonal Lanczos coefficients, one array per continued fraction, one shorter than the diagonal."""
    norms: np.ndarray
    """Squared norm of each starting vector phi times the population of its initial state; summed over the
    entries of one twist this is the sum-rule total; shape (n,)."""
    initial_energies: np.ndarray
    """Energy of the initial state of each continued fraction, shape (n,)."""
    metadata: dict = field(default_factory=dict)
    """Probe, sectors, cutoffs, convergence diagnostics and settings."""

    def __post_init__(self):
        self.twists, self.twist_weights = _twist_weights(self.twists, self.twist_weights)
        self.twist_index = np.asarray(self.twist_index, int)
        count = len(self.twist_index)
        self.alphas = [np.asarray(a, float) for a in self.alphas]
        self.betas = [np.asarray(b, float) for b in self.betas]
        self.norms = np.asarray(self.norms, float)
        self.initial_energies = np.asarray(self.initial_energies, float)
        if len(self.alphas) != count or len(self.betas) != count or self.norms.shape != (count,) \
                or self.initial_energies.shape != (count,):
            raise ValueError("each continued fraction needs coefficients, a norm and an initial energy")
        if count and (np.any(self.twist_index < 0) or np.any(self.twist_index >= len(self.twists))):
            raise ValueError("twist indices must select one of the twists")
        for a, b in zip(self.alphas, self.betas, strict=True):
            if a.ndim != 1 or len(a) == 0 or b.shape != (len(a) - 1,):
                raise ValueError("each continued fraction needs n diagonal and n-1 off-diagonal coefficients")

    def green(self, omega, eta, twists=None):
        """Twist average of ``sum_e norms[e] <phi_e|(omega + E_i + i*eta - H)^-1|phi_e>/|phi_e|^2``."""
        if not np.isfinite(eta) or eta <= 0:
            raise ValueError("eta must be positive and finite")
        omega = np.asarray(omega, float)
        weights = self.twist_weights.copy()
        if twists is not None:
            mask = _twist_mask(twists, len(self.twists))
            weights = np.where(mask, weights, 0.)/weights[mask].sum()
        result = np.zeros(omega.shape, complex)
        for e, k in enumerate(self.twist_index):
            if weights[k] == 0 or self.norms[e] == 0:
                continue
            z = omega + self.initial_energies[e] + 1j*eta
            fraction = np.zeros(omega.shape, complex)
            alpha, beta = self.alphas[e], self.betas[e]
            for n in range(len(alpha) - 1, -1, -1):
                tail = beta[n]**2*fraction if n < len(beta) else 0.
                fraction = 1/(z - alpha[n] - tail)
            result += weights[k]*self.norms[e]*fraction
        return result

    def spectrum(self, omega, eta):
        """Twist-averaged spectral density -Im(green)/pi, a Lorentzian-broadened spectrum of HWHM ``eta``."""
        return -self.green(omega, eta).imag/np.pi

    def aliasing_error(self, omega, eta):
        """Half the absolute difference of the interleaved spectra; shared errors cancel."""
        even, odd = _halves(self.twists, self.twist_weights)
        return abs(self.green(omega, eta, even).imag - self.green(omega, eta, odd).imag)/(2*np.pi)

    @property
    def totals(self):
        """Sum-rule total at each twist, the summed weighted norms of its starting vectors."""
        return np.bincount(self.twist_index, weights=self.norms, minlength=len(self.twists))

    def record(self):
        """JSON-ready coefficients, norms, twists and metadata."""
        return dict(twists=self.twists.tolist(), twist_weights=self.twist_weights.tolist(),
                    twist_index=self.twist_index.tolist(), alphas=[a.tolist() for a in self.alphas],
                    betas=[b.tolist() for b in self.betas], norms=self.norms.tolist(),
                    initial_energies=self.initial_energies.tolist(), metadata=self.metadata)

    @classmethod
    def from_record(cls, record):
        """Reconstruct a ``TwistedResolvent`` from ``record()``."""
        return cls(**record)


__all__ = ["FloquetTransitions", "SpectralLines", "TwistedResolvent", "TwistedSpectrum", "degenerate_groups",
           "flow_velocities", "line_shape"]
