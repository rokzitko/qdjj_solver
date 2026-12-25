"""Continuum spectra from twisted baths: bath identities, estimators, drivers and the exact U=0 continuum."""

import json

import numpy as np
from numpy.testing import assert_allclose
import pytest
from scipy.integrate import trapezoid
from scipy.optimize import brentq

from qdjj_solver import (FermionOperator, Hamiltonian, ParameterDrive, Sector, TwistedResolvent, TwistedSpectrum,
                         annihilate, create, hermitian_pair, number, retarded_hybridization_g, twist_points,
                         twisted_grid)
from qdjj_solver import cli
from qdjj_solver.common.io import bath_from_config, spectrum_from_config, twisted_model_factory
from qdjj_solver.common.spectra import flow_velocities
from qdjj_solver.qp_solver import (periodic_reference_factory, reference_factory, twisted_dressed_spectrum,
                                   twisted_floquet_transitions, twisted_resolvent, twisted_transitions)
from qdjj_solver.qp_solver.continuum import _lanczos

TAU_Z = np.diag([1., -1.])
TAU_X = np.array([[0., 1.], [1., 0.]])
GAP, BAND, GAMMA, LEVEL = 1., 100., .5, .3


def positive(bath):
    half = bath.levels//2
    return bath.xi[half:], bath.weights[half:]


# ---------------------------------------------------------------- twisted grids

@pytest.mark.parametrize("window", [None, 8.])
def test_twisted_grid_flow_identity_and_measure(window):
    pairs, z, step = 6, .37, 1e-6
    bath = twisted_grid(pairs, z, window=window)
    plus, minus = twisted_grid(pairs, z + step, window=window), twisted_grid(pairs, z - step, window=window)
    assert bath.paired and bath.metadata["kind"] == "twisted-grid"
    assert_allclose(bath.xi, -bath.xi[::-1])
    assert_allclose(bath.weights.sum() - 1, bath.metadata["measure_error"], atol=1e-15)
    velocity = (plus.xi - minus.xi)/(2*step)
    twisted = pairs + 1
    xi, weights = positive(bath)
    flow = weights[:twisted - 1]/(bath.rho*velocity[bath.levels//2:][:twisted - 1])
    assert_allclose(flow, 1., rtol=1e-7)
    assert_allclose(velocity, -velocity[::-1], atol=1e-9)
    # The outer moving cell uses its actual width, not the interior step.
    assert not np.isclose(velocity[bath.levels//2 + pairs], weights[pairs]/bath.rho)
    if window is None:
        assert abs(bath.metadata["measure_error"]) < 1e-14 and bath.levels == 2*twisted
    else:
        assert bath.levels == 2*(twisted + 4) and abs(bath.metadata["tail_measure_error"]) < 1e-4
        assert_allclose(xi[twisted:], positive(twisted_grid(pairs, .8, window=window))[0][twisted:])
        assert np.all(xi[:twisted] <= window) and np.all(xi[twisted:] > window)


def test_twisted_grid_is_periodic_in_the_twist():
    # A level of vanishing weight enters at the gap edge as z -> 0+ and leaves at the band edge as z -> 1-.
    start, first, last = twisted_grid(5, 0.), twisted_grid(5, 1e-13), twisted_grid(5, 1 - 1e-13)
    assert start.levels == 10 and first.levels == last.levels == 12
    xi, weights = positive(first)
    assert xi[0] < 1e-10 and weights[0] < 1e-12
    assert_allclose(xi[1:], positive(start)[0], rtol=1e-9)
    xi, weights = positive(last)
    assert_allclose(xi[-1], BAND, rtol=1e-9) and weights[-1] < 1e-12
    assert_allclose(xi[:-1], positive(start)[0], rtol=1e-9)
    assert_allclose(weights[:-1], positive(start)[1], rtol=1e-9, atol=1e-15)


def test_twist_averaged_levels_reproduce_the_bcs_density():
    pairs, count, step = 6, 64, 1e-6
    frequencies, strengths, velocities, index = [], [], [], []
    for k, z in enumerate(twist_points(count)):
        energies = [np.hypot(twisted_grid(pairs, z + s).xi, GAP) for s in (0., step, -step)]
        bath = twisted_grid(pairs, z)
        frequencies += energies[0].tolist()
        strengths += bath.weights.tolist()
        velocities += ((energies[1] - energies[2])/(2*step)).tolist()
        index += [k]*bath.levels
    n = len(frequencies)
    spectrum = TwistedSpectrum(twist_points(count), None, index, frequencies, strengths, velocities, np.zeros(n, bool),
                               np.zeros(n, int), np.zeros(n, int), np.zeros(n, int), np.full(count, GAP),
                               np.ones(count), np.zeros(count))
    edges = np.linspace(1.02, 5., 41)
    exact = np.diff(np.sqrt(edges**2 - GAP**2))/np.diff(edges)/BAND
    assert_allclose(spectrum.density(edges), exact, rtol=2e-3)
    assert_allclose(spectrum.cumulative(np.array([BAND*2])), 1., rtol=1e-12)


def test_twist_points_and_grid_errors():
    assert_allclose(twist_points(4), [.125, .375, .625, .875])
    assert_allclose(twist_points(2, 0.), [0., .5])
    for count in (0, 1.5, True):
        with pytest.raises(ValueError, match="positive integer"):
            twist_points(count)
    with pytest.raises(ValueError, match="offset"):
        twist_points(3, 1.)
    for args, kwargs, message in [((0,), {}, "pairs"), ((3, 1.), {}, "twist"), ((3, -.1), {}, "twist"),
                                  ((3,), dict(delta=0.), "positive"), ((3,), dict(scale=-1.), "scale"),
                                  ((3,), dict(window=200.), "window"), ((3,), dict(window=5., tail_nodes=0),
                                                                        "tail_nodes")]:
        with pytest.raises(ValueError, match=message):
            twisted_grid(*args, **kwargs)


def test_retarded_kernel_is_the_continuation_of_the_matsubara_kernel():
    energies = np.array([-3., -1.5, -.4, 0., .7, 1.2, 4., 150.])
    limit = retarded_hybridization_g(energies)
    assert_allclose(limit, retarded_hybridization_g(energies, eta=1e-9), rtol=1e-6, atol=1e-7)
    inside = abs(energies) < GAP
    assert np.all(limit[inside].imag == 0) and np.all(limit[energies > GAP].imag[:-1] > 0)
    assert limit[-1].imag == 0
    q = np.sqrt(1.2**2 - 1)
    assert_allclose(limit[5].imag, 1/q)
    xi = np.linspace(-BAND, BAND, 2_000_001)
    z = .7 + .05j
    numerical = trapezoid(1/(xi**2 + 1 - z**2), xi)/np.pi
    assert_allclose(retarded_hybridization_g(.7, eta=.05), numerical, rtol=1e-6)
    with pytest.raises(ValueError, match="eta nonnegative"):
        retarded_hybridization_g(1., eta=-1.)


# ---------------------------------------------------------------- exact U=0 continuum

def bdg(bath):
    """Nambu BdG matrix of a dot (level LEVEL) coupled to one twisted lead; tau_z probe."""
    n = bath.levels
    h = np.zeros((2 + 2*n, 2 + 2*n))
    h[:2, :2] = LEVEL*TAU_Z
    t = np.sqrt(GAMMA/(np.pi*bath.rho))
    for i, (xi, w) in enumerate(zip(bath.xi, bath.weights, strict=True)):
        a = 2 + 2*i
        h[a:a+2, a:a+2] = xi*TAU_Z - bath.delta*TAU_X
        h[a:a+2, :2] = h[:2, a:a+2] = t*np.sqrt(w)*TAU_Z
    return h


def bdg_spectrum(pairs, count):
    """Twisted BdG poles of tau_z from the subgap Andreev state, as a TwistedSpectrum."""
    poles = dict(f=[], s=[], v=[], k=[])
    for k, z in enumerate(twist_points(count)):
        energies, vectors = np.linalg.eigh(bdg(twisted_grid(pairs, z)))
        derivative = (bdg(twisted_grid(pairs, z + 1e-6)) - bdg(twisted_grid(pairs, z - 1e-6)))/2e-6
        velocity = np.einsum("ik,ij,jk->k", vectors, derivative, vectors)
        above = np.flatnonzero(energies > 0)
        andreev, final = above[0], above[1:]
        amplitude = vectors[:2].T @ TAU_Z @ vectors[:2, andreev]
        poles["f"] += (energies[final] - energies[andreev]).tolist()
        poles["s"] += (amplitude[final]**2).tolist()
        poles["v"] += (velocity[final] - velocity[andreev]).tolist()
        poles["k"] += [k]*len(final)
    n = len(poles["f"])
    return TwistedSpectrum(twist_points(count), None, poles["k"], poles["f"], poles["s"], poles["v"], np.zeros(n, bool),
                           np.zeros(n, int), np.zeros(n, int), np.zeros(n, int), np.full(count, np.nan),
                           np.full(count, np.nan), np.zeros(count))


@pytest.fixture(scope="module")
def exact_u0():
    """Exact continuum S(omega) = -Im tr[tau_z R tau_z G(omega + E_A)]/pi of the U=0 dot and its threshold."""
    def matrix(z, g):
        z, g = np.asarray(z), np.asarray(g)
        a = z - LEVEL + GAMMA*g*z
        c = z + LEVEL + GAMMA*g*z
        return a, GAMMA*g*GAP, c

    def determinant(energy):
        a, b, c = matrix(energy, retarded_hybridization_g(energy).real)
        return float(a*c - b*b)

    grid = np.linspace(1e-6, GAP - 1e-9, 4001)
    values = np.array([determinant(x) for x in grid])
    sign = np.flatnonzero(np.sign(values[:-1]) != np.sign(values[1:]))[0]
    andreev = brentq(determinant, grid[sign], grid[sign + 1], xtol=1e-15)
    a, b, c = matrix(andreev, retarded_hybridization_g(andreev).real)
    slope = (determinant(andreev + 1e-7) - determinant(andreev - 1e-7))/2e-7
    residue = np.array([[c, -b], [-b, a]])/slope
    weight = TAU_Z @ residue @ TAU_Z

    def spectrum(omega):
        z = np.asarray(omega, float) + andreev
        a, b, c = matrix(z, retarded_hybridization_g(z))
        green = np.array([[c, -b], [-b, a]])/(a*c - b*b)
        return -np.imag(np.einsum("ij,ji...->...", weight, green))/np.pi

    return spectrum, GAP - andreev


def test_flow_boxes_converge_to_the_exact_u0_continuum(exact_u0):
    spectrum, threshold = exact_u0
    edges = np.linspace(threshold, threshold + 3., 151)
    fine = np.linspace(threshold + 1e-10, threshold + 3., 200_001)
    values = spectrum(fine)
    cumulative = np.r_[0., np.cumsum((values[1:] + values[:-1])/2*np.diff(fine))]
    exact = np.diff(np.interp(edges, fine, cumulative))/np.diff(edges)
    errors = {}
    for pairs, count in ((10, 1), (10, 64), (20, 64)):
        density = bdg_spectrum(pairs, count).density(edges)
        errors[pairs, count] = np.sum(abs(density - exact)*np.diff(edges))/cumulative[-1]
    assert errors[10, 1] > .1
    assert errors[10, 64] < 1.5e-2
    assert errors[20, 64] < 4e-3


def test_twist_averaged_resolvent_converges_exponentially(exact_u0):
    spectrum, threshold = exact_u0
    eta = .05
    omega = np.linspace(threshold + .05, threshold + 2.5, 120)
    points = np.r_[np.linspace(threshold + 1e-10, threshold + .01, 4001)[:-1],
                   np.linspace(threshold + .01, 10., 100_001)[:-1], np.geomspace(10., 400., 4001)]
    values = spectrum(points)
    reference = np.array([trapezoid(values*eta/np.pi/((x - points)**2 + eta**2), points) for x in omega])
    errors = {}
    for count in (8, 32):
        twisted = bdg_spectrum(20, count)
        estimate = twisted.broadened(omega, eta)
        errors[count] = np.max(abs(estimate - reference))/reference.max()
        aliasing = twisted.aliasing_error(omega, eta).max()/reference.max()
        assert aliasing > .2*(errors[count] - 1e-3)
    assert errors[8] > 5*errors[32] and errors[32] < 1.5e-3


# ---------------------------------------------------------------- QP drivers

def single_dot(pairs=1, **changes):
    return reference_factory(pairs, u=0., gamma=GAMMA, detuning=LEVEL, geometry="single", symmetry=False, **changes)


def test_qp_transitions_match_bdg_in_the_complete_fock_space():
    factory, z = single_dot(1), .3
    modes = factory(z).bath_modes
    spectrum = twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), omega_max=1e4, twists=[z],
                                   cutoff=modes, final_cutoff=modes, threshold=None)
    energies, vectors = np.linalg.eigh(bdg(twisted_grid(1, z)))
    derivative = (bdg(twisted_grid(1, z + 1e-6)) - bdg(twisted_grid(1, z - 1e-6)))/2e-6
    velocity = np.einsum("ik,ij,jk->k", vectors, derivative, vectors)
    above = np.flatnonzero(energies > 0)
    andreev, final = above[0], above[1:]
    amplitude = (vectors[:2].T @ TAU_Z @ vectors[:2, andreev])[final]
    # The many-body spectrum also has lines into three-QP states (pair creation by the probe).
    by_frequency = dict(zip(np.round(spectrum.frequencies, 8), zip(spectrum.strengths, spectrum.velocities,
                                                                   strict=True), strict=False))
    checked = 0
    for f, s, v in zip(energies[final] - energies[andreev], amplitude**2, velocity[final] - velocity[andreev],
                       strict=True):
        if s > 1e-6:
            assert_allclose(by_frequency[np.round(f, 8)], (s, v), rtol=1e-6, atol=1e-9)
            checked += 1
    assert checked >= 4
    assert_allclose(spectrum.captured, spectrum.totals, rtol=1e-10)
    assert spectrum.metadata["twists"][0]["elastic_states"] == 1


def test_lanczos_resolvent_equals_the_eigenpair_resolvent():
    factory = reference_factory(1, u=2., gamma=.4, geometry="single", symmetry=False)
    common = dict(initial_sector=Sector(1, 1), twists=[.25, .75], cutoff=2)
    lines = twisted_transitions(factory, "charge", omega_max=1e4, threshold=None, **common)
    fractions = twisted_resolvent(factory, "charge", omega_max=10., tolerance=1e-11, **common)
    omega = np.linspace(-1., 6., 141)
    assert_allclose(fractions.green(omega, .1), lines.resolvent(omega, .1), atol=1e-10)
    assert_allclose(fractions.totals, lines.totals, rtol=1e-12)
    assert_allclose(lines.captured, lines.totals, rtol=1e-10)
    assert fractions.metadata["converged"]
    restored = TwistedResolvent.from_record(json.loads(json.dumps(fractions.record())))
    assert_allclose(restored.spectrum(omega, .1), fractions.spectrum(omega, .1))


def test_connected_probe_between_different_cutoffs():
    # The initial orbital hybridizes with the extra bath orbital only at the final cutoff.
    # The identity cannot excite it. A probe that creates the bath particle must still work.
    hop = create(1)*annihilate(0)
    h = Hamiltonian(number(1) + hermitian_pair(hop), 1, (1, 1))
    common = dict(initial_sector=Sector(1, 1), cutoff=0, twists=[.5], omega_max=3.)
    pole = (1 + np.sqrt(5))/2
    for probe, strength in [(FermionOperator.scalar(1.), 0.), (lambda h: 1j*hop + 2., pole/np.sqrt(5))]:
        lines = twisted_transitions(lambda z: h, probe, threshold=None, **common)
        fractions = twisted_resolvent(lambda z: h, probe, **common)
        assert_allclose(lines.frequencies, [pole], atol=1e-14)
        assert_allclose(lines.strengths, strength, atol=1e-14)
        assert_allclose(lines.totals, strength, atol=1e-14)
        assert_allclose(fractions.totals, strength, atol=1e-14)
        assert_allclose(fractions.green(np.array([pole]), .01), strength/(.01j), atol=1e-11)


def test_connected_charge_removes_the_full_initial_expectation():
    # At cutoff zero the ground state is u=(|0>+|1>)/sqrt(2). Only u mixes with
    # the bath; (n_0-<n_0>)u=(|0>-|1>)/sqrt(8) remains an eigenstate at E=2.
    u = (annihilate(0) + annihilate(1))/np.sqrt(2)
    v = (annihilate(0) - annihilate(1))/np.sqrt(2)
    h = Hamiltonian(2*v.dagger()*v + number(2) + hermitian_pair(create(2)*u), 2, (1, 1, 1))
    common = dict(initial_sector=Sector(1, 1), cutoff=0, twists=[.5], omega_max=3.)
    for probe in (number(0), number(0) - .5, number(0) + 1j):
        lines = twisted_transitions(lambda z: h, probe, threshold=None, **common)
        fractions = twisted_resolvent(lambda z: h, probe, **common)
        assert_allclose(lines.strengths, [0., .25], rtol=0, atol=1e-14)
        assert_allclose(lines.totals, .25, rtol=0, atol=1e-14)
        assert_allclose(fractions.totals, .25, rtol=0, atol=1e-14)
        assert_allclose(fractions.green(np.array([2.]), .01), -25j, atol=1e-11)


def test_elastic_state_can_move_past_lower_bath_levels():
    # Two new levels lie below the continuation of |0>. The larger space also
    # contains a degenerate spectator at its energy; only one direction is elastic.
    pole = (1 + np.sqrt(5))/2
    h = Hamiltonian(number(1) + hermitian_pair(create(1)*annihilate(0))
                    - 3*number(2) - 2*number(3) + (1 - pole)*number(4), 1, (1,)*5)
    probe = (create(1) + 1j*create(4))*annihilate(0)
    common = dict(initial_sector=Sector(1, 1), cutoff=0, twists=[.5], omega_max=3.)
    lines = twisted_transitions(lambda z: h, lambda h: probe, threshold=None, **common)
    fractions = twisted_resolvent(lambda z: h, lambda h: probe, **common)
    z = np.array([1 - pole, 0., pole]) + .01j
    expected = 1/(z - (1 - pole)) + (pole/np.sqrt(5))/(z - pole)
    assert_allclose(lines.resolvent(z.real, .01), expected, atol=1e-10)
    assert_allclose(fractions.green(z.real, .01), expected, atol=1e-10)


def test_elastic_projection_uses_the_whole_group_at_the_frequency_limit():
    # The upper pair at 1 +/- 1e-9 mixes f with orbital 2. Only f overlaps the
    # initial orbital 0 in this subspace (weight .64), so orbital 2 keeps unit weight.
    b = .6*annihilate(0) + .8*annihilate(1)
    f = .8*annihilate(0) - .6*annihilate(1)
    splitting = .6*(number(2) - f.dagger()*f) + .8*hermitian_pair(create(2)*f)
    h = Hamiltonian((-16/9)*b.dagger()*b + f.dagger()*f + number(2) + 1e-9*splitting, 1, (1,)*3)
    common = dict(initial_sector=Sector(1, 1), cutoff=0, twists=[.5], omega_max=1.)
    lines = twisted_transitions(lambda z: h, lambda h: create(2)*annihilate(0), threshold=None, **common)
    fractions = twisted_resolvent(lambda z: h, lambda h: create(2)*annihilate(0), **common)
    assert_allclose(lines.totals, 1., atol=1e-14)
    assert_allclose(fractions.totals, lines.totals, atol=1e-14)
    assert len(lines) == 2 and np.all(lines.frequencies <= 1.)


def test_connected_subtraction_precedes_a_smaller_final_cutoff():
    # The initial particle is mostly on the bath mode, which is absent from
    # the final space but contributes to the initial expectation of n_bath.
    h = Hamiltonian(number(0) + hermitian_pair(create(1)*annihilate(0)), 1, (1, 1))
    common = dict(initial_sector=Sector(1, 1), cutoff=1, final_cutoff=0, twists=[.5], omega_max=3.)
    lines = twisted_transitions(lambda z: h, lambda h: number(1), threshold=None, **common)
    fractions = twisted_resolvent(lambda z: h, lambda h: number(1), **common)
    bath = (1 + 1/np.sqrt(5))/2
    assert_allclose(lines.strengths, bath**2*(1 - bath), atol=1e-14)
    assert_allclose(fractions.totals, lines.strengths, atol=1e-14)


@pytest.mark.parametrize("final_cutoff", [1, 2])
@pytest.mark.parametrize("probe", ["charge", "spin_x"])
def test_elastic_projection_removes_the_whole_doublet(probe, final_cutoff):
    factory = reference_factory(1, geometry="single", u=2., gamma=0., bandwidth=5.)
    common = dict(initial_sector=Sector(1, None), cutoff=1, final_cutoff=final_cutoff, twists=[.35],
                  omega_max=4., options={"method": "dense"})
    lines = twisted_transitions(factory, probe, **common)
    fractions = twisted_resolvent(factory, probe, **common)
    assert lines.metadata["twists"][0]["elastic_states"] == 2
    assert np.all(lines.frequencies > 1e-8)
    assert_allclose(lines.totals, 0., atol=1e-25)
    assert_allclose(fractions.totals, 0., atol=1e-25)


def test_lanczos_does_not_miss_a_pole_outside_the_first_ritz_window():
    factory = reference_factory(3, geometry="single", gamma=.4, u=2.)
    common = dict(initial_sector=Sector(1, 1), final_sector=Sector(0, 0), cutoff=1, twists=[.5])
    lines = twisted_transitions(factory, "d_dn_dagger", threshold=None, omega_max=1e4, **common)
    omega = lines.frequencies[:1]
    assert 0 < omega[0] < .2 and lines.strengths[0] > .3
    short = twisted_resolvent(factory, "d_dn_dagger", omega_max=.2, max_steps=11, **common)
    assert not short.metadata["converged"]
    fractions = twisted_resolvent(factory, "d_dn_dagger", omega_max=.2, **common)
    assert fractions.metadata["converged"]
    assert_allclose(fractions.green(omega, .001), lines.resolvent(omega, .001), rtol=1e-9)


def test_lanczos_stopping_checks_weight_and_invariance_at_the_step_limit():
    # An empty two-sided window is inconclusive until the Krylov space closes.
    diagonal = np.arange(15.)
    for steps in (11, 15):
        *_, info = _lanczos(lambda v: diagonal*v, np.ones(15), lower=.25, upper=.75,
                            max_steps=steps, tolerance=1e-8)
        assert info["converged"] == info["invariant"] == (steps == 15)
    # At steps 10 and 20 the isolated pole passes the energy and residual checks
    # but its weight changes by 5.7e-8. At step 30 the weight has stabilized.
    diagonal = 1e-7*np.r_[-20., np.arange(60.)]
    for steps in (10, 20, 30):
        *_, info = _lanczos(lambda v: diagonal*v, np.ones(61), upper=-1e-6,
                            max_steps=steps, tolerance=1e-8)
        assert info["converged"] == (steps == 30)
        assert not info["invariant"]


def test_resolvent_validates_the_destination_and_probe():
    h = Hamiltonian(2*(number(0) + number(1)) + hermitian_pair(create(0)*annihilate(1)), 2, (1, -1))
    common = dict(initial_sector=Sector(0, None), cutoff=0, twists=[.5], omega_max=3.1)
    with pytest.raises(ValueError, match="does not conserve S_z"):
        twisted_resolvent(lambda z: h, create(0), final_sector=Sector(1, 1), **common)
    with pytest.raises(ValueError, match="no term"):
        twisted_resolvent(lambda z: h, create(0), **common)
    fractions = twisted_resolvent(lambda z: h, create(0), final_sector=Sector(1, None), **common)
    z = np.array([1., 2., 3.]) + .01j
    assert_allclose(fractions.green(z.real, .01), .5/(z - 1) + .5/(z - 3), atol=1e-10)
    assert fractions.metadata["converged"]


def test_flow_velocities_are_derivatives_of_the_frequencies():
    factory = reference_factory(2, u=2., gamma=.4, geometry="single", symmetry=False)
    z, step = .41, 1e-4
    runs = [twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), omega_max=2.5, twists=[t],
                                cutoff=2, final_cutoff=2) for t in (z, z + step, z - step)]
    centre, plus, minus = runs
    strong = centre.strengths > 1e-8
    finite = (plus.frequencies[strong] - minus.frequencies[strong])/(2*step)
    assert_allclose(centre.velocities[strong], finite, rtol=1e-5, atol=1e-6)
    assert centre.metadata["twists"][0]["final_states"] > np.sum(strong)


def test_automatic_threshold_and_final_cutoff():
    factory = reference_factory(2, u=2., gamma=.4, geometry="single", symmetry=False)
    spectrum = twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), omega_max=3., twists=4, cutoff=1)
    assert spectrum.metadata["final_cutoff"] == 2
    assert spectrum.metadata["onset_offset"] < .05
    assert np.all(spectrum.frequencies[~spectrum.bound] >= spectrum.thresholds[spectrum.twist_index[~spectrum.bound]]
                  - 1e-8)
    fixed = twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), omega_max=3., twists=4, cutoff=1,
                                threshold=lambda z, h: 0.)
    assert not np.any(fixed.bound) and np.all(fixed.thresholds == 0)


def test_degenerate_initial_multiplet_is_averaged():
    factory = reference_factory(1, u=2., gamma=.4, geometry="single", symmetry=False)
    spectrum = twisted_transitions(factory, "spin_x", initial_sector=Sector(1, None), omega_max=4., twists=[.5],
                                   cutoff=2)
    assert spectrum.metadata["twists"][0]["initial_group"] == [0, 1]
    assert set(spectrum.initial) == {0, 1}
    for member in (0, 1):
        assert_allclose(spectrum.strengths[spectrum.initial == member].sum(), spectrum.captured[0]/2, rtol=1e-8)


def test_flow_velocities_diagonalize_degenerate_groups():
    rotation = np.array([[1, 1], [1, -1]])/np.sqrt(2)
    derivative = np.zeros((3, 3))
    derivative[:2, :2] = rotation @ np.diag([.5, -.25]) @ rotation.T
    derivative[2, 2] = 3.
    velocities, vectors = flow_velocities([0., 1e-12, 2.], derivative)
    assert_allclose(np.sort(velocities[:2]), [-.25, .5])
    assert_allclose(velocities[2], 3.)
    assert_allclose(abs(vectors[:2, :2].conj().T @ derivative[:2, :2] @ vectors[:2, :2]),
                    abs(np.diag(velocities[:2])), atol=1e-14)
    with pytest.raises(ValueError, match="square"):
        flow_velocities([0., 1.], np.zeros((3, 3)))


@pytest.mark.parametrize("twist, step", [
    (.005, .01), (.01, .01), (.99, .01), (.995, .01), (.5, .6), (.5, 0.), (.5, -.01),
    (.5, np.nan), (.5, np.inf), (np.nan, .01), (.5, 1e-30),
])
@pytest.mark.parametrize("driver, sector", [(twisted_transitions, "initial_sector"),
                                           (twisted_floquet_transitions, "ket_sector")])
def test_invalid_central_difference_never_samples_factory(driver, sector, twist, step):
    def factory(z):
        pytest.fail(f"invalid central difference evaluated the model at {z}")
    with pytest.raises(ValueError, match="derivative_step"):
        driver(factory, "charge", omega_max=1., twists=[twist], derivative_step=step, **{sector: Sector()})


@pytest.mark.parametrize("state", [-1, True, np.bool_(False), .5])
def test_twist_drivers_require_nonnegative_integer_state_indices(state):
    common = dict(twists=[.5], cutoff=1)
    for driver in (twisted_transitions, twisted_resolvent):
        with pytest.raises(ValueError, match="initial_state"):
            driver(single_dot(), "charge", omega_max=1., initial_sector=Sector(), initial_state=state, **common)
    with pytest.raises(ValueError, match="ket_label"):
        twisted_floquet_transitions(driven_dot(), "charge", omega_max=1., ket_sector=Sector(), ket_label=state, **common)
    with pytest.raises(ValueError, match="label"):
        twisted_dressed_spectrum(driven_dot(), state, sector=Sector(), window=(-1., 1.), **common)


def test_driver_errors():
    factory = single_dot(1)
    common = dict(initial_sector=Sector(1, 1), twists=[.5], cutoff=1)
    with pytest.raises(ValueError, match="omega_max"):
        twisted_transitions(factory, "charge", omega_max=-1., **common)
    with pytest.raises(ValueError, match="inside"):
        twisted_transitions(factory, "charge", omega_max=1., initial_sector=Sector(1, 1), twists=[0.], cutoff=1)
    with pytest.raises(ValueError, match="mode labels"):
        twisted_transitions(lambda z: single_dot(1 if z < .5 else 2)(z), "charge", omega_max=1.,
                            initial_sector=Sector(1, 1), twists=[.5], cutoff=1, derivative_step=1e-3)
    with pytest.raises(ValueError, match="impurity modes only"):
        twisted_transitions(factory, FermionOperator({(5, -5): 1.}), omega_max=1., **common)
    with pytest.raises(ValueError, match="threshold"):
        twisted_transitions(factory, "charge", omega_max=1., threshold="edge", **common)
    with pytest.raises(ValueError, match="options"):
        twisted_transitions(factory, "charge", omega_max=1., options=3, **common)
    with pytest.raises(ValueError, match="initial_state"):
        twisted_transitions(factory, "charge", omega_max=1., initial_state=10**6, **common)
    with pytest.raises(ValueError, match="dense_dimension"):
        twisted_transitions(factory, "charge", omega_max=1., dense_dimension=True, **common)
    with pytest.raises(ValueError, match="max_steps"):
        twisted_resolvent(factory, "charge", omega_max=1., max_steps=True, **common)
    with pytest.raises(ValueError, match="twists"):
        twisted_resolvent(factory, "charge", omega_max=1., initial_sector=Sector(1, 1), twists=[], cutoff=1)


# ---------------------------------------------------------------- estimators

def synthetic(count=8, center=.5):
    """Uniformly flowing levels of unit spacing and equal strengths; the first three poles are bound."""
    twists = twist_points(count)
    frequencies, strengths, velocities, index = [], [], [], []
    spacing = 1.
    for k, z in enumerate(twists):
        positions = center + spacing*(np.arange(-40, 41) + z - .5)
        frequencies += positions.tolist()
        strengths += (1/81*np.ones(81)).tolist()
        velocities += [spacing]*81
        index += [k]*81
    n = len(frequencies)
    bound = np.arange(n) % 81 < 3
    return TwistedSpectrum(twists, None, index, frequencies, strengths, velocities, bound, np.zeros(n, int),
                           np.arange(n) % 81, np.zeros(n, int), np.full(count, .1), np.ones(count), np.zeros(count))


def test_uniform_flow_gives_a_flat_density_and_vanishing_aliasing():
    spectrum = synthetic(8)
    edges = np.linspace(-10., 10., 81)
    assert_allclose(spectrum.density(edges), 1/81, rtol=1e-12)
    omega = np.linspace(-5., 5., 21)
    lower, upper = .5 - 40.5, .5 + 40.5
    covered = (np.arctan((upper - omega)/.5) - np.arctan((lower - omega)/.5))/np.pi
    assert_allclose(spectrum.broadened(omega, .5), covered/81, rtol=1e-7)
    assert spectrum.aliasing_error(omega, .5).max() < 1e-7
    assert_allclose(spectrum.completeness, 1.)
    assert spectrum.max_velocity() == 1.
    assert_allclose(spectrum.suggested_eta(1e-3), np.log(1e3)/(2*np.pi*8))
    shapes = spectrum.broadened(omega, .5, shape="gaussian")
    assert_allclose(shapes, 1/81, rtol=1e-6)


def test_interleaved_twists_can_share_an_alias():
    # A single pole with periodic strength 1 + cos(2 pi N z)/2 has mean strength 1.
    # Both halves of the N-point midpoint rule give 1/2. Refinement resolves the mode.
    def line(count):
        z = twist_points(count)
        strength = 1 + .5*np.cos(2*np.pi*8*z)
        return TwistedResolvent(z, None, np.arange(count), [[0.]]*count, [[]]*count,
                                strength, np.zeros(count))
    coarse, fine = line(8), line(16)
    assert_allclose(coarse.aliasing_error([0.], 1.), 0., atol=1e-15)
    assert_allclose(coarse.spectrum([0.], 1.), [.5/np.pi], rtol=1e-13)
    assert_allclose(fine.spectrum([0.], 1.), [1/np.pi], rtol=1e-13)


def test_resonance_of_a_twisted_lorentzian():
    count, center, gamma = 16, .1, .01
    twists = twist_points(count)
    frequencies, strengths, velocities, index = [], [], [], []
    for k, z in enumerate(twists):
        # One level per unit spacing coupled to a discrete state (Fano/Bixon-Jortner): the eigenvalues solve
        # x - center = gamma cot(pi (x - z)), and the weights are the residues of the local Green's function.
        roots = []
        for j in range(-30, 31):
            lo, hi = j + z + 1e-12, j + z + 1 - 1e-12
            def f(x, z=z):
                return x - center - gamma/np.tan(np.pi*(x - z))
            roots.append(brentq(f, lo, hi, xtol=1e-15))
        roots = np.array(roots)
        derivative = 1 + gamma*np.pi/np.sin(np.pi*(roots - z))**2
        weight = 1/derivative
        velocity = (gamma*np.pi/np.sin(np.pi*(roots - z))**2)/derivative
        frequencies += roots.tolist()
        strengths += weight.tolist()
        velocities += velocity.tolist()
        index += [k]*len(roots)
    n = len(frequencies)
    spectrum = TwistedSpectrum(twists, None, index, frequencies, strengths, velocities, np.zeros(n, bool),
                               np.zeros(n, int), np.zeros(n, int), np.zeros(n, int), np.full(count, np.nan),
                               np.ones(count), np.zeros(count))
    width = gamma  # golden rule: pi V^2 rho with gamma = pi V^2 and unit level spacing
    result = spectrum.resonance(0., .5)
    assert_allclose(result["center"], center, atol=2e-4)
    assert_allclose(result["hwhm"], width, rtol=2e-2)
    assert_allclose(result["total"], 1., rtol=2e-2)
    omega = np.linspace(center - .1, center + .1, 41)
    lorentzian = (width + .05)/np.pi/((omega - center)**2 + (width + .05)**2)
    assert_allclose(spectrum.broadened(omega, .05), lorentzian, rtol=2e-2)


def test_twist_subsets_use_integer_array_indices():
    spectrum = synthetic(2)
    fractions = TwistedResolvent([.25, .75], None, [0, 1], [[0.], [1.]], [[], []], [1., 1.], [0., 0.])
    for evaluate in (spectrum.resolvent, fractions.green):
        for indices in ([], .9, [0, True], [[1]], 2, -3):
            with pytest.raises(ValueError, match="twists"):
                evaluate(0., .1, twists=indices)
        assert_allclose(evaluate(0., .1, twists=np.int64(1)), evaluate(0., .1, twists=[1]), rtol=0, atol=0)
        assert_allclose(evaluate(0., .1, twists=-1), evaluate(0., .1, twists=[1]), rtol=0, atol=0)
    assert_allclose(fractions.green(0., .1, twists=[1]), 1/(-1 + .1j), rtol=1e-14)


def test_bound_lines_records_and_estimator_errors():
    spectrum = synthetic(4)
    assert_allclose(spectrum.cumulative(np.array([100.]), "bound"), 3/81)
    lines = spectrum.lines()
    assert len(lines.frequencies) == 3 and lines.metadata["twist_averaged"]
    restored = TwistedSpectrum.from_record(json.loads(json.dumps(spectrum.record())))
    assert_allclose(restored.frequencies, spectrum.frequencies)
    assert restored.thresholds[0] == .1
    with pytest.raises(ValueError, match="include"):
        spectrum.density(np.array([0., 1.]), include="lines")
    with pytest.raises(ValueError, match="increasing"):
        spectrum.density(np.array([1., 0.]))
    with pytest.raises(ValueError, match="eta"):
        spectrum.resolvent(np.array([0.]), 0.)
    with pytest.raises(ValueError, match="accuracy"):
        spectrum.suggested_eta(2.)
    with pytest.raises(ValueError, match="half width"):
        spectrum.resonance(0., -1.)
    with pytest.raises(ValueError, match="no strength"):
        spectrum.resonance(1e4, .1)
    uneven = TwistedSpectrum([.25, .75], None, [0], [1.], [1.], [1.], [True], [0], [0], [0], [2., 2.], [1., 1.],
                             [0., 0.])
    with pytest.raises(ValueError, match="different numbers of bound lines"):
        uneven.lines()
    odd = TwistedSpectrum(twist_points(3), None, [], [], [], [], [], [], [], [], np.zeros(3), np.ones(3), np.zeros(3))
    with pytest.raises(ValueError, match="even number"):
        odd.aliasing_error(np.array([0.]), .1)
    assert odd.max_velocity() == 0.
    with pytest.raises(ValueError, match="twists must"):
        TwistedSpectrum([1.5], None, [], [], [], [], [], [], [], [], [0.], [1.], [0.])
    with pytest.raises(ValueError, match="twist weights"):
        TwistedSpectrum([.5], [.3], [], [], [], [], [], [], [], [], [0.], [1.], [0.])
    with pytest.raises(ValueError, match="one entry per pole"):
        TwistedSpectrum([.5], None, [0], [1.], [], [1.], [False], [0], [0], [0], [0.], [1.], [0.])
    with pytest.raises(ValueError, match="one entry per twist"):
        TwistedSpectrum([.5], None, [], [], [], [], [], [], [], [], [0., 1.], [1.], [0.])
    with pytest.raises(ValueError, match="select one of the twists"):
        TwistedSpectrum([.5], None, [2], [1.], [1.], [1.], [False], [0], [0], [0], [0.], [1.], [0.])
    with pytest.raises(ValueError, match="nonnegative strengths"):
        TwistedSpectrum([.5], None, [0], [1.], [-1.], [1.], [False], [0], [0], [0], [0.], [1.], [0.])
    with pytest.raises(ValueError, match="coefficients"):
        TwistedResolvent([.5], None, [0], [[1., 2.]], [[]], [1.], [0.])
    with pytest.raises(ValueError, match="each continued fraction needs"):
        TwistedResolvent([.5], None, [0], [[1.]], [[]], [1., 2.], [0.])
    with pytest.raises(ValueError, match="select one of the twists"):
        TwistedResolvent([.5], None, [1], [[1.]], [[]], [1.], [0.])
    fraction = TwistedResolvent([.25, .75], None, [0, 1], [[0.], [0.]], [[], []], [1., 1.], [0., 0.])
    assert_allclose(fraction.aliasing_error(np.array([0.]), .1), 0.)
    with pytest.raises(ValueError, match="eta"):
        fraction.green(np.array([0.]), -1.)


# ---------------------------------------------------------------- Floquet

def driven_dot(pairs=1, amplitude=1e-5, omega=.7):
    return periodic_reference_factory(pairs, ParameterDrive.cosine("detuning", amplitude), omega, u=2., gamma=.4,
                                      geometry="single", detuning=0.)


def test_weak_drive_floquet_lines_reproduce_the_static_spectrum():
    twists = [.3, .7]
    static = twisted_transitions(reference_factory(1, u=2., gamma=.4, geometry="single", symmetry=False), "charge",
                                 initial_sector=Sector(1, 1), omega_max=6., twists=twists, cutoff=2, final_cutoff=2)
    driven = twisted_floquet_transitions(driven_dot(1), "charge", ket_sector=Sector(1, 1), omega_max=6.,
                                         twists=twists, cutoff=2, options=dict(floquet_cutoff=1))
    for k in range(len(twists)):
        a = np.flatnonzero((static.twist_index == k) & (static.strengths > 1e-8))
        b = np.flatnonzero((driven.twist_index == k) & (driven.photons == 0) & (driven.strengths > 1e-8))
        a, b = a[np.argsort(static.frequencies[a])], b[np.argsort(driven.frequencies[b])]
        assert len(a) == len(b) > 0
        assert_allclose(driven.frequencies[b], static.frequencies[a], atol=1e-8)
        assert_allclose(driven.strengths[b], static.strengths[a], rtol=1e-6, atol=1e-10)
        assert_allclose(driven.velocities[b], static.velocities[a], rtol=1e-5, atol=1e-7)
    assert_allclose(driven.totals, static.totals, rtol=1e-6)
    assert driven.metadata["twists"][0]["bound_states"] >= 1


def test_dressed_spectrum_states_and_lanczos_agree():
    factory = driven_dot(1, amplitude=.3, omega=2.2)
    common = dict(sector=Sector(1, 1), window=(-.5, .5), cutoff=2, twists=[.25, .75], options=dict(floquet_cutoff=2))
    states = twisted_dressed_spectrum(factory, 0, **common)
    fractions = twisted_dressed_spectrum(factory, 0, method="lanczos", tolerance=1e-10, **common)
    omega = np.linspace(-.3, .3, 61)
    # The two differ only by the Sambe truncation: the truncated resolvent versus the replicas of the modes.
    assert_allclose(fractions.spectrum(omega, .05), states.broadened(omega, .05), rtol=3e-3)
    assert fractions.metadata["converged"] and states.completeness.min() > .95
    with pytest.raises(ValueError, match="method"):
        twisted_dressed_spectrum(factory, 0, method="dense", **common)
    with pytest.raises(ValueError, match="window"):
        twisted_dressed_spectrum(factory, 0, sector=Sector(1, 1), window=(1., 0.), twists=[.5])


@pytest.mark.slow
def test_dressed_decay_rate_matches_the_golden_rule():
    pairs, omega, amplitude = 4, 2.2, .2
    static = twisted_transitions(reference_factory(pairs, u=2., gamma=.4, geometry="single", symmetry=False),
                                 "charge", initial_sector=Sector(1, 1), omega_max=3., twists=256, cutoff=2,
                                 final_cutoff=2)
    dressed = twisted_dressed_spectrum(driven_dot(pairs, amplitude, omega), 0, sector=Sector(1, 1), window=(-.3, .3),
                                       cutoff=2, twists=64, options=dict(floquet_cutoff=2))
    resonance = dressed.resonance(0., .1)
    shifted = omega + resonance["center"]
    density = static.density(np.array([shifted - .01, shifted + .01]), "continuum")[0]
    assert_allclose(2*resonance["hwhm"], np.pi*amplitude**2/2*density, rtol=5e-2)


# ---------------------------------------------------------------- configuration and CLI

def spectrum_config(**changes):
    config = {"format_version": 1, "model": {"u": 2., "gamma": .4, "geometry": "single", "symmetry": False},
              "bath": {"kind": "twisted-grid", "pairs": 1}, "cutoff": 1, "sector": {"parity": 1, "twice_sz": 1},
              "spectrum": {"probe": "charge", "omega_max": 3., "twists": 4,
                           "grid": {"start": .5, "stop": 2.5, "points": 11}}}
    for key, value in changes.items():
        if key == "spectrum":
            config["spectrum"].update(value)
        else:
            config[key] = value
    return config


@pytest.mark.parametrize("estimator", ["flow", "lanczos"])
def test_spectrum_command_writes_a_restorable_record(tmp_path, capsys, estimator):
    path = tmp_path/"spectrum.json"
    extra = {"estimator": estimator, "eta": .2} if estimator == "lanczos" else {}
    path.write_text(json.dumps(spectrum_config(spectrum=extra)), encoding="utf-8")
    assert cli.main(["spectrum", str(path), "--output", str(tmp_path/"out.json")]) == 0
    record = json.loads((tmp_path/"out.json").read_text(encoding="utf-8"))
    assert record["format"] == "qdjj-twisted-spectrum" and record["estimator"] == estimator
    restored = (TwistedSpectrum if estimator == "flow" else TwistedResolvent).from_record(record["spectrum"])
    grid = np.array(record["frequencies"])
    values = restored.broadened(grid, record["eta"]) if estimator == "flow" else restored.spectrum(grid, record["eta"])
    assert_allclose(values, record["broadened"])
    assert len(record["aliasing_error"]) == len(grid)
    assert "Saved" in capsys.readouterr().out


def test_spectrum_exit_status_does_not_certify_lanczos_convergence(tmp_path):
    path = tmp_path/"in.json"
    output = tmp_path/"out.json"
    settings = dict(estimator="lanczos", max_steps=1, eta=.2, twists=3)
    path.write_text(json.dumps(spectrum_config(spectrum=settings)))
    assert cli.main(["spectrum", str(path), "--output", str(output)]) == 0
    record = json.loads(output.read_text())
    assert record["spectrum"]["metadata"]["converged"] is False
    assert "aliasing_error" not in record


@pytest.mark.parametrize("changes, message", [
    (dict(model={"kind": "hamiltonian"}), "twisted-grid bath, not kind hamiltonian"),
    (dict(bath={"kind": "cosh-grid", "pairs": 2}), "no bath of kind twisted-grid"),
    (dict(bath={"kind": "twisted-grid", "pairs": 1, "twist": .2}), "leave the twist"),
    (dict(backend="dmrg"), "QP backend"),
    (dict(spectrum={"estimator": "lanczos"}), "numerical spectrum.eta"),
    (dict(spectrum={"estimator": "kpm"}), "flow or lanczos"),
    (dict(spectrum={"grid": {"start": 1., "stop": 0., "points": 3}}), "must exceed"),
    (dict(spectrum={"omega_max": -1.}), "positive finite"),
    (dict(spectrum={"twists": 0}), "at least 1"),
    (dict(spectrum={"color": 1}), "unknown spectrum keys"),
    (dict(cutoff=None), "QP cutoff"),
])
def test_spectrum_command_errors(tmp_path, capsys, changes, message):
    path = tmp_path/"bad.json"
    path.write_text(json.dumps(spectrum_config(**changes)), encoding="utf-8")
    assert cli.main(["spectrum", str(path), "--output", str(tmp_path/"out.json")]) == 2
    assert message in capsys.readouterr().err


def test_spectrum_configuration_helpers():
    config = spectrum_config(spectrum={"final_sector": {"parity": 1, "twice_sz": 1}, "threshold": 1.,
                                       "orbital": 0, "accuracy": .01})
    settings = spectrum_from_config(config)
    assert settings["final_sector"] == Sector(1, 1) and settings["threshold"] == 1. and settings["eta"] == "auto"
    factory = twisted_model_factory(config)
    assert factory(.25).metadata["bath"][0]["metadata"]["twist"] == .25
    bath = bath_from_config({"kind": "twisted-grid", "pairs": 2})
    assert bath.metadata["twist"] == .5
    with pytest.raises(ValueError, match="no spectrum block"):
        spectrum_from_config({"format_version": 1})
    with pytest.raises(ValueError, match="probe name"):
        spectrum_from_config(spectrum_config(spectrum={"probe": 3}))
    with pytest.raises(ValueError, match="between zero and one"):
        spectrum_from_config(spectrum_config(spectrum={"accuracy": 2.}))


# ---------------------------------------------------------------- driver options and error paths

def test_iterative_final_states_probe_forms_and_numeric_threshold():
    factory = reference_factory(2, u=2., gamma=.4, geometry="single", symmetry=False)
    common = dict(initial_sector=Sector(1, 1), omega_max=2.5, twists=[.4], cutoff=1, final_cutoff=2)
    dense = twisted_transitions(factory, "charge", **common)
    iterative = twisted_transitions(factory, lambda h: h.probe("charge"), dense_dimension=10,
                                    options={"tolerance": 1e-12}, threshold=1.5, **common)
    assert_allclose(iterative.frequencies, dense.frequencies, atol=1e-9)
    assert_allclose(iterative.strengths, dense.strengths, rtol=1e-7, atol=1e-12)
    assert_allclose(iterative.thresholds, 1.5) and np.all(iterative.bound == (iterative.frequencies < 1.5 - 1e-8))
    empty = twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), omega_max=1e-3, twists=[.4],
                                cutoff=1, final_cutoff=2, dense_dimension=10)
    details = empty.metadata["twists"][0]
    assert len(empty) == 0 and details["final_states"] == details["elastic_states"] == 1
    for probe, orbital, message in [(FermionOperator({(1, -1): 1.}), 0, "orbital applies"),
                                    (lambda h: 3, None, "must return a FermionOperator"),
                                    (3, None, "the probe must be")]:
        with pytest.raises(ValueError, match=message):
            twisted_transitions(factory, probe, orbital=orbital, **common)


def test_threshold_needs_a_bath_record():
    plain = reference_factory(1, u=2., gamma=.4, geometry="single", symmetry=False)

    def factory(z):
        h = plain(z)
        h.metadata = {key: value for key, value in h.metadata.items() if key != "bath"}
        return h
    with pytest.raises(ValueError, match="bath records"):
        twisted_transitions(factory, "charge", initial_sector=Sector(1, 1), omega_max=2., twists=[.5], cutoff=1)


def test_resolvent_options_elastic_projection_and_limits():
    factory = reference_factory(1, u=2., gamma=.4, geometry="single", symmetry=False)
    common = dict(initial_sector=Sector(1, 1), twists=[.5], cutoff=1)
    identity = twisted_resolvent(factory, FermionOperator({(): 1.}), omega_max=4., final_cutoff=1, **common)
    assert identity.norms[0] == 0 and identity.metadata["fractions"][0]["steps"] == 0
    assert_allclose(identity.spectrum(np.array([1.]), .1), 0.)
    short = twisted_resolvent(factory, "charge", omega_max=4., max_steps=3, **common)
    assert not short.metadata["converged"] and len(short.alphas[0]) == 3
    with np.errstate(over="raise"):
        narrow = twisted_resolvent(factory, "charge", omega_max=4., max_steps=np.int8(3), **common)
    assert_allclose(narrow.alphas[0], short.alphas[0], rtol=0, atol=1e-12)
    lines = twisted_transitions(factory, "charge", omega_max=1e4, threshold=None, **common)
    assert_allclose(twisted_resolvent(factory, "charge", omega_max=4., **common).totals, lines.totals, rtol=1e-10)
    with pytest.raises(MemoryError, match="max_memory_gib"):
        twisted_resolvent(factory, "charge", omega_max=4., options=dict(max_memory_gib=1e-9), **common)
    with pytest.raises(ValueError, match="omega_max"):
        twisted_resolvent(factory, "charge", initial_sector=Sector(1, 1), omega_max=0., twists=[.5], cutoff=1)


def test_floquet_transitions_between_sectors_and_bound_state_options():
    factory = driven_dot(1, amplitude=.05)
    common = dict(ket_sector=Sector(1, -1), bra_sector=Sector(1, 1), omega_max=3., omega_min=-3., twists=[.5],
                  cutoff=2, options=dict(floquet_cutoff=1))
    lines = twisted_floquet_transitions(factory, "spin_plus", bound_states=1, **common)
    elastic = (lines.photons == 0) & (abs(lines.frequencies) < 1e-8)
    static = twisted_transitions(reference_factory(1, u=2., gamma=.4, geometry="single", symmetry=False),
                                 "spin_plus", initial_sector=Sector(1, -1), final_sector=Sector(1, 1),
                                 omega_max=1e-3, twists=[.5], cutoff=2, final_cutoff=2, threshold=None)
    # The impurity spin flip of the doublet is reduced by hybridization; a weak drive barely changes it.
    assert 0 < static.strengths.sum() < 1
    assert_allclose(lines.strengths[elastic].sum(), static.strengths.sum(), rtol=1e-2)
    assert np.all(lines.bound[elastic])
    for bound_states in (None, 0):
        other = twisted_floquet_transitions(factory, "spin_plus", bound_states=bound_states, **common)
        assert not np.any(other.bound)
        assert_allclose(other.strengths, lines.strengths)
    harmonics = twisted_floquet_transitions(factory, {0: FermionOperator({(1, -2): 1.})}, **common)
    callable_probe = twisted_floquet_transitions(factory, lambda p: p.probe("spin_plus"), **common)
    assert_allclose(callable_probe.strengths, lines.strengths)
    assert_allclose(harmonics.strengths, lines.strengths)
    for probe, message in [(FermionOperator({(5, -5): 1.}), "impurity modes only"), (3, "the probe must be")]:
        with pytest.raises(ValueError, match=message):
            twisted_floquet_transitions(factory, probe, **common)
    with pytest.raises(ValueError, match="bound_states"):
        twisted_floquet_transitions(factory, "spin_plus", bound_states="all", **common)
    with pytest.raises(ValueError, match="bound_states"):
        twisted_floquet_transitions(factory, "spin_plus", bound_states=-1, **common)
    with pytest.raises(ValueError, match="omega_min"):
        twisted_floquet_transitions(factory, "charge", ket_sector=Sector(1, 1), omega_max=-1., twists=[.5])


def test_periodic_family_errors():
    static = reference_factory(1, u=2., gamma=.4, geometry="single", symmetry=False)
    with pytest.raises(ValueError, match="PeriodicHamiltonians"):
        twisted_floquet_transitions(static, "charge", ket_sector=Sector(1, 1), omega_max=1., twists=[.5], cutoff=1)

    def changing(z):
        return driven_dot(1, omega=.7 if z < .5 else .8)(z)
    with pytest.raises(ValueError, match="drive frequency"):
        twisted_dressed_spectrum(changing, 0, sector=Sector(1, 1), window=(-.1, .1), twists=[.5], cutoff=1,
                                 derivative_step=1e-3)
    with pytest.raises(ValueError, match="inside"):
        twisted_dressed_spectrum(driven_dot(1), 0, sector=Sector(1, 1), window=(-.1, .1), twists=[1e-7], cutoff=1)
    with pytest.raises(ValueError, match="label"):
        twisted_dressed_spectrum(driven_dot(1), 100, sector=Sector(), window=(-.1, .1), twists=[.5], cutoff=0)
    with pytest.raises(ValueError, match="max_steps"):
        twisted_dressed_spectrum(driven_dot(1), sector=Sector(), window=(-.1, .1), twists=[.5], cutoff=0,
                                 method="lanczos", max_steps=False)
    with pytest.raises(MemoryError, match="max_memory_gib"):
        twisted_dressed_spectrum(driven_dot(1), 0, sector=Sector(1, 1), window=(-.1, .1), twists=[.5], cutoff=1,
                                 method="lanczos", options=dict(max_memory_gib=1e-9))


def test_documented_spectrum_block_and_record_match_the_code(tmp_path):
    import tomllib
    from pathlib import Path
    from qdjj_solver.common.io import SPECTRUM_KEYS
    formats = tomllib.loads((Path(__file__).parents[1]/"docs/formats.toml").read_text())
    block = next(e for e in formats["configuration"] if e["title"] == "Continuum spectrum block")
    assert set(block["fields"]) == set(SPECTRUM_KEYS)
    record = next(e for e in formats["record"] if e["title"] == "Continuum spectrum record")
    path = tmp_path/"spectrum.json"
    path.write_text(json.dumps(spectrum_config()), encoding="utf-8")
    assert cli.main(["spectrum", str(path), "--output", str(tmp_path/"out.json")]) == 0
    assert set(json.loads((tmp_path/"out.json").read_text())) == set(record["fields"])


def test_eigen_basis_grows_to_a_gap_of_the_static_spectrum():
    factory = driven_dot(1, amplitude=.3, omega=2.2)
    common = dict(sector=Sector(1, 1), window=(-.5, .5), cutoff=2, twists=[.3, .7])
    fock = twisted_dressed_spectrum(factory, 0, options=dict(floquet_cutoff=2), **common)
    eigen = twisted_dressed_spectrum(factory, 0, options=dict(floquet_cutoff=2, basis="eigen", basis_states=8,
                                                              states=2), **common)
    omega = np.linspace(-.3, .3, 31)
    assert_allclose(eigen.broadened(omega, .05), fock.broadened(omega, .05), rtol=2e-2)
    lines = twisted_floquet_transitions(factory, "charge", ket_sector=Sector(1, 1), omega_max=4., twists=[.5],
                                        cutoff=2, options=dict(floquet_cutoff=2, basis="eigen", basis_states=31))
    assert len(lines) > 0
