"""Ionization of a trapped quasiparticle: spectra into the continuum from twisted bath families."""

import numpy as np
from scipy.optimize import brentq

import manual_common as mc

# omega_max: final-state window for the flow boxes; lanczos_max: Ritz values converged up to here (the
# continued fractions carry the whole sum rule in any case).
JUNCTION = dict(pairs=3, bandwidth=10., twists=32, cutoff=2, omega_max=12., lanczos_max=3., window=(.6, 2.6), bin=.05)
EXACT = dict(gamma=.5, level=.3, bandwidth=100., pairs=(5, 10, 20), twists=(1, 4, 16, 64))
DECAY = dict(u=2., gamma=.4, pairs=3, cutoff=3, amplitude=.2, floquet_cutoff=2, basis_states=120, twists=32,
             static_twists=256, omegas=(.9, 1.1, 1.25, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6))
TAU_Z, TAU_X = np.diag([1., -1.]), np.array([[0., 1.], [1., 0.]])


def junction_spectra():
    """D -> S + QP in the manual's junction: one bath, flow boxes, twisted Lorentzian and Lanczos."""
    from qdjj_solver import Sector
    from qdjj_solver.qp_solver import dimension, reference_factory, twisted_resolvent, twisted_transitions
    factory = reference_factory(JUNCTION["pairs"], bandwidth=JUNCTION["bandwidth"], **mc.JUNCTION)
    lo, hi = JUNCTION["window"]
    edges = np.arange(lo, hi + 1e-9, JUNCTION["bin"])
    omega = np.linspace(lo, hi, 401)
    common = dict(initial_sector=Sector(1, 1), cutoff=JUNCTION["cutoff"], omega_max=JUNCTION["omega_max"],
                  options=dict(threads=8))
    result = {}
    for probe in ("charge", "current"):
        # Dense diagonalization; completeness measures the weight retained up to omega_max.
        family = twisted_transitions(factory, probe, twists=JUNCTION["twists"], dense_dimension=5000, **common)
        one = JUNCTION["twists"]//2              # a single bath of the family, z = (one + 1/2)/twists
        fractions = twisted_resolvent(factory, probe, twists=JUNCTION["twists"],
                                      **dict(common, omega_max=JUNCTION["lanczos_max"]))
        eta = family.suggested_eta(1e-3, window=(lo, hi))
        smooth = family.broadened(omega, eta)
        result[probe] = dict(
            eta=eta, edges=edges, histogram=family.density(edges, "continuum"), omega=omega, broadened=smooth,
            lanczos=fractions.spectrum(omega, eta), aliasing=family.aliasing_error(omega, eta),
            single=-family.resolvent(omega, eta, twists=[one]).imag/np.pi, single_twist=family.twists[one],
            thresholds=family.thresholds, onset_offset=family.metadata["onset_offset"],
            completeness=family.completeness, initial_energies=family.initial_energies,
            converged=fractions.metadata["converged"], totals=family.totals)
    h = factory(.5)
    from qdjj_solver.qp_solver import solve
    singlet = solve(h, JUNCTION["cutoff"], Sector(0, 0)).energies[0]
    doublet = solve(h, JUNCTION["cutoff"], Sector(1, 1)).energies[0]
    return dict(probes=result, singlet=float(singlet), doublet=float(doublet),
                final_dimension=dimension(h.nimp, h.spins, JUNCTION["cutoff"] + 1, Sector(1, 1)))


def bdg(bath):
    """Nambu BdG matrix of a dot coupled to one lead; tau_z is the charge probe."""
    n = bath.levels
    h = np.zeros((2 + 2*n, 2 + 2*n))
    h[:2, :2] = EXACT["level"]*TAU_Z
    t = np.sqrt(EXACT["gamma"]/(np.pi*bath.rho))
    for i, (xi, w) in enumerate(zip(bath.xi, bath.weights, strict=True)):
        a = 2 + 2*i
        h[a:a+2, a:a+2] = xi*TAU_Z - bath.delta*TAU_X
        h[a:a+2, :2] = h[:2, a:a+2] = t*np.sqrt(w)*TAU_Z
    return h


def bdg_family(pairs, count):
    from qdjj_solver import TwistedSpectrum, twist_points, twisted_grid
    poles = dict(f=[], s=[], v=[], k=[])
    grid = lambda z: twisted_grid(pairs, z, bandwidth=EXACT["bandwidth"])  # noqa: E731
    for k, z in enumerate(twist_points(count)):
        energies, vectors = np.linalg.eigh(bdg(grid(z)))
        derivative = (bdg(grid(z + 1e-6)) - bdg(grid(z - 1e-6)))/2e-6
        velocity = np.einsum("ik,ij,jk->k", vectors, derivative, vectors)
        above = np.flatnonzero(energies > 0)
        andreev, final = above[0], above[1:]
        amplitude = vectors[:2].T @ TAU_Z @ vectors[:2, andreev]
        poles["f"] += (energies[final] - energies[andreev]).tolist()
        poles["s"] += (amplitude[final]**2).tolist()
        poles["v"] += (velocity[final] - velocity[andreev]).tolist()
        poles["k"] += [k]*len(final)
    n = len(poles["f"])
    return TwistedSpectrum(twist_points(count), None, poles["k"], poles["f"], poles["s"], poles["v"],
                           np.zeros(n, bool), np.zeros(n, int), np.zeros(n, int), np.zeros(n, int),
                           np.full(count, np.nan), np.full(count, np.nan), np.zeros(count))


def exact_continuum():
    """Exact U=0 spectrum -Im tr[tau_z R tau_z G(omega + E_A)]/pi against twisted BdG flow boxes."""
    from qdjj_solver import retarded_hybridization_g
    gamma, level, band = EXACT["gamma"], EXACT["level"], EXACT["bandwidth"]

    def blocks(z, g):
        return z - level + gamma*g*z, gamma*g, z + level + gamma*g*z

    def determinant(energy):
        a, b, c = blocks(energy, retarded_hybridization_g(energy, bandwidth=band).real)
        return float(a*c - b*b)

    grid = np.linspace(1e-6, 1 - 1e-9, 4001)
    values = np.array([determinant(x) for x in grid])
    sign = np.flatnonzero(np.sign(values[:-1]) != np.sign(values[1:]))[0]
    andreev = brentq(determinant, grid[sign], grid[sign + 1], xtol=1e-15)
    a, b, c = blocks(andreev, retarded_hybridization_g(andreev, bandwidth=band).real)
    slope = (determinant(andreev + 1e-7) - determinant(andreev - 1e-7))/2e-7
    weight = TAU_Z @ (np.array([[c, -b], [-b, a]])/slope) @ TAU_Z

    def spectrum(omega):
        z = np.asarray(omega, float) + andreev
        a, b, c = blocks(z, retarded_hybridization_g(z, bandwidth=band))
        green = np.array([[c, -b], [-b, a]])/(a*c - b*b)
        return -np.imag(np.einsum("ij,ji...->...", weight, green))/np.pi

    threshold = 1 - andreev
    edges = np.linspace(threshold, threshold + 3., 121)
    fine = np.linspace(threshold + 1e-10, threshold + 3., 300_001)
    values = spectrum(fine)
    cumulative = np.r_[0., np.cumsum((values[1:] + values[:-1])/2*np.diff(fine))]
    exact = np.diff(np.interp(edges, fine, cumulative))/np.diff(edges)
    errors, histograms = [], {}
    for pairs in EXACT["pairs"]:
        for count in EXACT["twists"]:
            density = bdg_family(pairs, count).density(edges)
            errors.append(dict(pairs=pairs, twists=count,
                               error=float(np.sum(abs(density - exact)*np.diff(edges))/cumulative[-1])))
            if count == EXACT["twists"][-1] or count == 1:
                histograms[f"{pairs}-{count}"] = density
    curve = np.linspace(threshold + 1e-6, threshold + 3., 1201)
    return dict(andreev=andreev, threshold=threshold, edges=edges, exact_bins=exact, curve=curve,
                exact=spectrum(curve), errors=errors, histograms=histograms, weight=float(cumulative[-1]))


def decay_rates():
    """Width of the dressed doublet under a gate drive versus the golden rule of the static twisted spectrum."""
    from qdjj_solver import ParameterDrive, Sector
    from qdjj_solver.qp_solver import (periodic_reference_factory, reference_factory, twisted_dressed_spectrum,
                                       twisted_transitions)
    model = dict(u=DECAY["u"], gamma=DECAY["gamma"], geometry="single", detuning=0.)
    static = twisted_transitions(reference_factory(DECAY["pairs"], symmetry=False, **model), "charge",
                                 initial_sector=Sector(1, 1), omega_max=3.5, twists=DECAY["static_twists"],
                                 cutoff=DECAY["cutoff"], final_cutoff=DECAY["cutoff"], options=dict(threads=8))
    options = dict(floquet_cutoff=DECAY["floquet_cutoff"], basis="eigen", basis_states=DECAY["basis_states"],
                   threads=8)
    points = []
    for omega in DECAY["omegas"]:
        family = periodic_reference_factory(DECAY["pairs"], ParameterDrive.cosine("detuning", DECAY["amplitude"]),
                                            omega, samples=16, **model)
        dressed = twisted_dressed_spectrum(family, 0, sector=Sector(1, 1), window=(-.3, .3),
                                           cutoff=DECAY["cutoff"], twists=DECAY["twists"], options=options)
        resonance = dressed.resonance(0., .1)
        shifted = omega + resonance["center"]
        density = static.density(np.array([shifted - .01, shifted + .01]), "continuum")[0]
        points.append(dict(omega=omega, fwhm=2*resonance["hwhm"], shift=resonance["center"],
                           weight=resonance["weight"], golden=np.pi*DECAY["amplitude"]**2/2*density,
                           max_residual=max(d["max_residual"] for d in dressed.metadata["twists"])))
    curve = np.linspace(.8, 2.8, 201)
    density = np.array([static.density(np.array([x - .01, x + .01]), "continuum")[0] for x in curve])
    return dict(points=points, curve=curve, golden=np.pi*DECAY["amplitude"]**2/2*density,
                threshold=float(np.mean(static.thresholds)), onset_offset=static.metadata["onset_offset"])


def compute():
    mc.save("ionization", dict(junction_parameters=JUNCTION, exact_parameters=EXACT, decay_parameters=DECAY,
                               junction=junction_spectra(), exact=exact_continuum(), decay=decay_rates()),
            __file__)


def plot():
    record = mc.load("ionization")
    fig, axes = mc.figure(2, 2, height=4.6)
    junction = record["junction"]
    for axis, probe, label, title in ((axes[0, 0], "charge", "a", r"gate probe $n_d$"),
                                      (axes[0, 1], "current", "b", r"flux probe $\partial H/\partial\phi$")):
        data = junction["probes"][probe]
        omega = np.array(data["omega"])
        edges = np.array(data["edges"])
        axis.plot(omega, data["single"], color=mc.MUTED, lw=.8, label="one bath")
        axis.stairs(data["histogram"], edges, color=mc.BLUE, lw=1.1, label="flow boxes")
        axis.plot(omega, data["broadened"], color=mc.ORANGE, lw=1.3, label="twist average")
        axis.plot(omega, data["lanczos"], color=mc.AQUA, lw=1.1, ls="--", label="Lanczos")
        axis.axvline(np.mean(data["thresholds"]), color=mc.INK, ls=":", lw=.8)
        axis.set_xlabel(r"probe frequency $\omega/\Delta$")
        axis.set_ylabel(r"$S_X(\omega)$")
        axis.set_title(title)
        mc.panel_label(axis, label)
    axes[0, 1].legend(loc="upper right")
    axis = axes[1, 0]
    exact = record["exact"]
    edges = np.array(exact["edges"])
    axis.plot(exact["curve"], exact["exact"], color=mc.INK, lw=1.2, label="exact continuum")
    coarse, medium, _ = record["exact_parameters"]["pairs"]
    count = record["exact_parameters"]["twists"][-1]
    for pairs, twists, color in ((medium, 1, mc.MUTED), (coarse, count, mc.ORANGE), (medium, count, mc.BLUE)):
        text = f"$L={pairs}$, " + ("one bath" if twists == 1 else f"{twists} twists")
        axis.stairs(exact["histograms"][f"{pairs}-{twists}"], edges, color=color, lw=1., label=text)
    axis.set_xlim(edges[0] - .05, edges[-1])
    axis.set_xlabel(r"probe frequency $\omega/\Delta$")
    axis.set_ylabel(r"$S_{\tau_z}(\omega)$, $U=0$")
    axis.legend(loc="upper right")
    mc.panel_label(axis, "c")
    axis = axes[1, 1]
    decay = record["decay"]
    axis.plot(decay["curve"], 1e3*np.array(decay["golden"]), color=mc.INK, lw=1.1, label=r"golden rule $\pi A^2S/2$")
    axis.plot([p["omega"] for p in decay["points"]], [1e3*p["fwhm"] for p in decay["points"]], "o", ms=4,
              mfc="none", mew=1., color=mc.BLUE, label="twisted Floquet width")
    axis.axvline(decay["threshold"], color=mc.INK, ls=":", lw=.8)
    axis.axvline(decay["threshold"] + decay["onset_offset"], color=mc.MUTED, ls="--", lw=.8)
    axis.set_xlabel(r"drive frequency $\Omega/\Delta$")
    axis.set_ylabel(r"decay rate $\times10^3$")
    axis.legend(loc="lower right")
    mc.panel_label(axis, "d")
    mc.finish(fig, "ionization")


def power(value, upper=False):
    """``value`` as LaTeX text m\\times10^{e}, or the next power of ten above it with ``upper``."""
    exponent = int(np.floor(np.log10(value)))
    if upper:
        return f"10^{{{exponent + 1}}}"
    mantissa = round(value/10**exponent)
    if mantissa == 10:
        mantissa, exponent = 1, exponent + 1
    return f"10^{{{exponent}}}" if mantissa == 1 else f"{mantissa}\\times10^{{{exponent}}}"


def quoted(record):
    junction, exact, decay = record["junction"], record["exact"], record["decay"]
    charge, current = junction["probes"]["charge"], junction["probes"]["current"]
    if not (charge["converged"] and current["converged"]):
        raise ValueError("the Lanczos fractions must converge for both probes")

    def error(pairs, twists):
        (row,) = [r for r in exact["errors"] if r["pairs"] == pairs and r["twists"] == twists]
        return 100*row["error"]

    def agreement(data):
        return float(np.max(abs(np.array(data["lanczos"]) - np.array(data["broadened"])))/np.max(data["broadened"]))

    onset = decay["threshold"] + decay["onset_offset"]
    above = [p for p in decay["points"] if p["omega"] > decay["threshold"] + .1]   # beyond the steep onset
    ratios = np.array([p["fwhm"]/p["golden"] for p in above])
    below = [p for p in decay["points"] if p["omega"] < onset]
    twists, pairs = record["exact_parameters"]["twists"], record["exact_parameters"]["pairs"]
    drive = record["decay_parameters"]
    return {
        "pairs": (record["junction_parameters"]["pairs"], "d"),
        "twists": (record["junction_parameters"]["twists"], "d"),
        "cutoff": (record["junction_parameters"]["cutoff"], "d"),
        "final_cutoff": (record["junction_parameters"]["cutoff"] + 1, "d"),
        "final_dimension": (junction["final_dimension"], "d"),
        "andreev": (junction["doublet"] - junction["singlet"], ".3f"),
        "threshold": (float(np.mean(charge["thresholds"])), ".3f"),
        "threshold_spread": (float(np.ptp(charge["thresholds"])), ".3f"),
        "eta_charge": (charge["eta"], ".3f"),
        "eta_current": (current["eta"], ".3f"),
        "aliasing": (100*max(np.max(d["aliasing"])/np.max(d["broadened"]) for d in (charge, current)), ".2f"),
        "lanczos": (power(max(agreement(charge), agreement(current)), upper=True), None),
        "completeness": (100*float(min(np.min(charge["completeness"]), np.min(current["completeness"]))), ".0f"),
        "exact_threshold": (exact["threshold"], ".4f"),
        "exact_single": (error(pairs[1], twists[0]), ".0f"),
        "exact_coarse": (error(pairs[0], twists[-1]), ".1f"),
        "exact_medium": (error(pairs[1], twists[-1]), ".1f"),
        "exact_fine": (error(pairs[2], twists[-1]), ".2f"),
        "exact_pairs_fine": (pairs[2], "d"),
        "exact_pairs": (pairs[1], "d"),
        "exact_pairs_coarse": (pairs[0], "d"),
        "exact_twists": (twists[-1], "d"),
        "decay_amplitude": (drive["amplitude"], ".1f"),
        "decay_u": (drive["u"], ".0f"),
        "decay_gamma": (drive["gamma"], ".1f"),
        "decay_threshold": (decay["threshold"], ".2f"),
        "decay_ratio_min": (float(ratios.min()), ".2f"),
        "decay_ratio_max": (float(ratios.max()), ".2f"),
        "decay_below": (power(max(p["fwhm"] for p in below)), None),
        "decay_onset": (onset, ".2f"),
        "decay_ratio_from": (min(p["omega"] for p in above), ".1f"),
        "decay_twists": (drive["twists"], "d"),
        "decay_pairs": (drive["pairs"], "d"),
        "decay_cutoff": (drive["cutoff"], "d"),
        "decay_basis": (drive["basis_states"], "d"),
    }


if __name__ == "__main__":
    mc.main(compute, plot)
