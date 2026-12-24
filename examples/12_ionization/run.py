"""Tutorial 12: ionization of a trapped quasiparticle, a spectrum into the continuum.

    python -B examples/12_ionization/run.py                  # quick profile, about 10 s
    python -B examples/12_ionization/run.py --profile full   # more twists, both probes, a decay-rate scan

In the doublet D of a quantum-dot Josephson junction a quasiparticle is trapped in the Andreev level.
A probe photon above omega_c = E_S + Delta - E_D releases it into the continuum. A finite bath turns
this continuum into discrete lines; averaging over a family of twisted baths, whose levels move
through the band, restores the continuous spectrum. The script computes (1) the escape spectrum of
the reference junction with flow boxes, twist-averaged Lorentzians and Lanczos continued fractions,
(2) the same calculation with the command-line interface, (3) the U=0 spectrum against the exact
continuum, and (4) the decay rate of the driven doublet against the golden rule. Results go to
runs/examples/12_ionization/<profile>/ (results.json, and ionization.png if matplotlib is installed).
"""

import argparse
import json
import os
from pathlib import Path
import tempfile

for _variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_variable, "1")

import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

from qdjj_solver import (ParameterDrive, Sector, TwistedSpectrum, retarded_hybridization_g,  # noqa: E402
                         twist_points, twisted_grid)
from qdjj_solver.cli import main as cli  # noqa: E402
from qdjj_solver.qp_solver import (periodic_reference_factory, reference_factory, twisted_dressed_spectrum,  # noqa: E402
                                   twisted_resolvent, twisted_transitions)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

# The reference junction of the physics manual (Delta = 1), with twisted baths of three level pairs per lead.
JUNCTION = dict(u=1., gamma=.5, phi=.8, detuning=.2, bandwidth=10., symmetry=False)
PAIRS = 3
CUTOFF = 1              # QP cutoff of the doublet; the final states use CUTOFF + 1
OMEGA_MAX = 12.         # final states up to this probe frequency; check the captured weight
WINDOW = (.6, 2.6)      # plotted probe frequencies
BIN = .05               # width of the flow-box bins
ACCURACY = 1e-3         # target relative aliasing error of the twist-averaged Lorentzians
# U = 0 check: a dot level coupled to one lead, against the exact continuum.
LEVEL, HYBRIDIZATION, EXACT_PAIRS, EXACT_BANDWIDTH = .3, .5, 10, 100.
# Decay of the driven doublet: one lead at half filling, gate drive A (n_d - 1) cos(Omega t). One QP cutoff
# for all states of the Floquet calculation, and the same cutoff for the static golden rule.
DOT = dict(u=2., gamma=.4, geometry="single", detuning=0.)
DECAY_PAIRS, DECAY_CUTOFF, AMPLITUDE, FLOQUET_CUTOFF = 3, 2, .2, 2
PROFILES = {
    "quick": dict(twists=16, probes=("charge",), omegas=(1.0, 2.2)),
    "full": dict(twists=32, probes=("charge", "current"),
                 omegas=(.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6)),
}


def escape_spectrum(factory, probe, twists):
    """D -> S + QP: flow boxes, twist-averaged Lorentzians and Lanczos continued fractions."""
    common = dict(initial_sector=Sector(1, 1), cutoff=CUTOFF, omega_max=OMEGA_MAX, twists=twists)
    # Both methods subtract the initial expectation before matching the doublet
    # at the larger cutoff. Replacing n_d by n_d - 1 leaves the spectrum unchanged.
    lines = twisted_transitions(factory, probe, **common)
    fractions = twisted_resolvent(factory, probe, **common)
    if not fractions.metadata["converged"]:
        raise RuntimeError(f"Lanczos fractions did not converge for {probe}")
    edges = np.arange(WINDOW[0], WINDOW[1] + 1e-9, BIN)
    omega = np.linspace(*WINDOW, 401)
    eta = lines.suggested_eta(ACCURACY, window=WINDOW)
    smooth = lines.broadened(omega, eta)
    single = twisted_transitions(factory, probe, **dict(common, twists=[.5]))
    return dict(lines=lines, eta=eta, edges=edges, omega=omega, flow=lines.density(edges, "continuum"),
                smooth=smooth, lanczos=fractions.spectrum(omega, eta), aliasing=lines.aliasing_error(omega, eta),
                single=single.broadened(omega, eta), converged=bool(fractions.metadata["converged"]))


def command_line(twists):
    """The same gate spectrum from `qdjj-solver spectrum` and the tutorial's input file."""
    config = json.loads((HERE/"input"/"spectrum.json").read_text())
    config["spectrum"]["twists"] = twists
    with tempfile.TemporaryDirectory() as directory:
        path, output = Path(directory)/"spectrum.json", Path(directory)/"out.json"
        path.write_text(json.dumps(config))
        if cli(["spectrum", str(path), "--output", str(output)]):
            raise RuntimeError("qdjj-solver spectrum failed")
        return json.loads(output.read_text())


def bdg(bath):
    """Nambu BdG matrix of a dot level coupled to one lead; tau_z is the charge probe."""
    tau_z, tau_x = np.diag([1., -1.]), np.array([[0., 1.], [1., 0.]])
    h = np.zeros((2 + 2*bath.levels, 2 + 2*bath.levels))
    h[:2, :2] = LEVEL*tau_z
    hopping = np.sqrt(HYBRIDIZATION/(np.pi*bath.rho))
    for i, (xi, weight) in enumerate(zip(bath.xi, bath.weights, strict=True)):
        a = 2 + 2*i
        h[a:a+2, a:a+2] = xi*tau_z - bath.delta*tau_x
        h[a:a+2, :2] = h[:2, a:a+2] = hopping*np.sqrt(weight)*tau_z
    return h


def bdg_spectrum(count):
    """Twisted U=0 spectrum from the Andreev level into the continuum, with flow velocities."""
    tau_z = np.diag([1., -1.])
    grid = lambda z: twisted_grid(EXACT_PAIRS, z, bandwidth=EXACT_BANDWIDTH)  # noqa: E731
    poles = dict(f=[], s=[], v=[], k=[])
    for k, z in enumerate(twist_points(count)):
        energies, vectors = np.linalg.eigh(bdg(grid(z)))
        derivative = (bdg(grid(z + 1e-6)) - bdg(grid(z - 1e-6)))/2e-6
        velocity = np.einsum("ik,ij,jk->k", vectors, derivative, vectors)    # Hellmann-Feynman
        above = np.flatnonzero(energies > 0)
        andreev, final = above[0], above[1:]
        amplitude = vectors[:2].T @ tau_z @ vectors[:2, andreev]
        poles["f"] += (energies[final] - energies[andreev]).tolist()
        poles["s"] += (amplitude[final]**2).tolist()
        poles["v"] += (velocity[final] - velocity[andreev]).tolist()
        poles["k"] += [k]*len(final)
    n = len(poles["f"])
    return TwistedSpectrum(twist_points(count), None, poles["k"], poles["f"], poles["s"], poles["v"],
                           np.zeros(n, bool), np.zeros(n, int), np.zeros(n, int), np.zeros(n, int),
                           np.full(count, np.nan), np.full(count, np.nan), np.zeros(count))


def exact_continuum(count):
    """Exact U=0 spectrum -Im tr[tau_z R tau_z G(E_A + omega)]/pi, binned, against the twisted BdG spectrum."""
    tau_z = np.diag([1., -1.])

    def blocks(z, g):    # Nambu Green's function of the dot: [[a, b], [b, c]]^-1
        return z - LEVEL + HYBRIDIZATION*g*z, HYBRIDIZATION*g, z + LEVEL + HYBRIDIZATION*g*z

    def determinant(energy):
        a, b, c = blocks(energy, retarded_hybridization_g(energy, bandwidth=EXACT_BANDWIDTH).real)
        return float(a*c - b*b)

    andreev = brentq(determinant, 1e-6, 1 - 1e-9, xtol=1e-15)
    a, b, c = blocks(andreev, retarded_hybridization_g(andreev, bandwidth=EXACT_BANDWIDTH).real)
    slope = (determinant(andreev + 1e-7) - determinant(andreev - 1e-7))/2e-7
    residue = tau_z @ (np.array([[c, -b], [-b, a]])/slope) @ tau_z
    threshold = 1 - andreev
    edges = np.linspace(threshold, threshold + 3., 121)
    fine = np.linspace(threshold + 1e-10, threshold + 3., 300_001)
    z = fine + andreev
    a, b, c = blocks(z, retarded_hybridization_g(z, bandwidth=EXACT_BANDWIDTH))
    green = np.array([[c, -b], [-b, a]])/(a*c - b*b)
    values = -np.imag(np.einsum("ij,ji...->...", residue, green))/np.pi
    cumulative = np.r_[0., np.cumsum((values[1:] + values[:-1])/2*np.diff(fine))]
    exact = np.diff(np.interp(edges, fine, cumulative))/np.diff(edges)

    def error(spectrum):
        return float(np.sum(abs(spectrum.density(edges) - exact)*np.diff(edges))/cumulative[-1])
    twisted, single = bdg_spectrum(count), bdg_spectrum(1)
    return dict(threshold=threshold, edges=edges, exact=exact, twisted=twisted.density(edges),
                single=single.density(edges), error=error(twisted), error_single=error(single))


def decay_rates(omegas, twists):
    """Width of the twist-averaged spectral function of the dressed doublet, and the golden rule."""
    static = twisted_transitions(reference_factory(DECAY_PAIRS, symmetry=False, **DOT), "charge",
                                 initial_sector=Sector(1, 1), omega_max=3.5, twists=256, cutoff=DECAY_CUTOFF,
                                 final_cutoff=DECAY_CUTOFF)          # the cutoff of the Floquet calculation
    points = []
    for omega in omegas:
        gate = periodic_reference_factory(DECAY_PAIRS, ParameterDrive.cosine("detuning", AMPLITUDE), omega,
                                          samples=16, **DOT)
        dressed = twisted_dressed_spectrum(gate, 0, sector=Sector(1, 1), window=(-.3, .3), cutoff=DECAY_CUTOFF,
                                           twists=twists, options=dict(floquet_cutoff=FLOQUET_CUTOFF))
        peak = dressed.resonance(0., .1)
        shifted = omega + peak["center"]                                  # AC Stark-shifted frequency
        density = static.density(np.array([shifted - .01, shifted + .01]), "continuum")[0]   # S averaged over .02
        points.append(dict(omega=omega, fwhm=2*peak["hwhm"], shift=peak["center"],
                           golden=np.pi*AMPLITUDE**2/2*density))
        print(f"Omega = {omega:.2f}: decay rate {points[-1]['fwhm']:.4e}, golden rule {points[-1]['golden']:.4e}")
    edges = np.arange(.7, 2.71, .02)
    threshold = float(np.mean(static.thresholds))
    return dict(points=points, threshold=threshold, onset=threshold + float(static.metadata["onset_offset"]),
                edges=edges.tolist(), golden=(np.pi*AMPLITUDE**2/2*static.density(edges, "continuum")).tolist())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--profile", choices=tuple(PROFILES), default="quick")
    parser.add_argument("--output", type=Path, help="output directory (default: runs/examples/12_ionization/<profile>)")
    args = parser.parse_args(argv)
    settings = PROFILES[args.profile]
    output = args.output or ROOT/"runs"/"examples"/HERE.name/args.profile
    output.mkdir(parents=True, exist_ok=True)
    twists = settings["twists"]

    # 1. Escape spectrum of the doublet: z -> H(z) with twisted baths, final states at CUTOFF + 1.
    factory = reference_factory(PAIRS, **JUNCTION)
    spectra = {probe: escape_spectrum(factory, probe, twists) for probe in settings["probes"]}
    gate = spectra["charge"]
    lines = gate["lines"]
    peak = float(gate["omega"][np.argmax(gate["smooth"])])
    inside = (gate["edges"][:-1] >= lines.thresholds.mean())
    weight = float(np.sum(gate["flow"][inside]*np.diff(gate["edges"])[inside]))
    print(f"Threshold omega_c = {lines.thresholds.mean():.6f} (spread {np.ptp(lines.thresholds):.1e}); "
          f"continuum onset offset {lines.metadata['onset_offset']:.2e}")
    print(f"eta = {gate['eta']:.4f}; aliasing estimate {gate['aliasing'].max():.2e}; "
          f"Lanczos difference {abs(gate['lanczos'] - gate['smooth']).max():.2e}; peak {gate['smooth'].max():.4f}")

    # 2. The command-line interface with the same settings.
    record = command_line(twists)
    cli_difference = float(np.max(abs(np.array(record["broadened"]) - lines.broadened(np.array(record["frequencies"]),
                                                                                     record["eta"]))))

    # 3. U = 0: one lead, exact continuum.
    exact = exact_continuum(twists)
    print(f"U = 0: L1 error {100*exact['error_single']:.1f}% for one bath, {100*exact['error']:.2f}% "
          f"for {twists} twists")

    # 4. Decay of the gate-driven doublet.
    decay = decay_rates(settings["omegas"], twists)
    (main_point,) = [p for p in decay["points"] if p["omega"] == 2.2]
    below = max(p["fwhm"] for p in decay["points"] if p["omega"] < decay["onset"])

    values = dict(
        threshold=float(lines.thresholds.mean()), threshold_spread=float(np.ptp(lines.thresholds)),
        onset_offset=float(lines.metadata["onset_offset"]), eta=float(gate["eta"]),
        aliasing=float(gate["aliasing"].max()/gate["smooth"].max()),
        lanczos=float(abs(gate["lanczos"] - gate["smooth"]).max()/gate["smooth"].max()),
        peak_frequency=peak, peak=float(gate["smooth"].max()), continuum_weight=weight,
        completeness=float(lines.completeness.min()), cli_difference=cli_difference,
        exact_threshold=exact["threshold"], exact_error=exact["error"], exact_error_single=exact["error_single"],
        decay_threshold=decay["threshold"], decay_onset=decay["onset"], decay_rate=main_point["fwhm"],
        decay_golden=main_point["golden"], decay_ratio=main_point["fwhm"]/main_point["golden"],
        decay_shift=main_point["shift"], decay_below=below,
    )
    for key, value in values.items():
        print(f"{key:20s} {value:.6g}")
    result = dict(tutorial=HERE.name, profile=args.profile, values=values, twists=twists,
                  spectra={probe: {key: np.asarray(data[key]).tolist() for key in
                                   ("edges", "omega", "flow", "smooth", "lanczos", "single", "aliasing")}
                           | dict(eta=data["eta"], thresholds=data["lines"].thresholds.tolist())
                           for probe, data in spectra.items()},
                  exact={key: np.asarray(exact[key]).tolist() for key in ("edges", "exact", "twisted", "single")},
                  decay=decay)
    (output/"results.json").write_text(json.dumps(result, indent=1) + "\n")
    plot(result, output/"ionization.png")
    print(f"Saved {output}")


def plot(record, path):
    """Escape spectra, the U=0 comparison and the decay rate of the driven doublet."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed; skipping the figure")
        return
    spectra = record["spectra"]
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 6), layout="constrained")
    axes = axes.ravel()
    for axis, probe, title in ((axes[0], "charge", "gate probe"), (axes[1], "current", "flux probe")):
        if probe not in spectra:
            axis.set_axis_off()
            axis.text(.5, .5, "flux probe: full profile", ha="center", va="center", transform=axis.transAxes)
            continue
        data = spectra[probe]
        axis.plot(data["omega"], data["single"], color="#898781", lw=.8, label="one bath")
        axis.stairs(data["flow"], data["edges"], color="#2a78d6", lw=1.1, label="flow boxes")
        axis.plot(data["omega"], data["smooth"], color="#eb6834", lw=1.3, label="twist average")
        axis.plot(data["omega"], data["lanczos"], color="#1baf7a", lw=1.1, ls="--", label="Lanczos")
        axis.axvline(np.mean(data["thresholds"]), color="gray", lw=.6, ls=":")
        axis.set(xlabel=r"probe frequency $\omega/\Delta$", ylabel=r"$S_X(\omega)$", title=title)
    axes[0].legend(frameon=False, fontsize=8)
    exact = record["exact"]
    edges = np.array(exact["edges"])
    axes[2].stairs(exact["exact"], edges, color="black", lw=1.2, label="exact continuum")
    axes[2].stairs(exact["single"], edges, color="#898781", lw=.8, label="one bath")
    axes[2].stairs(exact["twisted"], edges, color="#2a78d6", lw=1., label=f"{record['twists']} twists")
    axes[2].set(xlabel=r"probe frequency $\omega/\Delta$", ylabel=r"$S_{\tau_z}(\omega)$, $U=0$")
    axes[2].legend(frameon=False, fontsize=8)
    decay = record["decay"]
    axes[3].stairs(1e3*np.array(decay["golden"]), decay["edges"], color="black", lw=1.,
                   label=r"golden rule $\pi A^2 S/2$")
    axes[3].plot([p["omega"] for p in decay["points"]], [1e3*p["fwhm"] for p in decay["points"]], "o", ms=5,
                 mfc="none", color="#2a78d6", label="twisted Floquet width")
    axes[3].axvline(decay["threshold"], color="gray", lw=.6, ls=":")
    axes[3].axvline(decay["onset"], color="gray", lw=.6, ls="--")
    axes[3].set(xlabel=r"drive frequency $\Omega/\Delta$", ylabel=r"decay rate $\times10^3$")
    axes[3].legend(frameon=False, fontsize=8, loc="lower right", bbox_to_anchor=(.95, 0.))
    for axis, label in zip(axes, "abcd", strict=True):
        axis.set_title(f"({label})", loc="left", fontsize=10)
    fig.savefig(path, dpi=100)
    print(f"Saved {path}")


if __name__ == "__main__":
    main()
