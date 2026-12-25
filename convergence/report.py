"""Verify the doublet energies, separate the two errors and compare solver wall times."""

import argparse
import csv
import json

import numpy as np

from qdjj_solver import DiscreteBath, Sector
from qdjj_solver.common.io import fingerprint, write_json
from .references import extra_tasks
from .study import HERE, mode_order, tasks

COLOURS = ("#0072b2", "#008565", "#ba4c00", "#87489d")


def free_spectrum(bath, gamma, phi):
    """First two Sz=1/2 energies and the Sz=3/2 minimum for U=0, including dark modes."""
    # Particle-hole transform only the down spins in the electron Hamiltonian.
    # The transformed particle number is L + 2 Sz, L = 1 + 2 N spinful orbitals.
    length = 1+2*bath.levels
    normal = np.diag(np.r_[0., bath.xi, bath.xi]).astype(complex)
    phases = np.exp(.25j*phi*np.array([-1., 1.]))
    normal[1:, 0] = np.kron(phases, np.sqrt(gamma*bath.bandwidth*bath.weights/np.pi))
    normal[0, 1:] = normal[1:, 0].conj()
    pairing = np.diag(np.r_[0., np.full(length-1, -bath.delta)])
    e = np.linalg.eigvalsh(np.block([[normal, pairing], [pairing, -normal.T]]))
    # tr(normal) minus the two isolated BCS vacuum energies.
    first = 2*bath.energies.sum()+e[:length+1].sum()
    return first, first+e[length+1]-e[length], first+e[length+1:length+3].sum()


def analyze(data, extra=None):
    identity, rows = data["identity"], data["rows"]
    if data["sha256"] != fingerprint((identity, rows)):
        raise ValueError("unverified calculation record")
    config, profile, gamma = identity["input"], identity["profile"], identity["gamma"]
    grid = config[profile]
    queue = list(tasks(config, profile, gamma))
    if len(rows) != len(queue):
        raise ValueError("incomplete grid")
    if extra is not None:
        provenance, added = extra["identity"], extra["rows"]
        if (extra["sha256"] != fingerprint((provenance, added))
                or provenance["base_sha256"] != identity.get("run_sha256", data["sha256"])
                or provenance["gamma"] != gamma or provenance["profile"] != profile):
            raise ValueError("unverified or mismatched additional DMRG references")
        queue.extend(extra_tasks(config, profile, gamma))
        rows = rows + added
        if len(rows) != len(queue):
            raise ValueError("incomplete same-bath DMRG grid")
    model = config["model"]
    if (model["u"] < 0 or model["detuning"] or model["field"] or model["rho_wn"] or model["rho_ws"]
            or model["geometry"] != "junction" or model["bath_reference"] != "isolated"
            or Sector(**config["sector"]) != Sector(1, 1, 1)):
        raise ValueError("spectral bounds require the half-filled symmetric junction at zero field and W=0")
    bounds = {}
    for key, record in identity["baths"].items():
        bath = DiscreteBath.from_record(record)
        if (bath.levels != int(key) or not bath.paired or bath.delta != 1.
                or bath.delta != config["bath"]["delta"] or bath.bandwidth != config["bath"]["bandwidth"]):
            raise ValueError("inconsistent signed level count, pairing, bandwidth or gap units")
        ground, second, higher_spin = free_spectrum(bath, gamma, model["phi"])
        # H - H(U=0) is positive. Allow for roundoff in the large vacuum subtraction.
        bounds[int(key)] = dict(first=ground, second=second, spin_three_halves=higher_spin,
                                lower=min(second, higher_spin)-1e-9)
    qp, dmrg = {}, {}
    temple = {}
    separations = []
    for row, task in zip(rows, queue, strict=True):
        n, k, chi = row["levels"], row["cutoff"], row["chi_max"]
        check = identity["checks"]["charge_checks"][str(n)]
        if (any(row[key] != value for key, value in task.items())
                or row["bath_sha256"] != fingerprint(identity["baths"][str(n)])
                or check["hamiltonian_sha256"] != row["hamiltonian_sha256"]
                or check["other_charge_lower"] <= check["k1_upper"]+1e-9):
            raise ValueError("inconsistent model, bath, charge bound or grid")
        opts = config[row["backend"]]
        if (any(row["options"][key] != value for key, value in opts.items())
                or not 0 <= row["residual"] <= opts["residual_tolerance"]
                or row["seconds"] <= 0 or row["nice"] < 15
                or max(row["worker_peak_bytes"], row["sampled_tree_peak_bytes"]) >= identity["rss_stop_bytes"]):
            raise ValueError("inconsistent solver settings, residual or resource usage")
        energy = row["energy"]
        if row["cleanup_bound"] > 1e-11 or energy < bounds[n]["first"]-1e-9:
            raise ValueError("energy violates the free lower bound or excessive coefficient cleanup")
        if k != 1:
            separation = bounds[n]["lower"]-energy
            if separation <= 0:
                raise ValueError("cannot separate the doublet from other odd-parity states")
            separations.append(separation)
        if k is None:
            if (Sector(**row["sector"]) != Sector(**config["sector"])
                    or not row["converged"] or not row["energy_stable"] or not row["sweep_converged"]
                    or row["gram_error"] > 1e-10 or row["norm_error"] > 1e-10
                    or len(row["last_sweep_energies"]) != 3
                    or np.ptp(row["last_sweep_energies"]) > 4*opts["energy_tolerance"]
                    or abs(row["last_sweep_energies"][-1]+row["search_energy_shift"]-energy) > 1e-10
                    or row["residual_method"] != "untruncated-(H-E)-MPS-QR"
                    or row["options"]["chi_max"] != chi or row["chi_actual"] > chi
                    or tuple(row["options"]["mode_order"]) != mode_order(n)
                    or len(row["trials"]) != opts["seed_trials"]
                    or len({fingerprint(t["seed"]) for t in row["trials"]}) != opts["seed_trials"]
                    or not all(t["sweep_converged"] for t in row["trials"])
                    or energy != min(t["energy"] for t in row["trials"])):
                raise ValueError("unconverged or inconsistent DMRG reference")
            dmrg[n, chi] = row
            temple[n, chi] = row["residual"]**2/separation
        else:
            weights = row["qp_weights"]
            repeats = row["repetitions_seconds"]
            if (Sector(**row["sector"]) != Sector(**config["sector"], eta_charge=1)
                    or row["dimension"] != identity["checks"]["dimensions"][f"{n}:{k}"]
                    or len(weights) != k+1 or min(weights) < 0 or abs(sum(weights)-1) > 1e-9
                    or not repeats or min(repeats) <= 0 or len(repeats) != (5 if repeats[0] < .1 else 1)
                    or row["seconds"] != np.median(repeats)):
                raise ValueError("invalid QP sector, dimension, weights or timing")
            if k == 1 and (energy >= 0 or abs(energy-check["k1_upper"]) > 1e-10):
                raise ValueError("K=1 disagrees with dense diagonalization")
            if k > 1 and energy > qp[n, k-1]["energy"]+1e-10:
                raise ValueError("energy increases at fixed N")
            qp[n, k] = row

    n0, n1 = grid["reference_levels"][-2:]
    b0, b1 = grid["bonds"][-2:]
    reference = dmrg[n1, b1]["energy"]
    bath_step = max(abs(dmrg[n1, b]["energy"]-dmrg[n0, b]["energy"]) for b in (b0, b1))
    bond_step = max(abs(dmrg[n, b1]["energy"]-dmrg[n, b0]["energy"]) for n in (n0, n1))
    # Keep the original three-bath reference test independent of the additional baths.
    seed_step = max(max(t["energy"] for t in r["trials"])-r["energy"]
                    for (n, _), r in dmrg.items() if n in grid["reference_levels"])
    finite_step = max(temple[n, b1] for n in (n0, n1))
    resolution = max(config["resolution_floor"],
                     config["safety_factor"]*(bath_step+bond_step+seed_step+finite_step))
    if profile == "full" and resolution > 1e-8:
        raise ValueError(f"refine the DMRG reference: empirical resolution {resolution:.3g} exceeds 1e-8")
    bath = []
    for n in sorted({n for n, _ in qp}):
        bonds = sorted(b for m, b in dmrg if m == n)
        if not bonds and extra is None:
            continue
        if len(bonds) < 2:
            raise ValueError("missing same-bath DMRG bond refinement")
        lo, hi = bonds[-2:]
        energy = dmrg[n, hi]["energy"]
        bond = abs(energy-dmrg[n, lo]["energy"])
        spread = max(t["energy"]-dmrg[n, b]["energy"] for b in (lo, hi) for t in dmrg[n, b]["trials"])
        bound = temple[n, hi]
        # Both energies use the same bath, so the continuum resolution does not enter.
        # The 1e-12 floor allows for roundoff in the two finite-bath energies.
        local = max(1e-12, config["safety_factor"]*(bond+spread+bound))
        if profile == "full" and local > resolution:
            raise ValueError(f"refine same-bath DMRG at N={n}: resolution {local:.3g}")
        if any(r["energy"] < energy-bound-1e-12 for (m, _), r in qp.items() if m == n):
            raise ValueError("QP energy below same-bath DMRG outside the finite-bath tolerance")
        bath.append(dict(N=n, chi_max=hi, energy=energy, bath_error=energy-reference,
                         bond_step=bond, seed_spread=spread, temple=bound, qp_resolution=local))
    summary = dict(gamma=gamma, reference=reference, levels=n1, chi_max=b1,
                   bath_step=bath_step, bond_step=bond_step, seed_spread=seed_step, resolution=resolution,
                   finite_step=finite_step, reference_temple=temple[n1, b1],
                   min_separation=min(separations), free_bounds=bounds, bath=bath,
                   dmrg_ladder=[dict(levels=n, chi_max=b, energy=r["energy"], residual=r["residual"],
                                     seconds=r["seconds"], temple=temple[n, b]) for (n, b), r in sorted(dmrg.items())],
                   max_qp_residual=max(r["residual"] for r in qp.values()),
                   max_dmrg_residual=max(r["residual"] for r in dmrg.values()),
                   max_worker_bytes=max(r["worker_peak_bytes"] for r in rows),
                   max_sampled_tree_bytes=max(r["sampled_tree_peak_bytes"] for r in rows),
                   min_charge_margin=min(r["margin"] for r in identity["checks"]["charge_checks"].values()),
                   qp_points=len(qp), dmrg_points=len(dmrg),
                   unresolved=sum(abs(r["energy"]-reference) <= resolution for r in qp.values()))
    if profile == "full" and gamma == .4:
        published = [-.9701028968, -1.0776041901, -1.0879935942, -1.0885072004, -1.0885205280, -1.0885207082]
        summary["max_table_i_difference"] = max(abs(qp[32, k]["energy"]-e) for k, e in enumerate(published, 1))
        if summary["max_table_i_difference"] > 5.01e-11 or abs(reference+1.08852071) > 1e-8:
            raise ValueError("disagreement with Appendix B, Table I")
    return qp, dmrg, summary


def arrays(qp, summary):
    levels = sorted({n for n, k in qp})
    cutoffs = sorted({k for n, k in qp})
    errors = np.full((len(cutoffs), len(levels)), np.nan)
    times = np.full_like(errors, np.nan)
    for i, k in enumerate(cutoffs):
        for j, n in enumerate(levels):
            if (n, k) in qp:
                errors[i, j] = qp[n, k]["energy"]-summary["reference"]
                times[i, j] = qp[n, k]["seconds"]
    return levels, cutoffs, errors, times


def components(qp, summary, levels, cutoffs):
    """Signed errors in gap units. Subtract the matching DMRG energy directly."""
    bath = summary["bath"]
    if [r["N"] for r in bath] != levels:
        raise ValueError("the error decomposition requires DMRG at every QP bath size")
    truncation = np.full((len(cutoffs), len(levels)), np.nan)
    for i, k in enumerate(cutoffs):
        for j, r in enumerate(bath):
            key = r["N"], k
            if key in qp:
                truncation[i, j] = qp[key]["energy"]-r["energy"]
    return truncation, np.array([r["bath_error"] for r in bath]), np.array([r["qp_resolution"] for r in bath])


def table(path, levels, cutoffs, values):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["K/N", *levels])
        for k, row in zip(cutoffs, values, strict=True):
            writer.writerow([k, *(float(v) if np.isfinite(v) else "" for v in row)])


def plot_style():
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt

    mpl.rcParams.update({"font.size": 8, "mathtext.fontset": "dejavusans",
                         "svg.fonttype": "none", "svg.hashsalt": "qdjj-convergence",
                         "axes.linewidth": .55, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
    return plt


def save_plot(fig, path):
    svg = path.with_suffix(".svg")
    fig.savefig(svg, metadata={"Date": None})
    # Matplotlib leaves trailing spaces in multiline SVG paths.
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fig.savefig(path.with_suffix(".png"), dpi=200)


def render(path, levels, cutoffs, values, summary, errors):
    import matplotlib as mpl
    from matplotlib.patches import Patch, Rectangle

    plt = plot_style()
    fig, ax = plt.subplots(figsize=(5.9, 3.65))
    fig.subplots_adjust(left=.095, bottom=.22, top=.90, right=.84)
    low, high = (-10, 1) if errors else (-3, 3)
    unresolved = (abs(values) <= summary["resolution"]) if errors else np.zeros(values.shape, bool)
    missing = ~np.isfinite(values)
    mask = missing | unresolved
    scale = mpl.colors.LogNorm(vmin=10.**low, vmax=10.**high)
    image = ax.pcolormesh(levels, cutoffs, np.ma.array(abs(values), mask=mask), shading="nearest",
                          cmap="viridis" if errors else "magma", norm=scale,
                          edgecolors="white", linewidth=.3)
    edges = image.get_coordinates()
    for i, j in np.argwhere(unresolved):
        width, height = edges[i+1, j+1]-edges[i, j]
        ax.add_patch(Rectangle(edges[i, j], width, height, facecolor="#e8eef5",
                               edgecolor="#7488a1", linewidth=.25, hatch="////"))
    contours = []
    if (~mask).any():
        z = np.ma.log10(np.ma.array(abs(values), mask=mask))
        contours = [v for v in range(-8 if errors else -2, high, 2) if z.min() < v < z.max()]
        if contours:
            ax.contour(levels, cutoffs, z, levels=contours, colors="white", linewidths=.7,
                       linestyles="solid", corner_mask=False)
    negative = (values < 0) & ~mask
    if negative.any():
        i, j = np.nonzero(negative)
        ax.scatter(np.array(levels)[j], np.array(cutoffs)[i], marker="o", s=9,
                   facecolors="white", edgecolors="#27272a", linewidths=.45, zorder=3,
                   label="Below reference")
    ax.set(xticks=levels, yticks=cutoffs, xlabel=r"Signed levels per lead $N$", ylabel=r"QP cutoff $K$")
    ax.set_xlim(edges[0, 0, 0], edges[-1, -1, 0])
    ax.set_ylim(edges[0, 0, 1], edges[-1, -1, 1])
    ax.set_facecolor("#ecebe8")
    ax.set_title("Doublet energy error" if errors else "QP solve time", loc="left")
    ax.set_title(rf"$\Gamma/\Delta={summary['gamma']:g}$", loc="right")
    bar = fig.colorbar(image, cax=fig.add_axes([.866, .22, .023, .68]),
                       ticks=10.**np.arange(low, high+1, 2 if errors else 1))
    bar.set_label(r"$|E_{K,N}-E_{\mathrm{DMRG}}|/\Delta$" if errors else "Wall time (s)")
    if contours:
        bar.add_lines(np.power(10., contours), ["white"]*len(contours), [.7]*len(contours))
    legend, _ = ax.get_legend_handles_labels()
    if unresolved.any():
        legend.append(Patch(facecolor="#e8eef5", edgecolor="#7488a1", hatch="////",
                            label=f"Unresolved (≤ {summary['resolution']:.2g})"))
    if missing.any():
        legend.append(Patch(facecolor="#ecebe8", label="Outside grid"))
    if legend:
        ax.legend(handles=legend, loc="upper center", bbox_to_anchor=(.5, -.21),
                  ncol=len(legend), frameon=False, fontsize=7.5)
    save_plot(fig, path)
    plt.close(fig)


def render_components(path, cases):
    """Compare all hybridizations on one energy scale at the largest common bath."""
    from matplotlib.lines import Line2D

    plt = plot_style()
    levels, cutoffs = cases[0]["levels"], cases[0]["cutoffs"]
    j = max(i for i in range(len(levels)) if all(np.isfinite(c["qp"][:, i]).all() for c in cases))
    fig, (left, right) = plt.subplots(1, 2, sharey=True, figsize=(7.1, 3.25),
                                      gridspec_kw={"width_ratios": [1, 1.42]})
    fig.subplots_adjust(left=.095, right=.985, bottom=.17, top=.79, wspace=.075)
    left.set_title(rf"(a)  QP truncation, $N={levels[j]}$", loc="left", fontsize=9)
    right.set_title("(b)  Bath discretization", loc="left", fontsize=9)
    left.set(xlabel=r"QP cutoff $K$", xticks=cutoffs, xlim=(cutoffs[0]-.5, cutoffs[-1]+.5),
             ylabel=r"Absolute error in units of $\Delta$")
    right.set(xlabel=r"Signed levels per lead $N$", xticks=levels, xlim=(levels[0]-1, levels[-1]+1))
    left.set_yscale("log")
    left.set_yticks(10.**np.arange(-12, 1, 2))
    left.set_ylim(2e-13, 2.5)
    # Link the fixed-N slice to its bath errors without adding four more curves.
    if all(abs(c["bath"][j]) > c["resolution"] for c in cases):
        scale = [abs(c["bath"][j]) for c in cases]
        left.axhspan(min(scale), max(scale), color="#fcf0cf", lw=0, zorder=-1)
        left.text(.04, np.sqrt(min(scale)*max(scale)), "Bath error range",
                  transform=left.get_yaxis_transform(), color="#765519", fontsize=7, va="center")
        right.axvspan(levels[j]-1, levels[j]+1, color="#fcf0cf", lw=0, zorder=-2)
        right.text(levels[j], .1, rf"$N={levels[j]}$", color="#765519", fontsize=7.5, ha="center", va="center")
    if all(c["resolution"] == cases[0]["resolution"] for c in cases):
        floor = cases[0]["resolution"]
        right.axhspan(left.get_ylim()[0], floor, color="#f0f3f6", lw=0, zorder=-1)
        right.text(.035, floor/6, "Below reference resolution", transform=right.get_yaxis_transform(),
                   color="#536476", fontsize=7, va="center")
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dce1e7", linewidth=.5)
        ax.spines[["top", "right"]].set_visible(False)
    handles = []
    for i, (case, colour) in enumerate(zip(cases, COLOURS, strict=True)):
        handles.append(Line2D([], [], color=colour, lw=1.5, label=f"{case['gamma']:g}"))
        for ax, x, y, limit in ((left, cutoffs, case["qp"][:, j], case["qp_resolution"][j]),
                                (right, levels, case["bath"], case["resolution"])):
            # Offset symbols within each discrete column so nearly equal values remain visible.
            x = np.asarray(x) + (i-1.5)*(.19 if ax is left else .42)
            resolved = abs(y) > limit
            ax.plot(x, np.where(resolved, abs(y), np.nan), lw=1, color=colour)
            for mask, marker in ((resolved & (y > 0), "o" if ax is left else "^"),
                                 (resolved & (y < 0), "v")):
                ax.plot(x[mask], abs(y[mask]), ls="none", marker=marker, ms=4, color=colour,
                        mec="white", mew=.4, zorder=3)
            ax.plot(x[~resolved], np.full((~resolved).sum(), limit), ls="none", marker="x",
                    color=colour, ms=3, mew=.75, zorder=3)
    fig.text(.095, .945, r"$\Gamma/\Delta$", va="center")
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.135, .945),
               ncol=4, handlelength=1.65, columnspacing=1.35, frameon=False)
    signs = [Line2D([], [], ls="none", marker=m, ms=4, color="#303841", label=s)
             for m, s in (("^", "Positive"), ("v", "Negative"), ("x", "Unresolved"))]
    fig.legend(handles=signs, loc="center right", bbox_to_anchor=(.985, .945),
               ncol=3, handlelength=.75, columnspacing=1.3, frameon=False)
    save_plot(fig, path)
    plt.close(fig)


def dmrg_times(cases, chi):
    """Two-start times on the QP baths, excluding the N=40 reference."""
    return np.array([[c["dmrg_times"][n, chi] for n in c["levels"]] for c in cases])


def cost_ratios(cases):
    """Relative times indexed by (Gamma, K, N) for QP and (Gamma, N) for DMRG."""
    # Match both N and Gamma before taking any medians.
    baseline = dmrg_times(cases, 128)
    qp = np.stack([c["times"] for c in cases])
    return qp/baseline[:, None, :], dmrg_times(cases, 192)/baseline


def render_cost(path, cases):
    """Show the measured crossover and the range across the four hybridizations."""
    plt = plot_style()
    qp, higher_bond = cost_ratios(cases)
    levels = np.array(cases[0]["levels"])
    # All omitted QP points (N <= 12 or K <= 5) cost less than 8% of DMRG at chi=128.
    show = levels >= 14
    x = levels[show]
    fig, ax = plt.subplots(figsize=(5.9, 3.25))
    fig.subplots_adjust(left=.12, right=.985, bottom=.16, top=.97)
    ax.set_yscale("log")
    ax.set(xlabel=r"Signed levels per lead $N$", xticks=x, xlim=(x[0]-2.7, x[-1]+.5),
           ylabel=r"Wall time relative to DMRG ($\chi_{\max}=128$)", ylim=(.0035, 4.5))
    ticks = [.005, .01, .02, .05, .1, .2, .5, 1, 2]
    ax.set_yticks(ticks, [f"{v:g}" for v in ticks])
    ax.minorticks_off()
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce1e7", linewidth=.5)
    ax.spines[["top", "right"]].set_visible(False)

    def band(values, colour, alpha):
        y = values[:, show]
        ax.fill_between(x, y.min(axis=0), y.max(axis=0), color=colour, alpha=alpha, lw=0)
        return np.median(y, axis=0)

    ax.axhline(1, color="#303841", lw=.9, ls="--")
    upper = band(higher_bond, "#697785", .45)
    ax.plot(x, upper, color="#697785", lw=.85)
    for chi, height in ((128, 1), (192, upper[0])):
        ax.annotate(rf"DMRG, $\chi_{{\max}}={chi}$", xy=(.02, height),
                    xycoords=ax.get_yaxis_transform(), xytext=(0, 3), textcoords="offset points",
                    va="bottom", color="#303841")
    for k, colour, marker in zip(range(6, 10), COLOURS, ("o", "s", "^", "D"), strict=True):
        # NaNs terminate each curve and its envelope at the last measured bath.
        median = band(qp[:, cases[0]["cutoffs"].index(k), :], colour, .18)
        ax.plot(x, median, color=colour, lw=1.25, marker=marker, ms=4.5, mec="white", mew=.45)
        ax.annotate(rf"QP $K={k}$", xy=(x[0], median[0]), xytext=(-5, 0), textcoords="offset points",
                    va="center", ha="right", color=colour, bbox=dict(facecolor="white", lw=0, pad=.5))
    save_plot(fig, path)
    plt.close(fig)


def accuracy_points(cases):
    """Worst time and worst sum of error magnitudes for one setting at all gammas."""
    # Add the two contributions at the same Gamma, then maximize. NaNs exclude
    # settings missing at any hybridization. The longest solve can be at another Gamma.
    bath = np.abs([c["bath"] for c in cases])
    qp = np.abs([c["qp"] for c in cases]) + bath[:, None, :]
    dmrg = np.array([c["bond_step"] for c in cases]) + bath
    times = np.stack([c["times"] for c in cases])
    return (times.max(axis=0), qp.max(axis=0)), (dmrg_times(cases, 128).max(axis=0), dmrg.max(axis=0))


def frontier(times, errors):
    """Keep strictly improving measurements, taking the best error first at equal cost."""
    measured = np.isfinite(times) & np.isfinite(errors)
    t, e = times[measured], errors[measured]
    order = np.lexsort((e, t))
    best = np.minimum.accumulate(e[order])
    keep = order[np.diff(best, prepend=np.inf) < 0]
    return t[keep], e[keep]


def render_accuracy(path, cases):
    """Minimum measured error at each wall-time budget, without error cancellation."""
    plt = plot_style()
    qp, dmrg = accuracy_points(cases)
    floor = max(c["resolution"] for c in cases)
    fig, ax = plt.subplots(figsize=(7.1, 3.65))
    fig.subplots_adjust(left=.105, right=.985, bottom=.15, top=.975)
    ax.set(xscale="log", yscale="log", ylim=(floor/6, 2.4),
           xlabel="Longest solve time (s)", ylabel=r"Largest sum of error magnitudes in units of $\Delta$")
    ax.margins(x=.03)
    ax.xaxis.set_major_formatter("{x:g}")
    ax.set_yticks(10.**np.array([-10, -8, -7, -6, -4, -2, 0]))
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce1e7", linewidth=.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.axhspan(ax.get_ylim()[0], floor, color="#f0f3f6", lw=0, zorder=-1)
    ax.text(.025, floor/2.5, "Below reference resolution", transform=ax.get_yaxis_transform(),
            color="#536476", fontsize=7, va="center")

    for (times, errors), colour, marker, label in (
            (qp, COLOURS[0], "o", r"QP $(K,N)$"), (dmrg, COLOURS[2], "s", r"DMRG, $\chi_{\max}=128$")):
        resolved = errors > floor
        ax.plot(times[resolved], errors[resolved], ls="none", marker=marker, ms=3.6,
                color=colour, alpha=.25, mew=0)
        t, e = frontier(times[resolved], errors[resolved])
        ax.step(t, e, where="post", lw=1.15, color=colour, marker=marker, ms=4.2,
                mec="white", mew=.4, label=label, zorder=3)
        below = times[errors <= floor]
        ax.plot(below, np.full_like(below, floor), ls="none", marker="x", color=colour, ms=4, mew=.9)
    ax.legend(loc="lower left", bbox_to_anchor=(0, .09), frameon=False)

    levels, cutoffs = cases[0]["levels"], cases[0]["cutoffs"]
    for k, n in ((5, 8), (6, 12), (6, 16), (7, 18), (7, 22)):
        i, j = cutoffs.index(k), levels.index(n)
        t = qp[0][i, j]
        label = rf"$({k},{n})$" + (f": {t:.1f} s" if k == 7 else "")
        ax.annotate(label, (t, qp[1][i, j]), xytext=(-3, -7),
                    textcoords="offset points", ha="right", va="top", fontsize=7.5,
                    color=COLOURS[0], bbox=dict(facecolor="white", lw=0, pad=.5))
    j = levels.index(22)
    ax.annotate(rf"$N=22$: {dmrg[0][j]:.1f} s", (dmrg[0][j], dmrg[1][j]), xytext=(-8, -6),
                textcoords="offset points", ha="right", va="top", fontsize=7.5, color=COLOURS[2])
    unresolved = np.asarray(levels)[dmrg[1] <= floor]
    if unresolved.size:
        ax.text(.975, floor/2.5, r"$N=" + ",".join(map(str, unresolved)) + "$",
                transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7, color=COLOURS[2])
    save_plot(fig, path)
    plt.close(fig)


def first_cutoffs(case):
    """First K below the bath error, 0 if none measured, NaN for an unresolved bath."""
    bath = abs(case["bath"])
    below = abs(case["qp"]) < bath
    first = np.asarray(case["cutoffs"])[below.argmax(axis=0)]
    return np.where(bath <= case["resolution"], np.nan, np.where(below.any(axis=0), first, 0))


def render_cutoffs(path, cases):
    """Map the onset of bath-dominated errors on the measured grid."""
    from matplotlib.patches import Rectangle

    plt = plot_style()
    levels = cases[0]["levels"]
    grid = np.stack([first_cutoffs(c) for c in cases])
    fig, ax = plt.subplots(figsize=(7.1, 1.82))
    fig.subplots_adjust(left=.095, right=.985, bottom=.29, top=.79)
    ax.set(xlim=(-.5, len(levels)-.5), ylim=(len(cases)-.5, -.5),
           xlabel=r"Signed levels per lead $N$", ylabel=r"$\Gamma/\Delta$")
    ax.set_xticks(range(len(levels)), levels)
    ax.set_yticks(range(len(cases)), [f"{c['gamma']:g}" for c in cases])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    ax.set_title(r"Smallest $K$ with $|q_{K,N}|<|b_N|$", loc="left", fontsize=9)
    ax.set_title("—  No measured cutoff suffices       ×  Bath error unresolved", loc="right", fontsize=7.5)
    for (i, j), k in np.ndenumerate(grid):
        if np.isnan(k):
            label, fill, ink = "×", "#edf0f4", "#536476"
        elif k == 0:
            label, fill, ink = "—", "#fcf0cf", "#765519"
        else:
            label, fill = f"{k:g}", plt.cm.Blues(np.interp(k, [1, 3, 7, 9], [.02, .16, .92, 1.]))
            ink = "white" if k >= 6 else "#102a43"
        ax.add_patch(Rectangle((j-.5, i-.5), 1, 1, facecolor=fill, edgecolor="white", lw=.9))
        ax.text(j, i, label, ha="center", va="center", color=ink, fontsize=8.5)
    save_plot(fig, path)
    plt.close(fig)


def render_cancellation(path, case):
    """Compare successive cutoffs at fixed bath, with a common signed linear scale."""
    plt = plot_style()
    n = 16
    j = case["levels"].index(n)
    b = case["bath"][j]
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(5.9, 1.85))
    fig.subplots_adjust(left=.1, right=.985, top=.82, bottom=.3, wspace=.12)
    for ax, k in zip(axes, (5, 6), strict=True):
        q = case["qp"][case["cutoffs"].index(k), j]
        values = np.array([q, b, q+b])*1e7
        colours = (COLOURS[0], COLOURS[2], "#303841")
        ax.set_title(rf"$K={k}$", fontsize=9)
        ax.set(xlim=(-2.2, 2.2), xticks=range(-2, 3), ylim=(2.5, -.5))
        ax.set_yticks(range(3), ["QP", "Bath", "Total"])
        ax.tick_params(axis="y", length=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dce1e7", linewidth=.5)
        ax.axvline(0, color="#303841", lw=.65, zorder=0)
        ax.barh(range(3), values, height=.62, color=colours)
        for i, value in enumerate(values):
            if abs(value) > 1:
                x, align, ink = value/2, "center", "white"
            else:
                x, align, ink = value+np.sign(value)*.08, "left" if value >= 0 else "right", colours[i]
            ax.text(x, i, f"{value:+.4f}".replace("-", "−"), va="center", ha=align, color=ink, fontsize=7.5)
    fig.supxlabel(r"Signed energy difference ($10^{-7}\Delta$)"
                  rf"      $N={n},\ \Gamma/\Delta={case['gamma']:g}$", y=.03, fontsize=8)
    save_plot(fig, path)
    plt.close(fig)


def render_weights(path, cases):
    """Bath QP-number probabilities from one fixed cutoff and bath at each Gamma."""
    plt = plot_style()
    n, k = 18, 9
    fig, ax = plt.subplots(figsize=(5.9, 2.95))
    fig.subplots_adjust(left=.125, right=.98, bottom=.17, top=.88)
    ax.set_title(r"Bath quasiparticle distribution", loc="left", fontsize=9)
    ax.set_title(rf"$N={n},\ K={k}$", loc="right", fontsize=9)
    ax.set(yscale="log", xlim=(-.5, k+.5), ylim=(5e-17, 3), xticks=range(k+1),
           xlabel=r"Number of bath quasiparticles $n$", ylabel=r"Probability $w_n$")
    ax.set_yticks(10.**np.arange(-16, 1, 4))
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dce1e7", linewidth=.5)
    ax.axvspan(6.5, k+.5, color="#fcf0cf", lw=0, zorder=-1)
    ax.text(8, .03, r"Excluded at $K=6$", ha="center", va="center", fontsize=7.5, color="#765519")
    for i, (case, colour, marker) in enumerate(zip(cases, COLOURS, ("o", "s", "^", "D"), strict=True)):
        # Separate overlapping symbols only at low n; keep the tails aligned.
        x = np.arange(k+1, dtype=float)
        x[:4] += (i-1.5)*.13
        ax.plot(x, case["weights"][n, k], lw=1, color=colour, marker=marker, ms=4,
                mec="white", mew=.4, label=f"{case['gamma']:g}")
    ax.legend(title=r"$\Gamma/\Delta$", loc="lower left", facecolor="white", edgecolor="none",
              framealpha=1, handlelength=1.65, ncol=2)
    save_plot(fig, path)
    plt.close(fig)


def signed(value, resolution):
    return f"{value:+.2e}" + ("†" if abs(value) <= resolution else "")


def bath_table(directory, summary):
    with (directory/"bath_error.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary["bath"][0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary["bath"])
    rows = ["| $N$ | $\\chi_{\\max}$ | $D_N/\\Delta$ | Bath error | Bond change | Seed spread | "
            "Temple bound | QP resolution |", "|---:"*8+"|"]
    for r in summary["bath"]:
        rows.append(f"| {r['N']} | {r['chi_max']} | {r['energy']:.14f} | "
                    f"{signed(r['bath_error'], summary['resolution'])} | {r['bond_step']:.2e} | "
                    f"{r['seed_spread']:.2e} | {r['temple']:.2e} | {r['qp_resolution']:.2e} |")
    return rows


def grid_table(path, levels, cutoffs, values, resolution):
    table(path, levels, cutoffs, values)
    rows = ["| $K$ / $N$ | " + " | ".join(map(str, levels)) + " |", "|---:"*(len(levels)+1)+"|"]
    for k, row in zip(cutoffs, values, strict=True):
        cells = []
        for j, v in enumerate(row):
            if not np.isfinite(v):
                cells.append("—")
            elif resolution is None:
                cells.append(f"{v:.3g}")
            else:
                cells.append(signed(v, resolution[j]))
        rows.append(f"| {k} | " + " | ".join(cells) + " |")
    return rows


def report(data, extra, directory, *, archive=False):
    qp, dmrg, summary = analyze(data, extra)
    levels, cutoffs, errors, times = arrays(qp, summary)
    truncation, bath, local = components(qp, summary, levels, cutoffs)
    summary["unresolved_qp"] = int(np.sum(abs(truncation) <= local))
    summary["unresolved_bath"] = int(np.sum(abs(bath) <= summary["resolution"]))
    directory.mkdir(exist_ok=True, parents=True)
    if not archive:
        # Keep the full resume identity in runs/ and publish only software versions from it.
        identity = data["identity"].copy()
        environment = identity.pop("environment")
        identity["versions"] = {"python": environment["python"], **environment["packages"]}
        identity["run_sha256"] = data["sha256"]
        rows = data["rows"]
        write_json(directory/"measurements.json",
                   dict(identity=identity, rows=rows, sha256=fingerprint((identity, rows))))
        write_json(directory/"bath_measurements.json", extra)
    write_json(directory/"summary.json", summary)
    axes = ("Rows give the maximum bath QP number $K$; columns give the number $N$ "
            "of signed normal levels per lead.")
    if data["identity"]["profile"] == "full":
        axes += " See the [parameters and reference checks](../../README.md)."
    reference = (f"DMRG: $E_{{\\mathrm{{ref}}}}/\\Delta={summary['reference']:.13f}$ "
                 f"at $N={summary['levels']}$, $\\chi_{{\\max}}={summary['chi_max']}$.")
    discrepancy = "The signed discrepancies $(E_{K,N}-E_{\\mathrm{ref}})/\\Delta$"
    separated = ("At each $N$, $D_N$ is the lower of the two DMRG energies obtained from different "
                 "starting states at the larger bond dimension, without a QP cutoff.")
    fixed_note = ("The signed difference $(E_{K,N}-D_N)/\\Delta$ uses the same bath for both solves. "
                  "A dagger (†) marks values within the [finite-bath resolution](bath_error.md) "
                  "for that column. The sign of such a difference is unresolved.")
    bath_note = (f"The signed difference $(D_N-E_{{\\mathrm{{ref}}}})/\\Delta$ is independent of $K$. "
                 f"{reference} A dagger (†) marks values within the empirical reference resolution "
                 f"of {summary['resolution']:.3g}. The last columns give the change with bond dimension, "
                 "the largest spread between starting states, the numerical Temple bound on the DMRG "
                 "energy error and the resolution used in the "
                 "[QP table](qp_error.md). All energies are in gap units.")
    total_note = (f"{discrepancy} include bath and QP truncation errors. {reference} A dagger (†) marks "
                  f"discrepancies within the empirical reference resolution of {summary['resolution']:.3g} in gap units.")
    time_note = ("Wall times include basis construction and sparse assembly on one numerical thread. "
                 "They exclude model construction and named observables. If the first solve took "
                 "less than 0.1 s, the entry is the median of five solves.")
    grid = data["identity"]["input"][data["identity"]["profile"]]
    ladder = ",".join(map(str, grid["reference_levels"]))
    lines = [f"# Lowest odd doublet at total hybridization {summary['gamma']:g} in gap units", "",
             f"**QP grids.** {axes}", "",
             f"{reference} "
             f"The estimated finite-bath energy error from Temple's inequality is at most "
             f"{summary['reference_temple']:.3g} in gap units. The empirical resolution "
             f"including bath discretization is {summary['resolution']:.3g}. "
             "Extra digits are retained for subtraction.", "",
             f"For the two largest reference baths the largest energy changes in gap units were "
             f"{summary['bath_step']:.3g} on refining the bath and {summary['bond_step']:.3g} on increasing "
             f"the bond dimension. The largest spread between starting states at $N={ladder}$ was "
             f"{summary['seed_spread']:.3g}.", "",
             f"{discrepancy} are the sum of [QP truncation](qp_error.md) and "
             "[bath discretization](bath_error.md) errors.", "", separated, ""]
    lines += ["A dash marks points outside the grid. White curves mark the levels indicated on the colour bars.", ""]
    for name, title, values, note in (("qp_error", "QP truncation error at fixed bath size", truncation, fixed_note),
                                      ("bath_error", "Bath discretization error", bath, bath_note),
                                      ("error", "Signed energy discrepancy in gap units", errors, total_note),
                                      ("time", "QP solve time in seconds", times, time_note)):
        lines += [f"## {title}", ""]
        if name == "error":
            lines += [f"Unresolved discrepancies (†): {summary['unresolved']} of {len(qp)}. "
                      "The colour map uses absolute discrepancies. White dots mark resolved negative values.", ""]
        else:
            lines += [note, ""]
        if name == "bath_error":
            rows = bath_table(directory, summary)
            intro = "Here $N$ counts signed normal levels per lead. " + separated
        else:
            resolution = {"qp_error": local, "error": np.full(len(levels), summary["resolution"])}.get(name)
            rows = grid_table(directory/f"{name}.csv", levels, cutoffs, values, resolution)
            intro = axes + (" " + separated if name == "qp_error" else "")
            note += " A dash (—) marks points outside the grid."
        csv_link = f"[Full precision]({name}.csv)"
        companion = "[Energy errors](error.md)" if name != "error" else "[Runtime](time.md)"
        page = [f"# {title}", "",
                f"Lowest odd doublet at total hybridization $\\Gamma/\\Delta={summary['gamma']:g}$.", "",
                intro, "", note, "",
                *rows, "", f"{csv_link} · {companion} · [Tables and plots](README.md)", ""]
        (directory/f"{name}.md").write_text("\n".join(page))
        links = f"[Markdown table]({name}.md) · {csv_link}"
        if name in ("error", "time"):
            links += f" · [Vector figure]({name}.svg)"
        lines += [links, "", *rows, ""]
        if name in ("error", "time"):
            render(directory/name, levels, cutoffs, values, summary, name == "error")
            label = "Absolute energy discrepancy" if name == "error" else "QP solve time"
            lines += [f"![{label} versus cutoff and bath size]({name}.png)", ""]
    lines += ["[Reference checks and resource usage](summary.json) · [Original measurements](measurements.json) "
              "· [Additional DMRG measurements](bath_measurements.json)", ""]
    (directory/"README.md").write_text("\n".join(lines))
    print(f"{directory.name}: {len(qp)} QP solves, {len(dmrg)} DMRG references, "
          f"E={summary['reference']:.13f}, resolution {summary['resolution']:.3g}", flush=True)
    return dict(gamma=summary["gamma"], levels=levels, cutoffs=cutoffs, qp=truncation,
                bath=bath, qp_resolution=local, resolution=summary["resolution"],
                weights={key: row["qp_weights"] for key, row in qp.items()},
                bond_step=np.array([row["bond_step"] for row in summary["bath"]]),
                times=times, dmrg_times={key: row["seconds"] for key, row in dmrg.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=["quick", "full"], default="quick")
    parser.add_argument("--gamma", type=float)
    parser.add_argument("--archive", action="store_true", help="regenerate from completed output records")
    args = parser.parse_args()
    root = HERE/"runs"/args.profile
    output = HERE/"output" if args.profile == "full" else root/"output"
    config = json.loads((HERE/"input.json").read_text())
    gammas = config["gammas"] if args.profile == "full" else config["gammas"][:1]
    cases = []
    for gamma in gammas if args.gamma is None else [args.gamma]:
        directory = output/f"gamma{gamma}"
        path = directory/"measurements.json" if args.archive else root/f"gamma{gamma}.json"
        additional = directory/"bath_measurements.json" if args.archive else root/"bath"/f"gamma{gamma}.json"
        if not additional.is_file():
            if args.archive:
                parser.error(f"incomplete archive: missing {additional}")
            parser.error(f"missing {additional}; run convergence.references --profile {args.profile} first")
        data = json.loads(path.read_text())
        if (data["identity"]["gamma"] != gamma or data["identity"]["profile"] != args.profile
                or data["identity"]["input"] != config):
            raise ValueError("different input, profile or hybridization")
        cases.append(report(data, json.loads(additional.read_text()), directory, archive=args.archive))
    if args.profile == "full" and args.gamma is None:
        render_components(output/"error_components", cases)
        render_cost(output/"cost_crossover", cases)
        render_accuracy(output/"accuracy_time", cases)
        render_cutoffs(output/"cutoff_map", cases)
        render_cancellation(output/"cancellation", next(c for c in cases if c["gamma"] == .4))
        render_weights(output/"qp_weights", cases)


if __name__ == "__main__":
    main()
