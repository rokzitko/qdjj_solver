"""Verify the stored energies and draw discrete K, N maps with logarithmic contours."""

import argparse
import csv
import json

import numpy as np

from qdjj_solver import DiscreteBath, Sector
from qdjj_solver.common.io import fingerprint, write_json
from .study import HERE, mode_order, tasks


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


def analyze(data):
    identity, rows = data["identity"], data["rows"]
    if data["sha256"] != fingerprint((identity, rows)):
        raise ValueError("unverified calculation record")
    config, profile, gamma = identity["input"], identity["profile"], identity["gamma"]
    grid = config[profile]
    queue = list(tasks(config, profile, gamma))
    if len(rows) != len(queue):
        raise ValueError("incomplete grid")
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
    seed_step = max(max(t["energy"] for t in r["trials"])-r["energy"] for r in dmrg.values())
    finite_step = max(temple[n, b1] for n in (n0, n1))
    resolution = max(config["resolution_floor"],
                     config["safety_factor"]*(bath_step+bond_step+seed_step+finite_step))
    if profile == "full" and resolution > 1e-8:
        raise ValueError(f"refine the DMRG reference: empirical resolution {resolution:.3g} exceeds 1e-8")
    for (n, _), row in qp.items():
        if (n, b1) in dmrg and row["energy"] < dmrg[n, b1]["energy"]-temple[n, b1]-1e-10:
            raise ValueError("QP energy below same-bath DMRG outside the finite-bath tolerance")
    summary = dict(gamma=gamma, reference=reference, levels=n1, chi_max=b1,
                   bath_step=bath_step, bond_step=bond_step, seed_spread=seed_step, resolution=resolution,
                   finite_step=finite_step, reference_temple=temple[n1, b1],
                   min_separation=min(separations), free_bounds=bounds,
                   dmrg_ladder=[dict(levels=n, chi_max=b, energy=r["energy"], residual=r["residual"],
                                     seconds=r["seconds"], temple=temple[n, b]) for (n, b), r in dmrg.items()],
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


def table(path, levels, cutoffs, values):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["K/N", *levels])
        for k, row in zip(cutoffs, values, strict=True):
            writer.writerow([k, *(float(v) if np.isfinite(v) else "" for v in row)])


def render(path, levels, cutoffs, values, summary, errors):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle

    mpl.rcParams.update({"font.size": 8, "mathtext.fontset": "dejavusans",
                         "svg.fonttype": "none", "svg.hashsalt": "qdjj-convergence",
                         "axes.linewidth": .55, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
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
    svg = path.with_suffix(".svg")
    fig.savefig(svg, metadata={"Date": None})
    # Matplotlib leaves trailing spaces in multiline SVG paths.
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fig.savefig(path.with_suffix(".png"), dpi=200)
    plt.close(fig)


def report(data, directory, *, archive=False):
    qp, dmrg, summary = analyze(data)
    levels, cutoffs, errors, times = arrays(qp, summary)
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
    write_json(directory/"summary.json", summary)
    axes = ("Rows give the maximum bath QP number $K$; columns give the number $N$ "
            "of signed normal levels per lead.")
    if data["identity"]["profile"] == "full":
        axes += " See the [parameters and reference checks](../../README.md)."
    reference = (f"DMRG: $E_{{\\mathrm{{ref}}}}/\\Delta={summary['reference']:.13f}$ "
                 f"at $N={summary['levels']}$, $\\chi_{{\\max}}={summary['chi_max']}$.")
    discrepancy = ("The signed discrepancies $(E_{K,N}-E_{\\mathrm{ref}})/\\Delta$ "
                   "include bath and QP truncation errors.")
    lines = [f"# Lowest odd doublet at total hybridization {summary['gamma']:g} in gap units", "",
             axes, "",
             f"{reference} "
             f"The estimated finite-bath energy error from Temple's inequality is at most "
             f"{summary['reference_temple']:.3g} in gap units. The empirical resolution "
             f"including bath discretization is {summary['resolution']:.3g}. "
             "Extra digits are retained for subtraction.", "",
             f"The largest energy changes in gap units were {summary['bath_step']:.3g} "
             f"on the last bath refinement, {summary['bond_step']:.3g} on the last bond refinement "
             f"and {summary['seed_spread']:.3g} between starting states.", "",
             f"{discrepancy} "
             f"Unresolved points: {summary['unresolved']} of {len(qp)}. "
             "A dagger marks values within the reference resolution; a dash marks points outside the grid. "
             "The colour map uses absolute discrepancies. White dots mark resolved negative values. "
             "White curves mark the levels indicated on the colour bars.", ""]
    for name, title, values in (("error", "Signed energy discrepancy in gap units", errors),
                                ("time", "QP solve time in seconds", times)):
        table(directory/f"{name}.csv", levels, cutoffs, values)
        render(directory/name, levels, cutoffs, values, summary, name == "error")
        lines += [f"## {title}", ""]
        if name == "time":
            note = ("Wall times include basis construction and sparse assembly on one numerical thread. "
                    "They exclude model construction and named observables. If the first solve took "
                    "less than 0.1 s, the entry is the median of five solves.")
            companion = "[Energy errors](error.md)"
            lines += [note, ""]
        else:
            note = (f"{discrepancy} {reference} A dagger (†) marks discrepancies within the "
                    f"empirical reference resolution of {summary['resolution']:.3g} in gap units.")
            companion = "[Runtime](time.md)"
        rows = ["| $K$ / $N$ | " + " | ".join(map(str, levels)) + " |", "|---:"*(len(levels)+1)+"|"]
        for k, row in zip(cutoffs, values, strict=True):
            cells = []
            for v in row:
                if not np.isfinite(v):
                    cells.append("—")
                elif name == "error":
                    cells.append(f"{v:+.2e}" + ("†" if abs(v) <= summary["resolution"] else ""))
                else:
                    cells.append(f"{v:.3g}")
            rows.append(f"| {k} | " + " | ".join(cells) + " |")
        csv_link = f"[Full precision]({name}.csv)"
        page = [f"# {title}", "",
                f"Lowest odd doublet at total hybridization $\\Gamma/\\Delta={summary['gamma']:g}$.", "",
                axes, "", note + " A dash (—) marks points outside the grid.", "",
                *rows, "", f"{csv_link} · {companion} · [Tables and plots](README.md)", ""]
        (directory/f"{name}.md").write_text("\n".join(page))
        lines += [f"[Markdown table]({name}.md) · {csv_link} · [Vector figure]({name}.svg)", "", *rows]
        label = "Absolute energy discrepancy" if name == "error" else "QP solve time"
        lines += ["", f"![{label} versus cutoff and bath size]({name}.png)", ""]
    lines += ["[Reference checks and resource usage](summary.json) · [Raw measurements](measurements.json)", ""]
    (directory/"README.md").write_text("\n".join(lines))
    print(f"{directory.name}: {len(qp)} QP solves, {len(dmrg)} DMRG references, "
          f"E={summary['reference']:.13f}, resolution {summary['resolution']:.3g}", flush=True)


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
    for gamma in gammas if args.gamma is None else [args.gamma]:
        directory = output/f"gamma{gamma}"
        path = directory/"measurements.json" if args.archive else root/f"gamma{gamma}.json"
        data = json.loads(path.read_text())
        if (data["identity"]["gamma"] != gamma or data["identity"]["profile"] != args.profile
                or data["identity"]["input"] != config):
            raise ValueError("different input, profile or hybridization")
        report(data, directory, archive=args.archive)


if __name__ == "__main__":
    main()
