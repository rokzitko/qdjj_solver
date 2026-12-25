"""Scan a spin-degenerate reference junction at zero field with the QP solver.

python examples/handbook/scan.py --output runs/handbook/scan
python examples/handbook/scan.py --output runs/handbook/scan --plot-only
"""

import argparse
import json
from pathlib import Path

import numpy as np

from qdjj_solver import Sector, save_result, solve
from qdjj_solver.common.io import model_from_config, validate_config, write_json

INPUT = Path(__file__).resolve().parents[1]/"01_subgap_states"/"input"/"reference.json"


def check_input(config):
    validate_config(config)
    model = config.get("model", {})
    if config.get("backend", "qp") != "qp" or model.get("kind", "reference") != "reference" \
            or model.get("geometry", "junction") != "junction":
        raise ValueError("the phase scan requires a two-lead reference junction and the QP backend")
    if model.get("field", 0.) != 0. or model.get("rho_ws", 0.) != 0.:
        raise ValueError("the scan uses one doublet projection: set field=0 and rho_ws=0")


def compute(config, output, points):
    check_input(config)
    records = []
    # BEGIN handbook: scan
    for index, phi in enumerate(np.linspace(0., np.pi, points)):
        point = {**config, "model": {**config.get("model", {}), "phi": float(phi)}}
        row = dict(index=index, phi=float(phi), status="ok")
        try:
            h = model_from_config(point, default_compress=False)
            settings = dict(cutoff=point.get("cutoff", 2), options=point.get("solver"))
            even = solve(h, sector=Sector(0, 0), **settings)
            odd = solve(h, sector=Sector(1, 1), **settings)
            save_result(even, output/f"{index:03d}-even.json")
            save_result(odd, output/f"{index:03d}-odd.json")
            row.update(singlet=float(even.energies[0]), doublet=float(odd.energies[0]),
                       current_singlet=float(np.real(even.observables["phase_derivative"][0])),
                       current_doublet=float(np.real(odd.observables["phase_derivative"][0])),
                       residual=max(float(even.residuals[0]), float(odd.residuals[0])))
        except (ValueError, TypeError, RuntimeError, MemoryError) as error:
            row.update(status="failed", error=str(error))
        records.append(row)
        write_json(output/"scan.json", dict(input=config, points=records))
    # END handbook: scan
    if any(row["status"] != "ok" for row in records):
        raise RuntimeError("scan has failed points; inspect scan.json before plotting")


def plot(output):
    record = json.loads((output/"scan.json").read_text())
    check_input(record["input"])
    rows = record["points"]
    if any(row["status"] != "ok" for row in rows):
        raise ValueError("cannot plot a complete scan with failed points")
    delta = record["input"].get("bath", {}).get("delta", 1.)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = np.array([r["phi"] for r in rows])/np.pi
    gap = np.array([r["doublet"]-r["singlet"] for r in rows])/delta
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.5), layout="constrained")
    axes[0].plot(x, gap, "o-", color="#2a78d6")
    axes[0].axhline(0., color="gray", lw=.6)
    axes[0].set_ylabel(r"$(E_D-E_S)/\Delta$")
    for key, label, color in (("current_singlet", "S", "#2a78d6"), ("current_doublet", "D", "#eb6834")):
        axes[1].plot(x, np.array([r[key] for r in rows])/delta, "o-", label=label, color=color)
    axes[1].set_ylabel(r"$I/(2e\Delta/\hbar)$")
    axes[1].legend(frameon=False)
    for axis in axes:
        axis.set_xlabel(r"$\phi/\pi$")
    fig.savefig(output/"scan.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT, help="QP reference junction with field=rho_ws=0")
    parser.add_argument("--output", type=Path, default=Path("results/handbook-scan"))
    parser.add_argument("--points", type=int, default=9)
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.points < 2:
        parser.error("--points must be at least two")
    try:
        if not args.plot_only:
            compute(json.loads(args.input.read_text()), args.output, args.points)
        plot(args.output)
    except (ValueError, RuntimeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
