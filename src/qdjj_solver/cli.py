"""Unified, versioned command-line interface for finite impurity calculations."""

import argparse
import json
from pathlib import Path
import sys

from . import __version__
from .api import save_result, solve
from .common.io import configured, model_from_config, validate_config
from .common.problem import Sector


def build_parser():
    """The ``qdjj-solver`` argument parser (also used to generate the CLI reference)."""
    parser = argparse.ArgumentParser(description="QP and DMRG solvers for superconducting quantum impurities")
    parser.add_argument("--version", action="version", version=__version__, help="print the version and exit")
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("solve", help="solve a finite Hamiltonian")
    command.add_argument("configuration", type=Path,
                         help="JSON calculation file: model, bath, sector, cutoff, backend and solver options")
    command.add_argument("--backend", choices=("qp", "dmrg"),
                         help="solver backend; overrides the configuration's backend, which defaults to qp")
    command.add_argument("--output", type=Path, required=True, help="path of the output JSON result file")
    command.add_argument("--save-states", action="store_true",
                         help="also save the states (QP eigenvectors or DMRG matrix-product states) in a "
                              "companion file next to the result")
    command.add_argument("--resume", type=Path,
                         help="DMRG result JSON whose saved MPS checkpoint provides the initial states")
    command = commands.add_parser("spectrum", help="probe spectrum into the continuum from twisted baths (QP backend)")
    command.add_argument("configuration", type=Path,
                         help="JSON calculation file with a twisted-grid bath and a spectrum block")
    command.add_argument("--output", type=Path, required=True, help="path of the output JSON spectrum file")
    return parser


def spectrum_main(args):
    """Run the ``spectrum`` command: twisted transitions or resolvent, evaluated on the output grid."""
    from .common.io import (numerical_environment, source_provenance, spectrum_from_config, twisted_model_factory,
                            write_json)
    config = json.loads(args.configuration.read_text(encoding="utf-8"))
    validate_config(config)
    if config.get("backend", "qp") != "qp":
        raise ValueError("the spectrum command uses the QP backend")
    settings = spectrum_from_config(config)
    factory = twisted_model_factory(config)
    cutoff = config.get("cutoff", 2)
    if cutoff is None:
        raise ValueError("the spectrum command needs a QP cutoff")
    from .qp_solver import SolverOptions, twist_points, twisted_resolvent, twisted_transitions
    options = configured(SolverOptions, config.get("solver", {}), "solver")
    common = dict(initial_sector=settings["initial_sector"], final_sector=settings["final_sector"],
                  omega_max=settings["omega_max"], twists=twist_points(settings["twists"]), cutoff=cutoff,
                  final_cutoff=settings["final_cutoff"], initial_state=settings["initial_state"],
                  options=options, orbital=settings["orbital"])
    grid = settings["grid"]
    record = dict(format="qdjj-twisted-spectrum", format_version=1, backend="qp", estimator=settings["estimator"],
                  configuration=config, environment=numerical_environment(), implementation=source_provenance())
    even = settings["twists"] % 2 == 0 and settings["twists"] > 1
    if settings["estimator"] == "flow":
        result = twisted_transitions(factory, settings["probe"], threshold=settings["threshold"], **common)
        window = (grid[0], grid[-1])
        eta = (result.suggested_eta(settings["accuracy"], window) if settings["eta"] == "auto" else settings["eta"])
        if eta <= 0:
            raise ValueError("no continuum poles in the grid to choose eta; give spectrum.eta")
        centres = (grid[:-1] + grid[1:])/2
        record.update(spectrum=result.record(), frequencies=grid, eta=eta,
                      broadened=result.broadened(grid, eta), bin_centres=centres,
                      density=result.density(grid), continuum_density=result.density(grid, "continuum"))
        thresholds, totals = result.thresholds, result.totals
        print(f"Completeness in the window: min {result.completeness.min():.4f}, max {result.completeness.max():.4f}")
        if result.metadata.get("onset_offset") is not None:
            print(f"Continuum onset offset from the threshold: {result.metadata['onset_offset']:.3e}")
    else:
        result = twisted_resolvent(factory, settings["probe"], tolerance=settings["tolerance"],
                                   max_steps=settings["max_steps"], **common)
        eta = settings["eta"]
        record.update(spectrum=result.record(), frequencies=grid, eta=eta, broadened=result.spectrum(grid, eta))
        thresholds, totals = [], result.totals
        print(f"Lanczos fractions converged: {result.metadata['converged']}")
    if even:
        record["aliasing_error"] = result.aliasing_error(grid, eta)
        print(f"Aliasing estimate at eta={eta:.4g}: {record['aliasing_error'].max():.3e} "
              f"(peak {record['broadened'].max():.3e})")
    else:
        print(f"Eta={eta:.4g}; the aliasing estimate needs an even number of twists")
    finite = [t for t in thresholds if t == t]
    if finite:
        print(f"Continuum threshold: {min(finite):.10g} to {max(finite):.10g}")
    print(f"Sum-rule total: {min(totals):.6g} to {max(totals):.6g}")
    write_json(args.output, record)
    print(f"Saved {args.output}")
    return 0


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.command == "spectrum":
        try:
            return spectrum_main(args)
        except (ValueError, TypeError, KeyError, OSError, RuntimeError, MemoryError, ImportError) as error:
            print(f"Calculation failed: {error}", file=sys.stderr)
            return 2
    try:
        config = validate_config(json.loads(args.configuration.read_text(encoding="utf-8")))
        backend = args.backend or config.get("backend", "qp")
        if backend not in ("qp", "dmrg"):
            raise ValueError("backend must be qp or dmrg")
        cutoff = config.get("cutoff", 2 if backend == "qp" else None)
        if backend == "dmrg" and cutoff is not None:
            raise ValueError("DMRG requires cutoff=null or an omitted cutoff")
        if backend == "qp":
            from .qp_solver import SolverOptions
        else:
            from .dmrg_solver import SolverOptions
        sector = configured(Sector, config.get("sector", {}), "sector")
        options = configured(SolverOptions, config.get("solver", {}), "solver")
        # Backend selection changes the numerical approximation, never which
        # physical modes are present. Legacy qpsolver keeps its older default.
        h = model_from_config(config, default_compress=False)
        initial = None
        if backend == "dmrg":
            from .dmrg_solver.io import load_result
            if args.resume:
                initial = load_result(args.resume)
        elif args.resume:
            raise ValueError("--resume currently accepts DMRG checkpoints")
        result = solve(h, cutoff, sector, options, initial, backend=backend)
        save_result(result, args.output, args.save_states)
        print(f"Backend: {backend}; energy reference: {h.metadata.get('energy_reference', 'as specified')}")
        for i, energy in enumerate(result.energies):
            residual = "not measured" if result.residuals is None else f"{result.residuals[i]:.3e}"
            print(f"State {i}: E={energy:.15g}; residual={residual}")
        if backend == "dmrg":
            print(f"Finite-problem checks passed: {result.metadata['finite_problem_converged']}")
        print(f"Saved {args.output}")
        return 0
    except (ValueError, TypeError, KeyError, OSError, RuntimeError, MemoryError, ImportError) as error:
        print(f"Calculation failed: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
