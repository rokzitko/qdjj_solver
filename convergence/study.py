"""Finite-bath doublet calculations for the K, N convergence study (Delta = 1)."""

from dataclasses import asdict
from pathlib import Path
import resource
import sys
from time import perf_counter

import numpy as np

from qdjj_solver import Sector, annihilate, cosh_grid, create, number, reference_model
from qdjj_solver.common.io import fingerprint
from qdjj_solver.qp_solver import SolverOptions, solve
from qdjj_solver.qp_solver.solver import preflight

HERE = Path(__file__).resolve().parent


def tasks(config, profile, gamma):
    grid = config[profile]
    for n in grid["reference_levels"]:
        for chi in grid["bonds"]:
            yield dict(gamma=gamma, levels=n, backend="dmrg", chi_max=chi, cutoff=None)
    for k, last in enumerate(grid["max_levels_by_cutoff"], 1):
        for n in range(grid["min_levels"], last+1, 2):
            yield dict(gamma=gamma, levels=n, backend="qp", chi_max=None, cutoff=k)


def mode_order(n):
    """Group opposite-charge bath modes of a given eta and energy on one MPS site."""
    plus = [m for i in range(0, n, 2) for m in (3+i, n+2+i)]
    minus = [m for i in range(0, n, 2) for m in (2+i, n+3+i)]
    return tuple(plus+[0, 1]+minus[::-1])


def free_energies(h):
    """Lower bounds in each odd, twice-Sz=1, eta=+1 block, including all QP numbers."""
    # Drop the positive dot term, then exchange creation and annihilation
    # on modes of charge -1. The quadratic part now conserves particle number.
    charge = np.multiply(h.spins, h.eta_labels)
    hole = charge == -1
    deviation = number(0)+number(1)-1
    free = h.operator - h.metadata["u"]/2*deviation*deviation
    free = free.substitute([create(i) if x else annihilate(i) for i, x in enumerate(hole)])
    matrix = np.zeros((len(charge), len(charge)), complex)
    for key, coefficient in free.terms.items():
        if not key:
            continue
        if len(key) != 2 or key[0] < 0 or key[1] > 0:
            if abs(coefficient) > 1e-13:
                raise ValueError("unexpected term in the charge-conserving quadratic bound")
            continue
        matrix[key[0]-1, -key[1]-1] = coefficient
    labels = np.array(h.eta_labels)
    if np.any(matrix[labels[:, None] != labels[None, :]]) or sum(np.array(h.spins)[hole]):
        raise ValueError("incompatible spin labels for the hole transformation")
    spectra = [np.linalg.eigvalsh(matrix[np.ix_(labels == sign, labels == sign)]) for sign in (1, -1)]
    constant = free.terms.get((), 0.).real
    bounds = {}
    for total in range(1, len(charge), 2):
        c = total-int(hole.sum())
        if c % 4 == 1:
            bounds[c] = float(constant+spectra[0][:(total+1)//2].sum()+spectra[1][:total//2].sum())
    return bounds


def check_charge(h, sector):
    """A variational upper bound at K=1 excludes every competing C for all K >= 1."""
    h.check_sector(sector)
    bounds = free_energies(h)
    trial = solve(h, 1, sector, SolverOptions(method="dense"), observables=())
    upper = float(trial.energies[0])
    lower = min(e for c, e in bounds.items() if c != 1)
    if not lower > upper+1e-9:
        raise ValueError("C=1 has not been established for the full eta sector")
    return dict(other_charge_lower=lower, k1_upper=upper, margin=lower-upper)


def plan(config, profile, gamma):
    """Check all allocations and charge restrictions before running any large job."""
    sector = Sector(**config["sector"], eta_charge=1)
    models, checks, dimensions = {}, {}, {}
    for task in tasks(config, profile, gamma):
        n = task["levels"]
        if n not in models:
            h = reference_model(cosh_grid(n//2, **config["bath"]), gamma=gamma, **config["model"])
            if (len(h.spins) != 2*n+2 or not h.metadata["paired_mode_compression"]
                    or h.metadata["u"] < 0 or h.metadata["detuning"] or h.metadata["field"]):
                raise ValueError("the bound and mode order require the symmetric compressed junction")
            models[n] = h
            checks[str(n)] = dict(check_charge(h, sector), hamiltonian_sha256=h.fingerprint())
        if task["backend"] == "qp":
            k = task["cutoff"]
            info = preflight(models[n], k, sector, SolverOptions(**config["qp"]))
            if not info["real"] or info["method"] != "sparse-block":
                raise ValueError("the timing grid requires real sparse LOBPCG throughout")
            dimensions[f"{n}:{k}"] = info["dimension"]
    return dict(charge_checks=checks, dimensions=dimensions)


def measure(config, task):
    """Time fresh solver calls only. Retain the median duration and every elapsed time."""
    n = task["levels"]
    bath = cosh_grid(n//2, **config["bath"])
    h = reference_model(bath, gamma=task["gamma"], **config["model"])
    row = dict(task, bath_sha256=fingerprint(bath.record()), hamiltonian_sha256=h.fingerprint(),
               cleanup_bound=h.metadata["coefficient_cleanup_bound"])
    if task["backend"] == "qp":
        sector = Sector(**config["sector"], eta_charge=1)
        opts = SolverOptions(**config["qp"])
        times = []
        # Initialize library discovery outside short timings; no basis, matrix
        # or starting vector is shared between calls.
        from threadpoolctl import threadpool_limits
        with threadpool_limits(limits=opts.threads):
            while True:
                start = perf_counter()
                state = solve(h, task["cutoff"], sector, opts, observables=())
                times.append(perf_counter()-start)
                if len(times) == 1:
                    repeats = 5 if times[0] < .1 else 1
                    first = state.energies[0]
                if abs(state.energies[0]-first) > 1e-11 or state.metadata["block_warnings"]:
                    raise RuntimeError(f"unstable QP calculation: {state.metadata['block_warnings']}")
                if len(times) == repeats:
                    break
                del state
        meta = state.metadata
        row.update(dimension=state.basis.dimension, qp_weights=state.qp_weights[0],
                   nnz=meta["nnz"], iterations=meta["block_iterations"],
                   estimated_solver_bytes=meta["estimated_solver_bytes"], basis_bytes=meta["basis_bytes"],
                   seconds=float(np.median(times)), repetitions_seconds=times)
    else:
        from qdjj_solver.dmrg_solver import SolverOptions as DMRGOptions, solve as dmrg_solve
        sector = Sector(**config["sector"])
        opts = DMRGOptions(**config["dmrg"], mode_order=mode_order(n), chi_max=task["chi_max"])
        start = perf_counter()
        state = dmrg_solve(h, cutoff=None, sector=sector, options=opts)
        elapsed = perf_counter()-start
        root = state.metadata["roots"][0]
        row.update(seconds=elapsed, converged=state.metadata["finite_problem_converged"],
                   gram_error=state.metadata["gram_error"], sweeps=root["sweeps"],
                   chi_actual=root["chi_actual"], trials=root["seed_trials"],
                   sweep_converged=root["sweep_converged"], energy_stable=root["sweep_energy_converged"],
                   search_energy_shift=state.metadata["search_energy_shift"], norm_error=root["norm_error"],
                   last_truncation_error=root["sweep_statistics"]["max_trunc_err"][-1],
                   last_sweep_energies=root["sweep_statistics"]["E"][-3:],
                   residual_method=state.metadata["residual_method"])
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    row.update(energy=float(state.energies[0]), residual=float(state.residuals[0]),
               options=asdict(opts), sector=asdict(sector), last_timings=state.timings,
               worker_peak_bytes=peak if sys.platform == "darwin" else 1024*peak)
    return row
