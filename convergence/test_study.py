"""Small independent checks for the study; run with pytest convergence/test_study.py."""

import csv
import json
import os
from unittest.mock import Mock

import numpy as np
from numpy.testing import assert_allclose
import pytest

from qdjj_solver import DiscreteBath, Sector, cosh_grid, reference_model, solve
from qdjj_solver.common.io import fingerprint, json_value, numerical_environment, write_json
from qdjj_solver.qp_solver import ProjectedOperator, SolverOptions, solve as qp_solve
from . import references, run
from .report import (accuracy_points, analyze, arrays, components, cost_ratios, first_cutoffs, free_spectrum,
                     frontier, render, render_accuracy, render_cancellation, render_components, render_cost,
                     render_cutoffs, render_weights, report, table)
from .study import HERE, free_energies, measure, plan, tasks


@pytest.mark.parametrize("gamma", [.4, 1.6])
def test_full_odd_spectrum_and_temple_bound(gamma):
    bath = cosh_grid(1)
    phi = 3*np.pi/5
    free = reference_model(bath, u=0., gamma=gamma, phi=phi, symmetry=False, compress=False)
    odd = solve(free, sector=Sector(1, 1), options={"method": "dense", "eigenpairs": 2})
    higher = solve(free, sector=Sector(1, 3), options={"method": "dense"})
    bounds = free_spectrum(bath, gamma, phi)
    assert_allclose(bounds, [*odd.energies, *higher.energies], rtol=0, atol=2e-12)
    h = reference_model(bath, u=2., gamma=gamma, phi=phi, symmetry=False, compress=False)
    exact = solve(h, sector=Sector(1, 1), options={"method": "dense", "eigenpairs": 2})
    e0, e1 = exact.energies
    assert e0 < bounds[1] <= e1
    # Deliberately contaminate the ground state with an excited component.
    trial = exact.vectors @ np.sqrt([.99, .01])
    energy = .99*e0+.01*e1
    residual = np.linalg.norm(ProjectedOperator(h.operator, exact.basis).action(trial)-energy*trial)
    assert 0 < energy-e0 <= residual**2/(bounds[1]-energy)


@pytest.mark.parametrize("gamma", [.4, 1.6])
def test_charge_bound_against_dense_spectrum(gamma):
    bath = cosh_grid(2)
    free = reference_model(bath, u=0., gamma=gamma)
    interacting = reference_model(bath, u=2., gamma=gamma)
    energies = free_energies(interacting)
    assert set(energies) == {-3, 1, 5}
    for charge, bound in energies.items():
        sector = Sector(1, 1, 1, eta_charge=charge)
        exact = solve(free, sector=sector, options={"method": "dense"}).energies[0]
        assert_allclose(bound, exact, rtol=0, atol=2e-12)
        assert solve(interacting, sector=sector, options={"method": "dense"}).energies[0] >= bound-2e-12


@pytest.mark.parametrize("gamma", [.4, .8, 1.2, 1.6])
def test_high_cutoffs_against_unrestricted_arpack(gamma):
    h = reference_model(cosh_grid(4), gamma=gamma)
    for k in (3, 6, 9):
        full = solve(h, k, Sector(1, 1), {"method": "sparse"})
        restricted = solve(h, k, Sector(1, 1, 1, eta_charge=1), {"method": "sparse-block"})
        assert_allclose(restricted.energies, full.energies, rtol=0, atol=1e-11)
        assert_allclose(restricted.qp_weights, full.qp_weights, rtol=0, atol=1e-10)
        assert_allclose(abs(restricted.overlaps(full)), 1., rtol=0, atol=1e-11)


def test_process_tree_limit_stops_worker(monkeypatch):
    parent, worker, descendant, child, kill = (Mock() for _ in range(5))
    parent.children.return_value = [worker, descendant]
    parent.memory_info.return_value.rss = 10
    worker.memory_info.return_value.rss = run.RSS_STOP-12
    descendant.memory_info.return_value.rss = 2
    child.poll.return_value = None
    monkeypatch.setattr(run.psutil, "Process", lambda: parent)
    monkeypatch.setattr(run.subprocess, "Popen", Mock(return_value=child))
    monkeypatch.setattr(run.os, "killpg", kill)
    with pytest.raises(MemoryError, match="process tree"):
        run.run_worker({}, dict(implementation={}, input={}))
    parent.children.assert_called_once_with(recursive=True)
    kill.assert_called_once_with(child.pid, run.signal.SIGKILL)
    child.wait.assert_called_once()


def test_resume_requires_identical_inputs_and_intact_results(tmp_path):
    path = tmp_path/"progress.json"
    identity, rows = dict(gamma=.4), [dict(energy=-1.)]
    assert run.load(path, identity) == []
    saved = dict(identity=identity, rows=rows, sha256=fingerprint((identity, rows)))
    path.write_text(json.dumps(saved))
    assert run.load(path, identity) == rows
    with pytest.raises(ValueError, match="resume"):
        run.load(path, dict(gamma=.8))
    rows[0]["energy"] = -2.
    path.write_text(json.dumps(saved))
    with pytest.raises(ValueError, match="resume"):
        run.load(path, identity)


def test_additional_baths_resume_without_touching_original_grid(tmp_path, monkeypatch):
    source = HERE/"output/gamma0.4"
    original = json.loads((source/"measurements.json").read_text())
    added = json.loads((source/"bath_measurements.json").read_text())["rows"]
    identity = original["identity"]
    identity.update(implementation=run.implementation(), nice=os.nice(0), environment=numerical_environment())
    original["sha256"] = fingerprint((identity, original["rows"]))
    path = tmp_path/"runs/full/gamma0.4.json"
    write_json(path, original)
    before = path.read_bytes()
    monkeypatch.setattr(references, "HERE", tmp_path)
    for row in added:
        row["nice"] = identity["nice"]
    worker = Mock(side_effect=[added[0], InterruptedError()])
    monkeypatch.setattr(run, "run_worker", worker)
    args = identity["input"], "full", .4, 1, False
    with pytest.raises(InterruptedError):
        references.extend(*args)
    worker.side_effect = added[1:]
    references.extend(*args)
    assert worker.call_count == len(added)+1
    references.extend(*args)
    assert worker.call_count == len(added)+1
    saved = json.loads((path.parent/"bath"/path.name).read_text())
    assert saved["identity"]["base_sha256"] == original["sha256"] and saved["rows"] == added
    assert path.read_bytes() == before


def test_complete_and_masked_contour_plots(tmp_path):
    pytest.importorskip("matplotlib")
    summary = dict(gamma=.4, resolution=1e-10)
    values = np.array([[.2, .1, .05], [.001, .002, .003], [.0001, .0002, .0003]])
    render(tmp_path/"time", [6, 8, 10], [1, 2, 3], values, summary, False)
    assert "Outside grid" not in (tmp_path/"time.svg").read_text()
    values[-1] = [-1e-5, 0., np.nan]
    render(tmp_path/"error", [6, 8, 10], [1, 2, 3], values, summary, True)
    svg = (tmp_path/"error.svg").read_text()
    for label in ("Below reference", "Unresolved", "Outside grid"):
        assert label in svg


def test_components_need_the_matching_reference_grid():
    directory = HERE/"output/gamma0.4"
    data = json.loads((directory/"measurements.json").read_text())
    extra = json.loads((directory/"bath_measurements.json").read_text())
    qp, _, summary = analyze(data)
    with pytest.raises(ValueError, match="every QP bath"):
        components(qp, summary, *arrays(qp, summary)[:2])

    def checked():
        extra["sha256"] = fingerprint((extra["identity"], extra["rows"]))
        return analyze(data, extra)

    extra["sha256"] = "changed"
    with pytest.raises(ValueError, match="unverified"):
        analyze(data, extra)
    original = extra["identity"]["base_sha256"]
    extra["identity"]["base_sha256"] = "another run"
    with pytest.raises(ValueError, match="mismatched"):
        checked()
    extra["identity"]["base_sha256"] = original
    last = extra["rows"].pop()
    with pytest.raises(ValueError, match="incomplete"):
        checked()
    extra["rows"].append(last)
    last["sweep_converged"] = False
    with pytest.raises(ValueError, match="unconverged"):
        checked()
    last["sweep_converged"] = True
    valid_bath = last["bath_sha256"]
    last["bath_sha256"] = extra["rows"][0]["bath_sha256"]
    with pytest.raises(ValueError, match="inconsistent model"):
        checked()
    last["bath_sha256"] = valid_bath
    # A variational violation on a newly added bath must fail even when K-monotonicity holds.
    qp[8, 9]["energy"] -= 1e-8
    data["sha256"] = fingerprint((data["identity"], data["rows"]))
    with pytest.raises(ValueError, match="below same-bath"):
        checked()


@pytest.mark.parametrize("gamma", [.4, .8, 1.2, 1.6])
@pytest.mark.parametrize("n", [6, 8, pytest.param(10, marks=pytest.mark.slow)])
def test_same_bath_dmrg_against_untruncated_sparse_ed(n, gamma):
    # No eta parity or additive-charge selection and no QP cutoff.
    directory = HERE/"output"/f"gamma{gamma}"
    identity = json.loads((directory/"measurements.json").read_text())["identity"]
    bath = identity["baths"][str(n)]
    h = reference_model(DiscreteBath.from_record(bath), gamma=gamma, **identity["input"]["model"])
    # With both eta parities the N=10 spin sector has binom(22, 10) states.
    options = SolverOptions(method="sparse", seed=3901, threads=1, tolerance=1e-13,
                            max_memory_gib=2., max_dimension=646_646)
    exact = qp_solve(h, None, Sector(1, 1), options, observables=())
    added = json.loads((directory/"bath_measurements.json").read_text())
    rows = [r for r in added["rows"] if r["levels"] == n]
    assert [r["chi_max"] for r in rows] == [128, 192]
    for row in rows:
        assert row["bath_sha256"] == fingerprint(bath)
        assert_allclose(row["energy"], exact.energies[0], rtol=0, atol=1e-12)


def test_summary_uses_largest_complete_bath(tmp_path):
    pytest.importorskip("matplotlib")
    cases = []
    for gamma in (.4, .8, 1.2, 1.6):
        cases.append(dict(gamma=gamma, levels=[6, 8, 10], cutoffs=[1, 2, 3],
                          qp=np.array([[.2, .1, .05], [.01, .02, .03], [.001, -1e-14, np.nan]]),
                          bath=np.array([.001, -.0001, 0.]), qp_resolution=np.full(3, 1e-12), resolution=1e-10))
    render_components(tmp_path/"components", cases)
    svg = (tmp_path/"components.svg").read_text()
    for label in ("N=8", "Bath error range", "Bath discretization", "Positive", "Negative", "Unresolved"):
        assert label in svg


def check_bath_csv(directory):
    saved = json.loads((directory/"summary.json").read_text())
    with (directory/"bath_error.csv").open(newline="") as handle:
        assert [{k: float(v) for k, v in row.items()} for row in csv.DictReader(handle)] == saved["bath"]
    return saved


def archived_report(source, target):
    original = json.loads((source/"measurements.json").read_text())
    extra = json.loads((source/"bath_measurements.json").read_text())
    return report(original, extra, target, archive=True)


def test_report_from_archive_regenerates_only_derived_files(tmp_path):
    pytest.importorskip("matplotlib")
    source = HERE/"output/gamma0.4"
    case = archived_report(source, tmp_path)
    assert not list(tmp_path.glob("*measurements.json"))
    assert case["levels"] == list(range(6, 33, 2)) and case["qp"].shape == (9, 14)
    check_bath_csv(tmp_path)
    for path in [*source.glob("*.md"), source/"error.csv", source/"time.csv", source/"qp_error.csv"]:
        assert (tmp_path/path.name).read_text() == path.read_text()


@pytest.fixture(scope="module")
def archived_cases(tmp_path_factory):
    pytest.importorskip("matplotlib")
    target = tmp_path_factory.mktemp("reports")
    return [archived_report(source, target/source.name) for source in sorted((HERE/"output").glob("gamma*"))]


def test_cost_crossover_uses_matched_wall_times(tmp_path, archived_cases):
    cases = archived_cases
    qp, higher_bond = cost_ratios(cases)
    assert qp.shape == (4, 9, 14) and higher_bond.shape == (4, 14)
    for i, case in enumerate(cases):
        source = HERE/"output"/f"gamma{case['gamma']}"
        times = np.genfromtxt(source/"time.csv", delimiter=",", skip_header=1)[:, 1:]
        ladder = json.loads((source/"summary.json").read_text())["dmrg_ladder"]
        for j, n in enumerate(case["levels"]):
            dmrg = {r["chi_max"]: r["seconds"] for r in ladder if r["levels"] == n}
            assert_allclose(qp[i, :, j], times[:, j]/dmrg[128], rtol=0, atol=0, equal_nan=True)
            assert higher_bond[i, j] == dmrg[192]/dmrg[128]
    # Check the reported crossings using medians of paired ratios, including masked cells.
    levels = np.array(cases[0]["levels"])
    medians = np.median(qp, axis=0)
    assert [levels[row >= 1].tolist() for row in medians[5:]] == [[], [26], [20], [18]]
    assert np.nanmax(qp/higher_bond[:, None, :]) < 1
    assert np.nanmax(qp[:, :5]) < .08 and np.nanmax(qp[:, :, levels < 14]) < .08
    # Verify where the measured cutoffs bring the QP error below a resolved bath error.
    bath = np.abs([c["bath"] for c in cases])
    below = np.abs([c["qp"] for c in cases]) < bath[:, None, :]
    assert np.all(below[:, 6, levels <= 20]) and np.all(qp[:, 6, levels <= 20] < 1/3)
    finer = (levels > 20) & (bath > 1e-10)
    assert finer.sum() == 13 and below.any(axis=1)[finer].sum() == 3
    render_cost(tmp_path/"cost_crossover", cases)
    svg = (tmp_path/"cost_crossover.svg").read_text()
    for label in ("Wall time relative to DMRG", "128", "192", "K=6", "K=7", "K=8", "K=9"):
        assert label in svg


def test_frontier_handles_ties_and_missing_points():
    times = np.array([[2., 1., 3., np.nan], [2., 4., 5., 6.]])
    errors = np.array([[.4, .5, .3, .01], [.3, .4, .2, np.nan]])
    t, e = frontier(times, errors)
    assert_allclose(t, [1., 2., 5.], rtol=0, atol=0)
    assert_allclose(e, [.5, .3, .2], rtol=0, atol=0)


def test_accuracy_at_fixed_time_budget(tmp_path, archived_cases):
    (t, error), (td, ed) = accuracy_points(archived_cases)
    assert np.isfinite(error).sum() == np.isfinite(t).sum() == 110
    levels, cutoffs = archived_cases[0]["levels"], archived_cases[0]["cutoffs"]
    # Compute each sum per hybridization from the signed components. The largest
    # bath error need not occur at the largest QP or bond error.
    bath = np.array([c["bath"] for c in archived_cases])
    q = np.stack([c["qp"] for c in archived_cases])
    for j, n in enumerate(levels):
        assert td[j] == max(c["dmrg_times"][n, 128] for c in archived_cases)
        assert ed[j] == max(c["bond_step"][j]+abs(c["bath"][j]) for c in archived_cases)
        for i in range(len(cutoffs)):
            if np.isfinite(t[i, j]):
                assert t[i, j] == max(c["times"][i, j] for c in archived_cases)
                assert error[i, j] == max(abs(c["qp"][i, j])+abs(c["bath"][j]) for c in archived_cases)
    for target, k, n in ((1e-6, 7, 18), (1e-7, 7, 22)):
        i, j = np.unravel_index(np.argmin(np.where(error <= target, t, np.inf)), t.shape)
        assert (cutoffs[i], levels[j]) == (k, n)
    assert np.nanmin(error) > 1e-8
    assert levels[np.argmin(np.where(ed <= 1e-8, td, np.inf))] == 22
    assert np.asarray(levels)[ed <= 1e-10].tolist() == [30, 32]
    # Cancellation would make (7,20) appear to meet the 1e-7 target.
    i, j = cutoffs.index(7), levels.index(20)
    assert max(abs(q[:, i, j]+bath[:, j])) < 1e-7 < error[i, j]
    render_accuracy(tmp_path/"accuracy_time", archived_cases)
    svg = (tmp_path/"accuracy_time.svg").read_text()
    for label in ("(7,18)", "6.8 s", "(7,22)", "38.3 s", "N=22", "58.9 s", "N=30,32"):
        assert label in svg


def test_first_cutoffs_require_strict_inequality_and_resolved_bath():
    case = dict(cutoffs=[3, 4], qp=np.array([[.1, .2, .5, .01], [.02, .1, np.nan, 0.]]),
                bath=np.array([-.1, .1, -.2, -.01]), resolution=.01)
    assert_allclose(first_cutoffs(case), [4, 0, 0, np.nan], rtol=0, atol=0, equal_nan=True)


def test_cutoff_map_and_unresolved_baths(tmp_path, archived_cases):
    grid = np.stack([first_cutoffs(c) for c in archived_cases])
    assert grid.shape == (4, 14)
    assert np.isnan(grid).sum() == 11 and (grid == 0).sum() == 10
    for c, row in zip(archived_cases, grid, strict=True):
        for j, b in enumerate(c["bath"]):
            if abs(b) <= c["resolution"]:
                assert np.isnan(row[j])
            else:
                below = [k for k, q in zip(c["cutoffs"], c["qp"][:, j], strict=True) if abs(q) < abs(b)]
                assert row[j] == min(below, default=0)
    render_cutoffs(tmp_path/"cutoff_map", archived_cases)
    svg = (tmp_path/"cutoff_map.svg").read_text()
    assert "No measured cutoff suffices" in svg and "Bath error unresolved" in svg


def test_cancellation_at_successive_cutoffs(tmp_path, archived_cases):
    c = archived_cases[0]
    assert c["gamma"] == .4
    j = c["levels"].index(16)
    b = c["bath"][j]
    q5, q6 = (c["qp"][c["cutoffs"].index(k), j] for k in (5, 6))
    assert b < -1e-7 < q5+b < 0 < q6 < 1e-7 < q5
    assert round(q5/q6) == 127 and round((q6+b)/(q5+b)) == 15
    render_cancellation(tmp_path/"cancellation", c)
    svg = (tmp_path/"cancellation.svg").read_text()
    for v in (b, q5, q5+b, q6, q6+b):
        assert f"{v*1e7:+.4f}".replace("-", "−") in svg


def test_bath_qp_distribution_at_one_fixed_cutoff(tmp_path, archived_cases):
    tails = []
    for c in archived_cases:
        weights = c["weights"][18, 9]
        assert len(weights) == 10 and min(weights) > 0
        assert_allclose(sum(weights), 1., atol=1e-9, rtol=0)
        tails.append(sum(weights[7:]))
    assert np.all(np.diff(tails) > 0)
    assert round(tails[-1]/tails[0], -2) == 3500
    render_weights(tmp_path/"qp_weights", archived_cases)
    svg = (tmp_path/"qp_weights.svg").read_text()
    for label in ("Probability", "N=18", "K=9", "Excluded at $K=6$"):
        assert label in svg


@pytest.mark.parametrize("gamma", [.4, .8, 1.2, 1.6])
def test_archived_grid_and_tables(gamma):
    directory = HERE/"output"/f"gamma{gamma}"
    data = json.loads((directory/"measurements.json").read_text())
    assert data["identity"]["input"] == json.loads((HERE/"input.json").read_text())
    assert "environment" not in data["identity"]
    assert data["identity"]["versions"]["qdjj-solver"] == data["identity"]["implementation"]["solver"]["version"]
    qp, dmrg, summary = analyze(data)
    assert summary["gamma"] == gamma and len(qp) == 110 and len(dmrg) == 6
    extra = json.loads((directory/"bath_measurements.json").read_text())
    qp, dmrg, summary = analyze(data, extra)
    assert len(dmrg) == 30
    assert set(dmrg) == {(n, b) for n in [*range(6, 33, 2), 40] for b in (128, 192)}
    assert summary["reference"] == dmrg[40, 192]["energy"]
    assert summary["resolution"] == 1e-10
    assert all(r["energy"] <= qp[n, k-1]["energy"] for (n, k), r in qp.items() if k > 1)
    levels, cutoffs, errors, times = arrays(qp, summary)
    truncation, bath, local = components(qp, summary, levels, cutoffs)
    assert_allclose(truncation+bath, errors, rtol=0, atol=1e-15, equal_nan=True)
    assert np.array_equal(np.isnan(truncation), np.isnan(errors))
    assert not (truncation < -local).any()
    assert not (np.diff(truncation, axis=0) > 0).any()
    below = errors < -summary["resolution"]
    assert np.all((bath < -abs(truncation))[below])
    for j, n in enumerate(levels):
        ref = dmrg[n, 192]
        assert bath[j] == ref["energy"]-summary["reference"]
        for i, k in enumerate(cutoffs):
            if (n, k) in qp:
                row = qp[n, k]
                assert row["hamiltonian_sha256"] == ref["hamiltonian_sha256"]
                assert truncation[i, j] == row["energy"]-ref["energy"]
    if gamma == .4:
        # A negative total discrepancy can coexist with a resolved positive truncation error.
        assert errors[3, 1] < 0 and bath[1] < 0 and truncation[3, 1] > local[1]
    saved = check_bath_csv(directory)
    markdown = (directory/"bath_error.md").read_text()
    lines = [line for line in markdown.splitlines() if line.startswith("|")]
    assert "\n".join(lines) in (directory/"README.md").read_text()
    for n, r, line in zip(levels, saved["bath"], lines[2:], strict=True):
        assert r["N"] == n and r["chi_max"] == 192
        assert r["energy"] == dmrg[n, 192]["energy"] and r["bath_error"] == r["energy"]-summary["reference"]
        assert r["bond_step"] == abs(dmrg[n, 128]["energy"]-dmrg[n, 192]["energy"])
        assert r["seed_spread"] == max(np.ptp([t["energy"] for t in dmrg[n, b]["trials"]]) for b in (128, 192))
        # LAPACK roundoff in the vacuum subtraction can change the last digits of beta.
        # Check beta within the spectral guard and the stored Temple estimate exactly.
        beta = saved["free_bounds"][str(n)]["lower"]
        assert abs(beta-summary["free_bounds"][n]["lower"]) < 1e-9
        assert r["temple"] == dmrg[n, 192]["residual"]**2/(beta-r["energy"])
        assert r["qp_resolution"] == max(1e-12, 4*(r["bond_step"]+r["seed_spread"]+r["temple"]))
        assert 0 < r["temple"] <= r["qp_resolution"] <= summary["resolution"]
        cells = line.strip("| ").split(" | ")
        assert cells[:3] == [str(n), "192", f"{r['energy']:.14f}"]
        assert cells[3] == f"{r['bath_error']:+.2e}" + ("†" if abs(r["bath_error"]) <= 1e-10 else "")
        assert cells[4:] == [f"{r[key]:.2e}" for key in ("bond_step", "seed_spread", "temple", "qp_resolution")]
    assert saved["unresolved_qp"] == np.sum(abs(truncation) <= local)
    assert saved["unresolved_bath"] == np.sum(abs(bath) <= summary["resolution"])
    for name, values in (("error", errors), ("time", times), ("qp_error", truncation)):
        path = directory/f"{name}.csv"
        assert path.read_text().splitlines()[0].split(",") == ["K/N", *map(str, levels)]
        table_values = np.genfromtxt(path, delimiter=",", skip_header=1)
        assert_allclose(table_values[:, 0], cutoffs, rtol=0, atol=0)
        assert_allclose(table_values[:, 1:], values, rtol=0, atol=0, equal_nan=True)
        markdown = path.with_suffix(".md").read_text()
        rows = [line for line in markdown.splitlines() if line.startswith("|")]
        assert "\n".join(rows) in (directory/"README.md").read_text()
        assert rows[0].strip("| ").split(" | ")[1:] == list(map(str, levels))
        for line, k, row in zip(rows[2:], cutoffs, values, strict=True):
            cells = line.strip("| ").split(" | ")
            assert cells[0] == str(k)
            for j, (cell, value) in enumerate(zip(cells[1:], row, strict=True)):
                if np.isnan(value):
                    assert cell == "—"
                elif name == "error":
                    assert cell == f"{value:+.2e}" + ("†" if abs(value) <= summary["resolution"] else "")
                elif name == "qp_error":
                    assert cell == f"{value:+.2e}" + ("†" if abs(value) <= local[j] else "")
                else:
                    assert cell == f"{value:.3g}"
    if gamma == .4:
        paper = HERE.parent/"docs/benchmarks/qp_convergence/measurements.json"
        for row in json.loads(paper.read_text()):
            if row["backend"] == "qp":
                actual = qp[row["levels"], row["cutoff"]]["energy"]
                assert_allclose(actual, row["values"]["energy"], rtol=0, atol=1e-12)


def test_reference_and_masks(tmp_path):
    pytest.importorskip("tenpy")
    config = json.loads((HERE/"input.json").read_text())
    gamma = .4
    checks = plan(config, "quick", gamma)
    assert [(t["levels"], t["chi_max"]) for t in references.extra_tasks(config, "quick", gamma)] == [
        (8, 128), (8, 192), (10, 128), (10, 192)]
    identity = dict(input=config, profile="quick", gamma=gamma, checks=checks,
                    baths={n: cosh_grid(int(n)//2).record() for n in checks["charge_checks"]},
                    rss_stop_bytes=26_000_000_000)
    rows = [json_value(dict(measure(config, task), nice=15, sampled_tree_peak_bytes=1))
            for task in tasks(config, "quick", gamma)]

    def checked():
        return analyze(dict(identity=identity, rows=rows, sha256=fingerprint((identity, rows))))

    qp, dmrg, summary = checked()
    assert summary["reference"] == dmrg[6, 48]["energy"]
    assert summary["resolution"] >= 4*abs(dmrg[6, 48]["energy"]-dmrg[4, 48]["energy"])
    assert 0 < summary["finite_step"] < 1e-14
    n, k, errors, times = arrays(qp, summary)
    assert n == [6, 8, 10] and k == [1, 2, 3]
    assert np.isnan(errors[-1, -1]) and np.isnan(times[-1, -1])
    assert errors[2, 1] == qp[8, 3]["energy"]-summary["reference"] < 0
    assert times[0, 0] == np.median(qp[6, 1]["repetitions_seconds"])
    for data in (times, errors):
        table(tmp_path/"table.csv", n, k, data)
        exported = np.genfromtxt(tmp_path/"table.csv", delimiter=",", skip_header=1)
        assert_allclose(exported[:, 0], k, rtol=0, atol=0)
        assert_allclose(exported[:, 1:], data, rtol=0, atol=0, equal_nan=True)
    rows[0]["converged"] = False
    with pytest.raises(ValueError, match="DMRG"):
        checked()
    rows[0]["converged"] = True
    shift = rows[0]["search_energy_shift"]
    rows[0]["search_energy_shift"] = shift+.1
    with pytest.raises(ValueError, match="DMRG"):
        checked()
    rows[0]["search_energy_shift"] = shift
    rows[-1]["energy"] = 0.
    with pytest.raises(ValueError, match="separate"):
        checked()
    rows[-1]["energy"] = qp[8, 2]["energy"]+1e-4
    with pytest.raises(ValueError, match="increases"):
        checked()
    rows.pop()
    with pytest.raises(ValueError, match="incomplete"):
        checked()
