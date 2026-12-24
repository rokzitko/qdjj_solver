"""Small independent checks for the study; run with pytest convergence/test_study.py."""

import json
from unittest.mock import Mock

import numpy as np
from numpy.testing import assert_allclose
import pytest

from qdjj_solver import Sector, cosh_grid, reference_model, solve
from qdjj_solver.common.io import fingerprint, json_value
from qdjj_solver.qp_solver import ProjectedOperator
from . import run
from .report import analyze, arrays, free_spectrum, render, table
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


@pytest.mark.parametrize("gamma", [.4, .8, 1.2, 1.6])
def test_archived_grid_and_tables(gamma):
    directory = HERE/"output"/f"gamma{gamma}"
    data = json.loads((directory/"measurements.json").read_text())
    assert data["identity"]["input"] == json.loads((HERE/"input.json").read_text())
    assert "environment" not in data["identity"]
    assert data["identity"]["versions"]["qdjj-solver"] == data["identity"]["implementation"]["solver"]["version"]
    qp, dmrg, summary = analyze(data)
    assert summary["gamma"] == gamma and len(qp) == 110 and len(dmrg) == 6
    assert summary["reference"] == dmrg[40, 192]["energy"]
    assert summary["resolution"] == 1e-10
    assert all(r["energy"] <= qp[n, k-1]["energy"] for (n, k), r in qp.items() if k > 1)
    levels, cutoffs, errors, times = arrays(qp, summary)
    for name, values in (("error", errors), ("time", times)):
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
            for cell, value in zip(cells[1:], row, strict=True):
                if np.isnan(value):
                    assert cell == "—"
                elif name == "error":
                    assert cell == f"{value:+.2e}" + ("†" if abs(value) <= summary["resolution"] else "")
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
