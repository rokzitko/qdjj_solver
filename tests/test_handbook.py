"""Reference contracts, executable handbook assets and publication-specific behaviour."""

import ast
import importlib.util
import inspect
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tomllib

import numpy as np
import pytest

pytest.importorskip("markdown_it")
pytestmark = pytest.mark.docs
ROOT = Path(__file__).resolve().parents[1]


def tool(name):
    spec = importlib.util.spec_from_file_location(name, ROOT/"tools"/f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def run_script(path, *args, cwd):
    environment = dict(os.environ)
    environment.update({key: "1" for key in tool("run_doc_examples").THREADS})
    return subprocess.run([sys.executable, "-B", str(path), *map(str, args)], cwd=cwd,
                          env=environment, capture_output=True, text=True, check=True, timeout=120)


def test_shared_reference_input_preserves_reviewed_model():
    from qdjj_solver import cosh_grid, reference_model
    from qdjj_solver.common.io import model_from_config
    config = json.loads((ROOT/"examples/01_subgap_states/input/reference.json").read_text())
    expected = reference_model(cosh_grid(pairs=4, delta=1., bandwidth=10.), u=1., gamma=.5,
                               phi=.8, detuning=.2, field=0., symmetry=False, compress=False)
    assert model_from_config(config).fingerprint() == expected.fingerprint()
    # Check the data used to typeset the figures, independently of the current figure scripts.
    for name in ("static", "gate", "phase"):
        data = json.loads((ROOT/f"docs/manual/data/{name}.json").read_text())
        assert data["bath"] | {"kind": "cosh-grid"} == config["bath"]
        assert data["parameters"] | {"kind": "reference"} == config["model"]
        if name == "static":
            assert data["cutoff"] == config["cutoff"]


def test_physics_manual_sector_dimensions():
    from qdjj_solver import Sector, cosh_grid, reference_model
    from qdjj_solver.qp_solver import dimension
    chapter = (ROOT/"docs/manual/chapters/03_static_methods.tex").read_text()
    table = chapter.split(r"\label{tab:dimensions}")[1].split(r"\end{tabular}")[0]
    rows = re.findall(r"^(\d+) & (.+?) \\\\", table.replace(r"\,", ""), re.M)
    assert [int(pairs) for pairs, _ in rows] == [2, 4, 8, 16]
    for pairs, data in rows:
        h = reference_model(cosh_grid(int(pairs)), compress=False)
        counts = [dimension(h.nimp, h.spins, q, sector, h.eta_labels)
                  for q in (2, 3, 4) for sector in (Sector(0, 0), Sector(1, 1))]
        assert [int(n) for n in re.findall(r"\d+", data)] == [h.bath_modes, *counts]
    compressed = reference_model(cosh_grid(8))
    assert compressed.bath_modes == 32
    assert dimension(compressed.nimp, compressed.spins, 2, Sector(1, 1), compressed.eta_labels) == 409


def test_first_saved_state_from_cli(tmp_path, monkeypatch):
    source = ROOT/"examples/00_first_calculation/input/qp.json"
    monkeypatch.chdir(tmp_path)
    subprocess.run([sys.executable, "-B", "-m", "qdjj_solver.cli", "solve", str(source),
                    "--output", "results/first.json", "--save-states"], check=True, timeout=60)
    first = run_output_excerpt("results/first.json", "docs/getting_started.md")["first"]
    assert first.metadata["dimension"] == 31
    assert abs(first.energies[0] + .2950595967187083) < 1e-10


def test_portable_static_workflow_and_cli(tmp_path, monkeypatch):
    from qdjj_solver import load_result
    source = tmp_path/"handbook"
    source.mkdir()
    shutil.copy(ROOT/"examples/handbook/static.py", source/"static.py")
    inputs = tmp_path/"01_subgap_states/input"
    inputs.mkdir(parents=True)
    shutil.copy(ROOT/"examples/01_subgap_states/input/reference.json", inputs/"reference.json")
    output = tmp_path/"results"
    run_script(source/"static.py", "--output", output, cwd=tmp_path)
    result = json.loads((output/"summary.json").read_text())["values"]
    expected = json.loads((ROOT/"examples/handbook/reference.json").read_text())["values"]
    for name, entry in expected.items():
        assert abs(result[name]-entry["value"]) <= entry["atol"], name
    subprocess.run([sys.executable, "-B", "-m", "qdjj_solver.cli", "solve", str(inputs/"reference.json"),
                    "--output", str(output/"cli.json"), "--save-states"], cwd=tmp_path,
                   check=True, capture_output=True, timeout=60)
    np.testing.assert_allclose(load_result(output/"cli.json").energies,
                               load_result(output/"even.json").energies, atol=1e-10)
    moved = tmp_path/"moved/runs/handbook/static"
    moved.mkdir(parents=True)
    scalar = json.loads((output/"even.json").read_text())
    for name in ("even.json", scalar["state_artifact"]["file"]):
        shutil.copy(output/name, moved/name)
    restored = load_result(moved/"even.json")
    assert restored.matrix_elements("charge").shape == (2, 2)
    monkeypatch.chdir(tmp_path/"moved")
    session = run_output_excerpt("runs/handbook/static/even.json")
    np.testing.assert_allclose(session["charge"], restored.matrix_elements("charge"), atol=1e-13)
    assert abs(abs(session["charge"][1, 0])**2 - .3731953) < 5e-8


def run_output_excerpt(marker, page="docs/workflows.md", session=None):
    """Run a visible block that needs files from the checkout or a preceding command."""
    blocks = tool("run_doc_examples").code_blocks(page)
    (code,) = (text for kind, text, _ in blocks if kind == "skip" and marker in text)
    if session is None:
        session = {}
    exec(code, session)
    return session


@pytest.fixture
def phase_scan():
    spec = importlib.util.spec_from_file_location("handbook_scan", ROOT/"examples/handbook/scan.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_handbook_junction_examples_from_source_root(tmp_path, monkeypatch, phase_scan):
    monkeypatch.chdir(tmp_path)
    source = Path("examples/01_subgap_states/input/reference.json")
    source.parent.mkdir(parents=True)
    shutil.copy(phase_scan.INPUT, source)
    page = "docs/static_calculations.md"
    static = run_output_excerpt("python-static", page)
    assert abs(static["signed_gap"] - .09578810633) < 1e-9
    assert abs(static["current"] - .05034773273) < 1e-9
    assert static["even"].basis.dimension == 546

    run_output_excerpt("python-scan")
    folder = Path("runs/handbook/scan")
    shutil.copytree("runs/handbook/python-scan", folder)
    session = run_output_excerpt("brackets =")
    run_output_excerpt("crossings =", session=session)
    np.testing.assert_allclose(session["crossings"], [1.842596501], rtol=0, atol=1e-8)
    table = session["scan"]
    table["points"].pop()
    (folder/"scan.json").write_text(json.dumps(table))
    with pytest.raises(ValueError, match="failed or missing points"):
        run_output_excerpt("brackets =")

    run_output_excerpt("gate.json", page)
    gate = json.loads(Path("runs/handbook/gate.json").read_text())
    assert source.read_bytes() == phase_scan.INPUT.read_bytes()
    run_script(ROOT/"examples/handbook/static.py", "--input", "runs/handbook/gate.json",
               "--output", "runs/handbook/gate", cwd=tmp_path)
    values = json.loads(Path("runs/handbook/gate/summary.json").read_text())["values"]
    assert abs(values["signed_gap"] - .01545626746) < 1e-9  # meV
    assert abs(values["current"] - .01073553913) < 1e-9  # meV per radian
    phase_scan.compute(gate, folder, 9)
    session = run_output_excerpt("brackets =")
    run_output_excerpt("crossings =", session=session)
    np.testing.assert_allclose(session["crossings"], [1.630691489], rtol=0, atol=1e-8)


@pytest.mark.parametrize("changes", [{"field": .4}, {"rho_ws": .1}])
def test_scan_rejects_split_doublets(phase_scan, tmp_path, changes):
    config = json.loads(phase_scan.INPUT.read_text())
    config["model"].update(changes)
    with pytest.raises(ValueError, match="field=0 and rho_ws=0"):
        phase_scan.compute(config, tmp_path, 3)
    assert not (tmp_path/"scan.json").exists()


def test_scan_records_model_errors(phase_scan, tmp_path):
    config = json.loads(phase_scan.INPUT.read_text())
    config["bath"]["delta"] = -1.
    with pytest.raises(RuntimeError, match="failed points"):
        phase_scan.compute(config, tmp_path, 2)
    rows = json.loads((tmp_path/"scan.json").read_text())["points"]
    assert len(rows) == 2 and all(r["status"] == "failed" and r["error"] for r in rows)


def test_scan_uses_input_gap_and_solver(phase_scan, tmp_path, monkeypatch):
    pytest.importorskip("matplotlib")
    from matplotlib.axes import Axes
    config = json.loads(phase_scan.INPUT.read_text())
    config["bath"].update(pairs=1, delta=2.)
    config["solver"].update(eigenpairs=1, method="dense")
    phase_scan.compute(config, tmp_path, 3)
    even = json.loads((tmp_path/"001-even.json").read_text())
    assert even["calculation"]["options"]["method"] == "dense" and len(even["energies"]) == 1
    series = []
    plot = Axes.plot
    def capture(axis, x, y, *args, **kwargs):
        series.append(y)
        return plot(axis, x, y, *args, **kwargs)
    monkeypatch.setattr(Axes, "plot", capture)
    phase_scan.plot(tmp_path)
    point = json.loads((tmp_path/"scan.json").read_text())["points"][1]
    expected = [point["doublet"] - point["singlet"], point["current_singlet"], point["current_doublet"]]
    np.testing.assert_allclose([values[1] for values in series], np.array(expected)/2, rtol=0, atol=1e-14)


def test_scan_analysis_does_not_resolve_states(tmp_path, monkeypatch, phase_scan):
    pytest.importorskip("matplotlib")
    output = tmp_path/"runs/handbook/scan"
    run_script(ROOT/"examples/handbook/scan.py", "--points", 3, "--output", output, cwd=tmp_path)
    assert len(json.loads((output/"000-even.json").read_text())["energies"]) == 2
    def forbidden(*args, **kwargs):
        raise AssertionError("analysis must not invoke a solver")
    monkeypatch.setattr(phase_scan, "solve", forbidden)
    phase_scan.plot(output)
    record = json.loads((output/"scan.json").read_text())
    assert len(record["points"]) == 3
    assert all(row["status"] == "ok" for row in record["points"])
    assert record["points"][0]["doublet"] > record["points"][0]["singlet"]
    assert record["points"][-1]["doublet"] < record["points"][-1]["singlet"]
    monkeypatch.chdir(tmp_path)
    session = run_output_excerpt("000-even.json")
    assert session["record"]["energies"][0] == record["points"][0]["singlet"]


def test_matched_general_model(tmp_path):
    from qdjj_solver import load_result
    for name in ("custom.py", "custom.json"):
        shutil.copy(ROOT/"examples/handbook"/name, tmp_path/name)
    run_script(tmp_path/"custom.py", "--output", tmp_path/"python.json", cwd=tmp_path)
    subprocess.run([sys.executable, "-B", "-m", "qdjj_solver.cli", "solve", str(tmp_path/"custom.json"),
                    "--output", str(tmp_path/"cli.json"), "--save-states"], check=True, cwd=tmp_path,
                   capture_output=True, timeout=60)
    np.testing.assert_allclose(load_result(tmp_path/"python.json").energies,
                               load_result(tmp_path/"cli.json").energies, atol=1e-12)


def test_parameter_inventory_rejects_omission(tmp_path, monkeypatch):
    generator = tool("gen_docs")
    (tmp_path/"docs").mkdir()
    text = (ROOT/"docs/parameters.toml").read_text()
    text = text.replace('pairs = "Positive integer number', 'missing_pairs = "Positive integer number', 1)
    (tmp_path/"docs/parameters.toml").write_text(text)
    monkeypatch.setattr(generator, "ROOT", tmp_path)
    with pytest.raises(ValueError, match="missing=.*pairs"):
        generator.parameter_entries()


def test_constructor_inventory_covers_public_builders():
    import qdjj_solver as api
    from qdjj_solver import qp_solver
    from qdjj_solver.common import baths, models
    # Also catch an omitted constructor: per-signature checks see only listed names.
    expected = {f"qdjj_solver.{name}" for name in api.__all__
                if inspect.isfunction(obj := getattr(api, name)) and obj.__module__ in (baths.__name__, models.__name__)
                and name != "retarded_hybridization_g"}
    expected.update(f"qdjj_solver.qp_solver.{name}" for name in qp_solver.__all__ if name.endswith("_factory"))
    for cls in (api.Impurity, api.ParameterDrive, api.PeriodicHamiltonian):
        expected.update(f"qdjj_solver.{cls.__name__}.{name}" for name, value in vars(cls).items()
                        if isinstance(value, classmethod) and not name.startswith("_") and name != "from_record")
    expected.add("qdjj_solver.PeriodicHamiltonian.van_vleck")
    assert sorted(e["name"] for e in tool("gen_docs").parameter_entries()) == sorted(expected)


def test_factory_docs_mark_variadic_keywords():
    page = tool("gen_docs").models_page()
    for name in ("model", "base"):
        description = page.split(f"### `**{name}`\n\n")[1].split("\n\n")[0]
        assert "reference_model" in description and "required" not in description


def test_format_inventory_matches_envelopes(tmp_path):
    from qdjj_solver import Hamiltonian, Sector, cosh_grid, make_model, reference_model, save_result, solve
    formats = tomllib.loads((ROOT/"docs/formats.toml").read_text())
    inputs = {e["title"]: e["fields"] for e in formats["configuration"]}
    records = {e["title"]: set(e["fields"]) for e in formats["record"]}
    source = ast.parse((ROOT/"src/qdjj_solver/common/io.py").read_text())
    validate = next(node for node in source.body if isinstance(node, ast.FunctionDef) and node.name == "validate_config")
    allowed = next(node.value for node in validate.body if isinstance(node, ast.Assign)
                   and isinstance(node.targets[0], ast.Name) and node.targets[0].id == "allowed")
    assert set(inputs["Calculation envelope"]) == ast.literal_eval(allowed) | {"backend"}
    reference = inputs["Reference model"]["parameters"].split(";")[0].split(", ")
    assert set(reference) == set(inspect.signature(reference_model).parameters) - {"bath"}
    assert set(inputs["Multi-orbital models"]) == (
        set(inspect.signature(make_model).parameters) - {"baths"} | {"kind", "reservoirs"})
    assert set(inputs["Direct Hamiltonians"]) == set(inspect.signature(Hamiltonian).parameters)
    bath = next(node for node in source.body if isinstance(node, ast.FunctionDef) and node.name == "bath_from_config")
    kinds = {node.comparators[0].value for node in ast.walk(bath) if isinstance(node, ast.Compare)
             and isinstance(node.left, ast.Name) and node.left.id == "kind"}
    assert set(inputs["Reservoir objects"]) == kinds | {"kind", "metadata"}
    h = reference_model(cosh_grid(1, bandwidth=5.), compress=False)
    state = solve(h, cutoff=2, sector=Sector(1, 1))
    save_result(state, tmp_path/"state.json", save_states=True)
    record = json.loads((tmp_path/"state.json").read_text())
    assert set(record) == records["Common scalar result envelope"]
    assert set(record["calculation"]) - set(h.metadata) == records["QP calculation metadata"]
    assert set(record["state_artifact"]) == records["Companion wavefunctions"] - {"NPZ", "HDF5", "validation", "legacy-QP"}


def test_dmrg_record_inventory_and_forbidden_transition(tmp_path):
    pytest.importorskip("tenpy")
    from qdjj_solver import Hamiltonian, Sector, cosh_grid, number, reference_model, save_result, solve
    formats = tomllib.loads((ROOT/"docs/formats.toml").read_text())
    records = {e["title"]: set(e["fields"]) for e in formats["record"]}
    h = reference_model(cosh_grid(1, bandwidth=5.), compress=False)
    state = solve(h, sector=Sector(1, 1), backend="dmrg")
    save_result(state, tmp_path/"state.json", save_states=True)
    record = json.loads((tmp_path/"state.json").read_text())
    assert set(record) == records["Common scalar result envelope"] - {"qp_weights", "state_amplitudes"}
    assert set(record["calculation"]) == records["DMRG calculation metadata"]
    root = record["calculation"]["roots"][0]
    dot = Hamiltonian(number(0) + number(1), 2, (1, -1))
    exact = solve(dot, sector=Sector(1, 1), backend="dmrg").metadata["roots"][0]
    assert set(root) | set(exact) == records["DMRG root and trial diagnostics"]
    assert exact["method"] == "single-site-exact" and exact["seed_trials"] == []
    assert set(root["seed_trials"][0]) == {"energy", "sweep_converged", "lower_root_overlap", "seed"}
    operator = h.probe("d_up")
    np.testing.assert_allclose(state.matrix_elements(operator), 0., atol=1e-14)
    with pytest.raises(ValueError, match="no term"):
        solve(h, cutoff=2, sector=Sector(1, 1)).matrix_elements(operator)


def test_handbook_selection_is_explicit():
    pages = tool("run_doc_examples").handbook_pages()
    assert len(pages) == len(set(pages))
    assert "docs/getting_started.md" in pages and "docs/reference/api.md" in pages
    assert not any(page.startswith(("applications/", "large_Gamma/", "NRG_comparisons/")) for page in pages)
    assert "docs/bath_representations.md" not in pages  # complete research report remains linked
    for page in pages:
        assert (ROOT/page).is_file()


def test_generated_listing_is_executed_in_document_order():
    listings = tool("run_manual_listings").listings()
    assert listings[0][0].name == "practical_code.tex"
    assert "reference_model" in listings[0][2]
    assert any("save_result(even" in code for _, _, code in listings)


def test_manual_listings_require_visible_setup(tmp_path):
    runner = tool("run_manual_listings")
    (tmp_path/"manual.tex").write_text("\\input{chapters/test}\n")
    (tmp_path/"chapters").mkdir()
    chapter = tmp_path/"chapters/test.tex"
    code = "\\begin{lstlisting}\nprint(x)\n\\end{lstlisting}\n"
    chapter.write_text("%! x = 2\n" + code)
    with pytest.raises(ValueError, match="show setup code"):
        runner.listings(tmp_path)
    chapter.write_text("%! skip\n" + code + code)
    assert runner.listings(tmp_path) == [(chapter, 5, "print(x)")]
