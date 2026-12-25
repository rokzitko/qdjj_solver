"""Tutorials in examples/: every quick profile reproduces its reference (marker ``tutorial``)."""

import importlib.util
import inspect
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("check_tutorials", ROOT/"tools"/"check_tutorials.py")
check_tutorials = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check_tutorials)


@pytest.mark.tutorial
@pytest.mark.timeout(600)
@pytest.mark.parametrize("directory", [entry["dir"] for entry in check_tutorials.catalog()])
def test_quick_profile_matches_reference(directory, tmp_path):
    assert check_tutorials.check(directory, "quick", tmp_path/directory) == []


def tutorial(directory):
    spec = importlib.util.spec_from_file_location(directory, ROOT/"examples"/directory/"run.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.docs
@pytest.mark.parametrize("u, count", [(1., 2), (2., 0)])
def test_half_filled_phase_scan(u, count, tmp_path, monkeypatch):
    subgap = tutorial("01_subgap_states")
    subgap.JUNCTION.update(detuning=0., u=u)
    subgap.main(["--output", str(tmp_path)])
    result = json.loads((tmp_path/"results.json").read_text())
    scan, values = result["phase_scan"], result["values"]
    roots = scan["crossings"]
    assert len(roots) == count
    assert values["atomic_deviation"] < 1e-12
    if count:
        assert values["critical_phase"] == roots[0] < np.pi < roots[1]
        assert sum(roots) == pytest.approx(2*np.pi, abs=1e-10)
    else:
        assert values["critical_phase"] is None
        assert np.all(np.array(scan["doublet"]) < scan["singlet"])
    # An exact zero on a sample can be a crossing or a tangency.
    monkeypatch.setattr(subgap, "subgap", lambda phi: dict(doublet=phi-1, singlet=0.))
    assert subgap.parity_crossings([0., 1., 2.], [-1., 0., 1.]) == [1.]
    assert subgap.parity_crossings([0., 1., 2.], [1., 0., 1.]) == []


@pytest.mark.docs
@pytest.mark.parametrize("detuning", [-.2, -.8, 1.8])
def test_subgap_atomic_check_includes_free_quasiparticles(detuning):
    # Reverse the bare even levels, then bring one and two free QPs below the higher one.
    subgap = tutorial("01_subgap_states")
    subgap.JUNCTION.update(detuning=detuning)
    assert subgap.atomic_error() < 1e-12


@pytest.mark.docs
def test_spin_resonance_uses_manual_parameters():
    spin = tutorial("10_spin_resonance")
    esr = json.loads((ROOT/"docs/manual/data/esr.json").read_text())
    probe = json.loads((ROOT/"docs/manual/data/esr_probe.json").read_text())
    parameters = inspect.signature(spin.esr_model).parameters
    assert {k: parameters[k].default for k in esr["parameters"]} == esr["parameters"]
    assert esr["gamma"] == spin.GAMMA == probe["gamma"]
    assert esr["amplitude"] == spin.DRIVE == probe["amplitude"]
    assert (spin.HARMONICS, spin.BASIS) == (probe["harmonics"], probe["basis_states"])


@pytest.mark.docs
def test_ionization_matches_inputs_and_distinguishes_cutoffs():
    from qdjj_solver.common.io import twisted_model_factory
    ion = tutorial("12_ionization")
    config = json.loads((ion.HERE/"input/spectrum.json").read_text())
    manual = json.loads((ROOT/"docs/manual/data/ionization.json").read_text())
    junction, drive = manual["junction_parameters"], manual["decay_parameters"]
    shared = json.loads((ROOT/"docs/manual/data/static.json").read_text())["parameters"]
    cli = twisted_model_factory(config)
    python = ion.reference_factory(ion.PAIRS, **ion.JUNCTION)
    figure = ion.reference_factory(junction["pairs"], bandwidth=junction["bandwidth"], **shared)
    for z in (.25, .75):
        assert cli(z).fingerprint() == python(z).fingerprint() == figure(z).fingerprint()
    assert config["spectrum"]["omega_max"] == ion.OMEGA_MAX == junction["omega_max"]
    assert list(ion.WINDOW) == junction["window"] and ion.BIN == junction["bin"]
    exact = manual["exact_parameters"]
    assert (ion.LEVEL, ion.HYBRIDIZATION, ion.EXACT_BANDWIDTH) == (exact["level"], exact["gamma"], exact["bandwidth"])
    assert ion.EXACT_PAIRS in exact["pairs"]
    assert config["spectrum"]["twists"] == ion.PROFILES["quick"]["twists"]
    assert ion.PROFILES["full"]["twists"] == junction["twists"] == drive["twists"]
    assert config["cutoff"] == ion.CUTOFF == 1 and junction["cutoff"] == 2
    assert ion.DECAY_CUTOFF == 2 and drive["cutoff"] == 3
    assert (ion.DECAY_PAIRS, ion.FLOQUET_CUTOFF, ion.AMPLITUDE) == (
        drive["pairs"], drive["floquet_cutoff"], drive["amplitude"])
    assert (ion.DOT["u"], ion.DOT["gamma"]) == (drive["u"], drive["gamma"])
    values = json.loads((ion.HERE/"reference/full.json").read_text())["values"]
    # E_S - E_D changes sign when the initial cutoff is raised from one to two.
    assert np.mean(manual["junction"]["probes"]["charge"]["thresholds"]) < 1 < values["threshold"]["value"]


@pytest.mark.docs
def test_reference_comparison():
    reference = dict(values=dict(energy=dict(value=1., atol=1e-6), residual=dict(max=1e-9),
                                 weight=dict(value=.5, rtol=.1)))
    assert check_tutorials.compare(reference, dict(energy=1. + 1e-7, residual=1e-10, weight=.52)) == []
    problems = check_tutorials.compare(reference, dict(energy=1.1, residual=1e-8, weight=float("nan")))
    assert len(problems) == 3
    assert "missing" in check_tutorials.compare(reference, dict(energy=1., residual=0.))[0]
