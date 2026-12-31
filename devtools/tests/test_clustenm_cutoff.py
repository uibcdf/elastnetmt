"""Small offline controls for the HP35 cutoff experiment."""

import numpy as np
import pytest


@pytest.fixture
def control(monkeypatch):
    pytest.importorskip("openmm")
    monkeypatch.setenv("OPENMM_CPU_THREADS", "1")
    from devtools import clustenm_cutoff

    return clustenm_cutoff


@pytest.fixture
def charged_pair(control):
    import openmm

    system = openmm.System()
    electrostatics = openmm.NonbondedForce()
    solvent = openmm.GBSAOBCForce()
    for charge in (0.35, -0.35):
        system.addParticle(12.0)
        electrostatics.addParticle(charge, 0.3, 0.1)
        solvent.addParticle(charge, 0.15, 0.8)
    system.addForce(electrostatics)
    system.addForce(solvent)
    return system


def test_force_controls_are_independent_copies(control, charged_pair):
    import openmm
    from openmm import unit

    before = openmm.XmlSerializer.serialize(charged_pair)
    for cutoffs in control._TREATMENTS.values():
        system = control._system(charged_pair, cutoffs, groups=True)
        for group, (force, cutoff) in enumerate(
            zip(system.getForces(), cutoffs, strict=True), start=1
        ):
            assert force.getForceGroup() == group
            if cutoff is None:
                assert force.getNonbondedMethod() == force.NoCutoff
            else:
                assert force.getNonbondedMethod() == force.CutoffNonPeriodic
                assert force.getCutoffDistance().value_in_unit(unit.nanometer) == cutoff
    assert openmm.XmlSerializer.serialize(charged_pair) == before


def test_radial_probe_crosses_only_the_selected_pair(control, charged_pair):
    raw = np.array([[0.0, 0, 0], [1.0000001, 0, 0]])
    original = raw.copy()
    result = control._boundary_probe(charged_pair, None, raw, raw)
    np.testing.assert_array_equal(raw, original)
    assert result["atom_indices"] == [0, 1]
    assert result["previous_distance_nm"] is None
    assert result["projected_distance_nm"] == result["distance_nm"]
    for sample in result["samples"]:
        delta = sample["inside_minus_outside_kj_mol"]
        # The two-particle response is smaller than the full HP35 response.
        # Check each term against the same pair on the Reference platform.
        for name in ("cutoff", "no_cutoff"):
            for group in ("nonbonded", "gbsa"):
                assert delta[name]["CPU"][group] == pytest.approx(
                    delta[name]["Reference"][group], abs=3e-5
                )
        assert delta["cutoff"]["Reference"]["gbsa"] > 0.0
        assert delta["cutoff"]["Reference"]["nonbonded"] < 0.0
    wide, narrow = [s["inside_minus_outside_kj_mol"] for s in result["samples"]]
    for name, ratio in (("cutoff", 1), ("no_cutoff", 8)):
        assert wide[name]["Reference"]["gbsa"] == pytest.approx(
            ratio * narrow[name]["Reference"]["gbsa"], rel=0.02
        )

    # A second collinear neighbor crosses simultaneously. Reject the confounder.
    crowded = np.vstack([raw, [1.0000002, 0, 0]])
    with pytest.raises(AssertionError):
        control._straddle(crowded, (0, 1), control._distances(crowded[None])[0], 2e-6)


def test_native_trace_supports_budget_stop_and_rejects_mismatched_gradient(
    control, monkeypatch
):
    import molsysmt as msm

    from devtools.optimizer_reference import compare_history, trace_context
    from elastnetmt._private.mechanics import minimization_report_record

    source = msm.convert(msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"])
    system = msm.convert(source, to_form="openmm.System", constraints="hbonds")
    start = control._coordinates(source)
    context = control._context(system, start)
    monkeypatch.setattr(control, "_BUDGET", 4)
    summary, rows, stops = control._attempt(context, start, 1, 12)
    assert all(xyz.shape == start.shape for xyz in stops)
    assert len(rows) == 4
    assert summary["history_comparison"]["stop_reason"] == "iteration_budget"
    assert not summary["native_endpoint_checked"]
    assert summary["phases"][-1]["last_callback"] == 4
    control._reset(context, start, 12)
    result = msm.molecular_mechanics.potential_energy_minimization(
        context,
        force_tolerance=control._TOLERANCE,
        in_place=True,
        max_iterations=4,
        history_stride=1,
        return_report=True,
    )
    report = minimization_report_record(result["report"])
    native = {"rows": rows, "stop_reason": "callback_budget"}
    compare_history(report, native, 1)
    report["force_rms"]["value"] += 1
    with pytest.raises(AssertionError):
        compare_history(report, native, 1)
    with pytest.raises(ValueError, match="positive callback budget"):
        trace_context(context, 0, control._TOLERANCE)


def test_trace_file_is_never_overwritten(control, tmp_path):
    path = tmp_path / "history.json"
    path.write_text("previous")
    with pytest.raises(FileExistsError):
        control.study(None, [], path, seed=11)
    assert path.read_text() == "previous"


def test_matched_hp35_replicas_retained_the_reference_start_and_first_replay():
    import json
    from hashlib import sha256
    from pathlib import Path

    root = Path(__file__).parents[2] / "devguide/validation"
    raw = (root / "2026-12-31-hp35-heating.json").read_bytes()
    previous = json.loads(raw)
    result = json.loads((root / "2026-12-31-hp35-heating-replicates.json").read_text())
    assert result["baseline_sha256"] == sha256(raw).hexdigest()
    assert not result["proposal_check_only"]
    assert result["fixture_sha256"] == previous["fixture_sha256"]
    assert result["prody_commit"] == previous["prody_commit"]
    assert result["system_sha256"] == previous["dynamics"]["openmm_system_sha256"]
    assert result["nonbonded_method"] == "NoCutoff"
    assert (
        result["minimization_report"]
        == previous["dynamics"]["records"][0]["minimization_report"]
    )
    assert result["minimization_report"]["converged"]
    replicas = result["replicas"]
    assert [r["seed"] for r in replicas] == [11, 12, 13]
    assert [r["heating_steps"] for r in replicas] == [1306, 1304, 1557]
    for key in ("proposal_sha256", "minimized_sha256"):
        assert len({r[key] for r in replicas}) == 1
    for k, v in previous["heating_comparison"].items():
        assert replicas[0][k] == v
    for row in replicas:
        assert row["proposal_index"] == row["structure_index"] == 1
        assert row["integrator_seed"] == row["seed"] + 1
        assert row["velocity_seed"] == row["seed"] + 2
        assert row["minimization_converged"]
        assert row["maximum_minimized_coordinate_difference_nm"] == 0
        assert row["production_steps"] == 4
        assert np.isfinite(
            [
                row["thermal_potential_energy_kj_mol"],
                row["heated_potential_energy_kj_mol"],
                row["endpoint_nodal_rms_difference_nm"],
            ]
        ).all()
    assert f"software:prody:{result['prody_commit']}" in {
        item["id"] for item in result["attribution"]["items"]
    }


def test_equal_time_continuations_preserve_the_original_endpoints():
    import json
    from hashlib import sha256
    from pathlib import Path

    root = Path(__file__).parents[2] / "devguide/validation"
    old = (root / "2026-12-31-hp35-heating-replicates.json").read_bytes()
    result = json.loads((root / "2026-12-31-hp35-equal-time.json").read_text())
    assert result["replicas_sha256"] == sha256(old).hexdigest()
    baseline = json.loads(old)
    for field in (
        "fixture_sha256",
        "system_sha256",
        "prody_commit",
        "minimization_report",
    ):
        assert result[field] == baseline[field]
    for previous, row in zip(baseline["replicas"], result["replicas"], strict=True):
        matched = row.pop("equal_time")
        assert row == previous
        assert matched["total_steps"] == row["production_steps"] + row["heating_steps"]
        assert matched["time_ps"] == pytest.approx(matched["total_steps"] * 0.002)
        assert 0 < matched["endpoint_nodal_rms_difference_nm"] < 0.2
        assert np.isfinite(matched["thermal_potential_energy_kj_mol"])
        assert matched["heated_sha256"] != matched["thermal_sha256"]
