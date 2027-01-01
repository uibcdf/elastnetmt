"""Admission of minimized ClustENMD representatives to integration."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm
from elastnetmt import dynamics


@pytest.fixture(scope="module")
def model():
    pytest.importorskip("openmm")
    return enm.AnisotropicNetworkModel(
        msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"],
        selection="all",
        cutoff="all",
        pbc=False,
    )


def _sample(model, **options):
    return enm.sample_conformations(
        model,
        mode_indices=[0],
        relative_coefficients=[[1]],
        max_parents=1,
        amplitude="0.01 angstrom",
        dynamics_steps=1,
        refinement_platform="Reference",
        seed=11,
        **options,
    )


def test_ensemble_credit_separates_minimization_and_dynamics(model, tmp_path):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("physical sampling"), enm.attribution():
        minimized = enm.sample_conformations(
            model,
            mode_indices=[0],
            relative_coefficients=[[1]],
            generations=1,
            amplitude="0.01 angstrom",
            refine="molsysmt",
            refinement_platform="Reference",
            retain_proposal_coordinates=True,
        )
        integrated = _sample(model, generations=1, retain_proposal_coordinates=True)
    for name, result in (("minimized", minimized), ("integrated", integrated)):
        path = tmp_path / f"{name}.npz"
        result.save(path)
        report = enm.inspect_sampled_motion(path)
        assert report["representative_dynamics"] == (name == "integrated")
        [row] = report["rows"]
        assert row["proposal"]["node_rms_nm"] == pytest.approx(0.001)
        assert row["final"]["node_rms_nm"] != pytest.approx(0.001)
        assert row["proposal"]["limiting_bond"]["final_nm"] > 0
    for result in (minimized, integrated):
        uses = {use["item_id"]: use for use in result.attribution["ackredit"]["uses"]}
        for name in ("molsysmt", "openmm"):
            [software] = [
                use for key, use in uses.items() if key.startswith(f"software:{name}:")
            ]
            assert software["roles"] == ["executed_software"]
        paper = "doi:10.1093/bioinformatics/btab496"
        if result is minimized:
            assert paper not in uses
        else:
            assert uses[paper]["roles"] == ["scientific_criterion"]
            assert uses[paper]["context"] == {
                "method": "ClustENMD",
                "stage": "representative_dynamics",
                "implementation": "adaptation",
            }


def test_filtered_ensemble_credits_evaluation_without_claiming_dynamics(model):
    ackredit = pytest.importorskip("ackredit")
    puw = enm.pyunitwizard
    # The grid cannot overlap the small local displacement of the dipeptide.
    grid = enm.DensityMap(
        np.arange(8).reshape(2, 2, 2),
        spacing=puw.quantity([0.1] * 3, "nm"),
        origin=puw.quantity([100] * 3, "nm"),
        resolution=puw.quantity(0.2, "nm"),
    )
    with ackredit.session("empty selection"), enm.attribution():
        result = _sample(
            model, density_map=grid, clustering="average", representative="prody"
        )
    assert result.parameters["proposals_per_generation"] == [0]
    assert result.parameters["dynamics"]["records"] == []
    items = {use["item_id"] for use in result.attribution["ackredit"]["uses"]}
    assert "pmcid:PMC5088496" in items
    assert "doi:10.1093/bioinformatics/btab496" not in items
    assert not any(item.startswith("software:openmm:") for item in items)


@pytest.mark.parametrize(
    "constraints, tolerance, expected",
    [("hbonds", 10, False), ("none", 10, False), ("hbonds", 1e8, None)],
)
def test_strict_policy_rejects_before_velocity_initialization(
    model, monkeypatch, constraints, tolerance, expected
):
    def unexpected(*args, **kwargs):
        pytest.fail("The rejected representative reached integration")

    monkeypatch.setattr(dynamics, "integration_endpoint", unexpected)
    with pytest.raises(
        enm.MinimizationConvergenceError, match="before integration"
    ) as caught:
        _sample(
            model,
            require_convergence=True,
            constraints=constraints,
            minimization_iterations=4,
            force_tolerance=f"{tolerance} kJ/mol/nm",
        )
    error = caught.value
    assert error.code == "ENM-E032"
    assert error.extra["generation"] == error.extra["structure_index"] == 1
    assert error.extra["parent_structure_index"] == 0
    assert error.completed_records == ()
    assert error.minimization_report["converged"] is expected
    if expected is None:
        assert error.extra["stop_reason"] == "engine_returned"
        assert error.extra["iterations"] == 0
        assert error.minimization_report["force_rms"] is None
    else:
        assert error.extra["stop_reason"] == "iteration_budget"
        assert error.extra["iterations"] == 4


def test_early_failure_keeps_prior_records_and_never_advances_again(model, monkeypatch):
    minimize = msm.molecular_mechanics.potential_energy_minimization
    advance = dynamics.integration_endpoint
    calls, integrated = [], []

    def fail_second(*args, **kwargs):
        result = minimize(*args, **kwargs)
        report = result["report"]
        calls.append(report)
        if len(calls) == 2:
            # A low gradient alone does not establish constrained convergence.
            assert report["converged"] and report["stop_reason"] == "engine_returned"
            report.update(converged=False, last_reported_constraint_error=0.1)
        return result

    def observe(*args, **kwargs):
        integrated.append(kwargs["velocity_seed"])
        return advance(*args, **kwargs)

    monkeypatch.setattr(
        msm.molecular_mechanics, "potential_energy_minimization", fail_second
    )
    monkeypatch.setattr(dynamics, "integration_endpoint", observe)
    with pytest.raises(enm.MinimizationConvergenceError) as caught:
        _sample(model, constraints="hbonds", generations=3, require_convergence=True)
    error = caught.value
    assert len(calls) == 2 and integrated == [13]
    assert error.extra["generation"] == error.extra["structure_index"] == 2
    assert error.extra["parent_structure_index"] == 1
    assert error.extra["stop_reason"] == "engine_returned"
    assert error.minimization_report["last_reported_constraint_error"] == 0.1
    assert error.minimization_report["converged"] is False
    [first] = error.completed_records
    assert first["structure_index"] == 1
    assert first["minimization_report"]["converged"] is True
    assert "potential_energy" in first


@pytest.mark.parametrize("constraints", ["none", "hbonds"])
def test_confirmed_convergence_preserves_seeded_dynamics_and_lineage(
    model, constraints, tmp_path
):
    default = _sample(model, constraints=constraints)
    strict = _sample(model, constraints=constraints, require_convergence=True)
    path = tmp_path / "strict.npz"
    strict.save(path)
    reopened = enm.load_result(path)
    settings = reopened.parameters["dynamics"]
    assert settings["require_convergence"] is True
    assert default.parameters["dynamics"]["require_convergence"] is False
    assert settings["records"] == default.parameters["dynamics"]["records"]
    np.testing.assert_array_equal(reopened.parents, [-1, 0, 1])
    np.testing.assert_array_equal(reopened.parents, default.parents)
    np.testing.assert_array_equal(reopened.generations, default.generations)

    def coordinates(result):
        xyz = msm.get(result.molecular_system, coordinates=True)
        return enm.pyunitwizard.get_value(xyz, to_unit="nm")

    for result in (strict, reopened):
        np.testing.assert_array_equal(coordinates(result), coordinates(default))
    assert reopened.minimization_by_generation == [
        dict(
            generation=g,
            representatives=1,
            converged=1,
            unconverged=0,
            unmeasured=0,
            early_returns=0,
            budget_exhausted=0,
        )
        for g in (1, 2)
    ]


def test_confirmed_last_observation_is_admitted(model, tmp_path):
    baseline = _sample(model, constraints="none", generations=1)
    first = baseline.parameters["dynamics"]["records"][0]
    budget = first["minimization_stop"]["iterations"]
    result = _sample(
        model,
        constraints="none",
        generations=1,
        minimization_iterations=budget,
        require_convergence=True,
    )
    path = tmp_path / "last.npz"
    result.save(path)
    [row] = enm.load_result(path).minimization_by_generation
    assert row["converged"] == row["budget_exhausted"] == 1
    assert row["early_returns"] == 0
    first = result.parameters["dynamics"]["records"][0]
    first["minimization_stop"]["stop_reason"] = "engine_returned"
    with pytest.raises(enm.ArgumentError, match="iteration budget"):
        result.save(tmp_path / "incorrect-stop.npz")
    del first["minimization_stop"]
    with pytest.raises(enm.ArgumentError, match="iteration budget"):
        result.save(tmp_path / "missing-stop.npz")


@pytest.mark.parametrize("policy", [True, "False", 1, None])
def test_archive_rejects_contradictory_or_invalid_policy(
    representative_archive, tmp_path, policy
):
    with np.load(representative_archive, allow_pickle=False) as archive:
        arrays = dict(archive)
    metadata = json.loads(arrays["metadata"].item())
    settings = metadata["parameters"]["dynamics"]
    assert settings["require_convergence"] is False
    assert not settings["records"][0]["minimization_converged"]
    settings["require_convergence"] = policy
    path = tmp_path / "contradiction.npz"
    np.savez_compressed(path, **{**arrays, "metadata": json.dumps(metadata)})
    with pytest.raises(enm.ArgumentError, match="convergence"):
        enm.load_result(path)
