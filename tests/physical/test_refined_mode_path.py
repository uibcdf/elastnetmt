"""Physical controls for prescribed and realized restrained mode paths."""

import json
from functools import wraps
from inspect import signature

import molsysmt as msm
import numpy as np
import pytest
from depdigest import is_installed

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt.refinement import _attach_restraint, _minimize


def test_preparameterized_system_reproduces_native_context_without_mutation():
    openmm = pytest.importorskip("openmm")
    source = _alanine_dipeptide()
    model = enm.AnisotropicNetworkModel(
        source, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    geometric = enm.traverse_modes(
        model, 0, amplitude="0.2 angstrom", steps_per_direction=1, output_selection=None
    )
    universe = {"atom_map": geometric.atom_indices, "refinement_platform": "Reference"}
    system = msm.convert(source, to_form="openmm.System", constraints="none")
    original_xml = openmm.XmlSerializer.serialize(system)
    strength = "20000 kJ/mol/nm**2"
    native = enm.refine_mode_path(
        geometric, source, restraint_strength=strength, **universe
    )
    supplied = enm.refine_mode_path(
        geometric, source, openmm_system=system, restraint_strength=strength, **universe
    )
    assert supplied.parameters["openmm_system_sha256"]
    assert openmm.XmlSerializer.serialize(system) == original_xml
    np.testing.assert_allclose(
        _coordinates(supplied.molecular_system),
        _coordinates(native.molecular_system),
        rtol=0,
        atol=1e-12,
    )
    with pytest.raises(enm.ArgumentError, match="one particle per prepared atom"):
        enm.refine_mode_path(
            geometric,
            source,
            openmm_system=openmm.System(),
            restraint_strength=strength,
            **universe,
        )


def _alanine_dipeptide():
    return msm.convert(msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"])


@pytest.mark.parametrize(
    "field, value",
    [
        ("iterations", -1),
        ("iterations", 5),
        ("iterations", True),
        ("iterations", 4.0),
        ("iterations", 3),
        ("iterations", None),
        ("max_iterations", 5),
        ("max_iterations", 4.0),
        ("stop_reason", None),
        ("stop_reason", "unknown"),
        ("stop_reason", "engine_returned"),
        ("last_reported_constraint_error", -1),
        ("last_reported_constraint_error", None),
        ("final_constraint_error", True),
        ("force_tolerance", {"unit": "kJ/mol/nm", "value": True}),
    ],
)
def test_representative_archive_rejects_inconsistent_optimizer_stop(
    representative_archive, tmp_path, field, value
):
    with np.load(representative_archive, allow_pickle=False) as archive:
        arrays = dict(archive)
    metadata = json.loads(arrays["metadata"].item())
    report = metadata["parameters"]["dynamics"]["records"][1]["minimization_report"]
    assert report["stop_reason"] == "iteration_budget"
    assert report["iterations"] == report["max_iterations"] == 4
    if value is None:
        del report[field]
    else:
        report[field] = value
    path = tmp_path / "inconsistent.npz"
    np.savez_compressed(path, **{**arrays, "metadata": json.dumps(metadata)})
    with pytest.raises(enm.ArgumentError, match="minimization|constraint"):
        enm.load_result(path)


@pytest.mark.parametrize(
    "field, value",
    [("structure_index", True), ("integrator_seed", 12.0), ("velocity_seed", 13.0)],
)
def test_representative_archive_requires_integer_identifiers(
    representative_archive, tmp_path, field, value
):
    result = enm.load_result(representative_archive)
    result.parameters["dynamics"]["records"][0][field] = value
    with pytest.raises(enm.ArgumentError, match="structure and seed order"):
        result.save(tmp_path / "invalid-identifier.npz")


def test_representative_archive_preserves_unmeasured_convergence(
    representative_archive, tmp_path
):
    result = enm.load_result(representative_archive)
    record = result.parameters["dynamics"]["records"][0]
    report = record["minimization_report"]
    report.update(
        iterations=0,
        stop_reason="engine_returned",
        force_rms=None,
        last_reported_constraint_error=None,
        converged=None,
    )
    record.update(minimization_force_rms=None, minimization_converged=False)
    path = tmp_path / "unmeasured.npz"
    result.save(path)
    reopened = enm.load_result(path)
    assert reopened.parameters == result.parameters
    first, second = reopened.minimization_by_generation
    assert first["unmeasured"] == 1 and first["early_returns"] == 0
    assert second["unconverged"] == second["budget_exhausted"] == 1
    assert reopened.minimization_summary == {
        "representatives": 2,
        "converged": 0,
        "unconverged": 1,
        "unmeasured": 1,
        "budget_exhausted": 1,
    }
    report["iterations"] = 1
    with pytest.raises(enm.ArgumentError, match="minimization|constraint"):
        result.save(tmp_path / "missing-measurement.npz")


def test_representative_summary_separates_budget_and_convergence(
    representative_archive, tmp_path
):
    result = enm.load_result(representative_archive)
    first, second = result.parameters["dynamics"]["records"]
    # The last observation can satisfy the force threshold at the budget.
    force = {"value": 0.5, "unit": "kJ/mol/nm"}
    first["minimization_report"].update(
        force_rms=force,
        converged=True,
        last_reported_constraint_error=1e-6,
        final_constraint_error=1e-7,
    )
    first.update(minimization_force_rms=force, minimization_converged=True)
    second["minimization_report"].update(iterations=2, stop_reason="engine_returned")
    path = tmp_path / "separate-outcomes.npz"
    result.save(path)
    reopened = enm.load_result(path)
    first, second = reopened.minimization_by_generation
    assert first["converged"] == first["budget_exhausted"] == 1
    assert first["early_returns"] == second["budget_exhausted"] == 0
    assert second["unconverged"] == second["early_returns"] == 1
    assert reopened.minimization_summary == {
        "representatives": 2,
        "converged": 1,
        "unconverged": 1,
        "unmeasured": 0,
        "budget_exhausted": 1,
    }


def test_optimizer_history_round_trip_preserves_unconstrained_results(tmp_path):
    pytest.importorskip("openmm")
    minimize = msm.molecular_mechanics.potential_energy_minimization
    if "history_stride" not in signature(minimize).parameters:
        pytest.skip("MolSysMT does not provide optimizer history")
    source = _alanine_dipeptide()
    model = enm.AnisotropicNetworkModel(
        source, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    targets = enm.traverse_modes(
        model,
        0,
        amplitude="0.2 angstrom",
        steps_per_direction=1,
        output_selection="all",
    )
    options = dict(
        restraint_strength="20000 kJ/mol/nm**2",
        refinement_platform="Reference",
        max_iterations=8,
        force_tolerance="0.001 kJ/mol/nm",
    )
    plain = enm.refine_mode_path(targets, **options)
    sampled = enm.refine_mode_path(targets, history_stride=3, **options)
    assert "minimization_reports" not in plain.parameters
    assert "history_stride" not in plain.parameters
    np.testing.assert_array_equal(sampled.converged, plain.converged)
    np.testing.assert_allclose(
        _coordinates(sampled.molecular_system),
        _coordinates(plain.molecular_system),
        atol=1e-12,
        rtol=0,
    )
    path = tmp_path / "optimizer-history.npz"
    sampled.save(path)
    reopened = enm.RefinedModePath.load(path)
    reports = reopened.parameters["minimization_reports"]
    assert reports == sampled.parameters["minimization_reports"]
    assert len(reports) == 3
    for report in reports:
        history = report["optimizer_history"]
        assert history["stride"] == 3
        assert [row["callback"] for row in history["rows"]] == [1, 4, 7, 8]
        assert history["omitted_callbacks"] == 4
    history = reports[0]["optimizer_history"]
    reports[0]["stop_reason"] = "engine_returned"
    with pytest.raises(enm.ArgumentError, match="iteration budget"):
        reopened.save(tmp_path / "wrong-unconstrained-stop.npz")
    reports[0]["stop_reason"] = "iteration_budget"
    for target, key, bad_value in (
        (history["rows"][-1], "callback", 7),
        (history["rows"][0], "phase_start", False),
        (history["rows"][1], "objective_gradient_rms", -1.0),
        (history["units"], "penalty_energy", "kcal/mol"),
        (history, "truncated_by_limit", True),
    ):
        original = target[key]
        target[key] = bad_value
        with pytest.raises(enm.ArgumentError, match="optimizer history"):
            reopened.save(tmp_path / "corrupt.npz")
        target[key] = original


def test_history_requires_positive_stride_and_provider_support(monkeypatch):
    pytest.importorskip("openmm")
    monkeypatch.setattr(
        msm.molecular_mechanics,
        "potential_energy_minimization",
        lambda context: pytest.fail("unexpected minimization"),
    )
    for stride in (True, -1, 0, 1.5):
        with pytest.raises(enm.ArgumentError, match="an integer"):
            enm.refine_mode_path(
                None, restraint_strength="1 kJ/mol/nm**2", history_stride=stride
            )
    with pytest.raises(enm.ArgumentError, match="MolSysMT version"):
        enm.refine_mode_path(
            None, restraint_strength="1 kJ/mol/nm**2", history_stride=2
        )


@pytest.fixture
def prepared_181l_model():
    data = msm.systems["T4 lysozyme L99A"]["t4_lysozyme_L99A.h5msm"]
    system = msm.convert(data, selection='molecule_type == "protein"')
    return enm.AnisotropicNetworkModel(system, cutoff="8 angstrom", pbc=False)


def test_181l_constrained_refinement_preserves_provider_reports(
    prepared_181l_model, tmp_path
):
    openmm = pytest.importorskip("openmm")
    from elastnetmt.guided_dynamics import _model_for_path

    model = prepared_181l_model
    source = model.molecular_system
    targets = enm.traverse_modes(
        model,
        0,
        amplitude="0.2 angstrom",
        reconstruction="residue",
        steps_per_direction=1,
    )
    options = {
        "atom_map": targets.atom_indices,
        "independent": True,
        "initialization": "residue",
        "restraint_strength": "0 kJ/mol/nm**2",
        "force_tolerance": "10 kJ/mol/nm",
        "max_iterations": 4,
    }
    settings = dict(constraints="hbonds")
    result = enm.refine_mode_path(targets, source, **options, **settings)
    mechanical_system = msm.convert(source, to_form="openmm.System", **settings)
    xml = openmm.XmlSerializer.serialize(mechanical_system)
    supplied = enm.refine_mode_path(
        targets, source, **options, openmm_system=mechanical_system
    )
    assert openmm.XmlSerializer.serialize(mechanical_system) == xml
    assert (
        result.parameters["constraint_count"]
        == mechanical_system.getNumConstraints()
        > 0
    )
    np.testing.assert_array_equal(result.parent_structure_indices, [-1, -1, -1])
    np.testing.assert_allclose(
        _coordinates(result.molecular_system),
        _coordinates(supplied.molecular_system),
        rtol=0,
        atol=1e-12,
    )

    starts = _coordinates(targets.molecular_system)
    for index, report in enumerate(result.parameters["minimization_reports"]):
        context = msm.convert(
            mechanical_system,
            to_form="openmm.Context",
            coordinates=puw.quantity(starts[index : index + 1], "nm"),
            platform="CPU",
        )
        expected = msm.molecular_mechanics.potential_energy_minimization(
            context,
            in_place=True,
            force_tolerance=options["force_tolerance"],
            max_iterations=options["max_iterations"],
            return_report=True,
        )["report"]
        assert report["iterations"] == expected["iterations"] == 4
        assert (
            report["force_measure"]
            == "last_objective_gradient_rms_including_constraint_penalties"
        )
        assert report["stop_reason"] == "iteration_budget"
        assert report["final_constraint_error"] == pytest.approx(
            expected["final_constraint_error"], abs=1e-10
        )
        assert report["force_rms"]["value"] == pytest.approx(
            puw.get_value(expected["force_rms"], to_unit="kJ/mol/nm")
        )
        assert result.converged[index] == (expected["converged"] is True)
        del context

    archive = tmp_path / "constrained-refinement.npz"
    result.save(archive)
    reopened = enm.RefinedModePath.load(archive)
    assert (
        reopened.parameters["minimization_reports"]
        == result.parameters["minimization_reports"]
    )
    np.testing.assert_array_equal(reopened.converged, result.converged)
    rebuilt = _model_for_path(source, reopened, None)
    assert openmm.XmlSerializer.serialize(rebuilt) == xml


def test_181l_torsional_refinement_preserves_proposal_starts_and_centers(
    prepared_181l_model, tmp_path, monkeypatch
):
    pytest.importorskip("openmm")
    from elastnetmt import refinement

    model = prepared_181l_model
    quartets = np.asarray(
        msm.chemical_states.get_dihedral_quartets(model.molecular_system, phi=True)
    )[[7, 10, 17]]
    modes = enm.torsional_modes(model, quartets)
    targets = enm.sample_torsional_modes(
        model, modes, puw.quantity([[0.1, -0.1, 0.0], [-0.14, 0.08, 0.05]], "nm")
    )
    starts = []
    minimize = refinement._minimize

    def observe(context, restraint, positions, centers, *args):
        starts.append((positions.copy(), centers.copy()))
        return minimize(context, restraint, positions, centers, *args)

    monkeypatch.setattr(refinement, "_minimize", observe)
    result = enm.refine_mode_path(
        targets,
        initialization="proposal",
        independent=True,
        restraint_strength="5000 kJ/mol/nm**2",
        max_iterations=2,
    )
    expected = _coordinates(targets.molecular_system)
    np.testing.assert_array_equal(np.asarray([start for start, _ in starts]), expected)
    np.testing.assert_array_equal(
        np.asarray([centers for _, centers in starts]),
        expected[:, targets.atom_indices],
    )
    np.testing.assert_array_equal(result.parent_structure_indices, [-1, -1])
    assert result.realized_coefficients is None

    path = tmp_path / "torsional-refinement.npz"
    result.save(path)
    restored = enm.load_result(path)
    assert not restored.is_ordered_path
    assert isinstance(restored.targets, enm.TorsionalSamples)
    np.testing.assert_array_equal(
        _coordinates(restored.molecular_system), _coordinates(result.molecular_system)
    )
    assert restored.attribution == result.attribution


@pytest.mark.parametrize("scenario", ["ordinary", "restart", "budget", "history"])
def test_constrained_convergence_uses_the_objective_gradient(
    scenario, monkeypatch, tmp_path
):
    openmm = pytest.importorskip("openmm")
    source = _alanine_dipeptide()
    xyz = _coordinates(source)[0]
    system = openmm.System()
    for _ in xyz:
        system.addParticle(1.0)
    system.addConstraint(0, 1, np.linalg.norm(xyz[0] - xyz[1]))
    center = (xyz[0] + xyz[1]) / 2 + np.array([0.03, -0.02, 0.01])
    well = openmm.CustomExternalForce("5000*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for name, value in zip(("x0", "y0", "z0"), center, strict=True):
        well.addGlobalParameter(name, float(value))
    for atom in (0, 1):
        well.addParticle(atom, [])
    system.addForce(well)

    model = enm.AnisotropicNetworkModel(
        source, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    targets = enm.traverse_modes(
        model,
        0,
        amplitude="0 angstrom",
        steps_per_direction=1,
        direction="positive",
        output_selection="all",
    )
    calls = []
    stops = []
    minimize = msm.molecular_mechanics.potential_energy_minimization
    if scenario == "history" and "history_stride" not in signature(minimize).parameters:
        pytest.skip("MolSysMT does not provide optimizer history")
    restart = scenario in ("restart", "history")

    @wraps(minimize)
    def observe(context, **options):
        budget = options["max_iterations"]
        calls.append(budget)
        if restart and budget == 160:
            completed = minimize(context, **{**options, "max_iterations": 2})
            report = completed["report"]
            assert report["converged"] is False
            stops.append(_coordinates(context).copy())
            report.update(max_iterations=budget, stop_reason="engine_returned")
            return completed
        if restart:
            np.testing.assert_array_equal(_coordinates(context), stops[-1])
        return minimize(context, **options)

    monkeypatch.setattr(
        msm.molecular_mechanics, "potential_energy_minimization", observe
    )
    result = enm.refine_mode_path(
        targets,
        source,
        atom_map=targets.atom_indices,
        openmm_system=system,
        independent=True,
        initialization="proposal",
        restraint_strength="0 kJ/mol/nm**2",
        force_tolerance="0.5 kJ/mol/nm",
        refinement_platform="Reference",
        max_iterations=2 if scenario == "budget" else 160,
        max_restarts=0 if scenario == "ordinary" else 1,
        history_stride=2 if scenario == "history" else None,
    )

    if scenario == "budget":
        assert calls == [2, 2]
        assert not result.converged.any()
        assert result.parameters["preceding_minimization_reports"] == [[], []]
        return
    if restart:
        assert calls == [160, 158, 160, 158]
        earlier = result.parameters["preceding_minimization_reports"]
        assert [history[0]["iterations"] for history in earlier] == [2, 2]
        archive = tmp_path / "refinement-restarts.npz"
        result.save(archive)
        reopened = enm.RefinedModePath.load(archive)
        assert reopened.parameters["preceding_minimization_reports"] == earlier
        if scenario == "history":
            assert earlier[0][0]["optimizer_history"]["rows"][-1]["callback"] == 2
            assert (
                reopened.parameters["minimization_reports"][0]["optimizer_history"][
                    "stride"
                ]
                == 2
            )
            first = reopened.parameters["preceding_minimization_reports"][0][0]
            first["optimizer_history"]["rows"][-1]["objective_gradient_rms"] += 1.0
            with pytest.raises(enm.ArgumentError, match="last constrained observation"):
                reopened.save(tmp_path / "invalid-restart-gradient.npz")
        np.testing.assert_array_equal(reopened.converged, result.converged)
        reopened.parameters["preceding_minimization_reports"][0][0]["iterations"] = 160
        with pytest.raises(enm.ArgumentError, match="shared iteration budget"):
            reopened.save(tmp_path / "invalid-restart-budget.npz")
    else:
        assert calls == [160, 160]
    assert result.converged.all()
    assert np.all(puw.get_value(result.force_rms, to_unit="kJ/mol/nm") > 0.5)
    assert all(
        row["force_rms"]["value"] <= 0.5
        for row in result.parameters["minimization_reports"]
    )
    result.parameters["minimization_reports"][0]["stop_reason"] = "iteration_budget"
    with pytest.raises(enm.ArgumentError, match="minimization"):
        result.save(tmp_path / "wrong-stop.npz")


def test_independent_refinement_starts_from_each_full_181l_proposal(
    prepared_181l_model, tmp_path, monkeypatch
):
    pytest.importorskip("openmm")
    from elastnetmt import refinement

    model = prepared_181l_model
    targets = enm.traverse_modes(
        model,
        [0, 2],
        weights=[1, -0.5],
        amplitude="0.2 angstrom",
        reconstruction="residue",
        steps_per_direction=1,
    )
    starts, minimize = [], refinement._minimize

    def observe(context, restraint, positions, *args):
        starts.append(positions.copy())
        return minimize(context, restraint, positions, *args)

    monkeypatch.setattr(refinement, "_minimize", observe)
    result = enm.refine_mode_path(
        targets,
        initialization="residue",
        independent=True,
        restraint_strength="0 kJ/mol/nm**2",
        max_iterations=5,
    )
    root = result.parameters["reference_structure_index"]
    np.testing.assert_allclose(
        starts, _coordinates(targets.molecular_system)[[root, 0, 2]], atol=1e-14
    )
    np.testing.assert_array_equal(result.parent_structure_indices, [-1, -1, -1])
    np.testing.assert_array_equal(
        puw.get_value(result.restraint_energy, to_unit="kJ/mol"), 0
    )
    archive = tmp_path / "independent.npz"
    result.save(archive)
    reopened = enm.RefinedModePath.load(archive)
    assert reopened.parameters["independent"]
    assert "doi:10.1016/j.isci.2022.103939" in {
        item["id"] for item in reopened.attribution["references"]
    }


@pytest.mark.parametrize(
    "design",
    [
        {"coefficients": "[[-0.12, 0.08], [0.18, -0.04], [0.05, 0.10]] angstrom"},
        {"bounds": "[[-0.12, 0.18], [-0.04, 0.08]] angstrom", "grid_shape": (2, 2)},
    ],
    ids=["explicit", "grid"],
)
def test_independent_refinement_preserves_181l_coefficient_rows_without_reference(
    prepared_181l_model, tmp_path, monkeypatch, design
):
    pytest.importorskip("openmm")
    from elastnetmt import refinement

    targets = enm.sample_modes(
        prepared_181l_model,
        [0, 2],
        reconstruction="residue",
        **design,
    )
    proposed = _coordinates(targets.molecular_system).copy()
    count = len(targets.coefficients_nm)
    assert proposed.shape == (count, 2612, 3)
    assert len(targets.node_indices_on_output) == 162
    strength = "5000 kJ/mol/nm**2"
    with pytest.raises(enm.ArgumentError, match="True for proposals from sample_modes"):
        enm.refine_mode_path(targets, restraint_strength=strength)

    starts, minimize = [], refinement._minimize

    def observe(context, restraint, positions, *args):
        starts.append(positions.copy())
        return minimize(context, restraint, positions, *args)

    monkeypatch.setattr(refinement, "_minimize", observe)
    result = enm.refine_mode_path(
        targets,
        initialization="residue",
        independent=True,
        restraint_strength=strength,
        max_iterations=5,
    )
    np.testing.assert_allclose(starts, proposed, atol=1e-14, rtol=0)
    np.testing.assert_array_equal(_coordinates(targets.molecular_system), proposed)
    assert result.parameters["reference_structure_index"] is None
    np.testing.assert_array_equal(result.parent_structure_indices, np.full(count, -1))
    nodes = targets.node_indices_on_output
    xyz = _coordinates(result.molecular_system)
    squared = np.sum(
        (xyz[:, result.node_indices_on_output] - proposed[:, nodes]) ** 2, axis=(1, 2)
    )
    np.testing.assert_allclose(
        puw.get_value(result.target_rms_error, to_unit="nm"),
        np.sqrt(squared / len(nodes)),
    )
    np.testing.assert_allclose(
        puw.get_value(result.restraint_energy, to_unit="kJ/mol"), 2500 * squared
    )
    assert np.all(squared > 0)

    archive = tmp_path / "refined-samples.npz"
    result.save(archive)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        reopened = enm.RefinedModePath.load(archive)
    assert reopened.parameters["reference_structure_index"] is None
    assert reopened.attribution == result.attribution
    np.testing.assert_array_equal(
        reopened.targets.coefficients_nm, targets.coefficients_nm
    )
    np.testing.assert_array_equal(reopened.parent_structure_indices, np.full(count, -1))
    np.testing.assert_allclose(_coordinates(reopened.molecular_system), xyz, atol=1e-14)
    with pytest.raises(enm.ArgumentError, match="ordered refinement"):
        enm.drive_mode_path(reopened, steps_per_interval=2, steps_per_update=2)
    with pytest.raises(enm.ArgumentError, match="ordered refinement"):
        enm.sample_umbrella(
            reopened, equilibration_steps=0, production_steps=2, sample_stride=1
        )


def test_181l_force_response_refines_independently_with_molsysmt(
    prepared_181l_model, tmp_path, monkeypatch
):
    pytest.importorskip("openmm")
    proposals = enm.sample_force_response(
        prepared_181l_model,
        [[1, 0, 0], [-1, 0, 0]],
        [99, 15],
        amplitudes="[-0.3, 0.2] angstrom",
        n_modes=10,
        sparse=True,
    )
    targets = tmp_path / "force-targets.npz"
    proposals.save(targets)
    proposals = enm.ForceResponseSamples.load(targets)
    geometric_xyz = _coordinates(proposals.molecular_system)
    assert geometric_xyz.shape == (2, 2612, 3)
    assert len(proposals.node_indices_on_output) == 162
    with pytest.raises(
        enm.ArgumentError, match="True for proposals from sample_force_response"
    ):
        enm.refine_mode_path(proposals, restraint_strength="5000 kJ/mol/nm**2")

    initialize = []
    minimize = msm.molecular_mechanics.potential_energy_minimization

    def observe(system, **kwargs):
        assert msm.get_form(system) == "openmm.Context"
        assert kwargs["in_place"] and kwargs["max_iterations"] == 30
        initialize.append(_coordinates(system)[0].copy())
        return minimize(system, **kwargs)

    monkeypatch.setattr(
        msm.molecular_mechanics, "potential_energy_minimization", observe
    )
    rms_errors = {}
    for strength in (0, 5000):
        result = enm.refine_mode_path(
            proposals,
            initialization="residue",
            independent=True,
            restraint_strength=puw.quantity(strength, "kJ/mol/nm**2"),
            max_iterations=30,
        )
        result_path = tmp_path / f"refined-force-{strength}.npz"
        result.save(result_path)
        with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
            reopened = enm.RefinedModePath.load(result_path)
        assert isinstance(reopened.targets, enm.ForceResponseSamples)
        np.testing.assert_array_equal(reopened.targets.response, proposals.response)
        np.testing.assert_array_equal(reopened.targets.forces, proposals.forces)
        np.testing.assert_array_equal(
            reopened.targets.amplitudes_nm, proposals.amplitudes_nm
        )
        np.testing.assert_array_equal(
            reopened.source_atom_indices, proposals.atom_indices
        )
        assert reopened.targets.attribution == proposals.attribution
        assert reopened.parameters["reference_structure_index"] is None
        np.testing.assert_array_equal(reopened.parent_structure_indices, [-1, -1])
        assert (
            reopened.realized_coefficients is None and reopened.off_subspace_rms is None
        )

        nodes = reopened.node_indices_on_output
        delta = (
            _coordinates(reopened.molecular_system)[:, nodes] - geometric_xyz[:, nodes]
        )
        squared = np.sum(delta**2, axis=(1, 2))
        rms_errors[strength] = puw.get_value(reopened.target_rms_error, to_unit="nm")
        np.testing.assert_allclose(rms_errors[strength], np.sqrt(squared / len(nodes)))
        np.testing.assert_allclose(
            puw.get_value(reopened.restraint_energy, to_unit="kJ/mol"),
            0.5 * strength * squared,
        )
        np.testing.assert_array_equal(
            reopened.converged,
            puw.get_value(reopened.force_rms, to_unit="kJ/mol/nm") <= 10,
        )

    np.testing.assert_allclose(
        initialize, np.tile(geometric_xyz, (2, 1, 1)), atol=1e-14, rtol=0
    )
    assert np.all(rms_errors[5000] < rms_errors[0])
    with pytest.raises(enm.ArgumentError, match="ordered refinement"):
        enm.drive_mode_path(reopened, steps_per_interval=2, steps_per_update=2)


def test_181l_vsa_force_refinement_initializes_the_recovered_environment(
    prepared_181l_model,
    monkeypatch,
    tmp_path,
):
    pytest.importorskip("openmm")
    from elastnetmt import refinement

    full = prepared_181l_model
    kept = [25, 2, 137, 16, 78, 45, 156, 12]
    model = full.reduce(kept, retain_environment=True)
    targets = enm.sample_force_response(
        model,
        [[1, 0, 0], [-1, 0, 0]],
        sources=[5, 2],
        amplitudes="0.2 angstrom",
        n_modes=10,
    )
    positions = _coordinates(targets.molecular_system)
    assert positions.shape == (1, 2612, 3)
    environment = targets.environment_indices_on_output
    assert len(environment) == 154
    delta = positions - targets.reference_coordinates_nm
    source_nodes = delta[0, full.atom_indices].ravel()
    omitted = np.flatnonzero(~np.isin(full.atom_indices, model.atom_indices))
    gradient = (full.get_force_constant_matrix() @ source_nodes).reshape(-1, 3)
    np.testing.assert_allclose(gradient[omitted], 0, atol=1e-13)

    starts, minimize = [], refinement._minimize

    def observe(context, restraint, start, centers, *args):
        starts.append(start.copy())
        assert centers.shape == (len(kept), 3)
        return minimize(context, restraint, start, centers, *args)

    monkeypatch.setattr(refinement, "_minimize", observe)
    result = enm.refine_mode_path(
        targets,
        initialization="residue",
        independent=True,
        restraint_strength="5000 kJ/mol/nm**2",
        max_iterations=3,
    )
    np.testing.assert_allclose(starts, positions, atol=1e-14, rtol=0)
    np.testing.assert_array_equal(
        result.parameters["initialization_environment_atom_indices"], environment
    )
    path = tmp_path / "vsa-force-refined.npz"
    result.save(path)
    reopened = enm.RefinedModePath.load(path)
    np.testing.assert_array_equal(
        reopened.targets.environment_direction, targets.environment_direction
    )
    np.testing.assert_array_equal(reopened.node_indices_on_output, model.atom_indices)


def test_181l_rtb_force_refinement_reuses_finite_prepared_blocks(
    prepared_181l_model,
    tmp_path,
    monkeypatch,
):
    pytest.importorskip("openmm")
    from scipy.spatial.distance import pdist

    from elastnetmt import refinement

    full = prepared_181l_model
    half = full.n_nodes // 2
    model = enm.rigid_blocks(
        full, {"first": list(range(half)), "second": list(range(half, full.n_nodes))}
    )
    options = dict(amplitudes="[-0.3, 0.2] angstrom", n_modes="all")
    forces, sources = [[1, 0, 0], [-1, 0, 0]], [99, 15]
    full_targets = enm.sample_force_response(model, forces, sources, **options)
    expected = _coordinates(full_targets.molecular_system)
    assert expected.shape == (2, 2612, 3)
    for block in full_targets.parameters["rigid_block_indices_on_output"]:
        distances = pdist(full_targets.reference_coordinates_nm[block])
        for row in expected:
            np.testing.assert_allclose(pdist(row[block]), distances, atol=1e-14, rtol=0)

    targets = enm.sample_force_response(
        model, forces, sources, output_selection=None, **options
    )
    target_path = tmp_path / "rtb-force-targets.npz"
    targets.save(target_path)
    targets = enm.ForceResponseSamples.load(target_path)
    different_reference = msm.copy(full.molecular_system)
    shifted = _coordinates(different_reference).copy()
    shifted[0, targets.atom_indices[0], 0] += 0.001
    msm.set(different_reference, coordinates=puw.quantity(shifted, "nm"))
    with pytest.raises(enm.ArgumentError, match="mapped RTB nodes matching"):
        enm.refine_mode_path(
            targets,
            different_reference,
            atom_map=targets.atom_indices,
            initialization="rigid_blocks",
            independent=True,
            restraint_strength="5000 kJ/mol/nm**2",
        )
    observed, minimize = [], refinement._minimize

    def observe(context, restraint, start, centers, *args):
        observed.append(start.copy())
        np.testing.assert_allclose(
            start[targets.atom_indices], centers, atol=1e-14, rtol=0
        )
        return minimize(context, restraint, start, centers, *args)

    monkeypatch.setattr(refinement, "_minimize", observe)
    result = enm.refine_mode_path(
        targets,
        full.molecular_system,
        atom_map=targets.atom_indices,
        initialization="rigid_blocks",
        independent=True,
        restraint_strength="5000 kJ/mol/nm**2",
        max_iterations=3,
    )
    np.testing.assert_allclose(observed, expected, atol=1e-14, rtol=0)
    path = tmp_path / "rtb-force-refined.npz"
    result.save(path)
    reopened = enm.RefinedModePath.load(path)
    assert reopened.parameters["initialization"] == "rigid_blocks"
    target_nodes = expected[:, targets.atom_indices]
    attained = _coordinates(reopened.molecular_system)[
        :, reopened.node_indices_on_output
    ]
    np.testing.assert_allclose(
        puw.get_value(reopened.target_rms_error, to_unit="nm"),
        np.linalg.norm(attained - target_nodes, axis=(1, 2)) / np.sqrt(model.n_nodes),
    )


@pytest.mark.parametrize("mechanics", ["default", "constraints", "supplied"])
def test_short_dynamics_produce_next_generation_parents_on_181l(
    prepared_181l_model, tmp_path, monkeypatch, mechanics
):
    openmm = pytest.importorskip("openmm")
    pytest.importorskip("lindelint")
    from elastnetmt import dynamics

    model = prepared_181l_model
    rebuild, parents = dynamics._LocalModes.at_coordinates, []

    def observe(spectrum, reassembly, xyz):
        parents.append(xyz.copy())
        return rebuild(spectrum, reassembly, xyz)

    monkeypatch.setattr(dynamics._LocalModes, "at_coordinates", observe)
    options = {}
    if mechanics == "constraints":
        options["constraints"] = "hbonds"
    elif mechanics == "supplied":
        system = msm.convert(
            model.molecular_system, to_form="openmm.System", constraints="hbonds"
        )
        original_xml = openmm.XmlSerializer.serialize(system)
        options["openmm_system"] = system
    result = enm.sample_conformations(
        model,
        mode_indices=[0, 2],
        relative_coefficients=[[1, -0.5]],
        amplitude="0.2 angstrom",
        generations=2,
        max_parents=1,
        clustering="average",
        dynamics_steps=4,
        minimization_iterations=5,
        interpolation_scope="component",
        seed=11,
        **options,
    )
    xyz = _coordinates(result.molecular_system)
    assert xyz.shape == (3, 2612, 3)
    np.testing.assert_array_equal(result.parents, [-1, 0, 1])
    np.testing.assert_array_equal(
        parents[1], xyz[1, result.parameters["node_indices_on_output"]]
    )
    assert np.linalg.norm(parents[1] - parents[0]) > 0
    archive = tmp_path / "thermal-ensemble.npz"
    result.save(archive)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        reopened = enm.SampledConformations.load(archive)
    settings = reopened.parameters["dynamics"]
    records = settings["records"]
    assert [row["velocity_seed"] for row in records] == [13, 15]
    if mechanics == "default":
        assert settings["constraint_count"] == 0
        assert reopened.minimization_summary["budget_exhausted"] == 2
        for row in records:
            assert row.pop("minimization_stop") == {
                "iterations": 5,
                "stop_reason": "iteration_budget",
            }
        for field in (
            "constraint_count",
            "constraints",
            "openmm_system_sha256",
            "require_convergence",
        ):
            settings.pop(field)
        legacy = tmp_path / "legacy-thermal-ensemble.npz"
        reopened.save(legacy)
        old = enm.SampledConformations.load(legacy)
        assert old.parameters["dynamics"] == settings
        assert old.minimization_summary["budget_exhausted"] is None
        assert all(
            row["early_returns"] is row["budget_exhausted"] is None
            for row in old.minimization_by_generation
        )
        assert old.minimization_summary["unmeasured"] == 0
        assert old.minimization_summary["converged"] == sum(
            row["minimization_converged"] for row in records
        )
    else:
        assert settings["constraint_count"] > 0
        for row in records:
            report = row["minimization_report"]
            assert (
                report["force_measure"]
                == "last_objective_gradient_rms_including_constraint_penalties"
            )
            assert report["final_constraint_error"] <= 1e-5
            assert row["minimization_force_rms"] == report["force_rms"]
            assert row["minimization_converged"] == (report["converged"] is True)
    if mechanics == "supplied":
        assert openmm.XmlSerializer.serialize(system) == original_xml
        assert len(settings["openmm_system_sha256"]) == 64
        assert settings["constraint_count"] == system.getNumConstraints()
    assert reopened.attribution == result.attribution
    assert "doi:10.1093/bioinformatics/btab496" in {
        item["id"] for item in reopened.attribution["references"]
    }


def _coordinates(system):
    return puw.get_value(msm.get(system, coordinates=True), to_unit="nm")


def test_analytic_restraint_centers_can_move_on_one_context():
    openmm = pytest.importorskip("openmm")
    template = msm.extract(_alanine_dipeptide(), selection=[0, 2])
    system = openmm.System()
    well = openmm.CustomExternalForce("500*(x^2+y^2+z^2)")
    for particle in range(2):
        system.addParticle(12)
        well.addParticle(particle, [])
    system.addForce(well)
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(
        system, integrator, openmm.Platform.getPlatformByName("Reference")
    )
    origin = np.zeros((2, 3))
    msm.set(context, coordinates=puw.quantity(origin[None], "nm"))
    restraint = _attach_restraint(context, template, np.array([1, 0]), 1000)

    centers = np.array([[0.2, 0.0, 0.0], [-0.1, 0.0, 0.0]])
    coordinates, (field, bias, force_rms) = _minimize(
        context, restraint, origin, centers, 1e-6, 50, [0, 1]
    )
    np.testing.assert_allclose(coordinates, centers[::-1] / 2, atol=1e-9)
    assert field == pytest.approx(6.25)
    assert bias == pytest.approx(6.25)
    assert force_rms < 1e-6
    context.setParameter("k", 0.0)
    released, (_, released_bias, _) = _minimize(
        context, restraint, coordinates, centers, 1e-6, 50, [0, 1]
    )
    np.testing.assert_allclose(released, origin, atol=1e-9)
    assert released_bias == 0.0


def test_adaptive_refinement_in_quadratic_wells_uses_saved_cartesian_centers():
    openmm = pytest.importorskip("openmm")
    xyz = np.array([[0, 0, 0], [0.31, 0, 0], [0, 0.36, 0], [0.03, 0.05, 0.41]])
    source = msm.convert(puw.quantity(xyz[None], "nm"), to_form="molsysmt.MolSys")
    target = msm.structure.translate(
        source,
        translation=puw.quantity(
            [[[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0.12]]], "nm"
        ),
    )
    model = enm.AnisotropicNetworkModel(
        source, selection="all", cutoff="all", pbc=False
    )
    path = enm.adaptive_anm(
        model,
        target,
        target_selection="all",
        n_modes=6,
        max_steps=1,
        step_size="0.01 nm",
        tolerance="0.001 nm",
    )
    assert path.reason == "maximum_steps"
    assert len(path.structure_indices) == 2

    reverse = np.arange(len(xyz))[::-1]
    prepared = msm.permute_atoms(source, reverse)
    wells = openmm.CustomExternalForce("500*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for name in ("x0", "y0", "z0"):
        wells.addPerParticleParameter(name)
    mechanics = openmm.System()
    for index, center in enumerate(xyz[reverse]):
        mechanics.addParticle(12)
        wells.addParticle(index, center)
    mechanics.addForce(wells)
    result = enm.refine_mode_path(
        path,
        prepared,
        atom_map=reverse,
        openmm_system=mechanics,
        restraint_strength="1000 kJ/mol/nm**2",
        force_tolerance="1e-5 kJ/mol/nm",
        refinement_platform="Reference",
    )

    centers = _coordinates(path.molecular_system)
    expected = (xyz + centers) / 2
    attained = _coordinates(result.molecular_system)[:, reverse]
    np.testing.assert_allclose(attained, expected, atol=1e-9, rtol=0)
    energy = 500 * np.sum((expected - centers) ** 2, axis=(1, 2))
    np.testing.assert_allclose(
        puw.get_value(result.force_field_energy, to_unit="kJ/mol"), energy, atol=1e-9
    )
    np.testing.assert_allclose(
        puw.get_value(result.restraint_energy, to_unit="kJ/mol"), energy, atol=1e-9
    )
    np.testing.assert_array_equal(result.source_atom_indices, reverse)
    np.testing.assert_array_equal(result.parent_structure_indices, [-1, 0])
    assert result.converged.all()
    assert result.realized_coefficients is None and result.off_subspace_rms is None


@pytest.mark.parametrize("strategy", ["one_way", "alternating"])
def test_reopened_adaptive_path_refines_with_lindelint_on_a_prepared_peptide(
    tmp_path, strategy
):
    pytest.importorskip("openmm")
    pytest.importorskip("lindelint")
    prepared = _alanine_dipeptide()
    xyz = _coordinates(prepared)
    model = enm.AnisotropicNetworkModel(
        prepared, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    trajectory = enm.traverse_modes(
        model,
        0,
        amplitude="0.2 angstrom",
        steps_per_direction=1,
        direction="positive",
        output_selection=None,
    )
    endpoint = msm.extract(trajectory.molecular_system, structure_indices=1)
    with enm.attribution():
        adaptive = enm.adaptive_anm(
            model,
            endpoint,
            strategy=strategy,
            n_modes="all" if strategy == "alternating" else 6,
            step_size="0.07 angstrom",
            max_steps=20 if strategy == "alternating" else 4,
            tolerance="0.01 angstrom",
        )
    assert len(adaptive.structure_indices) > 1
    if strategy == "alternating":
        assert adaptive.converged
        assert puw.get_value(adaptive.join_rmsd, to_unit="angstrom") <= 0.01
        assert {
            side
            for side, outcome in adaptive.parameters["branch_attempts"]
            if outcome == "accepted"
        } == {0, 1}
        partial = enm.adaptive_anm(
            model,
            endpoint,
            strategy=strategy,
            max_steps=1,
            step_size="0.07 angstrom",
            tolerance="0.01 angstrom",
        )
        assert partial.reason == "maximum_steps"
        with pytest.raises(enm.ArgumentError, match="branches have met"):
            enm.refine_mode_path(partial, restraint_strength="50 kJ/mol/angstrom**2")
    targets = tmp_path / "adaptive.npz"
    adaptive.save(targets)

    reverse = np.arange(xyz.shape[1])[::-1]
    permuted = msm.permute_atoms(prepared, reverse)
    mapping = reverse[adaptive.source_atoms]
    archive = tmp_path / "adaptive-refined.npz"
    with (
        puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]),
        enm.attribution(),
    ):
        restored = enm.ConformationalPath.load(targets)
        result = enm.refine_mode_path(
            restored,
            permuted,
            atom_map=mapping,
            restraint_strength="50 kJ/mol/angstrom**2",
            initialization="lindelint",
            refinement_platform="Reference",
        )
        result.save(archive)

    reopened = enm.RefinedModePath.load(archive)
    assert isinstance(reopened.targets, enm.ConformationalPath)
    assert reopened.targets.join_structure_index == adaptive.join_structure_index
    assert reopened.targets.attribution == adaptive.attribution
    assert reopened.attribution == result.attribution
    assert reopened.parameters["interpolation_engine"] == "vectorized"
    assert reopened.realized_coefficients is None and reopened.off_subspace_rms is None
    assert reopened.converged.all()
    np.testing.assert_array_equal(
        reopened.structure_indices, adaptive.structure_indices
    )
    np.testing.assert_array_equal(reopened.node_indices_on_output, mapping)
    np.testing.assert_array_equal(
        reopened.source_atom_indices[mapping], adaptive.source_atoms
    )
    np.testing.assert_array_equal(
        reopened.parent_structure_indices, adaptive.structure_indices - 1
    )
    np.testing.assert_array_equal(_coordinates(prepared), xyz)
    np.testing.assert_allclose(
        _coordinates(reopened.molecular_system),
        _coordinates(result.molecular_system),
        atol=1e-13,
        rtol=0,
    )
    targets_nm = _coordinates(reopened.targets.molecular_system)
    np.testing.assert_allclose(
        targets_nm, _coordinates(adaptive.molecular_system), atol=1e-13, rtol=0
    )
    deviations = _coordinates(reopened.molecular_system)[:, mapping] - targets_nm
    distances = np.sum(deviations * deviations, axis=(1, 2))
    np.testing.assert_allclose(
        puw.get_value(reopened.target_rms_error, to_unit="nm"),
        np.sqrt(distances / len(mapping)),
        atol=1e-13,
    )
    np.testing.assert_allclose(
        puw.get_value(reopened.restraint_energy, to_unit="kJ/mol"),
        2500 * distances,
        atol=1e-9,
    )
    assert any(
        item["id"].startswith("software:lindelint:")
        for item in reopened.attribution["references"]
    )

    with pytest.raises(enm.ArgumentError, match="complete prepared system"):
        enm.refine_mode_path(restored, restraint_strength="50 kJ/mol/angstrom**2")
    with pytest.raises(enm.ArgumentError, match="covers every modeled node"):
        enm.refine_mode_path(
            restored,
            permuted,
            atom_map=np.full(len(mapping), -1),
            restraint_strength="50 kJ/mol/angstrom**2",
        )


def test_reopened_adaptive_refinement_drives_and_seeds_windows(tmp_path):
    pytest.importorskip("openmm")
    pytest.importorskip("lindelint")
    prepared = _alanine_dipeptide()
    atoms = np.arange(msm.get(prepared, n_atoms=True))[::-1]
    model = enm.AnisotropicNetworkModel(
        prepared, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    displacement = enm.traverse_modes(
        model,
        [0, 2],
        weights=[1, -0.5],
        amplitude="0.3 angstrom",
        steps_per_direction=1,
        direction="positive",
        output_selection=None,
    )
    endpoint = msm.extract(displacement.molecular_system, structure_indices=1)
    with enm.attribution():
        path = enm.adaptive_anm(
            model,
            endpoint,
            n_modes=6,
            step_size="0.07 angstrom",
            max_steps=4,
            tolerance="0.01 angstrom",
        )
        refined = enm.refine_mode_path(
            path,
            msm.permute_atoms(prepared, atoms),
            atom_map=atoms[path.source_atoms],
            restraint_strength="50 kJ/mol/angstrom**2",
            initialization="lindelint",
            refinement_platform="Reference",
        )
    refinement = tmp_path / "adaptive-refined.npz"
    refined.save(refinement)
    refined = enm.RefinedModePath.load(refinement)
    knots = _coordinates(refined.targets.molecular_system)
    assert len(knots) == 5
    midpoint = 0.5 * (knots[0] + knots[-1])
    assert np.linalg.norm(knots[2] - midpoint) > 1e-5
    assert refined.converged.all()

    options = dict(
        steps_per_interval=7,
        steps_per_update=4,
        hold_steps=3,
        release_steps=3,
        seed=17,
        platform="Reference",
    )
    for reverse in (False, True):
        expected = knots[::-1] if reverse else knots
        with enm.attribution():
            guided = enm.drive_mode_path(refined, reverse=reverse, **options)
        np.testing.assert_array_equal(
            guided.integration_steps, [0, 4, 7, 11, 14, 18, 21, 25, 28, 31, 34]
        )
        np.testing.assert_array_equal(guided.stages[-2:], ["hold", "release"])
        centers = puw.get_value(guided.target_coordinates, to_unit="nm")
        np.testing.assert_array_equal(centers[:9:2], expected)
        np.testing.assert_allclose(
            centers[1:9:2], expected[:-1] + 4 / 7 * np.diff(expected, axis=0)
        )
        np.testing.assert_array_equal(centers[-2:], expected[[-1, -1]])
        xyz = _coordinates(guided.molecular_system)
        start = -1 if reverse else 0
        np.testing.assert_array_equal(
            xyz[0], _coordinates(refined.molecular_system)[start]
        )
        squared_distance = np.sum(
            (xyz[:, guided.node_indices_on_output] - centers) ** 2, axis=(1, 2)
        )
        np.testing.assert_allclose(
            puw.get_value(guided.target_rms_error, to_unit="nm"),
            np.sqrt(squared_distance / len(path.source_atoms)),
        )
        bias = puw.get_value(guided.restraint_energy, to_unit="kJ/mol")
        np.testing.assert_allclose(bias[:-1], 2500 * squared_distance[:-1])
        assert bias[-1] == 0.0

        archive = tmp_path / f"adaptive-guided-{reverse}.npz"
        guided.save(archive)
        with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
            loaded = enm.GuidedModePath.load(archive)
        np.testing.assert_allclose(
            puw.get_value(loaded.target_coordinates, to_unit="nm"), centers
        )
        assert loaded.coefficients is None and loaded.realized_coefficients is None
        assert loaded.attribution == guided.attribution
        assert loaded.targets.attribution == path.attribution
        assert loaded.parameters["source_refinement_attribution"] == refined.attribution
        np.testing.assert_array_equal(
            loaded.source_atom_indices, refined.source_atom_indices
        )

    windows = [0, 2, 4]
    with enm.attribution():
        umbrella = enm.sample_umbrella(
            refined,
            window_structure_indices=windows,
            equilibration_steps=2,
            production_steps=6,
            sample_stride=2,
            seed=23,
            platform="Reference",
        )
    np.testing.assert_array_equal(umbrella.sample_counts, [3, 3, 3])
    archive = tmp_path / "adaptive-umbrella.npz"
    umbrella.save(archive)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        loaded = enm.UmbrellaSamples.load(archive)
    np.testing.assert_array_equal(loaded.window_structure_indices, windows)
    np.testing.assert_array_equal(
        loaded.source_atom_indices, refined.source_atom_indices
    )
    centers = puw.get_value(loaded.centers, to_unit="nm")
    assert np.all(np.diff(centers) > 0)
    first = msm.extract(refined.targets.molecular_system, structure_indices=0)
    last = msm.extract(refined.targets.molecular_system, structure_indices=4)
    sampled = msm.native.Structures(
        coordinates=puw.quantity(
            _coordinates(loaded.molecular_system)[:, loaded.node_indices_on_output],
            "nm",
        )
    )
    distances = [
        puw.get_value(
            msm.structure.get_least_rmsd(
                sampled,
                selection="all",
                reference_molecular_system=reference,
                reference_selection="all",
                reference_structure_index=0,
                parallel=False,
            ),
            to_unit="nm",
        )
        for reference in (first, last)
    ]
    cv = (distances[0] ** 2 - distances[1] ** 2) / (4 * centers[-1])
    np.testing.assert_allclose(
        puw.get_value(loaded.reaction_coordinate, to_unit="nm"), cv, atol=1e-12
    )
    np.testing.assert_allclose(
        puw.get_value(loaded.bias_energies, to_unit="kJ/mol"),
        2500 * (cv[None, :] - centers[:, None]) ** 2,
    )
    np.testing.assert_allclose(loaded.reduced_potentials, umbrella.reduced_potentials)
    assert loaded.attribution == umbrella.attribution
    assert loaded.targets.attribution == path.attribution
    assert loaded.parameters["source_refinement_attribution"] == refined.attribution


def test_refined_path_uses_explicit_mapping_and_reports_force_convergence(tmp_path):
    pytest.importorskip("openmm")
    pytest.importorskip("lindelint")
    source = _alanine_dipeptide()
    original = _coordinates(source).copy()
    model = enm.AnisotropicNetworkModel(
        source, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    geometric = enm.traverse_modes(
        model,
        [0, 2],
        amplitude="0.2 angstrom",
        weights=[1, -0.5],
        steps_per_direction=2,
        output_selection=None,
    )
    count = original.shape[1]
    permuted = msm.permute_atoms(source, np.arange(count)[::-1])
    source_to_output = count - 1 - geometric.atom_indices
    mapped = np.full(count, -1)
    mapped[source_to_output] = np.arange(len(source_to_output))
    native_map = dict(
        schema="molsysmt.atom_map@1",
        n_source_atoms=len(source_to_output),
        n_output_atoms=count,
        source_to_output_atom_indices=source_to_output,
        output_to_source_atom_indices=mapped,
    )

    with enm.attribution():
        result = enm.refine_mode_path(
            geometric,
            permuted,
            atom_map=native_map,
            restraint_strength="50 kJ/mol/angstrom**2",
            initialization="lindelint",
            refinement_platform="Reference",
        )
    np.testing.assert_array_equal(result.atom_map, source_to_output)
    np.testing.assert_array_equal(result.node_indices_on_output, source_to_output)
    np.testing.assert_array_equal(result.parent_structure_indices, [1, 2, -1, 2, 3])
    np.testing.assert_array_equal(
        result.source_atom_indices[source_to_output], model.atom_indices
    )
    assert np.count_nonzero(result.source_atom_indices == -1) == count - model.n_nodes
    np.testing.assert_array_equal(_coordinates(source), original)
    np.testing.assert_array_equal(_coordinates(permuted), original[:, ::-1])
    assert result.converged.all()
    assert result.parameters["restraint_strength"]["value"] == pytest.approx(5000)
    if is_installed("ackredit"):
        assert result.attribution["ackredit"]
    references = {item["id"] for item in result.attribution["references"]}
    assert "doi:10.1007/BF01589116" in references
    assert any(reference.startswith("software:lindelint:") for reference in references)
    assert any(reference.startswith("software:openmm:") for reference in references)

    target = _coordinates(geometric.molecular_system)
    achieved = _coordinates(result.molecular_system)[:, source_to_output]
    deviation = np.sum((achieved - target) ** 2, axis=(1, 2))
    np.testing.assert_allclose(
        puw.get_value(result.target_rms_error, to_unit="nm"),
        np.sqrt(deviation / model.n_nodes),
        atol=1e-14,
    )
    np.testing.assert_allclose(
        puw.get_value(result.restraint_energy, to_unit="kJ/mol"),
        2500 * deviation,
        atol=1e-9,
    )

    path = tmp_path / "refined-path.npz"
    result.save(path)
    expected_coordinates = _coordinates(result.molecular_system)
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        restored = enm.RefinedModePath.load(path)
        np.testing.assert_allclose(
            _coordinates(restored.molecular_system),
            expected_coordinates,
            rtol=0,
            atol=1e-13,
        )
        np.testing.assert_array_equal(restored.atom_map, source_to_output)
        np.testing.assert_array_equal(
            restored.targets.mode_directions, geometric.mode_directions
        )
        np.testing.assert_allclose(
            puw.get_value(restored.restraint_energy, to_unit="kJ/mol"), 2500 * deviation
        )
        assert restored.parameters == result.parameters
        assert restored.attribution == result.attribution

    capped = enm.refine_mode_path(
        geometric,
        source,
        atom_map=geometric.atom_indices,
        restraint_strength="0 kJ/mol/nm**2",
        initialization="previous",
        force_tolerance="1e-6 kJ/mol/nm",
        max_iterations=1,
        refinement_platform="Reference",
    )
    assert not capped.converged.any()
    np.testing.assert_array_equal(
        puw.get_value(capped.restraint_energy, to_unit="kJ/mol"), 0.0
    )

    with pytest.raises(enm.ArgumentError, match="covers every modeled node"):
        enm.refine_mode_path(
            geometric,
            source,
            atom_map=np.full(model.n_nodes, -1),
            restraint_strength="5000 kJ/mol/nm**2",
            refinement_platform="Reference",
        )

    alternate = msm.copy(source)
    state = alternate.chemical_states.append_state()
    msm.set(alternate, structure_chemical_state_index=[state])
    with pytest.raises(enm.ArgumentError, match="mechanics reference state"):
        enm.refine_mode_path(
            geometric,
            alternate,
            atom_map=geometric.atom_indices,
            restraint_strength="5000 kJ/mol/nm**2",
            refinement_platform="Reference",
        )
