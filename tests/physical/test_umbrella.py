"""Physical and IO controls for fixed-center umbrella sampling."""

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt.umbrella import _calibrate, _read_cv, _umbrella_force, _window_centers


def test_aligned_endpoint_bias_matches_analytic_distance_and_force():
    openmm = pytest.importorskip("openmm")
    first = np.array([[0.0, 0.0, 0.0], [0.3, 0.0, 0.0]])
    last = np.array([[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]])
    centers, distance = _calibrate(np.stack((first, last)), 1e-10)
    np.testing.assert_allclose(centers, [-0.05, 0.05], atol=1e-14)
    system = openmm.System()
    for _ in range(2):
        system.addParticle(12)
    system.addForce(_umbrella_force(first, last, [0, 1], distance, 1200))
    bias = system.getForce(0)
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(
        system, integrator, openmm.Platform.getPlatformByName("Reference")
    )
    context.setParameter("enm_umbrella_center", 0.01)
    original = np.array([[0.0, 0.0, 0.0], [0.46, 0.0, 0.0]])
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    expected = np.array([[12.0, 0.0, 0.0], [-12.0, 0.0, 0.0]])
    for transform in (np.eye(3), rotation):
        xyz = original @ transform + [0.25, 0.5, 0.75]
        msm.set(context, coordinates=puw.quantity(xyz[None], "nm"))
        state = context.getState(getEnergy=True, getForces=True)
        assert _read_cv(bias, context, distance) == pytest.approx(0.030)
        assert puw.get_value(
            state.getPotentialEnergy(), to_unit="kJ/mol"
        ) == pytest.approx(0.24)
        np.testing.assert_allclose(
            puw.get_value(state.getForces(asNumpy=True), to_unit="kJ/mol/nm"),
            expected @ transform,
            rtol=0,
            atol=1e-10,
        )


def test_window_selection_rejects_repeated_or_backtracking_centers():
    knots = np.zeros((5, 2, 3))
    knots[:, 1, 0] = [0.3, 0.44, 0.41, 0.44, 0.5]
    centers, _ = _window_centers(knots, [0, 1, 4])
    np.testing.assert_allclose(centers, [-0.05, 0.02, 0.05], atol=1e-14)
    for windows in ([0, 1, 2, 4], [0, 1, 3, 4]):
        with pytest.raises(enm.ArgumentError, match="strictly increasing and distinct"):
            _window_centers(knots, windows)


def test_windows_are_independent_and_archive_preserves_cross_energies(
    tmp_path, monkeypatch
):
    pytest.importorskip("openmm")
    source = msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"]
    model = enm.AnisotropicNetworkModel(
        source, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    geometric = enm.traverse_modes(
        model, [0, 2], amplitude="0.2 angstrom", steps_per_direction=2
    )
    refined = enm.refine_mode_path(
        geometric,
        restraint_strength="20000 kJ/mol/nm**2",
        refinement_platform="Reference",
    )
    assignments = []
    set_coordinates = msm.set

    def counted_set(system, *args, **kwargs):
        if "coordinates" in kwargs and msm.get_form(system) == "openmm.Context":
            assignments.append(system.getStepCount())
        return set_coordinates(system, *args, **kwargs)

    monkeypatch.setattr(msm, "set", counted_set)
    result = enm.sample_umbrella(
        refined,
        window_structure_indices=[0, 2, 4],
        equilibration_steps=10,
        production_steps=20,
        sample_stride=5,
        platform="Reference",
        seed=7,
    )
    assert assignments == [0, 0, 0]
    continuous = enm.sample_umbrella(
        refined,
        window_structure_indices=[0, 2, 4],
        equilibration_steps=0,
        production_steps=30,
        sample_stride=5,
        platform="Reference",
        seed=7,
    )
    assert assignments == [0] * 6
    # Keeping the two initial observations must not change the remaining run.
    for sample in (result, continuous):
        assert sample.parameters["integration_route"] == (
            "molsysmt.molecular_dynamics.run_steps"
            if hasattr(getattr(msm, "molecular_dynamics", None), "run_steps")
            else "openmm.Integrator.step"
        )
    np.testing.assert_allclose(
        puw.get_value(result.reaction_coordinate, to_unit="nm").reshape(3, 4),
        puw.get_value(continuous.reaction_coordinate, to_unit="nm").reshape(3, 6)[
            :, 2:
        ],
        rtol=0,
        atol=1e-12,
    )
    np.testing.assert_array_equal(result.sample_counts, [4, 4, 4])
    np.testing.assert_array_equal(result.integration_steps, np.tile([5, 10, 15, 20], 3))
    np.testing.assert_allclose(
        puw.get_value(msm.get(result.molecular_system, time=True), to_unit="ps"),
        result.integration_steps * 0.001,
    )
    centers = puw.get_value(result.centers, to_unit="nm")
    cv = puw.get_value(result.reaction_coordinate, to_unit="nm")
    np.testing.assert_allclose(
        puw.get_value(result.bias_energies, to_unit="kJ/mol"),
        10000 * (cv[None, :] - centers[:, None]) ** 2,
    )
    assert result.reduced_potentials.shape == (3, 12)
    assert "doi:10.1016/0021-9991(77)90121-8" in {
        item["id"] for item in result.attribution["references"]
    }
    path = tmp_path / "umbrella.npz"
    result.save(path)
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        loaded = enm.UmbrellaSamples.load(path)
        np.testing.assert_allclose(result.reduced_potentials, loaded.reduced_potentials)
        np.testing.assert_array_equal(
            result.node_indices_on_output, loaded.node_indices_on_output
        )
        assert loaded.attribution == result.attribution
    with pytest.raises(enm.ArgumentError, match="at least 12"):
        enm.sample_umbrella(
            refined,
            window_structure_indices=[0, 2, 4],
            equilibration_steps=0,
            production_steps=20,
            sample_stride=5,
            max_structures=11,
        )
