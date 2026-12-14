"""Timing, continuity and reproducibility of a moving restraint path."""

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw


def _value(system, attribute, unit):
    return puw.get_value(msm.get(system, **{attribute: True}), to_unit=unit)


def test_guided_path_integrates_a_reversible_schedule_and_retains_velocities(
    tmp_path, monkeypatch
):
    pytest.importorskip("openmm")
    molecule = msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"]
    model = enm.AnisotropicNetworkModel(
        molecule, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    geometric = enm.traverse_modes(
        model,
        [0, 2],
        weights=[1, -0.5],
        amplitude="0.2 angstrom",
        steps_per_direction=1,
    )
    refined = enm.refine_mode_path(
        geometric,
        restraint_strength="20000 kJ/mol/nm**2",
        refinement_platform="Reference",
    )
    reference = _value(refined.molecular_system, "coordinates", "nm").copy()
    set_atom_positions = msm.set
    resets = []

    def counted_set(system, *args, **kwargs):
        if "coordinates" in kwargs and msm.get_form(system) == "openmm.Context":
            resets.append(system.getStepCount())
        return set_atom_positions(system, *args, **kwargs)

    monkeypatch.setattr(msm, "set", counted_set)
    options = dict(
        steps_per_interval=12,
        steps_per_update=5,
        hold_steps=7,
        release_steps=8,
        time_step="0.001 ps",
        temperature="300 kelvin",
        platform="Reference",
    )
    guided = enm.drive_mode_path(refined, seed=7, **options)
    assert (
        guided.parameters["restraint_energy_route"]
        == refined.parameters["restraint_energy_route"]
    )
    assert resets == [0]
    steps = np.array([0, 5, 10, 12, 17, 22, 24, 29, 31, 36, 39])
    np.testing.assert_array_equal(guided.integration_steps, steps)
    np.testing.assert_array_equal(
        guided.stages, ["initial", *["pull"] * 6, "hold", "hold", "release", "release"]
    )
    np.testing.assert_allclose(puw.get_value(guided.time, to_unit="ps"), steps * 0.001)
    targets = puw.get_value(guided.coefficients, to_unit="nm")
    np.testing.assert_array_equal(targets[[0, 3, 6]], geometric.coefficients_nm)
    np.testing.assert_allclose(
        targets[1], targets[0] + (targets[3] - targets[0]) * 5 / 12
    )
    np.testing.assert_array_equal(
        puw.get_value(guided.restraint_energy, to_unit="kJ/mol")[-2:], 0.0
    )
    coordinates = _value(guided.molecular_system, "coordinates", "nm")
    velocities = _value(guided.molecular_system, "velocities", "nm/ps")
    centers = puw.get_value(guided.target_coordinates, to_unit="nm")
    gap = coordinates[:, guided.node_indices_on_output] - centers
    np.testing.assert_allclose(
        puw.get_value(guided.target_rms_error, to_unit="nm"),
        np.sqrt(np.mean(np.sum(gap**2, axis=-1), axis=-1)),
    )
    np.testing.assert_array_equal(coordinates[0], reference[0])
    assert np.linalg.norm(coordinates[-1] - coordinates[-2]) > 0
    assert np.linalg.norm(velocities[-1]) > 0
    assert np.linalg.norm(velocities[-1] - velocities[-2]) > 0
    np.testing.assert_array_equal(
        _value(refined.molecular_system, "coordinates", "nm"), reference
    )

    repeat = enm.drive_mode_path(refined, seed=7, **options)
    np.testing.assert_allclose(
        _value(repeat.molecular_system, "coordinates", "nm"),
        coordinates,
        rtol=0,
        atol=1e-12,
    )
    backward = enm.drive_mode_path(refined, seed=8, reverse=True, **options)
    np.testing.assert_array_equal(
        puw.get_value(backward.coefficients, to_unit="nm")[[0, 3, 6]],
        geometric.coefficients_nm[::-1],
    )
    np.testing.assert_array_equal(
        _value(backward.molecular_system, "coordinates", "nm")[0], reference[-1]
    )
    assert not np.allclose(
        _value(backward.molecular_system, "velocities", "nm/ps")[0], velocities[0]
    )

    archive = tmp_path / "guided.npz"
    guided.save(archive)
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        recovered = enm.GuidedModePath.load(archive)
        np.testing.assert_allclose(
            _value(recovered.molecular_system, "velocities", "nm/ps"), velocities
        )
        np.testing.assert_array_equal(
            recovered.node_indices_on_output, refined.node_indices_on_output
        )
        assert recovered.attribution == guided.attribution
        assert (
            recovered.parameters["integration_route"]
            == guided.parameters["integration_route"]
        )
    with pytest.raises(enm.ArgumentError, match="at least 11"):
        enm.drive_mode_path(refined, max_structures=5, **options)
