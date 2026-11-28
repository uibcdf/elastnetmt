"""Physical controls for prescribed and realized restrained mode paths."""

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
