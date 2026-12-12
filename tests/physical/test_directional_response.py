"""Reference forces, matched geometry, and portable directional results."""

from importlib.resources import files

import molsysmt as msm
import numpy as np
import pytest
from molsysmt.native import MolSys, Structures

import elastnetmt as enm


def system(coordinates):
    obj = MolSys(n_atoms=len(coordinates))
    obj.structures = Structures(
        coordinates=enm.pyunitwizard.quantity([coordinates], "nm")
    )
    return obj


def test_relaxed_contact_fit_uses_only_physical_springs_on_reordered_axis():
    model = enm.AnisotropicNetworkModel(
        msm.systems["Trp-Cage"]["1l2y.pdb"], pbc=False, cutoff="10 angstroms"
    )
    axis = [15, 0, 17, 6, 8, 9, 11, 13, 2, 19]
    spectrum = model.get_relaxed_modes(axis, 3)
    target = enm.pyunitwizard.quantity(np.ones((len(axis), 3)), "nm")
    xyz = model._coordinates()[axis]
    pairs = np.transpose(np.triu_indices(len(axis), k=1))
    expected = pairs[np.linalg.norm(xyz[pairs[:, 0]] - xyz[pairs[:, 1]], axis=1) < 1.0]
    all_contacts = enm.fit_contact_forces(spectrum, target)
    assert {tuple(sorted(p)) for p in all_contacts.source_atom_pairs} == {
        tuple(sorted(p)) for p in spectrum.atom_indices[expected]
    }
    np.testing.assert_array_equal(
        enm.fit_contact_forces(spectrum, target, pairs=[[7, 0]]).source_atom_pairs,
        spectrum.atom_indices[[[7, 0]]],
    )
    with pytest.raises(enm.ArgumentError, match="active contacts"):
        enm.fit_contact_forces(spectrum, target, pairs=[[0, 1]])


def test_contact_force_fit_recovers_equal_and_opposite_force(network_pdb, tmp_path):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    xyz = model._coordinates()
    direction = xyz[2] - xyz[0]
    direction /= np.linalg.norm(direction)
    receivers = [4, 1, 2, 3]
    strength = -1.7
    displacement = model.respond_to_force(
        [-strength * direction, strength * direction],
        sources=[0, 2],
        receivers=receivers,
    )
    result = enm.fit_contact_forces(
        model,
        enm.pyunitwizard.quantity(displacement, "nm"),
        pairs=[[0, 2], [2, 0]],
        receivers=receivers,
        batch_size=1,
    )
    np.testing.assert_allclose(result.signed_forces, [strength, strength], atol=1e-11)
    np.testing.assert_allclose(result.overlap, [1, 1], atol=1e-12)
    np.testing.assert_allclose(result.residual_rms_nm, [0, 0], atol=1e-12)
    archive = tmp_path / "contact-forces.npz"
    result.save(archive)
    restored = enm.load_result(archive)
    np.testing.assert_array_equal(restored.source_atom_pairs, result.source_atom_pairs)
    np.testing.assert_array_equal(restored.signed_forces, result.signed_forces)
    assert restored.parameters == result.parameters


def test_rank_one_directional_fit_preserves_the_unattainable_residual(network_pdb):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    factors, _ = model._spectral_factors(1)
    amplitude = np.zeros(3 * model.n_nodes)
    amplitude[0] = 1
    unit_target = amplitude - factors[:, 0] * (
        factors[0, 0] / np.sum(factors[:, 0] ** 2)
    )
    unit_target /= np.linalg.norm(unit_target)
    fit = enm.fit_directional_response(
        model,
        enm.pyunitwizard.quantity(unit_target.reshape(-1, 3), "nm"),
        n_modes=1,
    )
    np.testing.assert_array_equal(fit.rank, np.ones(model.n_nodes, dtype=int))
    np.testing.assert_allclose(fit.overlap, 0, atol=1e-13)
    np.testing.assert_allclose(
        fit.residual_rms_nm, 1 / np.sqrt(model.n_nodes), atol=1e-13
    )


def test_zero_receiver_block_has_no_fitted_force(network_pdb, monkeypatch):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    model.get_eigenvalues()
    # An exactly stationary receiver in the retained modal window gives a
    # zero block regardless of the source's motion.
    factor = np.ones((3 * model.n_nodes, 1))
    receiver = model.n_nodes - 1
    factor[3 * receiver :] = 0.0
    monkeypatch.setattr(model, "_spectral_factors", lambda n_modes: (factor, 1))
    fit = enm.fit_directional_response(
        model,
        enm.pyunitwizard.quantity([[0.03, 0.04, 0.0]], "nm"),
        receivers=[receiver],
        sources=[0, 1],
        n_modes=1,
    )
    np.testing.assert_array_equal(fit.rank, [0, 0])
    np.testing.assert_array_equal(fit.forces, np.zeros((2, 3)))
    np.testing.assert_array_equal(fit.overlap, [0, 0])
    np.testing.assert_array_equal(fit.gain, [0, 0])
    assert np.isnan(fit.directions).all()
    np.testing.assert_allclose(fit.residual_rms_nm, [0.05, 0.05], atol=1e-15)


def test_directional_force_and_inverse_match_dense_reference(network_pdb, tmp_path):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    sources, receivers = [5, 0], [7, 1, 2, 3]
    forces = np.arange(12, dtype=float).reshape(2, 2, 3) / 3 - 1
    scan = enm.directional_response(
        model,
        forces,
        sources=sources,
        receivers=receivers,
        include_vectors=True,
        batch_size=1,
    )
    inverse = np.linalg.pinv(model.get_force_constant_matrix(), hermitian=True)
    blocks = inverse.reshape(model.n_nodes, 3, model.n_nodes, 3)
    for index, source in enumerate(sources):
        expected = np.einsum(
            "ras,ts->tra", blocks[receivers, :, source, :], forces[index]
        )
        np.testing.assert_allclose(scan.displacements[index], expected, atol=1e-11)
        for trial, force in enumerate(forces[index]):
            separate = model.respond_to_force(
                [force], sources=[source], receivers=receivers
            )
            np.testing.assert_allclose(
                scan.displacements[index, trial], separate, atol=1e-12
            )
    np.testing.assert_allclose(scan.norms, np.linalg.norm(scan.displacements, axis=-1))
    np.testing.assert_array_equal(scan.receiver_atoms, model.atom_indices[receivers])
    path = tmp_path / "response.npz"
    scan.save(path)
    reopened = enm.DirectionalResponse.load(path)
    np.testing.assert_array_equal(reopened.displacements, scan.displacements)
    assert reopened.attribution == scan.attribution

    target = enm.pyunitwizard.quantity(scan.displacements[0, 0], "nm")
    fit = enm.fit_directional_response(
        model, target, sources=sources, receivers=receivers
    )
    np.testing.assert_allclose(fit.forces[0], forces[0, 0], atol=1e-11)
    assert fit.overlap[0] == pytest.approx(1.0)
    assert fit.residual_rms_nm[0] < 1e-11
    path = tmp_path / "fit.npz"
    fit.save(path)
    result = enm.DirectionalForceFit.load(path)
    np.testing.assert_array_equal(result.rank, fit.rank)
    np.testing.assert_array_equal(result.forces, fit.forces)
    assert result.attribution == fit.attribution
    with pytest.raises(enm.ArgumentError, match="nonzero"):
        enm.fit_directional_response(
            model,
            enm.pyunitwizard.quantity(np.zeros((4, 3)), "nm"),
            receivers=receivers,
        )


def test_target_alignment_preserves_permuted_receiver_mapping():
    xyz = np.array([[0, 0, 0], [0.2, 0, 0], [0, 0.3, 0], [0, 0, 0.4], [0.2, 0.1, 0.3]])
    model = enm.AnisotropicNetworkModel(
        system(xyz), selection="all", cutoff="all", pbc=False
    )
    offsets = np.zeros_like(xyz)
    offsets[3:] = [[0.01, -0.02, 0.03], [-0.015, 0.02, 0]]
    permuted = [4, 2, 0, 3, 1]
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    target = system((xyz + offsets)[permuted] @ rotation + [1.0, -2.0, 0.5])
    result = enm.fit_directional_response(
        model,
        target_system=target,
        atom_map=dict(zip(permuted, range(5), strict=True)),
        alignment_nodes=[2, 0, 1],
        receivers=[4, 3],
        sources=[0],
    )
    np.testing.assert_allclose(result.target_nm, offsets[[4, 3]], atol=1e-14)
    assert result.parameters["target_receiver_atoms"] == [0, 3]


def test_sparse_directional_fit_includes_orthogonal_residual():
    path = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    model = enm.AnisotropicNetworkModel(
        path, cutoff="12 angstroms", pbc=False
    ).get_low_modes(6)
    receivers = [6, 0, 5, 20]
    directions = np.array([[0.2, -0.1, 0.4]])
    target = np.arange(12, dtype=float).reshape(4, 3) * 0.001
    scan = enm.directional_response(model, directions, sources=[2], receivers=receivers)
    assert scan.displacements is None
    basis = enm.directional_response(
        model, np.eye(3), sources=[2], receivers=receivers, include_vectors=True
    )
    operator = basis.displacements[0].reshape(3, -1).T
    expected, _, rank, _ = np.linalg.lstsq(operator, target.ravel(), rcond=1e-12)
    fit = enm.fit_directional_response(
        model, enm.pyunitwizard.quantity(target, "nm"), sources=[2], receivers=receivers
    )
    np.testing.assert_allclose(fit.forces[0], expected, rtol=1e-10, atol=1e-12)
    assert fit.rank[0] == rank
    assert fit.residual_rms_nm[0] == pytest.approx(
        np.linalg.norm(operator @ expected - target.ravel()) / 2
    )


@pytest.mark.parametrize("unit", ["kJ/(mol*nm)", "kJ/(mol*angstrom)", "ps"])
def test_normalized_forces_reject_physical_quantities(network_pdb, unit):
    model = enm.AnisotropicNetworkModel(network_pdb, pbc=False)
    with enm.pyunitwizard.context(standard_units=["angstrom", "ns", "kcal/mol"]):
        vector = enm.pyunitwizard.quantity([[1.0, 0.0, 0.0]], unit)
        for forces in (vector, [vector[0]]):
            with pytest.raises(enm.ArgumentError, match="forces"):
                model.respond_to_force(forces, sources=[0])
            with pytest.raises(enm.ArgumentError, match="forces"):
                enm.directional_response(model, forces, sources=[0])
            with pytest.raises(enm.ArgumentError, match="forces"):
                enm.sample_force_response(
                    model, forces, sources=[0], amplitudes="1 angstrom"
                )
    assert model.hessian_matrix is None
