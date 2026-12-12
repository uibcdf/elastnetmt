"""Small analytic networks verify invariants independent of protein correlations."""

import molsysmt as msm
import numpy as np
import pytest

from elastnetmt import AnisotropicNetworkModel, GaussianNetworkModel
from elastnetmt import pyunitwizard as puw


@pytest.mark.parametrize("engine", ["vectorized", "rust"])
def test_kirchhoff_is_a_symmetric_graph_laplacian(network_pdb, engine):
    model = GaussianNetworkModel(network_pdb, engine=engine)
    eigenvalues = model.get_eigenvalues()
    matrix = model.kirchhoff_matrix
    np.testing.assert_allclose(matrix, matrix.T)
    np.testing.assert_allclose(matrix.sum(axis=1), 0, atol=1e-12)
    np.testing.assert_allclose(eigenvalues[0], 0, atol=1e-12)
    assert np.all(eigenvalues[1:] > 0)
    expected = np.diag(np.linalg.pinv(matrix, hermitian=True))
    np.testing.assert_allclose(model.get_b_factors(), expected, atol=1e-12)


@pytest.mark.parametrize("engine", ["vectorized", "rust"])
def test_hessian_has_six_rigid_modes_and_symmetric_blocks(network_pdb, engine):
    model = AnisotropicNetworkModel(network_pdb, engine=engine)
    values = model.get_eigenvalues(include_rigid_modes=True)
    np.testing.assert_allclose(model.hessian_matrix, model.hessian_matrix.T, atol=1e-12)
    np.testing.assert_allclose(values[:6], 0, atol=1e-12)
    assert np.all(values[6:] > 0)
    for axis in range(3):
        displacement = np.tile(np.eye(3)[axis], model.n_nodes)
        np.testing.assert_allclose(model.hessian_matrix @ displacement, 0, atol=1e-12)


@pytest.mark.parametrize("engine", ["vectorized", "rust"])
def test_anm_spectrum_is_invariant_to_rotation_and_translation(network_pdb, engine):
    original = AnisotropicNetworkModel(network_pdb, engine=engine)
    expected = original.get_eigenvalues()
    system = msm.copy(original.molecular_system)
    coordinates = puw.get_value(msm.get(system, coordinates=True), to_unit="nanometers")
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    transformed = coordinates @ rotation + [2, -3, 4]
    msm.set(system, coordinates=puw.quantity(transformed, "nanometers"))
    model = AnisotropicNetworkModel(system, engine=engine)
    np.testing.assert_allclose(model.get_eigenvalues(), expected, atol=1e-12)


@pytest.mark.parametrize("engine", ["vectorized", "rust"])
def test_gnm_predictions_are_invariant_to_application_units(network_pdb, engine):
    values = []
    for units in (["nm", "ps", "kJ/mol"], ["angstroms", "ns", "kcal/mol"]):
        with puw.context(standard_units=units):
            model = GaussianNetworkModel(network_pdb, engine=engine)
            model.fit_to_experimental_b_factors()
            values.append(model.get_b_factors())
    np.testing.assert_allclose(*values)


def test_pending_spring_cannot_relabel_prepared_results(network_pdb):
    from elastnetmt import ArgumentError

    model = GaussianNetworkModel(network_pdb, pbc=False)
    original = model.perturbation_response()
    for cached in (
        model.get_eigenvalues(),
        model.get_eigenvectors(),
        model.kirchhoff_matrix,
    ):
        with pytest.raises(ValueError):
            cached[0] = 0
    model.spring = 2.0
    pending = model.perturbation_response()
    assert pending.metadata["spring"] == original.metadata["spring"]
    assert model.solve_modes(1).spring_parameters == original.metadata["spring"]
    np.testing.assert_array_equal(pending.raw, original.raw)
    model.calculate_contacts()
    updated = model.perturbation_response()
    assert updated.metadata["spring"]["weight"] == 2.0
    np.testing.assert_allclose(updated.raw, original.raw / 4, atol=1e-14)
    model.spring = -1.0
    with pytest.raises(ArgumentError):
        model.calculate_contacts()
    assert model.spring_parameters == updated.metadata["spring"]
    np.testing.assert_array_equal(model.perturbation_response().raw, updated.raw)


def test_contact_and_weight_snapshots_are_independent(network_pdb):
    model = GaussianNetworkModel(network_pdb, pbc=False)
    with pytest.raises(ValueError):
        model.contacts[-1, :] = False
    with pytest.raises(ValueError):
        model.atom_indices[0] = 7
    weights = np.full(model.contacts.sum() // 2, 2.0)
    weighted = GaussianNetworkModel(network_pdb, pbc=False, spring=lambda *_: weights)
    weights[:] = 3.0
    np.testing.assert_allclose(
        weighted.get_force_constant_matrix(), 2 * model.get_force_constant_matrix()
    )
    np.testing.assert_allclose(
        weighted.get_low_modes(1).get_eigenvalues(), weighted.get_eigenvalues()[1:2]
    )


def test_weight_callback_preserves_dimensionless_values_only(network_pdb):
    from elastnetmt import ArgumentError

    def weights(distances, pairs):
        return puw.quantity(np.full(len(pairs), 2.0), "dimensionless")

    ordinary = GaussianNetworkModel(network_pdb, spring=2.0)
    weighted = GaussianNetworkModel(network_pdb, spring=weights)
    np.testing.assert_allclose(
        weighted.get_force_constant_matrix(), ordinary.get_force_constant_matrix()
    )
    with pytest.raises(ArgumentError, match="spring"):
        GaussianNetworkModel(network_pdb, spring=lambda distances, pairs: distances)
