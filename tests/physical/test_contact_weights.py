"""Stable inspection of the scalar weights used by a contact build."""

import numpy as np
import pytest

import elastnetmt as enm


@pytest.mark.parametrize(
    "cls",
    [enm.ElasticNetworkModel, enm.GaussianNetworkModel, enm.AnisotropicNetworkModel],
)
def test_contact_weights_use_prepared_edges_and_source_ids(network_pdb, cls):
    def law(distances, pairs):
        i, j = pairs.T
        return np.where((i + j) == 6, 0.0, (i + j + 1) / 2)

    model = cls(
        network_pdb,
        selection="atom_index in [0,2,3,6]",
        cutoff="all",
        spring=law,
        pbc=False,
    )
    np.testing.assert_array_equal(model.atom_indices, [0, 2, 3, 6])
    expected = np.array(
        [[0, 1.5, 2, 0], [1.5, 0, 3, 4.5], [2, 3, 0, 5], [0, 4.5, 5, 0]]
    )
    weights = model.contact_weights
    np.testing.assert_array_equal(weights, expected)
    np.testing.assert_array_equal(model.contacts, weights > 0)
    assert not weights.flags.writeable
    with pytest.raises(ValueError):
        weights[0, 1] = 0
    weights.flags.writeable = True
    weights[0, 1] = 0
    np.testing.assert_array_equal(model.contact_weights, expected)
    model.spring = -1
    with pytest.raises(enm.ArgumentError):
        model.calculate_contacts()
    np.testing.assert_array_equal(model.contact_weights, expected)
    model.spring = 3
    np.testing.assert_array_equal(model.contact_weights, expected)
    model.calculate_contacts(cutoff="5.1 angstrom")
    np.testing.assert_array_equal(model.contact_weights, 3 * model.contacts)


@pytest.mark.parametrize(
    "spring",
    [
        enm.InversePowerSpring(),
        enm.MultiscaleSpring(length_scales=("8 angstrom",), scales=(1,)),
    ],
)
def test_scalar_edge_sum_and_directional_blocks(network_pdb, spring):
    model = enm.AnisotropicNetworkModel(
        network_pdb, cutoff="all", spring=spring, pbc=False
    )
    w = model.contact_weights
    matrix = model.get_force_constant_matrix()
    np.testing.assert_allclose(w.sum(), np.trace(matrix), rtol=1e-13)
    blocks = matrix.reshape(model.n_nodes, 3, model.n_nodes, 3)
    np.testing.assert_allclose(
        np.triu(w, 1), -np.triu(np.trace(blocks, axis1=1, axis2=3), 1), atol=1e-14
    )


def test_contact_weights_on_single_node(network_pdb):
    model = enm.ElasticNetworkModel(network_pdb, selection="atom_index==0")
    np.testing.assert_array_equal(model.contact_weights, [[0.0]])
