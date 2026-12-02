import numpy as np
from molsysmt.native import MolSys, Structures

import elastnetmt as enm


def test_empirical_comparison_uses_the_mapped_atom_order(network_pdb, tmp_path):
    import molsysmt as msm

    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    coords = enm.pyunitwizard.get_value(
        msm.get(model.molecular_system, coordinates=True)[0], to_unit="nm"
    )
    deltas = np.zeros((4, len(coords), 3))
    deltas[:, 3, 0] = [-0.06, 0.06, 0, 0]
    deltas[:, 4, 2] = [0, 0, -0.11, 0.11]
    order = np.array([4, 6, 1, 0, 3, 7, 2, 5])
    rotation = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])
    ensemble = MolSys(n_atoms=len(coords))
    ensemble.structures = Structures(
        coordinates=enm.pyunitwizard.quantity(
            (coords + deltas)[:, order] @ rotation + [2, 3, 4], "nm"
        )
    )
    nodes = [4, 1, 3]
    kwargs = dict(
        atom_map=dict(enumerate(np.argsort(order).tolist())),
        alignment_nodes=[0, 1, 2],
        nodes=nodes,
    )
    report = enm.compare_empirical_dynamics(model, ensemble, **kwargs)
    np.testing.assert_array_equal(report.target_atom_indices, np.argsort(order)[nodes])
    np.testing.assert_allclose(
        report.observed_variance_nm2,
        deltas[:, nodes].var(axis=0).sum(axis=1),
        atol=1e-14,
    )
    assert report.rmsip > 0.99
    assert report.parameters["captured_variance_fraction"] > 0.99
    report.save(tmp_path / "empirical.npz")
    reopened = enm.EmpiricalComparison.load(tmp_path / "empirical.npz")
    np.testing.assert_array_equal(
        reopened.observed_variance_nm2, report.observed_variance_nm2
    )
    np.testing.assert_array_equal(reopened.observed_basis, report.observed_basis)
    assert reopened.attribution == report.attribution

    gaussian = enm.GaussianNetworkModel(network_pdb, selection="all", pbc=False)
    profile = enm.compare_empirical_dynamics(gaussian, ensemble, **kwargs)
    np.testing.assert_allclose(
        profile.observed_variance_nm2, report.observed_variance_nm2
    )
    assert profile.rmsip is None
    assert profile.profile_rmse >= 0


def test_convergence_reuses_the_same_modal_prefixes(network_pdb):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    pairs = [[0, 1], [0, 3]]
    result = enm.mode_convergence(model, [2, 4, 8], pairs=pairs)
    for index, count in enumerate(result["mode_windows"]):
        np.testing.assert_allclose(
            result["distance_variance"][index],
            model.get_distance_fluctuations(pairs, n_modes=count),
        )
        np.testing.assert_allclose(
            result["pair_stiffness"][index],
            model.get_pair_stiffness(pairs, n_modes=count),
        )
    assert np.all(np.diff(result["fluctuations"], axis=0) >= 0)
    assert result["parameters"]["reference_is_complete"] is False
    assert result["relative_errors"]["distance_variance"][-1] == 0
    assert result["converged_windows"]["distance_variance"] in (2, 4, 8)


def test_modal_pair_stiffness_matches_weighted_sum(network_pdb):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    matrix = model.get_force_constant_matrix()
    values, vectors = np.linalg.eigh(matrix)
    values = values[6:11]
    vectors = vectors[:, 6:11].reshape(-1, 3, len(values))
    xyz = model._coordinates()
    direction = xyz[3] - xyz[0]
    direction /= np.linalg.norm(direction)
    weights = np.abs(direction @ (vectors[3] - vectors[0])) / np.sqrt(values)
    np.testing.assert_allclose(
        model.get_modal_pair_stiffness([[0, 3]], n_modes=5),
        [np.dot(weights, values) / weights.sum()],
        rtol=1e-12,
    )
