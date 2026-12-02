import molsysmt as msm
import numpy as np
import pytest
from molsysmt.native import MolSys, Structures

import elastnetmt as enm


def test_identical_ensemble_has_no_resolved_empirical_motion():
    model = enm.AnisotropicNetworkModel(msm.systems["Trp-Cage"]["1l2y.pdb"], pbc=False)
    ids = model.atom_indices.tolist()
    for count in (2, 3, 5):
        ensemble = msm.concatenate_structures([model.molecular_system] * count)
        with pytest.raises(enm.ArgumentError, match="nonzero variance"):
            enm.compare_empirical_dynamics(
                model, ensemble, atom_map=dict(zip(ids, ids)), n_modes=5
            )


def test_convergence_exposes_missing_sensitivity_without_masking_other_observables(
    network_pdb,
):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    report = enm.mode_convergence(model, [1, 2, 4], sources=[0], receivers=[0])
    np.testing.assert_array_equal(report["valid_counts"]["sensitivity"], [0, 0, 0])
    assert np.isnan(report["relative_errors"]["sensitivity"]).all()
    assert report["converged_windows"]["sensitivity"] is None
    np.testing.assert_array_equal(report["valid_counts"]["fluctuations"], [1, 1, 1])
    assert report["converged_windows"]["fluctuations"] in (1, 2, 4)


def test_spring_law_comparison_pairs_replicates_and_reuses_each_pca(
    network_pdb, tmp_path, monkeypatch
):
    options = dict(selection="all", pbc=False, cutoff="all")
    models = {
        "uniform": enm.AnisotropicNetworkModel(network_pdb, **options),
        "inverse": enm.AnisotropicNetworkModel(
            network_pdb, spring=enm.InversePowerSpring(), **options
        ),
    }
    xyz = models["uniform"]._coordinates()
    atom_map = dict(enumerate(range(len(xyz))))
    ensembles = {}
    rng = np.random.default_rng(1991)
    for name, count in (("first", 5), ("second", 9), ("third", 4)):
        system = MolSys(n_atoms=len(xyz))
        system.structures = Structures(
            coordinates=enm.pyunitwizard.quantity(
                xyz + rng.normal(0, 0.01, (count, *xyz.shape)), "nm"
            )
        )
        ensembles[name] = system
    expected = []
    for system in ensembles.values():
        row = []
        for model in models.values():
            result = enm.compare_empirical_dynamics(
                model, system, atom_map=atom_map, n_modes=3
            )
            row.append(
                [
                    result.profile_rmse,
                    result.rmsip,
                    result.parameters["captured_variance_fraction"],
                ]
            )
        expected.append(row)
    calls = []
    original = msm.structure.principal_component_analysis

    def pca(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(msm.structure, "principal_component_analysis", pca)
    maps = dict.fromkeys(ensembles, atom_map)
    report = enm.compare_spring_laws(
        models, ensembles, atom_maps=maps, n_modes=3, n_resamples=200, seed=18
    )
    assert len(calls) == len(ensembles)
    np.testing.assert_allclose(report.scores, expected)
    delta = report.scores - report.scores[:, :1]
    np.testing.assert_allclose(report.mean_difference, delta.mean(axis=0))
    counts = np.random.default_rng(18).multinomial(3, [1 / 3] * 3, size=200)
    expected_interval = np.quantile(
        (counts @ delta.reshape(3, -1)) / 3, [0.025, 0.975], axis=0
    ).reshape(2, 2, 3)
    np.testing.assert_allclose(report.interval, expected_interval)
    path = tmp_path / "replicates.npz"
    report.save(path)
    reopened = enm.load_result(path)
    np.testing.assert_array_equal(reopened.scores, report.scores)
    assert reopened.parameters == report.parameters
    single = enm.compare_spring_laws(
        models, {"first": ensembles["first"]}, atom_maps={"first": atom_map}, n_modes=3
    )
    assert single.interval is None and single.parameters["n_resamples"] == 0
    assert not any(
        r.get("doi") == "10.1214/aos/1176344552"
        for r in single.attribution["references"]
    )
    with pytest.raises(enm.ArgumentError, match="independent ensembles"):
        enm.compare_spring_laws(
            models, dict.fromkeys(maps, ensembles["first"]), atom_maps=maps
        )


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
