"""Independent numerical controls on the sparse public spectral route."""

import numpy as np
import pytest
from molsysmt.native import MolSys, Structures

from elastnetmt import (
    AnisotropicNetworkModel,
    ArgumentError,
    DegenerateNetworkError,
    GaussianNetworkModel,
    InvalidSpectrumError,
    PerturbationResponse,
    attribution,
)
from elastnetmt import (
    pyunitwizard as puw,
)


def system(coordinates, box=None):
    coordinates = np.asarray(coordinates, dtype=float)
    source = MolSys(n_atoms=len(coordinates))
    source.structures = Structures(
        coordinates=puw.quantity(coordinates[None], "nm"),
        box=None if box is None else puw.quantity(np.asarray(box)[None], "nm"),
    )
    return source


def chain(n_nodes, **options):
    xyz = np.column_stack((np.arange(n_nodes) * 0.2, np.zeros((n_nodes, 2))))
    return GaussianNetworkModel(
        system(xyz), selection="all", cutoff="0.25 nm", pbc=False, **options
    )


def test_sparse_chain_matches_analytic_modes_and_reuses_truncated_response(tmp_path):
    count = 256
    model = chain(count, spring=2.5)
    assert model.select_mode_solver(5) == "shift-invert"
    assert model.select_mode_solver(32) == "dense"
    result = model.get_low_modes(5)
    expected = 2.5 * (2 - 2 * np.cos(np.arange(1, 6) * np.pi / count))
    np.testing.assert_allclose(result.get_eigenvalues(), expected, rtol=1e-10)
    assert result.n_zero_modes == 1
    assert result.n_available_modes == count - 1
    assert result.diagnostics.factor_entries == 2 * count - 1
    assert result.diagnostics.factor_ordering == "amd"
    assert result.diagnostics.residuals.max() < 1e-9
    assert result.diagnostics.separator > expected[-1]
    assert model._contact_matrix is None and model._eigenvalues is None

    response = result.perturbation_response(sources=[42, 10], receivers=[11, 21])
    assert response.n_modes == 5 and response.total_modes == count - 1
    assert response.metadata["spectrum"] == "partial"
    assert response.metadata["solver"] == result.solver_used
    assert response.metadata["n_zero_modes"] == 1
    output = tmp_path / "partial.npz"
    response.save(output)
    assert PerturbationResponse.load(output).metadata == response.metadata
    assert model._contact_matrix is None and model.kirchhoff_matrix is None

    reference = model.perturbation_response(
        sources=[42, 10], receivers=[11, 21], n_modes=5
    )
    np.testing.assert_allclose(response.raw, reference.raw, rtol=1e-8)
    assert model.get_covariance().shape == (count, count)
    with pytest.raises(ArgumentError, match="at most 5"):
        result.get_covariance(n_modes=6)


def test_sparse_schur_matches_an_independent_weighted_reduction_in_retained_order():
    from elastnetmt import _rust

    edges = np.array([(i, i + 1) for i in range(10)] + [(1, 5), (4, 9), (0, 8)])
    weights = np.linspace(0.7, 2.1, len(edges))
    retained = np.array([9, 0, 10, 6, 3, 1, 5])
    environment = np.setdiff1d(np.arange(11), retained)
    directions = np.eye(11)[edges[:, 0]] - np.eye(11)[edges[:, 1]]
    augmented = directions.T @ (weights[:, None] * directions)
    cross = augmented[np.ix_(retained, environment)]
    schur = augmented[np.ix_(retained, retained)] - cross @ np.linalg.solve(
        augmented[np.ix_(environment, environment)], cross.T
    )
    expected, _ = np.linalg.eigh(schur)

    result = _rust.sparse_schur_modes(11, edges, weights, retained, 3, 1e-10, 100)
    assert result["solver"] == "schur-shift-invert"
    assert result["nullity"] == 1
    assert expected[3] < result["separator"] < expected[4]
    np.testing.assert_allclose(result["eigenvalues"], expected[1:4], rtol=1e-10)
    vectors = result["vectors"]
    np.testing.assert_allclose(vectors.T @ vectors, np.eye(3), atol=1e-13)
    np.testing.assert_allclose(schur @ vectors, vectors * expected[1:4], atol=1e-11)


def test_sparse_schur_certifies_the_complete_terminal_cluster_with_a_free_node():
    from elastnetmt import _rust

    edges = np.array([(i, i + 1) for i in range(5)] + [(0, 5), (0, 6)])
    retained = np.arange(6)
    weights = np.ones(len(edges))
    with pytest.raises(ValueError, match="cluster"):
        _rust.sparse_schur_modes(7, edges, weights, retained, 1, 1e-10, 100)
    result = _rust.sparse_schur_modes(7, edges, weights, retained, 2, 1e-10, 100)
    np.testing.assert_allclose(result["eigenvalues"], [1.0, 1.0], atol=1e-12)
    assert result["environment_solver"] == "cholesky"
    assert result["environment_nullity"] == 0
    weights[-1] = 0.0
    with pytest.raises(ValueError, match="cluster"):
        _rust.sparse_schur_modes(7, edges, weights, retained, 1, 1e-10, 100)
    result = _rust.sparse_schur_modes(7, edges, weights, retained, 2, 1e-10, 100)
    np.testing.assert_allclose(result["eigenvalues"], [1.0, 1.0], atol=1e-12)
    assert result["environment_nullity"] == 1
    assert result["nullity"] == 1


@pytest.mark.parametrize(("periodic", "nullity"), [(False, 6), (True, 3)])
def test_relaxed_anm_preserves_retained_axes_and_fluctuations(periodic, nullity):
    points = np.random.default_rng(67).random((16, 3))
    box = np.eye(3) if periodic else None
    if periodic:
        points[5] += box[0]

    def spring(distances, pairs):
        return 0.6 + puw.get_value(distances, to_unit="nm") + 0.02 * pairs[:, 1]

    model = AnisotropicNetworkModel(
        system(points, box),
        selection="all",
        cutoff=".82 nm",
        spring=spring,
        pbc=periodic,
    )
    axis = np.array([9, 2, 6, 0, 15, 7, 5, 12, 1, 4])
    result = model.get_relaxed_modes(axis, 5, eigen_tolerance=1e-10)
    assert model.hessian_matrix is None
    assert result.n_zero_modes == nullity
    assert result.n_available_modes == 3 * len(axis) - nullity
    assert result.get_modes().shape == (5, len(axis), 3)
    np.testing.assert_array_equal(result.atom_indices, model.atom_indices[axis])
    dense = model.reduce(axis)
    expected = dense.get_eigenvalues()
    assert expected[4] < result.diagnostics.separator < expected[5]
    np.testing.assert_allclose(result.get_eigenvalues(), expected[:5], rtol=2e-9)
    np.testing.assert_allclose(
        result.get_fluctuations(), dense.get_fluctuations(n_modes=5), atol=2e-10
    )
    response = result.perturbation_response([2, 0], [3, 7])
    reference = dense.perturbation_response([2, 0], [3, 7], n_modes=5)
    assert (
        response.metadata["coordinate_digest_nm"]
        == reference.metadata["coordinate_digest_nm"]
    )
    np.testing.assert_array_equal(response.source_atoms, axis[[2, 0]])
    np.testing.assert_allclose(response.raw, reference.raw, atol=2e-10)


def test_relaxed_anm_counts_additional_rigid_modes_on_the_retained_axis():
    tetrahedron = np.array([[0, 0, 0], [0.58, 0, 0], [0, 0.42, 0], [0, 0, 0.47]])
    second = tetrahedron * [1.05, 0.85, 0.7] + [3, 0, 0]
    model = AnisotropicNetworkModel(
        system(np.concatenate([tetrahedron, second])),
        selection="all",
        cutoff=".82 nm",
        pbc=False,
    )
    axis = [6, 2, 0, 3, 1, 4, 5]
    result = model.get_relaxed_modes(axis, 4)
    assert result.n_zero_modes == 12
    assert result.n_available_modes == 9
    np.testing.assert_allclose(
        result.get_eigenvalues(), model.reduce(axis).get_eigenvalues()[:4], atol=1e-10
    )


def test_relaxed_anm_eliminates_decoupled_environment_zero_modes():
    points = [[0, 0, 0], [0.58, 0, 0], [0, 0.42, 0], [0, 0, 0.47], [1.35, 0, 0]]
    model = AnisotropicNetworkModel(
        system(points), selection="all", cutoff=".82 nm", pbc=False
    )
    axis = [0, 1, 2, 3]
    with attribution():
        result = model.get_relaxed_modes(axis, 3)
    assert model.hessian_matrix is None
    assert result.diagnostics.environment_solver == "positive-eigenspace"
    assert result.diagnostics.environment_nullity == 2
    assert result.n_zero_modes == 6
    np.testing.assert_allclose(
        result.get_eigenvalues(), model.reduce(axis).get_eigenvalues()[:3], atol=1e-12
    )
    response = result.perturbation_response([0], [1, 2])
    assert response.metadata["environment_nullity"] == 2
    assert response.metadata["environment_solver"] == "positive-eigenspace"
    doi = "10.1137/0126013"
    assert any(item.get("doi") == doi for item in result.attribution["references"])
    if "ackredit" in result.attribution:
        assert any(
            item.get("doi") == doi for item in result.attribution["ackredit"]["items"]
        )


def test_relaxed_anm_rejects_a_coupled_environment_mode_below_the_rank_cutoff():
    points = [
        [0, 0, 0],
        [0.58, 0, 0],
        [0, 0.42, 0],
        [0, 0, 0.47],
        [0.60, 1e-8, 0],
        [1.35, 0, 0],
    ]
    model = AnisotropicNetworkModel(
        system(points), selection="all", cutoff=".82 nm", pbc=False
    )
    axis = [0, 1, 2, 3, 4]
    with pytest.raises(
        InvalidSpectrumError, match="couple to an unresolved environment null mode"
    ):
        model.get_relaxed_modes(axis, 2)
    assert model.hessian_matrix is None
    with pytest.raises(
        InvalidSpectrumError, match="couple to an unresolved environment null mode"
    ):
        model.reduce(axis)


def test_spatial_ordering_reduces_fill_without_changing_the_gnm_modes():
    from elastnetmt import _rust

    nodes = 1200
    xyz = np.random.default_rng(817).uniform(0.0, 3.0, (nodes, 3))
    model = GaussianNetworkModel(
        system(xyz), selection="all", cutoff="0.55 nm", pbc=False
    )
    baseline = _rust.sparse_low_modes(
        nodes, model._network.edges, None, model._weights, 1, 10, 1, False, 1e-10, 100
    )
    result = model.get_low_modes(10, eigen_tolerance=1e-10)
    assert baseline["ordering"] == "amd"
    assert result.diagnostics.factor_ordering == "geometric_nested_dissection"
    assert result.diagnostics.factor_entries < baseline["factor_entries"]
    assert result.n_zero_modes == baseline["nullity"] == 1
    np.testing.assert_allclose(
        result.get_eigenvalues(), baseline["eigenvalues"], rtol=1e-9, atol=1e-11
    )
    modes = result.get_modes().T
    baseline_modes = baseline["vectors"]
    np.testing.assert_allclose(
        modes, baseline_modes @ (baseline_modes.T @ modes), atol=1e-10
    )
    assert any(
        ref.get("doi") == "10.1137/0710032" for ref in result.attribution["references"]
    )
    response = result.perturbation_response([1, 5], [20, 21])
    assert response.metadata["factor_ordering"] == "geometric_nested_dissection"
    dense = model.get_eigenvalues()
    dense = dense[dense > 0]
    np.testing.assert_allclose(result.get_eigenvalues(), dense[:10], rtol=1e-9)
    assert dense[9] < result.diagnostics.separator < dense[10]


@pytest.mark.parametrize(
    ("periodic", "solver"),
    [(False, "shift-invert"), (True, "shift-invert"), (False, "lanczos")],
)
def test_sparse_anm_preserves_weighted_geometry_and_covariance(periodic, solver):
    points = np.random.default_rng(78).uniform(0, 0.55, (14, 3))
    box = np.eye(3) * 2.0 if periodic else None
    if periodic:
        points[2] += box[0]

    def spring(distances, pairs):
        return 0.5 + puw.get_value(distances, to_unit="nm") + pairs[:, 1] * 0.02

    model = AnisotropicNetworkModel(
        system(points, box),
        selection="all",
        cutoff="0.65 nm",
        spring=spring,
        pbc=periodic,
    )
    sparse = model.get_low_modes(4, solver=solver)
    assert model._contact_matrix is None
    assert model.hessian_matrix is None
    assert sparse.n_zero_modes == 6
    np.testing.assert_allclose(
        sparse.get_eigenvalues(), model.get_eigenvalues()[:4], rtol=1e-10
    )
    np.testing.assert_allclose(
        sparse.get_covariance(nodes=[2, 1, 5]),
        model.get_covariance(nodes=[2, 1, 5], n_modes=4),
        atol=1e-10,
    )
    modes = sparse.get_modes().reshape(4, -1)
    np.testing.assert_allclose(modes @ modes.T, np.eye(4), atol=1e-13)
    if periodic:  # Winding this complete graph still leaves six null modes.
        with pytest.raises(InvalidSpectrumError, match="complete analytic null space"):
            model.get_low_modes(4, solver="lanczos")


def test_direct_lanczos_deflates_translations_in_a_periodic_anm():
    points = np.random.default_rng(67).random((14, 3))
    box = np.eye(3)
    options = {"selection": "all", "cutoff": ".8 nm", "pbc": True}
    model = AnisotropicNetworkModel(system(points, box), **options)
    reference = model.get_low_modes(4)
    points[2] += box[0]
    wrapped = AnisotropicNetworkModel(system(points, box), **options)
    result = wrapped.get_low_modes(4, solver="lanczos")
    assert result.n_zero_modes == reference.n_zero_modes == 3
    assert wrapped.hessian_matrix is None
    np.testing.assert_allclose(
        result.get_eigenvalues(), reference.get_eigenvalues(), rtol=1e-10
    )
    np.testing.assert_allclose(
        result.get_covariance(nodes=[2, 1, 5]),
        reference.get_covariance(nodes=[2, 1, 5]),
        atol=1e-10,
    )


def test_sparse_inertia_rejects_disconnection_and_a_split_degenerate_cluster():
    disconnected = GaussianNetworkModel(
        system([[0, 0, 0], [0.2, 0, 0], [3, 0, 0], [3.2, 0, 0]]),
        selection="all",
        cutoff=".25 nm",
    )
    with pytest.raises(DegenerateNetworkError, match="2 zero modes"):
        disconnected.get_low_modes(1)
    assert disconnected._contact_matrix is None

    theta = 2 * np.pi * np.arange(6) / 6
    points = np.column_stack((np.cos(theta), np.sin(theta), np.zeros(6)))
    ring = GaussianNetworkModel(system(points), selection="all", cutoff="1.1 nm")
    with pytest.raises(InvalidSpectrumError, match="cluster"):
        ring.get_low_modes(1)
    np.testing.assert_allclose(ring.get_low_modes(2).get_eigenvalues(), [1.0, 1.0])
    with pytest.raises(InvalidSpectrumError, match="terminal mode boundary"):
        ring.get_low_modes(1, solver="lanczos")
    np.testing.assert_allclose(
        ring.get_low_modes(2, solver="lanczos").get_eigenvalues(), [1.0, 1.0]
    )


def test_direct_lanczos_certifies_positive_modes_and_records_the_actual_solver():
    points = np.random.default_rng(817).uniform(0.0, 2.2, (480, 3))
    model = GaussianNetworkModel(
        system(points), selection="all", cutoff=".8 nm", pbc=False
    )
    result = model.get_low_modes(10, solver="lanczos", eigen_tolerance=1e-10)
    assert result.solver_used == "Rust unshifted Lanczos"
    assert result.n_zero_modes == 1
    assert result.diagnostics.shift == 0.0
    assert result.diagnostics.inverse_applications == 0
    assert result.diagnostics.operator_applications >= result.diagnostics.iterations > 0
    assert result.diagnostics.iterations <= result.diagnostics.max_iterations
    assert model.kirchhoff_matrix is None
    with pytest.raises(InvalidSpectrumError, match="exhausted max_iterations"):
        model.get_low_modes(10, solver="lanczos", max_iterations=1)
    with pytest.raises(ArgumentError, match="shift-invert or lanczos"):
        model.get_low_modes(10, solver="unknown")
    assert model.kirchhoff_matrix is None
    refs = {item.get("doi") for item in result.attribution["references"]}
    assert "10.1137/S0895479898334605" in refs
    assert "10.1137/S0895479888151111" not in refs
    dense = model.get_eigenvalues()[1:]
    np.testing.assert_allclose(result.get_eigenvalues(), dense[:10], rtol=1e-9)
    assert dense[9] < result.diagnostics.separator < dense[10]
    response = result.perturbation_response([1, 5], [20, 21])
    assert response.metadata["solver"] == result.solver_used
    assert (
        response.metadata["operator_applications"]
        == result.diagnostics.operator_applications
    )


def test_supernodal_inertia_preserves_a_complete_degenerate_cluster():
    count = 144
    points = np.random.default_rng(47).uniform(0, 0.4, (count, 3))
    node_weights = np.r_[np.full(3, 0.5), np.linspace(0.8, 2.0, count - 3)]

    def spring(distances, pairs):
        return node_weights[pairs].prod(axis=1)

    model = GaussianNetworkModel(
        system(points), selection="all", cutoff=".8 nm", spring=spring, pbc=False
    )
    with pytest.raises(InvalidSpectrumError, match="cluster"):
        model.get_low_modes(1)
    result = model.get_low_modes(2)
    assert result.n_zero_modes == 1
    assert result.diagnostics.factor_entries > count * (count + 1) // 2
    np.testing.assert_allclose(result.get_eigenvalues(), 0.5 * node_weights.sum())
    # All vectors supported on the first three nodes with zero sum form this eigenspace.
    modes = result.get_modes()
    np.testing.assert_allclose(modes[:, 3:], 0, atol=1e-9)
    np.testing.assert_allclose(
        modes[:, :3].T @ modes[:, :3], np.eye(3) - 1 / 3, atol=1e-9
    )


def test_sparse_nonconvergence_is_explicit_and_keeps_model_unchanged():
    model = chain(250)
    with pytest.raises(InvalidSpectrumError, match="max_iterations"):
        model.get_low_modes(9, max_iterations=1)
    assert model._eigenvalues is None and model._contact_matrix is None
    for invalid in ("all", 0, 249):
        with pytest.raises(ArgumentError):
            model.get_low_modes(invalid)


def test_sparse_route_credits_numeric_and_model_formulations():
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("sparse test"), attribution():
        result = chain(24).get_low_modes(2)
        used = result.attribution["ackredit"]["items"]
        assert {item["doi"] for item in used} == {
            "10.1007/BF02219773",
            "10.1137/S0895479888151111",
            "10.1137/S0895479894278952",
            "10.1016/S1359-0278(97)00024-2",
        }
        direct = chain(24).get_low_modes(2, solver="lanczos")
        used = direct.attribution["ackredit"]["items"]
        assert {item["doi"] for item in used} == {
            "10.1137/S0895479898334605",
            "10.1137/S0895479894278952",
            "10.1016/S1359-0278(97)00024-2",
        }


def test_automatic_solver_uses_graph_mode_count_and_memory(network_pdb):
    from importlib.resources import files

    import elastnetmt as enm

    path = str(files("molsysmt").joinpath("data/pdb/1k4c.pdb"))
    assembly = enm.AnisotropicNetworkModel(path, pbc=False, cutoff="12 angstroms")
    assert assembly.n_nodes == 534
    assert assembly.select_mode_solver(20) == "dense"
    assert assembly.select_mode_solver(20, dense_memory_mib=8) == "shift-invert"
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    partial = model.solve_modes(2, dense_memory_mib=0.001)
    assert isinstance(partial, enm.LowModeSpectrum)
    dense = model.solve_modes(2)
    assert isinstance(dense, enm.LowModeSpectrum) and dense.diagnostics is None
    assert len(dense.get_eigenvalues()) == 2
    assert dense.n_available_modes == partial.n_available_modes > 2
    np.testing.assert_allclose(partial.get_eigenvalues(), dense.get_eigenvalues())
    np.testing.assert_allclose(
        partial.get_covariance(), dense.get_covariance(), atol=1e-11
    )
    dense_prs = dense.perturbation_response()
    assert dense_prs.n_modes == 2
    np.testing.assert_allclose(
        dense_prs.raw, partial.perturbation_response().raw, atol=1e-11
    )
    assert model.select_mode_solver(2, dense_memory_mib=0.001) == "dense"
    assert model.solve_modes() is model
    reduced = model.reduce([4, 1, 0, 3, 2])
    window = reduced.solve_modes(2)
    np.testing.assert_array_equal(window.atom_indices, reduced.atom_indices)
    np.testing.assert_allclose(
        window.get_covariance(), reduced.get_covariance(n_modes=2)
    )
    samples = enm.sample_modes(
        reduced, [0, 1], "[[0.02, -0.03]] nm", spectrum=window, output_selection=None
    )
    assert samples.mode_directions.shape == (2, 5, 3)


def test_automatic_dense_window_preserves_terminal_eigenvalue_clusters():
    model = GaussianNetworkModel(
        system(np.eye(3)), selection="all", cutoff="all", pbc=False
    )
    with pytest.raises(ArgumentError, match="terminal eigenvalue cluster"):
        model.solve_modes(1)
    assert model.solve_modes(2).n_available_modes == 2
