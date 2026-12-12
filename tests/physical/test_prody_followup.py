"""Independent controls for newly exposed ProDy-style workflows."""

import molsysmt as msm
import numpy as np
import pytest
from molsysmt.native import MolSys, Structures

from elastnetmt import (
    AnisotropicNetworkModel,
    ArgumentError,
    DensityMap,
    FamilyDynamics,
    GaussianNetworkModel,
    ModeShiftScan,
    PreparedMembrane,
    compare_subfamilies,
    covariance_force_response,
    entropy_transfer,
    explicit_membrane,
    hic_gnm,
    load_result,
    mechanical_bridging_scores,
    mechanical_bridging_scores_from_affinity,
    passage_times,
    prepared_membrane,
    prs_from_covariance,
    prs_from_ensemble,
    rank_essa_pockets,
    rank_sampled_density,
    read_cooler_gnm,
    read_density_map,
    sample_conformations,
    sample_modes,
)
from elastnetmt import attribution as elastnet_attribution
from elastnetmt import pyunitwizard as puw


def _gnm(coordinates, spring=1.0):
    system = MolSys(n_atoms=len(coordinates))
    system.structures = Structures(
        coordinates=puw.quantity(np.asarray(coordinates)[None], "nm")
    )
    return GaussianNetworkModel(
        system, selection="all", cutoff="0.43 nm", pbc=False, spring=spring
    )


def test_passage_times_restricted_unreachable_and_roundtrip(tmp_path):
    coordinates = [[0, 0, 0], [0.3, 0, 0], [0.6, 0, 0], [1.7, 0, 0]]
    model = _gnm(coordinates)
    result = passage_times(model, [1, 0, 3], [0, 1, 3])
    expected = [[3, 0, np.inf], [0, 1, np.inf], [np.inf, np.inf, 0]]
    np.testing.assert_allclose(result.first_passage, expected)
    np.testing.assert_array_equal(result.unreachable, np.isinf(expected))
    np.testing.assert_allclose(
        result.commute, [[4, 0, np.inf], [0, 4, np.inf], [np.inf, np.inf, 0]]
    )
    assert model._eigenvalues is None
    scaled = passage_times(_gnm(coordinates, 1e30), [1, 0, 3], [0, 1, 3])
    np.testing.assert_allclose(result.first_passage, scaled.first_passage)
    path = tmp_path / "steps.npz"
    result.save(path)
    loaded = load_result(path)
    np.testing.assert_array_equal(loaded.first_passage, result.first_passage)
    assert loaded.attribution == result.attribution


def test_weighted_passage_and_entropy_against_dense_conditioning(tmp_path):
    model = _gnm(
        [[0, 0, 0], [0.21, 0, 0], [0.39, 0, 0], [0.73, 0, 0]],
        spring=2.0,
    )
    k = model.get_force_constant_matrix()
    degree = k.diagonal()
    transition = (np.diag(degree) - k) / degree[:, None]
    expected = np.zeros_like(k)
    for destination in range(len(k)):
        keep = np.arange(len(k)) != destination
        expected[keep, destination] = np.linalg.solve(
            np.eye(keep.sum()) - transition[np.ix_(keep, keep)], np.ones(keep.sum())
        )
    result = passage_times(model)
    np.testing.assert_allclose(result.first_passage, expected, atol=2e-13)
    np.testing.assert_allclose(result.commute, expected + expected.T, atol=2e-13)

    lags = [0, 0.05, 0.5, 3, 50]
    observed = entropy_transfer(model, [[0, 2], [2, 0]], lags)
    values, eigenvectors = np.linalg.eigh(k)
    values, basis = values[1:], eigenvectors[:, 1:]
    cov = (basis / values) @ basis.T
    expected_entropy = []
    for lag in lags[1:]:
        later = (basis * (np.exp(-values * lag) / values)) @ basis.T
        present = cov[np.ix_([0, 2], [0, 2])]
        cross = later[[0, 2], 2]
        one = cov[2, 2] - cross[1] ** 2 / present[1, 1]
        two = cov[2, 2] - cross @ np.linalg.solve(present, cross)
        expected_entropy.append(0.5 * np.log(one / two))
    np.testing.assert_allclose(observed.forward[0], [0, *expected_entropy], atol=2e-14)
    np.testing.assert_allclose(observed.net[0], -observed.net[1])
    np.testing.assert_allclose(
        observed.integrated_net, np.trapezoid(observed.net, lags, axis=1)
    )
    path = tmp_path / "entropy.npz"
    observed.save(path)
    np.testing.assert_array_equal(load_result(path).forward, observed.forward)


def test_essa_pocket_screening_preserves_memberships_and_rankings(tmp_path):
    scores = np.array([7.0, 3.0, 0.0, 4.0, 4.0])
    scan = ModeShiftScan(
        tuple(range(len(scores))),
        scores,
        scores[:, None],
        np.zeros((len(scores), 1), dtype=int),
        np.ones((len(scores), 1)),
        scores,
        None,
        scores,
        {"operation": "essa", "references": []},
    )
    pockets = {"A": [0, 2, 2, 17], 2: [3, 4], "low": [1], "absent": [12], "no LHD": [2]}
    result = rank_essa_pockets(
        scan, pockets, hydrophobicity={"A": 10.0, 2: 10.0, "low": 0.0, "absent": 50.0}
    )
    assert result.by_maximum == ("A", 2)
    assert result.by_median == (2, "A")
    assert result.pockets["A"]["groups"] == [0, 2]
    assert result.pockets["A"]["missing_groups"] == [17]
    assert result.pockets["A"]["coverage"] == pytest.approx(2 / 3)
    assert result.pockets["absent"]["reason"] == "no_scored_groups"
    assert result.pockets["no LHD"]["reason"] == "missing_lhd"
    constant = rank_essa_pockets(
        scan, {"A": [0], "B": [1]}, hydrophobicity={"A": 2.0, "B": 2.0}
    )
    assert constant.pockets["B"]["reason"] == "constant_lhd"
    assert constant.by_median == ()
    cohort = {f"pocket {i}": [i % len(scores)] for i in range(8)}
    lhd = dict(zip(cohort, [0, 0, 0, 0, 0, 0, 0, 12], strict=True))
    tail = rank_essa_pockets(scan, cohort, hydrophobicity=lhd)
    assert tail.parameters["lhd_rule"] == "85th_percentile"
    assert tail.by_maximum[0] == "pocket 0"
    assert "pocket 7" in tail.by_maximum
    path = tmp_path / "ranking.npz"
    result.save(path)
    assert load_result(path) == result


def test_empirical_prs_with_units_rank_layout_and_calibrated_force(tmp_path):
    rng = np.random.default_rng(44)
    basis, _ = np.linalg.qr(rng.normal(size=(9, 4)))
    variances = np.array([0.8, 0.3, 0.1, 0.03])
    cov = (basis * variances) @ basis.T
    args = {"atom_indices": [1, 4, 9], "alignment": "fixed external alignment"}
    result = prs_from_covariance(
        puw.quantity(cov, "nm**2"), layout="node-major", **args
    )
    component_major = basis.T.reshape(4, 3, 3).transpose(0, 2, 1).reshape(4, 9)
    converted = prs_from_covariance(
        puw.quantity(100 * variances, "angstrom**2"),
        pca_vectors=component_major,
        layout="component-major",
        **args,
    )
    expected = (cov.reshape(3, 3, 3, 3) ** 2).sum(axis=(1, 3)) / 3
    np.testing.assert_allclose(result.raw, expected, atol=2e-14)
    np.testing.assert_allclose(result.matrix, converted.matrix, atol=2e-14)
    assert result.total_modes == 4
    forces = rng.normal(size=(3, 3))
    actual = covariance_force_response(
        puw.quantity(cov, "nm**2"),
        puw.quantity(forces, "kJ/(mol*nm)"),
        "300 K",
        atom_indices=args["atom_indices"],
        layout="node-major",
    )
    np.testing.assert_allclose(
        puw.get_value(actual, to_unit="nm").ravel(),
        cov @ forces.ravel() / (0.00831446261815324 * 300),
    )
    with pytest.raises(ArgumentError):
        prs_from_covariance(
            puw.quantity(np.eye(9), "nm**2"), layout="node-major", n_modes=2, **args
        )
    path = tmp_path / "prs.npz"
    result.save(path)
    np.testing.assert_array_equal(load_result(path).raw, result.raw)


def test_molsysmt_ensemble_prs_matches_direct_covariance_on_1l2y():
    trp_cage = msm.systems["Trp-Cage"]["1l2y.pdb"]
    model = AnisotropicNetworkModel(trp_cage, pbc=False)
    atoms = model.atom_indices
    atom_map = {int(atom): int(atom) for atom in atoms}
    sources, receivers = [0, 2], [3, 1]
    observed = prs_from_ensemble(
        model,
        trp_cage,
        atom_map=atom_map,
        sources=sources,
        receivers=receivers,
    )
    ensemble = msm.convert(trp_cage, to_form="molsysmt.MolSys")
    aligned = msm.structure.least_rmsd_fit(
        ensemble,
        selection_fit=atoms,
        reference_molecular_system=model.molecular_system,
        reference_selection_fit=atoms,
        precision="double",
    )
    coordinates = msm.get(aligned, selection=atoms, coordinates=True)
    xyz = puw.get_value(coordinates, to_unit="nm")
    flat = xyz.reshape(len(xyz), -1)
    covariance = np.cov(flat, rowvar=False, bias=True)
    raw = (
        np.square(covariance.reshape(len(atoms), 3, len(atoms), 3)).sum(axis=(1, 3)) / 3
    )
    np.testing.assert_allclose(
        observed.raw, raw[np.ix_(sources, receivers)], rtol=1e-8, atol=1e-15
    )
    np.testing.assert_allclose(
        observed.matrix,
        raw[np.ix_(sources, receivers)] / raw.diagonal()[sources, None],
        rtol=1e-8,
    )


def test_hic_preserves_unavailable_bins_and_zero_contact(tmp_path):
    from scipy.sparse import csr_matrix

    bins = [("chr22", i * 100, (i + 1) * 100) for i in range(5)]
    contacts = [
        [90, 2, 0, 8, 0],
        [2, 90, 1, 8, 0],
        [0, 1, 90, 8, 0],
        [8, 8, 8, 90, 8],
        [0, 0, 0, 8, 90],
    ]
    available = [True, True, True, False, True]
    model = hic_gnm(
        csr_matrix(contacts), bins, assembly="test", available_bins=available
    )
    laplacian = np.array([[2, -2, 0], [-2, 3, -1], [0, -1, 1]])
    np.testing.assert_array_equal(model.kirchhoff.toarray()[:3, :3], laplacian)
    result = model.analyze([3, 0, 4], [2, 4, 3])
    np.testing.assert_allclose(result.eigenvalues, np.linalg.eigvalsh(laplacian)[1:])
    np.testing.assert_allclose(
        result.fluctuations[:3], np.linalg.pinv(laplacian).diagonal()
    )
    assert result.first_passage[1, 0] == pytest.approx(6)
    assert np.isposinf(result.first_passage[1, 1])
    assert np.isnan(result.first_passage[1, 2])
    assert result.first_passage[2, 1] == 0
    order = [4, 3, 2, 1, 0]
    permuted = hic_gnm(
        np.asarray(contacts)[np.ix_(order, order)],
        [bins[i] for i in order],
        assembly="test",
        available_bins=np.asarray(available)[order],
    ).analyze([1, 4, 0], [2, 0, 1])
    np.testing.assert_allclose(result.first_passage, permuted.first_passage)
    path = tmp_path / "hi-c.npz"
    result.save(path)
    assert load_result(path).bins == tuple(bins)


def test_cooler_region_reader_uses_balancing_mask(tmp_path):
    cooler = pytest.importorskip("cooler")
    from pandas import DataFrame

    path = tmp_path / "regional.cool"
    bins = DataFrame(
        {
            "chrom": ["chr22"] * 4,
            "start": [0, 100, 200, 300],
            "end": [100, 200, 300, 400],
            "weight": [1.0, 0.5, np.nan, 1.0],
        }
    )
    pixels = DataFrame(
        {
            "bin1_id": [0, 0, 1, 1, 2],
            "bin2_id": [0, 1, 2, 3, 3],
            "count": [9, 2, 5, 4, 7],
        }
    )
    cooler.create_cooler(str(path), bins, pixels, ordered=True)
    model = read_cooler_gnm(path, "chr22:0-300", assembly="test", balancing="weight")
    np.testing.assert_array_equal(model.available, [True, True, False])
    np.testing.assert_allclose(
        model.contact_matrix.toarray(), [[0, 1, 0], [1, 0, 0], [0, 0, 0]]
    )
    result = model.analyze()
    assert result.parameters["balancing"] == "weight"
    assert any(ref.get("title") == "Cooler" for ref in result.attribution["references"])


def test_subfamily_counts_and_hess_rotation(tmp_path):
    rotation = np.array([[1, -1], [1, 1]]) / np.sqrt(2)
    roots = np.diag([2.0, 1.0])
    axis = np.arange(2)
    family = FamilyDynamics(
        ("a", "b", "c"),
        "a",
        (axis, axis, axis),
        np.zeros((3, 2)),
        np.zeros(2),
        np.zeros(2),
        np.eye(3),
        np.array([[1.0, 0.6, 0.3], [0.6, 1.0, 0.7], [0.3, 0.7, 1.0]]),
        None,
        None,
        None,
        {"n_modes": 2},
        {},
        (roots, rotation @ roots, 2 * roots),
    )
    mapping = {"a": "first", "b": "first", "c": "singleton"}
    result = compare_subfamilies(family, mapping)
    np.testing.assert_array_equal(result.counts, [[1, 2], [2, 0]])
    assert result.overlap[0, 1] == 0.5
    assert result.angular_distance[0, 1] == pytest.approx(np.arccos([0.3, 0.7]).mean())
    assert result.contributing_pairs("first", "first") == (("a", "b"),)
    compatible = compare_subfamilies(family, mapping, metric="hess", include_self=True)
    reference = 1 - np.sqrt(1 - 2 * np.sum(np.outer([2, 1], [2, 1]) * rotation**2) / 10)
    assert compatible.member_overlap[0, 1] == pytest.approx(reference)
    assert compatible.counts[0, 0] == 3
    path = tmp_path / "subfamilies.npz"
    compatible.save(path)
    np.testing.assert_array_equal(load_result(path).overlap, compatible.overlap)


def test_mechanical_bridging_protects_assigned_covalent_links(tmp_path):
    from test_network_analysis import peptide_system, tetrahedron

    source = peptide_system(tetrahedron(), [(0, 1), (1, 2), (2, 3), (0, 3)])
    model = AnisotropicNetworkModel(source, cutoff="all", pbc=False)
    result = mechanical_bridging_scores(model, cutoff="all")
    pairs = np.array([(i, j) for i in range(4) for j in range(i + 1, 4)])
    deviations = np.sqrt(model.get_distance_fluctuations(pairs))
    weights = np.exp(-0.5 * (deviations / deviations.mean()) ** 2)
    expected = []
    protected = {(0, 1), (1, 2), (2, 3), (0, 3)}
    for site in [None, 0, 1, 2, 3]:
        graph = np.zeros((4, 4))
        for (i, j), weight in zip(pairs, weights, strict=True):
            if (i, j) in protected or site not in (i, j):
                graph[i, j] = graph[j, i] = weight
        norm = np.sqrt(graph.sum(axis=1))
        values = np.linalg.eigvalsh(np.eye(4) - graph / norm[:, None] / norm[None, :])
        expected.append(np.reciprocal(values[1:]).sum())
    np.testing.assert_allclose(
        result.scores, np.array(expected[1:]) - expected[0], atol=1e-13
    )
    assert result.parameters["retained_group_pairs"] == [[0, 1], [0, 3], [1, 2], [2, 3]]
    coordinates = msm.get(source, coordinates=True)
    shifted = puw.get_value(coordinates, to_unit="nm").copy()
    shifted[0, 9:] += np.array([0.03, 0.04, 0.05])
    ensemble = msm.append_structures(source, puw.quantity(shifted, "nm"))
    observed = mechanical_bridging_scores(
        model,
        target_system=ensemble,
        cutoff="all",
        atom_map={int(atom): int(atom) for atom in model.atom_indices},
    )
    assert observed.parameters["affinity"] == "observed distance standard deviations"
    assert observed.parameters["structure_indices"] == [0, 1]
    assert observed.parameters["sigma"] > 0
    path = tmp_path / "bridges.npz"
    result.save(path)
    np.testing.assert_allclose(load_result(path).scores, result.scores)


def test_prepared_bridging_reports_disconnections_and_replays(tmp_path):
    from scipy.sparse import csr_matrix

    graph = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [1.0, 0.0, 3.0, 0.0],
            [0.0, 3.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    result = mechanical_bridging_scores_from_affinity(
        csr_matrix(graph), [(0, 1)], nodes=[2, 1, 0, 3]
    )
    assert result.parameters["intact_trace"] == pytest.approx(1.5)
    assert result.parameters["intact_zero_modes"] == 2
    np.testing.assert_allclose(result.scores, [-1.0, -1.0, 0.0, 0.0], atol=1e-13)
    np.testing.assert_array_equal(result.disconnects, [True, True, False, False])
    np.testing.assert_array_equal(result.connected_ranking, [0, 3])
    truncated = mechanical_bridging_scores_from_affinity(
        graph * 1e20, [(1, 0)], nodes=[2, 1, 0, 3], bridging_modes=1
    )
    assert truncated.parameters["intact_trace"] == pytest.approx(1.0)
    np.testing.assert_allclose(truncated.scores, [-0.5, -0.5, 0.0, 0.0], atol=1e-13)
    path = tmp_path / "prepared-graph.npz"
    result.save(path)
    replay = load_result(path)
    assert replay.parameters == result.parameters
    np.testing.assert_array_equal(replay.scores, result.scores)
    with pytest.raises(ArgumentError):
        mechanical_bridging_scores_from_affinity(graph + np.eye(4), [])
    with pytest.raises(ArgumentError):
        mechanical_bridging_scores_from_affinity(np.triu(graph), [])


def test_prepared_membrane_replays_same_exgnm_operator(tmp_path):
    model = _gnm([[0, 0, 0], [0.3, 0, 0], [0.6, 0, 0]])
    environment = MolSys(n_atoms=1)
    environment.structures = Structures(
        coordinates=puw.quantity([[[0.3, 0.2, 0]]], "nm")
    )
    lattice = prepared_membrane(
        environment,
        basis=np.eye(3),
        center=puw.quantity([0, 0, 0], "nm"),
        lattice_parameters={"kind": "prepared test sites"},
    )
    path = tmp_path / "lattice.npz"
    lattice.save(path)
    reduced = explicit_membrane(model, load_result(path))
    full_graph = np.array(
        [
            [2.0, -1.0, 0.0, -1.0],
            [-1.0, 3.0, -1.0, -1.0],
            [0.0, -1.0, 2.0, -1.0],
            [-1.0, -1.0, -1.0, 3.0],
        ]
    )
    expected = full_graph[:3, :3] - full_graph[:3, 3:] @ full_graph[3:, :3] / 3
    np.testing.assert_allclose(reduced.get_force_constant_matrix(), expected)


def test_prepared_membrane_rigid_transform_preserves_reduced_network(tmp_path):
    from scipy.spatial.transform import Rotation
    from test_network_analysis import peptide_system, tetrahedron

    coordinates = tetrahedron()
    source = peptide_system(coordinates, [(0, 1), (1, 2), (2, 3)])
    sites = puw.quantity(
        [[0.14, 0.12, -0.16], [0.2, -0.12, 0.13], [-0.16, 0.15, 0.19]], "nm"
    )
    center = np.array([0.1, -0.04, 0.05])
    rotation = Rotation.from_rotvec([0.37, -0.46, 0.58]).as_matrix()
    translation = np.array([1.2, -0.8, 0.64])

    def transform(system):
        rotated = msm.structure.rotate(system, rotation=rotation)
        return msm.structure.translate(
            rotated, translation=puw.quantity(translation, "nm")
        )

    membrane = prepared_membrane(
        sites, basis=np.eye(3), center=puw.quantity(center, "nm")
    )
    moved = prepared_membrane(
        transform(sites),
        basis=np.eye(3) @ rotation.T,
        center=puw.quantity(rotation @ center + translation, "nm"),
    )
    archive = tmp_path / "rotated-membrane.npz"
    moved.save(archive)
    reopened = load_result(archive)
    assert msm.get(reopened.molecular_system, n_chemical_states=True) is None
    np.testing.assert_allclose(reopened.parameters["basis_xyz"], rotation.T)
    np.testing.assert_allclose(
        reopened.parameters["center"]["value"], rotation @ center + translation
    )
    moved_source = transform(source)
    for factory, transform_operator in (
        (GaussianNetworkModel, np.eye(len(coordinates))),
        (AnisotropicNetworkModel, np.kron(np.eye(len(coordinates)), rotation)),
    ):
        original = explicit_membrane(factory(source, cutoff="all", pbc=False), membrane)
        rotated = explicit_membrane(
            factory(moved_source, cutoff="all", pbc=False), reopened
        )
        expected = (
            transform_operator
            @ original.get_force_constant_matrix()
            @ transform_operator.T
        )
        np.testing.assert_allclose(
            rotated.get_force_constant_matrix(), expected, atol=1e-13
        )


def test_membranemt_recipe_rebuilds_the_archived_environment(tmp_path):
    from test_network_analysis import peptide_system, tetrahedron

    provider = pytest.importorskip("membranemt")
    if not hasattr(provider, "prepare_membrane_lattice"):
        pytest.skip("requires the MembraneMT lattice interface")
    ackredit = pytest.importorskip("ackredit")
    source = peptide_system(tetrahedron(), [(0, 1), (1, 2), (2, 3)])
    with ackredit.capture("membrane workflow") as capture:
        with provider.attribution(), elastnet_attribution():
            lattice = provider.prepare_membrane_lattice(
                source,
                center="[0.1, -0.04, 0.05] nm",
                normal=(0.4, 0.3, 0.8),
                outer_radius="1.2 nm",
                inner_radius="0.18 nm",
                spacing="0.6 nm",
                slab_bounds="[-0.5, 0.5] nm",
                exclusion_distance="0.2 nm",
            )
            membrane = PreparedMembrane.from_lattice(lattice)
    references = {item["id"] for item in capture.attribution.to_dict()["items"]}
    assert "doi:10.1016/j.bpj.2012.02.028" in references
    assert f"software:membranemt:{provider.__version__}" in references
    path = tmp_path / "generated-lattice.npz"
    membrane.save(path)
    with ackredit.capture("load archive") as reading:
        reopened = load_result(path)
    assert reading.attribution.to_dict()["items"] == []
    assert reopened.attribution["lattice_preparation"] == lattice.attribution
    reconstructed = provider.rebuild_membrane_lattice(
        source, reopened.parameters["lattice"]
    )
    regenerated = PreparedMembrane.from_lattice(reconstructed)
    assert reopened.parameters == regenerated.parameters

    for factory in (GaussianNetworkModel, AnisotropicNetworkModel):
        model = factory(source, cutoff="all", pbc=False)
        saved = explicit_membrane(model, reopened)
        rebuilt = explicit_membrane(model, regenerated)
        np.testing.assert_array_equal(saved.atom_indices, rebuilt.atom_indices)
        np.testing.assert_array_equal(
            saved.get_force_constant_matrix(), rebuilt.get_force_constant_matrix()
        )


def test_density_prefers_matching_structure_and_records_proposal_filter(tmp_path):
    source = MolSys(n_atoms=4)
    source.structures = Structures(
        coordinates=puw.quantity(
            [[[0, 0, 0], [0.31, 0, 0], [0.01, 0.36, 0], [0.03, 0.05, 0.41]]],
            "nm",
        )
    )
    model = AnisotropicNetworkModel(source, selection="all", cutoff="all", pbc=False)
    samples = sample_modes(model, [0], puw.quantity([[0.12], [-0.12]], "nm"))
    truth = puw.get_value(
        msm.get(samples.molecular_system, coordinates=True), to_unit="nm"
    )[0]
    spacing, origin, fwhm = 0.045, -0.40, 0.16
    voxels = origin + spacing * np.moveaxis(np.indices((28, 28, 28)), 0, -1)
    density = np.exp(
        -4 * np.log(2) * np.square(voxels[..., None, :] - truth).sum(axis=-1) / fwhm**2
    ).sum(axis=-1)
    grid = DensityMap(
        density.transpose(2, 0, 1),
        axis_order="zxy",
        spacing=puw.quantity([spacing] * 3, "nm"),
        origin=puw.quantity([origin] * 3, "nm"),
        resolution=puw.quantity(fwhm, "nm"),
    )
    scores = rank_sampled_density(samples, grid)
    assert scores.ranking.tolist() == [0, 1]
    assert scores.scores[0] > 0.98
    generations = sample_conformations(
        model,
        generations=1,
        mode_indices=[0],
        relative_coefficients=[[1], [-1]],
        density_map=grid,
        minimum_density_score=float(scores.scores.mean()),
        amplitude="0.12 nm",
        clustering="leader",
    )
    records = generations.parameters["density_selection"]["proposals"]
    assert sorted(entry["status"] for entry in records) == [
        "below_threshold",
        "retained",
    ]
    retained = next(entry for entry in records if entry["status"] == "retained")
    assert retained["score"] > 0.98
    path = tmp_path / "density.npz"
    scores.save(path)
    np.testing.assert_array_equal(load_result(path).scores, scores.scores)


def test_mrcfile_mapping_preserves_origin_axes_and_voxel_sizes(tmp_path):
    mrcfile = pytest.importorskip("mrcfile")
    path = tmp_path / "permuted.mrc"
    cartesian = np.arange(3 * 4 * 5, dtype=np.float32).reshape(3, 4, 5)
    with mrcfile.new(path) as mrc:
        mrc.set_data(cartesian.transpose(1, 2, 0).copy())
        mrc.header.mapc, mrc.header.mapr, mrc.header.maps = 1, 3, 2
        mrc.voxel_size = (1.0, 2.0, 3.0)
        mrc.header.origin.x, mrc.header.origin.y, mrc.header.origin.z = 1.0, 2.0, 3.0
    grid = read_density_map(path, resolution="3 angstrom")
    np.testing.assert_array_equal(grid.data, cartesian)
    np.testing.assert_allclose(grid.spacing_nm, [0.1, 0.2, 0.3])
    np.testing.assert_allclose(grid.origin_nm, [0.1, 0.2, 0.3])


def test_density_provenance_cannot_replace_measured_fields():
    grid = DensityMap(
        np.arange(8).reshape(2, 2, 2),
        spacing=puw.quantity([1] * 3, "nm"),
        origin=puw.quantity([0] * 3, "nm"),
        resolution="2 nm",
        provenance={
            "source": "test",
            "map_sha256": "abc",
            "shape_xyz": [6] * 3,
            "mask_voxels": 1,
        },
    )
    assert grid.parameters["source"] == "test"
    assert grid.parameters["shape_xyz"] == [2] * 3
    assert grid.parameters["mask_voxels"] == 8
    assert len(grid.parameters["map_sha256"]) == 64
