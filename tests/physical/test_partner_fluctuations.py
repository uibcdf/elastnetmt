"""Four native networks, matched projection, atom maps and pair effects."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

GNM = enm.GaussianNetworkModel
ANM = enm.AnisotropicNetworkModel


def _system(xyz):
    return msm.convert(
        enm.pyunitwizard.quantity(np.asarray(xyz, float)[None], "nm"),
        to_form="molsysmt.MolSys",
    )


def _bridge(strength, calls=None):
    # A path 0--1--2 with an additional unit path 0--3--1.
    xyz = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [0.5, 0.8, 0]]

    def spring(distances, pairs):
        if calls is not None:
            calls.append(len(pairs))
        return np.where((pairs == [0, 1]).all(axis=1), strength, 1.0)

    return GNM(_system(xyz), selection="all", cutoff="1.1 nm", pbc=False, spring=spring)


def test_series_parallel_control_and_signed_contrast():
    calls = []
    a, b = _bridge(1, calls), _bridge(2, calls)
    original = a.contact_weights.copy()
    a.get_eigenvalues()
    credit = a.last_attribution
    a.spring = 25.0
    result = enm.compare_partner_fluctuations(a, b, [2, 0, 1], [3], nodes=[2, 0])
    assert calls == [4, 4]
    assert a.last_attribution is credit
    np.testing.assert_array_equal(a.contact_weights, original)
    np.testing.assert_array_equal(result.reference_atoms, [2, 0])
    (row,) = result.rows()
    assert row["reference_pair"] == row["variant_pair"] == (2, 0)
    assert row["reference_without_partner"] == pytest.approx(2)
    assert row["reference_with_partner"] == pytest.approx(5 / 3)
    assert row["variant_without_partner"] == pytest.approx(1.5)
    assert row["variant_with_partner"] == pytest.approx(7 / 5)
    assert row["reference_effect"] == pytest.approx(-1 / 3)
    assert row["variant_effect"] == pytest.approx(-1 / 10)
    assert row["delta"] == pytest.approx(7 / 30)
    assert (
        result.with_partner.changes == result.without_partner.changes == {(0, 1): 2.0}
    )
    reverse = enm.compare_partner_fluctuations(b, a, [0, 1, 2], [3], nodes=[2, 0])
    np.testing.assert_allclose(reverse.delta, -result.delta, atol=1e-12)
    np.testing.assert_array_equal(result.paired_counts, [1, 1])


def _independent(model, dim, retained, alignment, reporters):
    """Assemble bond gradients, invert by SVD and remove fitted rigid motions."""
    xyz = enm.pyunitwizard.get_value(
        msm.get(model.molecular_system, coordinates=True), to_unit="nm"
    )[0, retained]
    weights = model.contact_weights[np.ix_(retained, retained)]
    n = len(xyz)
    h = np.zeros((n * dim, n * dim))
    for i, j in zip(*np.nonzero(np.triu(weights)), strict=True):
        diff = xyz[i] - xyz[j]
        g = np.zeros((n, dim))
        g[i] = [1.0] if dim == 1 else diff / np.linalg.norm(diff)
        g[j] = -g[i]
        h += weights[i, j] * np.outer(g, g)
    cov = np.linalg.pinv(h)
    if dim == 3:
        # Fit translation and rotation directly on the common receptor.
        # Project the full covariance independently of the production modes.
        center = xyz.mean(axis=0)
        design = np.zeros((3 * n, 6))
        for i, (x, y, z) in enumerate(xyz - center):
            design[3 * i : 3 * i + 3, :3] = np.eye(3)
            design[3 * i : 3 * i + 3, 3:] = [[0, z, -y], [-z, 0, x], [y, -x, 0]]
        rows = np.repeat(np.isin(retained, alignment), 3)
        projector = np.eye(3 * n)
        projector[:, rows] -= design @ np.linalg.pinv(design[rows])
        cov = projector @ cov @ projector.T
    traces = np.einsum("iaja->ij", cov.reshape(n, dim, n, dim))
    values = traces.diagonal()[:, None] + traces.diagonal() - traces - traces.T
    pos = [retained.index(i) for i in reporters]
    return values[np.ix_(pos, pos)]


@pytest.mark.parametrize("factory,dim", [(GNM, 1), (ANM, 3)])
def test_native_graphs_with_mapping_gap_background_and_reordered_nodes(
    factory, dim, tmp_path
):
    xyz = np.array(
        [
            [0.0, 0, 0],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 1, 0.2],
            [1, 0.3, 1.1],
            [0.2, 1, 1],
            [1.4, 1.2, 1.5],
        ]
    )
    perm = np.array([3, 6, 1, 7, 2, 5, 0, 4])
    other = np.empty_like(xyz)
    other[perm] = xyz
    other[perm[1]] += [0.13, -0.18, 0.1]
    other[perm[4]] += [-0.07, 0.18, 0.24]
    opts = dict(
        selection="all",
        cutoff="all",
        pbc=False,
        spring=enm.InversePowerSpring(reference_distance="1 nm"),
    )
    a, b = factory(_system(xyz), **opts), factory(_system(other), **opts)
    receptor = [3, 0, 2, 1, 6]
    partner = [4, 7]
    common = receptor[:-1]
    mapping = {i: int(perm[i]) for i in range(8) if i != 6}
    settings = dict(
        receptor=receptor,
        partner=partner,
        variant_receptor=perm[receptor][::-1],
        variant_partner=perm[partner],
        atom_map=mapping,
    )
    with enm.pyunitwizard.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        result = enm.compare_partner_fluctuations(a, b, **settings)
    np.testing.assert_array_equal(result.reference_atoms, receptor)
    np.testing.assert_array_equal(result.variant_atoms, [7, 3, 1, 6, -1])
    np.testing.assert_array_equal(result.paired_counts, [3, 3, 3, 3, 0])
    assert np.isnan(result.delta[-1]).all() and np.isnan(result.delta[:, -1]).all()
    assert np.isfinite(result.reference_effect).all()
    assert len(list(result.rows())) == 10
    for row in result.rows():
        if 6 in row["reference_pair"]:
            assert row["reference_effect"] is not None
            assert row["variant_effect"] is row["variant_pair"] is row["delta"] is None
    for graph, removed in (
        (result.without_partner, partner),
        (result.with_partner, []),
    ):
        keep = [i for i in range(8) if i not in removed]
        keep_other = [i for i in range(8) if i not in perm[removed]]
        expected = _independent(a, dim, keep, common, receptor)
        expected_other = _independent(b, dim, keep_other, perm[common], perm[common])
        np.testing.assert_allclose(
            graph.reference_relative_fluctuations, expected, atol=1e-10
        )
        np.testing.assert_allclose(
            graph.variant_relative_fluctuations[:-1, :-1], expected_other, atol=1e-10
        )
        assert graph.reference_metadata["node_map"]["atom_index"] == keep
        assert graph.variant_metadata["node_map"]["atom_index"] == keep_other
        assert graph.summary()["unmapped_reference"] == len(keep) - 1
        assert graph.summary()["unmapped_variant"] == len(keep_other) - 1
        if dim == 3:
            assert graph.reference_metadata["alignment_atoms"] == common
            assert graph.variant_metadata["alignment_atoms"] == perm[common].tolist()
    np.testing.assert_allclose(
        result.delta,
        result.with_partner.delta - result.without_partner.delta,
        atol=1e-13,
    )
    restricted = enm.compare_partner_fluctuations(a, b, **settings, nodes=[2, 3])
    np.testing.assert_allclose(
        restricted.delta, result.delta[np.ix_([2, 0], [2, 0])], atol=1e-11
    )
    assert restricted.with_partner.changes == result.with_partner.changes
    path = tmp_path / "reordered.npz"
    result.save(path)
    restored = enm.load_result(path)
    assert restored.atom_map == mapping
    assert list(restored.rows()) == list(result.rows())
    np.testing.assert_array_equal(restored.delta, result.delta)
    assert isinstance(restored, enm.PartnerFluctuationComparison)


def test_anm_three_independent_springs_only_move_the_rigid_reference(tmp_path):
    # The mobile fifth node can satisfy three independent bonds without
    # constraining any displacement of the tetrahedral receptor.
    xyz = [[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]]

    def spring(distances, pairs):
        return np.where((pairs == [0, 4]).all(axis=1), 0.0, 1.0)

    full = ANM(_system(xyz), selection="all", pbc=False, cutoff="all", spring=spring)
    isolated = ANM(_system(xyz[:4]), selection="all", pbc=False, cutoff="all")
    raw = full.get_relative_fluctuations(nodes=[0, 1, 2, 3])
    baseline = isolated.get_relative_fluctuations()
    assert np.max(abs(raw - baseline)) > 0.01
    result = enm.compare_partner_fluctuations(full, full, [0, 1, 2, 3], [4])
    np.testing.assert_allclose(result.reference_effect, 0.0, atol=1e-11)
    np.testing.assert_allclose(
        result.with_partner.reference_relative_fluctuations, baseline, atol=1e-11
    )
    aligned = enm.compare_contact_changes(
        full,
        isolated,
        atom_map={i: i for i in range(4)},
        nodes=[2, 0],
        alignment_nodes=[0, 1, 2, 3],
    )
    np.testing.assert_allclose(aligned.delta, 0.0, atol=1e-11)
    edited = enm.perturb_contacts(
        full, {(0, 1): 1.2}, nodes=[2, 0], alignment_nodes=[0, 1, 2, 3]
    )
    np.testing.assert_allclose(
        edited.reference_relative_fluctuations, aligned.reference_relative_fluctuations
    )
    edited.save(tmp_path / "edited.npz")
    read = enm.load_result(tmp_path / "edited.npz")
    assert read.reference_metadata["alignment_atoms"] == [0, 1, 2, 3]


@pytest.mark.parametrize("budget", [256, 0.001])
def test_dense_and_sparse_with_a_partial_window_off_axis(tmp_path, budget, monkeypatch):
    xyz = [[i, 0.0, 0.0] for i in range(10)]
    source = _system(xyz)
    model = GNM(
        source,
        selection="atom_index in [0,1,2,3,4,5,6,7,8]",
        pbc=False,
        cutoff="1.1 nm",
    )
    calls = []
    original = GNM.solve_modes

    def solve(self, *args, **kwargs):
        calls.append(self.n_nodes)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(GNM, "solve_modes", solve)
    report = enm.compare_partner_fluctuations(
        model,
        model,
        receptor=[6, 5, 3, 1],
        partner=[8],
        nodes="atom_index in [1,3,7,8]",
        n_modes=2,
        dense_memory_mib=budget,
    )
    np.testing.assert_array_equal(report.reference_atoms, [3, 1])
    assert calls == [8, 8, 9, 9]
    for graph, n in [(report.without_partner, 8), (report.with_partner, 9)]:
        assert ("residuals" in graph.reference_metadata) == (budget < 1)
        w = model.contact_weights[:n, :n]
        eigenvalues, modes = np.linalg.eigh(np.diag(w.sum(axis=1)) - w)
        expected = ((modes[3, 1:3] - modes[1, 1:3]) ** 2 / eigenvalues[1:3]).sum()
        assert graph.reference_relative_fluctuations[0, 1] == pytest.approx(
            expected, abs=1e-8
        )
    path = tmp_path / "comparison.npz"
    report.save(path)
    with pytest.raises(FileExistsError):
        report.save(path)
    restored = enm.load_result(path)
    assert calls == [8, 8, 9, 9]
    assert restored.with_partner.n_modes == restored.without_partner.n_modes == 2
    assert restored.attribution == report.attribution
    np.testing.assert_array_equal(restored.delta, report.delta)


def test_unmapped_partner_remains_in_the_native_problem():
    result = enm.compare_partner_fluctuations(
        _bridge(1.0), _bridge(2.0), [0, 1, 2], [3], atom_map={0: 0, 1: 1, 2: 2}
    )
    assert result.delta[0, 2] == pytest.approx(7 / 30)
    assert result.with_partner.summary()["unmapped_reference"] == 2
    assert result.with_partner.summary()["unmapped_variant"] == 2
    assert result.without_partner.summary()["unmapped_reference"] == 0


@pytest.mark.parametrize(
    "changes",
    [
        {"receptor": [0, 3]},
        {"partner": []},
        {"partner": [3, 3]},
        {"variant_receptor": [0, 3]},
        {"variant_partner": [False]},
        {"variant_partner": [1]},
        {"nodes": [-1, 2]},
        {"nodes": [0, True]},
        {"nodes": [2, 3]},
        {"nodes": [0, 0]},
        {"nodes": [0]},
        {"atom_map": {0: 0, 1: 0}},
        {"atom_map": {0: 0, 1: 3}},
        {"atom_map": {0: 0, 3: 3}},
        {"atom_map": {0: 0, 1: 1, 2: 6}},
        {"atom_map": {}},
        {"n_modes": 0},
        {"dense_memory_mib": 0},
    ],
)
def test_invalid_axes_and_settings(changes):
    options = dict(receptor=[0, 1, 2], partner=[3]) | changes
    with pytest.raises(enm.ArgumentError):
        enm.compare_partner_fluctuations(_bridge(1), _bridge(2), **options)


def test_same_model_conventions_and_role_preserving_map(network_pdb):
    ref = GNM(network_pdb, pbc=False, cutoff="all")
    args = dict(receptor=[0, 1, 2, 3], partner=[5, 6])
    for other, pattern in [
        (GNM(network_pdb, pbc=False, cutoff="all", spring=2.0), "spring"),
        (GNM(network_pdb, pbc=False, cutoff="15 angstrom"), "cutoff"),
        (ANM(network_pdb, pbc=False, cutoff="all"), "family"),
    ]:
        with pytest.raises(enm.ArgumentError, match=pattern):
            enm.compare_partner_fluctuations(ref, other, **args)
    for mapping in [{0: 0, 1: 1, 2: 4}, {0: 0, 1: 1, 4: 5}, {0: 0, 1: 1, 5: 6, 7: 3}]:
        with pytest.raises(enm.ArgumentError, match="atom_map"):
            enm.compare_partner_fluctuations(ref, ref, atom_map=mapping, **args)
    with pytest.raises(enm.ArgumentError, match="atom_map"):
        enm.compare_partner_fluctuations(other, other, atom_map={0: 0, 1: 1}, **args)


def test_anm_alignment_rejects_collinear_or_missing_anchors():
    xyz = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 1], [0.3, 1.5, 1.3]]
    model = ANM(_system(xyz), selection="all", pbc=False, cutoff="all")
    with pytest.raises(enm.ArgumentError, match="noncollinear"):
        enm.compare_partner_fluctuations(model, model, [0, 1, 2], [5])
    with pytest.raises(enm.ArgumentError, match="alignment_nodes"):
        enm.compare_contact_changes(
            model, model, atom_map={0: 0, 1: 1}, alignment_nodes=[0, 1, 3]
        )
    with pytest.raises(enm.ArgumentError, match="alignment_nodes"):
        enm.perturb_contacts(model, {}, alignment_nodes=[1, 2])
    with pytest.raises(enm.ArgumentError, match="alignment_nodes"):
        enm.perturb_contacts(model, {}, alignment_nodes=[False, 1, 3])
    with pytest.raises(enm.ArgumentError, match="alignment_nodes"):
        enm.compare_contact_changes(model, model, alignment_nodes=[0, True, 3])


def test_archive_checks_deletion_against_the_native_graph(tmp_path):
    from elastnetmt._private.contact_graph import graph_digest

    result = enm.compare_partner_fluctuations(_bridge(1), _bridge(2), [0, 1, 2], [3])
    path = tmp_path / "graphs.npz"
    result.save(path)
    with np.load(path, allow_pickle=False) as archive:
        fields = dict(archive)

    def reject(**patch):
        np.savez(tmp_path / "bad.npz", **(fields | patch))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(tmp_path / "bad.npz")

    reject(reference_partner_atoms=[2])
    reject(variant_receptor_atoms=[0, 1])
    reject(with_partner_variant_map=[0, 1, 3, 2])
    reject(without_partner_reference_atoms=[0, 2, 1])
    reject(with_partner_reference_edges=fields["with_partner_reference_edges"][::-1])
    reject(
        with_partner_variant_relative_fluctuations=fields[
            "with_partner_variant_relative_fluctuations"
        ][:-1]
    )
    meta = json.loads(fields["metadata"].item())
    meta["with_partner"]["reference"]["retained_coordinate_digest_nm"] = "different"
    reject(metadata=json.dumps(meta))
    meta = json.loads(fields["metadata"].item())
    meta["without_partner"]["reference"]["source_frame"] = 2
    reject(metadata=json.dumps(meta))
    # A valid standalone control still fails if its surviving weights differ.
    changed = fields["without_partner_reference_weights"] * 2
    meta = json.loads(fields["metadata"].item())
    meta["without_partner"]["reference"]["graph_digest"] = graph_digest(
        fields["without_partner_reference_edges"], changed
    )
    reject(metadata=json.dumps(meta), without_partner_reference_weights=changed)
    meta = json.loads(fields["metadata"].item())
    meta["attribution"]["operation"] = "compare_partner_response"
    reject(metadata=json.dumps(meta))
    result.attribution.clear()
    with pytest.raises(enm.ArgumentError, match="credits"):
        result.save(tmp_path / "invalid.npz")
    assert not (tmp_path / "invalid.npz").exists()


def test_executed_credits_and_failed_deletion(network_pdb, tmp_path):
    ackredit = pytest.importorskip("ackredit")
    method = enm.AtomicContactSpring(cutoff="8 angstrom")
    model = GNM(network_pdb, cutoff="all", spring=method, pbc=False)
    with ackredit.capture("comparison") as capture, enm.attribution():
        for _ in range(2):
            report = enm.compare_partner_fluctuations(
                model, model, [0, 1, 2, 3], [5, 6]
            )
    items = capture.attribution.to_dict()["items"]
    assert len(items) == 3
    assert "doi:10.1088/1478-3975/ac50ba" in {item["id"] for item in items}
    assert {use["used_by"] for use in capture.attribution.to_dict()["uses"]} == {
        "compare_partner_fluctuations"
    }
    assert not any("journal.pcbi.1000544" in item["id"] for item in items)
    report.save(tmp_path / "credited.npz")
    with ackredit.capture("reader") as reader, enm.attribution():
        assert (
            enm.load_result(tmp_path / "credited.npz").attribution == report.attribution
        )
    assert not reader.attribution.to_dict()["uses"]
    broken = _bridge(1)
    with ackredit.capture("broken") as failed, enm.attribution():
        with pytest.raises(enm.DegenerateNetworkError) as error:
            enm.compare_partner_fluctuations(broken, broken, [0, 2], [1])
    assert "without_partner" in " ".join(error.value.__notes__)
    assert not failed.attribution.to_dict()["uses"]


def test_attribution_is_optional(monkeypatch):
    from elastnetmt import _ackredit

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: False)
    with enm.attribution():
        result = enm.compare_partner_fluctuations(
            _bridge(1), _bridge(2), [0, 1, 2], [3]
        )
    assert "ackredit" not in result.attribution
    assert result.attribution["references"]
    assert result.delta[0, 2] == pytest.approx(7 / 30)
