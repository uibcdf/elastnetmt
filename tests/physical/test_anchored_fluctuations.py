"""Principal-minor controls on a complete weighted GNM and its relaxed reduction."""

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


def _model():
    source = msm.convert(
        enm.pyunitwizard.quantity(
            np.eye(6, 3)[None] + np.arange(6)[None, :, None] * 2.0, "nm"
        ),
        to_form="molsysmt.MolSys",
    )
    w = np.random.default_rng(212).uniform(0.01, 2, (6, 6))
    w = w + w.T
    np.fill_diagonal(w, 0)
    return (
        source,
        enm.GaussianNetworkModel(
            source,
            selection="all",
            cutoff="all",
            pbc=False,
            spring=lambda distances, pairs: w[tuple(pairs.T)],
        ),
        np.diag(w.sum(axis=1)) - w,
    )


@pytest.mark.parametrize("nodes", [[3, 1, 5], [3, 1, 5, 2]])
def test_determinant_anchor_and_reduction(nodes, tmp_path):
    _, model, matrix = _model()

    def minor(indices):
        axis = np.setdiff1d(np.arange(len(matrix)), indices)
        return np.linalg.det(matrix[np.ix_(axis, axis)])

    anchor, *other = nodes
    expected = (
        minor(nodes)
        * minor([anchor]) ** (len(nodes) - 2)
        / np.prod([minor([anchor, i]) for i in other])
    )
    measurement = enm.anchored_fluctuations(model, nodes)
    assert measurement.normalized_determinant == pytest.approx(expected, abs=1e-13)
    assert measurement.complement == pytest.approx(1 - expected, abs=1e-13)
    assert measurement.structure_index == 0
    assert "doi:10.1002/prot.70188" in [
        r["id"] for r in measurement.attribution["references"]
    ]
    np.testing.assert_array_equal(measurement.node_atoms, nodes)
    reordered = enm.anchored_fluctuations(model, [anchor, *other[::-1]])
    assert reordered.normalized_determinant == pytest.approx(expected, abs=1e-13)
    assert enm.anchored_fluctuations(
        model, nodes[::-1]
    ).normalized_determinant != pytest.approx(expected)
    reduced = model.reduce(nodes[::-1])
    paired = enm.anchored_fluctuations(reduced, np.arange(len(nodes))[::-1])
    np.testing.assert_allclose(paired.gram, measurement.gram, atol=1e-13)
    path = tmp_path / "motif.npz"
    paired.save(path)
    np.testing.assert_allclose(enm.load_result(path).gram, measurement.gram, atol=1e-13)
    paired.gram[0, 0] += 1
    with pytest.raises(enm.ArgumentError):
        paired.save(tmp_path / "stale.npz")


def test_invalid_anchored_axes():
    source, model, _ = _model()
    for nodes in ([1, 2], [0, 1, 2, 3, 4], [2, 2, 3], [1, 2, 6], [True, 1, 2]):
        with pytest.raises(enm.ArgumentError):
            enm.anchored_fluctuations(model, nodes)
    with pytest.raises(enm.ArgumentError):
        enm.anchored_fluctuations(
            enm.AnisotropicNetworkModel(
                source, selection="all", cutoff="all", pbc=False
            ),
            [1, 2, 3],
        )
    with pytest.raises(enm.ArgumentError, match="dense_memory_mib"):
        enm.anchored_fluctuations(model, [1, 2, 3], dense_memory_mib=1e-8)


@pytest.mark.parametrize("fixed", [[3, 1], [3, 1, 5]])
def test_scan_matches_single_and_relaxed_with_checked_archive(fixed, tmp_path):
    _, model, _ = _model()
    scan = enm.scan_anchored_fluctuations(model, fixed, other_nodes=[4, 2])
    assert model._eigenvalues is None
    np.testing.assert_array_equal(scan.mediator_atoms, [4, 2])
    expected = [
        enm.anchored_fluctuations(model, [*fixed, i]).normalized_determinant
        for i in (4, 2)
    ]
    np.testing.assert_allclose(scan.normalized_determinant, expected, atol=1e-13)
    np.testing.assert_allclose(scan.complement, 1 - np.array(expected), atol=1e-13)
    assert scan.structure_index == 0
    assert "doi:10.1002/prot.70188" in [r["id"] for r in scan.attribution["references"]]
    reduced = model.reduce([*fixed, 4, 2], environment_motion="relaxed")
    partial = enm.scan_anchored_fluctuations(reduced, list(range(len(fixed))))
    path = tmp_path / "scan.npz"
    partial.save(path)
    loaded = enm.load_result(path)
    np.testing.assert_allclose(loaded.normalized_determinant, expected, atol=1e-13)
    assert enm.compare_anchored_scans(loaded, path)["shared"] == 2
    loaded.log_determinants[0] -= 0.01
    with pytest.raises(enm.ArgumentError):
        loaded.save(tmp_path / "stale.npz")
    with pytest.raises(enm.ArgumentError):
        enm.compare_anchored_scans(loaded, path)


def test_compare_scans_maps_anchor_and_ranked_common_sites():
    _, model, _ = _model()
    first = enm.scan_anchored_fluctuations(model, [3, 1, 5])
    second = enm.scan_anchored_fluctuations(model, [3, 5, 1], other_nodes=[4, 0, 2])
    same = enm.compare_anchored_scans(first, second)
    assert same["shared"] == 3
    assert all(
        r["absolute_rank"] == r["signed_rank"] == 1 and abs(r["delta"]) < 1e-13
        for r in same["rows"]
    )
    mapping = {3: 3, 1: 1, 5: 5, 0: 2, 2: 4}
    joined = enm.compare_anchored_scans(first, second, atom_map=mapping)
    assert joined["shared"] == 2
    a, b, left, right = joined["rows"]
    assert (left["reference_atom"], left["variant_atom"]) == (4, None)
    assert (right["reference_atom"], right["variant_atom"]) == (None, 0)
    for row in (left, right):
        assert row["delta"] is row["absolute_rank"] is row["signed_rank"] is None
    assert a["delta"] == pytest.approx(
        second.normalized_determinant[2] - first.normalized_determinant[0]
    )
    assert a["signed_rank"] == 1 + int(b["delta"] > a["delta"])
    assert a["absolute_rank"] == 1 + int(abs(b["delta"]) > abs(a["delta"]))
    for bad in ({3: 1, 1: 3, 5: 5}, {1: 1, 3: 3}, {**mapping, 4: 2}):
        with pytest.raises(enm.ArgumentError):
            enm.compare_anchored_scans(first, second, atom_map=bad)
    other = enm.scan_anchored_fluctuations(model, [1, 3, 5])
    with pytest.raises(enm.ArgumentError):
        enm.compare_anchored_scans(first, other)


def test_invalid_scan_requests():
    _, model, _ = _model()
    for fixed, sites in (
        ([1], None),
        ([1, 2], [2, 3]),
        ([1, 2, 3, 4], None),
        (None, None),
        ([True, 2], None),
        ([1, 2], [3, False]),
    ):
        with pytest.raises(enm.ArgumentError):
            enm.scan_anchored_fluctuations(model, fixed, other_nodes=sites)
    with pytest.raises(enm.ArgumentError, match="dense_memory_mib"):
        enm.scan_anchored_fluctuations(model, [1, 2], dense_memory_mib=1e-8)
