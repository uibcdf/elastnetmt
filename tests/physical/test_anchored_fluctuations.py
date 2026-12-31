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
