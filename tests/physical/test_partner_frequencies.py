"""Independent operator and displacement checks for frequency shifts."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


def _model(xyz):
    system = msm.convert(
        enm.pyunitwizard.quantity(xyz[None], "nm"), to_form="molsysmt.MolSys"
    )
    return enm.AnisotropicNetworkModel(
        system, selection="all", cutoff="all", pbc=False, spring=1.7
    )


def test_ordered_shifts_and_three_hessian_blocks():
    xyz = np.random.default_rng(61).normal(size=(9, 3))
    model = _model(xyz)
    partner = [8, 1]
    result = enm.compare_partner_frequencies(model, partner, n_modes=5)
    assert model._eigenvalues is None
    json.dumps(result, allow_nan=False)
    assert any(
        u["item_id"] == "doi:10.1021/acs.jcim.2c00138"
        and u["roles"] == ["scientific_background"]
        for u in result["attribution"]["uses"]
    )
    keep = np.delete(np.arange(9), partner)
    np.testing.assert_array_equal(result["receptor_atoms"], keep)
    blocks = {key: np.zeros((27, 27)) for key in ("receptor", "interface", "partner")}
    for i in range(9):
        for j in range(i):
            kind = ("receptor", "interface", "partner")[(i in partner) + (j in partner)]
            vector = np.zeros((9, 3))
            vector[i] = xyz[i] - xyz[j]
            vector[i] /= np.linalg.norm(vector[i])
            vector[j] = -vector[i]
            blocks[kind] += 1.7 * np.outer(vector, vector)
    dofs = (3 * keep[:, None] + np.arange(3)).ravel()
    a, v = np.linalg.eigh(blocks["receptor"][np.ix_(dofs, dofs)])
    b, w = np.linalg.eigh(sum(blocks.values()))
    window = slice(6, 11)
    np.testing.assert_allclose(
        result["log_frequency_ratios"], np.log(np.sqrt(b[window] / a[window]))
    )
    projection = v[:, window] @ v[:, window].T
    np.testing.assert_allclose(
        result["subspace_overlap"],
        np.trace(w[dofs, window].T @ projection @ w[dofs, window]) / 5,
    )
    for key, count in zip(blocks, (21, 14, 1), strict=True):
        block = result["spring_blocks"][key]
        assert block["edges"] == count
        np.testing.assert_allclose(block["weight_sum"], count * 1.7)
        np.testing.assert_allclose(
            block["curvature"], np.trace(w[:, window].T @ blocks[key] @ w[:, window])
        )
    assert (
        len(
            enm.compare_partner_frequencies(model, partner, n_modes="all")[
                "log_frequency_ratios"
            ]
        )
        == 15
    )


def test_window_and_deletion_guards():
    tetra = np.array([[1.0, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1], [0, 0, 0]])
    model = _model(tetra)
    for partner, k in (
        ([4], 1),
        ([4], 7),
        ([1, 1], 2),
        ([1, 2, 3], 1),
        (None, 1),
        ([1], 0),
    ):
        with pytest.raises(enm.ArgumentError):
            enm.compare_partner_frequencies(model, partner, n_modes=k)
    with pytest.raises(enm.ArgumentError):
        enm.compare_partner_frequencies(
            model, [4], n_modes="all", dense_memory_mib=1e-5
        )


def test_curvature_from_finite_changes_in_spring_lengths():
    xyz = np.random.default_rng(2).normal(size=(8, 3))
    model = _model(xyz)
    result = enm.compare_partner_frequencies(model, [6, 7], n_modes=4)
    _, w = np.linalg.eigh(model.get_force_constant_matrix())
    left, right = np.triu_indices(8, 1)
    blocks = (left >= 6).astype(int) + (right >= 6)

    def lengths(x):
        return np.linalg.norm(x[left] - x[right], axis=1)

    original = lengths(xyz)
    step = 1e-5
    measured = np.zeros(3)
    for mode in w[:, 6:10].T:
        for sign in (-1, 1):
            distance = lengths(xyz + sign * step * mode.reshape(8, 3))
            energy = 0.5 * 1.7 * (distance - original) ** 2
            measured += np.bincount(blocks, weights=energy) / step**2
    np.testing.assert_allclose(
        measured,
        [
            result["spring_blocks"][k]["curvature"]
            for k in ("receptor", "interface", "partner")
        ],
        rtol=1e-7,
    )
