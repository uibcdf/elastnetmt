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


def test_interface_scan_matches_independent_global_and_local_derivatives():
    xyz = np.random.default_rng(408).normal(size=(10, 3))
    source = msm.convert(
        enm.pyunitwizard.quantity(xyz[None], "nm"), to_form="molsysmt.MolSys"
    )
    model = enm.AnisotropicNetworkModel(
        source,
        selection="all",
        cutoff="all",
        pbc=False,
        spring=lambda distances, pairs: 1.3 + 0.12 * pairs[:, 0],
    )
    partner = [8, 2, 9]
    model.solve_modes("all")
    original = model.get_force_constant_matrix()
    scan = enm.scan_interface_stiffness(
        model, partner, n_modes=5, interface_scales=[2.0, 0.5, 1.0]
    )
    np.testing.assert_array_equal(model.get_force_constant_matrix(), original)
    json.dumps(scan, allow_nan=False)
    assert [r["interface_scale"] for r in scan["rows"]] == [2.0, 0.5, 1.0]
    assert scan["partner_atoms"] == partner
    base = enm.compare_partner_frequencies(model, partner, n_modes=5)
    assert scan["rows"][-1]["graph_digest"] == base["parameters"]["graph_digest"]
    for name in ("subspace_overlap", "log_frequency_ratios", "spring_blocks"):
        assert scan["rows"][-1][name] == base[name]
    # Recover each crossing spring from the off-diagonal blocks only.
    by_site = np.zeros((10, 30, 30))
    for atom in partner:
        for i in scan["receptor_atoms"]:
            left = slice(3 * atom, 3 * atom + 3)
            right = slice(3 * i, 3 * i + 3)
            spring = -original[left, right]
            for j in (atom, i):
                by_site[j, left, left] += spring
                by_site[j, right, right] += spring
                by_site[j, left, right] -= spring
                by_site[j, right, left] -= spring
    cross = by_site[partner].sum(axis=0)

    def log_mean(operator):
        return 0.5 * np.log(np.linalg.eigvalsh(operator)[6:11]).mean()

    step = 1.0e-4
    for row in scan["rows"]:
        scale = row["interface_scale"]
        matrix = original + (scale - 1.0) * cross

        def derivative(block):
            return (
                log_mean(matrix + scale * np.expm1(step) * block)
                - log_mean(matrix + scale * np.expm1(-step) * block)
            ) / (2 * step)

        slope = row["log_scale_derivative"]
        assert 0 < slope < 0.5
        assert slope == pytest.approx(derivative(cross), abs=1.0e-8)
        for role in ("receptor", "partner"):
            terms = row[role + "_slopes"]
            assert sum(terms) == pytest.approx(slope)
            np.testing.assert_allclose(
                terms,
                [derivative(by_site[j]) for j in scan[role + "_atoms"]],
                atol=1.0e-8,
            )


@pytest.mark.parametrize(
    "scales", [[], [1.0, 1.0], [0.0], [-0.1], [True], [float("inf")], "all", None]
)
def test_interface_scale_guards(scales):
    model = _model(np.random.default_rng(7).normal(size=(8, 3)))
    with pytest.raises(enm.ArgumentError):
        enm.scan_interface_stiffness(model, [7], interface_scales=scales, n_modes=4)
