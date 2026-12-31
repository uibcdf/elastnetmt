"""Independent Hessian, rigid-motion and mutation visibility controls."""

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

XYZ = np.array(
    [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1], [1.2, -0.2, 0.7]], float
)
NAMES = ("reference", "single_a", "single_b", "double")


def model(xyz, weights, kind=enm.AnisotropicNetworkModel):
    source = msm.convert(
        enm.pyunitwizard.quantity(xyz[None], "nm"), to_form="molsysmt.MolSys"
    )

    def spring(distances, pairs):
        return weights[tuple(pairs.T)]

    return kind(source, selection="all", pbc=False, cutoff="all", spring=spring)


def _panel(xyz=XYZ, moved=False, missing=False, negative=False):
    models, maps, receptor, partner, matrices = {}, {}, {}, {}, {}
    for index, name in enumerate(NAMES):
        w = np.ones((6, 6))
        w[0, 1] = w[1, 0] = (1, 1.3, 1.0, 1.1)[index]
        w[2, 4] = w[4, 2] = (1, 1.6, 1.1, 1.7)[index]
        w[3, 5] = w[5, 3] = (1, 0.6, 1.5, 1.1)[index]
        if negative and index in (1, 2):
            w[0, 1] = w[1, 0] = 0.1
        order = np.roll(np.arange(6), index)
        inv = np.argsort(order)
        coords = xyz[order].copy()
        if moved and index == 2:
            coords[1, 0] += 0.02
        if index:
            maps[name] = dict(enumerate(inv))
        receptor[name], partner[name] = inv[:4], inv[4:]
        models[name] = model(coords, w[np.ix_(order, order)])
        matrices[name] = w
    if missing:
        del maps["double"][5]
    cycle = enm.compare_partner_mutation_cycle(
        **models, atom_maps=maps, receptor=receptor, partner=partner, nodes=[2, 0, 3]
    )
    return cycle, models["reference"], matrices


def _operator(xyz, w):
    result = np.zeros((3 * len(xyz), 3 * len(xyz)))
    for i, j in zip(*np.triu_indices(len(xyz), 1), strict=True):
        d = xyz[i] - xyz[j]
        f = np.zeros_like(xyz)
        f[i], f[j] = d, -d
        result += w[i, j] * np.outer(f, f) / np.dot(d, d)
    return result


def _relax(a):
    return a[:12, :12] - a[:12, 12:] @ np.linalg.solve(a[12:, 12:], a[12:, :12])


def _pairs(a):
    cov = np.linalg.pinv(a, hermitian=True).reshape(4, 3, 4, 3)
    c = np.einsum("iaja->ij", cov)
    return (c.diagonal()[:, None] + c.diagonal() - 2 * c)[np.ix_([2, 0, 3], [2, 0, 3])]


def test_cartesian_cycle_and_operator_predictions(tmp_path):
    cycle, ref, weights = _panel()
    result = enm.decompose_mutation_cycle(cycle, reference_model=ref)
    assert (
        result.with_partner.spring_status
        == result.with_partner.operator_status
        == "available"
    )
    ops = {}
    for name, w in weights.items():
        full = _operator(XYZ, w)
        ops[name] = _relax(full)
        for ctx, expected in (
            (result.with_partner, ops[name]),
            (result.without_partner, _operator(XYZ[:4], w)),
        ):
            np.testing.assert_allclose(ctx.operators[name], expected, atol=1e-12)
            np.testing.assert_allclose(
                ctx.measurements[name], _pairs(expected), atol=1e-11
            )
            assert np.linalg.matrix_rank(ctx.operators[name], tol=1e-9) == 6

    def add(values):
        return values["single_a"] + values["single_b"] - values["reference"]

    np.testing.assert_allclose(
        result.with_partner.spring_prediction,
        _pairs(_relax(_operator(XYZ, add(weights)))),
        atol=1e-10,
    )
    np.testing.assert_allclose(
        result.with_partner.operator_prediction, _pairs(add(ops)), atol=1e-10
    )
    np.testing.assert_allclose(
        result.raw_contribution
        + result.relaxation_contribution
        + result.inversion_contribution,
        cycle.effect_cycle,
        atol=1e-11,
    )
    assert "doi:10.1016/S0006-3495(01)76033-X" in {
        item["id"] for item in result.attribution["references"]
    }
    path = tmp_path / "cartesian.npz"
    with enm.pyunitwizard.context(standard_units=["angstrom", "ps", "kcal/mol"]):
        result.save(path)
        restored = enm.load_result(path)
    assert list(restored.rows()) == list(result.rows())
    assert enm.summarize_mutation_sensitivity(
        path
    ) == enm.summarize_mutation_sensitivity(result)
    assert len(enm.summarize_mutation_sensitivity(result)) == 8
    assert (
        enm.summarize_mutation_sensitivity(cycle)[0]["max_abs_operator_change"] is None
    )
    rotated = XYZ[:, [1, 2, 0]] + 4
    other, ref2, _ = _panel(rotated)
    control = enm.decompose_mutation_cycle(other, reference_model=ref2)
    for key in (
        "raw_contribution",
        "relaxation_contribution",
        "inversion_contribution",
    ):
        np.testing.assert_allclose(
            getattr(result, key), getattr(control, key), atol=1e-10
        )
    with pytest.raises(enm.ArgumentError):
        enm.decompose_mutation_cycle(cycle, reference_model=ref2)
    with pytest.raises(enm.ArgumentError, match="dense_memory_mib"):
        enm.decompose_mutation_cycle(cycle, reference_model=ref, dense_memory_mib=0.01)
    result.with_partner.operators["double"][0, 0] += 1
    with pytest.raises(enm.InvalidSpectrumError):
        result.save(tmp_path / "bad.npz")


@pytest.mark.parametrize("key", ["missing", "moved"])
def test_incompatible_cartesian_frames_keep_observations(key):
    cycle, ref, _ = _panel(**{key: True})
    with pytest.raises(enm.ArgumentError, match="cycle"):
        enm.decompose_mutation_cycle(cycle, reference_model=ref)
    rows = enm.summarize_mutation_sensitivity(cycle)
    assert len(rows) == 8 and rows[-1]["compared_pairs"] == 3
    if key == "missing":
        assert rows[-1]["unmapped_variant"] and rows[-1]["unmapped_reference"]


def test_negative_cartesian_weight_is_not_a_physical_counterfactual():
    cycle, ref, _ = _panel(negative=True)
    parts = enm.decompose_mutation_cycle(cycle, reference_model=ref)
    assert parts.with_partner.spring_status == "negative_spring"
    assert parts.with_partner.spring_prediction is None


def test_unchanged_springs_cancellation_and_reporter_coverage(tmp_path):
    # Two different series connections add the same stiffness to 0--1.
    def triangle(x, y):
        return model(
            XYZ[:3],
            np.array([[0, 1, x], [1, 0, y], [x, y, 0]], float),
            enm.GaussianNetworkModel,
        )

    a, b = triangle(1, 1), triangle(1.5, 0.75)
    cycle = enm.compare_partner_mutation_cycle(a, b, a, b, receptor=[0, 1], partner=[2])
    parts = enm.decompose_mutation_cycle(cycle)
    rows = enm.summarize_mutation_sensitivity(parts)
    assert [row["outcome"] for row in rows] == ["unchanged_weights"] * 4 + [
        "unchanged_operator"
    ] * 2 + ["unchanged_weights"] * 2
    assert rows[4]["reweighted"] == 2
    assert rows[4]["cancelled_pairs"] == 0
    assert rows[4]["max_abs_operator_change"] < 1e-12
    assert len(enm.summarize_mutation_sensitivity(cycle.single_a)) == 2
    result = enm.compare_contact_changes(a, a, atom_map={0: 0, 1: 1})
    path = tmp_path / "contacts.npz"
    result.save(path)
    (row,) = enm.summarize_mutation_sensitivity(path)
    assert row["outcome"] == "incomplete" and row["missing_pairs"] == 2
    assert row["unmapped_reference"] == row["unmapped_variant"] == 2
    (missing,) = enm.summarize_mutation_sensitivity(path, reporter_atoms=[2, 1])
    assert missing["reporter_change"] is None
    assert missing["reporter_direction"] == "unavailable"
    (same,) = enm.summarize_mutation_sensitivity(path, reporter_atoms=[0, 1])
    assert same["reporter_change"] == 0
    assert same["reporter_direction"] == "unresolved"
    for bad in ([2, 2], [0, 1, 2], [1, 3], [True, 0], "all"):
        with pytest.raises(enm.ArgumentError):
            enm.summarize_mutation_sensitivity(parts, reporter_atoms=bad)
    for bad in (-1, np.nan, True):
        with pytest.raises(enm.ArgumentError):
            enm.summarize_mutation_sensitivity(parts, zero_tolerance=bad)
    with pytest.raises(enm.ArgumentError):
        enm.summarize_mutation_sensitivity(a)

    c = triangle(2, 2)
    cycle = enm.compare_partner_mutation_cycle(a, c, a, c, receptor=[0, 1], partner=[2])
    rows = enm.summarize_mutation_sensitivity(cycle)
    assert [row["cancelled_pairs"] for row in rows] == [0] * 4 + [1, 1, 0, 0]
    assert rows[4]["cycle_compared_pairs"] == rows[4]["changed_pairs"] == 1
    assert rows[4]["compared_edges"] == 3
    assert rows[4]["outcome"] == "response_changed"
    for source in (cycle, enm.decompose_mutation_cycle(cycle), cycle.single_a):
        matched = enm.summarize_mutation_sensitivity(source, reporter_atoms=[1, 0])
        row = next(r for r in matched if r["context"] == "with_partner")
        assert row["reporter_atoms"] == [1, 0]
        assert row["reporter_change"] == pytest.approx(-1 / 6)
        assert row["reporter_direction"] == "decrease"
