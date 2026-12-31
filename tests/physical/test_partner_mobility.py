"""Full GNM ligand-deletion controls in two reference frames."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


def _model(n, **options):
    xyz = np.zeros((1, n, 3))
    xyz[0, :, 0] = np.arange(n)
    source = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    return enm.GaussianNetworkModel(source, selection="all", pbc=False, **options)


def test_leaf_origin_contribution_and_signed_profiles(tmp_path):
    model = _model(3, cutoff="1.1 nm")
    result = enm.compare_partner_mobility(model, [0, 1], [2])
    assert model._eigenvalues is None
    np.testing.assert_allclose(result.without_partner, [0.25, 0.25])
    np.testing.assert_allclose(result.with_partner, [5 / 9, 2 / 9])
    assert result.delta[0] > 0 > result.delta[1]
    np.testing.assert_allclose(result.centered_delta, 0, atol=1e-13)
    np.testing.assert_allclose(result.origin_contribution, result.delta)
    np.testing.assert_allclose(result.translation_variance_delta, 5 / 36)
    np.testing.assert_allclose(result.translation_cross_delta, [1 / 6, -1 / 6])
    np.testing.assert_allclose(result.trace_share_delta, [3 / 14, -3 / 14])
    np.testing.assert_allclose(result.internal_delta, result.centered_delta)
    assert not result.background_atoms.size and result.structure_index == 0
    assert [r["atom_index"] for r in result.rows()] == [0, 1]
    assert any(
        u["item_id"] == "doi:10.3389/fmolb.2021.733148"
        and u["roles"] == ["scientific_background"]
        for u in result.attribution["uses"]
    )
    path = tmp_path / "pair.npz"
    result.save(path)
    assert list(enm.load_result(path).rows()) == list(result.rows())
    with np.load(path, allow_pickle=False) as source:
        fields = dict(source)
    meta = json.loads(fields["metadata"].item())
    meta["parameters"]["n_modes"] = 1
    altered = tmp_path / "wrong-spectrum.npz"
    np.savez_compressed(altered, **{**fields, "metadata": json.dumps(meta)})
    with pytest.raises(enm.ArgumentError):
        enm.load_result(altered)
    result.with_partner[0] += 0.01
    with pytest.raises(enm.ArgumentError):
        result.save(tmp_path / "bad.npz")


def test_background_and_weighted_centering_on_paired_axes():
    w = np.random.default_rng(76).uniform(0.05, 1, (7, 7))
    w = w + w.T
    np.fill_diagonal(w, 0)
    model = _model(7, cutoff="all", spring=lambda distances, pairs: w[tuple(pairs.T)])
    chain = np.array([4, 2, 0])
    pair = enm.compare_partner_mobility(model, chain, [3, 1])
    np.testing.assert_array_equal(pair.background_atoms, [5, 6])
    np.testing.assert_array_equal(pair.partner_atoms, [3, 1])
    for keep, raw, common in (
        (np.arange(7), pair.with_partner, pair.centered_with_partner),
        (
            np.array([0, 2, 4, 5, 6]),
            pair.without_partner,
            pair.centered_without_partner,
        ),
    ):
        sub = w[np.ix_(keep, keep)]
        cov = np.linalg.pinv(np.diag(sub.sum(axis=1)) - sub, hermitian=True)
        ids = np.searchsorted(keep, chain)
        block = cov[np.ix_(ids, ids)]
        h = np.eye(3) - 1 / 3
        np.testing.assert_allclose(raw, np.diag(block), atol=1e-13)
        np.testing.assert_allclose(common, np.diag(h @ block @ h), atol=1e-13)
    assert (pair.centered_delta < 0).all()


def _cartesian(xyz):
    source = msm.convert(
        enm.pyunitwizard.quantity(xyz[None], "nm"), to_form="molsysmt.MolSys"
    )
    return enm.AnisotropicNetworkModel(source, selection="all", pbc=False, cutoff="all")


def test_cartesian_origin_terms_against_six_constraint_projection(tmp_path):
    xyz = np.random.default_rng(21).normal(size=(8, 3))
    nodes = np.array([4, 1, 5, 0, 2])
    model = _cartesian(xyz)
    result = enm.compare_partner_mobility(model, nodes, [6, 3])
    assert isinstance(result, enm.CartesianPartnerMobility)
    np.testing.assert_array_equal(result.background_atoms, [7])
    assert model._eigenvalues is None
    assert not any("733148" in u["item_id"] for u in result.attribution["uses"])
    n = len(nodes)
    # Fit independent rigid motion constraints in Cartesian coordinates.
    t = np.tile(np.eye(3), (n, 1))
    r = np.stack([np.cross(ax, xyz[nodes]).ravel() for ax in np.eye(3)], axis=1)
    design = np.column_stack((t, r))
    projector = np.eye(3 * n) - design @ np.linalg.pinv(design)
    center = np.eye(3 * n) - t @ t.T / n
    for keep, condition in [
        (np.arange(8), "with_partner"),
        (np.array([0, 1, 2, 4, 5, 7]), "without_partner"),
    ]:
        h = _cartesian(xyz[keep]).get_force_constant_matrix()
        axis = (np.searchsorted(keep, nodes)[:, None] * 3 + np.arange(3)).ravel()
        cov = np.linalg.pinv(h, hermitian=True)[np.ix_(axis, axis)]
        for prefix, p in [
            ("", np.eye(3 * n)),
            ("centered_", center),
            ("internal_", projector),
        ]:
            expected = (p @ cov @ p.T).diagonal().reshape(-1, 3).sum(axis=1)
            np.testing.assert_allclose(
                getattr(result, prefix + condition), expected, atol=1e-10
            )
    np.testing.assert_allclose(
        result.delta,
        result.internal_delta
        + result.rotation_contribution
        + result.translation_variance_delta
        + result.translation_cross_delta,
        atol=1e-12,
    )
    assert result.internal_delta.max() <= 1e-10
    assert abs(result.translation_cross_delta.sum()) < 1e-12
    rotated = xyz[:, [1, 2, 0]] + 4
    other = enm.compare_partner_mobility(_cartesian(rotated), nodes[::-1], [3, 6])
    np.testing.assert_allclose(
        other.internal_delta[::-1], result.internal_delta, atol=1e-11
    )
    result.save(tmp_path / "anm.npz")
    loaded = enm.load_result(tmp_path / "anm.npz")
    assert list(loaded.rows()) == list(result.rows())
    loaded.internal_with_partner[0] += 1
    with pytest.raises(enm.ArgumentError):
        loaded.save(tmp_path / "invalid.npz")


def test_cartesian_rejects_ambiguous_receptor_frame():
    xyz = np.random.default_rng(2).normal(size=(7, 3))
    xyz[:3] = np.arange(3)[:, None] * np.array([1.0, 0, 0])
    for receptor in ([0, 1], [0, 1, 2]):
        with pytest.raises(enm.ArgumentError):
            enm.compare_partner_mobility(_cartesian(xyz), receptor, [5])


def test_incomplete_deletion_and_invalid_inputs():
    model = _model(4, cutoff="1.1 nm")
    with pytest.raises(enm.DegenerateNetworkError):
        enm.compare_partner_mobility(model, [0, 2], [1])
    for receptor, partner in (([0], [1]), ([0, 1], [1]), ([3, 4], [1])):
        with pytest.raises(enm.ArgumentError):
            enm.compare_partner_mobility(model, receptor, partner)
    with pytest.raises(enm.ArgumentError):
        enm.compare_partner_mobility(None, [0, 1], [2])
    with pytest.raises(enm.ArgumentError, match="dense_memory_mib"):
        enm.compare_partner_mobility(model, [0, 1], [3], dense_memory_mib=1e-9)


def test_controls_respect_degree_distance_and_exclusions():
    model = _model(7, cutoff="1.1 nm")
    groups = enm.match_reporter_controls(
        model, [3], [2, 0], distance_tolerance="10 angstrom"
    )
    assert model._eigenvalues is None
    assert groups["control_atoms"] == [1, 4, 5, 6]
    a, b = groups["reporters"]
    assert a["degree"] == 2 and a["distance_nm"] == pytest.approx(1)
    assert [m["atom_index"] for m in a["controls"]] == [1, 4, 5]
    assert [m["atom_index"] for m in b["controls"]] == [6]
    restricted = enm.match_reporter_controls(
        model,
        "atom_index==3",
        [0, 1],
        distance_tolerance="1 nm",
        degree_tolerance=1,
        control_nodes=[1, 2, 3, 5],
    )
    assert restricted["control_atoms"] == [2, 5]
    assert [m["atom_index"] for m in restricted["reporters"][0]["controls"]] == [5]
    missing = enm.match_reporter_controls(
        model, [2, 3], [0], distance_tolerance="0 nm", control_nodes=[0, 3, 4]
    )
    assert missing["reporters"][0]["controls"] == []
    for options in (
        dict(site_nodes=[0]),
        dict(degree_tolerance=True),
        dict(distance_tolerance="-1 nm"),
        dict(control_nodes=[False]),
    ):
        with pytest.raises(enm.ArgumentError):
            enm.match_reporter_controls(
                model,
                **(
                    dict(site_nodes=[3], reporter_nodes=[0], distance_tolerance="0 nm")
                    | options
                ),
            )
