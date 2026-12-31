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
