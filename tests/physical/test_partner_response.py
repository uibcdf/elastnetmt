"""Fixed-geometry partner comparisons on prepared elastic networks."""

import json
from dataclasses import replace

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

GNM = enm.GaussianNetworkModel
ANM = enm.AnisotropicNetworkModel


def _model(points, factory=GNM, **kwargs):
    system = msm.convert(
        puw.quantity(np.asarray(points)[None], "nm"), to_form="molsysmt.MolSys"
    )
    return factory(system, selection="all", pbc=False, **kwargs)


def test_leaf_changes_absolute_prs_even_without_internal_stiffening():
    # The pseudoinverse for the three-node path is [[5,-1,-4],[-1,2,-1],[-4,-1,5]]/9.
    model = _model([[0.0, 0, 0], [1, 0, 0], [2, 0, 0]], cutoff="1.1 nm")
    pair = enm.compare_partner_response(
        model, [0, 1], [2], sources=[0], normalize=False
    )
    np.testing.assert_allclose(pair.without_partner.raw, [[1 / 16, 1 / 16]])
    np.testing.assert_allclose(pair.with_partner.raw, [[25 / 81, 1 / 81]])
    np.testing.assert_allclose(pair.delta, [[25 / 81 - 1 / 16, 1 / 81 - 1 / 16]])
    np.testing.assert_array_equal(pair.paired_counts, [0, 1])
    np.testing.assert_allclose(pair.delta_sensitivity, [np.nan, 1 / 81 - 1 / 16])
    assert not pair.background_atoms.size
    assert model.get_relative_fluctuations([0, 1])[0, 1] == pytest.approx(1)
    normalized = enm.compare_partner_response(model, [0, 1], [2])
    np.testing.assert_allclose(
        normalized.delta, [[0, -24 / 25], [-3 / 4, 0]], atol=1e-14
    )


@pytest.mark.parametrize("normalize", [False, True])
def test_preserves_weighted_background_and_noncontiguous_atom_ids(
    network_pdb, normalize
):
    calls = []

    def spring(distances, pairs):
        calls.append(len(pairs))
        return len(pairs) + pairs[:, 0] + pairs[:, 1] / 10

    model = GNM(
        network_pdb,
        selection="atom_index in [0,2,3,4,6,7]",
        cutoff="all",
        spring=spring,
        pbc=False,
    )
    original = model.contact_weights
    # Removing a partner must never apply a staged change or call the law again.
    model.spring = 99.0
    with puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        pair = enm.compare_partner_response(
            model,
            [4, 0, 2],
            "atom_index in [2,7]",
            sources=[1, 2],
            receivers="atom_index in [0,2,3,4,6]",
            normalize=normalize,
        )
    assert calls == [15]
    assert model._eigenvalues is None
    np.testing.assert_array_equal(model.contact_weights, original)
    np.testing.assert_array_equal(pair.receptor_atoms, [6, 0, 3])
    np.testing.assert_array_equal(pair.partner_atoms, [2, 7])
    np.testing.assert_array_equal(pair.background_atoms, [4])
    np.testing.assert_array_equal(pair.source_atoms, [0, 3])
    np.testing.assert_array_equal(pair.receiver_atoms, [6, 0, 3])
    np.testing.assert_array_equal(pair.paired_counts, [2, 1, 1])
    # Reassemble each Laplacian from its surviving edges, including atom 4.
    for result, axis in (
        (pair.without_partner, [0, 2, 3, 4]),
        (pair.with_partner, list(range(6))),
    ):
        w = original[np.ix_(axis, axis)]
        expected = np.linalg.pinv(np.diag(w.sum(axis=1)) - w, hermitian=True) ** 2
        src = [axis.index(i) for i in (0, 2)]
        dst = [axis.index(i) for i in (4, 0, 2)]
        np.testing.assert_allclose(result.raw, expected[np.ix_(src, dst)], atol=1e-14)
        if normalize:
            expected /= expected.diagonal().copy()[:, None]
        np.testing.assert_allclose(
            result.matrix, expected[np.ix_(src, dst)], atol=1e-14
        )
        assert (
            result.metadata["node_map"]["atom_index"]
            == model.atom_indices[axis].tolist()
        )
    robust = enm.summarize_prs_robustness(
        {"setting": pair.without_partner},
        {"setting": pair.with_partner},
        measure="normalized" if normalize else "raw",
    )
    np.testing.assert_allclose(robust.deltas[0], pair.delta_sensitivity)


@pytest.mark.parametrize("factory", [GNM, ANM])
def test_two_component_equivalence_and_adaptive_solver(factory, tmp_path):
    xyz = np.random.default_rng(82).uniform(0, 0.5, (14, 3))
    model = _model(xyz, factory, cutoff=".95 nm", spring=enm.InversePowerSpring())
    receptor = np.array([11, 4, 2, 9, 1, 6, 7])
    partner = np.setdiff1d(np.arange(14), receptor)
    options = dict(sources=[4, 0, 3], receivers=[5, 3, 1, 0], n_modes=4)
    reference = model.compare_subsystem_response(receptor, **options)
    for budget in (256, 0.001):
        pair = enm.compare_partner_response(
            model, receptor, partner, dense_memory_mib=budget, **options
        )
        path = tmp_path / f"{budget}.npz"
        pair.save(path)
        pair = enm.load_result(path)
        for current, expected in (
            (pair.without_partner, reference.isolated),
            (pair.with_partner, reference.full),
        ):
            np.testing.assert_array_equal(current.source_atoms, expected.source_atoms)
            np.testing.assert_array_equal(
                current.receiver_atoms, expected.receiver_atoms
            )
            np.testing.assert_allclose(
                current.matrix, expected.matrix, atol=1e-7, rtol=1e-6
            )
            assert current.n_modes == 4
            assert ("residuals" in current.metadata) == (budget < 1)
            assert set(r["id"] for r in current.attribution["references"]) <= set(
                r["id"] for r in pair.attribution["references"]
            )


@pytest.mark.parametrize("factory", [GNM, ANM])
def test_input_permutation_and_retained_third_component(factory):
    xyz = np.random.default_rng(104).normal(size=(11, 3))
    receptor, partner = [3, 2, 0, 1, 4, 5], [9, 6, 7]
    model = _model(xyz, factory, cutoff="all")
    first = enm.compare_partner_response(model, receptor, partner)
    np.testing.assert_array_equal(first.background_atoms, [8, 10])
    perm = np.random.default_rng(905).permutation(len(xyz))
    index = np.argsort(perm)
    other = enm.compare_partner_response(
        _model(xyz[perm], factory, cutoff="all"), index[receptor], index[partner]
    )
    np.testing.assert_array_equal(perm[other.receptor_atoms], first.receptor_atoms)
    np.testing.assert_allclose(other.delta, first.delta, atol=1e-12)
    retained = _model(xyz[receptor + [8, 10]], factory, cutoff="all")
    ref = retained.perturbation_response(
        sources=list(range(6)), receivers=list(range(6))
    )
    np.testing.assert_allclose(first.without_partner.matrix, ref.matrix, atol=1e-12)
    alone = _model(xyz[receptor], factory, cutoff="all").perturbation_response()
    assert not np.allclose(alone.matrix, ref.matrix)


@pytest.mark.parametrize("normalize", [True, False])
def test_portable_response_and_detached_attribution(network_pdb, tmp_path, normalize):
    ackredit = pytest.importorskip("ackredit")
    path = tmp_path / "partner.npz"
    model = GNM(network_pdb, cutoff="all", pbc=False)
    with ackredit.capture("partners") as capture, enm.attribution():
        for _ in range(2):
            pair = enm.compare_partner_response(
                model, [0, 4, 6, 2], [5, 1], sources=[2], normalize=normalize
            )
            uses = pair.attribution["ackredit"]["uses"]
            assert {u["used_by"] for u in uses} == {"compare_partner_response"}
            assert {
                "doi:10.1016/S1359-0278(97)00024-2",
                "doi:10.1371/journal.pcbi.1000544",
            } <= {u["item_id"] for u in uses}
            assert any(
                u["roles"] == ["executed_software"]
                and u["item_id"].startswith("software:molsysmt:")
                for u in uses
            )
        pair.save(path)
    assert len(capture.attribution.to_dict()["items"]) == 3
    with pytest.raises(FileExistsError):
        pair.save(path)
    with ackredit.capture("reader") as reader, enm.attribution():
        other = enm.load_result(path)
        assert isinstance(other, enm.PartnerResponse)
        assert other.attribution == pair.attribution
        assert other.without_partner.metadata == pair.without_partner.metadata
        assert other.with_partner.attribution == pair.with_partner.attribution
        np.testing.assert_array_equal(other.delta, pair.delta)
        np.testing.assert_array_equal(other.delta_sensitivity, pair.delta_sensitivity)
        np.testing.assert_array_equal(other.background_atoms, [3, 7])
        np.testing.assert_array_equal(other.paired_counts, [1, 1, 0, 1])
        other.with_partner.save(tmp_path / "component.npz")
        single = enm.load_result(tmp_path / "component.npz")
        assert isinstance(single, enm.PerturbationResponse)
        assert single.metadata["partner_comparison"]["partner_atoms"] == [5, 1]
    assert not reader.attribution.to_dict()["uses"]


def test_partner_archive_keeps_contact_method_without_ackredit(
    network_pdb, tmp_path, monkeypatch
):
    from elastnetmt import _ackredit

    monkeypatch.setattr(_ackredit, "is_installed", lambda library: False)
    model = ANM(
        network_pdb,
        cutoff="all",
        pbc=False,
        spring=enm.AtomicContactSpring(cutoff="12 angstrom"),
    )
    with enm.attribution():
        result = enm.compare_partner_response(model, [0, 1, 2, 3], [4, 5])
    path = tmp_path / "contacts.npz"
    result.save(path)
    restored = enm.load_result(path)
    assert "ackredit" not in restored.attribution
    assert restored.attribution == result.attribution
    assert {
        "doi:10.1088/1478-3975/ac50ba",
        "doi:10.1371/journal.pcbi.1000544",
    } <= {entry["id"] for entry in restored.attribution["references"]}
    for response in (restored.with_partner, restored.without_partner):
        assert response.metadata["spring"] == model.spring_parameters
    np.testing.assert_array_equal(restored.delta, result.delta)


def test_signed_profile_uses_only_paired_finite_sources(network_pdb):
    pair = enm.compare_partner_response(
        GNM(network_pdb, cutoff="all", pbc=False),
        [0, 1, 2, 3],
        [4, 5],
        sources=[0, 1, 2],
    )
    # A missing row in either condition removes that source in both means.
    pair.with_partner.matrix[0] = np.nan
    pair.without_partner.matrix[1] = np.nan
    np.testing.assert_array_equal(pair.paired_counts, [1, 1, 0, 1])
    expected = pair.delta[2]
    expected[2] = np.nan
    np.testing.assert_allclose(pair.delta_sensitivity, expected)


def test_structure_index_and_periodic_boundary(network_pdb, tmp_path):
    first = msm.convert(network_pdb, to_form="molsysmt.MolSys")
    ensemble = msm.append_structures(first, first)
    model = GNM(ensemble, structure_index=1, pbc=False)
    pair = enm.compare_partner_response(model, [0, 1, 2], [5, 7])
    pair.save(tmp_path / "second.npz")
    assert enm.load_result(tmp_path / "second.npz").structure_index == 1
    msm.set(first, box=puw.quantity(4 * np.eye(3)[None], "nm"))
    with pytest.raises(enm.ArgumentError, match="nonperiodic"):
        enm.compare_partner_response(GNM(first, pbc=True), [0, 1, 2], [5, 7])


def test_damaged_or_mismatched_evidence_is_rejected(network_pdb, tmp_path):
    pair = enm.compare_partner_response(
        GNM(network_pdb, pbc=False), [6, 2, 4], [1, 3], n_modes=2
    )
    path = tmp_path / "pair.npz"
    pair.save(path)
    with np.load(path, allow_pickle=False) as original:
        arrays = dict(original)

    def check(**changes):
        np.savez(tmp_path / "bad.npz", **dict(arrays, **changes))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(tmp_path / "bad.npz")

    check(partner_atoms=[0, 3])
    check(receiver_atoms=[6, 2, 1])
    check(receiver_atoms=pair.receiver_atoms[::-1])
    check(source_atoms=pair.source_atoms[::-1])
    check(receptor_atoms=[2, 2, 4])
    check(receptor_atoms=pair.receptor_atoms[::-1])
    check(with_partner_matrix=-arrays["with_partner_matrix"])
    check(with_partner_raw=arrays["with_partner_raw"][:2])
    check(without_partner_matrix=arrays["without_partner_matrix"][:, 1:])
    meta = json.loads(arrays["metadata"].item())
    check(metadata=json.dumps(dict(meta, n_modes="all")))
    check(metadata=json.dumps(dict(meta, normalized=False)))
    changed = dict(meta["with_partner"], total_modes=999)
    check(metadata=json.dumps(dict(meta, with_partner=changed)))
    check(metadata=json.dumps(dict(meta, units={"raw": "nm"})))
    check(metadata=json.dumps(dict(meta, with_partner=meta["without_partner"])))
    other = replace(pair.with_partner, receiver_atoms=pair.receiver_atoms[::-1])
    with pytest.raises(enm.ArgumentError):
        replace(pair, with_partner=other).save(tmp_path / "bad-order.npz")


@pytest.mark.parametrize(
    "change",
    [
        {"partner": [1, 2]},
        {"partner": [3, 3]},
        {"receptor": None},
        {"partner": []},
        {"partner": [True, 3]},
        {"partner": [3.0]},
        {"partner": -1},
        {"partner": 8},
        {"partner": 'atom_name=="CB"'},
        {"sources": [1, 1]},
        {"receivers": [3]},
        {"sources": "atom_index==4"},
        {"normalize": 1},
        {"n_modes": 0},
        {"n_modes": 7},
        {"dense_memory_mib": 0},
        {"receptor": [0], "partner": [1, 2, 3, 4, 5, 6, 7]},
    ],
)
def test_invalid_partner_queries(network_pdb, change):
    options = dict(receptor=[0, 1, 2], partner=[3, 4])
    model = GNM(network_pdb, pbc=False)
    with pytest.raises(enm.ArgumentError):
        enm.compare_partner_response(model, **(options | change))


def test_no_success_credit_on_failed_network_and_no_truncated_cluster(network_pdb):
    ackredit = pytest.importorskip("ackredit")
    disconnected = _model(
        [[0.0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]], cutoff="1.1 nm"
    )
    tied = GNM(network_pdb, cutoff="all", pbc=False)
    with ackredit.capture("incomplete") as capture, enm.attribution():
        with pytest.raises(enm.DegenerateNetworkError) as failure:
            enm.compare_partner_response(disconnected, [0, 2, 3], 1)
        assert "without_partner" in " ".join(failure.value.__notes__)
        with pytest.raises(enm.ArgumentError, match="cluster"):
            enm.compare_partner_response(tied, [0, 1, 2, 3], [4, 5, 6, 7], n_modes=1)
        with pytest.raises(enm.ArgumentError, match="nonperiodic"):
            enm.compare_partner_response(None, [0, 1], 2)
    assert not capture.attribution.to_dict()["uses"]
