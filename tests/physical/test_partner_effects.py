"""Four-condition receptor PRS comparisons and portable correspondence."""

import json
from copy import deepcopy

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


@pytest.fixture
def model(network_pdb):
    return enm.GaussianNetworkModel(
        network_pdb, cutoff="all", spring=enm.InversePowerSpring(), pbc=False
    )


@pytest.fixture
def pair(model):
    return enm.compare_partner_response(model, [4, 0, 2, 3], [1, 7])


def _laplacian_effect(weights, retained, partner, normalize):
    """Independent GNM solution keyed by original atom pairs."""

    def response(nodes):
        w = weights[np.ix_(nodes, nodes)]
        matrix = np.linalg.pinv(np.diag(w.sum(axis=1)) - w, hermitian=True) ** 2
        if normalize:
            matrix /= matrix.diagonal().copy()[:, None]
        return {
            (i, j): matrix[a, b]
            for a, i in enumerate(nodes)
            for b, j in enumerate(nodes)
        }

    full = response(list(range(len(weights))))
    control = response([a for a in range(len(weights)) if a not in partner])
    return {
        (i, j): full[i, j] - control[i, j] for i in retained for j in retained if i != j
    }


@pytest.mark.parametrize("normalize", [False, True])
def test_four_weighted_laplacians_with_reordered_rectangular_axes(model, normalize):
    ref = [4, 0, 2, 3]
    var = [7, 1, 2, 5]
    reference = enm.compare_partner_response(
        model,
        ref,
        [1, 7],
        sources=[1, 0, 3],
        receivers=[2, 0, 3, 1],
        normalize=normalize,
    )
    variant = enm.compare_partner_response(
        model,
        var,
        [0, 6],
        sources=[3, 1, 2],
        receivers=[1, 3, 2, 0],
        normalize=normalize,
    )
    mapping = {4: 1, 0: 2, 2: 7, 3: 5}
    with enm.pyunitwizard.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        result = enm.compare_partner_effects(
            reference=reference, variant=variant, atom_map=mapping
        )
    a = _laplacian_effect(model.contact_weights, ref, [1, 7], normalize)
    b = _laplacian_effect(model.contact_weights, var, [0, 6], normalize)
    expected = np.array(
        [
            [
                b[mapping[i], mapping[j]] - a[i, j] if i != j else np.nan
                for j in [2, 4, 3, 0]
            ]
            for i in [0, 4, 3]
        ]
    )
    np.testing.assert_array_equal(result.source_atoms, [0, 4, 3])
    np.testing.assert_array_equal(result.receiver_atoms, [2, 4, 3, 0])
    np.testing.assert_array_equal(result.variant_source_atoms, [2, 1, 5])
    np.testing.assert_array_equal(result.variant_receiver_atoms, [7, 1, 5, 2])
    np.testing.assert_allclose(result.delta, expected, atol=1e-11)
    np.testing.assert_allclose(
        result.delta_sensitivity, np.nanmean(expected, axis=0), atol=1e-11
    )
    np.testing.assert_array_equal(result.paired_counts, [3, 2, 2, 2])
    assert np.nanmax(np.abs(expected)) > 1e-6
    reverse = enm.compare_partner_effects(
        variant, reference, atom_map={v: k for k, v in mapping.items()}
    )
    np.testing.assert_allclose(
        reverse.delta[np.ix_([2, 1, 0], [3, 0, 1, 2])], -result.delta
    )
    np.testing.assert_allclose(
        reverse.delta_sensitivity[[3, 0, 1, 2]], -result.delta_sensitivity, atol=1e-14
    )


def test_same_receptor_permutation(model, pair):
    other = enm.compare_partner_response(model, [3, 2, 4, 0], [7, 1])
    identity = enm.compare_partner_effects(pair, other)
    np.testing.assert_array_equal(identity.paired_counts, 3)
    np.testing.assert_allclose(identity.delta_sensitivity, 0, atol=1e-13)
    np.testing.assert_array_equal(np.isnan(identity.delta), np.eye(4, dtype=bool))


def test_relabel_without_changing_the_graph_has_zero_effect(network_pdb):
    system = msm.convert(network_pdb, to_form="molsysmt.MolSys")
    relabelled = msm.copy(system)
    msm.set(relabelled, element="group", selection=[1], group_name="THR")

    def compare(source):
        model = enm.GaussianNetworkModel(source, cutoff="7 angstrom", pbc=False)
        return enm.compare_partner_response(model, [0, 1, 2, 3, 4], [6, 7])

    comparison = enm.compare_partner_effects(compare(system), compare(relabelled))
    np.testing.assert_array_equal(comparison.paired_counts, 4)
    np.testing.assert_array_equal(comparison.delta_sensitivity, 0)
    assert np.any(comparison.reference.delta_sensitivity != 0)


def test_local_contact_assignments_can_differ_under_the_same_law(network_pdb):
    system = msm.convert(network_pdb, to_form="molsysmt.MolSys")
    shorter = msm.extract(system, selection=[0, 1, 3, 4, 5, 6, 7])

    def compare(source, size):
        model = enm.GaussianNetworkModel(
            source,
            cutoff="all",
            pbc=False,
            spring=enm.AtomicContactSpring(cutoff="12 angstrom"),
        )
        return enm.compare_partner_response(
            model, list(range(size - 2)), [size - 2, size - 1]
        )

    result = enm.compare_partner_effects(
        compare(system, 8), compare(shorter, 7), atom_map={0: 0, 1: 1, 3: 2, 4: 3, 5: 4}
    )
    np.testing.assert_array_equal(result.paired_counts, [4, 4, 0, 4, 4, 4])
    assert np.isnan(result.delta_sensitivity[2])
    assert np.isfinite(result.delta_sensitivity[[0, 1, 3, 4, 5]]).all()


def test_mapping_gaps_are_independent_for_rows_and_columns(model):
    ref = enm.compare_partner_response(
        model, [0, 1, 2, 3, 4], [5, 6], sources=[3, 0, 1, 2], receivers=[4, 2, 0, 3]
    )
    variant = enm.compare_partner_response(
        model, [7, 1, 2, 5, 4], [0, 6], sources=[3, 0, 1], receivers=[1, 2, 0]
    )
    result = enm.compare_partner_effects(
        ref, variant, atom_map={0: 7, 1: 1, 2: 5, 4: 2}
    )
    np.testing.assert_array_equal(result.variant_source_atoms, [-1, 7, 1, 5])
    np.testing.assert_array_equal(result.variant_receiver_atoms, [2, -1, 7, -1])
    np.testing.assert_array_equal(result.paired_counts, [3, 0, 2, 0])
    assert np.isnan(result.delta[0]).all()
    assert np.isnan(result.delta[:, [1, 3]]).all()
    expected = variant.delta[[1, 2, 0], 1] - ref.delta[[1, 2, 3], 0]
    np.testing.assert_allclose(result.delta[1:, 0], expected)
    rows = list(result.rows())
    assert rows[1] == dict(
        reference_atom=2,
        variant_atom=None,
        paired_count=0,
        reference_effect=None,
        variant_effect=None,
        delta_sensitivity=None,
    )
    assert rows[0]["variant_atom"] == 2
    assert rows[0]["variant_effect"] - rows[0]["reference_effect"] == pytest.approx(
        expected.mean()
    )
    json.dumps(rows, allow_nan=False)


def test_common_finite_support_prevents_false_variant_signal(pair):
    variant = deepcopy(pair)
    pair.with_partner.matrix[0] = np.nan
    variant.without_partner.matrix[1] = np.nan
    assert not np.allclose(variant.delta_sensitivity, pair.delta_sensitivity)
    result = enm.compare_partner_effects(pair, variant)
    np.testing.assert_array_equal(result.paired_counts, [2, 2, 1, 1])
    np.testing.assert_array_equal(result.delta_sensitivity, 0)
    assert np.isnan(result.delta[:2]).all()
    assert all(r["reference_effect"] == r["variant_effect"] for r in result.rows())


def test_evaluated_empty_support_distinguishes_mapped_from_missing(pair):
    result = enm.compare_partner_effects(pair, pair, atom_map={0: 0})
    assert np.isnan(result.delta_sensitivity).all()
    assert np.isnan(result.delta).all()
    np.testing.assert_array_equal(result.paired_counts, 0)
    rows = list(result.rows())
    assert rows[1]["variant_atom"] == 0 and rows[1]["delta_sensitivity"] is None
    assert rows[0]["variant_atom"] is None


@pytest.mark.parametrize(
    "mapping",
    [
        {},
        [],
        {0: 0, 2: 0},
        {-1: 0},
        {0: -1},
        {7: 0},
        {0: 7},
        {1.0: 2},
        {0: False},
        {True: 0},
        {0: None},
        {0: 2.0},
    ],
)
def test_invalid_correspondence(pair, mapping):
    with pytest.raises(enm.ArgumentError, match="atom_map"):
        enm.compare_partner_effects(pair, pair, atom_map=mapping)


def test_different_receptors_require_explicit_mapping(model, pair):
    other = enm.compare_partner_response(model, [0, 2, 4, 5], [1, 7])
    with pytest.raises(enm.ArgumentError, match="atom_map"):
        enm.compare_partner_effects(pair, other)
    for wrong in (None, pair.with_partner, 1, object()):
        with pytest.raises(enm.ArgumentError, match="reference"):
            enm.compare_partner_effects(wrong, pair)
        with pytest.raises(enm.ArgumentError, match="variant"):
            enm.compare_partner_effects(pair, wrong)


@pytest.mark.parametrize(
    "change, reason",
    [
        ({"factory": enm.AnisotropicNetworkModel}, "type"),
        ({"cutoff": "13 angstrom"}, "cutoff"),
        ({"spring": 1.0}, "spring"),
        ({"spring": enm.InversePowerSpring(scale=2)}, "spring"),
        ({"normalize": False}, "normalization"),
        ({"n_modes": 2}, "window"),
    ],
)
def test_reject_incomparable_protocols(network_pdb, pair, change, reason):
    options = dict(
        factory=enm.GaussianNetworkModel,
        cutoff="all",
        spring=enm.InversePowerSpring(),
        normalize=True,
        n_modes="all",
    )
    options.update(change)
    model = options["factory"](
        network_pdb, cutoff=options["cutoff"], spring=options["spring"], pbc=False
    )
    variant = enm.compare_partner_response(
        model,
        [4, 0, 2, 3],
        [1, 7],
        normalize=options["normalize"],
        n_modes=options["n_modes"],
    )
    with pytest.raises(enm.ArgumentError, match=reason):
        enm.compare_partner_effects(pair, variant)


def test_reject_different_units_and_broken_source_metadata(pair):
    other = deepcopy(pair)
    for result in (other.with_partner, other.without_partner):
        result.metadata["units"] = "nm"
    with pytest.raises(enm.ArgumentError, match="units"):
        enm.compare_partner_effects(pair, other)
    other = deepcopy(pair)
    other.with_partner.metadata["partner_comparison"]["receiver_atoms"].reverse()
    with pytest.raises(enm.ArgumentError):
        enm.compare_partner_effects(pair, other)


def test_full_spectra_can_differ_in_size_and_partial_solvers_can_differ(network_pdb):
    def response(removed, n_modes, budget):
        model = enm.AnisotropicNetworkModel(
            network_pdb, cutoff="13 angstrom", pbc=False
        )
        return enm.compare_partner_response(
            model, [4, 0, 2, 3], removed, n_modes=n_modes, dense_memory_mib=budget
        )

    a = response([1, 7], "all", 256)
    b = response([1], "all", 256)
    assert a.without_partner.n_modes != b.without_partner.n_modes
    change = enm.compare_partner_effects(a, b)
    np.testing.assert_allclose(
        change.delta_sensitivity, b.delta_sensitivity - a.delta_sensitivity, atol=1e-12
    )
    sparse = response([1, 7], 2, 0.001)
    dense = response([1, 7], 2, 256)
    np.testing.assert_allclose(
        enm.compare_partner_effects(sparse, dense).delta_sensitivity, 0, atol=1e-7
    )


def test_archive_and_real_credit_are_detached_and_do_not_rerun(
    model, tmp_path, monkeypatch
):
    ackredit = pytest.importorskip("ackredit")
    mapping = {4: 1, 0: 2, 2: 7}
    with enm.attribution():
        ref = enm.compare_partner_response(model, [4, 0, 2, 3], [1, 7])
        var = enm.compare_partner_response(model, [7, 1, 2, 5], [0, 6])
    ref.save(tmp_path / "ref.npz")
    var.save(tmp_path / "var.npz")

    def no_solve(*args, **kwargs):
        pytest.fail("Comparing saved responses must not solve a network")

    monkeypatch.setattr(enm.GaussianNetworkModel, "solve_modes", no_solve)
    with ackredit.capture("outer") as capture, enm.attribution():
        direct = enm.compare_partner_effects(ref, var, atom_map=mapping)
        from_files = enm.compare_partner_effects(
            tmp_path / "ref.npz", str(tmp_path / "var.npz"), atom_map=mapping
        )
        for comparison in (direct, from_files):
            uses = comparison.attribution["ackredit"]["uses"]
            assert [(u["used_by"], u["item_id"]) for u in uses] == [
                ("compare_partner_effects", "doi:10.1371/journal.pcbi.1000544")
            ]
    assert len(capture.attribution.to_dict()["items"]) == 1
    mapping.clear()
    ref.with_partner.matrix[:] = np.nan
    var.attribution.clear()
    assert list(direct.rows()) == list(from_files.rows())
    assert direct.variant.attribution == from_files.variant.attribution
    dest = tmp_path / "comparison.npz"
    direct.save(dest)
    with pytest.raises(FileExistsError):
        direct.save(dest)
    with ackredit.capture("read") as reader, enm.attribution():
        loaded = enm.load_result(dest)
        assert isinstance(loaded, enm.PartnerEffectComparison)
        assert loaded.attribution == direct.attribution
        assert loaded.atom_map == direct.atom_map
        for role in ("reference", "variant"):
            restored = getattr(loaded, role)
            original = getattr(from_files, role)
            assert restored.attribution == original.attribution
            assert restored.with_partner.metadata == original.with_partner.metadata
            np.testing.assert_array_equal(
                restored.without_partner.raw, original.without_partner.raw
            )
        assert list(loaded.rows()) == list(direct.rows())
        np.testing.assert_array_equal(loaded.delta, direct.delta)
    assert not reader.attribution.to_dict()["uses"]


def test_no_succeeded_credit_for_incompatible_comparison(pair):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("rejected") as capture, enm.attribution():
        with pytest.raises(enm.ArgumentError):
            enm.compare_partner_effects(pair, pair, atom_map={0: 0, 2: 0})
    assert not capture.attribution.to_dict()["uses"]


@pytest.mark.parametrize("installed", [False, True])
def test_optional_attribution_unavailable_or_broken(pair, monkeypatch, installed):
    from elastnetmt import _ackredit

    diagnostics = []

    def missing(name):
        assert installed
        raise ImportError(name)

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: installed)
    monkeypatch.setattr(_ackredit, "import_module", missing)
    monkeypatch.setattr(
        _ackredit, "emit_catalog", lambda code, **kw: diagnostics.append(code)
    )
    with enm.attribution():
        comparison = enm.compare_partner_effects(pair, pair, atom_map={0: 0})
    assert diagnostics == (["ENM-W020"] if installed else [])
    assert "ackredit" not in comparison.attribution
    assert (
        comparison.attribution["references"][0]["doi"] == "10.1371/journal.pcbi.1000544"
    )
    assert np.isnan(comparison.delta_sensitivity).all()


def test_invalid_comparison_archives(pair, tmp_path):
    comparison = enm.compare_partner_effects(pair, pair)
    dest = tmp_path / "test.npz"
    comparison.save(dest)
    with np.load(dest, allow_pickle=False) as archive:
        arrays = dict(archive)

    def damaged(**edits):
        np.savez(tmp_path / "bad.npz", **(arrays | edits))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(tmp_path / "bad.npz")

    damaged(reference_map=[0, 2])
    damaged(variant_map=[4, 4, 2, 3])
    damaged(variant_map=[4, 1, 2, 3])
    damaged(variant_map=[4.0, 0, 2, 3])
    damaged(reference_receiver_atoms=[4, 2, 0, 3])
    damaged(variant_with_partner_raw=arrays["variant_with_partner_raw"][:1])
    damaged(variant_without_partner_matrix=arrays["variant_without_partner_matrix"][:1])
    metadata = json.loads(arrays["metadata"].item())
    damaged(metadata=json.dumps(dict(metadata, attribution=None)))
    damaged(metadata=json.dumps(dict(metadata, variant={})))
    for key, value in (("units", "nm"), ("cutoff", {"value": 12, "unit": "angstrom"})):
        wrong = deepcopy(metadata)
        for role in ("reference", "variant"):
            for context in ("without_partner", "with_partner"):
                wrong[role][context]["model"][key] = value
        damaged(metadata=json.dumps(wrong))
    metadata["variant"]["units"]["normalized"] = "nm"
    damaged(metadata=json.dumps(metadata))
    with pytest.raises(enm.ArgumentError):
        enm.compare_partner_effects(dest, pair)
