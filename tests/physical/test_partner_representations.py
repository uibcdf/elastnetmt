"""Controlled changes of partner representation on a fixed receptor graph."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


def _direct_operator(weight, xyz, components):
    """Independent dense Laplacian or central-force Hessian."""
    n = len(weight)
    operator = np.zeros((n * components, n * components))
    for i, j in zip(*np.nonzero(np.triu(weight)), strict=True):
        vector = xyz[i] - xyz[j]
        direction = vector / np.linalg.norm(vector) if components == 3 else [1.0]
        gradient = np.zeros((n, components))
        gradient[i] = direction
        gradient[j] = -gradient[i]
        operator += weight[i, j] * np.outer(gradient, gradient)
    return operator


def _direct_prs(weight, xyz, components, normalized):
    n = len(weight)
    operator = _direct_operator(weight, xyz, components)
    covariance = np.linalg.pinv(operator, hermitian=True).reshape(
        n, components, n, components
    )
    response = np.sum(covariance**2, axis=(1, 3)) / components
    if normalized:
        response /= np.diag(response).copy()[:, None]
    return response


@pytest.mark.parametrize(
    "factory,dim", [(enm.GaussianNetworkModel, 1), (enm.AnisotropicNetworkModel, 3)]
)
@pytest.mark.parametrize("match", [False, True])
@pytest.mark.parametrize("normalize", [False, True])
def test_weighted_graphs_and_independent_prs(
    network_pdb, factory, dim, match, normalize
):
    calls = []

    def spring(distances, pairs):
        calls.append(len(pairs))
        return 1.0 + pairs[:, 0] / 7 + pairs[:, 1] / 10

    model = factory(network_pdb, cutoff="all", spring=spring, pbc=False)
    initial = model.contact_weights.copy()
    spectrum = model.get_eigenvalues().copy()
    model.spring = 120.0
    receptor = [3, 0, 2, 1]
    partner = [7, 5, 4]
    site = [3, 0, 1]
    sources = [1, 3]
    receivers = [3, 2, 1, 0]
    xyz = enm.pyunitwizard.get_value(
        msm.get(model.molecular_system, coordinates=True), to_unit="nm"
    )[0]
    with enm.pyunitwizard.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        result = enm.compare_partner_representations(
            model,
            receptor,
            partner,
            reduced_partner=[7, 4],
            footprint=site,
            match_interface_weight=match,
            normalize=normalize,
            sources=sources,
            receivers=receivers,
        )
    assert calls == [28]
    np.testing.assert_array_equal(model.contact_weights, initial)
    np.testing.assert_array_equal(model.get_eigenvalues(), spectrum)
    np.testing.assert_array_equal(result.control.source_atoms, [0, 1])
    np.testing.assert_array_equal(result.control.receiver_atoms, [1, 2, 0, 3])
    np.testing.assert_array_equal(result.reduced.background_atoms, [6])
    assert result.control.matrix is result.reduced.without_partner.matrix
    np.testing.assert_array_equal(result.paired_counts, [1, 2, 1, 2])
    assert result.match_interface_weight == match
    assert not result.match_effective_stiffness
    assert result.effective_stiffness is None
    cross = initial[np.ix_(receptor, partner)].sum()
    retained = initial[np.ix_(receptor, [7, 4])].sum()
    summary = {row["representation"]: row for row in result.rows()}
    assert summary["reduced"]["interface_weight"] == pytest.approx(
        cross if match else retained
    )
    assert summary["reduced"]["interface_edges"] == 8
    assert summary["reduced"]["interface_scale"] == pytest.approx(
        cross / retained if match else 1
    )
    assert summary["reduced"]["partner_nodes"] == 2
    assert set(summary["footprint"]["reinforced_atoms"]) == set(site)
    assert result.structure_index == 0
    np.testing.assert_array_equal(result.receiver_atoms, [1, 2, 0, 3])
    assert summary["explicit"]["partner_edges"] == 3
    assert summary["explicit"]["background_edges"] == 7
    assert summary["footprint"]["added_weight"] == pytest.approx(cross)
    assert summary["footprint"]["reinforced_edges"] == 3
    assert summary["footprint"]["receptor_weight"] == pytest.approx(
        summary["control"]["receptor_weight"] + cross
    )
    responses = {"control": result.control, **result.responses}
    for name, kept in (
        ("explicit", range(8)),
        ("reduced", [0, 1, 2, 3, 4, 6, 7]),
        ("control", [0, 1, 2, 3, 6]),
        ("footprint", [0, 1, 2, 3, 6]),
    ):
        expected = initial.copy()
        if name == "reduced" and match:
            expected[np.ix_(receptor, [7, 4])] *= cross / retained
            expected[np.ix_([7, 4], receptor)] *= cross / retained
        if name == "footprint":
            expected[np.ix_(site, site)] += cross / 3
            np.fill_diagonal(expected, 0.0)
        expected = expected[np.ix_(kept, kept)]
        edges, weights = result.contacts(name)
        reconstructed = np.zeros_like(initial)
        i, j = edges.T
        reconstructed[i, j] = reconstructed[j, i] = weights
        np.testing.assert_allclose(
            reconstructed[np.ix_(kept, kept)], expected, rtol=1e-13
        )
        assert len(weights) == np.count_nonzero(expected) // 2
        native = _direct_prs(expected, xyz[list(kept)], dim, normalize)
        np.testing.assert_allclose(
            responses[name].matrix,
            native[np.ix_([0, 1], [1, 2, 0, 3])],
            rtol=1e-8,
            atol=1e-11,
        )
    paired = enm.compare_partner_effects(result.explicit, result.reduced)
    profiles = result.delta_sensitivity
    np.testing.assert_allclose(
        profiles["reduced"] - profiles["explicit"], paired.delta_sensitivity, atol=1e-12
    )
    np.testing.assert_allclose(
        profiles["footprint"],
        result.footprint.sensitivity - result.control.sensitivity,
        atol=1e-12,
    )
    assert calls == [28]


@pytest.fixture
def complex_model(network_pdb):
    return enm.GaussianNetworkModel(
        network_pdb,
        selection="atom_index in [0,1,2,3,4,6,7]",
        cutoff="8 angstrom",
        pbc=False,
    )


def compare(model, **settings):
    options = dict(
        receptor=[2, 0, 3, 1],
        partner=[4, 5],
        reduced_partner=[4],
        footprint="interface",
    )
    return enm.compare_partner_representations(model, **(options | settings))


def test_disconnected_deletion_is_not_silently_repaired(network_pdb):
    model = enm.GaussianNetworkModel(
        network_pdb,
        selection="atom_index in [0,1,2,3,4,6,7]",
        cutoff="7 angstrom",
        pbc=False,
    )
    with pytest.raises(enm.DegenerateNetworkError) as failure:
        compare(model)
    assert "without_partner" in " ".join(failure.value.__notes__)


@pytest.mark.parametrize("reduced", [None, "atom_index in [0,4]"])
@pytest.mark.parametrize("footprint", [None, "interface", "atom_index in [0,1,2,7]"])
def test_selection_scope_and_archives(complex_model, tmp_path, reduced, footprint):
    result = compare(complex_model, reduced_partner=reduced, footprint=footprint)
    path = tmp_path / "graphs.npz"
    result.save(path)
    with pytest.raises(FileExistsError):
        result.save(path)
    restored = enm.load_result(path)
    assert isinstance(restored, enm.PartnerRepresentationComparison)
    assert list(restored.rows()) == list(result.rows())
    assert restored.attribution == result.attribution
    np.testing.assert_array_equal(restored.explicit.partner_atoms, [4, 6])
    np.testing.assert_array_equal(restored.explicit.background_atoms, [7])
    if reduced is None:
        assert restored.reduced is None
        with pytest.raises(enm.ArgumentError):
            restored.contacts("reduced")
    else:
        np.testing.assert_array_equal(restored.reduced.partner_atoms, [4])
        restored.reduced.save(tmp_path / "mobile.npz")
        mobile = enm.load_result(tmp_path / "mobile.npz")
        np.testing.assert_array_equal(mobile.delta, result.reduced.delta)
        np.testing.assert_array_equal(mobile.background_atoms, [7])
    if footprint is None:
        assert restored.footprint is None
    else:
        expected = [2, 0, 3, 1] if footprint == "interface" else [0, 1, 2]
        np.testing.assert_array_equal(restored.footprint_atoms, expected)
        restored.footprint.save(tmp_path / "local.npz")
        loaded = enm.load_result(tmp_path / "local.npz")
        assert loaded.metadata["response_context"] == "footprint"
        assert loaded.metadata == result.footprint.metadata
    for name in result.responses:
        np.testing.assert_array_equal(
            restored.delta_sensitivity[name], result.delta_sensitivity[name]
        )
        assert restored.responses[name].metadata == result.responses[name].metadata


@pytest.mark.parametrize(
    "change",
    [
        {"match_interface_weight": 1},
        {"match_effective_stiffness": 1},
        {"match_effective_stiffness": True, "match_interface_weight": True},
        {"match_effective_stiffness": True, "reduced_partner": None, "footprint": None},
        {"reduced_partner": None, "match_interface_weight": True},
        {"reduced_partner": []},
        {"reduced_partner": [4, 5]},
        {"reduced_partner": [1]},
        {"reduced_partner": [4, 4]},
        {"reduced_partner": [False, 4]},
        {"reduced_partner": "atom_index==3"},
        {"footprint": [0]},
        {"footprint": [0, 0]},
        {"footprint": [0, 4]},
        {"footprint": "atom_index==7"},
        {"footprint": [0, 1.0]},
        {"partner": [0, 2]},
        {"n_modes": 0},
        {"normalize": 1},
    ],
)
def test_invalid_interventions(complex_model, change):
    with pytest.raises(enm.ArgumentError):
        compare(complex_model, **change)


def test_actual_sparse_solver_and_single_control(complex_model, monkeypatch, tmp_path):
    calls = []
    original = enm.GaussianNetworkModel.solve_modes

    def solve(model, *args, **kwargs):
        calls.append(model.n_nodes)
        return original(model, *args, **kwargs)

    monkeypatch.setattr(enm.GaussianNetworkModel, "solve_modes", solve)
    report = compare(
        complex_model,
        match_interface_weight=True,
        n_modes=1,
        dense_memory_mib=0.001,
        normalize=False,
    )
    assert calls == [5, 7, 6, 5]
    assert "residuals" in report.reduced.with_partner.metadata
    assert "residuals" not in report.control.metadata
    report.save(tmp_path / "sparse.npz")
    saved = enm.load_result(tmp_path / "sparse.npz")
    assert calls == [5, 7, 6, 5]
    assert saved.match_interface_weight
    np.testing.assert_array_equal(saved.reduced.delta, report.reduced.delta)


def test_interface_weight_excludes_contacts_to_background():
    # Receptor 0--1 reaches the reduced partner 4 only through background 2.
    xyz = np.array(
        [[[0.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0], [1.0, 0.8, 0], [3.0, 0, 0]]]
    )
    system = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    model = enm.GaussianNetworkModel(
        system, selection="all", cutoff="1.1 nm", pbc=False
    )
    options = dict(receptor=[0, 1], partner=[3, 4], reduced_partner=[4])
    result = enm.compare_partner_representations(model, **options)
    stats = {row["representation"]: row for row in result.rows()}
    assert stats["explicit"]["interface_atoms"] == [1]
    assert stats["reduced"]["interface_weight"] == 0
    assert stats["reduced"]["background_edges"] == 2
    with pytest.raises(enm.ArgumentError, match="direct receptor"):
        enm.compare_partner_representations(
            model, **options, match_interface_weight=True
        )
    with pytest.raises(enm.ArgumentError, match="existing edge"):
        enm.compare_partner_representations(model, **options, footprint="interface")


def test_all_profiles_use_identical_observations(complex_model):
    result = compare(complex_model)
    result.control.matrix[0] = np.nan
    result.reduced.with_partner.matrix[1] = np.nan
    result.footprint.matrix[2] = np.nan
    np.testing.assert_array_equal(result.paired_counts, [1, 1, 1, 0])
    for name, response in result.responses.items():
        expected = response.matrix[3] - result.control.matrix[3]
        expected[3] = np.nan
        np.testing.assert_allclose(result.delta_sensitivity[name], expected)


def test_credits_follow_only_completed_branches(complex_model, tmp_path):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("mobile") as mobile, enm.attribution():
        compare(complex_model, footprint=None)
    assert not any("allomt" in i["id"] for i in mobile.attribution.to_dict()["items"])
    with ackredit.capture("representations") as cap, enm.attribution():
        for _ in range(2):
            report = compare(complex_model)
            uses = report.attribution["ackredit"]["uses"]
            assert {use["used_by"] for use in uses} == {
                "compare_partner_representations"
            }
            assert (
                sum(
                    "allomt" in use["item_id"]
                    and "reference_implementation" in use["roles"]
                    for use in uses
                )
                == 1
            )
            assert any(
                use["item_id"] == "doi:10.1371/journal.pcbi.1000544" for use in uses
            )
    assert len(cap.attribution.to_dict()["items"]) == 4
    assert not any(
        "allomt" in item["id"] for item in report.reduced.attribution["references"]
    )
    assert any(
        "allomt" in item["id"] for item in report.footprint.attribution["references"]
    )
    report.save(tmp_path / "full.npz")
    with ackredit.capture("reader") as cap, enm.attribution():
        restored = enm.load_result(tmp_path / "full.npz")
        assert restored.attribution == report.attribution
    assert not cap.attribution.to_dict()["uses"]
    with ackredit.capture("failed") as cap, enm.attribution():
        with pytest.raises(enm.ArgumentError):
            compare(complex_model, footprint=[0])
    assert not cap.attribution.to_dict()["uses"]


def test_optional_credit_absent_and_unmatched_reduction(complex_model, monkeypatch):
    from elastnetmt import _ackredit

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: False)
    with enm.attribution():
        report = compare(complex_model)
    assert "ackredit" not in report.attribution
    assert any("allomt" in ref["id"] for ref in report.attribution["references"])
    smaller = enm.GaussianNetworkModel(
        complex_model.molecular_system,
        selection="atom_index in [0,1,2,3,4,7]",
        cutoff="8 angstrom",
        pbc=False,
    )
    independent = enm.compare_partner_response(smaller, [2, 0, 3, 1], [4])
    np.testing.assert_allclose(report.reduced.delta, independent.delta, atol=1e-13)
    rows = {r["representation"]: r for r in report.rows()}
    assert rows["reduced"]["interface_scale"] == 1
    assert rows["reduced"]["interface_weight"] < rows["explicit"]["interface_weight"]


def test_archives_reject_inconsistent_comparisons(complex_model, tmp_path):
    report = compare(complex_model, match_interface_weight=True)
    report.save(tmp_path / "result.npz")
    with np.load(tmp_path / "result.npz", allow_pickle=False) as data:
        fields = dict(data)

    def check(**changes):
        np.savez(tmp_path / "damaged.npz", **(fields | changes))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(tmp_path / "damaged.npz")

    check(edges=fields["edges"][1:])
    edges = fields["edges"].copy()
    edges[0] = edges[1, ::-1]
    check(edges=edges)
    check(weights=-fields["weights"])
    changed = fields["weights"].copy()
    changed[0] += 0.1
    check(weights=changed)
    check(reduced_atoms=[7])
    check(reduced_matrix=fields["reduced_matrix"][:1])
    check(footprint_raw=fields["footprint_raw"][1:])
    check(receiver_atoms=fields["receiver_atoms"][::-1])
    metadata = json.loads(fields["metadata"].item())
    check(metadata=json.dumps(dict(metadata, weight_unit="nm")))
    check(metadata=json.dumps(dict(metadata, reduced=None)))
    for branch, key, value in [
        ("footprint", "added_weight", 0),
        ("footprint", "footprint_atoms", [4, 6]),
        ("footprint", "added_per_edge", 0),
        ("reduced", "interface_scale", 0),
        ("reduced", "match_interface_weight", False),
    ]:
        damaged = json.loads(fields["metadata"].item())
        damaged[branch]["model"]["partner_representation"][key] = value
        check(metadata=json.dumps(damaged))


@pytest.mark.parametrize(
    "factory,dim", [(enm.GaussianNetworkModel, 1), (enm.AnisotropicNetworkModel, 3)]
)
def test_effective_stiffness_with_mobile_background(network_pdb, factory, dim):
    calls = []

    def spring(distances, pairs):
        calls.append(len(pairs))
        return 1.0 + pairs[:, 0] / 7 + pairs[:, 1] / 10

    model = factory(network_pdb, cutoff="all", spring=spring, pbc=False)
    initial = model.contact_weights.copy()
    spectrum = model.get_eigenvalues().copy()
    previous = model.last_attribution
    receptor = [6, 1, 4, 3]
    partner = [2, 5, 7]
    retained = [5, 2]
    options = dict(
        receptor=receptor,
        partner=partner,
        reduced_partner=retained,
        footprint="interface",
        match_effective_stiffness=True,
    )
    result = enm.compare_partner_representations(model, **options)
    assert result.match_effective_stiffness and not result.match_interface_weight
    assert model.last_attribution is previous
    np.testing.assert_array_equal(model.contact_weights, initial)
    np.testing.assert_array_equal(model.get_eigenvalues(), spectrum)
    np.testing.assert_array_equal(result.reduced.background_atoms, [0])
    rows = {row["representation"]: row for row in result.rows()}
    scale = rows["reduced"]["interface_scale"]
    assert scale > 1
    assert rows["reduced"]["interface_weight"] != pytest.approx(
        rows["explicit"]["interface_weight"]
    )
    xyz = enm.pyunitwizard.get_value(
        msm.get(model.molecular_system, coordinates=True), to_unit="nm"
    )[0]
    # Reorder each graph manually and eliminate its environment via SVD.
    # Node zero couples directly to receptor and partner in the mobile graphs.
    size = len(receptor) * dim
    relaxed = {}
    for name, mobile in (
        ("control", []),
        ("explicit", partner),
        ("reduced", retained),
        ("footprint", []),
    ):
        axis = receptor + [0] + mobile
        expected = initial.copy()
        if name == "reduced":
            expected[np.ix_(receptor, mobile)] *= scale
            expected[np.ix_(mobile, receptor)] *= scale
        if name == "footprint":
            expected[np.ix_(receptor, receptor)] += (
                result.effective_stiffness["explicit"] / 6
            )
            np.fill_diagonal(expected, 0.0)
        expected = expected[np.ix_(axis, axis)]
        edges, weights = result.contacts(name)
        i, j = edges.T
        np.testing.assert_allclose(
            weights,
            expected[[axis.index(k) for k in i], [axis.index(k) for k in j]],
            atol=1e-12,
            rtol=0,
        )
        matrix = _direct_operator(expected, xyz[axis], dim)
        coupling = matrix[:size, size:]
        relaxed[name] = (
            matrix[:size, :size]
            - coupling @ np.linalg.pinv(matrix[size:, size:]) @ coupling.T
        )
        measured = np.trace(relaxed[name] - relaxed["control"]) / 2
        assert rows[name]["effective_stiffness"] == pytest.approx(measured, abs=1e-10)
        assert result.effective_stiffness[name] == rows[name]["effective_stiffness"]
        if name != "control":
            assert measured == pytest.approx(
                result.effective_stiffness["explicit"], abs=1e-8
            )
            prs = _direct_prs(expected, xyz[axis], dim, True)
            np.testing.assert_allclose(
                result.responses[name].matrix, prs[:4, :4], atol=1e-9
            )
    assert not np.allclose(relaxed["explicit"], relaxed["reduced"])
    other = enm.compare_partner_representations(
        model, **options, normalize=False, sources=[1], receivers=[3, 2], n_modes=2
    )
    assert result.effective_stiffness == other.effective_stiffness
    np.testing.assert_array_equal(
        result.contacts("reduced")[1], other.contacts("reduced")[1]
    )
    assert calls == [28]


def _two_bridges(weight):
    # Each independent path of two equal springs contributes half its
    # spring weight. There is also one receptor edge in the control.
    xyz = np.array([[[0.0, 0, 0], [1.0, 0, 0], [0.5, 0.8, 0], [0.5, -0.8, 0]]])
    system = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    return enm.GaussianNetworkModel(
        system,
        selection="all",
        cutoff="1.1 nm",
        pbc=False,
        spring=lambda distances, pairs: np.where((pairs == 3).any(axis=1), weight, 1.0),
    )


@pytest.mark.parametrize("weight", [1.0, 2.75, 63.0])
def test_effective_stiffness_in_series(weight):
    report = enm.compare_partner_representations(
        _two_bridges(weight),
        [1, 0],
        [2, 3],
        reduced_partner=[2],
        footprint="interface",
        match_effective_stiffness=True,
    )
    rows = {r["representation"]: r for r in report.rows()}
    assert rows["reduced"]["interface_scale"] == pytest.approx(1 + weight)
    for name in report.responses:
        assert report.effective_stiffness[name] == pytest.approx((1 + weight) / 2)
    assert rows["footprint"]["added_weight"] == pytest.approx((1 + weight) / 2)
    assert rows["explicit"]["interface_weight"] == pytest.approx(2 * (1 + weight))


def test_unreachable_stiffness_and_dense_budget(complex_model):
    with pytest.raises(enm.ArgumentError, match="reachable"):
        enm.compare_partner_representations(
            _two_bridges(64.0),
            [0, 1],
            [2, 3],
            reduced_partner=[2],
            match_effective_stiffness=True,
        )
    with pytest.raises(enm.ArgumentError, match="dense static relaxation"):
        compare(
            complex_model,
            match_effective_stiffness=True,
            n_modes=1,
            dense_memory_mib=0.001,
        )


def test_single_attachment_has_no_relaxed_increment():
    xyz = np.array([[[0.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0], [3.0, 0, 0]]])
    system = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    model = enm.GaussianNetworkModel(
        system, selection="all", cutoff="1.1 nm", pbc=False
    )
    with pytest.raises(enm.ArgumentError, match="positive stiffness"):
        enm.compare_partner_representations(
            model, [0, 1], [2, 3], reduced_partner=[2], match_effective_stiffness=True
        )


def test_stiffness_match_never_scales_indirect_background_contacts():
    # Node 3 bridges the receptor. The retained node 4 has only a spring to 2.
    xyz = np.array(
        [[[0.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0], [0.5, 0.8, 0], [3.0, 0, 0]]]
    )
    system = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    model = enm.GaussianNetworkModel(
        system, selection="all", cutoff="1.1 nm", pbc=False
    )
    options = dict(receptor=[0, 1], partner=[3, 4], match_effective_stiffness=True)
    report = enm.compare_partner_representations(
        model, **options, footprint="interface"
    )
    assert report.effective_stiffness["explicit"] == pytest.approx(0.5)
    with pytest.raises(enm.ArgumentError, match="direct receptor"):
        enm.compare_partner_representations(model, **options, reduced_partner=[4])


@pytest.mark.parametrize(
    "selection", [{"reduced_partner": None}, {"footprint": None}, {}]
)
def test_relaxed_match_reopens_without_solver(
    complex_model, tmp_path, monkeypatch, selection
):
    report = compare(complex_model, match_effective_stiffness=True, **selection)
    assert set(report.effective_stiffness) == {"control", *report.responses}
    path = tmp_path / "stiffness.npz"
    report.save(path)

    def forbidden(*args, **kwargs):
        pytest.fail("Archive reader invoked a solver")

    monkeypatch.setattr(enm.GaussianNetworkModel, "solve_modes", forbidden)
    monkeypatch.setattr(enm.GaussianNetworkModel, "reduce", forbidden)
    monkeypatch.setattr(np.linalg, "solve", forbidden)
    restored = enm.load_result(path)
    assert restored.effective_stiffness == report.effective_stiffness
    assert list(restored.rows()) == list(report.rows())
    for name in report.responses:
        np.testing.assert_array_equal(
            restored.contacts(name)[1], report.contacts(name)[1]
        )
        np.testing.assert_array_equal(
            restored.delta_sensitivity[name], report.delta_sensitivity[name]
        )


def test_damaged_relaxed_match(complex_model, tmp_path):
    report = compare(complex_model, match_effective_stiffness=True)
    path = tmp_path / "stiffness.npz"
    report.save(path)
    with np.load(path, allow_pickle=False) as data:
        fields = dict(data)
    for branch, key, value in [
        (None, "effective_stiffness", None),
        ("measured", "explicit", 0.0),
        ("measured", "control", 1.0),
        ("measured", "reduced", float("nan")),
        ("measured", "footprint", 0.0),
        ("reduced", "match_interface_weight", True),
        ("reduced", "interface_scale", 1.25),
        ("reduced", "target_stiffness", -1),
        ("footprint", "effective_stiffness", -1),
        ("footprint", "added_weight", 0),
    ]:
        meta = json.loads(fields["metadata"].item())
        if branch is None:
            meta.pop(key)
        elif branch == "measured":
            meta["effective_stiffness"][key] = value
        else:
            meta[branch]["model"]["partner_representation"][key] = value
        np.savez(path, **(fields | {"metadata": json.dumps(meta)}))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(path)


def test_stiffness_attribution_and_independent_verification(
    complex_model, monkeypatch, tmp_path
):
    from elastnetmt._private.partner_stiffness import StiffnessTarget

    ackredit = pytest.importorskip("ackredit")
    vsa = "doi:10.1063/1.3013558"
    with ackredit.capture("relaxation") as captured, enm.attribution():
        nominal = compare(complex_model, match_interface_weight=True)
        assert vsa not in {r["id"] for r in nominal.attribution["references"]}
        report = compare(complex_model, match_effective_stiffness=True)
    uses = [r for r in captured.attribution.to_dict()["uses"] if r["item_id"] == vsa]
    assert [r["used_by"] for r in uses] == ["compare_partner_representations"]
    assert vsa not in {r["id"] for r in report.explicit.attribution["references"]}
    for part in [report, report.reduced, report.reduced.with_partner, report.footprint]:
        assert vsa in {r["id"] for r in part.attribution["references"]}
    path = tmp_path / "matched.npz"
    report.save(path)
    with ackredit.capture("reader") as reader, enm.attribution():
        assert enm.load_result(path).attribution == report.attribution
    assert not reader.attribution.to_dict()["uses"]
    # Force the fitting step to return a plausible positive but wrong scale.
    monkeypatch.setattr(StiffnessTarget, "interface_scale", lambda *args: 1.0)
    with ackredit.capture("failed verification") as failed, enm.attribution():
        with pytest.raises(enm.InvalidSpectrumError, match="half-trace"):
            compare(complex_model, match_effective_stiffness=True)
    assert not failed.attribution.to_dict()["uses"]
