"""Local spring edits and comparisons of separately prepared networks."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

GNM = enm.GaussianNetworkModel
ANM = enm.AnisotropicNetworkModel


def _system(xyz):
    return msm.convert(
        enm.pyunitwizard.quantity(np.asarray(xyz, dtype=float)[None], "nm"),
        to_form="molsysmt.MolSys",
    )


def _line(n=4, positions=None):
    x = np.arange(n) if positions is None else positions
    return GNM(
        _system([[a, 0, 0] for a in x]), selection="all", pbc=False, cutoff="1.1 nm"
    )


def _direct(weight, xyz, dim):
    """Build gradients independently and measure R from an SVD pseudoinverse."""
    n = len(weight)
    h = np.zeros((dim * n, dim * n))
    for i, j in zip(*np.nonzero(np.triu(weight)), strict=True):
        bond = xyz[i] - xyz[j]
        g = np.zeros((n, dim))
        g[i] = [1.0] if dim == 1 else bond / np.linalg.norm(bond)
        g[j] = -g[i]
        h += weight[i, j] * np.outer(g, g)
    cov = np.linalg.pinv(h).reshape(n, dim, n, dim)
    values = np.einsum("iaja->ij", cov)
    return values.diagonal()[:, None] + values.diagonal() - values - values.T


def test_analytic_chain_and_added_contact_beyond_cutoff():
    model = _line()
    result = enm.perturb_contacts(model, {(3, 0): 1.0}, nodes=[3, 0])
    np.testing.assert_allclose(result.reference_relative_fluctuations, [[0, 3], [3, 0]])
    np.testing.assert_allclose(
        result.variant_relative_fluctuations, [[0, 0.75], [0.75, 0]]
    )
    np.testing.assert_allclose(result.delta, [[0, -2.25], [-2.25, 0]])
    assert result.changes == {(0, 3): 1}
    assert result.summary()["gained"] == 1
    assert result.summary()["unchanged"] == 3
    added = next(row for row in result.rows() if row["status"] == "gained")
    assert added["delta_relative_fluctuation"] == pytest.approx(-2.25)
    assert added["reference_weight"] == 0
    assert model.contact_weights[0, 3] == 0
    change = enm.perturb_contacts(model, {(1, 2): 2.0}, nodes=[3, 0])
    assert change.delta[0, 1] == pytest.approx(-0.5)
    assert all(row["delta_relative_fluctuation"] is None for row in change.rows())


@pytest.mark.parametrize("factory,dim", [(GNM, 1), (ANM, 3)])
def test_all_edit_types_and_mechanical_effect(network_pdb, factory, dim):
    calls = []

    def law(distances, pairs):
        calls.append(len(pairs))
        return np.where((pairs == [0, 7]).all(axis=1), 0.0, 2.0)

    model = factory(network_pdb, pbc=False, cutoff="all", spring=law)
    xyz = enm.pyunitwizard.get_value(
        msm.get(model.molecular_system, coordinates=True), to_unit="nm"
    )[0]
    before = model.contact_weights
    initial = model.get_eigenvalues().copy()
    credit = model.last_attribution
    model.spring = 100
    edits = {(7, 0): 2.0, (2, 4): 0.0, (5, 1): 2.75, (3, 6): 1.25}
    with enm.pyunitwizard.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        result = enm.perturb_contacts(model, edits)
    after = before.copy()
    for (i, j), weight in edits.items():
        after[i, j] = after[j, i] = weight
    edits.clear()
    assert model.last_attribution is credit
    np.testing.assert_array_equal(model.get_eigenvalues(), initial)
    np.testing.assert_array_equal(model.contact_weights, before)
    assert calls == [28]
    assert result.changes == {(0, 7): 2.0, (2, 4): 0.0, (1, 5): 2.75, (3, 6): 1.25}
    assert result.summary() == dict(
        gained=1,
        lost=1,
        strengthened=1,
        weakened=1,
        unchanged=24,
        unmapped_reference=0,
        unmapped_variant=0,
        weight_increase=2.75,
        weight_decrease=2.75,
        net_weight_change=0.0,
    )
    a, b = _direct(before, xyz, dim), _direct(after, xyz, dim)
    np.testing.assert_allclose(result.reference_relative_fluctuations, a, atol=1e-10)
    np.testing.assert_allclose(result.variant_relative_fluctuations, b, atol=1e-10)
    np.testing.assert_allclose(result.delta, b - a, atol=1e-10)
    assert np.abs(result.delta).max() > 1e-3
    for row in result.rows():
        i, j = row["reference_pair"]
        assert row["variant_pair"] == (i, j)
        assert row["delta_relative_fluctuation"] == pytest.approx(
            (b - a)[i, j], abs=1e-10
        )
        assert row["delta_weight"] == after[i, j] - before[i, j]


def test_mapping_gaps_distinguish_absent_and_unmeasured(tmp_path):
    # Reference path 0--1--2--3--4. Variant path 3--0--2--4--1.
    a = _line(5)
    b = _line(5, [1, 4, 2, 0, 3])
    mapping = {0: 3, 1: 0, 2: 4, 3: 2}
    report = enm.compare_contact_changes(a, b, atom_map=mapping, nodes=[3, 4, 1, 0, 2])
    mapping.clear()
    np.testing.assert_array_equal(report.variant_atoms, [2, -1, 0, 3, 4])
    assert np.isnan(report.delta[1]).all() and np.isnan(report.delta[:, 1]).all()
    assert np.isfinite(report.reference_relative_fluctuations[1]).all()
    assert report.summary() == dict(
        gained=1,
        lost=1,
        strengthened=0,
        weakened=0,
        unchanged=2,
        unmapped_reference=1,
        unmapped_variant=1,
        weight_increase=1.0,
        weight_decrease=1.0,
        net_weight_change=0.0,
    )
    rows = list(report.rows())
    missing = [r for r in rows if r["status"].startswith("unmapped")]
    assert len(missing) == 2
    assert all(
        r["delta_weight"] is None and r["delta_relative_fluctuation"] is None
        for r in missing
    )
    assert report.changes == {(1, 2): 0.0, (1, 3): 1.0}
    assert report.delta[2, 0] == pytest.approx(-1)
    assert report.delta[2, 4] == pytest.approx(1)
    report.save(tmp_path / "gap.npz")
    loaded = enm.load_result(tmp_path / "gap.npz")
    np.testing.assert_array_equal(loaded.delta, report.delta)
    assert list(loaded.rows()) == rows
    assert loaded.atom_map == report.atom_map


def test_permutation_and_different_original_atom_axes():
    a = _line()
    b = GNM(
        _system([[0, 0, 4], [1, 0, 0], [0, 0, 0], [0, 0, 6], [3, 0, 0], [2, 0, 0]]),
        selection="atom_index in [1,2,4,5]",
        pbc=False,
        cutoff="1.1 nm",
    )
    with pytest.raises(enm.ArgumentError, match="atom_map"):
        enm.compare_contact_changes(a, b)
    mapped = enm.compare_contact_changes(a, b, atom_map={0: 2, 1: 1, 2: 5, 3: 4})
    assert mapped.changes == {}
    np.testing.assert_allclose(mapped.delta, 0, atol=1e-12)
    edited = enm.perturb_contacts(b, {(5, 4): 0.5}, nodes="atom_index in [2,4]")
    np.testing.assert_array_equal(edited.reference_atoms, [2, 4])
    assert edited.delta[0, 1] == pytest.approx(1)
    assert edited.changes == {(4, 5): 0.5}
    with pytest.raises(enm.ArgumentError, match="changes"):
        enm.perturb_contacts(b, {(0, 1): 1.0})


@pytest.mark.parametrize("factory", [GNM, ANM])
def test_same_complete_graph_different_geometry(network_pdb, factory):
    a = factory(network_pdb, cutoff="all", pbc=False)
    xyz = enm.pyunitwizard.get_value(
        msm.get(a.molecular_system, coordinates=True), to_unit="nm"
    )[0].copy()
    xyz[3] += [0.1, 0.25, -0.05]
    b = factory(_system(xyz), selection="all", cutoff="all", pbc=False)
    report = enm.compare_contact_changes(a, b)
    assert report.changes == {}
    fixed = enm.perturb_contacts(a, report.changes)
    np.testing.assert_allclose(fixed.delta, 0, atol=1e-12)
    if factory is GNM:
        np.testing.assert_allclose(report.delta, 0, atol=1e-12)
    else:
        assert np.abs(report.delta).max() > 0.01


@pytest.mark.parametrize("budget", [256, 0.001])
def test_sparse_and_dense_windows_and_readers(budget, tmp_path, monkeypatch):
    model = _line(9)
    fixed = enm.perturb_contacts(
        model, {(1, 2): 1.5}, n_modes=2, dense_memory_mib=budget
    )
    assert fixed.n_modes == 2
    assert ("residuals" in fixed.variant_metadata) == (budget < 1)
    weight = model.contact_weights.copy()
    weight[1, 2] = weight[2, 1] = 1.5
    eigenvalues, basis = np.linalg.eigh(np.diag(weight.sum(axis=1)) - weight)
    modes = basis[:, 1:3] / np.sqrt(eigenvalues[1:3])
    expected = ((modes[:, None, :] - modes) ** 2).sum(axis=2)
    np.testing.assert_allclose(fixed.variant_relative_fluctuations, expected, atol=1e-8)
    path = tmp_path / "saved.npz"
    fixed.save(path)
    with pytest.raises(FileExistsError):
        fixed.save(path)
    monkeypatch.setattr(
        GNM, "solve_modes", lambda *a, **kw: pytest.fail("solver during read")
    )
    read = enm.load_result(path)
    assert isinstance(read, enm.ContactChangeComparison)
    assert read.attribution == fixed.attribution
    assert read.variant_metadata == fixed.variant_metadata
    assert read.summary() == fixed.summary()
    np.testing.assert_array_equal(read.delta, fixed.delta)


@pytest.mark.parametrize(
    "edits",
    [
        None,
        [(0, 1)],
        {1: 2.0},
        {(0,): 1.0},
        {(1, 1): 1.0},
        {(1, 2): 1.0, (2, 1): 0.0},
        {(0, 5): 0.5},
        {(0, 1): True},
        {(True, 2): 1.0},
        {(-1, 1): 1.0},
        {(0, 1): "one"},
        {(1, 2): -0.1},
        {(1, 2): np.inf},
        {(1, 2): np.nan},
        {(0, 3): 0.0},
        {(0, 1): 0.0, (2, 3): 0.0, (1, 2): 0.0},
    ],
)
def test_invalid_interventions(edits):
    with pytest.raises(enm.ArgumentError, match="changes"):
        enm.perturb_contacts(_line(), edits)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"atom_map": {}},
        {"atom_map": {1: 0, 2: 0}},
        {"atom_map": {1: 4, 2: 1}},
        {"atom_map": {False: 3, 2: 1}},
        {"atom_map": {1: 0}},
        {"nodes": [2]},
        {"nodes": [0, 0]},
        {"nodes": [0, True]},
        {"nodes": [0, 5]},
        {"n_modes": 0},
        {"n_modes": 4},
        {"dense_memory_mib": 0},
    ],
)
def test_invalid_comparisons(kwargs):
    model = _line()
    with pytest.raises(enm.ArgumentError):
        enm.compare_contact_changes(model, model, **kwargs)


def test_invalid_models_and_degenerate_intervention(network_pdb):
    model = GNM(network_pdb, pbc=False)
    anm = ANM(network_pdb, pbc=False)
    for a, b in [(model, anm), (None, model), (model, 3)]:
        with pytest.raises(enm.ArgumentError):
            enm.compare_contact_changes(a, b)
    with pytest.raises(enm.ArgumentError):
        enm.perturb_contacts(None, {})
    source = _line()
    with pytest.raises(enm.DegenerateNetworkError) as error:
        enm.perturb_contacts(source, {(1, 2): 0})
    assert "variant" in " ".join(error.value.__notes__)
    assert enm.perturb_contacts(source, {}).summary()["unchanged"] == 3


def test_damaged_comparisons(tmp_path):
    report = enm.perturb_contacts(_line(), {(0, 1): 1.5})
    path = tmp_path / "valid.npz"
    report.save(path)
    with np.load(path, allow_pickle=False) as data:
        fields = dict(data)

    def reject(**changes):
        np.savez(tmp_path / "damaged.npz", **(fields | changes))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(tmp_path / "damaged.npz")

    reject(reference_atoms=[0, 1, 2, 2])
    reject(reference_atoms=[0, 1, 3, 2])
    reject(reference_map=[0, 1, 2])
    reject(variant_map=[3, 2, 1, 0])
    reject(variant_edges=fields["variant_edges"][::-1])
    reject(reference_weights=fields["reference_weights"] * 1.2)
    reject(variant_relative_fluctuations=fields["variant_relative_fluctuations"][:2])
    matrix = fields["reference_relative_fluctuations"].copy()
    matrix[0, 1] = np.nan
    reject(reference_relative_fluctuations=matrix)
    meta = json.loads(fields["metadata"].item())
    del meta["variant"]["contact_overrides"]
    reject(metadata=json.dumps(meta))
    for key, value in [
        ("contact_overrides", []),
        ("contact_overrides", [[0, 1, 1]]),
        ("contact_overrides", [[0, 1]]),
        ("coordinate_digest_nm", "changed"),
        ("type", "AnisotropicNetworkModel"),
        ("boundary", "periodic"),
    ]:
        meta = json.loads(fields["metadata"].item())
        meta["variant"][key] = value
        reject(metadata=json.dumps(meta))
    for key, value in [("units", {}), ("n_modes", 1), ("attribution", None)]:
        meta = json.loads(fields["metadata"].item())
        meta[key] = value
        reject(metadata=json.dumps(meta))


def test_atomic_contact_credits_and_scoped_tracking(network_pdb, tmp_path):
    ackredit = pytest.importorskip("ackredit")
    binary = GNM(network_pdb, cutoff="all", pbc=False)
    counted = GNM(
        network_pdb,
        cutoff="all",
        pbc=False,
        spring=enm.AtomicContactSpring(cutoff="8 angstrom"),
    )
    erman = "doi:10.1088/1478-3975/ac50ba"
    with ackredit.capture("contact study") as study, enm.attribution():
        for _ in range(2):
            result = enm.compare_contact_changes(binary, counted)
        replay = enm.perturb_contacts(binary, result.changes)
    assert [item["id"] for item in study.attribution.to_dict()["items"]].count(
        erman
    ) == 1
    assert {u["used_by"] for u in result.attribution["ackredit"]["uses"]} == {
        "compare_contact_changes"
    }
    assert erman not in {r["id"] for r in replay.attribution["references"]}
    assert erman in {r["id"] for r in result.attribution["references"]}
    np.testing.assert_allclose(result.delta, replay.delta, atol=1e-12)
    path = tmp_path / "contact_study.npz"
    result.save(path)
    with ackredit.capture("reader") as read, enm.attribution():
        assert enm.load_result(path).attribution == result.attribution
    assert not read.attribution.to_dict()["uses"]
    with ackredit.capture("failure") as failure, enm.attribution():
        with pytest.raises(enm.DegenerateNetworkError):
            enm.perturb_contacts(_line(), {(1, 2): 0})
    assert not failure.attribution.to_dict()["uses"]


@pytest.mark.parametrize("installed", [False, True])
def test_optional_ackredit_outage(monkeypatch, installed):
    from elastnetmt import _ackredit

    def unavailable(name):
        raise ImportError("unavailable")

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: installed)
    monkeypatch.setattr(_ackredit, "import_module", unavailable)
    with enm.attribution():
        report = enm.perturb_contacts(_line(), {(0, 3): 1})
    assert "ackredit" not in report.attribution
    assert report.attribution["references"]
    assert report.delta[0, 3] == pytest.approx(-2.25)


def test_unmapped_variant_node_still_moves_in_the_complete_network():
    # A fourth node adds a path in parallel with 0--1. All three mapped
    # positions and their direct springs are unchanged.
    original = _line(3)
    extended = GNM(
        _system([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0.5, 0.8, 0]]),
        selection="all",
        cutoff="1.1 nm",
        pbc=False,
    )
    report = enm.compare_contact_changes(
        original, extended, atom_map={0: 0, 1: 1, 2: 2}
    )
    assert report.changes == {}
    assert report.summary()["unmapped_variant"] == 2
    assert report.summary()["gained"] == report.summary()["lost"] == 0
    assert report.delta[0, 2] == pytest.approx(-1 / 3)
    fixed = enm.perturb_contacts(original, report.changes)
    np.testing.assert_allclose(fixed.delta, 0, atol=1e-12)


def test_added_spring_uses_selected_structure_and_original_atom_indices(tmp_path):
    xyz = np.array(
        [
            [[0.0, 0, 0], [0, 0, 9], [1.0, 0, 0], [1.0, 1, 0]],
            [[0.0, 0, 0], [0, 0, 8], [1.0, 0, 0], [2.0, 0, 0]],
        ]
    )
    system = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    model = GNM(
        system,
        selection="atom_index in [0,2,3]",
        structure_index=1,
        cutoff="1.1 nm",
        pbc=False,
    )
    result = enm.perturb_contacts(model, {(3, 0): 0.5}, nodes=[0, 2])
    assert result.delta[0, 1] == pytest.approx(-1.0)
    np.testing.assert_array_equal(result.reference_atoms, [0, 3])
    path = tmp_path / "structure.npz"
    result.save(path)
    restored = enm.load_result(path)
    assert restored.reference_metadata["source_frame"] == 1
    assert restored.variant_metadata["source_frame"] == 1
    assert restored.changes == {(0, 3): 0.5}
