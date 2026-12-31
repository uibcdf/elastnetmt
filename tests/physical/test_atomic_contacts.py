"""Atomic contact projection on a fixed residue network."""

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

puw = enm.pyunitwizard


@pytest.fixture
def chain():
    # A long CA-CA separation can still have two CB-mediated contacts.
    builder = msm.MolSysBuilder()
    for group in range(3):
        atoms = [
            builder.add_atom(atom_name=name, atom_type=name[0])
            for name in ("CA", "CB", "H")
        ]
        builder.add_group(atoms, group_name="ALA")
    source = builder.build()
    xyz = np.zeros((2, 9, 3))
    xyz[:, :, 0] = [0, 3, 4, 7, 5, 3.5, 11, 9, 8]
    xyz[1, 1, 0] = 1
    source.structures = msm.native.Structures(
        coordinates=puw.quantity(xyz, "angstrom"),
        box=puw.quantity(np.repeat((np.eye(3) * 13)[None], 2, axis=0), "angstrom"),
    )
    return source


def _model(
    source,
    *,
    selection='atom_name=="CA"',
    structure_index=0,
    pbc=False,
    cutoff="all",
    **law,
):
    return enm.GaussianNetworkModel(
        source,
        selection=selection,
        structure_index=structure_index,
        pbc=pbc,
        cutoff=cutoff,
        spring=enm.AtomicContactSpring(**{"cutoff": "4.1 angstrom", **law}),
    )


def test_contact_projection_matches_independent_atom_pairs(chain):
    with puw.context(standard_units=["angstrom", "fs", "kcal/mol"]):
        model = _model(chain)
        binary = _model(chain, weighting="binary", scale=2)
    # (CB0,CA1), (CB0,CB1), (CA1,CA2), (CA1,CB2), (CB1,CB2).
    expected = np.array([[2, -2, 0], [-2, 5, -3], [0, -3, 3]])
    np.testing.assert_array_equal(model.atom_indices, [0, 3, 6])
    np.testing.assert_array_equal(model.get_force_constant_matrix(), expected)
    np.testing.assert_array_equal(
        binary.get_force_constant_matrix(), [[2, -2, 0], [-2, 4, -2], [0, -2, 2]]
    )
    np.testing.assert_array_equal(model.contacts, binary.contacts)
    np.testing.assert_array_equal(
        model.contact_weights, [[0, 2, 0], [2, 0, 3], [0, 3, 0]]
    )
    np.testing.assert_array_equal(binary.contact_weights, 2 * model.contacts)
    assert model.get_relative_fluctuations()[0, 2] == pytest.approx(1 / 2 + 1 / 3)
    assert model.spring_parameters["cutoff"]["value"] == pytest.approx(0.41)
    assert model.spring_parameters["cutoff"]["unit"] == "nm"
    assert model.spring_parameters["contributing_atom_indices"] == [0, 1, 3, 4, 6, 7]
    params = model.spring_parameters
    params["contributing_atom_indices"].clear()
    assert len(model.spring_parameters["contributing_atom_indices"]) == 6
    subset = _model(chain, selection="atom_index in [3,6]")
    np.testing.assert_array_equal(
        subset.get_force_constant_matrix(), [[3, -3], [-3, 3]]
    )
    with pytest.raises(enm.ArgumentError, match="cutoff"):
        model.calculate_contacts(cutoff="9 angstrom")
    np.testing.assert_array_equal(model.get_force_constant_matrix(), expected)


def test_periodicity_and_structure_index_change_contacts(chain):
    second = _model(chain, structure_index=1)
    assert second.contact_weights[0, 1] == 1
    assert _model(chain, pbc=True).contact_weights[0, 2] == 2
    assert second.get_force_constant_matrix()[0, 1] == -1
    assert _model(chain, pbc=True).get_force_constant_matrix()[0, 2] == -2
    anm = enm.AnisotropicNetworkModel(
        chain,
        cutoff="all",
        pbc=False,
        spring=enm.AtomicContactSpring(cutoff="4.1 angstrom"),
    )
    h = anm.get_force_constant_matrix()
    np.testing.assert_array_equal(anm.contact_weights, _model(chain).contact_weights)
    np.testing.assert_array_equal(
        h[::3, ::3], _model(chain).get_force_constant_matrix()
    )


def test_group_contacts_use_original_group_ids_and_legacy_parity(monkeypatch, chain):
    if not hasattr(msm.structure, "get_group_contacts"):
        pytest.skip("requires MolSysMT group contacts")
    from types import SimpleNamespace

    from elastnetmt.springs import _group_counts

    atoms = np.array([7, 0, 3, 4, 1, 6])
    groups = np.array([2, 0, 1, 1, 0, 2])

    def evaluate():
        return _group_counts(
            chain,
            atoms,
            np.array([2, 0, 1]),
            groups,
            puw.quantity(410, "pm"),
            SimpleNamespace(periodic=False),
        )

    weights, provider = evaluate()
    assert provider.endswith(".get_group_contacts")
    np.testing.assert_array_equal(weights, [[0, 0, 3], [0, 0, 2], [3, 2, 0]])

    def failed(*args, **kwargs):
        raise RuntimeError("provider failure")

    monkeypatch.setattr(msm.structure, "get_group_contacts", failed)
    with pytest.raises(RuntimeError, match="provider failure"):
        evaluate()
    monkeypatch.delattr(msm.structure, "get_group_contacts")
    # The legacy CSR receives the sorted population from AtomicContactSpring.
    order = np.argsort(atoms)
    atoms, groups = atoms[order], groups[order]
    old, provider = evaluate()
    assert provider.endswith(".get_neighbors")
    np.testing.assert_array_equal(old, weights)


def test_group_contacts_reject_unknown_endpoint_and_duplicate(monkeypatch, chain):
    if not hasattr(msm.structure, "get_group_contacts"):
        pytest.skip("requires MolSysMT group contacts")
    original = msm.structure.get_group_contacts
    for second in ((0, 2), (1, 9)):

        def bad(*args, **kwargs):
            report = original(*args, **kwargs)
            report["structures"][0]["group_pairs"][:] = [[0, 2], second]
            return report

        monkeypatch.setattr(msm.structure, "get_group_contacts", bad)
        with pytest.raises(enm.ArgumentError, match="molecular_system"):
            _model(chain)


def test_atomic_contacts_credit_and_label_control(chain):
    model = _model(chain)
    changed = msm.copy(chain)
    msm.set(changed, element="group", selection=[1], group_name="THR")
    np.testing.assert_array_equal(
        _model(changed).get_force_constant_matrix(), model.get_force_constant_matrix()
    )
    paper = "doi:10.1088/1478-3975/ac50ba"
    assert paper in {item["id"] for item in model.last_attribution["references"]}
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("contact study") as capture, enm.attribution():
        model.get_relative_fluctuations()
    data = capture.attribution.to_dict()
    assert sum(item["id"] == paper for item in data["items"]) == 1
    uses = [use for use in data["uses"] if use["item_id"] == paper]
    assert uses and all("scientific_background" in use["roles"] for use in uses)
    assert all(use["context"]["implementation"] == "adaptation" for use in uses)


def test_atomic_scale_separates_displacement_from_direction(network_pdb):
    # The first two C-alpha atoms are 3 Å apart along x. This is a
    # balanced load with zero net torque in their common Cartesian frame.
    displacements = []
    for scale in (1, 2):
        model = enm.AnisotropicNetworkModel(
            network_pdb,
            cutoff="all",
            pbc=False,
            spring=enm.AtomicContactSpring(cutoff="12 angstrom", scale=scale),
        )
        displacement = model.respond_to_force([[1, 0, 0], [-1, 0, 0]], sources=[0, 1])
        displacements.append(displacement)
    reference, stiffened = displacements
    np.testing.assert_allclose(stiffened, reference / 2, atol=1e-12, rtol=0)
    normalized = [x / np.sqrt(np.mean(np.sum(x * x, axis=1))) for x in displacements]
    np.testing.assert_allclose(*normalized, atol=1e-12, rtol=0)


def test_atomic_contact_archive_retains_the_law_without_ackredit(
    chain, tmp_path, monkeypatch
):
    from elastnetmt import _ackredit

    monkeypatch.setattr(_ackredit, "is_installed", lambda library: False)
    model = _model(chain)
    with enm.attribution():
        result = model.perturbation_response()
    path = tmp_path / "response.npz"
    result.save(path)
    reopened = enm.load_result(path)
    assert reopened.attribution == result.attribution
    assert "doi:10.1088/1478-3975/ac50ba" in {
        item["id"] for item in reopened.attribution["references"]
    }
    assert reopened.metadata["spring"] == model.spring_parameters


def test_contact_boundary_and_disconnected_geometry(network_pdb):
    def model(cutoff):
        return enm.GaussianNetworkModel(
            network_pdb,
            selection="atom_index < 2",
            cutoff="all",
            pbc=False,
            spring=enm.AtomicContactSpring(cutoff=cutoff),
        )

    assert model("300 pm").contacts[0, 1]
    assert not model("2.99 angstrom").contacts[0, 1]
    with pytest.raises(enm.DegenerateNetworkError):
        model("2.99 angstrom").get_relative_fluctuations()


@pytest.mark.parametrize(
    "options",
    [
        {"selection": "all"},
        {"cutoff": "7 angstrom"},
        {"weighting": "typo"},
        {"scale": -1},
        {"scale": True},
        {"scale": np.nan},
    ],
)
def test_incompatible_contact_networks_fail(chain, options):
    with pytest.raises(enm.ArgumentError):
        _model(chain, **options)


@pytest.mark.parametrize(
    "options",
    [
        {"cutoff": "1 picosecond"},
        {"cutoff": "0 nm"},
        {"cutoff": 1},
        {"cutoff": "4 angstrom", "selection": "atom_index < 5"},
    ],
)
def test_invalid_contact_law(chain, options):
    with pytest.raises(enm.ArgumentError):
        enm.GaussianNetworkModel(
            chain, cutoff="all", spring=enm.AtomicContactSpring(**options)
        )


def test_additive_stiffness_control(network_pdb):
    values = []
    for n in range(4):

        def springs(distances, pairs):
            i, j = pairs.T
            return np.where(j < 2, 1.0, np.where(i < 2, 2.0, 0.0))

        model = enm.GaussianNetworkModel(
            network_pdb,
            selection=f"atom_index < {2 + n}",
            cutoff="all",
            spring=springs,
            pbc=False,
        )
        x = model.get_relative_fluctuations()[0, 1]
        if n:
            reduced = model.reduce([1, 0], environment_motion="relaxed")
            assert reduced.get_relative_fluctuations()[0, 1] == pytest.approx(x)
        values.append(x)
    np.testing.assert_allclose(values, [1.0, 1 / 2, 1 / 3, 1 / 4])
    np.testing.assert_allclose(np.diff(1 / np.array(values), n=2), 0.0, atol=1e-12)
    assert np.diff(values, n=2)[0] == pytest.approx(1 / 3)
    assert np.diff(values, n=3)[0] == pytest.approx(-1 / 4)


def test_scan_comparison_distinguishes_atom_renumbering_from_a_new_spring_law(chain):
    heavy = msm.extract(chain, selection='atom_type!="H"')
    first = enm.scan_anchored_fluctuations(_model(chain), [0, 1])
    second = enm.scan_anchored_fluctuations(_model(heavy), [0, 1])
    mapping = {0: 0, 3: 2, 6: 4}
    (row,) = enm.compare_anchored_scans(first, second, atom_map=mapping)["rows"]
    assert (row["reference_atom"], row["variant_atom"]) == (6, 4)
    assert row["delta"] == pytest.approx(0, abs=1e-13)
    binary = enm.scan_anchored_fluctuations(_model(heavy, weighting="binary"), [0, 1])
    with pytest.raises(enm.ArgumentError, match="spring"):
        enm.compare_anchored_scans(first, binary, atom_map=mapping)
