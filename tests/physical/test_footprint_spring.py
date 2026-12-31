"""Location controls conserve the added weight on the source atom axis."""

import numpy as np
import pytest

import elastnetmt as enm


@pytest.mark.parametrize(
    "network", [enm.GaussianNetworkModel, enm.AnisotropicNetworkModel]
)
def test_footprint_conserves_weight_on_rebuild(network_pdb, network):
    atoms = [4, 2, 0]
    law = enm.FootprintSpring(atom_indices=atoms, added_weight=6, base_scale=2)
    atoms.clear()
    options = dict(selection="atom_index in [0, 2, 4, 6]", pbc=False)
    model = network(network_pdb, **options, cutoff="all", spring=law)
    for cutoff, increment in (("all", 2), ("4.1 angstrom", 3)):
        model.calculate_contacts(cutoff=cutoff)
        uniform = network(network_pdb, **options, cutoff=cutoff, spring=2)
        np.testing.assert_array_equal(model.contacts, uniform.contacts)
        delta = model.get_force_constant_matrix() - uniform.get_force_constant_matrix()
        assert np.trace(delta) == pytest.approx(12)
        n = model.n_nodes
        blocks = delta.reshape(n, -1, n, delta.shape[1] // n)
        weights = -np.trace(blocks, axis1=1, axis2=3)
        expected = np.zeros((n, n))
        expected[:3, :3] = model.contacts[:3, :3] * increment
        np.testing.assert_allclose(
            model.contact_weights - uniform.contact_weights, expected
        )
        np.testing.assert_allclose(np.triu(weights, 1), np.triu(expected, 1))
        assert model.spring_parameters["atom_indices"] == [0, 2, 4]
    before = model.get_force_constant_matrix()
    with pytest.raises(enm.ArgumentError, match="atom_indices"):
        model.calculate_contacts(selection="atom_index in [0, 2, 6]")
    np.testing.assert_array_equal(model.get_force_constant_matrix(), before)


def test_footprint_requires_existing_edges_only_for_reinforcement(network_pdb):
    options = dict(cutoff="5 angstrom", pbc=False)
    model = enm.GaussianNetworkModel(network_pdb, **options)
    for extra in (0, 1):
        model.spring = enm.FootprintSpring(atom_indices=[0, 7], added_weight=extra)
        if extra:
            with pytest.raises(enm.ArgumentError, match="internal footprint edge"):
                model.calculate_contacts()
        else:
            before = model.get_force_constant_matrix()
            model.calculate_contacts()
            np.testing.assert_array_equal(model.get_force_constant_matrix(), before)
    assert model.spring_parameters["added_weight"] == 0


@pytest.mark.parametrize(
    "indices", [None, 1, [], [1], [1, 1], [0, -1], [True, 2], [1, 2.0], [[1, 2]]]
)
def test_footprint_rejects_invalid_source_atoms(indices):
    with pytest.raises(enm.ArgumentError):
        enm.FootprintSpring(atom_indices=indices, added_weight=1)


@pytest.mark.parametrize(
    "base, extra", [(0, 1), (1, -1), (1, True), (1, np.nan), (np.inf, 1)]
)
def test_footprint_rejects_invalid_weights(base, extra):
    with pytest.raises(enm.ArgumentError):
        enm.FootprintSpring(atom_indices=[0, 1], added_weight=extra, base_scale=base)


def test_footprint_survives_reassembly_and_archive(network_pdb, tmp_path):
    import molsysmt as msm

    nodes = [0, 2, 3, 5, 6, 7]
    model = enm.AnisotropicNetworkModel(
        network_pdb,
        selection=f"atom_index in {nodes}",
        cutoff="all",
        pbc=False,
        spring=enm.FootprintSpring(atom_indices=[2, 5, 7], added_weight=12),
    )
    sample = enm.sample_conformations(
        model,
        mode_indices=[0],
        relative_coefficients=[[1]],
        generations=2,
        max_parents=1,
        amplitude="0.1 angstrom",
    )
    path = tmp_path / "sample.npz"
    sample.save(path)
    reopened = enm.SampledConformations.load(path)
    xyz = enm.pyunitwizard.get_value(
        msm.get(reopened.molecular_system, coordinates=True), to_unit="angstrom"
    )
    assert xyz.shape == (3, 6, 3)
    for k in (0, 1):
        local = enm.AnisotropicNetworkModel(
            reopened.molecular_system,
            selection="all",
            structure_index=k,
            cutoff="all",
            pbc=False,
            spring=enm.FootprintSpring(atom_indices=[1, 3, 5], added_weight=12),
        )
        _, vectors = np.linalg.eigh(local.get_force_constant_matrix())
        step = (xyz[k + 1] - xyz[k]).ravel()
        assert abs(step @ vectors[:, 6]) == pytest.approx(
            np.linalg.norm(step), abs=1e-9
        )
    assert any(
        entry["id"].startswith("ref:allomt:partner_mechanics:")
        for entry in local.last_attribution["references"]
    )


def test_footprint_ackredit_describes_reference_only(network_pdb):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("patch") as capture, enm.attribution():
        model = enm.GaussianNetworkModel(
            network_pdb, spring=enm.FootprintSpring(atom_indices=[0, 1], added_weight=1)
        )
        model.get_force_constant_matrix()
    refs = [
        x
        for x in capture.attribution.to_dict()["uses"]
        if x["item_id"].startswith("ref:allomt:")
    ]
    assert refs and all("reference_implementation" in x["roles"] for x in refs)
