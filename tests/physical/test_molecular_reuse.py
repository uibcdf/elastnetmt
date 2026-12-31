"""Regression checks at the MolSysMT geometry and topology boundaries."""

from importlib.resources import files

import molsysmt as msm
import numpy as np
import pytest
from scipy.spatial.distance import pdist, squareform

import elastnetmt as enm
from elastnetmt import dynamics, signatures
from elastnetmt import pyunitwizard as puw


def _batch():
    # Only nodes 2 and 0 move together. The intervening atom is a distractor.
    batch = []
    for i, d in enumerate((0.0, 0.125, 0.25, 1.0, 1.125, 0.0)):
        xyz = np.array([[d, 0.0, 0.0], [0.0, i * 30, 0.0], [d, 1.0, 0.0]])
        batch.append((0, xyz))
    return batch


@pytest.mark.parametrize("unit", ["nm", "angstrom", "pm"])
def test_average_linkage_uses_unfitted_positional_rmsd(monkeypatch, unit):
    original = msm.structure.get_pairwise_rmsd
    measured = []

    def observe(*args, **kwargs):
        result = original(*args, **kwargs)
        measured.append(puw.get_value(result["rmsd"], to_unit="nm"))
        return result

    monkeypatch.setattr(msm.structure, "get_pairwise_rmsd", observe)
    batch = _batch()
    axis = np.array([2, 0])
    ledger = [{} for _ in batch]
    with puw.context(standard_units=[unit, "ps", "kJ/mol"]):
        keep = dynamics._average_linkage_representatives(
            batch, axis, 0.125, 6, records=ledger
        )
    (matrix,) = measured
    xyz = np.stack([row[axis].ravel() for _, row in batch])
    np.testing.assert_allclose(matrix, squareform(pdist(xyz)) / np.sqrt(2), atol=1e-14)
    assert keep == [0, 1, 3]
    assert [r["cluster_index"] for r in ledger] == [0, 1, 1, 2, 2, 0]


@pytest.mark.parametrize("unit", ["nm", "pm"])
def test_leader_preserves_first_match_and_cap(monkeypatch, unit):
    original = msm.structure.get_rmsd
    calls = []

    def observe(*args, **kwargs):
        calls.append(
            (kwargs["reference_structure_index"], list(kwargs["structure_indices"]))
        )
        return original(*args, **kwargs)

    monkeypatch.setattr(msm.structure, "get_rmsd", observe)
    batch = _batch()
    ledger = [dict(cluster_index=None) for _ in batch]
    order = np.array([2, 0, 1, 3, 4, 5])
    with puw.context(standard_units=[unit, "ps", "kJ/mol"]):
        keep = dynamics._leader_representatives(
            batch, order, np.array([2, 0]), 0.125, 3, ledger
        )
    assert keep == [2, 0, 3]
    # The midpoint follows the first leader. Even an identical later
    # proposal stays unassigned once the cap has stopped the traversal.
    assert [r["cluster_index"] for r in ledger] == [1, 0, 0, 2, None, None]
    assert calls == [(2, [0, 1, 3, 4, 5]), (0, [3, 4, 5])]


def test_torsion_axes_follow_ordered_source_bonds(monkeypatch):
    path = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    model = enm.AnisotropicNetworkModel(path, pbc=False)
    system = model.molecular_system
    phi = np.asarray(msm.chemical_states.get_dihedral_quartets(system, phi=True))
    quartets = phi[[17, 7, 10]]
    xyz = puw.get_value(msm.get(system, coordinates=True), to_unit="nm")[0]
    original = msm.structure.get_vectors
    calls = []

    def observe(*args, **kwargs):
        result = original(*args, **kwargs)
        if kwargs.get("output_type") == "dictionary":
            calls.append(result["directions"][0])
        return result

    monkeypatch.setattr(msm.structure, "get_vectors", observe)
    with puw.context(standard_units=["pm", "ps", "radians", "kJ/mol"]):
        enm.torsional_modes(model, quartets)
    (measured,) = calls
    bonds = xyz[quartets[:, 2]] - xyz[quartets[:, 1]]
    np.testing.assert_allclose(
        measured, bonds / np.linalg.norm(bonds, axis=1)[:, None], atol=1e-13
    )


def test_alignment_maps_group_indices_to_atom_positions(monkeypatch):
    # Alignment columns contain group positions. The model axes index atoms.
    query, reference = object(), object()
    groups = {query: [9, 4, 1], reference: [6, 5, 0, 2]}

    def aligned(system, *, reference_molecular_system, return_report):
        assert system is query and reference_molecular_system is reference
        assert return_report
        return dict(query_indices=(1, None, 4, 9), reference_indices=(0, 2, 5, 6))

    monkeypatch.setattr(msm.topology, "get_sequence_alignment", aligned)
    monkeypatch.setattr(msm, "get", lambda system, **kwargs: groups[system])
    np.testing.assert_array_equal(
        signatures._homologous_map(query, reference, "query"), [0, 1, 2, -1]
    )
    groups[query][0] = 4
    with pytest.raises(enm.ArgumentError, match="one-to-one"):
        signatures._homologous_map(query, reference, "query")
