"""Exercise MolSysMT's torsion edits and optional PDBFixer reconstruction."""

import molsysmt as msm
import numpy as np
import pytest
from scipy.spatial.distance import cdist

from elastnetmt import (
    ArgumentError,
    GaussianNetworkModel,
    attribution,
    pyunitwizard,
    scan_essa2,
)


@pytest.fixture
def lysozyme():
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    return GaussianNetworkModel(source, cutoff="10 angstrom", pbc=False)


@pytest.mark.parametrize("sparse", [False, True])
def test_essa2_existing_tryptophan_matches_independent_prepared_network(
    lysozyme, sparse
):
    source = lysozyme.molecular_system
    ca = lysozyme.atom_indices
    target = 125
    accepted = [-60, -90]
    rejected = [60, 90]
    with attribution():
        result = scan_essa2(
            lysozyme,
            [target],
            torsion_angles=pyunitwizard.quantity(
                np.radians([accepted, rejected]), "rad"
            ),
            sparse=sparse,
            eigen_tolerance=1e-10,
        )
    attempts = result.preparation["proposals"][target]
    assert [item["status"] for item in attempts] == [
        "accepted",
        "below_minimum_distance",
    ]
    assert result.rotamer_counts == (1,)
    assert set(result.preparation["software"]) == {"molsysmt"}
    if sparse:
        assert lysozyme.kirchhoff_matrix is None
        assert (
            result.preparation["candidate_solver"] == "Rust sparse Schur shift-invert"
        )
        doi = "10.1016/0024-3795(68)90050-5"
        assert any(item.get("doi") == doi for item in result.attribution["references"])
        if "ackredit" in result.attribution:
            assert any(
                item.get("doi") == doi
                for item in result.attribution["ackredit"]["items"]
            )
    np.testing.assert_array_equal(result.atom_indices, ca)

    atoms = msm.select(source, f'group_index == {target} and atom_type != "H"')
    names = msm.get(source, element="atom", selection=atoms, atom_name=True)
    atom_by_name = dict(zip(names, atoms, strict=True))
    quartets = [
        [atom_by_name[name] for name in names]
        for names in (("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1"))
    ]
    pose = msm.structure.set_dihedral_angles(
        source, quartets, pyunitwizard.quantity(accepted, "degree"), pbc=False
    )
    selected = np.union1d(ca, atoms)
    augmented = GaussianNetworkModel(
        msm.extract(pose, selection=selected),
        selection="all",
        cutoff="10 angstrom",
        pbc=False,
    )
    reduced = augmented.reduce(np.searchsorted(selected, ca))
    np.testing.assert_allclose(
        result.mean_fluctuations[0], reduced.get_fluctuations(n_modes=10), atol=1e-12
    )
    with pytest.raises(ArgumentError, match="accepted tryptophan proposal"):
        scan_essa2(
            lysozyme,
            [target],
            torsion_angles=pyunitwizard.quantity([rejected], "degree"),
        )


def test_essa2_mutation_preserves_source_and_credits_actual_preparation(
    lysozyme, monkeypatch
):
    pytest.importorskip("pdbfixer")
    target = 52
    source = lysozyme.molecular_system
    before = pyunitwizard.get_value(
        msm.get(source, element="atom", coordinates=True), to_unit="angstrom"
    ).copy()
    group_name = msm.get(source, element="group", selection=[target], group_name=True)
    assert group_name == ["ASN"]
    # PDBFixer reconstruction can vary. Independently measure the actual
    # structures returned by MolSysMT before the distance filter runs.
    neighbors = msm.select(source, f'group_index != {target} and atom_type != "H"')
    set_angles = msm.structure.set_dihedral_angles
    minima = []

    def measure_pose(*args, **kwargs):
        pose = set_angles(*args, **kwargs)
        atoms = msm.select(pose, f'group_index == {target} and atom_type != "H"')
        names = msm.get(pose, element="atom", selection=atoms, atom_name=True)
        side = np.asarray(atoms)[~np.isin(names, ["N", "CA", "C", "O", "OXT"])]
        xyz = msm.get(pose, element="atom", selection=side, coordinates=True)
        coords = pyunitwizard.get_value(xyz, to_unit="angstrom")[0]
        minima.append(cdist(coords, before[0, neighbors]).min())
        return pose

    monkeypatch.setattr(msm.structure, "set_dihedral_angles", measure_pose)
    angles = [[-60, 90], [60, -90]]
    with attribution():
        result = scan_essa2(
            lysozyme,
            [target],
            torsion_angles=pyunitwizard.quantity(angles, "degree"),
        )
    assert result.targets == (target,)
    assert result.preparation["source_structure_index"] == 0
    assert result.preparation["minimum_intergroup_distance"] == {
        "value": 2.0,
        "unit": "angstrom",
    }
    proposals = result.preparation["proposals"][target]
    for pair, distance, item in zip(angles, minima, proposals, strict=True):
        assert item["torsions"] == {"value": pair, "unit": "degree"}
        assert item["minimum_intergroup_distance"] == {
            "value": pytest.approx(distance, abs=1e-6),
            "unit": "angstrom",
        }
        expected = "accepted" if distance >= 2.0 else "below_minimum_distance"
        assert item["status"] == expected
    assert result.rotamer_counts == (sum(d >= 2.0 for d in minima),)
    assert np.isfinite(result.mean_fluctuations).all()
    assert set(result.preparation["software"]) == {"molsysmt", "pdbfixer"}
    references = {item["id"] for item in result.attribution["references"]}
    assert any(item.startswith("software:pdbfixer:") for item in references)
    assert any(item.startswith("ref:prody:essa2:") for item in references)
    assert (
        msm.get(source, element="group", selection=[target], group_name=True)
        == group_name
    )
    after = msm.get(source, element="atom", coordinates=True)
    np.testing.assert_array_equal(
        pyunitwizard.get_value(after, to_unit="angstrom"), before
    )
