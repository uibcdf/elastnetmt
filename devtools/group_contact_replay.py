"""Reproduce the two MolSysMT #790 receptor–rapamycin contact controls."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm

PANELS = {
    "2DG3": ("a5757f9612d8815bc5d06191809342f7111d0b3fdf857e719c233b3ac7c24569", 188),
    "1FKB": ("a483de9e6db2c1f6119258fdfc68765bf308eee3aa5101b0e07199802bbda44d", 190),
}


def check(path):
    digest, total = PANELS[path.stem]
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected input for {path.stem}")
    system = msm.convert(path, to_form="molsysmt.MolSys", get_missing_bonds=False)
    alt = msm.get(system, element="atom", alternate_location=True)
    use = [
        i
        for i, v in ((alt[0] if alt else None) or {}).items()
        if "A" in v["location_id"]
    ]
    if use:
        msm.build.solve_atoms_with_alternate_location(
            system, selection=use, location_id="A", structure_indices=0
        )
    protein = 'chain_id=="A" and group_type=="amino acid"'
    ligand = 'chain_id=="B" and group_name=="RAP"'
    heavy = 'atom_type not in ["H", "D"]'
    a, b = [
        np.asarray(msm.select(system, selection=f"({part}) and {heavy}"))
        for part in (protein, ligand)
    ]
    group = np.asarray(msm.get(system, element="atom", group_index=True))
    receptor = msm.select(system, selection=f'({protein}) and atom_name=="CA"')
    assert len(np.unique(group[b])) == 1
    nodes = np.append(receptor, b[0])
    options = dict(structure_indices=0, threshold="4.5 angstrom", pbc=False)
    row = msm.structure.get_group_contacts(
        system, selection=a, selection_2=b, include_atom_pairs=True, **options
    )["structures"][0]
    # Compare the directed report and the single-population projection to
    # the explicit MolSysMT distance matrix, independently of neighbor lists.
    lengths = msm.structure.get_distances(
        system, selection=a, selection_2=b, structure_indices=0, pbc=False
    )
    i, j = np.nonzero(enm.pyunitwizard.get_value(lengths, to_unit="angstrom")[0] <= 4.5)
    assert len(i) == total and len(row["counts"]) == 14
    assert set(zip(a[i], b[j], strict=True)) == set(map(tuple, row["atom_pairs"]))
    groups, counts = np.unique(group[a[i]], return_counts=True)
    np.testing.assert_array_equal(row["counts"], counts)
    np.testing.assert_array_equal(row["group_pairs"][:, 0], groups)
    records = {}
    for weighting in ("count", "binary"):
        model = enm.GaussianNetworkModel(
            system,
            selection=f"atom_index in {nodes.tolist()}",
            cutoff="all",
            pbc=False,
            spring=enm.AtomicContactSpring(cutoff="450 pm", weighting=weighting),
        )
        axis = group[model.atom_indices]
        actual = model.contact_weights[np.flatnonzero(axis == group[b[0]])[0]]
        expected = np.zeros_like(actual)
        for g, count in zip(groups, counts, strict=True):
            expected[axis == g] = count if weighting == "count" else 1
        np.testing.assert_array_equal(actual, expected)
        matrix = model.get_force_constant_matrix()
        ligand_index = np.flatnonzero(axis == group[b[0]])[0]
        np.testing.assert_array_equal(
            matrix[ligand_index, axis != group[b[0]]], -expected[axis != group[b[0]]]
        )
        assert matrix[ligand_index, ligand_index] == actual.sum()
        # Exercise the credited spectrum, including the measured spring law.
        assert np.isfinite(model.get_relative_fluctuations()).all()
        records[weighting] = int(actual.sum())
    return dict(
        source=path.name,
        sha256=digest,
        alternate_A_atoms=use,
        receptor_group_indices=groups.tolist(),
        counts=counts.tolist(),
        weights=records,
        provider=model.spring_parameters["contact_provider"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    with ackredit.capture("Group contact checks") as capture, enm.attribution():
        results = [check(args.folder / f"{code}.cif") for code in PANELS]
    assert "doi:10.1088/1478-3975/ac50ba" in {
        entry["id"] for entry in capture.attribution.to_dict()["items"]
    }
    print(
        json.dumps(
            dict(
                results=results,
                structure_index=0,
                pbc=False,
                cutoff=dict(value=4.5, unit="angstrom"),
                versions=dict(
                    elastnetmt=enm.__version__,
                    molsysmt=msm.__version__,
                    ackredit=ackredit.__version__,
                ),
                attribution=capture.attribution.to_dict(),
            ),
            indent=2,
            allow_nan=False,
        )
    )
