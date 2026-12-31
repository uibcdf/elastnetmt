"""Compare ENCoM with NRGTEN using freshly calculated Vcontacts areas."""

import argparse
import hashlib
import importlib
import importlib.metadata
import json
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from types import ModuleType

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm

_LANDMARKS = (("A", "11", "ASP"), ("A", "45", "ASP"), ("B", "141", "ARG"))
_VORONOI_REFERENCE = {
    "id": "doi:10.1093/bioinformatics/18.10.1365",
    "type": "article",
    "title": "Quantification of protein surfaces, volumes and atom–atom contacts using a constrained Voronoi procedure",
    "doi": "10.1093/bioinformatics/18.10.1365",
    "authors": ["McConkey, Brendan J.", "Sobolev, V.", "Edelman, M."],
    "year": 2002,
}


def load_reference(source, areas_from_provider):
    """Load the legacy NRGTEN hook with a bridge to the prebuilt Vcontacts CLI."""
    from vconpy import run_vcon

    version = importlib.metadata.version("vcon-py")

    def get_surface_dict(path, n_atoms, *, use_precomputed=False):
        if use_precomputed:
            raise ValueError("Reference qualification requires fresh contact areas")
        with TemporaryDirectory() as temp:
            candidate = Path(temp) / "contacts.pdb"
            shutil.copyfile(path, candidate)
            result = run_vcon(str(candidate), showbonded=True, as_dictionary=True)
        if result.returncode != 0 or not result.surface_dictionary:
            raise RuntimeError("Vcontacts did not return directed contact areas")
        with ackredit.scope("Vcontacts directed atomic contact areas"):
            software_id = f"software:vcon-py:{version}"
            context = {"software": "vcon-py", "version": version}
            ackredit.register_item(
                id=software_id,
                type="software",
                title="Vcontacts (vcon-py)",
                version=version,
                url=f"https://pypi.org/project/vcon-py/{version}/",
            )
            ackredit.track_item(
                software_id, roles=["executed_software"], context=context
            )
            ackredit.register_item(**_VORONOI_REFERENCE)
            ackredit.track_item(
                _VORONOI_REFERENCE["id"],
                roles=["software_description"],
                context=context,
            )
        areas_from_provider.append((n_atoms, result.surface_dictionary))
        return result.surface_dictionary

    sys.path.insert(0, str(source / "src"))
    package = ModuleType("pyvcon")
    wrapper = ModuleType("pyvcon.vcontacts_wrapper")
    wrapper.get_surface_dict = get_surface_dict
    package.vcontacts_wrapper = wrapper
    sys.modules.update({"pyvcon": package, "pyvcon.vcontacts_wrapper": wrapper})
    module = importlib.import_module("nrgten.encom")
    if Path(module.__file__).resolve() != (source / "src/nrgten/encom.py").resolve():
        raise ValueError("The imported NRGTEN code does not come from --nrgten-source")
    return module.ENCoM


def landmark_distances(system, nodes, pairs):
    """Å distances along the declared pairs of Cα positions in the ENCoM model."""
    left, right = np.asarray(pairs).T
    distances = msm.structure.get_distances(
        system,
        selection=nodes[left],
        selection_2=nodes[right],
        pairs=True,
        structure_indices=0,
        pbc=False,
    )
    return enm.pyunitwizard.get_value(distances, to_unit="angstrom")[0]


def compare(pdb, chains, source):
    commit = subprocess.run(
        ["git", "-C", str(source), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    records = []
    reference_model = load_reference(source, records)
    selection = (
        f"chain_id in {chains!r} and group_type == 'amino acid' and atom_type != 'H'"
    )
    protein = msm.convert(
        str(pdb), selection=selection, structure_indices=0, to_form="molsysmt.MolSys"
    )
    with TemporaryDirectory() as temp:
        prepared = Path(temp) / "prepared.pdb"
        msm.convert(protein, to_form=str(prepared))
        aligned = msm.convert(str(prepared), to_form="molsysmt.MolSys")
        reference = reference_model(
            str(prepared), solve=False, ignore_hetatms=True, use_pickle=False
        )
        reference_hessian = reference.build_hessian()
    if len(records) != 1:
        raise RuntimeError("Expected one actual call to the surface provider")

    ids, xyz = msm.get(aligned, element="atom", atom_id=True, coordinates=True)
    puw = enm.pyunitwizard
    xyz = puw.get_value(xyz, to_unit="angstrom")[0]
    atom_index = {int(serial): i for i, serial in enumerate(ids)}
    n_provider_atoms, surfaces = records[0]
    ref_atoms = {atom.num: atom for atom in reference.mol.atoms}
    if (
        len(atom_index) != len(ids)
        or n_provider_atoms != len(ids)
        or ref_atoms.keys() != atom_index.keys()
    ):
        raise ValueError("Reference atoms and MolSysMT require a complete serial map")
    classes = np.empty(len(ids), dtype=int)
    for serial, atom in ref_atoms.items():
        i = atom_index[serial]
        np.testing.assert_allclose(xyz[i], atom.xyz, rtol=0, atol=1e-7)
        classes[i] = reference.atypes_dict[atom.resiname][atom.name]
    pairs, areas = [], []
    for i, row in surfaces.items():
        for j, area in row.items():
            pairs.append((atom_index[i], atom_index[j]))
            areas.append(area)

    nodes = np.asarray(msm.select(aligned, selection='atom_name == "CA"'))
    reference_nodes = [
        atom_index[reference.mol.resis[mass[4]]["CA"].num]
        for mass in reference.mol.masses
    ]
    order = {atom: i for i, atom in enumerate(reference_nodes)}
    if set(order) != set(nodes) or len(order) != len(reference_nodes):
        raise ValueError("The two models require the same Cα axis")
    permutation = np.asarray([order[atom] for atom in nodes])
    reference_beta = reference.bij[np.ix_(permutation, permutation)]
    rows = (3 * permutation[:, None] + np.arange(3)).ravel()
    expected_hessian = 100 * reference_hessian[np.ix_(rows, rows)]
    vcontacts = importlib.metadata.version("vcon-py")
    with enm.attribution():
        beta = enm.encom_contact_coefficients(
            aligned,
            source_atoms=nodes,
            contact_pairs=pairs,
            contact_areas=puw.quantity(areas, "angstrom**2"),
            atom_classes=classes,
        )
        model = enm.PreparedENCoM(
            aligned,
            source_atoms=nodes,
            contact_coefficients=beta,
            surface_method=f"Vcontacts vcon-py {vcontacts}, bonded contacts, NRGTEN atom classes",
        )
        hessian = model.get_force_constant_matrix()
        references = model.last_attribution["references"]
    np.testing.assert_allclose(beta, reference_beta, rtol=1e-11, atol=1e-9)
    np.testing.assert_allclose(hessian, expected_hessian, rtol=1e-9, atol=2e-6)

    reference_nullity = np.count_nonzero(
        np.isclose(np.linalg.eigvalsh(expected_hessian), 0, atol=1e-6)
    )
    model_nullity = 3 * model.n_nodes - len(model.get_eigenvalues())
    if reference_nullity != model_nullity:
        raise ValueError("The models have different rigid nullities")
    known_system = (pdb.stem.lower(), frozenset(chains))
    figure_case = known_system == ("2vvo", {"A", "B"})
    if (figure_case or known_system == ("181l", {"A"})) and model_nullity != 6:
        raise ValueError("The reference system requires six rigid zero modes")
    labels = msm.get(
        aligned,
        element="atom",
        selection=nodes,
        chain_id=True,
        group_id=True,
        group_name=True,
    )
    positions = {
        (str(c), str(g), n): i for i, (c, g, n) in enumerate(zip(*labels, strict=True))
    }
    landmarks = []
    if figure_case:
        if not set(_LANDMARKS) <= positions.keys():
            raise ValueError("The 2VVO model does not contain all three landmarks")
        links = ((0, 1), (1, 2), (0, 2))
        endpoints = [
            (positions[_LANDMARKS[a]], positions[_LANDMARKS[b]]) for a, b in links
        ]
        distances = landmark_distances(aligned, nodes, endpoints)
        for (a, b), (i, j), distance in zip(links, endpoints, distances, strict=True):
            landmarks.append(
                {
                    "pair": [_LANDMARKS[a], _LANDMARKS[b]],
                    "distance_angstrom": float(distance),
                    "coefficients": float(beta[i, j]),
                    "spring_angstrom_convention": float(
                        120 * (0.01 + beta[i, j]) / distance**2
                    ),
                }
            )
        if (
            not landmarks[1]["spring_angstrom_convention"]
            > landmarks[0]["spring_angstrom_convention"]
            > landmarks[2]["spring_angstrom_convention"]
        ):
            raise ValueError("The three 2VVO landmark interactions changed order")

    return {
        "input_sha256": hashlib.sha256(pdb.read_bytes()).hexdigest(),
        "selection": selection,
        "vcon_py": vcontacts,
        "nrgten_commit": commit,
        "n_atoms": len(ids),
        "n_nodes": len(nodes),
        "directed_contact_count": len(pairs),
        "coefficient_max_absolute_error": float(np.max(np.abs(beta - reference_beta))),
        "hessian_max_absolute_error": float(np.max(np.abs(hessian - expected_hessian))),
        "hessian_relative_error": float(
            np.linalg.norm(hessian - expected_hessian)
            / np.linalg.norm(expected_hessian)
        ),
        "nullity": model_nullity,
        "landmarks": landmarks,
        "method_references": references,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    parser.add_argument("--chains", nargs="+", default=["A", "B"])
    parser.add_argument("--nrgten-source", type=Path, required=True)
    args = parser.parse_args()
    with ackredit.capture("ENCoM contact-area and Hessian comparison") as provenance:
        results = compare(args.pdb, args.chains, args.nrgten_source)
    results["ackredit"] = provenance.attribution.to_dict()
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
