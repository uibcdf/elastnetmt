"""Sample the 181L receptor around its observed, fixed benzene pose."""

import argparse
import json
from contextlib import ExitStack, contextmanager
from hashlib import file_digest, sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
from depdigest import check_dependency, is_installed
from molsysmt import pyunitwizard as puw
from pyunitwizard.record import QuantityRecord
from smonitor import signal

_SCHEMA = "elastnetmt.example.181l_benzene@1"
_SOURCE = "MolSysMT:181L:pdb"
_PROTEIN = 'group_type == "amino acid"'
_LIGAND = 'group_name == "BNZ"'
_CUTOFF = "4 angstrom"
_ENSEMBLE = "ensemble.h5msm"
_PHARMACOPHORE = "benzene-pharmacophore.json"


def _require(*providers):
    for name in providers:
        check_dependency(name, conda_name=None, caller="181L ensemble example")


def _checksum(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _coordinates(system, *, selection="all", structure_indices="all"):
    return msm.get(
        system,
        element="atom",
        selection=selection,
        structure_indices=structure_indices,
        coordinates=True,
    )


def _attribution_failed(summary, error):
    from elastnetmt._private.smonitor import emit_catalog

    summary.update(status="failed", exception_type=type(error).__name__)
    emit_catalog(
        "ENM-W020",
        source="examples.ensemble_interface_181l",
        exception_type=type(error).__name__,
    )


@contextmanager
def _capture_attribution(summary):
    """Keep optional recorder failures separate from the scientific operation."""
    if not is_installed("ackredit"):
        summary["status"] = "unavailable"
        yield None
        return
    stack = ExitStack()
    try:
        import ackredit

        capture = stack.enter_context(ackredit.capture("181L fixed-pose ensemble"))
    except Exception as error:
        _attribution_failed(summary, error)
        yield None
        return
    try:
        yield ackredit
    finally:
        try:
            stack.close()
        except Exception as error:
            _attribution_failed(summary, error)
    if summary.get("status") != "failed":
        try:
            summary.update(status="captured", references=capture.attribution.to_dict())
        except Exception as error:
            _attribution_failed(summary, error)


def _prepare_benzene(source, ligand):
    """Transfer the declared six-carbon graph onto the observed geometry."""
    from rdkit import __version__ as rdkit_version

    observed = msm.extract(source, selection=ligand, structure_indices=0)
    names = msm.get(observed, element="atom", atom_name=True)
    if list(names) != [f"C{index}" for index in range(1, 7)]:
        raise ValueError("The 181L benzene fixture must have the declared C1–C6 order.")
    smiles = "c1ccccc1"
    template = msm.convert(
        msm.convert(f"smiles:{smiles}", to_form="rdkit.Mol"), to_form="molsysmt.MolSys"
    )
    prepared = msm.physchem.apply_chemical_template(
        observed,
        template,
        np.column_stack((np.arange(6), np.arange(6))),
        template_provenance={
            "identity": "Declared heavy-atom benzene template",
            "version": f"RDKit {rdkit_version}",
            "source_uri": f"smiles:{smiles}",
            "checksum": f"sha256:{sha256(smiles.encode()).hexdigest()}",
            "checksum_scope": "UTF-8 SMILES reference bytes",
            "hydrogen_policy": "stored_counts",
        },
    )["molecular_system"]
    np.testing.assert_array_equal(
        puw.get_value(_coordinates(prepared), to_unit="nm"),
        puw.get_value(_coordinates(observed), to_unit="nm"),
    )
    return prepared


def _measure_contacts(interface):
    calculation = interface.contact_calculation
    quantity = QuantityRecord.from_dict(calculation["distances"]).to_quantity(
        field="bindingmt.contacts.distances", unit="angstrom", dimensionality={"[L]": 1}
    )
    values = puw.get_value(quantity, to_unit="angstrom", value_type=list)
    return dict(zip(map(tuple, calculation["source_pairs"]), values, strict=True))


def _contact_changes(reference, current):
    retained = sorted(reference.keys() & current.keys())
    return {
        "retained": retained,
        "gained": sorted(current.keys() - reference.keys()),
        "lost": sorted(reference.keys() - current.keys()),
        "distance_changes_angstrom": [
            current[pair] - reference[pair] for pair in retained
        ],
    }


def _pocket_points(system, atoms, frame):
    from pharmacophoremt.modeler import get_features

    records = get_features(
        system, selection=atoms, structure_index=frame, features=["included volume"]
    )["features"]
    return {
        row["atom_indices"][0]: puw.get_value(row["center"], to_unit="angstrom")
        for row in records
    }


def _aromatic_geometry(query, ligand):
    """Keep the native ring geometry available to a display-only reader."""
    return [
        {
            "center_nm": puw.get_value(site.center, to_unit="nm", value_type=list),
            "normal": puw.get_value(
                site.shape.normal, to_unit="dimensionless", value_type=list
            ),
            "radius_nm": puw.get_value(site.radius, to_unit="nm", value_type=float),
            "atom_indices": ligand[site.metadata["atom_indices"]].tolist(),
        }
        for site in query.interaction_sites
        if site.shape_name == "disk"
    ]


def _contact_filename(frame):
    return f"contacts-{frame:03d}.json"


def _calculate(output, amplitude, seed, sparse_modes, recorder, attribution_summary):
    import bindingmt as bmt
    import pharmacophoremt as pmt
    from pharmacophoremt.io import to_json
    from pharmacophoremt.modeler import from_feature_inventory, get_features

    import elastnetmt as enm

    pdb = Path(msm.systems["T4 lysozyme L99A"]["181l.pdb"])
    source = msm.convert(pdb, to_form="molsysmt.MolSys")
    protein = np.asarray(msm.select(source, selection=_PROTEIN))
    ligand = np.asarray(msm.select(source, selection=_LIGAND))
    n_atoms = msm.get(source, n_atoms=True)
    axis = np.arange(n_atoms)
    atom_map = msm.compose_atom_maps(
        [
            {
                "schema": "molsysmt.atom_map@1",
                "n_source_atoms": n_atoms,
                "n_output_atoms": n_atoms,
                "source_to_output_atom_indices": axis,
                "output_to_source_atom_indices": axis,
            }
        ]
    )
    with enm.attribution(), pmt.attribution():
        prepared = _prepare_benzene(source, ligand)
        inventory = get_features(prepared, features=["aromatic ring", "hydrophobicity"])
        query = from_feature_inventory(inventory, name="181L observed benzene")
        model = enm.AnisotropicNetworkModel(
            source,
            selection=f'atom_name == "CA" and {_PROTEIN}',
            cutoff="8 angstrom",
            pbc=False,
            spring=enm.SecondaryStructureSpring(),
        )
        ensemble = enm.sample_conformations(
            model,
            output_selection=_PROTEIN,
            n_modes=3,
            generations=1,
            samples_per_parent=2,
            max_parents=2,
            amplitude=amplitude,
            cluster_radius="0.001 angstrom",
            seed=seed,
            sparse=sparse_modes,
        )
        np.testing.assert_array_equal(ensemble.atom_indices, protein)
        source_frame = ensemble.parameters["source_frame"]
        frames = msm.extract(
            source, structure_indices=[source_frame] * len(ensemble.parents)
        )
        msm.set(
            frames,
            element="atom",
            selection=ensemble.atom_indices,
            coordinates=_coordinates(ensemble.molecular_system),
        )
        fixed = puw.get_value(
            _coordinates(source, selection=ligand, structure_indices=source_frame),
            to_unit="nm",
        )
        np.testing.assert_array_equal(
            puw.get_value(_coordinates(frames, selection=ligand), to_unit="nm"),
            np.repeat(fixed, len(ensemble.parents), axis=0),
        )

        frame_records = []
        for frame, (parent, generation) in enumerate(
            zip(ensemble.parents, ensemble.generations, strict=True)
        ):
            interface = bmt.calculate_interface_contacts(
                frames,
                participants={"protein": protein, "benzene": ligand},
                cutoff=_CUTOFF,
                structure_index=frame,
                source_id=_SOURCE,
                atom_map=atom_map,
                source_structure_index=source_frame,
            )
            interface.save(output / _contact_filename(frame))
            contacts = _measure_contacts(interface)
            if frame == 0:
                reference = contacts
                pocket = sorted({atom for atom, _ in reference})
                reference_points = (
                    _pocket_points(frames, pocket, frame) if pocket else {}
                )
                points = reference_points
            else:
                points = _pocket_points(frames, pocket, frame) if pocket else {}
            frame_records.append(
                {
                    "structure_index": frame,
                    "parent": int(parent),
                    "generation": int(generation),
                    "contacts": _contact_changes(reference, contacts),
                    "pocket_displacements_angstrom": [
                        float(np.linalg.norm(points[atom] - reference_points[atom]))
                        for atom in pocket
                    ],
                }
            )

    msm.h5msm.write(frames, str(output / _ENSEMBLE), format_version="1.0")
    msm.h5msm.write(
        prepared, str(output / "benzene-prepared.h5msm"), format_version="1.0"
    )
    to_json(query, str(output / _PHARMACOPHORE))

    if recorder is not None:
        try:
            with recorder.scope("examples.ensemble_interface_181l.contacts"):
                item_id = f"software:bindingmt:{bmt.__version__}"
                recorder.register_item(
                    id=item_id,
                    type="software",
                    title="BindingMT",
                    version=bmt.__version__,
                    url="https://github.com/uibcdf/bindingmt",
                )
                recorder.track_item(item_id, roles=["executed_software"])
        except Exception as error:
            _attribution_failed(attribution_summary, error)
    return {
        "schema": _SCHEMA,
        "producers": {
            package.__name__: package.__version__ for package in (enm, msm, pmt, bmt)
        },
        "source": {
            "id": _SOURCE,
            "sha256": _checksum(pdb),
            "structure_index": source_frame,
        },
        "contact_cutoff": _CUTOFF,
        "seed": ensemble.seed,
        "sampling": ensemble.parameters,
        "sampling_attribution": ensemble.attribution,
        "output_to_source_atom_indices": atom_map[
            "output_to_source_atom_indices"
        ].tolist(),
        "sampled_protein_atom_indices": ensemble.atom_indices.tolist(),
        "ligand_atom_indices": ligand.tolist(),
        "ligand_aromatic_rings": _aromatic_geometry(query, ligand),
        "reference_pocket_atom_indices": pocket,
        "frames": frame_records,
    }


@signal(tags=["example", "binding", "ensemble"])
def run(directory, *, amplitude="0.15 angstrom", seed=79, sparse_modes=False):
    """Write the fixed-pose ensemble and analyses into a new directory."""
    _require("bindingmt", "pharmacophoremt", "rdkit")
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    attribution = {}
    with _capture_attribution(attribution) as recorder:
        report = _calculate(
            output, amplitude, seed, sparse_modes, recorder, attribution
        )
    report["attribution"] = attribution
    report["files"] = {path.name: _checksum(path) for path in sorted(output.iterdir())}
    with (output / "report.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


def _saved_file(directory, report, name):
    path = directory / name
    if _checksum(path) != report["files"].get(name):
        raise ValueError(f"{name} does not match the completed ensemble report.")
    return path


def _read_interface(directory, report, frame):
    from bindingmt import BindingInterface

    return BindingInterface.read(
        _saved_file(directory, report, _contact_filename(frame)), experimental=True
    )


@signal(tags=["example", "viewer", "ensemble"])
def view_frame(directory, frame=0):
    """Open one saved structure with pocket motion, benzene and contact overlays."""
    _require("bindingmt", "molsysviewer")
    from molsysviewer import MolSysView

    directory = Path(directory)
    report = json.loads((directory / "report.json").read_text(encoding="utf-8"))
    if report.get("schema") != _SCHEMA:
        raise ValueError("Choose a completed report from the 181L ensemble example.")
    if type(frame) is not int or not 0 <= frame < len(report["frames"]):
        raise ValueError(
            f"Choose a structure index from 0 through {len(report['frames']) - 1}."
        )

    reference = _measure_contacts(_read_interface(directory, report, 0))
    current = (
        reference
        if frame == 0
        else _measure_contacts(_read_interface(directory, report, frame))
    )
    changes = _contact_changes(reference, current)
    ensemble = msm.h5msm.read(str(_saved_file(directory, report, _ENSEMBLE)))
    view = MolSysView()
    view.load(
        ensemble,
        structure_indices=[frame],
        label=f"181L and benzene, structure {frame}",
    )
    view.whole.set_representation("cartoon")

    pocket = report["reference_pocket_atom_indices"]
    if pocket:
        view.regions.add(
            atom_indices=pocket,
            representation="ball-and-stick",
            tag="Reference pocket atoms",
        )
        if any(report["frames"][frame]["pocket_displacements_angstrom"]):
            before = _coordinates(ensemble, selection=pocket, structure_indices=0)[0]
            after = _coordinates(view.molsys, selection=pocket, structure_indices=0)[0]
            view.shapes.add_displacement_vectors(
                origins=before,
                vectors=after - before,
                length_scale=6.0,
                tag="Pocket displacement ×6",
            )
    ligand = view.regions.add(
        atom_indices=report["ligand_atom_indices"],
        representation="ball-and-stick",
        tag="Fixed benzene",
    )
    ligand.set_color("#e89b32")

    retained = changes["retained"]
    if retained:
        colors = [
            "#b2182b" if delta > 1e-8 else "#2166ac" if delta < -1e-8 else "#777777"
            for delta in changes["distance_changes_angstrom"]
        ]
        view.shapes.add_links(
            atom_pairs=retained,
            radius="0.07 angstrom",
            color=colors,
            tag="Retained contacts",
        )
    for name, color in (("gained", "#16855b"), ("lost", "#9151a5")):
        if pairs := changes[name]:
            view.shapes.add_links(
                atom_pairs=pairs,
                radius="0.07 angstrom",
                color=color,
                tag=f"{name.capitalize()} contacts",
            )

    rings = report["ligand_aromatic_rings"]
    if rings:
        view.shapes.add_rings(
            centers=puw.quantity([ring["center_nm"] for ring in rings], "nm"),
            normals=[ring["normal"] for ring in rings],
            radii=puw.quantity([ring["radius_nm"] for ring in rings], "nm"),
            thickness="0.05 angstrom",
            colors=["#7756c0"],
            tag="Benzene aromatic ring",
        )
    view.camera.focus_selection(_LIGAND, duration="0 ms")
    return view


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("run", help="calculate and save an ensemble")
    generate.add_argument("directory", type=Path, help="new output directory")
    generate.add_argument(
        "--amplitude", default="0.15 angstrom", help="node RMS displacement"
    )
    generate.add_argument("--seed", type=int, default=79)
    generate.add_argument(
        "--sparse-modes", action="store_true", help="use certified Rust low modes"
    )
    render = commands.add_parser(
        "view", help="export a saved structure as standalone HTML"
    )
    render.add_argument("directory", type=Path)
    render.add_argument("--frame", type=int, default=0)
    args = parser.parse_args()
    if args.command == "run":
        report = run(
            args.directory,
            amplitude=args.amplitude,
            seed=args.seed,
            sparse_modes=args.sparse_modes,
        )
        print(
            f"Saved {len(report['frames'])} structures in {args.directory / 'report.json'}"
        )
    else:
        output = args.directory / f"frame-{args.frame:03d}.html"
        if output.exists():
            parser.error(f"{output} already exists")
        view = view_frame(args.directory, frame=args.frame)
        view.export.html(
            str(output), title=f"181L and benzene · Structure {args.frame}"
        )
        print(f"Saved {output}")


if __name__ == "__main__":
    main()
