"""Follow ionic observations through a synthetic peptide–acetate ENM ensemble."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path

import molsysmt as msm
import numpy as np
from depdigest import dep_digest
from molsysmt import pyunitwizard as puw
from smonitor import signal

import elastnetmt as enm

_SEQUENCE = "AKAAAA"
_ACETATE = "CC(=O)[O-]"
_SOURCE = "synthetic:AKAAAA:acetate"
_ANM_CUTOFF = "10 angstrom"
_IONIC_CUTOFF = "4 angstrom"
_SITE_RADIUS = "1.5 angstrom"


def _atom_keys(system):
    names, groups = msm.get(system, element="atom", atom_name=True, group_index=True)
    return list(zip(groups, names, strict=True))


def _prepared_source():
    geometry = msm.build.add_missing_terminal_cappings(
        msm.build.build_peptide(_SEQUENCE)
    )
    reference = msm.physchem.get_peptide_chemical_template(
        ["ALA", "LYS", "ALA", "ALA", "ALA", "ALA"],
        n_terminal_state="amine",
        c_terminal_state="carboxylic_acid",
    )
    template = reference["template"]
    template_keys = _atom_keys(template)
    geometry_keys = _atom_keys(geometry)
    receptor = msm.extract(
        geometry, selection=sorted(geometry_keys.index(key) for key in template_keys)
    )
    receptor_keys = _atom_keys(receptor)
    receptor = msm.physchem.apply_chemical_template(
        receptor,
        template,
        [(index, receptor_keys.index(key)) for index, key in enumerate(template_keys)],
        template_provenance=reference["template_provenance"],
    )["molecular_system"]

    ligand = msm.convert(f"smiles:{_ACETATE}", to_form="rdkit.Mol")
    ligand = msm.convert(ligand, to_form="molsysmt.MolSys")
    # The declared pose follows CE -> NZ. Rows follow the four SMILES atoms.
    lysine = [receptor_keys.index((1, name)) for name in ("CE", "NZ")]
    ce, nz = puw.get_value(
        msm.get(receptor, element="atom", selection=lysine, coordinates=True),
        to_unit="angstrom",
    )[0]
    axis = nz - ce
    axis /= np.linalg.norm(axis)
    perpendicular = np.cross(axis, [0.0, 0.0, 1.0])
    perpendicular /= np.linalg.norm(perpendicular)
    pose = np.array([[5.905, -1.3077], [5.15, 0.0], [5.775, 1.0825], [3.9, 0.0]])
    coordinates = nz + pose @ np.stack((axis, perpendicular))
    ligand.structures.append(coordinates=puw.quantity(coordinates[None], "angstrom"))
    n_receptor = msm.get(receptor, n_atoms=True)
    source = msm.add(receptor, ligand, in_place=False)
    participants = {
        "receptor": list(range(n_receptor)),
        "ligand": list(range(n_receptor, msm.get(source, n_atoms=True))),
    }
    return source, participants


def _sample(source, receptor, amplitude, seed):
    model = enm.AnisotropicNetworkModel(
        source,
        selection=f"atom_index < {len(receptor)}",
        cutoff=_ANM_CUTOFF,
        pbc=False,
    )
    sample = enm.sample_conformations(
        model,
        output_selection=receptor,
        mode_indices=[1],
        relative_coefficients=[[1.0], [-1.0]],
        generations=1,
        max_parents=2,
        amplitude=amplitude,
        cluster_radius="0.001 angstrom",
        seed=seed,
    )
    source_frame = sample.parameters["source_frame"]
    frames = msm.extract(source, structure_indices=[source_frame] * len(sample.parents))
    msm.set(
        frames,
        element="atom",
        selection=sample.atom_indices,
        coordinates=msm.get(sample.molecular_system, element="atom", coordinates=True),
    )
    return frames, sample


def _checksum(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


@signal(tags=["example", "ionic", "ensemble"])
@dep_digest("bindingmt")
@dep_digest("pharmacophoremt")
@dep_digest("rdkit")
def run(directory, *, amplitude="0.65 angstrom", seed=79):
    """Write the synthetic ensemble, native analyses and linked hypotheses."""
    import bindingmt as bmt
    import pharmacophoremt as pmt
    import rdkit

    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)

    with enm.attribution(), pmt.attribution():
        source, participants = _prepared_source()
        frames, sample = _sample(source, participants["receptor"], amplitude, seed)
        labels = [f"ionic-{frame:03d}" for frame in range(len(sample.parents))]
        # BindingMT's current scope expects one evaluated structure per analysis.
        # Keep each result on the full atom and structure axes of the ensemble.
        frames.interactions = {
            label: msm.interactions.ionic.get_ionic_interactions(
                frames,
                _IONIC_CUTOFF,
                structure_indices=[frame],
                chemical_state="structure",
                pbc=False,
            )
            for frame, label in enumerate(labels)
        }
        frame_records = []
        for frame, label in enumerate(labels):
            interface = bmt.characterize_interface_interactions(
                frames,
                participants=participants,
                grouping=[["receptor"], ["ligand"]],
                analysis_names=[label],
                structure_index=frame,
                source_id=_SOURCE,
            )
            hypothesis = bmt.build_interface_pharmacophore(
                interface,
                frames,
                participant="ligand",
                radius=_SITE_RADIUS,
                duplicate_policy="same_participant",
            )
            hypothesis_path = output / f"pharmacophore-{frame:03d}.json"
            pmt.io.to_json(hypothesis, str(hypothesis_path))
            linked = interface.with_pharmacophore(
                hypothesis=hypothesis,
                hypothesis_ref={
                    "uri": hypothesis_path.name,
                    "sha256": _checksum(hypothesis_path),
                },
                participant="ligand",
            )
            interface_path = output / f"interface-{frame:03d}.json"
            parent_path = output / f"observation-{frame:03d}.json"
            interface.save(parent_path)
            linked.save(interface_path)
            scope = interface.summary()["native_interactions"][label]
            frame_records.append(
                {
                    "structure_index": frame,
                    "parent": int(sample.parents[frame]),
                    "generation": int(sample.generations[frame]),
                    "analysis": label,
                    "evaluated_structure_indices": scope["evaluated_structure_indices"],
                    "ionic_occurrences": scope["occurrence_count"],
                    "pharmacophore_sites": hypothesis.n_interaction_sites,
                    "observation": parent_path.name,
                    "interface": interface_path.name,
                    "pharmacophore": hypothesis_path.name,
                }
            )

    msm.h5msm.write(frames, str(output / "ensemble.h5msm"), format_version="1.0")
    report = {
        "schema": "elastnetmt.example.ionic_interface@1",
        "producers": {
            package.__name__: package.__version__
            for package in (enm, msm, bmt, pmt, rdkit)
        },
        "source": {
            "id": _SOURCE,
            "sequence": _SEQUENCE,
            "ligand_smiles": _ACETATE,
            "structure_index": sample.parameters["source_frame"],
        },
        "participants": participants,
        "sampled_to_source_atom_indices": sample.atom_indices.tolist(),
        "anm_cutoff": _ANM_CUTOFF,
        "ionic_cutoff": _IONIC_CUTOFF,
        "site_radius": _SITE_RADIUS,
        "seed": sample.seed,
        "sampling": sample.parameters,
        "sampling_attribution": sample.attribution,
        "frames": frame_records,
        "files": {path.name: _checksum(path) for path in sorted(output.iterdir())},
    }
    with (output / "report.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", help="write artifacts into a new directory")
    parser.add_argument("--amplitude", default="0.65 angstrom")
    parser.add_argument("--seed", default=79, type=int)
    arguments = parser.parse_args()
    run(arguments.directory, amplitude=arguments.amplitude, seed=arguments.seed)
