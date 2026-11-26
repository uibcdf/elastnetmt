"""Compare the benzene-pocket PRS signature of 181L and 1L17."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

_NODES = 'atom_name == "CA" and group_type == "amino acid"'
_POCKET_CUTOFF = 4.0
_NETWORK_CUTOFF = "8 angstrom"


def pocket_atoms(source):
    """Find Cα atoms of groups with a heavy atom near the observed benzene."""
    protein = np.asarray(
        msm.select(source, selection='group_type == "amino acid" and atom_type != "H"')
    )
    benzene = msm.select(source, selection='group_name == "BNZ"')
    distances = msm.structure.get_distances(
        source, selection=protein, selection_2=benzene, structure_indices=0, pbc=False
    )
    close = protein[
        (puw.get_value(distances[0], to_unit="angstrom") <= _POCKET_CUTOFF).any(axis=1)
    ]
    pocket_groups = msm.get(source, element="atom", selection=close, group_index=True)
    nodes = np.asarray(msm.select(source, selection=_NODES))
    node_groups = msm.get(source, element="atom", selection=nodes, group_index=True)
    return nodes[np.isin(node_groups, pocket_groups)]


def export_difference(source, atoms, values, output):
    """Color the homologous receiver sites on the reference structure."""
    from molsysviewer import MolSysView

    finite = np.isfinite(values)
    bound = float(np.max(np.abs(values[finite]), initial=0)) or 1.0
    with MolSysView() as view:
        view.load(source, structure_indices=[0], label="181L reference structure")
        view.whole.set_representation("cartoon")
        region = view.regions.add(
            atom_indices=atoms[finite].tolist(),
            representation="ball-and-stick",
            tag="1L17 minus 181L pocket sensitivity",
        )
        region.set_color_by_values(
            values[finite],
            palette=["#2166ac", "#f7f7f7", "#b2182b"],
            value_range=[-bound, bound],
        )
        view.export.html(str(output), title="1L17 minus 181L pocket sensitivity")


def run(directory, *, export_view=False):
    """Write mapped member responses and a comparison report to a new directory."""
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    pdbs = msm.systems["T4 lysozyme L99A"]
    source = msm.convert(pdbs["181l.pdb"], to_form="molsysmt.MolSys")
    with enm.attribution():
        result = enm.family_perturbation_response(
            {"181L": source, "1L17": pdbs["1l17.pdb"]},
            sources=pocket_atoms(source),
            selection=_NODES,
            cutoff=_NETWORK_CUTOFF,
            n_modes=10,
            sparse=True,
        )
    first, second = result.responses.values()
    for label, response in result.responses.items():
        response.save(output / f"{label}-prs.npz")

    delta = second.sensitivity - first.sensitivity
    ranking = np.argsort(-np.abs(delta), kind="stable")[:5]
    groups = msm.get(
        source, element="atom", selection=first.receiver_atoms[ranking], group_id=True
    )
    hits = [
        {
            "reference_group_id": str(group),
            "181L_atom_index": int(first.receiver_atoms[i]),
            "1L17_atom_index": int(second.receiver_atoms[i]),
            "181L_sensitivity": float(first.sensitivity[i]),
            "1L17_sensitivity": float(second.sensitivity[i]),
            "delta_sensitivity": float(delta[i]),
        }
        for i, group in zip(ranking, groups, strict=True)
    ]
    report = {
        "reference": result.reference,
        "compared": "1L17",
        "difference": "1L17 minus 181L",
        "pocket_cutoff_angstrom": _POCKET_CUTOFF,
        "network_cutoff": first.metadata["cutoff"],
        "n_modes": first.n_modes,
        "source_atoms": {
            label: response.source_atoms.tolist()
            for label, response in result.responses.items()
        },
        "core_atom_maps": {
            label: axis.tolist() for label, axis in result.atom_maps.items()
        },
        "largest_receiver_changes": hits,
        "sensitivity_correlation": float(
            np.corrcoef(first.sensitivity, second.sensitivity)[0, 1]
        ),
        "rms_sensitivity_change": float(np.sqrt(np.mean(delta**2))),
        "attribution": result.attribution,
    }
    with (output / "report.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")
    if export_view:
        export_difference(
            source, first.receiver_atoms, delta, output / "sensitivity.html"
        )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new output directory")
    parser.add_argument(
        "--export-view", action="store_true", help="write a standalone HTML view"
    )
    arguments = parser.parse_args()
    run(arguments.directory, export_view=arguments.export_view)
