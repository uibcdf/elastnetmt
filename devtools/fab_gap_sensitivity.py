"""Compare the nominal Fab site slopes under fixed masks and cutoffs."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import mbp_partner as mbp
from devtools.representation_inputs import credit_structure

SETTINGS = {
    "original": (12, ()),
    "short": (11, ()),
    "long": (13, ()),
    "gap_neighbors": (12, (163, 164, 175, 176)),
    "control_neighbors": (12, (156, 157, 182, 183)),
}


def _find(labels, chain, number):
    [atom] = [
        atom
        for atom, c, g in zip(
            labels["atom_index"], labels["chain_id"], labels["group_id"], strict=True
        )
        if c == chain and g == str(number)
    ]
    return int(atom)


def _readout(source, axis, n, omit, fab):
    if len(omit):
        axis = np.setdiff1d(axis, omit)
    model = enm.AnisotropicNetworkModel(
        source,
        selection=f"atom_index in {axis.tolist()}",
        cutoff=f"{n} angstrom",
        pbc=False,
    )
    np.testing.assert_array_equal(model.atom_indices, axis)
    try:
        out = enm.scan_interface_stiffness(
            model, np.flatnonzero(np.isin(axis, fab)), interface_scales=(1,), n_modes=10
        )
    except enm.DegenerateNetworkError as exc:
        return dict(status="undefined", reason=str(exc))
    [row] = out["rows"]
    labels = model.node_map()
    sites = {}
    for side, other, chain, number in (
        ("receptor", "partner", "A", 165),
        ("partner", "receptor", "C", 53),
    ):
        atom = _find(labels, chain, number)
        order = out[f"{side}_atoms"]
        vals = np.asarray(row[f"{side}_slopes"])
        slope = float(vals[order.index(atom)])
        [contacts] = msm.structure.get_contacts(
            source,
            selection=[atom],
            selection_2=out[f"{other}_atoms"],
            threshold=f"{n} angstrom",
            pbc=False,
            output_type="pairs",
            output_indices="atom",
            parallel=False,
            use_gpu=False,
        )
        sites[side] = dict(
            atom=atom,
            chain=chain,
            residue=number,
            slope=slope,
            rank=1 + int(np.sum(vals > slope)),
            axis_size=len(order),
            incident_crossings=len(contacts),
        )
    return dict(
        status="measured",
        sites=sites,
        slope=row["log_scale_derivative"],
        crossing_edges=row["spring_blocks"]["interface"]["edges"],
        mean_log_ratio=row["mean_log_frequency_ratio"],
        digest=row["graph_digest"],
    )


def run(path):
    with (
        ackredit.capture("Fab sensitivity around missing receptor residues") as cap,
        enm.attribution(),
    ):
        source, _, nodes, _ = mbp.prepare(path)
        mapper = dict(
            zip(
                map(int, msm.get(source, selection=nodes["R"], group_id=True)),
                nodes["R"],
                strict=True,
            )
        )
        cases = {}
        for key in ("RF", "RSF"):
            cases[key] = {}
            for setting, (cutoff, residues) in SETTINGS.items():
                omitted = [int(mapper[r]) for r in residues]
                result = _readout(
                    source, mbp.axis(nodes, key), cutoff, omitted, nodes["F"]
                )
                cases[key][setting] = dict(
                    cutoff_angstrom=cutoff,
                    omitted_residues=residues,
                    omitted_atoms=omitted,
                    **result,
                )
        credit_structure("3PGF")
    return dict(
        source_sha256=mbp.SOURCE, cases=cases, attribution=cap.attribution.to_dict()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structure", type=Path)
    print(json.dumps(run(parser.parse_args().structure), indent=2, allow_nan=False))
