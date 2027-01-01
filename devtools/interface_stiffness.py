"""Partner stiffness and site sensitivities in a dimer and antibody complex."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import mbp_partner as mbp
from devtools.representation_inputs import HASHES, credit_structure, read_structure

CA = 'group_type=="amino acid" and atom_name=="CA"'


def _scan(source, nodes, partner):
    model = enm.AnisotropicNetworkModel(
        source,
        selection=f"atom_index in {nodes.tolist()}",
        pbc=False,
        cutoff="12 angstrom",
    )
    np.testing.assert_array_equal(model.atom_indices, nodes)
    axis = np.flatnonzero(np.isin(nodes, partner))
    np.testing.assert_array_equal(nodes[axis], partner)
    try:
        scan = enm.scan_interface_stiffness(model, axis, n_modes=10)
    except enm.DegenerateNetworkError as exc:
        return dict(status="degenerate", reason=str(exc))
    labels = model.node_map()
    sides = {}
    for side in ("receptor", "partner"):
        positions = np.searchsorted(nodes, scan[f"{side}_atoms"])
        sides[side] = [
            dict(
                atom_index=int(nodes[i]),
                chain=labels["chain_id"][i],
                group=labels["group_id"][i],
                atom=labels["atom_name"][i],
            )
            for i in positions
        ]
    rows = []
    for row in scan["rows"]:
        output = {k: v for k, v in row.items() if not k.endswith("_slopes")}
        for side, ids in sides.items():
            terms = row[f"{side}_slopes"]
            np.testing.assert_allclose(
                sum(terms), row["log_scale_derivative"], rtol=1e-10
            )
            output[side] = sorted(
                [
                    dict(**site, slope=slope)
                    for site, slope in zip(ids, terms, strict=True)
                    if slope > 0
                ],
                key=lambda r: (-r["slope"], r["atom_index"]),
            )
        rows.append(output)
    if np.any(np.diff([r["eigenvalues_with_partner"] for r in rows], axis=0) < -1e-10):
        raise ValueError("Positive interface scaling decreased an ordered eigenvalue")
    return dict(
        status="measured",
        receptor_nodes=len(sides["receptor"]),
        partner_nodes=len(sides["partner"]),
        deletion=scan["eigenvalues_without_partner"],
        rows=rows,
    )


def run(directory, code):
    with (
        ackredit.capture("Interface stiffness and frequency sensitivities") as cap,
        enm.attribution(),
    ):
        if code == "1TCD":
            source = read_structure(directory, code)
            nodes = np.array(msm.select(source, selection=CA))
            cases = {}
            for chain in ("A", "B"):
                ids = np.array(
                    msm.select(source, selection=f'({CA}) and chain_id=="{chain}"')
                )
                cases[chain] = _scan(source, nodes, ids)
            first, other = cases.values()
            if first["status"] == other["status"] == "measured":
                for a, b in zip(first["rows"], other["rows"], strict=True):
                    np.testing.assert_allclose(
                        a["eigenvalues_with_partner"], b["eigenvalues_with_partner"]
                    )
                    np.testing.assert_allclose(
                        a["log_scale_derivative"], b["log_scale_derivative"]
                    )
                    assert (
                        a["partner"] == b["receptor"] and a["receptor"] == b["partner"]
                    )
            digest = HASHES[code]
        else:
            source, _, groups, _ = mbp.prepare(directory / "3PGF.cif")
            credit_structure("3PGF")
            cases = {
                key: _scan(source, mbp.axis(groups, key), groups["F"])
                for key in ("RF", "RSF")
            }
            digest = mbp.SOURCE
    return dict(
        pdb=code,
        sha256=digest,
        cases=cases,
        cutoff_angstrom=12,
        n_modes=10,
        versions={m.__name__: m.__version__ for m in (msm, np, enm, ackredit)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("code", choices=("1TCD", "3PGF"))
    args = parser.parse_args()
    print(json.dumps(run(args.directory, args.code), indent=2, allow_nan=False))
