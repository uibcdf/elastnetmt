"""Check a TopoMT BenchLab point on its original molecular atom axis."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import ackredit
import molsysmt as msm
import numpy as np

from devtools.representation_inputs import credit_structure
from elastnetmt import pyunitwizard as puw


def run(receipt, archive):
    payload = receipt.read_bytes()
    source = json.loads(payload)
    if source["schema"] != "topomt.benchlab.molecular-providers/1":
        raise ValueError("Expected the TopoMT molecular provider point receipt")
    case = source["case"]
    if len(case) != 4 or not case.isalnum():
        raise ValueError("Expected the deposited four-character PDB identity")
    with ZipFile(archive) as folder:
        pdb_bytes = folder.read(f"{case}.pdb")
    if sha256(pdb_bytes).hexdigest() != source["pdb_sha256"]:
        raise ValueError("PDB bytes differ from the provider geometry")
    indices = np.asarray(source["selected_atom_ids"])
    if (
        indices.ndim != 1
        or indices.dtype.kind not in "iu"
        or not indices.size
        or len(np.unique(indices)) != len(indices)
        or indices.min() < 0
        or indices.max() >= source["source_atoms"]
    ):
        raise ValueError("Invalid source atom identities")
    with TemporaryDirectory() as directory:
        pdb = Path(directory, f"{case}.pdb")
        pdb.write_bytes(pdb_bytes)
        system = msm.convert(pdb, to_form="molsysmt.MolSys", get_missing_bonds=False)
    if msm.get(system, n_atoms=True) != source["source_atoms"]:
        raise ValueError("The molecular reader changed the source atom axis")
    with ackredit.capture("TopoMT molecular point intake") as cap:
        credit_structure(case.upper())
        coordinates = msm.get(system, coordinates=True, selection=indices)[0]
        radii = msm.physchem.get_atomic_radius(
            system, definition="vdw", selection=indices
        )
        xyz = puw.get_value(coordinates, to_unit="nm")
        radii_nm = puw.get_value(radii, to_unit="nm")
    probe = float(Fraction(source["probe_nm"]))
    points = []
    features = {row["feature_id"]: row for row in source["dfnd"]}
    for cert in source["certificates"]:
        if cert["status"] != "certified_point":
            continue
        point = cert["position"]
        owner = features[point["feature_id"]]
        center = np.array([float(Fraction(x)) for x in point["position_nm"]])
        distance = np.linalg.norm(xyz - center, axis=1) - radii_nm
        closest = int(np.argmin(distance))
        atom = int(indices[closest])
        limit = float(distance[closest])
        lo, hi = np.asarray(point["limit_A"]) / 10
        if not (
            lo - 1e-12 <= limit <= hi + 1e-12
            and atom in point["limiting_candidates"]
            and (limit > probe) == (point["fit"] == "free")
            and owner["component_id"] == point["component_id"]
            and owner["opening_ids"] == point["opening_ids"]
        ):
            raise ValueError("Point clearance, limiting atom or ownership differs")
        points.append(
            dict(
                feature=point["feature_id"],
                nearest_atom=atom,
                clearance_nm=limit,
                probe_margin_nm=limit - probe,
                provider_access=point["access"],
                provider_openings=point["opening_ids"],
            )
        )
    if not points:
        raise ValueError("The provider receipt contains no certified point to check")
    return dict(
        case=case,
        receipt_sha256=sha256(payload).hexdigest(),
        pdb_sha256=source["pdb_sha256"],
        probe_nm=probe,
        source_atoms=source["source_atoms"],
        selected_atoms=len(indices),
        points=points,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.receipt, args.archive), indent=2, allow_nan=False))
