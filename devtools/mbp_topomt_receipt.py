"""Verify TopoMT's deposited 3PGF point results against the consumer geometry."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import ackredit
import numpy as np

from devtools import mbp_paired_access as paired
from devtools import mbp_partner as mbp

PROVIDER = "70365b15"


def run(structure, directory):
    with ackredit.capture("Receive TopoMT 3PGF access results") as capture:
        source, atoms, _, _ = mbp.prepare(structure)
        rings = paired._anchors(source, atoms["S"])
        centers, transfer = paired._transfer_centers(source, source, atoms, rings)
        keys = paired._atom_keys(source, mbp.axis(atoms, "RSF"))
        reference = paired._steric_fit(source, atoms, keys, centers, "deposited")
        cases = []
        for view in ("R", "RF"):
            indices = mbp.axis(atoms, view).astype("<i8")
            index_digest = sha256(indices.tobytes()).hexdigest()
            for radius in paired.PROBES:
                path = directory / f"{view}{radius}.jsonl"
                blob = path.read_bytes()
                prepared, capture_stage, *points = [
                    json.loads(line) for line in blob.splitlines()
                ]
                assert [prepared["stage"], capture_stage["stage"]] == [
                    "prepared",
                    "capture",
                ]
                assert len(points) == 2
                assert prepared["source_sha256"] == mbp.SOURCE
                assert (prepared["view"], prepared["probe_A"], prepared["dry"]) == (
                    view,
                    radius,
                    "face",
                )
                assert prepared["indices_sha256"] == index_digest
                assert prepared["atoms"] == len(indices)
                assert prepared["rings"] == rings
                assert prepared["mapping"] == transfer["source_wall_atom_indices"]
                checked = []
                for point in points:
                    ring = point["ring"]
                    np.testing.assert_allclose(
                        point["center_nm"], centers[ring], rtol=0, atol=1e-12
                    )
                    selected = reference["steric_fit"][view][ring]
                    interval = point["fit_interval_nm"]
                    assert interval[0] <= interval[1] and interval[0] > radius / 10
                    assert (
                        interval[0] - 1e-9
                        <= selected["clearance_nm"]
                        <= interval[1] + 1e-9
                    )
                    margin = selected["ray"]["clearance_minus_probe_nm"][str(radius)]
                    assert margin > 0 and point["ray_clear"]
                    assert (point["hull"], point["fit"], point["access"]) == (
                        "interior",
                        "free",
                        "open",
                    )
                    carriers = sorted(
                        {
                            atom
                            for op in point["openings"].values()
                            for atom in op["atom_indices"]
                        }
                    )
                    assert carriers and np.isin(carriers, indices).all()
                    checked.append(
                        dict(
                            ring=ring,
                            center_nm=centers[ring].tolist(),
                            fit_interval_nm=interval,
                            open=True,
                            ray_margin_nm=margin,
                            feature_id=point["feature_id"],
                            component_key=point["component_key"],
                            result_key=point["result_key"],
                            opening_carriers=carriers,
                            physical_wall=None,
                        )
                    )
                assert {row["ring"] for row in checked} == set(rings)
                cases.append(
                    dict(
                        view=view,
                        probe_angstrom=radius,
                        atoms=len(indices),
                        provider_receipt_sha256=sha256(blob).hexdigest(),
                        points=checked,
                    )
                )
        mbp.credit_sources()
        ref = f"topomt:receipt:{PROVIDER}:paired_3pgf_v1"
        ackredit.register_item(
            id=ref,
            title="TopoMT deposited 3PGF point results",
            type="dataset",
            url=f"https://git.uibcdf.org/MolI/topomt/src/commit/{PROVIDER}/devguide/evidence/paired_3pgf_v1",
        )
        ackredit.track_item(
            ref, roles=["reference_data"], context={"provider_revision": PROVIDER}
        )
    return dict(
        source_sha256=mbp.SOURCE,
        provider_revision=PROVIDER,
        source_wall=transfer["source_wall_atom_indices"],
        cases=cases,
        transformed_views="unmeasured",
        attribution=capture.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structure", type=Path)
    parser.add_argument("provider_receipts", type=Path)
    a = parser.parse_args()
    print(json.dumps(run(a.structure, a.provider_receipts), allow_nan=False, indent=2))
