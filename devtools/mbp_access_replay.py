"""Join TopoMT #204 deposited captures to the two 3PGF ring witnesses."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import ackredit
import numpy as np

import elastnetmt as enm
from devtools import mbp_paired_access as access
from devtools import mbp_partner as mb
from devtools.pocket_controls import ROOT

FIT = ROOT / "2026-12-31-mbp-mapped-fit.json"
PROVIDER = "70365b15b5aa5a07288054e950a71d258a232431"
DIGESTS = {
    "R1.0": "75fa6cbf5005e5fb61e2b205304fc6fa811461d11c16a8ca2b00feaf65240562",
    "R1.4": "e083af2aa32c01aee0d9a2d57bc1e0f25f7d55ce8846b554accc415e9bf38dc3",
    "RF1.0": "8e3260da3f27601e347e6bafa235a0748e0c7ff3b438bc518265ffccfcdc8ef8",
    "RF1.4": "a782f5fe39df7267b474c6764acd6bd03add3c3bf6abc076b02bc943fe36e133",
}


def _indices_hash(indices):
    return sha256(np.asarray(indices, dtype="<i8").tobytes()).hexdigest()


def _join(lines, reference, view, probe, rings, indices):
    if [line["stage"] for line in lines] != ["prepared", "capture", "point", "point"]:
        raise ValueError("A complete capture and two point observations are required")
    header, capture, *points = lines
    wall = reference["center_transfer"]["source_wall_atom_indices"]
    if (
        reference["values"]["stage"] != "reference"
        or header["source_sha256"] != reference["source_sha256"]
        or header["view"] != view
        or header["probe_A"] != probe
        or header["dry"] != "face"
        or header["rings"] != rings
        or header["mapping"] != wall
        or len(set(wall)) != 63
        or header["atoms"] != len(indices)
        or header["indices_sha256"] != _indices_hash(indices)
        or capture["features"] < 1
    ):
        raise ValueError("Mismatched structure, view, probe or source atom identities")
    if sorted(point["ring"] for point in points) != ["1", "2"]:
        raise ValueError("Each ring must be measured exactly once")
    observations = {}
    for point in points:
        ring = point["ring"]
        fit = reference["values"]["steric_fit"][view][ring]
        center = reference["values"]["centers_nm"][ring]
        low, high = point["fit_interval_nm"]
        if (
            np.shape(point["center_nm"]) != (3,)
            or not np.allclose(point["center_nm"], center, rtol=0, atol=1e-12)
            or not np.isfinite([low, high]).all()
            or not probe / 10 < low <= high
            or not low - 1e-12 <= fit["clearance_nm"] <= high + 1e-12
            or point["hull"] != "interior"
            or point["fit"] != "free"
            or point["access"] != "open"
            or point["ray_clear"] is not True
            or not fit["ray"]["certified_open"][str(probe)]
        ):
            raise ValueError("Unresolved or inconsistent ring observation")
        observations[ring] = {
            k: point[k]
            for k in ("center_nm", "fit_interval_nm", "fit", "access", "ray_clear")
        }
    first, second = points
    identity = ("result_key", "component_key", "feature_id", "openings")
    if (
        any(not first[k] or first[k] != second[k] for k in identity)
        or len(first["openings"]) != 1
    ):
        raise ValueError("Expected one shared component and opening within a capture")
    opening = next(iter(first["openings"].values()))
    carriers = opening["atom_indices"]
    if (
        not opening["mouth_id"]
        or not opening["patch_ids"]
        or not carriers
        or len(set(carriers)) != len(carriers)
        or not set(carriers) <= set(indices)
    ):
        raise ValueError("Invalid opening on the selected source atom axis")
    return dict(
        view=view,
        probe_angstrom=probe,
        atoms=len(indices),
        indices_sha256=header["indices_sha256"],
        observations=observations,
        **{k: first[k] for k in identity[:-1]},
        opening=dict(
            mouth_id=opening["mouth_id"],
            patch_count=len(opening["patch_ids"]),
            atom_indices=carriers,
            mapping_overlap=sorted(set(wall) & set(carriers)),
        ),
    )


def _support(a, b):
    left, right = [set(row["opening"]["atom_indices"]) for row in (a, b)]
    return dict(
        common=len(left & right),
        receptor_only=len(left - right),
        assembly_only=len(right - left),
    )


def run(path, evidence, *, recompute=False):
    reference = json.loads(FIT.read_text())["reference"]
    with (
        ackredit.capture("3PGF reference access reconciliation") as cap,
        enm.attribution(),
    ):
        system, atoms, _, _ = mb.prepare(path)
        rings = access._anchors(system, atoms["S"])
        keys = access._atom_keys(system, atoms["S"])
        if {k: [list(keys[i]) for i in v] for k, v in rings.items()} != reference[
            "centers_definition"
        ]:
            raise ValueError("Different glucose anchor atoms")
        margins = None
        if recompute:
            centers, transfer = access._transfer_centers(system, system, atoms, rings)
            keys = access._atom_keys(system, mb.axis(atoms, "RSF"))
            values = access._steric_fit(system, atoms, keys, centers, "reference")
            if (
                transfer["source_wall_atom_indices"]
                != reference["center_transfer"]["source_wall_atom_indices"]
            ):
                raise ValueError(
                    "The recomputed receptor wall uses different source atoms"
                )
            reference = dict(reference, values=values, center_transfer=transfer)
            margins = {
                view: {
                    ring: row["ray"]["clearance_minus_probe_nm"]
                    for ring, row in values["steric_fit"][view].items()
                }
                for view in ("R", "RF")
            }
        captures = {}
        for view in ("R", "RF"):
            indices = mb.axis(atoms, view)
            for probe in access.PROBES:
                key = f"{view}{probe}"
                raw = (evidence / f"{key}.jsonl").read_bytes()
                if sha256(raw).hexdigest() != DIGESTS[key]:
                    raise ValueError(f"Different TopoMT evidence for {key}")
                captures[key] = _join(
                    [json.loads(line) for line in raw.splitlines()],
                    reference,
                    view,
                    probe,
                    rings,
                    indices,
                )
        mb.credit_sources()
        ackredit.register_item(
            id=f"software:topomt:{PROVIDER}",
            type="software",
            title="TopoMT",
            url=f"https://git.uibcdf.org/MolI/topomt/src/commit/{PROVIDER}/devguide/evidence/paired_3pgf_v1",
        )
        ackredit.track_item(f"software:topomt:{PROVIDER}", roles=["provider_evidence"])
    result = dict(
        source_sha256=reference["source_sha256"],
        fit_sha256=sha256(FIT.read_bytes()).hexdigest(),
        provider_evidence_revision=PROVIDER,
        provider_calculation_revision="0d5ff9df",
        provider_sha256=DIGESTS,
        source_rings=rings,
        captures=captures,
        opening_support={
            str(p): _support(captures[f"R{p}"], captures[f"RF{p}"])
            for p in access.PROBES
        },
        attribution=cap.attribution.to_dict(),
    )
    if margins is not None:
        result["independent_ray_margins_nm"] = margins
        result["physical_walls"] = "unmeasured"
        result["transformed_views"] = "unmeasured"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--recompute", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            run(args.source, args.evidence, recompute=args.recompute),
            allow_nan=False,
            indent=2,
        )
    )
