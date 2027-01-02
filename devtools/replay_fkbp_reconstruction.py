"""Replay checked FKBP reconstructions and matched finite torsional controls."""

import argparse
import json
from collections import Counter
from hashlib import file_digest
from pathlib import Path

import ackredit
import numpy as np

import elastnetmt as enm
from devtools.representation_inputs import credit_structure

MANIFEST = "a46e77bc491db57b571bab9ca6fb94378e26dffa13515fd8d151b51cfd2b8234"
PARENT_RECEIPT = "7b4745fa47a83090d64c3fd67071bd6ebce71c51df582aabf87643651bb71be7"
BATCHES = (
    ("probe", "shared-02"),
    ("unguided-04", "unguided-04"),
    ("unguided-08", "unguided-08"),
    ("clearance-04", "clearance-04"),
    ("clearance-08", "clearance-08"),
)


def _sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _checked(root, inventory, name):
    path = root / name
    if _sha(path) != inventory[name]:
        raise ValueError(f"Changed retained input {name}")
    return path


def _count_cartesian(root, inventory):
    totals = {label: Counter() for _, label in BATCHES}
    per_parent = {}
    max_error = 0.0
    folders = sorted(
        name.rsplit("/", 1)[0]
        for name in inventory
        if name.endswith("/populations.json")
    )
    if len(folders) != 24:
        raise ValueError("Expected the 24 registered development parents")
    for folder in folders:
        packet = json.loads(
            _checked(root, inventory, f"{folder}/populations.json").read_text()
        )
        records = (
            packet["shared"]
            + packet["direct"]["unguided"]
            + packet["direct"]["clearance"]
        )
        observed = {row["name"]: row for row in records}
        for stem, label in BATCHES:
            path = _checked(root, inventory, f"{folder}/{stem}.zip")
            report = enm.screen_sampled_geometry(path)
            samples = report["rows"]
            for row in samples:
                draw = row["draw"]
                external = observed[f"{stem}-{draw['draw_index']:02d}"]
                if external["provider"] != draw:
                    raise ValueError(f"Changed proposal identity in {path.name}")
                geom = external.get("geometry", {})
                if geom.get("status") != "measured":
                    continue
                if (row["status"] == "admissible") != geom["structural"]:
                    raise ValueError(f"Geometry gate differs in {path.name}")
                if row["new_close_pairs"] != geom["new_heavy_pairs"]:
                    raise ValueError(f"Short-pair identities differ in {path.name}")
                error = abs(
                    abs(row["limiting_bond"]["change_nm"]) - geom["max_bond_change_nm"]
                )
                if error > 1e-10:
                    raise ValueError(f"Limiting bond length differs in {path.name}")
                max_error = max(error, max_error)
                totals[label]["independently_measured"] += 1
            counts = report["counts"] | {"attempted": report["attempted"]}
            totals[label].update(counts)
            per_parent.setdefault(Path(folder).name, {})[label] = counts
    return dict(
        totals={label: dict(counts) for label, counts in totals.items()},
        per_parent=per_parent,
        max_absolute_bond_disagreement_nm=max_error,
    )


def _finite_geometry(
    samples, reference, measure, mapping, quartets, *, baseline, anchors, centers
):
    from devtools.fkbp12_ensemble import _coordinates
    from devtools.verify_fkbp_rotamer_comparison import _angle_check, _check, _contacts

    screen = enm.screen_sampled_geometry(samples, reference_system=reference)
    parent_contacts = _contacts(baseline, mapping["heavy"])
    rows = []
    for coords, angles, expected, rms in zip(
        _coordinates(samples.molecular_system),
        samples.requested_angles_rad,
        screen["rows"],
        samples.nodal_rms_nm,
        strict=True,
    ):
        observed = measure(coords)
        _angle_check(coords, quartets, angles)
        _check(
            coords, anchors, centers, mapping, None, observed, baseline, parent_contacts
        )
        if observed["status"] == "measured" and (
            observed["structural"] != (expected["status"] == "admissible")
            or observed["new_heavy_pairs"] != expected["new_close_pairs"]
        ):
            raise ValueError("Provider and consumer geometry gates disagree")
        rows.append(
            dict(
                structure_index=expected["draw"]["structure_index"],
                geometry_status=expected["status"],
                donor_status=observed["status"],
                max_bond_change_nm=abs(expected["limiting_bond"]["change_nm"]),
                ca_rms_nm=float(
                    np.sqrt(
                        np.mean(
                            np.sum(
                                (coords[mapping["ca"]] - baseline[mapping["ca"]]) ** 2,
                                axis=1,
                            )
                        )
                    )
                ),
                modeled_rms_nm=float(rms),
                clearance_nm=observed.get("clearance_nm"),
                new_close_pairs=expected["new_close_pairs"],
            )
        )
    return dict(
        geometry=screen["counts"],
        clear=sum(
            row["geometry_status"] == "admissible"
            and row["clearance_nm"] is not None
            and row["clearance_nm"] >= 0.005
            for row in rows
        ),
        rows=rows,
    )


def _finite(root, inventory, parents, out):
    from devtools.fkbp_coupled_motion import _regions, _residue
    from devtools.fkbp_receptor_nomination import _isolated, _template
    from devtools.fkbp_rotamer_comparison import _Measure, _system
    from devtools.fkbp_transfer import _load

    receipt = parents / "parents.json"
    if _sha(receipt) != PARENT_RECEIPT:
        raise ValueError("Changed isolated parent receipt")
    declaration = _isolated(parents, receipt)
    expected = json.loads(
        _checked(root, inventory, "torsional/capability.json").read_text()
    )
    records = {}
    for case, control in expected.items():
        division = case.rsplit("-", 1)[0]
        entry = division.split("-")[0]
        template, mapping = _template(parents, entry)
        packet = _load(parents / f"{division}.npz")
        parent, anchors, centers = (packet[k] for k in (case, "reference", "centers"))
        original = _system(template, parent)
        start = declaration["divisions"][division]["cases"][case]
        sites = [
            _residue(mapping, atom, name)
            for atom, name in (
                (mapping["pairs"][0, 0], "TYR"),
                (start["nearest"], "ASP"),
            )
        ]
        nodes = np.unique(
            [*mapping["ca"], *(i for site in sites for i in site.values())]
        )
        model = enm.AnisotropicNetworkModel(
            original,
            selection=f"atom_index in {nodes.tolist()}",
            cutoff="1.2 nm",
            pbc=False,
        )
        groups, _, _, _ = _regions(original, mapping, {"nearest": [start["nearest"]]})
        quartets = [q for group in groups for q in group]
        spectrum = enm.torsional_modes(model, quartets)
        measure = _Measure(parent, anchors, mapping, centers)

        def evaluate(samples):
            return _finite_geometry(
                samples,
                model.molecular_system,
                measure,
                mapping,
                quartets,
                baseline=parent,
                anchors=anchors,
                centers=centers,
            )

        retained = enm.load_result(_checked(root, inventory, f"torsional/{case}.npz"))
        np.testing.assert_array_equal(retained.atom_indices, nodes)
        np.testing.assert_array_equal(retained.dihedral_quartets, quartets)
        replay = evaluate(retained)
        assert len(replay["rows"]) == control["structures"]
        assert replay["geometry"]["admissible"] == control["admissible"]
        assert replay["clear"] == control["clear"]
        np.testing.assert_allclose(
            max(row["max_bond_change_nm"] for row in replay["rows"]),
            control["largest_heavy_bond_change_nm"],
            atol=1e-12,
            rtol=0,
        )
        basis = np.eye(len(spectrum.eigenvalues))
        single = np.vstack((basis, -basis))
        adjacent = basis + np.roll(basis, 1, axis=1)
        mixed = np.vstack((adjacent, -adjacent))
        results = {"archived-15": replay}
        for label, angle, directions in (
            ("single-05", 5, single),
            ("single-10", 10, single),
            ("single-15", 15, single),
            ("mixed-15", 15, mixed),
        ):
            sample = enm.sample_torsional_directions(
                model, spectrum, directions, f"{angle} degree"
            )
            path = out / f"{case}-{label}.npz"
            sample.save(path)
            reopened = enm.load_result(path)
            if label == "single-15":
                np.testing.assert_allclose(
                    reopened.requested_angles_rad,
                    retained.requested_angles_rad,
                    atol=1e-10,
                    rtol=0,
                )
            results[label] = evaluate(reopened) | {"archive_sha256": _sha(path)}
        records[case] = results
    return records


def run(root, parents, output, *, only=None):
    manifest = root / "SHA256SUMS"
    if _sha(manifest) != MANIFEST:
        raise ValueError("Changed PharmacophoreMT manifest")
    inventory = {}
    for line in manifest.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        inventory[name.removeprefix("./")] = digest
    with (
        ackredit.capture("FKBP reconstruction and finite torsions") as cap,
        enm.attribution(),
    ):
        for code in ("2PPP", "3KZ7"):
            credit_structure(code)
        doi = "10.1093/nar/gkad1084"
        key = f"doi:{doi}"
        ackredit.register_item(id=key, doi=doi, type="article", title="ATLAS")
        ackredit.track_item(
            key,
            roles=["reference_data"],
            context={"experiment": "FKBP development controls"},
        )
        cartesian = _count_cartesian(root, inventory) if only != "torsional" else None
        torsional = (
            _finite(root, inventory, parents, output) if only != "cartesian" else None
        )
    return dict(
        input_manifest_sha256=MANIFEST,
        parent_receipt_sha256=PARENT_RECEIPT,
        cartesian=cartesian,
        torsional=torsional,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("retained", type=Path)
    parser.add_argument("parents", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--only", choices=("cartesian", "torsional"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    print(
        json.dumps(
            run(args.retained, args.parents, args.output, only=args.only),
            indent=2,
            allow_nan=False,
        )
    )
