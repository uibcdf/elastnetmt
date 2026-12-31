"""NH-R5. Replay the deposited-direction comparison without coordinates."""

import argparse
import csv
import json
import sys
from statistics import fmean

import numpy as np
from pyunitwizard.record import QuantityRecord

from . import amide_direction as study
from . import amide_free as free

METHODS = ("whole", "interior", "triplet")


def verify_credits(data):
    attr = data["attribution"]
    items = {r["id"]: r for r in attr["items"]}
    used = {u["item_id"] for u in attr["uses"]}
    if (
        attr["context"] != data["versions"]
        or len(items) != len(attr["items"])
        or items.keys() != used
        or any(i.startswith("doi:10.13018/BMR") for i in used)
        or "software:molsysmt:" + data["versions"]["molsysmt"] not in used
    ):
        raise ValueError("Inconsistent direction attribution")
    for ref, role, context in study.credits():
        key = "doi:" + ref["doi"]
        if any(items.get(key, {}).get(k) != v for k, v in ref.items()) or not any(
            u["item_id"] == key and u["roles"] == [role] and u["context"] == context
            for u in attr["uses"]
        ):
            raise ValueError("Missing direction source " + key)


def degrees(code, records, name):
    record = QuantityRecord.from_dict(records[name])
    # An unlabelled dimensionless ratio can also be converted to degrees.
    if record.unit not in ("degree", "radian"):
        raise ValueError("Expected an explicit angle unit")
    q = record.to_quantity(field=f"amide.direction.{code}.{name}", unit="degree")
    return np.asarray(study.puw.get_value(q, to_unit="degree"))


def read():
    data = json.loads(study.ARCHIVE.read_text())
    if data["inputs"] != study.hashes() or data["panel"].keys() != free.panel().keys():
        raise ValueError("Changed direction inputs")
    verify_credits(data)
    for name, expected in [("fixed", [0, 35, 55, 15]), ("triplet", [0, 0, 55, 35])]:
        np.testing.assert_allclose(
            degrees("synthetic", data["controls"], name).ravel(),
            expected,
            atol=study.ATOL,
            rtol=0,
        )
    return data


def rows(code, entry, case, mapping):
    """Keep the first and last five modelled residues on the terminal axis."""
    count = case["n_structures"] - 1
    positions = entry["positions"]
    atoms = np.asarray(entry["pairs"])
    if (
        positions != mapping["positions"]
        or entry["structure_indices"] != list(range(1, count + 1))
        or atoms.shape != (len(positions), 2)
        or atoms.dtype.kind not in "iu"
        or np.any(atoms < 0)
        or len(np.unique(atoms)) != atoms.size
        or set(entry["errors"]) != set(METHODS)
    ):
        raise ValueError("Changed site, atom or target axis")
    errors = {name: degrees(code, entry["errors"], name) for name in METHODS}
    for x in errors.values():
        if x.shape != (count, len(positions)) or not np.all((x >= 0) & (x <= 180)):
            raise ValueError("Invalid angular errors")
    indices = np.asarray(positions) - 1 - mapping["offset"]
    ends = (indices < 5) | (indices >= len(mapping["ca"]) - 5)
    for region, mask in (
        ("all", np.ones_like(ends)),
        ("terminal", ends),
        ("internal", ~ends),
    ):
        if not mask.any():
            raise ValueError("No sites in stratum")
        row = dict(
            code=code,
            family=case["family"],
            role="primary" if code in free.PRIMARY else "sensitivity",
            region=region,
            angle_unit="degree",
            sites=int(mask.sum()),
            targets=count,
        )
        for name, x in errors.items():
            pair = x[:, mask].mean(axis=1)
            row[name] = float(pair.mean())
            row[name + "_p10"], row[name + "_p90"] = np.quantile(
                pair, [0.1, 0.9]
            ).tolist()
        for name in ("whole", "interior"):
            row[name + "_gain"] = row[name] - row["triplet"]
        yield row


def summarize(data):
    maps = study.mappings()
    table = [
        row
        for code, case in free.panel().items()
        for row in rows(code, data["panel"][code], case, maps[code])
    ]
    primary = {}
    for region in ("all", "terminal", "internal"):
        group = [r for r in table if r["role"] == "primary" and r["region"] == region]
        primary[region] = {
            k: fmean(r[k] for r in group)
            for k in (*METHODS, "whole_gain", "interior_gain")
        }
    return table, primary


def bibliography(data):
    import ackredit

    verify_credits(data)
    return ackredit.Attribution.from_dict(data["attribution"]).report(format="bibtex")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--table", action="store_true")
    output.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    archive = read()
    table, primary = summarize(archive)
    if args.table:
        writer = csv.DictWriter(
            sys.stdout, fieldnames=list(table[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(table)
    elif args.bibtex:
        print(bibliography(archive).strip())
    else:
        print(
            json.dumps(
                dict(angle_unit="degree", primary=primary), indent=2, allow_nan=False
            )
        )
