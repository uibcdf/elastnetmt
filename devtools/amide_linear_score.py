"""Replay NH-R6 against the NH-R5 angle records, without coordinate files."""

import argparse
import csv
import json
import sys
from statistics import fmean

import numpy as np

from . import amide_direction_score as prior
from . import amide_free as free
from . import amide_linear as linear
from . import amide_linear_study as study

GAP_COLUMNS = ("gap", "gap_half", "gap_quarter", "gap_eighth", "gap_sixteenth")
METRICS = ("unchanged", "finite", "linear", "change", *GAP_COLUMNS)


def read():
    data = json.loads(study.ARCHIVE.read_text())
    if (
        data["inputs"] != study.hashes()
        or data["panel"].keys() != free.panel().keys()
        or data["fits"] != list(linear.FITS)
        or data["fractions"] != list(linear.FRACTIONS)
    ):
        raise ValueError("Changed NH-R6 inputs or axes")
    prior.verify_credits(data)
    return data


def rows(code, records, old, mapping):
    """Compare the same sites within each target before averaging over targets."""
    positions = np.asarray(old["positions"])
    shape = (len(old["structure_indices"]), len(positions))
    first = positions - mapping["offset"] - 1
    terminal = (first < 5) | (first >= len(mapping["ca"]) - 5)
    regions = {
        "all": np.ones_like(terminal),
        "terminal": terminal,
        "internal": ~terminal,
    }
    gap = prior.degrees("linear." + code, records, "gap")
    target = prior.degrees("linear." + code, records, "target")
    if (
        gap.shape != (len(linear.FITS), len(linear.FRACTIONS), *shape)
        or target.shape != (len(linear.FITS), *shape)
        or any(not np.all((v >= 0) & (v <= 180)) for v in (target, gap))
    ):
        raise ValueError("Invalid NH-R6 angles or dimensions")
    finite = prior.degrees(code, old["errors"], "triplet")
    if np.any(np.abs(target - finite) > gap[:, 0] + study.direction.ATOL):
        raise ValueError("Angular difference exceeds prediction gap")
    for i, fit in enumerate(linear.FITS):
        unchanged = prior.degrees(code, old["errors"], fit)
        for region, mask in regions.items():
            if not mask.any():
                raise ValueError("Empty NH-R6 stratum")

            def mean(x):
                return float(x[:, mask].mean(axis=1).mean())

            yield dict(
                code=code,
                role="primary" if code in free.PRIMARY else "sensitivity",
                fit=fit,
                region=region,
                sites=int(mask.sum()),
                targets=shape[0],
                angle_unit="degree",
                unchanged=mean(unchanged),
                finite=mean(finite),
                linear=mean(target[i]),
                change=mean(target[i] - finite),
                **{
                    key: mean(values)
                    for key, values in zip(GAP_COLUMNS, gap[i], strict=True)
                },
            )


def summarize(data):
    old, maps = study.previous(), study.direction.mappings()
    table = [
        row
        for code in free.panel()
        for row in rows(code, data["panel"][code], old[code], maps[code])
    ]
    primary = {}
    for fit in linear.FITS:
        primary[fit] = {}
        for region in ("all", "terminal", "internal"):
            group = [
                r
                for r in table
                if r["role"] == "primary" and r["fit"] == fit and r["region"] == region
            ]
            primary[fit][region] = {k: fmean(r[k] for r in group) for k in METRICS}
    return table, primary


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
        print(prior.bibliography(archive).strip())
    else:
        print(
            json.dumps(
                dict(angle_unit="degree", primary=primary), indent=2, allow_nan=False
            )
        )
