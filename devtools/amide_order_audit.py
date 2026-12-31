"""Check NH-R1 order rows against the original deposits and export the paired sites."""

import argparse
import csv
import json
from pathlib import Path
from statistics import fmean

from . import amide_order_data as data
from . import amide_order_score as scoring
from . import mbp_partner as mb


def source_rows(lines, entry, number):
    """Check the flat numeric order loops in these deposits only."""
    rows = []
    keys = []
    for raw in lines:
        line = raw.strip()
        if line.startswith("_Order_param."):
            keys.append(line.split(".")[1])
        elif line == "stop_":
            keys = []
        elif keys and line:
            fields = line.split()
            if len(fields) != len(keys) or len(keys) != len(set(keys)):
                raise ValueError("Unsupported NMR-STAR order row")
            item = dict(zip(keys, fields, strict=True))
            if item["Entry_ID"] != entry:
                raise ValueError("Wrong BMRB entry")
            if (
                item["Entity_ID"],
                item["Order_parameter_list_ID"],
                item["Atom_ID"],
            ) == ("1", number, "N"):
                error = item["Order_param_val_fit_err"]
                rows.append(
                    [
                        int(item["Seq_ID"]),
                        item["Comp_ID"],
                        item["Order_param_val"],
                        "" if error in (".", "?") else error,
                    ]
                )
    if keys or not rows:
        raise ValueError("Missing or truncated order list")
    return sorted(rows)


def check_sources(directory, pred, result):
    records = {**result["targets"], "1UBQ": pred["design"]["calibration"]}
    audit = {}
    for code, (entry, number, *_) in data.SAMPLES.items():
        path = directory / f"bmr{entry}.str"
        with path.open() as f:
            rows = source_rows(f, entry, number)
        if rows != records[code]:
            raise ValueError("Mismatched order parameters in " + entry)
        audit[entry] = dict(sha256=mb.digest(path), rows=len(rows))
    return audit


def paired_table(pred, result):
    """Rebuild differences directly from each pair, independently of the scorer."""
    for family, (a, b) in data.FAMILIES.items():
        raw, liganded = [
            {
                i: (name, float(value), fit)
                for i, name, value, fit in result["targets"][k]
            }
            for k in (a, b)
        ]
        axis = pred["mapping"][a]["positions"]
        site = set(pred["mapping"][b]["site"])
        matched = [
            i
            for i in axis
            if i in raw
            and i in liganded
            and 0 <= raw[i][1] <= 1
            and 0 <= liganded[i][1] <= 1
        ]
        family_result = result["scores"]["families"][family]
        if matched != family_result["paired"]:
            raise ValueError("Inconsistent paired positions")
        for law, cell in pred["results"].items():
            order = cell["families"][family]["orders"]
            errors = {key: [] for key in scoring.METHODS}
            for i in matched:
                j = axis.index(i)
                f = raw[i][1]
                g = liganded[i][1]
                changes = dict(
                    zero=0.0,
                    geometry=order["B"][j] - order["A"][j],
                    packing=order["packing_heavy"][j] - order["packing_A"][j],
                    heavy=order["heavy"][j] - order["A"][j],
                    carbon=order["carbon"][j] - order["A"][j],
                    footprint=order["footprint"][j] - order["A"][j],
                    increment=order["heavy"][j] - order["B"][j],
                )
                for key, value in changes.items():
                    errors[key].append(abs(value - (g - f)))
                yield dict(
                    family=family,
                    law=law,
                    free_entry=data.SAMPLES[a][0],
                    bound_entry=data.SAMPLES[b][0],
                    sequence_position=i,
                    pdb_position=i - pred["mapping"][a]["offset"],
                    residue=raw[i][0],
                    direct=i in site,
                    free_order=f,
                    bound_order=g,
                    free_fit_error=raw[i][2],
                    bound_fit_error=liganded[i][2],
                    observed=g - f,
                    **changes,
                )
            stats = family_result["scores"][law]["all"]
            for key, values in errors.items():
                if abs(fmean(values) - stats["errors"][key]["mae"]) > 1e-12:
                    raise ValueError("Inconsistent mean absolute error")


def read(predictions, results):
    pred = json.loads(predictions.read_text())
    result = json.loads(results.read_text())
    scoring.verify_predictions(pred)
    scoring.verify_result(pred, mb.digest(predictions), result)
    return pred, result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sources", type=Path)
    args = parser.parse_args()
    pred, result = read(args.predictions, args.results)
    if args.sources:
        print(json.dumps(check_sources(args.sources, pred, result), indent=2))
    rows = list(paired_table(pred, result))
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
