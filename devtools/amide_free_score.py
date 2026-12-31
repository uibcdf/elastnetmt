"""Score NH-R3 after checking the pre-observation manifest, or replay it offline."""

import argparse
import csv
import json
import sys
from pathlib import Path
from statistics import fmean

import numpy as np
import scipy

from . import amide_free as model
from . import amide_order as nh
from . import amide_order_audit as audit
from . import amide_order_data as data
from . import amide_repeatability_score as repeat
from . import mbp_partner as mb

FREEZE = model.BASE.with_name(model.BASE.name + "-freeze.sha256")
PRED = model.BASE.with_name(model.BASE.name + "-predictions.json")
RESULT = model.BASE.with_name(model.BASE.name + "-results.json")
METHODS = ("constant", "packing", "anm", "half_packing", "half_anm")
MAE_MARGIN, RANK_MARGIN = 0.010, 0.05


def verify_credits(archive, stage):
    attr = archive["attribution"]
    items = {i["id"]: i for i in attr["items"]}
    uses = attr["uses"]
    if (
        len(items) != len(attr["items"])
        or set(items) != {u["item_id"] for u in uses}
        or attr["context"] != archive["versions"]
    ):
        raise ValueError("Incomplete attribution")
    for ref, role, context in model.credits(stage):
        key = "doi:" + ref["doi"]
        if any(items.get(key, {}).get(k) != v for k, v in ref.items()) or not any(
            u["item_id"] == key and role in u["roles"] and u["context"] == context
            for u in uses
        ):
            raise ValueError("Missing source " + key)
    if stage == "prediction":
        if any(
            "doi:10.13018/BMR" + c["entry"] in items for c in model.panel().values()
        ):
            raise ValueError("Evaluation data in prediction capture")
        if (
            not {
                "doi:10.1016/S0006-3495(01)76033-X",
                "software:molsysmt:" + archive["versions"]["molsysmt"],
            }
            <= items.keys()
        ):
            raise ValueError("Missing ANM or MolSysMT attribution")


def verify(pred):
    cases = model.panel()
    if (
        pred["inputs"]
        != {p.name: mb.digest(p) for p in (model.PANEL, model.DONOR, model.PROTOCOL)}
        or pred["primary"] != list(model.PRIMARY)
        or pred["sensitivity"] != list(model.SENSITIVITY)
        or pred["scales"] != model.calibration()
        or pred["pbc"] is not False
        or pred["n_modes"] != "all"
        or pred["chain"] != "A"
        or pred["predictions"].keys() != cases.keys()
    ):
        raise ValueError("Changed design or calibration")
    verify_credits(pred, "prediction")
    for law, radius in (("anm12", 12), ("anm14", 14)):
        data.check_quantity(pred["cutoffs"][law], "angstrom", law, radius)
    for code, case in cases.items():
        entry = pred["predictions"][code]
        mapping, rows = entry["mapping"], entry["structures"]
        n = case["end"] - case["begin"] + 1
        expected = [
            j
            for j in range(case["begin"] + 1, case["end"])
            if case["sequence"][j - 1] != "P"
        ]
        if (
            mapping["positions"] != expected
            or mapping["offset"] != case["begin"] - 1
            or len(mapping["ca"]) != n
            or sorted(set(mapping["ca"])) != mapping["ca"]
            or len(mapping["names"]) != n
            or mapping["ligand"]
            or mapping["carbon"]
            or mapping["site"]
            or [r["structure_index"] for r in rows] != list(range(case["n_structures"]))
        ):
            raise ValueError("Incompatible site map or structure order")
        for row in rows:
            if set(row["models"]) != set(nh.LAWS):
                raise ValueError("Missing cutoff")
            for law, raw in row["models"].items():
                calculated = model.orders(raw, pred["scales"][law])
                if (
                    len(raw["degree"]) != len(expected)
                    or max(raw["degree"]) >= n
                    or not 0 < raw["edges"] <= n * (n - 1) // 2
                ):
                    raise ValueError("Invalid contact count")
                if raw["orders"].keys() != calculated.keys():
                    raise ValueError("Missing prediction")
                for name, values in calculated.items():
                    np.testing.assert_allclose(
                        raw["orders"][name], values, rtol=0, atol=1e-14, equal_nan=False
                    )


def read_frozen(path):
    """Require an intact prediction and analysis design before accessing any labels."""
    required = [
        PRED,
        model.PROTOCOL,
        model.PANEL,
        Path(model.__file__),
        Path(__file__),
        model.DONOR,
    ]
    root = model.DONOR.parents[2]
    entries = [line.split("  ", 1) for line in FREEZE.read_text().splitlines()]
    keys = [str(p.relative_to(root)) for p in required]
    if [name for _, name in entries] != keys:
        raise ValueError("Wrong freeze manifest")
    for (digest, _), source in zip(entries, [path, *required[1:]], strict=True):
        if mb.digest(source) != digest:
            raise ValueError("Changed frozen file " + source.name)
    pred = json.loads(path.read_text())
    verify(pred)
    return pred, entries[0][0]


def verify_metadata(tables, cases):
    """Match the sample and the structure link before loading relaxation data."""
    by_entry = {c["entry"]: code for code, c in cases.items()}

    def records(name):
        with (tables / (name + ".csv")).open(newline="") as file:
            for row in csv.DictReader(file):
                if (code := by_entry.get(row["Entry_ID"])) is not None:
                    yield code, row

    sequences = [
        (code, "".join(row["Polymer_seq_one_letter_code"].split()))
        for code, row in records("Entity")
        if row["ID"] == "1"
    ]
    conditions = [
        (code, row["Sample_condition_list_ID"])
        for code, row in records("Order_parameter_list")
        if row["ID"] == "1"
    ]
    links = {
        code
        for code, row in records("Related_entries")
        if row["Database_name"].upper() == "PDB"
        and row["Database_accession_code"].upper() == code
    }
    settings = [
        (code, row["Type"], float(row["Val"]), row["Val_units"])
        for code, row in records("Sample_condition_variable")
        if row["Sample_condition_list_ID"] == cases[code]["conditions"]
        and row["Type"] in ("pH", "temperature")
    ]
    expected = [
        (code, k, c[field], unit)
        for code, c in cases.items()
        for k, field, unit in (
            ("temperature", "temperature_K", "K"),
            ("pH", "pH", "pH"),
        )
    ]
    if (
        sorted(sequences) != sorted((code, c["sequence"]) for code, c in cases.items())
        or sorted(conditions)
        != sorted((code, c["conditions"]) for code, c in cases.items())
        or links != cases.keys()
        or sorted(settings) != sorted(expected)
    ):
        raise ValueError("Changed construct, deposit link or sample conditions")


def read_sources(star, tables):
    """Require agreement between the original order loops and the relational export."""
    cases = model.panel()
    verify_metadata(tables, cases)
    by_entry = {c["entry"]: k for k, c in cases.items()}
    raw = {k: [] for k in cases}
    with (tables / "Order_param.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            code = by_entry.get(row["Entry_ID"])
            if code is None or (
                row["Order_parameter_list_ID"],
                row["Entity_ID"],
                row["Atom_ID"],
            ) != ("1", "1", "N"):
                continue
            if (
                row["Seq_ID"] != row["Comp_index_ID"]
                or row["Atom_isotope_number"] != "15"
                or row["Atom_type"] != "N"
            ):
                raise ValueError("Mismatched atom identity")
            raw[code].append(
                [
                    int(row["Seq_ID"]),
                    row["Comp_ID"],
                    row["Order_param_val"],
                    row["Order_param_val_fit_err"],
                ]
            )
    for k, c in cases.items():
        path = star / ("bmr" + c["entry"] + ".str")
        if mb.digest(path) != c["star"]:
            raise ValueError("Changed deposit " + k)
        raw[k].sort()
        with path.open() as stream:
            deposited = audit.source_rows(stream, c["entry"], "1")
        if raw[k] != deposited or len(deposited) != c["n_rows"]:
            raise ValueError("Order rows disagree for " + k)
    return raw


def mask(mapping, rows):
    labels = nh.observations(mapping, rows)
    axis = mapping["positions"]
    valid = [i for i in axis if i in labels and labels[i][0] is not None]
    return dict(
        eligible=len(axis),
        selected=valid,
        coverage=len(valid) / len(axis),
        absent=[i for i in axis if i not in labels],
        invalid=[i for i in axis if i in labels and labels[i][0] is None],
        ineligible=sorted(set(labels) - set(axis)),
        observed=[labels[i][0] for i in valid],
        fit_errors=[labels[i][1] for i in valid],
    )


def values(entry, law, selected, m):
    """Return predictions on the structure × site axes with one shared mask."""
    columns = {k: i for i, k in enumerate(entry["mapping"]["positions"])}
    take = [columns[k] for k in selected]
    structures = entry["structures"]
    estimates = {"constant": np.full((len(structures), len(take)), m)}
    for method in ("packing", "anm"):
        x = np.asarray([s["models"][law]["orders"][method] for s in structures])[
            :, take
        ]
        estimates[method] = x
        estimates["half_" + method] = (x + m) / 2
    return estimates


def mean_or_missing(items):
    return None if not items or None in items else fmean(items)


def span(items):
    return None if None in items else [min(items), max(items)]


def metrics(x, y):
    profile = repeat.free_profile(x, y)
    return {k: profile[k] for k in ("mae", "bias", "spearman", "iqr")}


def contrast(averages):
    a = averages["anm"]
    p = averages["packing"]
    return dict(
        mae=p["mae"] - a["mae"],
        constant=averages["constant"]["mae"] - a["mae"],
        rank=None
        if None in (a["spearman"], p["spearman"])
        else a["spearman"] - p["spearman"],
    )


def summarize(estimates, y):
    if len(y) == 0:
        return {"n": 0}
    profiles = {}
    for key, x in estimates.items():
        per_structure = [metrics(row, y) for row in x]
        means = {
            field: mean_or_missing([p[field] for p in per_structure])
            for field in per_structure[0]
        }
        profiles[key] = dict(
            per_structure=per_structure,
            average=means,
            span={
                field: span([p[field] for p in per_structure])
                for field in ("mae", "spearman")
            },
            mean_site_range=float(np.ptp(x, axis=0).mean()),
            ensemble_prediction=metrics(x.mean(axis=0), y),
        )
    return dict(
        n=len(y),
        measured_iqr=float(np.ptp(np.quantile(y, [0.25, 0.75]))),
        profiles=profiles,
        gain=contrast({k: v["average"] for k, v in profiles.items()}),
    )


def aggregate(families, law, region):
    """Each family has equal weight regardless of site and structure counts."""
    cases = {k: families[k][law][region] for k in model.PRIMARY}
    if any(
        c["n"] < 30 or families[k]["mask"]["coverage"] < 0.60 for k, c in cases.items()
    ):
        return {"unavailable": "insufficient coverage"}

    def average(exclude=None):
        return {
            field: mean_or_missing(
                [r["gain"][field] for k, r in cases.items() if k != exclude]
            )
            for field in ("mae", "constant", "rank")
        }

    gain = average()
    omissions = {code: average(code) for code in cases}
    results = [gain, *omissions.values()]
    return dict(
        gain=gain,
        omit=omissions,
        average={
            method: {
                field: mean_or_missing(
                    [r["profiles"][method]["average"][field] for r in cases.values()]
                )
                for field in ("mae", "spearman", "bias", "iqr")
            }
            for method in METHODS
        },
        mae_followup=all(x["mae"] >= MAE_MARGIN and x["constant"] > 0 for x in results),
        rank_followup=None
        if gain["rank"] is None
        else all(x["rank"] >= RANK_MARGIN for x in results),
    )


def evaluate(pred, targets):
    cases = model.panel()
    if targets.keys() != cases.keys():
        raise ValueError("Incomplete evaluation panel")
    families = {}
    for code, case in cases.items():
        entry = pred["predictions"][code]
        if len(targets[code]) != case["n_rows"]:
            raise ValueError("Changed number of order records")
        sites = mask(entry["mapping"], targets[code])
        y = np.asarray(sites["observed"])
        axis = np.asarray(sites["selected"])
        interior = (axis >= case["begin"] + 5) & (axis <= case["end"] - 5)
        row = {"mask": sites}
        for law, scale in pred["scales"].items():
            x = values(entry, law, sites["selected"], scale["median_order"])
            row[law] = dict(
                all=summarize(x, y),
                interior=summarize(
                    {k: v[:, interior] for k, v in x.items()}, y[interior]
                ),
            )
        families[code] = row
    primary = {
        law: {
            region: aggregate(families, law, region) for region in ("all", "interior")
        }
        for law in nh.LAWS
    }
    return dict(primary=primary, families=families)


def score(pred, digest, star, tables):
    import ackredit

    versions = dict(
        numpy=np.__version__, scipy=scipy.__version__, ackredit=ackredit.__version__
    )
    with ackredit.capture("NH-R3 evaluation", context=versions) as cap:
        targets = read_sources(star, tables)
        scores = evaluate(pred, targets)
        model.register("evaluation")
    return dict(
        prediction_sha256=digest,
        targets=targets,
        scores=scores,
        versions=versions,
        attribution=cap.attribution.to_dict(),
    )


def verify_result(pred, digest, result):
    if digest != result["prediction_sha256"]:
        raise ValueError("Changed prediction digest")
    verify_credits(result, "evaluation")
    if result["scores"] != evaluate(pred, result["targets"]):
        raise ValueError("Inconsistent free-protein scores")


def bibliography(pred, result):
    import ackredit

    return ackredit.compose_attributions(
        [ackredit.Attribution.from_dict(x["attribution"]) for x in (pred, result)],
        name="NH-R3",
    ).report(format="bibtex")


def table(pred, result):
    for code, entry in pred["predictions"].items():
        mapping = entry["mapping"]
        sites = result["scores"]["families"][code]["mask"]
        for law, scale in pred["scales"].items():
            x = values(entry, law, sites["selected"], scale["median_order"])
            means = {k: v.mean(axis=0) for k, v in x.items()}
            for i, pos in enumerate(sites["selected"]):
                yield dict(
                    pdb=code,
                    law=law,
                    position=pos,
                    residue=mapping["names"][pos - 1 - mapping["offset"]],
                    observed=sites["observed"][i],
                    fit_error=sites["fit_errors"][i],
                    **{k: means[k][i] for k in METHODS},
                    anm_min=x["anm"][:, i].min(),
                    anm_max=x["anm"][:, i].max(),
                    packing_min=x["packing"][:, i].min(),
                    packing_max=x["packing"][:, i].max(),
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--score", nargs=2, type=Path, metavar=("STAR", "TABLES"))
    mode.add_argument("--table", action="store_true")
    mode.add_argument("--bibliography", action="store_true")
    parser.add_argument("--predictions", type=Path, default=PRED)
    parser.add_argument("--results", type=Path, default=RESULT)
    args = parser.parse_args()
    pred, digest = read_frozen(args.predictions)
    if args.score:
        result = score(pred, digest, *args.score)
        verify_result(pred, digest, result)
        print(json.dumps(result, indent=2, allow_nan=False))
        return
    result = json.loads(args.results.read_text())
    verify_result(pred, digest, result)
    if args.bibliography:
        print(bibliography(pred, result))
    elif args.table:
        rows = list(table(pred, result))
        writer = csv.DictWriter(
            sys.stdout, fieldnames=list(rows[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    else:
        print(json.dumps(result["scores"]["primary"], indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
