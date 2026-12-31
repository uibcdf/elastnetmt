"""Join frozen NH-R1 predictions to paired BMRB order parameters and audit the scores."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import amide_order as model
from . import amide_order_data as data
from . import mbp_partner as mb

METHODS = ("zero", "geometry", "packing", "heavy", "carbon", "footprint", "increment")
COVERAGE = 0.60
MARGIN = 0.01


def verify_predictions(pred):
    design = pred["design"]
    data.verify_samples(design["samples"])
    if (
        data.fingerprint(design) != model.DESIGN
        or pred["sources"] != data.SOURCES
        or pred["protocol_sha256"] != mb.digest(data.PROTOCOL)
        or pred["pbc"] is not False
        or pred["structure_index"] != 0
        or pred["n_modes"] != "all"
        or set(pred["results"]) != set(model.LAWS)
        or set(pred["mapping"]) != set(data.SOURCES)
    ):
        raise ValueError("Changed design or input")
    data.check_quantity(pred["length_scale"], "angstrom", "length_scale", 1.0)
    for name, expected in (("contact", 4.5), ("anm12", 12), ("anm14", 14)):
        data.check_quantity(pred["radii"][name], "angstrom", name, expected)
    for code, mapping in pred["mapping"].items():
        seq = design["samples"][code]["sequence"]
        offset = 2 if code in data.FAMILIES["hbp"] else 0
        n = len(seq) - offset
        positions = [j + 1 for j in range(offset + 1, len(seq) - 1) if seq[j] != "P"]
        ca = mapping["ca"]
        ligand = mapping["ligand"]
        site = mapping["site"]
        if (
            mapping["offset"] != offset
            or len(mapping["names"]) != n
            or mapping["positions"] != positions
            or len(ca) != n
            or ca != sorted(set(ca))
            or ligand != sorted(set(ligand))
            or set(ligand) & set(ca)
            or set(mapping["carbon"]) - set(ligand)
            or site != sorted(set(site))
            or set(site) - set(range(offset + 1, len(seq) + 1))
            or (len(ligand), len(mapping["carbon"]), len(site))
            != {"2DG3": (65, 51, 14), "3G7X": (8, 5, 10), "1HEW": (43, 24, 13)}.get(
                code, (0, 0, 0)
            )
        ):
            raise ValueError("Invalid structure map")
    ub = pred["mapping"]["1UBQ"]
    labels = model.observations(ub, design["calibration"])
    for result in pred["results"].values():
        scale = model.scale(result["calibration"], ub["positions"], labels)
        if result["scale"] != scale or set(result["families"]) != set(data.FAMILIES):
            raise ValueError("Changed calibration or missing family")
        for name, cell in result["families"].items():
            a, b = [pred["mapping"][code] for code in data.FAMILIES[name]]
            states = cell["states"]
            if a["names"] != b["names"] or set(states) != set(model.STATES):
                raise ValueError("Incomplete comparison")
            for state, row in states.items():
                if (
                    len(row["degree"]) != len(a["positions"])
                    or len(row["amplitude"]) != len(a["positions"])
                    or min(row["degree"]) <= 0
                    or row["edges"] <= 0
                ):
                    raise ValueError("Invalid state")
            if (
                states["footprint"]["degree"] != states["B"]["degree"]
                or states["footprint"]["edges"] != states["B"]["edges"]
                or states["footprint"]["reinforced"] <= 0
            ):
                raise ValueError("Incorrect local reinforcement")
            orders = model.predict(states, scale)
            if set(orders) != set(cell["orders"]):
                raise ValueError("Missing orders")
            for key, values in orders.items():
                np.testing.assert_allclose(
                    cell["orders"][key], values, atol=1e-12, rtol=0
                )
    verify_credits(pred, "prediction")


def verify_credits(archive, stage):
    attr = archive["attribution"]
    items = {item["id"] for item in attr["items"]}
    uses = attr["uses"]
    if items != {u["item_id"] for u in uses} or attr["context"] != archive["versions"]:
        raise ValueError("Changed attribution context")
    role = {u["item_id"]: u["roles"] for u in uses}
    for code, (entry, *_) in data.SAMPLES.items():
        key = "doi:10.13018/BMR" + entry
        expected = (stage == "prediction") == (code == "1UBQ")
        if expected != ("experimental_data" in role.get(key, [])):
            raise ValueError("Wrong experimental source for stage")
    if stage == "prediction":
        if sum("experimental_structures" in u["roles"] for u in uses) != 7 or not any(
            k.startswith("ref:allomt:partner_mechanics:") for k in items
        ):
            raise ValueError("Missing structure or footprint credit")
        for key, credit in [
            ("10.1021/ja027847a", "scientific_background"),
            ("10.1529/biophysj.105.071902", "scientific_background"),
            ("10.1021/ja00381a009", "scientific_criterion"),
            ("10.1016/S0006-3495(01)76033-X", "scientific_criterion"),
            ("10.1063/1.3013558", "scientific_criterion"),
        ]:
            if credit not in role.get("doi:" + key, []):
                raise ValueError("Missing method credit")


def contrasts(orders):
    x = {k: np.asarray(v) for k, v in orders.items()}
    return dict(
        zero=np.zeros_like(x["A"]),
        geometry=x["B"] - x["A"],
        packing=x["packing_heavy"] - x["packing_A"],
        heavy=x["heavy"] - x["A"],
        carbon=x["carbon"] - x["A"],
        footprint=x["footprint"] - x["A"],
        increment=x["heavy"] - x["B"],
    )


def metrics(obs, predictions, mask):
    if not np.any(mask):
        return {"n": 0}
    y = obs[mask]
    errors = {}
    for key in METHODS:
        delta = predictions[key][mask]
        err = delta - y
        errors[key] = dict(
            mae=float(np.abs(err).mean()),
            rms=float(np.sqrt(np.mean(err**2))),
            bias=float(err.mean()),
            mean=float(delta.mean()),
        )
    return dict(
        n=len(y),
        positive=int((y > 0).sum()),
        negative=int((y < 0).sum()),
        mean=float(y.mean()),
        errors=errors,
        gain=errors["geometry"]["mae"] - errors["heavy"]["mae"],
    )


def paired(pred, targets, family):
    """One mask per protein, shared by every representation and both cutoffs."""
    a, b = data.FAMILIES[family]
    mapping = pred["mapping"]
    left, right = [model.observations(mapping[k], targets[k]) for k in (a, b)]
    missing = {
        "absent_free": [],
        "absent_bound": [],
        "invalid_free": [],
        "invalid_bound": [],
    }
    positions = mapping[a]["positions"]
    selected, y, strict = [], [], []
    for i, pos in enumerate(positions):
        for label, table in (("free", left), ("bound", right)):
            if pos not in table:
                missing["absent_" + label].append(pos)
            elif table[pos][0] is None:
                missing["invalid_" + label].append(pos)
        if any(pos not in table or table[pos][0] is None for table in (left, right)):
            continue
        f, ef = left[pos]
        g, eg = right[pos]
        selected.append(i)
        y.append(g - f)
        strict.append(bool(ef and eg and abs(g - f) > 2 * np.hypot(ef, eg)))
    selected = np.asarray(selected, dtype=int)
    matched = np.asarray(positions)[selected]
    site = np.isin(matched, mapping[b]["site"])
    masks = {
        "all": np.ones(len(y), dtype=bool),
        "direct": site,
        "outside": ~site,
        "above_fit_errors": np.asarray(strict, dtype=bool),
    }
    scores = {}
    for law, cell in pred["results"].items():
        values = contrasts(cell["families"][family]["orders"])
        estimates = {key: v[selected] for key, v in values.items()}
        scores[law] = {
            key: metrics(np.asarray(y), estimates, mask) for key, mask in masks.items()
        }
    return dict(
        eligible=len(positions),
        paired=matched.tolist(),
        coverage=len(y) / len(positions),
        missing=missing,
        above_fit_errors=matched[masks["above_fit_errors"]].tolist(),
        scores=scores,
    )


def aggregate(families, law):
    if any(families[f]["coverage"] < COVERAGE for f in data.PRIMARY):
        return {"unavailable": "insufficient paired coverage"}
    cells = [families[f]["scores"][law]["all"] for f in data.PRIMARY]
    mae = {k: float(np.mean([c["errors"][k]["mae"] for c in cells])) for k in METHODS}
    return dict(
        mae=mae,
        gain=mae["geometry"] - mae["heavy"],
        passes_pilot_rule=all(
            c["gain"] >= MARGIN
            and all(
                c["errors"]["heavy"]["mae"] <= c["errors"][k]["mae"]
                for k in ("zero", "packing")
            )
            for c in cells
        ),
    )


def evaluate(pred, targets):
    if data.fingerprint(targets) != pred["design"]["target_sha256"]:
        raise ValueError("Changed experimental panel")
    families = {k: paired(pred, targets, k) for k in data.FAMILIES}
    return dict(
        families=families, primary={law: aggregate(families, law) for law in model.LAWS}
    )


def score(pred, digest, targets):
    import ackredit

    versions = dict(numpy=np.__version__, ackredit=ackredit.__version__)
    with ackredit.capture("NH-R1 evaluation", context=versions) as cap:
        scores = evaluate(pred, targets)
        data.credit("evaluation")
    return dict(
        prediction_sha256=digest,
        targets=targets,
        scores=scores,
        versions=versions,
        attribution=cap.attribution.to_dict(),
    )


def verify_result(pred, digest, result):
    if result["prediction_sha256"] != digest:
        raise ValueError("Changed prediction digest")
    verify_credits(result, "evaluation")
    if result["scores"] != evaluate(pred, result["targets"]):
        raise ValueError("Changed evaluation")


def bibliography(pred, result):
    import ackredit

    return ackredit.compose_attributions(
        [ackredit.Attribution.from_dict(x["attribution"]) for x in (pred, result)],
        name="NH-R1",
    ).report(format="bibtex")


def summarize(scores):
    return {
        law: dict(
            primary=scores["primary"][law],
            families={
                f: dict(
                    n=row["scores"][law]["all"]["n"],
                    coverage=row["coverage"],
                    gain=row["scores"][law]["all"].get("gain"),
                    mae={
                        k: v["mae"]
                        for k, v in row["scores"][law]["all"].get("errors", {}).items()
                    },
                )
                for f, row in scores["families"].items()
            },
        )
        for law in model.LAWS
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--score", type=Path)
    modes.add_argument("--check", type=Path)
    modes.add_argument("--bibliography", type=Path)
    parser.add_argument("--expected-sha256")
    args = parser.parse_args()
    digest = mb.digest(args.predictions)
    if args.score and digest != args.expected_sha256:
        parser.error("Provide the frozen prediction digest before scoring")
    pred = json.loads(args.predictions.read_text())
    verify_predictions(pred)
    if args.score:
        result = score(pred, digest, json.loads(args.score.read_text()))
    else:
        result = json.loads((args.check or args.bibliography).read_text())
    verify_result(pred, digest, result)
    if args.bibliography:
        print(bibliography(pred, result))
    else:
        print(
            json.dumps(
                result if args.score else summarize(result["scores"]),
                indent=2,
                allow_nan=False,
            )
        )
