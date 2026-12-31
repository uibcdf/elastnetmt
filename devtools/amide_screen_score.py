"""Replay NH-R8 at a fixed inspection budget against the sealed NH-R7 gaps."""

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
from statistics import fmean

import numpy as np

from . import amide_direction as direction
from . import amide_direction_score as earlier
from . import amide_free as free
from . import amide_modal_score as prior
from . import amide_modal_study as modal
from . import amide_order_data as data
from . import amide_screen as screen
from . import amide_screen_study as study
from . import mbp_partner as mb


def verify_credits(pred):
    attr = pred["attribution"]
    items = {v["id"]: v for v in attr["items"]}
    uses = attr["uses"]
    anm = "doi:10.1016/S0006-3495(01)76033-X"
    software = "software:molsysmt:" + pred["versions"]["molsysmt"]
    expected = {anm, software, *("doi:" + ref["doi"] for ref, _, _ in study.credits())}
    if (
        attr["context"] != pred["versions"]
        or len(items) != len(attr["items"])
        or items.keys() != expected
        or {u["item_id"] for u in uses} != expected
        or not {"solve", "sample_modes"}
        <= {
            u["used_by"]
            for u in uses
            if u["item_id"] == anm and u["roles"] == ["scientific_criterion"]
        }
        or not any(
            u["item_id"] == software and u["roles"] == ["executed_software"]
            for u in uses
        )
    ):
        raise ValueError("Invalid NH-R8 attribution")
    for ref, role, context in study.credits():
        key = "doi:" + ref["doi"]
        if any(items[key].get(k) != v for k, v in ref.items()) or not any(
            u["item_id"] == key and u["roles"] == [role] and u["context"] == context
            for u in uses
        ):
            raise ValueError("Changed source " + key)


def bibliography(pred):
    import ackredit

    verify_credits(pred)
    return ackredit.Attribution.from_dict(pred["attribution"]).report(format="bibtex")


def read(path=study.PRED):
    """Check the frozen decisions and their implementation before opening the labels."""
    required = (
        study.PRED,
        study.PROTOCOL,
        Path(screen.__file__),
        Path(study.__file__),
        free.PANEL,
        modal.BASE.with_suffix(".sha256"),
        modal.ARCHIVE,
    )
    root = study.BASE.parents[2]
    entries = [line.split("  ", 1) for line in study.FREEZE.read_text().splitlines()]
    if [name for _, name in entries] != [str(p.relative_to(root)) for p in required]:
        raise ValueError("Changed NH-R8 freeze manifest")
    for (digest, _), p in zip(entries, (path, *required[1:]), strict=True):
        if mb.digest(p) != digest:
            raise ValueError("Changed frozen input " + p.name)
    pred = json.loads(gzip.decompress(path.read_bytes()))
    if (
        pred["inputs"] != study.inputs()
        or pred["panel"].keys() != free.panel().keys()
        or pred["budget"] != screen.BUDGET
        or pred["missed_cost"] != screen.MISSED_COST
        or pred["signs"] != list(modal.SIGNS)
        or pred["designs"] != list(modal.DESIGNS)
    ):
        raise ValueError("Changed NH-R8 settings")
    data.check_quantity(
        pred["threshold"], "degree", "screen.threshold", screen.THRESHOLD
    )
    np.testing.assert_allclose(
        prior.angstrom("screen", pred, "grid"), modal.GRID, atol=1e-12, rtol=0
    )
    turn = 60 - np.degrees(np.arctan(np.sqrt(3) / 2))
    gaps = earlier.degrees("screen.synthetic", pred["controls"], "gap")
    np.testing.assert_allclose(gaps[:3], [0, turn, 0], atol=direction.ATOL, rtol=0)
    verify_credits(pred)
    return pred


def align(code, predicted, old, mapping):
    """Check lengths and order. Return angles on the frozen decision axes."""
    structures = old["structures"]
    indices = list(range(free.panel()[code]["n_structures"]))
    if (
        predicted["structure_indices"] != indices
        or [x["structure_index"] for x in structures] != indices
        or predicted["positions"] != mapping["positions"]
        or old["positions"] != mapping["positions"]
        or set(predicted["flags"]) != set(screen.RULES)
    ):
        raise ValueError("Changed NH-R8 panel axes")
    np.testing.assert_allclose(
        predicted["eigenvalues"],
        [x["eigenvalues"] for x in structures],
        rtol=1e-8,
        atol=1e-10,
    )
    gap = []
    for key in ("rms", "peak"):
        observed = prior.angstrom("screen." + code, predicted, key)
        archived = np.stack(
            [
                prior.angstrom(f"modal.{code}.{i}", x, key)
                for i, x in enumerate(structures)
            ]
        )
        np.testing.assert_allclose(
            observed, archived.swapaxes(1, 2), atol=study.ir.ATOL, rtol=0
        )
    for i, entry in enumerate(structures):
        gap.append(earlier.degrees(f"modal.{code}.{i}", entry, "gap"))
    g = np.stack(gap).swapaxes(1, 2)
    if g.shape != (len(indices), 2, 3, 5, 2, len(old["positions"])) or not np.all(
        (g >= 0) & (g <= 180)
    ):
        raise ValueError("Invalid NH-R7 gap array")
    return g


def metrics(events, weights, positions):
    """Expected classification counts at a tied cutoff. The last axis is site."""
    n = events.size
    if not n or events.shape != weights.shape or events.shape[-1] != len(positions):
        raise ValueError("Empty or misaligned stratum")
    hits = int(events.sum())
    inspections = float(weights.sum())
    recovered = float(weights[events].sum())
    misses = float((1 - weights[events]).sum())
    possible = (events & (weights < 1)).reshape(-1, len(positions)).any(axis=0)
    return dict(
        opportunities=n,
        events=hits,
        inspections=inspections,
        misses=misses,
        inspection_fraction=inspections / n,
        recall=recovered / hits if hits else None,
        false_positive_rate=float(weights[~events].sum()) / (n - hits)
        if hits < n
        else None,
        cost_per_1000=1000 * (inspections + screen.MISSED_COST * misses) / n,
        no_review_per_1000=1000 * screen.MISSED_COST * hits / n,
        possible_missed_positions=" ".join(map(str, positions[possible])),
    )


def rows(code, predicted, old, mapping):
    gap = align(code, predicted, old, mapping)
    positions = np.asarray(mapping["positions"])
    sites = positions - mapping["offset"] - 1
    terminal = (sites < 5) | (sites >= len(mapping["ca"]) - 5)
    regions = {
        "all": np.ones_like(terminal),
        "terminal": terminal,
        "internal": ~terminal,
    }
    groups = {"all": slice(None)}
    if code == "2LZJ":
        groups.update({8: slice(8, 9), 15: slice(15, 16)})
    for rule in screen.RULES:
        flags = np.asarray(predicted["flags"][rule])
        if flags.shape != gap.shape:
            raise ValueError("Changed NH-R8 decision axes")
        for j, design in enumerate(modal.DESIGNS):
            events = gap[:, j] >= screen.THRESHOLD
            weights = np.stack([screen.probabilities(f) for f in flags[:, j]])
            np.testing.assert_allclose(
                weights.mean(axis=(1, 2, 3, 4)), screen.BUDGET, atol=1e-12, rtol=0
            )
            for index, subset in groups.items():
                for sign, side in (("both", slice(None)), (-1, 0), (1, 1)):
                    for name, mask in regions.items():
                        yield dict(
                            code=code,
                            role="primary" if code in free.PRIMARY else "sensitivity",
                            structure_index=index,
                            design=design,
                            rule=rule,
                            sign=sign,
                            region=name,
                            **metrics(
                                events[subset, ..., side, :][..., mask],
                                weights[subset, ..., side, :][..., mask],
                                positions[mask],
                            ),
                        )


def summary(table):
    """Equal weight per complete protein, no extra weight for the two FCCH slices."""
    complete = {
        (r["design"], r["rule"], r["code"]): r
        for r in table
        if r["role"] == "primary"
        and r["structure_index"] == "all"
        and r["sign"] == "both"
        and r["region"] == "all"
    }
    out = {}
    for design in modal.DESIGNS:
        means = {}
        for rule in screen.RULES:
            group = [complete[design, rule, c] for c in free.PRIMARY]
            means[rule] = {}
            for k in (
                "recall",
                "false_positive_rate",
                "cost_per_1000",
                "no_review_per_1000",
            ):
                values = [r[k] for r in group]
                means[rule][k] = None if None in values else fmean(values)
        differences = {}
        for code in free.PRIMARY:
            s = complete[design, "strain", code]["recall"]
            n = complete[design, "node", code]["recall"]
            differences[code] = None if None in (s, n) else s - n

        def contrast(exclude):
            values = [v for c, v in differences.items() if c != exclude]
            return None if None in values else fmean(values)

        out[design] = dict(
            means=means,
            strain_minus_node=contrast(None),
            paired=differences,
            omit={code: contrast(code) for code in free.PRIMARY},
        )
    return out


def summarize(pred):
    archived = prior.read()
    prior.validate(archived)
    if archived["versions"] != pred["versions"]:
        raise ValueError("Changed sampler versions")
    maps = direction.mappings()
    table = [
        r
        for code in free.panel()
        for r in rows(code, pred["panel"][code], archived["panel"][code], maps[code])
    ]
    return table, summary(table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--table", action="store_true")
    output.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    frozen = read()
    if args.bibtex:
        print(bibliography(frozen).strip())
    else:
        table, results = summarize(frozen)
        if args.table:
            writer = csv.DictWriter(
                sys.stdout, fieldnames=list(table[0]), lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(table)
        else:
            print(json.dumps(results, indent=2, allow_nan=False))
