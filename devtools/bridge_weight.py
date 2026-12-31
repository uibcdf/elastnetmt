"""Move equal fractions of distant ANM stiffness between or within domain classes."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm

from . import distant_springs as ds
from . import mbp_partner as mb

PRIOR = ds.PRIOR.with_name("2026-12-27-distant-springs.json")
MAIN = 0.01
SMALL = 0.00005
RELATIVE = 0.05
TOL = 1e-12
SIGNS = {"minus": -1, "plus": 1}


def references(case):
    """Retain the prior joint controls in their original order."""
    return [
        row
        for row in case["grid"]
        if row["control"] == "joint" and row["share"] == ds.PRIMARY
    ]


def read_prior():
    prior = json.loads(PRIOR.read_text())
    ds.verify(prior)
    return prior


def masses(weights, classes):
    """Columns hold the two class totals of each interval, including missing classes."""
    n = int(classes.max() // 2) + 1
    return np.bincount(classes, weights=weights, minlength=2 * n).reshape(n, 2)


def bounds(grouped):
    limits = grouped.min(axis=1)
    other, bridge = grouped[limits > 0].sum(axis=0)
    return dict(
        from_bridges=float(bridge),
        to_bridges=float(other),
        symmetric=float(limits.sum()),
        mixed=int(np.sum(limits > 0)),
    )


def plan(case, row):
    width = ds.WIDTHS[row["width_index"]]
    raw = np.asarray(case["fine_weights"])
    target = row["target"]
    w = raw.mean(axis=0) if target == "mean" else raw[ds.KERNELS.index(target)]
    ids = ds.group_ids(np.arange(w.size), "joint", width)
    return dict(
        width_index=row["width_index"],
        target=target,
        initial_share=float(w[1::2].sum()),
        **bounds(masses(w, ids)),
    )


def limits(prior):
    """Compute the feasible transfers with the archived histograms alone."""
    capacities = {
        code: [plan(case, row) for row in references(case)]
        for panel in prior["panels"].values()
        for code, case in panel["cases"].items()
    }
    return dict(intervals=prior["intervals"], capacities=capacities)


def split_halves(classes, inverse):
    """Label the shorter half of each class using the monotone inverse-square law."""
    counts = np.bincount(classes)
    order = np.lexsort((-inverse, classes))
    start = np.cumsum(counts) - counts
    ranks = np.empty_like(order)
    ranks[order] = np.arange(len(order))
    shorter = ranks - start[classes] < counts[classes] // 2
    return 2 * classes + shorter


def direction(weights, classes, allocation):
    """Redistribute one unit according to prescribed transfers for each class pair."""
    sums = masses(weights, classes)
    if allocation.shape != (len(sums),) or np.any(
        (sums.min(axis=1) == 0) & (allocation != 0)
    ):
        raise ValueError("Transfer requires both classes in each selected interval")
    i, side = np.divmod(classes, 2)
    return (2 * side - 1) * allocation[i] * (weights / sums[i, side])


def directions(weights, classes, inverse=None):
    """Build signed directions of unit total variation and their capacities."""
    capacity = masses(weights, classes).min(axis=1)
    limit = capacity.sum()
    if limit <= 0:
        raise ValueError("No mixed interval")
    allocation = capacity / limit
    bridge = direction(weights, classes, allocation)
    if inverse is None:
        return bridge, allocation, None, None
    halves = split_halves(classes, inverse)
    # A terminal interval may contain only the first of the two classes.
    room = masses(weights, halves).min(axis=1)
    space = np.bincount(np.arange(len(room)) // 2, weights=room)
    if np.any((allocation > 0) & (space == 0)):
        raise ValueError("No room for the matched distance control")
    i = np.arange(len(room)) // 2
    shares = np.divide(allocation, space, out=np.zeros_like(space), where=space > 0)
    radial = direction(weights, halves, room * shares[i])
    used = allocation > 0
    return bridge, allocation, radial, float(np.min(space[used] / allocation[used]))


def move(weights, classes, step, delta, allocation, *, radial=False):
    """Preserve support, every interval total and the prescribed moved weight."""
    changed = weights + step * delta
    if not np.all(np.isfinite(changed) & (changed > 0)):
        raise ValueError("Transfer would remove a contact")
    difference = masses(changed - weights, classes)
    expected = np.zeros_like(allocation) if radial else step * allocation
    np.testing.assert_allclose(difference[:, 1], expected, atol=TOL, rtol=0)
    np.testing.assert_allclose(difference[:, 0], -expected, atol=TOL, rtol=0)
    moved = masses(np.abs(changed - weights), classes).sum(axis=1) / 2
    np.testing.assert_allclose(moved, abs(step) * allocation, atol=TOL, rtol=0)
    return changed


def primary(design):
    return ds.WIDTHS[design["width_index"]] == 2 and design["target"] == "mean"


def steps(design):
    return dict(
        small=SMALL, main=MAIN, radial=MAIN, relative=RELATIVE * design["initial_share"]
    )


def measure_case(code, path, case, budget):
    meta = case["input"]
    anchors = meta["anchors"]
    rec, mobile, observed = ds.prepare(code, path, anchors)
    for k in ("positions", "names", "nodes", "near_edges", "reporters"):
        if observed[k] != meta[k]:
            raise ValueError("Changed molecular input")
    field = code + ".separations"
    np.testing.assert_allclose(
        ds.read_lengths(field, observed["separations"]),
        ds.read_lengths(field, meta["separations"]),
        rtol=0,
        atol=mb.ATOL,
    )
    increments = {key: entry.partners["S"] for key, entry in mobile.items()}
    near, far, bins, raw = ds.partition(rec, anchors)
    np.testing.assert_array_equal(np.bincount(bins), case["fine_counts"])
    np.testing.assert_allclose(
        ds.totals(raw, bins), case["fine_weights"], rtol=0, atol=TOL
    )
    bridge = bins % 2 == 1

    def evaluate(weights, base, intact=False):
        w = ds.make_matrix(near, far, weights, ds.PRIMARY, budget)
        row = dict(
            variation=ds.variation(np.stack([base, weights])),
            bridge_share=float(weights[bridge].sum()),
            states=ds.solve(rec, increments, w, budget),
        )
        if intact and mobile:
            row["intact"] = {
                label: ds.intact(other.source, w, rec.loads)
                for label, other in mobile.items()
            }
        return row

    series = []
    for ref in references(case):
        spec = plan(case, ref)
        main = primary(spec)
        width = ds.WIDTHS[spec["width_index"]]
        classes = ds.group_ids(bins, "joint", width)
        laws = {}
        for name, base in zip(
            ds.KERNELS, ds.match(raw, classes, spec["target"]), strict=True
        ):
            delta, allocation, radial, limit = directions(
                base, classes, raw[0] if main else None
            )
            if main and not limit > MAIN:
                raise ValueError("Matched control would remove contacts")
            if (
                not abs(bounds(masses(base, classes))["symmetric"] - spec["symmetric"])
                <= TOL
            ):
                raise ValueError("Capacity differs from the saved histogram")
            rows = {"zero": evaluate(base, base), "radial_limit": limit}
            for label, size in steps(spec).items():
                within = label == "radial"
                if (within and not main) or size >= spec["symmetric"]:
                    rows[label] = None
                    continue
                direction_vector = radial if within else delta
                rows[label] = {}
                for sign, factor in SIGNS.items():
                    changed = move(
                        base,
                        classes,
                        factor * size,
                        direction_vector,
                        allocation,
                        radial=within,
                    )
                    rows[label][sign] = evaluate(
                        changed, base, intact=main and label == "main"
                    )
            laws[name] = rows
        series.append(dict(design=spec, laws=laws))
    return series


def generate(paths):
    import ackredit

    prior = read_prior()
    sources = dict(zip(ds.SOURCES, paths, strict=True))
    results = {}
    with (
        ackredit.capture("Interdomain weights at fixed distance totals") as capture,
        enm.attribution(),
    ):
        for family, codes in ds.PAIRS.items():
            panel = prior["panels"][family]
            for code in codes:
                results[code] = measure_case(
                    code, sources[code], panel["cases"][code], panel["budget"]
                )
        ds.geometry.credit_sources()
        ds.ak.credit_sources()
    return dict(
        distant_sha256=mb.digest(PRIOR),
        distant_fraction=ds.PRIMARY,
        steps=dict(main=MAIN, small=SMALL, fraction_of_bridges=RELATIVE),
        results=results,
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )


def changes(
    data,
    family,
    name,
    *,
    label="main",
    reporter="domains",
    ligand="RS",
    width=2,
    target="mean",
):
    """Change in each X (%) and in each paired effect (points), preserving missing data."""

    def read(code, state):
        rows = next(
            row["laws"][name]
            for row in data["results"][code]
            if row["design"]["target"] == target
            and ds.WIDTHS[row["design"]["width_index"]] == width
        )

        def value(row):
            return row["states"][state]["variance"][reporter]

        if rows[label] is None:
            return None
        return np.array(
            [
                value(rows["zero"]),
                value(rows[label]["minus"]),
                value(rows[label]["plus"]),
            ]
        )

    free, bound = ds.PAIRS[family]
    x = {"A": read(free, "R"), "B": read(bound, "R"), "C": read(bound, ligand)}

    def contrast(left, right):
        if left is None or right is None:
            return None
        effect = ds.study.percent(left, right)
        return effect[1:] - effect[0]

    effects = {
        key: None if v is None else ds.study.percent(v[0], v[1:])
        for key, v in x.items()
    }
    effects["geometry"] = contrast(x["A"], x["B"])
    effects["ligand"] = contrast(x["B"], x["C"])
    return {
        key: None
        if pair is None
        else dict(
            minus=float(pair[0]),
            plus=float(pair[1]),
            half=float((pair[1] - pair[0]) / 2),
        )
        for key, pair in effects.items()
    }


def check_response(row, meta, reference, amount, signed, *, intact=False):
    if not (
        abs(row["variation"] - amount) <= TOL
        and abs(row["bridge_share"] - reference["bridge_share"] - signed) <= TOL
    ):
        raise ValueError("Changed moved weight or bridge fraction")
    ds.check_response(row, meta, intact, reference["states"] if amount == 0 else None)


def check_law(rows, spec, reference, meta):
    main = primary(spec)
    if (
        set(rows) != {"zero", "radial_limit", *steps(spec)}
        or (
            main
            and (
                rows["radial_limit"] is None
                or not MAIN < rows["radial_limit"] <= 0.5 + TOL
            )
        )
        or (not main and rows["radial_limit"] is not None)
    ):
        raise ValueError("Unexpected matched control capacity")
    zero = rows["zero"]
    check_response(zero, meta, reference, 0, 0)
    for label, amount in steps(spec).items():
        pair = rows[label]
        active = spec["symmetric"] > amount and (label != "radial" or main)
        if not active:
            if pair is not None:
                raise ValueError("Infeasible or unplanned transfer")
            continue
        if pair is None or set(pair) != set(SIGNS):
            raise ValueError("Missing signed transfer")
        for sign, factor in SIGNS.items():
            check_response(
                pair[sign],
                meta,
                reference,
                amount,
                0 if label == "radial" else amount * factor,
                intact=main and label == "main",
            )
        for name, state in zero["states"].items():
            for key, x in state["variance"].items():
                total = sum(q["states"][name]["variance"][key] for q in pair.values())
                if total + mb.ATOL < 2 * x:
                    raise ValueError("Compliance violates convexity")


def verify(data):
    """Recheck archived capacities, response signs, controls and zero references."""
    prior = read_prior()
    if (
        data["distant_sha256"] != mb.digest(PRIOR)
        or data["distant_fraction"] != ds.PRIMARY
        or data["steps"] != dict(main=MAIN, small=SMALL, fraction_of_bridges=RELATIVE)
        or set(data["results"]) != set(ds.SOURCES)
    ):
        raise ValueError("Unexpected sources or transfer settings")
    summary = {}
    for family, codes in ds.PAIRS.items():
        for code in codes:
            case = prior["panels"][family]["cases"][code]
            for item, ref in zip(data["results"][code], references(case), strict=True):
                spec = plan(case, ref)
                if item["design"] != spec or set(item["laws"]) != set(ds.KERNELS):
                    raise ValueError("Changed transfer design or capacity")
                for key, rows in item["laws"].items():
                    check_law(rows, spec, ref["responses"][key], case["input"])
        summary[family] = {
            k: {name: v["half"] for name, v in changes(data, family, k).items()}
            for k in ds.KERNELS
        }
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--limits", action="store_true")
    mode.add_argument(
        "--measure",
        nargs=4,
        metavar=("1OMP.pdb", "1ANF.pdb", "4AKE.cif", "1AKE.cif"),
        type=Path,
    )
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    if args.limits:
        result = limits(read_prior())
    else:
        result = (
            generate(args.measure)
            if args.measure
            else json.loads(args.check.read_text())
        )
        summary = verify(result)
        if args.check:
            result = summary
    print(json.dumps(result, indent=2, allow_nan=False))
