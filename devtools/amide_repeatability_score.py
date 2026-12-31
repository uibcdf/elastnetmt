"""Replay the NH-R2 comparisons on the frozen NH-R1 experimental positions."""

import argparse
import csv
import json
from itertools import product
from pathlib import Path
from statistics import correlation

import numpy as np
from pyunitwizard.record import QuantityRecord
from scipy.stats import rankdata

from elastnetmt import pyunitwizard as puw

from . import amide_order as nh
from . import amide_order_audit as audit
from . import amide_order_data as data
from . import amide_repeatability as repeat
from . import mbp_partner as mb


def amplitudes(row, window):
    return np.asarray(row["angular"])[list(repeat.WINDOWS[window])].sum(axis=0)


def rmsd_value(item, axis):
    q = QuantityRecord.from_dict(item).to_quantity(
        field="amide." + axis + "_rmsd", unit="angstrom", dimensionality={"[L]": 1}
    )
    x = float(puw.get_value(q, to_unit="angstrom"))
    if not np.isfinite(x) or x < 0:
        raise ValueError("Invalid displacement")
    return x


def verify_credits(archive):
    attr = archive["attribution"]
    used = {}
    structures = {}
    for use in attr["uses"]:
        used.setdefault(use["item_id"], set()).update(use["roles"])
        if "experimental_structures" in use["roles"]:
            structures[use["context"]["pdb"]] = use["item_id"]
    if attr["context"] != archive["versions"] or set(used) != {
        i["id"] for i in attr["items"]
    }:
        raise ValueError("Wrong attribution context")
    if set(structures) != set(repeat.SOURCES):
        raise ValueError("Missing structure credit")
    for name, ref in json.loads(repeat.ARTICLES.read_text()).items():
        key = "doi:" + ref["doi"]
        role = "scientific_background" if name == "temiz" else "experimental_structures"
        if role not in used.get(key, []):
            raise ValueError("Missing comparison source")
        if name != "temiz" and structures[name] != key:
            raise ValueError("Misassigned structure reference")
        item = next(r for r in attr["items"] if r["id"] == key)
        if any(item[k] != v for k, v in ref.items()):
            raise ValueError("Changed source metadata")
    for entry, *_ in data.SAMPLES.values():
        if "experimental_data" not in used.get("doi:10.13018/BMR" + entry, []):
            raise ValueError("Missing BMRB reference")
    for doi in ["10.1021/ja027847a", "10.1529/biophysj.105.071902"]:
        if "scientific_background" not in used.get("doi:" + doi, []):
            raise ValueError("Missing reference for a model adaptation")
    for doi in [
        "10.1063/1.3013558",
        "10.1016/S0006-3495(01)76033-X",
        "10.1021/ja00381a009",
    ]:
        if "scientific_criterion" not in used.get("doi:" + doi, []):
            raise ValueError("Missing method credit")


def verify(archive, pred):
    if (
        archive["sources"] != repeat.SOURCES
        or archive["previous"]
        != {p.name: mb.digest(p) for p in (repeat.PRED, repeat.RESULT)}
        or archive["structure_index"] != 0
        or archive["pbc"] is not False
        or archive["radii"] != pred["radii"]
        or archive["length_scale"] != pred["length_scale"]
        or set(archive["results"]) != set(nh.LAWS)
        or set(archive["mapping"]) != set(repeat.CASES)
        or set(archive["rmsd"]) != set(repeat.COMPARISONS)
    ):
        raise ValueError("Changed repeat design")
    verify_credits(archive)
    for name, (a, b) in repeat.COMPARISONS.items():
        expected = {"ca", "ligand"} if repeat.CASES[a][1] else {"ca"}
        if set(archive["rmsd"][name]) != expected:
            raise ValueError("Missing fit")
        for k, value in archive["rmsd"][name].items():
            rmsd_value(value, k)
    if any(set(cases) != set(repeat.CASES) for cases in archive["results"].values()):
        raise ValueError("Missing structure")
    for key, (parent, ligand, first) in repeat.CASES.items():
        ref = pred["mapping"][parent]
        current = archive["mapping"][key]
        n = len(ref["ca"]) - first + 1
        offset = ref["offset"] + first - 1
        positions = [p for p in ref["positions"] if p > offset + 1]
        if (
            current["names"] != ref["names"][first - 1 :]
            or current["offset"] != offset
            or current["positions"] != positions
            or len(current["ca"]) != n
            or len(current["ligand"]) != len(ref["ligand"])
            or current["ca"] + current["ligand"]
            != sorted(set(current["ca"] + current["ligand"]))
            or current["site"] != sorted(set(current["site"]))
            or set(current["site"]) - set(range(offset + 1, offset + n + 1))
            or bool(current["site"]) != bool(ligand)
        ):
            raise ValueError("Changed alignment or ligand")
        original = key.startswith(parent + ".A") and first == 1
        if original and current != {k: v for k, v in ref.items() if k != "carbon"}:
            raise ValueError("Changed original input")
        for law, cases in archive["results"].items():
            if set(cases[key]) != ({"isolated", "complex"} if ligand else {"isolated"}):
                raise ValueError("Missing state")
            for state, row in cases[key].items():
                a = np.asarray(row["angular"])
                t = np.asarray(row["trace"])
                degree = np.asarray(row["degree"])
                count = n + (len(current["ligand"]) if state == "complex" else 0)
                start, i, j, end = row["cuts"]
                if (
                    a.shape != (3, len(positions))
                    or not np.isfinite(a).all()
                    or np.any(a < 0)
                    or t.shape != (3,)
                    or not np.isfinite(t).all()
                    or np.any(t <= 0)
                    or not all(type(k) is int for k in row["cuts"])
                    or start != 0
                    or end != 3 * n - 6
                    or not 0 < i < j < end
                    or i < np.ceil(end * 0.1)
                    or j < np.ceil(end * 0.5)
                    or degree.shape != (len(positions),)
                    or degree.dtype.kind not in "iu"
                    or np.any((degree < 1) | (degree >= count))
                    or type(row["edges"]) is not int
                    or not count - 1 <= row["edges"] <= count * (count - 1) // 2
                ):
                    raise ValueError("Invalid spectral partition")
                if original:
                    baseline = pred["results"][law]
                    if parent == "1UBQ":
                        old = baseline["calibration"]
                    else:
                        family = next(
                            k for k, v in data.FAMILIES.items() if parent in v
                        )
                        old = baseline["families"][family]["states"][
                            "A"
                            if not ligand
                            else "heavy"
                            if state == "complex"
                            else "B"
                        ]
                    if row["degree"] != old["degree"] or row["edges"] != old["edges"]:
                        raise ValueError("Changed reference graph")
                    np.testing.assert_allclose(
                        amplitudes(row, "full"), old["amplitude"], atol=mb.ATOL, rtol=0
                    )
            if ligand:
                base, full = cases[key]["isolated"], cases[key]["complex"]
                if (
                    full["edges"] <= base["edges"]
                    or np.any(np.subtract(full["degree"], base["degree"]) < 0)
                    or np.max(amplitudes(full, "full") - amplitudes(base, "full"))
                    > mb.ATOL
                ):
                    raise ValueError("Inconsistent positive coupling")


def order(row, scale, window):
    a = amplitudes(row, window)
    if np.any(a <= 0):
        raise ValueError("Empty angular window")
    return np.exp(np.log(scale["median_order"]) * a / scale["amplitude"])


def error(x, y):
    diff = x - y
    return dict(mae=float(np.abs(diff).mean()), bias=float(diff.mean()))


def free_profile(predicted, measured):
    """Exploratory checks on dispersion and ordering without refitting the scale."""

    def iqr(x):
        lo, hi = np.quantile(x, [0.25, 0.75])
        return float(hi - lo)

    rho = None
    if np.ptp(predicted) > 0 and np.ptp(measured) > 0:
        rho = correlation(rankdata(predicted).tolist(), rankdata(measured).tolist())
    return dict(
        **error(predicted, measured),
        spearman=rho,
        iqr=iqr(predicted),
        observed_iqr=iqr(measured),
    )


def spread(x, y, observed):
    diff = np.abs(x - y)
    return dict(
        mean=float(diff.mean()),
        median=float(np.median(diff)),
        larger=int(np.count_nonzero(diff > np.abs(observed))),
    )


def measure_grid(free, bound, obs):
    """Compare the same experimental vector with the complete two-by-two design."""
    cells = {}
    contrasts = []
    for (a, x), (b, (geom, holo)) in product(free.items(), bound.items()):
        heavy = holo - x
        contrasts.append(heavy)
        cells[a + "/" + b] = dict(
            heavy=error(heavy, obs),
            geometry=error(geom - x, obs),
            negative_increments=int(np.count_nonzero(holo < geom - mb.ATOL)),
        )
    a1, a2 = free.values()
    (b1, c1), (b2, c2) = bound.values()
    width = np.ptp(contrasts, axis=0)
    np.testing.assert_allclose(
        width, np.abs(a1 - a2) + np.abs(c1 - c2), atol=1e-12, rtol=0
    )
    return dict(
        cells=cells,
        A=spread(a1, a2, obs),
        B=spread(b1, b2, obs),
        C=spread(c1, c2, obs),
        mean_range=float(width.mean()),
        larger_range=int((width > np.abs(obs)).sum()),
    )


def summarize_family(family, archive, pred, result, cases, scale, window):
    a, b = data.FAMILIES[family]
    free, bound = repeat.PANELS[family]
    mapping = archive["mapping"]
    left, right = [
        nh.observations(pred["mapping"][k], result["targets"][k]) for k in (a, b)
    ]
    paired = result["scores"]["families"][family]["paired"]
    obs = np.array([right[i][0] - left[i][0] for i in paired])

    def select(key, positions):
        axis = mapping[key]["positions"]
        if not set(positions).issubset(axis):
            raise ValueError("Lost experimental amide")
        return np.searchsorted(axis, positions)

    def estimate(key, state="isolated"):
        return order(cases[key][state], scale, window)[select(key, paired)]

    unbound = {k: estimate(k) for k in free}
    complexes = {k: (estimate(k), estimate(k, "complex")) for k in bound}
    grid = measure_grid(unbound, complexes, obs)
    eligible = [
        i for i in mapping[free[0]]["positions"] if i in left and left[i][0] is not None
    ]
    absolute = np.array([left[i][0] for i in eligible])
    scores = {}
    for key in free:
        ix = select(key, eligible)
        row = cases[key]["isolated"]
        packing = np.exp(
            np.log(scale["median_order"]) / np.asarray(row["degree"]) / scale["packing"]
        )
        scores[key] = dict(
            anm=free_profile(order(row, scale, window)[ix], absolute),
            packing=free_profile(packing[ix], absolute),
        )
    grid.update(
        paired=len(paired),
        measured=float(np.abs(obs).mean()),
        free_count=len(eligible),
        constant=error(scale["median_order"], absolute),
        absolute=scores,
    )
    if family == "fkbp":
        grid["copy"] = spread(unbound[free[0]], estimate("1D6O.B"), obs)
    if family == "hbp":
        orig_a = estimate("3GAQ.A.full")
        orig_c = estimate("3G7X.A.full", "complex")
        grid["trim"] = dict(
            A=spread(orig_a, unbound[free[0]], obs),
            C=spread(orig_c, complexes[bound[0]][1], obs),
            original=error(orig_c - orig_a, obs),
        )
    return grid


def summarize(archive):
    pred, result = audit.read(repeat.PRED, repeat.RESULT)
    verify(archive, pred)
    donor = pred["mapping"]["1UBQ"]
    labels = nh.observations(donor, pred["design"]["calibration"])
    output = {}
    for law, cases in archive["results"].items():
        calibration = cases["1UBQ.A"]["isolated"]
        fractions = {}
        for name, rows in cases.items():
            fractions[name] = {}
            for state, row in rows.items():
                angular = np.sum(row["angular"], axis=1)
                trace = np.array(row["trace"])
                fractions[name][state] = dict(
                    angular=(angular / angular.sum()).tolist(),
                    trace=(trace / trace.sum()).tolist(),
                )
        windows = {}
        for window in repeat.WINDOWS:
            scale = nh.scale(
                dict(
                    amplitude=amplitudes(calibration, window),
                    degree=calibration["degree"],
                ),
                donor["positions"],
                labels,
            )
            families = {
                k: summarize_family(k, archive, pred, result, cases, scale, window)
                for k in data.FAMILIES
            }
            windows[window] = dict(scale=scale, families=families)
        for k, record in windows["full"]["families"].items():
            first, second = repeat.PANELS[k]
            score = record.get("trim", {}).get(
                "original", record["cells"][first[0] + "/" + second[0]]["heavy"]
            )
            old = result["scores"]["families"][k]["scores"][law]["all"]["errors"][
                "heavy"
            ]
            for metric in ("mae", "bias"):
                nh.ir.close(score[metric], old[metric], "original score")
        output[law] = dict(fractions=fractions, windows=windows)
    return output


def paired_rows(archive, stats):
    """Export full-spectrum orders on each of the original paired sites."""
    pred, result = audit.read(repeat.PRED, repeat.RESULT)
    measured = {
        (row["family"], row["sequence_position"]): row
        for row in audit.paired_table(pred, result)
        if row["law"] == "anm12"
    }
    for law in nh.LAWS:
        scale = stats[law]["windows"]["full"]["scale"]
        for family, (free, bound) in repeat.PANELS.items():
            positions = result["scores"]["families"][family]["paired"]

            def orders(key, state="isolated"):
                ix = np.searchsorted(archive["mapping"][key]["positions"], positions)
                return order(archive["results"][law][key][state], scale, "full")[ix]

            a1, a2 = map(orders, free)
            b1, b2 = map(orders, bound)
            c1, c2 = [orders(key, "complex") for key in bound]
            for i, pos in enumerate(positions):
                row = measured[family, pos]
                yield dict(
                    family=family,
                    law=law,
                    sequence_position=pos,
                    pdb_position=row["pdb_position"],
                    residue=row["residue"],
                    free_order=row["free_order"],
                    bound_order=row["bound_order"],
                    observed=row["observed"],
                    free1=free[0],
                    free2=free[1],
                    bound1=bound[0],
                    bound2=bound[1],
                    A1=a1[i],
                    A2=a2[i],
                    B1=b1[i],
                    B2=b2[i],
                    C1=c1[i],
                    C2=c2[i],
                    predicted_min=min(c1[i], c2[i]) - max(a1[i], a2[i]),
                    predicted_max=max(c1[i], c2[i]) - min(a1[i], a2[i]),
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--bibliography", action="store_true")
    mode.add_argument("--table", type=Path)
    args = parser.parse_args()
    archive = json.loads(args.record.read_text())
    stats = summarize(archive)
    if args.bibliography:
        print(nh.ir.bibliography(archive))
    elif args.table:
        rows = list(paired_rows(archive, stats))
        with args.table.open("w", newline="") as destination:
            writer = csv.DictWriter(
                destination, fieldnames=list(rows[0]), lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)
    else:
        print(json.dumps(stats, indent=2, allow_nan=False))
