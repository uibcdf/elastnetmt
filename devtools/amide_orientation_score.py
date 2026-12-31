"""Replay the NH-R4 paired diagnostic using only local measurements and NH-R3 scores."""

import argparse
import json
from statistics import fmean

import numpy as np
import scipy

from . import amide_free as free
from . import amide_free_audit as audit
from . import amide_free_score as prior
from . import amide_order as nh
from . import amide_orientation as axes
from . import amide_orientation_study as study
from . import mbp_partner as mb

RESULT = study.BASE.with_name(study.BASE.name + "-results.json")


def read():
    archive = json.loads(study.MEASUREMENTS.read_text())
    if archive["inputs"] != study.hashes():
        raise ValueError("Changed NH-R4 inputs")
    study.verify_credits(archive)
    return archive


def verify_row(row, original, mapping):
    n = len(mapping["ca"])
    degree = np.asarray(row["degree"])
    if (
        degree.shape != (n,)
        or degree.dtype.kind not in "iu"
        or np.any(degree < 1)
        or np.any(degree >= n)
        or degree.sum() != 2 * original["edges"]
    ):
        raise ValueError("Invalid network degrees")
    sites = np.asarray(mapping["positions"]) - 1 - mapping["offset"]
    np.testing.assert_array_equal(degree[sites], original["degree"])
    expected = axes.references(degree)
    if (
        set(row["fits"]) != set(study.FITS)
        or row["nullity"] != 6
        or not mb.ATOL < row["lowest"] <= row["highest"] < np.inf
        or not 1 <= row["first_count"] <= 3 * n - 6
    ):
        raise ValueError("Incomplete orientation record")
    np.testing.assert_allclose(row["condition"], row["highest"] / row["lowest"])
    if "stiffness" in row:
        spectrum = np.asarray(row["stiffness"])
        if (
            spectrum.shape != (3 * n - 6,)
            or not np.all(np.diff(spectrum) >= 0)
            or spectrum[0] != row["lowest"]
            or spectrum[-1] != row["highest"]
            or np.isclose(spectrum, spectrum[0], atol=1e-10, rtol=1e-8).sum()
            != row["first_count"]
        ):
            raise ValueError("Invalid mode axis")
    for name, fit in row["fits"].items():
        if fit["nodes"] != expected[name].tolist():
            raise ValueError("Invalid anchor set")
        total, first = np.array(fit["variance"]), np.array(fit["first"])
        if (
            total.shape != (len(original["amplitude"]),)
            or first.shape != total.shape
            or not np.all(
                np.isfinite(total) & (total > 0) & (first >= 0) & (first <= total)
            )
        ):
            raise ValueError("Invalid variance or first block")
        if name == "whole":
            np.testing.assert_allclose(
                total, original["amplitude"], atol=mb.ATOL, rtol=1e-6
            )
        if "stiffness" in row:
            parts = np.asarray(fit["sum_over_sites_by_mode"])
            if parts.shape != (3 * n - 6,) or not np.all(parts >= 0):
                raise ValueError("Incomplete spectral detail")
            np.testing.assert_allclose(parts.sum(), total.sum())
            np.testing.assert_allclose(parts[: row["first_count"]].sum(), first.sum())


def calibrate(donor):
    fixed = free.calibration()
    source = json.loads(free.DONOR.read_text())
    mapping = source["mapping"]["1UBQ"]
    labels = nh.observations(mapping, source["design"]["calibration"])
    scales = {}
    for law, original in fixed.items():
        raw = source["results"][law]["calibration"]
        verify_row(donor[law], raw, mapping)
        estimates = {"fixed": original["amplitude"]}
        for name, fit in donor[law]["fits"].items():
            updated = dict(raw, amplitude=fit["variance"])
            ref = nh.scale(updated, mapping["positions"], labels)
            if ref["n"] != 63 or ref["median_order"] != 0.851:
                raise ValueError("Changed calibration positions")
            estimates[name] = ref["amplitude"]
        np.testing.assert_allclose(estimates["whole"], estimates["fixed"], rtol=1e-10)
        scales[law] = estimates
    return scales


def profile(x, y, ranks):
    errors = [prior.repeat.error(row, y) for row in x]
    return dict(
        mae=fmean(p["mae"] for p in errors),
        bias=fmean(p["bias"] for p in errors),
        spearman=prior.mean_or_missing(
            [prior.metrics(row, y)["spearman"] for row in ranks]
        ),
        mean_site_range=float(np.ptp(x, axis=0).mean()),
        zeros=int(np.count_nonzero(x == 0)),
    )


def pooling(groups, codes):
    """One vote per protein. Zero counts are additive."""
    return {
        method: {
            key: (sum if key == "zeros" else prior.mean_or_missing)(
                [groups[c][method][key] for c in codes]
            )
            for key in values
        }
        for method, values in groups[codes[0]].items()
    }


def orders(variance, normalizer, median):
    return np.exp(np.log(median) * (variance / normalizer))


def evaluate(rows, old, result, law, scales, median):
    mask = result["mask"]
    positions = np.array(old["mapping"]["positions"])
    take = np.isin(positions, mask["selected"])
    np.testing.assert_array_equal(positions[take], mask["selected"])
    y = np.array(mask["observed"])
    for row, saved in zip(rows, old["structures"], strict=True):
        if row["structure_index"] != saved["structure_index"]:
            raise ValueError("Changed structure index")
        verify_row(row["models"][law], saved["models"][law], old["mapping"])

    models = [s["models"][law] for s in rows]
    previous = prior.values(old, law, mask["selected"], median)
    out = {k: profile(previous[k], y, previous[k]) for k in ("constant", "packing")}
    detail = {}
    for name in study.FITS:
        fits = [s["fits"][name] for s in models]
        v = np.array([f["variance"] for f in fits])[:, take]
        for label, key in (("fixed", "fixed"), ("recalibrated", name)):
            x = orders(v, scales[key], median)
            out[name + "_" + label] = profile(x, y, -v)
            if label == "fixed":
                if name == "whole":
                    np.testing.assert_allclose(x, previous["anm"], atol=1e-8, rtol=1e-6)
                for i, fit in enumerate(fits):
                    first = np.array(fit["first"])[take]
                    detail.setdefault(str(i), {})[name] = dict(
                        anchors=len(fit["nodes"]),
                        mean_variance=float(v[i].mean()),
                        first_share=float(first.sum() / v[i].sum()),
                        **prior.repeat.error(x[i], y),
                    )
    for method, key in (
        ("constant", "constant"),
        ("packing", "packing"),
        ("whole_fixed", "anm"),
    ):
        prior_result = result[law]["all"]["profiles"][key]
        for field in ("mae", "bias", "spearman"):
            if method == "constant" and field == "spearman":
                continue
            np.testing.assert_allclose(
                out[method][field], prior_result["average"][field], atol=1e-8
            )
    return out, detail


def score(archive):
    import ackredit

    scales = calibrate(archive["donor"])
    pred, result = audit.read()
    if archive["panel"].keys() != pred["predictions"].keys():
        raise ValueError("Changed protein panel")
    versions = dict(
        numpy=np.__version__, scipy=scipy.__version__, ackredit=ackredit.__version__
    )
    scores = {}
    with ackredit.capture("NH-R4 evaluation", context=versions) as cap:
        for law in nh.LAWS:
            groups, details = {}, {}
            for code, rows in archive["panel"].items():
                old = pred["predictions"][code]
                measured = result["scores"]["families"][code]
                for row in rows:
                    expected = code == "2LZJ" and row["structure_index"] in (8, 15)
                    if ("stiffness" in row["models"][law]) != expected:
                        raise ValueError("Missing or unexpected FCCH detail")
                groups[code], details[code] = evaluate(
                    rows,
                    old,
                    measured,
                    law,
                    scales[law],
                    pred["scales"][law]["median_order"],
                )
            scores[law] = dict(
                primary=pooling(groups, free.PRIMARY),
                without_fcch=pooling(groups, [c for c in free.PRIMARY if c != "2LZJ"]),
                families=groups,
                detail=details,
            )
        free.register("evaluation")
    return dict(
        inputs={p.name: mb.digest(p) for p in (study.MEASUREMENTS, prior.RESULT)},
        scales=scales,
        scores=scores,
        versions=versions,
        attribution=cap.attribution.to_dict(),
    )


def bibliography(archive, result):
    import ackredit

    prior.verify_credits(result, "evaluation")
    study.verify_credits(archive)
    return ackredit.compose_attributions(
        [ackredit.Attribution.from_dict(x["attribution"]) for x in (archive, result)],
        name="NH-R4",
    ).report(format="bibtex")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    measurements = read()
    output = score(measurements)
    if args.bibtex:
        print(bibliography(measurements, output).rstrip())
    else:
        print(json.dumps(output, indent=2, allow_nan=False))
