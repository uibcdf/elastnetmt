"""Recompute GNM origin contributions from the nine deposited site profiles."""

import gzip
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from devtools import ligand_mobility_panel as panel

ROOT = Path(__file__).parents[1] / "devguide/validation"


def _split(row):
    before, after, centered_before, centered_after = (
        np.asarray(row[k])
        for k in (
            "without_partner",
            "with_partner",
            "centered_without_partner",
            "centered_with_partner",
        )
    )
    np.testing.assert_allclose(before, centered_before, rtol=0, atol=panel.ATOL)
    # Independently center each graph's site-wise gap before differencing.
    baseline = before - centered_before
    bound = after - centered_after
    variance = float(bound.mean() - baseline.mean())
    cross = (bound - bound.mean()) - (baseline - baseline.mean())
    raw = after - before
    internal = centered_after - centered_before
    np.testing.assert_allclose(
        internal + variance + cross, raw, rtol=0, atol=panel.ATOL
    )
    np.testing.assert_allclose(cross.sum(), 0, rtol=0, atol=panel.ATOL)
    positive = raw > panel.ATOL
    uniform = internal + variance > panel.ATOL
    counts = dict(
        receptor_nodes=len(raw),
        raw_positive=int(positive.sum()),
        internal_positive=int((internal > panel.ATOL).sum()),
        positive_without_cross_term=int(uniform.sum()),
        positive_only_with_cross_term=int((positive & ~uniform).sum()),
        positive_only_without_cross_term=int((uniform & ~positive).sum()),
    )
    return dict(
        counts=counts,
        translation_variance_delta=variance,
        minimum_cross_delta=float(cross.min()),
        maximum_cross_delta=float(cross.max()),
    )


def run():
    totals = Counter()
    cases = {}
    inputs = {}
    for run in ("ligand-panel", "ligand-panel-deferred"):
        receipt = (ROOT / f"2026-12-31-{run}.json").read_bytes()
        summary = json.loads(receipt)
        raw = gzip.decompress(
            (ROOT / f"2026-12-31-{run}-profiles.json.gz").read_bytes()
        )
        if (
            sha256(raw).hexdigest() != summary["uncompressed_profile_sha256"]
            or summary["tolerance"] != panel.ATOL
        ):
            raise ValueError("Changed profiles or threshold")
        inputs[run] = dict(
            receipt_sha256=sha256(receipt).hexdigest(),
            profiles_sha256=sha256(raw).hexdigest(),
        )
        for code, row in json.loads(raw).items():
            if (
                code in cases
                or summary["cases"][code]["sha256"] != panel.PANEL[code][1]
            ):
                raise ValueError("Duplicated or mismatched input")
            result = _split(row)
            if (
                result["counts"]["raw_positive"]
                != summary["cases"][code]["raw"]["increased"]
            ):
                raise ValueError("Raw increase count changed")
            totals.update(result["counts"])
            cases[code] = result
    if set(cases) != set(panel.PANEL):
        raise ValueError("Missing panel measurements")
    return dict(
        inputs=inputs, absolute_tolerance=panel.ATOL, cases=cases, totals=totals
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
