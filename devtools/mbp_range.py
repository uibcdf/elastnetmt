"""Hold the fraction of distant spring weight fixed in the 1OMP and 1ANF pair."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np

import elastnetmt as enm

from . import mbp_geometry as geometry
from . import mbp_laws as study
from . import mbp_partner as mb

PRIOR = study.contacts.PRIOR.with_name("2026-12-26-mbp-laws.json")
KERNELS = ("inverse_all", "gaussian8")
SHARES = (0, 0.01, 0.05, 0.15, 0.30, 0.50)
REPORTERS = (*geometry.REPORTERS, "common_domains")


def designs():
    for share in SHARES:
        for near, far in product(KERNELS, repeat=2):
            if share or near == far:
                yield share, near, far


def partition(rec, panel):
    """Exploit the linearity of the Hessian in the scalar spring weights."""
    near, far = {}, {}
    for name, _, law in study.distance_laws():
        if name not in KERNELS:
            continue
        full, w = study.operator(rec, "all", law)
        local, v = study.operator(rec, 12, law)
        np.testing.assert_array_equal(v, w * rec.baseline)
        total = w.sum() / 2
        outside = (w - v).sum() / 2
        expected = panel["range_check"][name][rec.source.code]["outside12"]
        np.testing.assert_allclose(outside / total, expected, atol=1e-12, rtol=0)
        near[name] = local / (total - outside)
        far[name] = (full - local) / outside
    return near, far


def measure(rec, panel):
    near, far = partition(rec, panel)

    def response(share, a, b):
        h = panel["budget"] * ((1 - share) * near[a] + share * far[b])
        np.testing.assert_allclose(
            np.trace(h) / 2, panel["budget"], atol=mb.ATOL, rtol=0
        )
        rows = {"R": study.project(h, rec.loads)}
        if "S" in rec.partners:
            rows["RS"] = study.project(h + rec.partners["S"], rec.loads)
        return rows

    return dict(
        controls={
            k: response(panel["range_check"][k][rec.source.code]["outside12"], k, k)
            for k in KERNELS
        },
        grid=[
            dict(share=p, near=a, far=b, states=response(p, a, b))
            for p, a, b in designs()
        ],
    )


def generate(paths):
    import ackredit

    prior = json.loads(PRIOR.read_text())
    study.verify(prior)
    original = json.loads(study.contacts.PRIOR.read_text())
    results = {}
    with ackredit.capture("MBP distant spring weight") as capture, enm.attribution():
        for code, path in zip(study.PANEL["observed"], paths, strict=True):
            entry = geometry.prepare(code, path)
            rec, _ = study.prepare(entry, original, "observed")
            results[code] = measure(rec, prior["panels"]["observed"])
        geometry.credit_sources()
    return dict(
        laws_sha256=mb.digest(PRIOR),
        results=results,
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=study.msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )


def changes(results, key):
    """Compute both contrasts separately for each assignment and share."""
    rows = {}
    for apo, bound in zip(
        results["1OMP"]["grid"], results["1ANF"]["grid"], strict=True
    ):
        a = apo["states"]["R"]["variance"][key]
        b = bound["states"]["R"]["variance"][key]
        c = bound["states"]["RS"]["variance"][key]
        pair = (apo["near"], apo["far"])
        rows.setdefault(apo["share"], {})[pair] = (
            study.percent(a, b),
            study.percent(b, c),
        )
    return rows


def spread(rows):
    """Range and largest change when varying just one kernel at a time."""
    values = np.array(list(rows.values()))
    result = {"range": np.ptp(values, axis=0).tolist()}
    if len(rows) == 4:
        grid = np.array([[rows[a, b] for b in KERNELS] for a in KERNELS])
        for i, name in enumerate(("near", "far")):
            result[name] = np.ptp(grid, axis=i).max(axis=0).tolist()
    return result


def check_states(states, code, reference=None):
    if set(states) != set(geometry.CONDITIONS[code]):
        raise ValueError("Changed molecular conditions")
    for label, row in states.items():
        study.check_spectrum(row, set(REPORTERS))
        if row["variance"] is None:
            raise ValueError("Unresolved grid response")
        if reference is not None:
            expected = (
                reference["receptor"]["variance"]
                if label == "R"
                else reference["complexes"][label]
            )
            if any(abs(row["variance"][k] - expected[k]) > mb.ATOL for k in REPORTERS):
                raise ValueError("Changed original response")
    if "RS" in states and any(
        states["RS"]["variance"][k] > states["R"]["variance"][k] + mb.ATOL
        for k in REPORTERS
    ):
        raise ValueError("Maltose increased compliance")


def verify(record):
    prior = json.loads(PRIOR.read_text())
    study.verify(prior)
    cases = record["results"]
    if record["laws_sha256"] != mb.digest(PRIOR) or set(cases) != set(
        study.PANEL["observed"]
    ):
        raise ValueError("Changed source comparison")
    laws = prior["panels"]["observed"]["laws"]
    for code, case in cases.items():
        if set(case["controls"]) != set(KERNELS):
            raise ValueError("Missing original kernel")
        for name, states in case["controls"].items():
            check_states(states, code, laws[name]["cases"][code])
        for row, design in zip(case["grid"], designs(), strict=True):
            if (row["share"], row["near"], row["far"]) != design:
                raise ValueError("Changed range assignment")
            reference = (
                laws["inverse12"]["cases"][code]
                if design == (0, KERNELS[0], KERNELS[0])
                else None
            )
            check_states(row["states"], code, reference)
    return {
        key: {share: spread(rows) for share, rows in changes(cases, key).items()}
        for key in REPORTERS
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--measure", nargs=2, metavar=("1OMP.pdb", "1ANF.pdb"), type=Path)
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = (
        generate(args.measure) if args.measure else json.loads(args.check.read_text())
    )
    summary = verify(result)
    print(json.dumps(result if args.measure else summary, indent=2, allow_nan=False))
