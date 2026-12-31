"""Pair mutation effects by edit, peptide context, cutoff and spring law."""

import json
from collections import Counter
from hashlib import sha256

import numpy as np

from devtools import pdz3_edit_visibility as study

SOURCE = study.contacts._BASELINE.with_name("2026-12-31-pdz3-edit-visibility.json")
TEMPLATES = tuple(study.CODES.values())


def _effect(data, law, edit, start, end):
    prepared = data["preparation"]
    missing = [
        state for state in (start, end) if prepared and "shared" not in prepared[state]
    ]
    measurements = data["laws"] or data["partial"]
    changes = {}
    for context in ("B", "C"):
        panel = measurements.get(law, {}).get(context, {})
        row = panel.get("contrasts", panel).get(edit)
        if missing:
            if row is not None:
                raise ValueError("Contrast contains a rejected preparation")
            continue
        if row is None or row["states"] != [start, end]:
            raise ValueError("Missing or reversed contrast on a usable pair")
        pair = row["reporter_before_after"]
        value = row["reporter_change"]
        if (
            pair is None
            or value is None
            or not np.isfinite(value)
            or abs(pair[1] - pair[0] - value) > 1e-12
        ):
            raise ValueError("Missing or inconsistent signed reporter measurement")
        changes[context] = value
    if changes:
        changes["C_minus_B"] = changes["C"] - changes["B"]
    return changes


def _agreement(first, second):
    if second is None:
        return "unavailable"
    if abs(first) <= study.ATOL:
        return (
            "both_unresolved" if abs(second) <= study.ATOL else "deposited_unresolved"
        )
    if abs(second) <= study.ATOL:
        return "prepared_unresolved"
    return "opposite" if (first > 0) != (second > 0) else "same"


def compare(data):
    if set(data) != {"deposited", *TEMPLATES}:
        raise ValueError("Incomplete preparation panel")
    inputs = data["deposited"]["4.5"]["input_sha256"]
    for name, entries in data.items():
        for cutoff in ("4.5", "5"):
            entry = entries[cutoff]
            if (
                entry["template"] != name
                or entry["input_sha256"] != inputs
                or entry["codes"] != study.CODES
                or entry["atomic_cutoff_angstrom"] != float(cutoff)
                or entry["peptide_cutoff_angstrom"] != 7.8
                or entry["reporter_residue_ids"] != list(study.REPORTER)
                or entry["response_tolerance"] != study.ATOL
                or set(entry["preparation"])
                != (set() if name == "deposited" else set(study.CODES))
            ):
                raise ValueError(
                    "Changed preparation, input, cutoff, reporter or tolerance"
                )
        if entries["4.5"]["preparation"] != entries["5"]["preparation"]:
            raise ValueError("Different preparation between cutoffs")
    missing = {
        name: {
            state: dict(
                status=r["status"],
                overlaps=r.get("steric_screen", {}).get("n_overlaps"),
            )
            for state, r in data[name]["4.5"]["preparation"].items()
            if "shared" not in r
        }
        for name in TEMPLATES
    }
    rows = []
    totals = {}
    for cutoff in ("4.5", "5"):
        for law in ("binary", "count"):
            for edit, start, end in study.CONTRASTS:
                changes = {
                    name: _effect(data[name][cutoff], law, edit, start, end)
                    for name in data
                }
                for context, baseline in changes["deposited"].items():
                    fixed = {
                        name: values.get(context)
                        for name, values in changes.items()
                        if name != "deposited"
                    }
                    direction = {
                        name: _agreement(baseline, value)
                        for name, value in fixed.items()
                    }
                    totals.setdefault(context, Counter()).update(direction.values())
                    resolved = [
                        v
                        for v in fixed.values()
                        if v is not None and abs(v) > study.ATOL
                    ]
                    rows.append(
                        dict(
                            cutoff_angstrom=float(cutoff),
                            law=law,
                            edit=edit,
                            context=context,
                            deposited=baseline,
                            prepared=fixed,
                            sign_agreement=direction,
                            opposite_prepared_signs=min(resolved) < 0 < max(resolved)
                            if len(resolved) >= 2
                            else None,
                        )
                    )
    return dict(
        reporter=list(study.REPORTER),
        zero_tolerance=study.ATOL,
        rejected=missing,
        counts=totals,
        contrasts=rows,
    )


def run():
    raw = SOURCE.read_bytes()
    return dict(source_sha256=sha256(raw).hexdigest(), **compare(json.loads(raw)))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
