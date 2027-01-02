"""Evaluate sealed pocket forecasts on a declared family panel."""

import argparse
import json
from hashlib import sha256
from math import isfinite
from pathlib import Path
from statistics import mean

from devtools import blind_pocket_pilot as pilot

PARTITIONS = ("calibration", "evaluation")
ROLES = ("candidate", "exposed_control", "sealed_control")
ENDPOINTS = ("localization", "opening", "persistent_opening")


def _digest(value):
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(c in "0123456789abcdef" for c in value)
    )


def _read(base, descriptor):
    path = base / descriptor["file"]
    payload = path.read_bytes()
    if sha256(payload).hexdigest() != descriptor["sha256"]:
        raise ValueError(f"Checksum mismatch for {path}")
    return json.loads(payload)


def _targets(panel):
    rows = panel["targets"]
    if panel["schema"] != "elastnetmt.pocket_benchmark@1" or not rows:
        raise ValueError("Expected a nonempty, versioned pocket benchmark panel")
    criteria, frames, view = (panel[key] for key in ("criteria", "frames", "view"))
    pilot._score_candidates((), {"status": "unavailable"}, criteria)
    probe = criteria["probe_angstrom"]
    if (
        type(probe) not in (float, int)
        or not isfinite(probe)
        or probe <= 0
        or not isinstance(view, str)
        or not view
        or frames.keys() != set(pilot.ARMS)
        or any(type(value) is not int or value < 1 for value in frames.values())
        or frames["static"] != 1
        or frames["single"] != frames["mixed"]
    ):
        raise ValueError(
            "Freeze one probe and view with equal sampled structure budgets"
        )
    targets, families, sources, references = {}, {}, set(), set()
    for row in rows:
        key, family, split, role, apo, chain, reference, reference_digest = (
            row[field]
            for field in (
                "target",
                "family",
                "partition",
                "role",
                "apo_sha256",
                "chain",
                "reference",
                "reference_sha256",
            )
        )
        if (
            not all(isinstance(x, str) and x for x in (key, family, chain, reference))
            or split not in PARTITIONS
            or role not in ROLES
            or not _digest(apo)
            or not _digest(reference_digest)
            or key in targets
            or reference in references
            or (apo, chain) in sources
        ):
            raise ValueError(
                "Expected distinct panel targets, apo chains and references"
            )
        if families.setdefault(family, split) != split:
            raise ValueError("A family cannot cross calibration and evaluation")
        sources.add((apo, chain))
        references.add(reference)
        targets[key] = row
    return targets


def lining_axis_sha256(reference):
    """Bind access observations to the ordered common residue identities."""
    return sha256(
        json.dumps(reference["common_lining_axis"], separators=(",", ":")).encode()
    ).hexdigest()


def _point(row):
    if row is None:
        return "unknown"
    state = row["state"]
    if state not in ("open", "closed", "unknown") or (
        state != "unknown"
        and (not isinstance(row.get("result_key"), str) or not row["result_key"])
    ):
        raise ValueError(
            "A measured point needs an access state and provider result key"
        )
    return state


def _evidence(binding, evidence, target, prediction, reference, criteria, view):
    if evidence is None:
        return "unknown", {}
    if reference["status"] != "measured":
        raise ValueError("Access evidence requires an independently mapped reference")
    expected = dict(
        prediction_sha256=binding,
        apo_sha256=target["apo_sha256"],
        reference=target["reference"],
        reference_source_sha256=reference["source_sha256"],
        lining_axis_sha256=lining_axis_sha256(reference),
        probe_angstrom=criteria["probe_angstrom"],
        chain=target["chain"],
        view=view,
    )
    if any(evidence.get(key) != value for key, value in expected.items()):
        raise ValueError(
            "Access evidence does not match the sealed input and mapped site"
        )
    apo = _point(evidence.get("apo"))
    if apo != "unknown" and target["role"] in ("exposed_control", "sealed_control"):
        expected_apo = "open" if target["role"] == "exposed_control" else "closed"
        if apo != expected_apo:
            raise ValueError(
                "The measured apo access disagrees with the declared control"
            )
    mapped = {}
    for row in evidence["observations"]:
        arm, rank, structure = (row[key] for key in ("arm", "rank", "structure_index"))
        if (
            arm not in pilot.ARMS
            or type(rank) is not int
            or not 1 <= rank <= criteria["top"]
        ):
            raise ValueError(
                "Access observations must use a ranked site in the sealed arm"
            )
        sites = prediction["arms"][arm]["candidates"]
        if (
            rank > len(sites)
            or type(structure) is not int
            or structure != sites[rank - 1]["structure_index"]
            or (arm, rank) in mapped
        ):
            raise ValueError(
                "Access observation has a repeated or mismatched site identity"
            )
        proposal = _point(row.get("proposal"))
        final = _point(row.get("final"))
        if final != "unknown" and row["final"].get("same_site") is not True:
            raise ValueError(
                "A measured refined endpoint must identify the same mapped site"
            )
        mapped[arm, rank] = proposal, final
    return apo, mapped


def _event(states):
    if "hit" in states:
        return "hit"
    return "unknown" if "unknown" in states else "miss"


def _events(localized, criteria, apo, evidence, arm):
    status = localized["status"]
    if status != "hit":
        event = "miss" if status == "miss" or apo == "open" else "unknown"
        return dict(
            localization="miss" if status == "miss" else "unknown",
            opening=event,
            persistent_opening=event,
            sites=[],
        )
    matched = []
    for row in localized["hits"]:
        if (
            row["distance_angstrom"] > criteria["centroid_angstrom"]
            or row["lining_jaccard"] < criteria["min_lining_jaccard"]
        ):
            continue
        proposal, final = evidence.get((arm, row["rank"]), ("unknown", "unknown"))
        opening = "miss" if proposal == "closed" or apo == "open" else "unknown"
        if apo == "closed" and proposal == "open":
            opening = "hit"
        if opening == "miss" or final == "closed":
            survival = "miss"
        elif opening == "hit" and final == "open":
            survival = "hit"
        else:
            survival = "unknown"
        matched.append(
            dict(
                **row,
                proposal_access=proposal,
                final_access=final,
                opening=opening,
                persistent_opening=survival,
            )
        )
    return dict(
        localization=status,
        opening=_event([row["opening"] for row in matched]),
        persistent_opening=_event([row["persistent_opening"] for row in matched]),
        sites=matched,
    )


def _score(target, entry, base, panel):
    if entry.get("prediction") is None or entry.get("reference") is None:
        return {
            "status": "unresolved_input",
            "apo_access": "unknown",
            "arms": {arm: dict.fromkeys(ENDPOINTS, "unknown") for arm in pilot.ARMS},
        }
    prediction = _read(base, entry["prediction"])
    if entry["reference"]["sha256"] != target["reference_sha256"]:
        raise ValueError("Reference receipt differs from the frozen target")
    reference = _read(base, entry["reference"])
    criteria = panel["criteria"]
    expected = target["apo_sha256"], target["chain"], criteria
    if (
        prediction["apo_sha256"],
        prediction["chain"],
        prediction["criteria"],
    ) != expected:
        raise ValueError(
            "Prediction differs from the frozen apo input, chain or criteria"
        )
    if reference.get("reference", target["reference"]) != target["reference"]:
        raise ValueError("Reference identity differs from the frozen target")
    if prediction["arms"].keys() != set(pilot.ARMS):
        raise ValueError("The three frozen prediction arms are required")
    prediction["arms"] = {arm: prediction["arms"][arm] for arm in pilot.ARMS}
    frames = {arm: prediction["arms"][arm]["frames"] for arm in pilot.ARMS}
    if frames != panel["frames"]:
        raise ValueError("Prediction does not use the frozen structure budget")
    localized = pilot.score(prediction, reference)
    evidence = _read(base, entry["access"]) if entry.get("access") is not None else None
    apo, states = _evidence(
        entry["prediction"]["sha256"],
        evidence,
        target,
        prediction,
        reference,
        criteria,
        panel["view"],
    )
    return dict(
        status="scored",
        apo_access=apo,
        prediction_sha256=entry["prediction"]["sha256"],
        reference_sha256=entry["reference"]["sha256"],
        arms={
            arm: _events(localized[arm], criteria, apo, states, arm)
            for arm in pilot.ARMS
        },
    )


def _rate(rows, endpoint, arm):
    states = [row["arms"][arm][endpoint] for row in rows]
    size = len(states)
    hits, unknown = states.count("hit"), states.count("unknown")
    return dict(
        targets=size,
        hits=hits,
        missing=unknown,
        coverage=(size - unknown) / size,
        bounds=[hits / size, (hits + unknown) / size],
    )


def _contrast(rows, endpoint):
    """Weight families equally and preserve unknown outcomes on the full axis."""
    grouped = {}
    for row in rows:
        grouped.setdefault(row["family"], []).append(row)
    by_family = {}
    for family, members in grouped.items():
        states = [
            [row["arms"][arm][endpoint] for arm in ("single", "mixed")]
            for row in members
        ]
        known = [
            int(mixed == "hit") - int(single == "hit")
            for single, mixed in states
            if "unknown" not in (single, mixed)
        ]
        single, mixed = [
            _rate(members, endpoint, arm)["bounds"] for arm in ("single", "mixed")
        ]
        by_family[family] = dict(
            targets=len(members),
            paired=len(known),
            paired_difference=mean(known) if known else None,
            bounds=[mixed[0] - single[1], mixed[1] - single[0]],
        )
    measured = [
        row["paired_difference"]
        for row in by_family.values()
        if row["paired_difference"] is not None
    ]
    return dict(
        by_family=by_family,
        paired_difference=mean(measured) if measured else None,
        paired_coverage=mean(
            row["paired"] / row["targets"] for row in by_family.values()
        ),
        bounds=[mean(row["bounds"][i] for row in by_family.values()) for i in range(2)],
    )


def evaluate(panel, submissions, base):
    """Score frozen inputs, keeping the calibration and control denominators."""
    targets = _targets(panel)
    if not submissions.keys() <= targets.keys():
        raise ValueError("Submissions contain an undeclared panel target")
    criteria = panel["criteria"]
    rows = [
        target | _score(target, submissions.get(key, {}), base, panel)
        for key, target in targets.items()
    ]
    groups = {}
    for partition in PARTITIONS:
        for role in ROLES:
            group = [
                row
                for row in rows
                if (row["partition"], row["role"]) == (partition, role)
            ]
            if group:
                groups[f"{partition}/{role}"] = {
                    endpoint: dict(
                        arms={arm: _rate(group, endpoint, arm) for arm in pilot.ARMS},
                        mixed_minus_single=_contrast(group, endpoint),
                    )
                    for endpoint in ENDPOINTS
                }
    return dict(
        criteria=criteria,
        frames=panel["frames"],
        view=panel["view"],
        rows=rows,
        groups=groups,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("submissions", type=Path)
    args = parser.parse_args()
    result = evaluate(
        json.loads(args.panel.read_text()),
        json.loads(args.submissions.read_text()),
        args.submissions.parent,
    )
    print(json.dumps(result, indent=2, allow_nan=False))
