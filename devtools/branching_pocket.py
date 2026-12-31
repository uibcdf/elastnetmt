"""Exercise mapped DFND components on a five-structure calibration tree."""

import argparse
import json
from pathlib import Path

import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

_PARENTS = [-1, 0, 0, 2, 1]
_RADIUS = 1.88
_PROBES = (1.4, 1.0)
_THRESHOLD = 0.4
_PERTURBATIONS = [-0.05, 0.0, 0.05]
_WALL = frozenset(range(24))
_DECOY = frozenset(range(24, 48))
_CAPS = ((2.65, 2.65), (2.65, 4.4), (2.65, 2.65), (4.4, 4.4), (2.65, 2.65))


def _chamber(bottom, top):
    angles = np.arange(8) * (np.pi / 4)
    rings = ((bottom, -3.6, 0), (5.0, 0, 0.34), (top, 3.6, 0.03))
    xyz = np.array(
        [
            (r * np.cos(phi + twist), r * np.sin(phi + twist), z)
            for r, z, twist in rings
            for phi in angles
        ]
    )
    return xyz + np.random.default_rng(50).normal(scale=0.012, size=xyz.shape)


def _geometry():
    decoy = _chamber(2.65, 2.65) * [1, 1, 0.86] + [18, 0.8, 0]
    return np.array([np.vstack([_chamber(*caps), decoy]) for caps in _CAPS])


def _detect(xyz, atom_indices, probe):
    """Submit the entire supplied geometry without access labels or target sites."""
    from topomt.dfnd import DelaunayFlowNetwork

    net = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(xyz, "angstrom"),
        puw.quantity(np.full(len(xyz), _RADIUS), "angstrom"),
        atom_indices=atom_indices,
    )
    result = net.get_topography(
        probe_radius=puw.quantity(probe, "angstrom"),
        connectivity_policy="local_capacity",
        workers=1,
    )
    keys = (
        "component_key",
        "support_key",
        "atom_indices",
        "n_external_links",
        "external_link_keys",
        "n_resident_nodes",
        "flags",
    )
    return [
        {key: row[key] for key in keys}
        for row in result["raw"]["wet_components"]
        if row["has_residence"]
    ]


def _observation(components, walls):
    """Score only resident components localized to a declared wall set."""
    if components is None:
        return {"state": "unknown", "reason": "injected detector failure"}
    candidates = [
        c
        for c in components
        if set(c["atom_indices"]) <= walls
        and len(c["atom_indices"]) >= _THRESHOLD * len(walls)
    ]
    if len(candidates) != 1:
        return {"state": "unknown", "reason": "ambiguous" if candidates else "unmapped"}
    row = candidates[0]
    mouths = row["n_external_links"]
    if "marginal" in row["flags"]:
        return {"state": "unknown", "reason": "marginal"}
    return {
        "state": "open" if mouths else "closed",
        "mouths": mouths,
        "component_key": row["component_key"],
        "support_key": row["support_key"],
    }


def _matches(parents, components):
    from topomt.dfnd.lineage import match_results

    return [
        match_results(components[parent], components[child], min_jaccard=_THRESHOLD)
        for child, parent in enumerate(parents)
        if parent != -1
    ]


def _rank_openings(parents, components, matches):
    """Rank closed-to-open matches on each edge without the chamber's atom IDs."""
    mouths = [
        {c["component_key"]: c["n_external_links"] for c in records}
        for records in components
    ]
    results = []
    for child, pairs in enumerate(matches, start=1):
        parent = parents[child]
        candidates = [
            pair
            for pair in pairs
            if mouths[parent][pair["a"]] == 0 and mouths[child][pair["b"]] > 0
        ]
        results.append(sorted(candidates, key=lambda pair: -pair["jaccard"]))
    return results


def _score(parents, components, matches, failed=None):
    rows = [
        _observation(None if i == failed else cs, _WALL)
        for i, cs in enumerate(components)
    ]
    unresolved = []
    for child, pairs in enumerate(matches, start=1):
        parent = parents[child]
        a, b = rows[parent].get("component_key"), rows[child].get("component_key")
        # Keep all alternatives in the record. A crossing component with
        # walls outside the region cannot by itself establish a transition.
        if not any(
            pair["a"] == a and pair["b"] == b and pair["jaccard"] >= _THRESHOLD
            for pair in pairs
        ):
            unresolved.append((parent, child))
    summary = enm.summarize_sampled_access(
        parents, enumerate(row["state"] for row in rows), unresolved_edges=unresolved
    )
    return {"observations": rows, "summary": summary}


def _controls(probe):
    """Fixed-coordinate occlusion, joint walls and a merged exterior region."""
    exposed = _chamber(2.65, 4.4)
    blocked = np.vstack([exposed, [0, 0, 4.5]])
    # Two half shells surround a common chamber when assembled.
    left, right = np.split(np.arange(24).reshape(3, 8), 2, axis=1)
    merged = np.vstack(
        [
            _chamber(4.4, 4.4),
            exposed + [19, 0.7, -0.9],
            _chamber(2.65, 2.65) + [-19, 0.7, -0.9],
        ]
    )
    sets = {
        "exposed": (exposed, np.arange(24)),
        "blocked": (blocked, np.arange(25)),
        "first_half": (exposed, left.ravel()),
        "second_half": (exposed, right.ravel()),
        "merged": (merged, np.arange(72)),
    }
    return {key: _detect(xyz[ids], ids, probe) for key, (xyz, ids) in sets.items()}


def _threshold_decision(cases):
    states = [_observation(components, _WALL)["state"] for components in cases]
    return {
        "states": states,
        "decision": states[0] if len(set(states)) == 1 else "unknown",
    }


def _threshold_control(probe):
    """Perturb one end around axial tangency while keeping the probe fixed."""
    cases = [
        _detect(_chamber(2.65, _RADIUS + probe + delta), np.arange(24), probe)
        for delta in _PERTURBATIONS
    ]
    return {
        "offsets": {"value": _PERTURBATIONS, "unit": "angstrom"},
        "components": cases,
        **_threshold_decision(cases),
    }


def _run_probe(xyz, probe):
    components = [_detect(points, np.arange(len(points)), probe) for points in xyz]
    matches = _matches(_PARENTS, components)
    predictions = _rank_openings(_PARENTS, components, matches)
    complete = _score(_PARENTS, components, matches)
    failed = _score(_PARENTS, components, matches, failed=2)

    # Swap siblings in both generations and carry source identities through
    # a rigid motion and a new atom order. Compare on the original tree.
    order = [0, 2, 1, 4, 3]
    indices = np.random.default_rng(10).permutation(xyz.shape[1])
    transformed = xyz[order][:, indices][:, :, [2, 0, 1]] + [-8, 1, 3]
    reordered = [_detect(points, indices, probe) for points in transformed]
    parents = [-1] + [order.index(_PARENTS[i]) for i in order[1:]]
    pairs = _matches(parents, reordered)
    for missing, expected in ((None, complete), (2, failed)):
        score = _score(
            parents, reordered, pairs, None if missing is None else order.index(missing)
        )
        _check_reordering(score, order, expected)
    return {
        "probe": {"value": probe, "unit": "angstrom"},
        "components": components,
        "matches": matches,
        "ranked_openings": predictions,
        "complete": complete,
        "failed": failed,
        "controls": _controls(probe),
        "threshold": _threshold_control(probe),
        "permutation": {
            "structures": order,
            "parents": parents,
            "atoms": indices.tolist(),
            "checked": ["complete", "failed"],
        },
    }


def _check_reordering(score, order, expected):
    def canonical(record, permutation):
        obs = {
            permutation[i]: (
                row["state"],
                row.get("mouths"),
                row.get("reason"),
                row.get("support_key"),
            )
            for i, row in enumerate(record["observations"])
        }
        events = {
            (permutation[t["parent"]], permutation[t["structure_index"]]): t["event"]
            for t in record["summary"]["transitions"]
        }
        return obs, events, record["summary"]["counts"]

    if canonical(score, order) != canonical(expected, range(len(order))):
        raise ValueError(
            "Reordering or rigid transformation changed the mapped observations"
        )


def verify(record):
    """Recompute decisions from saved components and matches without DFND."""
    if record["method"] != "TopoMT DFND local_capacity":
        raise ValueError("Unexpected detector or connectivity policy")
    if record["parents"] != _PARENTS or record["atom_radius"] != {
        "value": _RADIUS,
        "unit": "angstrom",
    }:
        raise ValueError("Unexpected tree or atom radius")
    if record["minimum_jaccard"] != _THRESHOLD or len(record["runs"]) != len(_PROBES):
        raise ValueError("Unexpected matching settings")
    xyz = record["coordinates"]
    if xyz["unit"] != "angstrom":
        raise ValueError("Expected chamber coordinates in angstrom")
    np.testing.assert_allclose(xyz["value"], _geometry(), atol=1e-12, rtol=0)
    for run, probe in zip(record["runs"], _PROBES, strict=True):
        if run["probe"] != {"value": probe, "unit": "angstrom"}:
            raise ValueError("Unexpected chamber probe")
        threshold = run["threshold"]
        if (
            threshold["offsets"] != {"value": _PERTURBATIONS, "unit": "angstrom"}
            or len(threshold["components"]) != 3
        ):
            raise ValueError("Unexpected aperture perturbations")
        decision = _threshold_decision(threshold["components"])
        if (
            decision["states"][::2] != ["closed", "open"]
            or decision["decision"] != "unknown"
            or any(threshold[k] != v for k, v in decision.items())
        ):
            raise ValueError("Threshold-sensitive access must stay unresolved")
        components = run["components"]
        if len(components) != 5 or len(run["matches"]) != 4:
            raise ValueError("Incomplete sample tree")
        for key, missing in (("complete", None), ("failed", 2)):
            if _score(_PARENTS, components, run["matches"], missing) != run[key]:
                raise ValueError("Inconsistent access summary")
        rows = run["complete"]["observations"]
        ranked = _rank_openings(_PARENTS, components, run["matches"])
        if ranked != run["ranked_openings"]:
            raise ValueError("Inconsistent opening candidates")
        for child, candidates in enumerate(ranked, start=1):
            expected = [rows[child]["component_key"]] if child in (1, 3) else []
            if [candidate["b"] for candidate in candidates] != expected:
                raise ValueError("Unexpected opening candidate")
        if [row.get("mouths") for row in rows] != [0, 1, 0, 2, 0]:
            raise ValueError("DFND did not recover the chamber openings")
        if any(_observation(cs, _DECOY)["state"] != "closed" for cs in components):
            raise ValueError("Expected a sealed decoy")
        for key, expected in (
            ("complete", ["opening", "unchanged", "opening", "closure"]),
            ("failed", ["opening", "unknown", "unknown", "closure"]),
        ):
            if [t["event"] for t in run[key]["summary"]["transitions"]] != expected:
                raise ValueError("Unexpected transitions on parent edges")
        controls = run["controls"]
        if (
            _observation(controls["blocked"], _WALL | {24})["state"] != "closed"
            or _observation(controls["exposed"], _WALL)["state"] != "open"
            or _observation(controls["merged"], _WALL)["state"] != "unknown"
        ):
            raise ValueError("Unexpected exposure, occlusion or merged component")
        lining = set(controls["exposed"][0]["atom_indices"])
        for i, name in enumerate(("first_half", "second_half")):
            half = frozenset(np.arange(24).reshape(3, 8)[:, 4 * i : 4 * i + 4].ravel())
            if (
                not half.intersection(lining)
                or _observation(controls[name], half)["state"] != "open"
            ):
                raise ValueError("Missing half-shell support")
    return [run["complete"]["summary"] for run in record["runs"]]


def run():
    """Return detached synthetic inputs, DFND evidence and access decisions."""
    import ackredit
    import topomt

    xyz = _geometry()
    with ackredit.capture("Branching DFND chamber") as capture:
        runs = [_run_probe(xyz, p) for p in _PROBES]
    record = {
        "parents": _PARENTS,
        "coordinates": {"value": xyz.tolist(), "unit": "angstrom"},
        "atom_radius": {"value": _RADIUS, "unit": "angstrom"},
        "minimum_jaccard": _THRESHOLD,
        "method": "TopoMT DFND local_capacity",
        "runs": runs,
        "versions": {
            "elastnetmt": enm.__version__,
            "topomt": topomt.__version__,
            "numpy": np.__version__,
            "ackredit": ackredit.__version__,
        },
        "attribution": capture.attribution.to_dict(),
    }
    verify(record)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", type=Path, help="Replay a saved record offline")
    path = parser.parse_args().check
    print(
        json.dumps(
            verify(json.loads(path.read_text())) if path else run(),
            indent=2,
            allow_nan=False,
        )
    )
