"""Compare a mobile 3PGF antibody with weight- and location-matched patches."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import mbp_observations as obs
from . import mbp_partner as mb

PREVIOUS = (
    Path(__file__).resolve().parents[1] / "devguide/validation/2026-12-26-mbp.json"
)
WEIGHTS = (0.5, 1.0, 2.0)
BASES = ("R", "RS")
BUDGETS = ("nominal", "relaxed")
METRICS = (
    "mean_area_angstrom2",
    "mean_degree_12",
    "mean_degree_14",
    "mean_pair_angstrom",
    "mean_to_N_angstrom",
    "mean_to_C_angstrom",
    "mean_to_sugar_angstrom",
    "n_N",
    "n_C",
    "n_sugar",
)


def candidates(distances, exposed, target):
    """Generate both one- and two-centre sets before seeing any responses."""
    eligible = np.setdiff1d(exposed, target)
    if len(eligible) < len(target):
        return np.empty((0, len(target)), dtype=int)
    first, second = np.where(np.triu(distances[np.ix_(exposed, exposed)] <= 24))
    # Squared distance to the midpoint differs from the mean of squared
    # distances to the two endpoints by a constant for each pair.
    sets = []
    for i in range(0, len(first), 512):
        left = distances[np.ix_(exposed[first[i : i + 512]], eligible)]
        right = distances[np.ix_(exposed[second[i : i + 512]], eligible)]
        for rank in (np.minimum(left, right), left**2 + right**2):
            order = np.argsort(rank, axis=1, kind="stable")[:, : len(target)]
            sets.append(np.sort(eligible[order], axis=1))
    return np.unique(np.vstack(sets), axis=0)


def connected(adjacency):
    reached = np.zeros(len(adjacency), dtype=bool)
    reached[0] = True
    while True:
        extended = reached | adjacency[reached].any(axis=0)
        if np.array_equal(extended, reached):
            return bool(reached.all())
        reached = extended


def tolerance(target):
    return np.r_[0.2 * np.asarray(target[:4]), 5, 5, 5, 5, 5, 1]


def select(matches, target):
    """Choose the closest patches, breaking ties lexicographically."""
    scale = tolerance(target)
    scored = []
    for row in matches:
        errors = (np.asarray(row["values"]) - target) / scale
        if not np.all(np.abs(errors) <= 1):
            raise ValueError("Ineligible patch in control pool")
        scored.append((float(errors @ errors), row["residues"]))
    chosen = []
    for _, patch in sorted(scored):
        if all(
            2 * len(set(patch).intersection(other)) <= len(patch) for other in chosen
        ):
            chosen.append(patch)
            if len(chosen) == 10:
                break
    return chosen


def locations(ids, distances, area, domains, xyz, sugar_distance, target, sugar):
    """Match locations using only geometric and receptor graph descriptors."""
    degrees = [(distances <= k).sum(axis=1) - 1 for k in mb.CUTOFFS]
    to_centres = [
        np.linalg.norm(xyz - xyz[group].mean(axis=0), axis=1) for group in domains
    ]
    means = np.column_stack([area, *degrees, *to_centres, sugar_distance])
    counts = np.column_stack(
        [np.isin(np.arange(len(ids)), g) for g in [*domains, sugar]]
    )

    def describe(patches):
        d = distances[patches[:, :, None], patches[:, None, :]]
        pair = d.sum(axis=(1, 2)) / (len(target) * (len(target) - 1))
        mean = means[patches].mean(axis=1)
        return np.column_stack(
            [mean[:, :3], pair, mean[:, 3:], counts[patches].sum(axis=1)]
        ), d

    (reference,), (native,) = describe(target[None, :])
    if not connected(native <= 12) or (area[target] < 1).any():
        raise ValueError("Native patch outside the matching domain")
    exposed = np.flatnonzero(area >= 1)
    pool = candidates(distances, exposed, target)
    matches = []
    compact = 0
    for i in range(0, len(pool), 512):
        patches = pool[i : i + 512]
        values, d = describe(patches)
        ok = d.max(axis=(1, 2)) <= 1.2 * native.max()
        compact += int(ok.sum())
        ok &= (np.abs(values - reference) <= tolerance(reference)).all(axis=1)
        for k in np.flatnonzero(ok):
            if connected(d[k] <= 12):
                matches.append(
                    dict(residues=ids[patches[k]].tolist(), values=values[k].tolist())
                )
    return dict(
        metrics=list(METRICS),
        target=reference.tolist(),
        tolerances=tolerance(reference).tolist(),
        antibody=ids[target].tolist(),
        maltose=ids[sugar].tolist(),
        exposed=len(exposed),
        candidates=len(pool),
        within_diameter=compact,
        eligible=matches,
        selected=select(matches, reference),
    )


def geometry(source, atoms, nodes, domains, previous):
    r, ca = atoms["R"], nodes["R"]
    groups = np.asarray(msm.get(source, element="atom", selection=r, group_index=True))
    ids = np.asarray(
        msm.get(source, element="atom", selection=ca, group_id=True), dtype=int
    )
    np.testing.assert_array_equal(r, np.arange(len(r)))
    np.testing.assert_array_equal(groups[ca], np.arange(len(ca)))
    walls = {}
    for partner in "FS":
        pairs, _ = obs.neighbors(source, r, atoms[partner])
        np.testing.assert_array_equal(
            sorted(pairs.tolist()), previous["geometry"]["contacts"][partner]
        )
        walls[partner] = np.unique(groups[pairs[:, 0]])
    area = msm.physchem.get_sasa(
        msm.extract(source, selection=r),
        element="group",
        probe_radius="1.4 angstrom",
        n_sphere_points=240,
        pbc=False,
        num_threads=1,
    )

    def distances(second):
        d = msm.structure.get_distances(
            source, selection=ca, selection_2=second, pbc=False
        )
        return puw.get_value(d[0], to_unit="angstrom")

    xyz = mb.coordinates(source)[0, ca]
    matching = locations(
        ids,
        distances(None),
        puw.get_value(area[0], to_unit="angstrom**2"),
        domains,
        xyz,
        distances(nodes["S"]).min(axis=1),
        walls["F"],
        walls["S"],
    )
    return ids, xyz, matching


def response(matrix, xyz, domains):
    load = mb.load_vector(xyz, domains)
    values, vectors, terms = mb.projected_spectrum(matrix, xyz, load)
    motion = vectors @ ((load.ravel() @ vectors) / values)
    np.testing.assert_allclose(matrix @ motion, load.ravel(), atol=mb.ATOL, rtol=0)
    result = dict(
        variance=float(terms.sum()), gap=float(values[1] - values[0]), softest=None
    )
    if result["gap"] > mb.ATOL:
        step = vectors[:, 0].reshape(xyz.shape) * np.sqrt(len(xyz)) * 0.3
        distances = [
            np.linalg.norm(mb.centre_vector(xyz + sign * step, domains))
            for sign in (-1, 1)
        ]
        result["softest"] = dict(
            eigenvalue=float(values[0]),
            contribution=float(terms[0]),
            remainder=float(terms[1:].sum()),
            span_angstrom=float(np.ptp(distances)),
        )
    return result, motion


def sensitivity(motions, increment, budget):
    """Project extra stiffness on each original response per unit of half-trace."""
    return {key: float(u @ increment @ u) / budget for key, u in motions.items()}


def effects(baseline, measured):
    result = {}
    for key in BASES:
        value = measured[key]
        delta = value - baseline[key]["variance"]
        result[key] = dict(
            variance=value,
            change=delta,
            reduction_percent=-100 * delta / baseline[key]["variance"],
        )
    return result


def network(source, nodes, key, cutoff, spring=1.0):
    selected = mb.axis(nodes, key)
    model = enm.AnisotropicNetworkModel(
        source,
        selection=f"atom_index in {selected.tolist()}",
        cutoff="all" if cutoff == "all" else f"{cutoff} angstrom",
        spring=spring,
        engine="vectorized",
        pbc=False,
    )
    np.testing.assert_array_equal(model.atom_indices, selected)
    np.testing.assert_array_equal(selected[: len(nodes["R"])], nodes["R"])
    return model


def relaxed(model, n):
    if model.n_nodes == n:
        return model.get_force_constant_matrix()
    return model.reduce(
        np.arange(n), environment_motion="relaxed"
    ).get_force_constant_matrix()


def mobile(source, nodes, cutoff, weight, contacts, matrices):
    n, m = len(nodes["R"]), len(nodes["F"])

    def across(distances, pairs):
        return np.where(np.isin(pairs, nodes["F"]).sum(axis=1) == 1, weight, 1.0)

    operators = {}
    for key in BASES:
        model = network(source, nodes, key + "F", cutoff, across)
        np.testing.assert_array_equal(model.contacts[:n, :n], contacts)
        current = model.contacts[:n, n : n + m]
        if key == "R":
            edges = current
            full = model.get_force_constant_matrix()
            nominal = np.trace(full[: 3 * n, : 3 * n] - matrices["R"])
            np.testing.assert_allclose(
                nominal, weight * edges.sum(), atol=mb.ATOL, rtol=0
            )
        else:
            np.testing.assert_array_equal(edges, current)
            if model.contacts[n : n + m, n + m :].any():
                raise ValueError("Direct antibody–maltose edges")
        operators[key] = relaxed(model, n)
    difference = operators["R"] - matrices["R"]
    error = float(np.max(np.abs(operators["RS"] - matrices["RS"] - difference)))
    if not error <= mb.ATOL:
        raise ValueError("Non-additive relaxed stiffness")
    return operators, edges, error


def patches(matching, network_patch):
    antibody = matching["antibody"]
    shared = set(matching["maltose"])
    return {
        "atomic": antibody,
        "exclusive": [i for i in antibody if i not in shared],
        "network": network_patch,
        **{f"control_{i}": group for i, group in enumerate(matching["selected"], 1)},
    }


def compare(source, nodes, domains, ids, xyz, matching, cutoff):
    n = len(ids)
    models = {k: network(source, nodes, k, cutoff) for k in BASES}
    contacts = models["R"].contacts
    np.testing.assert_array_equal(contacts, models["RS"].contacts[:n, :n])
    matrices = {k: relaxed(v, n) for k, v in models.items()}
    baseline, motions = {}, {}
    for key, h in matrices.items():
        baseline[key], motions[key] = response(h, xyz, domains)
    load = mb.load_vector(xyz, domains)
    rows = []
    for weight in WEIGHTS:
        operators, edges, error = mobile(
            source, nodes, cutoff, weight, contacts, matrices
        )
        if not rows:
            network_patch = ids[edges.any(axis=1)].tolist()
            reference_edges = edges
        else:
            np.testing.assert_array_equal(edges, reference_edges)
        explicit = {k: response(h, xyz, domains)[0] for k, h in operators.items()}
        budgets = dict(
            nominal=weight * int(edges.sum()),
            relaxed=float(np.trace(operators["R"] - matrices["R"]) / 2),
        )
        row = dict(
            weight=weight,
            max_stiffness_error=error,
            budgets=budgets,
            mobile=explicit,
            sensitivity=sensitivity(
                motions, operators["R"] - matrices["R"], budgets["relaxed"]
            ),
            effects=effects(baseline, {k: v["variance"] for k, v in explicit.items()}),
            patches={},
        )
        for name, patch in patches(matching, network_patch).items():
            indices = np.searchsorted(ids, patch)
            np.testing.assert_array_equal(ids[indices], patch)
            inside = int(contacts[np.ix_(indices, indices)].sum() // 2)
            left, right = [np.intersect1d(indices, group) for group in domains]
            case = dict(
                internal_edges=inside,
                interdomain_edges=int(contacts[np.ix_(left, right)].sum()),
            )
            for kind, extra in budgets.items():
                spring = enm.FootprintSpring(
                    atom_indices=nodes["R"][indices], added_weight=extra
                )
                reinforced = network(source, nodes, "R", cutoff, spring)
                np.testing.assert_array_equal(reinforced.contacts, contacts)
                increment = reinforced.get_force_constant_matrix() - matrices["R"]
                observed = float(np.trace(increment) / 2)
                np.testing.assert_allclose(observed, extra, atol=mb.ATOL, rtol=0)
                direction = sensitivity(motions, increment, extra)
                if kind == "nominal":
                    case["sensitivity"] = direction
                else:
                    for key in BASES:
                        np.testing.assert_allclose(
                            direction[key], case["sensitivity"][key], atol=1e-15, rtol=0
                        )
                # Only the receptor block changes. Verify this reduction
                # directly on the primary patch for both weight conventions.
                if name == "atomic":
                    direct = relaxed(network(source, nodes, "RS", cutoff, spring), n)
                    np.testing.assert_allclose(
                        direct, matrices["RS"] + increment, atol=mb.ATOL, rtol=0
                    )
                measured = {
                    k: mb.variance(h + increment, xyz, load)
                    for k, h in matrices.items()
                }
                case[kind] = dict(
                    half_trace=observed, effects=effects(baseline, measured)
                )
            row["patches"][name] = case
        rows.append(row)
    return dict(
        cutoff_angstrom=cutoff,
        baseline=baseline,
        cross_edges=int(edges.sum()),
        network_patch=network_patch,
        comparisons=rows,
    )


def generate(path):
    import ackredit

    previous = json.loads(PREVIOUS.read_text())
    with ackredit.capture("3PGF antibody controls") as capture, enm.attribution():
        source, atoms, nodes, domains = mb.prepare(path)
        ids, xyz, matching = geometry(source, atoms, nodes, domains, previous)
        mb.credit_sources()
        obs.credit_sasa()
        record("3PGF footprint geometry", [f"molsysmt:{msm.__version__}"])
        results = [
            compare(source, nodes, domains, ids, xyz, matching, cutoff)
            for cutoff in mb.CUTOFFS
        ]
    return dict(
        source="3PGF.cif",
        sha256=mb.SOURCE,
        structure_index=0,
        previous_sha256=mb.digest(PREVIOUS),
        receptor_residues=ids.tolist(),
        receptor_ca_indices=nodes["R"].tolist(),
        matching=matching,
        results=results,
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )


def check_matching(matching, residues):
    target = matching["target"]
    antibody = matching["antibody"]
    sugar = matching["maltose"]
    if (
        matching["metrics"] != list(METRICS)
        or matching["tolerances"] != tolerance(target).tolist()
        or len(antibody) != 26
        or len(sugar) != 15
        or sorted(set(antibody) & set(sugar)) != [330]
        or matching["candidates"] < matching["within_diameter"]
        or matching["within_diameter"] < len(matching["eligible"])
        or not np.all(np.isfinite(target))
        or min(target[:4]) <= 0
    ):
        raise ValueError("Inconsistent contact mapping or matching rule")
    for patch in (antibody, sugar):
        if sorted(set(patch).intersection(residues)) != patch:
            raise ValueError("Invalid footprint axis")
    seen = set()
    for row in matching["eligible"]:
        patch = row["residues"]
        if (
            len(patch) != len(antibody)
            or sorted(set(patch).intersection(residues)) != patch
            or set(antibody).intersection(patch)
            or tuple(patch) in seen
            or len(row["values"]) != len(METRICS)
            or len(set(sugar).intersection(patch)) != row["values"][-1]
        ):
            raise ValueError("Invalid matched region")
        seen.add(tuple(patch))
    if matching["selected"] != select(matching["eligible"], target):
        raise ValueError("Control selection changed")


def check_response(measurement, previous, old, key, cutoff):
    value, gap, soft = (measurement[k] for k in ("variance", "gap", "softest"))
    if not (np.isfinite(value) and value > 0 and np.isfinite(gap) and gap >= 0):
        raise ValueError("Invalid spectrum")
    if gap <= mb.ATOL:
        if soft is not None:
            raise ValueError("Ambiguous mode")
    elif (
        soft is None
        or not np.isfinite(list(soft.values())).all()
        or not soft["eigenvalue"] > mb.ATOL
        or min(soft["contribution"], soft["remainder"], soft["span_angstrom"]) < 0
        or not abs(soft["contribution"] + soft["remainder"] - value) <= 1e-12
    ):
        raise ValueError("Inconsistent mode projection")
    if old is not None:
        if not abs(value - old["conditions"][key]["relaxed_variance"]) <= mb.ATOL:
            raise ValueError("Previous mechanics changed")
        if cutoff == mb.CUTOFFS[0] and soft is not None:
            sample = previous["geometry"]["conditions"][key]["structures"][1:]
            span = np.ptp([x["proposal"]["centre_distance_angstrom"] for x in sample])
            if not abs(span - soft["span_angstrom"]) <= mb.ATOL:
                raise ValueError("Sampled span changed")


def check_effects(baseline, measured, last, name, direction, budget):
    values = {key: measured[key]["variance"] for key in BASES}
    if measured != effects(baseline, values):
        raise ValueError("Inconsistent effect")
    for key, x in values.items():
        if not 0 < x <= last.get((name, key), baseline[key]["variance"]) + mb.ATOL:
            raise ValueError("Positive reinforcement increased the variance")
        bound = direction[key] * budget
        if not np.isfinite(bound) or not -measured[key]["change"] <= bound + 1e-12:
            raise ValueError("Response exceeds the initial slope bound")
        last[name, key] = x
    if values["RS"] > values["R"] + mb.ATOL:
        raise ValueError("Positive maltose springs increased the variance")


def verify(data):
    """Recheck the saved controls without coordinates, eigensolves or site queries."""
    previous = json.loads(PREVIOUS.read_text())
    obs.check_mechanics(previous)
    if (
        data["sha256"] != mb.SOURCE
        or data["previous_sha256"] != mb.digest(PREVIOUS)
        or data["structure_index"] != 0
        or data["receptor_ca_indices"] != previous["receptor_ca_indices"]
        or data["receptor_residues"] != np.r_[1:166, 175:368].tolist()
    ):
        raise ValueError("Inconsistent 3PGF source")
    matching = data["matching"]
    check_matching(matching, data["receptor_residues"])
    for run, old in zip(data["results"], previous["mechanics"], strict=True):
        baseline, cutoff = run["baseline"], run["cutoff_angstrom"]
        patch = run["network_patch"]
        if (
            cutoff != old["cutoff_angstrom"]
            or not 0 < len(patch) <= run["cross_edges"]
            or patch != sorted(set(patch).intersection(data["receptor_residues"]))
        ):
            raise ValueError("Inconsistent contact graph")
        for key in BASES:
            check_response(baseline[key], previous, old, key, cutoff)
        sites = patches(matching, run["network_patch"])
        last, counts, directions = {}, {}, {}
        for weight, row in zip(WEIGHTS, run["comparisons"], strict=True):
            budgets = row["budgets"]
            if (
                row["weight"] != weight
                or not 0 <= row["max_stiffness_error"] <= mb.ATOL
                or budgets["nominal"] != weight * run["cross_edges"]
                or not 0 < budgets["relaxed"] <= budgets["nominal"] + mb.ATOL
                or set(row["patches"]) != set(sites)
            ):
                raise ValueError("Invalid spring budget or comparison")
            for key in BASES:
                check_response(
                    row["mobile"][key],
                    previous,
                    old if weight == 1 else None,
                    key + "F",
                    cutoff,
                )
                if row["effects"][key]["variance"] != row["mobile"][key]["variance"]:
                    raise ValueError("Incorrect mobile response")
            check_effects(
                baseline,
                row["effects"],
                last,
                "mobile",
                row["sensitivity"],
                budgets["relaxed"],
            )
            for name, case in row["patches"].items():
                count = case["internal_edges"]
                bridges = case["interdomain_edges"]
                size = len(sites[name])
                if (
                    not 0 < count <= size * (size - 1) // 2
                    or not 0 <= bridges <= count
                    or counts.setdefault(name, (count, bridges)) != (count, bridges)
                ):
                    raise ValueError("Internal edges changed")
                direction = case["sensitivity"]
                original = directions.setdefault(name, direction)
                if any(not abs(direction[k] - original[k]) <= 1e-15 for k in BASES):
                    raise ValueError("Patch sensitivity changed with strength")
                for kind in BUDGETS:
                    if not abs(case[kind]["half_trace"] - budgets[kind]) <= mb.ATOL:
                        raise ValueError("Footprint spring budget mismatch")
                    check_effects(
                        baseline,
                        case[kind]["effects"],
                        last,
                        (name, kind),
                        direction,
                        budgets[kind],
                    )
    return dict(
        eligible=len(matching["eligible"]),
        retained=len(matching["selected"]),
        comparisons=len(WEIGHTS) * len(mb.CUTOFFS),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--measure", type=Path, help="Original 3PGF.cif")
    mode.add_argument("--check", type=Path, help="Saved footprint JSON")
    args = parser.parse_args()
    data = (
        generate(args.measure) if args.measure else json.loads(args.check.read_text())
    )
    summary = verify(data)
    print(json.dumps(data if args.measure else summary, indent=2, allow_nan=False))
