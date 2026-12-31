"""Evaluate the frozen MBP comparisons under alternative receptor spring laws."""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm

from . import mbp_contacts as contacts
from . import mbp_footprint as fp
from . import mbp_geometry as geometry
from . import mbp_partner as mb

RADII = (4.5, 5, 7)
PANEL = {"observed": ("1OMP", "1ANF"), "common": tuple(geometry.SOURCES)}
DISTANCE = ("unit12", "unit14", "inverse12", "inverse_all", "gaussian8")


@dataclass
class Receptor:
    source: geometry.Entry
    positions: np.ndarray
    ca: np.ndarray
    atoms: dict
    loads: dict
    partners: dict
    baseline: np.ndarray


def heavy_atoms(entry, ca, positions):
    """Index observed heavy atoms only within the selected receptor groups."""
    fields = msm.get(
        entry.system,
        element="atom",
        group_index=True,
        atom_name=True,
        atom_type=True,
        output_type="dictionary",
    )
    groups = np.asarray(fields["group_index"])
    mapping = dict(zip(groups[ca], positions, strict=True))
    result = {}
    for i in np.flatnonzero(np.isin(groups, groups[ca])):
        if fields["atom_type"][i] in ("H", "D"):
            continue
        name = (int(mapping[groups[i]]), str(fields["atom_name"][i]))
        if name in result:
            raise ValueError("Ambiguous atom name in a receptor residue")
        result[name] = int(i)
    return result


def prepare(entry, prior, axis):
    reference = prior["results"][axis][entry.code]
    positions = np.asarray(prior["common_positions"]) if axis == "common" else entry.ids
    anchors = dict(reference["anchors"])
    if axis == "observed":
        anchors["common_domains"] = prior["results"]["common"][entry.code]["anchors"][
            "domains"
        ]
    return assemble(entry, positions, anchors)


def assemble(entry, positions, anchors):
    """Build loads and fixed, mobile partner increments on a mapped Cα axis."""
    ca = entry.nodes["R"][geometry.mapped_indices(entry.ids, positions)]
    xyz = mb.coordinates(entry.system)[0, ca]
    loads = {
        key: mb.load_vector(
            xyz, [geometry.mapped_indices(positions, x) for x in groups]
        ).ravel()
        for key, groups in anchors.items()
    }
    nodes = dict(entry.nodes, R=ca)
    base = fp.network(entry.system, nodes, "R", 12)
    h = base.get_force_constant_matrix()
    partners, info = {}, {}
    n = len(ca)
    for partner in ("S", "F"):
        if partner not in nodes:
            continue
        full = fp.network(entry.system, nodes, "R" + partner, 12)
        np.testing.assert_array_equal(full.contacts[:n, :n], base.contacts)
        change = fp.relaxed(full, n) - h
        partners[partner] = change
        info[partner] = dict(
            cross_edges=int(full.contacts[:n, n:].sum()),
            internal_edges=int(full.contacts[n:, n:].sum() // 2),
            relaxed_half_trace=float(np.trace(change) / 2),
        )
    if "F" in partners:
        full = fp.network(entry.system, nodes, "RSF", 12)
        end = n + len(nodes["F"])
        if full.contacts[n:end, end:].any():
            raise ValueError("Direct partner springs")
        partners["SF"] = partners["S"] + partners["F"]
        np.testing.assert_allclose(
            fp.relaxed(full, n), h + partners["SF"], atol=mb.ATOL, rtol=0
        )
    return Receptor(
        entry,
        positions,
        ca,
        heavy_atoms(entry, ca, positions),
        loads,
        partners,
        base.contacts,
    ), info


def distance_laws():
    yield "unit12", 12, 1.0
    yield "unit14", 14, 1.0
    yield "inverse12", 12, enm.InversePowerSpring()
    yield "inverse_all", "all", enm.InversePowerSpring()
    yield (
        "gaussian8",
        "all",
        enm.MultiscaleSpring(length_scales=("8 angstrom",), scales=(1,)),
    )


def laws(receptor, matched):
    """Keep the same contact support within each binary/count comparison."""
    yield from distance_laws()
    for coverage, names in (("matched", matched), ("all", receptor.atoms)):
        if coverage == "all" and len(matched) == len(receptor.atoms):
            continue
        selection = f"atom_index in {sorted(receptor.atoms[k] for k in names)}"
        for cutoff in RADII:
            for weighting in ("binary", "count"):
                yield (
                    f"{coverage}_{weighting}_{cutoff}",
                    "all",
                    enm.AtomicContactSpring(
                        cutoff=f"{cutoff} angstrom",
                        selection=selection,
                        weighting=weighting,
                    ),
                )


def operator(receptor, cutoff, spring):
    model = fp.network(receptor.source.system, {"R": receptor.ca}, "R", cutoff, spring)
    matrix = model.get_force_constant_matrix()
    weights = model.contact_weights
    np.testing.assert_allclose(np.trace(matrix), weights.sum(), rtol=1e-12, atol=1e-10)
    return matrix, weights


def project(matrix, loads):
    """Return nullity even when the network has extra free motions."""
    np.testing.assert_allclose(matrix, matrix.T, atol=mb.ATOL, rtol=0)
    values, vectors = np.linalg.eigh(matrix)
    zeros = int(np.count_nonzero(np.abs(values) <= mb.ATOL))
    if values[0] < -mb.ATOL or zeros < 6:
        raise ValueError("Inconsistent rigid spectrum")
    row = dict(
        nullity=zeros,
        first_positive=float(values[zeros]) if zeros < len(values) else None,
        variance=None,
    )
    if zeros == 6:
        force = np.column_stack(list(loads.values()))
        basis = vectors[:, 6:]
        motion = basis @ ((basis.T @ force) / values[6:, None])
        np.testing.assert_allclose(matrix @ motion, force, atol=mb.ATOL, rtol=0)
        row["variance"] = dict(
            zip(loads, (motion * force).sum(axis=0).tolist(), strict=True)
        )
    return row


def evaluate(receptor, cutoff, spring, budget, *, record_controls=False):
    h, w = operator(receptor, cutoff, spring)
    graph = w > 0
    total = float(w.sum() / 2)
    scale = budget / total
    degree = graph.sum(axis=1)
    row = dict(
        edges=int(graph.sum() // 2),
        lost=int((receptor.baseline & ~graph).sum() // 2),
        gained=int((graph & ~receptor.baseline).sum() // 2),
        low_degree=receptor.positions[degree < 3].tolist(),
        raw_half_trace=total,
        scale=scale,
    )
    base = project(scale * h, receptor.loads)
    row["receptor"] = base
    row["raw_variance"] = None
    row["complexes"] = {}
    if record_controls:
        row["unscaled_complexes"] = {
            "R" + key: project(h + change, receptor.loads)["variance"]
            for key, change in receptor.partners.items()
        }
    if base["variance"] is not None:
        row["raw_variance"] = {k: v * scale for k, v in base["variance"].items()}
        for key, change in receptor.partners.items():
            row["complexes"]["R" + key] = project(scale * h + change, receptor.loads)[
                "variance"
            ]
    return row, scale * w


def restoration(receptors, weights):
    """Use one common lower bound for all matched spring matrices."""
    shared = np.minimum.reduce(list(weights.values()))
    first = next(iter(receptors.values()))
    across = contacts.interdomain_mask(len(shared), mb.domain_axes(first.positions))
    result = {}
    for code, entry in receptors.items():
        residual = weights[code] - shared
        bridges = np.where(across, residual, 0)
        other = residual - bridges
        np.testing.assert_allclose(
            shared + bridges + other, weights[code], atol=1e-12, rtol=0
        )
        stages = {}
        for name, w in (
            ("shared", shared),
            ("bridges", shared + bridges),
            ("other", shared + other),
        ):
            model = geometry.weighted_graph(entry.source, entry.ca, "all", w)
            matrix = model.get_force_constant_matrix()
            stages[name] = project(matrix, entry.loads)
        result[code] = dict(
            bridge_weight=float(bridges.sum() / 2),
            other_weight=float(other.sum() / 2),
            **stages,
        )
    return dict(
        common_weight=float(shared.sum() / 2),
        shared_edges=int((shared > 0).sum() // 2),
        states=result,
    )


def compare(entries, prior, axis):
    receptors, inputs = {}, {}
    for code in PANEL[axis]:
        rec, info = prepare(entries[code], prior, axis)
        receptors[code] = rec
        inputs[code] = dict(partners=info, heavy_atoms=len(rec.atoms))
    matched = set.intersection(*(set(rec.atoms) for rec in receptors.values()))
    for code, rec in receptors.items():
        inputs[code]["excluded"] = sorted([list(k) for k in set(rec.atoms) - matched])
    budget = prior["results"][axis]["1OMP"]["runs"][0]["receptor_edges"]
    panel = dict(budget=budget, inputs=inputs, matched_atoms=len(matched), laws={})
    runs = panel["laws"]
    # Compare all structures for one law at a time. Only the matched panel
    # is used in restoration. The all-atom sensitivity keeps the same poses.
    recipes = {
        code: {name: (cutoff, spring) for name, cutoff, spring in laws(rec, matched)}
        for code, rec in receptors.items()
    }
    keys = dict.fromkeys(
        name for recipes_for_code in recipes.values() for name in recipes_for_code
    )
    binary_support = {}
    for name in keys:
        cases, weights = {}, {}
        for code, rec in receptors.items():
            if name not in recipes[code]:
                continue
            cases[code], weights[code] = evaluate(
                rec, *recipes[code][name], budget, record_controls=name == "unit12"
            )
            if "_binary_" in name:
                binary_support[name, code] = weights[code] > 0
            elif "_count_" in name:
                binary = name.replace("_count_", "_binary_")
                np.testing.assert_array_equal(
                    weights[code] > 0, binary_support.pop((binary, code))
                )
        run = dict(cases=cases)
        if not name.startswith("all_"):
            run["restoration"] = restoration(receptors, weights)
        runs[name] = run
    panel["comparisons"] = summarize(panel)
    if axis == "observed":
        panel["range_check"] = range_check(receptors, panel)
    return panel


def constrained(matrix, xyz, loads):
    """Solve force balance on the intact complex with zero rigid displacement."""
    centered = xyz - xyz.mean(axis=0)
    rigid = np.column_stack(
        [
            v.ravel()
            for axis in np.eye(3)
            for v in (np.broadcast_to(axis, xyz.shape), np.cross(axis, centered))
        ]
    )
    force = np.column_stack(list(loads.values()))
    system = np.block([[matrix, rigid], [rigid.T, np.zeros((6, 6))]])
    rhs = np.zeros((len(system), len(loads)))
    rhs[: len(force)] = force
    motion = np.linalg.solve(system, rhs)[:-6]
    np.testing.assert_allclose(matrix @ motion, rhs[:-6], atol=mb.ATOL, rtol=0)
    return dict(
        zip(loads, (motion[: len(force)] * force).sum(axis=0).tolist(), strict=True)
    )


def range_check(receptors, panel):
    """Independently check the complete pair and locate its receptor weight."""
    free, bound = receptors["1OMP"], receptors["1ANF"]
    selected = free.atoms.keys() & bound.atoms.keys()
    full = fp.network(bound.source.system, bound.source.nodes, "RS", 12)
    atoms = full.atom_indices
    xyz = mb.coordinates(bound.source.system)[0, atoms]
    n = len(bound.ca)
    across = contacts.interdomain_mask(n, mb.domain_axes(bound.positions))
    diagnostics = {}
    for code, rec in receptors.items():
        for name, cutoff, spring in laws(rec, selected):
            if name.startswith("all_"):
                continue
            model = fp.network(rec.source.system, {"R": rec.ca}, "R", cutoff, spring)
            w = model.contact_weights
            row = diagnostics.setdefault(name, {})
            row[code] = dict(
                outside12=float(w[~rec.baseline].sum() / w.sum()),
                interdomain=float(w[across].sum() / w.sum()),
            )
            if code == "1ANF":
                weights = full.contact_weights.copy()
                weights[:n, :n] = w * (panel["budget"] / (w.sum() / 2))
                network = geometry.weighted_graph(rec.source, atoms, "all", weights)
                row["full_RS"] = constrained(
                    network.get_force_constant_matrix(), xyz, bound.loads
                )
    return diagnostics


def generate(paths):
    import ackredit

    prior = json.loads(contacts.PRIOR.read_text())
    geometry.verify(prior)
    with ackredit.capture("MBP receptor laws") as capture, enm.attribution():
        entries = {
            code: geometry.prepare(code, path)
            for code, path in zip(geometry.SOURCES, paths, strict=True)
        }
        panels = {axis: compare(entries, prior, axis) for axis in PANEL}
        geometry.credit_sources()
    return dict(
        geometry_sha256=mb.digest(contacts.PRIOR),
        panels=panels,
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )


def percent(a, b):
    return 100 * (b / a - 1)


def summarize(panel):
    """Preserve the ordering test even when some intermediate graphs are singular."""
    result = {}
    for name, item in panel["laws"].items():
        if "restoration" not in item:
            continue
        cases, states = item["cases"], item["restoration"]["states"]
        pair = ("1OMP", "1ANF")
        free, bound = (cases[k] for k in pair)
        result[name] = {}
        for key in geometry.REPORTERS:
            effects = {}
            for stage in ("shared", "bridges", "other"):
                x, y = (states[k][stage]["variance"] for k in pair)
                effects[stage] = (
                    None if x is None or y is None else percent(x[key], y[key])
                )
            a, b = free["receptor"]["variance"], bound["receptor"]["variance"]
            effects["raw_geometry"] = None
            effects["matched_geometry"] = None
            effects["maltose"] = None
            if a is not None and b is not None:
                effects["raw_geometry"] = percent(
                    free["raw_variance"][key], bound["raw_variance"][key]
                )
                effects["matched_geometry"] = percent(a[key], b[key])
            if b is not None:
                effects["maltose"] = percent(b[key], bound["complexes"]["RS"][key])
            if "3PGF" in cases:
                mobile = cases["3PGF"]["complexes"]
                effects["antibody"] = (
                    percent(mobile["RS"][key], mobile["RSF"][key]) if mobile else None
                )
            result[name][key] = effects
    return result


def check_values(values, reporters):
    if set(values) != reporters or any(
        not np.isfinite(x) or x <= 0 for x in values.values()
    ):
        raise ValueError("Invalid projected variance")


def check_spectrum(row, reporters):
    values = row["variance"]
    nullity = row["nullity"]
    if nullity < 6 or (nullity == 6) != (values is not None):
        raise ValueError("Unresolved modes treated as a stable response")
    if row["first_positive"] is not None and not row["first_positive"] > mb.ATOL:
        raise ValueError("Invalid spectral gap")
    if values is not None:
        check_values(values, reporters)


def check_case(name, row, code, panel, reporters, original):
    baseline = original[0]["receptor_edges"]
    if (
        row["edges"] != baseline + row["gained"] - row["lost"]
        or min(row["gained"], row["lost"]) < 0
        or not row["scale"] > 0
        or not abs(row["raw_half_trace"] * row["scale"] - panel["budget"]) <= mb.ATOL
    ):
        raise ValueError("Invalid edge count or normalization")
    if name.startswith("unit") or "_binary_" in name:
        if not abs(row["raw_half_trace"] - row["edges"]) <= mb.ATOL:
            raise ValueError("Non-unit binary spring")
    if name in ("unit12", "inverse12") and (row["gained"] or row["lost"]):
        raise ValueError("Changed 12 angstrom graph")
    if "_count_" in name:
        other = panel["laws"][name.replace("_count_", "_binary_")]["cases"][code]
        if (
            any(row[k] != other[k] for k in ("edges", "gained", "lost", "low_degree"))
            or row["raw_half_trace"] < other["raw_half_trace"]
        ):
            raise ValueError("Contact counts changed the support")
    check_spectrum(row["receptor"], reporters)
    x = row["receptor"]["variance"]
    if x is None:
        if row["complexes"] or row["raw_variance"] is not None:
            raise ValueError("Comparison depends on a singular receptor")
        return
    if row["low_degree"]:
        raise ValueError("Underconstrained receptor")
    check_values(row["raw_variance"], reporters)
    if any(
        not abs(x[k] * row["scale"] - row["raw_variance"][k]) <= mb.ATOL
        for k in reporters
    ):
        raise ValueError("Inconsistent raw variance")
    measured = {"R": x, **row["complexes"]}
    if set(measured) != set(geometry.CONDITIONS[code]):
        raise ValueError("Changed partner conditions")
    for condition, values in measured.items():
        check_values(values, reporters)
        for key, value in values.items():
            reference = (
                min(measured[k][key] for k in measured if set(k) < set(condition))
                if condition != "R"
                else value
            )
            if value > reference + mb.ATOL:
                raise ValueError("Positive coupling increased compliance")
    if name in ("unit12", "unit14"):
        previous = original[0 if name == "unit12" else 1]["variance"]
        if name == "unit12":
            controls = row["unscaled_complexes"]
            if set(controls) != set(row["complexes"]):
                raise ValueError("Missing unscaled partner control")
            for values in controls.values():
                check_values(values, reporters)
        for k in geometry.REPORTERS:
            if not abs(row["raw_variance"][k] - previous["R"][k]) <= mb.ATOL:
                raise ValueError("Changed uniform receptor")
            if name == "unit12":
                for state, values in controls.items():
                    if not abs(values[k] - previous[state][k]) <= mb.ATOL:
                        raise ValueError("Changed 12 angstrom partner control")


def check_stages(row, state, base, budget, reporters):
    total = base + state["bridge_weight"] + state["other_weight"]
    if (
        not abs(total - budget) <= mb.ATOL
        or min(base, state["bridge_weight"], state["other_weight"]) < 0
    ):
        raise ValueError("Restored stiffness differs from the target")
    for stage in ("shared", "bridges", "other"):
        check_spectrum(state[stage], reporters)
    for middle in ("bridges", "other"):
        for weaker, stronger in (
            (state["shared"], state[middle]),
            (state[middle], row["receptor"]),
        ):
            if weaker["nullity"] < stronger["nullity"]:
                raise ValueError("Restoration introduced a free motion")
            if weaker["variance"] and any(
                stronger["variance"][k] > weaker["variance"][k] + mb.ATOL
                for k in reporters
            ):
                raise ValueError("Restoration increased compliance")


def check_range(panel, reporters):
    if set(panel["range_check"]) != set(panel["comparisons"]):
        raise ValueError("Missing intact-complex check")
    for name, diagnostic in panel["range_check"].items():
        cases = panel["laws"][name]["cases"]
        for code, case in cases.items():
            fractions = diagnostic[code]
            if (
                not 0 <= fractions["outside12"] <= 1
                or not 0 <= fractions["interdomain"] <= 1
                or (fractions["outside12"] == 0) != (case["gained"] == 0)
            ):
                raise ValueError("Invalid weight fraction")
            if name.startswith("unit") and not np.isclose(
                fractions["outside12"],
                case["gained"] / case["edges"],
                atol=1e-12,
                rtol=0,
            ):
                raise ValueError("Uniform tail differs from contact count")
        intact = diagnostic["full_RS"]
        reduced = cases["1ANF"]["complexes"]["RS"]
        check_values(intact, reporters)
        if any(not abs(intact[k] - reduced[k]) <= mb.ATOL for k in reporters):
            raise ValueError("Intact and reduced responses disagree")


def verify(data):
    """Check the paired laws, baselines and weight restoration without structures."""
    prior = json.loads(contacts.PRIOR.read_text())
    geometry.verify(prior)
    if data["geometry_sha256"] != mb.digest(contacts.PRIOR) or set(
        data["panels"]
    ) != set(PANEL):
        raise ValueError("Inconsistent geometry record")
    totals = {}
    for axis, panel in data["panels"].items():
        inputs = panel["inputs"]
        expected_codes = set(PANEL[axis])
        reference = prior["results"][axis]
        if (
            set(inputs) != expected_codes
            or panel["budget"] != reference["1OMP"]["runs"][0]["receptor_edges"]
        ):
            raise ValueError("Unexpected receptor budget or inputs")
        extras = set()
        for code, meta in inputs.items():
            if meta["heavy_atoms"] != panel["matched_atoms"] + len(meta["excluded"]):
                raise ValueError("Changed heavy-atom coverage")
            if meta["excluded"]:
                extras.add(code)
            expected = set(geometry.CONDITIONS[code]) & {"RS", "RF"}
            if {"R" + k for k in meta["partners"]} != expected:
                raise ValueError("Unexpected partner")
            for k, partner in meta["partners"].items():
                cross = reference[code]["runs"][0]["cross_edges"]["R" + k]
                if (
                    partner["cross_edges"] != cross
                    or partner["internal_edges"] <= 0
                    or not 0 < partner["relaxed_half_trace"] <= cross + mb.ATOL
                ):
                    raise ValueError("Changed partner coupling")
        expected_laws = set(DISTANCE) | {
            f"{which}_{weight}_{radius}"
            for which in ("matched", "all")
            for weight in ("binary", "count")
            for radius in RADII
        }
        if set(panel["laws"]) != expected_laws:
            raise ValueError("Missing spring law")
        reporters = set(geometry.REPORTERS)
        if axis == "observed":
            reporters.add("common_domains")
        failed = 0
        for name, run in panel["laws"].items():
            sensitivity = name.startswith("all_")
            if set(run["cases"]) != (extras if sensitivity else expected_codes):
                raise ValueError("Different case coverage")
            if not sensitivity:
                restore = run["restoration"]
                if set(restore["states"]) != expected_codes or not 0 < restore[
                    "shared_edges"
                ] <= min(x["edges"] for x in run["cases"].values()):
                    raise ValueError("Invalid common contacts")
            for code, row in run["cases"].items():
                check_case(name, row, code, panel, reporters, reference[code]["runs"])
                if not sensitivity:
                    failed += int(row["receptor"]["variance"] is None)
                    check_stages(
                        row,
                        restore["states"][code],
                        restore["common_weight"],
                        panel["budget"],
                        reporters,
                    )
        if panel["comparisons"] != summarize(panel):
            raise ValueError("Changes disagree with receptor responses")
        if axis == "observed":
            check_range(panel, reporters)
        totals[axis] = dict(laws=len(panel["comparisons"]), unresolved_receptors=failed)
    return totals


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--measure", nargs=3, metavar=("1OMP.pdb", "1ANF.pdb", "3PGF.cif"), type=Path
    )
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = (
        generate(args.measure) if args.measure else json.loads(args.check.read_text())
    )
    summary = verify(result)
    print(json.dumps(result if args.measure else summary, indent=2, allow_nan=False))
